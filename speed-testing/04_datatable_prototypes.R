# 04 - Is data.table worth it? Backend micro-benchmarks
#
#   Rscript speed-testing/04_datatable_prototypes.R
#
# For every primitive admiral actually leans on, compare the implementation in
# the package today against the alternatives:
#
#   base    what admiral/dplyr ends up calling now
#   dplyr   idiomatic tidyverse
#   vctrs   the C-level hashing layer dplyr is already built on (free dependency)
#   dt      data.table (new hard dependency)
#
# The point is not "which is fastest in the abstract" but "how much of the gap
# can be closed WITHOUT taking on data.table".
#
# Output: results/04_backend_benchmarks.csv

suppressPackageStartupMessages({
  library(dplyr)
  library(rlang)
  library(vctrs)
})
source(file.path("speed-testing", "R", "utils_bench.R"))
source(file.path("speed-testing", "R", "bench_data.R"))

HAS_DT <- requireNamespace("data.table", quietly = TRUE)
if (HAS_DT) {
  suppressPackageStartupMessages(library(data.table))
  setDTthreads(1L) # single-threaded: admiral must be reproducible & CRAN-polite
  message("data.table ", packageVersion("data.table"), " (threads forced to 1)")
} else {
  message("data.table not installed - its rows will be NA")
}

SIZES <- c(2e4, 1e5, 5e5)
REPS <- 5L
res <- list()

add <- function(task, impl, n, expr, reps = REPS, note = NA_character_) {
  expr <- substitute(expr)
  env <- parent.frame()
  t <- tryCatch(
    eval(call("timeit", expr, reps, 1L), list(timeit = timeit), env),
    error = function(e) list(median = NA_real_, min = NA_real_)
  )
  cat(sprintf("  %-34s %-7s n=%-8s %9.4fs\n", task, impl, format(n, big.mark = ","), t$median))
  res[[length(res) + 1L]] <<- tibble(
    task = task, impl = impl, n = n, median_s = t$median, min_s = t$min, note = note
  )
  invisible(NULL)
}

# ---------------------------------------------------------------------------
# A realistic BDS-shaped frame: character keys + a Date + a numeric order var.
# The Date matters: duplicated.data.frame() takes a much slower path when any
# column is not an atomic vector of a basic type.
# ---------------------------------------------------------------------------
mk <- function(n, seed = 1) {
  set.seed(seed)
  nsub <- max(2L, n %/% 120L)
  tibble(
    STUDYID = "STUDY01",
    USUBJID = sprintf("SUBJ-%05d", sample.int(nsub, n, replace = TRUE)),
    PARAMCD = sample(c("SYSBP", "DIABP", "PULSE", "TEMP", "HEIGHT", "WEIGHT"), n, TRUE),
    AVISITN = sample(0:12, n, TRUE),
    ADT = as.Date("2020-01-01") + sample.int(900L, n, TRUE),
    AVAL = round(rnorm(n, 100, 15), 1)
  )
}

for (n in SIZES) {
  cat("\n---- n = ", format(n, big.mark = ","), " ----\n", sep = "")
  dat <- mk(n)
  key <- select(dat, STUDYID, USUBJID, PARAMCD, AVISITN, ADT)
  key_nodate <- select(key, -ADT)
  dt <- if (HAS_DT) as.data.table(dat) else NULL
  dtk <- if (HAS_DT) as.data.table(key) else NULL

  # ---- 1. duplicate detection: the #1 admiral hotspot ---------------------
  # admiral today: duplicated(df) | duplicated(df, fromLast = TRUE)
  add("dup-detect (5 cols, incl Date)", "base", n,
    duplicated(key) | duplicated(key, fromLast = TRUE),
    reps = if (n > 2e5) 2L else REPS,
    note = "admiral today: extract_duplicate_records()"
  )
  add("dup-detect (5 cols, incl Date)", "vctrs", n, vec_duplicate_detect(key))
  if (HAS_DT) {
    add("dup-detect (5 cols, incl Date)", "dt", n,
      duplicated(dtk) | duplicated(dtk, fromLast = TRUE)
    )
  }

  # same, without the Date column, to isolate the Date penalty
  add("dup-detect (4 cols, no Date)", "base", n,
    duplicated(key_nodate) | duplicated(key_nodate, fromLast = TRUE),
    reps = if (n > 2e5) 2L else REPS
  )
  add("dup-detect (4 cols, no Date)", "vctrs", n, vec_duplicate_detect(key_nodate))

  # ---- 1b. duplicate detection when the data is ALREADY sorted -------------
  # derive_var_obs_number() sorts by (by_vars, order) and only then asks for
  # the duplicate check, so an O(n) adjacency scan is enough - no hashing.
  sk <- key[order(key$STUDYID, key$USUBJID, key$PARAMCD, key$AVISITN, key$ADT,
    method = "radix"
  ), ]
  add("dup-detect, already sorted", "base", n,
    duplicated(sk) | duplicated(sk, fromLast = TRUE),
    reps = if (n > 2e5) 2L else REPS
  )
  add("dup-detect, already sorted", "adjacency", n, {
    eq <- Reduce(`&`, lapply(sk, function(col) {
      c(FALSE, col[-1L] == col[-length(col)])
    }))
    eq | c(eq[-1L], FALSE)
  }, note = "O(n) scan, valid only on sorted input")

  # ---- 2. "first/last record per group" -----------------------------------
  # admiral: derive_var_obs_number() -> group_by() -> slice(1L)
  add("first-per-group", "dplyr", n,
    dat %>% group_by(STUDYID, USUBJID, PARAMCD) %>%
      arrange(AVISITN, .by_group = TRUE) %>% slice(1L) %>% ungroup()
  )
  add("first-per-group", "vctrs", n, {
    s <- vec_slice(dat, order(dat$STUDYID, dat$USUBJID, dat$PARAMCD, dat$AVISITN,
      method = "radix"
    ))
    k <- s[c("STUDYID", "USUBJID", "PARAMCD")]
    vec_slice(s, vec_duplicate_id(k) == seq_len(nrow(k)))
  }, note = "radix sort once, then keep first occurrence of each key")
  if (HAS_DT) {
    add("first-per-group", "dt", n,
      dt[order(AVISITN), .SD[1L], by = .(STUDYID, USUBJID, PARAMCD)]
    )
    add("first-per-group", "dt-idx", n,
      dt[dt[order(AVISITN), .I[1L], by = .(STUDYID, USUBJID, PARAMCD)]$V1],
      note = ".I index trick, the fast data.table idiom"
    )
  }

  # ---- 3. grouped filter over MANY tiny groups ----------------------------
  # This is get_joined_sub_data(): group_by(by_vars, <row id>) %>% filter(...)
  g <- dat %>% mutate(.rowid = row_number())
  add("grouped filter, 1 row per group", "dplyr", n,
    g %>% group_by(USUBJID, .rowid) %>% filter(AVAL > 90) %>% ungroup(),
    reps = if (n > 2e5) 1L else 3L,
    note = "admiral today: derive_*_joined() confirmation filter"
  )
  add("grouped filter, 1 row per group", "ungrouped", n,
    g %>% filter(AVAL > 90),
    note = "valid when the condition has no summary fn"
  )
  if (HAS_DT) {
    # the naive `.SD[...]` port - included deliberately, because it is what a
    # mechanical dplyr -> data.table translation of this code would produce
    add("grouped filter, 1 row per group", "dt-naive", n,
      as.data.table(g)[, .SD[AVAL > 90], by = .(USUBJID, .rowid)],
      reps = 1L, note = "naive port of the grouped filter - much WORSE, not better"
    )
    add("grouped filter, 1 row per group", "dt-idx", n,
      {
        x <- as.data.table(g)
        x[x[, .I[AVAL > 90], by = .(USUBJID, .rowid)]$V1]
      },
      reps = if (n > 2e5) 1L else 3L, note = "idiomatic .I form"
    )
  }

  # ---- 4. arrange / sort ---------------------------------------------------
  add("arrange (4 keys)", "dplyr", n, arrange(dat, STUDYID, USUBJID, PARAMCD, AVISITN))
  # NOTE: the *exported* vctrs::vec_order() is the old, slow, non-radix path and
  # is ~15x slower than dplyr::arrange(). dplyr itself calls the internal
  # vec_order_radix(). Benchmark base radix order instead - same algorithm,
  # available without any new dependency.
  add("arrange (4 keys)", "base-radix", n,
    vec_slice(dat, order(dat$STUDYID, dat$USUBJID, dat$PARAMCD, dat$AVISITN, method = "radix"))
  )
  add("arrange (4 keys)", "vctrs-vec_order", n,
    vec_slice(dat, vec_order(dat[c("STUDYID", "USUBJID", "PARAMCD", "AVISITN")])),
    reps = 2L, note = "exported vec_order() - a performance trap, do NOT use"
  )
  if (HAS_DT) add("arrange (4 keys)", "dt", n, setorder(copy(dt), STUDYID, USUBJID, PARAMCD, AVISITN))

  # ---- 5. left join --------------------------------------------------------
  adsl <- dat %>% distinct(STUDYID, USUBJID) %>% mutate(TRTSDT = as.Date("2020-02-01"))
  add("left_join (subject-level)", "dplyr", n, left_join(dat, adsl, by = c("STUDYID", "USUBJID")))
  if (HAS_DT) {
    dta <- as.data.table(adsl)
    add("left_join (subject-level)", "dt", n,
      dta[dt, on = .(STUDYID, USUBJID)]
    )
  }

  # ---- 6. grouped summarise -------------------------------------------------
  add("grouped summarise (mean)", "dplyr", n,
    dat %>% group_by(STUDYID, USUBJID, PARAMCD) %>%
      summarise(m = mean(AVAL), .groups = "drop")
  )
  if (HAS_DT) {
    add("grouped summarise (mean)", "dt", n,
      dt[, .(m = mean(AVAL)), by = .(STUDYID, USUBJID, PARAMCD)]
    )
  }

  # ---- 7. mutate of a handful of columns ------------------------------------
  add("mutate (2 new cols)", "dplyr", n, mutate(dat, A = AVAL * 2, B = AVAL - 10))
  if (HAS_DT) {
    add("mutate (2 new cols)", "dt", n,
      copy(dt)[, c("A", "B") := .(AVAL * 2, AVAL - 10)]
    )
  }

  # ---- 8. distinct ----------------------------------------------------------
  add("distinct (3 keys)", "dplyr", n, distinct(dat, STUDYID, USUBJID, PARAMCD))
  add("distinct (3 keys)", "vctrs", n,
    vec_unique(dat[c("STUDYID", "USUBJID", "PARAMCD")])
  )
  if (HAS_DT) add("distinct (3 keys)", "dt", n, unique(dt, by = c("STUDYID", "USUBJID", "PARAMCD")))

  rm(dat, key, key_nodate, dt, dtk)
  gc(FALSE)
}

# ---------------------------------------------------------------------------
# 9. The other vectorisation bug: compute_tmf()'s per-element map_dbl()
# ---------------------------------------------------------------------------
cat("\n---- compute_tmf() inner loop ----\n")
library(lubridate)
library(purrr)
dtm <- as.POSIXct("2020-01-01 08:30:15", tz = "UTC") + seq_len(1e5) * 61
hms <- c("hour", "minute", "second")
add("extract h/m/s from 1e5 datetimes", "map_dbl", 1e5,
  map(set_names(hms), function(y) map_dbl(dtm, function(x) exec(y, x))),
  reps = 2L, note = "admiral today: compute_tmf()"
)
add("extract h/m/s from 1e5 datetimes", "vectorised", 1e5,
  list(hour = hour(dtm), minute = minute(dtm), second = second(dtm))
)

out <- bind_rows(res)
st_write(out, "04_backend_benchmarks")

cat("\n===== speed-up over the implementation admiral uses today =====\n")
baseline <- c(
  "dup-detect (5 cols, incl Date)" = "base",
  "dup-detect (4 cols, no Date)" = "base",
  "first-per-group" = "dplyr",
  "grouped filter, 1 row per group" = "dplyr",
  "arrange (4 keys)" = "dplyr",
  "dup-detect, already sorted" = "base",
  "left_join (subject-level)" = "dplyr",
  "grouped summarise (mean)" = "dplyr",
  "mutate (2 new cols)" = "dplyr",
  "distinct (3 keys)" = "dplyr",
  "extract h/m/s from 1e5 datetimes" = "map_dbl"
)
rel <- out %>%
  mutate(base_impl = baseline[task]) %>%
  group_by(task, n) %>%
  mutate(speedup = median_s[match(first(base_impl), impl)] / median_s) %>%
  ungroup() %>%
  filter(impl != base_impl) %>%
  select(task, n, impl, median_s, speedup) %>%
  arrange(task, n, desc(speedup))
st_write(rel, "04_backend_speedups")
print(rel, n = 100)
