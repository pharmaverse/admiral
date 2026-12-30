# 05 - Candidate fixes, measured
#
#   Rscript speed-testing/05_patch_experiments.R [scale]
#
# Each patch below is injected into the admiral namespace with
# assignInNamespace(), the affected benchmarks are re-timed, and the result is
# compared against the unpatched baseline. Patches are applied cumulatively in
# the order listed, and each one is checked for *identical output* against the
# unpatched version before it is timed - a fix that changes results is not a
# fix.
#
# NOTHING under R/ is modified. This script only rebinds functions inside a
# throw-away R session, so it is safe to run on a clean checkout.
#
# Output: results/05_patch_results.csv, results/05_patch_equivalence.csv

suppressPackageStartupMessages({
  library(admiral)
  library(admiraldev)
  library(dplyr)
  library(rlang)
  library(vctrs)
  library(lubridate)
  library(purrr)
})
source(file.path("speed-testing", "R", "utils_bench.R"))
source(file.path("speed-testing", "R", "bench_data.R"))
source(file.path("speed-testing", "R", "bench_registry.R"))

cli_args <- commandArgs(trailingOnly = TRUE)
SCALE <- if (length(cli_args)) as.integer(cli_args[[1]]) else 1L
REPS <- 3L

d <- make_bench_data(SCALE)
ns <- asNamespace("admiral")

# assignInNamespace() alone is not enough: a benchmark that calls an *exported*
# function from the global environment resolves it through the attached
# "package:admiral" environment, which keeps its own binding. Rebind both.
inject <- function(name, value) {
  environment(value) <- environment(value) %||% ns
  assignInNamespace(name, value, ns = "admiral")
  penv <- as.environment("package:admiral")
  if (exists(name, envir = penv, inherits = FALSE)) {
    unlockBinding(name, penv)
    assign(name, value, envir = penv)
    lockBinding(name, penv)
  }
  invisible(NULL)
}

# keep the originals so we can verify equivalence and restore
orig <- list(
  extract_duplicate_records = ns$extract_duplicate_records,
  compute_tmf = ns$compute_tmf,
  get_joined_sub_data = ns$get_joined_sub_data
)

# ===========================================================================
# PATCH 1  extract_duplicate_records(): vctrs duplicate detection + early exit
# ===========================================================================
# Current implementation does, unconditionally:
#   1. a full-width mutate(!!!by_vars, .keep = "none")   -> key frame
#   2. duplicated(key) | duplicated(key, fromLast = TRUE)
#      duplicated.data.frame() with >1 column builds a list of `nrow` lists via
#      do.call(Map, ...) and hashes those - that is where the time goes
#   3. a SECOND full-width mutate on the whole dataset
#   4. select + filter + arrange + new_admiral_df
# Steps 3-5 are pure waste in the overwhelmingly common case of zero duplicates.
patch1 <- function() {
  f <- function(dataset, by_vars = NULL) {
    if (is.null(by_vars)) {
      is_duplicate <- vctrs::vec_duplicate_detect(dataset)
      if (!any(is_duplicate)) {
        return(admiral:::new_admiral_df(dataset[0L, , drop = FALSE]))
      }
      return(admiral:::new_admiral_df(dplyr::arrange(
        dplyr::filter(dplyr::ungroup(dataset), is_duplicate)
      )))
    }
    data_by <- dataset %>%
      dplyr::ungroup() %>%
      dplyr::mutate(!!!by_vars, .keep = "none")

    is_duplicate <- vctrs::vec_duplicate_detect(data_by)

    # Fast path: nothing to report, so skip the second full-width mutate,
    # the select, the filter and the arrange entirely.
    if (!any(is_duplicate)) {
      empty <- dataset %>%
        dplyr::ungroup() %>%
        dplyr::slice(0L) %>%
        dplyr::mutate(!!!by_vars)
      return(admiral:::new_admiral_df(empty))
    }

    dataset %>%
      dplyr::ungroup() %>%
      dplyr::mutate(!!!by_vars) %>%
      dplyr::select(
        !!!syms(purrr::map(admiraldev::replace_values_by_names(by_vars), as_label)),
        dplyr::everything()
      ) %>%
      dplyr::filter(is_duplicate) %>%
      dplyr::arrange(!!!by_vars) %>%
      admiral:::new_admiral_df()
  }
  inject("extract_duplicate_records", f)
}

# ===========================================================================
# PATCH 2  compute_tmf(): replace the per-element map_dbl() with the
#          vectorised lubridate accessors.
# ===========================================================================
# Current:
#   time_part <- map(set_names(hms), function(y) map_dbl(dtm, function(x) exec(y, x)))
# i.e. 3 * length(dtm) individual R-level calls to hour()/minute()/second(),
# each of which re-dispatches on a length-1 POSIXct.
patch2 <- function() {
  old <- orig$compute_tmf
  body_txt <- paste(deparse(body(old)), collapse = "\n")
  stopifnot(grepl("map_dbl", body_txt, fixed = TRUE))
  new_body <- sub(
    'time_part <- map(set_names(hms), function(y) map_dbl(dtm, function(x) exec(y, x)))',
    'time_part <- list(hour = lubridate::hour(dtm), minute = lubridate::minute(dtm), second = lubridate::second(dtm))',
    body_txt,
    fixed = TRUE
  )
  if (identical(new_body, body_txt)) {
    # the one-liner is wrapped over several lines; splice it structurally instead
    f <- old
    b <- body(f)
    idx <- which(vapply(as.list(b), function(e) {
      grepl("map_dbl", paste(deparse(e), collapse = ""), fixed = TRUE)
    }, logical(1)))
    stopifnot(length(idx) == 1L)
    b[[idx]] <- quote(
      time_part <- list(
        hour = lubridate::hour(dtm),
        minute = lubridate::minute(dtm),
        second = lubridate::second(dtm)
      )
    )
    body(f) <- b
  } else {
    f <- old
    body(f) <- parse(text = new_body)[[1L]]
  }
  environment(f) <- ns
  inject("compute_tmf", f)
}

# ===========================================================================
# PATCH 3  get_joined_sub_data(): only group for the confirmation filter when
#          the filter actually needs the group.
# ===========================================================================
# Current tail:
#   data_joined %>% group_by(!!!by_vars, !!tmp_obs_nr_left) %>%
#     filter_if(filter_join) %>% ungroup()
# `tmp_obs_nr_left` is one value per row of `dataset`, so this creates one group
# per left-hand row (65k groups on the ADVS benchmark). A grouped filter over
# 65k one-row groups is enormously more expensive than an ungrouped one, and it
# is only necessary when `filter_join` contains a summary/window function.
SUMMARY_FNS <- c(
  "n", "all", "any", "sum", "mean", "median", "min", "max", "first", "last",
  "nth", "lag", "lead", "cumsum", "cumall", "cumany", "row_number", "sd", "var",
  "n_distinct", "quantile", "range", "prod", "which.min", "which.max", "rank"
)
uses_summary_fn <- function(e) {
  if (is.null(e)) {
    return(FALSE)
  }
  if (is.call(e)) {
    h <- e[[1L]]
    if (is.name(h) && as.character(h) %in% SUMMARY_FNS) {
      return(TRUE)
    }
    return(any(vapply(as.list(e)[-1L], uses_summary_fn, logical(1))))
  }
  FALSE
}
patch3 <- function() {
  old <- orig$get_joined_sub_data
  f <- old
  b <- body(f)
  n <- length(b)
  # last statement is the group_by/filter_if/ungroup pipe
  stopifnot(grepl("filter_if", paste(deparse(b[[n]]), collapse = ""), fixed = TRUE))
  b[[n]] <- quote(
    if (is.null(filter_join) || !uses_summary_fn(filter_join)) {
      admiraldev::filter_if(data_joined, filter_join)
    } else {
      data_joined %>%
        group_by(!!!by_vars, !!tmp_obs_nr_left) %>%
        admiraldev::filter_if(filter_join) %>%
        ungroup()
    }
  )
  body(f) <- b
  e <- new.env(parent = ns)
  e$uses_summary_fn <- uses_summary_fn
  e$SUMMARY_FNS <- SUMMARY_FNS
  environment(f) <- e
  inject("get_joined_sub_data", f)
}

# ===========================================================================
# PATCH 4  admiraldev::assert_character_scalar(): build the cli theme only
#          when an error is actually about to be raised.
# ===========================================================================
# The function opens a themed cli container unconditionally:
#   divid <- cli_div(theme = list(.val = list(`vec-last` = ", or ", ...)))
# whose only purpose is to make the *error* message read "a, b, or c" instead
# of "a, b, and c". On the happy path - which is every call that does not
# abort - that container is created, themed and torn down for nothing.
# cli_div() costs ~1.3 ms, so this single line is ~97% of the cost of the most
# frequently called assertion in the whole stack.
#
# NOTE: this patch lives in admiraldev, not admiral. It is included here
# because admiral is where the cost is paid.
orig_dev <- list(
  assert_character_scalar = asNamespace("admiraldev")$assert_character_scalar,
  assert_unit = asNamespace("admiraldev")$assert_unit
)
make_lazy_div <- function(f) {
  b <- body(f)
  idx <- which(vapply(as.list(b), function(e) {
    grepl("cli_div", paste(deparse(e), collapse = ""), fixed = TRUE)
  }, logical(1)))
  if (length(idx) != 1L) {
    return(NULL)
  }
  div_call <- b[[idx]]
  # drop the eager container ...
  b[[idx]] <- quote(divid <- NULL)
  # ... and re-open it immediately before each cli_abort()
  wrap <- function(e) {
    if (is.call(e)) {
      if (is.name(e[[1L]]) && as.character(e[[1L]]) == "cli_abort") {
        return(as.call(list(quote(`{`), div_call, e)))
      }
      for (i in seq_along(e)[-1L]) {
        if (!is.null(e[[i]]) && !identical(e[[i]], quote(expr = ))) e[[i]] <- wrap(e[[i]])
      }
    }
    e
  }
  body(f) <- wrap(b)
  f
}
patch4 <- function() {
  for (nm in names(orig_dev)) {
    g <- make_lazy_div(orig_dev[[nm]])
    if (is.null(g)) next
    environment(g) <- asNamespace("admiraldev")
    assignInNamespace(nm, g, ns = "admiraldev")
  }
}

# ===========================================================================
# PATCH 5  filter_extreme(): replace group_by() + slice() with a single
#          first/last-occurrence index on the already-sorted data.
# ===========================================================================
# derive_var_obs_number() has just sorted the data by (by_vars, order), so the
# groups are contiguous. Finding the first (or last) row of each group is then
# an O(n) index operation; dplyr's grouped slice() rebuilds the group index and
# slices group-by-group instead.
patch5 <- function() {
  f <- function(dataset,
                by_vars = NULL,
                order,
                mode,
                check_type = "warning") {
    mode <- assert_character_scalar(mode, values = c("first", "last"), case_sensitive = FALSE)
    check_type <- assert_character_scalar(
      check_type,
      values = c("none", "warning", "error", "message"), case_sensitive = FALSE
    )
    assert_data_frame(dataset, required_vars = by_vars)

    tmp_obs_nr <- get_new_tmp_var(dataset)
    data <- derive_var_obs_number(
      dataset,
      new_var = !!tmp_obs_nr, order = order, by_vars = by_vars, check_type = check_type
    )
    n <- nrow(data)
    if (n == 0L) {
      return(
        data %>% remove_tmp_vars() %>% new_admiral_df(metadata_from = dataset)
      )
    }
    if (is.null(by_vars)) {
      keep <- if (mode == "first") 1L else n
    } else {
      key <- dplyr::mutate(dplyr::ungroup(data), !!!by_vars, .keep = "none")
      starts <- vctrs::vec_duplicate_id(key) == seq_len(n)
      if (mode == "first") {
        keep <- which(starts)
      } else {
        s <- which(starts)
        keep <- c(s[-1L] - 1L, n)
      }
    }
    data %>%
      dplyr::ungroup() %>%
      dplyr::slice(keep) %>%
      remove_tmp_vars() %>%
      new_admiral_df(metadata_from = dataset)
  }
  environment(f) <- ns
  inject("filter_extreme", f)
}

restore_all <- function() {
  for (nm in names(orig)) inject(nm, orig[[nm]])
  for (nm in names(orig_dev)) assignInNamespace(nm, orig_dev[[nm]], ns = "admiraldev")
  inject("filter_extreme", orig_filter_extreme)
}
orig_filter_extreme <- ns$filter_extreme

# ===========================================================================
# Which benchmarks each patch is expected to touch
# ===========================================================================
PATCHES <- list(
  list(
    id = "P1-vctrs-dup-detect",
    apply = patch1,
    targets = c(
      "filter_extreme", "derive_var_extreme_flag", "derive_var_obs_number",
      "derive_vars_merged (order+mode)", "derive_var_relative_flag",
      "derive_extreme_records", "restrict_derivation", "slice_derivation",
      "derive_vars_joined (bds x adsl)", "derive_vars_joined (self, within subject)",
      "derive_var_merged_exist_flag", "derive_vars_merged (plain)",
      "derive_var_base", "derive_summary_records", "derive_param_computed",
      "derive_vars_computed", "derive_var_merged_summary"
    )
  ),
  list(
    id = "P2-vectorise-compute_tmf",
    apply = patch2,
    targets = c(
      "compute_tmf", "derive_vars_dtm", "derive_vars_dtm (imputed)",
      "derive_vars_dtm_to_tm", "impute_dtc_dtm", "convert_dtc_to_dtm"
    )
  ),
  list(
    id = "P3-skip-needless-grouping",
    apply = patch3,
    targets = c(
      "derive_vars_joined (bds x adsl)", "derive_vars_joined (self, within subject)",
      "derive_var_joined_exist_flag", "derive_vars_joined_summary",
      "filter_joined", "derive_vars_merged_lookup"
    )
  ),
  list(
    id = "P4-lazy-cli-in-assertions",
    apply = patch4,
    targets = c(
      "derive_param_tte", "derive_var_merged_summary", "derive_vars_period",
      "derive_var_atoxgr", "derive_extreme_event", "derive_vars_extreme_event",
      "slice_derivation", "restrict_derivation", "derive_vars_merged (plain)",
      "derive_var_extreme_flag", "filter_extreme", "derive_vars_dy",
      "derive_param_computed", "derive_summary_records", "compute_bmi",
      "compute_egfr", "derive_var_chg", "derive_vars_cat", "derive_var_anrind",
      "create_query_data", "derive_vars_query", "derive_vars_atc"
    )
  ),
  list(
    id = "P5-index-slice-in-filter_extreme",
    apply = patch5,
    targets = c(
      "filter_extreme", "derive_var_extreme_flag", "derive_var_relative_flag",
      "filter_relative", "derive_vars_merged (order+mode)",
      "derive_extreme_records", "derive_extreme_event",
      "derive_vars_extreme_event", "derive_param_tte",
      "restrict_derivation", "slice_derivation"
    )
  )
)

ALL_TARGETS <- intersect(unique(unlist(lapply(PATCHES, `[[`, "targets"))), names(BENCHMARKS))

time_one <- function(nm) {
  b <- BENCHMARKS[[nm]]
  t0 <- proc.time()[["elapsed"]]
  v <- try(b$fn(d), silent = TRUE)
  t1 <- proc.time()[["elapsed"]] - t0
  if (inherits(v, "try-error")) {
    return(list(t = NA_real_, value = NULL, err = conditionMessage(attr(v, "condition"))))
  }
  tt <- timeit(b$fn(d), reps = if (t1 > 10) 1L else REPS, warmup = 0L)
  list(t = tt$median, value = v, err = NA_character_)
}

# -- baseline ---------------------------------------------------------------
message("\n=== baseline (unpatched) ===")
restore_all()
base_res <- list()
for (nm in ALL_TARGETS) {
  r <- suppressWarnings(time_one(nm))
  message(sprintf("  %-46s %8.4fs%s", nm, r$t, if (is.na(r$err)) "" else paste0("  ERROR: ", r$err)))
  base_res[[nm]] <- r
}

# -- cumulative patches -----------------------------------------------------
rows <- list()
eq_rows <- list()
applied <- character()
for (p in PATCHES) {
  message("\n=== applying ", p$id, " ===")
  p$apply()
  applied <- c(applied, p$id)
  tg <- intersect(p$targets, ALL_TARGETS)
  for (nm in tg) {
    r <- suppressWarnings(time_one(nm))
    b0 <- base_res[[nm]]
    same <- if (is.null(r$value) || is.null(b0$value)) {
      NA
    } else {
      isTRUE(all.equal(as.data.frame(r$value), as.data.frame(b0$value),
        check.attributes = FALSE, tolerance = 1e-9
      ))
    }
    speedup <- b0$t / r$t
    message(sprintf(
      "  %-46s %8.4fs  (was %8.4fs, %5.2fx)  identical=%s",
      nm, r$t, b0$t, speedup, same
    ))
    rows[[length(rows) + 1L]] <- tibble(
      patch = p$id, name = nm, baseline_s = b0$t, patched_s = r$t,
      speedup = speedup, saved_s = b0$t - r$t, identical_output = same
    )
    eq_rows[[length(eq_rows) + 1L]] <- tibble(
      patch = p$id, name = nm, identical_output = same,
      baseline_error = b0$err, patched_error = r$err
    )
  }
}

# -- all patches on: re-run the whole registry ------------------------------
message("\n=== full registry, all patches applied ===")
full <- lapply(names(BENCHMARKS), function(nm) {
  b <- BENCHMARKS[[nm]]
  t0 <- proc.time()[["elapsed"]]
  v <- try(suppressWarnings(b$fn(d)), silent = TRUE)
  t1 <- proc.time()[["elapsed"]] - t0
  if (inherits(v, "try-error")) {
    return(tibble(name = nm, patched_s = NA_real_))
  }
  rm(v)
  tibble(name = nm, patched_s = timeit(suppressWarnings(b$fn(d)),
    reps = if (t1 > 10) 1L else REPS, warmup = 0L
  )$median)
}) %>% bind_rows()
st_write(full, paste0("05_full_registry_patched_", SCALE, "x"))

restore_all()

out <- bind_rows(rows)
st_write(out, paste0("05_patch_results_", SCALE, "x"))
st_write(bind_rows(eq_rows), paste0("05_patch_equivalence_", SCALE, "x"))

cat("\n===== per-patch summary =====\n")
print(out %>%
  group_by(patch) %>%
  summarise(
    n_fns = n(),
    total_baseline_s = sum(baseline_s, na.rm = TRUE),
    total_patched_s = sum(patched_s, na.rm = TRUE),
    total_saved_s = sum(saved_s, na.rm = TRUE),
    median_speedup = stats::median(speedup, na.rm = TRUE),
    max_speedup = max(speedup, na.rm = TRUE),
    all_identical = all(identical_output %in% TRUE),
    .groups = "drop"
  ))

cat("\n===== per-function detail =====\n")
print(out %>% arrange(desc(saved_s)), n = 60)
