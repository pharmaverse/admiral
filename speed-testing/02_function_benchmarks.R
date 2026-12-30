# 02 - Per-function benchmarks on realistic pharmaverse data
#
#   Rscript speed-testing/02_function_benchmarks.R [scale]
#
# Times every entry of `R/bench_registry.R` on fixtures built from
# pharmaversesdtm/pharmaverseadam, replicated to `scale` times the original
# number of subjects (default 1 = 254-306 subjects, ~65k-84k BDS rows).
#
# Output: results/02_function_benchmarks_<scale>x.csv with, per function,
#   median_s      median wall time over `reps` runs
#   n_in          rows of the principal input
#   us_per_1k     median_s / n_in * 1e6 * 1000 - comparable "cost per 1k rows"
#   dup_self_frac share of the call's own profile spent in duplicate checking
#   assert_frac   share spent in admiraldev assertions
#   cli_frac      share spent in cli message/condition machinery

suppressPackageStartupMessages({
  library(admiral)
  library(dplyr)
})
source(file.path("speed-testing", "R", "utils_bench.R"))
source(file.path("speed-testing", "R", "bench_data.R"))
source(file.path("speed-testing", "R", "bench_registry.R"))

cli_args <- commandArgs(trailingOnly = TRUE)
SCALE <- if (length(cli_args)) as.integer(cli_args[[1]]) else 1L
REPS <- 3L
TIME_BUDGET <- 20 # seconds; drop to 1 rep for anything slower than this

message("Building fixtures at scale ", SCALE, "x ...")
d <- make_bench_data(SCALE)

# frames that identify the three overhead categories we care about
DUP_FRAMES <- c("extract_duplicate_records", "signal_duplicate_records")
ASSERT_FRAMES <- grep("^assert_", getNamespaceExports("admiraldev"), value = TRUE)
CLI_FRAMES <- c(
  "cli_abort", "cli_warn", "cli_inform", "cli_text", "cli__message", "cli_bullets",
  "cli__message_emit", "cli_server_default", "cli_end", "cli_div", "format_message",
  "format_error_bullets", "cli_format_method", "clii__container_start", "clii__container_end"
)

frame_share <- function(stacks, frames) {
  if (!length(stacks)) return(NA_real_)
  f <- strsplit(stacks, " ", fixed = TRUE)
  f <- lapply(f, function(x) gsub("\"", "", x, fixed = TRUE))
  mean(vapply(f, function(x) any(x %in% frames), logical(1)))
}

run_bm <- function(b) {
  cat(sprintf("%-42s ", b$name))
  n_in <- tryCatch(b$n(d), error = function(e) NA_integer_)

  # validation run
  t0 <- proc.time()[["elapsed"]]
  val <- try(b$fn(d), silent = TRUE)
  t1 <- proc.time()[["elapsed"]] - t0
  if (inherits(val, "try-error")) {
    cat("ERROR\n")
    return(tibble(
      name = b$name, group = b$group, n_in = n_in, median_s = NA_real_,
      min_s = NA_real_, reps = 0L, status = "error",
      message = conditionMessage(attr(val, "condition")),
      dup_self_frac = NA_real_, assert_frac = NA_real_, cli_frac = NA_real_
    ))
  }
  rm(val)

  reps <- if (t1 > TIME_BUDGET) 1L else REPS
  tt <- timeit(b$fn(d), reps = reps, warmup = 0L)

  # profile one call for overhead attribution
  stacks <- prof_stacks(b$fn(d), interval = 0.01)

  cat(sprintf("%8.4fs  n=%-8s\n", tt$median, format(n_in, big.mark = ",")))
  tibble(
    name = b$name, group = b$group, n_in = n_in,
    median_s = tt$median, min_s = tt$min, reps = reps, status = "ok", message = NA_character_,
    dup_self_frac = frame_share(stacks, DUP_FRAMES),
    assert_frac = frame_share(stacks, ASSERT_FRAMES),
    cli_frac = frame_share(stacks, CLI_FRAMES)
  )
}

res <- bind_rows(lapply(BENCHMARKS, run_bm)) %>%
  mutate(
    us_per_1k_rows = median_s / n_in * 1e6 * 1000,
    scale = SCALE
  ) %>%
  arrange(desc(median_s))

st_write(res, paste0("02_function_benchmarks_", SCALE, "x"))

cat("\n===== slowest 30 by absolute time =====\n")
print(res %>% filter(status == "ok") %>%
  select(name, group, n_in, median_s, dup_self_frac, assert_frac) %>% head(30), n = 30)

cat("\n===== slowest 25 by cost per 1k rows =====\n")
print(res %>% filter(status == "ok") %>% arrange(desc(us_per_1k_rows)) %>%
  select(name, group, n_in, median_s, us_per_1k_rows) %>% head(25), n = 25)

bad <- res %>% filter(status == "error")
if (nrow(bad)) {
  cat("\n===== benchmarks that failed to run =====\n")
  print(bad %>% select(name, message), n = 50)
}
