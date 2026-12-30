# 03 - How does cost grow with data size?
#
#   Rscript speed-testing/03_scaling.R [scales]       e.g. "1,2,4"
#
# Re-runs a subset of the registry at several subject-scale factors and fits
# log(time) ~ log(rows) per function. A slope of 1 is linear; anything
# meaningfully above 1 means the function degrades on large studies and is a
# priority regardless of its absolute time on the small pharmaverse data.
#
# Output: results/03_scaling_raw.csv, results/03_scaling_slopes.csv

suppressPackageStartupMessages({
  library(admiral)
  library(dplyr)
})
source(file.path("speed-testing", "R", "utils_bench.R"))
source(file.path("speed-testing", "R", "bench_data.R"))
source(file.path("speed-testing", "R", "bench_registry.R"))

cli_args <- commandArgs(trailingOnly = TRUE)
SCALES <- if (length(cli_args)) {
  as.integer(strsplit(cli_args[[1]], ",")[[1]])
} else {
  c(1L, 2L, 4L)
}

# The functions worth scaling: everything that was slow at 1x, plus a control
# group of fast ones so we can tell a genuine super-linearity from noise.
TARGETS <- c(
  "derive_var_relative_flag",
  "derive_vars_joined (bds x adsl)",
  "derive_var_atoxgr",
  "derive_vars_merged (order+mode)",
  "filter_extreme",
  "derive_var_extreme_flag",
  "derive_extreme_records",
  "restrict_derivation",
  "slice_derivation",
  "derive_var_obs_number",
  "derive_vars_dtm",
  "derive_vars_dtm (imputed)",
  "compute_tmf",
  "derive_vars_dt",
  "derive_summary_records",
  "derive_var_merged_exist_flag",
  "derive_vars_merged (plain)",
  "derive_vars_dy",
  "derive_var_base",
  "derive_var_chg",
  "derive_param_computed",
  "derive_vars_query"
)
TARGETS <- intersect(TARGETS, names(BENCHMARKS))

rows <- list()
for (sc in SCALES) {
  message("\n=== scale ", sc, "x ===")
  d <- make_bench_data(sc)
  for (nm in TARGETS) {
    b <- BENCHMARKS[[nm]]
    n_in <- tryCatch(b$n(d), error = function(e) NA_integer_)
    t0 <- proc.time()[["elapsed"]]
    val <- try(b$fn(d), silent = TRUE)
    t1 <- proc.time()[["elapsed"]] - t0
    if (inherits(val, "try-error")) {
      message(sprintf("  %-38s ERROR", nm))
      next
    }
    rm(val)
    reps <- if (t1 > 10) 1L else 3L
    tt <- timeit(b$fn(d), reps = reps, warmup = 0L)
    message(sprintf("  %-38s %8.3fs  n=%s", nm, tt$median, format(n_in, big.mark = ",")))
    rows[[length(rows) + 1L]] <- tibble(
      name = nm, group = b$group, scale = sc, n_in = n_in,
      median_s = tt$median, min_s = tt$min
    )
  }
  rm(d)
  gc(FALSE)
}

raw <- bind_rows(rows)
st_write(raw, "03_scaling_raw")

slopes <- raw %>%
  filter(!is.na(n_in), n_in > 0, median_s > 0) %>%
  group_by(name, group) %>%
  filter(n() >= 2, dplyr::n_distinct(n_in) >= 2) %>%
  summarise(
    n_min = min(n_in), n_max = max(n_in),
    t_min = median_s[which.min(n_in)], t_max = median_s[which.max(n_in)],
    # slope of log(t) on log(n): 1 = linear, 2 = quadratic
    slope = stats::coef(stats::lm(log(median_s) ~ log(n_in)))[["log(n_in)"]],
    .groups = "drop"
  ) %>%
  mutate(
    observed_factor = t_max / t_min,
    size_factor = n_max / n_min,
    verdict = dplyr::case_when(
      slope > 1.35 ~ "super-linear",
      slope > 1.15 ~ "mildly super-linear",
      slope < 0.85 ~ "sub-linear (fixed overhead dominates)",
      TRUE ~ "linear"
    )
  ) %>%
  arrange(desc(slope))

st_write(slopes, "03_scaling_slopes")

cat("\n===== scaling behaviour (log-log slope) =====\n")
print(slopes %>% select(name, n_min, n_max, t_min, t_max, slope, verdict), n = 50)
