# 01 - Baseline: run every admiral template and attribute time to functions
#
#   Rscript speed-testing/01_templates.R
#
# Each `inst/templates/ad_*.R` is run in its own clean R process under Rprof
# (see R/template_worker.R). We record:
#   wall_s  - wall-clock time for the whole template
#   self_s  - per admiral function, time where it is the *innermost* admiral
#             frame on the sampled stack. This is the time you would win by
#             optimising that one function's own body.
#   total_s - time where the function appears anywhere on the stack.

suppressPackageStartupMessages({
  library(admiral)
  library(dplyr)
})
source(file.path("speed-testing", "R", "utils_bench.R"))

TEMPLATES <- sort(list.files("inst/templates", pattern = "^ad_.*\\.R$", full.names = TRUE))
INTERVAL <- 0.01 # effective floor on Linux; calibrated against wall time anyway
RSCRIPT <- file.path(R.home("bin"), "Rscript")

# Frames belonging to template plumbing rather than admiral derivation.
# Every template ends with `save(<dataset>, compress = "bzip2")`, which on the
# large finding domains costs more than the entire derivation chain.
IO_FRAMES <- c("save", "saveRDS", "load", "readRDS", "library", "require", "data")

split_io <- function(stacks) {
  f <- strsplit(stacks, " ", fixed = TRUE)
  f <- lapply(f, function(x) gsub("\"", "", x, fixed = TRUE))
  is_io <- vapply(f, function(x) any(x %in% IO_FRAMES), logical(1))
  list(io = mean(is_io), n = length(stacks))
}

tmpdir <- file.path(tempdir(), "admiral-templates")
dir.create(tmpdir, showWarnings = FALSE, recursive = TRUE)

results <- lapply(TEMPLATES, function(path) {
  out <- file.path(tmpdir, paste0(basename(path), ".rds"))
  status <- system2(
    RSCRIPT,
    c(shQuote(file.path("speed-testing", "R", "template_worker.R")),
      shQuote(path), shQuote(out), INTERVAL),
    stdout = TRUE, stderr = NULL
  )
  cat(paste(status, collapse = "\n"), "\n")
  if (!file.exists(out)) {
    return(list(name = sub("\\.R$", "", basename(path)), wall = NA_real_,
                failed = TRUE, err = "worker crashed", stacks = character()))
  }
  readRDS(out)
})
names(results) <- vapply(results, `[[`, character(1), "name")

ok <- !vapply(results, `[[`, logical(1), "failed")

calib <- function(r) {
  s <- r$stacks
  attr(s, "interval") <- r$interval
  attr(s, "wall") <- r$wall
  s
}

io_frac <- vapply(results, function(r) {
  if (r$failed || !length(r$stacks)) return(NA_real_)
  split_io(r$stacks)$io
}, numeric(1))

summary_tbl <- tibble(
  template = vapply(results, `[[`, character(1), "name"),
  wall_s = vapply(results, `[[`, numeric(1), "wall"),
  io_share = io_frac,
  io_s = wall_s * io_frac,
  derivation_s = wall_s * (1 - io_frac),
  status = ifelse(ok, "ok", "ERROR"),
  error = vapply(results, `[[`, character(1), "err")
) |> arrange(desc(derivation_s))

attribution <- bind_rows(lapply(results[ok], function(r) {
  mutate(attribute_admiral(calib(r)), template = r$name, .before = 1)
}))

allfuns <- bind_rows(lapply(results[ok], function(r) {
  mutate(attribute_all(calib(r), top = 80L), template = r$name, .before = 1)
}))

by_fun <- attribution |>
  group_by(fun) |>
  summarise(self_s = sum(self_s), total_s = sum(total_s),
            n_templates = n(), .groups = "drop") |>
  arrange(desc(self_s))

by_allfun <- allfuns |>
  group_by(fun) |>
  summarise(self_s = sum(self_s), total_s = sum(total_s), .groups = "drop") |>
  arrange(desc(self_s))

st_write(summary_tbl, "01_template_wall_times")
st_write(attribution, "01_template_function_attribution")
st_write(by_fun, "01_function_selftime_rollup")
st_write(by_allfun, "01_allfun_selftime_rollup")
st_write(st_session_info(), "00_session_info")
saveRDS(results, file.path(ST_RESULTS, "01_raw_profiles.rds"))

print(summary_tbl, n = 50)
cat("\n--- Top admiral functions by SELF time across all templates ---\n")
print(head(by_fun, 30), n = 30)
cat("\n--- Top functions of ANY package by SELF time ---\n")
print(head(by_allfun, 30), n = 30)
