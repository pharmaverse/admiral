# 06 - End-to-end: run every template twice, with and without the patches
#
#   Rscript speed-testing/06_templates_patched.R
#
# This is the number that answers issue #3157 directly: what does a user's
# actual ADaM script save? Each template runs in its own clean process, once
# unpatched and once with speed-testing/R/patches.R applied, under Rprof so we
# can still separate the derivation work from the save()/load() I/O that every
# template ends with.
#
# Output: results/06_templates_before_after.csv

suppressPackageStartupMessages({
  library(admiral)
  library(dplyr)
})
source(file.path("speed-testing", "R", "utils_bench.R"))

TEMPLATES <- sort(list.files("inst/templates", pattern = "^ad_.*\\.R$", full.names = TRUE))
INTERVAL <- 0.01
RSCRIPT <- file.path(R.home("bin"), "Rscript")
IO_FRAMES <- c("save", "saveRDS", "load", "readRDS", "library", "require", "data")

tmpdir <- file.path(tempdir(), "admiral-templates-ba")
dir.create(tmpdir, showWarnings = FALSE, recursive = TRUE)

run <- function(path, mode) {
  out <- file.path(tmpdir, paste0(basename(path), "-", mode, ".rds"))
  system2(
    RSCRIPT,
    c(
      shQuote(file.path("speed-testing", "R", "template_worker.R")),
      shQuote(path), shQuote(out), INTERVAL, mode
    ),
    stdout = TRUE, stderr = NULL
  )
  if (!file.exists(out)) {
    return(list(wall = NA_real_, io = NA_real_, failed = TRUE))
  }
  r <- readRDS(out)
  if (r$failed || !length(r$stacks)) {
    return(list(wall = r$wall, io = NA_real_, failed = r$failed))
  }
  f <- lapply(strsplit(r$stacks, " ", fixed = TRUE), function(x) gsub("\"", "", x, fixed = TRUE))
  list(
    wall = r$wall,
    io = mean(vapply(f, function(x) any(x %in% IO_FRAMES), logical(1))),
    failed = FALSE
  )
}

rows <- lapply(TEMPLATES, function(path) {
  nm <- sub("\\.R$", "", basename(path))
  a <- run(path, "plain")
  b <- run(path, "patched")
  tibble(
    template = nm,
    wall_before_s = a$wall, wall_after_s = b$wall,
    deriv_before_s = a$wall * (1 - a$io), deriv_after_s = b$wall * (1 - b$io),
    io_before_s = a$wall * a$io,
    status = if (a$failed || b$failed) "ERROR" else "ok"
  )
})

res <- bind_rows(rows) %>%
  mutate(
    wall_speedup = wall_before_s / wall_after_s,
    deriv_speedup = deriv_before_s / deriv_after_s,
    deriv_saved_s = deriv_before_s - deriv_after_s
  ) %>%
  arrange(desc(deriv_saved_s))

st_write(res, "06_templates_before_after")

cat("\n===== templates, derivation time only (save()/load() excluded) =====\n")
print(res %>% select(
  template, status, deriv_before_s, deriv_after_s, deriv_speedup, deriv_saved_s
), n = 50)

ok <- res %>% filter(status == "ok")
cat(sprintf(
  "\nTOTAL derivation time over %d templates: %.1fs -> %.1fs  (%.2fx, %.1fs saved)\n",
  nrow(ok), sum(ok$deriv_before_s), sum(ok$deriv_after_s),
  sum(ok$deriv_before_s) / sum(ok$deriv_after_s),
  sum(ok$deriv_before_s) - sum(ok$deriv_after_s)
))
cat(sprintf(
  "TOTAL wall time incl. I/O:               %.1fs -> %.1fs  (%.2fx)\n",
  sum(ok$wall_before_s), sum(ok$wall_after_s),
  sum(ok$wall_before_s) / sum(ok$wall_after_s)
))
