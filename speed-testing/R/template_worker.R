# Worker: profile ONE admiral template in a clean R process.
#
#   Rscript speed-testing/R/template_worker.R <template.R> <out.rds>
#
# Templates are `source()`d into the global environment on purpose: several of
# them define helper functions (e.g. `format_eosstt()` in ad_adsl.R) that
# admiral later evaluates inside a data mask, which only resolves against the
# global environment. Sourcing into a sandbox env makes those templates fail.

args <- commandArgs(trailingOnly = TRUE)
template <- args[[1]]
outfile <- args[[2]]
interval <- as.numeric(args[[3]] %||% "0.002")

`%||%` <- function(x, y) if (is.null(x)) y else x

suppressPackageStartupMessages(library(admiral))
source(file.path("speed-testing", "R", "utils_bench.R"))

# 4th argument "patched" re-runs the template with the prototype fixes applied
patched <- identical(args[[4]] %||% "", "patched")
if (patched) {
  source(file.path("speed-testing", "R", "patches.R"))
  apply_patches()
}

tmp <- tempfile(fileext = ".Rprof")
t0 <- proc.time()[["elapsed"]]
Rprof(tmp, interval = interval, line.profiling = FALSE)
value <- try(source(template, echo = FALSE, local = FALSE, keep.source = FALSE), silent = TRUE)
Rprof(NULL)
wall <- proc.time()[["elapsed"]] - t0

lines <- readLines(tmp, warn = FALSE)
unlink(tmp)
lines <- lines[!startsWith(lines, "sample.interval") & nzchar(lines)]
attr(lines, "interval") <- interval

failed <- inherits(value, "try-error")
saveRDS(
  list(
    name = sub("\\.R$", "", basename(template)),
    wall = wall,
    failed = failed,
    err = if (failed) conditionMessage(attr(value, "condition")) else NA_character_,
    stacks = lines,
    interval = interval
  ),
  outfile
)
cat(sprintf("%-10s %6.2fs %s\n", basename(template), wall, if (failed) "FAILED" else "ok"))
