# Shared helpers for the admiral speed-testing suite (issue #3157).
#
# Nothing here is part of the package; it is a standalone, re-runnable
# benchmarking harness. Source this file from any of the numbered scripts.

suppressPackageStartupMessages({
  library(dplyr)
  library(rlang)
  library(tibble)
})

ST_ROOT <- normalizePath(file.path(dirname(sys.frame(1)$ofile %||% "."), ".."),
  mustWork = FALSE
)
if (!dir.exists(file.path(ST_ROOT, "results"))) {
  # fall back to being run from the package root
  ST_ROOT <- "speed-testing"
}
ST_RESULTS <- file.path(ST_ROOT, "results")
dir.create(ST_RESULTS, showWarnings = FALSE, recursive = TRUE)

st_write <- function(x, name) {
  path <- file.path(ST_RESULTS, paste0(name, ".csv"))
  utils::write.csv(x, path, row.names = FALSE)
  message("  -> wrote ", path, " (", nrow(x), " rows)")
  invisible(path)
}

# ---------------------------------------------------------------------------
# Timing
# ---------------------------------------------------------------------------

#' Time an expression, returning median elapsed seconds over `reps` runs.
timeit <- function(expr, reps = 5L, warmup = 1L) {
  expr <- substitute(expr)
  env <- parent.frame()
  for (i in seq_len(warmup)) eval(expr, env)
  t <- vapply(seq_len(reps), function(i) {
    gc(FALSE)
    unname(system.time(eval(expr, env))[["elapsed"]])
  }, numeric(1))
  list(median = stats::median(t), min = min(t), max = max(t), runs = t)
}

#' Convenience: a one-row tibble describing a timing
bench_row <- function(label, expr, reps = 5L, ...) {
  expr <- substitute(expr)
  env <- parent.frame()
  res <- eval(call("timeit", expr, reps), list(timeit = timeit), env)
  tibble(label = label, median_s = res$median, min_s = res$min, max_s = res$max, ...)
}

# ---------------------------------------------------------------------------
# Rprof-based attribution to admiral functions
# ---------------------------------------------------------------------------

#' Run `expr` under Rprof and return the raw sampled call stacks.
#'
#' @return character vector, one element per sample, frames separated by " ",
#'   innermost frame first (Rprof's native order).
prof_stacks <- function(expr, interval = 0.002, memory = FALSE) {
  expr <- substitute(expr)
  env <- parent.frame()
  tmp <- tempfile(fileext = ".Rprof")
  gc(FALSE)
  Rprof(tmp, interval = interval, memory.profiling = memory, line.profiling = FALSE)
  on.exit(Rprof(NULL), add = TRUE)
  value <- try(eval(expr, env), silent = TRUE)
  Rprof(NULL)
  lines <- readLines(tmp, warn = FALSE)
  unlink(tmp)
  # first line is the header "sample.interval=..."
  lines <- lines[!startsWith(lines, "sample.interval")]
  lines <- lines[nzchar(lines)]
  attr(lines, "interval") <- interval
  attr(lines, "value") <- value
  lines
}

#' Attribute profiler samples to admiral functions.
#'
#' total_s : seconds where the function appears anywhere on the stack
#' self_s  : seconds where it is the *innermost admiral function* on the stack
#'           (i.e. time spent in that function's own body + non-admiral callees)
#' Effective sample interval.
#'
#' Rprof asks the kernel for `interval` seconds but on Linux ITIMER_PROF only
#' fires on scheduler ticks (typically 10 ms), so the *requested* interval can
#' be a 5x underestimate. When we know the wall time of the profiled block we
#' calibrate against it; otherwise we fall back to the requested interval.
eff_interval <- function(stacks) {
  wall <- attr(stacks, "wall")
  req <- attr(stacks, "interval") %||% 0.01
  if (is.null(wall) || !length(stacks)) return(req)
  wall / length(stacks)
}

attribute_admiral <- function(stacks, api = admiral_api()) {
  interval <- eff_interval(stacks)
  frames <- strsplit(stacks, " ", fixed = TRUE)
  # Rprof writes innermost frame first; names are quoted
  frames <- lapply(frames, function(f) gsub("\"", "", f, fixed = TRUE))

  self <- vapply(frames, function(f) {
    hit <- f[f %in% api]
    if (length(hit) == 0L) NA_character_ else hit[[1L]]
  }, character(1))

  tot <- unlist(lapply(frames, function(f) unique(f[f %in% api])), use.names = FALSE)

  total_tab <- as.data.frame(table(fun = tot), stringsAsFactors = FALSE)
  self_tab <- as.data.frame(table(fun = self[!is.na(self)]), stringsAsFactors = FALSE)
  names(total_tab)[2] <- "n_total"
  names(self_tab)[2] <- "n_self"

  out <- merge(total_tab, self_tab, by = "fun", all = TRUE)
  out$n_total[is.na(out$n_total)] <- 0L
  out$n_self[is.na(out$n_self)] <- 0L
  out$total_s <- out$n_total * interval
  out$self_s <- out$n_self * interval
  out$samples <- length(frames)
  out$wall_s <- length(frames) * interval
  as_tibble(out[order(-out$self_s), c("fun", "self_s", "total_s", "wall_s")])
}

#' Attribute samples to *any* function (not just admiral) - useful for spotting
#' infrastructure hotspots such as assertions, cli, vctrs, dplyr internals.
attribute_all <- function(stacks, top = 40L) {
  interval <- eff_interval(stacks)
  frames <- strsplit(stacks, " ", fixed = TRUE)
  frames <- lapply(frames, function(f) gsub("\"", "", f, fixed = TRUE))
  self <- vapply(frames, function(f) if (length(f)) f[[1L]] else NA_character_, character(1))
  tot <- unlist(lapply(frames, unique), use.names = FALSE)
  t1 <- as.data.frame(table(fun = tot), stringsAsFactors = FALSE)
  names(t1)[2] <- "n_total"
  t2 <- as.data.frame(table(fun = self[!is.na(self)]), stringsAsFactors = FALSE)
  names(t2)[2] <- "n_self"
  out <- merge(t1, t2, by = "fun", all = TRUE)
  out[is.na(out)] <- 0L
  out$total_s <- out$n_total * interval
  out$self_s <- out$n_self * interval
  out <- out[order(-out$total_s), c("fun", "self_s", "total_s")]
  head(as_tibble(out), top)
}

#' All exported admiral functions (plus the notable internals we care about).
#'
#' Re-exports (`%>%`, `exprs()`, `desc()`) are dropped: they are not admiral
#' code, and because they sit *between* a derivation and its dplyr callees they
#' would otherwise steal the self-time of the function that called them.
admiral_api <- function() {
  exported <- getNamespaceExports("admiral")
  reexports <- c("%>%", "exprs", "desc", "vars", "negate_vars")
  internals <- c(
    "extract_duplicate_records", "signal_duplicate_records",
    "filter_joined_inner", "get_joined_source", "assert_one_to_one",
    "get_vars_query", "derive_vars_dt_dtm_utils"
  )
  setdiff(unique(c(exported, internals)), reexports)
}

# ---------------------------------------------------------------------------
# Data scaling
# ---------------------------------------------------------------------------

#' Replicate an SDTM/ADaM domain to `times` the number of subjects.
#'
#' USUBJID (and SUBJID, if present) are suffixed with the copy index so that the
#' result has `times * n_original` distinct subjects and `times * nrow` rows.
#' Everything else is left untouched, which keeps per-subject record counts,
#' date patterns and category distributions identical to the source data.
scale_subjects <- function(dat, times = 2L) {
  if (times <= 1L) return(dat)
  stopifnot("USUBJID" %in% names(dat))
  out <- vector("list", times)
  for (i in seq_len(times)) {
    d <- dat
    sfx <- sprintf("-R%02d", i)
    d$USUBJID <- paste0(d$USUBJID, sfx)
    if ("SUBJID" %in% names(d)) d$SUBJID <- paste0(d$SUBJID, sfx)
    out[[i]] <- d
  }
  dplyr::bind_rows(out)
}

#' Scale a named list of domains consistently (same subject suffixes across all).
scale_domains <- function(domains, times = 2L) {
  lapply(domains, scale_subjects, times = times)
}

# ---------------------------------------------------------------------------
# Misc
# ---------------------------------------------------------------------------

st_session_info <- function() {
  tibble(
    key = c("r_version", "platform", "admiral", "admiraldev", "dplyr", "data.table", "date"),
    value = c(
      R.version.string, R.version$platform,
      as.character(utils::packageVersion("admiral")),
      as.character(utils::packageVersion("admiraldev")),
      as.character(utils::packageVersion("dplyr")),
      tryCatch(as.character(utils::packageVersion("data.table")), error = function(e) NA_character_),
      as.character(Sys.Date())
    )
  )
}
