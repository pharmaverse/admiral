# Prototype performance patches for admiral (issue #3157).
#
#   source("speed-testing/R/patches.R"); apply_patches()
#
# Each patch rebinds ONE function inside the loaded admiral (or admiraldev)
# namespace. Nothing under R/ is touched - this is a measurement device, not a
# proposed diff, although each patch is written so that it could be lifted
# into the package more or less verbatim.
#
# Equivalence of every patch against the unpatched function is verified by
# speed-testing/05_patch_experiments.R (column `identical_output`).

suppressPackageStartupMessages({
  library(admiral)
  library(admiraldev)
  library(dplyr)
  library(rlang)
  library(vctrs)
  library(lubridate)
  library(purrr)
})

ns <- asNamespace("admiral")

# assignInNamespace() alone is not enough: a caller in the global environment
# resolves an exported function through the attached "package:admiral"
# environment, which keeps its own binding. Rebind both.
inject <- function(name, value) {
  environment(value) <- environment(value) %||% ns
  assignInNamespace(name, value, ns = "admiral")
  penv <- tryCatch(as.environment("package:admiral"), error = function(e) NULL)
  if (!is.null(penv) && exists(name, envir = penv, inherits = FALSE)) {
    unlockBinding(name, penv)
    assign(name, value, envir = penv)
    lockBinding(name, penv)
  }
  invisible(NULL)
}

orig <- list(
  extract_duplicate_records = ns$extract_duplicate_records,
  compute_tmf = ns$compute_tmf,
  get_joined_sub_data = ns$get_joined_sub_data
)
orig_filter_extreme <- ns$filter_extreme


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


restore_patches <- function() {
  for (nm in names(orig)) inject(nm, orig[[nm]])
  for (nm in names(orig_dev)) assignInNamespace(nm, orig_dev[[nm]], ns = "admiraldev")
  inject("filter_extreme", orig_filter_extreme)
}

#' Apply all five prototype patches.
apply_patches <- function(which = 1:5) {
  fns <- list(patch1, patch2, patch3, patch4, patch5)
  for (i in which) fns[[i]]()
  invisible(TRUE)
}
