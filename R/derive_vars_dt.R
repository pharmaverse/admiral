#' Derive/Impute a Date from a Character Date
#'
#' Derive a date (`*DT`) from a character date (`--DTC`).
#' The date can be imputed (see `date_imputation` argument)
#' and the date imputation flag (`*DTF`) can be added.
#'
#' In `{admiral}` we don't allow users to pick any single part of the date/time to
#' impute, we only enable to impute up to a highest level, i.e. you couldn't
#' choose to say impute months, but not days.
#'
#' @param dataset
#' `r roxygen_param_dataset(expected_vars = c("dtc"))`
#'
#' @permitted [dataset]
#'
#' @param new_vars_prefix Prefix used for the output variable(s).
#'
#'   A character scalar is expected. For the date variable (`*DT`) is appended to
#'   the specified prefix and for the date imputation flag (`*DTF`), i.e., for
#'   `new_vars_prefix = "AST"` the variables `ASTDT` and `ASTDTF` are created.
#'
#' @permitted [char_scalar]
#'
#' @param flag_imputation Whether the date imputation flag must also be derived.
#'
#'   If `"auto"` is specified and `highest_imputation` argument is not `"n"`,
#'   then date imputation flag is derived.
#'
#'   If `"date"` is specified, then date imputation flag is derived.
#'
#'   If `"none"` is specified, then no date imputation flag is derived.
#'
#'  Please note that CDISC requirements dictate the need for a date imputation
#'  flag if any imputation is performed, so `flag_imputation = "none"` should
#'  only be used if the imputed variable is not part of the final ADaM dataset.
#'
#' @permitted [date_flag_imp]
#'
#' @inheritParams impute_dtc_dt
#'
#' @return
#' The input dataset with the date `*DT` (and the date imputation flag `*DTF`
#' if requested) added.
#'
#' @details
#' The presence of a `*DTF` variable is checked and if it already exists in the input dataset,
#' a warning is issued and `*DTF` will be overwritten.
#'
#' Additionally, the function can output a message, throw an error or issue a warning
#' (depending on the `check_date_type` argument) if a data issue or imputation
#' rules cause an invalid date (e.g. `"2020-02-31"`) to be generated. In
#' this case, the user should fix the data issue or adjust the imputation rules. It is
#' also possible to specify `check_date_type = "none"` to silently ignore any issues.
#' Note that any invalid dates will be always returned as `NA`.
#'
#' @seealso `vignette("imputation")`
#'
#' @family der_date_time
#'
#' @keywords der_gen der_date_time
#'
#' @export
#'
#' @examplesx
#'
#' @caption Derive a date variable without imputation
#'
#' @info In this example, we derive `ASTDT` from `MHSTDTC` with no imputation
#' done for partial dates.
#' @code
#' library(tibble)
#' library(lubridate)
#'
#' mhdt <- tribble(
#'   ~MHSTDTC,
#'   "2019-07-18T15:25:40",
#'   "2019-07-18T15:25",
#'   "2019-07-18",
#'   "2019-02",
#'   "2019",
#'   "2019---07",
#'   ""
#' )
#'
#' derive_vars_dt(
#'   mhdt,
#'   new_vars_prefix = "AST",
#'   dtc = MHSTDTC
#' )
#'
#' @caption Impute partial dates (`highest_imputation`)
#' @info Imputation is requested by the `highest_imputation` argument. Here
#' `highest_imputation = "M"` for month imputation is used, i.e. the highest
#' imputation done on a partial date is up to the month. By default, missing date
#' components are imputed to the first day/month/year. A date imputation flag variable, `ASTDTF`,
#' is automatically created. The flag variable indicates if imputation was done
#' on the date.
#'
#' @code
#' derive_vars_dt(
#'   mhdt,
#'   new_vars_prefix = "AST",
#'   dtc = MHSTDTC,
#'   highest_imputation = "M",
#'   date_imputation = "first"
#' )
#'
#' @info It is also possible to just impute the day, with `highest_imputation = "D"`. Here
#' dates with just a missing day have it imputed to the 10th of the month. Note that in this
#' case care needs to be taken to ensure invalid dates are not created, e.g.
#' `date_imputation = "30"` would create an invalid date of `"2020-02-30"` when trying to impute
#' the day for `"2020-02"`.
#'
#' @code
#' derive_vars_dt(
#'   mhdt,
#'   new_vars_prefix = "AST",
#'   dtc = MHSTDTC,
#'   highest_imputation = "D",
#'   date_imputation = "10"
#' )
#'
#' @caption Impute to the last day/month (`date_imputation = "last"`)
#' @info In this example, we derive `ADT` impute partial dates to last day/month, i.e.
#' `date_imputation = "last"`.
#'
#' @code
#' qsdt <- tribble(
#'   ~QSDTC,
#'   "2019-07-18T15:25:40",
#'   "2019-07-18T15:25",
#'   "2019-07-18",
#'   "2019-02",
#'   "2019",
#'   "2019---07",
#'   ""
#' )
#'
#' derive_vars_dt(
#'   qsdt,
#'   new_vars_prefix = "A",
#'   dtc = QSDTC,
#'   highest_imputation = "M",
#'   date_imputation = "last"
#' )
#'
#' @caption Impute to the middle (`date_imputation = "mid"`) and suppress
#' imputation flag (`flag_imputation = "none"`)
#' @info In this example, we will derive `TRTSDT` with date imputation flag
#' (`*DTF`) suppressed. Since `date_imputation = "mid"`, partial date imputation
#'  will be set to June 30th for missing month and 15th for missing day only.
#'  The `flag_imputation = "none"` call ensures no date imputation flag is
#'  created. In practice, as per CDISC requirements this option can only be
#'  selected if the imputed variable is not part of the final ADaM dataset.
#'
#' @code
#'
#' exdt <- tribble(
#'   ~EXSTDTC,
#'   "2019-07-18T15:25:40",
#'   "2019-07-18T15:25",
#'   "2019-07-18",
#'   "2019-02",
#'   "2019",
#'   "2019---07",
#'   ""
#' )
#' derive_vars_dt(
#'   exdt,
#'   new_vars_prefix = "TRTS",
#'   dtc = EXSTDTC,
#'   highest_imputation = "M",
#'   date_imputation = "mid",
#'   flag_imputation = "none"
#' )
#'
#' @caption Impute to a specific date (`date_imputation = "04-06"`)
#' @info In this example, we derive `ASTDT` with specific date imputation, i.e.
#' `date_imputation = "04-06"`. Note that day portion, `"-06"`, is used in the
#' imputation of the record with `"2019-02"`.
#'
#' @code
#' derive_vars_dt(
#'   mhdt,
#'   new_vars_prefix = "AST",
#'   dtc = MHSTDTC,
#'   highest_imputation = "M",
#'   date_imputation = "04-06"
#' )
#'
#' @caption Applying a lower boundary to date imputation with (`min_dates`)
#' @info In this example, we derive `ASTDT` where `AESTDTC` is all partial dates in
#' need of imputation. Using `min_dates = exprs(TRTSDTM)`, we are telling the function
#' to apply the treatment start date `(TRTSDTM)` as a lower boundary for imputation
#' via the `min_dates` argument.
#' This means:
#' - For partial dates that could potentially include `TRTSDTM` (case 1 & 2),
#' the imputed date is adjusted to `TRTSDTM`
#' - For partial dates that are entirely before `TRTSDTM` (case 3 & 4),
#' standard imputation rules apply without adjustment
#' - For partial dates that are entirely after `TRTSDTM` (case 5),
#' standard imputation rules apply
#'
#' @code
#' adae <- tribble(
#'   ~case, ~AESTDTC,  ~TRTSDTM,
#'   1,     "2020-12", ymd_hms("2020-12-06T12:12:12"),
#'   2,     "2020",    ymd_hms("2020-12-06T12:12:12"),
#'   3,     "2020-11", ymd_hms("2020-12-06T12:12:12"),
#'   4,     "2020-01", ymd_hms("2020-12-06T12:12:12"),
#'   5,     "2021-01", ymd_hms("2020-12-06T12:12:12")
#' )
#'
#' derive_vars_dt(
#'   adae,
#'   dtc = AESTDTC,
#'   new_vars_prefix = "AST",
#'   highest_imputation = "M",
#'   date_imputation = "first",
#'   min_dates = exprs(TRTSDTM)
#' )
#'
#' @caption Restricting the range for `min_dates` (`max_dates_strict`)
#' @info As in the previous example, we derive `ASTDT` from `AESTDTC`. Here we
#' additionally consider `AENDT` to determine if the potential start dates
#' include `TRTSDTM`.
#'
#' - For partial dates that could potentially include `TRTSDTM` and where
#'   `AENDT` is at or after `TRTSDTM` (case 1), the imputed date is adjusted to
#'   `TRTSDTM`.
#' - For partial dates that could potentially include `TRTSDTM` but `AENDT` is
#'   before `TRTSDTM` (case 2), standard imputation rules apply without
#'   adjustment.
#'
#' @code
#' adae <- tribble(
#'   ~case, ~AESTDTC,  ~AENDT,            ~TRTSDTM,
#'   1,     "2020-12", ymd("2020-12-12"), ymd_hms("2020-12-06T12:12:12"),
#'   2,     "2020",    ymd("2020-11-11"), ymd_hms("2020-12-06T12:12:12"),
#'   3,     "2020-11", ymd("2020-11-03"), ymd_hms("2020-12-06T12:12:12"),
#'   4,     "2020-01", ymd("2020-01-04"), ymd_hms("2020-12-06T12:12:12"),
#'   5,     "2021-01", ymd("2021-01-17"), ymd_hms("2020-12-06T12:12:12")
#' )
#'
#' derive_vars_dt(
#'   adae,
#'   dtc = AESTDTC,
#'   new_vars_prefix = "AST",
#'   highest_imputation = "M",
#'   date_imputation = "first",
#'   min_dates = exprs(TRTSDTM),
#'   max_dates_strict = exprs(AENDT)
#' )
#'
#' @caption Applying an upper boundary to date imputation with (`max_dates`)
#' @info In this example, we derive `ASTDT` where `AESTDTC` is all partial dates in
#' need of imputation. Using `max_dates = exprs(TRTEDTM)`, we are telling the function
#' to apply the treatment end date `(TRTEDTM)` as an upper boundary for imputation
#' via the `max_dates` argument.
#' This means:
#' - For partial dates that could potentially include `TRTEDTM` (case 1 & 2),
#' the imputed date is adjusted to `TRTEDTM`
#' - For partial dates that are entirely before `TRTEDTM` (case 3 & 4),
#' standard imputation rules apply without adjustment
#' - For partial dates that are entirely after `TRTEDTM` (case 5),
#' standard imputation rules apply
#'
#' @code
#' adae <- tribble(
#'   ~case, ~AESTDTC,  ~TRTEDTM,
#'   1,     "2020-12", ymd_hms("2020-12-20T23:59:59"),
#'   2,     "2020",    ymd_hms("2020-12-20T23:59:59"),
#'   3,     "2020-11", ymd_hms("2020-12-20T23:59:59"),
#'   4,     "2020-01", ymd_hms("2020-12-20T23:59:59"),
#'   5,     "2021-01", ymd_hms("2020-12-20T23:59:59")
#' )
#'
#' derive_vars_dt(
#'   adae,
#'   dtc = AESTDTC,
#'   new_vars_prefix = "AST",
#'   highest_imputation = "M",
#'   date_imputation = "last",
#'   max_dates = exprs(TRTEDTM)
#' )
#'
#' @caption Preserve lower components if higher ones were imputed (`preserve`)
#' @info The `preserve` argument can be used to "preserve" information from the partial dates.
#' For example, `"2019---07"`, will be displayed as `"2019-06-07"` rather than
#' `"2019-06-30"` with `preserve = TRUE` and `date_imputation = "mid"` .
#'
#' @code
#' derive_vars_dt(
#'   mhdt,
#'   new_vars_prefix = "AST",
#'   dtc = MHSTDTC,
#'   highest_imputation = "M",
#'   date_imputation = "mid",
#'   preserve = TRUE
#' )
#' @caption Handle invalid dates with a warning (`check_date_type`)
#' @info By default, if imputation causes an invalid date (e.g. day 30 in
#' February), an error is thrown. Setting `check_date_type = "warning"`, `"message"` or
#' `"none"` issues a warning, message or nothing at all instead, and returns `NA` for
#' the invalid date(s), allowing execution to continue. This can be useful for
#' exploratory work or if a  temporary data issue needs to be ignored during
#' development.
#'
#' @code [expected_cnds = "warning"]
#' mhdt2 <- tribble(
#'   ~MHSTDTC,
#'   "2019-01",
#'   "2019-02",
#'   "2019-01-29"
#' )
#'
#' derive_vars_dt(
#'   mhdt2,
#'   new_vars_prefix = "AST",
#'   dtc = MHSTDTC,
#'   highest_imputation = "D",
#'   date_imputation = "30",
#'   check_date_type = "warning"
#' )
#'
#' @caption Further examples
#' @info Further example usages of this function can be found in the
#'   `vignette("imputation")`.
derive_vars_dt <- function(dataset,
                           new_vars_prefix,
                           dtc,
                           highest_imputation = "n",
                           date_imputation = "first",
                           flag_imputation = "auto",
                           min_dates = NULL,
                           min_dates_strict = NULL,
                           max_dates = NULL,
                           max_dates_strict = NULL,
                           preserve = FALSE,
                           check_date_type = "error") {
  # keep the input to restore its metadata at the end
  dataset_orig <- dataset
  # check and quote arguments
  dtc <- assert_symbol(enexpr(dtc))
  assert_data_frame(dataset, required_vars = exprs(!!dtc))

  assert_character_scalar(new_vars_prefix)

  flag_imputation <- assert_character_scalar(
    flag_imputation,
    values = c("auto", "date", "none"),
    case_sensitive = FALSE
  )

  # the `assert_highest_imputation` function is stored in `derive_vars_dt_dtm_utils.R`
  assert_highest_imputation(
    highest_imputation = highest_imputation,
    highest_imputation_values = c("Y", "M", "D", "n"),
    date_imputation = date_imputation,
    min_dates = min_dates,
    min_dates_strict = min_dates_strict,
    max_dates = max_dates,
    max_dates_strict = max_dates_strict
  )

  # output varname
  dt <- paste0(new_vars_prefix, "DT")
  warn_if_vars_exist(dataset, dt)

  # derive *DT var
  dataset <- dataset %>%
    mutate(
      !!sym(dt) := convert_dtc_to_dt(
        dtc = !!dtc,
        highest_imputation = highest_imputation,
        date_imputation = date_imputation,
        min_dates = lapply(min_dates, eval_tidy, data = as_data_mask(.)),
        min_dates_strict = lapply(min_dates_strict, eval_tidy, data = as_data_mask(.)),
        max_dates = lapply(max_dates, eval_tidy, data = as_data_mask(.)),
        max_dates_strict = lapply(max_dates_strict, eval_tidy, data = as_data_mask(.)),
        preserve = preserve,
        check_date_type = check_date_type
      )
    )

  # derive DTF
  if (flag_imputation == "date" ||
    flag_imputation == "auto" && highest_imputation != "n") {
    # add *DTF if not there already
    dtf <- paste0(new_vars_prefix, "DTF")
    dtf_exist <- dtf %in% colnames(dataset)
    if (!dtf_exist) {
      dataset <- dataset %>%
        mutate(!!sym(dtf) := compute_dtf(dtc = !!dtc, dt = !!sym(dt)))
    } else {
      msg <- sprintf(
        "The %s variable is already present in the input dataset and will not be re-derived.",
        dtf
      )
      inform(msg)
    }
  }

  new_admiral_df(dataset, metadata_from = dataset_orig)
}

#' Convert a Date Character Vector into a Date Object
#'
#' Convert a date character vector (usually `--DTC`) into a Date vector (usually `*DT`).
#'
#' @param dtc The --DTC date to convert.
#'
#' @permitted [date_chr_vector]
#'
#' @inheritParams impute_dtc_dt
#'
#' @details This is a vector-oriented helper and is not usually called directly on a data
#' frame with `%>%`.
#'
#' Additionally, the function can output a message, throw an error or issue a warning
#' (depending on the `check_date_type` argument) if a data issue or imputation
#' rules cause an invalid date (e.g. `"2020-02-31"`) to be generated. In
#' this case, the user should fix the data issue or adjust the imputation rules. It is
#' also possible to specify `check_date_type = "none"` to silently ignore any issues.
#' Note that any invalid dates will be always returned as `NA`.
#'
#' @return a date object
#'
#' @family com_date_time
#'
#' @keywords com_date_time
#'
#' @export
#'
#' @examples
#' convert_dtc_to_dt("2019-07-18")
#' convert_dtc_to_dt("2019-07")
convert_dtc_to_dt <- function(dtc,
                              highest_imputation = "n",
                              date_imputation = "first",
                              min_dates = NULL,
                              min_dates_strict = NULL,
                              max_dates = NULL,
                              max_dates_strict = NULL,
                              preserve = FALSE,
                              check_date_type = "error") {
  assert_character_vector(dtc)
  warn_if_invalid_dtc(dtc, is_valid_dtc(dtc))


  imputed_dtc <- impute_dtc_dt(
    dtc = dtc,
    highest_imputation = highest_imputation,
    date_imputation = date_imputation,
    min_dates = min_dates,
    min_dates_strict = min_dates_strict,
    max_dates = max_dates,
    max_dates_strict = max_dates_strict,
    preserve = preserve,
    check_date_type = check_date_type
  )
  imputed_dtc <- if_else(
    str_starts(imputed_dtc, "(0000|9999)") | imputed_dtc %in% c("0000-01-01", "9999-12-31"), # nolint
    NA_character_,
    imputed_dtc
  )
  ymd(imputed_dtc)
}

#' Impute Partial Date Portion of a `--DTC` Variable
#'
#' Imputation partial date portion of a `--DTC` variable based on user input.
#'
#' @param dtc The `--DTC` date to impute
#'
#'   A character date is expected in a format like `yyyy-mm-dd` or
#'   `yyyy-mm-ddThh:mm:ss`. Trailing components can be omitted and `-` is a
#'   valid "missing" value for any component.
#'
#' @permitted [date_chr]
#'
#' @param highest_imputation Highest imputation level
#'
#'   The `highest_imputation` argument controls which components of the `--DTC`
#'   value are imputed if they are missing. All components up to the specified
#'   level are imputed.
#'
#'   If a component at a higher level than the highest imputation level is
#'   missing, `NA` is returned. For example, for `highest_imputation = "D"`
#'   `"2020"` results in `NA` because the month is missing.
#'
#'   If `"n"` (none, lowest level) is specified no imputation is performed, i.e.,
#'   if any component is missing, `NA` is returned.
#'
#'   If `"Y"` (year, highest level) is specified, `date_imputation` must be `"first"` or `"last"`
#'   and `min_dates` or `max_dates` must be specified respectively. Otherwise,
#'   an error is thrown.
#'
#' @permitted [date_high_imp]
#'
#' @param date_imputation The value to impute the day/month when a datepart is
#'   missing.
#'
#'   A character value is expected.
#'   - The`"first"` and `"last"` keywords allow imputation to the first/last
#'     day/month. They can also be used to impute the year if used in conjunction
#'     with the `min_dates` or `max_dates` arguments. Some examples of this are available
# nolint start
#'     [here](https://pharmaverse.github.io/admiral/cran-release/articles/imputation.html#minimummaximum-dates).
# nolint end
#'   - When `highest_imputation` is `"M"` or `"D"`, the `"mid"` keyword can also be
#'     specified to impute missing components to the middle of the possible range:
#'       - If both month and day are missing, they are imputed as `"06-30"`
#'        (middle of the year).
#'       - If only day is missing, it is imputed as `"15"` (middle of the month).
#'   - `"<dd>"` can be specified only if `highest_imputation = "D"`. Missing days are
#'     imputed by the specified day, e.g. `"10"` for the 10th day of the month.
#'     The specified day should be valid for all months as otherwise an error might be
#'     issued. For example, `date_imputation = "30"` results in an invalid date of
#'     "2024-02-30" for the partial date "2024-02".
#'    - `"<mm>-<dd>"` can be specified only if `highest_imputation` is `"M"`,  e.g. `"06-15"`
#'      for the 15th of June.
#'
#' @permitted [date_imp]
#'
#' @param min_dates Minimum dates
#'
#' A list of dates is expected. It is ensured that the imputed date is not
#' before any of the specified dates, e.g., that the imputed adverse event start
#' date is not before the first treatment date. Only dates which are in the
#' range of possible dates of the `dtc` value are considered. The possible dates
#' are defined by the missing parts of the `dtc` date (see example below). This
#' ensures that the non-missing parts of the `dtc` date are not changed.
#' A date or date-time object is expected.
#' For example
#'
#' ```{r echo=TRUE, eval=TRUE}
#' library(lubridate, warn.conflicts = FALSE)
#' impute_dtc_dt(
#'   "2020-11",
#'   min_dates = list(
#'    ymd("2020-12-06"),
#'    ymd("2020-11-11")
#'   ),
#'   highest_imputation = "M"
#' )
#' ```
#'
#' returns `"2020-11-11"` because the possible dates for `"2020-11"` range from
#' `"2020-11-01"` to `"2020-11-30"`. Therefore `"2020-12-06"` is ignored.
#' Returning `"2020-12-06"` would have changed the month although it is not
#' missing (in the `dtc` date).
#'
#' @permitted [date_list]
#'
#' @param min_dates_strict Minimum dates (strict)
#'
#' The argument works like the `min_dates` argument but it affects the behavior
#' of the `min_dates` and `max_dates` arguments. The range that is used to
#' determine which of the `min_dates` and `max_dates` are considered is
#' restricted by the dates specified for `min_dates_strict` (see example below
#' and the example in the "Avoid Imputed Dates Before a Particular Date" section
#' in `vignette("imputation")`).
#'
#' This argument is useful if the `max_dates` argument is used and there are
#' strict restrictions on the imputed date, like the event start date when the
#' event end date is imputed.
#'
#' For example
#' ```{r echo=TRUE, eval=TRUE}
#' library(lubridate)
#' impute_dtc_dt(
#'   c("2020-11", "2020-11"),
#'   min_dates_strict = list(
#'    c(ymd("2020-11-24"), ymd("2020-11-11"))
#'   ),
#'   max_dates = list(
#'     c(ymd("2020-11-22"), ymd("2020-11-22"))
#'   ),
#'   highest_imputation = "M",
#'   date_imputation = "last"
#' )
#' ```
#' returns `"2020-11-30"`. The possible dates for `"2020-11"` range from
#' `"2020-11-01"` to `"2020-11-30"`.
#'
#' For the first element, the `min_dates_strict` argument restricts this range
#' to `"2020-11-24"` to `"2020-11-30"`. Therefore `"2020-11-22"` (from the
#' `max_dates` argument) is ignored as it is not within the restricted range.
#'
#' For the second element, the `min_dates_strict` argument restricts this range
#' to `"2020-11-11"` to `"2020-11-30"`. In this case `"2020-11-22"` (from the
#' `max_dates` argument) is within the restricted range and is considered.
#'
#' @permitted [date_list]
#'
#' @param max_dates Maximum dates
#'
#' A list of dates is expected. It is ensured that the imputed date is not after
#' any of the specified dates, e.g., that the imputed date is not after the data
#' cut off date. Only dates which are in the range of possible dates are
#' considered. A date or date-time object is expected.
#'
#' @permitted [date_list]
#'
#' @param max_dates_strict Maximum dates (strict)
#'
#' The argument works like the `max_dates` argument but it affects the behavior
#' of the `min_dates` and `max_dates` arguments. The range that is used to
#' determine which of the `min_dates` and `max_dates` are considered is
#' restricted by the dates specified for `max_dates_strict` (see example below).
#'
#' This argument is useful if the `min_dates` argument is used and there are
#' strict restrictions on the imputed date, like date of death or the event end
#' date when the event start date is imputed.
#'
#' For example
#' ```{r echo=TRUE, eval=TRUE}
#' library(lubridate)
#' impute_dtc_dt(
#'   c("2020-11", "2020-11"),
#'   max_dates_strict = list(
#'    c(ymd("2020-11-24"), ymd("2020-11-11"))
#'   ),
#'   min_dates = list(
#'     c(ymd("2020-11-22"), ymd("2020-11-22"))
#'   ),
#'   highest_imputation = "M",
#'   date_imputation = "first"
#' )
#' ```
#' returns (`"2020-11-22"`, `"2020-11-01"`). The possible dates for `"2020-11"`
#' range from `"2020-11-01"` to `"2020-11-30"`.
#'
#' For the first element, the `max_dates_strict` argument restricts this range
#' to `"2020-11-01"` to `"2020-11-24"`. The date `"2020-11-22"` (from the
#' `min_dates` argument) is within the restricted range and is therefore
#' considered.
#'
#' For the second element, the `max_dates_strict` argument restricts this range
#' to `"2020-11-01"` to `"2020-11-11"`. In this case `"2020-11-22"` (from the
#' `max_dates` argument) is outside the restricted range and thus it is ignored.
#'
#' @permitted [date_list]
#'
#' @param preserve Preserve day if month is missing and day is present
#'
#' For example `"2019---07"` would return `"2019-06-07` if `preserve = TRUE`
#' (and `date_imputation = "MID"`).
#'
#' @permitted [boolean]
#'
#' @param check_date_type Check if any invalid dates are detected?
#'
#' If any invalid dates are detected, either due to a data issue or as a result of
#' incorrect imputation, `check_date_type` controls whether an error is thrown or
#' a warning is issued. If the latter, the function returns `NA`.
#'
#' @permitted [msg_type]
#'
#' @details
#'
#' This is a vector-oriented helper and is not usually called directly on a data
#' frame with `%>%`.
#'
#' Additionally, the function can output a message, throw an error or issue a warning
#' (depending on the `check_date_type` argument) if a data issue or imputation
#' rules cause an invalid date (e.g. `"2020-02-31"`) to be generated. In
#' this case, the user should fix the data issue or adjust the imputation rules. It is
#' also possible to specify `check_date_type = "none"` to silently ignore any issues.
#' Note that any invalid dates will be always returned as `NA`.
#'
#' @return A character vector
#'
#'
#' @family com_date_time
#'
#' @keywords com_date_time
#'
#' @export
#'
#' @examples
#' library(lubridate)
#'
#' dates <- c(
#'   "2019-07-18T15:25:40",
#'   "2019-07-18T15:25",
#'   "2019-07-18T15",
#'   "2019-07-18",
#'   "2019-02",
#'   "2019",
#'   "2019",
#'   "2019---07",
#'   ""
#' )
#'
#' # No date imputation (highest_imputation defaulted to "n")
#' impute_dtc_dt(dtc = dates)
#'
#' # Impute to first day/month if date is partial
#' impute_dtc_dt(
#'   dtc = dates,
#'   highest_imputation = "M"
#' )
#' # Same as above
#' impute_dtc_dt(
#'   dtc = dates,
#'   highest_imputation = "M",
#'   date_imputation = "01-01"
#' )
#'
#' # Impute to last day/month if date is partial
#' impute_dtc_dt(
#'   dtc = dates,
#'   highest_imputation = "M",
#'   date_imputation = "last",
#' )
#'
#' # Impute to mid day/month if date is partial
#' impute_dtc_dt(
#'   dtc = dates,
#'   highest_imputation = "M",
#'   date_imputation = "mid"
#' )
#'
#' # Impute to a given day of the month if only day is missing
#' impute_dtc_dt(
#'   dtc = dates,
#'   highest_imputation = "D",
#'   date_imputation = "10"
#' )
#'
#' # Impute a date and ensure that the imputed date is not before a list of
#' # minimum dates
#' impute_dtc_dt(
#'   "2020-12",
#'   min_dates = list(
#'     ymd("2020-12-06"),
#'     ymd("2020-11-11")
#'   ),
#'   highest_imputation = "M"
#' )
#'
#' # Impute completely missing dates (only possible if min_dates or max_dates is specified)
#' impute_dtc_dt(
#'   c("2020-12", NA_character_),
#'   min_dates = list(
#'     ymd("2020-12-06", "2020-01-01"),
#'     ymd("2020-11-11", NA)
#'   ),
#'   highest_imputation = "Y"
#' )
#'
#' # Control error vs warning behavior for invalid dates
#' # By default (check_date_type = "error"), imputing day 30 for February raises an error
#' # Setting check_date_type = "warning" returns NA with a warning instead
#' impute_dtc_dt(
#'   "2020-02",
#'   highest_imputation = "D",
#'   date_imputation = "30",
#'   check_date_type = "warning"
#' )
impute_dtc_dt <- function(dtc,
                          highest_imputation = "n",
                          date_imputation = "first",
                          min_dates = NULL,
                          min_dates_strict = NULL,
                          max_dates = NULL,
                          max_dates_strict = NULL,
                          preserve = FALSE,
                          check_date_type = "error") {
  # Check arguments ----
  assert_character_vector(dtc)
  valid_dtc <- is_valid_dtc(dtc)
  warn_if_invalid_dtc(dtc, valid_dtc)
  imputation_levels <- c(
    none = "n",
    day = "D",
    month = "M",
    year = "Y"
  )

  assert_dates_strict(
    min_dates_strict = min_dates_strict,
    max_dates_strict = max_dates_strict
  )

  assert_highest_imputation(
    highest_imputation = highest_imputation,
    highest_imputation_values = imputation_levels,
    date_imputation = date_imputation,
    min_dates = min_dates,
    min_dates_strict = min_dates_strict,
    max_dates = max_dates,
    max_dates_strict = max_dates_strict
  )

  highest_imputation <- dt_level(highest_imputation)

  assert_logical_scalar(preserve)

  # the `assert_date_imputation` function is stored in `derive_vars_dt_dtm_utils.R`
  date_imputation <- assert_date_imputation(
    highest_imputation = highest_imputation,
    date_imputation = date_imputation
  )

  check_date_type <-
    assert_character_scalar(
      check_date_type,
      values = c("none", "message", "warning", "error"),
      case_sensitive = FALSE
    )

  if (length(dtc) == 0) {
    return(character(0))
  }

  # Parse partials
  partial <- get_partialdatetime(dtc, create_datetime = FALSE)
  components <- names(partial)

  # Handle preserve argument ----
  if (!preserve) {
    partial <- propagate_na_values(partial)
  }

  # Determine target components ----
  target <- get_imputation_targets(partial, date_imputation)

  for (c in components) {
    if (highest_imputation < dt_level(imputation_levels[[c]])) {
      target[[c]] <- "xx"
    }
  }

  # Impute ----
  imputed <- impute_date_time(partial, target)
  imputed_dtc <- format_imputed_dtc(imputed)

  if (date_imputation == "last") {
    imputed_dtc <- adjust_last_day_imputation(imputed_dtc, partial)
  }

  # Check if any dates (raw or following imputation) are invalid ----
  is_valid <- is_valid_dtc(imputed_dtc, check_dtc = TRUE)
  if (!all(is_valid)) {
    invalid_indices <- which(!is_valid)

    if (check_date_type != "none") {
      invalid_raw <- dtc[invalid_indices]
      invalid_imputed <- imputed_dtc[invalid_indices]
      dedup <- !duplicated(paste(invalid_raw, invalid_imputed))
      invalid_raw <- invalid_raw[dedup]
      invalid_imputed <- invalid_imputed[dedup]
      n_invalid <- length(invalid_raw)

      invalid_bullets <- setNames(
        paste0("Raw date ", invalid_raw, ", final date ", invalid_imputed, "."),
        rep("*", n_invalid)
      )

      cli_function <- switch(check_date_type,
        message = cli_inform,
        warning = cli_warn,
        error = cli_abort
      )

      cli_function(c(
        paste0(
          "{n_invalid} date{?s} {?is/are} invalid, possibly due to a data issue or as a result of ",
          "imputation. Please review the function arguments and/or your data and correct your ",
          "selection. See the problematic date{?s} below, where the raw date is what is passed to ",
          "the function and the final date is the result of any imputation:"
        ),
        invalid_bullets,
        "i" = paste0(
          "You can control whether this is a message/warning/error, or switch ",
          "it off entirely, through the {.arg check_date_type} argument."
        )
      ))
    }

    # Set any invalid dates to NA
    imputed_dtc[invalid_indices] <- NA_character_
  }

  # Handle min_dates and max_dates argument ----
  restricted <- restrict_imputed_dtc_dt(
    dtc,
    imputed_dtc = imputed_dtc,
    min_dates = min_dates,
    min_dates_strict = min_dates_strict,
    max_dates = max_dates,
    max_dates_strict = max_dates_strict
  )

  restricted
}

#' Restrict Imputed `--DTC` date to Minimum/Maximum Dates
#'
#' @param imputed_dtc The imputed `--DTC` date
#'
#' @inheritParams impute_dtc_dt
#'
#' @returns
#'   - The last of the minimum dates (`min_dates` and `min_dates_strict`) which
#'    are in the range of the partial `--DTC` date (`dtc`)
#'   - The first of the maximum dates (`max_dates` and `max_dates_strict`) which
#'    are in the range of the partial `--DTC` date (`dtc`)
#'   - `imputed_dtc` if the partial `--DTC` date (`dtc`) is not in range of any of
#'   the minimum or maximum dates.
#'
#' @family utils_impute
#'
#' @keywords internal
#'
#' @seealso [impute_dtc_dtm()], [impute_dtc_dt()]
restrict_imputed_dtc_dt <- function(dtc,
                                    imputed_dtc,
                                    min_dates,
                                    min_dates_strict,
                                    max_dates,
                                    max_dates_strict) {
  any_mindate <- !((is.null(min_dates) || length(min_dates) == 0) &&
    (is.null(min_dates_strict) || length(min_dates_strict) == 0))
  any_maxdate <- !((is.null(max_dates) || length(max_dates) == 0) &&
    (is.null(max_dates_strict) || length(max_dates_strict) == 0))
  if (any_mindate || any_maxdate) {
    # determine range of possible dates
    dtc_range <-
      get_dt_dtm_range(
        dtc,
        lower_bounds = min_dates_strict,
        upper_bounds = max_dates_strict,
        create_datetime = FALSE
      )
    min_dtc <- dtc_range[["lower"]]
    max_dtc <- dtc_range[["upper"]]
  }
  if (any_mindate) {
    all_min_dates <- c(min_dates, min_dates_strict)
    if (length(unique(c(length(imputed_dtc), lengths(all_min_dates)))) != 1) {
      cli_abort(paste(
        "Length of {.arg min_dates} or {.arg min_dates_strict} does not match",
        "length of dates to be imputed."
      ))
    }
    # for each minimum date within the range ensure that the imputed date is not
    # before it
    for (min_date in all_min_dates) {
      assert_date_vector(min_date)
      min_date_iso <- strftime(min_date, format = "%Y-%m-%d", tz = "UTC")
      imputed_dtc <- if_else(
        min_dtc <= min_date_iso & min_date_iso <= max_dtc,
        pmax(imputed_dtc, min_date_iso),
        imputed_dtc,
        missing = imputed_dtc
      )
    }
  }
  if (any_maxdate) {
    all_max_dates <- c(max_dates, max_dates_strict)
    if (length(unique(c(length(imputed_dtc), lengths(all_max_dates)))) != 1) {
      cli_abort(paste(
        "Length of {.arg max_dates} or {.arg max_dates_strict} does not match",
        "length of dates to be imputed."
      ))
    }
    # for each maximum date within the range ensure that the imputed date is not
    # after it
    for (max_date in all_max_dates) {
      assert_date_vector(max_date)
      max_date_iso <- strftime(max_date, format = "%Y-%m-%d", tz = "UTC")
      imputed_dtc <- if_else(
        min_dtc <= max_date_iso & max_date_iso <= max_dtc,
        pmin(imputed_dtc, max_date_iso),
        imputed_dtc,
        missing = imputed_dtc
      )
    }
  }
  imputed_dtc
}

#' Derive the Date Imputation Flag
#'
#' Derive the date imputation flag (`*DTF`) comparing a date character vector
#' (`--DTC`) with a Date vector (`*DT`).
#'
#' @param dtc The date character vector (`--DTC`).
#'
#'   A character date is expected in a format like `yyyy-mm-ddThh:mm:ss` (partial or complete).
#'
#' @param dt The  Date vector to compare.
#'
#'   A date object is expected.
#'
#' @details This is a vector-oriented helper and is not usually called directly on a data
#'   frame with `%>%`.
#'
#' @return The date imputation flag (`*DTF`) (character value of `"D"`, `"M"` , `"Y"` or `NA`)
#'
#'
#' @family com_date_time
#'
#' @keywords com_date_time
#'
#' @export
#'
#' @examples
#' compute_dtf(dtc = "2019-07", dt = as.Date("2019-07-18"))
#' compute_dtf(dtc = "2019", dt = as.Date("2019-07-18"))
#' compute_dtf(dtc = "--06-01T00:00", dt = as.Date("2022-06-01"))
#' compute_dtf(dtc = "2022-06--T00:00", dt = as.Date("2022-06-01"))
#' compute_dtf(dtc = "2022---01T00:00", dt = as.Date("2022-06-01"))
#' compute_dtf(dtc = "2022----T00:00", dt = as.Date("2022-06-01"))
compute_dtf <- function(dtc, dt) {
  assert_character_vector(dtc)
  assert_date_vector(dt)

  is_na <- is.na(dt)
  n_chr <- nchar(dtc)
  valid_dtc <- is_valid_dtc(dtc)
  warn_if_invalid_dtc(dtc, valid_dtc)

  # Find date portion
  date_portion <- if_else(
    str_detect(dtc, "T"),
    gsub("T", "", substr(dtc, 1, str_locate(dtc, "T")[, 1])),
    substr(dtc, 1, 10)
  )
  n_chr_date_portion <- nchar(date_portion)

  # Location of the first instance of the double hyphen to determine if its month/day imputation
  location_of_double_hyphen <- str_locate(date_portion, "--")[, 1]

  case_when(
    (!is_na & n_chr >= 10 & n_chr_date_portion == 10 & valid_dtc) | is_na | !valid_dtc ~ NA_character_, # nolint
    n_chr_date_portion < 4 | is.na(dtc) ~ "Y",
    n_chr_date_portion < 10 & location_of_double_hyphen == 1 ~ "Y", # dates like "--07-07"
    n_chr_date_portion == 4 ~ "M",
    n_chr_date_portion < 10 & location_of_double_hyphen == 5 ~ "M", # dates like "2019---07"
    n_chr_date_portion == 7 ~ "D",
    n_chr_date_portion < 10 & location_of_double_hyphen == 8 ~ "D", # dates like "2019-07--"
  )
}
