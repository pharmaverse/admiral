#' Derive a Time-to-Event Parameter
#'
#' Add a time-to-event parameter to the input dataset.
#'
#' @param dataset `r roxygen_param_dataset()`
#'
#'   `PARAMCD` is expected.
#'
#' @permitted [dataset]
#'
#' @param dataset_adsl ADSL input dataset
#'
#'   The variables specified for `start_date`, and
#'   `subject_keys` are expected.
#'
#' @permitted [dataset]
#'
#' @param source_datasets Source datasets
#'
#'   A named list of datasets is expected. The `dataset_name` field of
#'   `tte_source()` refers to the dataset provided in the list.
#'
#' @permitted [dataset_list]
#'
#' @param by_vars By variables
#'
#'   If the parameter is specified, separate time to event parameters are
#'   derived for each by group.
#'
#'   The by variables must be in at least one of the source datasets. Each
#'   source dataset must contain either all by variables or none of the by
#'   variables.
#'
#'   The by variables are not included in the output dataset.
#'
#'   `r roxygen_param_by_vars()`
#'
#' @permitted [var_list]
#'
#' @param start_date Time to event origin date
#'
#'   The variable `STARTDT` is set to the specified date. The value is taken
#'   from the ADSL dataset.
#'
#'   If the event or censoring date is before the origin date, `ADT` is set to
#'   the origin date.
#'
#' @permitted [date]
#'
#' @param end_dates Time to event end date(s)
#'
#'   A list of `censor_source()` objects is expected. Each date restricts the
#'   observation period for time-to-event analysis. For each subject the
#'   earliest date across all `end_dates` is used as the end date for that
#'   subject. The records defined by `event_conditions` and `censor_conditions`
#'   are restricted to dates before or equal to the selected end date.
#'
#'   This argument should be specified if there is more than one reason for
#'   stopping the observation of a subject, e.g., end of study, death, or
#'   intercurrent events like start of new drug. If there is only one reason for
#'   stopping the observation, it is sufficient to just include this as a
#'   censoring condition in `censor_conditions`.
#'
#'   See the <a href = "#differentiating-censoring-reasons">Differentiating
#'   censoring reasons</a> and <a href =
#'   "#differentiating-censoring-date-description">Differentiating censoring
#'   date description</a> examples to see how the values (`set_value_to`) set by
#'   end dates interact with the values set by the censoring conditions.
#'
#' @permitted [source_list]
#'
#' @param event_conditions Sources and conditions defining events
#'
#'   A list of `event_source()` objects is expected.
#'
#' @permitted [source_list]
#'
#' @param censor_conditions Sources and conditions defining censorings
#'
#'   A list of `censor_source()` objects is expected. Each record defined by the
#'   `censor_conditions` should be a possible censoring time, i.e., at this time
#'   it should be known that the event of interest has not yet occurred.
#'   Assessment where it is not known whether the event of interest has occurred
#'   or not should not be included as censoring times, e.g., when an assessment
#'   was not evaluable.
#'
#'   It is acceptable to include records with event as long as these are also
#'   included in `event_conditions` because events take precedence over
#'   censorings.
#'
#' @permitted [source_list]
#'
#' @param event_type Type of event
#'
#'   For events that are considered unfavorable, e.g., adverse events,
#'   progression, worsening, etc., the value should be `"negative"` and for
#'   events that are considered favorable, e.g., response to treatment,
#'   improvement, etc., the value should be `"positive"`.
#'
#'   If `event_type` is specified as `"positive"`, the objects specified for
#'   `end_dates` are added to the censoring conditions (`censor_conditions`).
#'   I.e., if a subject is censored, it is censored at the earliest date
#'   provided by `end_dates`.
#'
#' @permitted `"negative"`, `"positive"`
#'
#' @param create_datetime Create datetime variables?
#'
#'   If set to `TRUE`, variables `ADTM` and `STARTDTM` are created. Otherwise,
#'   variables `ADT` and `STARTDT` are created.
#'
#' @permitted [boolean]
#'
#' @param set_values_to Variables to set
#'
#'   A named list returned by `exprs()` defining the variables to be set for the
#'   new parameter, e.g. `exprs(PARAMCD = "OS", PARAM = "Overall Survival")` is
#'   expected. The values must be symbols, character strings, numeric values,
#'   expressions, or `NA`.
#'
#' @permitted [expr_list_named]
#'
#' @param subject_keys Variables to uniquely identify a subject
#'
#'   A list of symbols created using `exprs()` is expected.
#'
#' @permitted [var_list]
#'
#' @param check_type Check uniqueness
#'
#'   If `"warning"`, `"message"`, or `"error"` is specified, the specified
#'   message is issued if the observations of the source datasets are not unique
#'   with respect to the by variables and the date and order specified in the
#'   `event_source()` and `censor_source()` objects.
#'
#' @permitted [msg_type]
#'
#' @details The following steps are performed to create the observations of the
#'   new parameter:
#'
#'   **Deriving the events:**
#'
#'   \enumerate{ \item For each event source dataset the observations as
#'   specified by the `filter` element are selected. If the `end_dates` argument
#'   is specified, records after the first of the end dates are excluded. Then
#'   for each subject the first observation (with respect to `date` and `order`)
#'   is selected.
#'
#'   \item The `ADT` variable is set to the variable specified by the
#'   \code{date} element. If the date variable is a datetime variable, only
#'   the datepart is copied.
#'
#'   \item The `CNSR` variable is added and set to the \code{censor} element.
#'
#'   \item The variables specified by the \code{set_values_to} element are
#'   added.
#'
#'   \item The selected observations of all event source datasets are combined into a
#'   single dataset.
#'
#'   \item For each subject the first observation (with respect to the
#'   `ADT`/`ADTM` variable) from the single dataset is selected. If there is
#'   more than one event with the same date, the first event with respect to the
#'   order of events in `event_conditions` is selected.}
#'
#'   **Deriving the censoring observations:**
#'
#'   \enumerate{ \item For each censoring source dataset:
#'   \enumerate{ \item The observations as specified by the `filter` element are
#'   selected.
#'
#'   \item If the `end_dates` argument is specified, records after the first of
#'   the end dates are excluded and the variables defined by the `set_values_to`
#'   element of the first end date are added.
#'
#'   \item If `event_type = "positive"` and the `end_dates` argument is
#'   specified, new records with the first end date and the variables defined by
#'   the `set_values_to` element are added. (These will be selected in the next
#'   step, i.e., for positive events the first end date is used as censoring
#'   date.)
#'
#'   \item Then for each subject the last observation (with respect to `date`
#'   and `order`) is selected. }
#'
#'   \item The `ADT` variable is set to the variable specified by the
#'   \code{date} element. If the date variable is a datetime variable, only
#'   the datepart is copied.
#'
#'   \item The `CNSR` variable is added. If the `end_dates` argument is
#'   specified and the `consider_end_dates` element is `TRUE`, it is set to the
#'   censor value of the first of the end dates. Otherwise, it set to the
#'   \code{censor} element.
#'
#'   \item The variables specified by the \code{set_values_to} element are
#'   added.
#'
#'   \item The selected observations of all censoring source datasets are
#'   combined into a single dataset.
#'
#'   \item For each subject the last observation (with respect to the
#'   `ADT`/`ADTM` variable) from the single dataset is selected.  If there is
#'   more than one censoring with the same date, the last censoring with respect
#'   to the order of censorings in `censor_conditions` is selected.}
#'
#'   For each subject (as defined by the `subject_keys` parameter) an
#'   observation is selected. If an event is available, the event observation is
#'   selected. Otherwise the censoring observation is selected.
#'
#'   Finally:
#'   1. The variable specified for `start_date` is joined from the
#'   ADSL dataset. Only subjects in both datasets are kept,
#'   i.e., subjects with both an event or censoring and an observation in
#'   `dataset_adsl`.
#'   1. The variables as defined by the `set_values_to` parameter are added.
#'   1. The `ADT`/`ADTM` variable is set to the maximum of `ADT`/`ADTM` and
#'   `STARTDT`/`STARTDTM` (depending on the `create_datetime` parameter).
#'   1. The new observations are added to the output dataset.
#'
#'
#' @return The input dataset with the new parameter added
#'
#' @family der_prm_tte
#' @keywords der_prm_tte
#'
#' @seealso [event_source()], [censor_source()]
#'
#' @export
#'
#' @examplesx
#'
#' @caption Add a basic time to event parameter
#' @info For each subject the time to first adverse event should be created as a parameter.
#'
#' - The event source object is created using `event_source()` and the date is
#'   set to adverse event start date.
#' - The censor source object is created using `censor_source()` and the date is
#'   set to end of study date.
#' - The event and censor source objects are then passed to `derive_param_tte()`
#'   to derive the time to event parameter with the provided parameter
#'   descriptions (`PARAMCD` and `PARAM`).
#' - Note the values of the censor variable (`CNSR`) that are derived below,
#'   where the first subject has an event and the second does not.
#' @code
#' library(tibble)
#' library(dplyr, warn.conflicts = FALSE)
#' library(lubridate, warn.conflicts = FALSE)
#'
#' adsl <- tribble(
#'   ~USUBJID, ~TRTSDT,           ~EOSDT,            ~NEWDRGDT,
#'   "01",     ymd("2020-12-06"), ymd("2021-03-06"), NA,
#'   "02",     ymd("2021-01-16"), ymd("2021-02-03"), ymd("2021-01-03")
#' ) %>%
#'   mutate(STUDYID = "AB42")
#'
#' adae <- tribble(
#'   ~USUBJID, ~ASTDT,            ~AESEQ, ~AEDECOD,
#'   "01",     ymd("2021-01-03"),      1, "Flu",
#'   "01",     ymd("2021-03-04"),      2, "Cough",
#'   "01",     ymd("2021-03-05"),      3, "Cough"
#' ) %>%
#'   mutate(STUDYID = "AB42")
#'
#' ttae <- event_source(
#'   dataset_name = "adae",
#'   date = ASTDT,
#'   set_values_to = exprs(
#'     EVNTDESC = "AE",
#'     SRCDOM = "ADAE",
#'     SRCVAR = "ASTDT",
#'     SRCSEQ = AESEQ
#'   )
#' )
#'
#' eos <- censor_source(
#'   dataset_name = "adsl",
#'   date = EOSDT,
#'   set_values_to = exprs(
#'     EVNTDESC = "END OF STUDY",
#'     SRCDOM = "ADSL",
#'     SRCVAR = "EOSDT"
#'   )
#' )
#'
#' derive_param_tte(
#'   dataset_adsl = adsl,
#'   event_conditions = list(ttae),
#'   censor_conditions = list(eos),
#'   source_datasets = list(adsl = adsl, adae = adae),
#'   set_values_to = exprs(
#'     PARAMCD = "TTAE",
#'     PARAM = "Time to First Adverse Event"
#'   )
#' ) %>%
#'   select(USUBJID, STARTDT, PARAMCD, PARAM, ADT, CNSR, SRCSEQ)
#'
#' @caption Adding a by variable (`by_vars`)
#' @info By variables can be added using the `by_vars` argument, e.g., now for
#'   each subject the time to first occurrence of each adverse event preferred
#'   term (`AEDECOD`) should be created as parameters.
#'
#' Please note that CDISC requires separate parameters (`PARAMCD`, `PARAM`) for
#' the by groups. Therefore the variables specified for the `by_vars` parameter
#' are not included in the output dataset. The `PARAMCD` variable should be
#' specified for the `set_value_to` parameter using an expression on the right
#' hand side which results in a unique value for each by group. If the values of
#' the by variables should be included in the output dataset, they can be stored
#' in `PARCATy` variables.
#'
#' @code
#' derive_param_tte(
#'   dataset_adsl = adsl,
#'   by_vars = exprs(AEDECOD),
#'   event_conditions = list(ttae),
#'   censor_conditions = list(eos),
#'   source_datasets = list(adsl = adsl, adae = adae),
#'   set_values_to = exprs(
#'     PARAMCD = paste0("TTAE", as.numeric(as.factor(AEDECOD))),
#'     PARAM = paste("Time to First", AEDECOD, "Adverse Event")
#'   )
#' ) %>%
#'   select(USUBJID, STARTDT, PARAMCD, PARAM, ADT, CNSR, SRCSEQ)
#'
#' @caption Handling duplicates (`check_type`)
#' @info The source records are checked regarding duplicates with respect to the
#'   by variables and the date and order specified in the source objects.
#'   By default, a warning is issued if any duplicates are found.
#'   Note here how after creating a new adverse event dataset containing a
#'   duplicate date for `"Cough"`, it was then passed to the function using the
#'   `source_datasets` argument - where you see below `adae = adae_dup`.
#' @code [expected_cnds = "duplicate_records"]
#' adae_dup <- tribble(
#'   ~USUBJID, ~ASTDT,            ~AESEQ, ~AEDECOD, ~AESER,
#'   "01",     ymd("2021-01-03"),      1, "Flu",    "Y",
#'   "01",     ymd("2021-03-04"),      2, "Cough",  "N",
#'   "01",     ymd("2021-03-04"),      3, "Cough",  "Y"
#' ) %>%
#'   mutate(STUDYID = "AB42")
#'
#' derive_param_tte(
#'   dataset_adsl = adsl,
#'   by_vars = exprs(AEDECOD),
#'   start_date = TRTSDT,
#'   source_datasets = list(adsl = adsl, adae = adae_dup),
#'   event_conditions = list(ttae),
#'   censor_conditions = list(eos),
#'   set_values_to = exprs(
#'     PARAMCD = paste0("TTAE", as.numeric(as.factor(AEDECOD))),
#'     PARAM = paste("Time to First", AEDECOD, "Adverse Event")
#'   )
#' )
#'
#' @info For investigating the issue, the dataset of the duplicate source records
#'   can be obtained by calling `get_duplicates_dataset()`:
#' @code
#' get_duplicates_dataset()
#'
#' @info Common options to solve the issue:
#' - Restricting the source records by specifying/updating the `filter` argument
#' in the `event_source()`/`censor_source()` calls.
#' - Specifying additional variables for `order` in the
#' `event_source()`/`censor_source()` calls.
#' - Setting `check_type = "none"` in the `derive_param_tte()` call to ignore any
#' duplicates.
#'
#' In this example it does not have significant impact which record is chosen as
#' the dates are the same so the time to event derivation will be the same, but
#' it does impact `SRCSEQ` in the output dataset, so here the second option is
#' used.
#' Note here how you can also define source objects from within the `derive_param_tte()`
#' function call itself.
#' @code
#' derive_param_tte(
#'   dataset_adsl = adsl,
#'   by_vars = exprs(AEDECOD),
#'   start_date = TRTSDT,
#'   source_datasets = list(adsl = adsl, adae = adae_dup),
#'   event_conditions = list(event_source(
#'     dataset_name = "adae",
#'     date = ASTDT,
#'     set_values_to = exprs(
#'       EVNTDESC = "AE",
#'       SRCDOM = "ADAE",
#'       SRCVAR = "ASTDT",
#'       SRCSEQ = AESEQ
#'     ),
#'     order = exprs(AESEQ)
#'   )),
#'   censor_conditions = list(eos),
#'   set_values_to = exprs(
#'     PARAMCD = paste0("TTAE", as.numeric(as.factor(AEDECOD))),
#'     PARAM = paste("Time to First", AEDECOD, "Adverse Event")
#'   )
#' ) %>%
#'   select(USUBJID, STARTDT, PARAMCD, PARAM, ADT, CNSR, SRCSEQ)
#'
#' @caption Filtering source records (`filter`)
#' @info The first option from above could have been achieved using `filter`, for
#'   example here only using serious adverse events.
#' @code
#' derive_param_tte(
#'   dataset_adsl = adsl,
#'   by_vars = exprs(AEDECOD),
#'   start_date = TRTSDT,
#'   source_datasets = list(adsl = adsl, adae = adae_dup),
#'   event_conditions = list(event_source(
#'     dataset_name = "adae",
#'     filter = AESER == "Y",
#'     date = ASTDT,
#'     set_values_to = exprs(
#'       EVNTDESC = "Serious AE",
#'       SRCDOM = "ADAE",
#'       SRCVAR = "ASTDT",
#'       SRCSEQ = AESEQ
#'     )
#'   )),
#'   censor_conditions = list(eos),
#'   set_values_to = exprs(
#'     PARAMCD = paste0("TTSAE", as.numeric(as.factor(AEDECOD))),
#'     PARAM = paste("Time to First Serious", AEDECOD, "Adverse Event")
#'   )
#' ) %>%
#'   select(USUBJID, STARTDT, PARAMCD, PARAM, ADT, CNSR, SRCSEQ)
#'
#' @caption Using multiple event/censor conditions (`event_conditions`
#'   /`censor_conditions`)
#' @info In the above examples, we only have a single event and single censor
#'   condition. Here, we now consider multiple conditions for each passed using
#'   `event_conditions` and `censor_conditions`.
#'
#' For the event we are going to use first AE and additionally check a lab condition,
#' and for the censor we'll add in treatment start date in case end of study date
#' was ever missing.
#' @code
#' adlb <- tribble(
#'   ~USUBJID, ~ADT,              ~PARAMCD, ~ANRIND,
#'   "01",     ymd("2020-12-22"), "HGB",    "LOW"
#' ) %>%
#'   mutate(STUDYID = "AB42")
#'
#' low_hgb <- event_source(
#'   dataset_name = "adlb",
#'   filter = PARAMCD == "HGB" & ANRIND == "LOW",
#'   date = ADT,
#'   set_values_to = exprs(
#'     EVNTDESC = "POSSIBLE ANEMIA",
#'     SRCDOM = "ADLB",
#'     SRCVAR = "ADT"
#'   )
#' )
#'
#' trt_start <- censor_source(
#'   dataset_name = "adsl",
#'   date = TRTSDT,
#'   set_values_to = exprs(
#'     EVNTDESC = "TREATMENT START",
#'     SRCDOM = "ADSL",
#'     SRCVAR = "TRTSDT"
#'   )
#' )
#'
#' derive_param_tte(
#'   dataset_adsl = adsl,
#'   event_conditions = list(ttae, low_hgb),
#'   censor_conditions = list(eos, trt_start),
#'   source_datasets = list(adsl = adsl, adae = adae, adlb = adlb),
#'   set_values_to = exprs(
#'     PARAMCD = "TTAELB",
#'     PARAM = "Time to First Adverse Event or Possible Anemia (Labs)"
#'   )
#' ) %>%
#'   select(USUBJID, STARTDT, PARAMCD, PARAM, ADT, CNSR, SRCSEQ)
#'
#' @info Note above how the earliest event date is always taken and the latest
#'   censor date.
#'
#' @caption End of the observation period (`end_dates`)
#'
#' @info The `end_dates` argument can be used to specify the end of the
#'   observation period if there is more than one date which restricts the
#'   observation period, e.g., end of study date and intercurrent events like
#'   new drug date. The earliest date is used as the end of the observation
#'   period and events/censorings occurring after this date are not considered.
#'
#' In the example two `censor_source()` objects are defined, `eos` and `newdrg`,
#' for end of study date and new drug date, respectively, and then passed to the
#' `end_dates` argument.
#'
#' @code
#' adsl <- tribble(
#'   ~USUBJID, ~TRTSDT,           ~EOSDT,            ~NEWDRGDT,
#'   "01",     ymd("2020-12-06"), ymd("2021-03-06"), NA,
#'   "02",     ymd("2021-01-16"), ymd("2021-04-03"), ymd("2021-03-21"),
#'   "03",     ymd("2021-02-01"), NA,                NA,
#'   "04",     ymd("2021-03-10"), NA,                NA
#' ) %>%
#'   mutate(STUDYID = "AB42")
#'
#' adqs <- tribble(
#'   ~USUBJID, ~ADT,              ~CHG,
#'   "01",     ymd("2021-01-03"),    5,
#'   "01",     ymd("2021-02-03"),   -2,
#'   "01",     ymd("2021-03-01"),   NA,
#'   "01",     ymd("2021-03-07"),   10,
#'   "02",     ymd("2021-01-03"),    4,
#'   "02",     ymd("2021-02-03"),   -1,
#'   "02",     ymd("2021-04-01"),  -12,
#'   "03",     ymd("2021-02-15"),    3,
#'   "03",     ymd("2021-03-15"),  -15
#' ) %>%
#'   mutate(STUDYID = "AB42")
#'
#' eos <- censor_source(
#'   dataset_name = "adsl",
#'   date = EOSDT
#' )
#'
#' newdrg <- censor_source(
#'   dataset_name = "adsl",
#'   date = NEWDRGDT
#' )
#'
#' # Note to user: The source function has changed.
#' worsening <- event_source(
#'   dataset_name = "adqs",
#'   date = ADT,
#'   filter = CHG <= -10
#' )
#'
#' valid_assessment <- censor_source(
#'   dataset_name = "adqs",
#'   date = ADT,
#'   filter = !is.na(CHG)
#' )
#'
#' no_assessment <- censor_source(
#'   dataset_name = "adsl",
#'   date = TRTSDT
#' )
#'
#' derive_param_tte(
#'   dataset_adsl = adsl,
#'   source_datasets = list(adsl = adsl, adqs = adqs),
#'   start_date = TRTSDT,
#'   end_dates = list(eos, newdrg),
#'   event_conditions = list(worsening),
#'   censor_conditions = list(valid_assessment, no_assessment),
#'   set_values_to = exprs(PARAMCD = "TTWORSE")
#' ) %>%
#'   select(-STUDYID, -PARAMCD) %>%
#'   derive_vars_merged(
#'     dataset_add = adsl,
#'     by_vars = exprs(USUBJID),
#'     new_vars = exprs(EOSDT, NEWDRGDT)
#'   )
#'
#' @info Please note that:
#' - subject `02` has no event because the assessment with `CHG = -12` was
#'   excluded as it is after the start of a new drug.
#' - subject `01` and `02` are censored at the last valid assessment before the
#'   end of the observation period.
#'
#' @caption Positive event (`event_type`)
#'
#' @info If positive events like response or improvement are analyzed,
#'   `event_type = "positive"` should be used. Subjects without events are
#'   censored at the end of the observation period (defined by `end_dates`)
#'   instead of the last assessment. For positive events this is the more
#'   conservative approach.
#'
#' @code
#' adsl <- tribble(
#'   ~USUBJID, ~TRTSDT,           ~EOSDT,            ~NEWDRGDT,
#'   "01",     ymd("2020-12-06"), ymd("2021-03-06"), NA,
#'   "02",     ymd("2021-01-16"), ymd("2021-04-03"), ymd("2021-03-21"),
#'   "03",     ymd("2021-02-01"), NA,                NA
#' ) %>%
#'   mutate(STUDYID = "AB42")
#'
#' adqs <- tribble(
#'   ~USUBJID, ~ADT,              ~CHG,
#'   "01",     ymd("2021-01-03"),    5,
#'   "01",     ymd("2021-02-03"),   -2,
#'   "01",     ymd("2021-03-01"),   NA,
#'   "01",     ymd("2021-03-07"),   10,
#'   "02",     ymd("2021-01-03"),    4,
#'   "02",     ymd("2021-02-03"),   -1,
#'   "02",     ymd("2021-04-01"),  -12,
#'   "03",     ymd("2021-02-15"),    3,
#'   "03",     ymd("2021-03-15"),   15
#' ) %>%
#'   mutate(STUDYID = "AB42")
#'
#' eos <- censor_source(
#'   dataset_name = "adsl",
#'   date = EOSDT
#' )
#'
#' newdrg <- censor_source(
#'   dataset_name = "adsl",
#'   date = NEWDRGDT
#' )
#'
#' improvement <- event_source(
#'   dataset_name = "adqs",
#'   date = ADT,
#'   filter = CHG >= 10
#' )
#'
#' valid_assessment <- censor_source(
#'   dataset_name = "adqs",
#'   date = ADT,
#'   filter = !is.na(CHG)
#' )
#'
#' derive_param_tte(
#'   dataset_adsl = adsl,
#'   source_datasets = list(adsl = adsl, adqs = adqs),
#'   start_date = TRTSDT,
#'   end_dates = list(eos, newdrg),
#'   event_conditions = list(improvement),
#'   censor_conditions = list(valid_assessment),
#'   event_type = "positive",
#'   set_values_to = exprs(PARAMCD = "TTIMPROV")
#' ) %>%
#'   select(-STUDYID) %>%
#'   derive_vars_merged(
#'     dataset_add = adsl,
#'     by_vars = exprs(USUBJID),
#'     new_vars = exprs(EOSDT, NEWDRGDT)
#'   )
#'
#' @info Please note that subject `01` and `02` are censored at the end of the
#'  observation period instead of at the last assessment.
#'
#' @caption Differentiating censoring reasons
#' @info There are three ADaM variables which allow to differentiate censoring
#'   reasons:
#'   - `CNSR`: different values `>1` can be used to differentiate censoring
#'   reasons, e.g., `1` for end of study, `2` for new drug, etc.
#'   - `EVNTDESC`: description of the event or censoring, e.g., `"END OF STUDY"`.
#'   - `CNSDTDSC`: description of the date used for censoring when different
#'   from the censoring event, e.g., `"LAST ASSESSMENT"` if the censoring event
#'   is the end of the study but the censoring date is not the end of study date
#'   but the last assessment date before the end of the study.
#'
#' In the example five censoring events are considered:
#' - end of study (`eos`, `no_worsening`)
#' - start of a new drug (`newdrg`, `no_worsening`)
#' - no post-baseline assessments (`no_post_baseline`)
#' - no baseline assessment (`no_baseline`)
#' - no assessments (`no_assessments`)
#'
#' In the example data, the first five subjects have the five censoring events,
#' respectively, and the sixth subject has an event.
#'
#' @code
#' adsl <- tribble(
#' ~USUBJID, ~TRTSDT,           ~EOSDT,            ~NEWDRGDT,
#' "01",     ymd("2020-12-06"), ymd("2021-03-06"), NA,
#' "02",     ymd("2021-01-16"), ymd("2021-04-03"), ymd("2021-03-21"),
#' "03",     ymd("2021-03-10"), NA,                NA,
#' "04",     ymd("2021-04-02"), NA,                NA,
#' "05",     ymd("2021-05-09"), NA,                NA,
#' "06",     ymd("2021-02-01"), NA,                NA
#' ) %>%
#'   mutate(STUDYID = "AB42")
#'
#' adqs <- tribble(
#'   ~USUBJID, ~ADT,              ~CHG, ~ABLFL,
#'   "01",     ymd("2021-12-06"),    0, "Y",
#'   "01",     ymd("2021-02-03"),   -2, NA,
#'   "01",     ymd("2021-03-01"),   NA, NA,
#'   "01",     ymd("2021-03-07"),   10, NA,
#'   "02",     ymd("2021-01-16"),    0, "Y",
#'   "02",     ymd("2021-02-03"),   -1, NA,
#'   "02",     ymd("2021-04-01"),  -12, NA,
#'   "03",     ymd("2021-03-20"),   NA, NA,
#'   "03",     ymd("2021-04-07"),   NA, NA,
#'   "04",     ymd("2021-04-02"),    0, "Y",
#'   "06",     ymd("2021-02-01"),    0, "Y",
#'   "06",     ymd("2021-03-15"),  -15, NA
#' ) %>%
#'   mutate(STUDYID = "AB42") %>%
#'   derive_vars_merged(
#'     dataset_add = adsl,
#'     by_vars = exprs(USUBJID),
#'     new_vars = exprs(TRTSDT)
#'   )
#'
#' @info The `eos` and `newdrg` censoring events define the end dates.
#'
#' @code
#' eos <- censor_source(
#'   dataset_name = "adsl",
#'   date = EOSDT,
#'   censor = 1,
#'   set_values_to = exprs(
#'     EVNTDESC = "END OF STUDY"
#'   )
#' )
#'
#' newdrg <- censor_source(
#'   dataset_name = "adsl",
#'   date = NEWDRGDT,
#'   censor = 2,
#'   set_values_to = exprs(
#'     EVNTDESC = "NEW DRUG"
#'   )
#' )
#'
#' @info The `worsening` and `valid_assessment` events define which assessments
#'   are events and which are valid assessments, respectively. The `EVNTDESC`
#'   variable is not set by `valid_assessment` as its value is retrieved from
#'   the `eos` or `newdrg` censoring events.
#'
#' @code
#' worsening <- event_source(
#'   dataset_name = "adqs",
#'   date = ADT,
#'   filter = CHG <= -10,
#'   set_values_to = exprs(
#'     EVNTDESC = "WORSENING",
#'     SRCDOM = "ADQS",
#'     SRCVAR = "ADT"
#'   )
#' )
#'
#' valid_assessment <- censor_source(
#'   dataset_name = "adqs",
#'   date = ADT,
#'   filter = !is.na(CHG),
#'   set_values_to = exprs(
#'     CNSDTDSC = "LAST ASSESSMENT",
#'     SRCDOM = "ADQS",
#'     SRCVAR = "ADT"
#'   )
#' )
#'
#' @info The `no_baseline`, `no_post_baseline`, and `no_assessment` censoring
#'   events are used to censor subjects without valid assessments at day one
#'   (`TRTSDT`). Three events are defined to distinguish the reasons for not
#'   having valid assessments. The `consider_end_dates = FALSE` argument is used
#'   for these censoring events to avoid that the `ENVTDESC` and `CNSR` value
#'   from the end date (`eos` and `newdrg`) is used.
#'
#' @code
#' no_baseline <- censor_source(
#'   dataset_name = "adqs",
#'   date = TRTSDT,
#'   censor = 3,
#'   filter = is.na(ABLFL),
#'   order = exprs(ADT),
#'   consider_end_dates = FALSE,
#'   set_values_to = exprs(
#'     EVNTDESC = "NO BASELINE ASSESSMENT",
#'     CNSDTDSC = "TREATMENT START",
#'     SRCDOM = "ADQS",
#'     SRCVAR = "TRTSDT"
#'   )
#' )
#'
#' no_post_baseline <- censor_source(
#'   dataset_name = "adqs",
#'   date = TRTSDT,
#'   censor = 4,
#'   filter = ABLFL == "Y",
#'   order = exprs(ADT),
#'   consider_end_dates = FALSE,
#'   set_values_to = exprs(
#'     EVNTDESC = "NO POST-BASELINE ASSESSMENT",
#'     CNSDTDSC = "TREATMENT START",
#'     SRCDOM = "ADQS",
#'     SRCVAR = "TRTSDT"
#'   )
#' )
#'
#' no_assessment <- censor_source(
#'   dataset_name = "adsl",
#'   date = TRTSDT,
#'   censor = 5,
#'   consider_end_dates = FALSE,
#'   set_values_to = exprs(
#'     EVNTDESC = "NO ASSESSMENTS",
#'     CNSDTDSC = "TREATMENT START",
#'     SRCDOM = "ADSL",
#'     SRCVAR = "TRTSDT"
#'   )
#' )
#'
#' @info In the `derive_param_tte()` function call, the order of the censoring
#'   events in the `censor_conditions` argument is important. For censoring
#'   events the records with the last date is selected. If there are multiple
#'   records with the same last date, then the last record in the order
#'   specified in the `censor_conditions` argument is selected. The events
#'   `no_assessment`, `no_post_baseline`, and `no_baseline` all use `TRTSDT` as
#'   date, i.e., the date is the same for them. Specifying `no_assessment`
#'   before `no_post_baseline` ensures that if a subject has no post-baseline
#'   assessments the record from `no_post_baseline` is used, i.e., `EVNTDESC` is
#'   set to `"NO POST-BASELINE ASSESSMENT"`.
#'
#' @code
#' derive_param_tte(
#'   dataset_adsl = adsl,
#'   source_datasets = list(adsl = adsl, adqs = adqs),
#'   start_date = TRTSDT,
#'   end_dates = list(eos, newdrg),
#'   event_conditions = list(worsening),
#'   censor_conditions = list(valid_assessment, no_assessment, no_post_baseline, no_baseline),
#'   set_values_to = exprs(PARAMCD = "TTWORSE")
#' ) %>%
#'   select(-STUDYID, -PARAMCD)
#'
#' @caption Differentiating censoring date description
#' @info In this example, the event description (`EVNTDESC`) and the censoring
#'   date description (`CNSDTDSC`) should distinguish between the different
#'   censoring reasons: end of study, new drug, or just last assessment. If a
#'   variable like `CNSDTDSC` is set in both the end dates and the censoring
#'   condition, the latter overwrites the former. However, the `coalesce()`
#'   function can be used to avoid this.
#'
#' @code
#' adsl <- tribble(
#' ~USUBJID, ~TRTSDT,           ~EOSDT,            ~NEWDRGDT,
#' "01",     ymd("2020-12-06"), ymd("2021-03-06"), NA,
#' "02",     ymd("2021-01-16"), ymd("2021-04-03"), ymd("2021-03-21"),
#' "03",     ymd("2021-03-10"), NA,                NA,
#' "04",     ymd("2021-04-02"), NA,                NA,
#' "05",     ymd("2021-05-09"), ymd("2021-07-30"), NA
#' ) %>%
#'   mutate(STUDYID = "AB42")
#'
#' adqs <- tribble(
#'   ~USUBJID, ~ADT,              ~CHG,
#'   "01",     ymd("2021-02-03"),   -2,
#'   "01",     ymd("2021-03-01"),   NA,
#'   "01",     ymd("2021-03-07"),   10,
#'   "02",     ymd("2021-02-03"),   -1,
#'   "02",     ymd("2021-04-01"),  -12,
#'   "03",     ymd("2021-03-20"),    2,
#'   "03",     ymd("2021-04-07"),    5,
#'   "04",     ymd("2021-04-15"),  -15,
#'   "05",     ymd("2021-06-01"),  -13
#' ) %>%
#'   mutate(STUDYID = "AB42") %>%
#'   derive_vars_merged(
#'     dataset_add = adsl,
#'     by_vars = exprs(USUBJID),
#'     new_vars = exprs(TRTSDT)
#'   )
#'
#' @info Here two end dates are defined which set both `EVNTDESC` and `CNSDTDSC`.
#' @code
#' eos <- censor_source(
#'   dataset_name = "adsl",
#'   date = EOSDT,
#'   set_values_to = exprs(
#'     EVNTDESC = "END OF STUDY",
#'     CNSDTDSC = "LAST QA BEFORE EOS"
#'   )
#' )
#'
#' newdrg <- censor_source(
#'   dataset_name = "adsl",
#'   date = NEWDRGDT,
#'   set_values_to = exprs(
#'     EVNTDESC = "NEW DRUG",
#'     CNSDTDSC = "LAST QA BEFORE NEW DRUG"
#'   )
#' )
#'
#' @info For the censoring condition (`valid_assessment`) the `coalesce()`
#'   function is used to set the descriptions only if they are not already set
#'   by the end dates.
#' @code
#' valid_assessment <- censor_source(
#'   dataset_name = "adqs",
#'   date = ADT,
#'   filter = !is.na(CHG),
#'   set_values_to = exprs(
#'     EVNTDESC = coalesce(EVNTDESC, "NO WORSENING"),
#'     CNSDTDSC = coalesce(CNSDTDSC, "LAST QA"),
#'     SRCDOM = "ADQS",
#'     SRCVAR = "ADT"
#'   )
#' )
#'
#' worsening <- event_source(
#'   dataset_name = "adqs",
#'   date = ADT,
#'   filter = CHG <= -10,
#'   set_values_to = exprs(
#'     EVNTDESC = "WORSENING",
#'     SRCDOM = "ADQS",
#'     SRCVAR = "ADT"
#'   )
#' )
#'
#' derive_param_tte(
#'   dataset_adsl = adsl,
#'   source_datasets = list(adsl = adsl, adqs = adqs),
#'   start_date = TRTSDT,
#'   end_dates = list(eos, newdrg),
#'   event_conditions = list(worsening),
#'   censor_conditions = list(valid_assessment),
#'   set_values_to = exprs(PARAMCD = "TTWORSE")
#' ) %>%
#'   select(-STUDYID, -PARAMCD, -STARTDT, -SRCDOM, -SRCVAR)
#'
#' @info For subjects `01` and `02` the descriptions from the end dates are
#'   used. As subject `03` has no end dates, the descriptions from the censoring
#'   condition (`valid_assessments`) are used.
#'
#' @caption Overall survival time to event parameter
#' @info In oncology trials, this is commonly derived as time from randomization
#'   date to death. For those without event, they are censored at the last date
#'   they are known to be alive.
#'
#' - The start date is set using `start_date` argument, now that we need to use
#'   different to the default.
#' - In this example, datetime was needed, which can be achieved by setting
#'   `create_datetime` argument to `TRUE`.
#' @code
# nolint start
#' adsl <- tribble(
#'   ~USUBJID, ~RANDDTM,                       ~LSALVDTM,                      ~DTHDTM,                        ~DTHFL,
#'   "01",     ymd_hms("2020-10-03 00:00:00"), ymd_hms("2022-12-15 23:59:59"), NA,                             NA,
#'   "02",     ymd_hms("2021-01-23 00:00:00"), ymd_hms("2021-02-03 19:45:59"), ymd_hms("2021-02-03 19:45:59"), "Y"
#' ) %>%
#'   mutate(STUDYID = "AB42")
# nolint end
#'
#' # derive overall survival parameter
#' death <- event_source(
#'   dataset_name = "adsl",
#'   filter = DTHFL == "Y",
#'   date = DTHDTM,
#'   set_values_to = exprs(
#'     EVNTDESC = "DEATH",
#'     SRCDOM = "ADSL",
#'     SRCVAR = "DTHDTM"
#'   )
#' )
#'
#' last_alive <- censor_source(
#'   dataset_name = "adsl",
#'   date = LSALVDTM,
#'   set_values_to = exprs(
#'     EVNTDESC = "LAST DATE KNOWN ALIVE",
#'     SRCDOM = "ADSL",
#'     SRCVAR = "LSALVDTM"
#'   )
#' )
#'
#' derive_param_tte(
#'   dataset_adsl = adsl,
#'   start_date = RANDDTM,
#'   event_conditions = list(death),
#'   censor_conditions = list(last_alive),
#'   create_datetime = TRUE,
#'   source_datasets = list(adsl = adsl),
#'   set_values_to = exprs(
#'     PARAMCD = "OS",
#'     PARAM = "Overall Survival"
#'   )
#' ) %>%
#'   select(USUBJID, STARTDTM, PARAMCD, PARAM, ADTM, CNSR)
#'
#' @caption Duration of response time to event parameter
#' @info In oncology trials, this is commonly derived as time from response until
#'   progression or death, or if neither have occurred then censor at last tumor
#'   assessment visit date. It is only relevant for subjects with a response.
#'   Note how only observations for subjects in `dataset_adsl` have the new
#'   parameter created, so see below how this is filtered only on responders.
#' @code
#' adsl_resp <- tribble(
#'   ~USUBJID, ~DTHFL, ~DTHDT,            ~RSPDT,
#'   "01",     "Y",    ymd("2021-06-12"), ymd("2021-03-04"),
#'   "02",     "N",    NA,                NA,
#'   "03",     "Y",    ymd("2021-08-21"), NA,
#'   "04",     "N",    NA,                ymd("2021-04-14")
#' ) %>%
#'   mutate(STUDYID = "AB42")
#'
#' adrs <- tribble(
#'   ~USUBJID, ~AVALC, ~ADT,              ~ASEQ,
#'   "01",     "SD",   ymd("2021-01-03"), 1,
#'   "01",     "PR",   ymd("2021-03-04"), 2,
#'   "01",     "PD",   ymd("2021-05-05"), 3,
#'   "02",     "PD",   ymd("2021-02-03"), 1,
#'   "04",     "SD",   ymd("2021-02-13"), 1,
#'   "04",     "PR",   ymd("2021-04-14"), 2,
#'   "04",     "CR",   ymd("2021-05-15"), 3
#' ) %>%
#'   mutate(STUDYID = "AB42", PARAMCD = "OVR")
#'
#' pd <- event_source(
#'   dataset_name = "adrs",
#'   filter = AVALC == "PD",
#'   date = ADT,
#'   set_values_to = exprs(
#'     EVENTDESC = "PD",
#'     SRCDOM = "ADRS",
#'     SRCVAR = "ADTM",
#'     SRCSEQ = ASEQ
#'   )
#' )
#'
#' death <- event_source(
#'   dataset_name = "adsl",
#'   filter = DTHFL == "Y",
#'   date = DTHDT,
#'   set_values_to = exprs(
#'     EVENTDESC = "DEATH",
#'     SRCDOM = "ADSL",
#'     SRCVAR = "DTHDT"
#'   )
#' )
#'
#' last_visit <- censor_source(
#'   dataset_name = "adrs",
#'   date = ADT,
#'   set_values_to = exprs(
#'     EVENTDESC = "LAST TUMOR ASSESSMENT",
#'     SRCDOM = "ADRS",
#'     SRCVAR = "ADTM",
#'     SRCSEQ = ASEQ
#'   )
#' )
#'
#' derive_param_tte(
#'   dataset_adsl = filter(adsl_resp, !is.na(RSPDT)),
#'   start_date = RSPDT,
#'   event_conditions = list(pd, death),
#'   censor_conditions = list(last_visit),
#'   source_datasets = list(adsl = adsl_resp, adrs = adrs),
#'   set_values_to = exprs(
#'     PARAMCD = "DURRSP",
#'     PARAM = "Duration of Response"
#'   )
#' ) %>%
#'   select(USUBJID, STARTDT, PARAMCD, PARAM, ADT, CNSR, SRCSEQ)
#'
#' @caption Further examples
#' @info Further example usages of this function can be found in the
#'   `vignette("bds_tte")` and `vignette("tte_analyses")`.
derive_param_tte <- function(dataset = NULL,
                             dataset_adsl,
                             source_datasets,
                             by_vars = NULL,
                             start_date = TRTSDT,
                             end_dates = NULL,
                             event_conditions,
                             censor_conditions = NULL,
                             event_type = "negative",
                             create_datetime = FALSE,
                             set_values_to,
                             subject_keys = get_admiral_option("subject_keys"),
                             check_type = "warning") {
  # checking and quoting ----
  check_type <- assert_character_scalar(
    check_type,
    values = c("warning", "message", "error", "none"),
    case_sensitive = FALSE
  )
  assert_data_frame(dataset, optional = TRUE)
  assert_vars(by_vars, optional = TRUE)
  start_date <- assert_symbol(enexpr(start_date))
  assert_data_frame(dataset_adsl, required_vars = exprs(!!start_date))
  assert_list_of(end_dates, "censor_source")
  assert_vars(subject_keys)
  assert_list_of(event_conditions, "event_source")
  assert_list_of(censor_conditions, "censor_source")
  assert_list_of(source_datasets, "data.frame")
  source_names <- names(source_datasets)
  assert_list_element(
    list = event_conditions,
    element = "dataset_name",
    condition = dataset_name %in% source_names,
    source_names = source_names,
    message_text = c(
      paste0(
        "The dataset names must be included in the list specified for the ",
        "{.arg source_datasets} argument."
      ),
      i = paste(
        "Following names were provided by {.arg source_datasets}:",
        "{.val {source_names}}"
      )
    )
  )
  assert_list_element(
    list = censor_conditions,
    element = "dataset_name",
    condition = dataset_name %in% source_names,
    source_names = source_names,
    message_text = c(
      paste0(
        "The dataset names must be included in the list specified for the ",
        "{.arg source_datasets} argument."
      ),
      i = paste(
        "Following names were provided by {.arg source_datasets}:",
        "{.val {source_names}}"
      )
    )
  )
  event_type <- assert_character_scalar(
    event_type,
    values = c("negative", "positive"),
    case_sensitive = FALSE
  )
  assert_logical_scalar(create_datetime)
  assert_varval_list(set_values_to, optional = TRUE)
  if (!is.null(by_vars)) {
    source_datasets <- extend_source_datasets(
      source_datasets = source_datasets,
      by_vars = by_vars
    )
  }
  tmp_event <- get_new_tmp_var(dataset)

  # select source records ----
  if (!is.null(end_dates)) {
    # determine end of observation period
    end_date_data <- filter_date_sources(
      sources = end_dates,
      source_datasets = source_datasets,
      by_vars = by_vars,
      create_datetime = create_datetime,
      subject_keys = subject_keys,
      mode = "first",
      check_type = check_type
    )

    end_date_var <- get_new_tmp_var(end_date_data, prefix = "tmp_end_date")

    end_date_data <- end_date_data %>%
      rename(!!end_date_var := ADT)

    if (event_type == "positive" || is.null(censor_conditions)) {
      # this results in censoring at the first of the end dates because dates
      # after the first of the end dates are excluded and then the last date is
      # selected
      censor_conditions <- c(censor_conditions, end_dates)
    }
  } else {
    end_date_data <- NULL
    end_date_var <- NULL
  }

  # determine events
  event_data <- filter_date_sources(
    sources = event_conditions,
    source_datasets = source_datasets,
    by_vars = by_vars,
    create_datetime = create_datetime,
    subject_keys = subject_keys,
    mode = "first",
    end_date_data = end_date_data,
    end_date_var = end_date_var,
    check_type = check_type
  ) %>%
    mutate(!!tmp_event := 1L)

  # determine censoring observations
  censor_data <- filter_date_sources(
    sources = censor_conditions,
    source_datasets = source_datasets,
    by_vars = by_vars,
    create_datetime = create_datetime,
    subject_keys = subject_keys,
    mode = "last",
    end_date_data = end_date_data,
    end_date_var = end_date_var,
    check_type = check_type
  ) %>%
    mutate(!!tmp_event := 0L)

  # determine variable to add from ADSL ----
  if (create_datetime) {
    date_var <- sym("ADTM")
    start_var <- sym("STARTDTM")
  } else {
    date_var <- sym("ADT")
    start_var <- sym("STARTDT")
  }
  adsl_vars <- exprs(
    !!!subject_keys,
    !!start_var := !!start_date
  )

  start_date_imputation_flag <- gsub("(DT|DTM)$", "DTF", as_name(start_date))
  if (start_date_imputation_flag %in% colnames(dataset_adsl) &&
    as_name(start_date) != start_date_imputation_flag) {
    adsl_vars <- exprs(
      !!!adsl_vars,
      STARTDTF = !!sym(start_date_imputation_flag)
    )
  }

  start_time_imputation_flag <- gsub("DTM$", "TMF", as_name(start_date))
  if (start_time_imputation_flag %in% colnames(dataset_adsl) &&
    as_name(start_date) != start_time_imputation_flag) {
    adsl_vars <- exprs(
      !!!adsl_vars,
      STARTTMF = !!sym(start_time_imputation_flag)
    )
  }

  adsl <- dataset_adsl %>%
    select(!!!adsl_vars)

  # create observations for new parameter ----
  new_param <- filter_extreme(
    bind_rows(event_data, censor_data),
    by_vars = c(subject_keys, by_vars),
    order = exprs(!!tmp_event),
    mode = "last",
    check_type = "none"
  ) %>%
    inner_join(
      adsl,
      by = vars2chr(subject_keys)
    ) %>%
    process_set_values_to(set_values_to) %>%
    mutate(!!date_var := pmax(!!date_var, !!start_var, na.rm = TRUE)) %>%
    remove_tmp_vars()

  if (!is.null(by_vars)) {
    if (!is.null(set_values_to$PARAMCD)) {
      assert_one_to_one(new_param, exprs(PARAMCD), by_vars)
    }

    # -vars2chr(by_vars) does not work for 3.5
    new_param <- select(new_param, !!!negate_vars(by_vars))
  }

  # check newly created parameter(s) do not already exist
  if (!is.null(set_values_to$PARAMCD) && !is.null(dataset)) {
    unique_params <- unique(new_param$PARAMCD)
    for (i in seq_along(unique_params)) {
      assert_param_does_not_exist(dataset, unique_params[i])
    }
  }

  # add new parameter to input dataset
  bind_rows(dataset, new_param) %>%
    new_admiral_df(metadata_from = dataset)
}

#' Select the First or Last Date from Several Sources
#'
#' Select for each subject the first or last observation with respect to a date
#' from a list of sources.
#'
#' @param sources Sources
#'
#'    A list of `tte_source()` objects is expected.
#'
#' @param source_datasets Source datasets
#'
#'   A named list of datasets is expected. The `dataset_name` field of
#'   `tte_source()` refers to the dataset provided in the list.
#'
#' @param by_vars By variables
#'
#'   If the parameter is specified, for each by group the observations are
#'   selected separately.
#'
#'   `r roxygen_param_by_vars()`
#'
#' @param create_datetime Create datetime variable?
#'
#'   If set to `TRUE`, variables `ADTM` is created. Otherwise, variables `ADT`
#'   is created.
#'
#' @param subject_keys Variables to uniquely identify a subject
#'
#'   A list of symbols created using `exprs()` is expected.
#'
#' @param mode Selection mode (first or last)
#'
#'   If `"first"` is specified, for each subject the first observation with
#'   respect to the date is included in the output dataset. If `"last"` is
#'   specified, the last observation is included in the output dataset.
#'
#' @permitted  `"first"`, `"last"`
#'
#' @param check_type Check uniqueness
#'
#'   If `"warning"`, `"message"`, or `"error"` is specified, the specified message is issued
#'   if the observations of the source datasets are not unique with respect to the
#'   by variables and the date and order specified in the `tte_source()` objects.
#'
#' @permitted `"none"`, `"warning"`, `"error"`, `"message"`
#'
#' @details The following steps are performed to create the output dataset:
#'
#'   \enumerate{ \item For each source dataset the observations as specified by
#'   the `filter` element are selected. Then for each subject the first or last
#'   observation (with respect to `date`) is selected.
#'
#'   \item The `ADT` variable is set to the variable specified by the
#'   \code{date} element. If the date variable is a datetime variable, only
#'   the datepart is copied. If the source variable is a character variable, it
#'   is converted to a date. If the date is incomplete, it is imputed as
#'   the first possible date.
#'
#'   \item The `CNSR` is added and set to the value of the \code{censor}
#'   element.
#'
#'   \item The selected observations of all source datasets are combined into a
#'   single dataset.
#'
#'   \item For each subject the first or last observation (with respect to the
#'   `ADT` variable) from the single dataset is selected. }
#'
#' @return A dataset with one observation per subject as described in the
#'   "Details" section.
#'
#' @keywords internal
#'
#' @examples
#' library(tibble)
#' library(dplyr, warn.conflicts = FALSE)
#' library(lubridate)
#'
#' adsl <- tribble(
#'   ~USUBJID, ~TRTSDT,           ~EOSDT,
#'   "01",     ymd("2020-12-06"), ymd("2021-03-06"),
#'   "02",     ymd("2021-01-16"), ymd("2021-02-03")
#' ) %>%
#'   mutate(STUDYID = "AB42")
#'
#' ae <- tribble(
#'   ~USUBJID, ~AESTDTC,     ~AESEQ, ~AEDECOD,
#'   "01",     "2021-01-03", 1,      "Flu",
#'   "01",     "2021-03-04", 2,      "Cough",
#'   "01",     "2021-01-01", 3,      "Flu"
#' ) %>%
#'   mutate(
#'     STUDYID = "AB42",
#'     AESTDT = ymd(AESTDTC)
#'   )
#'
#' ttae <- event_source(
#'   dataset_name = "ae",
#'   date = AESTDT,
#'   set_values_to = exprs(
#'     EVNTDESC = "AE",
#'     SRCDOM = "AE",
#'     SRCVAR = "AESTDTC",
#'     SRCSEQ = AESEQ
#'   )
#' )
#'
#' admiral:::filter_date_sources(
#'   sources = list(ttae),
#'   source_datasets = list(adsl = adsl, ae = ae),
#'   by_vars = exprs(AEDECOD),
#'   create_datetime = FALSE,
#'   subject_keys = get_admiral_option("subject_keys"),
#'   mode = "first",
#'   check_type = "none"
#' )
filter_date_sources <- function(sources,
                                source_datasets,
                                by_vars,
                                create_datetime = FALSE,
                                subject_keys,
                                mode,
                                end_date_data = NULL,
                                end_date_var = NULL,
                                check_type = "none") {
  assert_list_of(sources, "tte_source")
  assert_list_of(source_datasets, "data.frame")
  assert_logical_scalar(create_datetime)
  assert_vars(subject_keys)
  assert_character_scalar(
    mode,
    values = c("first", "last"),
    case_sensitive = FALSE
  )
  assert_data_frame(end_date_data, optional = TRUE)
  assert_symbol(end_date_var, optional = TRUE)
  if (create_datetime) {
    date_var <- sym("ADTM")
  } else {
    date_var <- sym("ADT")
  }

  data <- vector("list", length(sources))
  for (i in seq_along(sources)) {
    source_date <- sources[[i]]$date
    source_dataset <- source_datasets[[sources[[i]]$dataset_name]]
    if (is.symbol(source_date)) {
      source_date_var <- source_date
    } else {
      source_date_var <- get_new_tmp_var(dataset = source_dataset, prefix = "tmp_date")
      source_dataset <- mutate(
        source_dataset,
        !!source_date_var := !!source_date
      )
    }
    assert_date_var(
      dataset = source_dataset,
      var = !!source_date_var,
      dataset_name = sources[[i]]$dataset_name
    )

    if (!is.null(end_date_data) && sources[[i]]$consider_end_dates) {
      if (mode == "first") {
        # for events only the end date variable should be added but not CNSR
        new_vars <- exprs(!!end_date_var)
      } else {
        new_vars <- NULL
      }
      source_dataset <- derive_vars_merged(
        source_dataset,
        dataset_add = end_date_data,
        by_vars = c(subject_keys, by_vars),
        new_vars = new_vars
      ) %>%
        # use filter_out() in admiral 1.6
        filter(
          !(!!source_date_var > !!end_date_var) | is.na(!!source_date_var) |
            is.na(!!end_date_var)
        )
      keep_end_date_vars <- setdiff(syms(colnames(end_date_data)), c(subject_keys, by_vars))
    } else {
      keep_end_date_vars <- NULL
    }
    # wrap filter_extreme in tryCatch to catch duplicate records and create a message
    data[[i]] <- rlang::try_fetch(
      {
        source_dataset %>%
          filter_if(sources[[i]]$filter) %>%
          filter_extreme(
            order = c(exprs(!!source_date_var), sources[[i]]$order),
            by_vars = c(subject_keys, by_vars),
            mode = mode,
            check_type = check_type
          )
      },
      duplicate_records = function(cnd) {
        cnd_funs <- list(message = cli_inform, warning = cli_warn, error = cli_abort)
        cnd_funs[[check_type]](
          c(
            paste(
              "Dataset {.val {sources[[i]]$dataset_name}} contains duplicate",
              "records with respect to {.var {cnd$by_vars}}"
            ),
            i = "Run {.run admiral::get_duplicates_dataset()} to access the duplicate records"
          ),
          class = class(cnd))
        cnd_muffle(cnd)
        zap()
      }
    )
    # add date variable and accompanying variables
    if (create_datetime) {
      date_derv <- exprs(!!date_var := as_datetime(!!source_date_var))
    } else {
      date_derv <- exprs(!!date_var := date(!!source_date_var))
    }

    if ("CNSR" %in% colnames(data[[i]])) {
      # if CNSR is already available (from the end_date_data), use it otherwise
      # use the value from the tte_source object
      cnsr_val <- expr(coalesce(CNSR, sources[[i]]$censor))
    } else {
      cnsr_val <- expr(sources[[i]]$censor)
    }

    keep_end_date_vars <- intersect(keep_end_date_vars, syms(colnames(data[[i]])))
    data[[i]] <- mutate(
      data[[i]],
      !!!by_vars,
      !!!subject_keys,
      !!!sources[[i]]$set_values_to,
      CNSR = !!cnsr_val,
      !!!date_derv,
      !!!keep_end_date_vars,
      tmp_source_nr = i,
      .keep = "none"
    )
  }

  # put all source data into one dataset and select first or last date per subject
  data %>%
    bind_rows() %>%
    filter(!is.na(!!date_var)) %>%
    filter_extreme(
      by_vars = c(subject_keys, by_vars),
      order = exprs(!!date_var, tmp_source_nr),
      mode = mode,
      check_type = "none"
    ) %>%
    select(-tmp_source_nr)
}

#' Add By Groups to All Datasets if Necessary
#'
#' The function ensures that the by variables are contained in all source
#' datasets.
#'
#' @details
#'   1. The by groups are determined as the union of the by groups occurring in
#'   the source datasets.
#'   1. For all source datasets which do not contain the by variables the source
#'   dataset is replaced by the cartesian product of the source dataset and the
#'   by groups.
#'
#' @param source_datasets Source datasets
#'
#'   A named list of datasets is expected. Each dataset must contain either all
#'   by variables or none of the by variables.
#'
#' @param by_vars By variables
#'
#' `r roxygen_param_by_vars()`
#'
#'
#' @return The list of extended source datasets
#'
#' @examples
#' library(tibble)
#' library(dplyr, warn.conflicts = FALSE)
#' library(lubridate)
#'
#' adsl <- tribble(
#'   ~USUBJID, ~TRTSDT,           ~EOSDT,
#'   "01",     ymd("2020-12-06"), ymd("2021-03-06"),
#'   "02",     ymd("2021-01-16"), ymd("2021-02-03")
#' ) %>%
#'   mutate(STUDYID = "AB42")
#'
#' ae <- tribble(
#'   ~USUBJID, ~AESTDTC,           ~AESEQ, ~AEDECOD,
#'   "01",     "2021-01-03T10:56", 1,      "Flu",
#'   "01",     "2021-03-04",       2,      "Cough",
#'   "01",     "2021",             3,      "Flu"
#' ) %>%
#'   mutate(STUDYID = "AB42")
#'
#' extend_source_datasets(
#'   source_datasets = list(adsl = adsl, ae = ae),
#'   by_vars = exprs(AEDECOD)
#' )
#'
#' @noRd
extend_source_datasets <- function(source_datasets,
                                   by_vars) {
  assert_list_of(source_datasets, "data.frame")
  assert_vars(by_vars)
  # ensure that the by variables are contained in all source datasets #
  by_vars_chr <- vars2chr(by_vars)
  # determine which source datasets need to be extended #
  by_groups <- list()
  extend <- vector("list", length(source_datasets))
  for (i in seq_along(source_datasets)) {
    missing_by_vars <- setdiff(by_vars_chr, names(source_datasets[[i]]))
    if (length(missing_by_vars) == 0) {
      # all by variables are included in the source dataset #
      extend[[i]] <- FALSE
      by_groups <-
        append(
          by_groups,
          list(unique(select(
            source_datasets[[i]], !!!by_vars
          )))
        )
    } else if (!setequal(by_vars_chr, missing_by_vars)) {
      # only some of the by variables are included in the source dataset #
      cli_abort(c(
        "The source dataset must include all or none of the by variables.",
        i = paste(
          "Only {.var {setdiff(by_vars_chr, missing_by_vars)}} {?is/are} included in",
          "source dataset {.var {names(source_datasets)[[i]]}}."
        )
      ))
    } else {
      extend[[i]] <- TRUE
    }
  }
  if (length(by_groups) == 0) {
    cli_abort(paste(
      "The by variable{?s} {.var {by_vars_chr}} {?is/are} not contained in any",
      "of the source datasets."
    ))
  }
  # extend source datasets #
  by_groups <- unique(bind_rows(by_groups))
  for (i in seq_along(source_datasets)) {
    if (extend[[i]]) {
      source_datasets[[i]] <- crossing(by_groups, source_datasets[[i]])
    }
  }
  source_datasets
}

#' Create a `tte_source` Object
#'
#' The `tte_source` object is used to define events and possible censorings.
#'
#' @param dataset_name The name of the source dataset
#'
#'   The name refers to the dataset provided by the `source_datasets` parameter
#'   of `derive_param_tte()`.
#'
#' @param filter An unquoted condition for selecting the observations from
#'   `dataset` which are events or possible censoring time points.
#'
#'   `r roxygen_float_comparison()`
#'
#' @param date A variable or expression providing the date of the event or
#'   censoring. A date, or a datetime can be specified. An unquoted symbol or
#'   expression is expected.
#'
#'   Refer to `derive_vars_dt()` or `convert_dtc_to_dt()` to impute and derive a
#'   date from a date character vector to a date object.
#'
#' @param censor Censoring value
#'
#'   CDISC strongly recommends using `0` for events and positive integers for
#'   censoring.
#'
#' @param set_values_to A named list returned by `exprs()` defining the variables
#'   to be set for the event or censoring, e.g. `exprs(EVENTDESC = "DEATH",
#'   SRCDOM = "ADSL", SRCVAR = "DTHDT")`. The values must be a symbol, a
#'   character string, a numeric value, an expression, or `NA`.
#'
#' @param order Sort order
#'
#'   An optional named list returned by `exprs()` defining additional variables
#'   that the source dataset is sorted on after `date`.
#'
#' @permitted list of variables created by `exprs()` e.g. `exprs(ASEQ)`.
#'
#' @param consider_end_dates Should end dates be considered?
#'
#'   If end dates are considered, the records which are after the end date are
#'   ignored and the censor value specified for the end date takes precedence.
#'
#' @permitted [boolean]
#'
#' @keywords source_specifications
#' @family source_specifications
#'
#' @seealso [derive_param_tte()], [censor_source()], [event_source()]
#'
#' @return An object of class `tte_source`
tte_source <- function(dataset_name,
                       filter = NULL,
                       date,
                       censor = 0,
                       set_values_to = NULL,
                       order = order,
                       consider_end_dates = TRUE) {
  out <- list(
    dataset_name = assert_character_scalar(dataset_name),
    filter = assert_filter_cond(enexpr(filter), optional = TRUE),
    date = assert_expr(enexpr(date)),
    censor = assert_integer_scalar(censor),
    set_values_to = assert_expr_list(
      set_values_to,
      named = TRUE,
      optional = TRUE
    ),
    order = order,
    consider_end_dates = assert_logical_scalar(consider_end_dates)
  )
  class(out) <- c("tte_source", "source", "list")
  out
}

#' Create an `event_source` Object
#'
#' @description `event_source` objects are used to define events as input for the
#' `derive_param_tte()` function.
#'
#' **Note:** This is a wrapper function for the more generic `tte_source()`.
#'
#' @inheritParams tte_source
#'
#'
#' @family source_specifications
#' @keywords source_specifications
#'
#' @seealso [derive_param_tte()], [censor_source()]
#'
#' @export
#'
#' @return An object of class `event_source`, inheriting from class `tte_source`
#'
#' @examples
#' # Death event
#'
#' event_source(
#'   dataset_name = "adsl",
#'   filter = DTHFL == "Y",
#'   date = DTHDT,
#'   set_values_to = exprs(
#'     EVNTDESC = "DEATH",
#'     SRCDOM = "ADSL",
#'     SRCVAR = "DTHDT"
#'   )
#' )
event_source <- function(dataset_name,
                         filter = NULL,
                         date,
                         set_values_to = NULL,
                         order = NULL) {
  out <- tte_source(
    dataset_name = assert_character_scalar(dataset_name),
    filter = !!enexpr(filter),
    date = !!assert_expr(enexpr(date)),
    censor = 0,
    set_values_to = set_values_to,
    order = order,
    consider_end_dates = TRUE
  )
  class(out) <- c("event_source", class(out))
  out
}

#' Create a `censor_source` Object
#'
#' @description `censor_source` objects are used to define censorings as input for the
#' `derive_param_tte()` function.
#'
#' **Note:** This is a wrapper function for the more generic `tte_source()`.
#'
#' @inheritParams tte_source
#'
#'
#' @family source_specifications
#' @keywords source_specifications
#'
#' @seealso [derive_param_tte()], [event_source()]
#'
#' @export
#'
#' @return An object of class `censor_source`, inheriting from class `tte_source`
#'
#' @examples
#' # Last study date known alive censor
#'
#' censor_source(
#'   dataset_name = "adsl",
#'   date = LSTALVDT,
#'   set_values_to = exprs(
#'     EVNTDESC = "ALIVE",
#'     SRCDOM = "ADSL",
#'     SRCVAR = "LSTALVDT"
#'   )
#' )
censor_source <- function(dataset_name,
                          filter = NULL,
                          date,
                          censor = 1,
                          set_values_to = NULL,
                          order = NULL,
                          consider_end_dates = TRUE) {
  out <- tte_source(
    dataset_name = assert_character_scalar(dataset_name),
    filter = !!enexpr(filter),
    date = !!assert_expr(enexpr(date)),
    censor = assert_integer_scalar(censor, subset = "positive"),
    set_values_to = set_values_to,
    order = order,
    consider_end_dates = assert_logical_scalar(consider_end_dates)
  )
  class(out) <- c("censor_source", class(out))
  out
}

#' List all `tte_source` Objects Available in a Package
#'
#' @param package The name of the package in which to search for `tte_source` objects
#'
#' @return
#' A `data.frame` where each row corresponds to one `tte_source` object or `NULL`
#' if `package` does not contain any `tte_source` objects
#'
#'
#' @export
#'
#' @family other_advanced
#' @keywords other_advanced
#'
#' @examples
#' list_tte_source_objects()
list_tte_source_objects <- function(package = "admiral") {
  assert_character_scalar(package)

  if (!requireNamespace(package, quietly = TRUE)) {
    cli_abort(paste(
      "No package called {.pkg {package}} is installed and hence no {.cls tte_source}",
      "objects are available."
    ))
  }

  # Get all `tte_source` objects exported by `package`
  exports <- getNamespaceExports(package)
  is_tte_source <- map_lgl(exports, function(obj_name) {
    inherits(getExportedValue(package, obj_name), "tte_source")
  })
  tte_sources <- exports[is_tte_source]

  rows <- lapply(tte_sources, function(obj_name) {
    obj <- getExportedValue(package, obj_name)
    data.frame(
      object = obj_name,
      dataset_name = obj$dataset_name,
      filter = as_label(obj$filter),
      date = as_name(obj$date),
      censor = obj$censor,
      set_values_to = paste(
        paste(
          names(obj$set_values_to),
          map_chr(obj$set_values_to, as_label),
          sep = ": "
        ),
        collapse = "<br>"
      ),
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, rows)
}
