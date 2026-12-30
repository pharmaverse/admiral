# Build the benchmark fixtures at a given subject-scale factor.
#
# `make_bench_data(times)` returns a list of SDTM + ADaM datasets replicated to
# `times` the original number of subjects (see `scale_subjects()`), plus a few
# pre-built fixtures that several derivations need (a de-duplicated BDS frame
# for the `derive_param_*` family, a grading-ready lab frame, etc.).

suppressPackageStartupMessages({
  library(admiral)
  library(dplyr)
  library(lubridate)
  library(tibble)
  library(tidyr)
})

get_data <- function(name, pkg) {
  e <- new.env()
  utils::data(list = name, package = pkg, envir = e)
  get(name, envir = e)
}

make_bench_data <- function(times = 1L, verbose = TRUE) {
  sdtm_names <- c("dm", "vs", "lb", "ae", "ex", "cm", "mh", "pc", "ds", "sv", "eg", "suppdm")
  adam_names <- c("adsl", "adae", "adlb", "advs", "adeg", "adex", "adcm", "admh", "adpc")

  d <- list()
  for (n in sdtm_names) d[[n]] <- admiral::convert_blanks_to_na(get_data(n, "pharmaversesdtm"))
  for (n in adam_names) d[[n]] <- get_data(n, "pharmaverseadam")

  if (times > 1L) d <- lapply(d, scale_subjects, times = times)

  # ---- derived fixtures -------------------------------------------------
  d$adsl_small <- d$adsl %>%
    select(STUDYID, USUBJID, TRTSDT, TRTEDT, TRTSDTM, TRTEDTM, TRT01A, TRT01P, AGE, SEX, RACE)

  # Principal BDS frame: ADVS trimmed, with ADTM / AVALU / ATPTN kept.
  d$bds <- d$advs %>%
    mutate(ADTM = as.POSIXct(ADT), AVALU = VSSTRESU) %>%
    select(
      STUDYID, USUBJID, PARAMCD, PARAM, PARAMN, AVISIT, AVISITN, ATPTN, AVAL, AVALU,
      ADT, ADTM, ADY, ABLFL, BASE, CHG, ANRLO, ANRHI, DTYPE, BASETYPE, VISIT, VISITNUM
    )

  # A BDS frame with a guaranteed unique (USUBJID, AVISIT, ATPTN, PARAMCD) key,
  # which the derive_param_* / derive_vars_computed family requires.
  d$bds_param <- d$bds %>%
    filter(is.na(DTYPE)) %>%
    distinct(STUDYID, USUBJID, AVISIT, ATPTN, PARAMCD, .keep_all = TRUE) %>%
    mutate(AVALU = "mmHg")

  # Same, relabelled so that compute_qtc() sees QT/RR in msec.
  d$bds_qt <- d$bds_param %>%
    filter(PARAMCD %in% c("SYSBP", "DIABP")) %>%
    mutate(
      PARAMCD = recode(PARAMCD, SYSBP = "QT", DIABP = "RR"),
      AVALU = "msec"
    )

  # OCCDS working copy
  d$occ <- d$adae %>%
    select(
      STUDYID, USUBJID, AETERM, AEDECOD, AEBODSYS, AESEV, AESER, AEOUT,
      AESTDTC, AEENDTC, ASTDT, AENDT, ASTDTM, AENDTM,
      TRTSDT, TRTEDT, TRTSDTM, TRTEDTM, AESEQ, ASTDY
    )

  # Queries dataset for derive_vars_query()
  d$queries <- tibble::tribble(
    ~PREFIX, ~GRPNAME,         ~SRCVAR,   ~TERMCHAR,                   ~GRPID,
    "SMQ01", "Pseudo Query",   "AEDECOD", "APPLICATION SITE ERYTHEMA", 1L,
    "SMQ01", "Pseudo Query",   "AEDECOD", "APPLICATION SITE PRURITUS", 1L,
    "SMQ02", "Pseudo Query 2", "AEDECOD", "DIARRHOEA",                 2L
  ) %>% mutate(TERMNUM = NA_integer_)

  # Grading metadata for derive_var_atoxgr_dir()
  d$grade_lb <- d$adlb %>%
    mutate(AVALU = LBSTRESU) %>%
    select(
      STUDYID, USUBJID, PARAMCD, PARAM, AVAL, AVALU, ANRLO, ANRHI,
      ATOXDSCL, ATOXDSCH, ADT, AVISIT, SEX, AGE, BASE, BNRIND
    )

  d$visit_ref <- d$bds %>%
    distinct(PARAMCD, AVISIT, AVISITN) %>%
    filter(!is.na(AVISITN))

  # BDS without ADT, for derive_locf_records() (its ref dataset has no ADT)
  d$bds_locf <- d$bds %>%
    filter(!is.na(AVISITN)) %>%
    select(STUDYID, USUBJID, PARAMCD, AVISIT, AVISITN, AVAL)

  d$ex_dose <- d$adex %>%
    filter(!is.na(ASTDT), !is.na(AENDT)) %>%
    select(STUDYID, USUBJID, EXDOSFRQ, ASTDT, AENDT, EXDOSE) %>%
    mutate(EXDOSFRQ = "QD") %>%
    slice_head(n = min(2000L, nrow(.)))

  if (verbose) {
    message(sprintf(
      "  data @ %dx: adsl=%s bds=%s bds_param=%s adlb=%s occ=%s lb=%s vs=%s",
      times, nrow(d$adsl), nrow(d$bds), nrow(d$bds_param), nrow(d$adlb),
      nrow(d$occ), nrow(d$lb), nrow(d$vs)
    ))
  }
  d$.times <- times
  d
}

# Named function required by create_query_data()'s `get_terms_fun` contract.
bench_get_terms <- function(basket_select, version, keep_id, temp_env) {
  data.frame(
    SRCVAR = "AEDECOD",
    GRPNAME = "Q1",
    TERMCHAR = c("DIARRHOEA", "NAUSEA", "VOMITING"),
    stringsAsFactors = FALSE
  )
}
