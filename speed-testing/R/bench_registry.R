# Registry of per-function benchmarks.
#
# Every entry is
#   list(name = <exported function benchmarked>,
#        group = <coarse family>,
#        n = function(d) <rows of the principal input>,
#        fn = function(d) <the call>)
#
# `d` is the fixture list from `make_bench_data()`. Benchmarks are written so
# that the same call is valid at every scale factor, which is what lets
# `03_scaling.R` estimate the empirical complexity of each function.
#
# Constructors (`event()`, `params()`, `*_source()`), option getters, printers
# and `use_ad_template()` are deliberately excluded: they are O(1) and never
# appear in a profile.

suppressPackageStartupMessages({
  library(admiral)
  library(dplyr)
  library(lubridate)
  library(stringr)
})

bm <- function(name, group, fn, n = function(d) nrow(d$bds)) {
  list(name = name, group = group, fn = fn, n = n)
}

n_bds <- function(d) nrow(d$bds)
n_occ <- function(d) nrow(d$occ)
n_adsl <- function(d) nrow(d$adsl)
n_vs <- function(d) nrow(d$vs)
n_lb <- function(d) nrow(d$lb)
n_ae <- function(d) nrow(d$ae)

BENCHMARKS <- list(

  # ---------------------------------------------------------------- dates --
  bm("derive_vars_dt", "datetime", n = n_vs, function(d) {
    derive_vars_dt(d$vs, new_vars_prefix = "A", dtc = VSDTC)
  }),
  bm("derive_vars_dt (imputed)", "datetime", n = n_vs, function(d) {
    derive_vars_dt(d$vs, new_vars_prefix = "A", dtc = VSDTC, highest_imputation = "M")
  }),
  bm("derive_vars_dtm", "datetime", n = n_vs, function(d) {
    derive_vars_dtm(d$vs, new_vars_prefix = "A", dtc = VSDTC)
  }),
  bm("derive_vars_dtm (imputed)", "datetime", n = n_vs, function(d) {
    derive_vars_dtm(d$vs, new_vars_prefix = "A", dtc = VSDTC, highest_imputation = "M")
  }),
  bm("derive_vars_dtm_to_dt", "datetime", n = n_bds, function(d) {
    derive_vars_dtm_to_dt(d$bds, source_vars = exprs(ADTM))
  }),
  bm("derive_vars_dtm_to_tm", "datetime", n = n_bds, function(d) {
    derive_vars_dtm_to_tm(d$bds, source_vars = exprs(ADTM))
  }),
  bm("derive_vars_dy", "datetime", n = n_bds, function(d) {
    derive_vars_dy(d$bds, reference_date = ADT, source_vars = exprs(ADT))
  }),
  bm("derive_vars_duration", "datetime", n = n_occ, function(d) {
    derive_vars_duration(d$occ,
      new_var = ADURN, new_var_unit = ADURU,
      start_date = ASTDT, end_date = AENDT
    )
  }),
  bm("compute_duration", "datetime", n = n_occ, function(d) {
    compute_duration(d$occ$ASTDT, d$occ$AENDT)
  }),
  bm("impute_dtc_dt", "datetime", n = n_vs, function(d) {
    impute_dtc_dt(d$vs$VSDTC, highest_imputation = "M")
  }),
  bm("impute_dtc_dtm", "datetime", n = n_vs, function(d) {
    impute_dtc_dtm(d$vs$VSDTC, highest_imputation = "M")
  }),
  bm("convert_dtc_to_dt", "datetime", n = n_vs, function(d) {
    convert_dtc_to_dt(d$vs$VSDTC)
  }),
  bm("convert_dtc_to_dtm", "datetime", n = n_vs, function(d) {
    convert_dtc_to_dtm(d$vs$VSDTC)
  }),
  bm("convert_date_to_dtm", "datetime", n = n_bds, function(d) {
    convert_date_to_dtm(d$bds$ADT)
  }),
  bm("compute_dtf", "datetime", n = n_vs, function(d) {
    compute_dtf(d$vs$VSDTC, ymd(impute_dtc_dt(d$vs$VSDTC, highest_imputation = "M")))
  }),
  bm("compute_tmf", "datetime", n = n_vs, function(d) {
    compute_tmf(d$vs$VSDTC, ymd_hms(impute_dtc_dtm(d$vs$VSDTC, highest_imputation = "M")))
  }),
  bm("convert_xxtpt_to_hours", "datetime", n = n_bds, function(d) {
    convert_xxtpt_to_hours(head(rep(c("PT1H", "PT30M", "P1D"), length.out = nrow(d$bds)), nrow(d$bds)))
  }),

  # ------------------------------------------------------------- BDS core --
  bm("derive_var_base", "bds", function(d) {
    derive_var_base(select(d$bds_param, -BASE),
      by_vars = exprs(STUDYID, USUBJID, PARAMCD, ATPTN)
    )
  }, n = function(d) nrow(d$bds_param)),
  bm("derive_var_chg", "bds", function(d) derive_var_chg(d$bds)),
  bm("derive_var_pchg", "bds", function(d) derive_var_pchg(d$bds)),
  bm("derive_var_anrind", "bds", function(d) derive_var_anrind(d$bds)),
  bm("derive_var_analysis_ratio", "bds", function(d) {
    derive_var_analysis_ratio(d$bds, numer_var = AVAL, denom_var = BASE)
  }),
  bm("derive_var_shift", "bds", function(d) {
    derive_var_shift(mutate(d$bds, BNRIND = "NORMAL", ANRIND = "HIGH"),
      new_var = SHIFT1, from_var = BNRIND, to_var = ANRIND
    )
  }),
  bm("derive_vars_cat", "bds", function(d) {
    derive_vars_cat(d$bds, definition = exprs(
      ~condition,   ~AVALCAT1, ~AVALCA1N,
      AVAL >= 160, ">=160 mmHg", 1,
      AVAL < 160,  "<160 mmHg", 2
    ))
  }),
  bm("derive_vars_crit_flag", "bds", function(d) {
    derive_vars_crit_flag(d$bds, condition = AVAL > 100, description = "AVAL > 100")
  }),
  bm("derive_var_obs_number", "bds", function(d) {
    derive_var_obs_number(d$bds,
      by_vars = exprs(STUDYID, USUBJID),
      order = exprs(PARAMCD, ADT), new_var = ASEQ
    )
  }),
  bm("derive_var_extreme_flag", "bds", function(d) {
    derive_var_extreme_flag(d$bds,
      by_vars = exprs(STUDYID, USUBJID, PARAMCD),
      order = exprs(ADT, AVISITN), new_var = LASTFL, mode = "last"
    )
  }),
  bm("derive_var_extreme_flag (flag_all)", "bds", function(d) {
    derive_var_extreme_flag(d$bds,
      by_vars = exprs(STUDYID, USUBJID, PARAMCD),
      order = exprs(ADT), new_var = LASTFL, mode = "last", flag_all = TRUE
    )
  }),
  bm("derive_var_ontrtfl", "bds", function(d) {
    derive_var_ontrtfl(
      left_join(d$bds, select(d$adsl, USUBJID, TRTSDT, TRTEDT), by = "USUBJID"),
      start_date = ADT, ref_start_date = TRTSDT, ref_end_date = TRTEDT
    )
  }),
  bm("derive_var_relative_flag", "bds", function(d) {
    derive_var_relative_flag(d$bds,
      by_vars = exprs(STUDYID, USUBJID, PARAMCD), order = exprs(ADT),
      new_var = POSTFL, condition = ABLFL == "Y", mode = "first",
      selection = "after", inclusive = FALSE
    )
  }),
  bm("derive_basetype_records", "bds", function(d) {
    derive_basetype_records(d$bds, basetypes = rlang::exprs(
      "LAST" = AVISITN > 0, "FIRST" = AVISITN <= 0
    ))
  }),
  bm("derive_summary_records", "bds", function(d) {
    derive_summary_records(d$bds,
      dataset_add = d$bds,
      by_vars = exprs(STUDYID, USUBJID, PARAMCD, AVISIT),
      set_values_to = exprs(AVAL = mean(AVAL, na.rm = TRUE), DTYPE = "AVERAGE")
    )
  }),
  bm("derive_expected_records", "bds", function(d) {
    derive_expected_records(d$bds,
      dataset_ref = d$visit_ref,
      by_vars = exprs(STUDYID, USUBJID),
      set_values_to = exprs(DTYPE = "DERIVED")
    )
  }),
  bm("derive_locf_records", "bds", function(d) {
    derive_locf_records(
      d$bds_locf,
      dataset_ref = d$visit_ref,
      by_vars = exprs(STUDYID, USUBJID, PARAMCD),
      order = exprs(AVISITN, AVISIT)
    )
  }, n = function(d) nrow(d$bds_locf)),
  bm("transform_range", "bds", function(d) {
    transform_range(d$bds$AVAL, source_range = c(0, 300), target_range = c(0, 100))
  }),
  bm("derive_var_merged_summary", "bds", function(d) {
    derive_var_merged_summary(d$bds,
      dataset_add = d$bds,
      by_vars = exprs(STUDYID, USUBJID, PARAMCD),
      new_vars = exprs(MEANAVAL = mean(AVAL, na.rm = TRUE))
    )
  }),

  # ------------------------------------------------------------ merge/join --
  bm("derive_vars_merged (adsl)", "merge", function(d) {
    derive_vars_merged(d$bds,
      dataset_add = d$adsl_small,
      by_vars = exprs(STUDYID, USUBJID),
      new_vars = exprs(TRTSDT, TRTEDT, TRT01A)
    )
  }),
  bm("derive_vars_merged (order+mode)", "merge", function(d) {
    derive_vars_merged(d$adsl,
      dataset_add = d$bds,
      by_vars = exprs(STUDYID, USUBJID),
      order = exprs(ADT), mode = "last",
      new_vars = exprs(LASTVAL = AVAL)
    )
  }, n = n_bds),
  bm("derive_vars_merged_lookup", "merge", n = n_vs, function(d) {
    derive_vars_merged_lookup(d$vs,
      dataset_add = distinct(d$vs, VSTESTCD, VSTEST),
      by_vars = exprs(VSTESTCD), new_vars = exprs(VSTEST2 = VSTEST),
      print_not_mapped = FALSE
    )
  }),
  bm("derive_vars_merged_summary", "merge", function(d) {
    derive_vars_merged_summary(d$bds,
      dataset_add = d$bds,
      by_vars = exprs(STUDYID, USUBJID, PARAMCD),
      new_vars = exprs(MEANAVAL = mean(AVAL, na.rm = TRUE))
    )
  }),
  bm("derive_var_merged_exist_flag", "merge", n = n_adsl, function(d) {
    derive_var_merged_exist_flag(d$adsl,
      dataset_add = d$occ,
      by_vars = exprs(STUDYID, USUBJID),
      new_var = AEFL, condition = AESER == "Y"
    )
  }),
  bm("derive_vars_joined (bds x adsl)", "join", function(d) {
    derive_vars_joined(d$bds,
      dataset_add = d$adsl_small,
      by_vars = exprs(STUDYID, USUBJID),
      join_type = "all",
      new_vars = exprs(TRTSDT), filter_join = ADT >= TRTSDT
    )
  }),
  bm("derive_vars_joined (self, within subject)", "join", n = n_occ, function(d) {
    derive_vars_joined(d$occ,
      dataset_add = d$occ,
      by_vars = exprs(STUDYID, USUBJID),
      order = exprs(ASTDT), join_vars = exprs(ASTDT),
      join_type = "before", new_vars = exprs(PREVDT = ASTDT), mode = "last"
    )
  }),
  bm("derive_vars_joined_summary", "join", n = n_occ, function(d) {
    derive_vars_joined_summary(d$occ,
      dataset_add = d$occ,
      by_vars = exprs(STUDYID, USUBJID),
      order = exprs(ASTDT), join_vars = exprs(ASTDT),
      join_type = "before",
      new_vars = exprs(NPRIOR = n())
    )
  }),
  bm("derive_var_joined_exist_flag", "join", n = n_occ, function(d) {
    derive_var_joined_exist_flag(d$occ,
      dataset_add = d$occ,
      by_vars = exprs(STUDYID, USUBJID),
      order = exprs(ASTDT), join_vars = exprs(ASTDT), join_type = "after",
      new_var = ANYAFTFL, filter_join = ASTDT.join > ASTDT
    )
  }),
  bm("filter_joined", "join", n = n_occ, function(d) {
    filter_joined(d$occ,
      dataset_add = d$occ,
      by_vars = exprs(STUDYID, USUBJID),
      join_vars = exprs(ASTDT), join_type = "after", order = exprs(ASTDT),
      filter_join = ASTDT.join > ASTDT
    )
  }),
  bm("derive_vars_transposed", "merge", n = n_vs, function(d) {
    derive_vars_transposed(
      distinct(d$vs, STUDYID, USUBJID),
      dataset_merge = select(d$vs, STUDYID, USUBJID, VSTESTCD, VSSTRESN) %>%
        distinct(STUDYID, USUBJID, VSTESTCD, .keep_all = TRUE),
      by_vars = exprs(STUDYID, USUBJID),
      key_var = VSTESTCD, value_var = VSSTRESN
    )
  }),
  bm("derive_var_merged_ef_msrc", "merge", n = n_adsl, function(d) {
    derive_var_merged_ef_msrc(d$adsl,
      by_vars = exprs(STUDYID, USUBJID),
      flag_events = list(
        flag_event(dataset_name = "ae", condition = AESER == "Y"),
        flag_event(dataset_name = "vs", condition = VSTESTCD == "SYSBP")
      ),
      source_datasets = list(ae = d$ae, vs = d$vs),
      new_var = ANYFL
    )
  }),

  # -------------------------------------------------------- extreme/events --
  bm("filter_extreme", "extreme", function(d) {
    filter_extreme(d$bds,
      by_vars = exprs(STUDYID, USUBJID, PARAMCD),
      order = exprs(ADT), mode = "last"
    )
  }),
  bm("filter_relative", "extreme", function(d) {
    filter_relative(d$bds,
      by_vars = exprs(STUDYID, USUBJID, PARAMCD), order = exprs(ADT),
      condition = ABLFL == "Y", mode = "first", selection = "after", inclusive = TRUE
    )
  }),
  bm("filter_exist", "extreme", n = n_adsl, function(d) {
    filter_exist(d$adsl,
      dataset_add = d$occ, by_vars = exprs(STUDYID, USUBJID),
      filter_add = AESER == "Y"
    )
  }),
  bm("filter_not_exist", "extreme", n = n_adsl, function(d) {
    filter_not_exist(d$adsl,
      dataset_add = d$occ, by_vars = exprs(STUDYID, USUBJID),
      filter_add = AESER == "Y"
    )
  }),
  bm("derive_extreme_records", "extreme", function(d) {
    derive_extreme_records(d$bds,
      dataset_add = d$bds,
      by_vars = exprs(STUDYID, USUBJID, PARAMCD),
      order = exprs(ADT), mode = "last",
      set_values_to = exprs(DTYPE = "LOV")
    )
  }),
  bm("derive_extreme_event", "extreme", n = n_adsl, function(d) {
    derive_extreme_event(
      dataset = d$adsl_small,
      by_vars = exprs(STUDYID, USUBJID),
      events = list(
        event(dataset_name = "bds", condition = AVAL > 140, set_values_to = exprs(AVALC = "HIGH")),
        event(dataset_name = "bds", condition = !is.na(AVAL), set_values_to = exprs(AVALC = "ANY"))
      ),
      source_datasets = list(bds = d$bds),
      order = exprs(ADT), mode = "last",
      set_values_to = exprs(PARAMCD = "WSTRES")
    )
  }),
  bm("derive_vars_extreme_event", "extreme", n = n_adsl, function(d) {
    derive_vars_extreme_event(
      dataset = d$adsl_small,
      by_vars = exprs(STUDYID, USUBJID),
      events = list(
        event(dataset_name = "bds", condition = AVAL > 140, set_values_to = exprs(AVALC = "HIGH")),
        event(dataset_name = "bds", condition = !is.na(AVAL), set_values_to = exprs(AVALC = "ANY"))
      ),
      source_datasets = list(bds = d$bds),
      order = exprs(ADT), mode = "last",
      new_vars = exprs(LSTSTAT = AVALC)
    )
  }),
  # NOTE: derive_param_extreme_record(), derive_var_extreme_dt(),
  # derive_var_extreme_dtm() and derive_var_dthcaus() are defunct as of
  # admiral 1.2.0 and are therefore not benchmarked; their replacements
  # (derive_extreme_event() / derive_vars_extreme_event()) are.

  # -------------------------------------------------------------- params ---
  bm("derive_param_computed", "param", n = function(d) nrow(d$bds_param), function(d) {
    derive_param_computed(d$bds_param,
      by_vars = exprs(STUDYID, USUBJID, AVISIT, ATPTN),
      parameters = c("SYSBP", "DIABP"),
      set_values_to = exprs(
        AVAL = (AVAL.SYSBP + 2 * AVAL.DIABP) / 3,
        PARAMCD = "MAP2", PARAM = "Mean Arterial Pressure"
      )
    )
  }),
  bm("derive_vars_computed", "param", n = function(d) nrow(d$bds_param), function(d) {
    derive_vars_computed(d$bds_param,
      dataset_add = d$bds_param,
      by_vars = exprs(STUDYID, USUBJID, AVISIT, ATPTN),
      parameters = c("SYSBP", "DIABP"),
      new_vars = exprs(MAP3 = (AVAL.SYSBP + 2 * AVAL.DIABP) / 3)
    )
  }),
  bm("derive_param_bmi", "param", n = function(d) nrow(d$bds_param), function(d) {
    derive_param_bmi(
      mutate(d$bds_param, AVALU = if_else(PARAMCD == "WEIGHT", "kg", "cm")),
      by_vars = exprs(STUDYID, USUBJID, AVISIT, ATPTN),
      set_values_to = exprs(PARAMCD = "BMI2"),
      get_unit_expr = AVALU, constant_by_vars = exprs(USUBJID)
    )
  }),
  bm("derive_param_bsa", "param", n = function(d) nrow(d$bds_param), function(d) {
    derive_param_bsa(
      mutate(d$bds_param, AVALU = if_else(PARAMCD == "WEIGHT", "kg", "cm")),
      by_vars = exprs(STUDYID, USUBJID, AVISIT, ATPTN),
      method = "Mosteller", set_values_to = exprs(PARAMCD = "BSA2"),
      get_unit_expr = AVALU, constant_by_vars = exprs(USUBJID)
    )
  }),
  bm("derive_param_map", "param", n = function(d) nrow(d$bds_param), function(d) {
    derive_param_map(d$bds_param,
      by_vars = exprs(STUDYID, USUBJID, AVISIT, ATPTN),
      set_values_to = exprs(PARAMCD = "MAP4"), get_unit_expr = AVALU
    )
  }),
  bm("derive_param_qtc", "param", n = function(d) nrow(d$bds_qt), function(d) {
    derive_param_qtc(d$bds_qt,
      by_vars = exprs(STUDYID, USUBJID, AVISIT, ATPTN),
      method = "Bazett", set_values_to = exprs(PARAMCD = "QTCBR2"),
      get_unit_expr = AVALU
    )
  }),
  bm("derive_param_rr", "param", n = function(d) nrow(d$bds_qt), function(d) {
    derive_param_rr(
      mutate(d$bds_qt, PARAMCD = if_else(PARAMCD == "QT", "HR", PARAMCD)),
      by_vars = exprs(STUDYID, USUBJID, AVISIT, ATPTN),
      set_values_to = exprs(PARAMCD = "RR2"), get_unit_expr = "beats/min"
    )
  }),
  bm("derive_param_wbc_abs", "param", n = function(d) nrow(d$bds_param), function(d) {
    derive_param_wbc_abs(
      mutate(d$bds_param,
        PARAMCD = recode(PARAMCD, SYSBP = "WBC", DIABP = "LYMLE"),
        PARAM = PARAMCD,
        AVALU = if_else(PARAMCD == "WBC", "10^9/L", "%")
      ),
      by_vars = exprs(STUDYID, USUBJID, AVISIT, ATPTN),
      set_values_to = exprs(PARAMCD = "LYMPH", PARAM = "Lymphocytes Abs"),
      get_unit_expr = AVALU, wbc_code = "WBC", diff_code = "LYMLE",
      diff_type = "fraction"
    )
  }),
  bm("derive_param_framingham", "param", n = function(d) nrow(d$bds_param), function(d) {
    derive_param_framingham(
      d$bds_param %>%
        mutate(PARAMCD = recode(PARAMCD, DIABP = "CHOL", PULSE = "CHOLHDL")) %>%
        left_join(select(d$adsl, USUBJID, AGE, SEX), by = "USUBJID") %>%
        mutate(
          SMOKEFL = "N", DIABETFL = "N", TRTHYPFL = "N",
          AVALU = recode(PARAMCD, SYSBP = "mmHg", CHOL = "mg/dL", CHOLHDL = "mg/dL",
            .default = "mmHg")
        ),
      by_vars = exprs(STUDYID, USUBJID, AVISIT, ATPTN),
      set_values_to = exprs(PARAMCD = "FCVD101"),
      get_unit_expr = AVALU
    )
  }),
  bm("derive_param_doseint", "param", n = function(d) nrow(d$adex), function(d) {
    derive_param_doseint(
      d$adex %>%
        filter(PARAMCD %in% c("TDOSE", "TPDOSE")) %>%
        distinct(STUDYID, USUBJID, PARAMCD, .keep_all = TRUE),
      by_vars = exprs(STUDYID, USUBJID),
      set_values_to = exprs(PARAMCD = "TNDOSINT"),
      tadm_code = "TDOSE", tpadm_code = "TPDOSE"
    )
  }),
  bm("derive_param_exist_flag", "param", n = n_adsl, function(d) {
    derive_param_exist_flag(
      dataset_ref = d$adsl_small,
      dataset_add = d$occ,
      condition = AESER == "Y",
      set_values_to = exprs(PARAMCD = "AESERFL")
    )
  }),
  bm("derive_param_exposure", "param", n = function(d) nrow(d$adex), function(d) {
    derive_param_exposure(
      dataset = d$adex,
      dataset_add = d$adex,
      by_vars = exprs(STUDYID, USUBJID),
      input_code = "DOSE",
      set_values_to = exprs(PARAMCD = "TDOSE2", AVAL = sum(AVAL, na.rm = TRUE))
    )
  }),
  bm("derive_param_tte", "param", n = n_adsl, function(d) {
    derive_param_tte(
      dataset_adsl = d$adsl,
      source_datasets = list(adsl = d$adsl, ae = d$occ),
      start_date = TRTSDT,
      event_conditions = list(event_source(
        dataset_name = "ae", date = ASTDT, filter = AESER == "Y",
        set_values_to = exprs(EVNTDESC = "AE", SRCDOM = "ADAE")
      )),
      censor_conditions = list(censor_source(
        dataset_name = "adsl", date = TRTEDT,
        set_values_to = exprs(EVNTDESC = "LAST", SRCDOM = "ADSL")
      )),
      set_values_to = exprs(PARAMCD = "TTAE")
    )
  }),

  # --------------------------------------------------------------- OCCDS ---
  bm("derive_var_trtemfl", "occds", n = n_occ, function(d) {
    derive_var_trtemfl(d$occ,
      start_date = ASTDTM, end_date = AENDTM,
      trt_start_date = TRTSDTM, trt_end_date = TRTEDTM
    )
  }),
  bm("derive_vars_query", "occds", n = n_occ, function(d) {
    derive_vars_query(d$occ, d$queries)
  }),
  bm("create_query_data", "occds", n = function(d) nrow(d$queries), function(d) {
    create_query_data(
      queries = list(query(
        prefix = "SMQ01", name = "Q1",
        definition = basket_select(name = "x", scope = "NARROW", type = "smq")
      )),
      get_terms_fun = bench_get_terms,
      version = "27.0"
    )
  }),
  bm("derive_vars_atc", "occds", n = function(d) nrow(d$cm), function(d) {
    cm2 <- mutate(d$cm, CMREFID = as.character(CMSEQ))
    facm <- cm2 %>%
      transmute(STUDYID, USUBJID,
        FAREFID = CMREFID, FATESTCD = "CMATC1CD",
        FASTRESC = substr(CMDECOD, 1, 1), FASEQ = CMSEQ
      ) %>%
      filter(!is.na(FASTRESC)) %>%
      distinct(STUDYID, USUBJID, FAREFID, FATESTCD, .keep_all = TRUE)
    derive_vars_atc(cm2, dataset_facm = facm, value_var = FASTRESC)
  }),

  # ------------------------------------------------------------- grading ---
  bm("derive_var_atoxgr_dir (low)", "grading", n = function(d) nrow(d$grade_lb), function(d) {
    derive_var_atoxgr_dir(d$grade_lb,
      new_var = ATOXGRL, tox_description_var = ATOXDSCL,
      meta_criteria = atoxgr_criteria_ctcv5, criteria_direction = "L",
      get_unit_expr = AVALU
    )
  }),
  bm("derive_var_atoxgr", "grading", n = function(d) nrow(d$grade_lb), function(d) {
    derive_var_atoxgr(
      derive_var_atoxgr_dir(
        derive_var_atoxgr_dir(d$grade_lb,
          new_var = ATOXGRL, tox_description_var = ATOXDSCL,
          meta_criteria = atoxgr_criteria_ctcv5, criteria_direction = "L",
          get_unit_expr = AVALU, low_indicator = "LOW"
        ),
        new_var = ATOXGRH, tox_description_var = ATOXDSCH,
        meta_criteria = atoxgr_criteria_ctcv5, criteria_direction = "H",
        get_unit_expr = AVALU, high_indicator = "HIGH"
      )
    )
  }),

  # ------------------------------------------------------------ utilities --
  bm("convert_blanks_to_na", "util", n = n_vs, function(d) convert_blanks_to_na(d$vs)),
  bm("convert_na_to_blanks", "util", n = n_vs, function(d) convert_na_to_blanks(d$vs)),
  bm("extract_duplicate_records", "util", function(d) {
    extract_duplicate_records(d$bds, by_vars = exprs(STUDYID, USUBJID, PARAMCD, AVISIT, ADT))
  }),
  bm("signal_duplicate_records (clean)", "util", function(d) {
    signal_duplicate_records(d$bds,
      by_vars = exprs(STUDYID, USUBJID, PARAMCD, AVISIT, ADT, DTYPE),
      cnd_type = "message"
    )
  }),
  bm("call_derivation", "util", function(d) {
    call_derivation(
      dataset = d$bds, derivation = derive_vars_dy,
      variable_params = list(
        params(source_vars = exprs(ADT)),
        params(source_vars = exprs(ADT))
      ),
      reference_date = ADT
    )
  }),
  bm("restrict_derivation", "util", function(d) {
    restrict_derivation(d$bds,
      derivation = derive_var_extreme_flag,
      args = params(
        by_vars = exprs(STUDYID, USUBJID, PARAMCD), order = exprs(ADT),
        new_var = LASTFL, mode = "last"
      ),
      filter = !is.na(AVAL)
    )
  }),
  bm("slice_derivation", "util", function(d) {
    slice_derivation(d$bds,
      derivation = derive_var_extreme_flag,
      args = params(
        by_vars = exprs(STUDYID, USUBJID, PARAMCD), order = exprs(ADT), new_var = LASTFL
      ),
      derivation_slice(filter = AVAL > 100, args = params(mode = "last")),
      derivation_slice(filter = TRUE, args = params(mode = "first"))
    )
  }),
  bm("create_single_dose_dataset", "util", n = function(d) nrow(d$ex_dose), function(d) {
    create_single_dose_dataset(d$ex_dose, start_date = ASTDT, end_date = AENDT)
  }),
  bm("create_period_dataset", "util", n = n_adsl, function(d) {
    create_period_dataset(
      mutate(d$adsl, AP01SDT = TRTSDT, AP01EDT = TRTEDT, AP02SDT = TRTEDT, AP02EDT = TRTEDT),
      new_vars = exprs(APERSDT = APxxSDT, APEREDT = APxxEDT)
    )
  }),
  bm("derive_vars_period", "util", n = n_adsl, function(d) {
    derive_vars_period(
      d$adsl,
      dataset_ref = create_period_dataset(
        mutate(d$adsl, AP01SDT = TRTSDT, AP01EDT = TRTEDT),
        new_vars = exprs(APERSDT = APxxSDT, APEREDT = APxxEDT)
      ),
      new_vars = exprs(APxxSDT = APERSDT, APxxEDT = APEREDT)
    )
  }),
  bm("consolidate_metadata", "util", n = n_adsl, function(d) {
    consolidate_metadata(list(a = d$adsl_small, b = d$adsl_small), key_vars = exprs(USUBJID))
  }),
  bm("get_flagged_records", "util", function(d) {
    get_flagged_records(d$bds, new_var = HIGHFL, condition = AVAL > 140)
  }),

  # ----------------------------------------------------------------- ADSL --
  bm("derive_vars_aage", "adsl", n = n_adsl, function(d) {
    derive_vars_aage(
      mutate(d$adsl, BRTHDT = TRTSDT - 365 * 40),
      start_date = BRTHDT, end_date = TRTSDT
    )
  }),
  bm("derive_var_age_years", "adsl", n = n_adsl, function(d) {
    derive_var_age_years(mutate(d$adsl, AAGE = AGE),
      age_var = AAGE, age_unit = "YEARS", new_var = AAGEY
    )
  }),
  bm("derive_var_trtdurd", "adsl", n = n_adsl, function(d) {
    derive_var_trtdurd(select(d$adsl, -TRTDURD))
  }),
  bm("derive_vars_merged (ADSL from DM)", "adsl", n = n_adsl, function(d) {
    derive_vars_merged(d$dm,
      dataset_add = d$ds,
      by_vars = exprs(STUDYID, USUBJID),
      order = exprs(DSSTDTC), mode = "first",
      new_vars = exprs(DSDECOD1 = DSDECOD)
    )
  }),

  # --------------------------------------------------- vectorised computes --
  bm("compute_age_years", "compute", n = n_adsl, function(d) {
    compute_age_years(rep(45, nrow(d$adsl)), "YEARS")
  }),
  bm("compute_bmi", "compute", n = n_adsl, function(d) {
    compute_bmi(height = rep(170, nrow(d$adsl)), weight = rep(75, nrow(d$adsl)))
  }),
  bm("compute_bsa", "compute", n = n_adsl, function(d) {
    compute_bsa(
      height = rep(170, nrow(d$adsl)), weight = rep(75, nrow(d$adsl)),
      method = "Mosteller"
    )
  }),
  bm("compute_egfr", "compute", n = n_adsl, function(d) {
    compute_egfr(
      creat = rep(90, nrow(d$adsl)), creatu = "umol/L", age = rep(45, nrow(d$adsl)),
      weight = rep(75, nrow(d$adsl)), sex = rep("M", nrow(d$adsl)), method = "CRCL"
    )
  }),
  bm("compute_map", "compute", n = n_adsl, function(d) {
    compute_map(diabp = rep(70, nrow(d$adsl)), sysbp = rep(120, nrow(d$adsl)))
  }),
  bm("compute_qtc", "compute", n = n_adsl, function(d) {
    compute_qtc(qt = rep(400, nrow(d$adsl)), rr = rep(900, nrow(d$adsl)), method = "Bazett")
  }),
  bm("compute_rr", "compute", n = n_adsl, function(d) compute_rr(hr = rep(70, nrow(d$adsl)))),
  bm("compute_framingham", "compute", n = n_adsl, function(d) {
    n <- nrow(d$adsl)
    compute_framingham(
      sysbp = rep(120, n), chol = rep(5.2, n), cholhdl = rep(1.2, n),
      age = rep(45, n), sex = rep("M", n), smokefl = rep("N", n),
      diabetfl = rep("N", n), trthypfl = rep("N", n)
    )
  }),
  bm("compute_scale", "compute", n = n_adsl, function(d) {
    compute_scale(rep(c(1, 2, 3, 4), length.out = 40), source_range = c(1, 5), target_range = c(0, 100))
  }),
  bm("compute_qual_imputation", "compute", n = n_bds, function(d) {
    compute_qual_imputation(rep(c("<40", ">100", "50"), length.out = min(nrow(d$bds), 20000L)))
  }),
  bm("yn_to_numeric", "compute", n = n_occ, function(d) yn_to_numeric(d$occ$AESER)),
  bm("count_vals", "compute", n = n_bds, function(d) count_vals(d$bds$PARAMCD, "SYSBP")),
  bm("max_cond", "compute", n = n_bds, function(d) {
    max_cond(var = d$bds$AVAL, cond = d$bds$PARAMCD == "SYSBP")
  }),
  bm("min_cond", "compute", n = n_bds, function(d) {
    min_cond(var = d$bds$AVAL, cond = d$bds$PARAMCD == "SYSBP")
  }),
  bm("compute_qual_imputation_dec", "compute", n = n_bds, function(d) {
    compute_qual_imputation_dec(rep(c("<40", ">100", "50.25"), length.out = 20000L))
  }),
  bm("extract_unit", "compute", n = n_bds, function(d) {
    extract_unit(rep("Weight (kg)", min(nrow(d$bds), 20000L)))
  })
)

names(BENCHMARKS) <- vapply(BENCHMARKS, `[[`, character(1), "name")
