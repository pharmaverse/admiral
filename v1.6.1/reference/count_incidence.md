# Count the Subjects with a Treatment-Emergent Record

Count the Subjects with a Treatment-Emergent Record

## Usage

``` r
count_incidence(dataset, adsl, subject_vars, saffl)
```

## Arguments

- dataset:

  A data frame with a `TRTEMFL` variable

  Default value

  :   none

- adsl:

  A data frame with one record per subject

  Default value

  :   none

- subject_vars:

  The variables subjects are matched by

  Default value

  :   none

- saffl:

  The `saffl` element of
  [`summarize_vs_adsl()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/summarize_vs_adsl.md),
  or `NULL` if `adsl` has no safety population

  Default value

  :   none

## Value

A named list with the elements `incidence` and `incidence_denom`, see
[`summarize_vs_adsl()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/summarize_vs_adsl.md).

## See also

Other internal:
[`admiral-package`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/admiral-package.md),
[`check_occurrence_flags()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/check_occurrence_flags.md),
[`count_multiple_baselines()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/count_multiple_baselines.md),
[`count_units()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/count_units.md),
[`count_values()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/count_values.md),
[`extract_duplicate_records()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/extract_duplicate_records.md),
[`filter_unit_records()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/filter_unit_records.md),
[`format.basket_select()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/format.basket_select.md),
[`format_counts()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/format_counts.md),
[`format_distribution()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/format_distribution.md),
[`format_number()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/format_number.md),
[`format_percent()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/format_percent.md),
[`infer_class_by_structure()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/infer_class_by_structure.md),
[`infer_dataset_class()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/infer_dataset_class.md),
[`new_admiral_df()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/new_admiral_df.md),
[`print_adsl_details()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/print_admiral_df_details.md),
[`print_summary_checks()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/print_summary_checks.md),
[`print_summary_structure()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/print_summary_structure.md),
[`print_summary_table()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/print_summary_table.md),
[`print_vs_adsl()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/print_vs_adsl.md),
[`signal_duplicate_records()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/signal_duplicate_records.md),
[`summarize_adsl()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/summarize_admiral_df_type.md),
[`summarize_bds_params()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/summarize_bds_params.md),
[`summarize_distribution()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/summarize_distribution.md),
[`summarize_params_by()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/summarize_params_by.md),
[`summarize_structure()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/summarize_structure.md),
[`summarize_subject_flow()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/summarize_subject_flow.md),
[`summarize_vs_adsl()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/summarize_vs_adsl.md)
