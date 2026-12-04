# Count the Subjects Randomized, Treated, and Completed

Count the Subjects Randomized, Treated, and Completed

## Usage

``` r
summarize_subject_flow(subjects)
```

## Arguments

- subjects:

  A data frame with one record per subject

  Default value

  :   none

## Value

A named integer vector with any of the elements `randomized` (from
`RANDDT`, or `RANDFL` if not available), `treated` (from `TRTSDT`, or
`TRTSDTM`), and `completed` (from `EOSSTT`), depending on the variables
in `subjects`; `NULL` if there are none.

## See also

Other internal:
[`admiral-package`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/admiral-package.md),
[`check_occurrence_flags()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/check_occurrence_flags.md),
[`count_incidence()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/count_incidence.md),
[`count_multiple_baselines()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/count_multiple_baselines.md),
[`count_units()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/count_units.md),
[`count_values()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/count_values.md),
[`extract_duplicate_records()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/extract_duplicate_records.md),
[`filter_unit_records()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/filter_unit_records.md),
[`format.basket_select()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/format.basket_select.md),
[`format_counts()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/format_counts.md),
[`format_distribution()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/format_distribution.md),
[`format_number()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/format_number.md),
[`format_percent()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/format_percent.md),
[`infer_class_by_structure()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/infer_class_by_structure.md),
[`infer_dataset_class()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/infer_dataset_class.md),
[`new_admiral_df()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/new_admiral_df.md),
[`print_adsl_details()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/print_admiral_df_details.md),
[`print_summary_checks()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/print_summary_checks.md),
[`print_summary_structure()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/print_summary_structure.md),
[`print_summary_table()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/print_summary_table.md),
[`print_vs_adsl()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/print_vs_adsl.md),
[`signal_duplicate_records()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/signal_duplicate_records.md),
[`summarize_adsl()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/summarize_admiral_df_type.md),
[`summarize_bds_params()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/summarize_bds_params.md),
[`summarize_distribution()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/summarize_distribution.md),
[`summarize_params_by()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/summarize_params_by.md),
[`summarize_structure()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/summarize_structure.md),
[`summarize_vs_adsl()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/summarize_vs_adsl.md)
