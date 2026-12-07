# Print the Type-Specific Part of a Summary

Print the lines of
[`print.summary_admiral_df()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/print.summary_admiral_df.md)
for the class-specific items collected by
[`summarize_adsl()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/summarize_admiral_df_type.md)
and
[`summarize_bds()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/summarize_admiral_df_type.md).
Each line is only printed if its item is present.

## Usage

``` r
print_adsl_details(d)

print_bds_details(d, max_params = 10)

print_occds_details(d)
```

## Arguments

- d:

  The `details` element of a `summary_admiral_df` object

  Default value

  :   none

- max_params:

  The maximum number of parameters printed per table

  Default value

  :   `NULL`

## Value

No return value, called for side effects

## See also

Other internal:
[`admiral-package`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/admiral-package.md),
[`check_occurrence_flags()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/check_occurrence_flags.md),
[`count_incidence()`](https:/pharmaverse.github.io/admiral/v1.6.1/reference/count_incidence.md),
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
