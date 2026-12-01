# Print `admiral_df` Objects

**\[experimental\]**

Prints the dataset name, ADaM class, and key variables stored by
[`admiral_df()`](https:/pharmaverse.github.io/admiral/3209-5-summary-override/reference/admiral_df.md)
in a header line, followed by the dataset as it would print without the
`admiral_df` class. The header is always printed, so that it is visible
whether a dataset is an `admiral_df`. Details which have not been stored
are left out of it.

If no class has been stored, the class inferred from the dataset (see
[`infer_dataset_class()`](https:/pharmaverse.github.io/admiral/3209-5-summary-override/reference/infer_dataset_class.md))
is shown instead, marked as inferred, provided it is one of the ADaM
dataset classes.

## Usage

``` r
# S3 method for class 'admiral_df'
print(x, ...)
```

## Arguments

- x:

  An `admiral_df` object

  Default value

  :   none

- ...:

  Passed on to the next print method

  Default value

  :   none

## Value

`x`, invisibly

## See also

Utilities for printing:
[`print.adam_templates()`](https:/pharmaverse.github.io/admiral/3209-5-summary-override/reference/print.adam_templates.md),
[`print.duplicates()`](https:/pharmaverse.github.io/admiral/3209-5-summary-override/reference/print.duplicates.md),
[`print.source()`](https:/pharmaverse.github.io/admiral/3209-5-summary-override/reference/print.source.md),
[`print.summary_admiral_df()`](https:/pharmaverse.github.io/admiral/3209-5-summary-override/reference/print.summary_admiral_df.md),
[`print_named_list()`](https:/pharmaverse.github.io/admiral/3209-5-summary-override/reference/print_named_list.md)

## Examples

``` r
library(tibble)

advs <- tribble(
  ~STUDYID, ~USUBJID, ~PARAMCD, ~AVISIT,    ~AVAL,
  "P",      "1",      "DIABP",  "BASELINE",    51,
  "P",      "1",      "SYSBP",  "BASELINE",   121,
  "P",      "2",      "DIABP",  "BASELINE",    79
)

admiral_df(
  advs,
  dataset_keys = exprs(USUBJID, PARAMCD, AVISIT),
  dataset_name = "ADVS",
  dataset_class = "BDS"
)
#> # An admiral dataset (name: ADVS, class: BDS, keys: USUBJID, PARAMCD, AVISIT)
#> # A tibble: 3 × 5
#>   STUDYID USUBJID PARAMCD AVISIT    AVAL
#>   <chr>   <chr>   <chr>   <chr>    <dbl>
#> 1 P       1       DIABP   BASELINE    51
#> 2 P       1       SYSBP   BASELINE   121
#> 3 P       2       DIABP   BASELINE    79
```
