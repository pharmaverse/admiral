# Derive/Impute a Date from a Character Date

Derive a date (`*DT`) from a character date (`--DTC`). The date can be
imputed (see `date_imputation` argument) and the date imputation flag
(`*DTF`) can be added.

## Usage

``` r
derive_vars_dt(
  dataset,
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
  check_date_type = "error"
)
```

## Arguments

- dataset:

  Input dataset

  The variables specified by the `dtc` argument are expected to be in
  the dataset.

  Permitted values

  :   a dataset, i.e., a `data.frame` or tibble

  Default value

  :   none

- new_vars_prefix:

  Prefix used for the output variable(s).

  A character scalar is expected. For the date variable (`*DT`) is
  appended to the specified prefix and for the date imputation flag
  (`*DTF`), i.e., for `new_vars_prefix = "AST"` the variables `ASTDT`
  and `ASTDTF` are created.

  Permitted values

  :   a character scalar, i.e., a character vector of length one

  Default value

  :   none

- dtc:

  The `--DTC` date to impute

  A character date is expected in a format like `yyyy-mm-dd` or
  `yyyy-mm-ddThh:mm:ss`. Trailing components can be omitted and `-` is a
  valid "missing" value for any component.

  Permitted values

  :   a character date variable

  Default value

  :   none

- highest_imputation:

  Highest imputation level

  The `highest_imputation` argument controls which components of the
  `--DTC` value are imputed if they are missing. All components up to
  the specified level are imputed.

  If a component at a higher level than the highest imputation level is
  missing, `NA` is returned. For example, for `highest_imputation = "D"`
  `"2020"` results in `NA` because the month is missing.

  If `"n"` (none, lowest level) is specified no imputation is performed,
  i.e., if any component is missing, `NA` is returned.

  If `"Y"` (year, highest level) is specified, `date_imputation` must be
  `"first"` or `"last"` and `min_dates` or `max_dates` must be specified
  respectively. Otherwise, an error is thrown.

  Permitted values

  :   `"Y"` (year, highest level), `"M"` (month), `"D"` (day), `"n"`
      (none, lowest level)

  Default value

  :   `"n"`

- date_imputation:

  The value to impute the day/month when a datepart is missing.

  A character value is expected.

  - The`"first"` and `"last"` keywords allow imputation to the
    first/last day/month. They can also be used to impute the year if
    used in conjunction with the `min_dates` or `max_dates` arguments.
    Some examples of this are available
    [here](https://pharmaverse.github.io/admiral/cran-release/articles/imputation.html#minimummaximum-dates).

  - When `highest_imputation` is `"M"` or `"D"`, the `"mid"` keyword can
    also be specified to impute missing components to the middle of the
    possible range:

    - If both month and day are missing, they are imputed as `"06-30"`
      (middle of the year).

    - If only day is missing, it is imputed as `"15"` (middle of the
      month).

  - `"<dd>"` can be specified only if `highest_imputation = "D"`.
    Missing days are imputed by the specified day, e.g. `"10"` for the
    10th day of the month. The specified day should be valid for all
    months as otherwise an error might be issued. For example,
    `date_imputation = "30"` results in an invalid date of "2024-02-30"
    for the partial date "2024-02".

  - `"<mm>-<dd>"` can be specified only if `highest_imputation` is
    `"M"`, e.g. `"06-15"` for the 15th of June.

  Permitted values

  :   a key-word, i.e. `"first"`, `"mid"`, `"last"`, or `"<mm>-<dd>"` or
      `"<dd>"`

  Default value

  :   `"first"`

- flag_imputation:

  Whether the date imputation flag must also be derived.

  If `"auto"` is specified and `highest_imputation` argument is not
  `"n"`, then date imputation flag is derived.

  If `"date"` is specified, then date imputation flag is derived.

  If `"none"` is specified, then no date imputation flag is derived.

  Please note that CDISC requirements dictate the need for a date
  imputation flag if any imputation is performed, so
  `flag_imputation = "none"` should only be used if the imputed variable
  is not part of the final ADaM dataset.

  Permitted values

  :   `"auto"`, `"date"` or `"none"`

  Default value

  :   `"auto"`

- min_dates:

  Minimum dates

  A list of dates is expected. It is ensured that the imputed date is
  not before any of the specified dates, e.g., that the imputed adverse
  event start date is not before the first treatment date. Only dates
  which are in the range of possible dates of the `dtc` value are
  considered. The possible dates are defined by the missing parts of the
  `dtc` date (see example below). This ensures that the non-missing
  parts of the `dtc` date are not changed. A date or date-time object is
  expected. For example

      library(lubridate, warn.conflicts = FALSE)
      impute_dtc_dt(
        "2020-11",
        min_dates = list(
         ymd("2020-12-06"),
         ymd("2020-11-11")
        ),
        highest_imputation = "M"
      )
      #> [1] "2020-11-11"

  returns `"2020-11-11"` because the possible dates for `"2020-11"`
  range from `"2020-11-01"` to `"2020-11-30"`. Therefore `"2020-12-06"`
  is ignored. Returning `"2020-12-06"` would have changed the month
  although it is not missing (in the `dtc` date).

  Permitted values

  :   a list of dates, e.g.
      `list(ymd_hms("2021-07-01T04:03:01"), ymd_hms("2022-05-12T13:57:23"))`

  Default value

  :   `NULL`

- min_dates_strict:

  Minimum dates (strict)

  The argument works like the `min_dates` argument but it affects the
  behavior of the `min_dates` and `max_dates` arguments. The range that
  is used to determine which of the `min_dates` and `max_dates` are
  considered is restricted by the dates specified for `min_dates_strict`
  (see example below and the example in the "Avoid Imputed Dates Before
  a Particular Date" section in
  [`vignette("imputation")`](https:/pharmaverse.github.io/admiral/3209-5-summary-override/articles/imputation.md)).

  This argument is useful if the `max_dates` argument is used and there
  are strict restrictions on the imputed date, like the event start date
  when the event end date is imputed.

  For example

      library(lubridate)
      impute_dtc_dt(
        c("2020-11", "2020-11"),
        min_dates_strict = list(
         c(ymd("2020-11-24"), ymd("2020-11-11"))
        ),
        max_dates = list(
          c(ymd("2020-11-22"), ymd("2020-11-22"))
        ),
        highest_imputation = "M",
        date_imputation = "last"
      )
      #> [1] "2020-11-30" "2020-11-22"

  returns `"2020-11-30"`. The possible dates for `"2020-11"` range from
  `"2020-11-01"` to `"2020-11-30"`.

  For the first element, the `min_dates_strict` argument restricts this
  range to `"2020-11-24"` to `"2020-11-30"`. Therefore `"2020-11-22"`
  (from the `max_dates` argument) is ignored as it is not within the
  restricted range.

  For the second element, the `min_dates_strict` argument restricts this
  range to `"2020-11-11"` to `"2020-11-30"`. In this case `"2020-11-22"`
  (from the `max_dates` argument) is within the restricted range and is
  considered.

  Permitted values

  :   a list of dates, e.g.
      `list(ymd_hms("2021-07-01T04:03:01"), ymd_hms("2022-05-12T13:57:23"))`

  Default value

  :   `NULL`

- max_dates:

  Maximum dates

  A list of dates is expected. It is ensured that the imputed date is
  not after any of the specified dates, e.g., that the imputed date is
  not after the data cut off date. Only dates which are in the range of
  possible dates are considered. A date or date-time object is expected.

  Permitted values

  :   a list of dates, e.g.
      `list(ymd_hms("2021-07-01T04:03:01"), ymd_hms("2022-05-12T13:57:23"))`

  Default value

  :   `NULL`

- max_dates_strict:

  Maximum dates (strict)

  The argument works like the `max_dates` argument but it affects the
  behavior of the `min_dates` and `max_dates` arguments. The range that
  is used to determine which of the `min_dates` and `max_dates` are
  considered is restricted by the dates specified for `max_dates_strict`
  (see example below).

  This argument is useful if the `min_dates` argument is used and there
  are strict restrictions on the imputed date, like date of death or the
  event end date when the event start date is imputed.

  For example

      library(lubridate)
      impute_dtc_dt(
        c("2020-11", "2020-11"),
        max_dates_strict = list(
         c(ymd("2020-11-24"), ymd("2020-11-11"))
        ),
        min_dates = list(
          c(ymd("2020-11-22"), ymd("2020-11-22"))
        ),
        highest_imputation = "M",
        date_imputation = "first"
      )
      #> [1] "2020-11-22" "2020-11-01"

  returns (`"2020-11-22"`, `"2020-11-01"`). The possible dates for
  `"2020-11"` range from `"2020-11-01"` to `"2020-11-30"`.

  For the first element, the `max_dates_strict` argument restricts this
  range to `"2020-11-01"` to `"2020-11-24"`. The date `"2020-11-22"`
  (from the `min_dates` argument) is within the restricted range and is
  therefore considered.

  For the second element, the `max_dates_strict` argument restricts this
  range to `"2020-11-01"` to `"2020-11-11"`. In this case `"2020-11-22"`
  (from the `max_dates` argument) is outside the restricted range and
  thus it is ignored.

  Permitted values

  :   a list of dates, e.g.
      `list(ymd_hms("2021-07-01T04:03:01"), ymd_hms("2022-05-12T13:57:23"))`

  Default value

  :   `NULL`

- preserve:

  Preserve day if month is missing and day is present

  For example `"2019---07"` would return `"2019-06-07` if
  `preserve = TRUE` (and `date_imputation = "MID"`).

  Permitted values

  :   `TRUE`, `FALSE`

  Default value

  :   `FALSE`

- check_date_type:

  Check if any invalid dates are detected?

  If any invalid dates are detected, either due to a data issue or as a
  result of incorrect imputation, `check_date_type` controls whether an
  error is thrown or a warning is issued. If the latter, the function
  returns `NA`.

  Permitted values

  :   `"none"`, `"message"`, `"warning"`, `"error"`

  Default value

  :   `"error"`

## Value

The input dataset with the date `*DT` (and the date imputation flag
`*DTF` if requested) added.

## Details

In `{admiral}` we don't allow users to pick any single part of the
date/time to impute, we only enable to impute up to a highest level,
i.e. you couldn't choose to say impute months, but not days.

The presence of a `*DTF` variable is checked and if it already exists in
the input dataset, a warning is issued and `*DTF` will be overwritten.

Additionally, the function can output a message, throw an error or issue
a warning (depending on the `check_date_type` argument) if a data issue
or imputation rules cause an invalid date (e.g. `"2020-02-31"`) to be
generated. In this case, the user should fix the data issue or adjust
the imputation rules. It is also possible to specify
`check_date_type = "none"` to silently ignore any issues. Note that any
invalid dates will be always returned as `NA`.

## See also

[`vignette("imputation")`](https:/pharmaverse.github.io/admiral/3209-5-summary-override/articles/imputation.md)

Date/Time Derivation Functions that returns variable appended to
dataset:
[`derive_var_trtdurd()`](https:/pharmaverse.github.io/admiral/3209-5-summary-override/reference/derive_var_trtdurd.md),
[`derive_vars_dtm()`](https:/pharmaverse.github.io/admiral/3209-5-summary-override/reference/derive_vars_dtm.md),
[`derive_vars_dtm_to_dt()`](https:/pharmaverse.github.io/admiral/3209-5-summary-override/reference/derive_vars_dtm_to_dt.md),
[`derive_vars_dtm_to_tm()`](https:/pharmaverse.github.io/admiral/3209-5-summary-override/reference/derive_vars_dtm_to_tm.md),
[`derive_vars_duration()`](https:/pharmaverse.github.io/admiral/3209-5-summary-override/reference/derive_vars_duration.md),
[`derive_vars_dy()`](https:/pharmaverse.github.io/admiral/3209-5-summary-override/reference/derive_vars_dy.md)

## Examples

### Derive a date variable without imputation

In this example, we derive `ASTDT` from `MHSTDTC` with no imputation
done for partial dates.

    library(tibble)
    library(lubridate)

    mhdt <- tribble(
      ~MHSTDTC,
      "2019-07-18T15:25:40",
      "2019-07-18T15:25",
      "2019-07-18",
      "2019-02",
      "2019",
      "2019---07",
      ""
    )

    derive_vars_dt(
      mhdt,
      new_vars_prefix = "AST",
      dtc = MHSTDTC
    )
    #> # An admiral dataset
    #> # A tibble: 7 × 2
    #>   MHSTDTC               ASTDT
    #>   <chr>                 <date>
    #> 1 "2019-07-18T15:25:40" 2019-07-18
    #> 2 "2019-07-18T15:25"    2019-07-18
    #> 3 "2019-07-18"          2019-07-18
    #> 4 "2019-02"             NA
    #> 5 "2019"                NA
    #> 6 "2019---07"           NA
    #> 7 ""                    NA        

### Impute partial dates (`highest_imputation`)

Imputation is requested by the `highest_imputation` argument. Here
`highest_imputation = "M"` for month imputation is used, i.e. the
highest imputation done on a partial date is up to the month. By
default, missing date components are imputed to the first
day/month/year. A date imputation flag variable, `ASTDTF`, is
automatically created. The flag variable indicates if imputation was
done on the date.

    derive_vars_dt(
      mhdt,
      new_vars_prefix = "AST",
      dtc = MHSTDTC,
      highest_imputation = "M",
      date_imputation = "first"
    )
    #> # An admiral dataset
    #> # A tibble: 7 × 3
    #>   MHSTDTC               ASTDT      ASTDTF
    #>   <chr>                 <date>     <chr>
    #> 1 "2019-07-18T15:25:40" 2019-07-18 <NA>
    #> 2 "2019-07-18T15:25"    2019-07-18 <NA>
    #> 3 "2019-07-18"          2019-07-18 <NA>
    #> 4 "2019-02"             2019-02-01 D
    #> 5 "2019"                2019-01-01 M
    #> 6 "2019---07"           2019-01-01 M
    #> 7 ""                    NA         <NA>  

It is also possible to just impute the day, with
`highest_imputation = "D"`. Here dates with just a missing day have it
imputed to the 10th of the month. Note that in this case care needs to
be taken to ensure invalid dates are not created, e.g.
`date_imputation = "30"` would create an invalid date of `"2020-02-30"`
when trying to impute the day for `"2020-02"`.

    derive_vars_dt(
      mhdt,
      new_vars_prefix = "AST",
      dtc = MHSTDTC,
      highest_imputation = "D",
      date_imputation = "10"
    )
    #> # An admiral dataset
    #> # A tibble: 7 × 3
    #>   MHSTDTC               ASTDT      ASTDTF
    #>   <chr>                 <date>     <chr>
    #> 1 "2019-07-18T15:25:40" 2019-07-18 <NA>
    #> 2 "2019-07-18T15:25"    2019-07-18 <NA>
    #> 3 "2019-07-18"          2019-07-18 <NA>
    #> 4 "2019-02"             2019-02-10 D
    #> 5 "2019"                NA         <NA>
    #> 6 "2019---07"           NA         <NA>
    #> 7 ""                    NA         <NA>  

### Impute to the last day/month (`date_imputation = "last"`)

In this example, we derive `ADT` impute partial dates to last day/month,
i.e. `date_imputation = "last"`.

    qsdt <- tribble(
      ~QSDTC,
      "2019-07-18T15:25:40",
      "2019-07-18T15:25",
      "2019-07-18",
      "2019-02",
      "2019",
      "2019---07",
      ""
    )

    derive_vars_dt(
      qsdt,
      new_vars_prefix = "A",
      dtc = QSDTC,
      highest_imputation = "M",
      date_imputation = "last"
    )
    #> # An admiral dataset
    #> # A tibble: 7 × 3
    #>   QSDTC                 ADT        ADTF
    #>   <chr>                 <date>     <chr>
    #> 1 "2019-07-18T15:25:40" 2019-07-18 <NA>
    #> 2 "2019-07-18T15:25"    2019-07-18 <NA>
    #> 3 "2019-07-18"          2019-07-18 <NA>
    #> 4 "2019-02"             2019-02-28 D
    #> 5 "2019"                2019-12-31 M
    #> 6 "2019---07"           2019-12-31 M
    #> 7 ""                    NA         <NA> 

### Impute to the middle (`date_imputation = "mid"`) and suppress imputation flag (`flag_imputation = "none"`)

In this example, we will derive `TRTSDT` with date imputation flag
(`*DTF`) suppressed. Since `date_imputation = "mid"`, partial date
imputation will be set to June 30th for missing month and 15th for
missing day only. The `flag_imputation = "none"` call ensures no date
imputation flag is created. In practice, as per CDISC requirements this
option can only be selected if the imputed variable is not part of the
final ADaM dataset.

    exdt <- tribble(
      ~EXSTDTC,
      "2019-07-18T15:25:40",
      "2019-07-18T15:25",
      "2019-07-18",
      "2019-02",
      "2019",
      "2019---07",
      ""
    )
    derive_vars_dt(
      exdt,
      new_vars_prefix = "TRTS",
      dtc = EXSTDTC,
      highest_imputation = "M",
      date_imputation = "mid",
      flag_imputation = "none"
    )
    #> # An admiral dataset
    #> # A tibble: 7 × 2
    #>   EXSTDTC               TRTSDT
    #>   <chr>                 <date>
    #> 1 "2019-07-18T15:25:40" 2019-07-18
    #> 2 "2019-07-18T15:25"    2019-07-18
    #> 3 "2019-07-18"          2019-07-18
    #> 4 "2019-02"             2019-02-15
    #> 5 "2019"                2019-06-30
    #> 6 "2019---07"           2019-06-30
    #> 7 ""                    NA        

### Impute to a specific date (`date_imputation = "04-06"`)

In this example, we derive `ASTDT` with specific date imputation, i.e.
`date_imputation = "04-06"`. Note that day portion, `"-06"`, is used in
the imputation of the record with `"2019-02"`.

    derive_vars_dt(
      mhdt,
      new_vars_prefix = "AST",
      dtc = MHSTDTC,
      highest_imputation = "M",
      date_imputation = "04-06"
    )
    #> # An admiral dataset
    #> # A tibble: 7 × 3
    #>   MHSTDTC               ASTDT      ASTDTF
    #>   <chr>                 <date>     <chr>
    #> 1 "2019-07-18T15:25:40" 2019-07-18 <NA>
    #> 2 "2019-07-18T15:25"    2019-07-18 <NA>
    #> 3 "2019-07-18"          2019-07-18 <NA>
    #> 4 "2019-02"             2019-02-06 D
    #> 5 "2019"                2019-04-06 M
    #> 6 "2019---07"           2019-04-06 M
    #> 7 ""                    NA         <NA>  

### Applying a lower boundary to date imputation with (`min_dates`)

In this example, we derive `ASTDT` where `AESTDTC` is all partial dates
in need of imputation. Using `min_dates = exprs(TRTSDTM)`, we are
telling the function to apply the treatment start date `(TRTSDTM)` as a
lower boundary for imputation via the `min_dates` argument. This means:

- For partial dates that could potentially include `TRTSDTM` (case 1 &
  2), the imputed date is adjusted to `TRTSDTM`

- For partial dates that are entirely before `TRTSDTM` (case 3 & 4),
  standard imputation rules apply without adjustment

- For partial dates that are entirely after `TRTSDTM` (case 5), standard
  imputation rules apply

    adae <- tribble(
      ~case, ~AESTDTC,  ~TRTSDTM,
      1,     "2020-12", ymd_hms("2020-12-06T12:12:12"),
      2,     "2020",    ymd_hms("2020-12-06T12:12:12"),
      3,     "2020-11", ymd_hms("2020-12-06T12:12:12"),
      4,     "2020-01", ymd_hms("2020-12-06T12:12:12"),
      5,     "2021-01", ymd_hms("2020-12-06T12:12:12")
    )

    derive_vars_dt(
      adae,
      dtc = AESTDTC,
      new_vars_prefix = "AST",
      highest_imputation = "M",
      date_imputation = "first",
      min_dates = exprs(TRTSDTM)
    )
    #> # An admiral dataset
    #> # A tibble: 5 × 5
    #>    case AESTDTC TRTSDTM             ASTDT      ASTDTF
    #>   <dbl> <chr>   <dttm>              <date>     <chr>
    #> 1     1 2020-12 2020-12-06 12:12:12 2020-12-06 D
    #> 2     2 2020    2020-12-06 12:12:12 2020-12-06 M
    #> 3     3 2020-11 2020-12-06 12:12:12 2020-11-01 D
    #> 4     4 2020-01 2020-12-06 12:12:12 2020-01-01 D
    #> 5     5 2021-01 2020-12-06 12:12:12 2021-01-01 D     

### Restricting the range for `min_dates` (`max_dates_strict`)

As in the previous example, we derive `ASTDT` from `AESTDTC`. Here we
additionally consider `AENDT` to determine if the potential start dates
include `TRTSDTM`.

- For partial dates that could potentially include `TRTSDTM` and where
  `AENDT` is at or after `TRTSDTM` (case 1), the imputed date is
  adjusted to `TRTSDTM`.

- For partial dates that could potentially include `TRTSDTM` but `AENDT`
  is before `TRTSDTM` (case 2), standard imputation rules apply without
  adjustment.

    adae <- tribble(
      ~case, ~AESTDTC,  ~AENDT,            ~TRTSDTM,
      1,     "2020-12", ymd("2020-12-12"), ymd_hms("2020-12-06T12:12:12"),
      2,     "2020",    ymd("2020-11-11"), ymd_hms("2020-12-06T12:12:12"),
      3,     "2020-11", ymd("2020-11-03"), ymd_hms("2020-12-06T12:12:12"),
      4,     "2020-01", ymd("2020-01-04"), ymd_hms("2020-12-06T12:12:12"),
      5,     "2021-01", ymd("2021-01-17"), ymd_hms("2020-12-06T12:12:12")
    )

    derive_vars_dt(
      adae,
      dtc = AESTDTC,
      new_vars_prefix = "AST",
      highest_imputation = "M",
      date_imputation = "first",
      min_dates = exprs(TRTSDTM),
      max_dates_strict = exprs(AENDT)
    )
    #> # An admiral dataset
    #> # A tibble: 5 × 6
    #>    case AESTDTC AENDT      TRTSDTM             ASTDT      ASTDTF
    #>   <dbl> <chr>   <date>     <dttm>              <date>     <chr>
    #> 1     1 2020-12 2020-12-12 2020-12-06 12:12:12 2020-12-06 D
    #> 2     2 2020    2020-11-11 2020-12-06 12:12:12 2020-01-01 M
    #> 3     3 2020-11 2020-11-03 2020-12-06 12:12:12 2020-11-01 D
    #> 4     4 2020-01 2020-01-04 2020-12-06 12:12:12 2020-01-01 D
    #> 5     5 2021-01 2021-01-17 2020-12-06 12:12:12 2021-01-01 D     

### Applying an upper boundary to date imputation with (`max_dates`)

In this example, we derive `ASTDT` where `AESTDTC` is all partial dates
in need of imputation. Using `max_dates = exprs(TRTEDTM)`, we are
telling the function to apply the treatment end date `(TRTEDTM)` as an
upper boundary for imputation via the `max_dates` argument. This means:

- For partial dates that could potentially include `TRTEDTM` (case 1 &
  2), the imputed date is adjusted to `TRTEDTM`

- For partial dates that are entirely before `TRTEDTM` (case 3 & 4),
  standard imputation rules apply without adjustment

- For partial dates that are entirely after `TRTEDTM` (case 5), standard
  imputation rules apply

    adae <- tribble(
      ~case, ~AESTDTC,  ~TRTEDTM,
      1,     "2020-12", ymd_hms("2020-12-20T23:59:59"),
      2,     "2020",    ymd_hms("2020-12-20T23:59:59"),
      3,     "2020-11", ymd_hms("2020-12-20T23:59:59"),
      4,     "2020-01", ymd_hms("2020-12-20T23:59:59"),
      5,     "2021-01", ymd_hms("2020-12-20T23:59:59")
    )

    derive_vars_dt(
      adae,
      dtc = AESTDTC,
      new_vars_prefix = "AST",
      highest_imputation = "M",
      date_imputation = "last",
      max_dates = exprs(TRTEDTM)
    )
    #> # An admiral dataset
    #> # A tibble: 5 × 5
    #>    case AESTDTC TRTEDTM             ASTDT      ASTDTF
    #>   <dbl> <chr>   <dttm>              <date>     <chr>
    #> 1     1 2020-12 2020-12-20 23:59:59 2020-12-20 D
    #> 2     2 2020    2020-12-20 23:59:59 2020-12-20 M
    #> 3     3 2020-11 2020-12-20 23:59:59 2020-11-30 D
    #> 4     4 2020-01 2020-12-20 23:59:59 2020-01-31 D
    #> 5     5 2021-01 2020-12-20 23:59:59 2021-01-31 D     

### Preserve lower components if higher ones were imputed (`preserve`)

The `preserve` argument can be used to "preserve" information from the
partial dates. For example, `"2019---07"`, will be displayed as
`"2019-06-07"` rather than `"2019-06-30"` with `preserve = TRUE` and
`date_imputation = "mid"` .

    derive_vars_dt(
      mhdt,
      new_vars_prefix = "AST",
      dtc = MHSTDTC,
      highest_imputation = "M",
      date_imputation = "mid",
      preserve = TRUE
    )
    #> # An admiral dataset
    #> # A tibble: 7 × 3
    #>   MHSTDTC               ASTDT      ASTDTF
    #>   <chr>                 <date>     <chr>
    #> 1 "2019-07-18T15:25:40" 2019-07-18 <NA>
    #> 2 "2019-07-18T15:25"    2019-07-18 <NA>
    #> 3 "2019-07-18"          2019-07-18 <NA>
    #> 4 "2019-02"             2019-02-15 D
    #> 5 "2019"                2019-06-30 M
    #> 6 "2019---07"           2019-06-07 M
    #> 7 ""                    NA         <NA>  

### Handle invalid dates with a warning (`check_date_type`)

By default, if imputation causes an invalid date (e.g. day 30 in
February), an error is thrown. Setting `check_date_type = "warning"`,
`"message"` or `"none"` issues a warning, message or nothing at all
instead, and returns `NA` for the invalid date(s), allowing execution to
continue. This can be useful for exploratory work or if a temporary data
issue needs to be ignored during development.

    mhdt2 <- tribble(
      ~MHSTDTC,
      "2019-01",
      "2019-02",
      "2019-01-29"
    )

    derive_vars_dt(
      mhdt2,
      new_vars_prefix = "AST",
      dtc = MHSTDTC,
      highest_imputation = "D",
      date_imputation = "30",
      check_date_type = "warning"
    )
    #> # An admiral dataset
    #> # A tibble: 3 × 3
    #>   MHSTDTC    ASTDT      ASTDTF
    #>   <chr>      <date>     <chr>
    #> 1 2019-01    2019-01-30 D
    #> 2 2019-02    NA         <NA>
    #> 3 2019-01-29 2019-01-29 <NA>
    #> Warning: There was 1 warning in `mutate()`.
    #> i In argument: `ASTDT = convert_dtc_to_dt(...)`.
    #> Caused by warning:
    #> ! 1 date is invalid, possibly due to a data issue or as a result of imputation.
    #> Please review the function arguments and/or your data and correct your
    #> selection. See the problematic date below, where the raw date is what is passed
    #> to the function and the final date is the result of any imputation:
    #> • Raw date 2019-02, final date 2019-02-30.
    #> i You can control whether this is a message/warning/error, or switch it off
    #>   entirely, through the `check_date_type` argument.

### Further examples

Further example usages of this function can be found in the
[`vignette("imputation")`](https:/pharmaverse.github.io/admiral/3209-5-summary-override/articles/imputation.md).
