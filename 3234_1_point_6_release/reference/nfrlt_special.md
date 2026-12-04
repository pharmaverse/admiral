# Create a `nfrlt_special` Object

**\[experimental\]**

The `nfrlt_special` object is used to define special values as input for
the `special_values` argument of
[`derive_var_nfrlt()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/derive_var_nfrlt.md),
e.g., to set the nominal relative time to `99998` for unscheduled
visits.

## Usage

``` r
nfrlt_special(condition, value)
```

## Arguments

- condition:

  Condition

  The condition is evaluated at the input dataset of
  [`derive_var_nfrlt()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/derive_var_nfrlt.md).
  For all records where it evaluates to `TRUE`, the new variable is set
  to `value`.

  Permitted values

  :   an unquoted condition, e.g., `AVISIT == "BASELINE"`

  Default value

  :   none

- value:

  Special value

  The value is assigned as provided, i.e., it is not converted to the
  `out_unit` of
  [`derive_var_nfrlt()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/derive_var_nfrlt.md).

  Permitted values

  :   A numeric scalar, e.g., `99998`

  Default value

  :   none

## Value

An object of class `nfrlt_special`

## See also

[`derive_var_nfrlt()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/derive_var_nfrlt.md)

Source Objects:
[`basket_select()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/basket_select.md),
[`censor_source()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/censor_source.md),
[`death_event`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/tte_source_objects.md),
[`event()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/event.md),
[`event_joined()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/event_joined.md),
[`event_source()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/event_source.md),
[`flag_event()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/flag_event.md),
[`query()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/query.md),
[`tte_source()`](https:/pharmaverse.github.io/admiral/3234_1_point_6_release/reference/tte_source.md)

## Examples

``` r
nfrlt_special(condition = VISIT == "UNSCHEDULED", value = 99998)
#> <nfrlt_special> object
#> condition: VISIT == "UNSCHEDULED"
#> value: 99998
```
