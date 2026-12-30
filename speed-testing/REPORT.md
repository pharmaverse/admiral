---
title: "admiral performance assessment"
subtitle: "Issue #3157 — improve performance of the package"
date: "2026-12-30"
output:
  html_document:
    toc: true
    toc_float: true
    toc_depth: 3
    number_sections: true
    df_print: kable
    theme: flatly
---

# Headline

The issue's hypothesis is correct, and it is only part of the story.

Measuring all 13 `inst/templates/ad_*.R` scripts and 106 individual function
benchmarks on pharmaverse data found **five defects, each of which is a
constant-factor mistake rather than an algorithmic one**. Four of the five are
one-to-ten-line changes. Prototyped and verified to produce byte-identical
output, together they give:

| measurement | before | after | speed-up |
|---|---:|---:|---:|
| 106-function benchmark registry | 33.5 s | 9.0 s | **3.7x** |
| 13 templates, derivation time only | 61.7 s | 30.5 s | **2.0x** |
| 13 templates, wall clock incl. `save()` | 117.2 s | 86.4 s | 1.4x |

Nothing in admiral scales super-linearly (§5), so these are not pathologies
that only show up on big studies — every user pays them on every run, and the
cost grows proportionally.

**On data.table: no.** The two biggest wins are available from `vctrs` — which
admiral already depends on transitively through dplyr — and from deleting work
that should not happen at all. Where data.table would win it wins by ~5x on
operations that are not admiral's bottleneck, and the one place a naive
data.table port would be applied it is **18x *slower*** than the dplyr code it
replaces. Full argument in §6.

---

# How to read the grades

Every finding carries two 1–5 scores.

**Ease** — how easy to implement and ship. *Higher is easier.*

| | meaning |
|---|---|
| 5 | a few lines in one function; no API change, no new dependency, existing tests cover it |
| 4 | one function rewritten; behaviour provably unchanged; may need a new unit test |
| 3 | a function rewritten with a new code path or heuristic; needs careful review and new tests |
| 2 | touches several functions or a public contract; needs a design discussion |
| 1 | architectural; new dependency, deprecation cycle, or cross-package coordination |

**Gain** — potential performance benefit across realistic admiral usage.
*Higher is better.*

| | meaning |
|---|---|
| 5 | >25% of total admiral runtime; affects most functions |
| 4 | 10–25% of total runtime, or >5x on a widely used family |
| 3 | 3–10% of total runtime, or a large win on one family |
| 2 | 1–3%; noticeable only on specific workloads |
| 1 | <1%; tidiness more than speed |

---

# What was measured, and how

Everything is reproducible from `speed-testing/` (see `README.md`). Two
independent levels of measurement, so that no conclusion rests on one method:

1. **Template level** (`01_templates.R`, `06_templates_patched.R`) — each
   `ad_*.R` template runs in its own clean R subprocess under `Rprof`, giving
   an end-to-end number for a realistic user script.
2. **Function level** (`02_function_benchmarks.R`) — 106 benchmarks covering
   every exported derivation that does per-row work, on fixtures built from
   `pharmaversesdtm`/`pharmaverseadam`, timed as a median of 3 runs and
   profiled once for overhead attribution.

Three method details that materially change the numbers:

* **`Rprof` interval calibration.** On Linux `ITIMER_PROF` only fires on
  scheduler ticks (~10 ms), so `Rprof(interval = 0.002)` silently delivers
  10 ms samples. Trusting the requested interval accounted for only ~20% of
  wall time. `eff_interval()` calibrates sample count against measured wall
  time instead.
* **I/O is separated from derivation.** Every template ends with
  `save(<dataset>, compress = "bzip2")`. Across the 13 templates that single
  call is **54.4 s** — 46% of total wall clock, and more than the entire
  derivation chain on the large finding domains. It is reported separately
  throughout and excluded from all "derivation time" figures.
* **Re-exports are excluded from attribution.** `%>%` otherwise appears as the
  single most expensive "admiral function", because magrittr's pipe sits
  between every derivation and its dplyr callees.

**Coverage caveat.** The registry deliberately omits O(1) constructors
(`event()`, `params()`, the `*_source()` family) and the functions that have
been defunct since 1.2.0 (`get_summary_records()`,
`derive_param_extreme_record()`, `derive_var_extreme_dt()`,
`derive_var_extreme_dtm()`, `derive_var_dthcaus()`). It covers every function
that does per-row work.

---

# Baseline: where the time goes

## Templates

Derivation time only, `save()`/`load()` excluded.

| template | wall (s) | I/O share | derivation (s) |
|---|---:|---:|---:|
| ad_adlb | 32.4 | 55% | 14.57 |
| ad_adeg | 29.0 | 61% | 11.43 |
| ad_advs | 21.2 | 64% | 7.70 |
| ad_adpc | 7.3 | 16% | 6.17 |
| ad_adppk | 4.2 | 8% | 3.86 |
| ad_adae | 4.1 | 7% | 3.77 |
| ad_adex | 4.6 | 26% | 3.41 |
| ad_adsl | 3.2 | 2% | 3.14 |
| ad_adab | 3.7 | 29% | 2.61 |
| ad_adcm | 3.4 | 42% | 1.98 |
| ad_admh | 2.0 | 22% | 1.53 |
| ad_adlbhy | 0.5 | 2% | 0.47 |
| ad_adpp | 0.8 | 58% | 0.35 |
| **total** | **117.2** | **46%** | **61.7** |

## Top admiral functions by self time across all templates

"Self" = innermost admiral frame on the sampled stack.

| function | self (s) | total (s) | templates |
|---|---:|---:|---:|
| `extract_duplicate_records` | **18.1** | 18.1 | 13 |
| `compute_tmf` | **4.91** | 4.91 | 8 |
| `derive_var_obs_number` | 4.79 | 15.4 | 12 |
| `derive_vars_joined` | 4.14 | 7.69 | 4 |
| `derive_vars_merged` | 3.58 | 11.9 | 13 |
| `derive_var_atoxgr_dir` | 2.43 | 3.16 | 1 |
| `derive_summary_records` | 2.34 | 3.91 | 3 |
| `filter_extreme` | 2.21 | 7.81 | 8 |
| `derive_var_extreme_flag` | 2.06 | 7.52 | 7 |
| `restrict_derivation` | 1.50 | 12.0 | 8 |
| `derive_param_computed` | 1.45 | 5.06 | 4 |
| `signal_duplicate_records` | 1.41 | 19.5 | 13 |

`extract_duplicate_records` alone is **29% of all derivation time across every
template**, and it appears in all 13. That is the issue's hypothesis, confirmed.

The cross-package view is just as informative — `mapply` (5.4 s self), `[[`
(2.5 s), `.Date` (1.2 s) and `[[.Date` (0.6 s) are all frames of a single
call path inside `duplicated.data.frame()`; `cli__message` carries 9.4 s of
total time.

## Slowest individual functions at 1x (254–306 subjects, ~65k BDS rows)

| function | n rows | median (s) | dup-check share | cli share |
|---|---:|---:|---:|---:|
| `derive_var_relative_flag` | 65,032 | 3.69 | 0.26 | 0.03 |
| `derive_vars_dtm (imputed)` | 29,643 | 2.66 | 0.00 | 0.01 |
| `derive_vars_dtm` | 29,643 | 2.55 | 0.00 | 0.01 |
| `compute_tmf` | 29,643 | 2.48 | 0.00 | 0.00 |
| `derive_vars_joined (bds x adsl)` | 65,032 | 2.39 | 0.10 | 0.02 |
| `derive_var_atoxgr` | 83,652 | 1.39 | 0.10 | 0.17 |
| `filter_relative` | 65,032 | 1.07 | 0.78 | 0.07 |
| `derive_var_extreme_flag` | 65,032 | 0.89 | 0.89 | 0.04 |
| `derive_vars_extreme_event` | 306 | 0.88 | 0.82 | 0.06 |
| `slice_derivation` | 65,032 | 0.87 | 0.85 | 0.05 |
| `derive_extreme_records` | 65,032 | 0.87 | 0.68 | 0.05 |
| `filter_extreme` | 65,032 | 0.84 | 0.83 | 0.06 |
| `restrict_derivation` | 65,032 | 0.81 | 0.80 | 0.06 |
| `derive_extreme_event` | 306 | 0.81 | 0.86 | 0.05 |

Two patterns stand out:

* **40 of 106 functions spend ≥25% of their runtime in the duplicate check**,
  and for eight of them it is ≥80%.
* Several functions are expensive on *tiny* inputs. `derive_vars_extreme_event`
  costs 0.88 s on **306 rows**; `derive_param_tte` 0.36 s on 306 rows. That is
  not data-dependent work — it is fixed per-call overhead (§4.1).

---

# Scaling behaviour

`03_scaling.R` re-runs 21 functions at 1x / 2x / 4x subject scale and fits
`log(time) ~ log(rows)`. A slope of 1 is linear; 2 would be quadratic.

| function | n: 1x → 4x | t: 1x → 4x | slope | verdict |
|---|---|---|---:|---|
| `derive_var_extreme_flag` | 65k → 260k | 0.91 → 4.25 s | 1.11 | linear |
| `derive_extreme_records` | 65k → 260k | 0.88 → 4.03 s | 1.09 | linear |
| `derive_vars_merged (order+mode)` | 65k → 260k | 0.73 → 3.21 s | 1.07 | linear |
| `filter_extreme` | 65k → 260k | 0.92 → 3.97 s | 1.06 | linear |
| `restrict_derivation` | 65k → 260k | 0.88 → 3.72 s | 1.04 | linear |
| `derive_vars_joined (bds x adsl)` | 65k → 260k | 2.42 → 9.76 s | 1.00 | linear |
| `slice_derivation` | 65k → 260k | 0.93 → 3.58 s | 0.97 | linear |
| `derive_vars_dtm` | 30k → 119k | 2.47 → 9.49 s | 0.97 | linear |
| `compute_tmf` | 30k → 119k | 2.49 → 9.46 s | 0.96 | linear |
| `derive_vars_dtm (imputed)` | 30k → 119k | 2.53 → 9.56 s | 0.96 | linear |
| `derive_var_relative_flag` | 65k → 260k | 4.14 → 15.14 s | 0.93 | linear |
| `derive_summary_records` | 65k → 260k | 0.28 → 0.96 s | 0.90 | linear |
| `derive_vars_dt` | 30k → 119k | 0.12 → 0.35 s | 0.75 | sub-linear |
| `derive_var_atoxgr` | 84k → 335k | 1.37 → 3.24 s | 0.62 | sub-linear |
| `derive_param_computed` | 33k → 132k | 0.12 → 0.27 s | 0.60 | sub-linear |
| `derive_var_obs_number` | 65k → 260k | 0.029 → 0.066 s | 0.59 | sub-linear |
| `derive_vars_dy` | 65k → 260k | 0.047 → 0.097 s | 0.52 | sub-linear |
| `derive_var_base` | 33k → 132k | 0.070 → 0.118 s | 0.38 | sub-linear |
| `derive_vars_query` | 1,191 → 4,764 | 0.234 → 0.341 s | 0.27 | sub-linear |
| `derive_var_merged_exist_flag` | 306 → 1,224 | 0.072 → 0.103 s | 0.26 | sub-linear |
| `derive_var_chg` | 65k → 260k | 0.006 → 0.007 s | 0.11 | sub-linear |

**No function is super-linear.** Slopes span 0.11 to 1.11; nothing comes close
to the 1.35 threshold, let alone quadratic. This is the single most useful
structural result in the report: admiral has no scaling pathology to hunt down.
The problem is entirely large constants, which means every fix below is a
straightforward win that compounds with study size rather than a risky
algorithmic rewrite.

The sub-linear entries are the fixed-overhead signature again — those functions
are dominated by per-call costs that do not grow with the data, so their cost
per row *falls* as the study gets bigger. `derive_var_chg` is the pure case:
4x the rows for 17% more time.

Note that the three datetime entries sit at 0.96–0.97 — `compute_tmf()`'s
per-element `map_dbl()` ([F3](#f3)) is scrupulously linear. It is simply linear
with a constant ~486x larger than it needs to be, which is exactly the shape of
every problem in this report.

---

# Findings

## F1 — `cli_div()` runs on the happy path of the most-called assertion {#f1}

**Ease 5 · Gain 5** · lives in **admiraldev**, not admiral

`admiraldev::assert_character_scalar()` opens a themed cli container as its
*first* statement:

```r
divid <- cli_div(theme = list(.val = list(`vec-last` = ", or ", vec_sep2 = " or ")))
```

Its only purpose is to make an *error* message read "a, b, or c" instead of
"a, b, and c". On every call that does not abort — which is every call in a
working script — the container is created, its theme parsed, and the container
torn down for nothing.

Measured, 20,000 happy-path calls:

| | per call | |
|---|---:|---|
| current | **1,399.8 µs** | |
| `cli_div()` moved inside the abort branches | **14.4 µs** | **97x faster** |
| `cli_div()` in isolation | 1,348.1 µs | i.e. it *is* the whole cost |

`derive_vars_merged()` makes 16 `assert_character_scalar()` calls, so it pays
**~22 ms of pure constant overhead per invocation** regardless of input size.
In a higher-order function that calls a derivation once per event or per slice,
this multiplies.

This is why `derive_vars_extreme_event()` costs 0.88 s on 306 rows and
`derive_param_tte()` costs 0.36 s with a 58% cli share. Across the templates,
`cli__message` carries 9.4 s of total time — 15% of all derivation time.

**Fix.** Move the `cli_div()` call inside each `cli_abort()` branch. Same
applies to `assert_unit()`. These are the only two admiraldev functions that
call `cli_div()` eagerly; `admiral::get_admiral_option()` already has it on the
error path only.

> A fix in admiraldev benefits every pharmaverse package at once. It is the
> cheapest change in this report and the one with the widest blast radius.
> It does require a coordinated admiraldev release, which is the only reason
> this is not purely an admiral-side task.

## F2 — `extract_duplicate_records()` uses `duplicated.data.frame()` {#f2}

**Ease 5 · Gain 5**

```r
# R/duplicates.R
data_by <- dataset %>% ungroup() %>% mutate(!!!by_vars, .keep = "none")
is_duplicate <- duplicated(data_by) | duplicated(data_by, fromLast = TRUE)
dataset %>% ungroup() %>% mutate(!!!by_vars) %>%
  select(...) %>% filter(is_duplicate) %>% arrange(!!!by_vars) %>% new_admiral_df()
```

Two separate problems.

**(a) `duplicated.data.frame()` is the wrong tool.** For a frame with more than
one column its implementation is:

```r
duplicated(do.call(Map, `names<-`(c(list, x), NULL)), fromLast = fromLast)
```

It materialises **one R list per row** and hashes those lists. On a
65,032 × 6 key frame that is 65,032 small allocations, done twice (once
forward, once `fromLast`). The `mapply` / `[[` / `[[.Date` frames at the top of
the cross-package profile are exactly this. A `Date` column makes it worse:

| n | columns | `duplicated()` | `vec_duplicate_detect()` | speed-up |
|---:|---|---:|---:|---:|
| 20,000 | 5 incl. Date | 0.20 s | 0.0010 s | **201x** |
| 100,000 | 5 incl. Date | 1.16 s | 0.0050 s | **229x** |
| 500,000 | 5 incl. Date | 6.72 s | 0.0250 s | **271x** |
| 500,000 | 4, no Date | 1.90 s | 0.0320 s | 63x |

`vctrs::vec_duplicate_detect()` is a single C-level hash pass and returns an
identical logical vector (verified with `identical()`).

**(b) The work after the check is unconditional.** The second full-width
`mutate()`, the `select()`, the `filter()` and the `arrange()` all run even
when there are zero duplicates — which is the overwhelmingly common case, since
the whole point of the check is that it usually passes. An early return costs
one `if`.

**Fix.** Swap `duplicated()` for `vctrs::vec_duplicate_detect()` and return
early when `!any(is_duplicate)`. `vctrs` is already in admiral's dependency
closure via dplyr and tidyr; adding it to `Imports` is a formality, not a new
dependency.

**Further opportunity (not prototyped).** `derive_var_obs_number()` calls the
check on data it has *just sorted* by `(by_vars, order)`. On sorted input,
duplicate detection is an O(n) adjacency scan with no hashing at all:

| n | `duplicated()` on sorted data | adjacency scan | speed-up |
|---:|---:|---:|---:|
| 100,000 | 1.12 s | 0.008 s | 140x |
| 500,000 | 6.65 s | 0.035 s | 190x |

That is a further ~1.4x over the vctrs version at 500k rows, at the cost of a
correctness precondition (groups must be contiguous) that is easy to get wrong
if the sort is ever removed. Worth doing, but after F2 lands.

## F3 — `compute_tmf()` extracts hour/minute/second one element at a time {#f3}

**Ease 5 · Gain 4**

```r
# R/derive_vars_dtm.R:1030
hms <- c("hour", "minute", "second")
time_part <- map(set_names(hms), function(y) map_dbl(dtm, function(x) exec(y, x)))
```

This makes `3 × length(dtm)` separate R-level calls, each re-dispatching
`hour()`/`minute()`/`second()` on a length-1 `POSIXct`. All three are already
fully vectorised.

| 100,000 datetimes | time |
|---|---:|
| current `map_dbl()` | 3.40 s |
| `list(hour = hour(dtm), minute = minute(dtm), second = second(dtm))` | 0.007 s |
| | **486x** |

Measured in situ: `compute_tmf()` itself 2.48 s → 0.17 s (**14.5x**),
`derive_vars_dtm()` 2.55 s → 0.20 s (**12.6x**), output identical.

`compute_tmf()` is 4.91 s of self time across 8 templates. This is the second
largest single line of waste in the package and the easiest to fix.

> Minor hazard to note while editing: the function later does
> `map <- c(hour = "H", minute = "M", second = "S")`, shadowing `purrr::map`
> inside its own body. Harmless today because the shadow happens after the last
> `map()` call, but it is a trap for the next person.

## F4 — `filter_extreme()` uses a grouped `slice()` where an index would do {#f4}

**Ease 3 · Gain 4**

```r
# R/filter_extreme.R
data <- dataset %>%
  derive_var_obs_number(new_var = !!tmp_obs_nr, order = order, by_vars = by_vars, ...) %>%
  group_by(!!!by_vars)
data <- if (mode == "first") slice(data, 1L) else slice(data, n())
```

`derive_var_obs_number()` has already sorted the data by `(by_vars, order)`, so
the groups are contiguous and the first/last row of each is a pure index
calculation. `group_by() %>% slice()` instead rebuilds the group index and
slices group by group.

| 500,000 rows, first-per-group | time | vs dplyr |
|---|---:|---:|
| `group_by() %>% arrange() %>% slice(1L)` | 0.79 s | — |
| sort once, then first-occurrence index | 0.064 s | **12.3x** |
| data.table `.SD[1L]` | 0.052 s | 15.1x |

Measured in situ (after F1–F3 are applied, so this is the marginal gain):
`filter_extreme()` 0.87 s → 0.092 s (**9.5x**), `filter_relative()` 1.06 s →
0.19 s (**5.5x**), `derive_var_relative_flag()` 4.14 s → 0.79 s (**5.2x**).

Graded **3** rather than 5 because the rewrite relies on the sort that
`derive_var_obs_number()` performs. That coupling is implicit today; making it
explicit — a comment, an argument, or folding the index computation into
`derive_var_obs_number()` itself — is part of the work, and new tests should
cover the empty-input, single-group and `by_vars = NULL` paths.

## F5 — `get_joined_sub_data()` groups by one row per group {#f5}

**Ease 3 · Gain 3**

```r
# R/derive_joined.R:1281
data_joined %>%
  group_by(!!!by_vars, !!tmp_obs_nr_left) %>%
  filter_if(filter_join) %>%
  ungroup()
```

`tmp_obs_nr_left` holds one distinct value per row of the left-hand dataset, so
this creates **one group per left-hand row** — 65,032 groups on the ADVS
benchmark — and then runs a grouped `filter()` over them. 213 of ~260 profile
samples for `derive_vars_joined()` land inside that single `filter_if()`.

The grouping is only needed when `filter_join` contains a summary or window
function (`n()`, `all()`, `max()`, `lag()`, …). When it is a plain row-wise
condition such as `ADT >= TRTSDT`, the identical result comes from an ungrouped
filter:

| 500,000 rows | time | vs current |
|---|---:|---:|
| grouped `filter()`, 1 row per group | 2.95 s | — |
| ungrouped `filter()` | 0.011 s | **268x** |
| data.table `.I` form (grouped) | 0.42 s | 7.0x |
| data.table `.SD[...]` form (grouped) | 53.2 s | **0.05x** |

Measured in situ: `derive_vars_joined (bds x adsl)` 2.42 s → 0.18 s
(**13.6x**), output identical. The other joined functions gain 1.2–1.4x,
because their filters *do* use summary functions and correctly keep the
grouped path.

Graded **3**: the fix needs a static check of the filter expression for summary
functions. The prototype walks the expression tree against a list of ~26 known
summary/window function names. That list is a heuristic — it would miss a
user-defined summary function — so the safe form is to default to the grouped
path and take the fast path only on a positive match of "no calls at all except
known-scalar ones", rather than the reverse. Needs a design decision and
dedicated tests.

## F6 — Templates spend 46% of their wall clock in `save(compress = "bzip2")` {#f6}

**Ease 5 · Gain 3** · affects template users, not the package

Every template ends with, e.g.:

```r
save(adlb, file = file.path(dir, "adlb.rda"), compress = "bzip2")
```

Across the 13 templates that is **54.4 s of 117.2 s**. On `ad_advs` it is 64%
of the run; on `ad_adlb`, 55%. bzip2 is the slowest of R's three compressors
and is rarely the right default for a working file.

This is not admiral's derivation code, and it is arguably outside the scope of
#3157. It is included because it is the largest single entry in the raw profile
and because anyone benchmarking admiral via the templates will be misled by it.
Switching the templates to `compress = "gzip"` (or dropping compression for
scratch output) is a one-word change per template.

## F7 — Smaller items, not prototyped {#f7}

| item | ease | gain | note |
|---|:--:|:--:|---|
| `derive_var_atoxgr_dir()` — `bind_rows()`/`vec_rbind()` is 0.25 s of 0.60 s; the function rebinds grade subsets rather than assigning into one vector | 3 | 2 | still the slowest function after all five patches (0.93 s) |
| `create_single_dose_dataset()` — a `case_when()` inside `mutate()` is 0.27 s of 0.45 s on 2,000 rows | 3 | 1 | now the 3rd slowest remaining |
| `convert_date_to_dtm()` — 0.26 s on 65k rows, `as.POSIXlt.POSIXct` round-trips in the profile | 4 | 1 | |
| `filter_relative()` chains `derive_var_obs_number()` + `filter_extreme()` + `derive_vars_merged()`, each re-running its own duplicate check on the same data | 2 | 2 | mostly absorbed by F2+F4; a shared-check refactor would get the rest |

---

# Is data.table worth it?

**Recommendation: no.** Not as a dependency, and not as a backend.

`04_datatable_prototypes.R` benchmarks every primitive admiral actually leans
on, at 20k / 100k / 500k rows, with `setDTthreads(1)` (multi-threading would
make admiral's output dependent on machine configuration, and CRAN limits
check-time threads anyway). Speed-up is relative to what admiral does today:

| operation | vctrs / restructure | data.table | admiral's bottleneck? |
|---|---:|---:|---|
| duplicate detection (5 cols incl. Date) | **271x** | 43x | **yes — #1** |
| duplicate detection, sorted input | **190x** | — | **yes — #1** |
| h/m/s extraction from datetimes | **486x** | n/a | **yes — #2** |
| grouped filter, 1 row per group | **268x** (just drop the grouping) | 7.0x best case, **0.05x** naive | **yes — #3** |
| first/last per group | 12.3x | 15.1x | yes |
| `arrange` (4 keys) | 1.8x (base radix) | 2.6x | no |
| grouped `summarise` | — | 5.4x | no |
| `left_join` | — | 1.6x | no |
| `mutate` (2 cols) | — | 0.4–2.0x | no |
| `distinct` (3 keys) | 1.1x | 0.7x | no |

Reading the table:

1. **The three biggest wins do not need data.table.** Two come from `vctrs`,
   which is already in admiral's dependency closure via dplyr and tidyr. The
   third comes from deleting a `group_by()` that should never have been there —
   268x, from removing code.
2. **Where data.table genuinely wins, admiral is not spending time.** Grouped
   `summarise` at 5.4x and `left_join` at 1.6x are real, but those operations
   are a rounding error in the profiles. Converting them would add a hard
   dependency to chase <2% of runtime.
3. **A naive port would make things worse.** The `.SD[cond]` idiom — exactly
   what a mechanical dplyr→data.table translation of `get_joined_sub_data()`
   produces — is **18x slower** than the dplyr code it replaces (53.2 s vs
   2.95 s at 500k rows). Getting data.table's performance requires writing
   `.I`-index data.table, which is a different skill from writing dplyr, and
   admiral's contributor base is a volunteer pharma community whose
   contribution guide, templates, vignettes and 88 source files are uniformly
   tidyverse.
4. **The costs are real and recurring.** Reference semantics sit badly with
   admiral's stated contract that functions are pure and have no side effects
   (`copy()` everywhere, or subtle aliasing bugs). `admiraldev`'s assertions,
   `new_admiral_df()` and the metadata-preservation machinery all assume
   data.frame semantics. Downstream TA and company packages compose admiral
   functions with their own dplyr code; a `data.table` coming back out of a
   derivation would change behaviour at every boundary. And a mixed codebase is
   harder to review, which for a submission-facing package is a validation
   cost, not just a style preference.

**One caveat, stated honestly.** Nothing above argues data.table is slow — it
is excellent, and on a pure sort-and-aggregate workload it would beat the
tidyverse stack. The argument is that admiral's measured bottlenecks are not
sort-and-aggregate; they are an unconditional `cli_div()`, a hash on a list of
lists, a per-element `map_dbl()`, and two unnecessary `group_by()` calls. Fix
those first. If a future profile — after these fixes — shows grouped aggregation
dominating, the question is worth reopening; `04_datatable_prototypes.R` is
written so it can be re-run to check.

**A narrower alternative, if more speed is wanted later.** Use `vctrs`
deliberately rather than incidentally: `vec_duplicate_detect()`,
`vec_duplicate_id()`, `vec_slice()`, `vec_unique()`. No new dependency, C-level
performance on the hashing operations that dominate admiral, and it stays
inside the tidyverse idiom contributors already know.

> One trap worth recording: the **exported** `vctrs::vec_order()` is the old
> non-radix path and is ~15x *slower* than `dplyr::arrange()` (2.30 s vs 0.084 s
> at 500k rows). dplyr calls the internal `vec_order_radix()`. If ordering ever
> needs optimising, use `base::order(..., method = "radix")`, not
> `vctrs::vec_order()`.

---

# Verified results

`05_patch_experiments.R` applies each fix by rebinding the function in a
throw-away session, re-runs the affected benchmarks, and checks the output with
`all.equal()` against the unpatched version before recording any timing.

**All 60 patch × benchmark comparisons produced identical output.**
(`results/05_patch_equivalence_1x.csv`)

## Per patch

Patches are applied cumulatively in order, so P4 and P5 figures are marginal
gains on top of P1–P3. The two overlap heavily in which functions they touch,
so their individual "total saved" columns double-count; the authoritative
number is the full-registry total below.

| patch | finding | functions | median speed-up | max |
|---|---|---:|---:|---:|
| P1 vctrs duplicate detection + early exit | [F2](#f2) | 16 | 1.64x | 6.5x |
| P2 vectorise `compute_tmf()` | [F3](#f3) | 6 | 5.87x | 13.8x |
| P3 skip needless grouping in joins | [F5](#f5) | 6 | 1.29x | 13.6x |
| P4 lazy `cli_div()` in assertions | [F1](#f1) | 21 | 2.80x | 7.0x |
| P5 index slice in `filter_extreme()` | [F4](#f4) | 11 | 6.63x | 10.0x |

## Full registry, all patches applied

**33.46 s → 8.96 s = 3.73x**, 24.5 s saved, across 106 functions.

| family | n | before (s) | after (s) | speed-up |
|---|---:|---:|---:|---:|
| datetime | 17 | 9.11 | 2.00 | 4.6x |
| bds | 19 | 5.64 | 1.67 | 3.4x |
| extreme | 7 | 4.51 | 0.64 | 7.0x |
| join | 5 | 4.13 | 0.85 | 4.9x |
| util | 12 | 3.99 | 1.00 | 4.0x |
| param | 13 | 2.21 | 0.84 | 2.6x |
| merge | 7 | 1.22 | 0.27 | 4.5x |
| grading | 2 | 1.98 | 1.33 | 1.5x |
| occds | 4 | 0.42 | 0.20 | 2.1x |
| adsl | 4 | 0.17 | 0.09 | 1.8x |
| compute | 16 | 0.09 | 0.06 | 1.6x |

Biggest individual wins:

| function | before (s) | after (s) | speed-up |
|---|---:|---:|---:|
| `extract_duplicate_records` | 0.70 | 0.025 | **28.1x** |
| `derive_vars_joined (bds x adsl)` | 2.39 | 0.095 | **25.1x** |
| `signal_duplicate_records` | 0.83 | 0.042 | **19.8x** |
| `compute_tmf` | 2.48 | 0.171 | 14.5x |
| `derive_vars_dtm` | 2.55 | 0.202 | 12.6x |
| `derive_vars_dtm (imputed)` | 2.66 | 0.226 | 11.7x |
| `derive_vars_merged (order+mode)` | 0.76 | 0.073 | 10.4x |
| `filter_extreme` | 0.84 | 0.092 | 9.2x |
| `derive_extreme_records` | 0.87 | 0.106 | 8.2x |
| `derive_extreme_event` | 0.81 | 0.116 | 7.0x |
| `derive_vars_extreme_event` | 0.88 | 0.130 | 6.8x |
| `derive_var_extreme_flag` | 0.89 | 0.137 | 6.5x |
| `filter_relative` | 1.07 | 0.191 | 5.6x |
| `derive_var_relative_flag` | 3.69 | 0.789 | 4.7x |

No function regressed by more than measurement noise (the only entry below
0.85x is `count_vals`, which moved from 0 ms to 1 ms).

`derive_vars_extreme_event()` — the function named in the issue — goes from
0.88 s to 0.13 s, a **6.8x** improvement.

## End to end, all 13 templates

| template | derivation before (s) | after (s) | speed-up |
|---|---:|---:|---:|
| ad_adcm | 2.03 | 0.68 | 3.00x |
| ad_adeg | 11.64 | 3.94 | 2.95x |
| ad_adae | 3.87 | 1.43 | 2.71x |
| ad_adppk | 3.99 | 1.94 | 2.05x |
| ad_adsl | 3.10 | 1.57 | 1.97x |
| ad_advs | 7.68 | 3.98 | 1.93x |
| ad_admh | 1.53 | 0.80 | 1.90x |
| ad_adab | 2.68 | 1.52 | 1.76x |
| ad_adlb | 14.75 | 8.46 | 1.74x |
| ad_adlbhy | 0.48 | 0.28 | 1.74x |
| ad_adex | 3.35 | 1.96 | 1.71x |
| ad_adpc | 6.28 | 3.69 | 1.70x |
| ad_adpp | 0.35 | 0.26 | 1.35x |
| **total** | **61.7** | **30.5** | **2.02x** |

## What remains after all five fixes

| function | n rows | after (s) | why |
|---|---:|---:|---|
| `derive_var_atoxgr` | 83,652 | 0.93 | [F7](#f7) — `bind_rows` in `derive_var_atoxgr_dir()` |
| `derive_var_relative_flag` | 65,032 | 0.79 | genuine work; three chained derivations |
| `create_single_dose_dataset` | 2,000 | 0.41 | [F7](#f7) — `case_when()` in a `mutate()` |
| `derive_var_atoxgr_dir (low)` | 83,652 | 0.40 | as above |
| `convert_date_to_dtm` | 65,032 | 0.26 | [F7](#f7) |

---

# Recommended sequencing

| order | change | finding | ease | gain | why here |
|:--:|---|---|:--:|:--:|---|
| 1 | Vectorise `compute_tmf()` | [F3](#f3) | 5 | 4 | smallest, safest diff; 12–14x on the datetime family; entirely within admiral |
| 2 | `vec_duplicate_detect()` + early exit in `extract_duplicate_records()` | [F2](#f2) | 5 | 5 | one function, 28x; unblocks 40 of 106 benchmarks |
| 3 | Lazy `cli_div()` in `admiraldev` assertions | [F1](#f1) | 5 | 5 | biggest total win, but needs an admiraldev release — start it early, land it when it lands |
| 4 | Index-based slice in `filter_extreme()` | [F4](#f4) | 3 | 4 | needs the sort-contiguity precondition made explicit + new tests |
| 5 | Conditional grouping in `get_joined_sub_data()` | [F5](#f5) | 3 | 3 | needs a design decision on how to detect summary functions safely |
| 6 | `compress = "gzip"` in the templates | [F6](#f6) | 5 | 3 | independent of everything else; halves template wall clock |
| 7 | The [F7](#f7) items | [F7](#f7) | 2–4 | 1–2 | re-profile first; after 1–5 the picture changes |

Steps 1–3 alone are roughly 10 lines of code and deliver most of the 3.7x.

## Suggested regression guard

The fixes above are all constant-factor, so they are easy to lose again. A
cheap guard: keep `speed-testing/02_function_benchmarks.R` and assert in CI
that the registry total stays under a threshold, or use `{bench}`/`{touchstone}`
on the ten functions in the "biggest wins" table. Without this, the next
well-meaning `cli_div()` or `map_dbl()` will reintroduce the same class of
defect.

---

# Caveats

* Single machine, single run of each configuration: R 4.5.1,
  x86_64-pc-linux-gnu, 48 cores, admiral 1.6.1.9001, admiraldev 1.6.1.9002,
  dplyr 1.2.0, data.table 1.17.8. Timings are medians of 3 reps with the
  process otherwise idle, but they are not multi-machine averages. Ratios are
  far more reliable than absolute seconds.
* `pharmaversesdtm`/`pharmaverseadam` are modest (254–306 subjects). Scaling to
  4x was done by replicating subjects, which preserves per-subject record
  counts and category distributions but not the cardinality growth of a real
  larger study. The §5 slopes should be read as "no pathology found", not as a
  guarantee for a 10,000-subject study.
* The five prototype fixes are **measurement devices, not a proposed diff**.
  They are written to be liftable, and their output is verified identical on
  these fixtures, but they have not been run against admiral's full test suite.
  Each needs `devtools::test()`, `lintr::lint_package()` and `devtools::check()`
  before it becomes a PR, and F4/F5 need new tests of their own.
* F1 is an admiraldev change. Landing it requires a coordinated release; the
  admiral-side numbers in this report assume it has landed.
* Memory was not profiled. `set_admiral_options(save_memory = TRUE)` switches
  several joined functions to a lower-memory, higher-runtime algorithm; the
  interaction between that option and these fixes was not examined.

---

# Appendix: what is in `speed-testing/`

| file | purpose |
|---|---|
| `README.md` | how to re-run everything |
| `R/utils_bench.R` | timing, `Rprof` sampling, interval calibration, self/total attribution, subject scaling |
| `R/bench_data.R` | pharmaverse fixtures at a given subject scale |
| `R/bench_registry.R` | the 106 benchmarks |
| `R/template_worker.R` | profiles one template in a clean subprocess (`plain`/`patched`) |
| `R/patches.R` | the five prototype fixes; `apply_patches()` |
| `01_templates.R` | baseline across all `ad_*.R` templates |
| `02_function_benchmarks.R` | the registry, with dup/assert/cli attribution |
| `03_scaling.R` | 1x/2x/4x, log-log slopes |
| `04_datatable_prototypes.R` | dplyr vs vctrs vs base vs data.table |
| `05_patch_experiments.R` | fixes applied, measured, equivalence-checked |
| `06_templates_patched.R` | templates before vs after |
| `results/*.csv` | every number quoted above |
