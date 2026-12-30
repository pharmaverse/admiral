# `speed-testing/` — performance assessment for issue #3157

A self-contained, re-runnable benchmarking harness. Nothing in here is part of
the package: no file under `R/`, `man/`, `NAMESPACE` or `DESCRIPTION` is
touched, and the prototype fixes are applied by rebinding functions inside a
throw-away R session.

**Read [`REPORT.md`](REPORT.md) for the findings.** Render it with:

```r
rmarkdown::render("speed-testing/REPORT.md", output_format = "html_document")
```

## Running it

All scripts are run from the package root and write CSVs into `results/`.

```sh
Rscript speed-testing/01_templates.R              # baseline: all 13 ad_*.R templates
Rscript speed-testing/02_function_benchmarks.R 1  # 106 per-function benchmarks at 1x
Rscript speed-testing/03_scaling.R 1,2,4          # log-log scaling slopes
Rscript speed-testing/04_datatable_prototypes.R   # dplyr vs vctrs vs data.table
Rscript speed-testing/05_patch_experiments.R 1    # candidate fixes, measured + verified
Rscript speed-testing/06_templates_patched.R      # templates, before vs after
```

`01`, `05` and `06` take a few minutes each; `03` at `1,2,4` takes ~20 min.

Requires `pharmaversesdtm`, `pharmaverseadam` (Suggests) and, for script `04`
only, `data.table`. If `data.table` is absent, `04` still runs and reports the
`dplyr`/`vctrs`/base comparisons.

## Layout

| path | what it is |
|---|---|
| `R/utils_bench.R` | timing, `Rprof` sampling, self/total attribution, subject-scaling |
| `R/bench_data.R` | builds the pharmaverse fixtures at a given subject scale |
| `R/bench_registry.R` | the 106 benchmarks, grouped by family |
| `R/template_worker.R` | profiles one template in a clean subprocess (`plain` / `patched`) |
| `R/patches.R` | the five prototype fixes, appliable with `apply_patches()` |
| `01_templates.R` … `06_templates_patched.R` | the measurement scripts |
| `results/*.csv` | everything the scripts produced on the run described in the report |

## Notes on method

* **Effective sample interval.** `Rprof()` asks the kernel for an interval but
  on Linux `ITIMER_PROF` only fires on scheduler ticks (~10 ms), so the
  requested interval can be a 5x underestimate. `eff_interval()` calibrates
  sample count against measured wall time instead of trusting the request.
* **Self vs total time.** *Self* time is time where the function is the
  innermost *admiral* frame on the sampled stack — what you would win by
  optimising that function's own body. *Total* is time where it appears
  anywhere on the stack.
* **I/O is separated.** Every template ends with
  `save(..., compress = "bzip2")`, which on the large finding domains costs
  more than the entire derivation. Scripts `01` and `06` report `io_s` apart
  from `derivation_s`.
* **Scaling.** `scale_subjects()` replicates subjects with suffixed
  `USUBJID`/`SUBJID`, which keeps per-subject record counts and category
  distributions identical to the source data.
* **Equivalence.** Every prototype fix in `05` is checked with `all.equal()`
  against the unpatched output before its timing is recorded; the result is in
  `results/05_patch_equivalence_1x.csv`.
