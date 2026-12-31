# cytoJointR 1.0.0

First release of `cytoJointR` for donor-paired Bayesian and empirical-Bayes
inference on polyfunctional intracellular cytokine staining (ICS) assays.

## Public API (12 exports + S3 `plot()`)

* **Ingest, gate & describe:** `cj_read_fcs()` (pre-gated FCS files with spillover
  compensation), `cj_gate()` (pooled or batch-stratified control gating with
  `cofactor = "auto"` and QC flags), `cj_data()` (unified constructor for count
  tables, cell-level event tables, `polyICSFlow` `MarkerComb` tables, or
  population subsetting), and `cj_describe()` (counts, percentages, and signed
  unclipped net percentages).
* **Call responders:** `cj_call_poly()` (fast pure-MIT subset Beta-Binomial EM
  polyfunctionality caller with COMPASS-scale `poly_FS`/`poly_PFS`, global Newton
  q-values, and Barber-Candès mirrored-negative empirical-null calls),
  `cj_call_mimosa2()` (native MIT baseline-adjusted MIMOSA2 across all non-null
  Boolean subsets by default via `positive = "all"`, or collapsed `"any"`/single
  marker, with calibrated `missing_control = "marginal"`, component state
  posteriors `mimosa2_p_boosted`/`mimosa2_p_denovo`/`mimosa2_p_control_drop`/
  `mimosa2_p_preexisting`/`mimosa2_p_waned`, and per-subset convergence tracking),
  and `cj_call_compass()` (native `COMPASS::SimpleCOMPASS()` adapter with
  multi-run convergence diagnostics and experimental missing-control modes).
* **Fit, score & report:** `cj_fit()` (unified fitter: Stan-free empirical-Bayes
  pooled conjugate default `method = "eb"`, unpooled `method = "dirichlet"`, and
  optional hierarchical Stan HMC `method = "stan"` with `model = "m1dm"` default),
  `cj_scores()` (`by = "global" | "marker" | "pattern" | "intensity" | "draws"`
  for signed unclipped `RMS`, `CPS`, `poly_absolute`, `poly_marginal`, `breadth`,
  experimental `CCS` with support gate, and fluorescence `NICR`/`Poly-NICR`/`FIS`),
  `cj_visit_change()` (longitudinal per-donor and population visit-change contrasts),
  `cj_report()` (`type = "compass"` concordance and `type = "baseline"`
  baseline-adjusted reports supporting both pure-MIT `caller = "poly"` and
  `caller = "compass"`), and `cj_simulate()` (`type = "counts" | "cells"`).
* **Visualize:** standard S3 `plot()` methods on `cj_gate`, `cj_data`
  (`type = "at_least" | "exactly" | "heatmap"`), `cj_scores` (forest plot for
  global scores and donor-by-pattern response heatmap for pattern scores),
  `cj_compass`, and `cj_compass_report`.

## Core design & calibration highlights

* **Stan-free and COMPASS-free by default:** `cmdstanr` and `COMPASS` are in
  `Suggests`, so `cj_fit(method = "eb")`, `cj_call_poly()`, `cj_call_mimosa2()`,
  `cj_gate()`, `cj_describe()`, `cj_scores(by = "intensity")`, and
  `cj_report(type = "baseline")` install and run with zero external backends.
* **Missing-control provenance:** zero-event (`N = 0`) controls are treated as
  missing (`control_sample_id = NA`); `cj_data()` warns on missing all-negative
  rows without `N` and on unmatched control labels;
  `cj_call_mimosa2(missing_control = "marginal")` handles single missing controls
  with calibrated false-positive rates in simulation.
* **Calibration & reporting:** `cj_report(type = "compass")` keeps
  `compass_call_max_gamma` and `compass_call_response` in separate columns with
  `max mean gamma > 0.5` driving concordance; `CCS` is explicitly flagged
  `experimental = TRUE`; score definitions ship in `?cj_scores` and
  `vignette("glossary", package = "cytoJointR")`.
* **Control gating:** `cj_gate()` supports `by = "<batch column>"`, label-free
  `cofactor = "auto"`, and QC flags (`cut_in_broad_tail`,
  `high_control_positive`, `batch_without_control`, `batch_cut_spread`).
