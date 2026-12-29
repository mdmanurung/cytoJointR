# cytoJointR 1.0.0

* **Minimalist 12-export public API + S3 `plot()`**: consolidated 53 exports down to 12 intuitive
  functions (`cj_read_fcs()`, `cj_data()`, `cj_gate()`, `cj_describe()`, `cj_fit()`, `cj_scores()`,
  `cj_visit_change()`, `cj_call_poly()`, `cj_call_mimosa2()`, `cj_call_compass()`, `cj_report()`,
  `cj_simulate()`) plus S3 `plot()` methods (`cj_gate`, `cj_data`, `cj_scores`, `cj_compass`,
  `cj_compass_report`), moving advanced tuning knobs behind `...`.

## API harmonization & new polyfunctionality callers

* **Harmonized 6-family API (53 → 39 exports):**
  - *Ingest & build:* `cj_read_fcs()`, `cj_read_gatingset()`, `cj_from_counts()`,
    `cj_from_cells(thresholds = )`, `cj_from_gatingset()`, `cj_from_polyicsflow()`,
    `cj_subset()`.
  - *Gate:* `cj_gate()`, `cj_cofactor()`.
  - *Fit:* unified `cj_fit(method = c("eb", "stan", "dirichlet"), draw_level = c("sample", "structured"), n_draws = 4000L, a0 = 0.5, ...)`,
    defaulting to the fast Stan-free empirical-Bayes pooled conjugate model (`method = "eb"`),
    with hierarchical HMC (`method = "stan"`, `model = "m1dm"` or `"m1"`) and unpooled conjugate
    Dirichlet (`method = "dirichlet"`).
  - *Call:* `cj_call_poly()`, `cj_call_mimosa()`, `cj_call_mimosa2()`, `cj_call_compass()`.
  - *Score:* `cj_scores()`, `cj_scores_markers()`, `cj_scores_patterns()`,
    `cj_scores_intensity()`, `cj_score_draws()`, `cj_visit_change()`, `cj_describe()`.
  - *Report, quickstart & plot:* `cj_report_compass()`, `cj_report_baseline()`,
    `cj_plot_report()`, `cj_quickstart(run = c("poly", "compass"))`, and `cj_plot_*()`.
  - Unified argument names (`n_donors`, `n_draws`, `missing_control`, `level = 0.9`,
    `draw_level`), unexported 11 internal/reference helpers, and removed redundant wrappers.

* **New `cj_call_poly()`:** fast, pure-MIT subset-level empirical-Bayes polyfunctionality
  caller (no MCMC, no CmdStan or COMPASS dependency). Fits the two-component Beta-Binomial EM
  independently to each non-null Boolean marker pattern within every
  `stimulation x parent_population x visit` group and returns COMPASS-scale functionality
  (`poly_FS`), polyfunctionality (`poly_PFS`), `poly_p_response`, global Newton q-values
  (`poly_fdr`, `poly_response`), per-subset probabilities (`$subsets`), and a Barber–Candès
  mirrored-negative empirical-null call (`mirror_pfs_z`, `mirror_tau`, `mirror_response`).

* **Multi-subset `cj_call_mimosa2(positive = "all")`:** extends baseline-adjusted MIMOSA2 to
  fit every non-null Boolean pattern with at least `min_pos_cells` total positive cells,
  returning baseline-adjusted `mimosa2_FS` and `mimosa2_PFS`, global Newton q-values across
  all donor-by-subset pairs (`mimosa2_fdr`, `mimosa2_response`), and per-subset posteriors in
  `$subsets`.

## Core capabilities & release hardening

* Release 1.0.0 hardening: `cmdstanr` moved to `Suggests` so Stan-free workflows
  (`cj_fit(method = "eb")`, `cj_call_poly()`, `cj_call_mimosa2()`, `cj_call_mimosa()`,
  `cj_gate()`, `cj_scores_intensity()`, `cj_report_compass()`, `cj_report_baseline()`)
  install without CmdStan; zero-event (`N = 0`) controls are treated as missing
  (`control_sample_id = NA`); `cj_report_compass()` and `cj_report_baseline()` keep
  `compass_call_max_gamma` and `compass_call_response` in separate columns with
  `max mean gamma > 0.5` driving concordance; `cj_from_counts()` warns on missing
  all-negative rows without `N`, warns when no sample matches control, and gains `control =`;
  `cj_default_priors()` checked by 100-replicate SBC; score definitions added to `?cj_scores`
  and `vignettes/glossary.Rmd` shipped in the package.

* `cj_call_mimosa()`: MIMOSA-like single-visit model (one stimulated and one control sample per
  donor, no baseline), inspired by Finak et al. (2014, ADR 0005) and not validated for parity
  against Bioconductor `MIMOSA`. Ships with `missing_control = "drop"` only. Control borrowing
  (`missing_control = "borrow"`) for `cj_call_mimosa()` and `cj_call_mimosa2()` was withheld
  from v1.0.0 after tripping ADR 0005's dev calibration stop rule (16/34 cells failed in
  `cj_call_mimosa2()`, max FPR excess +0.152; 41/48 failed in `cj_call_mimosa()`, max +0.288).

* `cj_read_fcs()` reads pre-gated FCS files (one per sample) into the `cells` table, applying
  each file's spillover matrix (`compensate = TRUE`); markers are chosen by channel name or
  exact channel description. `cj_read_gatingset()` does the same for one population of a
  flowWorkspace `GatingSet`. Both feed `cj_gate()`, `cj_from_cells()` and `cj_quickstart()`.

* `cj_report_baseline()`: one row per donor and follow-up visit with COMPASS at the baseline and
  follow-up visits beside the baseline-adjusted `cj_call_mimosa2()` call, and an `agreement`
  class (`both`, `pre_existing`, `compass_only`, `mimosa2_only`, `neither`, `not_assessed`).
  `pre_existing` marks donors COMPASS calls at both visits whose response MIMOSA2 does not
  see rise.

* `cj_call_mimosa2()`: native MIT implementation of the MIMOSA2 design (ADR 0004; no upstream
  code, no extra package) for baseline-adjusted positivity calls: one fit per stimulation,
  parent population and follow-up visit, with each donor's stimulated and control samples at
  the baseline and follow-up visits. Supports `positive = "any"`, one marker name, or
  `positive = "all"` (multi-subset polyfunctional mode). Donors without required samples are
  listed in `excluded`. `missing_control = "marginal"` lets a donor with one missing control
  enter (held-out FPR within 0.05 of paired donors in 24/24 cells; TPR 0.06 to 0.32 lower).

* `cj_call_compass(n_runs = , diagnostics = )`: checks convergence of the COMPASS call by
  refitting with independent seeds `seed`, `seed + 1`, ... (`diagnostics = TRUE` uses at least
  5 runs so a call never ties). Adds per-donor rank-normalised R-hat and bulk ESS of `gamma`,
  FS and PFS (`compass_gamma_rhat`, `compass_FS_ess`, ...), `compass_runs_called`,
  `unstable_call`, and `compass_call_unsupported` (at most half of the runs make the reported
  call). Simulation behind defaults (40 donors, 4 markers, 12 weak-effect sets): with 5 runs,
  `unstable_call` recall 1.00 (precision 0.35), `compass_call_unsupported` recall 1.00
  (precision 0.95). `diagnostics$summary` counts flagged donors and runtime.

* `cj_report_compass()` and `cj_plot_report()`: one table per donor, stimulation and visit with
  the COMPASS call (FS, PFS, response probability, `compass_max_gamma`, `control_source`) beside
  cytoJointR magnitudes with 90% intervals (RMS, CPS, per-marker magnitude) and, from cells,
  NICR and Poly-NICR with a cell bootstrap. Defaults to `magnitude_model = "c0eb"` (Stan-free
  empirical-Bayes pooled conjugate; `"c0"` is unpooled Dirichlet; `"m1dm"` calls
  `cj_fit(method = "stan", model = "m1dm")`). A `concordance` column flags discrepancies between
  the COMPASS call and the RMS interval.

* Hardened `cj_gate()`: `by = "<samples column>"` finds one cut per batch on that batch's
  control events and `cj_from_cells()` applies it (batches below `min_batch_events` warn and
  take the pooled cut). `method = "auto"` chooses tail or quantile per marker from control
  tail ratio (experimental). `$qc` and `print()` carry QC flags (`cut_in_broad_tail`,
  `high_control_positive`, `batch_without_control`, `batch_cut_spread`); `cj_plot_gate()`
  displays them. `cj_cofactor()` and `cofactor = "auto"` compute a label-free asinh cofactor
  from the negative-peak spread; `cj_simulate_gate_cells()` simulates controls with known truth.
  On two public FCS datasets (9 markers), tail + `by` + `cofactor = "auto"` raised mean Cohen's
  kappa against expert FlowJo gates from 0.604 to 0.825.

* `cj_call_compass(missing_control = c("drop", "donor", "population"))`: experimental missing-control
  handling for COMPASS, recording `control_source`, `control_fallback`, and `control_shift_check`
  (ADR 0003).

* `cj_scores_intensity()`: descriptive, model-free NICR, Poly-NICR, FIS, exact
  frequency/intensity/unmatched decomposition, and experimental intensity-weighted FS/PFS
  (`iw_fs`, `iw_pfs`) per donor, stimulation, visit and marker, with cell-level bootstrap
  (default 90% interval). `cj_subset()` preserves intensity summaries and stored events.

* Hierarchical Stan count model (`cj_fit(method = "stan", model = "m1dm")`): M1 log-linear
  model with Dirichlet-multinomial sample residual (`y_s ~ DM(phi * softmax(eta_s))`,
  `inv_phi = 1 / phi ~ half-normal(0, 0.05)`) as default (`model = "m1"` kept for ablation;
  ADR 0002). Supports `draw_level = "sample"` (default) and `"structured"`, caches the compiled
  executable by MD5 hash of `m1.stan`, and writes each fit's CmdStan CSVs to a private directory.

* Score layer (`cj_scores()`, `cj_score_draws()`, `cj_scores_patterns()`,
  `cj_scores_markers()`, `cj_visit_change()`): aligned per-draw net scores (`RMS`,
  `poly_absolute`, `poly_marginal`, `CPS`, experimental `CCS` with support gate `ccs_gate`,
  `breadth`, `marker_magnitude`); IPF failures flagged per draw, never dropped. Forest plot
  (`cj_plot_forest()`), response heatmap (`cj_plot_response_heatmap()`), contribution bars
  (`cj_plot_contributions()`), descriptive plots (`cj_plot_pattern_heatmap()`,
  `cj_plot_degree_bars()`, `cj_plot_pattern_scatter()`), and COMPASS heatmap (`cj_plot_compass()`).
