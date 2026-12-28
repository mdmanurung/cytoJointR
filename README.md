# cytoJointR

Donor-paired Bayesian inference on polyfunctional intracellular cytokine
staining (ICS) data. The package models exact marker patterns within donors,
relative to each donor's matched control sample, and reports signed net scores
with posterior probabilities. Terms are defined in [GLOSSARY.md](GLOSSARY.md).

## Install

```r
# install.packages("remotes")
remotes::install_github("mdmanurung/cytoJointR", build_vignettes = TRUE)
# or, once published: install.packages("cytoJointR", repos = c("https://mdmanurung.r-universe.dev", getOption("repos")))

# Stan models (cj_fit(method = "stan")) are optional and compile on first use
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::install_cmdstan()
```

`cmdstanr` is in `Suggests`: Stan-free workflows (`cj_fit(method = "eb")`,
`cj_call_poly()`, `cj_call_mimosa2()`, `cj_call_mimosa()`, `cj_gate()`,
`cj_describe()`, `cj_scores_intensity()`, `cj_report_compass()`, and
`cj_report_baseline()`) work without CmdStan. `COMPASS` (Bioconductor) and
`openCyto` are optional too.

## API overview

Exports are organized into six verb families:

- **Ingest & build:** `cj_read_fcs()`, `cj_read_gatingset()`, `cj_from_counts()`, `cj_from_cells()`, `cj_from_gatingset()`, `cj_from_polyicsflow()`, `cj_subset()`.
- **Gate:** `cj_gate()`, `cj_cofactor()`.
- **Fit:** `cj_fit(method = "eb" | "stan" | "dirichlet")`, `cj_default_priors()`, `cj_prior_predict()`.
- **Call:** `cj_call_poly()`, `cj_call_mimosa()`, `cj_call_mimosa2()`, `cj_call_compass()`.
- **Score:** `cj_scores()`, `cj_scores_markers()`, `cj_scores_patterns()`, `cj_scores_intensity()`, `cj_score_draws()`, `cj_visit_change()`, `cj_describe()`.
- **Report & plot:** `cj_report_compass()`, `cj_report_baseline()`, `cj_quickstart()`, `cj_plot_*()`.

## Example

```r
library(cytoJointR)
sim <- cj_simulate_counts(n_donors = 12, markers = c("IFNG", "TNF", "IL2"),
                          visits = c("v1", "v2"), N = 1500, donor_visit = TRUE, seed = 2)
summary(sim$data)
cj_plot_degree_bars(sim$data, "at_least")

# Fast Stan-free empirical-Bayes fit (default method = "eb") and polyfunctional calling
draws <- cj_fit(sim$data, seed = 1)
# Or hierarchical Stan HMC:
# fit <- cj_fit(sim$data, method = "stan", centered = TRUE, adapt_delta = 0.95, seed = 1)
eps <- c(RMS = 0.005, poly_absolute = 0.005, poly_marginal = 0.005, CPS = 0.02,
         CCS = 0.005, breadth = 0.05, marker_magnitude = 0.005)
sc <- cj_scores(draws, eps)
cj_plot_forest(sc, score = c("RMS", "CPS"))

pe <- cj_call_poly(sim$data)                      # fast pure-MIT EB poly_FS / poly_PFS + mirror call
mm <- cj_call_mimosa2(sim$data, positive = "all") # baseline-adjusted multi-subset mimosa2_FS / PFS
```

From a cell data frame (one row per event) to scores:

```r
sim <- cj_simulate_cells(n_donors = 4, cells_per_sample = 500, seed = 1)
cells <- sim$cells
samples <- unique(cells[c("sample_id", "donor_id", "condition")])
samples$visit <- factor("v1")
samples$parent_population <- "CD4"
gate <- cj_gate(cells, c("IFNG", "TNF", "IL2"), samples, transform = "asinh", cofactor = 150,
                control = "unstim")             # one pooled threshold per marker
cj_plot_gate(gate)                              # check every panel
x  <- cj_from_cells(cells, samples = samples, gate = gate)
fs <- cj_scores_intensity(x, n_boot = 200, seed = 1)  # NICR, Poly-NICR, FIS, iw_fs/iw_pfs
pe <- cj_call_poly(x)                                  # pure-MIT EB poly_FS/PFS + mirror call
cp <- cj_call_compass(x)                               # needs COMPASS
rp <- cj_report_compass(x)                             # COMPASS call + RMS with 90% interval, concordance
cj_plot_report(rp)
```

For raw fluorescence with batch shifts, `cofactor = "auto"` and `by = "<batch column>"`
set the asinh cofactor from the negative-peak width and give one cut per batch;
`print(gate)` and `cj_plot_gate(gate)` show three QC flags per marker.

`cj_quickstart()` runs these in one call. `vignette("from-cells")` has the details.

`vignette("cytoJointR")` walks through the full workflow.
`vignette("comparison")` maps COMPASS and polyICSFlow features to this package.

## Stability contract (v1.0.0)

| Surface | Status | Notes |
|---|---|---|
| Input, gating, descriptive (`cj_read_*`, `cj_from_*`, `cj_gate`, `cj_cofactor`, `cj_describe`) | **Stable** | `N = 0` controls treated as missing |
| Signed count scores (`cj_fit(method = "eb" \| "stan" \| "dirichlet")`, `cj_scores*`, `cj_visit_change`) | **Stable** | Stan-free `eb` (`c0eb`) default; `m1dm` SBC-checked |
| Fluorescence scores (`cj_scores_intensity`: `NICR`, `Poly-NICR`, `FIS`) | **Stable** | Plug-in + cell bootstrap (default 90% interval) |
| Polyfunctional & positivity callers (`cj_call_poly`, `cj_call_mimosa2`, `cj_call_compass`, `cj_report_*`) | **Stable** | `cj_call_mimosa2(positive = "any" \| "all" \| <marker>)`; `"borrow"` withheld (ADR 0005) |
| `CCS`, `iw_fs`/`iw_pfs`, `cj_call_compass(missing_control = "donor" \| "population")`, `cj_call_mimosa()` | **Experimental** | May change in 1.x; `CCS` uncalibrated under donor heterogeneity |

**Limitation:** the default Stan model, `m1dm`, covers `RMS` well, including when donors
vary in marker-specific ways (2026-11-02 benchmark) and passed 100-replicate SBC (`J = 2`,
seed `20261226`). Its `CPS` intervals are conservative when donors are homogeneous and slightly
narrow (0.81 to 0.84) under marker-specific donor heterogeneity. `CCS` is experimental: no model
covered it under donor heterogeneity (coverage 0.27 to 0.39 of nominal 0.90 in generator B), so
do not treat `CCS` intervals or signs as calibrated. See
`vignette("glossary", package = "cytoJointR")` for all score definitions.

## Real-data results and limitations

COMPASS outperforms the default `m1dm` for responder classification on RV144 and TB.
The numbers come from the outer repo, [cytoJointR-reproducibility](https://github.com/mdmanurung/cytoJointR-reproducibility). Details and sources are in `runs/2026-11-03_realdata/README.md`; the benchmark is in `benchmark/README.md`. *Caveat:* the RV144 real-data numbers below use all 262 donors (including the 131 frozen test donors).

| Data set | AUC, `m1dm` P(RMS > eps), sample level | AUC, COMPASS FS | Donors |
|---|---|---|---|
| RV144, vaccine against placebo | 0.755 | 0.977 | 226 vaccine, 36 placebo |
| TB_s, QFT+ against QFT- | 0.758 | 0.987 | 22 and 18 |
| TB_u, QFT+ against QFT- | 0.649 | 0.864 | 22 and 18 |

- **False positives.** The sample-level rule P(RMS > 1e-4) > 0.95 calls 8 of 36 RV144 placebos positive. COMPASS calls 0 of 36.
- **Structured level.** It ranks better on RV144 (AUC 0.932) and TB_s (0.917). It does not on TB_u (0.610). At the 0.95 rule it calls 2 of 22 QFT+ donors on TB_s and 0 on TB_u (TPR 0.091 and 0.000). At eps 1e-4 it still calls 5 of 36 RV144 placebos, and it shows no infection signal (odds ratio per SD 0.997).
- **Mean misfit.** The fitted structured mean exceeds the observed rates. For cells with 3 or more positive markers the ratio is 4.5 to 24 in RV144. The cause is not established.
- **No usable false-positive rate elsewhere.** HVTN078 has 5 placebos, so its AUC is uninformative. The SARS-CoV-2 donors had prior COVID-19, so Spike responses at baseline are expected.
- **SimpleCOMPASS** (21 donors): the intervals overlap and no method is clearly better.
- **Experimental responder-mixture model.** Branch `feat/donor-effects` (not merged) reaches RV144-dev AUC 0.98, against 0.974 for COMPASS. The paired difference is not distinguishable from 0 (best case +0.007, 95% CI -0.007 to 0.025). It stays at TB_u AUC 0.61 to 0.64, against 0.864 for COMPASS, and fails some simulation coverage guards. It does not beat COMPASS on the frozen criteria.
