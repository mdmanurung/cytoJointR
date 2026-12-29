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

# From counts to signed scores, visit change, and fast polyfunctionality calling:
sim <- cj_simulate(n_donors = 12, markers = c("IFNG", "TNF", "IL2"),
                   visits = c("v1", "v2"), N = 1500, seed = 2)
plot(sim$data)                                        # degree bars
pe  <- cj_call_poly(sim$data)                         # fast MIT EB poly_FS/PFS + mirror call
mm  <- cj_call_mimosa2(sim$data)                      # baseline-adjusted multi-subset MIMOSA2
fit <- cj_fit(sim$data, seed = 1)                     # Stan-free EB default (or method = "stan")
sc  <- cj_scores(fit)                                 # signed RMS, CPS, breadth (90% CI)
plot(sc, score = c("RMS", "CPS"))                     # forest plot
vc  <- cj_visit_change(fit, from = "v1", to = "v2")   # longitudinal visit change
```

From a cell data frame (one row per event) to fluorescence & joint reports:

```r
sim <- cj_simulate(n_donors = 4, type = "cells", cells_per_sample = 500, seed = 1)
cells <- sim$cells
samples <- unique(cells[c("sample_id", "donor_id", "condition")])
samples$visit <- factor("v1"); samples$parent_population <- "CD4"

gate <- cj_gate(cells, c("IFNG", "TNF", "IL2"), samples, transform = "asinh",
                cofactor = 150, control = "unstim")
plot(gate)                                            # inspect gate panels
x  <- cj_data(cells, samples, gate = gate)            # counts + intensity sums
fs <- cj_scores(x, by = "intensity", n_boot = 200)    # NICR, Poly-NICR, FIS
rp <- cj_report(x, type = "compass")                  # COMPASS + RMS concordance
plot(rp)
```

For raw fluorescence with batch shifts, `cofactor = "auto"` and `by = "<batch column>"`
set the asinh cofactor from the negative-peak width and give one cut per batch;
`print(gate)` and `plot(gate)` show three QC flags per marker.

`vignette("from-cells")`, `vignette("cytoJointR")`, `vignette("comparison")`, and
`vignette("glossary")` cover the full workflow.

## Public API (12 exports + S3 `plot()`)

| Surface | Exports | Status |
|---|---|---|
| **Ingest & gate** | `cj_read_fcs()`, `cj_data()`, `cj_gate()`, `cj_describe()` | **Stable** |
| **Fit & score** | `cj_fit()`, `cj_scores()`, `cj_visit_change()` | **Stable** (`CCS` experimental) |
| **Call responders** | `cj_call_poly()`, `cj_call_mimosa2()`, `cj_call_compass()` | **Stable** (`donor`/`population` experimental) |
| **Report, sim & plot** | `cj_report()`, `cj_simulate()`, S3 `plot()` | **Stable** |

**Limitation:** the default Stan model, `m1dm`, covers `RMS` well, including when donors
vary in marker-specific ways (2026-11-02 benchmark) and passed 100-replicate SBC (`J = 2`,
seed `20261226`). Its `CPS` intervals are conservative when donors are homogeneous and slightly
narrow (0.81 to 0.84) under marker-specific donor heterogeneity. `CCS` is experimental: no model
covered it under donor heterogeneity (coverage 0.27 to 0.39 of nominal 0.90 in generator B), so
do not treat `CCS` intervals or signs as calibrated. See
`vignette("glossary", package = "cytoJointR")` for all score definitions.

## Comparison with existing packages

Summary across capabilities and benchmarks in [cytoJointR-reproducibility](https://github.com/mdmanurung/cytoJointR-reproducibility) (`runs/2026-12-27_head-to-head/README.md`, `runs/2026-11-04_mimosa2-parity/README.md`, `scripts/118_prototype-beat-compass-mimosa2.R`). *Caveat:* RV144 numbers use all 262 donors (226 vaccine, 36 placebo; includes frozen test split).

| Feature / Metric | **`cytoJointR`** (MIT) | **`COMPASS`** (Bioc) | **`MIMOSA`** (Bioc) | **`MIMOSA2`** (GitHub, GPL-3) | **`polyICSFlow`** (Bioc) | **`SPICE` / Funky Cells** |
|---|---|---|---|---|---|---|
| **Statistical core** | Subset Beta-Binomial EM (`cj_call_poly`), EB/Stan hierarchical (`cj_fit`), MIT `MIMOSA2` | Bayesian hierarchical MCMC on $2^J$ subsets | Beta-Binomial mixture (1 subset) | 11-component Beta-Binomial EM (1 subset) | Descriptive Boolean enumeration | Permutation tests / Polyfunctionality Index |
| **Exact $2^J$ Boolean subsets** | **Yes** (single- & multi-visit) | Yes (single-visit) | No (collapsed) | No (collapsed) | Yes (descriptive) | Yes (descriptive) |
| **Multi-visit / baseline adjustment** | **Yes** (`cj_visit_change()`, `cj_call_mimosa2(positive="all")`, `cj_report_baseline()`) | No (1 stim × 1 visit; calls pre-existing as positive) | No (1 visit) | Yes (2 visits, collapsed subset only) | No | Group-level only |
| **Signed, unclipped net magnitudes + CIs** | **Yes** (`RMS`, `CPS`, `breadth`, `marker_magnitude`; never clipped) | No (unsigned FS/PFS) | No (binary call) | No (binary call) | No (**clipped at 0** → biases means upward) | No (clipped via Pestle) |
| **Continuous fluorescence (FI)** | **Yes** (`NICR`, `Poly-NICR`, `FIS`, freq-vs-intensity split) | No (binary gates) | No | No | No | No |
| **Missing-control handling** | **Yes** (`"marginal"` 24/24 held-out cells; `control_source` provenance; `N=0` → `NA`) | Drops or uncalibrated fallback | Drops | Crashes on missing control | Drops / `NA` | Manual |
| **RV144 AUC / Placebo FPR** *(226v/36p)* | **`0.977`** / **`22.2%`** (`cj_call_poly`); `c0eb CPS`: `0.841` / `19.4%` | `0.975` / **`86.1%`** (`max_gamma>0.5`) or `0%` (`TPR 13.3%`, `Resp1`) | — | *(single-visit N/A)* | `0.834` / **`100%`** (`36/36`) | — |
| **TB_s / TB_u / SimpleCOMPASS AUC** | `0.962` (`mirror`) / `0.836` / **`0.845`** (`c0eb`) | **`0.987`** / **`0.847`** / `0.673` | — | *(single-visit N/A)* | `0.717` / `0.631` / **`0.873`** | — |
| **Multi-visit polyfunctional boost** *(sim)* | **AUC `1.000`, TPR `1.000`, `0%` pre-existing FPR** | AUC `0.650`, **`100%` pre-existing FPR** | — | AUC `0.862`, **TPR `0.100`** (collapsed) | — | — |
| **Runtime (RV144 / MIMOSA2 sim)** | **7.3 s** (`cj_call_poly`, **247× faster** than COMPASS); **2.8–4.1 s** (`cj_call_mimosa2`) | 1,811 s (**30 min**) | Fast (<1 s) | 17–122 s (**6–30× slower**) | 0.06 s | Manual GUI |
| **Install / Ecosystem** | Pure R + optional `cmdstanr`/`COMPASS` (MIT) | Bioconductor C++ (Artistic-2.0) | Bioconductor (Artistic-2.0/MIT) | GitHub-only, unpublished (**GPL-3**) | Bioconductor (`flowCore`/`openCyto`) | Standalone Java / Excel |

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
