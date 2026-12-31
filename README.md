# cytoJointR

Donor-paired Bayesian and empirical-Bayes inference on polyfunctional
intracellular cytokine staining (ICS) flow cytometry data. The package models
exact Boolean marker patterns within donors relative to each donor's matched
control sample, reporting signed unclipped net scores with credible intervals,
fast subset-level polyfunctionality calls, baseline-adjusted longitudinal
responses, and fluorescence-intensity decompositions. Terms are defined in
[GLOSSARY.md](GLOSSARY.md) and `vignette("glossary", package = "cytoJointR")`.

## Install

```r
# install.packages("remotes")
remotes::install_github("mdmanurung/cytoJointR", build_vignettes = TRUE)
# or: install.packages("cytoJointR", repos = c("https://mdmanurung.r-universe.dev", getOption("repos")))

# Stan models (cj_fit(method = "stan")) are optional and compile on first use
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::install_cmdstan()
```

`cmdstanr` is in `Suggests`: Stan-free workflows (`cj_fit(method = "eb")`,
`cj_call_poly()`, `cj_call_mimosa2()`, `cj_gate()`, `cj_describe()`,
`cj_scores(by = "intensity")`, and `cj_report(type = "baseline")`) work without
CmdStan or Bioconductor `COMPASS`. `COMPASS`, `flowCore`, and `openCyto` are
optional.

## Example

```r
library(cytoJointR)

# From counts to signed scores, visit change, and fast polyfunctionality calling:
sim <- cj_simulate(n_donors = 12, markers = c("IFNG", "TNF", "IL2"),
                   visits = c("v1", "v2"), N = 1500, seed = 2)
plot(sim$data)                                        # degree bars
pe  <- cj_call_poly(sim$data)                         # fast MIT EB poly_FS/PFS + mirror call
mm  <- cj_call_mimosa2(sim$data)                      # baseline-adjusted multi-subset MIMOSA2
br  <- cj_report(sim$data, type = "baseline")         # pre-existing vs boosted classification
fit <- cj_fit(sim$data, seed = 1)                     # Stan-free EB default (or method = "stan")
sc  <- cj_scores(fit)                                 # signed RMS, CPS, breadth (90% CI)
plot(sc, score = c("RMS", "CPS"))                     # forest plot
vc  <- cj_visit_change(fit, from = "v1", to = "v2")   # longitudinal visit change
```

From cell-level events (one row per cell) to gating, fluorescence scores, and joint reports:

```r
sim <- cj_simulate(n_donors = 4, type = "cells", cells_per_sample = 500, seed = 1)
cells <- sim$cells
samples <- unique(cells[c("sample_id", "donor_id", "condition")])
samples$visit <- factor("v1"); samples$parent_population <- "CD4"

gate <- cj_gate(cells, c("IFNG", "TNF", "IL2"), samples, transform = "asinh",
                cofactor = 150, control = "unstim")
plot(gate)                                            # inspect gate panels and QC flags
x  <- cj_data(cells, samples, gate = gate)            # counts + intensity sums
fs <- cj_scores(x, by = "intensity", n_boot = 200)    # NICR, Poly-NICR, FIS
rp <- cj_report(x, type = "compass")                  # COMPASS + RMS concordance
plot(rp)
```

For raw fluorescence with batch shifts, `cofactor = "auto"` and `by = "<batch column>"`
estimate per-marker asinh cofactors from the negative-peak width and fit one cut per batch;
`print(gate)` and `plot(gate)` display per-marker QC flags.

`vignette("from-cells")`, `vignette("cytoJointR")`, `vignette("comparison")`, and
`vignette("glossary")` cover the full workflow.

## Public API (12 exports + S3 `plot()`)

| Surface | Exports | Status |
|---|---|---|
| **Ingest & gate** | `cj_read_fcs()`, `cj_data()`, `cj_gate()`, `cj_describe()` | **Stable** |
| **Fit & score** | `cj_fit()`, `cj_scores()`, `cj_visit_change()` | **Stable** (`CCS` experimental) |
| **Call responders** | `cj_call_poly()`, `cj_call_mimosa2()`, `cj_call_compass()` | **Stable** (`donor`/`population` experimental) |
| **Report, sim & plot** | `cj_report()`, `cj_simulate()`, S3 `plot()` | **Stable** |

## Pre-existing immunity & choosing the right score

`cj_call_mimosa2()` (`mimosa2_FS` / `mimosa2_PFS`) measures **incremental gain above baseline**,
not total current immunity — a donor with strong, stable pre-existing immunity scores near `0`.

- **Total current immunity (e.g. correlates of protection / hybrid immunity):** use follow-up
  `cj_call_poly(x)` or `cj_scores(cj_fit(x))` without baseline subtraction.
- **Intervention-induced boost vs. pre-existing immunity:** use `cj_report(x, type = "baseline")`
  (works without `COMPASS` via `cj_call_poly()`, or with `caller = "compass"`) alongside the
  component state posteriors in `cj_call_mimosa2()$scores` (`mimosa2_p_boosted`,
  `mimosa2_p_denovo`, `mimosa2_p_control_drop`, `mimosa2_p_preexisting`, `mimosa2_p_waned`).
- **Two-sided boost or waning magnitude with CIs:** use `cj_visit_change(cj_fit(x), from, to)`.

## Comparison with existing packages

| Feature / Metric | **`cytoJointR`** (MIT) | **`COMPASS`** (Bioc) | **`MIMOSA`** (Bioc) | **`MIMOSA2`** (GitHub, GPL-3) | **`polyICSFlow`** (Bioc) | **`SPICE` / Funky Cells** |
|---|---|---|---|---|---|---|
| **Statistical core** | Subset Beta-Binomial EM (`cj_call_poly`), EB/Stan hierarchical (`cj_fit`), MIT `MIMOSA2` | Bayesian hierarchical MCMC on $2^J$ subsets | Beta-Binomial mixture (1 subset) | 11-component Beta-Binomial EM (1 subset) | Descriptive Boolean enumeration | Permutation tests / Polyfunctionality Index |
| **Exact $2^J$ Boolean subsets** | **Yes** (single- & multi-visit) | Yes (single-visit) | No (collapsed) | No (collapsed) | Yes (descriptive) | Yes (descriptive) |
| **Multi-visit / baseline adjustment** | **Yes** (`cj_visit_change()`, `cj_call_mimosa2()`, `cj_report(type = "baseline")`) | No (1 stim × 1 visit; calls pre-existing as positive) | No (1 visit) | Yes (2 visits, collapsed subset only) | No | Group-level only |
| **Signed, unclipped net magnitudes + CIs** | **Yes** (`RMS`, `CPS`, `breadth`, `marker_magnitude`; never clipped) | No (unsigned FS/PFS) | No (binary call) | No (binary call) | No (**clipped at 0** → biases means upward) | No (clipped via Pestle) |
| **Continuous fluorescence (FI)** | **Yes** (`NICR`, `Poly-NICR`, `FIS`, freq-vs-intensity split) | No (binary gates) | No | No | No | No |
| **Missing-control handling** | **Yes** (`"marginal"` in `cj_call_mimosa2()`; `control_source` provenance; `N=0` → `NA`) | Drops or uncalibrated fallback | Drops | Crashes on missing control | Drops / `NA` | Manual |
| **RV144 AUC / Placebo FPR** *(226v/36p)* | **`0.977`** / **`22.2%`** (`cj_call_poly`); `c0eb CPS`: `0.841` / `19.4%` | `0.975` / **`86.1%`** (`max_gamma>0.5`) or `0%` (`TPR 13.3%`, `Resp1`) | — | *(single-visit N/A)* | `0.834` / **`100%`** (`36/36`) | — |
| **TB_s / TB_u / SimpleCOMPASS AUC** | `0.962` (`mirror`) / `0.836` / **`0.845`** (`c0eb`) | **`0.987`** / **`0.847`** / `0.673` | — | *(single-visit N/A)* | `0.717` / `0.631` / **`0.873`** | — |
| **Multi-visit polyfunctional boost** *(sim)* | **AUC `1.000`, TPR `1.000`, `0%` pre-existing FPR** | AUC `0.650`, **`100%` pre-existing FPR** | — | AUC `0.862`, **TPR `0.100`** (collapsed) | — | — |
| **Runtime (RV144 / MIMOSA2 sim)** | **7.3 s** (`cj_call_poly`, **247× faster** than COMPASS); **2.8–4.1 s** (`cj_call_mimosa2`) | 1,811 s (**30 min**) | Fast (<1 s) | 17–122 s (**6–30× slower**) | 0.06 s | Manual GUI |
| **Install / Ecosystem** | Pure R + optional `cmdstanr`/`COMPASS` (MIT) | Bioconductor C++ (Artistic-2.0) | Bioconductor (Artistic-2.0/MIT) | GitHub-only, unpublished (**GPL-3**) | Bioconductor (`flowCore`/`openCyto`) | Standalone Java / Excel |

## Known limitations

- **Responder classification vs. magnitude estimation:** On single-visit responder classification
  for RV144 (`226` vaccine, `36` placebo) and TB (`22` QFT+, `18` QFT-), `cj_call_poly()`
  matches `COMPASS` on RV144 (`0.977` vs `0.975`) while `COMPASS` still leads on `TB_s`
  (`0.987` vs `0.962`) and outperforms the hierarchical Stan count model `m1dm`
  (`m1dm` sample-level `P(RMS > eps)` AUC: RV144 `0.755`, `TB_s` `0.758`, `TB_u` `0.649`).
  Use `cj_call_poly()` or `cj_call_compass()` for binary responder calling, and `cj_fit()` +
  `cj_scores()` for signed effect-size estimation with credible intervals.
- **Interval calibration (`m1dm`):** `RMS` intervals are well-calibrated across tested regimes;
  `CPS` intervals are conservative under homogeneous donors and slightly narrow (`0.81–0.84`
  for nominal `0.90`) under marker-specific donor heterogeneity; `CCS` is marked **experimental**
  (`experimental = TRUE`, coverage `0.27–0.39` under donor heterogeneity) and should not be
  treated as calibrated.
- **Missing controls:** `cj_call_compass(missing_control = "donor" | "population")` is
  experimental (use for donor ranking rather than calibrated binary calling).
