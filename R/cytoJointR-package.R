#' cytoJointR: donor-paired joint inference for polyfunctional cytokine assays
#'
#' Donor-paired Bayesian (`m1dm` via `cmdstanr`) and Stan-free empirical-Bayes
#' (`c0eb`) inference on exact Boolean marker patterns in intracellular cytokine
#' staining (ICS) flow cytometry assays, paired with `COMPASS` concordance and
#' native MIT `MIMOSA2` / MIMOSA-like positivity models.
#'
#' See `vignette("glossary", package = "cytoJointR")` for term and score
#' definitions, `vignette("cytoJointR", package = "cytoJointR")` for the count
#' workflow, and `vignette("from-cells", package = "cytoJointR")` for gating and
#' fluorescence scores.
#'
#' @section Stability contract (v1.0.0):
#' - **Stable**: `cj_from_counts()`, `cj_from_cells()`, `cj_read_fcs()`,
#'   `cj_from_gatingset()`, `cj_describe()`, `cj_fit()`, `cj_scores()` (`RMS`,
#'   `CPS`, `poly_absolute`, `poly_marginal`, `breadth`, `marker_magnitude`),
#'   `cj_visit_change()`, `cj_fluorescence_scores()` (`NICR`, `Poly-NICR`,
#'   `FIS`), `cj_compass()` (`missing_control = "drop"`, `diagnostics`),
#'   `cj_mimosa2()` (`"drop"`, `"marginal"`), `cj_compass_report()`,
#'   `cj_baseline_report()`.
#' - **Experimental** (may change in 1.x): `CCS` in `cj_scores()`, `iw_fs` /
#'   `iw_pfs` in `cj_fluorescence_scores()`, `cj_compass(missing_control =
#'   "donor" | "population")`, `cj_mimosa()` (MIMOSA-like, not parity-validated
#'   against Bioconductor `MIMOSA`).
#'
#' @keywords internal
#' @importFrom ggplot2 .data
#' @importFrom stats dnorm pnorm qnorm rnorm runif setNames
"_PACKAGE"
