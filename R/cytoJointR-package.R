#' cytoJointR: donor-paired joint inference for polyfunctional cytokine assays
#'
#' Donor-paired Bayesian (`method = "stan"`) and Stan-free empirical-Bayes
#' (`method = "eb"`, default) inference on exact Boolean marker patterns in
#' intracellular cytokine staining (ICS) flow cytometry assays, paired with
#' fast subset-level polyfunctionality calling (`cj_call_poly()`), `COMPASS`
#' concordance (`cj_call_compass()`, `cj_report_compass()`), and native MIT
#' `MIMOSA2` / MIMOSA-like models (`cj_call_mimosa2()`, `cj_call_mimosa()`,
#' `cj_report_baseline()`).
#'
#' @section API families:
#' - **Ingest & build:** `cj_read_fcs()`, `cj_read_gatingset()`,
#'   `cj_from_counts()`, `cj_from_cells()`, `cj_from_gatingset()`,
#'   `cj_from_polyicsflow()`, `cj_subset()`.
#' - **Gate:** `cj_gate()`, `cj_cofactor()`.
#' - **Fit:** `cj_fit(method = "eb" | "stan" | "dirichlet")`,
#'   `cj_default_priors()`, `cj_prior_predict()`.
#' - **Call:** `cj_call_poly()`, `cj_call_mimosa()`, `cj_call_mimosa2()`,
#'   `cj_call_compass()`.
#' - **Score:** `cj_scores()`, `cj_scores_markers()`, `cj_scores_patterns()`,
#'   `cj_scores_intensity()`, `cj_score_draws()`, `cj_visit_change()`,
#'   `cj_describe()`.
#' - **Report & plot:** `cj_report_compass()`, `cj_report_baseline()`,
#'   `cj_quickstart()`, `cj_plot_*()`.
#'
#' @keywords internal
#' @importFrom ggplot2 .data
#' @importFrom stats dnorm pnorm qnorm rnorm runif setNames
"_PACKAGE"
