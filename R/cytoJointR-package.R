#' cytoJointR: donor-paired joint inference for polyfunctional cytokine assays
#'
#' Minimalist 12-function API for donor-paired intracellular cytokine staining
#' (ICS) analysis:
#'
#' 1. **Ingest & build:** [cj_read_fcs()], [cj_data()], [cj_gate()], [cj_describe()]
#' 2. **Fit & score:** [cj_fit()], [cj_scores()], [cj_visit_change()]
#' 3. **Call responders:** [cj_call_poly()], [cj_call_mimosa2()], [cj_call_compass()]
#' 4. **Report & simulate:** [cj_report()], [cj_simulate()]
#' 5. **Visualize:** standard S3 `plot()` on `cj_gate`, `cj_data`, `cj_scores`,
#'    `cj_compass`, and `cj_compass_report`.
#'
#' @keywords internal
#' @importFrom ggplot2 .data
#' @importFrom stats dnorm pnorm qnorm rnorm runif setNames
"_PACKAGE"
