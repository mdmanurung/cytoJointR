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

#' Build or subset a `cj_data` object
#'
#' Single entry point for constructing a validated `cj_data` object from raw
#' pattern counts, event-level cell fluorescence, a `polyICSFlow` table (with
#' `MarkerComb` column), or subsetting an existing `cj_data` to one
#' `population`.
#'
#' @param x Input data: a count data frame (with `count` column), an event-level
#'   cell data frame, a `polyICSFlow` table (with `MarkerComb` column), or an
#'   existing `cj_data` (when subsetting via `population =`).
#' @param samples Sample metadata data frame (`sample_id`, `donor_id`, `visit`,
#'   `parent_population`, `condition`, optional `N`). Omitted when subsetting a
#'   `cj_data`.
#' @param markers Character vector of functional marker names (1 to 8), or `NULL`
#'   when supplied via `gate`.
#' @param control Value in `samples$condition` identifying unstimulated controls
#'   (default `"control"`).
#' @param ... Additional input-specific arguments: for cells, `gate`, `transform`,
#'   `thresholds`, `method`, `by`, `keep_events`; for subsetting a `cj_data`,
#'   `population`.
#' @return A `cj_data` object.
#' @export
#' @examples
#' sim <- cj_simulate(n_donors = 6, type = "cells", missing_control = 0, seed = 1)
#' samples <- unique(sim$cells[c("sample_id", "donor_id", "condition")])
#' samples$visit <- factor("v1")
#' samples$parent_population <- "CD4"
#' x <- cj_data(sim$cells, samples, c("IFNG", "TNF", "IL2"),
#'              control = "unstim", transform = "none", method = "quantile")
#' x
cj_data <- function(x, samples = NULL, markers = NULL, control = "control", ...) {
  dots <- list(...)
  if (inherits(x, "cj_data")) {
    pop <- dots$population
    if (is.null(pop)) stop("pass `population = ...` to subset a cj_data object", call. = FALSE)
    return(cj_subset(x, pop))
  }
  if (!is.data.frame(x)) stop("x must be a data frame or cj_data", call. = FALSE)
  if ("MarkerComb" %in% names(x)) return(cj_from_polyicsflow(x, samples = samples, markers = markers))
  if ("count" %in% names(x)) return(cj_from_counts(x, samples = samples, markers = markers, control = control))
  cj_from_cells(x, markers = markers, samples = samples, control = control, ...)
}

#' Signed net scores, marker/pattern contributions, intensity scores, or draws
#'
#' Unified scoring interface for a fitted model (`cj_fit` / `cj_draws`) or a
#' fluorescence-carrying `cj_data` (`by = "intensity"`).
#'
#' @details
#' For aligned stimulated (\eqn{p_S}) and control (\eqn{p_U}) posterior pattern
#' probabilities with positive mass \eqn{q_c = \sum_{d_k \ge 1} p_{ck}} and
#' IPF counterfactual \eqn{p_{\mathrm{cf}}} (matching \eqn{p_S} marginals under
#' \eqn{p_U} dependence):
#' * `RMS` = \eqn{q_S - q_U} (net response magnitude, fraction).
#' * `poly_absolute` = \eqn{\sum_{d_k \ge 2}(p_{Sk} - p_{Uk})} (fraction).
#' * `poly_marginal` = \eqn{\sum_{d_k \ge 2}(p_{\mathrm{cf},k} - p_{Uk})} (fraction).
#' * `CPS` = \eqn{\sum_{d_k \ge 2}(p_{Sk}/q_S - p_{Uk}/q_U)} (conditional fraction).
#' * `CCS` = \eqn{\sum_{d_k \ge 2}(p_{Sk} - p_{\mathrm{cf},k})} (**experimental**, fraction).
#' * `breadth` = \eqn{\sum_{d_k \ge 1} d_k(p_{Sk}/q_S - p_{Uk}/q_U)} (functions per positive cell).
#' * `marker_magnitude` = \eqn{\sum_{b_{kj}=1}(p_{Sk} - p_{Uk})} (overlapping marginal fraction).
#'
#' With `by = "intensity"`, computes descriptive fluorescence scores (`nicr`,
#' `poly_nicr`, `nicr_freq`, `nicr_int`, `nicr_unmatched`, `fis`, and
#' experimental `iw_fs`/`iw_pfs`) with optional cell-level bootstrap (`n_boot`).
#'
#' @param x A `cj_draws` or `cj_fit` (from [cj_fit()]), or a `cj_data` from
#'   [cj_data()] on cells when `by = "intensity"`.
#' @param epsilon Optional practical-equivalence threshold(s). Defaults to
#'   `RMS = 1e-4, CPS = 0.01, breadth = 0.01, marker_magnitude = 1e-4` when `NULL`.
#' @param by What to compute: `"global"` (default: `RMS`, `CPS`, `poly_absolute`,
#'   `poly_marginal`, `breadth`, `CCS`), `"marker"` (marginal per-marker
#'   magnitudes), `"pattern"` (exact-pattern contributions), `"intensity"`
#'   (fluorescence `NICR`, `Poly-NICR`, `FIS`), or `"draws"` (per-draw table).
#' @param level Credible or bootstrap interval probability (default `0.9`).
#' @param ... Advanced options (`score`, `max_failure`, `ccs_gate`, `n_boot`,
#'   `seed`, `reference`, `fis_min_n`).
#' @return A tidy data frame (`cj_scores` for `by = "global"` and `"pattern"`,
#'   plottable via `plot()`).
#' @export
#' @examples
#' sim <- cj_simulate(n_donors = 6, seed = 1)
#' fit <- cj_fit(sim$data, method = "dirichlet", n_draws = 100, seed = 1)
#' sc <- cj_scores(fit)
#' head(sc)
cj_scores <- function(x, epsilon = NULL, by = c("global", "marker", "pattern", "intensity", "draws"),
                      level = 0.9, ...) {
  by <- match.arg(by)
  dots <- list(...)
  if (by == "intensity") {
    return(do.call(cj_scores_intensity, c(list(x = x, level = level), dots)))
  }
  if (by == "draws") {
    return(do.call(cj_score_draws, c(list(x = x), dots)))
  }
  if (by == "marker") {
    eps <- if (is.null(epsilon)) REPORT_EPSILON[["marker_magnitude"]] else epsilon
    return(do.call(cj_scores_markers, c(list(x = x, epsilon = eps, level = level), dots)))
  }
  if (by == "pattern") {
    sc <- if (is.null(dots$score)) c("RMS", "CPS", "CCS") else dots$score
    eps <- if (is.null(epsilon)) REPORT_EPSILON[sc] else epsilon
    dots$score <- NULL
    return(do.call(cj_scores_patterns, c(list(x = x, score = sc, epsilon = eps, level = level), dots)))
  }
  eps <- if (is.null(epsilon)) REPORT_EPSILON else epsilon
  do.call(cj_scores_global, c(list(x = x, epsilon = eps, level = level), dots))
}

#' Joint concordance or baseline-adjusted ICS report
#'
#' Unified report builder:
#' * `type = "compass"` (default): pairs [cj_call_compass()] calls with signed
#'   magnitude intervals (`RMS`, `CPS`, per-marker magnitudes, and `NICR` from
#'   cells) and flags concordant vs. discordant contrasts.
#' * `type = "baseline"`: joins baseline and follow-up calls (fast pure-MIT
#'   [cj_call_poly()] by default, or [cj_call_compass()] when `caller = "compass"`
#'   or `compass` / `compass_args` is supplied) beside baseline-adjusted
#'   [cj_call_mimosa2()] scores (`mimosa2_FS`, `mimosa2_PFS`, component state
#'   posteriors) and classifies each donor (`both`, `pre_existing`,
#'   `poly_only`/`compass_only`, `mimosa2_only`, `neither`, `not_assessed`).
#'
#' @param x A `cj_data`, `cj_fit`, or cell data frame.
#' @param type `"compass"` (default) or `"baseline"`.
#' @param ... Arguments forwarded to the underlying report builder: for
#'   `type = "compass"`, `magnitude_model` (`"c0eb"`, `"c0"`, `"m1dm"`),
#'   `compass`, `compass_args`, `response_threshold`, `magnitude_floor`,
#'   `n_boot`, `seed`; for `type = "baseline"`, `caller` (`"poly"` or
#'   `"compass"`), `poly`, `compass`, `mimosa2`, `poly_args`, `compass_args`,
#'   `mimosa2_args`, `response_threshold`.
#' @return A report data frame (`cj_compass_report` for `type = "compass"`,
#'   plottable via `plot()`).
#' @export
#' @examples
#' sim <- cj_simulate(n_donors = 12, markers = c("IFNG", "TNF"),
#'                    visits = c("pre", "post"), stimulations = "CMV", seed = 1)
#' br <- cj_report(sim$data, type = "baseline")
#' head(br[c("donor_id", "poly_PFS_baseline", "poly_PFS_followup", "mimosa2_PFS", "agreement")])
cj_report <- function(x, type = c("compass", "baseline"), ...) {
  type <- match.arg(type)
  if (type == "baseline") return(cj_report_baseline(x, ...))
  cj_report_compass(x, ...)
}

#' Simulate synthetic ICS counts or cell-level fluorescence
#'
#' Unified simulator for count-level hierarchical data (`type = "counts"`,
#' default) or cell-level fluorescence events (`type = "cells"`).
#'
#' @param n_donors Number of donors (default `12L`).
#' @param markers Character vector of functional marker names.
#' @param type `"counts"` (default) or `"cells"`.
#' @param seed Integer random seed (default `1L`).
#' @param ... Mode-specific arguments (e.g. `stimulations`, `visits`, `N`,
#'   `cells_per_sample`, `regime`, `missing_control`, `truth`, `donor_visit`).
#' @return A list with simulated `data` (or `cells`) and ground-truth parameters.
#' @export
#' @examples
#' sim <- cj_simulate(n_donors = 6, seed = 1)
#' sim$data
cj_simulate <- function(n_donors = 12L, markers = c("IFNG", "TNF", "IL2"),
                        type = c("counts", "cells"), seed = 1L, ...) {
  type <- match.arg(type)
  if (type == "cells") {
    return(cj_simulate_cells(n_donors = n_donors, markers = markers, seed = seed, ...))
  }
  cj_simulate_counts(n_donors = n_donors, markers = markers, seed = seed, ...)
}

#' Plot a `cj_gate` object
#' @param x A `cj_gate` object from [cj_gate()].
#' @param ... Unused.
#' @return A `ggplot` object.
#' @export
plot.cj_gate <- function(x, ...) cj_plot_gate(x)

#' Plot a `cj_data` object
#' @param x A `cj_data` object from [cj_data()].
#' @param type `"at_least"` (default, degree bars), `"exactly"` (exact-degree
#'   bars), or `"heatmap"` (pattern heatmap).
#' @param ... Passed to the underlying plot helper.
#' @return A `ggplot` object.
#' @export
plot.cj_data <- function(x, type = c("at_least", "exactly", "heatmap"), ...) {
  type <- match.arg(type)
  if (type == "heatmap") return(cj_plot_pattern_heatmap(x, ...))
  cj_plot_degree_bars(x, type = type, ...)
}

#' Plot a `cj_scores` object
#'
#' Draws a signed forest plot for global/marker scores (`cj_scores(fit)`), or a
#' donor-by-pattern response heatmap when `x` holds pattern contributions
#' (`cj_scores(fit, by = "pattern")`).
#'
#' @param x A `cj_scores` table from [cj_scores()].
#' @param ... Passed to the underlying plot helper (e.g. `score = c("RMS", "CPS")`
#'   for global scores, or `value = c("p_positive", "estimate")` and `score = "RMS"`
#'   for pattern scores).
#' @return A `ggplot` object.
#' @export
plot.cj_scores <- function(x, ...) {
  if ("pattern" %in% names(x)) return(cj_plot_response_heatmap(x, ...))
  cj_plot_forest(x, ...)
}

#' Plot a `cj_compass` object
#' @param x A `cj_compass` object from [cj_call_compass()].
#' @param ... Passed to COMPASS's `plot()` method (e.g. `group = ...`).
#' @return Invisible result of COMPASS `plot()`.
#' @export
plot.cj_compass <- function(x, ...) cj_plot_compass(x, ...)

#' Plot a `cj_compass_report` object
#' @param x A `cj_compass_report` object from [cj_report()].
#' @param ... Passed to the report forest plot (e.g. `score = "rms"`, `order`, `max_rows`).
#' @return A `ggplot` object.
#' @export
plot.cj_compass_report <- function(x, ...) cj_plot_report(x, ...)
