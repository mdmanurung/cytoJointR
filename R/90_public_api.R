# Minimalist public API facade (12 total exports + S3 plot/print/summary).
# Advanced tuning knobs stay accessible via `...` without cluttering signatures.

#' Build or subset a `cj_data` object
#'
#' Single entry point for constructing a validated `cj_data` object from raw
#' pattern counts, event-level cell fluorescence, a `flowWorkspace::GatingSet`,
#' a `polyICSFlow` table, or subsetting an existing `cj_data` to one
#' `population`.
#'
#' @param x Input data: a count data frame (with `count` column), an event-level
#'   cell data frame, a `GatingSet`, a `polyICSFlow` table (with `MarkerComb`
#'   column), or an existing `cj_data` (when subsetting via `population =`).
#' @param samples Sample metadata data frame (`sample_id`, `donor_id`, `visit`,
#'   `parent_population`, `condition`, optional `N`). Omitted when subsetting a
#'   `cj_data`.
#' @param markers Character vector of functional marker names (1 to 8), or `NULL`
#'   when supplied via `gate`.
#' @param control Value in `samples$condition` identifying unstimulated controls
#'   (default `"control"`).
#' @param ... Additional input-specific arguments: for cells, `gate`, `transform`,
#'   `thresholds`, `method`, `by`, `keep_events`; for a `GatingSet`, `node` (or
#'   `events = TRUE` to return an event table); for subsetting a `cj_data`,
#'   `population`.
#' @return A `cj_data` object (or an event data frame for `GatingSet` with
#'   `events = TRUE`).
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
    if (!is.null(dots$population)) return(cj_subset(x, dots$population))
    return(x)
  }
  if (inherits(x, "GatingSet")) {
    node <- dots$node
    if (is.null(node)) stop("GatingSet input requires `node` (parent population name)", call. = FALSE)
    if (isTRUE(dots$events)) {
      inv <- isTRUE(dots$inverse_transform)
      return(cj_read_gatingset(x, node = node, markers = markers, inverse_transform = inv))
    }
    return(cj_from_gatingset(x, node = node, markers = markers, samples = samples))
  }
  if (!is.data.frame(x)) stop("x must be a data frame, GatingSet, or cj_data", call. = FALSE)
  if ("MarkerComb" %in% names(x)) return(cj_from_polyicsflow(x, samples = samples, markers = markers))
  if ("count" %in% names(x)) return(cj_from_counts(x, samples = samples, markers = markers, control = control))
  cj_from_cells(x, markers = markers, samples = samples, control = control, ...)
}

#' Signed net scores, marker/pattern contributions, intensity scores, or draws
#'
#' Unified scoring interface for a fitted model (`cj_fit` / `cj_draws`) or a
#' fluorescence-carrying `cj_data` (`by = "intensity"`).
#'
#' @param x A `cj_draws` or `cj_fit` (from [cj_fit()]), or a `cj_data` from
#'   [cj_data()] on cells when `by = "intensity"`.
#' @param epsilon Optional practical-equivalence threshold(s). Defaults to
#'   `REPORT_EPSILON` when `NULL`.
#' @param by What to compute: `"global"` (default: `RMS`, `CPS`, `poly_absolute`,
#'   `poly_marginal`, `breadth`, `CCS`), `"marker"` (marginal per-marker
#'   magnitudes), `"pattern"` (exact-pattern contributions), `"intensity"`
#'   (fluorescence `NICR`, `Poly-NICR`, `FIS`), or `"draws"` (per-draw table).
#' @param level Credible or bootstrap interval probability (default `0.9`).
#' @param ... Advanced options (`score`, `max_failure`, `ccs_gate`, `n_boot`,
#'   `seed`, `reference`, `fis_min_n`).
#' @return A tidy data frame (`cj_scores` for `by = "global"`, plottable via
#'   `plot()`).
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
#' Unified report builder: `type = "compass"` pairs COMPASS calls with signed
#' magnitude intervals (`cj_compass_report`), and `type = "baseline"` pairs
#' baseline and follow-up COMPASS calls with baseline-adjusted `cj_call_mimosa2()`.
#'
#' @param x A `cj_data`, `cj_fit`, or cell data frame.
#' @param type `"compass"` (default) or `"baseline"`.
#' @param ... Arguments forwarded to the underlying report builder (e.g.
#'   `compass`, `mimosa2`, `magnitude_model`, `response_threshold`, `n_boot`,
#'   `seed`).
#' @return A report data frame (`cj_compass_report` for `type = "compass"`,
#'   plottable via `plot()`).
#' @export
cj_report <- function(x, type = c("compass", "baseline"), ...) {
  type <- match.arg(type)
  if (type == "baseline") return(cj_report_baseline(x, ...))
  cj_report_compass(x, ...)
}

#' Simulate synthetic ICS counts or cell-level fluorescence data
#'
#' @param n_donors Number of donors (default `12L`).
#' @param markers Character vector of functional marker names.
#' @param type `"counts"` (default) or `"cells"`.
#' @param seed Random seed (default `1L`).
#' @param ... Additional simulator arguments (`visits`, `stimulations`, `N`,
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
#' @param x A `cj_scores` table from [cj_scores()].
#' @param ... Passed to `cj_plot_forest()` (e.g. `score = c("RMS", "CPS")`).
#' @return A `ggplot` object.
#' @export
plot.cj_scores <- function(x, ...) cj_plot_forest(x, ...)

#' Plot a `cj_compass` object
#' @param x A `cj_compass` object from [cj_call_compass()].
#' @param ... Passed to `cj_plot_compass()`.
#' @return Invisible result of COMPASS `plot()`.
#' @export
plot.cj_compass <- function(x, ...) cj_plot_compass(x, ...)

#' Plot a `cj_compass_report` object
#' @param x A `cj_compass_report` object from [cj_report()].
#' @param ... Passed to `cj_plot_report()` (e.g. `score = "rms"`).
#' @return A `ggplot` object.
#' @export
plot.cj_compass_report <- function(x, ...) cj_plot_report(x, ...)
