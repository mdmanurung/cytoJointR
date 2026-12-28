# One-call pipeline helper: from a cj_data or cell data frame to scores.

# A cj_data from either a cj_data, cj_fit, or a cell data frame.
as_cj_data <- function(x, markers = NULL, samples = NULL, gate = NULL, transform = NULL,
                       control = "control", ...) {
  if (inherits(x, "cj_fit")) return(x$data)
  if (inherits(x, "cj_data")) return(x)
  if (!is.data.frame(x)) stop("x must be a cj_data, cj_fit, or a cell data frame", call. = FALSE)
  if (is.null(samples)) stop("a cell data frame needs samples", call. = FALSE)
  cj_from_cells(x, markers, samples, gate = gate, transform = transform, control = control, ...)
}

#' Cells to every score in one call
#'
#' A thin pipeline: [cj_gate()] (or the gate you give), [cj_from_cells()],
#' [cj_describe()], [cj_scores_intensity()], [cj_call_poly()], and optionally
#' [cj_call_compass()] and [cj_fit()] + [cj_scores()].
#'
#' @inheritParams cj_from_cells
#' @param markers Marker names mapped to columns, as in [cj_gate()].
#' @param n_boot Bootstrap replicates for [cj_scores_intensity()].
#' @param run Which optional callers to run: `"poly"` (default, fast MIT
#'   subset-level EB) and/or `"compass"` (needs COMPASS). A missing optional
#'   package gives a message, not an error.
#' @param fit Also fit the count model with [cj_fit()] and summarise it with
#'   [cj_scores()].
#' @param epsilon Score thresholds for [cj_scores()], required when `fit = TRUE`.
#' @param fit_args List of further arguments to [cj_fit()].
#' @param compass_args List of arguments to [cj_call_compass()].
#' @return A list: `gate`, `data`, `description`, `intensity`, and, when run,
#'   `poly`, `compass`, `fit`, `scores`.
#' @export
#' @examples
#' sim <- cj_simulate_cells(n_donors = 6, cells_per_sample = 300, seed = 1)
#' samples <- unique(sim$cells[c("sample_id", "donor_id", "condition")])
#' samples$visit <- factor("v1")
#' samples$parent_population <- "CD4"
#' qs <- cj_quickstart(sim$cells, c("IFNG", "TNF", "IL2"), samples, transform = "none",
#'                     control = "unstim", run = "poly", method = "quantile")
#' head(qs$intensity[c("donor_id", "marker", "nicr")])
cj_quickstart <- function(cells, markers, samples, gate = NULL, transform = NULL, control = "control",
                          n_boot = 0L, run = c("poly", "compass"), fit = FALSE, epsilon = NULL,
                          fit_args = list(), compass_args = list(), ...) {
  if (length(bad <- setdiff(run, c("poly", "compass"))))
    stop("run must be a subset of c(\"poly\", \"compass\"); unknown: ",
         paste(bad, collapse = ", "), call. = FALSE)
  x <- cj_from_cells(cells, markers, samples, gate = gate, transform = transform, control = control, ...)
  out <- list(gate = x$gate, data = x, description = cj_describe(x),
              intensity = cj_scores_intensity(x, n_boot = n_boot))
  if ("poly" %in% run) out$poly <- cj_call_poly(x)
  if ("compass" %in% run) {
    if (!has_pkg("COMPASS")) {
      message("COMPASS is not installed; skipping compass")
    } else {
      out$compass <- do.call(cj_call_compass, c(list(x), compass_args))
    }
  }
  if (fit) {
    if (is.null(epsilon)) stop("epsilon is required when fit = TRUE", call. = FALSE)
    out$fit <- do.call(cj_fit, c(list(x), fit_args))
    out$scores <- cj_scores(out$fit, epsilon)
  }
  out
}
