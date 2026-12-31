# Joint reports:
# 1. cj_report_compass(): COMPASS calls beside signed cytoJointR magnitudes + NICR.
# 2. cj_report_baseline(): Baseline & follow-up calls (pure-MIT poly default or COMPASS)
#    beside baseline-adjusted MIMOSA2 calls + component state posteriors.

REPORT_EPSILON <- c(RMS = 1e-4, poly_absolute = 1e-4, poly_marginal = 1e-4, CPS = 0.01,
                    CCS = 1e-4, breadth = 0.01, marker_magnitude = 1e-4)

CONCORDANCE_LEVELS <- c("response_with_magnitude", "no_response_no_magnitude",
                        "response_without_magnitude", "magnitude_without_response",
                        "not_assessed")

BASELINE_AGREEMENT_LEVELS <- c("both", "pre_existing", "compass_only", "mimosa2_only",
                               "neither", "not_assessed")
BASELINE_POLY_AGREEMENT_LEVELS <- c("both", "pre_existing", "poly_only", "mimosa2_only",
                                    "neither", "not_assessed")

# Wide RMS/CPS columns from a cj_scores() table.
report_global <- function(sc, which) {
  out <- NULL
  for (s in which) {
    r <- sc[sc$score == s & is.na(sc$marker), ]
    r <- data.frame(contrast_id = r$contrast_id, estimate = r$estimate, lower = r$lower,
                    upper = r$upper, p_positive = r$p_positive, status = r$status)
    names(r)[-1] <- paste0(tolower(s), c("", "_lower", "_upper", "_p_positive", "_status"))
    out <- if (is.null(out)) r else merge(out, r, by = "contrast_id", all = TRUE, sort = FALSE)
  }
  out
}

# COMPASS calls paired with signed cytoJointR RMS/CPS intervals and optional NICR.
cj_report_compass <- function(x, markers = NULL, samples = NULL, gate = NULL, transform = NULL,
                              control = "control", magnitude_model = c("c0eb", "c0", "m1dm"),
                              missing_control = c("drop", "donor", "population"),
                              level = 0.9, epsilon = REPORT_EPSILON,
                              response_threshold = 0.5, magnitude_floor = NULL,
                              n_boot = 0L, a0 = 0.5, n_draws = 4000L, seed = 1L,
                              fit_args = list(), compass = NULL, compass_args = list(),
                              gate_args = list()) {
  magnitude_model <- match.arg(magnitude_model)
  epsilon <- unlist(utils::modifyList(as.list(REPORT_EPSILON), as.list(epsilon)))
  if (is.null(magnitude_floor)) magnitude_floor <- epsilon[["RMS"]]
  if (inherits(x, "cj_fit") && (!missing(magnitude_model) || !missing(a0) || !missing(n_draws) || length(fit_args)))
    warning("x is a cj_fit: magnitude_model, a0, n_draws and fit_args are ignored", call. = FALSE)
  else if (magnitude_model == "m1dm" && (!missing(a0) || !missing(n_draws)))
    warning("a0 and n_draws are ignored by magnitude_model = \"m1dm\"", call. = FALSE)
  else if (magnitude_model == "c0" && length(fit_args))
    warning("fit_args is ignored by magnitude_model = \"c0\"", call. = FALSE)
  missing_control <- match.arg(missing_control)
  is_fit <- inherits(x, "cj_fit")
  from_cells <- is.data.frame(x)
  if (from_cells && n_boot > 0) gate_args <- c(list(keep_events = TRUE), gate_args)
  d <- do.call(as_cj_data, c(list(x, markers, samples, gate, transform, control), gate_args))
  if (is.null(compass)) {
    cc <- do.call(cj_call_compass, c(list(d, missing_control = missing_control), compass_args))
    comp <- as.data.frame(cc$scores)
  } else if (inherits(compass, "cj_compass")) {
    comp <- as.data.frame(compass$scores)
  } else {
    comp <- as.data.frame(compass)
  }

  draws <- if (is_fit) {
    x
  } else if (magnitude_model == "c0") {
    cj_fit_dirichlet(d, a0 = a0, n_draws = n_draws, seed = seed)
  } else if (magnitude_model == "c0eb") {
    do.call(cj_fit_dirichlet_eb,
            c(list(x = d), utils::modifyList(list(a0 = a0, n_draws = n_draws, seed = seed), fit_args)))
  } else {
    do.call(cj_fit,
            c(list(x = d), utils::modifyList(list(method = "stan", model = "m1dm", draw_level = "sample", seed = seed), fit_args)))
  }
  used_model <- if (is_fit) "cj_fit" else magnitude_model
  sc <- suppressMessages(cj_scores(draws, epsilon, level = level, ccs_gate = NULL))
  mk <- cj_scores_markers(draws, epsilon[["marker_magnitude"]], level = level)
  mag <- report_global(sc, c("RMS", "CPS"))

  keys <- d$contrasts[, c("contrast_id", "donor_id", "visit", "parent_population", "stimulation")]
  comp_cols <- setdiff(names(comp), c("donor_id", "visit", "parent_population", "stimulation"))
  out <- merge(keys, comp[comp_cols], by = "contrast_id", all.x = TRUE, sort = FALSE)
  out <- merge(out, mag, by = "contrast_id", all.x = TRUE, sort = FALSE)
  out <- out[match(keys$contrast_id, out$contrast_id), ]
  stopifnot("report rows match contrasts" = identical(out$contrast_id, keys$contrast_id))
  rownames(out) <- NULL

  out$compass_call_response <- out$compass_response_degree1 > response_threshold
  out$compass_call_max_gamma <- if ("compass_max_gamma" %in% names(out)) {
    out$compass_max_gamma > response_threshold
  } else {
    out$compass_call_response
  }
  # Max mean gamma > threshold drives concordance; compass_call_response stays separate.
  out$compass_call <- out$compass_call_max_gamma
  out$magnitude_model <- used_model
  out$magnitude_positive <- out$rms_lower > magnitude_floor
  out$concordance <- factor(
    ifelse(is.na(out$compass_call_max_gamma) | is.na(out$magnitude_positive), "not_assessed",
      ifelse(out$compass_call_max_gamma & out$magnitude_positive, "response_with_magnitude",
        ifelse(!out$compass_call_max_gamma & !out$magnitude_positive, "no_response_no_magnitude",
          ifelse(out$compass_call_max_gamma, "response_without_magnitude", "magnitude_without_response")))),
    levels = CONCORDANCE_LEVELS)
  out$discordant <- ifelse(out$concordance == "not_assessed", NA,
                           out$concordance %in% c("response_without_magnitude",
                                                  "magnitude_without_response"))

  mtab <- data.frame(contrast_id = mk$contrast_id, marker = as.character(mk$marker),
                     marker_magnitude = mk$estimate, marker_magnitude_lower = mk$lower,
                     marker_magnitude_upper = mk$upper)
  if (!is.null(d$intensity)) {
    fl <- suppressMessages(cj_scores_intensity(d, n_boot = n_boot, level = level, seed = seed))
    keep <- intersect(c("contrast_id", "marker", "nicr", "nicr_lo", "nicr_hi",
                        "poly_nicr", "poly_nicr_lo", "poly_nicr_hi"), names(fl))
    mtab <- merge(mtab, fl[keep], by = c("contrast_id", "marker"), all.x = TRUE, sort = FALSE)
  }
  mtab <- mtab[order(match(mtab$contrast_id, keys$contrast_id), match(mtab$marker, d$markers)), ]
  rownames(mtab) <- NULL

  attr(out, "markers") <- mtab
  attr(out, "settings") <- list(magnitude_model = used_model, level = level, epsilon = epsilon,
                                response_threshold = response_threshold,
                                magnitude_floor = magnitude_floor, n_boot = n_boot, seed = seed)
  attr(out, "compass") <- comp
  class(out) <- c("cj_compass_report", "data.frame")
  out
}

#' @export
print.cj_compass_report <- function(x, ...) {
  s <- attr(x, "settings")
  cat("<cj_compass_report> ", nrow(x), " contrast(s); magnitude model ", s$magnitude_model,
      ", ", 100 * s$level, "% intervals; COMPASS call = response > ", s$response_threshold, "\n", sep = "")
  print(table(concordance = x$concordance), ...)
  invisible(x)
}

cj_plot_report <- function(report, score = c("rms", "cps"), order = c("magnitude", "table"),
                           max_rows = NULL) {
  score <- match.arg(score)
  order <- match.arg(order)
  s <- attr(report, "settings")
  d <- data.frame(label = report$contrast_id, response = report$compass_response_degree1,
                  estimate = report[[score]], lower = report[[paste0(score, "_lower")]],
                  upper = report[[paste0(score, "_upper")]],
                  discordant = report$discordant %in% TRUE)
  d <- d[!is.na(d$estimate), ]
  if (order == "magnitude") d <- d[order(d$estimate, decreasing = TRUE), ]
  if (!is.null(max_rows)) d <- utils::head(d, max_rows)
  d$label <- factor(d$label, levels = rev(unique(d$label)))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$estimate, y = .data$label)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey40") +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$lower, xmax = .data$upper),
                           orientation = "y", width = 0.25, colour = "grey55") +
    ggplot2::geom_point(ggplot2::aes(colour = .data$response, shape = .data$discordant), size = 2.4) +
    ggplot2::scale_colour_gradient2(low = "#2c7bb6", mid = "grey85", high = "#d7191c",
                                    midpoint = s$response_threshold %||% 0.5, limits = c(0, 1),
                                    name = "COMPASS\nresponse") +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), name = "discordant") +
    ggplot2::labs(x = paste0(toupper(score), " (", 100 * (s$level %||% 0.9), "% interval; ",
                             s$magnitude_model %||% "model", ")"),
                  y = NULL)
}

# Baseline-adjusted report: per-visit caller (pure-MIT poly default or COMPASS)
# at baseline and follow-up joined with baseline-adjusted MIMOSA2 calls + state posteriors.
cj_report_baseline <- function(x, caller = NULL, poly = NULL, compass = NULL, mimosa2 = NULL,
                               response_threshold = 0.5, poly_args = list(),
                               compass_args = list(), mimosa2_args = list()) {
  if (inherits(x, "cj_fit")) x <- x$data
  if (!inherits(x, "cj_data")) stop("x must be a cj_data or cj_fit", call. = FALSE)
  if (!is.null(poly) && !is.null(compass))
    stop("supply either `poly` or `compass`, not both", call. = FALSE)
  if (is.null(caller)) {
    caller <- if (!is.null(compass) || length(compass_args) > 0L) "compass" else "poly"
  } else {
    caller <- match.arg(caller, c("poly", "compass"))
  }

  if (is.null(mimosa2)) mimosa2 <- do.call(cj_call_mimosa2, c(list(x), mimosa2_args))
  baseline <- if (!is.null(mimosa2_args$baseline_visit)) mimosa2_args$baseline_visit else
    if (NROW(mimosa2$scores)) mimosa2$scores$baseline_visit[1] else levels(x$samples$visit)[1]

  keys <- c("donor_id", "stimulation", "parent_population")
  rows <- x$contrasts[as.character(x$contrasts$visit) != baseline, c(keys, "visit")]
  rows$visit <- as.character(rows$visit)
  rows$baseline_visit <- baseline

  if (caller == "compass") {
    if (is.null(compass)) compass <- do.call(cj_call_compass, c(list(x), compass_args))
    comp <- compass$scores
    comp$visit <- as.character(comp$visit)
    if (anyDuplicated(comp[c(keys, "visit")]))
      stop("compass$scores has more than one row per donor, stimulation, parent population and visit", call. = FALSE)
    pick_compass <- function(visit_col, suffix) {
      base_cols <- c("compass_FS", "compass_PFS", "compass_response_degree1")
      out <- comp[c(keys, "visit", base_cols)]
      names(out) <- c(keys, visit_col, paste0(c("compass_FS", "compass_PFS", "compass_response"), suffix))
      out[[paste0("compass_max_gamma", suffix)]] <- if ("compass_max_gamma" %in% names(comp)) comp$compass_max_gamma else NA_real_
      out[[paste0("compass_control_source", suffix)]] <- if ("control_source" %in% names(comp)) comp$control_source else NA_character_
      out[[paste0("compass_call_response", suffix)]] <- out[[paste0("compass_response", suffix)]] > response_threshold
      out[[paste0("compass_call_max_gamma", suffix)]] <- if ("compass_max_gamma" %in% names(comp)) {
        out[[paste0("compass_max_gamma", suffix)]] > response_threshold
      } else {
        out[[paste0("compass_call_response", suffix)]]
      }
      out[[paste0("compass_call", suffix)]] <- out[[paste0("compass_call_max_gamma", suffix)]]
      out
    }
    out <- merge(rows, pick_compass("visit", "_followup"), by = c(keys, "visit"), all.x = TRUE, sort = FALSE)
    out <- merge(out, pick_compass("baseline_visit", "_baseline"), by = c(keys, "baseline_visit"), all.x = TRUE, sort = FALSE)
    caller_fields <- c("compass_FS", "compass_PFS", "compass_response", "compass_max_gamma",
                       "compass_control_source", "compass_call_response", "compass_call_max_gamma", "compass_call")
    cf_col <- "compass_call_max_gamma_followup"
    cb_col <- "compass_call_max_gamma_baseline"
    only_label <- "compass_only"
    agr_levels <- BASELINE_AGREEMENT_LEVELS
  } else {
    if (is.null(poly)) poly <- do.call(cj_call_poly, c(list(x), poly_args))
    ps <- poly$scores
    ps$visit <- as.character(ps$visit)
    if (anyDuplicated(ps[c(keys, "visit")]))
      stop("poly$scores has more than one row per donor, stimulation, parent population and visit", call. = FALSE)
    pick_poly <- function(visit_col, suffix) {
      keep <- intersect(c("poly_FS", "poly_PFS", "poly_p_response", "poly_fdr",
                          "poly_response", "mirror_response", "control_source"), names(ps))
      out <- ps[c(keys, "visit", keep)]
      renamed <- sub("^control_source$", "poly_control_source",
                     sub("^mirror_response$", "poly_mirror_response", keep))
      names(out) <- c(keys, visit_col, paste0(renamed, suffix))
      out
    }
    out <- merge(rows, pick_poly("visit", "_followup"), by = c(keys, "visit"), all.x = TRUE, sort = FALSE)
    out <- merge(out, pick_poly("baseline_visit", "_baseline"), by = c(keys, "baseline_visit"), all.x = TRUE, sort = FALSE)
    caller_fields <- intersect(
      c("poly_FS", "poly_PFS", "poly_p_response", "poly_fdr",
        "poly_response", "poly_mirror_response", "poly_control_source"),
      sub("_(baseline|followup)$", "", names(out))
    )
    cf_col <- "poly_response_followup"
    cb_col <- "poly_response_baseline"
    only_label <- "poly_only"
    agr_levels <- BASELINE_POLY_AGREEMENT_LEVELS
  }

  m2 <- mimosa2$scores
  m2_keep <- c("delta", "mimosa2_FS", "mimosa2_PFS", "mimosa2_p_response", "mimosa2_fdr",
               "mimosa2_response", "mimosa2_p_boosted", "mimosa2_p_denovo",
               "mimosa2_p_control_drop", "mimosa2_p_preexisting", "mimosa2_p_waned",
               "mimosa2_top_subset", "control_source")
  if (NROW(m2)) {
    present <- intersect(m2_keep, names(m2))
    m2 <- m2[c(keys, "visit", present)]
    if (anyDuplicated(m2[c(keys, "visit")]))
      stop("mimosa2$scores has more than one row per donor, stimulation, parent population and visit", call. = FALSE)
    out <- merge(out, m2, by = c(keys, "visit"), all.x = TRUE, sort = FALSE)
    m2_cols <- present
  } else {
    num_cols <- c("delta", "mimosa2_p_response", "mimosa2_fdr", "mimosa2_p_boosted",
                  "mimosa2_p_denovo", "mimosa2_p_control_drop", "mimosa2_p_preexisting",
                  "mimosa2_p_waned")
    for (cc in num_cols) out[[cc]] <- NA_real_
    out$mimosa2_response <- NA
    out$control_source <- NA_character_
    m2_cols <- c("delta", "mimosa2_p_response", "mimosa2_fdr", "mimosa2_response",
                 "mimosa2_p_boosted", "mimosa2_p_denovo", "mimosa2_p_control_drop",
                 "mimosa2_p_preexisting", "mimosa2_p_waned", "control_source")
  }
  stopifnot("one report row per follow-up contrast" = nrow(out) == nrow(rows))

  cf <- out[[cf_col]]; cb <- out[[cb_col]]; mr <- out$mimosa2_response
  out$agreement <- factor(
    ifelse(is.na(cf) | is.na(mr), "not_assessed",
    ifelse(cf & mr, "both",
    ifelse(mr, "mimosa2_only",
    ifelse(!cf, "neither",
    ifelse(is.na(cb), "not_assessed",
    ifelse(cb, "pre_existing", only_label)))))),
    levels = agr_levels)
  cols <- c(keys, "visit", "baseline_visit",
            paste0(rep(caller_fields, 2), rep(c("_baseline", "_followup"), each = length(caller_fields))),
            m2_cols, "agreement")
  out <- out[order(out$stimulation, out$parent_population, out$visit, out$donor_id), cols]
  rownames(out) <- NULL
  out
}
