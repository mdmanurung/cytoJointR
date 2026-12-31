# Control-based gating: pooled or per-batch threshold per marker, label-free
# asinh cofactor estimation, QC flags, and density plotting.

has_pkg <- function(pkg) requireNamespace(pkg, quietly = TRUE)

GATE_METHODS <- c("tail", "mindensity", "quantile", "manual")
GATE_COFACTOR_K <- 3
GATE_QC <- c(max_control_pos = 0.01, tail_density = 0.05, batch_spread = 1)

`%||%` <- function(a, b) if (is.null(a)) b else a

gate_markers <- function(markers) {
  if (!is.character(markers) || !length(markers)) stop("markers must be a character vector", call. = FALSE)
  if (is.null(names(markers))) names(markers) <- markers
  if (anyNA(names(markers)) || any(!nzchar(names(markers))) || anyDuplicated(names(markers)))
    stop("marker names must be unique and non-empty", call. = FALSE)
  markers
}

gate_transform <- function(transform, cofactor = NULL) {
  if (is.null(transform))
    stop("transform is required. Use transform = \"none\" if the cells are already transformed, ",
         "transform = \"asinh\" with cofactor = <number>, or a function of one argument.",
         call. = FALSE)
  if (is.function(transform))
    return(list(fn = transform, label = attr(transform, "label") %||% "custom function"))
  if (identical(transform, "none")) return(list(fn = identity, label = "none"))
  if (identical(transform, "asinh")) {
    ok <- is.numeric(cofactor) && length(cofactor) >= 1L && all(is.finite(cofactor)) && all(cofactor > 0)
    if (!ok) stop("transform = \"asinh\" needs a positive cofactor, e.g. cofactor = 5", call. = FALSE)
    if (length(cofactor) > 1L) {
      if (is.null(names(cofactor))) stop("a cofactor vector must be named by marker", call. = FALSE)
      return(list(fn = NULL, by_marker = lapply(cofactor, function(cf) function(x) asinh(x / cf)),
                  label = paste0("asinh(x / cofactor), cofactor per marker: ",
                                 paste0(names(cofactor), "=", signif(cofactor, 3), collapse = ", "))))
    }
    return(list(fn = function(x) asinh(x / cofactor), label = sprintf("asinh(x / %g)", cofactor)))
  }
  stop("transform must be \"none\", \"asinh\" or a function", call. = FALSE)
}

recode_control <- function(samples, control) {
  samples$condition <- as.character(samples$condition)
  samples$condition[samples$condition %in% control] <- CONTROL_CONDITION
  samples
}

gate_matrix <- function(cells, markers, transform) {
  if (length(miss <- setdiff(markers, names(cells))))
    stop("cells lacks column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  X <- matrix(NA_real_, nrow(cells), length(markers), dimnames = list(NULL, names(markers)))
  for (m in names(markers)) {
    fn <- if (is.null(transform$by_marker)) transform$fn else
      transform$by_marker[[m]] %||% stop("no cofactor for marker ", m, call. = FALSE)
    X[, m] <- as.numeric(fn(as.numeric(cells[[markers[[m]]]])))
  }
  bad <- colSums(!is.finite(X))
  if (any(bad > 0))
    stop("transformed values are not finite (", paste0(names(bad)[bad > 0], ": ", bad[bad > 0],
         collapse = ", "), "). Fix the transform or remove those events; nothing is dropped silently.",
         call. = FALSE)
  X
}

# Mode and lower-half RMS spread of the negative peak.
gate_peak <- function(x) {
  d <- stats::density(x)
  m <- d$x[which.max(d$y)]
  low <- x[x <= m]
  if (length(low) < 10L) stop("too few control events below the density mode to estimate the spread", call. = FALSE)
  s <- sqrt(mean((low - m)^2))
  if (!is.finite(s) || s <= 0) stop("the control events have no spread below the mode", call. = FALSE)
  c(mode = m, spread = s)
}

gate_cut_tail <- function(x, tail_p) {
  pk <- gate_peak(x)
  pk[["mode"]] + stats::qnorm(1 - tail_p) * pk[["spread"]]
}

gate_cut_mindensity <- function(x, marker, ...) {
  fn <- getExportedValue("openCyto", "gate_mindensity")
  fr <- flowCore::flowFrame(matrix(x, ncol = 1L, dimnames = list(NULL, marker)))
  g <- fn(fr, channel = marker, ...)
  as.numeric(unname(g@min)[1L])
}

gate_cut <- function(eff, x, marker, probs, tail_p, ...) {
  switch(eff,
    tail = gate_cut_tail(x, tail_p),
    quantile = stats::quantile(x, probs, names = FALSE),
    mindensity = gate_cut_mindensity(x, marker, ...))
}

# Scale-free asinh cofactor from lower-90% negative-peak width.
gate_cofactor <- function(x, k = GATE_COFACTOR_K) {
  x <- x[is.finite(x)]
  if (length(x) > 2e5) x <- x[round(seq(1, length(x), length.out = 2e5))]
  core <- x[x <= stats::quantile(x, 0.9, names = FALSE)]
  k * gate_peak(core)[["spread"]]
}

gate_cofactor_marker <- function(marker, x, k = GATE_COFACTOR_K) {
  tryCatch(gate_cofactor(as.numeric(x), k),
           error = function(e) stop("cofactor for marker ", marker, ": ", conditionMessage(e), call. = FALSE))
}

gate_batch_map <- function(samples, by) {
  if (!is.character(by) || length(by) != 1L || !by %in% names(samples))
    stop("by must be the name of one column of samples", call. = FALSE)
  stats::setNames(as.character(samples[[by]]), as.character(samples$sample_id))
}

gate_batch_cuts <- function(X, bev, all_batches, pooled, eff, min_events, probs, tail_p, ...) {
  mk <- colnames(X)
  dn <- list(all_batches, mk)
  cut <- tailcut <- spread <- matrix(NA_real_, length(all_batches), length(mk), dimnames = dn)
  n <- as.integer(table(factor(bev, all_batches)))
  names(n) <- all_batches
  ok <- all_batches[n >= min_events]
  for (b in all_batches) {
    use <- b %in% ok
    for (m in mk) {
      cut[b, m] <- if (use) gate_cut(eff[[m]], X[bev == b, m], m, probs, tail_p, ...) else pooled[[m]]
      if (use) {
        tailcut[b, m] <- tryCatch(gate_cut_tail(X[bev == b, m], tail_p), error = function(e) NA_real_)
        spread[b, m] <- tryCatch(gate_peak(X[bev == b, m])[["spread"]], error = function(e) NA_real_)
      }
    }
  }
  list(cut = cut, tailcut = tailcut, spread = spread, n = n, ok = ok)
}

gate_qc <- function(X, cut_ev, tailcut_ev, batch, qc, fallback = character()) {
  na_row <- function(m) data.frame(
    marker = m, cut_density_ratio = NA_real_, pct_control_pos = NA_real_,
    pct_control_pos_tailrule = NA_real_, batch_cut_spread = NA_real_, cut_in_broad_tail = NA,
    high_control_positive = NA, batch_cut_spread_flag = NA, batch_without_control = length(fallback) > 0L,
    batch_fallback = paste(fallback, collapse = ","), stringsAsFactors = FALSE)
  rows <- lapply(colnames(X), function(m) {
    if (nrow(X) < 2L) return(na_row(m))
    tryCatch(gate_qc_marker(X, m, cut_ev, tailcut_ev, batch, qc, fallback), error = function(e) na_row(m))
  })
  do.call(rbind, rows)
}

gate_qc_marker <- function(X, m, cut_ev, tailcut_ev, batch, qc, fallback) {
  xc <- X[, m] - cut_ev[, m]
  if (length(xc) > 2e5) xc <- xc[round(seq(1, length(xc), length.out = 2e5))]
  d <- stats::density(xc)
  dens <- stats::approx(d$x, d$y, xout = 0, rule = 2)$y / max(d$y)
  if (0 < min(d$x) || 0 > max(d$x)) dens <- 0
  pos_tail <- if (anyNA(tailcut_ev[, m])) NA_real_ else mean(X[, m] > tailcut_ev[, m])
  spread <- NA_real_
  if (!is.null(batch)) {
    cuts <- batch$cut[batch$ok, m]
    sp <- stats::median(batch$spread[batch$ok, m], na.rm = TRUE)
    spread <- if (length(cuts) > 1L && is.finite(sp)) (max(cuts) - min(cuts)) / sp else NA_real_
  }
  data.frame(
    marker = m, cut_density_ratio = dens, pct_control_pos = 100 * mean(X[, m] > cut_ev[, m]),
    pct_control_pos_tailrule = 100 * pos_tail, batch_cut_spread = spread,
    cut_in_broad_tail = dens > qc[["tail_density"]],
    high_control_positive = isTRUE(pos_tail > qc[["max_control_pos"]]),
    batch_cut_spread_flag = isTRUE(spread > qc[["batch_spread"]]),
    batch_without_control = length(fallback) > 0L, batch_fallback = paste(fallback, collapse = ","),
    stringsAsFactors = FALSE)
}

gate_flag_text <- function(qc) {
  f <- cbind(cut_in_broad_tail = qc$cut_in_broad_tail, high_control_positive = qc$high_control_positive,
             batch_cut_spread = qc$batch_cut_spread_flag, batch_without_control = qc$batch_without_control)
  f[is.na(f)] <- FALSE
  vapply(seq_len(nrow(f)), function(i) paste(colnames(f)[f[i, ]], collapse = ", "), "")
}

#' Gate cytokines with one pooled or per-batch threshold per marker
#'
#' Finds one positivity threshold per marker on all control (unstimulated)
#' events pooled across donors, visits and samples, or one per batch with `by`.
#' The threshold is on the transformed scale, and the transform must be stated.
#'
#' @details
#' Methods:
#' * `"tail"` (default): takes the main peak of the pooled control density as
#'   the negative population, estimates spread from events below the mode, and
#'   sets the threshold at `mode + qnorm(1 - tail_p) * spread`.
#' * `"mindensity"`: calls `openCyto::gate_mindensity()` on the pooled control
#'   events (falls back to `"quantile"` with a warning when `openCyto` is absent).
#' * `"quantile"`: uses the `probs` quantile of pooled control events (default `0.999`).
#' * `"manual"`: uses the named numeric `thresholds` vector on the transformed scale.
#'
#' **Batches.** With `by`, one threshold is estimated per batch on that batch's
#' control events; batches below `min_batch_events` fall back to the pooled cut
#' with a warning. When passed to [cj_data()], each batch's events are shifted
#' by its batch cut minus the pooled cut so one reference threshold applies.
#'
#' **QC flags** (`$qc`, printed and shown by `plot()`): `cut_in_broad_tail`,
#' `high_control_positive`, `batch_without_control`, and `batch_cut_spread`.
#' Limits can be overridden via `qc_thresholds`.
#'
#' @param cells Data frame, one row per event, with `sample_id` and one
#'   fluorescence column per marker.
#' @param markers Marker names mapped to data-frame columns: a named character
#'   vector (`c(IFNG = "BV786-A")`) or, if unnamed, the column names.
#' @param samples Sample table with `sample_id` and `condition`, plus the `by`
#'   column when used.
#' @param method One of `"tail"`, `"mindensity"`, `"quantile"`, `"manual"`.
#' @param thresholds For `"manual"`: named numeric vector (one value per marker)
#'   on the transformed scale.
#' @param transform Required. `"none"` (already transformed), `"asinh"` (with
#'   `cofactor`), or a one-argument function.
#' @param cofactor Positive number (or named per-marker vector) for
#'   `transform = "asinh"`, or `"auto"` to set each marker's cofactor to 3x its
#'   raw negative-peak spread.
#' @param control Values of `samples$condition` identifying unstimulated controls.
#' @param probs Quantile for `"quantile"` (default `0.999`).
#' @param tail_p One-sided tail probability for `"tail"` (default `0.001`).
#' @param by Optional `samples` column name for per-batch gating (not used with `"manual"`).
#' @param min_batch_events Minimum control events per batch (default `1000L`).
#' @param qc_thresholds Named numeric vector overriding `max_control_pos` (`0.01`),
#'   `tail_density` (`0.05`), or `batch_spread` (`1`).
#' @param ... Passed to `openCyto::gate_mindensity()` when `method = "mindensity"`.
#' @return A `cj_gate` list (inspect with `print()` and `plot()`).
#' @export
#' @examples
#' sim <- cj_simulate(n_donors = 6, type = "cells", cells_per_sample = 400, seed = 1)
#' samples <- unique(sim$cells[c("sample_id", "donor_id", "condition")])
#' g <- cj_gate(sim$cells, c("IFNG", "TNF", "IL2"), samples, method = "quantile",
#'              transform = "none", control = "unstim")
#' g
#' plot(g)
cj_gate <- function(cells, markers, samples, method = c("tail", "mindensity", "quantile", "manual"),
                    thresholds = NULL, transform = NULL, cofactor = NULL, control = "control",
                    probs = 0.999, tail_p = 0.001, by = NULL, min_batch_events = 1000L,
                    qc_thresholds = NULL, ...) {
  stopifnot(is.data.frame(cells), is.data.frame(samples), "sample_id" %in% names(cells),
            all(c("sample_id", "condition") %in% names(samples)))
  if (missing(method) && !is.null(thresholds)) method <- "manual"
  method <- match.arg(method)
  if (method != "manual" && !is.null(thresholds))
    stop("thresholds are used only with method = \"manual\"", call. = FALSE)
  if (method == "manual" && !is.null(by))
    stop("by is not used with method = \"manual\": the thresholds are given", call. = FALSE)
  markers <- gate_markers(markers)
  qc <- GATE_QC
  if (!is.null(qc_thresholds)) {
    if (!is.numeric(qc_thresholds) || !all(names(qc_thresholds) %in% names(GATE_QC)))
      stop("qc_thresholds must be a named numeric vector with names in: ", paste(names(GATE_QC), collapse = ", "),
           call. = FALSE)
    qc[names(qc_thresholds)] <- qc_thresholds
  }
  samples <- recode_control(samples, control)
  is_ctrl <- as.character(cells$sample_id) %in% as.character(samples$sample_id[samples$condition == CONTROL_CONDITION])
  if (identical(cofactor, "auto")) {
    if (!identical(transform, "asinh")) stop("cofactor = \"auto\" needs transform = \"asinh\"", call. = FALSE)
    if (sum(is_ctrl) < 100L) stop("only ", sum(is_ctrl), " control events; a pooled gate needs at least 100", call. = FALSE)
    cofactor <- vapply(names(markers), function(m)
      gate_cofactor_marker(m, cells[[markers[[m]]]][is_ctrl]), numeric(1))
  }
  tr <- gate_transform(transform, cofactor)
  X <- gate_matrix(cells[is_ctrl, , drop = FALSE], markers, tr)
  notes <- character()
  bmap <- bev <- NULL
  if (!is.null(by)) {
    bmap <- gate_batch_map(samples[as.character(samples$sample_id) %in% as.character(cells$sample_id), , drop = FALSE], by)
    if (!all(as.character(cells$sample_id) %in% names(bmap))) stop("cells has sample_id not in samples", call. = FALSE)
    bev <- unname(bmap[as.character(cells$sample_id[is_ctrl])])
    if (anyNA(bev))
      stop("control sample(s) with no batch (NA in samples$", by, "): ",
           paste(unique(as.character(cells$sample_id[is_ctrl])[is.na(bev)]), collapse = ", "), call. = FALSE)
    na_samples <- names(bmap)[is.na(bmap)]
    if (length(na_samples))
      warning(length(na_samples), " sample(s) have no batch (NA in samples$", by, ") and use the pooled cut: ",
              paste(utils::head(na_samples, 5), collapse = ", "), call. = FALSE)
  }
  batch <- NULL

  if (method == "manual") {
    if (!is.numeric(thresholds) || is.null(names(thresholds)) ||
        !setequal(names(thresholds), names(markers)) || anyDuplicated(names(thresholds)))
      stop("thresholds must be a named numeric vector with one value per marker: ",
           paste(names(markers), collapse = ", "), call. = FALSE)
    th <- thresholds[names(markers)]
    used <- setNames(rep("manual", length(th)), names(th))
  } else {
    if (nrow(X) < 100L)
      stop("only ", nrow(X), " control events; a pooled gate needs at least 100", call. = FALSE)
    if (method == "mindensity" && !(has_pkg("openCyto") && has_pkg("flowCore"))) {
      warning("openCyto or flowCore is not available; using the ", probs, " control quantile instead",
              call. = FALSE)
      notes <- "mindensity requested but openCyto/flowCore missing: quantile used"
      eff <- setNames(rep("quantile", ncol(X)), colnames(X))
    } else {
      eff <- setNames(rep(method, ncol(X)), colnames(X))
    }
    th <- vapply(names(markers), function(m) gate_cut(eff[[m]], X[, m], m, probs, tail_p, ...), numeric(1))
    used <- eff[names(th)]
    if (!is.null(bev)) {
      all_b <- sort(unique(stats::na.omit(unname(bmap))))
      batch <- gate_batch_cuts(X, bev, all_b, th, eff, min_batch_events, probs, tail_p, ...)
      few <- all_b[!all_b %in% batch$ok]
      if (length(few)) {
        warning(length(few), " batch(es) have fewer than ", min_batch_events, " control events (",
                paste0(few, ": ", batch$n[few], collapse = ", "), "); they use the pooled cut",
                call. = FALSE)
        notes <- c(notes, paste0("batches on the pooled cut (too few control events): ",
                                 paste(few, collapse = ", ")))
      }
    }
  }

  cut_ev <- matrix(rep(th, each = nrow(X)), nrow(X), length(th), dimnames = list(NULL, names(th)))
  if (nrow(X) < 2L) notes <- c(notes, "fewer than 2 control events: QC flags not computed")
  tail_pooled <- vapply(names(markers), function(m)
    tryCatch(gate_cut_tail(X[, m], tail_p), error = function(e) NA_real_), numeric(1))
  tailcut_ev <- matrix(rep(tail_pooled, each = nrow(X)), nrow(X), length(th), dimnames = list(NULL, names(th)))
  if (!is.null(batch)) {
    cut_ev[] <- batch$cut[bev, names(th)]
    tc <- batch$tailcut
    tc[is.na(tc)] <- matrix(rep(tail_pooled, each = nrow(tc)), nrow(tc))[is.na(tc)]
    tailcut_ev[] <- tc[bev, names(th)]
  }
  fallback <- c(if (!is.null(batch)) setdiff(names(batch$n), batch$ok), if (!is.null(bmap)) na_samples)
  qcdf <- gate_qc(X, cut_ev, tailcut_ev, batch, qc, fallback)
  qcdf$flags <- gate_flag_text(qcdf)
  out <- list(thresholds = th, markers = markers, method = method, method_used = used,
              transform = tr, control = control, n_control = nrow(X), control_values = X,
              notes = notes, qc = qcdf, qc_thresholds = qc)
  if (!is.null(batch)) {
    out$by <- by
    out$batch_thresholds <- batch$cut[, names(th), drop = FALSE]
    out$batch_of_sample <- bmap
    out$batch_n_control <- batch$n
    out$control_batch <- bev
  }
  structure(out, class = "cj_gate")
}

#' @rdname cj_gate
#' @param x A `cj_gate`.
#' @export
print.cj_gate <- function(x, ...) {
  cat("cj_gate: ", length(x$thresholds), " markers, ", x$n_control, " pooled control events",
      if (!is.null(x$by)) paste0(", cuts per ", x$by, " (", nrow(x$batch_thresholds), " batches)"), "\n", sep = "")
  cat("Transform: ", x$transform$label, "\n", sep = "")
  d <- data.frame(marker = names(x$thresholds), column = unname(x$markers[names(x$thresholds)]),
                  threshold = unname(x$thresholds), method = unname(x$method_used), row.names = NULL)
  if (!is.null(x$qc)) {
    q <- x$qc[match(d$marker, x$qc$marker), ]
    d$pct_ctrl_pos <- signif(q$pct_control_pos_tailrule, 3)
    if (!is.null(x$by)) d$batch_spread <- signif(q$batch_cut_spread, 3)
    d$flags <- q$flags
  }
  print(d)
  if (!is.null(x$qc) && any(nzchar(x$qc$flags)))
    cat("QC: pct_ctrl_pos is the % of control events above the tail-rule cut; flags are listed per marker.\n")
  if (length(x$notes)) cat("Note: ", x$notes, "\n", sep = "")
  invisible(x)
}

cj_plot_gate <- function(gate) {
  stopifnot(inherits(gate, "cj_gate"))
  X <- gate$control_values
  if (!NROW(X)) stop("this gate holds no control events to plot", call. = FALSE)
  m <- names(gate$thresholds)
  fl <- if (is.null(gate$qc)) rep("", length(m)) else gate$qc$flags[match(m, gate$qc$marker)]
  lv <- paste0(m, " (", gate$method_used[m], ")", ifelse(nzchar(fl), paste0("\n", fl), ""))
  d <- data.frame(marker = factor(rep(lv, each = nrow(X)), levels = lv), value = as.vector(X[, m]))
  th <- data.frame(marker = factor(lv, levels = lv), threshold = unname(gate$thresholds[m]))
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$value)) +
    ggplot2::geom_density(fill = "grey80", colour = "grey30") +
    ggplot2::geom_vline(data = th, ggplot2::aes(xintercept = .data$threshold), colour = "firebrick")
  if (!is.null(gate$batch_thresholds)) {
    bt <- gate$batch_thresholds[, m, drop = FALSE]
    bd <- data.frame(marker = factor(rep(lv, each = nrow(bt)), levels = lv), threshold = as.vector(bt))
    p <- p + ggplot2::geom_vline(data = bd, ggplot2::aes(xintercept = .data$threshold),
                                 colour = "firebrick", linetype = "dashed", alpha = 0.6)
  }
  p + ggplot2::facet_wrap(~marker, scales = "free") +
    ggplot2::labs(x = paste0("Fluorescence (", gate$transform$label, ")"), y = "Density",
                  title = paste0("Pooled control events (n = ", gate$n_control, ")"))
}
