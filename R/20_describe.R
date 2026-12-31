# Descriptive layer: counts, percentages, signed background subtraction,
# degree bars, pattern heatmap, and cj_data summary/print methods.

#' Describe a `cj_data` object per contrast and pattern
#'
#' @param x A `cj_data` object.
#' @return A `cj_description` list with three data frames:
#' * `patterns`: one row per contrast x pattern with `n_stim`, `pct_stim`,
#'   `n_ctrl`, `pct_ctrl` (percent of the parent count), `net_percent`
#'   (stimulated minus control, signed and never clipped), `net_percent_display`
#'   (`pmax(net_percent, 0)`), `display_only` (`TRUE` where the display value
#'   differs from `net_percent`), `degree` and `functionality` (`none`, `mono`,
#'   `poly`). Contrasts without a control sample have `NA` control and net
#'   columns; samples with `N = 0` have `NA` percentages.
#' * `exactly`: per contrast x degree d, the sums over patterns of degree d.
#' * `at_least`: per contrast x d >= 1, the sums over patterns of degree >= d.
#'
#' The `display_only` value is for plots only and is not used for inference.
#' @examples
#' d <- cj_describe(cj_simulate(n_donors = 4, seed = 1)$data)
#' head(d$patterns)
#' d$at_least
#' @export
cj_describe <- function(x) {
  stopifnot(inherits(x, "cj_data"))
  ct <- x$contrasts
  K <- nrow(x$bits)
  si <- match(ct$stim_sample_id, x$samples$sample_id)
  ci <- match(ct$control_sample_id, x$samples$sample_id)
  rep_k <- function(v) rep(v, each = K)
  by_contrast <- function(m, i) as.vector(t(m[i, , drop = FALSE]))
  pct <- x$counts / x$samples$N * 100
  pct[is.nan(pct)] <- NA
  deg <- rowSums(x$bits)
  p <- data.frame(
    contrast_id = rep_k(ct$contrast_id), donor_id = rep_k(ct$donor_id), visit = rep_k(ct$visit),
    parent_population = rep_k(ct$parent_population), stimulation = rep_k(ct$stimulation),
    pattern = rep(colnames(x$counts), nrow(ct)), degree = rep(as.integer(deg), nrow(ct)),
    n_stim = by_contrast(x$counts, si), pct_stim = by_contrast(pct, si),
    n_ctrl = by_contrast(x$counts, ci), pct_ctrl = by_contrast(pct, ci))
  p$functionality <- c("none", "mono", "poly")[pmin(p$degree, 2L) + 1L]
  p$net_percent <- p$pct_stim - p$pct_ctrl
  p$net_percent_display <- pmax(p$net_percent, 0)
  p$display_only <- p$net_percent_display != p$net_percent & !is.na(p$net_percent)
  p$display_only[is.na(p$net_percent)] <- FALSE

  cols <- c("n_stim", "pct_stim", "n_ctrl", "pct_ctrl", "net_percent")
  agg <- function(keep) {
    out <- do.call(rbind, lapply(sort(unique(as.integer(deg))), function(k) {
      q <- p[keep(p$degree, k), ]
      s <- if (nrow(q)) rowsum(q[cols], q$contrast_id, reorder = FALSE) else q[cols]
      data.frame(contrast_id = unique(q$contrast_id), degree = rep(k, nrow(s)), s, row.names = NULL)
    }))
    meta <- ct[match(out$contrast_id, ct$contrast_id), c("donor_id", "visit", "parent_population", "stimulation")]
    out <- cbind(out[1L], meta, out[-1L])
    out[order(match(out$contrast_id, ct$contrast_id), out$degree), ]
  }
  exactly <- agg(`==`)
  at_least <- agg(`>=`)
  at_least <- at_least[at_least$degree >= 1L, ]
  rownames(exactly) <- rownames(at_least) <- NULL
  structure(list(patterns = p, exactly = exactly, at_least = at_least), class = "cj_description")
}

cj_plot_pattern_heatmap <- function(x, contrast = NULL) {
  stopifnot(inherits(x, "cj_data"))
  lab <- pattern_labels(x$bits)
  ord <- order(rowSums(x$bits), decreasing = TRUE)
  tiles <- data.frame(pattern = factor(rep(lab, ncol(x$bits)), levels = rev(lab[ord])),
                      marker = factor(rep(x$markers, each = length(lab)), levels = x$markers),
                      state = ifelse(as.vector(x$bits) == 1L, "positive", "negative"))
  g <- ggplot2::ggplot(tiles, ggplot2::aes(.data$marker, .data$pattern)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$state), colour = "white") +
    ggplot2::scale_fill_manual(values = c(positive = "grey20", negative = "grey90")) +
    ggplot2::labs(x = NULL, y = NULL, fill = "State")
  if (is.null(contrast)) return(g)
  d <- cj_describe(x)$patterns
  d <- d[d$contrast_id == contrast, ]
  if (!nrow(d)) stop("unknown contrast: ", contrast, call. = FALSE)
  d$net_label <- ifelse(is.na(d$net_percent), "NA", sprintf("%+.2f", d$net_percent))
  g + ggplot2::geom_text(
    data = data.frame(marker = "net %", pattern = factor(d$pattern, levels = levels(tiles$pattern)),
                      label = d$net_label),
    ggplot2::aes(.data$marker, .data$pattern, label = .data$label), inherit.aes = FALSE) +
    ggplot2::scale_x_discrete(limits = c(x$markers, "net %"))
}

cj_plot_degree_bars <- function(x, type = c("exactly", "at_least")) {
  type <- match.arg(type)
  d <- cj_describe(x)[[type]]
  if (n_na <- sum(is.na(d$net_percent)))
    message(n_na, " contrast x degree rows have no control sample and are not plotted")
  d <- d[!is.na(d$net_percent), ]
  m <- stats::aggregate(net_percent ~ stimulation + degree, d, mean)
  ggplot2::ggplot(m, ggplot2::aes(factor(.data$degree), .data$net_percent)) +
    ggplot2::geom_col(fill = "grey70") +
    ggplot2::geom_point(data = d, position = ggplot2::position_jitter(width = 0.1, height = 0, seed = 1)) +
    ggplot2::facet_wrap(~stimulation) +
    ggplot2::labs(x = if (type == "exactly") "Degree (exactly)" else "Degree (at least)",
                  y = "Net percent of parent (stimulated - control)")
}

# Run expr with a fixed seed without altering the caller's RNG stream.
withr_seed <- function(seed, expr) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, globalenv()))
  set.seed(seed)
  expr
}

#' Print and summarise a `cj_data` object
#'
#' @param x,object A `cj_data` object.
#' @param ... Unused.
#' @return `print` returns `x` invisibly; `summary` returns a `summary.cj_data`
#'   list that prints.
#' @examples
#' x <- cj_simulate(n_donors = 4, seed = 1)$data
#' x
#' summary(x)
#' @export
summary.cj_data <- function(object, ...) {
  ct <- object$contrasts
  s <- object$samples
  zero_samples <- s$sample_id[s$N == 0]
  n_zero_control <- sum(s$condition == CONTROL_CONDITION & s$N == 0)
  assumed_zero <- object$provenance$all_negative_assumed_zero
  if (is.null(assumed_zero)) assumed_zero <- character()
  structure(list(
    donors = unique(s$donor_id), visits = levels(s$visit),
    stimulations = unique(ct$stimulation), n_samples = nrow(s),
    n_contrasts = nrow(ct), no_control = ct$contrast_id[is.na(ct$control_sample_id)],
    zero_samples = zero_samples, n_zero_control = n_zero_control,
    all_negative_assumed_zero = assumed_zero,
    N_range = range(s$N), markers = object$markers), class = "summary.cj_data")
}

#' @rdname summary.cj_data
#' @export
print.summary.cj_data <- function(x, ...) {
  cat("cj_data: ", x$n_samples, " samples, ", length(x$markers), " markers (", 2^length(x$markers),
      " patterns)\n", sep = "")
  cat("Donors (", length(x$donors), "): ", paste(x$donors, collapse = ", "), "\n", sep = "")
  cat("Visits: ", paste(x$visits, collapse = ", "), "\n", sep = "")
  cat("Stimulations: ", paste(x$stimulations, collapse = ", "), "\n", sep = "")
  cat("Contrasts: ", x$n_contrasts, "; without a control sample: ", length(x$no_control),
      if (length(x$no_control)) paste0(" (", paste(x$no_control, collapse = ", "), ")"), "\n", sep = "")
  cat("N range: ", x$N_range[1], " to ", x$N_range[2], "\n", sep = "")
  if (length(x$zero_samples))
    cat("Zero-event samples (", length(x$zero_samples), ", controls: ", x$n_zero_control, "): ",
        paste(x$zero_samples, collapse = ", "), "\n", sep = "")
  if (length(x$all_negative_assumed_zero))
    cat("All-negative assumed 0 (", length(x$all_negative_assumed_zero), "): ",
        paste(x$all_negative_assumed_zero, collapse = ", "), "\n", sep = "")
  invisible(x)
}

#' @rdname summary.cj_data
#' @export
print.cj_data <- function(x, ...) {
  print(summary(x))
  invisible(x)
}
