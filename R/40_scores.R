# Score layer: scalar reference algebra (IPF counterfactual + signed attribution),
# vectorised per-draw scoring engine, summaries, CCS support gate, and score plots.

GLOBAL_SCORES <- c("RMS", "poly_absolute", "poly_marginal", "CPS", "CCS", "breadth")
CONTRIBUTION_SCORES <- c("RMS", "CPS", "CCS")
CONTRIBUTION_MIN_DEGREE <- c(RMS = 1L, CPS = 2L, CCS = 2L)
SCORE_UNITS <- c(RMS = "fraction", poly_absolute = "fraction", poly_marginal = "fraction",
                 CPS = "conditional fraction", CCS = "fraction",
                 breadth = "functions per positive cell", marker_magnitude = "fraction")

SCORE_EXPERIMENTAL <- "CCS"
CCS_NOTE <- "CCS is experimental: not calibrated under donor heterogeneity; see ?cj_scores and vignette('glossary', package = 'cytoJointR')"
score_label <- function(score) ifelse(score %in% SCORE_EXPERIMENTAL, paste0(score, " (experimental)"), score)

CCS_MIN_POLY_CELLS <- 20L
CCS_MAX_CV <- 0.5
CCS_GATE_DEFAULT <- list(min_poly_cells = CCS_MIN_POLY_CELLS, max_cv = CCS_MAX_CV)

# Scalar IPF counterfactual: matches stimulated margins while preserving baseline log-linear dependence.
cj_counterfactual <- function(p_u, p_s, bits, tol = 1e-10, max_iter = 10000L) {
  stopifnot(is.matrix(bits), nrow(bits) == length(p_u),
            length(p_u) == length(p_s), all(p_u > 0), all(p_s > 0),
            all(is.finite(p_u)), all(is.finite(p_s)))
  p_u <- p_u / sum(p_u); p_s <- p_s / sum(p_s)
  target <- drop(crossprod(bits, p_s))
  if (any(target <= 0 | target >= 1)) stop("Target margins must be interior")
  q <- p_u
  for (iter in seq_len(max_iter)) {
    for (j in seq_len(ncol(bits))) {
      plus <- bits[, j] == 1L
      a <- sum(q[plus])
      if (a <= 0 || a >= 1) stop("Baseline support inadequate")
      q[plus] <- q[plus] * target[j] / a
      q[!plus] <- q[!plus] * (1 - target[j]) / (1 - a)
      q <- q / sum(q)
    }
    if (max(abs(drop(crossprod(bits, q)) - target)) < tol) return(q)
  }
  stop("IPF failed to converge")
}

# Deterministic scalar reference algebra for signed scores and exact pattern contributions.
cj_score_reference <- function(p_u, p_s, bits, excess_u = NULL,
                               excess_s = NULL, reference_weights = NULL,
                               reference_scale = NULL) {
  if (!is.matrix(bits) || !is.numeric(bits) || anyNA(bits) ||
      !all(bits %in% 0:1) || ncol(bits) < 1L ||
      nrow(bits) != 2^ncol(bits) || anyDuplicated(as.data.frame(bits)))
    stop("bits must enumerate every exact binary pattern once")
  K <- nrow(bits); J <- ncol(bits)
  for (p in list(p_u, p_s)) {
    if (!is.numeric(p) || length(p) != K || any(!is.finite(p)) ||
        any(p <= 0) || abs(sum(p) - 1) > 1e-10)
      stop("Supply normalized, strictly positive fitted pattern probabilities; no pseudocounts are added")
  }
  if (is.null(colnames(bits))) colnames(bits) <- paste0("marker", seq_len(J))
  if (anyDuplicated(colnames(bits))) stop("Marker names must be unique")
  p_cf <- cj_counterfactual(p_u, p_s, bits)
  degree <- rowSums(bits); positive <- degree >= 1L; poly <- degree >= 2L
  q_u <- sum(p_u[positive]); q_s <- sum(p_s[positive]); dp <- p_s - p_u
  cps <- numeric(K)
  cps[poly] <- p_s[poly] / q_s - p_u[poly] / q_u
  rms <- ifelse(positive, dp, 0)
  ccs <- ifelse(poly, p_s - p_cf, 0)
  poly_absolute <- ifelse(poly, dp, 0)
  poly_marginal <- ifelse(poly, p_cf - p_u, 0)
  breadth <- degree * (p_s / q_s - p_u / q_u)
  pattern_label <- pattern_labels(bits)
  patterns <- data.frame(
    pattern_id = drop(bits %*% 2^(seq_len(J) - 1L)), pattern = pattern_label,
    degree = degree, p_u = p_u, p_s = p_s, p_cf = p_cf,
    net_pattern = dp, RMS = rms, CPS = cps, CCS = ccs,
    poly_absolute = poly_absolute, poly_marginal = poly_marginal,
    coordination_residual = p_s - p_cf, breadth = breadth)
  global <- c(RMS = sum(rms), poly_absolute = sum(poly_absolute),
              poly_marginal = sum(poly_marginal),
              CPS = sum(cps), CCS = sum(ccs), breadth = sum(breadth))
  markers <- data.frame(marker = colnames(bits),
                        magnitude = drop(crossprod(bits, dp)))
  intensity <- NULL
  if (xor(is.null(excess_u), is.null(excess_s)))
    stop("Supply both condition-specific excess matrices")
  if (is.null(excess_u) && !is.null(reference_weights))
    stop("FIS reference weights require both excess matrices")
  if (!is.null(reference_scale) && is.null(reference_weights))
    stop("Standardized FIS requires fixed reference weights")
  if (!is.null(reference_scale)) {
    if (!is.numeric(reference_scale) || length(reference_scale) != J ||
        !identical(names(reference_scale), colnames(bits)) ||
        any(!is.finite(reference_scale)) || any(reference_scale <= 0))
      stop("Reference scales must be finite positive values named in marker order")
  }
  if (!is.null(excess_u)) {
    for (x in list(excess_u, excess_s)) {
      if (!is.matrix(x) || !is.numeric(x) || !identical(dim(x), c(K, J)) ||
          any(!is.finite(x)) || any(x < 0) || any(x[bits == 0] != 0))
        stop("Excess must be finite nonnegative K by J matrices, zero at marker-negative patterns")
    }
    burden_u <- sweep(excess_u, 1L, p_u, `*`)
    burden_s <- sweep(excess_s, 1L, p_s, `*`)
    net <- burden_s - burden_u
    frequency <- sweep((excess_s + excess_u) / 2, 1L, dp, `*`)
    strength <- sweep(excess_s - excess_u, 1L, (p_s + p_u) / 2, `*`)
    markers$burden_u <- colSums(burden_u)
    markers$burden_s <- colSums(burden_s)
    markers$NICR <- colSums(net)
    markers$Poly_NICR <- colSums(net[poly, , drop = FALSE])
    markers$frequency_contribution <- colSums(frequency)
    markers$intensity_contribution <- colSums(strength)
    markers$FIS <- NA_real_
    markers$FIS_standardized <- NA_real_
    fis_contribution <- fis_standardized_contribution <- matrix(NA_real_, K, J)
    if (!is.null(reference_weights)) {
      w <- reference_weights
      if (!is.matrix(w) || !is.numeric(w) || !identical(dim(w), c(K, J)) ||
          any(!is.finite(w)) || any(w < 0) || any(w[bits == 0] != 0) ||
          any(abs(colSums(w) - 1) > 1e-10))
        stop("Fixed FIS weights must be nonnegative K by J, zero for negative states, columns sum to one")
      fis_contribution <- w * (excess_s - excess_u)
      markers$FIS <- colSums(fis_contribution)
      if (!is.null(reference_scale)) {
        fis_standardized_contribution <- sweep(fis_contribution, 2L, reference_scale, `/`)
        markers$FIS_standardized <- colSums(fis_standardized_contribution)
      }
    }
    intensity <- data.frame(
      pattern_id = rep(patterns$pattern_id, times = J),
      pattern = rep(pattern_label, times = J),
      marker = rep(colnames(bits), each = K),
      degree = rep(degree, times = J),
      marker_positive = as.vector(bits) == 1L,
      excess_u = as.vector(excess_u), excess_s = as.vector(excess_s),
      net_burden = as.vector(net),
      frequency_contribution = as.vector(frequency),
      intensity_contribution = as.vector(strength),
      FIS_contribution = as.vector(fis_contribution),
      FIS_standardized_contribution = as.vector(fis_standardized_contribution))
    intensity <- intensity[intensity$marker_positive, , drop = FALSE]
  }
  list(global = global, patterns = patterns, markers = markers,
       intensity = intensity,
       diagnostics = list(q_u = q_u, q_s = q_s,
                          ipf_margin_error = max(abs(crossprod(bits, p_cf - p_s)))))
}

cj_scores_from_probs <- function(p_u, p_s, bits, min_functional = NULL) {
  if (!is.null(min_functional))
    warning("min_functional is deprecated and ignored; inspect q_u/q_s and support diagnostics")
  g <- cj_score_reference(p_u, p_s, bits)$global
  c(magnitude = g[["RMS"]], poly_absolute = g[["poly_absolute"]],
    poly_conditional = g[["CPS"]], coordination = g[["CCS"]],
    breadth = g[["breadth"]])
}

cj_summarize_signed <- function(draws, epsilon, level = 0.95) {
  if (!is.numeric(draws) || !length(draws) || any(!is.finite(draws)))
    stop("Draws must be a nonempty finite numeric vector; resolve missing/failed draws explicitly")
  if (length(epsilon) != 1L || !is.finite(epsilon) || epsilon < 0)
    stop("Supply one prespecified nonnegative epsilon on the score scale")
  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("level must be between zero and one")
  bounds <- stats::quantile(draws, c((1 - level) / 2, (1 + level) / 2), names = FALSE)
  c(estimate = mean(draws), lower = bounds[1], upper = bounds[2],
    epsilon = epsilon,
    p_positive = mean(draws > epsilon),
    p_negative = mean(draws < -epsilon),
    p_negligible = mean(abs(draws) <= epsilon),
    n_draws = length(draws), n_invalid = 0)
}

check_ccs_gate <- function(gate) {
  if (is.null(gate)) return(invisible(gate))
  ok <- is.list(gate) && setequal(names(gate), names(CCS_GATE_DEFAULT)) &&
    all(vapply(gate, function(v) is.numeric(v) && length(v) == 1L && !is.na(v) && v >= 0, NA))
  if (!ok)
    stop("ccs_gate must be NULL or a list with nonnegative numbers `min_poly_cells` and `max_cv`",
         call. = FALSE)
  invisible(gate)
}

ccs_gate_table <- function(x, d, gate) {
  if (is.null(gate)) return(NULL)
  ct <- d$contrasts
  u_row <- match(ct$control_sample_id, d$samples$sample_id)
  s_row <- match(ct$stim_sample_id, d$samples$sample_id)
  poly <- rowSums(d$bits) >= 2L
  out <- data.frame(contrast_id = ct$contrast_id, status = NA_character_, reason = NA_character_)
  if (!inherits(x, "cj_fit")) {
    out$status[!is.na(u_row)] <- "support_unknown"
    out$reason[!is.na(u_row)] <- "polyfunctional cell counts need a cj_fit; cj_draws has no counts"
    return(out)
  }
  cells <- rowSums(x$data$counts[d$samples$sample_id, poly, drop = FALSE])
  for (i in which(!is.na(u_row))) {
    mass <- rowSums(matrix(d$p[, u_row[i], poly], dim(d$p)[1L]))
    cv <- stats::sd(mass) / mean(mass)
    why <- c(
      if (cells[[u_row[i]]] < gate$min_poly_cells)
        sprintf("control polyfunctional cells %d < %g", cells[[u_row[i]]], gate$min_poly_cells),
      if (cells[[s_row[i]]] < gate$min_poly_cells)
        sprintf("stimulated polyfunctional cells %d < %g", cells[[s_row[i]]], gate$min_poly_cells),
      if (is.na(cv) || cv > gate$max_cv)
        sprintf("control polyfunctional mass CV %.2g > %g", cv, gate$max_cv))
    if (length(why)) {
      out$status[i] <- "not_estimable"
      out$reason[i] <- paste(why, collapse = "; ")
    }
  }
  out
}

apply_ccs_gate <- function(out, tab, value_cols) {
  out$reason <- NA_character_
  if (is.null(tab)) return(out)
  i <- match(out$contrast_id, tab$contrast_id)
  hit <- out$score == "CCS" & !is.na(tab$status[i])
  out$status[hit] <- tab$status[i][hit]
  out$reason[hit] <- tab$reason[i][hit]
  v <- intersect(value_cols, names(out))
  out[hit, v] <- NA_real_
  out
}

as_draws <- function(x) {
  if (inherits(x, "cj_fit")) return(x$draws)
  if (inherits(x, "cj_draws")) return(x)
  stop("x must be a cj_draws or a cj_fit", call. = FALSE)
}

split_score_col <- function(cn) {
  has_marker <- grepl(":", cn, fixed = TRUE)
  list(score = sub(":.*$", "", cn),
       marker = ifelse(has_marker, sub("^[^:]*:", "", cn), NA_character_))
}

check_epsilon <- function(epsilon, needed) {
  if (!is.numeric(epsilon) || is.null(names(epsilon)))
    stop("epsilon must be a named numeric vector, one entry per score: ",
         paste(needed, collapse = ", "), call. = FALSE)
  absent <- setdiff(needed, names(epsilon))
  if (length(absent))
    stop("epsilon lacks: ", paste(absent, collapse = ", "), call. = FALSE)
  if (any(!is.finite(epsilon[needed]) | epsilon[needed] < 0))
    stop("epsilon must be finite and nonnegative", call. = FALSE)
  epsilon
}

# Vectorised IPF over all draws of one contrast.
ipf_draws <- function(Pu, Ps, bits, tol = 1e-10, max_iter = 10000L) {
  nd <- nrow(Pu); J <- ncol(bits)
  target <- Ps %*% bits
  ok <- rowSums(!(is.finite(Pu) & Pu > 0) | !(is.finite(Ps) & Ps > 0)) == 0L
  ok <- ok & rowSums(!(target > 0 & target < 1)) == 0L
  Q <- Pu
  act <- which(ok)
  for (iter in seq_len(max_iter)) {
    if (!length(act)) break
    Qa <- Q[act, , drop = FALSE]; ta <- target[act, , drop = FALSE]
    bad <- rep(FALSE, length(act))
    for (j in seq_len(J)) {
      plus <- bits[, j] == 1L
      a <- rowSums(Qa[, plus, drop = FALSE])
      bad <- bad | !(a > 0 & a < 1)
      a[bad] <- 0.5
      Qa[, plus] <- Qa[, plus] * ta[, j] / a
      Qa[, !plus] <- Qa[, !plus] * (1 - ta[, j]) / (1 - a)
      Qa <- Qa / rowSums(Qa)
    }
    bad <- bad | rowSums(!is.finite(Qa)) > 0L
    done <- !bad & rowSums(abs(Qa %*% bits - ta) >= tol) == 0L
    Q[act, ] <- Qa
    ok[act[bad]] <- FALSE
    act <- act[!bad & !done]
  }
  ok[act] <- FALSE
  list(Q = Q, ok = ok)
}

score_contrast <- function(Pu, Ps, bits, keep_patterns = FALSE) {
  Pu <- Pu / rowSums(Pu); Ps <- Ps / rowSums(Ps)
  ipf <- ipf_draws(Pu, Ps, bits)
  deg <- rowSums(bits); pos <- deg >= 1L; poly <- deg >= 2L
  dp <- Ps - Pu
  q_u <- rowSums(Pu[, pos, drop = FALSE]); q_s <- rowSums(Ps[, pos, drop = FALSE])
  cps <- Ps / q_s - Pu / q_u
  ccs <- Ps - ipf$Q
  sub <- function(M, keep) rowSums(M[, keep, drop = FALSE])
  G <- cbind(RMS = sub(dp, pos), poly_absolute = sub(dp, poly),
             poly_marginal = sub(ipf$Q - Pu, poly), CPS = sub(cps, poly),
             CCS = sub(ccs, poly), breadth = rowSums(sweep(cps, 2L, deg, `*`)),
             dp %*% bits)
  colnames(G)[-(1:6)] <- paste0("marker_magnitude:", colnames(bits))
  G[!ipf$ok, ] <- NA_real_
  status <- ifelse(ipf$ok, "ok", "ipf_failed")
  status[ipf$ok & rowSums(!is.finite(G)) > 0L] <- "score_failed"
  contrib <- NULL
  if (keep_patterns) {
    mask <- function(M, keep) { M[, !keep] <- 0; M }
    contrib <- array(NA_real_, c(nrow(Pu), nrow(bits), 3L),
                     dimnames = list(NULL, pattern_labels(bits), CONTRIBUTION_SCORES))
    contrib[, , "RMS"] <- mask(dp, pos)
    contrib[, , "CPS"] <- mask(cps, poly)
    contrib[, , "CCS"] <- mask(ccs, poly)
    contrib[!ipf$ok, , ] <- NA_real_
  }
  list(G = G, status = status, contrib = contrib)
}

.engine_cache <- new.env(parent = emptyenv())

score_engine <- function(d, keep_patterns = FALSE) {
  hit <- .engine_cache$val
  same <- !is.null(hit) && identical(hit$p, d$p) && identical(hit$bits, d$bits) &&
    identical(hit$contrasts, d$contrasts) && identical(hit$samples, d$samples)
  if (same && (hit$keep || !keep_patterns)) return(hit$eng)
  eng <- compute_engine(d, keep_patterns)
  assign("val", list(p = d$p, bits = d$bits, contrasts = d$contrasts,
                     samples = d$samples, keep = keep_patterns, eng = eng),
         envir = .engine_cache)
  eng
}

compute_engine <- function(d, keep_patterns) {
  p <- d$p
  ct <- d$contrasts
  s_row <- match(ct$stim_sample_id, d$samples$sample_id)
  u_row <- match(ct$control_sample_id, d$samples$sample_id)
  cols <- c(GLOBAL_SCORES, paste0("marker_magnitude:", d$markers))
  out <- lapply(seq_len(nrow(ct)), function(i) {
    if (is.na(u_row[i])) return(list(available = FALSE, cols = cols))
    r <- score_contrast(matrix(p[, u_row[i], ], dim(p)[1L]),
                        matrix(p[, s_row[i], ], dim(p)[1L]), d$bits, keep_patterns)
    colnames(r$G) <- cols
    c(list(available = TRUE, cols = cols), r)
  })
  names(out) <- ct$contrast_id
  out
}

contrast_keys <- function(ct) {
  ct[, c("contrast_id", "donor_id", "visit", "parent_population", "stimulation")]
}

cj_score_draws <- function(x, ccs_gate = CCS_GATE_DEFAULT) {
  check_ccs_gate(ccs_gate)
  d <- as_draws(x)
  eng <- score_engine(d)
  nd <- dim(d$p)[1]
  out <- do.call(rbind, lapply(names(eng), function(id) {
    e <- eng[[id]]
    sc <- split_score_col(e$cols)
    n <- length(e$cols)
    data.frame(
      draw_id = rep(seq_len(nd), times = n), contrast_id = id,
      score = rep(sc$score, each = nd), marker = rep(sc$marker, each = nd),
      value = if (e$available) as.vector(e$G) else NA_real_,
      status = if (e$available) rep(e$status, times = n) else "unavailable")
  }))
  out$experimental <- out$score %in% SCORE_EXPERIMENTAL
  apply_ccs_gate(out, ccs_gate_table(x, d, ccs_gate), "value")
}

summarise_columns <- function(cols, G, bad, eps, level, max_failure) {
  sc <- split_score_col(cols)
  na_row <- c(estimate = NA, lower = NA, upper = NA, epsilon = NA, p_positive = NA,
              p_negative = NA, p_negligible = NA)
  rows <- lapply(seq_along(cols), function(j) {
    if (is.null(G))
      return(c(na_row, n_draws = NA, n_failed = NA, failure_fraction = NA))
    nd <- length(bad); nf <- sum(bad)
    s <- if (nf / nd > max_failure) na_row else
      cj_summarize_signed(G[!bad, j], eps[[j]], level)[names(na_row)]
    c(s, n_draws = nd, n_failed = nf, failure_fraction = nf / nd)
  })
  m <- do.call(rbind, rows)
  status <- if (is.null(G)) "unavailable" else
    if (mean(bad) > max_failure) "failure_tolerance_exceeded" else
    if (any(bad)) "ok_with_failed_draws" else "ok"
  data.frame(score = sc$score, marker = sc$marker, as.data.frame(m, row.names = NULL),
             level = level, status = status, units = unname(SCORE_UNITS[sc$score]))
}

cj_scores_global <- function(x, epsilon, level = 0.9, max_failure = 0.01, ccs_gate = CCS_GATE_DEFAULT) {
  check_ccs_gate(ccs_gate)
  d <- as_draws(x)
  check_epsilon(epsilon, c(GLOBAL_SCORES, "marker_magnitude"))
  eng <- score_engine(d)
  keys <- contrast_keys(d$contrasts)
  out <- do.call(rbind, lapply(seq_along(eng), function(i) {
    e <- eng[[i]]
    bad <- if (e$available) e$status != "ok"
    cbind(keys[i, ], summarise_columns(e$cols, e$G, bad, epsilon[split_score_col(e$cols)$score], level,
                      max_failure),
          row.names = NULL)
  }))
  out$experimental <- out$score %in% SCORE_EXPERIMENTAL
  if (any(out$experimental)) message(CCS_NOTE)
  out <- apply_ccs_gate(out, ccs_gate_table(x, d, ccs_gate),
                        c("estimate", "lower", "upper", "p_positive", "p_negative", "p_negligible"))
  class(out) <- c("cj_scores", "data.frame")
  out
}

cj_scores_markers <- function(x, epsilon, level = 0.9, max_failure = 0.01) {
  if (length(epsilon) != 1L) stop("epsilon must be one number", call. = FALSE)
  d <- as_draws(x)
  eng <- score_engine(d)
  keys <- contrast_keys(d$contrasts)
  eps <- c(marker_magnitude = unname(epsilon))
  check_epsilon(eps, "marker_magnitude")
  out <- do.call(rbind, lapply(seq_along(eng), function(i) {
    e <- eng[[i]]
    j <- startsWith(e$cols, "marker_magnitude:")
    bad <- if (e$available) e$status != "ok"
    cbind(keys[i, ], summarise_columns(e$cols[j], if (e$available) e$G[, j, drop = FALSE],
                                       bad, rep(eps[[1]], sum(j)), level, max_failure), row.names = NULL)
  }))
  out$overlapping <- TRUE
  out
}

cj_scores_patterns <- function(x, score = c("RMS", "CPS", "CCS"), epsilon, level = 0.9,
                               max_failure = 0.01, ccs_gate = CCS_GATE_DEFAULT) {
  score <- match.arg(score, several.ok = TRUE)
  check_epsilon(epsilon, score)
  check_ccs_gate(ccs_gate)
  d <- as_draws(x)
  eng <- score_engine(d, keep_patterns = TRUE)
  keys <- contrast_keys(d$contrasts)
  labels <- pattern_labels(d$bits)
  degree <- rowSums(d$bits)
  s_row <- match(d$contrasts$stim_sample_id, d$samples$sample_id)
  u_row <- match(d$contrasts$control_sample_id, d$samples$sample_id)
  out <- list()
  for (i in seq_along(eng)) for (sc in score) {
    e <- eng[[i]]
    k <- which(degree >= CONTRIBUTION_MIN_DEGREE[[sc]])
    cols <- labels[k]
    G <- if (e$available) matrix(e$contrib[, k, sc], dim(e$contrib)[1L])
    cell <- summarise_columns(cols, G, if (e$available) e$status != "ok",
                             rep(epsilon[[sc]], length(cols)), level, max_failure)
    cell$score <- sc
    cell$units <- SCORE_UNITS[[sc]]
    cell$marker <- NULL
    cell$pattern <- cols
    cell$degree <- degree[k]
    if (e$available) {
      cell$p_U_mean <- unname(colMeans(matrix(d$p[, u_row[i], k], dim(d$p)[1])))
      cell$p_S_mean <- unname(colMeans(matrix(d$p[, s_row[i], k], dim(d$p)[1])))
      if (inherits(x, "cj_fit")) {
        cn <- x$data$counts
        cell$n_U <- unname(cn[u_row[i], k]); cell$n_S <- unname(cn[s_row[i], k])
        cell$N_U <- d$samples$N[u_row[i]]; cell$N_S <- d$samples$N[s_row[i]]
      }
    }
    out[[length(out) + 1L]] <- cbind(keys[i, ], cell, row.names = NULL)
  }
  out <- do.call(rbind, lapply(out, function(o) {
    for (m in c("p_U_mean", "p_S_mean", "n_U", "n_S", "N_U", "N_S"))
      if (!m %in% names(o)) o[[m]] <- NA_real_
    o
  }))
  if (!inherits(x, "cj_fit")) out[c("n_U", "n_S", "N_U", "N_S")] <- NULL
  out$experimental <- out$score %in% SCORE_EXPERIMENTAL
  out <- apply_ccs_gate(out, if ("CCS" %in% score) ccs_gate_table(x, d, ccs_gate),
                        c("estimate", "lower", "upper", "p_positive", "p_negative", "p_negligible"))
  out <- out[order(out$contrast_id, out$score, out$degree, out$pattern), ]
  class(out) <- c("cj_scores", "data.frame")
  out
}

# Score plots (invoked via plot.cj_scores()).
pattern_order <- function(p) {
  u <- unique(p[, c("pattern", "degree")])
  u$pattern[order(u$degree, u$pattern)]
}

cj_plot_forest <- function(scores, score = c("RMS", "poly_absolute", "CPS", "CCS")) {
  s <- scores[scores$score %in% score, ]
  s$panel <- ifelse(is.na(s$marker), score_label(s$score), paste0(s$score, ": ", s$marker))
  n_na <- length(unique(s$contrast_id[s$status == "unavailable"]))
  n_fail <- length(unique(s$contrast_id[s$status == "failure_tolerance_exceeded"]))
  n_gate <- length(unique(s$contrast_id[s$status %in% c("not_estimable", "support_unknown")]))
  s <- s[!s$status %in% c("unavailable", "failure_tolerance_exceeded", "not_estimable", "support_unknown") &
           !is.na(s$estimate), ]
  ggplot2::ggplot(s, ggplot2::aes(x = .data$estimate, y = .data$contrast_id)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey40") +
    ggplot2::geom_vline(ggplot2::aes(xintercept = .data$epsilon), linetype = "dashed",
                        colour = "grey60") +
    ggplot2::geom_vline(ggplot2::aes(xintercept = -.data$epsilon), linetype = "dashed",
                        colour = "grey60") +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$lower, xmax = .data$upper),
                           orientation = "y", width = 0.25) +
    ggplot2::geom_point() +
    ggplot2::facet_wrap(~ panel, scales = "free_x") +
    ggplot2::labs(x = "net score (posterior mean and credible interval)", y = NULL,
                  caption = paste0("Not shown: unavailable (no control sample) ", n_na,
                                   "; failed-draw tolerance exceeded ", n_fail,
                                   if (n_gate) paste0("; CCS withheld by the support gate ", n_gate)))
}

pattern_plot_data <- function(patterns, score) {
  if (length(unique(patterns$score)) > 1L && is.null(score))
    stop("patterns holds several scores; set score", call. = FALSE)
  if (!is.null(score)) patterns <- patterns[patterns$score == score, ]
  patterns <- patterns[patterns$status != "unavailable", ]
  patterns$pattern <- factor(patterns$pattern, levels = rev(pattern_order(patterns)))
  patterns
}

plot_score_title <- function(pd) {
  if (any(pd$score %in% SCORE_EXPERIMENTAL)) paste(unique(score_label(pd$score)), collapse = ", ")
}

cj_plot_response_heatmap <- function(patterns, value = c("p_positive", "estimate"), score = NULL) {
  value <- match.arg(value)
  pd <- pattern_plot_data(patterns, score)
  g <- ggplot2::ggplot(pd, ggplot2::aes(x = .data$donor_id, y = .data$pattern,
                                        fill = .data[[value]])) +
    ggplot2::geom_tile() +
    ggplot2::facet_grid(~ stimulation + visit, scales = "free_x", space = "free_x") +
    ggplot2::labs(x = "donor", y = NULL, title = plot_score_title(pd))
  if (value == "p_positive")
    return(g + ggplot2::scale_fill_viridis_c(limits = c(0, 1), name = "P(contribution > epsilon)"))
  m <- max(abs(pd$estimate), na.rm = TRUE)
  g + ggplot2::scale_fill_gradient2(limits = c(-m, m), name = "posterior mean")
}
