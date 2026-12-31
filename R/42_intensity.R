# Descriptive fluorescence-aware scores (NICR, Poly-NICR, FIS, frequency/intensity
# decomposition, and experimental intensity-weighted FS/PFS) with cell-level bootstrap.

FLUOR_SCORES <- c("nicr", "poly_nicr", "fis", "iw_fs", "iw_pfs", "nicr_freq", "nicr_int")

fis_weights <- function(n_pool, bits, reference) {
  J <- ncol(bits)
  if (is.matrix(reference)) return(reference)
  w <- matrix(0, nrow(bits), J, dimnames = list(NULL, colnames(bits)))
  for (j in seq_len(J)) {
    pos <- bits[, j] == 1L
    w[, j] <- if (reference == "single") as.numeric(pos & rowSums(bits) == 1L) else
      ifelse(pos, n_pool, 0)
    if (sum(w[, j]) > 0) w[, j] <- w[, j] / sum(w[, j])
  }
  w
}

fluor_contrast <- function(nS, sxS, nU, sxU, bits, w, fis_min_n) {
  K <- nrow(bits); J <- ncol(bits)
  d <- rowSums(bits)
  NS <- sum(nS); NU <- sum(nU)
  out <- data.frame(marker = colnames(bits), n_stim = NS, n_ctrl = NU, b_stim = NA_real_,
                    b_ctrl = NA_real_, nicr = NA_real_, poly_b_stim = NA_real_,
                    poly_b_ctrl = NA_real_, poly_nicr = NA_real_, nicr_freq = NA_real_,
                    nicr_int = NA_real_, nicr_unmatched = NA_real_, fis = NA_real_,
                    fis_reason = NA_character_, iw_fs = NA_real_, iw_pfs = NA_real_,
                    stringsAsFactors = FALSE)
  if (NS == 0 || NU == 0) {
    out$fis_reason <- "no events in a sample"
    return(out)
  }
  pS <- nS / NS; pU <- nU / NU
  wp <- ifelse(d == 0L, 0, poly_pfs_weights(d, J))
  for (j in seq_len(J)) {
    pos <- bits[, j] == 1L
    poly <- pos & d >= 2L
    bS <- sxS[, j] / NS
    bU <- sxU[, j] / NU
    dB <- bS - bU
    out$b_stim[j] <- sum(bS[pos]); out$b_ctrl[j] <- sum(bU[pos])
    out$nicr[j] <- sum(dB[pos])
    out$poly_b_stim[j] <- sum(bS[poly]); out$poly_b_ctrl[j] <- sum(bU[poly])
    out$poly_nicr[j] <- sum(dB[poly])
    both <- pos & nS > 0 & nU > 0
    IS <- ifelse(nS > 0, sxS[, j] / pmax(nS, 1), 0)
    IU <- ifelse(nU > 0, sxU[, j] / pmax(nU, 1), 0)
    out$nicr_freq[j] <- sum(((pS - pU) * (IS + IU) / 2)[both])
    out$nicr_int[j] <- sum(((IS - IU) * (pS + pU) / 2)[both])
    out$nicr_unmatched[j] <- sum(dB[pos & !both])
    out$iw_fs[j] <- sum(dB[pos]) / (2^J - 1)
    out$iw_pfs[j] <- sum((dB * wp)[pos])
    use <- w[, j] > 0
    if (!any(use)) {
      out$fis_reason[j] <- "no reference pattern"
    } else if (any(nS[use] < fis_min_n | nU[use] < fis_min_n)) {
      lack <- which(use & (nS < fis_min_n | nU < fis_min_n))
      out$fis_reason[j] <- paste0("fewer than ", fis_min_n, " events in: ",
                                  paste(utils::head(rownames(sxS)[lack], 3), collapse = "; "))
    } else out$fis[j] <- sum(w[use, j] * (IS - IU)[use])
  }
  out
}

boot_stats <- function(rows, code, Xt, K) {
  i <- rows[sample.int(length(rows), replace = TRUE)]
  n <- tabulate(code[i], nbins = K)
  sx <- matrix(0, K, ncol(Xt))
  rs <- rowsum(Xt[i, , drop = FALSE], code[i], reorder = TRUE)
  sx[as.integer(rownames(rs)), ] <- rs
  list(n = n, sx = sx)
}

cj_scores_intensity <- function(x, n_boot = 0L, level = 0.9, seed = NULL,
                                reference = "pooled", fis_min_n = 1L) {
  if (!inherits(x, "cj_data") || is.null(x$intensity))
    stop("x must come from cj_data() on cells; counts alone carry no fluorescence", call. = FALSE)
  if (!is.matrix(reference) && !reference %in% c("pooled", "single"))
    stop("reference must be \"pooled\", \"single\" or a pattern-by-marker matrix", call. = FALSE)
  if (n_boot > 0 && is.null(x$events))
    stop("the bootstrap needs events; build x with cj_data(..., keep_events = TRUE)", call. = FALSE)
  ct <- x$contrasts
  none <- is.na(ct$control_sample_id)
  excluded <- ct[none, c("contrast_id", "donor_id", "visit", "parent_population", "stimulation")]
  if (nrow(excluded)) {
    message(nrow(excluded), " contrast(s) without a control sample omitted: ",
            paste(utils::head(excluded$contrast_id, 5), collapse = ", "),
            if (nrow(excluded) > 5) ", ...")
    excluded$reason <- "no control sample"
  }
  ct <- ct[!none, , drop = FALSE]
  if (!nrow(ct)) stop("no contrast has a control sample", call. = FALSE)
  bits <- x$bits; K <- nrow(bits); J <- ncol(bits)
  iS <- match(ct$stim_sample_id, x$samples$sample_id)
  iU <- match(ct$control_sample_id, x$samples$sample_id)

  grp <- paste(ct$stimulation, ct$parent_population, sep = "\r")
  W <- lapply(split(seq_len(nrow(ct)), grp), function(r)
    fis_weights(colSums(x$counts[unique(c(iS[r], iU[r])), , drop = FALSE]), bits, reference))
  gw <- function(r) W[[grp[r]]]

  slice <- function(a, i) matrix(a[i, , ], K, J, dimnames = dimnames(a)[2:3])
  one <- function(nmat, sxarr) {
    do.call(rbind, lapply(seq_len(nrow(ct)), function(r)
      fluor_contrast(nmat[iS[r], ], slice(sxarr, iS[r]), nmat[iU[r], ], slice(sxarr, iU[r]),
                     bits, gw(r), fis_min_n)))
  }
  est <- one(x$counts, x$intensity$sx)
  key <- ct[rep(seq_len(nrow(ct)), each = J),
            c("contrast_id", "donor_id", "visit", "parent_population", "stimulation")]
  est <- cbind(key, est, row.names = NULL)

  if (n_boot > 0) {
    ev <- x$events
    code <- drop((x$events$X > rep(x$intensity$thresholds, each = nrow(ev$X))) %*% 2^(seq_len(J) - 1L)) + 1L
    Xt <- sweep(ev$X, 2L, x$intensity$thresholds)
    rows <- split(seq_along(ev$sample), factor(ev$sample, levels = seq_len(nrow(x$samples))))
    used <- sort(unique(c(iS, iU)))
    run <- function() {
      draws <- array(NA_real_, c(n_boot, nrow(est), length(FLUOR_SCORES)),
                     dimnames = list(NULL, NULL, FLUOR_SCORES))
      for (b in seq_len(n_boot)) {
        nmat <- x$counts; nmat[] <- 0L
        sxarr <- x$intensity$sx; sxarr[] <- 0
        for (i in used) if (length(rows[[i]])) {
          st <- boot_stats(rows[[i]], code, Xt, K)
          nmat[i, ] <- st$n; sxarr[i, , ] <- st$sx
        }
        r <- one(nmat, sxarr)
        for (s in FLUOR_SCORES) draws[b, , s] <- r[[s]]
      }
      draws
    }
    draws <- if (is.null(seed)) run() else withr_seed(seed, run())
    a <- (1 - level) / 2
    for (s in FLUOR_SCORES) {
      q <- apply(draws[, , s, drop = FALSE], 2L, function(v)
        if (all(is.na(v))) c(NA_real_, NA_real_) else stats::quantile(v, c(a, 1 - a), na.rm = TRUE, names = FALSE))
      est[[paste0(s, "_lo")]] <- q[1, ]
      est[[paste0(s, "_hi")]] <- q[2, ]
    }
  }
  attr(est, "excluded") <- excluded
  est
}
