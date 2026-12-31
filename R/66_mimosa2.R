# Native MIT MIMOSA2 model: baseline-adjusted positivity calls per cell subset.
# Extends the Beta-Binomial mixture of Finak et al. (2014) to paired baseline
# and follow-up visits (four samples per donor: s1, u1, s0, u0).

MIMOSA2_SAMPLES <- c("s1", "u1", "s0", "u0")
MIMOSA2_LABELS <- c("R1", "R2", "R3", "R4", "NR1", "NR2", "NR3", "NSR1", "NSR2", "NSR3", "NSR4")

# Each component: list of (level, pooled sample names) terms.
# R1, R4: boosted pre-existing; R2: de novo; R3: control-drop (s1/s0 equal, u0 > u1);
# NSR4: stable pre-existing; NR2: waned pre-existing; NR1/NR3: non-responder.
MIMOSA2_COMPONENTS <- list(
  R1 = list(list(1, "s1"), list(2, "s0"), list(3, "u1"), list(4, "u0")),
  R2 = list(list(1, "s1"), list(3, "u1"), list(4, c("s0", "u0"))),
  R3 = list(list(1, c("s1", "s0")), list(3, "u0"), list(4, "u1")),
  R4 = list(list(1, "s1"), list(2, "s0"), list(4, c("u1", "u0"))),
  NR1 = list(list(3, c("s1", "u1")), list(4, c("s0", "u0"))),
  NR2 = list(list(3, c("s1", "u1")), list(2, "s0"), list(4, "u0")),
  NR3 = list(list(4, c("s1", "u1", "s0", "u0"))),
  NSR1 = list(list(1, c("u1", "u0")), list(4, c("s1", "s0"))),
  NSR2 = list(list(1, "u1"), list(4, c("s1", "s0", "u0"))),
  NSR3 = list(list(1, "u0"), list(4, c("s1", "u1", "s0"))),
  NSR4 = list(list(2, c("s1", "s0")), list(4, c("u1", "u0")))
)

# Beta-binomial log-likelihood term (omitting the cancelling binomial coefficient).
# A missing sample with N = 0 contributes 0 (marginalised out).
mimosa2_bb <- function(n, N, mu, phi) {
  a <- mu * phi
  b <- (1 - mu) * phi
  out <- lgamma(a + n) + lgamma(b + N - n) - lgamma(a + b + N) -
    (lgamma(a) + lgamma(b) - lgamma(a + b))
  ifelse(N == 0, 0, out)
}

# Donors x 11 matrix of component log-likelihoods (before one-sided masking).
mimosa2_component_loglik <- function(theta, n, N) {
  if (!is.list(theta)) theta <- mimosa2_unpack(theta)
  n <- as.matrix(n)
  N <- as.matrix(N)
  out <- matrix(0, nrow(n), length(MIMOSA2_COMPONENTS),
                dimnames = list(rownames(n), MIMOSA2_LABELS))
  for (k in seq_along(MIMOSA2_COMPONENTS)) {
    for (term in MIMOSA2_COMPONENTS[[k]]) {
      s <- term[[2]]
      lev <- term[[1]]
      out[, k] <- out[, k] + mimosa2_bb(
        rowSums(n[, s, drop = FALSE]), rowSums(N[, s, drop = FALSE]),
        theta$mu[lev], exp(theta$log_precision[lev])
      )
    }
  }
  out
}

# Monotone parametrisation: logit(mu4) = a, logit(mu_k) = logit(mu_{k+1}) + exp(b_k);
# log precision nu_k = exp(c_k) > 0, capped at 20.
mimosa2_unpack <- function(par) {
  lm <- numeric(4)
  lm[4] <- par[1]
  for (k in 3:1) lm[k] <- lm[k + 1] + exp(par[1 + k])
  list(mu = stats::plogis(lm), log_precision = pmin(exp(par[5:8]), 20))
}

mimosa2_pack <- function(mu, nu) {
  lm <- stats::qlogis(mu)
  c(lm[4], log(pmax(lm[1:3] - lm[2:4], 1e-3)), log(nu))
}

mimosa2_log_prior <- function(theta) {
  mu <- theta$mu
  contrasts <- c(mu[1] - mu[3] - mu[2] + mu[4], mu[1] - mu[3], mu[2] - mu[4],
                 mu[1] - mu[2], mu[3] - mu[4])
  sum(stats::dgamma(theta$log_precision, shape = 11 / 4, rate = 1 / 2, log = TRUE)) +
    sum(stats::dnorm(contrasts, mean = 1e-4, sd = 5e-4, log = TRUE))
}

# Control proportions with a missing control (N = 0) substituted by the donor's other control.
mimosa2_controls <- function(n, N) {
  p <- n / pmax(N, 1)
  miss1 <- N[, "u1"] == 0
  miss0 <- N[, "u0"] == 0
  list(u1 = ifelse(miss1 & !miss0, p[, "u0"], p[, "u1"]),
       u0 = ifelse(miss0 & !miss1, p[, "u1"], p[, "u0"]))
}

mimosa2_delta <- function(n, N) {
  p <- n / pmax(N, 1)
  u <- mimosa2_controls(n, N)
  unname(p[, "s1"] - u$u1 - p[, "s0"] + u$u0)
}

# Newton et al. (2004) q-value: running mean of 1 - P(response) ordered by decreasing P.
mimosa2_qvalue <- function(p) {
  if (!all(is.finite(p))) return(rep(NA_real_, length(p)))
  o <- order(p, decreasing = TRUE)
  ps <- p[o]
  cm <- cumsum(1 - ps) / seq_along(ps)
  q <- cm[length(ps) - match(ps, rev(ps)) + 1L]
  out <- numeric(length(p))
  out[o] <- q
  names(out) <- names(p)
  out
}

mimosa2_init <- function(n, N) {
  p <- n / pmax(N, 1)
  u <- mimosa2_controls(n, N)
  resp <- mimosa2_delta(n, N) > 0 & p[, "s1"] > u$u1
  z <- matrix(0, nrow(n), 11L, dimnames = list(rownames(n), MIMOSA2_LABELS))
  z[resp, 1:4] <- 1 / 4
  z[!resp, 5:11] <- 1 / 7
  pool <- function(col, rows) if (!any(rows)) 0 else sum(n[rows, col]) / max(sum(N[rows, col]), 1)
  rr <- if (any(resp)) resp else rep(TRUE, nrow(n))
  mu <- sort(pmin(pmax(c(pool("s1", rr), pool("s0", rr), pool("u1", N[, "u1"] > 0),
                         pool("u0", N[, "u0"] > 0)), 1e-6), 1 - 1e-6), decreasing = TRUE)
  list(z = z, mu = mu)
}

# EM to the posterior mode. A donor with negative delta cannot be a responder (hard one-sided rule).
mimosa2_fit <- function(n, N, tol = 1e-5, maxit = 100L) {
  n <- as.matrix(n)
  N <- as.matrix(N)
  stopifnot(identical(colnames(n), MIMOSA2_SAMPLES), identical(colnames(N), MIMOSA2_SAMPLES))
  init <- mimosa2_init(n, N)
  z <- init$z
  par <- mimosa2_pack(init$mu, rep(3.5, 4))
  neg <- mimosa2_delta(n, N) < 0
  masked <- function(ll) {
    ll[neg, 1:4] <- -Inf
    ll
  }
  neg_post <- function(par, z) {
    theta <- mimosa2_unpack(par)
    v <- -(sum(z * mimosa2_component_loglik(theta, n, N)) + mimosa2_log_prior(theta))
    if (is.finite(v)) v else 1e10
  }
  observed <- function(par, pi) {
    theta <- mimosa2_unpack(par)
    lp <- sweep(masked(mimosa2_component_loglik(theta, n, N)), 2, log(pi), "+")
    m <- apply(lp, 1, max)
    sum(m + log(rowSums(exp(lp - m)))) + mimosa2_log_prior(theta)
  }
  pi <- colMeans(z)
  obj <- -Inf
  converged <- FALSE
  it <- 0L
  while (it < maxit) {
    it <- it + 1L
    par <- stats::optim(par, neg_post, z = z, method = "BFGS", control = list(maxit = 100))$par
    lp <- sweep(masked(mimosa2_component_loglik(mimosa2_unpack(par), n, N)), 2, log(pi), "+")
    m <- apply(lp, 1, max)
    z <- exp(lp - m)
    z <- z / rowSums(z)
    pi <- colMeans(z)
    new <- observed(par, pi)
    if (is.finite(obj) && abs(new - obj) < tol * abs(obj)) {
      obj <- new
      converged <- TRUE
      break
    }
    obj <- new
  }
  theta <- mimosa2_unpack(par)
  p_response <- unname(rowSums(z[, 1:4, drop = FALSE]))
  names(p_response) <- rownames(n)
  structure(list(z = z, pi = stats::setNames(pi, MIMOSA2_LABELS), mu = theta$mu,
                 log_precision = theta$log_precision, p_response = p_response,
                 q = mimosa2_qvalue(p_response), converged = converged, iterations = it,
                 objective = obj),
            class = "cj_mimosa2_fit")
}

#' @export
print.cj_mimosa2_fit <- function(x, ...) {
  cat("cj_mimosa2_fit:", nrow(x$z), "donors,", if (x$converged) "converged" else "not converged",
      "after", x$iterations, "iteration(s)\n")
  invisible(x)
}

#' Baseline-adjusted positivity calls with a native MIMOSA2 model
#'
#' Native MIT implementation of the 11-component baseline-adjusted Beta-Binomial
#' mixture model extending Finak et al. (2014). One fit covers one stimulation,
#' parent population and follow-up visit, comparing each donor's follow-up
#' stimulated/control samples (`s1`, `u1`) against baseline (`s0`, `u0`) to ask
#' whether the antigen-specific response **rose above baseline**.
#'
#' @details
#' **Interpreting baseline-adjusted scores under pre-existing immunity.**
#' `mimosa2_FS`, `mimosa2_PFS`, and `mimosa2_response` measure **incremental
#' gain above baseline**, not total current immunity. A donor with strong,
#' stable pre-existing immunity (`s1` and `s0` both elevated above `u1`, `u0`)
#' falls into component `NSR4` and gets `mimosa2_FS` / `mimosa2_PFS` near 0.
#' Use follow-up [cj_call_poly()] or [cj_scores()] when the question is *total
#' current immunity* (e.g., correlates of protection), [cj_visit_change()] for
#' two-sided signed boost/waning deltas with credible intervals, and
#' [cj_report()] (`type = "baseline"`) or the component-posterior columns below
#' to separate stable pre-existing, waned, boosted, and de novo responses:
#' * `mimosa2_p_boosted`: posterior probability of components `R1 + R4` (boost
#'   over elevated baseline).
#' * `mimosa2_p_denovo`: posterior probability of component `R2` (new response
#'   above naive baseline).
#' * `mimosa2_p_control_drop`: posterior probability of component `R3` (positive
#'   contrast driven by `s1 == s0` with lower follow-up control `u1 < u0`;
#'   inspect if high).
#' * `mimosa2_p_preexisting`: posterior probability of component `NSR4` (stable
#'   unboosted pre-existing immunity).
#' * `mimosa2_p_waned`: posterior probability of component `NR2` (elevated at
#'   baseline `s0`, returned to background at follow-up).
#'
#' In every fit, `mimosa2_p_boosted + mimosa2_p_denovo + mimosa2_p_control_drop`
#' equals `mimosa2_p_response` (in `positive = "all"` mode, taken from the
#' donor's peak-response subset `mimosa2_top_subset`; `mimosa2_p_preexisting`
#' and `mimosa2_p_waned` report the maximum across fitted subsets, with exact
#' per-subset posteriors in `$subsets`).
#'
#' **Subset mode.** `positive = "all"` (default) fits every non-null Boolean
#' pattern with at least `min_pos_cells` total positive cells across donors,
#' returning COMPASS-scale `mimosa2_FS` and `mimosa2_PFS`, global Newton
#' q-values (`mimosa2_fdr`, `mimosa2_response`), per-subset results in
#' `$subsets`, and per-group subset fit/convergence counts in `$groups`.
#' `positive = "any"` pools all positive patterns; `positive = "<marker>"`
#' counts cells positive for one marker.
#'
#' **Missing controls.** With `missing_control = "drop"` (default) a donor needs
#' all four samples; excluded donors are listed in `$excluded`. With
#' `missing_control = "marginal"`, a donor missing exactly one control enters
#' by marginalising that sample out of the likelihood (assuming stable
#' background across visits; `control_source` records `"paired"`,
#' `"marginal: u1 missing"`, or `"marginal: u0 missing"`). Under a background
#' shift between visits, false-positive rates rise even for paired donors.
#'
#' **Fit status.** Because the 11-component model has 8 level parameters, it
#' works best with at least ~20–30 donors per group. In `positive = "all"` mode,
#' `$groups` reports `n_subsets_total`, `n_subsets_fitted`,
#' `n_subsets_converged`, `n_subsets_skipped`, and `status` (`"fitted"`,
#' `"partial convergence (...)"`, `"not converged"`, or `"no estimate"`).
#'
#' @param x A `cj_data` (or a `cj_fit`, whose data is used).
#' @param baseline_visit Baseline visit level (default: first level of `samples$visit`).
#' @param positive `"all"` (default; multi-subset polyfunctional mode computing
#'   baseline-adjusted `mimosa2_FS` / `mimosa2_PFS`), `"any"` (any marker
#'   positive), or one marker name.
#' @param fdr Threshold for `mimosa2_response` on `mimosa2_fdr` (default `0.01`).
#' @param missing_control `"drop"` (default) or `"marginal"`.
#' @param ... Advanced options: `tol` (`1e-5`), `maxit` (`100L`), `min_pos_cells` (`5L`).
#' @return A `cj_call_mimosa2` list with `fits`, `scores`, `groups`, `excluded`,
#'   and (when `positive = "all"`) `subsets`.
#' @references Finak G et al. (2014). Mixture models for single-cell assays with
#'   applications to vaccine studies. *Biostatistics* 15(1):87-101.
#'
#'   Newton MA et al. (2004). Detecting differential gene expression with a
#'   semiparametric hierarchical mixture method. *Biostatistics* 5(2):155-176.
#' @export
#' @examples
#' \donttest{
#' sim <- cj_simulate(n_donors = 20, markers = c("IFNG", "TNF"),
#'                    visits = c("pre", "post"), stimulations = "CMV", seed = 1)
#' mm <- cj_call_mimosa2(sim$data)
#' head(mm$scores)
#' }
cj_call_mimosa2 <- function(x, baseline_visit = NULL, positive = "all", fdr = 0.01,
                            missing_control = c("drop", "marginal"), ...) {
  dots <- list(...)
  tol <- if (is.null(dots$tol)) 1e-5 else dots$tol
  maxit <- if (is.null(dots$maxit)) 100L else dots$maxit
  min_pos_cells <- if (is.null(dots$min_pos_cells)) 5L else dots$min_pos_cells
  if (inherits(x, "cj_fit")) x <- x$data
  if (!inherits(x, "cj_data")) stop("x must be a cj_data or cj_fit", call. = FALSE)
  missing_control <- match.arg(missing_control)
  marginal <- missing_control == "marginal"
  if (!(length(positive) == 1L && positive %in% c("all", "any", x$markers)))
    stop("positive must be \"all\", \"any\", or one of the markers: ",
         paste(x$markers, collapse = ", "), call. = FALSE)
  visits <- levels(x$samples$visit)
  if (length(visits) < 2L) stop("cj_call_mimosa2() needs at least two visits (baseline and follow-up)", call. = FALSE)
  if (is.null(baseline_visit)) baseline_visit <- visits[1]
  if (!(length(baseline_visit) == 1L && baseline_visit %in% visits))
    stop("baseline_visit must be one of the visit levels: ", paste(visits, collapse = ", "), call. = FALSE)
  followups <- setdiff(visits, baseline_visit)
  if (marginal)
    message("missing_control = \"marginal\": donors with one missing control lose power ",
            "(TPR 0.06 to 0.32 lower in simulation); their false-positive rate matched paired donors")

  multi_subset <- identical(positive, "all")
  J <- ncol(x$bits)
  deg <- rowSums(x$bits)
  pos_idx <- which(deg >= 1L)
  d_pos <- deg[pos_idx]
  w_pfs <- poly_pfs_weights(d_pos, J)
  pat_names <- colnames(x$counts)[pos_idx]

  if (!multi_subset) {
    cols <- if (positive == "any") deg > 0 else x$bits[, positive] == 1L
    pos <- rowSums(x$counts[, cols, drop = FALSE])
  }
  ct <- x$contrasts
  ct$visit <- as.character(ct$visit)
  base <- ct[ct$visit == baseline_visit, ]
  key <- function(d) paste(d$donor_id, d$stimulation, d$parent_population, sep = " | ")

  fits <- list(); groups <- list(); tidy <- list(); subsets_list <- list(); excluded <- list()
  for (v in followups) {
    fu <- ct[ct$visit == v, ]
    for (g in unique(paste(fu$stimulation, fu$parent_population, sep = " | "))) {
      cf <- fu[paste(fu$stimulation, fu$parent_population, sep = " | ") == g, ]
      cb <- base[match(key(cf), key(base)), ]
      miss_u1 <- is.na(cf$control_sample_id)
      miss_u0 <- is.na(cb$control_sample_id)
      reason <- if (marginal)
        ifelse(is.na(cb$contrast_id), "no stimulated sample at baseline",
        ifelse(miss_u1 & miss_u0, "no control sample at either visit", NA_character_))
      else
        ifelse(is.na(cb$contrast_id), "no stimulated sample at baseline",
        ifelse(is.na(cb$control_sample_id), "no control sample at baseline",
        ifelse(is.na(cf$control_sample_id), "no control sample at follow-up", NA_character_)))
      gid <- paste(g, v, sep = " | ")
      if (any(!is.na(reason)))
        excluded[[gid]] <- data.frame(donor_id = cf$donor_id, stimulation = cf$stimulation,
                                      parent_population = cf$parent_population, visit = v,
                                      reason = reason)[!is.na(reason), ]
      keep <- is.na(reason)
      grp <- data.frame(group = gid, stimulation = cf$stimulation[1], parent_population = cf$parent_population[1],
                        visit = v, baseline_visit = baseline_visit, n_donors = sum(keep))
      if (sum(keep) < 2L) {
        if (multi_subset) {
          groups[[gid]] <- cbind(grp, n_subsets_total = length(pos_idx), n_subsets_fitted = 0L,
                                 n_subsets_converged = 0L, n_subsets_skipped = 0L,
                                 status = "failed: fewer than 2 donors with the samples needed")
        } else {
          groups[[gid]] <- cbind(grp, status = "failed: fewer than 2 donors with the samples needed")
        }
        next
      }
      cf <- cf[keep, ]; cb <- cb[keep, ]
      m1 <- is.na(cf$control_sample_id); m0 <- is.na(cb$control_sample_id)
      control_source <- ifelse(m1, "marginal: u1 missing", ifelse(m0, "marginal: u0 missing", "paired"))
      ids <- list(s1 = cf$stim_sample_id, u1 = cf$control_sample_id,
                  s0 = cb$stim_sample_id, u0 = cb$control_sample_id)
      Ntot <- vapply(ids, function(i) as.numeric(x$samples$N[match(i, x$samples$sample_id)]),
                     numeric(nrow(cf)))
      Ntot <- matrix(Ntot, nrow = nrow(cf), dimnames = list(cf$donor_id, names(ids)))
      Ntot[is.na(Ntot)] <- 0

      if (multi_subset) {
        K_pos <- length(pos_idx)
        dn <- list(cf$donor_id, pat_names)
        gamma_mat <- boost_mat <- denovo_mat <- cdrop_mat <- preex_mat <- waned_mat <-
          matrix(0, nrow = nrow(cf), ncol = K_pos, dimnames = dn)
        q_sub_mat <- matrix(1, nrow = nrow(cf), ncol = K_pos, dimnames = dn)
        sub_fits <- list()
        n_skipped <- 0L
        n_converged <- 0L
        for (j in seq_len(K_pos)) {
          k <- pos_idx[j]
          col_k <- x$counts[, k]
          n_k <- vapply(ids, function(i) unname(col_k[match(i, rownames(x$counts))]), numeric(nrow(cf)))
          n_k <- matrix(n_k, nrow = nrow(cf), dimnames = list(cf$donor_id, names(ids)))
          n_k[is.na(n_k)] <- 0
          if (sum(n_k) < min_pos_cells) {
            n_skipped <- n_skipped + 1L
            next
          }
          f_k <- tryCatch(mimosa2_fit(n_k, Ntot, tol = tol, maxit = maxit), error = function(e) NULL)
          if (!is.null(f_k) && all(is.finite(f_k$p_response))) {
            gamma_mat[, j] <- f_k$p_response
            q_sub_mat[, j] <- f_k$q
            boost_mat[, j] <- unname(f_k$z[, "R1"] + f_k$z[, "R4"])
            denovo_mat[, j] <- unname(f_k$z[, "R2"])
            cdrop_mat[, j] <- unname(f_k$z[, "R3"])
            preex_mat[, j] <- unname(f_k$z[, "NSR4"])
            waned_mat[, j] <- unname(f_k$z[, "NR2"])
            if (isTRUE(f_k$converged)) n_converged <- n_converged + 1L
            sub_fits[[pat_names[j]]] <- f_k
          }
        }
        n_fitted <- length(sub_fits)
        st <- if (n_fitted == 0L) {
          "no estimate"
        } else if (n_converged == n_fitted) {
          "fitted"
        } else if (n_converged == 0L) {
          "not converged"
        } else {
          sprintf("partial convergence (%d/%d subsets converged)", n_converged, n_fitted)
        }
        q_glob_mat <- matrix(mimosa2_qvalue(as.vector(gamma_mat)), nrow = nrow(cf), ncol = K_pos,
                             dimnames = dn)
        m2_fs <- unname(rowSums(gamma_mat) / (2^J - 1))
        m2_pfs <- as.numeric(gamma_mat %*% w_pfs)
        top_idx <- apply(gamma_mat, 1L, which.max)
        sel <- cbind(seq_len(nrow(cf)), top_idx)
        p_max <- unname(gamma_mat[sel])
        q_min <- unname(apply(q_glob_mat, 1L, min))
        groups[[gid]] <- cbind(grp, n_subsets_total = K_pos, n_subsets_fitted = n_fitted,
                               n_subsets_converged = n_converged, n_subsets_skipped = n_skipped,
                               status = st)
        fits[[gid]] <- sub_fits
        tidy[[gid]] <- data.frame(
          donor_id = cf$donor_id, stimulation = cf$stimulation, parent_population = cf$parent_population,
          visit = v, baseline_visit = baseline_visit, positive = positive,
          delta = NA_real_, mimosa2_FS = m2_fs, mimosa2_PFS = m2_pfs,
          mimosa2_p_response = p_max, mimosa2_fdr = q_min,
          mimosa2_response = q_min < fdr,
          mimosa2_p_boosted = unname(boost_mat[sel]),
          mimosa2_p_denovo = unname(denovo_mat[sel]),
          mimosa2_p_control_drop = unname(cdrop_mat[sel]),
          mimosa2_p_preexisting = unname(apply(preex_mat, 1L, max)),
          mimosa2_p_waned = unname(apply(waned_mat, 1L, max)),
          mimosa2_top_subset = ifelse(p_max > 0, pat_names[top_idx], NA_character_),
          control_source = control_source, row.names = NULL, stringsAsFactors = FALSE)
        subsets_list[[gid]] <- data.frame(
          donor_id = rep(cf$donor_id, times = K_pos),
          stimulation = rep(cf$stimulation, times = K_pos),
          parent_population = rep(cf$parent_population, times = K_pos),
          visit = rep(v, times = nrow(cf) * K_pos),
          baseline_visit = rep(baseline_visit, times = nrow(cf) * K_pos),
          pattern = rep(pat_names, each = nrow(cf)),
          degree = rep(as.integer(d_pos), each = nrow(cf)),
          gamma = as.vector(gamma_mat), q_subset = as.vector(q_sub_mat),
          q_global = as.vector(q_glob_mat),
          p_boosted = as.vector(boost_mat), p_denovo = as.vector(denovo_mat),
          p_control_drop = as.vector(cdrop_mat), p_preexisting = as.vector(preex_mat),
          p_waned = as.vector(waned_mat),
          row.names = NULL, stringsAsFactors = FALSE)
        next
      }

      n <- vapply(ids, function(i) unname(pos[i]), numeric(nrow(cf)))
      n <- matrix(n, nrow = nrow(cf), dimnames = list(cf$donor_id, names(ids)))
      n[is.na(n)] <- 0
      fit <- tryCatch(mimosa2_fit(n, Ntot, tol = tol, maxit = maxit),
                      error = function(e) conditionMessage(e))
      if (is.character(fit)) {
        groups[[gid]] <- cbind(grp, status = paste("failed:", fit))
        next
      }
      p_resp <- fit$p_response
      ok <- all(is.finite(p_resp))
      groups[[gid]] <- cbind(grp, status = if (!ok) "no estimate" else if (!fit$converged) "not converged" else "fitted")
      fits[[gid]] <- fit
      q <- if (ok) fit$q else rep(NA_real_, nrow(cf))
      tidy[[gid]] <- data.frame(
        donor_id = cf$donor_id, stimulation = cf$stimulation, parent_population = cf$parent_population,
        visit = v, baseline_visit = baseline_visit, positive = positive,
        ns1 = unname(n[, "s1"]), nu1 = unname(n[, "u1"]), ns0 = unname(n[, "s0"]), nu0 = unname(n[, "u0"]),
        Ns1 = Ntot[, "s1"], Nu1 = Ntot[, "u1"], Ns0 = Ntot[, "s0"], Nu0 = Ntot[, "u0"],
        delta = mimosa2_delta(n, Ntot),
        mimosa2_p_response = if (ok) unname(p_resp) else NA_real_,
        mimosa2_fdr = unname(q), mimosa2_response = unname(q) < fdr,
        mimosa2_p_boosted = if (ok) unname(fit$z[, "R1"] + fit$z[, "R4"]) else NA_real_,
        mimosa2_p_denovo = if (ok) unname(fit$z[, "R2"]) else NA_real_,
        mimosa2_p_control_drop = if (ok) unname(fit$z[, "R3"]) else NA_real_,
        mimosa2_p_preexisting = if (ok) unname(fit$z[, "NSR4"]) else NA_real_,
        mimosa2_p_waned = if (ok) unname(fit$z[, "NR2"]) else NA_real_,
        control_source = control_source, row.names = NULL, stringsAsFactors = FALSE)
    }
  }
  bind <- function(l, empty) if (length(l)) do.call(rbind, unname(l)) else empty
  excluded <- bind(excluded, data.frame(donor_id = character(), stimulation = character(),
                                        parent_population = character(), visit = character(),
                                        reason = character()))
  if (nrow(excluded))
    message(nrow(excluded), " donor-fit(s) left out of MIMOSA2 (",
            if (marginal) "a stimulated sample and one control are needed"
            else "all four samples are needed",
            "); see $excluded")
  out <- list(fits = fits, scores = bind(tidy, NULL), groups = bind(groups, NULL), excluded = excluded)
  if (multi_subset) out$subsets <- bind(subsets_list, NULL)
  structure(out, class = "cj_call_mimosa2")
}

#' @export
print.cj_call_mimosa2 <- function(x, ...) {
  cat("cj_call_mimosa2:", length(x$fits), "fit(s),", NROW(x$scores), "donor row(s),",
      sum(x$scores$mimosa2_response, na.rm = TRUE), "responder call(s);", nrow(x$excluded), "left out\n")
  invisible(x)
}
