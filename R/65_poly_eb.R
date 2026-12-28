# Fast subset-level empirical-Bayes polyfunctionality scoring (EB-FS / EB-PFS)
# and mirrored-negative empirical-null calibration (Barber-Candes mirror).
# Pure MIT R, zero MCMC, zero CmdStan/COMPASS dependency.

# COMPASS-compatible degree weights for J markers over non-null pattern degrees d_pos.
poly_pfs_weights <- function(d_pos, J) {
  (d_pos / choose(J, d_pos)) / J * (2 / (J + 1))
}

# Barber-Candes empirical-null mirror threshold on an unclipped signed score vector s.
# Returns list(call = logical, tau = numeric threshold).
mirror_null_call <- function(s, alpha = 0.10) {
  pos_vals <- sort(unique(s[is.finite(s) & s > 0]), decreasing = FALSE)
  tau <- Inf
  for (t in pos_vals) {
    fdp <- (1 + sum(s <= -t, na.rm = TRUE)) / max(1L, sum(s >= t, na.rm = TRUE))
    if (fdp <= alpha) {
      tau <- t
      break
    }
  }
  list(call = is.finite(s) & s >= tau, tau = tau)
}

#' Fast subset-level empirical-Bayes polyfunctionality scores (EB-FS / EB-PFS)
#'
#' Fits a fast two-component Beta-Binomial empirical-Bayes mixture
#' (`mimosa_fit()`, pure MIT R, no MCMC) independently to each non-null Boolean
#' marker pattern within every `stimulation x parent_population x visit` group,
#' then aggregates per-subset posterior response probabilities into
#' COMPASS-scale functionality (`poly_FS`) and polyfunctionality (`poly_PFS`)
#' scores alongside a mirrored-negative empirical-null call (`mirror_response`).
#'
#' @details
#' For each non-null pattern \eqn{k} with degree \eqn{d_k \ge 1} and at least
#' `min_pos_cells` total positive cells across donors in the group, the
#' two-component Beta-Binomial EM estimates per-donor posterior response
#' probability \eqn{\hat{\gamma}_{ik}}. Patterns below `min_pos_cells` contribute
#' 0. Donor-level summaries are:
#' - `poly_FS`: \eqn{\sum_k \hat{\gamma}_{ik} / (2^J - 1)}.
#' - `poly_PFS`: \eqn{\sum_k \hat{\gamma}_{ik} w_k} with degree weights
#'   \eqn{w_k = (d_k / \binom{J}{d_k}) / J \cdot 2 / (J + 1)}.
#' - `poly_p_response`: \eqn{\max_k \hat{\gamma}_{ik}}.
#' - `poly_fdr`: minimum global Newton q-value across all donor-by-subset pairs
#'   in the group; `poly_response` is `poly_fdr < fdr`.
#' - `mirror_pfs_z`: unclipped signed degree-weighted binomial z-score
#'   \eqn{\sum_k z_{ik} w_k}; `mirror_response` calibrates a data-driven
#'   threshold \eqn{\tau} by mirroring the negative tail
#'   (\eqn{(1 + \#\{S_i \le -\tau\}) / \max(1, \#\{S_i \ge \tau\}) \le}
#'   `mirror_fdr`).
#'
#' @param x A `cj_data` (or a `cj_fit`, whose data is used).
#' @param visit Optional visit level(s) to analyse; `NULL` (default) runs all
#'   visits present in `x$contrasts`.
#' @param fdr Global Newton q-value threshold for `poly_response` (default `0.01`).
#' @param mirror_fdr Target empirical FDP for `mirror_response` (default `0.10`).
#' @param min_pos_cells Minimum total positive cells (stimulated + control across
#'   donors) required to fit a Boolean pattern (default `5L`).
#' @param tol,maxit EM stopping rule passed to the per-subset Beta-Binomial EM.
#' @return A `cj_call_poly` list with:
#'   - `scores`: one row per donor and group (`poly_FS`, `poly_PFS`,
#'     `poly_p_response`, `poly_fdr`, `poly_response`, `mirror_pfs_z`,
#'     `mirror_tau`, `mirror_response`, `control_source`).
#'   - `subsets`: long per-donor, per-pattern table (`pattern`, `degree`, `ns`,
#'     `nu`, `Ns`, `Nu`, `gamma`, `q_subset`, `q_global`, `signed_z`).
#'   - `groups`: one row per group with fit counts and runtime.
#'   - `excluded`: donors left out due to missing control samples.
#' @export
#' @examples
#' sim <- cj_simulate_counts(n_donors = 12, markers = c("IFNG", "TNF", "IL2"),
#'                           visits = "v1", N = 2000, seed = 1)
#' pe <- cj_call_poly(sim$data)
#' head(pe$scores)
cj_call_poly <- function(x, visit = NULL, fdr = 0.01, mirror_fdr = 0.10,
                         min_pos_cells = 5L, tol = 1e-5, maxit = 100L) {
  if (inherits(x, "cj_fit")) x <- x$data
  if (!inherits(x, "cj_data")) stop("x must be a cj_data or cj_fit", call. = FALSE)
  visits <- levels(x$samples$visit)
  if (is.null(visit)) visit <- visits
  if (!all(visit %in% visits))
    stop("visit must be in the visit levels: ", paste(visits, collapse = ", "), call. = FALSE)

  J <- ncol(x$bits)
  deg <- rowSums(x$bits)
  pos_idx <- which(deg >= 1L)
  d_pos <- deg[pos_idx]
  w_pfs <- poly_pfs_weights(d_pos, J)
  pat_names <- colnames(x$counts)[pos_idx]

  ct <- x$contrasts
  ct$visit <- as.character(ct$visit)
  ct <- ct[ct$visit %in% visit, , drop = FALSE]

  scores_list <- list(); subsets_list <- list(); groups_list <- list(); excl_list <- list()
  grp_keys <- unique(paste(ct$stimulation, ct$parent_population, ct$visit, sep = " | "))

  for (gid in grp_keys) {
    t0 <- proc.time()[["elapsed"]]
    cf <- ct[paste(ct$stimulation, ct$parent_population, ct$visit, sep = " | ") == gid, , drop = FALSE]
    miss <- is.na(cf$control_sample_id)
    if (any(miss)) {
      excl_list[[gid]] <- data.frame(
        donor_id = cf$donor_id[miss], stimulation = cf$stimulation[miss],
        parent_population = cf$parent_population[miss], visit = cf$visit[miss],
        reason = "no control sample", stringsAsFactors = FALSE
      )
    }
    cf <- cf[!miss, , drop = FALSE]
    n_don <- nrow(cf)
    if (n_don < 2L) {
      groups_list[[gid]] <- data.frame(
        group = gid, stimulation = ct$stimulation[match(gid, paste(ct$stimulation, ct$parent_population, ct$visit, sep = " | "))],
        parent_population = ct$parent_population[match(gid, paste(ct$stimulation, ct$parent_population, ct$visit, sep = " | "))],
        visit = ct$visit[match(gid, paste(ct$stimulation, ct$parent_population, ct$visit, sep = " | "))],
        n_donors = n_don, n_subsets_fitted = 0L,
        status = "failed: fewer than 2 donors with paired controls",
        seconds = round(proc.time()[["elapsed"]] - t0, 3), stringsAsFactors = FALSE
      )
      next
    }

    N_s <- as.numeric(x$samples$N[match(cf$stim_sample_id, x$samples$sample_id)])
    N_u <- as.numeric(x$samples$N[match(cf$control_sample_id, x$samples$sample_id)])
    Ntot <- cbind(s = N_s, u = N_u)
    rownames(Ntot) <- cf$donor_id

    K_pos <- length(pos_idx)
    gamma_mat <- matrix(0, nrow = n_don, ncol = K_pos, dimnames = list(cf$donor_id, pat_names))
    q_sub_mat <- matrix(1, nrow = n_don, ncol = K_pos, dimnames = dimnames(gamma_mat))
    z_mat <- matrix(0, nrow = n_don, ncol = K_pos, dimnames = dimnames(gamma_mat))
    ns_mat <- matrix(0, nrow = n_don, ncol = K_pos, dimnames = dimnames(gamma_mat))
    nu_mat <- matrix(0, nrow = n_don, ncol = K_pos, dimnames = dimnames(gamma_mat))
    n_fitted <- 0L

    for (j in seq_len(K_pos)) {
      k <- pos_idx[j]
      n_s <- as.numeric(x$counts[cf$stim_sample_id, k])
      n_u <- as.numeric(x$counts[cf$control_sample_id, k])
      ns_mat[, j] <- n_s
      nu_mat[, j] <- n_u
      p_hat <- (n_s + n_u + 0.5) / (N_s + N_u + 1)
      se <- sqrt(p_hat * (1 - p_hat) * (1 / pmax(N_s, 1) + 1 / pmax(N_u, 1)))
      z_mat[, j] <- ifelse(N_s > 0 & N_u > 0, (n_s / pmax(N_s, 1) - n_u / pmax(N_u, 1)) / pmax(se, 1e-12), 0)

      if (sum(n_s) + sum(n_u) < min_pos_cells) next
      n_mat <- cbind(s = n_s, u = n_u)
      rownames(n_mat) <- cf$donor_id
      fit <- tryCatch(mimosa_fit(n_mat, Ntot, tol = tol, maxit = maxit), error = function(e) NULL)
      if (!is.null(fit) && all(is.finite(fit$p_response))) {
        gamma_mat[, j] <- fit$p_response
        q_sub_mat[, j] <- fit$q
        n_fitted <- n_fitted + 1L
      }
    }

    q_glob_mat <- matrix(mimosa2_qvalue(as.vector(gamma_mat)), nrow = n_don, ncol = K_pos,
                         dimnames = dimnames(gamma_mat))
    poly_fs <- unname(rowSums(gamma_mat) / (2^J - 1))
    poly_pfs <- as.numeric(gamma_mat %*% w_pfs)
    poly_max_gamma <- unname(apply(gamma_mat, 1L, max))
    poly_min_q <- unname(apply(q_glob_mat, 1L, min))
    signed_pfs_z <- as.numeric(z_mat %*% w_pfs)
    mc <- mirror_null_call(signed_pfs_z, alpha = mirror_fdr)

    scores_list[[gid]] <- data.frame(
      contrast_id = cf$contrast_id, donor_id = cf$donor_id,
      stimulation = cf$stimulation, parent_population = cf$parent_population,
      visit = cf$visit, poly_FS = poly_fs, poly_PFS = poly_pfs,
      poly_p_response = poly_max_gamma, poly_fdr = poly_min_q,
      poly_response = poly_min_q < fdr,
      mirror_pfs_z = signed_pfs_z, mirror_tau = mc$tau,
      mirror_response = mc$call, control_source = "paired",
      row.names = NULL, stringsAsFactors = FALSE
    )

    subsets_list[[gid]] <- data.frame(
      contrast_id = rep(cf$contrast_id, times = K_pos),
      donor_id = rep(cf$donor_id, times = K_pos),
      stimulation = rep(cf$stimulation, times = K_pos),
      parent_population = rep(cf$parent_population, times = K_pos),
      visit = rep(cf$visit, times = K_pos),
      pattern = rep(pat_names, each = n_don),
      degree = rep(as.integer(d_pos), each = n_don),
      ns = as.vector(ns_mat), nu = as.vector(nu_mat),
      Ns = rep(N_s, times = K_pos), Nu = rep(N_u, times = K_pos),
      gamma = as.vector(gamma_mat), q_subset = as.vector(q_sub_mat),
      q_global = as.vector(q_glob_mat), signed_z = as.vector(z_mat),
      row.names = NULL, stringsAsFactors = FALSE
    )

    groups_list[[gid]] <- data.frame(
      group = gid, stimulation = cf$stimulation[1L],
      parent_population = cf$parent_population[1L], visit = cf$visit[1L],
      n_donors = n_don, n_subsets_fitted = n_fitted, status = "fitted",
      seconds = round(proc.time()[["elapsed"]] - t0, 3),
      row.names = NULL, stringsAsFactors = FALSE
    )
  }

  bind <- function(l, empty) if (length(l)) do.call(rbind, unname(l)) else empty
  excluded <- bind(excl_list, data.frame(donor_id = character(), stimulation = character(),
                                         parent_population = character(), visit = character(),
                                         reason = character(), stringsAsFactors = FALSE))
  structure(
    list(scores = bind(scores_list, NULL), subsets = bind(subsets_list, NULL),
         groups = bind(groups_list, NULL), excluded = excluded),
    class = "cj_call_poly"
  )
}

#' @export
print.cj_call_poly <- function(x, ...) {
  cat("cj_call_poly:", NROW(x$groups), "group(s),", NROW(x$scores), "donor row(s),",
      sum(x$scores$poly_response, na.rm = TRUE), "poly responder(s),",
      sum(x$scores$mirror_response, na.rm = TRUE), "mirror responder(s);",
      nrow(x$excluded), "left out\n")
  invisible(x)
}
