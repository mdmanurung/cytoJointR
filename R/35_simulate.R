# Synthetic ICS simulators: count-level (M1/M1-DM) and cell-level fluorescence.

m1_dirichlet <- function(mu, phi) {
  g <- matrix(stats::rgamma(length(mu), shape = phi * mu), nrow(mu), dimnames = dimnames(mu))
  p <- pmax(g / rowSums(g), 1e-300)
  p / rowSums(p)
}

m1_default_truth <- function(d) {
  J <- length(d$markers); M <- length(d$stimulations); P <- ncol(d$Bpair)
  ci <- d$col_info
  gamma <- sapply(seq_len(J), \(j) {
    m <- match(ci$stimulation, d$stimulations)
    ifelse(ci$type == "stimulation", 2.5 + 0.2 * (j - 1) - 0.4 * (m - 1),
           ifelse(ci$type == "visit", 0.3, -0.6))
  }) |> matrix(nrow(ci), J, dimnames = list(ci$column, d$markers))
  Dd <- M + 1L
  Omega <- matrix(0.3, Dd, Dd); diag(Omega) <- 1
  list(alpha = setNames(-4.5 + 0.3 * (seq_len(J) - 1), d$markers), gamma = gamma,
       theta0 = setNames(0.6 + 0.1 * (seq_len(P) - 1), colnames(d$Bpair)),
       delta = matrix(rep(c(0.4, -0.4)[(seq_len(M) - 1) %% 2 + 1], P), M, P,
                      dimnames = list(d$stimulations, colnames(d$Bpair))),
       tau = setNames(c(0.5, rep(0.3, M)), colnames(d$W)), Omega = Omega, tau_u = 0.3)
}

cj_simulate_counts <- function(n_donors = 12L, markers = c("IFNG", "TNF"),
                               stimulations = "CMV", visits = "v1", N = 10000L,
                               truth = list(), donor_effects = TRUE, donor_visit = TRUE,
                               missing_control = 0, seed = 1L) {
  set.seed(seed)
  phi <- if (is.null(truth$phi)) Inf else truth$phi
  stopifnot(length(phi) == 1L, phi > 0)
  bits <- cj_bits(markers)
  donors <- sprintf("D%02d", seq_len(n_donors))
  grid <- expand.grid(condition = c(CONTROL_CONDITION, stimulations), visit = visits,
                      donor_id = donors, stringsAsFactors = FALSE)
  grid <- grid[order(grid$donor_id, grid$visit, match(grid$condition, c(CONTROL_CONDITION, stimulations))), ]
  dv <- unique(grid[c("donor_id", "visit")])
  drop <- dv[sample.int(nrow(dv), floor(nrow(dv) * missing_control)), ]
  grid <- grid[!(grid$condition == CONTROL_CONDITION &
                 paste(grid$donor_id, grid$visit) %in% paste(drop$donor_id, drop$visit)), ]
  samples <- data.frame(
    sample_id = paste(grid$donor_id, grid$visit, grid$condition, sep = "_"),
    donor_id = grid$donor_id, visit = factor(grid$visit, levels = visits),
    parent_population = "CD4", condition = grid$condition, N = as.numeric(N))
  d <- m1_design(samples, bits, donor_effects, donor_visit, overdispersed = is.finite(phi))

  tr <- utils::modifyList(m1_default_truth(d), truth)
  stopifnot(identical(dim(tr$gamma), c(ncol(d$X), length(markers))))
  par <- list(alpha = unname(tr$alpha), gamma = unname(tr$gamma), theta0 = unname(tr$theta0),
              delta = unname(tr$delta))
  if (d$use_donor) {
    par$tau <- unname(tr$tau)
    par$L_Omega <- t(chol(tr$Omega))
    par$z <- matrix(stats::rnorm(ncol(d$W) * length(d$donors)), ncol(d$W))
  }
  if (d$use_dv) {
    par$tau_u <- tr$tau_u
    par$u_raw <- stats::rnorm(nrow(d$dv))
  }
  par <- m1_zero_donor(par, d)
  mu <- m1_softmax(m1_eta(d, par))
  p <- if (is.finite(phi)) m1_dirichlet(mu, phi) else mu
  counts <- t(vapply(seq_len(nrow(p)), \(s) stats::rmultinom(1, N, p[s, ])[, 1], integer(nrow(bits))))
  dimnames(counts) <- list(samples$sample_id, pattern_labels(bits))

  contrasts <- derive_contrasts(samples)
  data <- new_cj_data(counts, samples, contrasts, bits,
                      provenance = list(generator = "M1", seed = seed))

  truth_out <- par
  if (d$use_donor) {
    de <- diag(par$tau, length(par$tau)) %*% par$L_Omega %*% par$z
    dimnames(de) <- list(colnames(d$W), d$donors)
    truth_out$donor_effect <- de
  }
  if (is.finite(phi)) truth_out$inv_phi <- 1 / phi
  if (d$use_dv) truth_out$u <- setNames(par$tau_u * par$u_raw, paste(d$dv$donor_id, d$dv$visit, sep = "@"))
  dimnames(truth_out$gamma) <- dimnames(tr$gamma)
  list(data = data, truth = truth_out, mu = `dimnames<-`(mu, dimnames(counts)),
       p = `dimnames<-`(p, dimnames(counts)), design = d)
}

cj_simulate_cells <- function(n_donors = 12L, cells_per_sample = 1500L,
                              markers = c("IFNG", "TNF", "IL2"),
                              regime = c("antigen", "polyclonal"),
                              missing_control = 0.2, seed = 1L,
                              threshold = 0) {
  donors <- n_donors
  missing_controls <- missing_control
  regime <- match.arg(regime)
  stopifnot(donors >= 2, cells_per_sample >= 1,
            length(markers) >= 2, length(markers) <= 5,
            missing_controls >= 0, missing_controls < 1)
  set.seed(seed)
  bits <- cj_bits(markers)
  J <- length(markers); K <- nrow(bits)
  baseline_intercept <- if (regime == "antigen") -5.8 else -3.5
  stimulus_effect <- if (regime == "antigen") 1.8 else 4.2
  d <- rowSums(bits)
  pair <- (d * (d - 1)) / 2
  control_missing <- sample.int(donors, size = floor(donors * missing_controls))
  raw_cells <- vector("list", donors * 2L)
  truth <- vector("list", donors)
  n_out <- 0L
  for (i in seq_len(donors)) {
    grp <- as.integer(i > floor(donors / 2))
    donor_shift <- rnorm(1, 0, 0.35)
    p_condition <- vector("list", 2L)
    for (stim in 0:1) {
      eta <- d * (baseline_intercept + donor_shift +
                    stim * (stimulus_effect + 0.35 * grp)) +
        pair * (0.15 + stim * 0.25)
      eta <- eta - max(eta)
      prob <- exp(eta) / sum(exp(eta))
      p_condition[[stim + 1L]] <- prob
      if (stim == 0L && i %in% control_missing) next
      codes <- sample.int(K, cells_per_sample, replace = TRUE, prob = prob)
      Z <- bits[codes, , drop = FALSE]
      X <- matrix(0, cells_per_sample, J)
      for (j in seq_len(J)) {
        mu <- ifelse(Z[, j] == 1L, 1.6, -1.6) + stim * 0.2
        pcut <- pnorm(threshold, mean = mu, sd = 0.8)
        u <- runif(cells_per_sample)
        cdf <- ifelse(Z[, j] == 1L, pcut + (1 - pcut) * u, pcut * u)
        cdf <- pmax(1e-12, pmin(1 - 1e-12, cdf))
        X[, j] <- qnorm(cdf, mean = mu, sd = 0.8)
      }
      colnames(X) <- markers
      n_out <- n_out + 1L
      raw_cells[[n_out]] <- data.frame(
        sample_id = sprintf("D%03d_%s", i, if (stim) "stim" else "unstim"),
        donor_id = sprintf("D%03d", i),
        condition = if (stim) "stim" else "unstim",
        cell_subset = "CD4_T", stimulus = "test_stimulation",
        group = grp, X, check.names = FALSE
      )
    }
    score <- cj_scores_from_probs(p_condition[[1]], p_condition[[2]], bits)
    truth[[i]] <- data.frame(donor_id = sprintf("D%03d", i), group = grp,
                             has_control = !(i %in% control_missing),
                             t(score), check.names = FALSE)
  }
  list(cells = do.call(rbind, raw_cells[seq_len(n_out)]),
       truth = do.call(rbind, truth), bits = bits)
}
