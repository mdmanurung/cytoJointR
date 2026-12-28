# Shared helpers for the M1 model tests.

skip_if_no_stan <- function() {
  testthat::skip_on_cran()
  testthat::skip_if_not_installed("cmdstanr")
  testthat::skip_if(is.null(tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE),
                                     error = function(e) NULL)), "CmdStan not installed")
}

# True parameters under their Stan names, including rho from the truth's correlation.
truth_key <- function(sim) {
  tr <- sim$truth; d <- sim$design
  v <- cytoJointR:::m1_stan_vector(tr[c("alpha", "gamma", "theta0", "delta", "tau", "tau_u", "inv_phi")], d)
  if (d$use_donor) {
    om <- tr$L_Omega %*% t(tr$L_Omega)
    ab <- utils::combn(nrow(om), 2L)
    v <- c(v, setNames(om[cbind(ab[1, ], ab[2, ])], sprintf("rho[%d]", seq_len(ncol(ab)))))
  }
  v
}

# Truth against the posterior mean and the 90% and 99% intervals.
recovery <- function(fit, sim) {
  tv <- truth_key(sim)
  dr <- fit$engine_fit$draws(names(tv), format = "draws_matrix")
  q <- apply(dr, 2L, stats::quantile, c(0.005, 0.05, 0.95, 0.995))
  data.frame(param = fit$design$param_map$label[match(names(tv), fit$design$param_map$stan)],
             truth = unname(tv), mean = colMeans(dr), q5 = q[2, ], q95 = q[3, ],
             in90 = tv >= q[2, ] & tv <= q[3, ], in99 = tv >= q[1, ] & tv <= q[4, ],
             row.names = NULL)
}

# A calibrated model misses its 99% interval for 1% of parameters, so "all in 99%"
# fails 1 - 0.99^n of the time (14% at n = 15). Allow the misses a correct fit
# exceeds only 0.1% of the time; a real recovery bug misses far more.
expect_recovered <- function(rec) {
  allowed <- stats::qbinom(0.999, nrow(rec), 0.01)
  testthat::expect_lte(sum(!rec$in99), allowed)
}

# max_divergent: a few stray divergences in 4000 draws (0.1%) are tolerated where the
# donor block alone makes them, e.g. when a donor SD is near zero.
expect_diagnostics_clean <- function(fit, max_divergent = 0) {
  dg <- fit$diagnostics
  testthat::expect_lte(dg$n_divergent, max_divergent)
  testthat::expect_lt(dg$max_rhat, 1.02)
  testthat::expect_gt(dg$min_ess_bulk, 200)
  testthat::expect_gt(min(dg$ebfmi), 0.3)
}

# Stan log_lik against the R reference at one prior-drawn parameter vector.
loglik_r_vs_stan <- function(sim, seed = 1, centered = FALSE) {
  d <- sim$design
  pr <- cytoJointR:::cj_resolve_priors(list(), d)
  set.seed(seed)
  par <- cytoJointR:::m1_prior_draw(d, pr)
  if (centered) {                                  # same effects, raw scale
    d$centered <- 1L
    if (d$use_donor) par$z <- diag(par$tau, length(par$tau)) %*% par$L_Omega %*% par$z
    if (d$use_dv) par$u_raw <- par$tau_u * par$u_raw
  }
  p <- cytoJointR:::m1_softmax(cytoJointR:::m1_eta(d, par))
  ll_r <- vapply(seq_len(nrow(p)), \(s) {
    y <- sim$data$counts[s, ]
    if (!d$overdispersed) return(cytoJointR:::cj_log_multinomial(y, p[s, ]))
    a <- p[s, ] / par$inv_phi   # Dirichlet-multinomial
    lgamma(sum(a)) + lgamma(sum(y) + 1) - lgamma(sum(y) + sum(a)) +
      sum(lgamma(y + a) - lgamma(a) - lgamma(y + 1))
  }, 0)
  v <- cytoJointR:::m1_stan_vector(par, d)
  gq <- cytoJointR:::m1_compile()$generate_quantities(
    fitted_params = posterior::as_draws_matrix(matrix(v, 1, dimnames = list(NULL, names(v)))),
    data = cytoJointR:::m1_stan_data(d, sim$data$counts, pr), seed = 1, sig_figs = 18)
  list(r = ll_r, stan = as.numeric(gq$draws("log_lik", format = "matrix")))
}
