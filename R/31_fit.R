# Fit the M1 count model with cmdstanr and wrap the result in cj_fit.

# The executable is named by the hash of the Stan file, so a worktree with a different
# m1.stan never overwrites the executable another checkout is using.
# Parallel test workers share the cache, so nobody compiles into it directly:
# build in a per-process temp dir, copy beside the target, then rename into place.
# ponytail: rename is atomic only within one filesystem, and NFS semantics apply
# (a stale handle is possible); use a lock file if NFS races are ever seen.
m1_compile <- function() {
  if (!requireNamespace("cmdstanr", quietly = TRUE))
    stop("cmdstanr is required for cj_fit(method = \"stan\"); install from https://stan-dev.r-universe.dev ",
         "or use the default cj_fit(method = \"eb\") for Stan-free empirical-Bayes fits", call. = FALSE)
  stan <- system.file("stan", "m1.stan", package = "cytoJointR")
  dir <- tools::R_user_dir("cytoJointR", "cache")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  exe <- file.path(dir, paste0("m1_", substr(unname(tools::md5sum(stan)), 1, 12)))
  if (!file.exists(exe)) {
    build <- tempfile("m1_build_")
    dir.create(build)
    on.exit(unlink(build, recursive = TRUE))
    built <- cmdstanr::cmdstan_model(stan, dir = build)
    staged <- tempfile("m1_stage_", dir)
    stopifnot(file.copy(built$exe_file(), staged), file.rename(staged, exe))
  }
  cmdstanr::cmdstan_model(stan, exe_file = exe, compile = FALSE)
}

# The list Stan receives as data.
m1_stan_data <- function(d, counts, pr) {
  list(S = nrow(d$X), K = nrow(d$B), J = ncol(d$B), M = ncol(d$Xs), P = ncol(d$Bpair),
       Pf = ncol(d$X), Ndon = length(d$donors), G = nrow(d$dv),
       use_donor = d$use_donor, use_dv = d$use_dv, centered = d$centered,
       y = unname(counts), X = unname(d$X), Xs = unname(d$Xs), W = unname(d$W),
       donor_of = d$donor_of, dv_of = d$dv_of,
       Bt = unname(t(d$B)), Bpt = unname(t(d$Bpair)),
       alpha_mean = pr$alpha_mean, alpha_sd = pr$alpha_sd, gamma_sd = pr$gamma_sd,
       theta0_sd = pr$theta0_sd, delta_sd = pr$delta_sd, tau_sd = pr$donor_sd,
       overdispersed = d$overdispersed, tau_u_sd = pr$tau_u_sd, lkj_eta = pr$lkj_eta,
       inv_phi_sd = pr$inv_phi_sd)
}

#' Fit the count model (empirical-Bayes, Stan HMC, or conjugate Dirichlet)
#'
#' Estimates per-sample posterior pattern probabilities on exact Boolean marker
#' counts using one of three backends selected by `method`:
#' - `"eb"` (default): Stan-free empirical-Bayes pooled conjugate model (`c0eb`),
#'   pooling donors on the any-positive scale via marginal maximum likelihood and
#'   using `Dirichlet(a0 + counts)` within positive patterns. Fast (seconds) and
#'   returns a `cj_draws` object.
#' - `"stan"`: Bayesian donor-paired log-linear hierarchical model fitted by HMC
#'   in Stan (`model = "m1dm"` or `"m1"`; requires `cmdstanr`). Returns a `cj_fit`
#'   object.
#' - `"dirichlet"`: unpooled conjugate `Dirichlet(a0 + counts)` per sample (`c0`),
#'   Stan-free. Returns a `cj_draws` object.
#'
#' For `method = "stan"`, marker `j` has natural parameter
#' `a_sj = alpha_j + fixed effects + b_i + r_im + u_iv`; pairwise interactions are
#' `theta0 + delta_m`. Donor effects `(b_i, r_i1..r_iM)` are multivariate normal
#' with LKJ(2) correlation; `u_iv` is a donor-by-visit basal deviation. All effects
#' have unit loadings across markers and are noncentered. A stimulated sample
#' enters the likelihood even when its visit has no control sample.
#'
#' `model = "m1dm"` (default for `method = "stan"`) adds a sample-level residual:
#' counts are Dirichlet-multinomial, `y_s ~ DM(phi * mu_s)` with
#' `mu_s = softmax(eta_s)` and `inv_phi = 1 / phi ~ half-normal(0, inv_phi_sd)`.
#' As `inv_phi -> 0` this is `model = "m1"`, the multinomial model with no sample
#' residual; keep it for ablation.
#'
#' Why `"m1dm"` is the Stan default: in the 2026-11-02 benchmark (545 replicates,
#' 18 cells) the pre-registered rule found no calibrated model, so the choice is
#' post hoc. `"m1"` under-covers (CPS 0.24 to 0.79 in cells it failed), while
#' `"m1dm"` errs the other way in the cells it fails (CPS over-covers), and covers
#' CPS at 0.81 to 0.84 under marker-specific donor heterogeneity. Both keep RMS
#' coverage inside the band in every cell. See ADR 0002
#' (<https://github.com/mdmanurung/cytoJointR/blob/main/docs/adr/0002-default-model-m1dm.md>).
#' CCS is experimental under every model, because no model covered it under donor
#' heterogeneity.
#'
#' For `method = "stan"`, two kinds of probability are available.
#' `draw_level = "sample"` (default) returns the realised sample probabilities
#' `p_s | y_s ~ Dirichlet(phi * mu_s + y_s)` in `fit$draws`.
#' `draw_level = "structured"` returns `mu_s` there. Both are always kept:
#' `fit$draws_sample` and `fit$draws_structured`, and `fit$draws` points at the
#' one you chose. For `model = "m1"` they are identical.
#'
#' @param x A `cj_data` object from [cj_data()].
#' @param method `"eb"` (default, fast Stan-free `c0eb`), `"stan"` (hierarchical
#'   HMC `m1dm`/`m1`; requires `cmdstanr`), or `"dirichlet"` (unpooled conjugate
#'   `c0`, Stan-free).
#' @param seed Random seed used by all backends (default `1L`).
#' @param ... Advanced backend options: for `"eb"`/`"dirichlet"`, `n_draws`
#'   (`4000L`), `a0` (`0.5`), `pool_patterns`, `sd_min`, `null_mass`,
#'   `min_blocks`; for `"stan"`, `model` (`"m1dm"` or `"m1"`), `draw_level`
#'   (`"sample"` or `"structured"`), `chains` (`4L`), `iter_warmup` (`1000L`),
#'   `iter_sampling` (`1000L`), `priors`, `donor_visit` (`TRUE`),
#'   `donor_effects` (`TRUE`), `centered` (`FALSE`), plus CmdStan `$sample()`
#'   arguments (e.g. `adapt_delta = 0.95`).
#' @return A `cj_draws` (`method = "eb"` / `"dirichlet"`) or `cj_fit`
#'   (`method = "stan"`) object ready for [cj_scores()] and [cj_visit_change()].
#' @examples
#' sim <- cj_simulate(n_donors = 8, seed = 1)
#' draws <- cj_fit(sim$data, n_draws = 200, seed = 1)
#' head(cj_scores(draws))
#' @export
cj_fit <- function(x, method = c("eb", "stan", "dirichlet"), seed = 1L, ...) {
  stopifnot(inherits(x, "cj_data"))
  method <- match.arg(method)
  dots <- list(...)
  take <- function(nm, default) if (is.null(dots[[nm]])) default else dots[[nm]]
  if (method == "eb") {
    a0 <- take("a0", 0.5); n_draws <- take("n_draws", 4000L)
    eb_dots <- dots[setdiff(names(dots), c("a0", "n_draws"))]
    return(do.call(cj_fit_dirichlet_eb, c(list(x, a0 = a0, n_draws = n_draws, seed = seed), eb_dots)))
  }
  if (method == "dirichlet") {
    return(cj_fit_dirichlet(x, a0 = take("a0", 0.5), n_draws = take("n_draws", 4000L), seed = seed))
  }
  model <- match.arg(take("model", "m1dm"), c("m1dm", "m1"))
  level <- match.arg(take("draw_level", "sample"), c("sample", "structured"))
  chains <- take("chains", 4L)
  iter_warmup <- take("iter_warmup", 1000L)
  iter_sampling <- take("iter_sampling", 1000L)
  priors <- take("priors", list())
  donor_visit <- take("donor_visit", TRUE)
  donor_effects <- take("donor_effects", TRUE)
  centered <- take("centered", FALSE)
  stan_known <- c("model", "draw_level", "chains", "iter_warmup", "iter_sampling",
                  "priors", "donor_visit", "donor_effects", "centered", "n_draws", "a0")
  stan_dots <- dots[setdiff(names(dots), stan_known)]
  d <- cj_design(x, donor_effects, donor_visit, centered, overdispersed = model == "m1dm")
  pr <- cj_resolve_priors(priors, d)
  out <- tempfile("m1_out_")
  dir.create(out)
  args <- utils::modifyList(list(refresh = 0, parallel_chains = min(chains, 4L), sig_figs = 18,
                           metric = if (centered) "dense_e" else "diag_e", output_dir = out), stan_dots)
  engine <- do.call(m1_compile()$sample,
                    c(list(data = m1_stan_data(d, x$counts, pr), chains = chains,
                           iter_warmup = iter_warmup, iter_sampling = iter_sampling,
                           seed = seed), args))

  # Stan variable -> [draw, sample, pattern] array
  as_array <- function(var) {
    pd <- posterior::as_draws_matrix(engine$draws(var))
    idx <- do.call(rbind, lapply(regmatches(colnames(pd), gregexpr("[0-9]+", colnames(pd))), as.integer))
    n <- nrow(pd)
    p <- array(NA_real_, c(n, nrow(x$counts), ncol(x$counts)),
               dimnames = list(NULL, rownames(x$counts), colnames(x$counts)))
    p[cbind(rep(seq_len(n), ncol(pd)), rep(idx[, 1], each = n), rep(idx[, 2], each = n))] <- as.vector(pd)
    p <- pmax(p, 1e-300)
    p / as.vector(apply(p, 1:2, sum))   # CSV round-trip leaves ~1e-16 drift
  }
  as_draws <- function(p, kind)
    new_cj_draws(p, x$samples, x$contrasts, x$bits,
                 list(engine_id = "cmdstan-hmc", model_id = if (d$overdispersed) "M1-DM" else "M1",
                      seed = as.integer(seed), n_draws = dim(p)[1], draw_kind = "in_sample_donor_conditional",
                      level = kind, donor_effects = d$use_donor == 1L, donor_visit = d$use_dv == 1L,
                      centered = d$centered == 1L))
  p_sample <- as_array("p")
  draws_sample <- as_draws(p_sample, "sample")
  # m1: mu == p exactly, so reuse the draws.
  draws_structured <- if (d$overdispersed) as_draws(as_array("mu"), "structured") else draws_sample
  fit <- new_cj_fit(x, if (level == "sample") draws_sample else draws_structured, engine, d, pr,
                    m1_diagnostics(engine, d))
  fit$draws_sample <- draws_sample
  fit$draws_structured <- draws_structured
  fit
}

m1_diagnostics <- function(engine, d) {
  ds <- engine$diagnostic_summary(quiet = TRUE)
  vars <- intersect(c("alpha", "gamma", "theta0", "delta", "tau", "rho", "tau_u", "inv_phi", "phi"),
                    engine$metadata()$stan_variables)
  tab <- posterior::summarise_draws(engine$draws(vars), "mean", "sd",
                                    ~posterior::quantile2(.x, c(0.05, 0.95)),
                                    "rhat", "ess_bulk", "ess_tail") |> as.data.frame()
  tab$label <- d$param_map$label[match(tab$variable, d$param_map$stan)]
  list(n_divergent = sum(ds$num_divergent), n_max_treedepth = sum(ds$num_max_treedepth),
       ebfmi = ds$ebfmi, max_rhat = max(tab$rhat, na.rm = TRUE),
       min_ess_bulk = min(tab$ess_bulk, na.rm = TRUE),
       min_ess_tail = min(tab$ess_tail, na.rm = TRUE),
       time_s = engine$time()$total, summary = tab)
}

#' @export
print.cj_fit <- function(x, ...) {
  dg <- x$diagnostics
  cat("<cj_fit>", if (isTRUE(x$design$overdispersed == 1L)) "M1-DM" else "M1", "count model,", nrow(x$data$samples), "samples,",
      length(x$design$donors), "donors,", length(x$design$markers), "markers\n")
  cat("  stimulations:", paste(x$design$stimulations, collapse = ", "),
      "| visits:", paste(x$design$visits, collapse = ", "), "\n")
  cat("  donor effects:", x$design$use_donor == 1L, "| donor x visit:", x$design$use_dv == 1L, "\n")
  cat(sprintf("  draws: %d | time: %.1f s\n", x$draws$meta$n_draws, dg$time_s))
  cat(sprintf("  max R-hat %.3f | min ESS bulk %.0f, tail %.0f\n",
              dg$max_rhat, dg$min_ess_bulk, dg$min_ess_tail))
  cat(sprintf("  divergences %d | max-treedepth hits %d | E-BFMI min %.2f\n",
              dg$n_divergent, dg$n_max_treedepth, min(dg$ebfmi)))
  if (dg$n_divergent > 0 || dg$max_rhat > 1.01 || min(dg$ebfmi) < 0.3 || dg$min_ess_bulk < 400)
    cat("  WARNING: diagnostics outside usual thresholds (R-hat 1.01, ESS 400, E-BFMI 0.3)\n")
  invisible(x)
}

#' @export
summary.cj_fit <- function(object, ...) {
  structure(list(fit = object, table = object$diagnostics$summary[
    c("label", "variable", "mean", "sd", "q5", "q95", "rhat", "ess_bulk", "ess_tail")]),
    class = "summary.cj_fit")
}

#' @export
print.summary.cj_fit <- function(x, digits = 3, ...) {
  print(x$fit)
  cat("\nPosterior summaries (90% interval):\n")
  print(x$table[-2], digits = digits, row.names = FALSE)
  invisible(x)
}
