# M1 hierarchical count model: design matrices, priors, Stan HMC compilation,
# diagnostics, and the unified cj_fit() interface (EB, Stan, Dirichlet).

cj_design <- function(x, donor_effects = TRUE, donor_visit = TRUE, centered = FALSE,
                      overdispersed = FALSE) {
  stopifnot(inherits(x, "cj_data"))
  m1_design(x$samples, x$bits, donor_effects, donor_visit, centered, overdispersed)
}

m1_design <- function(samples, bits, donor_effects = TRUE, donor_visit = TRUE, centered = FALSE,
                      overdispersed = FALSE) {
  pops <- unique(as.character(samples$parent_population))
  if (length(pops) > 1L)
    stop("samples hold ", length(pops), " parent populations (", paste(pops, collapse = ", "),
         "); fit one at a time using cj_data(x, population = ...) first.", call. = FALSE)
  stims <- sort(setdiff(unique(as.character(samples$condition)), CONTROL_CONDITION))
  if (!length(stims)) stop("no stimulated samples: nothing to model", call. = FALSE)
  visits <- levels(droplevels(samples$visit))
  if (donor_visit && length(visits) < 2L) {
    message("single visit: donor_visit switched off")
    donor_visit <- FALSE
  }
  cond <- as.character(samples$condition)
  vis <- as.character(samples$visit)
  Xs <- vapply(stims, \(m) as.numeric(cond == m), numeric(nrow(samples)))
  Xs <- matrix(Xs, nrow(samples), dimnames = list(samples$sample_id, paste0("stim_", stims)))

  cols <- list(); info <- list(); dropped <- character()
  add <- function(name, v, type, stim, visit, prior) {
    cols[[name]] <<- v
    info[[name]] <<- data.frame(column = name, type = type, stimulation = stim,
                                visit = visit, prior = prior)
  }
  for (m in stims) add(paste0("stim_", m), as.numeric(cond == m), "stimulation", m, NA, "beta_sd")
  for (v in visits[-1])
    add(paste0("visit_", v), as.numeric(vis == v), "visit", NA, v, "visit_sd")
  for (v in visits[-1]) for (m in stims) {
    nm <- paste0("visit_", v, ":stim_", m)
    z <- as.numeric(vis == v & cond == m)
    if (sum(z) == 0) dropped <- c(dropped, nm)
    else add(nm, z, "visit_by_stimulation", m, v, "visit_stim_sd")
  }
  X <- matrix(unlist(cols), nrow(samples), dimnames = list(samples$sample_id, names(cols)))
  W <- cbind(basal = 1, `colnames<-`(Xs, paste0("induced_", stims)))

  pairs <- utils::combn(ncol(bits), 2L)
  Bpair <- apply(pairs, 2L, \(p) bits[, p[1]] * bits[, p[2]])
  colnames(Bpair) <- apply(pairs, 2L, \(p) paste(colnames(bits)[p], collapse = ":"))

  donors <- unique(as.character(samples$donor_id))
  dv_key <- paste(samples$donor_id, samples$visit, sep = "@")
  dv <- unique(data.frame(donor_id = as.character(samples$donor_id), visit = vis))
  d <- list(X = X, Xs = Xs, W = W, B = bits, Bpair = Bpair,
            markers = colnames(bits), stimulations = stims, visits = visits,
            col_info = do.call(rbind, unname(info)), dropped = dropped,
            donors = donors, donor_of = match(as.character(samples$donor_id), donors),
            dv = dv, dv_of = match(dv_key, paste(dv$donor_id, dv$visit, sep = "@")),
            use_donor = as.integer(donor_effects), use_dv = as.integer(donor_visit), centered = as.integer(centered),
            overdispersed = as.integer(overdispersed), sample_id = samples$sample_id)
  d$param_map <- m1_param_map(d)
  structure(d, class = "cj_design")
}

m1_param_map <- function(d) {
  J <- length(d$markers); M <- length(d$stimulations); Pf <- ncol(d$X); P <- ncol(d$Bpair)
  grid <- function(n1, n2) expand.grid(i = seq_len(n1), j = seq_len(n2))
  g <- grid(Pf, J); h <- grid(M, P)
  map <- rbind(
    data.frame(stan = sprintf("alpha[%d]", seq_len(J)), label = paste0("alpha[", d$markers, "]")),
    data.frame(stan = sprintf("gamma[%d,%d]", g$i, g$j),
               label = sprintf("gamma[%s, %s]", colnames(d$X)[g$i], d$markers[g$j])),
    data.frame(stan = sprintf("theta0[%d]", seq_len(P)), label = paste0("theta0[", colnames(d$Bpair), "]")),
    data.frame(stan = sprintf("delta[%d,%d]", h$i, h$j),
               label = sprintf("delta[%s, %s]", d$stimulations[h$i], colnames(d$Bpair)[h$j])))
  if (d$use_donor) {
    Dd <- ncol(d$W); ab <- utils::combn(Dd, 2L)
    map <- rbind(map,
      data.frame(stan = sprintf("tau[%d]", seq_len(Dd)), label = paste0("tau[", colnames(d$W), "]")),
      data.frame(stan = sprintf("rho[%d]", seq_len(ncol(ab))),
                 label = sprintf("rho[%s, %s]", colnames(d$W)[ab[1, ]], colnames(d$W)[ab[2, ]])))
  }
  if (d$use_dv) map <- rbind(map, data.frame(stan = "tau_u[1]", label = "tau_u"))
  if (d$overdispersed)
    map <- rbind(map, data.frame(stan = c("inv_phi[1]", "phi[1]"), label = c("inv_phi", "phi")))
  map
}

m1_zero_donor <- function(par, d) {
  if (!d$use_donor) par[c("tau", "L_Omega", "z")] <- list(numeric(0), matrix(0, 0, 0), matrix(0, 0, 0))
  if (!d$use_dv) par[c("tau_u", "u_raw")] <- list(numeric(0), numeric(0))
  par
}

# R mirror of eta_matrix() in inst/stan/m1.stan.
m1_eta <- function(d, par) {
  S <- nrow(d$X)
  shift <- numeric(S)
  if (d$use_donor) {
    DE <- if (d$centered) par$z else diag(par$tau, length(par$tau)) %*% par$L_Omega %*% par$z
    shift <- shift + rowSums(d$W * t(DE[, d$donor_of, drop = FALSE]))
  }
  if (d$use_dv) shift <- shift + (if (d$centered) par$u_raw else par$tau_u * par$u_raw)[d$dv_of]
  A <- sweep(d$X %*% par$gamma, 2L, par$alpha, "+") + shift
  TH <- sweep(d$Xs %*% par$delta, 2L, par$theta0, "+")
  eta <- A %*% t(d$B) + TH %*% t(d$Bpair)
  dimnames(eta) <- list(d$sample_id, pattern_labels(d$B))
  eta
}

m1_softmax <- function(eta) {
  p <- exp(eta - apply(eta, 1L, max))
  p <- pmax(p / rowSums(p), 1e-300)
  p / rowSums(p)
}

m1_stan_vector <- function(par, d) {
  flat <- function(nm, v) {
    if (!length(v)) return(NULL)
    v <- as.matrix(v)
    idx <- if (ncol(v) == 1L && nm %in% c("alpha", "theta0", "tau", "tau_u", "u_raw", "inv_phi"))
      sprintf("%s[%d]", nm, seq_along(v))
    else {
      g <- expand.grid(i = seq_len(nrow(v)), j = seq_len(ncol(v)))
      sprintf("%s[%d,%d]", nm, g$i, g$j)
    }
    setNames(as.vector(v), idx)
  }
  c(flat("alpha", par$alpha), flat("gamma", par$gamma), flat("theta0", par$theta0),
    flat("delta", par$delta), flat("tau", par$tau), flat("L_Omega", par$L_Omega),
    flat("z", par$z), flat("tau_u", par$tau_u), flat("u_raw", par$u_raw),
    flat("inv_phi", par$inv_phi))
}

# Weakly informative priors for the Stan M1/M1-DM count model.
cj_default_priors <- function() {
  list(baseline_any_positive = 0.005, alpha_mean = NULL, alpha_sd = 1,
       beta_sd = 1.5, visit_sd = 1, visit_stim_sd = 1,
       theta0_sd = 0.5, delta_sd = 0.3, donor_sd = 0.5, tau_u_sd = 0.5,
       lkj_eta = 2, inv_phi_sd = 0.05)
}

cj_resolve_priors <- function(priors, d) {
  def <- cj_default_priors()
  bad <- setdiff(names(priors), names(def))
  if (length(bad)) stop("unknown priors: ", paste(bad, collapse = ", "), call. = FALSE)
  pr <- utils::modifyList(def, priors, keep.null = TRUE)
  J <- length(d$markers)
  if (is.null(pr$alpha_mean))
    pr$alpha_mean <- rep(stats::qlogis(1 - (1 - pr$baseline_any_positive)^(1 / J)), J)
  stopifnot(length(pr$alpha_mean) == J)
  pr$gamma_sd <- unname(unlist(pr[c("beta_sd", "visit_sd", "visit_stim_sd")])[d$col_info$prior])
  pr
}

# Compile and cache m1.stan by content hash, staging through a temp directory.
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
#'   in Stan (`model = "m1dm"` Dirichlet-multinomial default, or `"m1"` plain
#'   multinomial; requires `cmdstanr`). Returns a `cj_fit` object.
#' - `"dirichlet"`: unpooled conjugate `Dirichlet(a0 + counts)` per sample (`c0`),
#'   Stan-free. Returns a `cj_draws` object.
#'
#' For `method = "stan"`, marker `j` has natural parameter
#' `a_sj = alpha_j + fixed effects + b_i + r_im + u_iv`; pairwise interactions
#' are `theta0 + delta_m`. Donor effects `(b_i, r_i1..r_iM)` are multivariate
#' normal with an LKJ(2) correlation prior; `u_iv` is a donor-by-visit basal
#' deviation. `model = "m1dm"` adds a Dirichlet-multinomial sample residual
#' (`y_s ~ DM(phi * softmax(eta_s))`, `inv_phi = 1 / phi ~ half-normal(0, 0.05)`).
#' `draw_level = "sample"` (default) exposes realised sample probabilities
#' `p_s | y_s ~ Dirichlet(phi * mu_s + y_s)` in `fit$draws`, while
#' `fit$draws_structured` retains `mu_s`.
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

  as_array <- function(var) {
    pd <- posterior::as_draws_matrix(engine$draws(var))
    idx <- do.call(rbind, lapply(regmatches(colnames(pd), gregexpr("[0-9]+", colnames(pd))), as.integer))
    n <- nrow(pd)
    p <- array(NA_real_, c(n, nrow(x$counts), ncol(x$counts)),
               dimnames = list(NULL, rownames(x$counts), colnames(x$counts)))
    p[cbind(rep(seq_len(n), ncol(pd)), rep(idx[, 1], each = n), rep(idx[, 2], each = n))] <- as.vector(pd)
    p <- pmax(p, 1e-300)
    p / as.vector(apply(p, 1:2, sum))
  }
  as_draws <- function(p, kind)
    new_cj_draws(p, x$samples, x$contrasts, x$bits,
                 list(engine_id = "cmdstan-hmc", model_id = if (d$overdispersed) "M1-DM" else "M1",
                      seed = as.integer(seed), n_draws = dim(p)[1], draw_kind = "in_sample_donor_conditional",
                      level = kind, donor_effects = d$use_donor == 1L, donor_visit = d$use_dv == 1L,
                      centered = d$centered == 1L))
  p_sample <- as_array("p")
  draws_sample <- as_draws(p_sample, "sample")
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
