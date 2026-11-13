# Single-visit MIMOSA (ADR 0005): positivity calls from one stimulated and one control sample per donor.
# Written from the two-component model of Finak et al. (2014); no upstream code is used. Priors, the
# one-sided rule and the q-value follow cj_mimosa2() (ADR 0004), so the two functions share helpers.

MIMOSA_SAMPLES <- c("s", "u")
MIMOSA_LABELS <- c("R", "NR")

# theta: list(mu, log_precision), two values each, mu decreasing: level 1 = stimulated sample of a
# responder, level 2 = background (control, and the stimulated sample of a non-responder).
# n, N: donors x 2 matrices, columns s and u. Returns the donors x 2 matrix of component
# log-likelihoods (no one-sided rule applied).
mimosa_component_loglik <- function(theta, n, N) {
  n <- as.matrix(n); N <- as.matrix(N)
  phi <- exp(theta$log_precision)
  out <- cbind(
    R = mimosa2_bb(n[, "s"], N[, "s"], theta$mu[1], phi[1]) + mimosa2_bb(n[, "u"], N[, "u"], theta$mu[2], phi[2]),
    NR = mimosa2_bb(n[, "s"] + n[, "u"], N[, "s"] + N[, "u"], theta$mu[2], phi[2]))
  rownames(out) <- rownames(n)
  out
}

# par = (a, b, c1, c2): logit(mu2) = a, logit(mu1) = a + exp(b); log precision = exp(c), capped at 20.
mimosa_unpack <- function(par) {
  lm <- c(par[1] + exp(par[2]), par[1])
  list(mu = stats::plogis(lm), log_precision = pmin(exp(par[3:4]), 20))
}

mimosa_log_prior <- function(theta) {
  sum(stats::dgamma(theta$log_precision, shape = 11 / 4, rate = 1 / 2, log = TRUE)) +
    stats::dnorm(theta$mu[1] - theta$mu[2], mean = 1e-4, sd = 5e-4, log = TRUE)
}

# EM to the posterior mode. n, N: donors x 2 matrices (columns s, u). A donor whose stimulated
# proportion is not above its control proportion cannot be a responder (hard one-sided rule).
mimosa_fit <- function(n, N, tol = 1e-5, maxit = 100L) {
  n <- as.matrix(n); N <- as.matrix(N)
  stopifnot(identical(colnames(n), MIMOSA_SAMPLES), identical(colnames(N), MIMOSA_SAMPLES))
  p <- n / pmax(N, 1)
  up <- p[, "s"] > p[, "u"]
  z <- cbind(R = as.numeric(up), NR = as.numeric(!up))
  pool <- function(col, rows) if (!any(rows)) 0 else sum(n[rows, col]) / max(sum(N[rows, col]), 1)
  mu <- sort(pmin(pmax(c(pool("s", if (any(up)) up else !up), pool("u", rep(TRUE, nrow(n)))), 1e-6), 1 - 1e-6),
             decreasing = TRUE)
  lm <- stats::qlogis(mu)
  par <- c(lm[2], log(pmax(lm[1] - lm[2], 1e-3)), log(3.5), log(3.5))
  masked <- function(ll) { ll[!up, "R"] <- -Inf; ll }
  neg_post <- function(par, z) {
    theta <- mimosa_unpack(par)
    v <- -(sum(z * mimosa_component_loglik(theta, n, N), na.rm = TRUE) + mimosa_log_prior(theta))
    if (is.finite(v)) v else 1e10
  }
  clamp <- function(pi) pmin(pmax(pi, 1e-6), 1 - 1e-6)
  observed <- function(par, pi) {
    theta <- mimosa_unpack(par)
    lp <- sweep(masked(mimosa_component_loglik(theta, n, N)), 2, log(pi), "+")
    m <- apply(lp, 1, max)
    sum(m + log(rowSums(exp(lp - m)))) + mimosa_log_prior(theta)
  }
  pi <- clamp(colMeans(z))
  obj <- -Inf
  converged <- FALSE
  it <- 0L
  while (it < maxit) {
    it <- it + 1L
    zz <- z; zz[!up, "R"] <- 0
    par <- stats::optim(par, neg_post, z = zz, method = "BFGS", control = list(maxit = 100))$par
    lp <- sweep(masked(mimosa_component_loglik(mimosa_unpack(par), n, N)), 2, log(pi), "+")
    m <- apply(lp, 1, max)
    z <- exp(lp - m)
    z <- z / rowSums(z)
    pi <- clamp(colMeans(z))
    new <- observed(par, pi)
    if (is.finite(obj) && abs(new - obj) < tol * abs(obj)) { obj <- new; converged <- TRUE; break }
    obj <- new
  }
  theta <- mimosa_unpack(par)
  p_response <- stats::setNames(unname(z[, "R"]), rownames(n))
  structure(list(z = z, pi = stats::setNames(pi, MIMOSA_LABELS), mu = theta$mu,
                 log_precision = theta$log_precision, p_response = p_response,
                 q = mimosa2_qvalue(p_response), converged = converged, iterations = it, objective = obj),
            class = "cj_mimosa_fit")
}

#' @export
print.cj_mimosa_fit <- function(x, ...) {
  cat("cj_mimosa_fit:", nrow(x$z), "donors,", if (x$converged) "converged" else "not converged",
      "after", x$iterations, "iteration(s)\n")
  invisible(x)
}

#' Positivity calls for one visit with a native MIMOSA model
#'
#' The two-sample MIMOSA of Finak et al. (2014), written from the paper (ADR 0005,
#' `docs/adr/0005-mimosa2-borrow-and-single-visit.md`) and sharing no code with the
#' upstream package. For designs without a baseline: each donor has one stimulated and
#' one control sample at one visit, and the model asks whether the stimulated proportion
#' is above the control proportion. Use [cj_mimosa2()] when a baseline visit exists.
#'
#' @details
#' **The model.** Two components. A responder has its stimulated sample at a higher
#' proportion level than its control; a non-responder has both samples at the control
#' level. Each level is a beta distribution with its own mean and precision, so a sample's
#' positive count is beta-binomial. EM finds the posterior mode under the priors of
#' [cj_mimosa2()] (a Gamma prior on each precision and a Normal penalty on the difference
#' of the two means). A donor whose stimulated proportion is not above its control
#' proportion cannot be a responder (a hard zero, not the paper's constrained likelihood).
#' `mimosa_fdr` is the q-value of Newton et al. (2004) within one fit (stimulation and
#' parent population), so q-values are not comparable across fits.
#'
#' **Subset.** As in [cj_mimosa2()]: `positive = "any"` or one marker.
#'
#' **Missing controls.** `missing_control = "drop"` (default) leaves a donor without a
#' control sample out and lists it in `excluded`. `"borrow"` with `borrow_by` replaces the
#' control by the pooled counts of the other controls of the same parent population at
#' that visit that share the donor's `borrow_by` values, with the pooled total (see the
#' *Borrowed controls* paragraph of [cj_mimosa2()]). Its calibration is pending.
#'
#' @inheritParams cj_mimosa2
#' @param visit The visit to analyse. Required when the data have more than one visit.
#' @param fdr Threshold for `mimosa_response`, on `mimosa_fdr`.
#' @param missing_control `"drop"` (default) or `"borrow"`; see *Details*.
#' @return A `cj_mimosa` list with `fits` (named list of `cj_mimosa_fit`), `scores` (one
#'   row per donor and fit: `ns`, `nu`, `Ns`, `Nu`, `mimosa_p_response`, `mimosa_fdr`,
#'   `mimosa_response`, `control_source`), `groups` (one row per fit with its status) and
#'   `excluded` (donors left out, with the reason). `control_source` is `"paired"` for a donor's
#'   own control and `"borrowed"` for a pooled one. `excluded$reason` is `"no control sample"`
#'   under `"drop"` and `"no control to borrow"` under `"borrow"` (no pool: the donor's group is
#'   unknown, has no control, or its controls total 0 cells).
#' @references Finak G et al. (2014). Mixture models for single-cell assays with
#'   applications to vaccine studies. *Biostatistics* 15(1):87-101.
#'
#'   Newton MA et al. (2004). Detecting differential gene expression with a
#'   semiparametric hierarchical mixture method. *Biostatistics* 5(2):155-176.
#' @export
cj_mimosa <- function(x, positive = "any", visit = NULL, fdr = 0.01, tol = 1e-5, maxit = 100L,
                      missing_control = c("drop", "borrow"), borrow_by = NULL) {
  missing_control <- match.arg(missing_control)
  if (inherits(x, "cj_fit")) x <- x$data
  if (!inherits(x, "cj_data")) stop("x must be a cj_data or cj_fit", call. = FALSE)
  if (!(length(positive) == 1L && positive %in% c("any", x$markers)))
    stop("positive must be \"any\" or one of the markers: ", paste(x$markers, collapse = ", "), call. = FALSE)
  visits <- levels(x$samples$visit)
  if (is.null(visit) && length(visits) == 1L) visit <- visits
  if (!(length(visit) == 1L && visit %in% visits))
    stop("visit must be one of the visit levels: ", paste(visits, collapse = ", "), call. = FALSE)
  borrow <- missing_control == "borrow"
  if (borrow) {
    if (is.null(borrow_by)) stop("missing_control = \"borrow\" needs borrow_by: the samples column(s) that define a donor's group", call. = FALSE)
    if (length(bad <- setdiff(borrow_by, names(x$samples))))
      stop("borrow_by is not a column of the samples table: ", paste(bad, collapse = ", "), call. = FALSE)
    message("missing_control = \"borrow\": a missing control is replaced by the pooled counts of the other controls ",
            "that share ", paste(borrow_by, collapse = ", "), "; its total is the pooled total, so check the calls ",
            "against a paired-only fit")
  } else if (!is.null(borrow_by)) stop("borrow_by is used only with missing_control = \"borrow\"", call. = FALSE)

  cols <- if (positive == "any") rowSums(x$bits) > 0 else x$bits[, positive] == 1L
  pos <- rowSums(x$counts[, cols, drop = FALSE])
  ct <- x$contrasts
  ct$visit <- as.character(ct$visit)
  fu <- ct[ct$visit == visit, ]

  fits <- list(); groups <- list(); tidy <- list(); excluded <- list()
  for (g in unique(paste(fu$stimulation, fu$parent_population, sep = " | "))) {
    cf <- fu[paste(fu$stimulation, fu$parent_population, sep = " | ") == g, ]
    miss <- is.na(cf$control_sample_id)
    pool <- list(n = rep(NA_real_, nrow(cf)), N = rep(NA_real_, nrow(cf)))
    if (borrow)
      pool <- mimosa2_pool(x$samples, pos, fu$control_sample_id[fu$parent_population == cf$parent_population[1]],
                           cf$stim_sample_id, borrow_by)
    reason <- if (borrow) ifelse(miss & is.na(pool$N), "no control to borrow", NA_character_)
              else ifelse(miss, "no control sample", NA_character_)
    gid <- paste(g, visit, sep = " | ")
    if (any(!is.na(reason)))
      excluded[[gid]] <- data.frame(donor_id = cf$donor_id, stimulation = cf$stimulation,
                                    parent_population = cf$parent_population, visit = visit,
                                    reason = reason)[!is.na(reason), ]
    keep <- is.na(reason)
    grp <- data.frame(group = gid, stimulation = cf$stimulation[1], parent_population = cf$parent_population[1],
                      visit = visit, n_donors = sum(keep))
    cf <- cf[keep, ]; miss <- miss[keep]
    n <- cbind(s = unname(pos[cf$stim_sample_id]), u = unname(pos[cf$control_sample_id]))
    Ntot <- cbind(s = as.numeric(x$samples$N[match(cf$stim_sample_id, x$samples$sample_id)]),
                  u = as.numeric(x$samples$N[match(cf$control_sample_id, x$samples$sample_id)]))
    if (borrow) { n[miss, "u"] <- pool$n[keep][miss]; Ntot[miss, "u"] <- pool$N[keep][miss] }
    dimnames(n) <- dimnames(Ntot) <- list(cf$donor_id, MIMOSA_SAMPLES)
    if (nrow(cf) < 2L) {
      groups[[gid]] <- cbind(grp, status = "failed: fewer than 2 donors with the samples needed")
      next
    }
    fit <- tryCatch(mimosa_fit(n, Ntot, tol = tol, maxit = maxit), error = function(e) conditionMessage(e))
    if (is.character(fit)) { groups[[gid]] <- cbind(grp, status = paste("failed:", fit)); next }
    ok <- all(is.finite(fit$p_response))
    groups[[gid]] <- cbind(grp, status = if (!ok) "no estimate" else if (!fit$converged) "not converged" else "fitted")
    fits[[gid]] <- fit
    q <- if (ok) fit$q else rep(NA_real_, nrow(cf))
    tidy[[gid]] <- data.frame(
      donor_id = cf$donor_id, stimulation = cf$stimulation, parent_population = cf$parent_population,
      visit = visit, positive = positive, ns = unname(n[, "s"]), nu = unname(n[, "u"]),
      Ns = Ntot[, "s"], Nu = Ntot[, "u"],
      mimosa_p_response = if (ok) unname(fit$p_response) else NA_real_,
      mimosa_fdr = unname(q), mimosa_response = unname(q) < fdr,
      control_source = ifelse(miss, "borrowed", "paired"), row.names = NULL)
  }
  bind <- function(l, empty) if (length(l)) do.call(rbind, unname(l)) else empty
  excluded <- bind(excluded, data.frame(donor_id = character(), stimulation = character(),
                                        parent_population = character(), visit = character(),
                                        reason = character()))
  if (nrow(excluded))
    message(nrow(excluded), " donor-fit(s) left out of MIMOSA (",
            if (borrow) "a control to borrow is needed" else "a control sample is needed", "); see $excluded")
  structure(list(fits = fits, scores = bind(tidy, NULL), groups = bind(groups, NULL), excluded = excluded),
            class = "cj_mimosa")
}

#' @export
print.cj_mimosa <- function(x, ...) {
  cat("cj_mimosa:", length(x$fits), "fit(s),", NROW(x$scores), "donor row(s),",
      sum(x$scores$mimosa_response, na.rm = TRUE), "responder call(s);", nrow(x$excluded), "left out\n")
  invisible(x)
}
