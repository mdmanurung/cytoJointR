# COMPASS adapter and multi-run convergence diagnostics.
# Native COMPASSResult objects are returned untouched in $fits.

COMPASS_DEFAULT_FILTER <- function(x) colSums(x > 5) > 2
COMPASS_SHIFT_ALPHA <- 0.01
COMPASS_SHIFT_FOLD <- 1.25
COMPASS_GAMMA_CALL <- 0.5
COMPASS_DIAG_MIN_RUNS <- 5L

compass_pattern_names <- function(bits) {
  apply(bits, 1L, function(b) paste0(ifelse(b == 1L, "", "!"), colnames(bits), collapse = "&"))
}

compass_require <- function() {
  if (!requireNamespace("COMPASS", quietly = TRUE))
    stop("The COMPASS package is required; install it to use cj_call_compass()", call. = FALSE)
}

compass_shift_check <- function(counts, bits) {
  if (nrow(counts) < 2L) return("untestable")
  n <- rowSums(counts)
  pos <- n - counts[, which(rowSums(bits) == 0)]
  differs <- vapply(utils::combn(nrow(counts), 2L, simplify = FALSE), function(i) {
    fold <- max(pos[i] / n[i]) / min(pos[i] / n[i])
    p <- suppressWarnings(stats::prop.test(pos[i], n[i])$p.value)
    isTRUE(p < COMPASS_SHIFT_ALPHA && fold >= COMPASS_SHIFT_FOLD)
  }, NA)
  if (any(differs)) "differs" else "ok"
}

compass_resolve_controls <- function(x, missing_control) {
  ct <- x$contrasts
  none <- is.na(ct$control_sample_id)
  ct$control_source <- ifelse(none, NA_character_, "paired")
  ct$control_fallback <- rep(FALSE, nrow(ct))
  ct$control_shift_check <- rep(NA_character_, nrow(ct))
  if (missing_control != "drop") {
    ctrl <- x$samples[x$samples$condition == CONTROL_CONDITION, ]
    lev <- levels(x$samples$visit)
    for (i in which(none)) {
      cand <- ctrl[ctrl$donor_id == ct$donor_id[i] & ctrl$parent_population == ct$parent_population[i] &
                    ctrl$visit != ct$visit[i], ]
      cand <- cand[rowSums(x$counts[cand$sample_id, , drop = FALSE]) > 0, ]
      if (missing_control == "donor" && nrow(cand)) {
        pos <- match(as.character(cand$visit), lev)
        pick <- cand[order(abs(pos - match(as.character(ct$visit[i]), lev)), pos)[1], ]
        ct$control_sample_id[i] <- pick$sample_id
        ct$control_source[i] <- paste0("donor_visit:", pick$visit)
        ct$control_shift_check[i] <- compass_shift_check(x$counts[cand$sample_id, , drop = FALSE], x$bits)
      } else {
        ct$control_source[i] <- "population"
        ct$control_fallback[i] <- missing_control == "donor"
      }
    }
  }
  drop <- is.na(ct$control_source)
  gid <- paste(ct$stimulation, ct$visit, ct$parent_population, sep = " | ")
  nocontrol <- !drop & unname(tapply(is.na(ct$control_sample_id), gid, all)[gid])
  keep_cols <- c("contrast_id", "donor_id", "visit", "parent_population", "stimulation")
  excluded <- ct[drop | nocontrol, keep_cols]
  if (nrow(excluded))
    excluded$reason <- ifelse(nocontrol[drop | nocontrol], "no donor in this run has a control sample",
                              "no control sample")
  list(contrasts = ct[!drop & !nocontrol, ], excluded = excluded)
}

compass_rhat_ess <- function(draws) {
  if (all(draws == draws[1L])) return(c(rhat = 1, ess = NA_real_))
  within_constant <- all(apply(draws, 2L, function(v) all(v == v[1L])))
  if (within_constant) return(c(rhat = Inf, ess = NA_real_))
  c(rhat = posterior::rhat(draws), ess = posterior::ess_bulk(draws))
}

compass_draws <- function(fit) {
  g <- fit$fit$gamma
  k <- dim(g)[[2L]]
  n_marker <- ncol(fit$fit$categories) - 1L
  degree <- fit$fit$categories[, "Counts"]
  s <- apply(g[, -k, , drop = FALSE], c(1L, 3L), sum)
  w <- poly_pfs_weights(degree[-k], n_marker)
  pfs <- apply(g[, -k, , drop = FALSE], c(1L, 3L), function(v) sum(v * w))
  list(gamma = t(s) / (k - 1L), FS = t(s) / (2^n_marker - 1), PFS = t(pfs))
}

compass_run_diagnostics <- function(fits, rhat_max = Inf) {
  draws <- lapply(fits, compass_draws)
  donors <- rownames(fits[[1L]]$fit$gamma)
  stopifnot("all runs have the same donors" = all(vapply(fits, function(f)
    identical(rownames(f$fit$gamma), donors), NA)))
  max_gamma <- vapply(fits, function(f) {
    mg <- f$fit$mean_gamma
    apply(mg[, -ncol(mg), drop = FALSE], 1L, max)[donors]
  }, numeric(length(donors)))
  if (anyNA(max_gamma)) stop("mean gamma has missing values; the calls cannot be compared", call. = FALSE)
  max_gamma <- matrix(max_gamma, nrow = length(donors), dimnames = list(donors, NULL))
  stat <- function(q) t(vapply(seq_along(donors), function(i)
    compass_rhat_ess(vapply(draws, function(d) d[[q]][, i], numeric(nrow(draws[[1L]][[q]])))),
    numeric(2L)))
  gm <- stat("gamma"); fs <- stat("FS"); pf <- stat("PFS")
  called <- rowSums(max_gamma > COMPASS_GAMMA_CALL)
  out <- data.frame(
    donor_id = donors,
    compass_runs = length(fits),
    compass_runs_called = called,
    compass_max_gamma_mean = rowMeans(max_gamma),
    compass_gamma_rhat = gm[, "rhat"], compass_gamma_ess = gm[, "ess"],
    compass_FS_rhat = fs[, "rhat"], compass_FS_ess = fs[, "ess"],
    compass_PFS_rhat = pf[, "rhat"], compass_PFS_ess = pf[, "ess"],
    row.names = NULL)
  out$compass_call_max_gamma <- max_gamma[, 1L] > COMPASS_GAMMA_CALL
  out$compass_call <- out$compass_call_max_gamma
  out$compass_call_disagree <- out$compass_runs_called > 0L & out$compass_runs_called < length(fits)
  support <- ifelse(out$compass_call_max_gamma, out$compass_runs_called, length(fits) - out$compass_runs_called)
  out$compass_call_unsupported <- support <= length(fits) / 2
  out$compass_rhat_high <- pmax(out$compass_gamma_rhat, out$compass_FS_rhat,
                                out$compass_PFS_rhat, na.rm = TRUE) > rhat_max
  out$unstable_call <- out$compass_call_disagree | out$compass_rhat_high
  out
}

compass_diagnostics_summary <- function(diag, seconds, n_runs) {
  rows <- lapply(split(diag, diag$group), function(d) data.frame(
    group = d$group[1L], n_runs = n_runs, n_donors = nrow(d),
    n_unstable = sum(d$unstable_call), n_call_disagree = sum(d$compass_call_disagree),
    n_call_unsupported = sum(d$compass_call_unsupported), n_rhat_high = sum(d$compass_rhat_high),
    max_rhat = suppressWarnings(max(d$compass_gamma_rhat, d$compass_FS_rhat, d$compass_PFS_rhat,
                                    na.rm = TRUE)),
    min_ess = suppressWarnings(min(d$compass_gamma_ess, d$compass_FS_ess, d$compass_PFS_ess,
                                   na.rm = TRUE)),
    seconds = unname(seconds[d$group[1L]]), row.names = NULL))
  do.call(rbind, unname(rows))
}

compass_n_runs <- function(n_runs, diagnostics) {
  if (!is.numeric(n_runs) || length(n_runs) != 1L || !is.finite(n_runs) || n_runs < 1 || n_runs != round(n_runs))
    stop("n_runs must be a finite whole number >= 1", call. = FALSE)
  n_runs <- as.integer(n_runs)
  if (isTRUE(diagnostics)) n_runs <- max(n_runs, COMPASS_DIAG_MIN_RUNS)
  if (n_runs %in% 2:3)
    warning("n_runs = ", n_runs, " gives weak diagnostics; use 5 or more", call. = FALSE)
  if (n_runs > 3L && n_runs %% 2L == 0L)
    warning("n_runs = ", n_runs, " is even: a 50/50 split of the runs counts the reported call as ",
            "unsupported (compass_call_unsupported); use an odd number", call. = FALSE)
  if (n_runs > 1L && !requireNamespace("posterior", quietly = TRUE))
    stop("The posterior package is required for n_runs > 1", call. = FALSE)
  n_runs
}

#' Fit COMPASS to a cytoJointR data set
#'
#' Runs one `COMPASS::SimpleCOMPASS()` per stimulation, visit and parent
#' population, returning native `COMPASSResult` objects in `$fits` alongside
#' tidy scores (`compass_FS`, `compass_PFS`, `compass_response_degree1`,
#' `compass_response_degree2`, `compass_max_gamma`, `compass_call_max_gamma`,
#' `control_source`). Applies COMPASS's default category filter
#' `function(x) colSums(x > 5) > 2` on stimulated counts and reports removed
#' patterns in `$filters` (pass `category_filter = NULL` to disable).
#'
#' @section Missing control samples:
#' * `"drop"` (default): excludes contrasts without a control sample (listed in `$excluded`).
#' * `"donor"` (experimental): borrows the same donor's control from the nearest
#'   other visit, falling back to `"population"` if unavailable, and runs a
#'   two-sample background shift check (`control_shift_check`).
#' * `"population"` (experimental): passes an all-zero control row so COMPASS
#'   evaluates the sample against the population control distribution.
#'
#' Non-paired calls are not calibrated for binary responder calling; use them
#' for ranking only.
#'
#' @section Convergence diagnostics:
#' Setting `diagnostics = TRUE` (or `n_runs > 1`) refits COMPASS with
#' independent seeds (at least 5 runs when `diagnostics = TRUE`) and adds
#' per-donor rank-normalised R-hat and bulk ESS for `gamma`, `FS`, and `PFS`,
#' `compass_runs_called`, `compass_call_unsupported`, and `unstable_call`.
#'
#' @param x A `cj_data`, a `cj_fit`, or a cell data frame (with `samples` via `...`).
#' @param missing_control What to do with a stimulated sample that has no control
#'   sample at its visit: `"drop"` (default), `"donor"`, or `"population"`.
#' @param diagnostics Logical; `TRUE` runs 5 independent seeds and reports
#'   convergence columns (`unstable_call`, `compass_call_unsupported`, R-hat/ESS).
#' @param ... Advanced options (`category_filter`, `verbose`, `n_runs`,
#'   `rhat_max`, `markers`, `samples`, `gate`, `transform`, `control`,
#'   `gate_args`) and arguments forwarded to `COMPASS::SimpleCOMPASS()` (e.g.
#'   `iterations`, `replications`, `seed`).
#' @return A `cj_compass` list with `fits`, `scores`, `groups`, `filters`,
#'   `excluded`, and `diagnostics`.
#' @export
#' @examplesIf requireNamespace("COMPASS", quietly = TRUE)
#' \donttest{
#' sim <- cj_simulate(n_donors = 6, seed = 1)
#' cc <- cj_call_compass(sim$data, iterations = 200, replications = 2)
#' head(cc$scores)
#' }
cj_call_compass <- function(x, missing_control = c("drop", "donor", "population"),
                            diagnostics = FALSE, ...) {
  compass_require()
  missing_control <- match.arg(missing_control)
  dots <- list(...)
  take <- function(nm, default) if (nm %in% names(dots)) dots[[nm]] else default
  category_filter <- take("category_filter", COMPASS_DEFAULT_FILTER)
  verbose <- take("verbose", FALSE)
  n_runs <- compass_n_runs(take("n_runs", 1L), diagnostics)
  rhat_max <- take("rhat_max", Inf)
  markers <- take("markers", NULL)
  samples <- take("samples", NULL)
  gate <- take("gate", NULL)
  transform <- take("transform", NULL)
  control <- take("control", "control")
  gate_args <- take("gate_args", list())
  known <- c("category_filter", "verbose", "n_runs", "rhat_max",
             "markers", "samples", "gate", "transform", "control", "gate_args")
  dots <- dots[setdiff(names(dots), known)]
  seed0 <- if (is.null(dots[["seed"]])) 100L else dots[["seed"]]
  dots[["seed"]] <- NULL
  x <- do.call(as_cj_data, c(list(x, markers, samples, gate, transform, control), gate_args))
  if (grepl("[&!+*?()\\[\\]{}|^$\\\\]", paste(x$markers, collapse = ""), perl = TRUE))
    stop("COMPASS parses marker names with '&', '!' and a regular expression; ",
         "rename markers to use only letters, digits, '_', '.' or '-'", call. = FALSE)
  ct <- compass_resolve_controls(x, missing_control)
  excluded <- ct$excluded
  ct <- ct$contrasts
  n_alt <- sum(ct$control_source != "paired")
  if (missing_control != "drop")
    message("missing_control = \"", missing_control, "\" is experimental: use it to rank donors. ",
            "In simulation (40 donors, 4 markers) the gamma > 0.5 call is not calibrated for non-paired ",
            "rows. False-positive rate among non-responders: ",
            if (missing_control == "population")
              "0.19 to 0.39 at a moderate effect (paired 0.05 to 0.10); power falls at a rare, weak effect."
            else
              "0.06 to 0.17 when the background is stable across visits, 0.4 to 0.55 pooled and 0.81 to 0.94 for the later visit when it rises by 1.5-fold (paired 0.05 to 0.10).")
  bad <- ct$control_shift_check %in% c("differs", "untestable")
  if (any(bad))
    warning(sum(ct$control_shift_check %in% "differs"), " borrowed control(s) come from a visit whose background ",
            "differs from the donor's other controls and ", sum(ct$control_shift_check %in% "untestable"),
            " could not be checked (the donor has one control); see control_shift_check", call. = FALSE)
  if (n_alt)
    message(n_alt, " of ", nrow(ct), " contrast(s) ran without a paired control: ",
            sum(startsWith(ct$control_source, "donor_visit")), " with the donor's control from another visit, ",
            sum(ct$control_source == "population"), " against the population control (",
            sum(ct$control_fallback), " of them a fallback from \"donor\")")

  degree <- rowSums(x$bits)
  ord <- c(which(degree > 0)[order(degree[degree > 0])], which(degree == 0))
  nm <- compass_pattern_names(x$bits)[ord]
  null_col <- length(nm)
  gid <- paste(ct$stimulation, ct$visit, ct$parent_population, sep = " | ")
  fits <- list(); groups <- list(); filters <- list(); tidy <- list(); diag <- list()
  seconds <- c()
  for (g in unique(gid)) {
    cg <- ct[gid == g, ]
    cg <- cg[order(cg$donor_id), ]
    n_s <- x$counts[cg$stim_sample_id, ord, drop = FALSE]
    n_u <- x$counts[match(cg$control_sample_id, rownames(x$counts)), ord, drop = FALSE]
    n_u[is.na(cg$control_sample_id), ] <- 0L
    n_u_raw <- n_u
    dimnames(n_s) <- dimnames(n_u) <- list(cg$donor_id, nm)
    del <- integer()
    if (!is.null(category_filter)) {
      del <- setdiff(which(!match.fun(category_filter)(n_s)), null_col)
      if (length(del)) {
        n_s[, null_col] <- n_s[, null_col] + rowSums(n_s[, del, drop = FALSE])
        n_u[, null_col] <- n_u[, null_col] + rowSums(n_u[, del, drop = FALSE])
        n_s <- n_s[, -del, drop = FALSE]; n_u <- n_u[, -del, drop = FALSE]
      }
    }
    key <- cg[1, c("stimulation", "visit", "parent_population")]
    filters[[g]] <- cbind(group = g, key, n_patterns = length(nm), n_removed = length(del),
                          removed = paste(nm[del], collapse = "; "),
                          cells_moved_stimulated = sum(x$counts[cg$stim_sample_id, ord[del]]),
                          cells_moved_control = sum(n_u_raw[, del]),
                          n_zero_control = sum(is.na(cg$control_sample_id)),
                          row.names = NULL)
    meta <- data.frame(donor_id = cg$donor_id, stimulation = cg$stimulation,
                       visit = cg$visit, parent_population = cg$parent_population,
                       control_source = cg$control_source)
    run <- function(seed = seed0, posterior = TRUE) {
      f <- do.call(COMPASS::SimpleCOMPASS, c(list(n_s, n_u, meta, "donor_id"), dots, list(seed = seed)))
      if (posterior)
        f$fit$posterior <- utils::getFromNamespace("compute_posterior", "COMPASS")(f)
      f
    }
    quiet <- function(expr) if (verbose) expr else {
      utils::capture.output(res <- suppressMessages(expr)); res
    }
    t0 <- Sys.time()
    fit <- tryCatch(quiet(run()), error = function(e) conditionMessage(e))
    ok <- !is.character(fit)
    groups[[g]] <- cbind(group = g, key, n_donors = nrow(cg),
                         status = if (ok) "fitted" else paste("failed:", fit), row.names = NULL)
    if (!ok) next
    fits[[g]] <- fit
    if (n_runs > 1L) {
      more <- tryCatch(lapply(seed0 + seq_len(n_runs - 1L), function(sd) quiet(run(sd, posterior = FALSE))),
                       error = function(e) conditionMessage(e))
      if (is.character(more)) {
        groups[[g]]$status <- paste0("fitted (extra runs failed: ", more, ")")
      } else {
        diag[[g]] <- cbind(group = g, compass_run_diagnostics(c(list(fit), more), rhat_max))
        seconds[g] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      }
    }
    resp <- function(deg) if (length(x$markers) >= deg)
      suppressMessages(COMPASS::Response(fit, degree = deg))[cg$donor_id, 1] else
        rep(NA_real_, nrow(cg))
    mg <- fit$fit$mean_gamma
    max_gamma <- unname(apply(mg[, -ncol(mg), drop = FALSE], 1L, max)[cg$donor_id])
    tidy[[g]] <- data.frame(
      contrast_id = cg$contrast_id, donor_id = cg$donor_id, stimulation = cg$stimulation,
      visit = cg$visit, parent_population = cg$parent_population,
      compass_FS = unname(COMPASS::FunctionalityScore(fit)[cg$donor_id]),
      compass_PFS = unname(COMPASS::PolyfunctionalityScore(fit)[cg$donor_id]),
      compass_response_degree1 = unname(resp(1)),
      compass_response_degree2 = unname(resp(2)),
      compass_max_gamma = max_gamma,
      compass_call_max_gamma = max_gamma > COMPASS_GAMMA_CALL,
      control_source = cg$control_source, control_fallback = cg$control_fallback,
      control_shift_check = cg$control_shift_check)
    if (!is.null(diag[[g]])) {
      dcols <- setdiff(names(diag[[g]]), c("group", "donor_id", "compass_max_gamma", "compass_call_max_gamma"))
      tidy[[g]] <- cbind(tidy[[g]], diag[[g]][match(cg$donor_id, diag[[g]]$donor_id), dcols, drop = FALSE],
                         row.names = NULL)
    }
  }
  bind <- function(l) if (length(l)) do.call(rbind, unname(l))
  cols <- unique(unlist(lapply(tidy, names)))
  tidy <- lapply(tidy, function(t) {
    t[setdiff(cols, names(t))] <- NA
    t[cols]
  })
  scores <- bind(tidy)
  diagnostics_out <- NULL
  if (length(diag))
    diagnostics_out <- list(n_runs = n_runs, seeds = seed0 + seq_len(n_runs) - 1L,
                            summary = compass_diagnostics_summary(bind(diag), seconds, n_runs))
  structure(list(fits = fits, scores = scores, groups = bind(groups),
                 filters = bind(filters), excluded = excluded, diagnostics = diagnostics_out,
                 note = paste("COMPASS FS, PFS and response probabilities are COMPASS",
                              "quantities, not cytoJointR sign probabilities.")),
            class = "cj_compass")
}

cj_plot_compass <- function(x, group = names(x$fits)[1], ...) {
  compass_require()
  if (!group %in% names(x$fits))
    stop("group must be one of: ", paste(names(x$fits), collapse = ", "), call. = FALSE)
  invisible(plot(x$fits[[group]], ...))
}
