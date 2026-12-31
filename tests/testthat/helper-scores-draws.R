# Shared test fixtures and helpers (test-only; not shipped in package R/).
EPS <- c(RMS = 0.005, poly_absolute = 0.005, poly_marginal = 0.005, CPS = 0.02,
         CCS = 0.005, breadth = 0.05, marker_magnitude = 0.005)

cj_example <- function() {
  s <- expand.grid(sample_id = c("D1_ctrl", "D1_cmv", "D2_ctrl", "D2_cmv"), IFNG = 0:1, TNF = 0:1,
                   stringsAsFactors = FALSE)
  s$count <- c(900, 800, 950, 700, 50, 90, 30, 120, 30, 60, 15, 100, 20, 50, 5, 80)
  samples <- data.frame(
    sample_id = c("D1_ctrl", "D1_cmv", "D2_ctrl", "D2_cmv"), donor_id = rep(c("D1", "D2"), each = 2),
    visit = factor("v1"), parent_population = "CD4", condition = c("control", "CMV"))
  cytoJointR:::cj_from_counts(s, samples, c("IFNG", "TNF"))
}

cj_example_draws <- function(n_donors = 3, n_draws = 200, markers = c("IFNG", "TNF", "IL2"),
                             effect = 1, visits = c("v1", "v2"),
                             stimulations = c("CMV", "SEB"), missing_control = character(),
                             seed = 1) {
  set.seed(seed)
  bits <- cytoJointR:::cj_bits(markers)
  grid <- expand.grid(donor_id = paste0("D", seq_len(n_donors)), visit = visits,
                      condition = c(cytoJointR:::CONTROL_CONDITION, stimulations),
                      stringsAsFactors = FALSE)
  grid$visit <- factor(grid$visit, levels = visits)
  grid$sample_id <- paste(grid$donor_id, grid$visit, grid$condition, sep = "_")
  samples <- data.frame(sample_id = grid$sample_id, donor_id = grid$donor_id,
                        visit = grid$visit, parent_population = "CD4",
                        condition = grid$condition, N = 1000, stringsAsFactors = FALSE)
  contrasts <- cytoJointR:::derive_contrasts(samples)
  contrasts$control_sample_id[contrasts$contrast_id %in% missing_control] <- NA_character_
  shift <- ifelse(samples$condition == cytoJointR:::CONTROL_CONDITION, 0,
                  effect * as.integer(samples$visit))
  inter <- bits[, 1] * bits[, 2]
  base <- t(vapply(shift, function(s) drop(bits %*% rep(-2 + s, length(markers))) + 0.5 * inter,
                   numeric(nrow(bits))))
  logp <- array(rep(base, each = n_draws), c(n_draws, nrow(samples), nrow(bits)))
  logp <- logp + array(rnorm(length(logp), sd = 0.1), dim(logp))
  p <- exp(logp)
  p <- p / array(apply(p, c(1, 2), sum), dim(p))
  dimnames(p) <- list(NULL, samples$sample_id, cytoJointR:::pattern_labels(bits))
  cytoJointR:::new_cj_draws(
    p, samples, contrasts, bits,
    list(engine_id = "synthetic", model_id = "example", seed = as.integer(seed),
         n_draws = as.integer(n_draws), draw_kind = "in_sample_donor_conditional")
  )
}

example_data <- function(d, seed = 2) {
  set.seed(seed)
  K <- dim(d$p)[3]
  counts <- t(vapply(seq_len(nrow(d$samples)), function(i)
    rmultinom(1, d$samples$N[i], colMeans(d$p[, i, ]))[, 1], numeric(K)))
  storage.mode(counts) <- "integer"
  dimnames(counts) <- list(d$samples$sample_id, dimnames(d$p)[[3]])
  cytoJointR:::new_cj_data(counts, d$samples, d$contrasts, d$bits)
}

cj_simulate_gate_cells <- function(profile = "clean", markers = c("A", "B", "C", "D"),
                                   samples_per_batch = 4L, cells_per_sample = 3000L, batches = 1L,
                                   batch_shift = 0, batch_scale = 0, control_pos = NULL,
                                   stim_pos = 0.2, pos_mu = 14, seed = 1L) {
  profile <- match.arg(profile, c("clean", "skewed", "very_skewed", "t", "wide_background"), several.ok = TRUE)
  profile <- rep_len(profile, length(markers))
  if (is.null(control_pos)) control_pos <- ifelse(profile == "wide_background", 0.07, 0.0005)
  control_pos <- rep_len(control_pos, length(markers))
  stim_pos <- rep_len(stim_pos, length(markers))
  set.seed(seed)
  bnames <- sprintf("B%d", seq_len(batches))
  off <- matrix(stats::rnorm(batches * length(markers), 0, batch_shift), batches, dimnames = list(bnames, markers))
  wid <- exp(matrix(stats::rnorm(batches * length(markers), 0, batch_scale), batches, dimnames = list(bnames, markers)))
  grid <- expand.grid(rep = seq_len(samples_per_batch), condition = c("unstim", "stim"), batch = bnames,
                      stringsAsFactors = FALSE)
  grid$sample_id <- sprintf("S%03d_%s", seq_len(nrow(grid)), grid$condition)
  grid$donor_id <- sprintf("%s_D%02d", grid$batch, grid$rep)
  one <- function(g) {
    n <- cells_per_sample
    d <- data.frame(sample_id = rep(g$sample_id, n), donor_id = rep(g$donor_id, n),
                    condition = rep(g$condition, n), batch = rep(g$batch, n))
    for (j in seq_along(markers)) {
      m <- markers[[j]]
      p <- if (g$condition == "stim") stim_pos[[j]] else control_pos[[j]]
      pos <- stats::runif(n) < p
      neg <- switch(profile[[j]],
        t = stats::rt(n, 4),
        skewed = stats::rnorm(n) + (stats::runif(n) < 0.45) * stats::rexp(n, 1 / 0.9),
        very_skewed = stats::rnorm(n) + (stats::runif(n) < 0.8) * stats::rexp(n, 1 / 2.5),
        stats::rnorm(n))
      if (profile[[j]] == "wide_background") {
        strong <- if (g$condition == "stim") stats::runif(n) < stim_pos[[j]] else rep(FALSE, n)
        weak <- stats::runif(n) < control_pos[[j]]
        pos <- strong | weak
        x <- ifelse(strong, stats::rnorm(n, pos_mu, 3), ifelse(weak, stats::rnorm(n, 3.5, 1.2), neg))
      } else {
        x <- ifelse(pos, stats::rnorm(n, pos_mu, 3), neg)
      }
      d[[m]] <- off[g$batch, m] + wid[g$batch, m] * x
      d[[paste0("truth_", m)]] <- pos
    }
    d
  }
  cells <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) one(grid[i, ])))
  list(cells = cells, samples = grid[c("sample_id", "donor_id", "condition", "batch")])
}
