# Tests for cj_call_poly(), the internal two-component mimosa_fit() engine,
# and multi-subset cj_call_mimosa2(positive = "all") state posteriors & convergence.

poly_trial_data <- function(seed = 101L) {
  set.seed(seed)
  donors <- sprintf("D%02d", 1:40)
  group <- c(rep("boosted", 15L), rep("pre_existing", 10L), rep("waned", 5L), rep("null", 10L))
  markers <- c("IFNG", "TNF", "IL2")
  bits <- cytoJointR:::cj_bits(markers)
  deg <- rowSums(bits)
  N <- 20000L
  rows <- list(); meta <- list()
  for (i in seq_along(donors)) {
    bg1 <- exp(rnorm(3, log(0.002), 0.3))
    bg1_cmv <- bg1 * runif(3, 0.95, 1.15)
    for (v in c("pre", "post")) {
      for (cond in c("control", "CMV")) {
        sid <- paste(donors[i], v, cond, sep = "_")
        p <- rep(0, 8L)
        p[deg == 1L] <- if (cond == "CMV") bg1_cmv else bg1
        p[deg == 2L] <- 1e-4
        p[deg == 3L] <- 3e-5
        if (cond == "CMV" && group[i] == "pre_existing") {
          p[deg == 2L] <- p[deg == 2L] + 6e-4
          p[deg == 3L] <- p[deg == 3L] + 4e-4
        }
        if (cond == "CMV" && group[i] == "waned" && v == "pre") {
          p[deg == 2L] <- p[deg == 2L] + 6e-4
          p[deg == 3L] <- p[deg == 3L] + 4e-4
        }
        if (cond == "CMV" && group[i] == "boosted" && v == "post") {
          p[deg == 2L] <- p[deg == 2L] + 6e-4
          p[deg == 3L] <- p[deg == 3L] + 4e-4
        }
        p[1L] <- 1 - sum(p[-1L])
        cnt <- as.integer(rmultinom(1L, N, p)[, 1L])
        rows[[sid]] <- data.frame(sample_id = sid, IFNG = bits[, 1], TNF = bits[, 2],
                                  IL2 = bits[, 3], count = cnt)
        meta[[sid]] <- data.frame(sample_id = sid, donor_id = donors[i],
                                  visit = factor(v, levels = c("pre", "post")),
                                  parent_population = "CD4", condition = cond, N = N)
      }
    }
  }
  list(
    x = cytoJointR:::cj_from_counts(do.call(rbind, rows), do.call(rbind, meta), markers),
    group = setNames(group, donors)
  )
}

test_that("internal mimosa_fit() engine matches Beta-Binomial loglik and enforces one-sided rule", {
  n <- cbind(s = c(120, 30), u = c(20, 28)); N <- cbind(s = c(20000, 10000), u = c(20000, 10000))
  theta <- list(mu = c(0.006, 0.001), log_precision = c(5, 7))
  ll <- cytoJointR:::mimosa_component_loglik(theta, n, N)
  bb <- function(n, N, mu, phi) {
    a <- mu * phi; b <- (1 - mu) * phi
    lgamma(a + n) + lgamma(b + N - n) - lgamma(a + b + N) - (lgamma(a) + lgamma(b) - lgamma(a + b))
  }
  expect_equal(unname(ll[, "R"]), bb(n[, "s"], N[, "s"], 0.006, exp(5)) + bb(n[, "u"], N[, "u"], 0.001, exp(7)))
  expect_equal(unname(ll[, "NR"]), bb(n[, "s"] + n[, "u"], N[, "s"] + N[, "u"], 0.001, exp(7)))

  dat <- mimosa2_data()
  ifng <- dat$x$counts[, "IFNG+ TNF-"]
  donors <- unique(dat$x$samples$donor_id)
  id <- function(cond) paste(donors, "post", cond, sep = "_")
  nm <- cbind(s = ifng[id("CMV")], u = ifng[id("control")])
  Nm <- matrix(20000, nrow(nm), 2, dimnames = dimnames(nm))
  rownames(nm) <- rownames(Nm) <- donors
  nm[1, ] <- c(5, 50)
  fit <- cytoJointR:::mimosa_fit(nm, Nm)
  expect_true(fit$converged)
  expect_identical(unname(fit$p_response[1]), 0)
  expect_gt(fit$mu[1], fit$mu[2])
})

test_that("cj_call_poly() returns valid EB-FS, EB-PFS, mirror calls, and subsets", {
  dat <- poly_trial_data()
  pe <- cj_call_poly(dat$x, visit = "post")
  expect_s3_class(pe, "cj_call_poly")
  s <- pe$scores
  expect_identical(nrow(s), 40L)
  expect_true(all(c("poly_FS", "poly_PFS", "poly_p_response", "poly_fdr",
                    "poly_response", "mirror_pfs_z", "mirror_response") %in% names(s)))
  expect_true(all(s$poly_FS >= 0 & s$poly_FS <= 1))
  expect_true(all(s$poly_PFS >= 0 & s$poly_PFS <= 1))
  active <- dat$group[s$donor_id] %in% c("boosted", "pre_existing")
  expect_gt(mean(s$poly_PFS[active]), mean(s$poly_PFS[!active]) + 0.1)
  expect_gt(mean(s$mirror_pfs_z[active]), mean(s$mirror_pfs_z[!active]) + 1)
  expect_identical(nrow(pe$subsets), 280L)
})

test_that("cj_call_poly() excludes missing controls and handles zero-event stimulated samples", {
  dat <- poly_trial_data()
  x <- dat$x
  x$contrasts$control_sample_id[x$contrasts$contrast_id == "D01_post_CD4_CMV"] <- NA
  pe <- cj_call_poly(x, visit = "post")
  expect_identical(nrow(pe$scores), 39L)
  expect_identical(pe$excluded$donor_id, "D01")

  x2 <- dat$x
  x2$counts["D01_post_CMV", ] <- 0L
  x2$samples$N[x2$samples$sample_id == "D01_post_CMV"] <- 0
  pe2 <- cj_call_poly(x2, visit = "post")
  expect_true(all(is.finite(pe2$scores$mirror_pfs_z)))
  expect_true(all(is.finite(pe2$scores$poly_FS)))
})

test_that("cj_call_mimosa2(positive = 'all') exposes state posteriors and subset convergence counts", {
  dat <- poly_trial_data()
  mm <- cj_call_mimosa2(dat$x, positive = "all", baseline_visit = "pre", fdr = 0.01)
  expect_s3_class(mm, "cj_call_mimosa2")
  s <- mm$scores
  expect_identical(nrow(s), 40L)
  state_cols <- c("mimosa2_p_boosted", "mimosa2_p_denovo", "mimosa2_p_control_drop",
                  "mimosa2_p_preexisting", "mimosa2_p_waned", "mimosa2_top_subset")
  expect_true(all(c("mimosa2_FS", "mimosa2_PFS", "mimosa2_p_response",
                    "mimosa2_fdr", "mimosa2_response", state_cols) %in% names(s)))
  # Exact decomposition of responder probability from peak subset
  expect_equal(s$mimosa2_p_boosted + s$mimosa2_p_denovo + s$mimosa2_p_control_drop,
               s$mimosa2_p_response, tolerance = 1e-12)
  # Subsets table carries per-subset state posteriors
  expect_identical(nrow(mm$subsets), 280L)
  expect_true(all(c("p_boosted", "p_denovo", "p_control_drop", "p_preexisting", "p_waned") %in% names(mm$subsets)))
  # Groups table reports explicit subset convergence counts
  expect_true(all(c("n_subsets_total", "n_subsets_fitted", "n_subsets_converged",
                    "n_subsets_skipped", "status") %in% names(mm$groups)))
  expect_identical(mm$groups$n_subsets_total, 7L)
  expect_equal(mm$groups$n_subsets_fitted, 7L)
  expect_equal(mm$groups$n_subsets_converged, 7L)
  expect_identical(mm$groups$status, "fitted")

  g <- dat$group[s$donor_id]
  # Boosted donors are called; pre-existing, waned, and null donors are not
  expect_gt(mean(s$mimosa2_response[g == "boosted"]), 0.85)
  expect_lt(mean(s$mimosa2_response[g == "pre_existing"]), 0.15)
  expect_lt(mean(s$mimosa2_response[g == "waned"]), 0.15)
  expect_lt(mean(s$mimosa2_response[g == "null"]), 0.15)
  expect_gt(mean(s$mimosa2_PFS[g == "boosted"]), mean(s$mimosa2_PFS[g == "pre_existing"]) + 0.1)
  # Component state posteriors separate pre-existing and waned donors cleanly
  expect_gt(mean(s$mimosa2_p_preexisting[g == "pre_existing"]), 0.9)
  expect_gt(mean(s$mimosa2_p_waned[g == "waned"]), 0.9)
})
