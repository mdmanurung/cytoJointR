# Tests for cj_call_poly() (EB-FS/PFS + mirrored-negative null) and cj_call_mimosa2(positive = "all").

poly_trial_data <- function(seed = 101L) {
  set.seed(seed)
  donors <- sprintf("D%02d", 1:40)
  group <- c(rep("boosted", 20L), rep("pre_existing", 10L), rep("null", 10L))
  markers <- c("IFNG", "TNF", "IL2")
  bits <- cytoJointR:::cj_bits(markers)
  deg <- rowSums(bits)
  N <- 20000L
  rows <- list(); meta <- list()
  for (i in seq_along(donors)) {
    bg1 <- exp(rnorm(3, log(0.002), 0.3))
    bg1_cmv <- bg1 * runif(3, 0.95, 1.15) # stable across pre & post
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

test_that("cj_call_poly() returns valid EB-FS, EB-PFS, mirror calls, and subsets", {
  dat <- poly_trial_data()
  pe <- cj_call_poly(dat$x, visit = "post")
  expect_s3_class(pe, "cj_call_poly")
  expect_output(print(pe), "cj_call_poly:")
  s <- pe$scores
  expect_identical(nrow(s), 40L)
  expect_true(all(c("poly_FS", "poly_PFS", "poly_p_response", "poly_fdr", "poly_response",
                    "mirror_pfs_z", "mirror_tau", "mirror_response") %in% names(s)))
  expect_true(all(s$poly_FS >= 0 & s$poly_FS <= 1))
  expect_true(all(s$poly_PFS >= 0 & s$poly_PFS <= 1))
  # Active (boosted + pre_existing) at post outrank null donors clearly
  active <- dat$group[s$donor_id] != "null"
  expect_gt(mean(s$poly_PFS[active]), mean(s$poly_PFS[!active]) + 0.1)
  expect_gt(mean(s$mirror_pfs_z[active]), mean(s$mirror_pfs_z[!active]) + 1)
  # Subsets table has 40 donors x 7 non-null patterns = 280 rows
  expect_identical(nrow(pe$subsets), 280L)
})

test_that("cj_call_poly() excludes donors with missing controls cleanly", {
  dat <- poly_trial_data()
  x <- dat$x
  x$contrasts$control_sample_id[x$contrasts$contrast_id == "D01_post_CD4_CMV"] <- NA
  pe <- cj_call_poly(x, visit = "post")
  expect_identical(nrow(pe$scores), 39L)
  expect_identical(pe$excluded$donor_id, "D01")
})

test_that("cj_call_poly() stays finite when a stimulated sample has zero events", {
  dat <- poly_trial_data()
  x <- dat$x
  x$counts["D01_post_CMV", ] <- 0L
  x$samples$N[x$samples$sample_id == "D01_post_CMV"] <- 0
  pe <- cj_call_poly(x, visit = "post")
  expect_true(all(is.finite(pe$scores$mirror_pfs_z)))
  expect_true(all(is.finite(pe$scores$poly_FS)))
})

test_that("cj_call_mimosa2(positive = 'all') separates polyfunctional boosts from pre-existing and null", {
  dat <- poly_trial_data()
  mm <- cj_call_mimosa2(dat$x, positive = "all", baseline_visit = "pre", fdr = 0.01)
  expect_s3_class(mm, "cj_call_mimosa2")
  s <- mm$scores
  expect_identical(nrow(s), 40L)
  expect_true(all(c("mimosa2_FS", "mimosa2_PFS", "mimosa2_p_response",
                    "mimosa2_fdr", "mimosa2_response") %in% names(s)))
  expect_identical(nrow(mm$subsets), 280L)
  g <- dat$group[s$donor_id]
  # Boosted donors are called; pre-existing and null donors are not
  expect_gt(mean(s$mimosa2_response[g == "boosted"]), 0.85)
  expect_lt(mean(s$mimosa2_response[g == "pre_existing"]), 0.15)
  expect_lt(mean(s$mimosa2_response[g == "null"]), 0.15)
  expect_gt(mean(s$mimosa2_PFS[g == "boosted"]), mean(s$mimosa2_PFS[g == "pre_existing"]) + 0.1)
})
