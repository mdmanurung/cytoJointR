# End-to-end integration tests exercising all 12 public exports + S3 plot() methods.

test_that("E2E 1: complete cell-level workflow using only the 12 public exports + S3 plot()", {
  sim <- cj_simulate(n_donors = 10L, markers = c("IFNG", "TNF", "IL2"),
                     type = "cells", cells_per_sample = 500L,
                     missing_control = 0, seed = 42L)
  samples <- unique(sim$cells[c("sample_id", "donor_id", "condition")])
  samples$visit <- factor("v1")
  samples$parent_population <- "CD4"

  gate <- cj_gate(sim$cells, c("IFNG", "TNF", "IL2"), samples,
                  transform = "none", control = "unstim", method = "quantile")
  expect_s3_class(gate, "cj_gate")
  expect_s3_class(plot(gate), "ggplot")

  x <- cj_data(sim$cells, samples, gate = gate)
  expect_s3_class(x, "cj_data")
  expect_s3_class(plot(x), "ggplot")
  expect_s3_class(plot(x, type = "heatmap"), "ggplot")

  desc <- cj_describe(x)
  expect_true(all(c("net_percent", "net_percent_display", "display_only") %in% names(desc$patterns)))

  # Intensity scores via unified cj_scores(by = "intensity")
  fs <- cj_scores(x, by = "intensity", n_boot = 20L, seed = 1L)
  expect_true(all(c("nicr", "nicr_lo", "nicr_hi", "poly_nicr", "fis") %in% names(fs)))
  expect_true(all(fs$nicr_lo <= fs$nicr_hi, na.rm = TRUE))

  # Fast Stan-free EB fit + all cj_scores() views + S3 plot()
  fit <- cj_fit(x, n_draws = 300L, seed = 1L)
  sc <- suppressMessages(cj_scores(fit, ccs_gate = NULL))
  expect_s3_class(sc, "cj_scores")
  expect_s3_class(plot(sc, score = c("RMS", "CPS")), "ggplot")
  mk <- cj_scores(fit, by = "marker")
  expect_true(all(mk$overlapping))
  pt <- suppressMessages(cj_scores(fit, by = "pattern", score = "RMS"))
  expect_true("pattern" %in% names(pt))
  expect_s3_class(plot(pt, value = "p_positive"), "ggplot")
  dr <- cj_scores(fit, by = "draws", ccs_gate = NULL)
  expect_true("draw_id" %in% names(dr))

  # Fast MIT polyfunctional caller
  pe <- cj_call_poly(x)
  expect_s3_class(pe, "cj_call_poly")
  expect_true(all(c("poly_FS", "poly_PFS", "poly_p_response", "poly_fdr",
                    "poly_response", "mirror_pfs_z", "mirror_response") %in% names(pe$scores)))

  # Joint COMPASS report + S3 plot()
  ct <- x$contrasts
  fake_cp <- data.frame(
    contrast_id = ct$contrast_id, donor_id = ct$donor_id, stimulation = ct$stimulation,
    visit = ct$visit, parent_population = ct$parent_population,
    compass_FS = 0.2, compass_PFS = 0.1,
    compass_response_degree1 = 0.25, compass_response_degree2 = 0.1,
    compass_max_gamma = ifelse(seq_len(nrow(ct)) <= 5L, 0.9, 0.1),
    control_source = "paired", control_fallback = FALSE, control_shift_check = NA_character_
  )
  rep <- cj_report(x, type = "compass", compass = fake_cp, n_draws = 300L, seed = 1L)
  expect_s3_class(rep, "cj_compass_report")
  expect_identical(rep$compass_call_max_gamma, seq_len(nrow(ct)) <= 5L)
  expect_true(all(!rep$compass_call_response))
  expect_s3_class(plot(rep), "ggplot")
})

test_that("E2E 2: multi-visit counts, N=0 control, cj_visit_change, cj_call_mimosa2, cj_report('baseline')", {
  sim <- cj_simulate(n_donors = 12L, markers = c("IFNG", "TNF"), type = "counts",
                     visits = c("pre", "post"), stimulations = "CMV",
                     N = 2000L, seed = 7L)
  x <- sim$data
  x$counts["D01_pre_control", ] <- 0L
  x$samples$N[x$samples$sample_id == "D01_pre_control"] <- 0
  x$contrasts <- cytoJointR:::derive_contrasts(x$samples)
  expect_true(is.na(x$contrasts$control_sample_id[x$contrasts$contrast_id == "D01_pre_CD4_CMV"]))

  fit <- cj_fit(x, n_draws = 300L, seed = 1L)
  vc <- suppressMessages(cj_visit_change(fit, from = "pre", to = "post"))
  expect_true(all(c("donor", "population") %in% names(vc)))
  expect_true(is.na(vc$donor$estimate[vc$donor$donor_id == "D01" & vc$donor$score == "RMS"]))

  # Default positive = "all" (multi-subset polyfunctional MIMOSA2)
  mm_all <- suppressMessages(cj_call_mimosa2(x, baseline_visit = "pre", missing_control = "marginal"))
  expect_s3_class(mm_all, "cj_call_mimosa2")
  expect_true(all(c("mimosa2_FS", "mimosa2_PFS", "mimosa2_p_response",
                    "mimosa2_fdr", "mimosa2_response") %in% names(mm_all$scores)))
  expect_identical(mm_all$scores$control_source[mm_all$scores$donor_id == "D01"], "marginal: u0 missing")
  expect_false(is.null(mm_all$subsets))

  ct <- x$contrasts
  fake_cp <- list(scores = data.frame(
    contrast_id = ct$contrast_id, donor_id = ct$donor_id, stimulation = ct$stimulation,
    visit = ct$visit, parent_population = ct$parent_population,
    compass_FS = 0.2, compass_PFS = 0.1, compass_response_degree1 = 0.2,
    compass_max_gamma = ifelse(ct$visit == "post", 0.9, 0.1), control_source = "paired"
  ))
  br_poly <- cj_report(x, type = "baseline", mimosa2 = mm_all)
  expect_identical(nrow(br_poly), 12L)
  expect_true(all(c("poly_PFS_baseline", "poly_PFS_followup", "mimosa2_PFS",
                    "mimosa2_p_preexisting", "agreement") %in% names(br_poly)))
  br <- cj_report(x, type = "baseline", compass = fake_cp, mimosa2 = mm_all)
  expect_identical(nrow(br), 12L)
  expect_true(all(c("compass_call_max_gamma_followup", "compass_call_response_followup",
                    "mimosa2_PFS", "mimosa2_p_preexisting", "mimosa2_response", "agreement") %in% names(br)))
})

test_that("E2E 3: cj_data() dispatches on counts, cells with thresholds, and cj_data subsetting", {
  counts <- expand.grid(sample_id = c("D1_ctrl", "D1_cmv"), IFNG = 0:1, TNF = 0:1,
                        stringsAsFactors = FALSE)
  counts$count <- c(900L, 800L, 50L, 90L, 30L, 60L, 20L, 50L)
  samples <- data.frame(sample_id = c("D1_ctrl", "D1_cmv"), donor_id = "D1",
                        visit = factor("v1"), parent_population = "CD4",
                        condition = c("DMSO", "CMV"))
  x_cnt <- cj_data(counts, samples, c("IFNG", "TNF"), control = "DMSO")
  expect_s3_class(x_cnt, "cj_data")
  expect_identical(cj_data(x_cnt, population = "CD4")$samples$parent_population, c("CD4", "CD4"))

  sim <- cj_simulate(n_donors = 4L, type = "cells", cells_per_sample = 200L,
                     missing_control = 0, seed = 9L)
  s_cell <- unique(sim$cells[c("sample_id", "donor_id", "condition")])
  s_cell$visit <- factor("v1"); s_cell$parent_population <- "CD4"
  x_th <- cj_data(sim$cells, s_cell, c("IFNG", "TNF", "IL2"),
                  control = "unstim", thresholds = c(IFNG = 0, TNF = 0, IL2 = 0))
  expect_s3_class(x_th, "cj_data")
  expect_s3_class(cj_fit(x_th, method = "dirichlet", n_draws = 50L, seed = 1L), "cj_draws")
})
