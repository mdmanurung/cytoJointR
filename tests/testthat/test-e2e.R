# End-to-end integration tests covering full v1.0.0 workflows and harmonized API.

test_that("E2E 1: cell-level workflow from gating to fluorescence, c0eb, and COMPASS report", {
  sim <- cj_simulate_cells(n_donors = 10L, cells_per_sample = 500L,
                           markers = c("IFNG", "TNF", "IL2"),
                           missing_control = 0, seed = 42L)
  samples <- unique(sim$cells[c("sample_id", "donor_id", "condition")])
  samples$visit <- factor("v1")
  samples$parent_population <- "CD4"

  gate <- cj_gate(sim$cells, c("IFNG", "TNF", "IL2"), samples,
                  transform = "none", control = "unstim", method = "quantile")
  expect_s3_class(gate, "cj_gate")
  expect_s3_class(cj_plot_gate(gate), "ggplot")

  x <- cj_from_cells(sim$cells, samples = samples, gate = gate)
  expect_s3_class(x, "cj_data")
  expect_identical(nrow(x$contrasts), 10L)

  desc <- cj_describe(x)
  expect_true(all(c("net_percent", "net_percent_display", "display_only") %in% names(desc$patterns)))

  fs <- cj_scores_intensity(x, n_boot = 20L, level = 0.9, seed = 1L)
  expect_true(all(c("nicr", "nicr_lo", "nicr_hi", "poly_nicr", "fis") %in% names(fs)))
  expect_true(all(fs$nicr_lo <= fs$nicr_hi, na.rm = TRUE))

  eb <- cj_fit(x, method = "eb", n_draws = 300L, seed = 1L)
  eps <- c(RMS = 0.005, poly_absolute = 0.005, poly_marginal = 0.005,
           CPS = 0.02, CCS = 0.005, breadth = 0.05, marker_magnitude = 0.005)
  sc <- suppressMessages(cj_scores(eb, eps, level = 0.9, ccs_gate = NULL))
  expect_true(all(c("RMS", "CPS", "breadth", "poly_absolute", "poly_marginal") %in% sc$score))
  expect_s3_class(cj_plot_forest(sc, score = c("RMS", "CPS")), "ggplot")

  # Stand-in COMPASS with both Response(1) and max_gamma to verify distinct columns (D7)
  ct <- x$contrasts
  fake_cp <- data.frame(
    contrast_id = ct$contrast_id, donor_id = ct$donor_id, stimulation = ct$stimulation,
    visit = ct$visit, parent_population = ct$parent_population,
    compass_FS = 0.2, compass_PFS = 0.1,
    compass_response_degree1 = 0.25, compass_response_degree2 = 0.1,
    compass_max_gamma = ifelse(seq_len(nrow(ct)) <= 5L, 0.9, 0.1),
    control_source = "paired", control_fallback = FALSE, control_shift_check = NA_character_
  )
  rep <- cj_report_compass(x, magnitude_model = "c0eb", compass = fake_cp, n_draws = 300L, seed = 1L)
  expect_s3_class(rep, "cj_compass_report")
  expect_identical(rep$compass_call_max_gamma, seq_len(nrow(ct)) <= 5L)
  expect_true(all(!rep$compass_call_response))
  expect_identical(rep$compass_call, rep$compass_call_max_gamma)
  expect_s3_class(cj_plot_report(rep), "ggplot")
})

test_that("E2E 2: multi-visit counts with control=, N=0 control, visit_change, mimosa2, baseline_report", {
  sim <- cj_simulate_counts(n_donors = 12L, markers = c("IFNG", "TNF"),
                            visits = c("pre", "post"), stimulations = "CMV",
                            N = 2000L, seed = 7L)
  x <- sim$data
  # Zero out D01's pre control and verify derive_contrasts() treats it as missing (D2)
  x$counts["D01_pre_control", ] <- 0L
  x$samples$N[x$samples$sample_id == "D01_pre_control"] <- 0
  x$contrasts <- cytoJointR:::derive_contrasts(x$samples)
  expect_true(is.na(x$contrasts$control_sample_id[x$contrasts$contrast_id == "D01_pre_CD4_CMV"]))

  eb <- cj_fit(x, method = "eb", n_draws = 300L, seed = 1L)
  eps <- c(RMS = 0.005, poly_absolute = 0.005, poly_marginal = 0.005,
           CPS = 0.02, CCS = 0.005, breadth = 0.05, marker_magnitude = 0.005)
  vc <- suppressMessages(cj_visit_change(eb, eps, from = "pre", to = "post", level = 0.9))
  expect_true(all(c("donor", "population") %in% names(vc)))
  expect_true(is.na(vc$donor$estimate[vc$donor$donor_id == "D01" & vc$donor$score == "RMS"]))

  # Native MIMOSA2 ("drop" excludes D01; "marginal" keeps D01; "borrow" is withheld)
  mm_drop <- suppressMessages(cj_call_mimosa2(x, baseline_visit = "pre", missing_control = "drop"))
  expect_true("D01" %in% mm_drop$excluded$donor_id)
  mm_marg <- suppressMessages(cj_call_mimosa2(x, baseline_visit = "pre", missing_control = "marginal"))
  expect_identical(mm_marg$scores$control_source[mm_marg$scores$donor_id == "D01"], "marginal: u0 missing")
  expect_error(cj_call_mimosa2(x, missing_control = "borrow"), "should be one of")

  # Single-visit MIMOSA-like model
  mm1 <- suppressMessages(cj_call_mimosa(x, visit = "post"))
  expect_s3_class(mm1, "cj_call_mimosa")
  expect_error(cj_call_mimosa(x, visit = "post", missing_control = "borrow"), "should be")

  # Baseline report joins COMPASS + MIMOSA2 cleanly
  ct <- x$contrasts
  fake_cp <- list(scores = data.frame(
    contrast_id = ct$contrast_id, donor_id = ct$donor_id, stimulation = ct$stimulation,
    visit = ct$visit, parent_population = ct$parent_population,
    compass_FS = 0.1, compass_PFS = 0.05,
    compass_response_degree1 = 0.2,
    compass_max_gamma = ifelse(ct$visit == "post", 0.85, 0.1),
    control_source = "paired"
  ))
  br <- cj_report_baseline(x, compass = fake_cp, mimosa2 = mm_marg)
  expect_identical(nrow(br), 12L)
  expect_true(all(c("compass_call_max_gamma_followup", "compass_call_response_followup",
                    "compass_control_source_followup", "agreement") %in% names(br)))
  expect_true(all(br$compass_call_max_gamma_followup))
  expect_true(all(!br$compass_call_response_followup))
})

test_that("E2E 3: unified cj_fit(), cj_from_cells(thresholds=), cj_quickstart(), and empty contrasts", {
  sim <- cj_simulate_cells(n_donors = 4L, cells_per_sample = 200L, missing_control = 0, seed = 9L)
  samples <- unique(sim$cells[c("sample_id", "donor_id", "condition")])
  samples$visit <- factor("v1")
  samples$parent_population <- "CD4"

  # Manual thresholds directly in cj_from_cells() (replaced cj_from_events)
  x_man <- cj_from_cells(sim$cells, c("IFNG", "TNF", "IL2"), samples,
                         control = "unstim", thresholds = c(IFNG = 0, TNF = 0, IL2 = 0))
  expect_s3_class(x_man, "cj_data")

  # Unified cj_fit() defaults to Stan-free method = "eb" and supports "dirichlet"
  expect_true(all(c("method", "draw_level", "n_draws") %in% names(formals(cj_fit))))
  expect_false("level" %in% names(formals(cj_fit)))
  f_eb <- suppressWarnings(cj_fit(x_man, method = "eb", n_draws = 100L, seed = 1L))
  f_dir <- cj_fit(x_man, method = "dirichlet", n_draws = 100L, seed = 1L)
  expect_s3_class(f_eb, "cj_draws")
  expect_s3_class(f_dir, "cj_draws")

  # cj_quickstart() runs gating, intensity, and poly caller end-to-end
  qs <- cj_quickstart(sim$cells, c("IFNG", "TNF", "IL2"), samples, transform = "none",
                      control = "unstim", run = "poly", method = "quantile")
  expect_true(all(c("gate", "data", "description", "intensity", "poly") %in% names(qs)))
  expect_s3_class(qs$poly, "cj_call_poly")

  # Empty contrasts do not crash compass_resolve_controls()
  x0 <- cj_simulate_counts(n_donors = 3L, seed = 1L)$data
  x0$contrasts <- x0$contrasts[0, , drop = FALSE]
  res0 <- cytoJointR:::compass_resolve_controls(x0, "drop")
  expect_identical(nrow(res0$contrasts), 0L)
})

test_that("E2E 4: cj_call_poly() and cj_call_mimosa2(positive = 'all') feed harmonized columns into baseline_report", {
  sim <- cj_simulate_counts(n_donors = 12L, markers = c("IFNG", "TNF"),
                            visits = c("pre", "post"), stimulations = "CMV",
                            N = 2000L, seed = 11L)
  x <- sim$data
  pe <- cj_call_poly(x, visit = "post")
  expect_s3_class(pe, "cj_call_poly")
  expect_true(all(c("poly_FS", "poly_PFS", "poly_p_response", "poly_fdr", "poly_response",
                    "mirror_pfs_z", "mirror_response") %in% names(pe$scores)))

  mm_all <- cj_call_mimosa2(x, positive = "all", baseline_visit = "pre")
  expect_s3_class(mm_all, "cj_call_mimosa2")
  expect_true(all(c("mimosa2_FS", "mimosa2_PFS", "mimosa2_p_response",
                    "mimosa2_fdr", "mimosa2_response") %in% names(mm_all$scores)))
  expect_false(is.null(mm_all$subsets))

  ct <- x$contrasts
  fake_cp <- list(scores = data.frame(
    contrast_id = ct$contrast_id, donor_id = ct$donor_id, stimulation = ct$stimulation,
    visit = ct$visit, parent_population = ct$parent_population,
    compass_FS = 0.2, compass_PFS = 0.1, compass_response_degree1 = 0.2,
    compass_max_gamma = ifelse(ct$visit == "post", 0.9, 0.1), control_source = "paired"
  ))
  br <- cj_report_baseline(x, compass = fake_cp, mimosa2 = mm_all)
  expect_identical(nrow(br), 12L)
  expect_true(all(c("mimosa2_p_response", "mimosa2_fdr", "mimosa2_response", "agreement") %in% names(br)))
})
