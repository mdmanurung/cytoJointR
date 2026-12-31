# Tests for cj_report(type = "baseline") in both pure-MIT poly mode (default)
# and COMPASS mode.

stand_in_compass <- function(x, resp) {
  ct <- x$contrasts
  key <- paste(ct$donor_id, ct$visit)
  list(scores = data.frame(contrast_id = ct$contrast_id, donor_id = ct$donor_id, stimulation = ct$stimulation,
                           visit = ct$visit, parent_population = ct$parent_population,
                           compass_FS = 0.1, compass_PFS = 0.1,
                           compass_response_degree1 = unname(resp[key])))
}

test_that("cj_report(type = 'baseline') defaults to pure-MIT poly mode and preserves MIMOSA2 FS/PFS + state posteriors", {
  b <- mimosa2_data()
  mm <- cj_call_mimosa2(b$x, positive = "all")
  pe <- cj_call_poly(b$x)
  rep <- cj_report(b$x, type = "baseline", poly = pe, mimosa2 = mm)
  expect_identical(nrow(rep), 40L)
  expect_true(all(rep$visit == "post" & rep$baseline_visit == "pre"))
  expect_true(all(c("poly_FS_baseline", "poly_PFS_baseline", "poly_response_baseline",
                    "poly_FS_followup", "poly_PFS_followup", "poly_response_followup",
                    "mimosa2_FS", "mimosa2_PFS", "mimosa2_p_response", "mimosa2_response",
                    "mimosa2_p_boosted", "mimosa2_p_denovo", "mimosa2_p_control_drop",
                    "mimosa2_p_preexisting", "mimosa2_p_waned", "agreement") %in% names(rep)))
  expect_identical(levels(rep$agreement), cytoJointR:::BASELINE_POLY_AGREEMENT_LEVELS)
  expect_equal(rep$mimosa2_PFS[rep$donor_id == "D07"], mm$scores$mimosa2_PFS[mm$scores$donor_id == "D07"])
  expect_true(all(rep$agreement[rep$donor_id %in% b$responders] == "both"))

  # Also runs directly with zero precomputed objects and no COMPASS dependency
  rep_auto <- cj_report(b$x, type = "baseline")
  expect_identical(nrow(rep_auto), 40L)
  expect_true("poly_PFS_followup" %in% names(rep_auto))
  expect_true("mimosa2_PFS" %in% names(rep_auto))
})

test_that("cj_report(type = 'baseline') in poly mode labels pre_existing vs boosted donors", {
  set.seed(202)
  donors <- sprintf("D%02d", 1:30)
  grp <- c(rep("boosted", 10L), rep("pre_existing", 10L), rep("null", 10L))
  bits <- cytoJointR:::cj_bits(c("IFNG", "TNF"))
  deg <- rowSums(bits)
  rows <- list(); meta <- list()
  for (i in seq_along(donors)) {
    for (v in c("pre", "post")) {
      for (cond in c("control", "CMV")) {
        sid <- paste(donors[i], v, cond, sep = "_")
        p <- c(0, 0.001, 0.001, 1e-4)
        if (cond == "CMV" && grp[i] == "pre_existing") p[4] <- 0.004
        if (cond == "CMV" && grp[i] == "boosted" && v == "post") p[4] <- 0.004
        p[1] <- 1 - sum(p[-1])
        cnt <- as.integer(rmultinom(1L, 20000L, p)[, 1L])
        rows[[sid]] <- data.frame(sample_id = sid, IFNG = bits[, 1], TNF = bits[, 2], count = cnt)
        meta[[sid]] <- data.frame(sample_id = sid, donor_id = donors[i],
                                  visit = factor(v, levels = c("pre", "post")),
                                  parent_population = "CD4", condition = cond, N = 20000L)
      }
    }
  }
  x <- cj_data(do.call(rbind, rows), do.call(rbind, meta), c("IFNG", "TNF"))
  br <- cj_report(x, type = "baseline")
  cls <- setNames(as.character(br$agreement), br$donor_id)
  expect_gt(mean(cls[grp == "boosted"] == "both"), 0.8)
  expect_gt(mean(cls[grp == "pre_existing"] == "pre_existing"), 0.8)
  expect_gt(mean(cls[grp == "null"] == "neither"), 0.8)
})

test_that("cj_report_baseline joins both COMPASS visits to MIMOSA2 and classes every row", {
  b <- mimosa2_data()
  donors <- sprintf("D%02d", 1:40)
  post <- setNames(ifelse(donors %in% sprintf("D%02d", 1:27), 0.9, 0.1), paste(donors, "post"))
  pre <- setNames(ifelse(donors %in% sprintf("D%02d", 21:25), 0.9, 0.1), paste(donors, "pre"))
  comp <- stand_in_compass(b$x, c(post, pre))
  mm <- cj_call_mimosa2(b$x, positive = "any")
  rep <- cytoJointR:::cj_report_baseline(b$x, compass = comp, mimosa2 = mm)
  expect_identical(nrow(rep), 40L)
  expect_true(all(rep$visit == "post" & rep$baseline_visit == "pre"))
  cls <- setNames(as.character(rep$agreement), rep$donor_id)
  expect_true(all(cls[sprintf("D%02d", 1:20)] == "both"))
  expect_true(all(cls[sprintf("D%02d", 21:25)] == "pre_existing"))
  expect_true(all(cls[c("D26", "D27")] == "compass_only"))
  expect_true(all(cls[sprintf("D%02d", 28:40)] == "neither"))
  expect_equal(rep$compass_response_baseline[rep$donor_id == "D21"], 0.9)
  expect_equal(rep$compass_response_followup[rep$donor_id == "D30"], 0.1)
  expect_equal(rep$mimosa2_p_response[rep$donor_id == "D07"],
               mm$scores$mimosa2_p_response[mm$scores$donor_id == "D07"])
  expect_true("mimosa2_p_preexisting" %in% names(rep))
  expect_identical(levels(rep$agreement), cytoJointR:::BASELINE_AGREEMENT_LEVELS)

  # Passing both poly and compass errors cleanly
  expect_error(cj_report(b$x, type = "baseline", poly = cj_call_poly(b$x), compass = comp),
               "not both")
})

test_that("a donor MIMOSA2 left out, or without a baseline COMPASS call, is not assessed", {
  b <- mimosa2_data()
  x <- b$x
  x$contrasts$control_sample_id[x$contrasts$contrast_id == "D03_pre_CD4_CMV"] <- NA
  resp <- setNames(rep(0.9, 80), paste(rep(sprintf("D%02d", 1:40), 2), rep(c("post", "pre"), each = 40)))
  resp["D30 pre"] <- NA
  comp <- stand_in_compass(x, resp)
  rep <- suppressMessages(cytoJointR:::cj_report_baseline(x, compass = comp, mimosa2 = cj_call_mimosa2(x, positive = "any")))
  expect_identical(as.character(rep$agreement[rep$donor_id == "D03"]), "not_assessed")
  expect_true(is.na(rep$mimosa2_response[rep$donor_id == "D03"]))
  expect_identical(as.character(rep$agreement[rep$donor_id == "D30"]), "not_assessed")
})

test_that("cj_report_baseline runs real COMPASS when compass_args is supplied", {
  skip_if_not_installed("COMPASS")
  b <- mimosa2_data()
  rep <- suppressMessages(cytoJointR:::cj_report_baseline(b$x, compass_args = list(iterations = 400, replications = 2)))
  expect_identical(nrow(rep), 40L)
  expect_false(anyNA(rep$compass_response_followup))
  expect_false(anyNA(rep$compass_response_baseline))
  expect_true(all(c("mimosa2_FS", "mimosa2_PFS", "mimosa2_p_preexisting") %in% names(rep)))
})
