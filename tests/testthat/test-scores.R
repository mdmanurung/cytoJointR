test_that("pattern contributions sum to the global score in every draw", {
  d <- cytoJointR:::cj_example_draws(n_draws = 15)
  eng <- cytoJointR:::score_engine(d, keep_patterns = TRUE)
  for (e in eng) for (sc in c("RMS", "CPS", "CCS"))
    expect_equal(unname(rowSums(e$contrib[, , sc])), unname(e$G[, sc]))
  # Posterior means reconcile too; interval bounds are never summed.
  pt <- cytoJointR:::cj_scores_patterns(d, c("RMS", "CPS", "CCS"), EPS)
  sc <- cj_scores(d, EPS)
  tot <- aggregate(estimate ~ contrast_id + score, pt, sum)
  ref <- merge(tot, sc[is.na(sc$marker), c("contrast_id", "score", "estimate")],
               by = c("contrast_id", "score"))
  expect_equal(ref$estimate.x, ref$estimate.y)
})

test_that("a shared control sample gives each contrast the same draw", {
  d <- cytoJointR:::cj_example_draws(n_draws = 10, stimulations = c("CMV", "SEB"))
  # Make SEB identical to CMV: both contrasts must then agree draw by draw.
  d$p[, "D1_v1_SEB", ] <- d$p[, "D1_v1_CMV", ]
  sd <- cytoJointR:::cj_score_draws(d)
  pick <- function(id) sd[sd$contrast_id == id & sd$score == "RMS", "value"]
  expect_identical(pick("D1_v1_CD4_CMV"), pick("D1_v1_CD4_SEB"))
  # And the value is the stimulated minus control mass in the SAME draw k.
  pos <- rowSums(d$bits) > 0
  by_hand <- rowSums(d$p[, "D1_v1_CMV", pos]) - rowSums(d$p[, "D1_v1_control", pos])
  expect_equal(pick("D1_v1_CD4_CMV"), unname(by_hand))
})

test_that("an IPF failure is flagged and kept, not dropped", {
  d <- cytoJointR:::cj_example_draws(n_draws = 20)
  real <- cytoJointR:::ipf_draws
  # Every 5th draw fails IPF in every contrast.
  testthat::local_mocked_bindings(ipf_draws = function(...) {
    r <- real(...)
    r$ok[seq_along(r$ok) %% 5 == 0] <- FALSE
    r
  })
  sd <- cytoJointR:::cj_score_draws(d, ccs_gate = NULL)
  expect_equal(nrow(sd), 20 * 12 * 9)  # nothing dropped: 12 contrasts, 9 score columns
  failed <- sd[sd$status == "ipf_failed", ]
  expect_true(nrow(failed) > 0 && all(is.na(failed$value)))
  expect_true(all(sd$value[sd$status == "ok"] |> is.finite()))
  s <- cj_scores(d, EPS, max_failure = 0.5, ccs_gate = NULL)
  expect_true(all(s$n_failed == 4))
  expect_true(all(s$status == "ok_with_failed_draws"))
  strict <- cj_scores(d, EPS, ccs_gate = NULL)  # 20% failed > default 1% tolerance
  expect_true(all(strict$status == "failure_tolerance_exceeded" & is.na(strict$estimate)))
})

test_that("the three epsilon probabilities sum to one", {
  s <- cj_scores(cytoJointR:::cj_example_draws(n_draws = 100), EPS, ccs_gate = NULL)
  expect_equal(s$p_positive + s$p_negative + s$p_negligible, rep(1, nrow(s)))
  expect_equal(unique(s$epsilon[s$score == "CPS"]), 0.02)
})

test_that("epsilon defaults to REPORT_EPSILON and must be named per score when supplied", {
  d <- cytoJointR:::cj_example_draws(n_draws = 10)
  expect_s3_class(suppressMessages(cj_scores(d)), "cj_scores")
  expect_error(cj_scores(d, 0.01), "named")
  expect_error(cj_scores(d, EPS[-1]), "lacks: RMS")
})

test_that("negative effects stay negative and are not clipped", {
  d <- cytoJointR:::cj_example_draws(n_draws = 100, effect = -0.5)
  sd <- cytoJointR:::cj_score_draws(d)
  expect_true(all(sd$value[sd$score == "RMS"] < 0))
  s <- cj_scores(d, EPS)
  rms <- s[s$score == "RMS", ]
  expect_true(all(rms$estimate < 0 & rms$p_negative == 1 & rms$p_positive == 0))
  pl <- cytoJointR:::cj_plot_forest(s, "RMS")
  expect_s3_class(pl, "ggplot")
  expect_true(all(ggplot2::layer_data(pl, 4)$x < 0))
})

test_that("a contrast without control is unavailable with a status, not bare NA", {
  d <- cytoJointR:::cj_example_draws(n_draws = 10, missing_control = "D1_v1_CD4_CMV")
  sd <- cytoJointR:::cj_score_draws(d, ccs_gate = NULL)
  expect_true(all(sd$status[sd$contrast_id == "D1_v1_CD4_CMV"] == "unavailable"))
  s <- cj_scores(d, EPS, ccs_gate = NULL)
  u <- s[s$contrast_id == "D1_v1_CD4_CMV", ]
  expect_true(all(u$status == "unavailable" & is.na(u$estimate)))
  expect_true(all(s$status[s$contrast_id != "D1_v1_CD4_CMV"] == "ok"))
})

test_that("cj_fit input adds raw counts to the pattern table", {
  d <- cytoJointR:::cj_example_draws(n_draws = 10)
  x <- example_data(d)
  fit <- cytoJointR:::new_cj_fit(x, d, NULL, NULL, NULL, NULL)
  pt <- cytoJointR:::cj_scores_patterns(fit, "RMS", EPS["RMS"])
  r <- pt[pt$contrast_id == "D1_v1_CD4_CMV", ][1, ]
  expect_equal(r$n_S, unname(x$counts["D1_v1_CMV", r$pattern]))
  expect_equal(r$n_U, unname(x$counts["D1_v1_control", r$pattern]))
  expect_equal(r$N_S, 1000)
  expect_false("n_U" %in% names(cytoJointR:::cj_scores_patterns(d, "RMS", EPS["RMS"])))
})

test_that("markers are labelled overlapping and plots build", {
  d <- cytoJointR:::cj_example_draws(n_draws = 20)
  expect_true(all(cytoJointR:::cj_scores_markers(d, 0.005)$overlapping))
  pt <- cytoJointR:::cj_scores_patterns(d, c("RMS", "CCS"), EPS, ccs_gate = NULL)
  expect_s3_class(cytoJointR:::cj_plot_response_heatmap(pt, "p_positive", score = "RMS"), "ggplot")
  expect_s3_class(cytoJointR:::cj_plot_response_heatmap(pt, "estimate", score = "CCS"), "ggplot")
  expect_s3_class(cytoJointR:::cj_plot_contributions(pt, "RMS", "D1_v1_CD4_CMV"), "ggplot")
})

test_that("cj_scores_patterns works when a score keeps a single pattern (two markers)", {
  d <- cytoJointR:::cj_example_draws(n_draws = 20, markers = c("IFNG", "TNF"))
  pt <- cytoJointR:::cj_scores_patterns(d, c("RMS", "CPS", "CCS"), EPS)
  expect_equal(sum(pt$score == "CPS" & pt$contrast_id == pt$contrast_id[1]), 1L)
  expect_true(all(c("RMS", "CPS", "CCS") %in% pt$score))
})

test_that("the forest caption counts unavailable and failure-tolerance contrasts separately", {
  s <- cj_scores(cytoJointR:::cj_example_draws(n_draws = 20, missing_control = "D1_v1_CD4_CMV"), EPS)
  hit <- s$contrast_id == "D2_v1_CD4_CMV"            # force a tolerance failure
  s$status[hit] <- "failure_tolerance_exceeded"
  s[hit, c("estimate", "lower", "upper")] <- NA
  pl <- cytoJointR:::cj_plot_forest(s, "RMS")
  expect_equal(ggplot2::get_labs(pl)$caption,
               "Not shown: unavailable (no control sample) 1; failed-draw tolerance exceeded 1")
  expect_false(any(c("D1_v1_CD4_CMV", "D2_v1_CD4_CMV") %in% pl$data$contrast_id))
})

test_that("CCS rows are flagged experimental in scores, draws and patterns", {
  d <- cytoJointR:::cj_example_draws(n_draws = 20)
  sc <- suppressMessages(cj_scores(d, EPS))
  sd <- cytoJointR:::cj_score_draws(d)
  pt <- cytoJointR:::cj_scores_patterns(d, c("RMS", "CCS"), EPS)
  for (o in list(sc, sd, pt)) expect_identical(o$experimental, o$score == "CCS")
})

test_that("cj_scores emits one experimental-CCS message per call", {
  d <- cytoJointR:::cj_example_draws(n_draws = 20)
  msgs <- character()
  withCallingHandlers(cj_scores(d, EPS),
                      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_length(msgs, 1L)
  expect_match(msgs, "CCS is experimental: not calibrated under donor heterogeneity; see ?cj_scores", fixed = TRUE)
})

test_that("plots label CCS as experimental", {
  d <- cytoJointR:::cj_example_draws(n_draws = 20)
  f <- cytoJointR:::cj_plot_forest(suppressMessages(cj_scores(d, EPS, ccs_gate = NULL)), score = c("RMS", "CCS"))
  expect_setequal(unique(f$data$panel), c("RMS", "CCS (experimental)"))
  pt <- cytoJointR:::cj_scores_patterns(d, "CCS", EPS, ccs_gate = NULL)
  expect_equal(cytoJointR:::cj_plot_contributions(pt)$labels$title, "CCS (experimental)")
  expect_null(cytoJointR:::cj_plot_contributions(cytoJointR:::cj_scores_patterns(d, "RMS", EPS))$labels$title)
})
