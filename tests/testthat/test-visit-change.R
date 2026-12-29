test_that("visit change is the per-draw difference of net scores", {
  d <- cytoJointR:::cj_example_draws(n_draws = 30)
  vc <- cj_visit_change(d, from = "v1", to = "v2", epsilon = EPS)
  sd <- cytoJointR:::cj_score_draws(d, ccs_gate = NULL)
  one <- function(id) sd$value[sd$contrast_id == id & sd$score == "CCS"]
  delta <- one("D2_v2_CD4_SEB") - one("D2_v1_CD4_SEB")
  r <- vc$donor[vc$donor$donor_id == "D2" & vc$donor$stimulation == "SEB" &
                  vc$donor$score == "CCS", ]
  expect_equal(r$estimate, mean(delta))
  expect_equal(r$p_positive, mean(delta > EPS[["CCS"]]))
  # Equal donor weights: the population mean is the mean of donor means.
  pop <- vc$population[vc$population$stimulation == "SEB" & vc$population$score == "CCS", ]
  donors <- vc$donor[vc$donor$stimulation == "SEB" & vc$donor$score == "CCS", ]
  expect_equal(pop$estimate, mean(donors$estimate))
  expect_match(pop$target, "observed-donor average")
})

test_that("an unavailable contrast propagates to visit change", {
  d <- cytoJointR:::cj_example_draws(n_draws = 10, missing_control = "D1_v2_CD4_CMV")
  vc <- cj_visit_change(d, from = "v1", to = "v2", epsilon = EPS)
  u <- vc$donor[vc$donor$donor_id == "D1" & vc$donor$stimulation == "CMV", ]
  expect_true(all(u$status == "unavailable" & is.na(u$estimate) & !is.na(u$reason)))
  ok <- vc$donor[vc$donor$donor_id == "D2" & vc$donor$stimulation == "CMV", ]
  expect_true(all(ok$status == "ok"))
  pop <- vc$population[vc$population$stimulation == "CMV", ]
  expect_true(all(pop$n_donors == 2 & pop$n_donors_unavailable == 1))
  # All donors unavailable -> population unavailable too.
  d2 <- cytoJointR:::cj_example_draws(n_draws = 10, n_donors = 1, missing_control = "D1_v1_CD4_CMV")
  expect_true(all(cj_visit_change(d2, from = "v1", to = "v2", epsilon = EPS)$population$status[
    cj_visit_change(d2, from = "v1", to = "v2", epsilon = EPS)$population$stimulation == "CMV"] == "unavailable"))
})

test_that("from and to must be distinct visit levels", {
  d <- cytoJointR:::cj_example_draws(n_draws = 5)
  expect_error(cj_visit_change(d, from = "v1", to = "v1", epsilon = EPS), "different")
  expect_error(cj_visit_change(d, from = "v1", to = "v9", epsilon = EPS), "visit levels")
})
