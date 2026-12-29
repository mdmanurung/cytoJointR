# Single-visit MIMOSA (ADR 0005): stimulated and control sample of one visit per donor.
# Data: the hand-built set of helper-mimosa2.R, follow-up visit "post".

mimosa_counts <- function(x, visit = "post") {
  ifng <- x$counts[, "IFNG+ TNF-"]
  donors <- unique(x$samples$donor_id)
  id <- function(cond) paste(donors, visit, cond, sep = "_")
  n <- cbind(s = ifng[id("CMV")], u = ifng[id("control")])
  N <- matrix(20000, nrow(n), 2, dimnames = dimnames(n))
  rownames(n) <- rownames(N) <- donors
  list(n = n, N = N)
}

test_that("component log-likelihoods equal hand sums of beta-binomial terms", {
  n <- cbind(s = c(120, 30), u = c(20, 28)); N <- cbind(s = c(20000, 10000), u = c(20000, 10000))
  theta <- list(mu = c(0.006, 0.001), log_precision = c(5, 7))
  ll <- cytoJointR:::mimosa_component_loglik(theta, n, N)
  bb <- function(n, N, mu, phi) {
    a <- mu * phi; b <- (1 - mu) * phi
    lgamma(a + n) + lgamma(b + N - n) - lgamma(a + b + N) - (lgamma(a) + lgamma(b) - lgamma(a + b))
  }
  # R: stimulated at level 1, control at level 2. NR: both pooled at level 2.
  expect_equal(unname(ll[, "R"]), bb(n[, "s"], N[, "s"], 0.006, exp(5)) + bb(n[, "u"], N[, "u"], 0.001, exp(7)))
  expect_equal(unname(ll[, "NR"]), bb(n[, "s"] + n[, "u"], N[, "s"] + N[, "u"], 0.001, exp(7)))
})

test_that("the one-sided rule gives a donor whose stimulated proportion is not above control no response", {
  d <- mimosa_counts(mimosa2_data()$x)
  d$n[1, ] <- c(5, 50)  # stimulated below control
  fit <- cytoJointR:::mimosa_fit(d$n, d$N)
  expect_identical(unname(fit$p_response[1]), 0)
})

test_that("responders outrank non-responders and the fit converges", {
  dat <- mimosa2_data(); d <- mimosa_counts(dat$x)
  fit <- cytoJointR:::mimosa_fit(d$n, d$N)
  expect_true(fit$converged)
  resp <- names(fit$p_response) %in% dat$responders
  expect_gt(mean(fit$p_response[resp]), mean(fit$p_response[!resp]))
  expect_gt(fit$mu[1], fit$mu[2])
})

test_that("cytoJointR:::cj_call_mimosa() returns scores per donor with q-values and control_source", {
  dat <- mimosa2_data(); x <- dat$x
  mm <- cytoJointR:::cj_call_mimosa(x, visit = "post")
  expect_s3_class(mm, "cj_call_mimosa")
  s <- mm$scores
  expect_identical(nrow(s), 40L)
  expect_true(all(c("ns", "nu", "Ns", "Nu", "mimosa_p_response", "mimosa_fdr", "mimosa_response",
                    "control_source") %in% names(s)))
  expect_true(all(s$control_source == "paired"))
  d <- mimosa_counts(x)
  expect_equal(s$ns, unname(d$n[s$donor_id, "s"]))
  expect_identical(mm$groups$status, "fitted")
})

test_that("missing_control = 'drop' excludes missing controls and 'borrow' is withheld in v1.0.0", {
  x <- mimosa2_data()$x
  x$contrasts$control_sample_id[x$contrasts$contrast_id == "D07_post_CD4_CMV"] <- NA
  expect_false("D07" %in% suppressMessages(cytoJointR:::cj_call_mimosa(x, visit = "post")$scores$donor_id))
  expect_error(cytoJointR:::cj_call_mimosa(x, visit = "post", missing_control = "borrow"), "should be")
})

test_that("cytoJointR:::cj_call_mimosa() needs a visit when the data have several, and errors on an unknown one", {
  x <- mimosa2_data()$x
  expect_error(cytoJointR:::cj_call_mimosa(x), "visit")
  expect_error(cytoJointR:::cj_call_mimosa(x, visit = "nope"), "visit")
})

test_that("a group with every donor excluded gets a status row and keeps its stimulation", {
  x <- mimosa2_data()$x
  x$contrasts$control_sample_id <- NA
  mm <- suppressMessages(cytoJointR:::cj_call_mimosa(x, visit = "post"))
  expect_identical(mm$groups$stimulation, "CMV")
  expect_identical(mm$groups$parent_population, "CD4")
  expect_match(mm$groups$status, "fewer than 2")
  expect_identical(nrow(mm$excluded), 40L)
  expect_true(all(mm$excluded$reason == "no control sample"))
})
