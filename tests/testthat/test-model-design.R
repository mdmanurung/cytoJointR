test_that("design has named columns, dropped empty cells and a parameter map", {
  sim <- cytoJointR:::cj_simulate_counts(n_donors = 4, markers = c("IFNG", "TNF", "IL2"),
                            stimulations = c("CMV", "SEB"), visits = c("v1", "v2"), seed = 1)
  d <- cytoJointR:::cj_design(sim$data)
  expect_equal(colnames(d$X), c("stim_CMV", "stim_SEB", "visit_v2",
                                "visit_v2:stim_CMV", "visit_v2:stim_SEB"))
  expect_equal(colnames(d$W), c("basal", "induced_CMV", "induced_SEB"))
  expect_equal(colnames(d$Bpair), c("IFNG:TNF", "IFNG:IL2", "TNF:IL2"))
  expect_equal(nrow(d$dv), 8)                                  # 4 donors x 2 visits
  expect_true(all(d$param_map$stan %in% d$param_map$stan[!duplicated(d$param_map$stan)]))
  expect_equal(d$param_map$label[d$param_map$stan == "gamma[4,2]"], "gamma[visit_v2:stim_CMV, TNF]")

  # a stimulation absent at the second visit loses its visit-by-stimulation column
  keep <- !(sim$data$samples$condition == "SEB" & sim$data$samples$visit == "v2")
  x <- sim$data
  x$samples <- x$samples[keep, ]; x$counts <- x$counts[keep, ]
  x$contrasts <- x$contrasts[x$contrasts$stim_sample_id %in% x$samples$sample_id, ]
  d2 <- cytoJointR:::cj_design(x)
  expect_equal(d2$dropped, "visit_v2:stim_SEB")
  expect_false("visit_v2:stim_SEB" %in% colnames(d2$X))
})

test_that("donor_visit is switched off for a single visit", {
  sim <- cytoJointR:::cj_simulate_counts(n_donors = 3, seed = 1)
  expect_message(d <- cytoJointR:::cj_design(sim$data, donor_visit = TRUE), "single visit")
  expect_equal(d$use_dv, 0L)
})

test_that("the R linear predictor matches a direct evaluation of the model", {
  sim <- cytoJointR:::cj_simulate_counts(n_donors = 3, markers = c("A", "B", "C"), donor_visit = TRUE,
                            visits = c("v1", "v2"), seed = 2)
  d <- sim$design; tr <- sim$truth
  eta <- cytoJointR:::m1_eta(d, tr)
  s <- 5L; k <- 8L                                            # all three markers positive
  de <- tr$tau * (tr$L_Omega %*% tr$z[, d$donor_of[s]])
  a <- tr$alpha + as.vector(d$X[s, ] %*% tr$gamma) +
    sum(d$W[s, ] * de) + tr$tau_u * tr$u_raw[d$dv_of[s]]
  th <- tr$theta0 + as.vector(d$Xs[s, ] %*% tr$delta)
  expect_equal(unname(eta[s, k]), sum(a) + sum(th), tolerance = 1e-12)
  expect_equal(unname(eta[, 1]), rep(0, nrow(eta)))           # eta_s0 = 0
})

test_that("two parent populations stop cj_design; cj_subset restores a valid one-population cj_data", {
  x <- cytoJointR:::cj_simulate_counts(n_donors = 3, seed = 1)$data
  two <- function(df, id = c("sample_id", "stim_sample_id", "control_sample_id", "contrast_id")) {
    df$parent_population <- "CD8"
    for (k in intersect(id, names(df))) df[[k]] <- paste0(df[[k]], "_CD8")
    df
  }
  x2 <- x
  x2$samples <- rbind(x$samples, two(x$samples))
  x2$contrasts <- rbind(x$contrasts, two(x$contrasts))
  x2$counts <- rbind(x$counts, `rownames<-`(x$counts, paste0(rownames(x$counts), "_CD8")))
  expect_error(cytoJointR:::cj_design(x2), "CD4, CD8.*cj_subset")
  expect_error(cytoJointR:::cj_prior_predict(x2, n_draws = 5), "cj_subset")
  y <- cytoJointR:::cj_subset(x2, "CD8")
  expect_s3_class(y, "cj_data")
  expect_equal(unique(y$samples$parent_population), "CD8")
  expect_s3_class(cytoJointR:::cj_design(y), "cj_design")
})
