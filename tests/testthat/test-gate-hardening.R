# cj_gate(): by = batch, QC flags, and scale-free cofactor = "auto".

gh_sim <- function(profile, markers = "M", batches = 1L, shift = 0, scale = 0, seed = 1, ...) {
  cj_simulate_gate_cells(profile, markers, samples_per_batch = 3, cells_per_sample = 2500,
                         batches = batches, batch_shift = shift, batch_scale = scale, seed = seed, ...)
}
gh_gate <- function(s, markers = "M", ...) {
  cj_gate(s$cells, markers, s$samples, transform = "none", control = "unstim", ...)
}
gh_kappa <- function(call, truth) {
  po <- mean(call == truth)
  pe <- mean(call) * mean(truth) + (1 - mean(call)) * (1 - mean(truth))
  (po - pe) / (1 - pe)
}

test_that("defaults are unchanged and the result gains qc, without batch fields", {
  s <- gh_sim("clean")
  g <- gh_gate(s)
  expect_identical(g$method, "tail")
  ctrl <- s$cells$M[s$cells$condition == "unstim"]
  pk <- cytoJointR:::gate_peak(ctrl)
  expect_equal(g$thresholds[["M"]], pk[["mode"]] + qnorm(0.999) * pk[["spread"]])
  expect_null(g$by)
  expect_null(g$batch_thresholds)
  expect_s3_class(g$qc, "data.frame")
  expect_false(any(g$qc$cut_in_broad_tail, g$qc$high_control_positive))
})

test_that("by = batch finds each batch's own cut and tracks batch offsets", {
  s <- gh_sim("clean", batches = 3, shift = 2, seed = 4)
  g <- gh_gate(s, by = "batch")
  expect_identical(g$by, "batch")
  expect_identical(rownames(g$batch_thresholds), c("B1", "B2", "B3"))
  off <- tapply(s$cells$M[s$cells$condition == "unstim"], s$cells$batch[s$cells$condition == "unstim"], median)
  expect_identical(order(g$batch_thresholds[, "M"]), order(unname(off)))
  expect_equal(g$thresholds[["M"]], gh_gate(s)$thresholds[["M"]])
  k <- vapply(1:4, function(i) {
    s <- gh_sim("clean", batches = 3, shift = 3, seed = 20 + i)
    g <- gh_gate(s, by = "batch")
    tr <- s$cells$truth_M
    c(pool = gh_kappa(s$cells$M > g$thresholds[["M"]], tr),
      batch = gh_kappa(s$cells$M > g$batch_thresholds[s$cells$batch, "M"], tr))
  }, c(pool = 0, batch = 0))
  expect_gt(mean(k["batch", ]), 0.97)
  expect_gt(mean(k["batch", ]), mean(k["pool", ]) + 0.05)
  expect_gt(g$batch_n_control[["B1"]], 0)
})

test_that("cj_data applies the per-batch cuts and computes batch-relative excess sums", {
  s <- gh_sim("clean", batches = 3, shift = 2, seed = 4)
  samp <- s$samples
  samp$visit <- factor("v1"); samp$parent_population <- "CD4"
  g <- gh_gate(s, by = "batch", method = "quantile")
  x <- cj_data(s$cells, samples = samp, gate = g)
  call <- s$cells$M > g$batch_thresholds[s$cells$batch, "M"]
  by_sample <- tapply(call, s$cells$sample_id, sum)
  expect_equal(unname(x$counts[names(by_sample), 2L]), unname(as.integer(by_sample)))
  i <- s$cells$sample_id == rownames(x$counts)[3]
  expect_equal(sum(x$intensity$sx[3, , "M"]), sum(s$cells$M[i] - g$batch_thresholds[s$cells$batch[i], "M"]))
})

test_that("batches with too few control events warn and use the pooled cut", {
  s <- gh_sim("clean", batches = 3, shift = 1, seed = 5)
  keep <- !(s$cells$batch == "B3" & s$cells$condition == "unstim" &
              ave(seq_len(nrow(s$cells)), s$cells$sample_id, FUN = seq_along) > 100)
  s$cells <- s$cells[keep, ]
  expect_warning(g <- gh_gate(s, by = "batch"), "B3")
  expect_equal(g$batch_thresholds["B3", "M"], g$thresholds[["M"]])
  expect_match(g$notes, "B3")
})

test_that("by input is checked", {
  s <- gh_sim("clean")
  expect_error(gh_gate(s, by = "nope"), "column of samples")
  expect_error(gh_gate(s, method = "manual", thresholds = c(M = 1), by = "batch"), "not used with")
  s2 <- s; s2$samples$batch[1] <- NA
  expect_error(gh_gate(s2, by = "batch"), "control sample")
})

test_that("QC flags: silent on a clean marker, firing on heavy-tailed and wide-background markers", {
  clean <- gh_gate(gh_sim("clean"))$qc
  expect_false(clean$high_control_positive)
  expect_false(clean$cut_in_broad_tail)
  wide <- gh_gate(gh_sim("wide_background"))$qc
  expect_true(wide$high_control_positive)
  expect_gt(wide$pct_control_pos_tailrule, 1)
  sk <- gh_gate(gh_sim("very_skewed"))$qc
  expect_true(sk$high_control_positive)
  expect_true(sk$cut_in_broad_tail)
  lax <- gh_gate(gh_sim("wide_background"), qc_thresholds = c(max_control_pos = 0.5))$qc
  expect_false(lax$high_control_positive)
  expect_error(gh_gate(gh_sim("clean"), qc_thresholds = c(bad = 1)), "qc_thresholds")
})

test_that("batch_cut_spread fires with batch offsets and stays quiet without", {
  shifted <- gh_gate(gh_sim("clean", batches = 4, shift = 2, seed = 6), by = "batch")$qc
  expect_true(shifted$batch_cut_spread_flag)
  quiet <- gh_gate(gh_sim("clean", batches = 4, shift = 0, seed = 6), by = "batch")$qc
  expect_false(quiet$batch_cut_spread_flag)
  expect_true(is.na(gh_gate(gh_sim("clean"))$qc$batch_cut_spread))
})

test_that("print and plot show the flags", {
  g <- gh_gate(gh_sim("very_skewed", batches = 2, shift = 1))
  out <- capture.output(print(g))
  expect_true(any(grepl("high_control_positive", out)))
  gb <- gh_gate(gh_sim("clean", batches = 2, shift = 2), by = "batch")
  expect_true(any(grepl("batch_cut_spread", capture.output(print(gb)))))
  p <- plot(gb)
  expect_s3_class(p, "ggplot")
  expect_true(any(grepl("batch_cut_spread", levels(p$data$marker))))
  expect_gte(length(p$layers), 3L)
})

test_that("cofactor rule is scale-free and ignores a positive tail", {
  set.seed(2)
  n <- 20000
  x <- c(rnorm(n, 0, 300), 10^runif(n / 5, log10(3000), log10(3e5)))
  cells <- data.frame(sample_id = "c1", A = x, B = 2 * x)
  samples <- data.frame(sample_id = "c1", condition = "unstim")
  cf <- cytoJointR:::gate_cofactor(x)
  expect_equal(cf, 3 * 300, tolerance = 0.2)
  expect_equal(cytoJointR:::gate_cofactor(10 * x), 10 * cf, tolerance = 0.05)
  g <- cj_gate(cells, c(A = "A", B = "B"), samples, transform = "asinh", cofactor = "auto", control = "unstim")
  expect_match(g$transform$label, "cofactor per marker")
  expect_error(cj_gate(cells, c(A = "A"), samples, transform = "none", cofactor = "auto", control = "unstim"), "asinh")
})

test_that("a cofactor named by marker is applied per marker", {
  cells <- data.frame(sample_id = "c1", A = c(0, 100, 1000, 5), B = c(0, 100, 1000, 5))
  m <- cytoJointR:::gate_matrix(cells, c(A = "A", B = "B"), cytoJointR:::gate_transform("asinh", c(A = 10, B = 100)))
  expect_equal(m[, "A"], asinh(cells$A / 10))
  expect_equal(m[, "B"], asinh(cells$B / 100))
  expect_error(cytoJointR:::gate_transform("asinh", c(10, 100)), "named by marker")
})

gh_no_ctrl_b3 <- function(seed = 8) {
  s <- gh_sim("clean", batches = 3, shift = 2, seed = seed)
  s$cells <- s$cells[!(s$cells$batch == "B3" & s$cells$condition == "unstim"), ]
  s
}
gh_samples_cells <- function(s) {
  samp <- s$samples
  samp$visit <- factor("v1"); samp$parent_population <- "CD4"
  samp
}

test_that("manual gates need no control events, and QC is NA instead of an error", {
  s <- gh_sim("clean")
  th <- c(M = 1)
  zero <- s$cells[s$cells$condition == "stim", ]
  g0 <- gh_gate(list(cells = zero, samples = s$samples), method = "manual", thresholds = th)
  expect_identical(g0$n_control, 0L)
  expect_true(is.na(g0$qc$cut_in_broad_tail))
  expect_false(g0$qc$high_control_positive %in% TRUE)
  expect_match(g0$notes, "fewer than 2 control events")
  expect_output(print(g0), "cj_gate")
  expect_error(plot(g0), "no control events")
  one <- rbind(zero, s$cells[s$cells$condition == "unstim", ][1, ])
  g1 <- gh_gate(list(cells = one, samples = s$samples), method = "manual", thresholds = th)
  expect_identical(g1$n_control, 1L)
  expect_true(is.na(g1$qc$cut_density_ratio))
  expect_equal(g1$thresholds[["M"]], 1)
})

test_that("a stimulated batch with no controls takes the pooled cut and is flagged end to end", {
  s <- gh_no_ctrl_b3()
  expect_warning(g <- gh_gate(s, by = "batch"), "B3")
  expect_true(g$qc$batch_without_control)
  expect_identical(g$qc$batch_fallback, "B3")
  expect_match(g$qc$flags, "batch_without_control")
  expect_equal(g$batch_thresholds["B3", "M"], g$thresholds[["M"]])
  expect_true(any(grepl("batch_without_control", capture.output(print(g)))))
  expect_true(any(grepl("batch_without_control", levels(plot(g)$data$marker))))
  x <- cj_data(s$cells, samples = gh_samples_cells(s), gate = g)
  b3 <- s$cells$batch == "B3"
  per_sample <- tapply(s$cells$M[b3] > g$thresholds[["M"]], s$cells$sample_id[b3], sum)
  expect_equal(unname(x$counts[names(per_sample), 2L]), unname(as.integer(per_sample)))
  expect_false(gh_gate(gh_sim("clean", batches = 3, shift = 2, seed = 8), by = "batch")$qc$batch_without_control)
})

test_that("NA batch: allowed for samples absent from cells, a warning for stimulated, an error for control", {
  s <- gh_sim("clean", batches = 2, shift = 2, seed = 9)
  absent <- s; absent$samples <- rbind(s$samples, data.frame(sample_id = "GHOST", donor_id = "G", condition = "stim", batch = NA))
  expect_no_error(g <- gh_gate(absent, by = "batch"))
  expect_false(g$qc$batch_without_control)
  st <- s$samples$sample_id[s$samples$condition == "stim"][1]
  na_stim <- s; na_stim$samples$batch[na_stim$samples$sample_id == st] <- NA
  expect_warning(g2 <- gh_gate(na_stim, by = "batch"), "no batch")
  expect_true(g2$qc$batch_without_control)
  x <- cj_data(na_stim$cells, samples = gh_samples_cells(na_stim), gate = g2)
  i <- na_stim$cells$sample_id == st
  expect_equal(unname(x$counts[st, 2L]), sum(na_stim$cells$M[i] > g2$thresholds[["M"]]))
  ct <- s$samples$sample_id[s$samples$condition == "unstim"][1]
  na_ctrl <- s; na_ctrl$samples$batch[na_ctrl$samples$sample_id == ct] <- NA
  expect_error(gh_gate(na_ctrl, by = "batch"), "control sample")
})

test_that("fluorescence scores of a by-batch gate equal the batch-cut brute force", {
  s <- gh_sim("clean", markers = c("A", "B"), batches = 3, shift = 2, seed = 12)
  g <- cj_gate(s$cells, c("A", "B"), s$samples, method = "quantile", transform = "none",
               control = "unstim", by = "batch")
  x <- cj_data(s$cells, samples = gh_samples_cells(s), gate = g)
  fs <- suppressMessages(cj_scores(x, by = "intensity"))
  ct <- x$contrasts[!is.na(x$contrasts$control_sample_id), ]
  expect_gt(nrow(ct), 3L)
  burden <- function(id, m) {
    d <- s$cells[s$cells$sample_id == id, ]
    cut <- g$batch_thresholds[d$batch, m]
    sum((d[[m]] - cut)[d[[m]] > cut]) / nrow(d)
  }
  for (r in seq_len(nrow(ct))) for (m in c("A", "B")) {
    row <- fs[fs$contrast_id == ct$contrast_id[r] & fs$marker == m, ]
    expect_equal(row$nicr, burden(ct$stim_sample_id[r], m) - burden(ct$control_sample_id[r], m), tolerance = 1e-10)
  }
})

test_that("cj_data(cofactor = 'auto') builds a gate with per-marker cofactors and errors name the marker", {
  s <- gh_sim("clean", markers = c("A", "B"), seed = 14)
  raw <- s$cells
  raw[c("A", "B")] <- 500 * raw[c("A", "B")]
  x <- cj_data(raw, gh_samples_cells(s), c("A", "B"), transform = "asinh", cofactor = "auto",
               control = "unstim")
  expect_match(x$gate$transform$label, "cofactor per marker")
  cells <- data.frame(sample_id = "c1", A = rnorm(500, 0, 100), Z = 0)
  samples <- data.frame(sample_id = "c1", condition = "unstim")
  expect_error(cj_gate(cells, c(A = "A", Z = "Z"), samples, transform = "asinh", cofactor = "auto",
                       control = "unstim"), "marker Z")
})
