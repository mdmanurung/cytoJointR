mk <- function() {
  s <- expand.grid(sample_id = c("c", "s1", "s2"), A = 0:1, B = 0:1, stringsAsFactors = FALSE)
  s$count <- c(90, 80, 70, 5, 10, 15, 3, 6, 9, 2, 4, 6)
  samples <- data.frame(sample_id = c("c", "s1", "s2"), donor_id = "D1", visit = factor("v1"),
                        parent_population = "CD4", condition = c("control", "X", "Y"))
  list(counts = s, samples = samples)
}
build <- function(x, ...) cytoJointR:::cj_from_counts(x$counts, x$samples, c("A", "B"))

test_that("one control serves two stimulations and is stored once", {
  x <- build(mk())
  expect_s3_class(x, "cj_data")
  expect_equal(nrow(x$samples), 3L)
  expect_equal(x$contrasts$control_sample_id, c("c", "c"))
  expect_equal(unname(x$counts["c", ]), c(90L, 5L, 3L, 2L))
})

test_that("a missing control gives NA; two controls error", {
  m <- mk(); m$samples$donor_id[1] <- "D2"
  m$counts$sample_id[m$counts$sample_id == "c"] <- "c"
  expect_true(all(is.na(build(m)$contrasts$control_sample_id)))
  m <- mk(); m$samples$condition[2] <- "control"
  expect_error(build(m), "more than one control")
})

test_that("bad counts and metadata are rejected", {
  m <- mk(); m$counts$count[1] <- 0.5; expect_error(build(m), "nonnegative integers")
  m <- mk(); m$counts$count[1] <- -1; expect_error(build(m), "nonnegative integers")
  m <- mk(); m$counts$count[1] <- NA; expect_error(build(m), "nonnegative integers")
  m <- mk(); m$counts <- rbind(m$counts, m$counts[1, ]); expect_error(build(m), "duplicate pattern")
  m <- mk(); m$samples <- rbind(m$samples, transform(m$samples[1, ], donor_id = "D9"))
  expect_error(build(m), "varies within a sample_id")
  m <- mk(); m$samples$condition[2] <- "Control"; expect_error(build(m), "named like a control")
  m <- mk(); m$counts$pct <- 1; expect_error(build(m), "percentage")
  m <- mk(); m$samples$visit <- "v1"; expect_error(build(m), "factor")
})

test_that("N reconstructs the all-negative count only when the residual is valid", {
  m <- mk(); m$counts <- m$counts[!(m$counts$A == 0 & m$counts$B == 0), ]
  m$samples$N <- c(100, 100, 100)
  x <- build(m)
  expect_equal(unname(x$counts[, 1]), c(90L, 80L, 70L))
  expect_equal(x$provenance$all_negative_reconstructed, c("c", "s1", "s2"))
  m$samples$N <- c(100, 100, 5)
  expect_error(build(m), "negative all-negative")
  m$samples$N <- 0
  expect_error(build(m), "N > 0 but no|do not sum|negative")
})

test_that("all samples at N = 0 is an error", {
  m <- mk(); m$counts$count <- 0
  expect_error(build(m), "N = 0")
})

test_that("cell compression preserves all events and moments, and agrees with counts and polyICSFlow", {
  x_ev <- data.frame(sample_id = rep(c("u1", "s1"), each = 4),
                     donor_id = "D1", condition = rep(c("unstim", "stim"), each = 4),
                     IFNG = c(-2, 1, -3, 2, -1, -2, 3, 4), TNF = c(-2, -1, 2, 3, -1, 2, 3, -2))
  out <- cytoJointR:::cj_compress(x_ev, c("IFNG", "TNF"), thresholds = c(IFNG = 0, TNF = 0))
  expect_equal(sum(out$summary$n), 8L)
  expect_equal(sum(out$summary$sx_IFNG), sum(x_ev$IFNG))
  expect_equal(sum(out$summary$ss_TNF), sum(x_ev$TNF^2))
  expect_equal(nrow(out$summary), 8L)

  cells <- data.frame(sample_id = rep(c("c", "s"), each = 4), A = c(0, 0, 2, 2, 2, 2, 0, 2),
                      B = c(0, 2, 0, 2, 2, 2, 0, 0))
  samples <- data.frame(sample_id = c("c", "s"), donor_id = "D1", visit = factor("v1"),
                        parent_population = "CD4", condition = c("control", "X"))
  x <- cj_data(cells, samples, c("A", "B"), thresholds = c(A = 1, B = 1))
  expect_equal(unname(x$counts["c", ]), c(1L, 1L, 1L, 1L))
  expect_equal(unname(x$counts["s", ]), c(1L, 1L, 0L, 2L))
  p <- data.frame(MarkerComb = factor(c("A-B-", "A+B+")), n = c(3L, 1L))
  y <- cj_data(p, samples[1, ], c("A", "B"))
  expect_equal(unname(y$counts[1, ]), c(3L, 0L, 0L, 1L))
  expect_error(cj_data(transform(p, MarkerComb = "B+A+"), samples[1, ], c("A", "B")),
               "MarkerComb")
})

test_that("zero-event control is treated as missing and named in summary", {
  counts <- expand.grid(sample_id = c("D1_ctrl", "D1_cmv"), IFNG = 0:1, TNF = 0:1,
                        stringsAsFactors = FALSE)
  counts$count <- c(0L, 800L, 0L, 90L, 0L, 60L, 0L, 50L)
  samples <- data.frame(sample_id = c("D1_ctrl", "D1_cmv"), donor_id = "D1",
                        visit = factor("v1"), parent_population = "CD4",
                        condition = c("control", "CMV"))
  x <- cytoJointR:::cj_from_counts(counts, samples, c("IFNG", "TNF"))
  expect_true(is.na(x$contrasts$control_sample_id))
  expect_identical(x$provenance$n_zero_control, 1L)
  sm <- summary(x)
  expect_identical(sm$zero_samples, "D1_ctrl")
  expect_identical(sm$n_zero_control, 1L)
  expect_output(print(x), "Zero-event samples \\(1, controls: 1\\): D1_ctrl")
})

test_that("missing all-negative row without N warns, and control= remaps or warns", {
  counts <- data.frame(sample_id = c("D1_u", "D1_s"), IFNG = c(1L, 1L), count = c(10L, 40L))
  samples <- data.frame(sample_id = c("D1_u", "D1_s"), donor_id = "D1",
                        visit = factor("v1"), parent_population = "CD4",
                        condition = c("DMSO", "CMV"))
  expect_warning(
    x <- cytoJointR:::cj_from_counts(counts, samples, "IFNG", control = "DMSO"),
    "missing all-negative pattern"
  )
  expect_identical(x$contrasts$control_sample_id, "D1_u")
  counts2 <- expand.grid(sample_id = c("D1_s1", "D1_s2"), IFNG = 0:1, stringsAsFactors = FALSE)
  counts2$count <- c(900L, 800L, 10L, 50L)
  samples2 <- data.frame(sample_id = c("D1_s1", "D1_s2"), donor_id = "D1",
                         visit = factor("v1"), parent_population = "CD4",
                         condition = c("CMV", "SEB"))
  expect_warning(cytoJointR:::cj_from_counts(counts2, samples2, "IFNG"), "no sample has condition")
})
