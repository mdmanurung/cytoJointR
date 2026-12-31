# Input layer: FCS reader, cell-event compression, count validation, and subsetting.
# Every constructor ends in cj_from_counts(), which owns validation.

# Long count table from a 0-based pattern code vector per sample.
counts_long <- function(sample_id, code, n, bits) {
  data.frame(sample_id = sample_id, bits[code + 1L, , drop = FALSE], count = n,
             check.names = FALSE, row.names = NULL)
}

# Build a validated cj_data object from exact integer pattern counts.
cj_from_counts <- function(counts, samples, markers, control = CONTROL_CONDITION) {
  bits <- cj_bits(markers)
  stopifnot(is.data.frame(counts), is.data.frame(samples),
            is.character(control), length(control) == 1L, !is.na(control), nzchar(control))
  key_cols <- c("sample_id", "donor_id", "visit", "parent_population", "condition")

  if (length(miss <- setdiff(key_cols, names(samples))))
    stop("samples lacks: ", paste(miss, collapse = ", "), call. = FALSE)
  if (anyNA(samples[key_cols])) stop("samples has NA in: ", paste(key_cols, collapse = ", "), call. = FALSE)
  if (anyDuplicated(samples$sample_id)) {
    if (nrow(unique(samples)) > length(unique(samples$sample_id)))
      stop("sample metadata varies within a sample_id", call. = FALSE)
    stop("duplicate sample_id in samples", call. = FALSE)
  }
  if (!is.factor(samples$visit))
    stop("visit must be a factor with explicit levels, e.g. factor(visit, levels = c('v1', 'v2'))",
         call. = FALSE)
  samples$condition <- as.character(samples$condition)
  if (!identical(control, CONTROL_CONDITION)) {
    if (any(samples$condition == CONTROL_CONDITION))
      stop("samples$condition already contains '", CONTROL_CONDITION,
           "' while control = '", control, "'", call. = FALSE)
    samples$condition[samples$condition == control] <- CONTROL_CONDITION
  }
  bad <- samples$condition != CONTROL_CONDITION & tolower(trimws(samples$condition)) == CONTROL_CONDITION
  if (any(bad) || any(tolower(samples$condition) %in% c("unstim", "unstimulated")))
    stop("condition must be exactly '", CONTROL_CONDITION, "' for control samples (or set control = ...); ",
         "a stimulation may not be named like a control", call. = FALSE)
  if (!any(samples$condition == CONTROL_CONDITION))
    warning("no sample has condition == '", control, "'; all contrasts will lack a control sample",
            call. = FALSE)
  for (k in c("sample_id", "donor_id", "parent_population")) samples[[k]] <- as.character(samples[[k]])
  S <- nrow(samples)
  K <- nrow(bits)

  if (length(miss <- setdiff(c("sample_id", markers, "count"), names(counts))))
    stop("counts lacks: ", paste(miss, collapse = ", "), call. = FALSE)
  if (length(pct <- grep("^(percent|pct|freq|prop)", names(counts), ignore.case = TRUE, value = TRUE)))
    stop("counts has percentage-like column(s) ", paste(pct, collapse = ", "),
         "; supply raw integer counts", call. = FALSE)
  meta_in_counts <- intersect(setdiff(names(samples), "sample_id"), names(counts))
  if (length(extra <- setdiff(names(counts), c("sample_id", markers, "count", names(samples)))))
    stop("counts has unknown column(s): ", paste(extra, collapse = ", "), call. = FALSE)
  counts$sample_id <- as.character(counts$sample_id)
  if (length(unk <- setdiff(counts$sample_id, samples$sample_id)))
    stop("counts has sample_id not in samples: ", paste(utils::head(unk, 5), collapse = ", "), call. = FALSE)
  si <- match(counts$sample_id, samples$sample_id)
  for (k in meta_in_counts)
    if (any(as.character(counts[[k]]) != as.character(samples[[k]][si])))
      stop("sample metadata varies within a sample_id: ", k, call. = FALSE)

  cnt <- counts$count
  if (!is.numeric(cnt) || anyNA(cnt) || any(!is.finite(cnt)) || any(cnt < 0) || any(cnt != round(cnt)))
    stop("count must be nonnegative integers without NA (no fractions or percentages)", call. = FALSE)
  if (any(cnt > .Machine$integer.max)) stop("count exceeds the integer range", call. = FALSE)
  Z <- as.matrix(counts[markers])
  if (anyNA(Z) || !all(Z %in% c(0, 1))) stop("marker columns must be logical or 0/1 without NA", call. = FALSE)
  col <- drop(Z %*% 2^(seq_along(markers) - 1L)) + 1
  if (anyDuplicated(data.frame(si, col))) stop("duplicate pattern keys within a sample", call. = FALSE)

  M <- matrix(0, S, K)
  seen <- matrix(FALSE, S, K)
  M[cbind(si, col)] <- cnt
  seen[cbind(si, col)] <- TRUE

  N <- if ("N" %in% names(samples)) as.numeric(samples$N) else rep(NA_real_, S)
  if (any(N < 0 | N != round(N), na.rm = TRUE)) stop("N must be nonnegative integers", call. = FALSE)
  rest <- rowSums(M[, -1L, drop = FALSE])
  recon <- !is.na(N) & !seen[, 1L]
  if (any(recon & !rowSums(seen) & N > 0))
    stop("samples with N > 0 but no count rows: ",
         paste(samples$sample_id[recon & !rowSums(seen) & N > 0], collapse = ", "), call. = FALSE)
  if (any(resid_bad <- recon & N - rest < 0))
    stop("N is smaller than the summed patterns (negative all-negative count) in: ",
         paste(samples$sample_id[resid_bad], collapse = ", "), call. = FALSE)
  M[recon, 1L] <- (N - rest)[recon]
  if (any(mismatch <- !is.na(N) & rowSums(M) != N))
    stop("pattern counts do not sum to N in: ", paste(samples$sample_id[mismatch], collapse = ", "),
         call. = FALSE)
  samples$N <- rowSums(M)
  if (all(samples$N == 0)) stop("all samples have N = 0; nothing to infer from", call. = FALSE)

  counts_mat <- M
  storage.mode(counts_mat) <- "integer"
  dimnames(counts_mat) <- list(samples$sample_id, pattern_labels(bits))
  samples <- samples[c(SAMPLE_COLUMNS, setdiff(names(samples), SAMPLE_COLUMNS))]
  rownames(samples) <- NULL

  assumed_zero <- samples$sample_id[!seen[, 1L] & !recon & samples$N > 0]
  if (length(assumed_zero))
    warning("missing all-negative pattern with no explicit N; assumed 0 (percentages may inflate) in: ",
            paste(assumed_zero, collapse = ", "), call. = FALSE)

  contrasts <- derive_contrasts(samples)

  new_cj_data(counts_mat, samples, contrasts, bits, provenance = list(
    source = "counts",
    unobserved = samples$sample_id[samples$N == 0],
    n_zero_control = sum(samples$condition == CONTROL_CONDITION & samples$N == 0),
    all_negative_reconstructed = samples$sample_id[recon],
    all_negative_assumed_zero = samples$sample_id[!seen[, 1L] & !recon]))
}

# Build a cj_data from a polyICSFlow extractCellCounts() table (MarkerComb, n).
cj_from_polyicsflow <- function(x, samples, markers) {
  stopifnot(is.data.frame(x), all(c("MarkerComb", "n") %in% names(x)))
  if (!"sample_id" %in% names(x)) {
    if (nrow(samples) != 1L) stop("x has no sample_id column; samples must have exactly one row", call. = FALSE)
    x$sample_id <- samples$sample_id
  }
  bits <- cj_bits(markers)
  expected <- apply(bits, 1L, function(b) paste0(markers, ifelse(b == 1L, "+", "-"), collapse = ""))
  code <- match(as.character(x$MarkerComb), expected) - 1L
  if (anyNA(code))
    stop("MarkerComb not matching markers (order matters): ",
         paste(utils::head(unique(as.character(x$MarkerComb)[is.na(code)]), 5), collapse = ", "), call. = FALSE)
  cj_from_counts(counts_long(as.character(x$sample_id), code, x$n, bits), samples, markers)
}

# Compress per-cell transformed fluorescence into per-sample x pattern counts and moments.
cj_compress <- function(cells, markers, sample = "sample_id",
                        donor = "donor_id", condition = "condition",
                        positive = paste0(markers, "_pos"),
                        thresholds = NULL,
                        metadata = c("cell_subset", "stimulus", "visit", "batch", "group")) {
  stopifnot(is.data.frame(cells), length(markers) >= 1L, length(markers) <= 8L,
            all(c(sample, donor, condition, markers) %in% names(cells)))
  metadata <- intersect(metadata, names(cells))
  meta_cols <- unique(c(sample, donor, condition, metadata))
  if (anyNA(cells[, meta_cols, drop = FALSE])) stop("Missing sample metadata")
  X <- as.matrix(cells[, markers, drop = FALSE])
  storage.mode(X) <- "double"
  if (any(!is.finite(X))) stop("Fluorescence must be finite and transformed")
  if (all(positive %in% names(cells))) {
    Z <- as.matrix(cells[, positive, drop = FALSE])
    if (anyNA(Z) || !all(Z %in% c(0, 1, FALSE, TRUE))) stop("Positivity calls must be binary")
    Z <- matrix(as.integer(Z), ncol = length(markers))
    if (!is.null(thresholds)) {
      if (!identical(names(thresholds), markers))
        stop("Threshold names/order must match markers")
      implied <- sweep(X, 2L, thresholds, `>`)
      if (!identical(unname(Z), unname(matrix(as.integer(implied), ncol = length(markers)))))
        stop("Positivity columns contradict fluorescence thresholds")
    }
  } else {
    if (is.null(thresholds) || !identical(names(thresholds), markers))
      stop("Supply all positivity columns or named thresholds ordered as markers")
    Z <- sweep(X, 2L, thresholds, `>`)
    storage.mode(Z) <- "integer"
  }
  names(cells)[names(cells) == sample] <- ".cj_sample"
  if (sample != ".cj_sample") sample <- ".cj_sample"
  sample_levels <- unique(as.character(cells[[sample]]))
  ids <- match(as.character(cells[[sample]]), sample_levels)
  S <- length(sample_levels)
  K <- as.integer(2^length(markers))
  code <- as.integer(drop(Z %*% (2^(seq_along(markers) - 1L))))
  bin <- (ids - 1L) * K + code + 1L
  counts <- tabulate(bin, nbins = S * K)
  sums <- squares <- matrix(0, S * K, length(markers), dimnames = list(NULL, markers))
  for (j in seq_along(markers)) {
    rs <- rowsum(X[, j], bin, reorder = TRUE)
    rq <- rowsum(X[, j]^2, bin, reorder = TRUE)
    sums[as.integer(rownames(rs)), j] <- rs[, 1]
    squares[as.integer(rownames(rq)), j] <- rq[, 1]
  }
  idx_first <- match(sample_levels, as.character(cells[[sample]]))
  M <- cells[idx_first, unique(c(sample, donor, condition, metadata)), drop = FALSE]
  for (field in setdiff(names(M), sample)) {
    u <- tapply(as.character(cells[[field]]), ids, function(x) length(unique(x)))
    if (any(u != 1L)) stop("Inconsistent sample metadata: ", field)
  }
  bits <- cj_bits(markers)
  compressed <- data.frame(
    sample_id = rep(sample_levels, each = K),
    pattern_id = rep(seq_len(K) - 1L, times = S),
    n = counts,
    sums, setNames(as.data.frame(squares), paste0("ss_", markers)),
    check.names = FALSE
  )
  names(compressed)[4L:(3L + length(markers))] <- paste0("sx_", markers)
  for (field in setdiff(names(M), sample))
    compressed[[field]] <- rep(M[[field]], each = K)
  stopifnot(sum(compressed$n) == nrow(cells),
            all(colSums(matrix(compressed$n, nrow = K)) == tabulate(ids, nbins = S)))
  structure(list(summary = compressed, bits = bits, markers = markers,
                 sample_metadata = M, thresholds = thresholds,
                 n_cells = nrow(cells)), class = "cj_compressed")
}

# Build a cj_data object from event-level cell fluorescence (single compression pass).
cj_from_cells <- function(cells, markers = NULL, samples, gate = NULL, transform = NULL,
                          control = "control", thresholds = NULL, keep_events = TRUE, ...) {
  stopifnot(is.data.frame(cells), is.data.frame(samples), "sample_id" %in% names(cells))
  if (is.null(gate)) {
    if (is.null(markers)) stop("give markers or a gate", call. = FALSE)
    if (!is.null(thresholds)) {
      gate <- cj_gate(cells, markers, samples, method = "manual",
                      transform = if (is.null(transform)) "none" else transform,
                      control = control, thresholds = thresholds)
    } else {
      gate <- cj_gate(cells, markers, samples, transform = transform, control = control, ...)
    }
  } else {
    stopifnot(inherits(gate, "cj_gate"))
    if (!is.null(transform))
      stop("the gate fixes the transform (", gate$transform$label, "); leave transform = NULL",
           call. = FALSE)
    if (!is.null(markers) && !identical(names(gate_markers(markers)), names(gate$markers)))
      stop("markers differ from the gate's markers", call. = FALSE)
    control <- gate$control
  }
  mk <- gate$markers
  th <- gate$thresholds[names(mk)]
  samples <- recode_control(samples, control)
  X <- gate_matrix(cells, mk, gate$transform)
  if (!is.null(gate$by)) {
    sid <- as.character(cells$sample_id)
    if (!all(sid %in% names(gate$batch_of_sample)))
      stop("cells has sample_id the gate has no batch for", call. = FALSE)
    b <- unname(gate$batch_of_sample[sid])
    shift <- sweep(gate$batch_thresholds[ifelse(is.na(b), rownames(gate$batch_thresholds)[1L], b), names(mk), drop = FALSE], 2L, th)
    shift[is.na(b), ] <- 0
    X <- X - shift
    dimnames(X) <- list(NULL, names(mk))
  }
  ev <- data.frame(sample_id = as.character(cells$sample_id), X, check.names = FALSE)
  m <- match(ev$sample_id, samples$sample_id)
  if (anyNA(m)) stop("cells has sample_id not in samples: ",
                     paste(utils::head(unique(ev$sample_id[is.na(m)]), 5), collapse = ", "), call. = FALSE)
  ev$donor_id <- as.character(samples$donor_id)[m]
  ev$condition <- samples$condition[m]

  cmp <- cj_compress(ev, names(mk), thresholds = th, metadata = character())
  s <- cmp$summary
  x <- cj_from_counts(counts_long(s$sample_id, s$pattern_id, s$n, cmp$bits), samples, names(mk))

  # Shift sums to X - t: sum(X - t) = sx - n t; sum((X - t)^2) = ss - 2 t sx + n t^2.
  K <- nrow(x$bits)
  lv <- unique(s$sample_id)
  stopifnot("compressed counts match the cj_data counts" =
              identical(unname(x$counts[lv, ]), unname(t(matrix(as.integer(s$n), nrow = K)))))
  dn <- list(x$samples$sample_id, colnames(x$counts), names(mk))
  sx <- ss <- array(0, vapply(dn, length, 1L), dimnames = dn)
  for (j in names(mk)) {
    a <- matrix(s[[paste0("sx_", j)]], nrow = K)
    q <- matrix(s[[paste0("ss_", j)]], nrow = K)
    n <- matrix(s$n, nrow = K)
    sx[lv, , j] <- t(a - n * th[[j]])
    ss[lv, , j] <- t(q - 2 * th[[j]] * a + n * th[[j]]^2)
  }
  x$intensity <- list(thresholds = th, transform = gate$transform$label, sx = sx, ss = ss)
  x$gate <- gate
  if (keep_events) x$events <- list(sample = match(ev$sample_id, x$samples$sample_id), X = X)
  x$provenance$source <- "cells"
  x$provenance$gate <- list(method = gate$method, method_used = gate$method_used,
                            transform = gate$transform$label, n_control = gate$n_control)
  x
}

# Keep one parent population of a cj_data object, preserving intensity summaries.
cj_subset <- function(x, parent_population) {
  stopifnot(inherits(x, "cj_data"), length(parent_population) == 1L)
  keep <- as.character(x$samples$parent_population) == parent_population
  if (!any(keep)) stop("no samples in parent population: ", parent_population, call. = FALSE)
  samples <- x$samples[keep, , drop = FALSE]
  rownames(samples) <- NULL
  contrasts <- x$contrasts[as.character(x$contrasts$parent_population) == parent_population, ,
                           drop = FALSE]
  rownames(contrasts) <- NULL
  carry_intensity(new_cj_data(x$counts[keep, , drop = FALSE], samples, contrasts, x$bits, x$provenance),
                  x, keep)
}

carry_intensity <- function(out, x, keep) {
  if (is.null(x$intensity)) return(out)
  out$intensity <- x$intensity
  out$intensity$sx <- x$intensity$sx[keep, , , drop = FALSE]
  out$intensity$ss <- x$intensity$ss[keep, , , drop = FALSE]
  out$gate <- x$gate
  if (!is.null(x$events)) {
    new_row <- cumsum(keep)
    ok <- keep[x$events$sample]
    out$events <- list(sample = new_row[x$events$sample[ok]], X = x$events$X[ok, , drop = FALSE])
  }
  out
}

# Coerce a cj_data, cj_fit, or cell data frame into a cj_data object.
as_cj_data <- function(x, markers = NULL, samples = NULL, gate = NULL, transform = NULL,
                       control = "control", ...) {
  if (inherits(x, "cj_fit")) return(x$data)
  if (inherits(x, "cj_data")) return(x)
  if (!is.data.frame(x)) stop("x must be a cj_data, cj_fit, or a cell data frame", call. = FALSE)
  if (is.null(samples)) stop("a cell data frame needs samples", call. = FALSE)
  cj_from_cells(x, markers, samples, gate = gate, transform = transform, control = control, ...)
}

# FCS channel matching helpers.
fcs_channels <- function(fr, markers) {
  par <- flowCore::parameters(fr)@data
  out <- vapply(markers, function(m) {
    hit <- unique(c(par$name[par$name %in% m], par$name[par$desc %in% m]))
    if (length(hit) != 1L)
      stop("marker '", m, "' matches ", length(hit), " channels; give a channel name or an exact description. ",
           "Channels: ", paste0(par$name, ifelse(is.na(par$desc), "", paste0(" (", par$desc, ")")), collapse = ", "),
           call. = FALSE)
    hit
  }, character(1))
  names(out) <- if (is.null(names(markers))) markers else names(markers)
  out
}

marker_map <- function(markers) {
  if (!is.character(markers) || !length(markers) || anyNA(markers))
    stop("markers must be a character vector of channel names or descriptions", call. = FALSE)
  if (is.null(names(markers))) names(markers) <- markers
  if (any(names(markers) == "") || anyDuplicated(names(markers)))
    stop("marker names must be unique and non-empty", call. = FALSE)
  markers
}

#' Read pre-gated FCS files into a cells table
#'
#' Reads one FCS file per sample with `flowCore::read.FCS()`, applies each
#' file's spillover matrix (`compensate = TRUE`), and returns the selected
#' markers in the event-level `cells` format expected by [cj_gate()] and
#' [cj_data()].
#'
#' **The files must hold the parent population only** (for example live CD4 T
#' cells exported from FlowJo), because [cj_data()] treats every event as a
#' parent event. Values are compensated but not transformed; specify the
#' transform in [cj_gate()] (e.g. `transform = "asinh", cofactor = "auto"`).
#'
#' @param files Paths of the FCS files, one per sample.
#' @param markers Character vector of channel names (`$PnN`, e.g. `"B710-A"`) or
#'   exact channel descriptions (`$PnS`, e.g. `"IFNG BV421"`). Names, when given,
#'   become the output columns (e.g. `c(IFNG = "IFNG BV421")`).
#' @param ... Optional overrides: `sample_id` (unique IDs, default file basenames
#'   without `.fcs`) and `compensate` (logical, default `TRUE`).
#' @return A data frame with `sample_id` and one numeric column per marker,
#'   with attribute `compensation`.
#' @export
#' @examplesIf requireNamespace("flowCore", quietly = TRUE) && requireNamespace("flowWorkspaceData", quietly = TRUE)
#' f <- system.file("extdata", c("CytoTrol_CytoTrol_1.fcs", "CytoTrol_CytoTrol_2.fcs"),
#'                  package = "flowWorkspaceData")
#' cells <- cj_read_fcs(f, c(CD38 = "CD38 APC", HLADR = "HLA-DR V500"))
#' head(cells)
cj_read_fcs <- function(files, markers, ...) {
  dots <- list(...)
  sample_id <- if (is.null(dots$sample_id)) NULL else dots$sample_id
  compensate <- if (is.null(dots$compensate)) TRUE else dots$compensate
  if (!requireNamespace("flowCore", quietly = TRUE))
    stop("cj_read_fcs() needs the flowCore package", call. = FALSE)
  markers <- marker_map(markers)
  if (is.null(sample_id)) sample_id <- sub("\\.fcs$", "", basename(files), ignore.case = TRUE)
  if (length(sample_id) != length(files) || anyDuplicated(sample_id))
    stop("sample_id must give one unique id per file", call. = FALSE)
  if (length(miss <- files[!file.exists(files)])) stop("files not found: ", paste(miss, collapse = ", "), call. = FALSE)
  keyword <- rep(NA_character_, length(files))
  per_file <- lapply(seq_along(files), function(i) {
    fr <- flowCore::read.FCS(files[i], transformation = FALSE, truncate_max_range = FALSE)
    if (compensate) {
      spill <- Filter(Negate(is.null), flowCore::spillover(fr))
      if (!length(spill))
        stop(basename(files[i]), " has no spillover matrix; pass compensate = FALSE if it is already compensated",
             call. = FALSE)
      keyword[i] <<- names(spill)[1]
      fr <- flowCore::compensate(fr, spill[[1]])
    }
    ch <- fcs_channels(fr, markers)
    ev <- flowCore::exprs(fr)[, ch, drop = FALSE]
    colnames(ev) <- names(ch)
    data.frame(sample_id = sample_id[i], ev, check.names = FALSE)
  })
  out <- do.call(rbind, per_file)
  rownames(out) <- NULL
  attr(out, "compensation") <- data.frame(sample_id = sample_id, file = basename(files), keyword = keyword)
  out
}
