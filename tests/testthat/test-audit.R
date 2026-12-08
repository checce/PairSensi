test_that("a supplied audit uses the historical edgeR point values and family exactly", {
  root <- fixture_directory()
  on.exit(unlink(root, recursive = TRUE))
  output <- file.path(root, "previous")
  pin <- batch50_run(fixture_request(), output)
  old <- batch50_read(output, pin)
  a <- pairsensi_audit(request_dir = fixture_request())
  observed <- a$mapping_results
  expected <- old[["tested-family.tsv"]]
  expect_identical(observed$id, expected$id)
  expect_identical(observed$gene_id, expected$gene_id)
  expect_identical(observed$log2FC, expected$unshrunk)
  expect_identical(observed$P, expected$P)
  expect_identical(observed$q, expected$q)
  expect_identical(a$gene_filter, old[["gene-filter.tsv"]])
  expect_identical(a$normalization, old[["normalization.tsv"]])
  for (id in unique(observed$id)) {
    p <- observed[observed$id == id & !is.na(observed$rank), ]
    p <- p[order(p$rank), ]
    expect_identical(paste(p$gene_id, p$direction, sep = "\t"),
      publication_top(expected[expected$id == id, ]))
  }
})

test_that("three backends share the fixed family and produce deterministic audit publications", {
  skip_if_not_installed("DESeq2")
  root <- fixture_directory()
  on.exit(unlink(root, recursive = TRUE))
  d <- fixture_request()
  out <- file.path(root, "first")
  a <- suppressMessages(pairsensi_audit(request_dir = d, backends = audit_backends, output_dir = out))
  b <- suppressMessages(pairsensi_audit(request_dir = d, backends = rev(audit_backends)))
  expect_identical(a, b)
  expect_identical(a$manifest_sha256, sha256_file(file.path(out, "manifest.tsv")))
  expect_identical(suppressMessages(audit_read(out, a$manifest_sha256)), a)
  expect_true(all(a$fit_coverage$fit_status == "complete"))
  expect_equal(nrow(a$mapping_results), 3 * 2 * 120)
  expect_gt(sum(a$cross_backend_agreement$all_backends_retained), 0)
  expect_named(summary(a), c("mode", "reference_id", "fits", "tested_genes",
    "retained_candidates", "manifest_sha256"))
  expect_output(print(a), "Fixed genes: 120")
  expect_error(audit_read(out, strrep("0", 64L)), "manifest SHA-256")
  cat("tampered\n", file = file.path(out, "mapping-results.tsv"), append = TRUE)
  expect_error(audit_read(out, a$manifest_sha256), "artifact SHA-256")

  x <- fixture_inputs()
  d <- batch50_declarations(fixture_request())
  axis <- batch50_axis(d, colnames(x$counts), strrep("0", 64L), rownames(x$counts))
  id <- d$request$reference_id
  model <- batch50_design(axis$contract$maps[[id]])
  y <- edgeR::DGEList(x$counts)
  y <- edgeR::calcNormFactors(y[edgeR::filterByExpr(y, design = model$design), , keep.lib.sizes = FALSE])
  exposure <- with(y$samples, lib.size * norm.factors)
  v <- limma::voom(y, model$design, plot = FALSE)
  voom <- limma::eBayes(limma::lmFit(v, model$design), robust = TRUE)
  expected <- a$mapping_results[a$mapping_results$backend == "limma-voom" & a$mapping_results$id == id, ]
  expect_identical(unname(voom$coefficients[, "conditionstim"]), expected$log2FC)
  expect_identical(unname(voom$p.value[, "conditionstim"]), expected$P)
  expect_identical(v$targets$lib.size, a$normalization$effective_library_size)
  cd <- data.frame(donor = factor(x$samples$donor), condition = factor(x$samples$condition, c("ctrl", "stim")),
    row.names = x$samples$count_column)
  counts <- y$counts
  storage.mode(counts) <- "integer"
  dds <- DESeq2::DESeqDataSetFromMatrix(counts, cd, ~ donor + condition)
  size <- exposure / exp(mean(log(exposure)))
  dds <- DESeq2::`sizeFactors<-`(dds, value = size)
  f <- suppressMessages(DESeq2::DESeq(dds, test = "Wald", betaPrior = FALSE, minReplicatesForReplace = Inf,
    quiet = TRUE, parallel = FALSE))
  z <- DESeq2::results(f, contrast = c("condition", "stim", "ctrl"), cooksCutoff = FALSE,
    independentFiltering = FALSE)
  expected <- a$mapping_results[a$mapping_results$backend == "DESeq2" & a$mapping_results$id == id, ]
  expect_identical(rownames(z), expected$gene_id)
  expect_identical(unname(DESeq2::sizeFactors(f)), size)
  expect_identical(z$log2FoldChange, expected$log2FC)
  expect_identical(z$pvalue, expected$P)
})

test_that("matrix, SummarizedExperiment and sparse SingleCellExperiment inputs agree", {
  skip_if_not_installed("SingleCellExperiment")
  x <- fixture_inputs()
  a <- pairsensi_audit(x$counts, x$samples, max_swaps = 1)
  expect_identical(a, pairsensi_audit(x$counts, x$samples[16:1, ], max_swaps = 1))
  s <- SummarizedExperiment::SummarizedExperiment(list(counts = x$counts), colData = x$samples)
  expect_identical(a, pairsensi_audit(s, max_swaps = 1))

  left <- x$counts %/% 2
  cell_counts <- cbind(left, x$counts - left)
  colnames(cell_counts) <- sprintf("Cell%03d", seq_len(ncol(cell_counts)))
  cells <- x$samples[rep(seq_len(nrow(x$samples)), 2), ]
  cells$physical <- cells$count_column
  rownames(cells) <- colnames(cell_counts)
  sce <- SingleCellExperiment::SingleCellExperiment(list(counts = Matrix::Matrix(cell_counts, sparse = TRUE)),
    colData = cells)
  aggregate <- pairsensi_audit(sce, aggregate_by = "physical", max_swaps = 1)
  equivalent <- x$samples
  equivalent$unit_id <- equivalent$count_column
  expect_identical(aggregate, pairsensi_audit(x$counts, equivalent, max_swaps = 1))
  expect_error(pairsensi_audit(sce), "axis|unit")
  sce$donor[ncol(sce)] <- "foreign"
  expect_error(pairsensi_audit(sce, aggregate_by = "physical"), "agree on donor")
})

test_that("rank ties, no hits, and incomplete fits are tracked explicitly", {
  p <- audit_point(c("Z", "A", "B"), list(beta = c(0.5, -0.5, 0.49), P = c(.03, .03, .02),
    converged = rep(TRUE, 3L)))
  expect_identical(p$rank, c(2L, 1L, NA_integer_))
  partial <- audit_point(c("Z", "A", "B"), list(beta = c(0.5, -0.5, 0.3), P = c(.03, .03, .02),
    converged = c(FALSE, TRUE, TRUE)))
  expect_true(all(is.na(partial$rank)))
  expect_equal(partial$q, c(NA, .045, .045))
  points <- rbind(data.frame(backend = "edgeR", id = "reference", p),
    data.frame(backend = "edgeR", id = "swap", partial))
  coverage <- data.frame(backend = "edgeR", id = c("reference", "swap"), fit_status = c("complete", "partial"))
  z <- audit_candidates(points, coverage, "edgeR", "reference")
  expect_true(all(z$candidate$point_status == "undetermined_missing_fit"))
  z <- audit_candidates(points[FALSE, ], coverage, "edgeR", "reference")
  expect_equal(nrow(z$candidate), 0)
})

test_that("audit tables round-trip decimals independent of the host renderer", {
  p <- tempfile(fileext = ".tsv")
  on.exit(unlink(p))
  point <- data.frame(P = c(2.5055929991319996e-05, NA_real_),
    rank = c(1L, NA_integer_), label = c("sample\tkey", "second"))
  writeLines(c("P\trank\tlabel", "2.5055929991319997e-05\t1\tsample\\tkey", "\t\tsecond"), p)
  expect_no_error(audit_check_table(point, p))
  writeLines(c("P\trank\tlabel", "2.505593e-05\t1\tsample\\tkey", "\t\tsecond"), p)
  expect_error(audit_check_table(point, p), "Audit readback differs")
})

test_that("invalid inputs and unavailable optional backends are reported clearly", {
  x <- fixture_inputs()
  expect_error(pairsensi_audit(x$counts, x$samples, backends = c("edgeR", "edgeR")), "unique backends")
  expect_error(pairsensi_audit(x$counts, x$samples, mode = "within-group"), "requires group_col")
  expect_error(pairsensi_audit(x$counts, x$samples, mode = "supplied"), "needs a five-file")
  x$counts[1, 1] <- -1
  expect_error(pairsensi_audit(x$counts, x$samples), "nonnegative integers")
  testthat::local_mocked_bindings(require_packages = function(packages) {
    if ("DESeq2" %in% packages) stop("Missing required R package: DESeq2", call. = FALSE)
  })
  expect_error(pairsensi_audit(request_dir = fixture_request(), backends = "DESeq2"), "Missing required R package: DESeq2")
})
