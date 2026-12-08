test_that("installed CLI retains the legacy commands and verifies audit outputs", {
  root <- fixture_directory()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  libs <- Sys.getenv("R_LIBS", unset = NA_character_)
  on.exit(if (is.na(libs)) Sys.unsetenv("R_LIBS") else Sys.setenv(R_LIBS = libs), add = TRUE)
  Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  launcher <- system.file("cli", "pairsensi.R", package = "PairSensi", mustWork = TRUE)
  rscript <- file.path(R.home("bin"), "Rscript")
  cli <- function(...) {
    a <- suppressWarnings(system2(rscript, c("--vanilla", shQuote(c(launcher, ...))),
      stdout = TRUE, stderr = TRUE))
    status <- attr(a, "status")
    list(status = if (is.null(status)) 0L else status, lines = a)
  }
  verify <- function(dest) {
    cmd <- cli("read", dest, sha256_file(file.path(dest, "manifest.tsv")))
    expect_identical(cmd$status, 0L)
    expect_match(paste(cmd$lines, collapse = " "), "zero new fits")
  }
  expect_identical(cli("--version")$status, 0L)
  expect_match(paste(cli("--version")$lines, collapse = " "), "PairSensi 2.0.0", fixed = TRUE)
  expect_match(paste(cli("--help")$lines, collapse = " "), "generate-mappings", fixed = TRUE)
  expect_identical(cli("check")$status, 0L)
  expect_identical(cli("unrecognized")$status, 2L)

  input <- fixture_request()
  generated <- file.path(root, "generated request")
  g <- cli("generate-mappings", input, generated, "--mode", "all-single-swaps", "--arm", "stim",
    "--max-swaps", "1", "--seed", "4")
  expect_identical(g$status, 0L)
  expect_equal(nrow(batch50_declarations(generated)$provenance), 2)
  point <- file.path(root, "point results")
  expect_identical(cli("run", generated, point)$status, 0L)
  verify(point)

  audit <- file.path(root, "audit results")
  expect_identical(cli("audit", input, audit, "--backends", "edgeR,limma-voom")$status, 0L)
  verify(audit)
  expect_identical(cli("read", audit, strrep("0", 64L))$status, 1L)
  expect_identical(cli("audit", input, audit)$status, 1L)
  expect_identical(cli("audit", input, file.path(root, "invalid"), "--backend", "edgeR")$status, 1L)

  declarations <- batch50_declarations(input)
  counts <- readRDS(file.path(input, "counts.rds"))
  axis <- batch50_axis(declarations, colnames(counts), sha256_file(file.path(input, "counts.rds")),
    rownames(counts))
  bundle <- file.path(root, "external bounds")
  dir.create(file.path(bundle, "fits"), recursive = TRUE)
  dir.create(file.path(bundle, "evidence"))
  proof <- "evidence/test-verification.txt"
  writeLines("Synthetic verification fixture", file.path(bundle, proof))
  saveRDS(axis$contract, file.path(bundle, "contract.rds"))
  ids <- names(axis$contract$maps)
  fits <- paste0("fits/", ids, ".rds")
  for (i in seq_along(ids)) {
    genes <- rownames(counts)
    beta <- rep(0, length(genes))
    beta[1:2] <- c(2, if (ids[i] == axis$contract$reference_id) 2 else 0)
    p <- seq_along(genes) / length(genes)
    z <- list(point = data.frame(gene_id = genes, unshrunk = beta, P = p),
      bounds = data.frame(gene_id = genes, beta_lo = beta - .05, beta_hi = beta + .05,
        p_lo = p / 2, p_hi = p))
    saveRDS(c(batch50_fit_identity(axis, ids[i]), z), file.path(bundle, fits[i]))
  }
  ibv_write(data.frame(id = ids, fit_sha256 = vapply(file.path(bundle, fits), sha256_file, ""),
    source = proof, locator = "Synthetic verification fixture"),
    file.path(bundle, "bounds-verification.tsv"))
  index <- file.path(bundle, "manifest.tsv")
  leaves <- list.files(bundle, recursive = TRUE)
  ibv_write(batch50_artifact_manifest(bundle, leaves), index)
  report <- file.path(root, "interval report")
  interval <- cli("report-bounds", bundle, sha256_file(index), report)
  expect_identical(interval$status, 0L, info = paste(interval$lines, collapse = "\n"))
  candidates <- read.delim(file.path(report, "candidate-summary.tsv"))
  expect_setequal(candidates$status, c("robust", "sensitive"))
  expect_identical(cli("report-bounds", bundle, strrep("0", 64L), file.path(root, "bad bound"))$status, 1L)
})
