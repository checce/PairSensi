audit_protocol <- "pairsensi-audit-1"

audit_tables <- function(result) {
  tables <- list(
    "audit-protocol.tsv" = data.frame(protocol = audit_protocol, pairsensi = "2.0.0"),
    "candidate-summary.tsv" = result$candidate_summary,
    "mapping-results.tsv" = result$mapping_results,
    "cross-backend-agreement.tsv" = result$cross_backend_agreement,
    "screen-summary.tsv" = result$screen_summary$settings,
    "screen-units.tsv" = result$screen_summary$units,
    "screen-edges.tsv" = result$screen_summary$edges,
    "fit-coverage.tsv" = result$fit_coverage,
    "gene-filter.tsv" = result$gene_filter,
    "normalization.tsv" = result$normalization,
    "fixed-samples.tsv" = result$fixed_samples,
    "mappings.tsv" = result$mappings,
    "mapping-qualification.tsv" = result$mapping_qualification,
    "input-reference-qualification.tsv" = result$input_reference_qualification,
    "technical-pairs.tsv" = result$technical_pairs,
    "input-receipt.tsv" = result$input_receipt,
    "runtime.tsv" = result$runtime)
  Filter(Negate(is.null), tables)
}

audit_text <- function(column) {
  if (is.character(column)) return(encodeString(enc2utf8(column), na.encode = FALSE))
  as.character(column)
}

audit_write <- function(value, path) {
  value[] <- lapply(value, function(column) {
    if (!is.double(column)) return(audit_text(column))
    formatted <- trimws(formatC(column, format = "g", digits = 17L, decimal.mark = "."))
    formatted[is.na(column)] <- NA_character_
    formatted
  })
  ibv_write(value, path)
}

audit_check_table <- function(expected, path) {
  observed <- batch50_tsv(path, names(expected))
  match_column <- function(x, y) {
    if (is.double(x)) {
      # Seventeen digits round-trip the binary64 value. C libraries can
      # render a different last digit for the same value.
      return(identical(is.na(x), is.na(y)) && identical(x, suppressWarnings(as.numeric(y))))
    }
    text <- audit_text(x)
    text[!is.na(text) & !nzchar(text)] <- NA_character_
    identical(text, y)
  }
  ibv_require(all(mapply(match_column, expected, observed, USE.NAMES = FALSE)),
    paste("Audit readback differs for", basename(path)))
}

audit_publish <- function(result, output, originals, hashes) {
  parent <- tempdir()
  if (!is.null(output)) {
    lock <- paste0(output, ".lock")
    ibv_require(dir.create(lock, showWarnings = FALSE), "Output is locked")
    on.exit(unlink(lock, recursive = TRUE), add = TRUE)
    parent <- dirname(output)
  }
  stage <- tempfile("pairsensi-audit-", tmpdir = parent)
  ibv_require(dir.create(stage), "Cannot stage the audit result")
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  tables <- audit_tables(result)
  for (name in names(tables)) audit_write(tables[[name]], file.path(stage, name))
  leaf <- "audit-result.rds"
  # Version 2 uses XDR with no locale encoding header. The on-disk result
  # deliberately excludes its own manifest pin.
  saveRDS(result, file.path(stage, leaf), version = 2L, compress = FALSE)
  index <- file.path(stage, "manifest.tsv")
  ibv_write(batch50_artifact_manifest(stage, c(leaf, names(tables))), index)
  pin <- sha256_file(index)
  ibv_require(!length(originals) ||
    identical(unname(vapply(originals, sha256_file, "")), hashes),
    "Audit input files changed during analysis")
  if (!is.null(output)) {
    ibv_require(!file.exists(output) && file.rename(stage, output), "Cannot publish the staged audit result")
  }
  pin
}

audit_read <- function(root, pin) {
  require_packages("digest")
  stage <- tempfile("pairsensi-audit-read-")
  on.exit(unlink(stage, recursive = TRUE))
  manifest <- portable_manifest(root, pin, stage, kind = "Audit")
  protocol <- batch50_tsv(file.path(stage, "audit-protocol.tsv"), c("protocol", "pairsensi"))
  ibv_require(identical(protocol$protocol, audit_protocol), "Unknown audit protocol")
  file <- "audit-result.rds"
  ibv_require(file %in% manifest$path, "Audit manifest lacks a result")
  result <- readRDS(file.path(stage, file))
  ibv_require(inherits(result, "pairsensi_audit"), "Invalid audit result object")
  tables <- audit_tables(result)
  ibv_require(setequal(manifest$path, c(file, names(tables))), "Unexpected audit output inventory")
  for (name in names(tables)) {
    audit_check_table(tables[[name]], file.path(stage, name))
  }
  result$manifest_sha256 <- pin
  message("Verified ", nrow(result$fit_coverage), " audit fit outcomes with zero new fits.")
  invisible(result)
}
