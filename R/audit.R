#' Audit fixed pseudobulk counts across alternative donor pairings
#'
#' Generate single-swap scenarios or fit supplied mappings. All fits use the
#' reference design's filtered gene family and TMM exposure. Shortlists contain
#' up to 20 directed genes with absolute unshrunk log2 fold change of at least
#' 0.5, ordered by raw P value and then gene key.
#'
#' @param counts A named numeric matrix, a sparse dgCMatrix, or a
#'   SummarizedExperiment or SingleCellExperiment with a raw `counts` assay.
#' @param samples A data frame for matrix input with `unit_id`, `count_column`,
#'   `condition` (`ctrl` or `stim`) and reference `donor`. For objects these
#'   fields come from colData and count_column defaults to assay column names.
#' @param request_dir A directory in the five-file PairSensi request format.
#'   Use this independently of counts and samples.
#' @param mode One of `supplied`, `all-single-swaps`, `within-group`, or
#'   `flagged-swaps`. Directories default to supplied and objects or matrices
#'   default to all-single-swaps.
#' @param backends A character vector selecting `edgeR`, `limma-voom` or
#'   `DESeq2`. DESeq2 must be installed when selected.
#' @param arm The arm (`stim` or `ctrl`) to exchange in generated maps.
#' @param group_col Optional grouping column, required in within-group mode.
#'   Use it in flagged-swaps to restrict exchanges to the same group.
#' @param metadata Optional data frame or TSV keyed by `unit_id` with grouping
#'   values. The default metadata is the sample data or the request technical TSV.
#' @param panel Optional fixed expression panel for flagged-swaps, given as a
#'   data frame or TSV with `gene` and common `margin` columns.
#' @param flags Optional reviewed flagged-swaps edges given as a data frame or
#'   TSV with `left`, `right` and `evidence` columns.
#' @param max_swaps Positive integer cap on swaps. The default is 20 in
#'   flagged-swaps and unlimited in the enumeration modes.
#' @param seed Nonnegative integer used by SHA-256 selection when enumeration
#'   is capped. The function does not change the R random number state.
#' @param aggregate_by For a cell-level SingleCellExperiment only, a colData
#'   column identifying each cell's physical pseudobulk unit. The unit's donor,
#'   condition and selected grouping values must agree among its cells.
#' @param output_dir Optional new directory in an existing parent where the
#'   audit tables, serialized result and SHA-256 manifest are published.
#'
#' @return A `pairsensi_audit` object containing `candidate_summary`,
#'   `mapping_results`, `cross_backend_agreement`, `screen_summary`,
#'   `manifest_sha256`, coverage, and the fixed input and fit receipts.
#' @details The sex-ratio screen uses XIST and Y markers from unfiltered
#'   counts with HGNC gene symbols. It can nominate a single reciprocal
#'   conflict. Same-sex exchanges require additional evidence or enumeration.
#'   Results describe point fits under the supplied scenarios. The CLI
#'   report-bounds command evaluates independently verified interval bundles.
#' @export
#' @examples
#' request <- system.file("extdata", "request", package = "PairSensi")
#' result <- pairsensi_audit(request_dir = request)
#' summary(result)
pairsensi_audit <- function(counts = NULL, samples = NULL, request_dir = NULL,
    mode = NULL, backends = "edgeR", arm = "stim", group_col = NULL, metadata = NULL,
    panel = NULL, flags = NULL, max_swaps = NULL, seed = 0L, aggregate_by = NULL,
    output_dir = NULL) {
  require_packages(c("edgeR", "digest"))
  ibv_require(requireNamespace("statmod", quietly = TRUE), "Missing required R package: statmod")
  ibv_require(is.character(backends) && length(backends) > 0L && !anyNA(backends) &&
    !anyDuplicated(backends) && all(backends %in% audit_backends),
    "Select unique backends from edgeR, limma-voom and DESeq2")
  backends <- audit_backends[audit_backends %in% backends]
  if ("limma-voom" %in% backends) require_packages("limma")
  if ("DESeq2" %in% backends) require_packages(c("DESeq2", "S4Vectors"))
  from_dir <- !is.null(request_dir)
  ibv_require(if (from_dir) is.null(counts) && is.null(samples) && is.null(aggregate_by) else
    !is.null(counts), "Supply either request_dir or counts and sample metadata")
  if (is.null(mode)) mode <- if (from_dir) "supplied" else "all-single-swaps"
  mode <- match.arg(mode, c("supplied", "all-single-swaps", "within-group", "flagged-swaps"))
  arm <- match.arg(arm, c("stim", "ctrl"))
  ibv_require(mode != "supplied" || from_dir, "supplied mode needs a five-file request directory")
  ibv_require(mode != "within-group" || !is.null(group_col), "within-group requires group_col")
  ibv_require(is.null(group_col) || (is.character(group_col) && length(group_col) == 1L &&
    !is.na(group_col) && nzchar(group_col) && mode %in% c("within-group", "flagged-swaps")),
    "group_col is used in within-group and flagged-swaps modes")
  ibv_require(is.null(aggregate_by) || (is.character(aggregate_by) && length(aggregate_by) == 1L &&
    !is.na(aggregate_by) && nzchar(aggregate_by)), "aggregate_by must name one colData column")
  ibv_require(is.null(metadata) || !is.null(group_col), "metadata requires group_col")
  ibv_require((is.null(panel) && is.null(flags)) || mode == "flagged-swaps",
    "panel and flags are used in flagged-swaps mode")
  audit_validate_limit(seed, 0L, "seed")
  if (!is.null(max_swaps)) {
    audit_validate_limit(max_swaps, 1L, "max_swaps")
    ibv_require(mode != "supplied", "max_swaps applies only to generated mappings")
  }
  if (mode == "flagged-swaps" && is.null(max_swaps)) max_swaps <- 20L
  if (!is.null(output_dir)) {
    output_dir <- portable_target(output_dir)
    ibv_require(!file.exists(output_dir), "Output directory already exists")
  }
  if (from_dir) {
    root <- portable_root(request_dir)
    if (!is.null(output_dir)) batch50_keys(root, output_dir)
    input <- audit_directory_input(root)
  } else {
    input <- audit_object_input(counts, samples, aggregate_by,
      if (is.null(metadata)) group_col else NULL)
  }
  options <- list(metadata = audit_option_table(metadata),
    panel = audit_option_table(panel, c("gene", "margin")),
    flags = audit_option_table(flags, c("left", "right", "evidence")))
  files <- !vapply(options, function(x) is.null(x$original), logical(1))
  provided <- !vapply(options, function(x) is.null(x$pin), logical(1))
  option_hashes <- vapply(options[provided], `[[`, "", "pin")
  option_receipt <- data.frame(path = paste0("option-", names(option_hashes), recycle0 = TRUE),
    sha256 = unname(option_hashes))
  originals <- c(input$originals, unlist(lapply(options[files], `[[`, "original"), use.names = FALSE))
  original_hashes <- c(if (from_dir) input$hashes$sha256, unname(option_hashes[names(options)[files]]))

  d <- input$declarations
  axis <- batch50_axis(d, colnames(input$counts), input$pin, rownames(input$counts))
  pairs <- batch50_technical(d, axis)
  qualification <- batch50_qualify(d, axis, input$hashes, pairs)
  supplied_qualification <- qualification[qualification$reference, , drop = FALSE]
  screen <- list(note = paste("Sex-ratio screening can nominate reciprocal marker conflicts.",
    "Same-sex swaps require other evidence or enumeration."))
  if (mode != "supplied") {
    group <- options$metadata$data
    if (is.null(group)) group <- input$metadata
    generated <- audit_generate(input, axis, mode, arm, group_col, group, options$panel$data,
      options$flags$data, max_swaps, as.integer(seed))
    d <- generated$declarations
    screen <- c(screen, generated[setdiff(names(generated), "declarations")])
    axis <- batch50_axis(d, colnames(input$counts), input$pin, rownames(input$counts))
    pairs <- batch50_technical(d, axis)
    qualification <- batch50_qualify(d, axis, input$hashes, pairs)
  }
  screen$settings <- data.frame(mode = mode, arm = if (mode == "supplied") NA_character_ else arm,
    group_col = if (is.null(group_col)) NA_character_ else group_col,
    max_swaps = if (is.null(max_swaps)) NA_integer_ else as.integer(max_swaps),
    seed = as.integer(seed), possible = if (is.null(screen$possible)) NA_integer_ else screen$possible,
    considered = if (is.null(screen$considered)) NA_integer_ else screen$considered,
    eligible = if (is.null(screen$eligible)) NA_integer_ else screen$eligible,
    selected = if (is.null(screen$selected)) NA_integer_ else screen$selected, note = screen$note)
  maps <- axis$contract$maps
  reference <- axis$contract$reference_id
  models <- lapply(maps, batch50_design)
  frozen <- audit_freeze(input$counts, models[[reference]])
  if ("DESeq2" %in% backends) {
    ibv_require(all(frozen$y$counts <= .Machine$integer.max),
      "DESeq2 requires each retained count to fit in an R integer")
  }
  fits <- list()
  for (backend in backends) {
    for (id in names(maps)) {
      fits[[length(fits) + 1L]] <- audit_fit_mapping(backend, id, models[[id]], maps[[id]], frozen)
    }
  }
  points <- do.call(rbind, lapply(fits, `[[`, "point"))
  coverage <- do.call(rbind, lapply(fits, `[[`, "coverage"))
  candidates <- audit_candidates(points, coverage, backends, reference)
  mapping_table <- do.call(rbind, lapply(names(maps), function(id) data.frame(id = id, maps[[id]])))
  packages <- c("edgeR", "statmod", "digest",
    if ("limma-voom" %in% backends) "limma", if ("DESeq2" %in% backends) "DESeq2")
  runtime <- data.frame(component = c("R", packages),
    version = c(as.character(getRversion()), vapply(packages,
      function(p) as.character(utils::packageVersion(p)), "")), row.names = NULL)
  result <- structure(list(candidate_summary = candidates$candidate, mapping_results = points,
    cross_backend_agreement = candidates$agreement, screen_summary = screen,
    fit_coverage = coverage, gene_filter = frozen$filter, normalization = frozen$normalization,
    fixed_samples = axis$samples, mappings = mapping_table, mapping_qualification = qualification,
    input_reference_qualification = supplied_qualification, technical_pairs = pairs,
    reference_id = reference, backends = backends, input_receipt = rbind(input$hashes, option_receipt),
    runtime = runtime), class = "pairsensi_audit")
  result$manifest_sha256 <- audit_publish(result, output_dir, originals, original_hashes)
  result
}

audit_validate_limit <- function(value, minimum, label) {
  ibv_require(is.numeric(value) && length(value) == 1L && is.finite(value) &&
    value == trunc(value) && value >= minimum && value <= .Machine$integer.max,
    paste(label, "must be one integer between", minimum, "and the R integer limit"))
}

#' @rdname pairsensi_audit
#' @param object An audit result for summarization.
#' @param x An audit result to print.
#' @param ... Reserved for method compatibility.
#' @export
summary.pairsensi_audit <- function(object, ...) {
  counts <- table(factor(object$fit_coverage$backend, levels = object$backends),
    factor(object$fit_coverage$fit_status, levels = c("complete", "partial", "failed")))
  list(mode = object$screen_summary$settings$mode, reference_id = object$reference_id,
    fits = counts, tested_genes = sum(object$gene_filter$keep),
    retained_candidates = sum(object$cross_backend_agreement$all_backends_retained, na.rm = TRUE),
    manifest_sha256 = object$manifest_sha256)
}

#' @rdname pairsensi_audit
#' @export
print.pairsensi_audit <- function(x, ...) {
  info <- summary(x)
  cat("PairSensi point audit (", info$mode, ")\n", sep = "")
  cat("Reference:", info$reference_id, "| Fixed genes:", info$tested_genes, "\n")
  print(info$fits)
  if (length(x$backends) >= 2L) cat("Directed candidates retained across backends:", info$retained_candidates, "\n")
  if (info$mode == "flagged-swaps") cat(x$screen_summary$note, "\n")
  cat("Manifest SHA-256:", info$manifest_sha256, "\n")
  invisible(x)
}
