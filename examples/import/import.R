# Convert raw cell counts to a PairSensi request using an explicit physical sample axis.

read_sample_axis <- function(design_dir) {
  read.delim(file.path(design_dir, "samples.tsv"), colClasses = "character", na.strings = "",
    row.names = NULL, check.names = FALSE, quote = "", comment.char = "", fill = FALSE, encoding = "UTF-8")
}

pairsensi_unit_counts <- function(counts, cells, samples) {
  keys <- function(x) {
    is.character(x) && length(x) > 0L && !anyNA(x) && !anyDuplicated(x) &&
      all(grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", x))
  }
  if (!identical(names(samples), c("unit_id", "count_column", "condition")) ||
      !keys(samples$unit_id) || !keys(samples$count_column) ||
      !all(samples$condition %in% c("ctrl", "stim"))) {
    stop("samples.tsv must identify one count column and ctrl or stim condition per physical unit")
  }

  sparse <- inherits(counts, "dgCMatrix")
  if (!sparse && !(is.matrix(counts) && is.numeric(counts))) {
    stop("Use an in-memory numeric matrix or a dgCMatrix of raw counts")
  }
  values <- if (sparse) counts@x else counts
  if (!all(is.finite(values) & values >= 0 & values == floor(values))) {
    stop("Raw counts must be finite nonnegative integers")
  }
  if (!keys(rownames(counts))) stop("Gene IDs must be unique PairSensi keys")
  cell_ids <- colnames(counts)
  metadata_ids <- rownames(cells)
  if (!length(cell_ids) || anyNA(cell_ids) || any(!nzchar(cell_ids)) || anyDuplicated(cell_ids) ||
      anyDuplicated(metadata_ids) || !setequal(cell_ids, metadata_ids)) {
    stop("Raw count columns and cell metadata must have the same unique cell IDs")
  }
  if (!"unit_id" %in% names(cells)) stop("Cell metadata must contain unit_id")

  samples <- samples[order(samples$count_column, method = "radix"), , drop = FALSE]
  unit <- match(cells[cell_ids, "unit_id"], samples$unit_id)
  if (anyNA(unit) || !all(seq_len(nrow(samples)) %in% unit)) {
    stop("Cells must cover exactly the registered physical units")
  }
  membership <- Matrix::sparseMatrix(i = seq_along(cell_ids), j = unit, x = 1,
    dims = c(length(cell_ids), nrow(samples)), dimnames = list(cell_ids, samples$count_column))
  result <- as.matrix(counts %*% membership)
  libraries <- colSums(result)
  if (!all(is.finite(libraries) & libraries > 0 & libraries <= 2^53 - 1)) {
    stop("Each physical unit needs a positive library within the exact integer range")
  }
  result
}

pairsensi_write_request <- function(object, design_dir, output_dir) {
  if (inherits(object, "Seurat")) {
    if (!"RNA" %in% names(object) || !inherits(object[["RNA"]], "Assay5")) {
      stop("The Seurat object needs a v5 RNA assay")
    }
    assay <- object[["RNA"]]
    layers <- SeuratObject::Layers(assay, search = NA)
    if (!identical(layers[grepl("^counts([.]|$)", layers)], "counts")) {
      stop("The Seurat RNA assay needs one joined raw counts layer named counts")
    }
    counts <- SeuratObject::LayerData(assay, layer = "counts")
    cells <- object[[]]
  } else if (inherits(object, "SingleCellExperiment")) {
    if (!"counts" %in% SummarizedExperiment::assayNames(object)) {
      stop("The SingleCellExperiment needs a raw counts assay named counts")
    }
    counts <- SummarizedExperiment::assay(object, "counts")
    cells <- as.data.frame(SummarizedExperiment::colData(object))
  } else {
    stop("Supply a Seurat or SingleCellExperiment object")
  }

  design <- c("samples.tsv", "mappings.tsv", "provenance.tsv", "request.tsv")
  design_files <- file.path(design_dir, design)
  if (!all(file.exists(design_files) & !dir.exists(design_files))) {
    stop("The design directory needs samples.tsv, mappings.tsv, provenance.tsv and request.tsv")
  }
  if (file.exists(output_dir) || !dir.exists(dirname(output_dir))) {
    stop("Use a new request directory with an existing parent")
  }
  stage <- tempfile("pairsensi-request-", tmpdir = dirname(output_dir))
  if (!dir.create(stage)) stop("Cannot create the request staging directory")
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  if (!all(file.copy(design_files, file.path(stage, design)))) stop("Cannot stage the design TSVs")
  summed <- pairsensi_unit_counts(counts, cells, read_sample_axis(stage))
  saveRDS(summed, file.path(stage, "counts.rds"), version = 2L)
  if (file.exists(output_dir) || !file.rename(stage, output_dir)) {
    stop("Cannot publish the request directory")
  }
  invisible(summed)
}

run_demo <- function(pairsensi_dir, output_dir) {
  design_dir <- file.path(pairsensi_dir, "example", "request")
  reference <- readRDS(file.path(design_dir, "counts.rds"))
  samples <- read_sample_axis(design_dir)

  # Allocate each bundled total across four synthetic cells with a known sum.
  unit <- rep(seq_len(ncol(reference)), each = 4L)
  within_unit <- rep(seq_len(4L), times = ncol(reference))
  totals <- reference[, unit, drop = FALSE]
  counts <- totals %/% 4L + sweep(totals %% 4L, 2L, within_unit, `>=`)
  colnames(counts) <- sprintf("Cell%03d", seq_along(unit))
  counts <- Matrix::Matrix(counts, sparse = TRUE)
  cells <- data.frame(unit_id = samples$unit_id[match(colnames(reference)[unit], samples$count_column)],
    row.names = colnames(counts))
  seurat <- SeuratObject::CreateSeuratObject(SeuratObject::CreateAssay5Object(counts = counts),
    assay = "RNA", meta.data = cells)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts),
    colData = S4Vectors::DataFrame(cells))

  if (file.exists(output_dir) || !dir.create(output_dir)) stop("Use a new demo output directory")
  from_seurat <- pairsensi_write_request(seurat, design_dir, file.path(output_dir, "seurat"))
  from_sce <- pairsensi_write_request(sce, design_dir, file.path(output_dir, "sce"))
  stopifnot(identical(from_seurat, reference), identical(from_sce, reference))
  cat("Both requests reproduce the bundled count matrix and physical sample axis.\n")
}

if (sys.nframe() == 0L) {
  if (.Platform$OS.type == "windows" && Sys.getlocale("LC_CTYPE") == "C") {
    invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", ".UTF-8")))
  }
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Usage: Rscript --vanilla import.R <PairSensi-dir> <new-demo-output-dir>")
  run_demo(args[1L], args[2L])
}
