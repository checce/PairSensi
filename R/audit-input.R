audit_validate_counts <- function(counts, cell_level = FALSE) {
  sparse <- inherits(counts, "dgCMatrix")
  ibv_require(sparse || (is.matrix(counts) && is.numeric(counts)),
    "Use a numeric count matrix or a dgCMatrix of raw counts")
  values <- if (sparse) counts@x else counts
  ibv_require(mapping_keys(rownames(counts)) && all(is.finite(values) &
    values >= 0 & values == floor(values)), "Counts need unique gene keys and nonnegative integers")
  if (cell_level) {
    ids <- colnames(counts)
    ibv_require(length(ids) > 0L && !anyNA(ids) && all(nzchar(ids)) &&
      !anyDuplicated(ids), "Cell count columns need unique nonempty names")
  } else {
    libraries <- if (sparse) Matrix::colSums(counts) else colSums(counts)
    ibv_require(mapping_keys(colnames(counts)) &&
      all(libraries > 0 & libraries <= 2^53 - 1),
      "Physical count columns need unique keys and positive integer libraries within binary64 precision")
  }
}

audit_aggregate <- function(counts, samples, aggregate_by, group_col) {
  require_packages("Matrix")
  audit_validate_counts(counts, cell_level = TRUE)
  keys <- as.character(samples[[aggregate_by]])
  units <- sort(unique(keys), method = "radix", na.last = TRUE)
  ibv_require(length(keys) == ncol(counts) && mapping_keys(units),
    "aggregate_by must identify a valid physical unit for each cell")
  fields <- unique(c("donor", "condition", group_col, intersect(batch50_axes, names(samples))))
  ibv_require(all(fields %in% names(samples)), "Cell metadata lacks donor, condition or a selected group")
  indices <- match(keys, units)
  first <- match(units, keys)
  for (field in fields) {
    values <- as.character(samples[[field]])
    ibv_require(identical(values, values[first][indices]),
      paste("Cells in each physical unit must agree on", field))
  }
  membership <- Matrix::sparseMatrix(i = seq_along(indices), j = indices, x = 1,
    dims = c(length(indices), length(units)), dimnames = list(colnames(counts), units))
  metadata <- data.frame(unit_id = units, count_column = units, samples[first, fields, drop = FALSE],
    row.names = NULL)
  list(counts = as.matrix(counts %*% membership), samples = metadata)
}

audit_reference_declarations <- function(samples) {
  required <- c("unit_id", "count_column", "condition", "donor")
  ibv_require(is.data.frame(samples) && !anyDuplicated(names(samples)) &&
    all(required %in% names(samples)), "Samples must contain unit_id, count_column, condition and donor")
  s <- as.data.frame(lapply(samples[required], as.character))
  list(
    samples = s[c("unit_id", "count_column", "condition")],
    mappings = data.frame(id = "reference", unit_id = s$unit_id, donor = s$donor),
    request = data.frame(type = "artificial", completeness = "complete", reference_id = "reference",
      reference_status = "designated", notes = "User-designated reference"),
    provenance = data.frame(id = "reference", locator = "User-designated reference")
  )
}

audit_object_input <- function(counts, samples, aggregate_by, group_col) {
  if (inherits(counts, "SummarizedExperiment")) {
    require_packages("SummarizedExperiment")
    ibv_require(is.null(samples), "Use colData for a SummarizedExperiment input")
    object <- counts
    ibv_require("counts" %in% SummarizedExperiment::assayNames(object),
      "The object must have a raw counts assay")
    counts <- SummarizedExperiment::assay(object, "counts")
    samples <- as.data.frame(SummarizedExperiment::colData(object))
    if (!is.null(aggregate_by)) {
      ibv_require(inherits(object, "SingleCellExperiment"), "aggregate_by requires a SingleCellExperiment")
      inputs <- audit_aggregate(counts, samples, aggregate_by, group_col)
      counts <- inputs$counts
      samples <- inputs$samples
    } else if (!"count_column" %in% names(samples)) {
      samples$count_column <- colnames(counts)
    }
  } else {
    ibv_require(is.null(aggregate_by), "aggregate_by requires a SingleCellExperiment")
  }
  if (inherits(counts, "dgCMatrix")) require_packages("Matrix")
  audit_validate_counts(counts)
  counts <- as.matrix(counts)
  # Remove storage-mode differences between raw integer counts and equivalent
  # pseudobulk objects assembled with sparse matrix multiplication.
  dim_ids <- dimnames(counts)
  counts <- matrix(as.double(counts), nrow = nrow(counts), dimnames = unname(dim_ids))
  d <- audit_reference_declarations(samples)
  tech <- intersect(batch50_axes, names(samples))
  if (length(tech)) {
    d$technical <- data.frame(unit_id = d$samples$unit_id)
    for (field in batch50_axes) d$technical[[field]] <- if (field %in% tech) {
      as.character(samples[[field]])
    } else NA_character_
  }
  pin <- digest::digest(counts, algo = "sha256", serializeVersion = 2L)
  list(counts = counts, declarations = d, metadata = samples,
    hashes = data.frame(path = "counts-matrix", sha256 = pin), originals = character(), pin = pin)
}

audit_directory_input <- function(root) {
  snapshot <- tempfile("pairsensi-audit-input-")
  on.exit(unlink(snapshot, recursive = TRUE))
  mandatory <- c("counts.rds", names(batch50_schemas)[1:4])
  optional <- names(batch50_schemas)[-(1:4)]
  hashes <- batch50_snapshot(root, c(mandatory, optional[file.exists(file.path(root, optional))]), snapshot)
  declarations <- batch50_declarations(snapshot)
  evidence <- batch50_evidence_paths(declarations$attestations)
  if (length(evidence)) {
    ibv_require(portable_leaves(evidence), "Evidence paths are not portable file names")
    hashes <- rbind(hashes, batch50_snapshot(root, evidence, snapshot))
  }
  list(counts = batch50_count_matrix(file.path(snapshot, "counts.rds")), declarations = declarations,
    metadata = declarations$technical, hashes = hashes, originals = file.path(root, hashes$path),
    pin = hashes$sha256[1L])
}

audit_option_table <- function(value, fields = NULL) {
  if (is.null(value)) return(list(data = NULL, pin = NULL, original = NULL))
  path <- pin <- NULL
  if (is.character(value)) {
    ibv_require(length(value) == 1L && !is.na(value) && file.exists(value) && !dir.exists(value),
      "Supply a data frame or an existing TSV option file")
    path <- normalizePath(value, winslash = "/", mustWork = TRUE)
    snapshot <- tempfile("pairsensi-audit-option-")
    on.exit(unlink(snapshot))
    ibv_require(file.copy(path, snapshot), "Cannot snapshot a TSV option file")
    pin <- sha256_file(snapshot)
    value <- utils::read.delim(snapshot, colClasses = "character", check.names = FALSE,
      quote = "", comment.char = "", na.strings = "", fill = FALSE, encoding = "UTF-8")
  }
  ibv_require(is.data.frame(value) && !anyDuplicated(names(value)) &&
    (is.null(fields) || identical(names(value), fields)) &&
    all(vapply(value, function(x) is.atomic(x) && is.null(dim(x)), TRUE)),
    "Unexpected audit option table columns")
  value <- as.data.frame(lapply(value, as.character), check.names = FALSE)
  if (is.null(pin)) pin <- digest::digest(value, algo = "sha256", serializeVersion = 2L)
  list(data = value, pin = pin, original = path)
}
