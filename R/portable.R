# The numerical kernels and historical run outputs live in kernel.R.
portable_leaves <- function(paths) {
  if (!length(paths) || anyNA(paths) || anyDuplicated(tolower(paths))) return(FALSE)
  if (!all(grepl("^[A-Za-z0-9_.,+-]+(/[A-Za-z0-9_.,+-]+)*$", paths))) return(FALSE)
  parts <- unlist(strsplit(paths, "/", fixed = TRUE), use.names = FALSE)
  !any(nchar(parts, type = "bytes") > 255L | grepl("[.]$", parts) |
    grepl("^(CON|PRN|AUX|NUL|COM[0-9]|LPT[0-9])([.]|$)", parts, ignore.case = TRUE))
}

portable_run_read_leaves <- function(paths) {
  # Archived point outputs allow the full historical file-name alphabet.
  !anyNA(paths) && science_path_axis(paste0("run/", paths))
}

portable_read_root <- function(dir, pin) {
  ibv_require(length(dir) == 1L && dir.exists(dir) && mapping_sha(pin),
    "Supply an existing output directory and its independently retained manifest SHA-256")
}

portable_root <- function(path) {
  ibv_require(dir.exists(path), "Input directory does not exist")
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

portable_target <- function(path) {
  leaf <- basename(path)
  ibv_require(nzchar(path) && grepl("^[^/\\\\]+$", leaf) &&
    !grepl('^[[:space:]]|[.[:space:]]$|[<>:"|?*[:cntrl:]]', leaf) &&
    !grepl("^(CON|PRN|AUX|NUL|COM[0-9]|LPT[0-9])([.]|$)", leaf, ignore.case = TRUE),
    "Invalid new output directory name")
  file.path(portable_root(dirname(path)), leaf)
}

batch50_keys <- function(input, output) {
  portable_root(input)
  portable_target(output)
  ibv_require(!file.exists(output), "Output directory already exists")
  input_real <- portable_root(input)
  parent <- portable_root(dirname(output))
  if (.Platform$OS.type == "windows") {
    input_real <- tolower(input_real)
    parent <- tolower(parent)
  }
  ibv_require(parent != input_real && !startsWith(parent, paste0(sub("/$", "", input_real), "/")),
    "Output must be outside the input directory")
}

portable_manifest <- function(root, pin, stage, kind = "Bounds") {
  portable_read_root(root, pin)
  index <- "manifest.tsv"
  copy <- batch50_snapshot(root, index, stage)
  ibv_require(identical(copy$sha256, pin),
    paste("Unverified", tolower(kind), "manifest SHA-256"))
  manifest <- batch50_tsv(file.path(stage, index), c("path", "sha256"))
  ibv_require(portable_leaves(manifest$path) && !index %in% tolower(manifest$path) &&
    !anyNA(manifest$sha256) && all(grepl("^[0-9a-f]{64}$", manifest$sha256)),
    "Invalid bundle-relative manifest")
  hashes <- batch50_snapshot(root, manifest$path, stage)
  ibv_require(identical(hashes, manifest) &&
    setequal(list.files(root, recursive = TRUE, all.files = TRUE), c(index, manifest$path)),
    paste(kind, "bundle inventory or artifact SHA-256 disagrees"))
  manifest
}

portable_bounds <- function(root, pin, stage) {
  manifest <- portable_manifest(root, pin, stage)
  ibv_require("contract.rds" %in% manifest$path, "Bounds bundle lacks contract.rds")
  contract <- readRDS(file.path(stage, "contract.rds"))
  signatures <- mapping_validate_contract(contract)
  ids <- names(contract$maps)
  ref <- contract$maps[[contract$reference_id]]
  for (map in contract$maps) {
    ibv_require(identical(map$condition[match(ref$unit_id, map$unit_id)], ref$condition),
      "A bounds mapping changed the fixed condition axis")
  }
  fits <- paste0("fits/", ids, ".rds")
  verification <- "bounds-verification.tsv"
  ibv_require(all(c(verification, fits) %in% manifest$path), "Bounds bundle lacks fits or verification declarations")
  proofs <- batch50_tsv(file.path(stage, verification), c("id", "fit_sha256", "source", "locator"))
  ibv_require(mapping_keys(proofs$id) && setequal(proofs$id, ids) &&
    identical(proofs$fit_sha256[match(ids, proofs$id)], manifest$sha256[match(fits, manifest$path)]) &&
    batch50_text(proofs$locator) && portable_leaves(unique(proofs$source)) &&
    all(startsWith(proofs$source, "evidence/") & proofs$source %in% manifest$path),
    "Each interval fit requires a hash-bound external verification record")
  evidence_tabs <- c(
    if (contract$type == "source" && contract$completeness == "complete") "set-evidence.tsv",
    if (contract$reference_status == "independently_confirmed") "reference-evidence.tsv")
  declarations <- c("contract.rds", fits, evidence_tabs, verification, unique(proofs$source))
  ibv_require(all(declarations %in% manifest$path), "Bounds bundle lacks source declarations")
  evidence_read <- function(path) {
    data <- ibv_read(file.path(stage, sub("^bundle/", "", path)))
    column <- intersect(c("set_source", "identity_source"), names(data))
    if (length(column) == 1L) {
      ibv_require(portable_leaves(unique(data[[column]])), "Invalid bundle-relative source record")
      data[[column]] <- paste0("bundle/", data[[column]])
    }
    data
  }
  logical_index <- manifest
  logical_index$path <- paste0("bundle/", manifest$path)
  mapping_validate_evidence(contract, signatures$designs, "bundle", logical_index,
    paste0("bundle/", declarations), evidence_read)
  cases <- setNames(lapply(seq_along(ids), function(i)
    mapping_validate_fit(readRDS(file.path(stage, fits[i])), contract, signatures, ids[i])), ids)
  list(contract = contract, cases = cases, manifest = manifest, proofs = proofs)
}

portable_report_markdown <- function(stage, tables, mode) {
  registry <- tables[["scenario-registry.tsv"]]
  result <- tables[["candidate-summary.tsv"]]
  reference <- if (mode == "interval") result$reference_point else result$reference_point %in% TRUE
  lines <- c("# PairSensi sensitivity report", "", paste("Analysis mode", mode),
    "", paste("Supplied mappings", nrow(registry)),
    paste("Directed members observed in the reference point list", sum(reference, na.rm = TRUE)), "")
  if (mode == "interval") {
    states <- c("robust", "sensitive", "undetermined")
    lines <- c(lines, "Candidate states across the supplied mappings", "",
      paste("- ", states, " \u2014 ", vapply(states, function(x) sum(result$status == x), 0L), sep = ""),
      "", paste("Confirmed reference displacements", sum(result$confirmed_reference_displacement)),
      "", "States use the submitted external verification, fixed mapping set and reference declarations.")
  } else {
    coverage <- tables[["fit-coverage.tsv"]]
    lines <- c(lines, paste("Completed fits", sum(coverage$fit_status == "complete"), "of", nrow(coverage)),
      "", "Single-environment points describe the supplied mappings. Numerical intervals and certified states are undetermined.")
  }
  writeLines(enc2utf8(c(lines, "", "See the scenario registry and candidate tables for the per-mapping and directed results.")),
    file.path(stage, "report.md"), useBytes = TRUE)
}

portable_report <- function(root, pin, output) {
  require_packages("digest")
  batch50_keys(root, output)
  lock <- paste0(output, ".lock")
  ibv_require(dir.create(lock, showWarnings = FALSE), "Output is locked")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  snapshot <- tempfile("pairsensi-input-")
  stage <- tempfile("pairsensi-report-", tmpdir = dirname(output))
  ibv_require(dir.create(snapshot), "Cannot stage the bounds bundle")
  on.exit(unlink(snapshot, recursive = TRUE), add = TRUE)
  ibv_require(dir.create(stage), "Cannot stage the bounds report")
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  bundle <- portable_bounds(root, pin, snapshot)
  tables <- mapping_report(bundle)
  tables[["input-receipt.tsv"]] <- rbind(data.frame(path = "manifest.tsv", sha256 = pin), bundle$manifest)
  tables[["bounds-verification.tsv"]] <- bundle$proofs
  for (name in names(tables)) ibv_write(tables[[name]], file.path(stage, name))
  portable_report_markdown(stage, tables, "interval")
  ibv_write(batch50_artifact_manifest(stage, list.files(stage)), file.path(stage, "manifest.tsv"))
  receipt <- tables[["input-receipt.tsv"]]
  ibv_require(identical(receipt$sha256, unname(vapply(file.path(root, receipt$path), sha256_file, ""))),
    "Bounds inputs changed during analysis")
  ibv_require(!file.exists(output) && file.rename(stage, output), "Cannot publish the bounds report")
  out_pin <- sha256_file(file.path(output, "manifest.tsv"))
  cat("Published bounds report for", length(bundle$cases), "mappings. Manifest SHA-256:", out_pin, "\n")
  invisible(out_pin)
}
