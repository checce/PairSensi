audit_cli_options <- function(args) {
  allowed <- c("mode", "backends", "arm", "group-col", "metadata", "panel", "flags", "max-swaps", "seed")
  ibv_require(length(args) %% 2L == 0L, "Audit options require --name value pairs")
  if (!length(args)) return(list())
  raw <- args[seq.int(1L, length(args), 2L)]
  keys <- sub("^--", "", raw)
  ibv_require(all(startsWith(raw, "--")) && all(keys %in% allowed) && !anyDuplicated(keys),
    "Unknown or repeated audit option")
  options <- as.list(stats::setNames(args[seq.int(2L, length(args), 2L)], gsub("-", "_", keys)))
  if (!is.null(options$backends)) {
    ibv_require(nzchar(options$backends) && !endsWith(options$backends, ","),
      "Supply a comma-separated list of backend names")
    options$backends <- strsplit(options$backends, ",", fixed = TRUE)[[1L]]
  }
  for (key in intersect(names(options), c("max_swaps", "seed"))) {
    ibv_require(grepl("^[0-9]+$", options[[key]]), paste("Invalid", key))
    options[[key]] <- as.numeric(options[[key]])
  }
  options
}

pairsensi_cli <- function(args) {
  usage <- function() cat(paste(
    "PairSensi 2.0.0",
    "Donor-pairing sensitivity analysis for single-cell differential expression",
    "",
    "pairsensi check",
    "pairsensi generate-mappings <input-dir> <new-dir> --mode all-single-swaps|flagged-swaps --arm ctrl|stim [--metadata file] [--within-group col] [--max-swaps n --seed s] [--flags file] [--panel file]",
    "pairsensi run <request-dir> <new-output-dir>",
    "pairsensi read <output-dir> <manifest-sha256>",
    "pairsensi report-bounds <bundle-dir> <manifest-sha256> <new-output-dir>",
    "pairsensi audit <request-dir> <new-output-dir> [--backends edgeR,limma-voom,DESeq2] [--mode supplied|all-single-swaps|within-group|flagged-swaps] [--arm ctrl|stim] [--group-col col] [--metadata file] [--panel file] [--flags file] [--max-swaps n] [--seed s]",
    sep = "\n"), "\n", sep = "")
  if (!length(args) || args[1L] %in% c("--help", "-h")) {
    usage()
  } else if (identical(args, "--version")) {
    cat("PairSensi 2.0.0\n")
  } else if (identical(args, "check")) {
    packages <- c("edgeR", "statmod", "digest")
    require_packages(packages)
    cat("R", as.character(getRversion()), "\n")
    for (x in packages) cat(x, as.character(utils::packageVersion(x)), "\n")
  } else if (length(args) >= 7L && args[1L] == "generate-mappings") {
    generate_request(portable_root(args[2L]), portable_target(args[3L]), generate_options(args[-(1:3)]))
  } else if (length(args) == 3L && args[1L] == "run") {
    batch50_run(portable_root(args[2L]), portable_target(args[3L]))
  } else if (length(args) == 3L && args[1L] == "read") {
    root <- portable_root(args[2L])
    if (file.exists(file.path(root, "audit-protocol.tsv"))) {
      print(audit_read(root, args[3L]))
    } else {
      batch50_read(root, args[3L])
    }
  } else if (length(args) == 4L && args[1L] == "report-bounds") {
    portable_report(portable_root(args[2L]), args[3L], portable_target(args[4L]))
  } else if (length(args) >= 3L && args[1L] == "audit") {
    print(do.call(pairsensi_audit, c(list(request_dir = args[2L], output_dir = args[3L]),
      audit_cli_options(args[-(1:3)]))))
  } else {
    usage()
    return(2L)
  }
  invisible(0L)
}
