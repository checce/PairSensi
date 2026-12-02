#!/usr/bin/env Rscript
if (.Platform$OS.type == "windows" && Sys.getlocale("LC_CTYPE") == "C")
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", ".UTF-8")))
entry <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- dirname(sub("^--file=", "", entry[1L]))
env <- new.env(parent = globalenv())
sys.source(file.path(root, "R", "kernel.R"), envir = env)
sys.source(file.path(root, "R", "portable.R"), envir = env)
args <- commandArgs(trailingOnly = TRUE)
usage <- function() cat(paste(
  "PairSensi 0.1.1",
  "Donor-pairing sensitivity analysis for single-cell differential expression",
  "",
  "pairsensi check",
  "pairsensi run <request-dir> <new-output-dir>",
  "pairsensi read <output-dir> <manifest-sha256>",
  "pairsensi report-bounds <bundle-dir> <manifest-sha256> <new-output-dir>",
  sep = "\n"), "\n", sep = "")
tryCatch({
  if (!length(args) || args[1L] %in% c("--help", "-h")) {
    usage()
  } else if (identical(args, "--version")) {
    cat("PairSensi 0.1.1\n")
  } else if (identical(args, "check")) {
    packages <- c("edgeR", "statmod", "digest")
    env$require_packages(packages)
    cat("R", as.character(getRversion()), "\n")
    for (x in packages) cat(x, as.character(utils::packageVersion(x)), "\n")
  } else if (length(args) == 3L && args[1L] == "run") {
    env$batch50_run(env$portable_root(args[2L]), env$portable_target(args[3L]))
  } else if (length(args) == 3L && args[1L] == "read") {
    env$batch50_read(env$portable_root(args[2L]), args[3L])
  } else if (length(args) == 4L && args[1L] == "report-bounds") {
    env$portable_report(env$portable_root(args[2L]), args[3L], env$portable_target(args[4L]))
  } else {
    usage()
    quit(save = "no", status = 2L)
  }
}, error = function(e) {
  message("PairSensi: ", conditionMessage(e))
  quit(save = "no", status = 1L)
})
