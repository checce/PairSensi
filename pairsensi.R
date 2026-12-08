#!/usr/bin/env Rscript
if (.Platform$OS.type == "windows" && Sys.getlocale("LC_CTYPE") == "C")
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", ".UTF-8")))
entry <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
root <- dirname(sub("^--file=", "", entry[1L]))
env <- new.env(parent = globalenv())
status <- tryCatch({
  for (file in list.files(file.path(root, "R"), pattern = "[.]R$", full.names = TRUE)) {
    sys.source(file, envir = env)
  }
  env$pairsensi_cli(commandArgs(trailingOnly = TRUE))
}, error = function(e) {
  message("PairSensi: ", conditionMessage(e))
  1L
})
quit(save = "no", status = status)
