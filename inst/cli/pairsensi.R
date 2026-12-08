#!/usr/bin/env Rscript
if (.Platform$OS.type == "windows" && Sys.getlocale("LC_CTYPE") == "C")
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", ".UTF-8")))
status <- tryCatch({
  get("pairsensi_cli", envir = asNamespace("PairSensi"))(commandArgs(trailingOnly = TRUE))
}, error = function(e) {
  message("PairSensi: ", conditionMessage(e))
  1L
})
quit(save = "no", status = status)
