args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript --vanilla verify.R <synthetic-output-dir> <manifest-sha256>")
entry <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1L]
root <- file.path(dirname(sub("^--file=", "", entry)), "..")
env <- new.env()
sys.source(file.path(root, "R/kernel.R"), env)
sys.source(file.path(root, "R/portable.R"), env)
t <- env$batch50_read(env$portable_root(args[1L]), args[2L])
sets <- t[["tested-family.tsv"]]
candidates <- t[["candidate-summary.tsv"]]
coverage <- t[["fit-coverage.tsv"]]
filter <- t[["gene-filter.tsv"]]
stopifnot(nrow(sets) == 240L, nrow(filter) == 122L, sum(filter$keep) == 120L,
  nrow(coverage) == 2L, all(coverage$fit_status == "complete"),
  all(t[["scenario-registry.tsv"]]$point_slots == 20L),
  all(candidates$status == "undetermined"))
cat("Verified the synthetic fixture's fixed family and point-only candidate states.\n")
