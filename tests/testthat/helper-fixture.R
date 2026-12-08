fixture_request <- function() system.file("extdata", "request", package = "PairSensi", mustWork = TRUE)

fixture_inputs <- function() {
  path <- fixture_request()
  counts <- readRDS(file.path(path, "counts.rds"))
  d <- batch50_declarations(path)
  ref <- d$mappings[d$mappings$id == d$request$reference_id, ]
  s <- d$samples[match(colnames(counts), d$samples$count_column), ]
  s$donor <- ref$donor[match(s$unit_id, ref$unit_id)]
  rownames(s) <- s$count_column
  list(counts = counts, samples = s)
}

fixture_directory <- function() {
  path <- tempfile("pairsensi-test-")
  dir.create(path)
  path
}
