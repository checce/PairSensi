#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, dir.create(args[[1L]]))
dir <- args[[1L]]
donors <- sprintf("D%02d", 1:8)
samples <- data.frame(unit_id = sprintf("U%02d", 1:16), count_column = sprintf("C%02d", 1:16),
  condition = rep(c("ctrl", "stim"), each = 8L))
original <- data.frame(id = "reference", unit_id = samples$unit_id, donor = rep(donors, 2L))
exchange <- transform(original, id = "exchanged")
exchange$donor[c(10L, 15L)] <- rev(exchange$donor[c(10L, 15L)])
request <- data.frame(type = "artificial", completeness = "complete", reference_id = "reference",
  reference_status = "designated", notes = "Two fixed synthetic mapping scenarios")
provenance <- data.frame(id = c("reference", "exchanged"),
  locator = c("Generated original mapping", "Exchange stimulus units U10 and U15"))
set.seed(53117)
genes <- sprintf("Synthetic%03d", 1:122)
means <- outer(seq(35, 140, length.out = length(genes)), rep(1, 16L))
means[1:16, 9:16] <- means[1:16, 9:16] * 3
means[17:31, 9:16] <- means[17:31, 9:16] / 3
counts <- matrix(rnbinom(length(means), mu = means, size = 8), nrow = length(genes),
  dimnames = list(genes, samples$count_column))
counts[121:122, ] <- 0L
saveRDS(counts, file.path(dir, "counts.rds"), version = 2L)
tables <- list(samples = samples[rev(1:16), ], mappings = rbind(original, exchange),
  provenance = provenance, request = request)
for (name in names(tables)) {
  con <- file(file.path(dir, paste0(name, ".tsv")), "wb")
  write.table(tables[[name]], con, sep = "\t", row.names = FALSE, quote = FALSE)
  close(con)
}
