# Prepare a second synthetic comparison from the bundled counts.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || file.exists(args[1L])) stop("Supply one new output directory")
entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source_dir <- file.path(dirname(normalizePath(entry)), "request")
if (!dir.create(args[1L])) stop("Cannot create request directory")
for (file in c("counts.rds", "samples.tsv", "request.tsv")) {
  if (!file.copy(file.path(source_dir, file), args[1L])) stop("Cannot copy ", file)
}
maps <- read.delim(file.path(source_dir, "mappings.tsv"), colClasses = "character")
reference <- subset(maps, id == "reference")
alternative <- transform(reference, id = "exchanged")
pair <- match(c("U09", "U10"), alternative$unit_id)
alternative$donor[pair] <- rev(alternative$donor[pair])
write.table(rbind(reference, alternative), file.path(args[1L], "mappings.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
provenance <- data.frame(id = c("reference", "exchanged"),
                         locator = c("Generated original mapping", "Exchange stimulus units U09 and U10"))
write.table(provenance, file.path(args[1L], "provenance.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
