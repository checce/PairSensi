# Counts must have unique HGNC symbols and unfiltered integer UMI.
sex_ratio_pattern <- function(counts) {
  stopifnot(!is.null(rownames(counts)), !anyDuplicated(rownames(counts)))
  markers <- intersect(c("RPS4Y1","DDX3Y","KDM5D","UTY","EIF1AY"), rownames(counts))
  if (!"XIST" %in% rownames(counts) || length(markers) < 3L)
    return(rep("missing_markers", ncol(counts)))
  y <- as.matrix(counts[markers,,drop=FALSE])
  x <- as.numeric(counts["XIST",])
  stopifnot(all(is.finite(c(y,x))), all(c(y,x) >= 0), all(c(y,x) == floor(c(y,x))))
  total <- x + colSums(y)
  ifelse(total < 10, "low_total",
    ifelse(4 * colSums(y) >= total & colSums(y >= 2) >= 2, "Y",
      ifelse(20 * x >= 17 * total, "XIST", "ambiguous")))
}
