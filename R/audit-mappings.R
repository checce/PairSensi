audit_sex_screen <- function(counts, reference) {
  markers <- intersect(c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY"), rownames(counts))
  pattern <- sex_ratio_pattern(counts)
  y_reads <- xist_reads <- ratio <- rep(NA_real_, ncol(counts))
  if (length(markers) >= 3L && "XIST" %in% rownames(counts)) {
    y_reads <- colSums(counts[markers, , drop = FALSE])
    xist_reads <- unname(counts["XIST", ])
    total <- y_reads + xist_reads
    ratio[total > 0] <- y_reads[total > 0] / total[total > 0]
  }
  other <- match(paste(reference$donor, ifelse(reference$condition == "stim", "ctrl", "stim")),
    paste(reference$donor, reference$condition))
  callable <- pattern %in% c("Y", "XIST")
  data.frame(unit_id = reference$unit_id, count_column = reference$count_column,
    condition = reference$condition, y_reads = y_reads, xist_reads = xist_reads,
    y_ratio = ratio, pattern = pattern,
    paired_conflict = callable & callable[other] & pattern != pattern[other])
}

audit_fingerprint_gain <- function(counts, panel, one, other, pairs) {
  margin <- suppressWarnings(as.numeric(unique(panel$margin)))
  ibv_require(mapping_keys(panel$gene) && length(margin) == 1L && is.finite(margin) &&
    margin >= 0 && length(one) >= 4L,
    "A fingerprint panel needs unique genes, one nonnegative margin and at least four pairs")
  genes <- intersect(panel$gene, rownames(counts))
  ibv_require(length(genes) >= 20L, "Fewer than 20 frozen soft markers available")
  expr <- log2(1 + edgeR::cpm(counts)[genes, , drop = FALSE])
  center <- function(m) {
    m <- m - rowMeans(m)
    m / pmax(sqrt(rowSums(m * m) / (ncol(m) - 1L)), 0.25)
  }
  score <- suppressWarnings(stats::cor(center(expr[, other, drop = FALSE]),
    center(expr[, one, drop = FALSE])))
  ibv_require(all(is.finite(score)), "Soft fingerprint correlation unavailable")
  best <- function(x) if (sum(x == max(x)) == 1L) which.max(x) else NA_integer_
  rb <- apply(score, 1L, best)
  cb <- apply(score, 2L, best)
  i <- match(pairs[, 1L], one)
  j <- match(pairs[, 2L], one)
  gain <- pmin(score[cbind(i, j)] - diag(score)[i], score[cbind(j, i)] - diag(score)[j])
  reciprocal <- which(rb[i] == j & rb[j] == i & cb[i] == j & cb[j] == i & gain >= margin)
  result <- rep(NA_real_, length(gain))
  result[reciprocal] <- gain[reciprocal]
  result
}

audit_flags <- function(flags, units, edges) {
  ibv_require(all(c(flags$left, flags$right) %in% units) &&
    all(flags$left != flags$right) && batch50_text(flags$evidence),
    "Flags must describe distinct units in the selected arm and include evidence")
  swap <- match(flags$left, units) > match(flags$right, units)
  left <- ifelse(swap, flags$right, flags$left)
  right <- ifelse(swap, flags$left, flags$right)
  evidence <- split(flags$evidence, paste(left, right))
  vapply(paste(edges$left, edges$right, recycle0 = TRUE), function(key) {
    paste(sort(unique(as.character(evidence[[key]])), method = "radix"), collapse = " | ")
  }, "", USE.NAMES = FALSE)
}

audit_generate <- function(input, axis, mode, arm, group_col, metadata, panel, flags, max_swaps, seed) {
  ref_id <- axis$contract$reference_id
  ref <- axis$contract$maps[[ref_id]]
  one <- which(ref$condition == arm)
  one <- one[order(ref$unit_id[one], method = "radix")]
  other <- match(paste(ref$donor[one], if (arm == "stim") "ctrl" else "stim"),
    paste(ref$donor, ref$condition))
  pairs <- t(utils::combn(one, 2L))
  possible <- nrow(pairs)
  if (!is.null(group_col)) {
    ibv_require(!is.null(metadata) && all(c("unit_id", group_col) %in% names(metadata)) &&
      mapping_keys(metadata$unit_id) && setequal(metadata$unit_id, ref$unit_id),
      "Grouping metadata must cover the physical units and contain group_col")
    groups <- as.character(metadata[[group_col]][match(ref$unit_id, metadata$unit_id)])
    ibv_require(batch50_text(groups[one]), "Selected units need nonempty technical groups")
    pairs <- pairs[groups[pairs[, 1L]] == groups[pairs[, 2L]], , drop = FALSE]
  }
  n <- nrow(pairs)
  edges <- data.frame(left = ref$unit_id[pairs[, 1L]], right = ref$unit_id[pairs[, 2L]],
    sex_conflict = rep(FALSE, n), reviewed_evidence = rep("", n), fingerprint_gain = rep(NA_real_, n),
    id = rep(NA_character_, n))
  units <- NULL
  eligible <- seq_len(n)
  if (mode == "flagged-swaps") {
    units <- audit_sex_screen(input$counts, ref)
    conflicts <- which(units$paired_conflict[one])
    if (length(conflicts) == 2L &&
        all(units$pattern[one[conflicts]] == rev(units$pattern[other[conflicts]]))) {
      edges$sex_conflict <- pairs[, 1L] == one[conflicts[1L]] & pairs[, 2L] == one[conflicts[2L]]
    }
    if (!is.null(panel)) edges$fingerprint_gain <- audit_fingerprint_gain(input$counts, panel, one, other, pairs)
    if (!is.null(flags)) edges$reviewed_evidence <- audit_flags(flags, ref$unit_id[one], edges)
    reviewed <- nzchar(edges$reviewed_evidence)
    gain <- edges$fingerprint_gain
    eligible <- which(edges$sex_conflict | reviewed | !is.na(gain))
    rank <- order(!edges$sex_conflict[eligible], !reviewed[eligible], -gain[eligible],
      edges$left[eligible], edges$right[eligible], method = "radix")
    selected <- utils::head(eligible[rank], max_swaps)
  } else if (!is.null(max_swaps) && n > max_swaps) {
    keys <- paste(edges$left, edges$right, sep = ",")
    hashes <- vapply(paste0(seed, keys), digest::digest, "", algo = "sha256", serialize = FALSE)
    selected <- sort(utils::head(order(hashes, keys, method = "radix"), max_swaps))
  } else {
    selected <- eligible
  }
  ids <- sprintf("swap-%06d", seq_along(selected))
  ibv_require(!tolower(ref_id) %in% tolower(ids), "Reference ID conflicts with a generated mapping ID")
  edges$id[selected] <- ids
  d <- input$declarations
  d$mappings <- do.call(rbind, c(list(data.frame(id = ref_id, unit_id = ref$unit_id, donor = ref$donor)),
    lapply(seq_along(selected), function(i) {
      swap <- pairs[selected[i], ]
      donors <- ref$donor
      donors[swap] <- rev(donors[swap])
      data.frame(id = ids[i], unit_id = ref$unit_id, donor = donors)
    })))
  chosen <- edges[selected, , drop = FALSE]
  d$provenance <- data.frame(id = c(ref_id, ids),
    locator = c(axis$contract$provenance$locator[match(ref_id, axis$contract$provenance$id)],
      paste("Single swap", chosen$left, chosen$right, recycle0 = TRUE)))
  d$request <- data.frame(type = "artificial",
    completeness = if (mode == "flagged-swaps" || length(selected) < length(eligible)) "partial" else "complete",
    reference_id = ref_id, reference_status = "designated", notes = paste("Single swaps on", arm))
  d$attestations <- NULL
  list(declarations = d, units = units, edges = edges, possible = possible,
    considered = n, eligible = length(eligible), selected = length(selected))
}
