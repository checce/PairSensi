audit_backends <- c("edgeR", "limma-voom", "DESeq2")

audit_freeze <- function(counts, reference) {
  y <- edgeR::DGEList(counts)
  keep <- edgeR::filterByExpr(y, design = reference$design)
  ibv_require(any(keep) && all(colSums(counts[keep, , drop = FALSE]) > 0),
    "Reference filtering left an empty family or sample library")
  y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
  norm <- y$samples
  effective <- norm$lib.size * norm$norm.factors
  ibv_require(all(is.finite(effective) & effective > 0),
    "TMM effective library sizes must be finite and positive")
  list(y = y, filter = data.frame(gene_id = rownames(counts), keep = unname(keep)),
    normalization = data.frame(count_column = colnames(y), library_size = norm$lib.size,
      tmm_factor = norm$norm.factors, effective_library_size = effective))
}

audit_deseq2 <- function(y, map, model, exposure) {
  design <- ~ donor + condition
  data <- data.frame(donor = factor(map$donor, levels = sort(unique(map$donor))),
    condition = factor(map$condition, levels = c("ctrl", "stim")), row.names = map$count_column)
  for (key in names(data)) {
    stats::contrasts(data[[key]]) <- stats::contr.treatment(levels(data[[key]]))
  }
  ibv_require(identical(as.vector(stats::model.matrix(design, data)), as.vector(model$design)),
    "DESeq2 design differs from the fixed paired contrast")
  counts <- y$counts
  storage.mode(counts) <- "integer"
  dds <- DESeq2::DESeqDataSetFromMatrix(counts, data, design)
  size <- exposure / exp(mean(log(exposure)))
  dds <- DESeq2::`sizeFactors<-`(dds, value = size)
  fit <- DESeq2::DESeq(dds, test = "Wald", betaPrior = FALSE,
    minReplicatesForReplace = Inf, quiet = TRUE, parallel = FALSE)
  z <- DESeq2::results(fit, contrast = c("condition", "stim", "ctrl"),
    independentFiltering = FALSE, cooksCutoff = FALSE, parallel = FALSE)
  ibv_require(identical(rownames(z), rownames(y)) && identical(unname(DESeq2::sizeFactors(fit)), size),
    "DESeq2 changed the fixed family or exposure")
  list(beta = z$log2FoldChange, P = z$pvalue, converged = S4Vectors::mcols(fit)$betaConv %in% TRUE)
}

audit_fit <- function(backend, model, map, frozen) {
  y <- frozen$y
  exposure <- frozen$normalization$effective_library_size
  if (backend == "edgeR") {
    z <- batch50_fit(y, model)
    return(list(beta = z$unshrunk, P = z$P, converged = rep(TRUE, nrow(y))))
  }
  if (backend == "DESeq2") return(audit_deseq2(y, map, model, exposure))
  v <- limma::voom(y, design = model$design, plot = FALSE)
  fit <- limma::eBayes(limma::lmFit(v, model$design), robust = TRUE)
  ibv_require(identical(rownames(fit$coefficients), rownames(y)) &&
    identical(v$targets$lib.size, exposure), "limma-voom changed the fixed family or exposure")
  j <- which(model$contrast == 1)
  list(beta = fit$coefficients[, j], P = fit$p.value[, j], converged = rep(TRUE, nrow(y)))
}

audit_point <- function(gene_id, fit) {
  n <- length(gene_id)
  beta <- unname(fit$beta)
  p <- unname(fit$P)
  estimable <- fit$converged & is.finite(beta) & is.finite(p) & p >= 0 & p <= 1
  beta[!estimable] <- p[!estimable] <- NA_real_
  rank <- rep(NA_integer_, n)
  if (all(estimable)) {
    eligible <- which(abs(beta) >= 0.5)
    best <- utils::head(eligible[order(p[eligible], gene_id[eligible], method = "radix")], 20L)
    rank[best] <- seq_along(best)
  }
  data.frame(gene_id = gene_id, log2FC = beta, P = p,
    q = stats::p.adjust(p, "BH", n = n), estimable = estimable,
    direction = as.integer(sign(beta)), rank = rank)
}

audit_fit_mapping <- function(backend, id, model, map, frozen) {
  genes <- rownames(frozen$y)
  z <- tryCatch(audit_fit(backend, model, map, frozen), error = identity)
  failed <- inherits(z, "error")
  if (failed) {
    message("PairSensi ", backend, " / ", id, ": ", conditionMessage(z))
    z <- list(beta = rep(NA_real_, length(genes)), P = rep(NA_real_, length(genes)),
      converged = rep(FALSE, length(genes)))
  }
  point <- audit_point(genes, z)
  n <- sum(point$estimable)
  status <- if (failed || n == 0L) "failed" else if (n < length(genes)) "partial" else "complete"
  list(point = data.frame(backend = backend, id = id, point),
    coverage = data.frame(backend = backend, id = id, fit_status = status,
      n_estimable = n, n_family = length(genes),
      reason = if (failed) "backend_error" else if (status != "complete") "nonestimable_genes" else NA_character_))
}

audit_candidates <- function(points, coverage, backends, reference_id) {
  selected <- points[!is.na(points$rank), c("backend", "id", "gene_id", "direction")]
  keys <- unique(selected[c("gene_id", "direction")])
  keys <- keys[order(keys$gene_id, keys$direction, method = "radix"), , drop = FALSE]
  rownames(keys) <- NULL
  directed_key <- function(x) paste(x$gene_id, x$direction, sep = "\t", recycle0 = TRUE)
  codes <- directed_key(keys)
  per_backend <- lapply(backends, function(backend) {
    selected_backend <- selected[selected$backend == backend, , drop = FALSE]
    c <- coverage[coverage$backend == backend, , drop = FALSE]
    complete <- c$fit_status == "complete"
    membership <- tabulate(match(directed_key(selected_backend), codes), nbins = length(codes))
    state <- rep("undetermined_missing_fit", length(codes))
    if (all(complete)) {
      state <- ifelse(membership == 0L, "never_selected",
        if (nrow(c) == 1L) "single_supplied_mapping" else ifelse(membership == nrow(c),
          "retained_across_supplied_mappings", "changed_across_supplied_mappings"))
    }
    in_ref <- codes %in% directed_key(selected_backend[selected_backend$id == reference_id, , drop = FALSE])
    if (!complete[match(reference_id, c$id)]) in_ref[] <- NA
    data.frame(backend = rep(backend, length(codes)), keys, point_status = as.character(state),
      reference_point = in_ref, point_memberships = membership,
      n_mappings = rep(nrow(c), length(codes)), n_complete = rep(sum(complete), length(codes)))
  })
  candidate <- do.call(rbind, per_backend)
  retained <- lapply(per_backend, function(x) x$point_status == "retained_across_supplied_mappings")
  assessable <- lapply(per_backend, function(x) x$n_complete == x$n_mappings & x$n_mappings >= 2L)
  n_retained <- Reduce(`+`, retained)
  n_assessable <- Reduce(`+`, assessable)
  agree <- rep(NA, nrow(keys))
  if (length(backends) >= 2L) {
    agree[n_assessable > n_retained] <- FALSE
    agree[n_retained == length(backends)] <- TRUE
  }
  list(candidate = candidate, agreement = data.frame(keys, n_backends = rep(length(backends), nrow(keys)),
    n_backends_assessable = as.integer(n_assessable), n_backends_retained = as.integer(n_retained),
    all_backends_retained = agree))
}
