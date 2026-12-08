generate_options <- function(args) {
  allowed <- c("--mode","--arm","--within-group","--max-swaps","--seed","--metadata","--flags","--panel")
  stopifnot(length(args) %% 2L == 0L, length(args)>=4)
  keys <- args[seq(1,length(args),2)]
  stopifnot(!anyDuplicated(keys), all(keys %in% allowed), all(c("--mode","--arm") %in% keys))
  opts <- as.list(setNames(args[seq(2,length(args),2)],sub("^--","",keys)))
  stopifnot(opts$mode %in% c("all-single-swaps","flagged-swaps"),opts$arm %in% c("ctrl","stim"))
  if (!is.null(opts[["max-swaps"]])) {
    stopifnot(grepl("^[1-9][0-9]*$",opts[["max-swaps"]]), !is.null(opts$seed),
      grepl("^[0-9]+$",opts$seed),is.finite(as.integer(opts[["max-swaps"]])))
  } else stopifnot(is.null(opts$seed))
  stopifnot((is.null(opts$flags) && is.null(opts$panel)) || opts$mode=="flagged-swaps")
  opts
}

generate_request <- function(input,output,opts) {
  batch50_keys(input,output)
  snapshot <- tempfile("mapping-input-")
  stopifnot(dir.create(snapshot))
  on.exit(unlink(snapshot,recursive=TRUE),add=TRUE)
  possible <- c("counts.rds",names(batch50_schemas))
  batch50_snapshot(input,possible[file.exists(file.path(input,possible))],snapshot)
  for(role in c("metadata","flags","panel")) if(!is.null(opts[[role]])) {
    target <- file.path(snapshot,paste0("option-",role,".tsv"))
    stopifnot(file.copy(opts[[role]],target))
    opts[[role]] <- target
  }
  input <- snapshot
  d <- batch50_declarations(input)
  s <- d$samples
  stopifnot(mapping_keys(s$unit_id),mapping_keys(s$count_column),setequal(s$condition,c("ctrl","stim")))
  s <- s[order(s$unit_id,method="radix"),,drop=FALSE]
  ref <- if(is.null(d$request)) "reference" else d$request$reference_id
  stopifnot(length(ref)==1L,mapping_keys(ref))
  meta <- if(!is.null(opts$metadata)) read.delim(opts$metadata,colClasses="character",check.names=FALSE,
    quote="",comment.char="",encoding="UTF-8") else d$technical
  if(!is.null(meta)) {
    stopifnot(!anyDuplicated(names(meta)),mapping_keys(meta[["unit_id"]]),setequal(meta[["unit_id"]],s$unit_id))
    meta <- meta[match(s$unit_id,meta$unit_id),,drop=FALSE]
  }
  donor <- meta[["donor"]]
  if(!is.null(d$mappings)) {
    base <- d$mappings[d$mappings$id==ref,,drop=FALSE]
    stopifnot(mapping_keys(base$unit_id), setequal(base$unit_id,s$unit_id))
    existing <- base$donor[match(s$unit_id,base$unit_id)]
    if(!is.null(donor)) stopifnot(identical(existing,donor))
    donor <- existing
  }
  stopifnot(length(donor)==nrow(s),mapping_keys(unique(donor)),all(table(donor,s$condition)==1L))
  selected <- which(s$condition==opts$arm)
  n <- length(selected)
  stopifnot(n>=2)
  pairs <- t(combn(selected,2L))
  group <- opts[["within-group"]]
  if(!is.null(group)) {
    stopifnot(group %in% names(meta),batch50_text(meta[[group]][selected]))
    pairs <- pairs[meta[[group]][pairs[,1]]==meta[[group]][pairs[,2]],,drop=FALSE]
  }
  key <- function(i,j) paste(i,j,sep=",")
  edges <- data.frame(left=s$unit_id[pairs[,1]],right=s$unit_id[pairs[,2]],
    evidence=rep("enumeration",nrow(pairs)), stringsAsFactors=FALSE)
  eligible <- nrow(edges)
  counts_file <- file.path(input,"counts.rds")
  if(file.exists(counts_file)) {
    counts <- batch50_count_matrix(counts_file)
    count_pin <- sha256_file(counts_file)
    stopifnot(mapping_keys(colnames(counts)),setequal(colnames(counts),s$count_column))
  }
  if(opts$mode=="flagged-swaps") {
    reasons <- vector("list",eligible)
    if(!is.null(opts$flags)) {
      f <- batch50_tsv(opts$flags,c("left","right","evidence"))
      stopifnot(all(c(f$left,f$right) %in% s$unit_id[selected]),all(f$left!=f$right),batch50_text(f$evidence))
      for(i in seq_len(nrow(f))) {
        ends <- sort(c(f$left[i],f$right[i]),method="radix")
        at <- which(edges$left==ends[1L] & edges$right==ends[2L])
        if(length(at)) reasons[[at]] <- c(reasons[[at]],f$evidence[i])
      }
    }
    if(file.exists(counts_file)) {
      opposite <- which(s$condition!=opts$arm)
      other <- opposite[match(donor[selected],donor[opposite])]
      patterns <- sex_ratio_pattern(counts[,match(s$count_column,colnames(counts)),drop=FALSE])
      a <- patterns[other]
      b <- patterns[selected]
      if(!is.null(opts$panel)) {
        panel <- batch50_tsv(opts$panel,c("gene","margin"))
        margin <- unique(as.numeric(panel$margin))
        stopifnot(mapping_keys(panel$gene),length(margin)==1L,is.finite(margin),margin>=0,n>=4)
        genes <- intersect(panel$gene,rownames(counts))
        ibv_require(length(genes)>=20L,"Fewer than 20 frozen soft markers available")
        expr <- log2(1+edgeR::cpm(counts)[genes,match(s$count_column,colnames(counts)),drop=FALSE])
        center <- function(m) {
          m <- m-rowMeans(m)
          m/pmax(sqrt(rowSums(m*m)/(ncol(m)-1)),.25)
        }
        score <- cor(center(expr[,other,drop=FALSE]),center(expr[,selected,drop=FALSE]))
        ibv_require(all(is.finite(score)),"Soft fingerprint correlation unavailable")
        best <- function(x) if(sum(x==max(x))==1L) which.max(x) else NA_integer_
        rb <- apply(score,1,best)
        cb <- apply(score,2,best)
        for(at in seq_len(eligible)) {
          ij <- match(pairs[at,],selected)
          if(!isTRUE(all(rb[ij]==rev(ij)) && all(cb[ij]==rev(ij)))) next
          gain <- min(score[cbind(ij,rev(ij))]-diag(score)[ij])
          if(gain>=margin) reasons[[at]] <- c(reasons[[at]],sprintf("reciprocal_fingerprint_gain_%.8f",gain))
        }
      }
      conflict <- which(a %in% c("Y","XIST") & b %in% c("Y","XIST") & a!=b)
      if(length(conflict)==2L && all(a[conflict]==rev(b[conflict]))) {
        at <- which(edges$left==s$unit_id[selected[conflict[1]]] & edges$right==s$unit_id[selected[conflict[2]]])
        if(length(at)) reasons[[at]] <- c(reasons[[at]],"reciprocal_sex_ratio_conflict")
      }
    } else stopifnot(!is.null(opts$flags),is.null(opts$panel))
    edges$evidence <- vapply(reasons,function(x) paste(sort(unique(as.character(x)),method="radix"),collapse="+"),"")
    edges <- edges[nzchar(edges$evidence),,drop=FALSE]
  }
  if(n>20L) message("Large donor set: ",n," donors, ",choose(n,2)," possible swaps.")
  if(!is.null(opts[["max-swaps"]]) && nrow(edges)>as.integer(opts[["max-swaps"]])) {
    keys <- key(edges$left,edges$right)
    hashes <- vapply(paste0(opts$seed,keys),digest::digest,"",algo="sha256",serialize=FALSE)
    edges <- edges[head(order(hashes,keys,method="radix"),as.integer(opts[["max-swaps"]])),,drop=FALSE]
  }
  edges <- edges[order(edges$left,edges$right,method="radix"),,drop=FALSE]
  ids <- sprintf("swap-%06d",seq_len(nrow(edges)))
  stopifnot(!tolower(ref) %in% tolower(ids))
  maps <- list(data.frame(id=ref,unit_id=s$unit_id,donor))
  for(i in seq_len(nrow(edges))) {
    at <- match(c(edges$left[i],edges$right[i]),s$unit_id)
    moved <- donor
    moved[at] <- rev(donor[at])
    maps[[i+1L]] <- data.frame(id=ids[i],unit_id=s$unit_id,donor=moved)
  }
  partial <- !is.null(opts[["max-swaps"]]) || opts$mode=="flagged-swaps"
  req <- data.frame(type="artificial",completeness=if(partial) "partial" else "complete",
    reference_id=ref,reference_status="designated",notes=paste("Single swaps on",opts$arm,
      "group",if(is.null(group)) "all" else group,"seed",if(is.null(opts$seed)) "none" else opts$seed))
  origins <- data.frame(id=c(ref,ids),locator=c("Supplied reference",
    if(nrow(edges)) paste(edges$left,edges$right,edges$evidence)))
  stage <- tempfile("pairsensi-generate-",tmpdir=dirname(output))
  stopifnot(dir.create(stage))
  on.exit(unlink(stage,recursive=TRUE),add=TRUE)
  for(name in c("samples","mappings","request","provenance","candidate-sources")) {
    table <- switch(name,samples=s,mappings=do.call(rbind,maps),request=req,provenance=origins,
      `candidate-sources`=data.frame(id=ids,edges))
    ibv_write(table,file.path(stage,paste0(name,".tsv")))
  }
  for(name in c("counts.rds","technical.tsv","constraints.tsv")) if(file.exists(file.path(input,name)))
    stopifnot(file.copy(file.path(input,name),file.path(stage,name)))
  if(file.exists(counts_file)) stopifnot(sha256_file(file.path(stage,"counts.rds"))==count_pin)
  paths <- c(opts$metadata,opts$flags,opts$panel)
  if(length(paths)) {
    labels <- c(if(!is.null(opts$metadata)) "metadata",if(!is.null(opts$flags)) "flags",if(!is.null(opts$panel)) "panel")
    ibv_write(data.frame(input=labels,sha256=vapply(paths,sha256_file,"")),file.path(stage,"generation-inputs.tsv"))
  }
  save_group <- if(is.null(group)) rep("all",n) else meta[[group]][selected]
  ibv_write(data.frame(unit_id=s$unit_id[selected],group=save_group),file.path(stage,"candidate-units.tsv"))
  ibv_write(data.frame(mode=opts$mode,arm=opts$arm,group=if(is.null(group)) "all" else group,
    max_swaps=if(is.null(opts[["max-swaps"]])) "unlimited" else opts[["max-swaps"]],
    seed=if(is.null(opts$seed)) "none" else opts$seed,possible=choose(n,2),eligible,selected=nrow(edges)),
    file.path(stage,"generation-options.tsv"))
  # Re-use the point-run contract checks even for a metadata-only request.
  declaration <- batch50_declarations(stage)
  axis <- batch50_axis(declaration,s$count_column,paste(rep("0",64),collapse=""),"placeholder")
  batch50_technical(declaration,axis)
  stopifnot(!file.exists(output),file.rename(stage,output))
  cat(n,"donors;",choose(n,2),"possible;",eligible,"within group;",nrow(edges),
    "selected;",nrow(s)*(1+nrow(edges)),"mapping rows.\n")
}
