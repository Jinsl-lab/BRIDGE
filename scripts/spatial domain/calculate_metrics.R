#!/usr/bin/env Rscript
# ==============================================================================
# Calculate clustering metrics for SDBI manuscript analyses
# Metrics retained: ARI, NMI, FMI, Purity.
# Input:
#   A CSV manifest describing the clustering result objects to evaluate.
# Output:
#   cluster_metrics_summary.csv
#   cluster_metrics_summary_long.csv
# ==============================================================================

rm(list=ls())
gc()
options(stringsAsFactors=FALSE)
set.seed(123)

required_pkgs <- c("Seurat","SeuratObject","Matrix","mclust","data.table","dplyr","tidyr","matrixStats")
for(pkg in required_pkgs){
  if(!requireNamespace(pkg,quietly=TRUE)) stop("Missing required R package: ",pkg)
}
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(mclust)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(matrixStats)
})

`%||%` <- function(a,b) if(!is.null(a) && length(a)>0 && !all(is.na(a))) a else b
now_msg <- function(...) cat(format(Sys.time(),"[%Y-%m-%d %H:%M:%S] "),...,"\n",sep="")

get_script_dir <- function(){
  cmd <- commandArgs(FALSE)
  hit <- grep("^--file=",cmd,value=TRUE)
  if(length(hit)>0) return(dirname(normalizePath(sub("^--file=","",hit[1]),winslash="/",mustWork=FALSE)))
  getwd()
}
SCRIPT_DIR <- get_script_dir()
REPO_ROOT <- normalizePath(file.path(SCRIPT_DIR,"../.."),winslash="/",mustWork=FALSE)

MANIFEST_FILE <- Sys.getenv("SDBI_METRICS_MANIFEST",file.path(REPO_ROOT,"config","metrics_manifest.csv"))
OUTDIR <- Sys.getenv("SDBI_METRICS_OUTDIR",file.path(REPO_ROOT,"results","metrics"))
SEED <- as.integer(Sys.getenv("SDBI_METRICS_SEED","123"))
if(!is.finite(SEED)) SEED <- 123L
set.seed(SEED)
dir.create(OUTDIR,recursive=TRUE,showWarnings=FALSE)

resolve_path <- function(path){
  if(is.na(path) || !nzchar(path)) return(NA_character_)
  if(grepl("^/",path)) return(path)
  normalizePath(file.path(REPO_ROOT,path),winslash="/",mustWork=FALSE)
}

strip_barcode <- function(x) sub("-1$","",as.character(x))
match_barcodes <- function(query,ref){
  query <- as.character(query); ref <- as.character(ref)
  idx <- match(query,ref)
  miss <- is.na(idx)
  if(any(miss)) idx[miss] <- match(strip_barcode(query[miss]),strip_barcode(ref))
  idx
}

read_table_auto <- function(path){
  if(!file.exists(path)) stop("File not found: ",path)
  data.table::fread(path,data.table=FALSE)
}

find_col <- function(df,candidates){
  candidates <- candidates[!is.na(candidates) & nzchar(candidates)]
  hit <- intersect(candidates,colnames(df))
  if(length(hit)==0) return(NA_character_)
  hit[1]
}

valid_label <- function(x){
  !is.na(x) & nzchar(as.character(x)) & !(as.character(x) %in% c("NA","NaN","NULL"))
}

get_counts_any <- function(obj,assay="Spatial",layer="counts"){
  tryCatch(
    SeuratObject::GetAssayData(obj,assay=assay,layer=layer),
    error=function(e){
      tryCatch(SeuratObject::GetAssayData(obj,assay=assay,slot=layer),error=function(e2) NULL)
    }
  )
}

get_assay_matrix <- function(obj,assay=NULL,layer="data"){
  if(is.null(assay)) assay <- Seurat::DefaultAssay(obj)
  mat <- get_counts_any(obj,assay,layer)
  if(is.null(mat) && layer=="data") mat <- get_counts_any(obj,assay,"counts")
  mat
}

select_assay <- function(obj,method,assay_override=NA_character_){
  assays <- names(obj@assays)
  if(!is.na(assay_override) && nzchar(assay_override)){
    if(!assay_override %in% assays) stop("Assay not found: ",assay_override,". Available assays: ",paste(assays,collapse=", "))
    return(assay_override)
  }
  candidates <- switch(method,
    Raw=c("Spatial","RNA"), SDBI=c("SDBI"), SAVER=c("SAVER","Spatial","RNA"),
    DCA=c("DCA","Spatial","RNA"), SPCS=c("SPCS","Spatial","RNA"),
    SpotClean=c("SpotClean","Spatial","RNA"), c(method,"Spatial","RNA")
  )
  hit <- intersect(candidates,assays)
  if(length(hit)>0) return(hit[1])
  if(method=="SDBI") stop("SDBI assay not found. Available assays: ",paste(assays,collapse=", "))
  Seurat::DefaultAssay(obj)
}

read_result_object <- function(path,method,assay_override=NA_character_){
  x <- readRDS(path)
  if(is.list(x) && !is.null(x$seurat)){
    obj <- x$seurat
    pca <- x$pca %||% NULL
    features <- x$features %||% character()
  }else if(inherits(x,"Seurat")){
    obj <- x
    pca <- NULL
    features <- character()
  }else{
    stop("Unsupported RDS object: ",path)
  }
  assay <- select_assay(obj,method,assay_override)
  if(!is.null(pca) && is.null(rownames(pca)) && nrow(pca)==ncol(obj)) rownames(pca) <- colnames(obj)
  list(obj=obj,pca=pca,features=features,assay=assay)
}

read_ground_truth <- function(obj,row){
  meta <- obj@meta.data
  gt_file <- row$gt_file %||% ""
  gt_col_user <- row$gt_col %||% ""
  barcode_col_user <- row$barcode_col %||% ""
  gt_candidates <- c(gt_col_user,"ground_truth","layer_guess","layer","Layer","histology4","histology","fine_annot_type","spatial_domain","annotation","label")

  if(!is.na(gt_file) && nzchar(gt_file)){
    gt_path <- resolve_path(gt_file)
    gt <- read_table_auto(gt_path)
    gt_col <- find_col(gt,gt_candidates)
    if(is.na(gt_col)) stop("No ground-truth column found in ",gt_path)
    bc_candidates <- c(barcode_col_user,"barcode","Barcode","ID","id","cell","cell_id","spot","spot_id")
    barcode_col <- find_col(gt,bc_candidates)
    if(is.na(barcode_col)) barcode_col <- colnames(gt)[1]
    idx <- match_barcodes(colnames(obj),gt[[barcode_col]])
    out <- rep(NA_character_,ncol(obj))
    out[!is.na(idx)] <- as.character(gt[[gt_col]][idx[!is.na(idx)]])
    names(out) <- colnames(obj)
    return(out)
  }

  gt_col <- find_col(meta,gt_candidates)
  if(is.na(gt_col)) stop("No ground-truth column found in object metadata.")
  out <- as.character(meta[[gt_col]])
  names(out) <- rownames(meta)
  out[colnames(obj)]
}

find_cluster_col <- function(meta,row,method){
  user_col <- row$cluster_col %||% ""
  candidates <- unique(c(user_col,paste0(method,"_cluster"),paste0(method,"_BayesSpace"),paste0(method,"_bayes_cluster"),"bayes_cluster","spatial.cluster","spatial_cluster","cluster","seurat_clusters","kmeans_pca"))
  hit <- find_col(meta,candidates)
  if(!is.na(hit)) return(hit)
  hit2 <- colnames(meta)[grepl("cluster|spatial",colnames(meta),ignore.case=TRUE)]
  hit2 <- hit2[!grepl("resolution|tree|snn|nn",hit2,ignore.case=TRUE)]
  if(length(hit2)>0) return(hit2[1])
  NA_character_
}

get_coords <- function(obj){
  meta <- obj@meta.data
  if(all(c("array_row","array_col") %in% colnames(meta))) return(as.matrix(meta[,c("array_row","array_col")]))
  if(all(c("pxl_row","pxl_col") %in% colnames(meta))) return(as.matrix(meta[,c("pxl_row","pxl_col")]))
  if(all(c("row","col") %in% colnames(meta))) return(as.matrix(meta[,c("row","col")]))
  if(all(c("y","x") %in% colnames(meta))) return(as.matrix(meta[,c("y","x")]))
  NULL
}

normalize_counts_log <- function(counts,scale_factor=10000){
  counts <- as(counts,"dgCMatrix")
  lib <- Matrix::colSums(counts)
  lib[!is.finite(lib) | lib<=0] <- 1
  log1p(t(t(counts)/lib)*scale_factor)
}

make_pca_from_obj <- function(obj,assay,nfeatures=2000L,npcs=20L){
  mat <- get_assay_matrix(obj,assay,"data")
  if(is.null(mat)) mat <- normalize_counts_log(get_assay_matrix(obj,assay,"counts"))
  vars <- Matrix::rowMeans(mat^2)-Matrix::rowMeans(mat)^2
  vars[!is.finite(vars)] <- 0
  keep <- names(sort(vars,decreasing=TRUE))
  keep <- keep[vars[keep]>0]
  if(length(keep)<10) stop("Too few variable features for PCA.")
  keep <- keep[seq_len(min(length(keep),nfeatures))]
  X <- t(as.matrix(mat[keep,,drop=FALSE]))
  X <- scale(X); X[is.na(X) | is.infinite(X)] <- 0
  d <- min(npcs,nrow(X)-1,ncol(X)-1)
  if(d<2) stop("Too few dimensions for PCA.")
  pc <- prcomp(X,center=FALSE,scale.=FALSE)$x[,seq_len(d),drop=FALSE]
  rownames(pc) <- colnames(mat)
  pc
}

run_pca_kmeans <- function(obj,assay,gt,row){
  nfeatures <- as.integer(row$pca_nfeatures %||% 2000L)
  npcs <- as.integer(row$pca_npcs %||% 20L)
  q <- as.integer(row$q %||% NA_integer_)
  if(!is.finite(q)) q <- length(unique(gt[valid_label(gt)]))
  pca <- make_pca_from_obj(obj,assay,nfeatures,npcs)
  common <- intersect(rownames(pca),names(gt))
  pca <- pca[common,,drop=FALSE]
  set.seed(SEED)
  km <- stats::kmeans(pca,centers=q,nstart=50,iter.max=200)
  pred <- as.character(km$cluster)
  names(pred) <- rownames(pca)
  list(pred=pred,pca=pca,cluster_col="PCA_kmeans")
}

calc_nmi <- function(x,y){
  x <- as.factor(x); y <- as.factor(y)
  tab <- table(x,y); n <- sum(tab)
  if(n==0) return(NA_real_)
  px <- rowSums(tab)/n; py <- colSums(tab)/n; pxy <- tab/n
  nz <- pxy>0
  mi <- sum(pxy[nz]*log(pxy[nz]/(px[row(pxy)][nz]*py[col(pxy)][nz])))
  hx <- -sum(px[px>0]*log(px[px>0])); hy <- -sum(py[py>0]*log(py[py>0]))
  mi/sqrt(hx*hy+1e-12)
}

calc_purity <- function(true_label,pred_label){
  tab <- table(as.factor(pred_label),as.factor(true_label))
  if(sum(tab)==0) return(NA_real_)
  sum(apply(tab,1,max))/sum(tab)
}

calc_fmi <- function(true_label,pred_label){
  tab <- as.matrix(table(as.factor(pred_label),as.factor(true_label)))
  choose2 <- function(x) x*(x-1)/2
  tp <- sum(choose2(tab))
  fp <- sum(choose2(rowSums(tab)))-tp
  fn <- sum(choose2(colSums(tab)))-tp
  denom <- sqrt((tp+fp)*(tp+fn))
  if(!is.finite(denom) || denom<=0) return(NA_real_)
  tp/denom
}

calculate_one <- function(row){
  dataset <- as.character(row$dataset)
  sample <- as.character(row$sample)
  method <- as.character(row$method)
  cluster_method <- as.character(row$cluster_method %||% "clustering")
  obj_file <- resolve_path(as.character(row$object_file))
  if(is.na(obj_file) || !file.exists(obj_file)) stop("Object file not found: ",row$object_file)

  now_msg("Evaluating: ",dataset," | ",sample," | ",method)
  res <- read_result_object(obj_file,method,row$assay %||% NA_character_)
  obj <- res$obj
  assay <- res$assay
  gt <- read_ground_truth(obj,row)

  if(grepl("kmeans",cluster_method,ignore.case=TRUE) && !nzchar(row$cluster_col %||% "")){
    km <- run_pca_kmeans(obj,assay,gt,row)
    pred <- km$pred
    cluster_col <- km$cluster_col
  }else{
    cluster_col <- find_cluster_col(obj@meta.data,row,method)
    if(is.na(cluster_col)) stop("No cluster column found for ",dataset," ",sample," ",method)
    pred <- as.character(obj@meta.data[[cluster_col]])
    names(pred) <- rownames(obj@meta.data)
  }

  names(gt) <- names(gt) %||% colnames(obj)
  common <- intersect(names(gt),names(pred))
  gt <- gt[common]
  pred <- pred[common]
  keep <- valid_label(gt) & valid_label(pred)
  if(sum(keep)<10) stop("Too few valid label pairs for ",dataset," ",sample," ",method)

  data.frame(
    dataset=dataset,
    sample=sample,
    method=method,
    cluster_method=cluster_method,
    assay=assay,
    cluster_col=cluster_col,
    n_spots=sum(keep),
    n_clusters=length(unique(pred[keep])),
    ARI=mclust::adjustedRandIndex(pred[keep],gt[keep]),
    NMI=calc_nmi(pred[keep],gt[keep]),
    FMI=calc_fmi(gt[keep],pred[keep]),
    Purity=calc_purity(gt[keep],pred[keep]),
    object_file=as.character(row$object_file),
    stringsAsFactors=FALSE
  )
}

if(!file.exists(MANIFEST_FILE)){
  stop("Metric manifest not found: ",MANIFEST_FILE,"\nCreate config/metrics_manifest.csv or set SDBI_METRICS_MANIFEST.")
}

manifest <- read_table_auto(MANIFEST_FILE)
required_cols <- c("dataset","sample","method","object_file")
missing_cols <- setdiff(required_cols,colnames(manifest))
if(length(missing_cols)>0) stop("Missing required manifest columns: ",paste(missing_cols,collapse=", "))
optional_cols <- c("cluster_method","assay","gt_file","gt_col","barcode_col","cluster_col","q","pca_nfeatures","pca_npcs")
for(cc in optional_cols){
  if(!cc %in% colnames(manifest)) manifest[[cc]] <- NA
}

rows <- list()
for(i in seq_len(nrow(manifest))){
  rows[[i]] <- tryCatch(calculate_one(manifest[i,,drop=FALSE]),error=function(e){
    warning("Metric calculation failed for manifest row ",i,": ",e$message)
    NULL
  })
}
wide <- dplyr::bind_rows(rows)
if(nrow(wide)==0) stop("No metric rows were generated.")
wide <- wide[order(wide$dataset,wide$sample,wide$method),,drop=FALSE]

out_wide <- file.path(OUTDIR,"cluster_metrics_summary.csv")
out_long <- file.path(OUTDIR,"cluster_metrics_summary_long.csv")
write.csv(wide,out_wide,row.names=FALSE)
long <- wide |>
  tidyr::pivot_longer(cols=c("ARI","NMI","FMI","Purity"),names_to="metric_name",values_to="metric_value")
write.csv(long,out_long,row.names=FALSE)

now_msg("Done")
now_msg("Wide output: ",out_wide)
now_msg("Long output: ",out_long)
now_msg("Rows wide: ",nrow(wide))
now_msg("Rows long: ",nrow(long))
