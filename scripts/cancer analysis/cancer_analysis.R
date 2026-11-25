#!/usr/bin/env Rscript
# ==============================================================================
# PDACA cancer-region analysis for BRIDGE
#
# Purpose:
#   Reproduce the PDACA analysis workflow used for tumor-associated region
#   recovery and selected marker-gene evaluation.
#
# Notes:
#   - Only "Cancer cells and desmoplasia" is treated as the tumor-associated
#     region. All other histology labels are treated as non-tumor.
#   - It does not save tables or figures by default; it prints summary tables
#     and plot objects to the active R graphics device.
#   - Input paths are repository-relative by default and can be overridden by
#     environment variables.
# ==============================================================================

rm(list=ls())
gc()
options(stringsAsFactors=FALSE)
set.seed(123)

options(error=function(){
  cat("\n--- R traceback ---\n")
  traceback(2)
  q(status=1,save="no")
})

pkgs <- c(
  "Seurat","SeuratObject","Matrix",
  "ggplot2","ggpubr","dplyr","tidyr",
  "cowplot","grid","ggh4x","viridis"
)
for(p in pkgs){
  if(!requireNamespace(p,quietly=TRUE)) stop("Missing package: ",p)
}

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(ggplot2)
  library(ggpubr)
  library(dplyr)
  library(tidyr)
  library(cowplot)
  library(grid)
  library(ggh4x)
  library(viridis)
})

theme_pub <- ggpubr::theme_pubr

`%||%` <- function(a,b){
  if(!is.null(a) && length(a)>0 && !all(is.na(a))) a else b
}

get_script_dir <- function(){
  cmd <- commandArgs(FALSE)
  hit <- grep("^--file=",cmd,value=TRUE)
  if(length(hit)>0){
    return(dirname(normalizePath(sub("^--file=","",hit[1]),winslash="/",mustWork=FALSE)))
  }
  getwd()
}

msg <- function(...){
  cat(format(Sys.time(),"[%Y-%m-%d %H:%M:%S] "),... ,"\n",sep="")
}

# ------------------------------------------------------------------------------
# Paths and settings
# ------------------------------------------------------------------------------

SCRIPT_DIR <- get_script_dir()
REPO_ROOT <- normalizePath(file.path(SCRIPT_DIR,"../.."),winslash="/",mustWork=FALSE)

PDACA_INPUT_DIR <- Sys.getenv(
  "BRIDGE_PDACA_INPUT_DIR",
  normalizePath(file.path(REPO_ROOT,"results","PDACA","input"),winslash="/",mustWork=FALSE)
)

methods <- c("Raw","BRIDGE","SAVER","DCA","SPCS")
gene_methods <- methods

rds_paths <- c(
  Raw   = Sys.getenv("BRIDGE_PDACA_RAW_RDS",   file.path(PDACA_INPUT_DIR,"bayes_Raw_PDACA.rds")),
  BRIDGE  = Sys.getenv("BRIDGE_PDACA_BRIDGE_RDS",  file.path(PDACA_INPUT_DIR,"bayes_BRIDGE_PDACA.rds")),
  SAVER = Sys.getenv("BRIDGE_PDACA_SAVER_RDS", file.path(PDACA_INPUT_DIR,"bayes_SAVER_PDACA.rds")),
  DCA   = Sys.getenv("BRIDGE_PDACA_DCA_RDS",   file.path(PDACA_INPUT_DIR,"bayes_DCA_PDACA.rds")),
  SPCS  = Sys.getenv("BRIDGE_PDACA_SPCS_RDS",  file.path(PDACA_INPUT_DIR,"bayes_SPCS_PDACA.rds"))
)

print_plots <- identical(toupper(Sys.getenv("BRIDGE_PDACA_PRINT_PLOTS","TRUE")),"TRUE")

main_markers <- c("SLC2A1","ACTA2","UBE2C")
marker_targets <- list(
  SLC2A1 = c("Duct epithelium"),
  ACTA2 = c("Interstitium"),
  UBE2C = c("Cancer cells and desmoplasia")
)
marker_info <- data.frame(
  gene = main_markers,
  biological_role = c(
    "Tumor / ductal epithelial",
    "Desmoplasia / stromal activation",
    "Tumor proliferation"
  ),
  target_regions = c(
    "Duct epithelium",
    "Interstitium",
    "Cancer cells and desmoplasia"
  ),
  stringsAsFactors=FALSE
)

# ------------------------------------------------------------------------------
# Colors and plotting settings
# ------------------------------------------------------------------------------

method_colors <- c(
  Raw   = "#8491B4",
  BRIDGE  = "#E64B35",
  SAVER = "#4DBBD5",
  DCA   = "#7E6148",
  SPCS  = "#7253b8"
)

binary_colors <- c(
  "Non-tumor" = "#77709d",
  "Tumor-associated" = "#F8D8A5"
)

expr_colors <- c("#05357D","#4589be","#A1CDE9","#F6D353","#FFAA2C","#F78B15")

region_order <- c(
  "Normal pancreatic tissue",
  "Duct epithelium",
  "Cancer cells and desmoplasia",
  "Interstitium"
)

pt_marker_spatial <- 1.35
pt_binary_gt <- 0.9
pt_binary_methods <- 0.9

# ------------------------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------------------------

read_obj <- function(path){
  if(!file.exists(path)) stop("Missing RDS: ",path)
  x <- tryCatch(readRDS(path),error=function(e){
    stop("Cannot read RDS ",path,": ",conditionMessage(e),call.=FALSE)
  })
  if(inherits(x,"Seurat")) return(x)
  if(is.list(x) && !is.null(x$seurat) && inherits(x$seurat,"Seurat")) return(x$seurat)
  stop("Unsupported RDS format: ",path)
}

norm_label <- function(x){
  y <- trimws(as.character(x))
  out <- y
  out[grepl("^normal",y,ignore.case=TRUE)] <- "Normal pancreatic tissue"
  out[grepl("^duct",y,ignore.case=TRUE)] <- "Duct epithelium"
  out[grepl("^inter",y,ignore.case=TRUE)] <- "Interstitium"
  out[grepl("cancer",y,ignore.case=TRUE) & grepl("desmo",y,ignore.case=TRUE)] <- "Cancer cells and desmoplasia"
  out[tolower(y) %in% c("cancer and desmoplasia")] <- "Cancer cells and desmoplasia"
  factor(out,levels=region_order)
}

label_col <- function(md){
  if("histology4" %in% colnames(md)) return("histology4")
  if("histology" %in% colnames(md)) return("histology")
  if("ground_truth_region" %in% colnames(md)) return("ground_truth_region")
  if("ground_truth" %in% colnames(md)) return("ground_truth")
  stop("No histology4 / histology / ground_truth column found.")
}

coord_df <- function(md){
  if(all(c("array_row","array_col") %in% colnames(md))){
    return(data.frame(array_row=as.numeric(md$array_row),array_col=as.numeric(md$array_col)))
  }
  if(all(c("pxl_row","pxl_col") %in% colnames(md))){
    return(data.frame(array_row=as.numeric(md$pxl_row),array_col=as.numeric(md$pxl_col)))
  }
  if(all(c("row","col") %in% colnames(md))){
    return(data.frame(array_row=as.numeric(md$row),array_col=as.numeric(md$col)))
  }
  stop("No usable coordinate columns found.")
}

cluster_col <- function(md){
  cand <- c(
    "cluster_plot","bayes_cluster_for_metrics","bayes_cluster",
    "bayes_cluster_q4","bayesspace_cluster","spatial.cluster",
    "spatial_cluster"
  )
  hit <- cand[cand %in% colnames(md)]
  if(length(hit)==0) stop("No BayesSpace cluster column found.")
  hit[1]
}

clean_cluster <- function(x){
  y <- as.character(x)
  y <- sub("^C0*","",y,ignore.case=TRUE)
  z <- suppressWarnings(as.integer(y))
  if(all(!is.na(z))){
    if(min(z,na.rm=TRUE)==0) z <- z+1L
    return(as.character(z))
  }
  y
}

binary_label <- function(gt){
  out <- ifelse(as.character(gt)=="Cancer cells and desmoplasia","Tumor-associated","Non-tumor")
  factor(out,levels=c("Non-tumor","Tumor-associated"))
}

safe_assay <- function(obj,method){
  aa <- names(obj@assays)
  if(method=="BRIDGE" && "BRIDGE" %in% aa) return("BRIDGE")
  if(method=="BRIDGE") stop("BRIDGE assay not found. Available assays: ",paste(aa,collapse=", "))
  if(method=="DCA" && "DCA" %in% aa) return("DCA")
  if(method %in% c("Raw","SAVER","SPCS") && "Spatial" %in% aa) return("Spatial")
  da <- tryCatch(DefaultAssay(obj),error=function(e) NA_character_)
  if(!is.na(da) && da %in% aa) return(da)
  aa[1]
}

get_mat <- function(obj,assay,layer="data"){
  mat <- tryCatch(
    SeuratObject::GetAssayData(obj,assay=assay,layer=layer),
    error=function(e1){
      tryCatch(
        SeuratObject::GetAssayData(obj,assay=assay,slot=layer),
        error=function(e2) NULL
      )
    }
  )
  if(is.null(mat) && layer!="counts"){
    mat <- tryCatch(
      SeuratObject::GetAssayData(obj,assay=assay,layer="counts"),
      error=function(e1){
        tryCatch(
          SeuratObject::GetAssayData(obj,assay=assay,slot="counts"),
          error=function(e2) NULL
        )
      }
    )
  }
  mat
}

resolve_gene <- function(gene,genes){
  if(gene %in% genes) return(gene)
  idx <- match(toupper(gene),toupper(genes))
  if(is.na(idx)) return(NA_character_)
  genes[idx]
}

get_expr <- function(obj,method,gene){
  assay <- safe_assay(obj,method)
  mat <- get_mat(obj,assay,"data")
  if(is.null(mat)){
    warning("No usable matrix for ",method," assay=",assay)
    return(rep(NA_real_,ncol(obj)))
  }
  g <- resolve_gene(gene,rownames(mat))
  if(is.na(g)){
    warning("Gene not found: ",gene," in ",method," assay=",assay)
    return(rep(NA_real_,ncol(obj)))
  }
  as.numeric(mat[g,Cells(obj),drop=TRUE])
}

get_umap_df <- function(obj,method_name="method"){
  red_names <- names(obj@reductions)
  use_red <- NULL
  if("umap" %in% red_names) use_red <- "umap" else if("UMAP" %in% red_names) use_red <- "UMAP" else if("umap_q4" %in% red_names) use_red <- "umap_q4"
  if(!is.null(use_red)){
    emb <- SeuratObject::Embeddings(obj,reduction=use_red)
    return(data.frame(cell=rownames(emb),UMAP_1=emb[,1],UMAP_2=emb[,2],stringsAsFactors=FALSE))
  }
  message("UMAP not found in ",method_name,"; trying PCA-based UMAP...")
  pca_red <- NULL
  if("pca" %in% red_names) pca_red <- "pca" else if("PCA" %in% red_names) pca_red <- "PCA"
  if(!is.null(pca_red)){
    emb_pca <- SeuratObject::Embeddings(obj,reduction=pca_red)
    dims_use <- seq_len(min(20,ncol(emb_pca)))
    obj2 <- tryCatch(
      Seurat::RunUMAP(obj,reduction=pca_red,dims=dims_use,reduction.name="umap_tmp",seed.use=123,verbose=FALSE),
      error=function(e) NULL
    )
    if(!is.null(obj2) && "umap_tmp" %in% names(obj2@reductions)){
      emb <- SeuratObject::Embeddings(obj2,reduction="umap_tmp")
      return(data.frame(cell=rownames(emb),UMAP_1=emb[,1],UMAP_2=emb[,2],stringsAsFactors=FALSE))
    }
    message("RunUMAP failed in ",method_name,"; using PCA1/PCA2 as fallback.")
    return(data.frame(cell=rownames(emb_pca),UMAP_1=emb_pca[,1],UMAP_2=emb_pca[,2],stringsAsFactors=FALSE))
  }
  stop("No UMAP or PCA reduction found in ",method_name)
}

auc_rank <- function(score,truth){
  truth <- as.logical(truth)
  keep <- is.finite(score) & !is.na(truth)
  score <- score[keep]
  truth <- truth[keep]
  n_pos <- sum(truth)
  n_neg <- sum(!truth)
  if(n_pos==0 || n_neg==0) return(NA_real_)
  r <- rank(score,ties.method="average")
  (sum(r[truth]) - n_pos*(n_pos+1)/2)/(n_pos*n_neg)
}

cohens_d <- function(score,truth){
  truth <- as.logical(truth)
  x1 <- score[truth & is.finite(score)]
  x0 <- score[!truth & is.finite(score)]
  if(length(x1)<2 || length(x0)<2) return(NA_real_)
  s1 <- var(x1)
  s0 <- var(x0)
  pooled <- sqrt(((length(x1)-1)*s1 + (length(x0)-1)*s0)/(length(x1)+length(x0)-2))
  if(!is.finite(pooled) || pooled<=0) return(NA_real_)
  (mean(x1)-mean(x0))/pooled
}

map_cluster_to_binary <- function(cluster,gt_binary){
  cluster <- as.character(cluster)
  gt_binary <- as.character(gt_binary)
  keep <- !is.na(cluster) & cluster!="" & !is.na(gt_binary) & gt_binary!=""
  cl <- cluster[keep]
  gt <- gt_binary[keep]
  tab <- table(cl,gt)
  mp <- apply(tab,1,function(v) names(which.max(v)))
  pred <- rep(NA_character_,length(cluster))
  pred[keep] <- unname(mp[cl])
  factor(pred,levels=c("Non-tumor","Tumor-associated"))
}

choose2 <- function(x){
  ifelse(x>=2,x*(x-1)/2,0)
}

adjusted_rand_index <- function(pred,gt){
  pred <- as.character(pred)
  gt <- as.character(gt)
  keep <- !is.na(pred) & pred!="" & !is.na(gt) & gt!=""
  tab <- table(pred[keep],gt[keep])
  n <- sum(tab)
  if(n<2) return(NA_real_)
  a <- sum(choose2(tab))
  row_pairs <- sum(choose2(rowSums(tab)))
  col_pairs <- sum(choose2(colSums(tab)))
  expected <- row_pairs*col_pairs/choose2(n)
  upper <- 0.5*(row_pairs+col_pairs)
  denom <- upper-expected
  if(abs(denom)<=.Machine$double.eps) return(1)
  (a-expected)/denom
}

binary_metrics <- function(pred,gt,method){
  pred <- as.character(pred)
  gt <- as.character(gt)
  keep <- !is.na(pred) & !is.na(gt)
  pred <- pred[keep]
  gt <- gt[keep]
  TP <- sum(pred=="Tumor-associated" & gt=="Tumor-associated")
  FP <- sum(pred=="Tumor-associated" & gt=="Non-tumor")
  FN <- sum(pred=="Non-tumor" & gt=="Tumor-associated")
  TN <- sum(pred=="Non-tumor" & gt=="Non-tumor")
  Accuracy <- (TP+TN)/(TP+FP+FN+TN)
  Precision <- TP/(TP+FP+1e-12)
  Recall <- TP/(TP+FN+1e-12)
  Specificity <- TN/(TN+FP+1e-12)
  F1 <- 2*Precision*Recall/(Precision+Recall+1e-12)
  Balanced_accuracy <- (Recall+Specificity)/2
  Binary_ARI <- adjusted_rand_index(pred,gt)
  data.frame(
    method=method,
    Binary_ARI=Binary_ARI,
    Accuracy=Accuracy,
    Balanced_accuracy=Balanced_accuracy,
    Precision=Precision,
    Recall=Recall,
    Specificity=Specificity,
    F1=F1,
    TP=TP,
    FP=FP,
    FN=FN,
    TN=TN,
    stringsAsFactors=FALSE
  )
}

# ------------------------------------------------------------------------------
# Load and harmonize data
# ------------------------------------------------------------------------------

msg("Loading BayesSpace objects...")
print(data.frame(method=names(rds_paths),rds_path=unname(rds_paths)),row.names=FALSE)

objs <- lapply(methods,function(m) read_obj(rds_paths[[m]]))
names(objs) <- methods

common_cells <- Reduce(intersect,lapply(objs,Cells))
common_cells <- sort(common_cells)
if(length(common_cells)<20) stop("Too few common spots across methods.")

for(m in methods){
  objs[[m]] <- subset(objs[[m]],cells=common_cells)
  try({objs[[m]]@images <- list()},silent=TRUE)
}

ref <- objs$Raw
xy <- coord_df(ref@meta.data)
rownames(xy) <- Cells(ref)

gt <- norm_label(ref@meta.data[[label_col(ref@meta.data)]])
names(gt) <- Cells(ref)
gt_binary <- binary_label(gt)

for(m in methods){
  obj <- objs[[m]]
  obj$array_row <- xy[Cells(obj),"array_row"]
  obj$array_col <- xy[Cells(obj),"array_col"]
  obj$ground_truth_region <- factor(gt[Cells(obj)],levels=region_order)
  obj$ground_truth_binary <- binary_label(obj$ground_truth_region)
  cc <- cluster_col(obj@meta.data)
  obj$cluster_plot <- factor(clean_cluster(obj@meta.data[[cc]]))
  obj$pred_binary <- map_cluster_to_binary(obj$cluster_plot,obj$ground_truth_binary)
  objs[[m]] <- obj
}

# ------------------------------------------------------------------------------
# Binary tumor recovery metrics
# ------------------------------------------------------------------------------

bin_metrics <- bind_rows(lapply(methods,function(m){
  binary_metrics(objs[[m]]$pred_binary,objs[[m]]$ground_truth_binary,m)
}))

bin_metrics$method <- factor(bin_metrics$method,levels=methods)
bin_metrics <- bin_metrics[order(bin_metrics$method),]
bin_metrics$method <- as.character(bin_metrics$method)

cat("\nBinary tumor recovery metrics:\n")
print(bin_metrics,row.names=FALSE)

# ------------------------------------------------------------------------------
# Selected marker metrics across all methods
# ------------------------------------------------------------------------------

marker_metrics <- bind_rows(lapply(main_markers,function(g){
  target_regions <- marker_targets[[g]]
  bind_rows(lapply(gene_methods,function(m){
    obj <- objs[[m]]
    expr <- get_expr(obj,m,g)
    target_mask <- as.character(obj$ground_truth_region) %in% target_regions
    data.frame(
      gene=g,
      method=m,
      biological_role=marker_info$biological_role[match(g,marker_info$gene)],
      target_regions=paste(target_regions,collapse=";"),
      target_mean=mean(expr[target_mask],na.rm=TRUE),
      other_mean=mean(expr[!target_mask],na.rm=TRUE),
      target_minus_other=mean(expr[target_mask],na.rm=TRUE)-mean(expr[!target_mask],na.rm=TRUE),
      target_AUROC=auc_rank(expr,target_mask),
      target_Cohens_d=cohens_d(expr,target_mask),
      target_pct_expr=mean(expr[target_mask]>0,na.rm=TRUE),
      other_pct_expr=mean(expr[!target_mask]>0,na.rm=TRUE),
      pct_expr_gap=mean(expr[target_mask]>0,na.rm=TRUE)-mean(expr[!target_mask]>0,na.rm=TRUE),
      stringsAsFactors=FALSE
    )
  }))
}))

marker_metrics$method <- factor(marker_metrics$method,levels=methods)
marker_metrics <- marker_metrics[order(marker_metrics$gene,marker_metrics$method),]
marker_metrics$method <- as.character(marker_metrics$method)

marker_metrics <- marker_metrics |>
  group_by(gene) |>
  mutate(
    AUROC_rank_high=rank(-target_AUROC,ties.method="min",na.last="keep"),
    Cohens_d_rank_high=rank(-target_Cohens_d,ties.method="min",na.last="keep"),
    BRIDGE_AUROC=target_AUROC[method=="BRIDGE"][1],
    Raw_AUROC=target_AUROC[method=="Raw"][1],
    BRIDGE_Cohens_d=target_Cohens_d[method=="BRIDGE"][1],
    Raw_Cohens_d=target_Cohens_d[method=="Raw"][1],
    delta_AUROC_vs_Raw=BRIDGE_AUROC-Raw_AUROC,
    delta_Cohens_d_vs_Raw=BRIDGE_Cohens_d-Raw_Cohens_d
  ) |>
  ungroup()

marker_wide <- marker_metrics |>
  select(gene,method,target_AUROC,target_Cohens_d,target_minus_other,target_pct_expr,other_pct_expr) |>
  pivot_wider(
    names_from=method,
    values_from=c(target_AUROC,target_Cohens_d,target_minus_other,target_pct_expr,other_pct_expr)
  )

cat("\nSelected marker metrics:\n")
print(marker_metrics,row.names=FALSE)

cat("\nSelected marker metrics, wide format:\n")
print(marker_wide,row.names=FALSE)

# ------------------------------------------------------------------------------
# Plot A: binary spatial maps
# ------------------------------------------------------------------------------

df_A_gt <- data.frame(
  panel="Ground truth",
  x=objs$Raw$array_col,
  y=-objs$Raw$array_row,
  status=objs$Raw$ground_truth_binary,
  is_gt=TRUE,
  stringsAsFactors=FALSE
)

df_A_methods <- bind_rows(lapply(methods,function(m){
  obj <- objs[[m]]
  ari_val <- bin_metrics$Binary_ARI[match(m,bin_metrics$method)]
  data.frame(
    panel=paste0(m," (ARI=",sprintf("%.3f",ari_val),")"),
    x=obj$array_col,
    y=-obj$array_row,
    status=obj$pred_binary,
    is_gt=FALSE,
    stringsAsFactors=FALSE
  )
}))

df_A <- bind_rows(df_A_gt,df_A_methods)
df_A$status <- factor(df_A$status,levels=c("Non-tumor","Tumor-associated"))
df_A$panel <- factor(
  df_A$panel,
  levels=c("Ground truth",paste0(methods," (ARI=",sprintf("%.3f",bin_metrics$Binary_ARI[match(methods,bin_metrics$method)]),")"))
)

p_A <- ggplot() +
  geom_point(data=df_A |> filter(is_gt),aes(x=x,y=y,color=status),size=pt_binary_gt,alpha=0.95) +
  geom_point(data=df_A |> filter(!is_gt),aes(x=x,y=y,color=status),size=pt_binary_methods,alpha=0.95) +
  coord_equal(clip="off") +
  scale_x_continuous(expand=expansion(mult=c(0.04,0.04))) +
  scale_y_continuous(expand=expansion(mult=c(0.04,0.04))) +
  facet_wrap(~panel,nrow=1) +
  scale_color_manual(values=binary_colors,drop=FALSE,na.value="grey85") +
  guides(color=guide_legend(override.aes=list(size=3.5,alpha=1))) +
  labs(title=NULL,color=NULL) +
  theme_void(base_size=10) +
  theme(
    strip.text=element_text(size=11,face="bold",margin=margin(b=10)),
    strip.background=element_blank(),
    legend.position="right",
    legend.text=element_text(size=8),
    legend.key.height=unit(0.45,"cm"),
    legend.key.width=unit(0.45,"cm"),
    panel.spacing.x=unit(0.9,"cm"),
    plot.margin=margin(8,14,8,14),
    plot.background=element_rect(fill="white",color=NA),
    panel.background=element_rect(fill="white",color=NA)
  )

# ------------------------------------------------------------------------------
# Plot B: binary metrics
# ------------------------------------------------------------------------------

metric_cols <- c("Balanced_accuracy","F1")
dd_B <- bin_metrics |>
  select(method,all_of(metric_cols)) |>
  pivot_longer(cols=all_of(metric_cols),names_to="Metric",values_to="Value")

dd_B$method <- factor(dd_B$method,levels=methods)
dd_B$Metric <- factor(dd_B$Metric,levels=metric_cols,labels=c("Balanced accuracy","F1 score"))
raw_base <- dd_B |> filter(method=="Raw") |> select(Metric,baseline=Value)

p_B <- ggplot(dd_B,aes(x=method,y=Value,fill=method)) +
  geom_col(width=0.62,color="black",linewidth=0.45) +
  geom_hline(data=raw_base,aes(yintercept=baseline),inherit.aes=FALSE,linetype="dashed",linewidth=0.55,color="black") +
  facet_wrap(~Metric,nrow=1,scales="free_y") +
  scale_fill_manual(values=method_colors,drop=FALSE) +
  scale_y_continuous(expand=expansion(mult=c(0.05,0.10))) +
  labs(title=NULL,x=NULL,y=NULL) +
  theme_pub(base_size=10) +
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,face="plain",angle=45,hjust=1,vjust=1),
    strip.text=element_text(size=11,face="bold",margin=margin(b=4)),
    strip.background=element_blank(),
    panel.border=element_blank(),
    panel.spacing.x=unit(0.9,"cm")
  )

# ------------------------------------------------------------------------------
# Plot C: selected marker spatial expression, Raw versus BRIDGE
# ------------------------------------------------------------------------------

marker_spatial <- bind_rows(lapply(main_markers,function(g){
  bind_rows(lapply(c("Raw","BRIDGE"),function(m){
    obj <- objs[[m]]
    expr <- get_expr(obj,m,g)
    data.frame(gene=g,method=m,x=obj$array_col,y=-obj$array_row,expr=expr,stringsAsFactors=FALSE)
  }))
}))

marker_spatial <- marker_spatial |>
  group_by(gene) |>
  mutate(vmax=quantile(expr,0.99,na.rm=TRUE),expr_clip=pmin(expr,vmax)) |>
  ungroup()
marker_spatial$gene <- factor(marker_spatial$gene,levels=main_markers)
marker_spatial$method <- factor(marker_spatial$method,levels=c("Raw","BRIDGE"))

p_C <- ggplot(marker_spatial,aes(x=x,y=y,color=expr_clip)) +
  geom_point(size=pt_marker_spatial,alpha=0.95) +
  coord_equal() +
  facet_grid(gene~method) +
  scale_color_gradientn(colors=expr_colors,name="Expression") +
  guides(color=guide_colorbar(direction="horizontal",title.position="top",title.hjust=0.5,barwidth=unit(4.5,"cm"),barheight=unit(0.35,"cm"))) +
  theme_void(base_size=10) +
  labs(title=NULL) +
  theme(
    strip.text.x=element_text(size=10,face="bold"),
    strip.text.y=element_text(size=10,face="bold",angle=0),
    strip.background=element_blank(),
    panel.border=element_blank(),
    legend.position="bottom",
    legend.title=element_text(size=9),
    legend.text=element_text(size=8),
    panel.spacing=unit(0.35,"cm"),
    plot.background=element_rect(fill="white",color=NA),
    panel.background=element_rect(fill="white",color=NA)
  )

# ------------------------------------------------------------------------------
# Plot D: selected marker density in target regions
# ------------------------------------------------------------------------------

marker_density <- bind_rows(lapply(main_markers,function(g){
  target_regions <- marker_targets[[g]]
  bind_rows(lapply(c("Raw","BRIDGE"),function(m){
    obj <- objs[[m]]
    expr <- get_expr(obj,m,g)
    keep <- as.character(obj$ground_truth_region) %in% target_regions
    data.frame(gene=g,method=m,expr=expr,keep=keep,stringsAsFactors=FALSE)
  }))
})) |>
  filter(keep) |>
  group_by(gene,method) |>
  mutate(expr_use=pmin(expr,quantile(expr,0.99,na.rm=TRUE))) |>
  ungroup()

marker_density$gene <- factor(marker_density$gene,levels=main_markers)
marker_density$method <- factor(marker_density$method,levels=c("Raw","BRIDGE"))

p_D <- ggplot(marker_density,aes(x=expr_use,color=method,fill=method)) +
  geom_density(alpha=0.18,linewidth=0.9,adjust=1.1) +
  facet_wrap(~gene,nrow=3,scales="free") +
  scale_color_manual(values=method_colors[c("Raw","BRIDGE")],drop=FALSE) +
  scale_fill_manual(values=method_colors[c("Raw","BRIDGE")],drop=FALSE) +
  labs(title=NULL,x="Expression",y="Density") +
  theme_classic(base_size=10) +
  theme(
    legend.position="bottom",
    legend.title=element_blank(),
    legend.text=element_text(size=8),
    legend.box.spacing=unit(0.8,"cm"),
    strip.text=element_text(size=11,face="bold"),
    strip.background=element_blank(),
    panel.border=element_blank(),
    panel.spacing.x=unit(0.35,"cm")
  )

# ------------------------------------------------------------------------------
# Plot C2: marker expression in target regions, Raw versus BRIDGE
# ------------------------------------------------------------------------------

marker_spatial_target <- bind_rows(lapply(main_markers,function(g){
  target_regions <- marker_targets[[g]]
  bind_rows(lapply(c("Raw","BRIDGE"),function(m){
    obj <- objs[[m]]
    expr <- get_expr(obj,m,g)
    in_target <- as.character(obj$ground_truth_region) %in% target_regions
    data.frame(gene=g,method=m,x=obj$array_col,y=-obj$array_row,expr=expr,in_target=in_target,stringsAsFactors=FALSE)
  }))
}))

marker_spatial_target <- marker_spatial_target |>
  group_by(gene) |>
  mutate(
    vmin=quantile(expr[in_target],0.01,na.rm=TRUE),
    vmax=quantile(expr[in_target],0.99,na.rm=TRUE),
    expr_clip=pmin(pmax(expr,vmin),vmax),
    expr_scaled=ifelse(vmax>vmin,(expr_clip-vmin)/(vmax-vmin),0)
  ) |>
  ungroup()
marker_spatial_target$gene <- factor(marker_spatial_target$gene,levels=main_markers)
marker_spatial_target$method <- factor(marker_spatial_target$method,levels=c("Raw","BRIDGE"))

p_C_target <- ggplot() +
  geom_point(data=marker_spatial_target,aes(x=x,y=y),color="grey85",size=0.9,alpha=0.95) +
  geom_point(data=marker_spatial_target |> filter(in_target),aes(x=x,y=y,color=expr_scaled),size=1.1,alpha=0.95) +
  coord_equal() +
  facet_grid(gene~method) +
  scale_color_gradientn(colors=expr_colors,limits=c(0,1),name="Scaled\nexpr") +
  theme_void(base_size=11) +
  labs(title=NULL) +
  theme(
    strip.text.x=element_text(size=10,face="bold",margin=margin(b=7)),
    strip.text.y=element_text(size=10,face="bold",angle=0,margin=margin(r=7)),
    strip.background=element_blank(),
    legend.position="bottom",
    legend.title=element_text(size=9),
    legend.text=element_text(size=8),
    legend.box.spacing=unit(0.8,"cm"),
    panel.spacing=unit(0.8,"cm"),
    plot.margin=margin(8,10,12,10),
    plot.background=element_rect(fill="white",color=NA),
    panel.background=element_rect(fill="white",color=NA)
  )

# ------------------------------------------------------------------------------
# Plot E: AUROC and Cohen's d for selected markers
# ------------------------------------------------------------------------------

marker_eval_long <- marker_metrics |>
  filter(gene %in% main_markers,method %in% gene_methods) |>
  select(gene,method,target_AUROC,target_Cohens_d) |>
  pivot_longer(cols=c(target_AUROC,target_Cohens_d),names_to="Metric",values_to="Value")

marker_eval_long$gene <- factor(marker_eval_long$gene,levels=main_markers)
marker_eval_long$method <- factor(marker_eval_long$method,levels=gene_methods)
marker_eval_long$method_y <- factor(marker_eval_long$method,levels=rev(gene_methods))
marker_eval_long$Metric <- factor(marker_eval_long$Metric,levels=c("target_AUROC","target_Cohens_d"),labels=c("AUROC","Cohen's d"))

p_E <- ggplot(marker_eval_long,aes(x=Value,y=method_y,fill=method)) +
  geom_col(width=0.6,color="white",linewidth=0) +
  ggh4x::facet_grid2(rows=vars(gene),cols=vars(Metric),scales="free_x",axes="all",remove_labels="none") +
  scale_fill_manual(values=method_colors[gene_methods],drop=FALSE) +
  scale_x_continuous(expand=expansion(mult=c(0.05,0.12))) +
  labs(title=NULL,x=NULL,y=NULL) +
  ggpubr::theme_pubr(base_size=10) +
  theme(
    legend.position="none",
    axis.text.x=element_text(size=10,face="plain"),
    axis.text.y=element_text(size=10,face="plain"),
    axis.line=element_line(color="black",linewidth=0.5),
    axis.ticks=element_line(color="black",linewidth=0.5),
    strip.text=element_text(size=11,face="bold"),
    strip.background=element_blank(),
    panel.border=element_blank(),
    panel.spacing.x=unit(0.6,"cm"),
    panel.spacing.y=unit(0.9,"cm")
  )

# ------------------------------------------------------------------------------
# Plot H: marker bubble plot
# ------------------------------------------------------------------------------

bubble_methods <- c("SPCS","DCA","SAVER","BRIDGE","Raw")
bubble_genes <- c(
  "MSLN","S100P","CEACAM6","SLC2A1",
  "MKI67","STMN1","CENPF","TYMS",
  "LGALS1","COL1A2","FN1","SPARC","POSTN",
  "CXCL8"
)

bubble_df <- bind_rows(lapply(bubble_methods,function(m){
  obj <- objs[[m]]
  bind_rows(lapply(bubble_genes,function(g){
    expr <- get_expr(obj,m,g)
    data.frame(method=m,gene=g,avg_expr=mean(expr,na.rm=TRUE),pct_expr=mean(expr>0,na.rm=TRUE)*100,stringsAsFactors=FALSE)
  }))
}))

bubble_df$method <- factor(bubble_df$method,levels=bubble_methods)
bubble_df$gene <- factor(bubble_df$gene,levels=bubble_genes)

p_H <- ggplot(bubble_df,aes(x=gene,y=method)) +
  geom_point(aes(size=pct_expr,fill=avg_expr),shape=21,color="black",stroke=0.35,alpha=0.95) +
  scale_fill_gradientn(colors=expr_colors,name="Average\nexpression") +
  scale_size_area(max_size=5.0,limits=c(0,100),breaks=c(25,50,75,100),name="Percent\nexpressed") +
  labs(x=NULL,y=NULL,title=NULL) +
  ggpubr::theme_pubr(base_size=10) +
  theme(
    legend.position="right",
    axis.text.x=element_text(size=10,angle=45,hjust=1,vjust=1,face="italic"),
    axis.text.y=element_text(size=10,face="plain"),
    axis.line=element_line(color="black",linewidth=0.5),
    axis.ticks=element_line(color="black",linewidth=0.5),
    panel.border=element_rect(color="black",fill=NA,linewidth=0.45),
    panel.grid.major=element_line(color="grey90",linewidth=0.25),
    panel.grid.minor=element_blank(),
    legend.title=element_text(size=9),
    legend.text=element_text(size=8),
    plot.background=element_rect(fill="white",color=NA),
    panel.background=element_rect(fill="white",color=NA)
  )

# ------------------------------------------------------------------------------
# Assemble manuscript-style Figure 5 object without saving files
# ------------------------------------------------------------------------------

figure_5_row_1 <- cowplot::plot_grid(p_A,nrow=1,labels="a",label_size=15,label_fontface="bold")
figure_5_row_2 <- cowplot::plot_grid(p_B,p_H,nrow=1,rel_widths=c(0.34,0.66),labels=c("b","c"),label_size=15,label_fontface="bold",align="h")
figure_5_row_3 <- cowplot::plot_grid(p_C,p_D,p_E,nrow=1,rel_widths=c(0.29,0.18,0.53),labels=c("d","e","f"),label_size=15,label_fontface="bold",align="h")
figure_5 <- cowplot::plot_grid(figure_5_row_1,figure_5_row_2,figure_5_row_3,ncol=1,rel_heights=c(0.24,0.27,0.49),align="v")

if(print_plots){
  print(p_A)
  print(p_B)
  print(p_C)
  print(p_C_target)
  print(p_D)
  print(p_E)
  print(p_H)
  print(figure_5)
}

msg("Done.")
