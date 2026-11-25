#!/usr/bin/env Rscript
# ============================================================================
# 03_run_BRIDGE_simulation.R
#
# Run BRIDGE on preprocessed tissue-only simulated Seurat objects and calculate
# simulation-specific recovery metrics. This script calls the single repository
# implementation in R/BRIDGE.R; it does not duplicate the BRIDGE core algorithm.
#
# Inputs under results/simulation/preprocessed/tissue by default:
#   seurat_sim_preprocessed_tissue_<scenario>.rds
#
# Outputs under results/simulation/BRIDGE by default:
#   seurat_sim_BRIDGE_<scenario>.rds
#   tables/BRIDGE_sim_*.csv
#   figures/pattern_recovery_<scenario>.pdf
# ============================================================================

rm(list=ls()); gc(); options(stringsAsFactors=FALSE)
required_pkgs <- c("Matrix","Seurat","SeuratObject","dplyr","ggplot2")
for(pkg in required_pkgs){if(!requireNamespace(pkg,quietly=TRUE)) stop("Missing required R package: ",pkg)}
suppressPackageStartupMessages({library(Matrix); library(Seurat); library(SeuratObject); library(dplyr); library(ggplot2)})

get_script_dir <- function(){
  cmd <- commandArgs(FALSE); hit <- grep("^--file=",cmd,value=TRUE)
  if(length(hit)>0) return(dirname(normalizePath(sub("^--file=","",hit[1]),winslash="/",mustWork=FALSE)))
  getwd()
}
SCRIPT_DIR <- get_script_dir()
BRIDGE_IMPL <- normalizePath(file.path(SCRIPT_DIR,"../../R/BRIDGE.R"),winslash="/",mustWork=FALSE)
if(!file.exists(BRIDGE_IMPL)) stop("Cannot find BRIDGE implementation: ",BRIDGE_IMPL)
source(BRIDGE_IMPL)

ROOT_DIR <- Sys.getenv("BRIDGE_SIM_ROOT",normalizePath(file.path(SCRIPT_DIR,"../../results/simulation"),mustWork=FALSE))
INPUT_DIR <- Sys.getenv("BRIDGE_SIM_PREPROCESS_DIR",file.path(ROOT_DIR,"preprocessed","tissue"))
BRIDGE_DIR <- Sys.getenv("BRIDGE_SIM_BRIDGE_OUT_DIR",file.path(ROOT_DIR,"BRIDGE"))
IMPUTED_DIR <- BRIDGE_DIR
FIGURE_DIR <- file.path(BRIDGE_DIR,"figures")
TABLE_DIR <- file.path(BRIDGE_DIR,"tables")
for(d in c(BRIDGE_DIR,FIGURE_DIR,TABLE_DIR)) dir.create(d,recursive=TRUE,showWarnings=FALSE)

clean_output <- identical(toupper(Sys.getenv("BRIDGE_SIM_CLEAN_BRIDGE_OUT","FALSE")),"TRUE")
if(clean_output){
  unlink(list.files(IMPUTED_DIR,pattern="^seurat_sim_BRIDGE_.*\\.rds$",full.names=TRUE),force=TRUE)
  unlink(list.files(FIGURE_DIR,full.names=TRUE),recursive=TRUE,force=TRUE)
  unlink(list.files(TABLE_DIR,full.names=TRUE),recursive=TRUE,force=TRUE)
}

seed_use <- as.integer(Sys.getenv("BRIDGE_SIM_SEED","123")); if(!is.finite(seed_use)) seed_use <- 123L; set.seed(seed_use)
dataset_filter_text <- Sys.getenv("BRIDGE_SIM_DATASETS","")
dataset_filter <- trimws(strsplit(dataset_filter_text,",")[[1]]); dataset_filter <- dataset_filter[nzchar(dataset_filter)]
FINAL_ASSAY <- "BRIDGE"; FINAL_METHOD <- "BRIDGE"

now_msg <- function(...){cat(format(Sys.time(),"[%Y-%m-%d %H:%M:%S] "),...,"\n",sep="")}
`%||%` <- function(a,b){if(!is.null(a) && length(a)>0 && !all(is.na(a))) a else b}

check_required_meta <- function(obj,stage){
  required_cols <- c("array_row","array_col","pxl_row","pxl_col")
  missing_cols <- setdiff(required_cols,colnames(obj@meta.data))
  if(length(missing_cols)>0) stop("Stage ",stage," lacks required spatial columns: ",paste(missing_cols,collapse=", "))
  obj$array_row <- as.numeric(obj$array_row); obj$array_col <- as.numeric(obj$array_col)
  obj$pxl_row <- as.numeric(obj$pxl_row); obj$pxl_col <- as.numeric(obj$pxl_col)
  obj
}
scale01_vec <- function(x){
  x <- as.numeric(x); lo <- as.numeric(quantile(x,0.01,na.rm=TRUE)); hi <- as.numeric(quantile(x,0.99,na.rm=TRUE))
  if(!is.finite(lo) || !is.finite(hi) || hi<=lo){lo <- min(x,na.rm=TRUE); hi <- max(x,na.rm=TRUE)}
  if(!is.finite(lo) || !is.finite(hi) || hi<=lo) return(rep(0,length(x)))
  pmin(pmax((x-lo)/(hi-lo),0),1)
}
safe_cor <- function(a,b){out <- suppressWarnings(cor(a,b)); ifelse(is.finite(out),out,NA_real_)}
affine_rmse <- function(pred,truth){
  pred <- as.numeric(pred); truth <- as.numeric(truth); keep <- is.finite(pred) & is.finite(truth)
  if(sum(keep)<3 || sd(pred[keep])<1e-12) return(sqrt(mean((pred[keep]-truth[keep])^2)))
  fit <- lm(truth[keep]~pred[keep]); pred_cal <- rep(NA_real_,length(pred)); pred_cal[keep] <- as.numeric(predict(fit))
  pred_cal <- pmin(pmax(pred_cal,0),1); sqrt(mean((pred_cal[keep]-truth[keep])^2))
}
parse_BRIDGE_trace <- function(BRIDGE_log){
  trace_lines <- grep("fraction genes p0bar",BRIDGE_log,value=TRUE)
  if(length(trace_lines)==0){
    return(data.frame(iter=integer(0),frac_p0bar_gt_zrate=numeric(0),deltaM_median=numeric(0),deltaM_q99=numeric(0)))
  }
  data.frame(
    iter=seq_along(trace_lines),
    frac_p0bar_gt_zrate=as.numeric(sub(".*rate=([0-9.eE+-]+);.*","\\1",trace_lines)),
    deltaM_median=as.numeric(sub(".*median \\|dM\\|=([0-9.eE+-]+);.*","\\1",trace_lines)),
    deltaM_q99=as.numeric(sub(".*q99 \\|dM\\|=([0-9.eE+-]+).*","\\1",trace_lines)),
    stringsAsFactors=FALSE
  )
}
get_factor_genes <- function(obj,n_top=120){
  gm <- obj@misc$simulation$gene_metadata; loading <- obj@misc$simulation$loading
  genes_available <- rownames(get_counts_any(obj,"Spatial")); out <- vector("list",ncol(loading)); names(out) <- colnames(loading)
  for(k in seq_len(ncol(loading))){
    direct <- gm$gene[gm$primary_factor==k & gm$gene_type=="moderate_factor_marker"]
    direct <- intersect(direct,genes_available)
    if(length(direct)>=20){
      out[[k]] <- direct[seq_len(min(n_top,length(direct)))]
    }else{
      score <- loading[,k]-apply(loading[,-k,drop=FALSE],1,max); names(score) <- rownames(loading)
      ranked <- intersect(names(sort(score,decreasing=TRUE)),genes_available)
      out[[k]] <- ranked[seq_len(min(n_top,length(ranked)))]
    }
  }
  out
}
calc_factor_scores <- function(counts_gs,factor_genes){
  lib <- Matrix::colSums(counts_gs); lib[!is.finite(lib) | lib<=0] <- 1
  scale_to <- median(lib); norm <- t(t(as.matrix(counts_gs))/lib*scale_to); X <- log1p(norm)
  scores <- matrix(0,nrow=ncol(counts_gs),ncol=length(factor_genes),dimnames=list(colnames(counts_gs),names(factor_genes)))
  for(k in seq_along(factor_genes)){
    genes <- intersect(factor_genes[[k]],rownames(X)); if(length(genes)>0) scores[,k] <- colMeans(X[genes,,drop=FALSE])
  }
  scores
}
calc_pattern_metrics <- function(obj,raw_scores,BRIDGE_scores){
  F_signal <- obj@misc$simulation$factors_for_counts %||% obj@misc$simulation$factors
  F_binary <- obj@misc$simulation$factors_binary %||% obj@misc$simulation$factors
  colnames(F_binary) <- colnames(raw_scores); colnames(F_signal) <- colnames(raw_scores); rows <- list()
  for(k in seq_len(ncol(F_binary))){
    combined <- c(raw_scores[,k],BRIDGE_scores[,k]); lo <- as.numeric(quantile(combined,0.01,na.rm=TRUE)); hi <- as.numeric(quantile(combined,0.99,na.rm=TRUE))
    if(!is.finite(lo) || !is.finite(hi) || hi<=lo){lo <- min(combined,na.rm=TRUE); hi <- max(combined,na.rm=TRUE)}
    scale_same <- function(x){if(!is.finite(lo) || !is.finite(hi) || hi<=lo) return(rep(0,length(x))); pmin(pmax((x-lo)/(hi-lo),0),1)}
    raw_map <- scale_same(raw_scores[,k]); BRIDGE_map <- scale_same(BRIDGE_scores[,k]); truth_map <- scale01_vec(F_signal[,k]); binary_map <- F_binary[,k]
    rows[[paste0("Raw_",k)]] <- data.frame(method="Raw",factor=colnames(F_signal)[k],factor_cor=safe_cor(raw_map,truth_map),factor_rmse=affine_rmse(raw_map,truth_map),factor_rmse_rawscale=sqrt(mean((raw_map-truth_map)^2)),factor_binary_cor=safe_cor(raw_map,binary_map),factor_binary_rmse=affine_rmse(raw_map,binary_map),factor_binary_rmse_rawscale=sqrt(mean((raw_map-binary_map)^2)),stringsAsFactors=FALSE)
    rows[[paste0("BRIDGE_",k)]] <- data.frame(method=FINAL_METHOD,factor=colnames(F_signal)[k],factor_cor=safe_cor(BRIDGE_map,truth_map),factor_rmse=affine_rmse(BRIDGE_map,truth_map),factor_rmse_rawscale=sqrt(mean((BRIDGE_map-truth_map)^2)),factor_binary_cor=safe_cor(BRIDGE_map,binary_map),factor_binary_rmse=affine_rmse(BRIDGE_map,binary_map),factor_binary_rmse_rawscale=sqrt(mean((BRIDGE_map-binary_map)^2)),stringsAsFactors=FALSE)
  }
  dplyr::bind_rows(rows)
}
calc_dropout_recovery <- function(obj,method,assay){
  truth <- as.matrix(get_counts_any(obj,"Truth")); raw <- as.matrix(get_counts_any(obj,"Spatial")); pred <- as.matrix(get_counts_any(obj,assay))
  common_genes <- Reduce(intersect,list(rownames(truth),rownames(raw),rownames(pred))); common_cells <- Reduce(intersect,list(colnames(truth),colnames(raw),colnames(pred)))
  truth <- truth[common_genes,common_cells,drop=FALSE]; raw <- raw[common_genes,common_cells,drop=FALSE]; pred <- pred[common_genes,common_cells,drop=FALSE]
  dropout_mask <- truth>0 & raw==0; positive_mask <- raw>0
  data.frame(method=method,assay=assay,n_entries=length(truth),n_dropout_entries=sum(dropout_mask),dropout_MAE=mean(abs(pred[dropout_mask]-truth[dropout_mask]),na.rm=TRUE),dropout_RMSE=sqrt(mean((pred[dropout_mask]-truth[dropout_mask])^2,na.rm=TRUE)),dropout_log_MAE=mean(abs(log1p(pred[dropout_mask])-log1p(truth[dropout_mask])),na.rm=TRUE),dropout_log_RMSE=sqrt(mean((log1p(pred[dropout_mask])-log1p(truth[dropout_mask]))^2,na.rm=TRUE)),dropout_log_cor=safe_cor(log1p(pred[dropout_mask]),log1p(truth[dropout_mask])),all_log_cor=safe_cor(log1p(as.numeric(pred)),log1p(as.numeric(truth))),all_log_RMSE=sqrt(mean((log1p(as.numeric(pred))-log1p(as.numeric(truth)))^2,na.rm=TRUE)),positive_n_changed=sum(abs(pred[positive_mask]-raw[positive_mask])>1e-12),positive_mean_abs_change=mean(abs(pred[positive_mask]-raw[positive_mask]),na.rm=TRUE),stringsAsFactors=FALSE)
}
calc_imputation_diagnostics <- function(obj,scenario,pattern_set,dropout_strength,dropout_design){
  raw <- as.matrix(get_counts_any(obj,"Spatial")); pred <- as.matrix(get_counts_any(obj,FINAL_ASSAY))
  raw_lib <- colSums(raw); pred_lib <- colSums(pred); lib_ratio <- pred_lib/pmax(raw_lib,1e-12)
  positive <- raw>0
  data.frame(assay=FINAL_ASSAY,method=FINAL_METHOD,scenario=scenario,pattern_set=pattern_set,dropout_strength=as.numeric(dropout_strength),dropout_design=dropout_design,raw_zero_rate=mean(raw==0),final_zero_rate=mean(pred==0),zero_filled_frac=mean(pred[raw==0]>1e-12),positive_mean_abs_change=mean(abs(pred[positive]-raw[positive]),na.rm=TRUE),positive_median_abs_change=median(abs(pred[positive]-raw[positive]),na.rm=TRUE),library_ratio_median=median(lib_ratio,na.rm=TRUE),library_ratio_mad=mad(lib_ratio,constant=1,na.rm=TRUE),stringsAsFactors=FALSE)
}
plot_pattern_recovery <- function(obj,raw_scores,BRIDGE_scores,scenario,out_dir){
  F_true <- obj@misc$simulation$factors_for_counts %||% obj@misc$simulation$factors
  colnames(F_true) <- colnames(raw_scores); md <- obj@meta.data[Cells(obj),,drop=FALSE]; rows <- list()
  for(k in seq_len(ncol(F_true))){
    combined <- c(raw_scores[,k],BRIDGE_scores[,k]); lo <- as.numeric(quantile(combined,0.01,na.rm=TRUE)); hi <- as.numeric(quantile(combined,0.99,na.rm=TRUE))
    if(!is.finite(lo) || !is.finite(hi) || hi<=lo){lo <- min(combined,na.rm=TRUE); hi <- max(combined,na.rm=TRUE)}
    scale_same <- function(x){if(!is.finite(lo) || !is.finite(hi) || hi<=lo) return(rep(0,length(x))); pmin(pmax((x-lo)/(hi-lo),0),1)}
    rows[[paste0("T_",k)]] <- data.frame(panel="Ground truth",factor=colnames(F_true)[k],array_col=md$array_col,array_row=md$array_row,value=F_true[,k])
    rows[[paste0("R_",k)]] <- data.frame(panel="Dropout-observed",factor=colnames(F_true)[k],array_col=md$array_col,array_row=md$array_row,value=scale_same(raw_scores[,k]))
    rows[[paste0("S_",k)]] <- data.frame(panel="BRIDGE",factor=colnames(F_true)[k],array_col=md$array_col,array_row=md$array_row,value=scale_same(BRIDGE_scores[,k]))
  }
  df <- dplyr::bind_rows(rows); df$panel <- factor(df$panel,levels=c("Ground truth","Dropout-observed","BRIDGE"))
  p <- ggplot(df,aes(x=array_col,y=-array_row,fill=value))+geom_tile(width=1,height=1)+coord_equal(expand=FALSE)+facet_grid(panel~factor)+scale_fill_gradientn(colors=c("#f7fbff","#deebf7","#9ecae1","#3182bd","#08306b"),limits=c(0,1))+theme_void(base_size=9)+theme(strip.text=element_text(face="bold",color="#1f2a44"),legend.position="right")+labs(fill="")
  ggsave(file.path(out_dir,paste0("pattern_recovery_",scenario,".pdf")),p,width=8.6,height=6.2)
}

run_one <- function(rds_file){
  scenario <- sub("^seurat_sim_preprocessed_tissue_","",tools::file_path_sans_ext(basename(rds_file)))
  now_msg("Running BRIDGE on scenario: ",scenario)
  obj <- readRDS(rds_file); obj <- check_required_meta(obj,scenario)
  if("in_tissue" %in% colnames(obj@meta.data)) obj <- subset(obj,cells=Cells(obj)[as.integer(obj$in_tissue)==1])
  DefaultAssay(obj) <- "Spatial"
  sim <- obj@misc$simulation
  pattern_set <- sim$pattern_set %||% obj$pattern_set[1] %||% sub("_drop.*$","",scenario)
  dropout_strength <- sim$dropout_strength %||% obj$dropout_strength[1] %||% NA_real_
  dropout_design <- sim$dropout_design %||% "count_dependent_plus_library_plus_quality_field"
  BRIDGE_log <- capture.output({imp_obj <- run_BRIDGE(obj,seed=seed_use)})
  cat(paste(BRIDGE_log,collapse="\n"),"\n")
  saveRDS(imp_obj,file.path(IMPUTED_DIR,paste0("seurat_sim_BRIDGE_",scenario,".rds")))
  factor_genes <- get_factor_genes(imp_obj,n_top=120)
  raw_scores <- calc_factor_scores(get_counts_any(imp_obj,"Spatial"),factor_genes)
  BRIDGE_scores <- calc_factor_scores(get_counts_any(imp_obj,FINAL_ASSAY),factor_genes)
  pattern_metrics <- calc_pattern_metrics(imp_obj,raw_scores,BRIDGE_scores)
  pattern_metrics$scenario <- scenario; pattern_metrics$pattern_set <- pattern_set; pattern_metrics$dropout_strength <- as.numeric(dropout_strength); pattern_metrics$dropout_design <- dropout_design
  dropout_metrics <- dplyr::bind_rows(calc_dropout_recovery(imp_obj,"Raw","Spatial"),calc_dropout_recovery(imp_obj,FINAL_METHOD,FINAL_ASSAY))
  dropout_metrics$scenario <- scenario; dropout_metrics$pattern_set <- pattern_set; dropout_metrics$dropout_strength <- as.numeric(dropout_strength); dropout_metrics$dropout_design <- dropout_design
  diag <- calc_imputation_diagnostics(imp_obj,scenario,pattern_set,dropout_strength,dropout_design)
  trace <- parse_BRIDGE_trace(BRIDGE_log); trace$scenario <- scenario; trace$pattern_set <- pattern_set; trace$dropout_strength <- as.numeric(dropout_strength)
  plot_pattern_recovery(imp_obj,raw_scores,BRIDGE_scores,scenario,FIGURE_DIR)
  list(pattern=pattern_metrics,dropout=dropout_metrics,diagnostics=diag,trace=trace)
}

rds_files <- list.files(INPUT_DIR,pattern="^seurat_sim_preprocessed_tissue_.*\\.rds$",full.names=TRUE)
if(length(rds_files)==0) stop("No preprocessed tissue RDS files found in: ",INPUT_DIR)
if(length(dataset_filter)>0){
  keep <- vapply(rds_files,function(f){scenario <- sub("^seurat_sim_preprocessed_tissue_","",tools::file_path_sans_ext(basename(f))); scenario %in% dataset_filter},logical(1))
  rds_files <- rds_files[keep]
}
if(length(rds_files)==0) stop("BRIDGE_SIM_DATASETS did not match any preprocessed tissue RDS.")

res <- lapply(sort(rds_files),run_one)
pattern_all <- dplyr::bind_rows(lapply(res,`[[`,"pattern"))
dropout_all <- dplyr::bind_rows(lapply(res,`[[`,"dropout"))
diag_all <- dplyr::bind_rows(lapply(res,`[[`,"diagnostics"))
trace_all <- dplyr::bind_rows(lapply(res,`[[`,"trace"))
pattern_summary <- pattern_all %>% group_by(scenario,pattern_set,dropout_strength,method) %>% summarise(factor_cor_mean=mean(factor_cor,na.rm=TRUE),factor_cor_median=median(factor_cor,na.rm=TRUE),factor_RMSE_mean=mean(factor_rmse,na.rm=TRUE),factor_RMSE_median=median(factor_rmse,na.rm=TRUE),factor_RMSE_rawscale_mean=mean(factor_rmse_rawscale,na.rm=TRUE),factor_binary_cor_mean=mean(factor_binary_cor,na.rm=TRUE),factor_binary_RMSE_mean=mean(factor_binary_rmse,na.rm=TRUE),factor_binary_RMSE_rawscale_mean=mean(factor_binary_rmse_rawscale,na.rm=TRUE),.groups="drop")
dropout_summary <- dropout_all %>% group_by(scenario,pattern_set,dropout_strength,method) %>% summarise(dropout_MAE=mean(dropout_MAE,na.rm=TRUE),dropout_RMSE=mean(dropout_RMSE,na.rm=TRUE),dropout_log_RMSE=mean(dropout_log_RMSE,na.rm=TRUE),dropout_log_cor=mean(dropout_log_cor,na.rm=TRUE),all_log_cor=mean(all_log_cor,na.rm=TRUE),all_log_RMSE=mean(all_log_RMSE,na.rm=TRUE),positive_n_changed=mean(positive_n_changed,na.rm=TRUE),positive_mean_abs_change=mean(positive_mean_abs_change,na.rm=TRUE),.groups="drop")
summary_all <- dplyr::left_join(pattern_summary,dropout_summary,by=c("scenario","pattern_set","dropout_strength","method")) %>% group_by(scenario) %>% mutate(factor_cor_delta_vs_raw=factor_cor_mean-factor_cor_mean[method=="Raw"][1],factor_RMSE_delta_vs_raw=factor_RMSE_mean-factor_RMSE_mean[method=="Raw"][1],dropout_RMSE_delta_vs_raw=dropout_RMSE-dropout_RMSE[method=="Raw"][1],dropout_log_RMSE_delta_vs_raw=dropout_log_RMSE-dropout_log_RMSE[method=="Raw"][1],all_log_cor_delta_vs_raw=all_log_cor-all_log_cor[method=="Raw"][1]) %>% ungroup()

write.csv(pattern_all,file.path(TABLE_DIR,"BRIDGE_sim_pattern_metrics_all.csv"),row.names=FALSE)
write.csv(dropout_all,file.path(TABLE_DIR,"BRIDGE_sim_dropout_metrics_all.csv"),row.names=FALSE)
write.csv(summary_all,file.path(TABLE_DIR,"BRIDGE_sim_metrics_all.csv"),row.names=FALSE)
write.csv(summary_all,file.path(TABLE_DIR,"BRIDGE_sim_summary.csv"),row.names=FALSE)
write.csv(diag_all,file.path(TABLE_DIR,"BRIDGE_sim_imputation_diagnostics.csv"),row.names=FALSE)
write.csv(trace_all,file.path(TABLE_DIR,"BRIDGE_sim_trace.csv"),row.names=FALSE)
now_msg("BRIDGE simulation evaluation finished. Output: ",BRIDGE_DIR)
cat("\nSummary metrics:\n")
print(summary_all)
