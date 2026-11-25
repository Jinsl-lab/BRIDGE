#!/usr/bin/env Rscript
# ============================================================================
# 02_preprocess_simulation.R
#
# Preprocess simulated Visium-like spatial transcriptomics datasets generated
# by 01_generate_simulation.R.
#
# Inputs under results/simulation/simulated_raw by default:
#   seurat_sim_dropout_<scenario>.rds
#
# Outputs under results/simulation/preprocessed by default:
#   full/seurat_sim_preprocessed_full_<scenario>.rds
#   tissue/seurat_sim_preprocessed_tissue_<scenario>.rds
#   simulation_preprocess_summary.csv
#
# Design:
#   1. Gene filtering uses only observed Spatial counts from tissue spots.
#      Truth counts, factor labels, loading matrices and dropout masks are not
#      used for filtering.
#   2. Genes are removed if detected in fewer than 2 tissue spots, if they have
#      zero or near-zero variance in tissue Spatial counts, or if they are
#      mitochondrial genes by name.
#   3. By default, all dropout levels belonging to the same pattern set use the
#      intersection of eligible genes, ensuring identical features within each
#      pattern set.
#   4. Tissue-only RDS files are the common Raw inputs for BRIDGE, SAVER, SPCS and
#      DCA. Full RDS files retain background spots for SpotClean.
# ============================================================================

rm(list=ls()); gc(); options(stringsAsFactors=FALSE)
required_pkgs <- c("Seurat","SeuratObject","Matrix")
for(pkg in required_pkgs){if(!requireNamespace(pkg,quietly=TRUE)) stop("Missing required R package: ",pkg)}
suppressPackageStartupMessages({library(Seurat); library(SeuratObject); library(Matrix)})

get_script_dir <- function(){
  cmd <- commandArgs(FALSE); hit <- grep("^--file=",cmd,value=TRUE)
  if(length(hit)>0) return(dirname(normalizePath(sub("^--file=","",hit[1]),winslash="/",mustWork=FALSE)))
  getwd()
}
SCRIPT_DIR <- get_script_dir()
ROOT_DIR <- Sys.getenv("BRIDGE_SIM_ROOT",normalizePath(file.path(SCRIPT_DIR,"../../results/simulation"),mustWork=FALSE))
RAW_DIR <- Sys.getenv("BRIDGE_SIM_RAW_DIR",file.path(ROOT_DIR,"simulated_raw"))
OUT_DIR <- Sys.getenv("BRIDGE_SIM_PREPROCESS_DIR",file.path(ROOT_DIR,"preprocessed"))
FULL_DIR <- file.path(OUT_DIR,"full")
TISSUE_DIR <- file.path(OUT_DIR,"tissue")
SUMMARY_FILE <- file.path(OUT_DIR,"simulation_preprocess_summary.csv")

clean_preprocess <- identical(toupper(Sys.getenv("BRIDGE_SIM_CLEAN_PREPROCESS","TRUE")),"TRUE")
if(clean_preprocess){unlink(FULL_DIR,recursive=TRUE,force=TRUE); unlink(TISSUE_DIR,recursive=TRUE,force=TRUE); unlink(SUMMARY_FILE,force=TRUE)}
dir.create(FULL_DIR,recursive=TRUE,showWarnings=FALSE)
dir.create(TISSUE_DIR,recursive=TRUE,showWarnings=FALSE)

min_gene_nonzero_spots <- as.integer(Sys.getenv("BRIDGE_SIM_MIN_GENE_NONZERO_SPOTS","2"))
gene_variance_tolerance <- as.numeric(Sys.getenv("BRIDGE_SIM_GENE_VAR_TOL","1e-12"))
common_genes_within_pattern <- identical(toupper(Sys.getenv("BRIDGE_SIM_COMMON_GENES_WITHIN_PATTERN","TRUE")),"TRUE")
min_tissue_total_quantile <- as.numeric(Sys.getenv("BRIDGE_SIM_MIN_SPOT_TOTAL_QUANTILE","0"))
min_spot_nfeature <- as.integer(Sys.getenv("BRIDGE_SIM_MIN_SPOT_NFEATURE","1"))
if(!is.finite(min_gene_nonzero_spots) || min_gene_nonzero_spots<2) min_gene_nonzero_spots <- 2L
if(!is.finite(gene_variance_tolerance) || gene_variance_tolerance<0) gene_variance_tolerance <- 1e-12
if(!is.finite(min_tissue_total_quantile) || min_tissue_total_quantile<0 || min_tissue_total_quantile>0.5) min_tissue_total_quantile <- 0
if(!is.finite(min_spot_nfeature) || min_spot_nfeature<1) min_spot_nfeature <- 1L

now_msg <- function(...){cat(format(Sys.time(),"[%Y-%m-%d %H:%M:%S] "),...,"\n",sep="")}
`%||%` <- function(a,b){if(!is.null(a) && length(a)>0 && !all(is.na(a))) a else b}
get_counts_any <- function(obj,assay="Spatial"){
  tryCatch(SeuratObject::GetAssayData(obj,assay=assay,layer="counts"),error=function(e) SeuratObject::GetAssayData(obj,assay=assay,slot="counts"))
}
as_in_tissue_integer <- function(x){
  if(is.factor(x)) x <- as.character(x)
  x <- suppressWarnings(as.integer(x))
  if(any(!x %in% c(0L,1L))) stop("in_tissue must contain only 0 and 1.")
  x
}
ensure_coord_cols <- function(obj){
  md <- obj@meta.data
  if(!all(c("array_row","array_col") %in% colnames(md))) stop("Simulated object must contain array_row and array_col.")
  obj$array_row <- as.numeric(md$array_row); obj$array_col <- as.numeric(md$array_col)
  obj$pxl_row <- if("pxl_row" %in% colnames(obj@meta.data)) as.numeric(obj$pxl_row) else obj$array_row
  obj$pxl_col <- if("pxl_col" %in% colnames(obj@meta.data)) as.numeric(obj$pxl_col) else obj$array_col
  obj
}
extract_scenario <- function(rds_file){sub("^seurat_sim_dropout_","",tools::file_path_sans_ext(basename(rds_file)))}
extract_pattern_set <- function(obj,scenario){
  if("pattern_set" %in% colnames(obj@meta.data)){
    value <- unique(as.character(obj$pattern_set)); value <- value[!is.na(value) & nzchar(value)]
    if(length(value)>0) return(value[1])
  }
  value <- obj@misc$simulation$pattern_set %||% NULL
  if(!is.null(value) && length(value)>0 && nzchar(as.character(value[1]))) return(as.character(value[1]))
  sub("_drop.*$","",scenario)
}
extract_dropout_strength <- function(obj){
  if("dropout_strength" %in% colnames(obj@meta.data)){
    value <- unique(as.numeric(obj$dropout_strength)); value <- value[is.finite(value)]
    if(length(value)>0) return(value[1])
  }
  as.numeric((obj@misc$simulation$dropout_strength %||% NA_real_)[1])
}
extract_dropout_label <- function(obj){
  if("dropout_label" %in% colnames(obj@meta.data)){
    value <- unique(as.character(obj$dropout_label)); value <- value[!is.na(value) & nzchar(value)]
    if(length(value)>0) return(value[1])
  }
  as.character((obj@misc$simulation$dropout_label %||% NA_character_)[1])
}
add_qc_fields <- function(obj){
  counts <- get_counts_any(obj,"Spatial"); in_tissue <- as_in_tissue_integer(obj$in_tissue)
  obj$raw_total_counts <- as.numeric(Matrix::colSums(counts)); obj$raw_n_features <- as.numeric(Matrix::colSums(counts>0))
  tissue_mean <- mean(obj$raw_total_counts[in_tissue==1L],na.rm=TRUE); if(!is.finite(tissue_mean) || tissue_mean<=0) tissue_mean <- 1
  sf <- obj$raw_total_counts/tissue_mean; sf[!is.finite(sf) | sf<=0] <- 1; obj$size_factor <- sf
  obj
}

evaluate_gene_filter <- function(obj,min_nonzero_spots=2L,var_tol=1e-12){
  counts <- get_counts_any(obj,"Spatial"); in_tissue <- as_in_tissue_integer(obj$in_tissue); tissue_cells <- Cells(obj)[in_tissue==1L]
  if(length(tissue_cells)<20) stop("Too few tissue spots: ",length(tissue_cells))
  tissue_counts <- counts[,tissue_cells,drop=FALSE]; n_tissue <- ncol(tissue_counts)
  n_nonzero <- Matrix::rowSums(tissue_counts>0); sum_x <- Matrix::rowSums(tissue_counts); sum_x2 <- Matrix::rowSums(tissue_counts^2)
  gene_var <- (sum_x2-(sum_x^2)/n_tissue)/max(n_tissue-1,1); gene_var[gene_var<0 & gene_var>-1e-10] <- 0
  mitochondrial_flag <- grepl("^mt-|^Mt-|^MT-",rownames(tissue_counts))
  keep_flag <- n_nonzero>=min_nonzero_spots & is.finite(gene_var) & gene_var>var_tol & !mitochondrial_flag
  keep_genes <- rownames(tissue_counts)[keep_flag]
  if(length(keep_genes)<100) stop("Too few genes after filtering: ",length(keep_genes))
  diagnostics <- data.frame(original_n_genes=nrow(tissue_counts),all_zero_genes=sum(n_nonzero==0),genes_detected_in_one_spot=sum(n_nonzero==1),genes_below_min_nonzero_spots=sum(n_nonzero<min_nonzero_spots),zero_or_near_zero_variance_genes=sum(!is.finite(gene_var) | gene_var<=var_tol),mitochondrial_genes=sum(mitochondrial_flag),eligible_n_genes=length(keep_genes),min_nonzero_spots=min_nonzero_spots,variance_tolerance=var_tol,stringsAsFactors=FALSE)
  list(genes=keep_genes,diagnostics=diagnostics)
}
filter_tissue_spots <- function(obj){
  counts <- get_counts_any(obj,"Spatial"); in_tissue <- as_in_tissue_integer(obj$in_tissue); tissue_cells <- Cells(obj)[in_tissue==1L]
  tissue_counts <- counts[,tissue_cells,drop=FALSE]; tissue_total <- Matrix::colSums(tissue_counts); tissue_nfeature <- Matrix::colSums(tissue_counts>0)
  min_total <- as.numeric(quantile(tissue_total,min_tissue_total_quantile,na.rm=TRUE,names=FALSE))
  keep <- tissue_cells[tissue_total>=min_total & tissue_nfeature>=min_spot_nfeature]
  if(length(keep)<50) stop("Too few tissue spots after filtering: ",length(keep))
  list(cells=keep,min_total=min_total,removed_n_spots=length(tissue_cells)-length(keep))
}

rds_files <- list.files(RAW_DIR,pattern="^seurat_sim_dropout_.*\\.rds$",full.names=TRUE)
if(length(rds_files)==0) stop("No simulated RDS files found in: ",RAW_DIR)
rds_files <- sort(rds_files)

file_info_rows <- list(); eligible_genes_by_scenario <- list(); gene_diagnostics_by_scenario <- list()
for(i in seq_along(rds_files)){
  rds_file <- rds_files[i]; scenario <- extract_scenario(rds_file); now_msg("Inspecting genes for scenario: ",scenario)
  obj <- readRDS(rds_file)
  if(!inherits(obj,"Seurat")) stop("Input is not a Seurat object: ",rds_file)
  obj <- ensure_coord_cols(obj); DefaultAssay(obj) <- "Spatial"
  if(!("Truth" %in% names(obj@assays))) stop("Missing Truth assay in: ",rds_file)
  if(!("in_tissue" %in% colnames(obj@meta.data))) stop("Missing in_tissue column in: ",rds_file)
  pattern_set <- extract_pattern_set(obj,scenario)
  gene_filter <- evaluate_gene_filter(obj=obj,min_nonzero_spots=min_gene_nonzero_spots,var_tol=gene_variance_tolerance)
  eligible_genes_by_scenario[[scenario]] <- gene_filter$genes
  gene_diagnostics_by_scenario[[scenario]] <- gene_filter$diagnostics
  file_info_rows[[scenario]] <- data.frame(scenario=scenario,pattern_set=pattern_set,rds_file=rds_file,eligible_n_genes=length(gene_filter$genes),stringsAsFactors=FALSE)
  rm(obj,gene_filter); gc()
}
file_info <- do.call(rbind,file_info_rows); rownames(file_info) <- NULL

final_genes_by_pattern <- list()
for(pattern_set in unique(file_info$pattern_set)){
  scenarios <- file_info$scenario[file_info$pattern_set==pattern_set]
  scenario_gene_lists <- unname(eligible_genes_by_scenario[scenarios])
  common_genes <- if(common_genes_within_pattern) Reduce(intersect,scenario_gene_lists) else NULL
  if(common_genes_within_pattern && length(common_genes)<100) stop("Too few common genes for pattern_set ",pattern_set,": ",length(common_genes))
  final_genes_by_pattern[[pattern_set]] <- common_genes
  if(common_genes_within_pattern) now_msg("Common gene set for ",pattern_set,": ",length(common_genes)," genes across ",length(scenarios)," dropout scenarios.")
}

process_one <- function(info_row){
  scenario <- as.character(info_row$scenario); pattern_set <- as.character(info_row$pattern_set); rds_file <- as.character(info_row$rds_file)
  now_msg("Preprocessing scenario: ",scenario)
  obj <- readRDS(rds_file); obj <- ensure_coord_cols(obj); DefaultAssay(obj) <- "Spatial"
  if(!("Truth" %in% names(obj@assays))) stop("Missing Truth assay in: ",rds_file)
  if(!("in_tissue" %in% colnames(obj@meta.data))) stop("Missing in_tissue column in: ",rds_file)
  raw_n_spots <- ncol(obj); raw_n_genes <- nrow(obj)
  scenario_genes <- eligible_genes_by_scenario[[scenario]]
  keep_genes <- if(common_genes_within_pattern) final_genes_by_pattern[[pattern_set]] else scenario_genes
  if(length(keep_genes)<100) stop("Too few genes selected for scenario ",scenario,": ",length(keep_genes))
  gene_diag <- gene_diagnostics_by_scenario[[scenario]]
  cat("Gene filtering: scenario eligible = ",length(scenario_genes),"; final retained = ",length(keep_genes)," of ",raw_n_genes," genes.\n",sep="")
  full_obj <- subset(obj,features=keep_genes); full_obj <- add_qc_fields(full_obj); DefaultAssay(full_obj) <- "Spatial"
  full_obj <- NormalizeData(full_obj,assay="Spatial",verbose=FALSE)
  spot_filter <- filter_tissue_spots(full_obj)
  tissue_obj <- subset(full_obj,cells=spot_filter$cells); tissue_obj <- add_qc_fields(tissue_obj); DefaultAssay(tissue_obj) <- "Spatial"
  tissue_obj <- NormalizeData(tissue_obj,assay="Spatial",verbose=FALSE)
  preprocessing_info <- list(pattern_set=pattern_set,common_genes_within_pattern=common_genes_within_pattern,min_gene_nonzero_spots=min_gene_nonzero_spots,gene_variance_tolerance=gene_variance_tolerance,scenario_eligible_n_genes=length(scenario_genes),final_retained_n_genes=length(keep_genes),min_tissue_total_quantile=min_tissue_total_quantile,min_spot_nfeature=min_spot_nfeature)
  full_obj@misc$preprocessing <- preprocessing_info; tissue_obj@misc$preprocessing <- preprocessing_info
  full_out <- file.path(FULL_DIR,paste0("seurat_sim_preprocessed_full_",scenario,".rds"))
  tissue_out <- file.path(TISSUE_DIR,paste0("seurat_sim_preprocessed_tissue_",scenario,".rds"))
  saveRDS(full_obj,full_out); saveRDS(tissue_obj,tissue_out)
  counts_tissue <- get_counts_any(tissue_obj,"Spatial"); truth_tissue <- get_counts_any(tissue_obj,"Truth"); in_tissue_full <- as_in_tissue_integer(full_obj$in_tissue)
  dominant_factor_count <- if("ground_truth" %in% colnames(tissue_obj@meta.data)) length(unique(as.character(tissue_obj$ground_truth))) else NA_integer_
  data.frame(scenario=scenario,pattern_set=pattern_set,dropout_strength=extract_dropout_strength(tissue_obj),dropout_label=extract_dropout_label(tissue_obj),raw_n_spots=raw_n_spots,raw_n_genes=raw_n_genes,scenario_eligible_n_genes=length(scenario_genes),final_retained_n_genes=length(keep_genes),genes_removed_by_pattern_intersection=length(scenario_genes)-length(keep_genes),full_n_spots=ncol(full_obj),tissue_n_spots=ncol(tissue_obj),background_n_spots=sum(in_tissue_full==0L),removed_tissue_spots=spot_filter$removed_n_spots,n_dominant_factor_labels=dominant_factor_count,all_zero_genes=gene_diag$all_zero_genes,genes_detected_in_one_spot=gene_diag$genes_detected_in_one_spot,genes_below_min_nonzero_spots=gene_diag$genes_below_min_nonzero_spots,zero_or_near_zero_variance_genes=gene_diag$zero_or_near_zero_variance_genes,mitochondrial_genes=gene_diag$mitochondrial_genes,min_gene_nonzero_spots=gene_diag$min_nonzero_spots,gene_variance_tolerance=gene_diag$variance_tolerance,common_genes_within_pattern=common_genes_within_pattern,min_tissue_total_quantile=min_tissue_total_quantile,min_tissue_total=spot_filter$min_total,min_spot_nfeature=min_spot_nfeature,observed_zero_rate_tissue=mean(counts_tissue==0),truth_zero_rate_tissue=mean(truth_tissue==0),full_rds=file.path("preprocessed","full",basename(full_out)),tissue_rds=file.path("preprocessed","tissue",basename(tissue_out)),stringsAsFactors=FALSE)
}

summary_rows <- lapply(seq_len(nrow(file_info)),function(i) process_one(file_info[i,,drop=FALSE]))
summary_df <- do.call(rbind,summary_rows); rownames(summary_df) <- NULL
write.csv(summary_df,SUMMARY_FILE,row.names=FALSE)
now_msg("Preprocessing finished. Output: ",OUT_DIR)
cat("\nPreprocessing summary:\n")
print(summary_df)
