#!/usr/bin/env Rscript
# ============================================================================
# 01_generate_simulation.R
#
# Generate Visium-like simulated spatial transcriptomics datasets for BRIDGE.
# The default design produces 28 scenarios: 4 pattern sets x 7 dropout levels.
# Each pattern set contains 4 latent spatial factors, giving 16 spatial patterns.
# A fixed clean truth is generated once per pattern set, and all dropout levels
# are applied to that same truth using a shared dropout random field.
#
# Outputs under results/simulation/simulated_raw by default:
#   seurat_sim_dropout_<scenario>.rds
#   simulation_design_summary.csv
#   simulation_truth_preview.pdf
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
RAW_DIR <- file.path(ROOT_DIR,"simulated_raw")
dir.create(RAW_DIR,recursive=TRUE,showWarnings=FALSE)

safe_unlink <- function(path){if(length(path)==0) return(invisible(NULL)); suppressWarnings(try(unlink(path,recursive=TRUE,force=TRUE),silent=TRUE)); invisible(NULL)}
clean_raw <- identical(toupper(Sys.getenv("BRIDGE_SIM_CLEAN_RAW","TRUE")),"TRUE")
if(clean_raw){
  safe_unlink(list.files(RAW_DIR,pattern="^seurat_sim_dropout_.*\\.rds$",full.names=TRUE))
  safe_unlink(file.path(RAW_DIR,"simulation_design_summary.csv"))
  safe_unlink(file.path(RAW_DIR,"simulation_truth_preview.pdf"))
}

seed_use <- as.integer(Sys.getenv("BRIDGE_SIM_SEED","123")); if(!is.finite(seed_use)) seed_use <- 123L; set.seed(seed_use)
tissue_n_row <- as.integer(Sys.getenv("BRIDGE_SIM_TISSUE_N_ROW","30"))
tissue_n_col <- as.integer(Sys.getenv("BRIDGE_SIM_TISSUE_N_COL","30"))
border_width <- as.integer(Sys.getenv("BRIDGE_SIM_BACKGROUND_BORDER","3"))
n_gene <- as.integer(Sys.getenv("BRIDGE_SIM_N_GENE","5000"))
n_factor <- 4L
if(!is.finite(tissue_n_row) || tissue_n_row<10) tissue_n_row <- 30L
if(!is.finite(tissue_n_col) || tissue_n_col<10) tissue_n_col <- 30L
if(!is.finite(border_width) || border_width<1) border_width <- 3L
if(!is.finite(n_gene) || n_gene<1000) n_gene <- 5000L

pattern_sets <- c("shape_set1","shape_set2","shape_set3","shape_set4")
dropout_grid <- as.numeric(strsplit(Sys.getenv("BRIDGE_SIM_DROPOUT_GRID","0.3,0.4,0.5,0.6,0.7,0.8,0.9"),",")[[1]])
dropout_grid <- sort(unique(dropout_grid[is.finite(dropout_grid) & dropout_grid>=0 & dropout_grid<=1]))
if(length(dropout_grid)==0) dropout_grid <- c(0.3,0.4,0.5,0.6,0.7,0.8,0.9)

target_library_mean <- as.numeric(Sys.getenv("BRIDGE_SIM_TARGET_LIBRARY_MEAN","4500"))
target_library_cv <- as.numeric(Sys.getenv("BRIDGE_SIM_TARGET_LIBRARY_CV","0.5"))
dropout_count_decay <- as.numeric(Sys.getenv("BRIDGE_SIM_DROPOUT_COUNT_DECAY","1.2"))
dropout_library_weight <- as.numeric(Sys.getenv("BRIDGE_SIM_DROPOUT_LIBRARY_WEIGHT","0.2"))
dropout_quality_weight <- as.numeric(Sys.getenv("BRIDGE_SIM_DROPOUT_QUALITY_WEIGHT","1.2"))
marker_like_per_factor <- as.integer(Sys.getenv("BRIDGE_SIM_MARKER_LIKE_PER_FACTOR","100"))
broad_spatial_genes <- as.integer(Sys.getenv("BRIDGE_SIM_BROAD_SPATIAL_GENES","1000"))
truth_background_min <- as.numeric(Sys.getenv("BRIDGE_SIM_TRUTH_BACKGROUND_MIN","0.03"))
truth_background_max <- as.numeric(Sys.getenv("BRIDGE_SIM_TRUTH_BACKGROUND_MAX","0.12"))
if(!is.finite(target_library_mean) || target_library_mean<=0) target_library_mean <- 4500
if(!is.finite(target_library_cv) || target_library_cv<=0) target_library_cv <- 0.5
if(!is.finite(dropout_count_decay) || dropout_count_decay<=0) dropout_count_decay <- 1.2
if(!is.finite(dropout_library_weight) || dropout_library_weight<0) dropout_library_weight <- 0.2
if(!is.finite(dropout_quality_weight) || dropout_quality_weight<0) dropout_quality_weight <- 1.2
if(!is.finite(marker_like_per_factor) || marker_like_per_factor<0) marker_like_per_factor <- 100L
if(!is.finite(broad_spatial_genes) || broad_spatial_genes<0) broad_spatial_genes <- 1000L
if(!is.finite(truth_background_min) || truth_background_min<0) truth_background_min <- 0.03
if(!is.finite(truth_background_max) || truth_background_max<=truth_background_min) truth_background_max <- 0.12

scenario_table <- expand.grid(pattern_set=pattern_sets,dropout_strength=dropout_grid,stringsAsFactors=FALSE)
scenario_table$q <- n_factor
scenario_table$dropout_label <- paste0("drop",gsub("\\.","p",sprintf("%.1f",scenario_table$dropout_strength)))
scenario_table$scenario <- paste0(scenario_table$pattern_set,"_",scenario_table$dropout_label)
scenario_table$truth_id <- paste0(scenario_table$pattern_set,"_truth_seed",seed_use)
cat("Simulation design:",length(pattern_sets),"pattern sets x",length(dropout_grid),"dropout levels =",nrow(scenario_table),"scenarios;",length(pattern_sets)*n_factor,"spatial patterns\n")

now_msg <- function(...){cat(format(Sys.time(),"[%Y-%m-%d %H:%M:%S] "),...,"\n",sep="")}
create_assay_compat <- function(count_mat){
  if("CreateAssay5Object" %in% getNamespaceExports("SeuratObject")) SeuratObject::CreateAssay5Object(counts=count_mat) else SeuratObject::CreateAssayObject(counts=count_mat)
}

make_visium_grid <- function(tissue_n_row=30,tissue_n_col=30,border_width=3){
  full_n_row <- tissue_n_row+2*border_width; full_n_col <- tissue_n_col+2*border_width
  grid <- expand.grid(array_row=seq_len(full_n_row),array_col=seq_len(full_n_col))
  grid$barcode <- sprintf("SIM_%02d_%02d",grid$array_row,grid$array_col)
  grid$in_tissue <- as.integer(grid$array_row>border_width & grid$array_row<=border_width+tissue_n_row & grid$array_col>border_width & grid$array_col<=border_width+tissue_n_col)
  grid$tissue_row <- grid$array_row-border_width; grid$tissue_col <- grid$array_col-border_width
  grid$x_norm <- (grid$tissue_col-(tissue_n_col+1)/2)/((tissue_n_col-1)/2)
  grid$y_norm <- (grid$tissue_row-(tissue_n_row+1)/2)/((tissue_n_row-1)/2)
  grid$x_norm[grid$in_tissue==0] <- (grid$array_col[grid$in_tissue==0]-(full_n_col+1)/2)/((tissue_n_col-1)/2)
  grid$y_norm[grid$in_tissue==0] <- (grid$array_row[grid$in_tissue==0]-(full_n_row+1)/2)/((tissue_n_row-1)/2)
  grid$pxl_col <- 120+grid$array_col*55+ifelse(grid$array_row%%2==0,14,0)
  grid$pxl_row <- 120+grid$array_row*48
  rownames(grid) <- grid$barcode
  grid
}
blank_shape <- function(){matrix(0,nrow=tissue_n_row,ncol=tissue_n_col)}
put_rect <- function(M,r1,r2,c1,c2,value=1){r1 <- max(1,r1); r2 <- min(nrow(M),r2); c1 <- max(1,c1); c2 <- min(ncol(M),c2); M[r1:r2,c1:c2] <- value; M}
shape_cross <- function(cx=9,cy=9,arm=5,thick=2){M <- blank_shape(); M <- put_rect(M,cy-thick,cy+thick,cx-arm,cx+arm); M <- put_rect(M,cy-arm,cy+arm,cx-thick,cx+thick); M}
shape_hollow_square <- function(r1=5,r2=16,c1=18,c2=29,thick=3){M <- blank_shape(); M <- put_rect(M,r1,r1+thick-1,c1,c2); M <- put_rect(M,r2-thick+1,r2,c1,c2); M <- put_rect(M,r1,r2,c1,c1+thick-1); M <- put_rect(M,r1,r2,c2-thick+1,c2); M}
shape_L <- function(r1=17,r2=29,c1=5,c2=16,thick=4){M <- blank_shape(); M <- put_rect(M,r1,r2,c1,c1+thick-1); M <- put_rect(M,r2-thick+1,r2,c1,c2); M}
shape_T <- function(r1=17,r2=29,c1=18,c2=29,thick=4){M <- blank_shape(); mid <- round((c1+c2)/2); M <- put_rect(M,r1,r1+thick-1,c1,c2); M <- put_rect(M,r1,r2,mid-1,mid+2); M}
shape_Q <- function(r1=5,r2=17,c1=5,c2=17,thick=3){M <- shape_hollow_square(r1,r2,c1,c2,thick); M <- put_rect(M,r2-1,r2+5,c2-1,c2+3); M}
shape_diagonal_step <- function(){M <- blank_shape(); for(s in c(5,10,15,20)) M <- put_rect(M,s,s+4,s,s+7); M}
shape_small_squares <- function(){M <- blank_shape(); centers <- rbind(c(7,7),c(7,23),c(16,15),c(24,7),c(24,23)); for(i in seq_len(nrow(centers))) M <- put_rect(M,centers[i,1]-2,centers[i,1]+2,centers[i,2]-2,centers[i,2]+2); M}
shape_ring <- function(cx=15.5,cy=15.5,r_outer=11,r_inner=6){rr <- row(blank_shape()); cc <- col(blank_shape()); d <- sqrt((rr-cy)^2+(cc-cx)^2); ifelse(d<=r_outer & d>=r_inner,1,0)}
shape_band <- function(type="vertical"){M <- blank_shape(); if(type=="vertical") M <- put_rect(M,1,tissue_n_row,12,18) else if(type=="horizontal") M <- put_rect(M,12,18,1,tissue_n_col) else {rr <- row(M); cc <- col(M); M[abs(rr-cc)<=3] <- 1}; M}
shape_corner_block <- function(corner="tl"){M <- blank_shape(); if(corner=="tl") M <- put_rect(M,3,13,3,13); if(corner=="tr") M <- put_rect(M,3,13,18,28); if(corner=="bl") M <- put_rect(M,18,28,3,13); if(corner=="br") M <- put_rect(M,18,28,18,28); M}
blur_matrix <- function(M,passes=1){
  out <- M
  for(p in seq_len(passes)){
    pad <- matrix(0,nrow=nrow(out)+2,ncol=ncol(out)+2); pad[2:(nrow(out)+1),2:(ncol(out)+1)] <- out
    nxt <- matrix(0,nrow=nrow(out),ncol=ncol(out))
    for(dr in 0:2) for(dc in 0:2) nxt <- nxt+pad[(1+dr):(nrow(out)+dr),(1+dc):(ncol(out)+dc)]
    out <- nxt/9
  }
  out
}
scale01_matrix <- function(M){rng <- range(M,finite=TRUE); if(!is.finite(rng[1]) || !is.finite(rng[2]) || rng[2]<=rng[1]) return(matrix(0,nrow=nrow(M),ncol=ncol(M))); (M-rng[1])/(rng[2]-rng[1])}
make_background_field <- function(k){rr <- row(blank_shape()); cc <- col(blank_shape()); cx <- c(8,23,16,10)[k]; cy <- c(9,8,22,24)[k]; sx <- c(10,8,11,9)[k]; sy <- c(8,10,9,11)[k]; bump <- exp(-0.5*(((cc-cx)/sx)^2+((rr-cy)/sy)^2)); grad <- scale01_matrix(0.6*cc/ncol(rr)+0.4*rr/nrow(rr)); scale01_matrix(0.7*bump+0.3*grad)}
make_continuous_factor_map <- function(binary_map,k){edge <- blur_matrix(binary_map,passes=1); halo <- blur_matrix(binary_map,passes=2); background <- truth_background_min+(truth_background_max-truth_background_min)*make_background_field(k); cont <- background+0.85*edge+0.05*halo; cont <- pmin(cont,1); cont <- cont/max(cont,na.rm=TRUE); cont[!is.finite(cont)] <- 0; cont}
make_pattern_maps <- function(pattern_set){
  if(pattern_set=="shape_set1") list(Cross=shape_cross(),HollowSquare=shape_hollow_square(),LShape=shape_L(),TShape=shape_T())
  else if(pattern_set=="shape_set2") list(QShape=shape_Q(),DiagonalStep=shape_diagonal_step(),SmallSquares=shape_small_squares(),TopRightBlock=shape_corner_block("tr"))
  else if(pattern_set=="shape_set3") list(Ring=shape_ring(),VerticalBand=shape_band("vertical"),HorizontalBand=shape_band("horizontal"),DiagonalBand=shape_band("diagonal"))
  else if(pattern_set=="shape_set4") list(ShiftedCross=shape_cross(cx=22,cy=9,arm=5,thick=2),BottomQ=shape_Q(r1=15,r2=27,c1=4,c2=16,thick=3),MultiIsland=shape_small_squares(),LeftT=shape_T(r1=8,r2=22,c1=3,c2=15,thick=4))
  else stop("Unknown pattern_set: ",pattern_set)
}
make_spatial_factors <- function(grid,pattern_set){
  maps <- make_pattern_maps(pattern_set); factor_names <- names(maps)
  F_binary <- matrix(0,nrow=nrow(grid),ncol=length(maps)); F_signal <- F_binary
  colnames(F_binary) <- factor_names; colnames(F_signal) <- factor_names; tissue_idx <- which(grid$in_tissue==1)
  for(k in seq_along(maps)){
    F_binary[tissue_idx,k] <- as.vector(t(maps[[k]]))
    F_signal[tissue_idx,k] <- as.vector(t(make_continuous_factor_map(maps[[k]],k)))
  }
  domain <- rep(0L,nrow(grid)); domain[tissue_idx] <- max.col(F_signal[tissue_idx,,drop=FALSE],ties.method="first")
  list(factors=F_signal,factors_for_counts=F_signal,factors_binary=F_binary,domain=domain,factor_names=factor_names)
}

simulate_truth_counts <- function(grid,spatial_factor_signal,n_gene){
  tissue_idx <- which(grid$in_tissue==1); n_tissue <- length(tissue_idx); genes <- paste0("Gene",seq_len(n_gene))
  base <- rgamma(n_gene,shape=1.2,rate=8.0); base <- pmax(base,0.004)
  W <- matrix(rgamma(n_gene*n_factor,shape=0.35,rate=8.0),nrow=n_gene,ncol=n_factor,dimnames=list(genes,colnames(spatial_factor_signal)))
  gene_type <- rep("weak_shared",n_gene); primary_factor <- rep(NA_integer_,n_gene)
  marker_n <- min(marker_like_per_factor*n_factor,n_gene); marker_idx <- sample(seq_len(n_gene),marker_n); marker_factor <- rep(seq_len(n_factor),length.out=marker_n)
  for(i in seq_along(marker_idx)){g <- marker_idx[i]; k <- marker_factor[i]; W[g,] <- runif(n_factor,0.01,0.10); W[g,k] <- runif(1,0.45,0.95); gene_type[g] <- "moderate_factor_marker"; primary_factor[g] <- k}
  remaining <- setdiff(seq_len(n_gene),marker_idx); broad_n <- min(broad_spatial_genes,length(remaining)); broad_idx <- sample(remaining,broad_n)
  for(g in broad_idx){kk <- sample(seq_len(n_factor),sample(1:2,1)); W[g,kk] <- W[g,kk]+runif(length(kk),0.15,0.45); gene_type[g] <- "broad_spatial"; primary_factor[g] <- kk[1]}
  rare_idx <- sample(setdiff(seq_len(n_gene),c(marker_idx,broad_idx)),min(700,n_gene)); base[rare_idx] <- base[rare_idx]*runif(length(rare_idx),0.05,0.25); gene_type[rare_idx] <- "rare_low_count"
  F_tissue <- spatial_factor_signal[tissue_idx,,drop=FALSE]; profile_sg <- F_tissue %*% t(W); profile_sg <- sweep(profile_sg,2,base,"+"); profile_sg[profile_sg<1e-8] <- 1e-8
  lib_log_sd <- sqrt(log(target_library_cv^2+1)); lib_log_mean <- log(target_library_mean)-0.5*lib_log_sd^2
  tissue_lib <- round(rlnorm(n_tissue,meanlog=lib_log_mean,sdlog=lib_log_sd)); tissue_lib <- pmax(tissue_lib,500)
  profile_sg <- sweep(profile_sg,1,rowSums(profile_sg),"/"); mu_sg <- sweep(profile_sg,1,tissue_lib,"*")
  theta <- runif(n_gene,4,14)
  tissue_counts_sg <- matrix(rnbinom(length(mu_sg),size=rep(theta,times=n_tissue),mu=as.vector(t(mu_sg))),nrow=n_tissue,ncol=n_gene,byrow=TRUE)
  truth <- matrix(0L,nrow=n_gene,ncol=nrow(grid),dimnames=list(genes,grid$barcode)); truth[,tissue_idx] <- t(tissue_counts_sg)
  bg_idx <- which(grid$in_tissue==0)
  if(length(bg_idx)>0){ambient <- rowMeans(truth[,tissue_idx,drop=FALSE]); ambient <- ambient/sum(ambient); for(j in bg_idx){bg_lib <- sample(20:220,1); truth[,j] <- as.integer(rmultinom(1,size=bg_lib,prob=pmax(ambient,1e-12)))}}
  gene_metadata <- data.frame(gene=genes,gene_type=gene_type,primary_factor=primary_factor,base_expression=base,theta=theta,stringsAsFactors=FALSE)
  list(counts=truth,gene_metadata=gene_metadata,loading=W,tissue_library=tissue_lib)
}

gaussian2d <- function(x,y,cx,cy,sx,sy){exp(-0.5*(((x-cx)/sx)^2+((y-cy)/sy)^2))}
make_structured_dropout_field <- function(grid,tissue_idx){
  x <- grid$x_norm[tissue_idx]; y <- grid$y_norm[tissue_idx]
  field <- 0.45*gaussian2d(x,y,-0.55,0.45,0.42,0.34)+0.35*gaussian2d(x,y,0.35,-0.30,0.38,0.42)+0.20*((x+y+2)/4)
  field <- field+runif(length(field),0,0.05)
  if(max(field)>min(field)) (field-min(field))/(max(field)-min(field)) else rep(0,length(field))
}
create_dropout_reference <- function(truth,grid){
  tissue_idx <- which(grid$in_tissue==1); tissue_counts <- truth[,tissue_idx,drop=FALSE]
  lib <- Matrix::colSums(Matrix::Matrix(tissue_counts,sparse=TRUE))
  quality_field <- make_structured_dropout_field(grid,tissue_idx)
  low_lib_risk <- (median(lib)/pmax(lib,1))^dropout_library_weight
  quality_risk <- 0.7+dropout_quality_weight*quality_field
  spot_risk <- low_lib_risk*quality_risk; spot_risk <- spot_risk/mean(spot_risk)
  signal <- exp(-log1p(tissue_counts)/dropout_count_decay); signal <- sweep(signal,2,spot_risk,"*")
  drop_uniform <- matrix(runif(length(tissue_counts)),nrow=nrow(tissue_counts),ncol=ncol(tissue_counts))
  list(tissue_idx=tissue_idx,quality_field=quality_field,normalized_signal=signal,drop_uniform=drop_uniform)
}
apply_dropout <- function(truth,grid,dropout_strength=0.4,dropout_reference=NULL){
  observed <- truth; tissue_idx <- which(grid$in_tissue==1); tissue_counts <- truth[,tissue_idx,drop=FALSE]
  if(is.null(dropout_reference)) dropout_reference <- create_dropout_reference(truth,grid)
  quality_field <- dropout_reference$quality_field; signal <- dropout_reference$normalized_signal; drop_uniform <- dropout_reference$drop_uniform
  positive <- tissue_counts>0; mean_signal <- mean(signal[positive],na.rm=TRUE); if(!is.finite(mean_signal) || mean_signal<=0) mean_signal <- 1
  p_drop <- dropout_strength*signal/mean_signal; p_drop <- pmin(pmax(p_drop,0),0.95)
  drop_mask <- drop_uniform<p_drop & positive
  tissue_observed <- tissue_counts; tissue_observed[drop_mask] <- 0L; observed[,tissue_idx] <- tissue_observed
  list(observed=observed,dropout_mask_tissue=drop_mask,tissue_idx=tissue_idx,dropout_quality_field=quality_field,dropout_probability=p_drop)
}

plot_preview <- function(rows){
  pdf(file.path(RAW_DIR,"simulation_truth_preview.pdf"),width=8.2,height=8.2)
  oldpar <- par(no.readonly=TRUE); on.exit({par(oldpar); dev.off()},add=TRUE)
  pal <- colorRampPalette(c("#f7fbff","#deebf7","#9ecae1","#3182bd","#08306b"))(100)
  par(mfrow=c(length(pattern_sets),n_factor),mar=c(0.3,0.3,1.1,0.3),oma=c(0,0,1.5,0))
  for(ps in pattern_sets){
    rds_rel <- rows$output_rds[rows$pattern_set==ps & rows$dropout_strength==min(dropout_grid)][1]
    obj <- readRDS(file.path(ROOT_DIR,rds_rel)); F <- obj@misc$simulation$factors; fn <- colnames(F)
    for(k in seq_len(n_factor)){
      M <- matrix(F[,k],nrow=tissue_n_row,ncol=tissue_n_col,byrow=TRUE)
      image(t(apply(M,2,rev)),col=pal,axes=FALSE,zlim=c(0,1),main=paste0(ps," | ",fn[k])); box(col="grey20",lwd=1)
    }
  }
  mtext("Ground truth latent spatial factors",outer=TRUE,cex=1.1)
}

pattern_cache <- new.env(parent=emptyenv())
get_pattern_truth <- function(pattern_set){
  if(exists(pattern_set,envir=pattern_cache,inherits=FALSE)) return(get(pattern_set,envir=pattern_cache,inherits=FALSE))
  now_msg("Generating fixed truth for pattern: ",pattern_set)
  grid <- make_visium_grid(tissue_n_row,tissue_n_col,border_width); sf <- make_spatial_factors(grid,pattern_set)
  truth_res <- simulate_truth_counts(grid,sf$factors_for_counts,n_gene); truth <- truth_res$counts; dropout_reference <- create_dropout_reference(truth,grid)
  bundle <- list(grid=grid,sf=sf,truth_res=truth_res,truth=truth,dropout_reference=dropout_reference,truth_id=paste0(pattern_set,"_truth_seed",seed_use))
  assign(pattern_set,bundle,envir=pattern_cache); bundle
}

simulate_one <- function(spec){
  pattern_set <- spec$pattern_set; scenario <- spec$scenario; now_msg("Simulating scenario: ",scenario)
  truth_bundle <- get_pattern_truth(pattern_set); grid <- truth_bundle$grid; sf <- truth_bundle$sf; truth_res <- truth_bundle$truth_res; truth <- truth_bundle$truth
  dropout <- apply_dropout(truth=truth,grid=grid,dropout_strength=spec$dropout_strength,dropout_reference=truth_bundle$dropout_reference); observed <- dropout$observed
  tissue_idx <- which(grid$in_tissue==1); quality_full <- rep(NA_real_,nrow(grid)); quality_full[tissue_idx] <- dropout$dropout_quality_field
  meta <- data.frame(barcode=grid$barcode,array_row=as.numeric(grid$array_row),array_col=as.numeric(grid$array_col),pxl_row=as.numeric(grid$pxl_row),pxl_col=as.numeric(grid$pxl_col),in_tissue=as.integer(grid$in_tissue),ground_truth=ifelse(sf$domain==0,"Background",paste0("Factor",sf$domain)),ground_truth_numeric=sf$domain,pattern_set=pattern_set,structure=pattern_set,truth_id=truth_bundle$truth_id,dropout_strength=as.numeric(spec$dropout_strength),dropout_label=spec$dropout_label,scenario=scenario,quality_field=quality_full,stringsAsFactors=FALSE,row.names=grid$barcode)
  for(k in seq_len(n_factor)) meta[[paste0("factor_",k)]] <- sf$factors[,k]
  obj <- CreateSeuratObject(counts=Matrix::Matrix(observed,sparse=TRUE),assay="Spatial",project=paste0("BRIDGE_SIM_",scenario),meta.data=meta)
  obj[["Truth"]] <- create_assay_compat(Matrix::Matrix(truth,sparse=TRUE)); DefaultAssay(obj) <- "Spatial"
  observed_tissue <- observed[,tissue_idx,drop=FALSE]; truth_tissue <- truth[,tissue_idx,drop=FALSE]; true_positive <- truth_tissue>0
  dropout_fraction <- sum(dropout$dropout_mask_tissue)/max(sum(true_positive),1)
  obj@misc$simulation <- list(scenario=scenario,truth_id=truth_bundle$truth_id,shared_truth_across_dropout=TRUE,pattern_set=pattern_set,q=n_factor,n_total_spots=ncol(obj),n_tissue_spots=sum(meta$in_tissue==1),n_background_spots=sum(meta$in_tissue==0),n_genes=nrow(obj),spatial_factor_design="continuous_shape_factors_with_low_background",factor_names=sf$factor_names,factors=sf$factors[tissue_idx,,drop=FALSE],factors_for_counts=sf$factors_for_counts[tissue_idx,,drop=FALSE],factors_binary=sf$factors_binary[tissue_idx,,drop=FALSE],dropout_design="count_dependent_plus_library_plus_quality_field",dropout_random_field_shared_within_truth=TRUE,dropout_strength=as.numeric(spec$dropout_strength),dropout_fraction_true_positive=dropout_fraction,target_library_mean=target_library_mean,target_library_cv=target_library_cv,dropout_count_decay=dropout_count_decay,dropout_library_weight=dropout_library_weight,dropout_quality_weight=dropout_quality_weight,gene_metadata=truth_res$gene_metadata,loading=truth_res$loading)
  out_rds <- file.path(RAW_DIR,paste0("seurat_sim_dropout_",scenario,".rds")); saveRDS(obj,out_rds)
  data.frame(scenario=scenario,pattern_set=pattern_set,structure=pattern_set,truth_id=truth_bundle$truth_id,shared_truth_across_dropout=TRUE,dropout_strength=as.numeric(spec$dropout_strength),dropout_label=spec$dropout_label,q=n_factor,n_total_spots=ncol(obj),n_tissue_spots=sum(meta$in_tissue==1),n_background_spots=sum(meta$in_tissue==0),n_genes=nrow(obj),spatial_factor_design="continuous_shape_factors_with_low_background",dropout_design="count_dependent_plus_library_plus_quality_field",dropout_random_field_shared_within_truth=TRUE,observed_zero_rate_tissue=mean(observed_tissue==0),truth_zero_rate_tissue=mean(truth_tissue==0),dropout_fraction_true_positive=dropout_fraction,observed_mean_library_tissue=mean(colSums(observed_tissue)),truth_mean_library_tissue=mean(colSums(truth_tissue)),output_rds=file.path("simulated_raw",basename(out_rds)),stringsAsFactors=FALSE)
}

summary_rows <- lapply(seq_len(nrow(scenario_table)),function(i) simulate_one(scenario_table[i,]))
summary_df <- do.call(rbind,summary_rows)
write.csv(summary_df,file.path(RAW_DIR,"simulation_design_summary.csv"),row.names=FALSE)
plot_preview(summary_df)
now_msg("Simulation finished. Output: ",RAW_DIR)
print(summary_df)
