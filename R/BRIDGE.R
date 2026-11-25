# ==============================================================================
# BRIDGE: Spatial Denoising by Bayesian Inference
# Core implementation for the BRIDGE tutorial.
# Input: a filtered Seurat object with a Spatial assay and spatial coordinates.
# Output: the same Seurat object with an additional assay named "BRIDGE".
# Ground-truth annotations are not used during BRIDGE processing.
# ==============================================================================

.required_packages <- c("Matrix","Seurat","SeuratObject","matrixStats","RANN")
.missing_packages <- .required_packages[
  !vapply(.required_packages,requireNamespace,quietly=TRUE,FUN.VALUE=logical(1))
]
if(length(.missing_packages)>0){
  stop("Missing required R packages: ",paste(.missing_packages,collapse=", "))
}

BRIDGE_message <- function(...){
  cat(format(Sys.time(),"[%Y-%m-%d %H:%M:%S] "),...,"\n",sep="")
  flush.console()
}

get_counts_any <- function(obj,assay="Spatial"){
  tryCatch(
    SeuratObject::GetAssayData(obj,assay=assay,layer="counts"),
    error=function(e) SeuratObject::GetAssayData(obj,assay=assay,slot="counts")
  )
}

create_assay_compat <- function(count_mat){
  if("CreateAssay5Object" %in% getNamespaceExports("SeuratObject")){
    SeuratObject::CreateAssay5Object(counts=count_mat)
  }else{
    SeuratObject::CreateAssayObject(counts=count_mat)
  }
}

safe_scale <- function(X){
  X <- scale(X)
  X[is.na(X) | is.infinite(X)] <- 0
  X
}

# ------------------------------------------------------------------------------
# Spatial coordinates
# ------------------------------------------------------------------------------

ensure_BRIDGE_coordinates <- function(obj){
  md <- obj@meta.data
  n <- ncol(obj)
  array_row <- rep(NA_real_,n)
  array_col <- rep(NA_real_,n)

  if(all(c("array_row","array_col") %in% colnames(md))){
    array_row <- suppressWarnings(as.numeric(md$array_row))
    array_col <- suppressWarnings(as.numeric(md$array_col))
  }else if(all(c("pxl_row","pxl_col") %in% colnames(md))){
    array_row <- suppressWarnings(as.numeric(md$pxl_row))
    array_col <- suppressWarnings(as.numeric(md$pxl_col))
  }else if(all(c("y","x") %in% colnames(md))){
    array_row <- suppressWarnings(as.numeric(md$y))
    array_col <- suppressWarnings(as.numeric(md$x))
  }else if(all(c("imagerow","imagecol") %in% colnames(md))){
    array_row <- suppressWarnings(as.numeric(md$imagerow))
    array_col <- suppressWarnings(as.numeric(md$imagecol))
  }else if(all(c("row","col") %in% colnames(md))){
    array_row <- suppressWarnings(as.numeric(md$row))
    array_col <- suppressWarnings(as.numeric(md$col))
  }else{
    stop("No usable spatial coordinates were found.")
  }

  if(any(!is.finite(array_row)) || any(!is.finite(array_col))){
    stop("Missing or invalid spatial coordinates.")
  }

  obj$array_row <- array_row
  obj$array_col <- array_col

  if(!all(c("pxl_row","pxl_col") %in% colnames(md))){
    obj$pxl_row <- array_row
    obj$pxl_col <- array_col
  }

  obj
}

# ------------------------------------------------------------------------------
# Size-factor normalization
# ------------------------------------------------------------------------------

calc_size_factors <- function(obj,assay="Spatial"){
  counts <- get_counts_any(obj,assay)
  total_counts <- Matrix::colSums(counts)
  sf <- total_counts/mean(total_counts)
  sf[!is.finite(sf) | sf<=0] <- 1
  obj$size_factor <- sf
  list(seurat=obj,sf=sf)
}

# ------------------------------------------------------------------------------
# Normalized expression intensity
# ------------------------------------------------------------------------------

make_lambda_raw_and_cap <- function(obj,assay="Spatial",cap_q=0.995){
  counts <- get_counts_any(obj,assay)
  sf <- obj$size_factor
  lambda_raw <- sweep(t(as.matrix(counts)),1,sf,"/")
  lambda_raw[!is.finite(lambda_raw) | lambda_raw<0] <- 0

  cap <- apply(lambda_raw,2,function(x){
    xp <- x[x>0]
    if(length(xp)<50L){
      value <- suppressWarnings(max(x,na.rm=TRUE))
      if(!is.finite(value)) value <- 0
      value
    }else{
      as.numeric(quantile(xp,cap_q,na.rm=TRUE))
    }
  })

  cap[!is.finite(cap)] <- 0
  lambda_cap <- sweep(lambda_raw,2,cap,FUN=pmin)
  lambda_cap[!is.finite(lambda_cap) | lambda_cap<0] <- 0

  list(lambda_raw=lambda_raw,lambda_cap=lambda_cap)
}

# ------------------------------------------------------------------------------
# Expression-pattern graph
# ------------------------------------------------------------------------------

build_pattern_graph <- function(lambda_cap,tau_p=25L,k_pca=20L){
  X <- safe_scale(log1p(lambda_cap))
  k_pca <- min(k_pca,nrow(X)-1L,ncol(X)-1L)
  if(k_pca<2L) stop("Too few PCA dimensions for the expression-pattern graph.")

  pca <- prcomp(X,center=FALSE,scale.=FALSE)
  embedding <- pca$x[,seq_len(k_pca),drop=FALSE]
  corr <- cor(t(embedding))
  dist_expr <- 1-corr
  diag(dist_expr) <- Inf

  n <- nrow(lambda_cap)
  tau_p <- min(tau_p,n-1L)
  if(tau_p<1L) stop("Too few spots for the expression-pattern graph.")

  neighbours <- vector("list",n)
  weights <- vector("list",n)

  for(i in seq_len(n)){
    nb <- order(dist_expr[i,],decreasing=FALSE)[seq_len(tau_p)]
    d <- pmin(dist_expr[i,nb],10)
    w <- exp(-4.5*d^2)
    w[w<1e-12] <- 1e-12
    neighbours[[i]] <- nb
    weights[[i]] <- w
  }

  rm(X,pca,embedding,corr,dist_expr)
  invisible(gc())

  list(neigh=neighbours,w=weights,tau_p=tau_p)
}

# ------------------------------------------------------------------------------
# Spatial graph
# ------------------------------------------------------------------------------

build_spatial_graph <- function(obj,tau_s=12L,sigma=NULL){
  coords <- as.matrix(data.frame(
    array_row=as.numeric(obj$array_row),
    array_col=as.numeric(obj$array_col)
  ))

  tau_s <- min(tau_s,nrow(coords)-1L)
  if(tau_s<1L) stop("Too few spots for the spatial graph.")

  nn <- RANN::nn2(coords,k=tau_s+1L)
  idx <- nn$nn.idx[,-1L,drop=FALSE]
  distances <- nn$nn.dists[,-1L,drop=FALSE]

  if(is.null(sigma)){
    sigma <- median(distances[is.finite(distances) & distances>0],na.rm=TRUE)
    if(!is.finite(sigma) || sigma<=0) sigma <- 1
  }

  weights <- exp(-(distances^2)/(2*sigma^2))
  weights[weights<1e-12] <- 1e-12

  list(idx=idx,w=weights,sigma=sigma,tau_s=tau_s)
}

# ------------------------------------------------------------------------------
# Neighborhood aggregation
# ------------------------------------------------------------------------------

apply_pattern_mu <- function(M,graph){
  mu <- matrix(0,nrow(M),ncol(M),dimnames=dimnames(M))
  for(i in seq_len(nrow(M))){
    nb <- graph$neigh[[i]]
    w <- graph$w[[i]]
    mu[i,] <- drop(crossprod(w,M[nb,,drop=FALSE]))/sum(w)
  }
  mu
}

apply_spatial_mu <- function(M,graph){
  mu <- matrix(0,nrow(M),ncol(M),dimnames=dimnames(M))
  for(i in seq_len(nrow(M))){
    nb <- graph$idx[i,]
    w <- graph$w[i,]
    mu[i,] <- drop(crossprod(w,M[nb,,drop=FALSE]))/sum(w)
  }
  mu
}

# ------------------------------------------------------------------------------
# Bayesian prior
# ------------------------------------------------------------------------------

calc_prior_from_lambda_cv2 <- function(counts_sg,sf,lambda_raw,mu0,cv2_floor=0.05,cv2_cap=2.0){
  n_spots <- nrow(lambda_raw)
  n_genes <- ncol(lambda_raw)

  mu_g <- colMeans(lambda_raw)
  var_g <- apply(lambda_raw,2,var)

  sf_matrix <- matrix(sf,nrow=n_spots,ncol=n_genes,byrow=FALSE)
  tech_var_g <- colMeans(lambda_raw/sf_matrix)
  bio_var_g <- pmax(var_g-tech_var_g,0)

  cv2_g <- bio_var_g/(mu_g^2+1e-8)
  cv2_g <- pmin(pmax(cv2_g,cv2_floor),cv2_cap)

  alpha_g <- 1/cv2_g
  alpha0 <- matrix(alpha_g,nrow=n_spots,ncol=n_genes,byrow=TRUE)
  beta0 <- alpha0/pmax(mu0,1e-6)
  beta0[beta0<1e-4] <- 1e-4

  list(alpha0=alpha0,beta0=beta0)
}

# ------------------------------------------------------------------------------
# Posterior mean
# ------------------------------------------------------------------------------

calc_posterior_mean <- function(counts_sg,sf,alpha0,beta0){
  post_alpha <- alpha0+counts_sg
  post_beta <- beta0+matrix(sf,nrow=length(sf),ncol=ncol(counts_sg),byrow=FALSE)
  post_mean <- post_alpha/post_beta
  post_mean[!is.finite(post_mean) | post_mean<0] <- 0
  post_mean
}

# ------------------------------------------------------------------------------
# Probability of observing zero counts
# ------------------------------------------------------------------------------

prob_zero_if_expressed <- function(alpha0,beta0,sf){
  denominator <- beta0+matrix(sf,nrow=length(sf),ncol=ncol(beta0),byrow=FALSE)
  log_p0 <- alpha0*(log(pmax(beta0,1e-300))-log(pmax(denominator,1e-300)))
  p0 <- exp(log_p0)
  p0[!is.finite(p0)] <- 1-1e-12
  pmin(pmax(p0,1e-12),1-1e-12)
}

# ------------------------------------------------------------------------------
# Iterative BRIDGE posterior reconstruction
# ------------------------------------------------------------------------------

run_BRIDGE_fit <- function(counts_sg,sf,lambda_raw,pattern_graph,spatial_graph,
                         n_iter_max=20L,damp=0.8,gamma=0.6,beta_s=0.4,
                         cv2_floor=0.05,cv2_cap=2.0,min_iter=4L,
                         tol_frac=0.01,delta_m_tol=0.05,patience=2L){
  M <- lambda_raw
  stable_count <- 0L
  frac_previous <- NA_real_

  for(iteration in seq_len(n_iter_max)){
    BRIDGE_message("BRIDGE iteration ",iteration,"/",n_iter_max)

    mu_pattern <- apply_pattern_mu(M,pattern_graph)
    mu_spatial <- apply_spatial_mu(M,spatial_graph)
    mu_neighbour <- beta_s*mu_spatial+(1-beta_s)*mu_pattern
    mu0 <- (1-gamma)*M+gamma*mu_neighbour

    prior <- calc_prior_from_lambda_cv2(
      counts_sg=counts_sg,sf=sf,lambda_raw=lambda_raw,mu0=mu0,
      cv2_floor=cv2_floor,cv2_cap=cv2_cap
    )

    posterior_mean <- calc_posterior_mean(
      counts_sg,sf,prior$alpha0,prior$beta0
    )

    M_next <- (1-damp)*M+damp*posterior_mean

    p0 <- prob_zero_if_expressed(prior$alpha0,prior$beta0,sf)
    frac <- mean(colMeans(p0)>colMeans(counts_sg==0))
    delta_m <- abs(M_next-M)
    delta_m_median <- median(delta_m)
    delta_m_q99 <- as.numeric(quantile(delta_m,0.99))

    BRIDGE_message(
      "  fraction genes p0bar > zero rate=",round(frac,4),
      "; median |dM|=",signif(delta_m_median,4),
      "; q99 |dM|=",signif(delta_m_q99,4)
    )

    if(iteration>=min_iter && is.finite(frac_previous)){
      if(abs(frac-frac_previous)<tol_frac && delta_m_q99<delta_m_tol){
        stable_count <- stable_count+1L
      }else{
        stable_count <- 0L
      }

      if(stable_count>=patience){
        BRIDGE_message("Early stop at iteration ",iteration)
        M <- M_next
        rm(mu_pattern,mu_spatial,mu_neighbour,mu0,prior,
           posterior_mean,M_next,p0,delta_m)
        gc()
        break
      }
    }

    frac_previous <- frac
    M <- M_next
    rm(mu_pattern,mu_spatial,mu_neighbour,mu0,prior,
       posterior_mean,M_next,p0,delta_m)
    gc()
  }

  M
}

# ------------------------------------------------------------------------------
# Gene-adaptive refinement
# ------------------------------------------------------------------------------

make_gene_refinement_weights <- function(lambda_cap,min_weight=0.1,max_weight=0.3){
  gene_var <- matrixStats::colVars(log1p(lambda_cap))
  gene_var[!is.finite(gene_var)] <- 0

  if(length(gene_var)<=1L || max(gene_var)<=min(gene_var)){
    score <- rep(0,length(gene_var))
  }else{
    score <- (rank(gene_var,ties.method="average")-1)/(length(gene_var)-1)
  }

  weight <- min_weight+(max_weight-min_weight)*score
  weight[!is.finite(weight)] <- min_weight
  names(weight) <- colnames(lambda_cap)
  weight
}

# ------------------------------------------------------------------------------
# Create final BRIDGE assay
# ------------------------------------------------------------------------------

make_BRIDGE_assay <- function(obj,counts_sg,sf,M_lambda,lambda_cap,
                            assay_name="BRIDGE",refinement_min=0.1,refinement_max=0.3){
  Y_BRIDGE <- M_lambda*matrix(sf,nrow=nrow(M_lambda),ncol=ncol(M_lambda),byrow=FALSE)
  Y_BRIDGE[!is.finite(Y_BRIDGE) | Y_BRIDGE<0] <- 0

  refinement_weight <- make_gene_refinement_weights(
    lambda_cap,min_weight=refinement_min,max_weight=refinement_max
  )
  refinement_weight <- refinement_weight[colnames(counts_sg)]
  refinement_weight[!is.finite(refinement_weight)] <- refinement_min

  refinement_matrix <- matrix(
    refinement_weight,nrow=nrow(counts_sg),ncol=ncol(counts_sg),byrow=TRUE
  )

  Y_final <- (1-refinement_matrix)*Y_BRIDGE+refinement_matrix*counts_sg
  Y_final[!is.finite(Y_final) | Y_final<0] <- 0

  Seurat::DefaultAssay(obj) <- "Spatial"
  if(assay_name %in% names(obj@assays)) obj[[assay_name]] <- NULL

  obj[[assay_name]] <- create_assay_compat(
    Matrix::Matrix(t(Y_final),sparse=TRUE)
  )

  Seurat::DefaultAssay(obj) <- assay_name
  obj <- Seurat::NormalizeData(obj,assay=assay_name,verbose=FALSE)

  rm(Y_BRIDGE,refinement_matrix,Y_final)
  invisible(gc())

  obj
}

# ------------------------------------------------------------------------------
# Public BRIDGE interface
# ------------------------------------------------------------------------------

run_BRIDGE <- function(obj,assay="Spatial",output_assay="BRIDGE",seed=123L,
                     beta_s=0.4,refinement_min=0.1,refinement_max=0.3,
                     cap_q=0.995,tau_pattern=25L,pattern_pcs=20L,tau_spatial=12L,
                     n_iter_max=20L,damp=0.8,prior_gamma=0.6,
                     cv2_floor=0.05,cv2_cap=2.0,min_iter=4L,
                     tol_frac=0.01,delta_m_tol=0.05,patience=2L){

  if(!inherits(obj,"Seurat")) stop("obj must be a Seurat object.")
  if(!assay %in% names(obj@assays)) stop("Input assay '",assay,"' was not found.")
  set.seed(as.integer(seed))

  obj <- ensure_BRIDGE_coordinates(obj)
  Seurat::DefaultAssay(obj) <- assay
  if(ncol(obj)<10L) stop("Too few spots: ",ncol(obj))

  BRIDGE_message("Input: ",ncol(obj)," spots")
  sf_result <- calc_size_factors(obj,assay)
  obj <- sf_result$seurat
  sf <- sf_result$sf

  raw_counts <- get_counts_any(obj,assay)
  counts_sg <- t(as.matrix(raw_counts))
  counts_sg[!is.finite(counts_sg) | counts_sg<0] <- 0

  BRIDGE_message("Expression matrix: ",nrow(counts_sg)," spots x ",ncol(counts_sg)," genes")
  BRIDGE_message("Raw zero rate: ",round(mean(counts_sg==0),5))

  lambda <- make_lambda_raw_and_cap(obj,assay,cap_q)
  lambda_raw <- lambda$lambda_raw
  lambda_cap <- lambda$lambda_cap
  rm(lambda,raw_counts)
  invisible(gc())

  BRIDGE_message("Building spatial graph")
  spatial_graph <- build_spatial_graph(obj,tau_s=tau_spatial)

  BRIDGE_message("Building expression-pattern graph")
  pattern_graph <- build_pattern_graph(
    lambda_cap,tau_p=tau_pattern,k_pca=pattern_pcs
  )

  BRIDGE_message("Running BRIDGE posterior reconstruction")
  M_lambda <- run_BRIDGE_fit(
    counts_sg=counts_sg,sf=sf,lambda_raw=lambda_raw,
    pattern_graph=pattern_graph,spatial_graph=spatial_graph,
    n_iter_max=n_iter_max,damp=damp,gamma=prior_gamma,beta_s=beta_s,
    cv2_floor=cv2_floor,cv2_cap=cv2_cap,min_iter=min_iter,
    tol_frac=tol_frac,delta_m_tol=delta_m_tol,patience=patience
  )

  BRIDGE_message("Applying gene-adaptive refinement")
  obj <- make_BRIDGE_assay(
    obj=obj,counts_sg=counts_sg,sf=sf,M_lambda=M_lambda,
    lambda_cap=lambda_cap,assay_name=output_assay,
    refinement_min=refinement_min,refinement_max=refinement_max
  )

  obj@misc$BRIDGE <- list(
    input_assay=assay,output_assay=output_assay,
    seed=as.integer(seed),beta_s=beta_s,
    refinement_min=refinement_min,refinement_max=refinement_max,
    cap_q=cap_q,tau_pattern=as.integer(tau_pattern),
    pattern_pcs=as.integer(pattern_pcs),tau_spatial=as.integer(tau_spatial),
    n_iter_max=as.integer(n_iter_max),damp=damp,prior_gamma=prior_gamma,
    cv2_floor=cv2_floor,cv2_cap=cv2_cap
  )

  BRIDGE_message("BRIDGE completed. Output assay: ",output_assay)
  rm(counts_sg,sf,lambda_raw,lambda_cap,spatial_graph,pattern_graph,M_lambda)
  invisible(gc())

  obj
}