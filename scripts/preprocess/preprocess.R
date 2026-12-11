# Preprocess the DLPFC 151675 Visium dataset

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
})

data_dir <- "data/DLPFC_151675"
seurat_obj <- Load10X_Spatial(data.dir=data_dir,filename="filtered_feature_bc_matrix.h5",assay="Spatial")

# Retain in-tissue spots using the original V1 tissue-position file
tissue_pos <- read.csv(file.path(data_dir,"spatial","tissue_positions_list.csv"),header=FALSE,
  col.names=c("barcode","in_tissue","array_row","array_col","pxl_col","pxl_row"))
tissue_spots <- tissue_pos$barcode[tissue_pos$in_tissue==1]
seurat_obj <- subset(seurat_obj,cells=tissue_spots)
cat("In-tissue spots retained:",length(Cells(seurat_obj)),"\\n")

# Filter mitochondrial and low-expression genes
filter_gene <- function(seurat_obj,min_nonzero_pct=0.005) {
  counts <- GetAssayData(seurat_obj,assay="Spatial",layer="counts")
  mito_genes <- grep("^MT-",rownames(counts),value=TRUE,ignore.case=TRUE)
  if(length(mito_genes)>0) counts <- counts[!rownames(counts)%in%mito_genes,]
  nonzero_pct <- rowSums(counts>0)/ncol(counts)
  keep_genes <- names(nonzero_pct[nonzero_pct>=min_nonzero_pct])
  seurat_obj <- subset(seurat_obj,features=keep_genes)
  cat("Genes retained after filtering:",length(keep_genes),"\\n")
  return(seurat_obj)
}
seurat_obj <- filter_gene(seurat_obj)

# Filter spots with total expression below 500
filter_spot <- function(seurat_obj,assay_name="Spatial",slot_name="counts",min_total_expr=500) {
  cat("\\n=== Filtering low-expression spots ===\\n")
  counts <- GetAssayData(seurat_obj,assay=assay_name,layer=slot_name)
  spot_total <- colSums(counts)
  keep_spots <- names(spot_total[spot_total>=min_total_expr])
  remove_spots <- setdiff(colnames(seurat_obj),keep_spots)
  cat("Spots before filtering:",ncol(seurat_obj),"\\n")
  cat("Spots removed:",length(remove_spots),"\\n")
  cat("Spots retained:",length(keep_spots),"\\n")
  seurat_obj <- subset(seurat_obj,cells=keep_spots)
  if(ncol(seurat_obj)!=length(keep_spots)) stop("Spot filtering produced an inconsistent Seurat object")
  cat("Spot filtering completed\\n")
  return(seurat_obj)
}
total_expr <- colSums(GetAssayData(seurat_obj,assay="Spatial",layer="counts"))
cat("\\nSpot total-expression summary:\\n")
print(summary(total_expr))
seurat_obj <- filter_spot(seurat_obj=seurat_obj)

# Add pixel coordinates to Seurat metadata
coords <- tissue_pos[tissue_pos$barcode%in%Cells(seurat_obj),c("pxl_col","pxl_row")]
rownames(coords) <- tissue_pos$barcode[tissue_pos$barcode%in%Cells(seurat_obj)]
seurat_obj@meta.data$pxl_col <- coords[Cells(seurat_obj),"pxl_col"]
seurat_obj@meta.data$pxl_row <- coords[Cells(seurat_obj),"pxl_row"]

# Save the filtered Seurat object
# saveRDS(seurat_obj,file=file.path(data_dir,"seurat_filter_151675.rds"))
