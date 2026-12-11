# BRIDGE

**BRIDGE** (Bayesian Reconstruction Informed by Dual Graphs for Spatial Gene Expression) is an R-based method for denoising and imputing spatial transcriptomics data.

This repository provides the BRIDGE implementation, a reproducible tutorial, example data, and the software environment used to support the accompanying manuscript.

## Repository structure

```text
BRIDGE/
├── README.md
├── LICENSE
├── R/
│   └── BRIDGE.R
├── tutorial/
│   └── BRIDGE_DLPFC_151675_tutorial.ipynb
├── data/
│   └── DLPFC_151675/
├── environment/
│   ├── environment.yml
│   └── sessionInfo.txt
└── scripts/
    ├── preprocess.R
    ├── simulation/
    ├── metrics/
    └── cancer analysis/
```

- `R/BRIDGE.R`: core BRIDGE implementation
- `tutorial/`: reproducible example using DLPFC sample 151675
- `data/`: example data required by the tutorial
- `environment/`: software environment and package versions
- `scripts/`: preprocessing and manuscript reproduction scripts

## Installation

Clone the repository:

```bash
git clone https://github.com/Jinsl-lab/BRIDGE.git
cd BRIDGE
```

Create the Conda environment:

```bash
conda env create -f environment/environment.yml
conda activate R_bayes
```

BRIDGE requires the following R packages:

- Matrix
- Seurat
- SeuratObject
- matrixStats
- RANN

The corresponding R package versions are recorded in `environment/sessionInfo.txt`.

## Quick start

```r
source("R/BRIDGE.R")

obj <- readRDS("data/DLPFC_151675/seurat_filter_151675.rds")

obj_bridge <- run_BRIDGE(
  obj,
  assay = "Spatial",
  output_assay = "BRIDGE",
  seed = 123
)

Seurat::DefaultAssay(obj_bridge) <- "BRIDGE"
```

BRIDGE takes a filtered Seurat object containing raw counts and spatial coordinates as input and returns a Seurat object with an additional assay named `BRIDGE`, containing the reconstructed expression matrix and normalized expression data.

Unless otherwise specified, BRIDGE uses the default parameters implemented in `R/BRIDGE.R`.

Ground-truth annotations are not required by BRIDGE and are not used during denoising or imputation.

For Visium data, BRIDGE preferentially uses `array_row` and `array_col` as spatial coordinates. Alternative coordinate formats are supported when array coordinates are unavailable.

## Reproducibility

The reference software environment is provided in `environment/environment.yml`. The corresponding R session and package versions are recorded in `environment/sessionInfo.txt`.

## Data availability

The spatial transcriptomics datasets analysed in this study are publicly available from the following sources:

- **DLPFC:** spatialLIBD (Maynard et al., 2021). [Dataset portal](http://spatial.libd.org/spatialLIBD/).
- **BRCA1:** 10x Genomics Human Breast Cancer Block A Section 1. Annotations were obtained from SEDR (Xu et al., 2024). [Dataset portal](https://www.10xgenomics.com/cn/datasets/human-breast-cancer-block-a-section-1-1-standard-1-1-0).
- **PDACA:** Gene Expression Omnibus (GEO), accession GSE111672 (Moncada et al., 2020). [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111672).
- **MOSTA:** Mouse Organogenesis Spatiotemporal Transcriptomic Atlas (Chen et al., 2022). [MOSTA portal](https://db.cngb.org/stomics/mosta/).
- **MMB:** Processed data from the Brain Image Library (Zhuang and Zhang, 2020). [Data download](https://download.brainimagelibrary.org/cf/1c/cf1c1a431ef8d021/processed_data/).
- **ARTISTA:** Adult-stage axolotl telencephalon (Wei et al., 2022). [ARTISTA portal](https://db.cngb.org/stomics/artista/).

## Code availability

The source code is available at:

https://github.com/Jinsl-lab/BRIDGE

The manuscript-associated software version will be permanently archived in Zenodo. The corresponding DOI will be provided upon publication.

## License

BRIDGE is released under the [MIT License](LICENSE).
