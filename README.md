
# BRIDGE

**BRIDGE** (Bayesian Reconstruction Informed by Dual Graphs for Spatial Gene Expression) is an R-based method for denoising and imputing spatial transcriptomics data.

This repository provides the BRIDGE implementation, a reproducible tutorial, example data, and the software environment used to support the accompanying manuscript.

## Repository structure

```text
BRIDGE/
├── README.md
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
    └── manuscript reproduction scripts
```

- `R/BRIDGE.R`: core BRIDGE implementation
- `tutorial/`: reproducible example using DLPFC sample 151675
- `data/`: example data required by the tutorial
- `environment/`: software environment and package versions
- `scripts/`: scripts used to reproduce the manuscript analyses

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

The corresponding R package versions are recorded in:

```text
environment/sessionInfo.txt
```

If required, register the R kernel for Jupyter:

```bash
R -q -e 'IRkernel::installspec(name="R_bayes", displayname="R (R_bayes)", user=TRUE)'
```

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

The reference software environment is provided in:

```text
environment/environment.yml
```

The corresponding R session and package versions are recorded in:

```text
environment/sessionInfo.txt
```

## Code availability

The source code is maintained at:

https://github.com/Jinsl-lab/BRIDGE

The manuscript-associated release will be versioned and archived in a permanent repository. The corresponding DOI will be added when available.

## License

A software license will be specified in a future release.
