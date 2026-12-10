# Replication Package: Identifying Spatial Regimes of Economic Fragility through Spatially Constrained Clustering: Evidence from Italian Municipalities

## Paper & Authors

**Title:** Identifying Spatial Regimes of Economic Fragility through Spatially Constrained Clustering: Evidence from Italian Municipalities

**Authors:**
- **Alessio Chiodin** — Fondazione Eni Enrico Mattei (FEEM), Corso Magenta, 63, 20123, Milano, Italy
- **Matteo Manera** — Fondazione Eni Enrico Mattei (FEEM), Milano, Italy; Department of Economics, Management and Statistics (DEMS), University of Milano-Bicocca, Piazza dell'Ateneo Nuovo, 1, 20123, Milano, Italy
- **Paolo Maranzano** — Fondazione Eni Enrico Mattei (FEEM), Milano, Italy; Department of Economics, Management and Statistics (DEMS), University of Milano-Bicocca, Piazza dell'Ateneo Nuovo, 1, 20123, Milano, Italy
- **Gianluca Monturano** *(Corresponding author: gianluca.monturano@uniba.it)* — Fondazione Eni Enrico Mattei (FEEM), Milano, Italy; Department of Economics, Management and Business Law, University of Bari, Italy

---

## Overview

This repository contains the R codebase and data structures required to reproduce the empirical clustering analysis, sequential hyperparameter optimization ($K_0^*$, $\alpha^*$, $K^*$), Adjusted Rand Index (ARI) sensitivity diagnostics, and spatial figures presented in the main paper and Supplementary Materials.

## Directory Structure

```text
sensitivity_analysis_clustering/
├── README.md
├── main.R                          # Master script orchestrating the full replication pipeline
├── data/                           # Input spatial boundaries (LAU/municipalities) and socio-economic datasets
└── scripts/
    ├── 01_env_preparation.R        # Loads libraries, defines parameters, and initializes output directories
    ├── 02_data_preparation.R       # Cleans municipal records, computes densities, and builds D0 and D1 matrices
    ├── 03_params_optim.R           # Executes the 3-step selection for K0*, optimal mixing parameter alpha*, and K*
    ├── 04_plots_setup.R            # Configures palettes, labels, and calls plotting submodules
    └── plots/                      # Modular scripts generating exploratory, diagnostic, ARI, and map figures
```

## Software Requirements

- **R** (>= 4.2.0)
- **Required R Packages:**
  - Spatial & Clustering: `ClustGeo`, `mclust`, `sf`
  - Data Manipulation: `dplyr`, `tidyr`, `reshape2`, `stringr`
  - Visualization & Reporting: `ggplot2`, `factoextra`, `scales`, `knitr`

Install all dependencies in R:

```r
install.packages(c(
  "ClustGeo", "mclust", "sf", "dplyr", "tidyr",
  "reshape2", "stringr", "ggplot2", "factoextra", "scales", "knitr"
))
```

## Replication Instructions

1. Open R or RStudio and set the working directory to the root of this repository (`sensitivity_analysis_clustering/`).
2. Review the configuration parameters at the top of `main.R` to select the study area and estimation settings (e.g., `area = "Lombardia"` vs. `"Italia"`, `include_milan`, `k_selection_mode`, `alpha_selection_mode`).
3. Execute the master script:

```r
source("main.R")
```

All generated figures (`.png`) and diagnostic tables (`.csv`) are automatically exported to the configured output directory.

## Pipeline Modules

- **`scripts/01_env_preparation.R`**: Defines global execution parameters, loads required packages, and initializes output directories.
- **`scripts/02_data_preparation.R`**: Filters duplicate administrative records, computes standardized socio-economic indicators, calculates the standardized Euclidean dissimilarity matrix ($D_0$) and WGS84 ellipsoidal geodesic centroid distance matrix ($D_1$), and computes summary distance metrics.
- **`scripts/03_params_optim.R`**:
  1. Determines preliminary cluster count $K_0^*$ on $D_0$ ($\alpha = 0$) via maximum chord-distance elbow detection.
  2. Evaluates a fine grid $\alpha \in [0, 1]$ (step $0.001$) at $K_0^*$ to select $\alpha^*$ minimizing the normalized explained pseudo-inertia gap $|\tilde{Q}_{D_0} - \tilde{Q}_{D_1}|$.
  3. Re-evaluates the elbow criterion on the combined dissimilarity matrix $D(\alpha^*)$ to determine final cluster granularity $K^*$.
- **`scripts/04_plots_setup.R` & `scripts/plots/`**: Generates publication-ready figures covering exploratory data analysis (correlation matrix and distance distributions), hyperparameter selection curves and dendrograms, ARI stability heatmaps across $K \in \{2, \dots, 15\}$ and $\alpha \in [0, 1]$, and multi-scale choropleth maps.
