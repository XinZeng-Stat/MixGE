# MixGE

This repository contains the R code accompanying the following paper:

**Gene-Environment Interactions for High-Dimensional Heterogeneous Data**

**Authors:** Xin Zeng, Mengqin Zhang, Hongmin Liang, Qingzhao Zhang, and Shuangge Ma.

## Overview

MixGE is a penalized finite mixture regression method for identifying gene-environment interactions in high-dimensional heterogeneous data.

The R code provides the implementation of the proposed method, simulation studies, convergence analysis, and real data analysis.

## How to Run

The code was tested using R version 4.5.1. No additional R packages are required.

1. Download and extract `MixGE.zip`.
2. Open R or RStudio and set the working directory to the folder containing `main.R`.
3. Load the required functions and run the following example.

```r
source("main.R")

# Run a small-scale simulation
demo <- run_simulation(methods = "MixGE", quick = TRUE)

# Display the results
demo$summary
```

To perform simulation studies with 100 replications, run:

```r
result <- run_simulation(
  example = 1,
  scenario = "all",
  reps = 100
)

result$summary
```

For detailed instructions on simulation settings, convergence analysis, and real data analysis, please refer to the `README.md` file included in `MixGE.zip`.
