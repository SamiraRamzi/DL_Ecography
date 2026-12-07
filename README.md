**Climate-driven floristic homogenization threatens a global biodiversity darkspot**

Overview

This repository contains the data, scripts, and raster outputs associated with the study:

Climate-driven floristic homogenization threatens a global biodiversity darkspot

The study uses a multi-species deep learning framework to model the distributions of endemic vascular plant species in Iran and investigate potential changes in species richness and floristic composition under future climate conditions.

The repository is organised into three main folders:

data/: processed occurrence data and information about environmental predictors.

scripts/: scripts used for data preparation, model development, evaluation, and spatial analyses.

output_rasters/: final spatial prediction outputs.

*** 

Data

The data/ folder contains the processed occurrence dataset used in the analyses and documentation of the environmental predictor data.

Occurrence records are provided at a spatial resolution of 10 km. The dataset includes the information necessary to identify the species and, where available, the sources of the occurrence records.

Environmental predictor datasets were obtained from the sources and versions described in the manuscript and supplementary information. Where original environmental datasets are not redistributed in this repository, their sources and instructions for access are provided in the relevant folder.

See data/README.md for further information.

**

Scripts

The scripts/ folder contains the code used to prepare the data, train and evaluate the models, and conduct the spatial analyses.

Scripts should be run in the order described in scripts/README.md. The required software, packages, and relevant settings are also documented there.


**
The output_rasters/ folder contains the final spatial prediction outputs generated in the study.

Outputs are organised into:

current/: predictions under current climatic conditions.

future/: predictions under future climate scenarios.

PCA_sp/: 3 first PCs .
richness/:


Reproducibility

The scripts are provided to document the analytical workflow and support reproduction of the main results.

Please note that exact reproduction may depend on the availability of the original environmental datasets, software versions, and computational resources. Relevant data sources, model settings, and processing steps are described in the scripts, manuscript, and supplementary information.

***

Contact

For questions about the data or code, please contact the corresponding author: s.ramzi91@gmail.com

