
Overview

This repository contains the data and scripts associated with the study:

Climate-driven floristic homogenization threatens a global biodiversity darkspot

The study uses a multi-species deep-learning framework to model the distributions of endemic vascular plant taxa in Iran and investigate potential changes in species richness and floristic composition under future climate conditions.

***

The repository is organised into two main folders:

01_data/: processed occurrence data and information about environmental predictors.

The data/ folder contains the processed occurrence dataset used in the analyses and documentation of the environmental predictor data.

Occurrence records are provided at a spatial resolution of 10 km. The dataset includes the information necessary to identify the species and, where available, the sources of the occurrence records.

Environmental predictor datasets were obtained from the sources and versions described in the manuscript and supplementary information. Where original environmental datasets are not redistributed in this repository, their sources and instructions for access are provided in the relevant folder.

See data/README.md for further information.


02_scripts/: scripts used for data preparation, model development, evaluation, and spatial analyses.

The scripts/ folder contains the code used to prepare the data, train and evaluate the models, and conduct the spatial analyses.

Scripts should be run in the order described in scripts/README.md. The required software, packages, and relevant settings are also documented there.

***
Output rasters

The output rasters including the final spatial prediction outputs generated in the study is available on the Zenodo repository: 
10.5281/zenodo.22797361


Citation

If you use the data or code from this repository, please cite the associated publication:



Repository DOI: 10.5281/zenodo.22797361

***

Contact

For questions about the data or code, please contact the corresponding author:

s.ramzi91@gmail.com

***

01_Data/
This folder contains the datasets used for model development and spatial predictions in the study.

Files and contents
1. data_End_LF.csv
The original dataset compiled and processed for this study, including the species occurrence information and associated data used in the initial data-preparation workflow.

This file is not publicly available because the original occurrence database is reserved for a separate data publication. However, it can be made available upon reasonable request to the corresponding author.

2. imported_data
This archive contains the processed data required for model development, including the species-by-occurrence community matrix and the corresponding environmental predictor values extracted for the modelling locations.

It contains the following files:

community_end_bg.csv | Species-by-occurrence community matrix used for model development, including occurrence and background locations | pred_end_bg.csv | Environmental predictor values associated with the modelling locations | folds.csv | Five spatial cross-validation folds generated using the k-fold Nearest Neighbour Distance Matching (kNNDM) approach | sp_list.csv | List of species included in the modelling analysis | species_summary.csv | Summary of the modelled species, including scientific name, occurrence class, life form, chorotype, and number of occurrence records |

These processed files provide the data required for the model development and evaluation procedures described in the manuscript.

3. raster_for_predict
This archive contains the environmental raster layers used to generate spatial predictions under current and future climate conditions.

The raster layers include:

Current climatic conditions.
Three future Shared Socioeconomic Pathway (SSP) scenarios: SSP1-2.6, SSP3-7.0, and SSP5-8.5.
Climate projections from five Global Climate Models (GCMs) for the future scenarios.
All raster layers have a spatial resolution of 10 km and are masked and cropped to the boundaries of Iran.

The future environmental rasters were scaled using the mean and standard deviation of the corresponding original current-climate environmental layers. This ensured that the same scaling parameters were applied to current and future predictors during model prediction.

Data preparation and availability
The 01_data_preparation.R script documents the data-preparation workflow. This workflow includes raster aggregation, scaling, masking and cropping, extraction of environmental predictor values for occurrence locations, and generation of the spatial cross-validation folds using the kNNDM approach.

However, because data_End_LF.csv is not included in the public repository, some steps of this script cannot be independently reproduced using the publicly available files alone.

The processed datasets in imported_data.rar and the prediction-ready environmental rasters in raster_for_predict.rar are provided to support reproduction of the subsequent model development, evaluation, and spatial prediction procedures.

The environmental predictor datasets were obtained from the sources described in the Supplementary Information of the associated manuscript. Further details about the original environmental datasets and their processing are provided there.

For access to the original dataset (data_End_LF.csv), please contact the corresponding author.

*** 

02_Scripts/

## Climate-driven floristic homogenization threatens a global biodiversity darkspot

This repository contains the R scripts and Python notebooks used for data preparation, model development, evaluation, spatial analyses, and generation of the figures and supplementary materials presented in the study.

Using a multi-species deep-learning framework applied to more than a thousand endemic vascular plant taxa, we identify pronounced future range contraction, reduced floristic differentiation, and emerging large-scale compositional homogenization. These findings suggest that climate change may erode long-standing biogeographic structure in regions where evolutionary history and environmental heterogeneity have generated exceptional endemism.

## Code organization

The scripts and notebooks are organised according to the main stages of the analysis.

### 1. Data preparation and model development

- **`01_data_preparation.R`**: Contains the code for preparing the species occurrence data and environmental predictors. The workflow includes species and environmental data preparation, processing of current and future climate rasters, raster aggregation, scaling, masking and cropping, generation of the KDE raster, background-point selection, predictor correlation and VIF analyses, extraction of environmental predictor values for occurrence locations, and generation of spatial cross-validation folds using the k-fold Nearest Neighbour Distance Matching (kNNDM) approach.

  The processed modelling datasets generated by this script are provided in the `data/` archive.

  **Note:** The original fine-resolution occurrence dataset (`data_End_LF.csv`) used as input to this script is not publicly shared because it is reserved for a separate data publication. It can be made available upon reasonable request to the corresponding author. Consequently, some initial data-preparation steps in this script cannot be independently reproduced using the publicly available data alone.

- **`02_multi_sp_randomCV.ipynb`**: Implements multilabel random cross-validation for the multi-species deep-learning model. It also includes the calculation of species-level AUC, permutation-based variable importance, and the continuous Boyce index.

- **`03_spatial_folds_CV.ipynb`**: Implements spatial cross-validation using the spatial folds generated in `01_data_preparation.R`. It includes model evaluation and the calculation of species-level AUC and continuous Boyce index.

- **`04_final_fit&species_map_prediction.ipynb`**: Contains the code for final fitting of the multi-species deep-learning model and prediction of the geographic distributions of individual species.

### 2. Spatial and community-level analyses

- **`05_spatial_analysis.R`**: Includes the calculation of mean predictions across model runs and climate models (GCMs), generation of species richness maps, estimation of prediction variability across model runs and GCMs, MESS analysis, and PCA of species-distribution rasters to investigate changes in spatial patterns of species composition.
The rasters generated by this script are provided in the `output_rasters/` archive.

### 3. Figures, supplementary materials, and model comparisons

- **`06_Figure_2.r`**: Contains the code for generating Figure 2, including PCA of environmental variables and visualisation of species richness in geographic and environmental space.

- **`07_Fgure_3-4.r`**: Contains the code for generating life-form rasters, analysing changes in species richness, and producing Figures 3–4 and Figures S12–S14.

- **`08_Figs_5_related_SI_obj.r`**: Contains the code for generating Figure 5, Figure S15, and Table S4.

- **`09_SI_figs.r`**: Contains the code used to generate the remaining supplementary figures.

- **`10_SI_comprasion_model_RC_selected_sp.R`** and **`11_SI_comprasion_model_selected_sp.R`**: Contain the additional analyses used to compare conventional machine-learning models with the deep-learning approach for ten selected plant species. These scripts support the model-comparison analyses presented in the supplementary information.

## Data availability and reproducibility

The scripts use the processed modelling datasets and environmental predictor rasters provided in the `data/` folder. The original fine-resolution occurrence dataset is not publicly distributed, as explained above.

The environmental predictor data sources and further details of their preparation are described in the Supplementary Information of the associated manuscript.

To reproduce the modelling and spatial analyses, users should first obtain the publicly shared processed datasets and prediction-ready environmental rasters, then follow the workflow described above. Some initial data-preparation steps require access to the original occurrence dataset.

## Software

The analyses were conducted using R and Python. The modelling notebooks were developed in Jupyter Notebook.


