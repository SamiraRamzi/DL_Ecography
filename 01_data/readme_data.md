# Data

This folder contains the datasets used for model development and spatial predictions in the study.

## Files and contents

### 1. `data_End_LF.csv`

The original dataset compiled and processed for this study, including the species occurrence information and associated data used in the initial data-preparation workflow.

**This file is not publicly available** because the original occurrence database is reserved for a separate data publication. However, it can be made available upon reasonable request to the corresponding author.

### 2. imported_data

This archive contains the processed data required for model development, including the species-by-occurrence community matrix and the corresponding environmental predictor values extracted for the modelling locations.

It contains the following files:


`community_end_bg.csv` | Species-by-occurrence community matrix used for model development, including occurrence and background locations |
`pred_end_bg.csv` | Environmental predictor values associated with the modelling locations |
`folds.csv` | Five spatial cross-validation folds generated using the k-fold Nearest Neighbour Distance Matching (kNNDM) approach |
`sp_list.csv` | List of species included in the modelling analysis |
`species_summary.csv` | Summary of the modelled species, including scientific name, occurrence class, life form, chorotype, and number of occurrence records |

These processed files provide the data required for the model development and evaluation procedures described in the manuscript.

### 3. raster_for_predict

This archive contains the environmental raster layers used to generate spatial predictions under current and future climate conditions.

The raster layers include:

- Current climatic conditions.
- Three future Shared Socioeconomic Pathway (SSP) scenarios: SSP1-2.6, SSP3-7.0, and SSP5-8.5.
- Climate projections from five Global Climate Models (GCMs) for the future scenarios.

All raster layers have a spatial resolution of 10 km and are masked and cropped to the boundaries of Iran.

The future environmental rasters were scaled using the mean and standard deviation of the corresponding original current-climate environmental layers. This ensured that the same scaling parameters were applied to current and future predictors during model prediction.

## Data preparation and availability

The `01_data_preparation.R` script documents the data-preparation workflow. This workflow includes raster aggregation, scaling, masking and cropping, extraction of environmental predictor values for occurrence locations, and generation of the spatial cross-validation folds using the kNNDM approach.

However, because `data_End_LF.csv` is not included in the public repository, some steps of this script cannot be independently reproduced using the publicly available files alone.

The processed datasets in `imported_data.rar` and the prediction-ready environmental rasters in `raster_for_predict.rar` are provided to support reproduction of the subsequent model development, evaluation, and spatial prediction procedures.

The environmental predictor datasets were obtained from the sources described in the Supplementary Information of the associated manuscript. Further details about the original environmental datasets and their processing are provided there.

For access to the original dataset (`data_End_LF.csv`), please contact the corresponding author. (s.ramzi91@gmail.com)

