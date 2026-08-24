**Climate-driven floristic homogenization threatens a global biodiversity darkspot**

Using a multi-species deep learning framework applied to over a thousand endemic vascular plant species, we identify pronounced future range contraction, reduced floristic differentiation, and emerging large-scale compositional homogenization. These findings suggest that climate change may erode long-standing biogeographic structure in regions where evolutionary history and environmental heterogeneity have generated exceptional endemism.

***
### Code organization

The repository contains the following scripts and notebooks:

* **`Data_preparation`**: Includes the import and preparation of species and environmental data, preparation of future climate rasters, creation of the KDE raster, background-point selection, predictor correlation and VIF analysis, and spatial fold generation.

* **`multi_sp_DL.ipynb`**: Includes multilabel random cross-validation and spatial cross-validation, as well as calculation of species-level AUC and variable importance.

* **`final_fit_prediction.ipynb`**: Includes final fitting of the multispecies deep-learning model and prediction of the geographic distribution of each species.

* **`Spatial_analysis.R`**: Includes calculation of mean predictions across model runs and climate models (GCMs), generation of species richness maps, estimation of uncertainty across model runs and GCMs, MESS analysis, and PCA of species-distribution rasters.

* **`Figures.R`**: Includes code for generating Figure 2, including PCA of environmental variables and visualization of species richness in geographic and environmental space.

* **`life_forms_figs.R`**: Includes code for generating life-form rasters, changes in species richness, Figures 3–4, and Figures S12–S14.

* **`PCA_species.R`**: Includes code for generating Figure 5, Figure S15, and Table S4.

* **`SI_figures`**: Contains the code used to generate the remaining supplementary figures.


