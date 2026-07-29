**Climate-driven floristic homogenization threatens a global biodiversity darkspot**

Using a multi-species deep learning framework applied to over a thousand endemic vascular plant species, we identify pronounced future range contraction, reduced floristic differentiation, and emerging large-scale compositional homogenization. These findings suggest that climate change may erode long-standing biogeographic structure in regions where evolutionary history and environmental heterogeneity have generated exceptional endemism.

***

Data Structure
The final dataset used for model training/import is stored in the data/imported_data/ folder.

Note: This dataset does not include X/Y coordinate columns.

----
Community data (with and without -bg and spfold variants) is available in the data/ folder.

These files include X/Y coordinate columns for spatial reference.

predictors file (pred) are provided in data/ folder that the rows corresponds to the matching rows in the community dataset.

_____

The richness prediction results using the new dataset (with duplicated records cleaned) for 1,095 species are shown below, using the same model settings as before:

<img width="960" height="355" alt="rich_new_R" src="https://github.com/user-attachments/assets/d7290774-76b7-43e4-8e79-cfb4c289fb38" />


loss per epoch for new data.

<img width="569" height="432" alt="image" src="https://github.com/user-attachments/assets/efa10a0f-daa0-4d78-999c-9a000b9eecbc" />
