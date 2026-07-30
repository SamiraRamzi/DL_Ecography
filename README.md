**Climate-driven floristic homogenization threatens a global biodiversity darkspot**

Using a multi-species deep learning framework applied to over a thousand endemic vascular plant species, we identify pronounced future range contraction, reduced floristic differentiation, and emerging large-scale compositional homogenization. These findings suggest that climate change may erode long-standing biogeographic structure in regions where evolutionary history and environmental heterogeneity have generated exceptional endemism.

***
🟡 **Questions and Issues** 🟡

I have tested various settings in blockCV [different sizes (less and more than 200 km), selection (random, systematic) and folds (5, 4 folds)], but in all cases, many species still do not occur in both training and test folds.
Now I have the following questions:
1.	Is spatial CV the best choice for our work? or our initial random CV is reasonable?
2.	Can we include only species with a higher number of occurrences (e.g., a threshold of 20 records instead of the current 5 occurrences) in cross-validation, and then fit the final model on the full species dataset (including low-occurrence species)?
Would this approach be methodologically acceptable?
3.	Are there alternative strategies to arrange spatial folds that could ensure a more balanced distribution of occurrences across training and test sets for all species?


***

⚪ Data Structure

The final dataset used for model training/import is stored in the data/imported_data/ folder.

Note: This dataset does not include X/Y coordinate columns.

----
Community data (with and without -bg and spfold variants) is available in the data/ folder.

These files include X/Y coordinate columns for spatial reference.

predictors file (pred) are provided in data/ folder that the rows corresponds to the matching rows in the community dataset.

_____

✅ The richness prediction results using the new dataset (with duplicated records cleaned) for 1,095 species are shown below, using the same model settings as before (our weighted loss function and with 30 epoch):

<img width="960" height="355" alt="rich_new_R" src="https://github.com/user-attachments/assets/d7290774-76b7-43e4-8e79-cfb4c289fb38" />


loss per epoch for new data.

<img width="569" height="432" alt="image" src="https://github.com/user-attachments/assets/efa10a0f-daa0-4d78-999c-9a000b9eecbc" />
