
# ============================================================
# RESPONSE CURVE COMPARISON:
# FINAL DEEP LEARNING MODEL VS CONVENTIONAL ENSEMBLE
#
# Ten selected Astragalus species
#
# DL:
#   - Mean response across five final DL models
#   - PDPs generated using 1,000 reference observations
#
# Conventional ensemble:
#   - GLM-Lasso
#   - GAM
#   - GBM
#   - Random Forest
#   - MaxEnt
#
#   Fitted using the ensemble-sdm repository functions
#   Original five spatial folds used for internal tuning
#   Final models fitted using all available observations
#
# Comparison:
#   - Same 1,000 reference observations
#   - Same predictor values/grid
#   - Same species
#   - Same PDP calculation
# ============================================================


# ============================================================
# 0. PACKAGES
# ============================================================

required_packages <- c(
  "dismo",
  "gbm",
  "mgcv",
  "glmnet",
  "Matrix",
  "precrec",
  "ranger",
  "randomForest",
  "ggplot2",
  "dplyr",
  "readr"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}

suppressPackageStartupMessages({
  library(dismo)
  library(gbm)
  library(mgcv)
  library(glmnet)
  library(Matrix)
  library(precrec)
  library(ranger)
  library(randomForest)
  library(ggplot2)
  library(dplyr)
  library(readr)
})


# ============================================================
# 1. SETTINGS
# ============================================================

set.seed(42)

# Directory containing the Python output files
dl_dir <- "./outputs/life_form_response_curves"

# Repository source file
repo_file <- "./models.R"

# Output directory
output_dir <- "./outputs/RC_DL_vs_Ensemble"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Species selected for conventional SDM comparison
species_names <- c(
  "Astragalus_anserinaefolius",
  "Astragalus_brachyodontus",
  "Astragalus_calliphysa",
  "Astragalus_chrysotrichus",
  "Astragalus_huthianus",
  "Astragalus_longicuspis",
  "Astragalus_ochrochlorus",
  "Astragalus_pseudorobustus",
  "Astragalus_punctatus",
  "Astragalus_tenellus"
)

# Models included in the repository ensemble
ensemble_models <- c(
  "GLM",
  "GAM",
  "GBM",
  "RF",
  "Maxent"
)

# Repository RF settings
use_ranger <- TRUE
balance_classes <- TRUE

# Reproducibility
species_seed <- 123


# ============================================================
# 2. LOAD REPOSITORY FUNCTIONS
# ============================================================

if (!file.exists(repo_file)) {
  stop(
    "Repository source file not found: ",
    repo_file
  )
}

source(repo_file)

if (!exists("ensemble") ||
    !exists("predict.ensemble")) {
  stop(
    "The ensemble functions were not loaded correctly."
  )
}

cat("\nRepository functions loaded successfully.\n")


# ============================================================
# 3. LOAD AND FILTER DL RESPONSE CURVES
# ============================================================

dl_file <- file.path(
  dl_dir,
  "species_response_curves2.csv"
)

if (!file.exists(dl_file)) {
  stop("DL response-curve file not found.")
}

dl_curves_all <- read.csv(
  dl_file,
  stringsAsFactors = FALSE
)

required_dl_columns <- c(
  "predictor",
  "value",
  "species",
  "mean_prediction",
  "model_sd"
)

missing_dl_columns <- setdiff(
  required_dl_columns,
  names(dl_curves_all)
)

if (length(missing_dl_columns) > 0) {
  stop(
    "Missing columns in DL response-curve file: ",
    paste(missing_dl_columns, collapse = ", ")
  )
}

# Filter to the ten selected species
dl_curves <- dl_curves_all[
  dl_curves_all$species %in% species_names,
  ,
  drop = FALSE
]

# Check that all ten species are present
missing_dl_species <- setdiff(
  species_names,
  unique(dl_curves$species)
)

if (length(missing_dl_species) > 0) {
  stop(
    "The following selected species are missing from the DL file: ",
    paste(missing_dl_species, collapse = ", ")
  )
}

# Check the number of species
stopifnot(
  length(unique(dl_curves$species)) == length(species_names)
)

cat("\nDL response curves filtered successfully.\n")
cat("Number of selected species:",
    length(unique(dl_curves$species)), "\n")
cat("Number of DL response-curve rows:",
    nrow(dl_curves), "\n")

# Save filtered DL curves
write.csv(
  dl_curves,
  file.path(output_dir, "DL_response_curves_10_species.csv"),
  row.names = FALSE
)


# ============================================================
# 4. LOAD REFERENCE OBSERVATIONS AND PREDICTOR GRIDS
# ============================================================

reference_file <- file.path(
  dl_dir,
  "pdp_reference_observations.csv"
)

grid_file <- file.path(
  dl_dir,
  "pdp_predictor_grids.csv"
)

if (!file.exists(reference_file)) {
  stop(
    "PDP reference observations not found. ",
    "Export them from Python first."
  )
}

if (!file.exists(grid_file)) {
  stop(
    "PDP predictor grids not found. ",
    "Export them from Python first."
  )
}

pdp_reference <- read.csv(
  reference_file,
  check.names = FALSE
)

pdp_grids <- read.csv(
  grid_file,
  check.names = FALSE
)

predictors <- names(pdp_reference)

# Ensure predictor columns are identical
if (!setequal(names(pdp_reference), names(pdp_grids))) {
  stop(
    "Predictor names differ between reference observations ",
    "and predictor grids."
  )
}

# Keep predictor order consistent
pdp_grids <- pdp_grids[, predictors, drop = FALSE]

# Ensure the reference dataset has 1,000 observations
if (nrow(pdp_reference) != 1000) {
  warning(
    "The exported reference dataset contains ",
    nrow(pdp_reference),
    " observations rather than 1,000."
  )
}

# Check that all predictor values are numeric
if (!all(vapply(pdp_reference, is.numeric, logical(1)))) {
  stop("Reference predictors must all be numeric.")
}

if (!all(vapply(pdp_grids, is.numeric, logical(1)))) {
  stop("Predictor grids must all be numeric.")
}

# Check missing values
if (any(!is.finite(as.matrix(pdp_reference)))) {
  stop("Non-finite values found in PDP reference observations.")
}

if (any(!is.finite(as.matrix(pdp_grids)))) {
  stop("Non-finite values found in predictor grids.")
}

cat("\nReference observations:", nrow(pdp_reference), "\n")
cat("Number of predictors:", length(predictors), "\n")


# ============================================================
# 5. PREPARE CONVENTIONAL SDM DATA
# ============================================================

# Environmental predictors
env_x <- as.data.frame(
  env_10[
    ,
    setdiff(names(env_10), "row_id"),
    drop = FALSE
  ]
)

# Community data
comm_y <- as.data.frame(
  community_10[
    ,
    species_names,
    drop = FALSE
  ]
)

# Original spatial folds
if (is.data.frame(fold) && "fold" %in% names(fold)) {
  fold_id <- fold$fold
} else {
  fold_id <- as.numeric(fold)
}

# Check predictor names
if (!setequal(names(env_x), predictors)) {
  stop(
    "Environmental predictor names in env_10 do not match ",
    "the predictors used in the DL model."
  )
}

# Ensure predictor order is identical
env_x <- env_x[, predictors, drop = FALSE]

# Check dimensions and data
stopifnot(
  nrow(env_x) == nrow(comm_y),
  nrow(env_x) == length(fold_id),
  identical(names(comm_y), species_names),
  all(sort(unique(fold_id)) == 1:5),
  all(is.finite(as.matrix(env_x))),
  all(as.matrix(comm_y) %in% c(0, 1))
)

# Check row alignment if row_id is available
if ("row_id" %in% names(env_10) &&
    "row_id" %in% names(community_10)) {

  stopifnot(
    identical(env_10$row_id, community_10$row_id)
  )
}

# Check that reference values are on the same predictor scale
for (p in predictors) {

  range_training <- range(env_x[[p]])
  range_reference <- range(pdp_reference[[p]])

  if (
    range_reference[1] < range_training[1] - 1e-6 ||
    range_reference[2] > range_training[2] + 1e-6
  ) {
    stop(
      "Reference values for ", p,
      " fall outside the training-data range. ",
      "Check predictor scaling and preprocessing."
    )
  }
}

cat("\nConventional SDM data prepared successfully.\n")
cat("Number of observations:", nrow(env_x), "\n")
cat("Number of spatial folds:",
    length(unique(fold_id)), "\n")


# ============================================================
# 6. FUNCTION TO CALCULATE PDP FOR THE ENSEMBLE
# ============================================================

calculate_ensemble_pdp <- function(
    fitted_model,
    reference_data,
    predictor,
    grid_values
) {

  predictions <- numeric(length(grid_values))

  for (k in seq_along(grid_values)) {

    newdata <- reference_data

    # Replace only the focal predictor
    newdata[[predictor]] <- grid_values[k]

    # Predict using the repository ensemble
    pred <- predict(
      fitted_model,
      newdata = newdata,
      type = "response"
    )

    if (length(pred) != nrow(newdata)) {
      stop(
        "Unexpected prediction length for predictor: ",
        predictor
      )
    }

    if (any(!is.finite(pred))) {
      stop(
        "Non-finite predictions for predictor: ",
        predictor
      )
    }

    # Average across reference observations
    predictions[k] <- mean(pred)
  }

  data.frame(
    predictor = predictor,
    value = grid_values,
    ensemble_prediction = predictions
  )
}


# ============================================================
# 7. FIT FINAL ENSEMBLE AND CALCULATE PDPs
# ============================================================

ensemble_curves_list <- list()
model_errors <- list()

fitted_models <- list()

for (i in seq_along(species_names)) {

  sp <- species_names[i]

  cat("\n========================================\n")
  cat("Species", i, "of", length(species_names), ":\n")
  cat(sp, "\n")
  cat("========================================\n")

  # Reproducible seed for each species
  set.seed(species_seed + i)

  # Prepare species-specific training data
  training_data <- data.frame(
    occ = as.numeric(comm_y[[sp]]),
    env_x,
    check.names = FALSE
  )

  # Check presence and background numbers
  n_presence <- sum(training_data$occ == 1)
  n_background <- sum(training_data$occ == 0)

  cat("Presences:", n_presence, "\n")
  cat("Backgrounds:", n_background, "\n")

  if (n_presence == 0 || n_background == 0) {

    model_errors[[sp]] <- data.frame(
      species = sp,
      stage = "Data preparation",
      error = "No presences or no background observations"
    )

    next
  }

  # ----------------------------------------------------------
  # 7.1 FIT FINAL ENSEMBLE
  # ----------------------------------------------------------

  fitted_model <- tryCatch(

    ensemble(
      x = training_data,
      y = "occ",
      fold_ids = fold_id,
      models = ensemble_models,
      use_ranger = use_ranger,
      balance_classes = balance_classes
    ),

    error = function(e) {

      model_errors[[sp]] <<- data.frame(
        species = sp,
        stage = "Ensemble fitting",
        error = conditionMessage(e)
      )

      NULL
    }
  )

  if (is.null(fitted_model)) {
    cat("Ensemble fitting failed for:", sp, "\n")
    next
  }

  fitted_models[[sp]] <- fitted_model

  cat("Final ensemble fitted successfully.\n")

  # ----------------------------------------------------------
  # 7.2 CALCULATE ENSEMBLE PDPs
  # ----------------------------------------------------------

  species_pdp_list <- list()

  pdp_success <- TRUE

  for (p in predictors) {

    cat("Calculating PDP:", p, "\n")

    # Use exact grid values from the DL response curves
    grid_values <- sort(
      unique(
        dl_curves$value[
          dl_curves$species == sp &
          dl_curves$predictor == p
        ]
      )
    )

    if (length(grid_values) == 0) {

      model_errors[[paste(sp, p, sep = "_")]] <- data.frame(
        species = sp,
        stage = "PDP calculation",
        error = paste("No DL grid values for", p)
      )

      pdp_success <- FALSE
      break
    }

    pdp_result <- tryCatch(

      calculate_ensemble_pdp(
        fitted_model = fitted_model,
        reference_data = pdp_reference,
        predictor = p,
        grid_values = grid_values
      ),

      error = function(e) {

        model_errors[[paste(sp, p, sep = "_")]] <<- data.frame(
          species = sp,
          stage = paste("PDP calculation:", p),
          error = conditionMessage(e)
        )

        NULL
      }
    )

    if (is.null(pdp_result)) {
      pdp_success <- FALSE
      break
    }

    pdp_result$species <- sp

    species_pdp_list[[p]] <- pdp_result
  }

  if (pdp_success) {

    ensemble_curves_list[[sp]] <- bind_rows(
      species_pdp_list
    )

    cat("All PDPs calculated successfully for:", sp, "\n")

  } else {

    cat("PDP calculation incomplete for:", sp, "\n")
  }

  # Save fitted model
  saveRDS(
    fitted_model,
    file.path(
      output_dir,
      paste0("ensemble_", sp, ".rds")
    )
  )
}


# ============================================================
# 8. COMBINE AND SAVE ENSEMBLE PDPs
# ============================================================

if (length(ensemble_curves_list) == 0) {
  stop("No ensemble PDPs were successfully generated.")
}

ensemble_curves <- bind_rows(
  ensemble_curves_list
)

write.csv(
  ensemble_curves,
  file.path(
    output_dir,
    "ensemble_response_curves_10_species.csv"
  ),
  row.names = FALSE
)

cat("\nEnsemble response curves saved.\n")


# ============================================================
# 9. SAVE MODEL ERRORS
# ============================================================

if (length(model_errors) > 0) {

  model_errors_df <- bind_rows(
    model_errors
  )

  write.csv(
    model_errors_df,
    file.path(
      output_dir,
      "ensemble_model_errors.csv"
    ),
    row.names = FALSE
  )

  cat("\nSome models or PDPs failed:\n")
  print(model_errors_df)

} else {

  model_errors_df <- data.frame()

  cat("\nNo model or PDP errors recorded.\n")
}


# ============================================================
# 10. PREPARE DATA FOR DL VS ENSEMBLE COMPARISON
# ============================================================

# Keep only species and predictors with successful ensemble PDPs
successful_species <- unique(
  ensemble_curves$species
)

dl_curves_comparison <- dl_curves[
  dl_curves$species %in% successful_species,
  ,
  drop = FALSE
]

# Rename prediction columns
dl_curves_comparison <- dl_curves_comparison %>%
  rename(
    DL_prediction = mean_prediction,
    DL_model_sd = model_sd
  )

# Merge by species, predictor and exact grid value
comparison_curves <- merge(
  dl_curves_comparison,
  ensemble_curves,
  by = c("species", "predictor", "value"),
  all = FALSE
)

# Check matching
if (nrow(comparison_curves) == 0) {
  stop("No matching DL and ensemble response-curve records.")
}

# DL standard deviation ribbon
comparison_curves$DL_lower <- pmax(
  0,
  comparison_curves$DL_prediction -
    comparison_curves$DL_model_sd
)

comparison_curves$DL_upper <- pmin(
  1,
  comparison_curves$DL_prediction +
    comparison_curves$DL_model_sd
)

comparison_curves <- comparison_curves[
  order(
    comparison_curves$species,
    comparison_curves$predictor,
    comparison_curves$value
  ),
]

write.csv(
  comparison_curves,
  file.path(
    output_dir,
    "DL_vs_ensemble_response_curves.csv"
  ),
  row.names = FALSE
)

cat("\nComparison dataset created.\n")
cat("Successful species:",
    length(successful_species), "\n")
cat("Comparison rows:",
    nrow(comparison_curves), "\n")


unique (comparison_curves$predictor)


comparison_curves <- comparison_curves %>%
  mutate(
    predictor = case_match(
      predictor,
      # --- ADD YOUR RENAMING RULES HERE ---
      "bio15"  ~ "BIO15",
      "bio17"  ~ "BIO17",
      "bio19"  ~ "BIO19",
      "bio3"   ~ "BIO3",
      "bio5"   ~ "BIO5",
      "bio7"   ~ "BIO7",
      "nitrogen" ~ "Nitrogen",
      "north"  ~ "North",
      "ph"     ~ "pH",
      "sand"   ~ "Sand",
      "tpi"    ~ "TPI", 
      "twi"    ~ "TWI", # <--- MISSING COMMA WAS HERE
      # ------------------------------------
      .default = predictor 
    )
  )


# ============================================================
# 11. PLOT SPECIES-SPECIFIC RESPONSE CURVES
# ============================================================
library(ggtext)
for (sp in successful_species) {

  plot_data <- comparison_curves[
    comparison_curves$species == sp,
    ,
    drop = FALSE
  ]

  p <- ggplot(
    plot_data,
    aes(x = value)
  ) +

    # DL uncertainty: SD across five final DL models
    geom_ribbon(
      aes(
        ymin = DL_lower,
        ymax = DL_upper
      ),
      fill = "#377EB8",
      alpha = 0.15
    ) +

    # DL mean response
    geom_line(
      aes(
        y = DL_prediction,
        colour = "Deep learning",
        linetype = "Deep learning"
      ),
      linewidth = 0.9
    ) +

    # Conventional ensemble response
    geom_line(
      aes(
        y = ensemble_prediction,
        colour = "Conventional ensemble",
        linetype = "Conventional ensemble"
      ),
      linewidth = 0.9
    ) +

    facet_wrap(
      ~ predictor,
      scales = "free_x",
      ncol = 3
    ) +

    scale_colour_manual(
      values = c(
        "Deep learning" = "#377EB8",
        "Conventional ensemble" = "#D95F02"
      )
    ) +

    scale_linetype_manual(
      values = c(
        "Deep learning" = "solid",
        "Conventional ensemble" = "solid"
      )
    ) +

    coord_cartesian(
      ylim = c(0, 1)
    ) +

    labs(
      title = paste0("*", gsub("_", " ", sp), "*"),
      x = "Predictor value",
      y = "Mean predicted response",
      colour = "Model",
      linetype = "Model"
    ) +

    theme_bw(base_size = 13) +

    theme(
      legend.position = "bottom",
      strip.background = element_rect(
        fill = "grey95"
      ),
      strip.text = element_text(
        face = "bold"
      ),
      plot.title = element_markdown(
        hjust = 0.5,
        size = 14
      )
    )

  ggsave(
    filename = file.path(
      output_dir,
      paste0("RC_comparison_", sp, ".png")
    ),
    plot = p,
    width = 9.5,
    height = 10,
    dpi = 300
  )

#   ggsave(
#     filename = file.path(
#       output_dir,
#       paste0("RC_comparison_", sp, ".pdf")
#     ),
#     plot = p,
#     width = 12,
#     height = 9
#   )
}


# ============================================================
# 12. OPTIONAL: COMBINED SPECIES OVERVIEW
# ============================================================

overview_plot <- ggplot(
  comparison_curves,
  aes(x = value)
) +

  geom_line(
    aes(
      y = DL_prediction,
      colour = "Deep learning"
    ),
    linewidth = 0.6
  ) +

  geom_line(
    aes(
      y = ensemble_prediction,
      colour = "Conventional ensemble"
    ),
    linewidth = 0.6,
    linetype = "dashed"
  ) +

  facet_grid(
    species ~ predictor,
    scales = "free_x"
  ) +

  scale_colour_manual(
    values = c(
      "Deep learning" = "#377EB8",
      "Conventional ensemble" = "#D95F02"
    )
  ) +

  coord_cartesian(
    ylim = c(0, 1)
  ) +

  labs(
    x = "Predictor value",
    y = "Mean predicted response",
    colour = "Model"
  ) +

  theme_bw(base_size = 8) +

  theme(
    legend.position = "bottom",
    strip.text = element_text(size = 7)
  )

ggsave(
  file.path(
    output_dir,
    "RC_comparison_all_species.png"
  ),
  overview_plot,
  width = 18,
  height = 16,
  dpi = 300
)


# ============================================================
# 13. SAVE SESSION INFORMATION
# ============================================================

writeLines(
  capture.output(sessionInfo()),
  file.path(
    output_dir,
    "sessionInfo.txt"
  )
)

cat("\n============================================\n")
cat("RESPONSE-CURVE COMPARISON COMPLETED\n")
cat("============================================\n")

cat(
  "Successful species:",
  paste(successful_species, collapse = ", "),
  "\n"
)

cat(
  "Output directory:",
  output_dir,
  "\n"
)
