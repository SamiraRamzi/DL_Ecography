# ===================================

# data preparing to comprasion models

# =======================================

## data preparing for selected species test (comment 2 of reviewer 3)


library(dplyr)
library(readr)

community <- read_csv(
  "data/imported_data/community_end_bg.csv",
  show_col_types = FALSE,
  name_repair = "minimal"
)

env <- read_csv(
  "data/imported_data/pred_end_bg.csv",
  show_col_types = FALSE
)

# Check dimensions
dim(community)
dim(env)

# Check species and predictor names
names(community)
names(env)

# Check correspondence
stopifnot(nrow(community) == nrow(env))
stopifnot(ncol(env) == 12)

# Add an ID to preserve original row order
community$row_id <- seq_len(nrow(community))
env$row_id <- seq_len(nrow(env))

# Check the last 1000 rows
n_bg <- 1000
n_obs <- nrow(community) - n_bg

bg_check <- community[
  (n_obs + 1):nrow(community),
  setdiff(names(community), "row_id")
]

stopifnot(all(as.matrix(bg_check) == 0))

# Check that environmental data are complete
stopifnot(all(complete.cases(env)))



species_names <- setdiff(names(community), "row_id")

occ_n <- colSums(
  community[seq_len(n_obs), species_names],
  na.rm = TRUE
)

species_summary <- data.frame(
  species = species_names,
  occurrences = as.numeric(occ_n)
) %>%
  mutate(
    occurrence_class = cut(
      occurrences,
      breaks = c(4, 10, 20, 30, 50, Inf),
      labels = c(
        "5-10",
        "11-20",
        "21-30",
        "31-50",
        ">50"
      ),
      right = TRUE
    )
  ) %>%
  arrange(occurrences)

# See the number of species in each class
table(species_summary$occurrence_class)

# Inspect candidate species
species_summary

class (species_summary)

write.csv(species_summary, "data/species_summary.csv", row.names= FALSE)



selected_species <- c(
  "Astragalus_tenellus", "Astragalus_huthianus", "Astragalus_punctatus",
"Astragalus_longicuspis", "Astragalus_ochrochlorus", "Astragalus_pseudorobustus",
"Astragalus_chrysotrichus", "Astragalus_anserinaefolius","Astragalus_calliphysa", "Astragalus_brachyodontus"
)




stopifnot(length(selected_species) == 10)
stopifnot(all(selected_species %in% species_names))

community_10 <- community[
  ,
  c("row_id", selected_species),
  drop = FALSE
]

# Environmental data remain unchanged
env_10 <- env

# Confirm row correspondence
stopifnot(
  identical(community_10$row_id, env_10$row_id)
)

dim(community_10)
dim(env_10)

head(env_10)

fold <- read.csv("data/imported_data/folds.csv")

dim(fold)
head(fold)


# ===========================================================


library(dplyr)
library(readr)
library(pROC)
library(ecospat)
library(maxnet)
library(ranger)
library(pdp)
library(ggplot2)

# Remove row_id from environmental predictors
env_x <- env_10 %>%
  dplyr:: select(-row_id)

# Remove row_id from community matrix
comm_y <- community_10 %>%
  dplyr:: select(-row_id)

# Read original spatial fold assignments
fold <- read.csv("data/imported_data/folds.csv")

# Check dimensions
stopifnot(nrow(env_x) == nrow(comm_y))
stopifnot(nrow(env_x) == nrow(fold))

# Check row correspondence
stopifnot(
  identical(
    community_10$row_id,
    env_10$row_id
  )
)

# Check folds
table(fold$fold)

# Check predictors
stopifnot(all(complete.cases(env_x)))

# Check response values
stopifnot(
  all(as.matrix(comm_y) %in% c(0, 1))
)

# Species names
species_names <- names(comm_y)

# Fold assignments
fold_id <- fold$fold

# Check five folds
stopifnot(
  identical(sort(unique(fold_id)), 1:5)
)

# Background rows
background_rows <- tail(seq_len(nrow(comm_y)), 1000)

# Check background rows
stopifnot(
  all(as.matrix(comm_y[background_rows, ]) == 0)
)

cat("Data preparation completed.\n")




# ============================================================
# CONVENTIONAL SDM COMPARISON
# Repository-based models with nested five-fold spatial CV
#
# Outer CV: original five spatial folds
# Inner CV: the four remaining spatial blocks in each
#           outer training set
#
# Models:
#   1. GLM-Lasso
#   2. GAM
#   3. GBM
#   4. Random Forest (ranger)
#   5. MaxEnt (Java, dismo)
#   6. Ensemble (mean of scaled component predictions)
#
# Evaluation: AUC and continuous Boyce index
# ============================================================


# ------------------------------------------------------------
# 0. PACKAGES AND REPOSITORY FUNCTIONS
# ------------------------------------------------------------

required_packages <- c(
  "dismo",
  "gbm",
  "mgcv",
  "glmnet",
  "Matrix",
  "ranger",
  "precrec",
  "ecospat",
  "pROC"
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

# Load the repository's models.R functions.
# Save the code you pasted from the repository as models_repo.R.
source("models.R")


# ------------------------------------------------------------
# 1. DATA PREPARATION
# ------------------------------------------------------------

species_names <- c(
  "Astragalus_tenellus", "Astragalus_huthianus", "Astragalus_punctatus",
"Astragalus_longicuspis", "Astragalus_ochrochlorus", "Astragalus_pseudorobustus",
"Astragalus_chrysotrichus", "Astragalus_anserinaefolius","Astragalus_calliphysa", "Astragalus_brachyodontus"
)

# Environmental predictors
env_x <- as.data.frame(
  env_10[, setdiff(names(env_10), "row_id"), drop = FALSE]
)

# Selected species responses
comm_y <- as.data.frame(
  community_10[, species_names, drop = FALSE]
)

# Original spatial fold assignments
if (is.data.frame(fold) && "fold" %in% names(fold)) {
  fold_id <- fold$fold
} else {
  fold_id <- as.numeric(fold)
}

predictors <- names(env_x)

# Data checks
stopifnot(
  nrow(env_x) == nrow(comm_y),
  nrow(env_x) == length(fold_id),
  identical(names(comm_y), species_names),
  identical(env_10$row_id, community_10$row_id),
  all(sort(unique(fold_id)) == 1:5),
  all(is.finite(as.matrix(env_x))),
  all(as.matrix(comm_y) %in% c(0, 1))
)

if (is.data.frame(fold) && "row_id" %in% names(fold)) {
  stopifnot(
    identical(fold$row_id, community_10$row_id)
  )
}

# Check the 1,000 appended background observations
background_rows <- tail(seq_len(nrow(comm_y)), 1000)

stopifnot(
  all(as.matrix(comm_y[background_rows, , drop = FALSE]) == 0)
)

cat("Data preparation completed.\n")
cat("Observations:", nrow(env_x), "\n")
cat("Predictors:", length(predictors), "\n")
cat("Species:", length(species_names), "\n")
print(table(fold_id))


# ------------------------------------------------------------
# 2. EVALUATION FUNCTIONS
# ------------------------------------------------------------

calculate_auc <- function(obs, pred) {

  valid <- !is.na(obs) & is.finite(pred)

  obs <- obs[valid]
  pred <- pred[valid]

  if (length(unique(obs)) < 2 ||
      length(unique(pred)) < 2) {
    return(NA_real_)
  }

  tryCatch(
    as.numeric(
      pROC::auc(
        pROC::roc(
          response = obs,
          predictor = pred,
          direction = "<",
          quiet = TRUE
        )
      )
    ),
    error = function(e) NA_real_
  )
}


calculate_boyce <- function(obs, pred) {

  valid <- !is.na(obs) & is.finite(pred)

  obs <- obs[valid]
  pred <- pred[valid]

  # Require at least five test presences
  if (sum(obs == 1) < 5) {
    return(NA_real_)
  }

  if (length(unique(pred)) < 2) {
    return(NA_real_)
  }

  presence_predictions <- pred[obs == 1]

  result <- tryCatch(
    ecospat::ecospat.boyce(
      fit = pred,
      obs = presence_predictions,
      nclass = 0,
      window.w = "default",
      res = 100,
      PEplot = FALSE,
      rm.duplicate = TRUE,
      method = "spearman"
    ),
    error = function(e) NULL
  )

  if (is.null(result) ||
      is.null(result$cor) ||
      length(result$cor) == 0) {
    return(NA_real_)
  }

  value <- as.numeric(result$cor[1])

  if (!is.finite(value)) {
    return(NA_real_)
  }

  value
}


safe_mean <- function(x) {
  if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
}


safe_sd <- function(x) {
  if (sum(!is.na(x)) < 2) NA_real_ else sd(x, na.rm = TRUE)
}


# ------------------------------------------------------------
# 3. CROSS-VALIDATION SETTINGS
# ------------------------------------------------------------

MASTER_SEED <- 123

# Use the five repository model identifiers.
model_ids <- c(
  "GLM",
  "GAM",
  "GBM",
  "RF",
  "Maxent"
)

output_dir <- "SDM_spatial_CV_repository_models"

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

results <- list()
predictions <- list()
model_errors <- list()

result_counter <- 1
prediction_counter <- 1
error_counter <- 1


# ------------------------------------------------------------
# 4. OUTER FIVE-FOLD SPATIAL CROSS-VALIDATION
# ------------------------------------------------------------

for (s in seq_along(species_names)) {

  species <- species_names[s]

  cat("\n")
  cat("====================================================\n")
  cat("Species:", species, "\n")
  cat("====================================================\n")

  response <- as.numeric(comm_y[[species]])

  for (k in 1:5) {

    cat("\n----------------------------------------\n")
    cat("Species:", species, "| Outer fold:", k, "\n")
    cat("----------------------------------------\n")

    # --------------------------------------------------------
    # 4.1 Outer training and test data
    # --------------------------------------------------------

    train_idx <- which(fold_id != k)
    test_idx  <- which(fold_id == k)

    train_data <- data.frame(
      response = response[train_idx],
      env_x[train_idx, , drop = FALSE]
    )

    test_data <- env_x[test_idx, , drop = FALSE]
    test_response <- response[test_idx]

    n_train_pres <- sum(train_data$response == 1)
    n_test_pres <- sum(test_response == 1)
    n_test_bg <- sum(test_response == 0)

    cat("Training presences:", n_train_pres, "\n")
    cat("Test presences:", n_test_pres, "\n")
    cat("Test background:", n_test_bg, "\n")

    if (n_test_pres == 0 || n_test_bg == 0) {
      cat("Fold skipped: test data lack one response class.\n")
      next
    }

    if (length(unique(train_data$response)) < 2) {
      cat("Fold skipped: training data lack one response class.\n")
      next
    }

    # --------------------------------------------------------
    # 4.2 Inner spatial folds
    # --------------------------------------------------------
    #
    # The outer training data contain the four spatial blocks
    # other than the current test block.
    #
    # These four blocks are used as inner CV folds for model
    # tuning. The outer test block is never used for tuning.
    # --------------------------------------------------------

    inner_original_folds <- fold_id[train_idx]

    inner_fold_id <- match(
      inner_original_folds,
      sort(unique(inner_original_folds))
    )

    stopifnot(
      length(inner_fold_id) == nrow(train_data),
      identical(sort(unique(inner_fold_id)), 1:4)
    )

    cat("Inner fold sizes:\n")
    print(table(inner_fold_id))

    # --------------------------------------------------------
    # 4.3 Fit repository models independently
    # --------------------------------------------------------
    #
    # Fitting each component separately allows us to record
    # model-specific failures without losing all other models.
    #
    # Each call uses the repository's own fitting and tuning
    # functions.
    # --------------------------------------------------------

    model_predictions <- list()

    for (m in seq_along(model_ids)) {

      model_id <- model_ids[m]

      cat("\nFitting", model_id, "...\n")

      model_seed <- MASTER_SEED +
        s * 10000 +
        k * 100 +
        m

      set.seed(model_seed)

      fitted_model <- tryCatch(
        ensemble(
          x = train_data,
          y = "response",
          fold_ids = inner_fold_id,
          models = model_id,
          use_ranger = TRUE,
          balance_classes = TRUE
        ),
        error = function(e) {
          message(
            model_id, " fitting error: ",
            conditionMessage(e)
          )
          NULL
        }
      )

      if (is.null(fitted_model)) {

        model_predictions[[model_id]] <-
          rep(NA_real_, nrow(test_data))

        model_error <- paste(
          "Fitting failed for", model_id
        )

      } else {

        # The repository's predict.ensemble method applies
        # the training-based prediction scaling.
        pred <- tryCatch(
          as.numeric(
            predict(
              fitted_model,
              newdata = test_data
            )
          ),
          error = function(e) {
            message(
              model_id, " prediction error: ",
              conditionMessage(e)
            )
            NULL
          }
        )

        if (is.null(pred) ||
            length(pred) != nrow(test_data)) {

          model_predictions[[model_id]] <-
            rep(NA_real_, nrow(test_data))

          model_error <- paste(
            "Prediction failed for", model_id
          )

        } else {

          invalid <- !is.finite(pred) |
            pred < 0 |
            pred > 1

          pred[invalid] <- NA_real_

          model_predictions[[model_id]] <- pred
          model_error <- NA_character_
        }
      }

      # Record model-specific errors
      if (!is.na(model_error)) {

        model_errors[[error_counter]] <- data.frame(
          species = species,
          fold = k,
          model = model_id,
          error = model_error
        )

        error_counter <- error_counter + 1
      }
    }


    # --------------------------------------------------------
    # 4.4 Repository-style ensemble
    # --------------------------------------------------------
    #
    # Each component prediction has been scaled using the
    # corresponding model's training prediction range.
    #
    # The repository averages these scaled component
    # predictions. Here, we only calculate an ensemble when
    # all five components have valid predictions.
    #
    # This avoids silently changing the ensemble composition
    # between folds.
    # --------------------------------------------------------

    pred_matrix <- do.call(
      cbind,
      model_predictions
    )

    colnames(pred_matrix) <- model_ids

    all_models_available <- all(
      vapply(
        model_predictions,
        function(x) {
          length(x) == nrow(test_data) &&
            all(is.finite(x))
        },
        logical(1)
      )
    )

    if (all_models_available) {

      ensemble_pred <- rowMeans(pred_matrix)

    } else {

      ensemble_pred <- rep(
        NA_real_,
        nrow(test_data)
      )

      cat(
        "Ensemble not calculated: ",
        "one or more component models failed.\n",
        sep = ""
      )
    }

    model_predictions$Ensemble <- ensemble_pred


    # --------------------------------------------------------
    # 4.5 Calculate evaluation metrics
    # --------------------------------------------------------

    for (model_name in names(model_predictions)) {

      pred <- model_predictions[[model_name]]

      valid <- is.finite(pred)

      auc <- calculate_auc(
        test_response[valid],
        pred[valid]
      )

      boyce <- calculate_boyce(
        test_response[valid],
        pred[valid]
      )

      results[[result_counter]] <- data.frame(
        species = species,
        fold = k,
        model = model_name,
        n_train_presence = n_train_pres,
        n_test_presence = n_test_pres,
        n_test_background = n_test_bg,
        n_valid_predictions = sum(valid),
        AUC = auc,
        Boyce = boyce
      )

      result_counter <- result_counter + 1

      # Save predictions for this outer test fold
      predictions[[prediction_counter]] <- data.frame(
        species = species,
        fold = k,
        model = model_name,
        row_id = community_10$row_id[test_idx],
        observed = test_response,
        predicted = pred
      )

      prediction_counter <- prediction_counter + 1
    }

    cat("Outer fold", k, "completed.\n")
  }
}


# ------------------------------------------------------------
# 5. COMBINE RESULTS
# ------------------------------------------------------------

results_df <- do.call(rbind, results)

predictions_df <- do.call(rbind, predictions)

if (length(model_errors) > 0) {

  model_errors_df <- do.call(
    rbind,
    model_errors
  )

} else {

  model_errors_df <- data.frame(
    species = character(),
    fold = integer(),
    model = character(),
    error = character()
  )
}


# ------------------------------------------------------------
# 6. SUMMARISE RESULTS
# ------------------------------------------------------------

summary_groups <- split(
  results_df,
  interaction(
    results_df$species,
    results_df$model,
    drop = TRUE
  )
)

summary_df <- do.call(
  rbind,
  lapply(summary_groups, function(x) {

    data.frame(
      species = x$species[1],
      model = x$model[1],

      AUC_mean = safe_mean(x$AUC),
      AUC_sd = safe_sd(x$AUC),
      AUC_n = sum(!is.na(x$AUC)),

      Boyce_mean = safe_mean(x$Boyce),
      Boyce_sd = safe_sd(x$Boyce),
      Boyce_n = sum(!is.na(x$Boyce))
    )
  })
)

rownames(summary_df) <- NULL

summary_df <- summary_df[
  order(summary_df$species, summary_df$model),
]


# ------------------------------------------------------------
# 7. SAVE OUTPUTS
# ------------------------------------------------------------

write.csv(
  results_df,
  file.path(
    output_dir,
    "SDM_spatial_CV_fold_metrics.csv"
  ),
  row.names = FALSE
)

write.csv(
  summary_df,
  file.path(
    output_dir,
    "SDM_spatial_CV_summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  predictions_df,
  file.path(
    output_dir,
    "SDM_spatial_CV_predictions.csv"
  ),
  row.names = FALSE
)

write.csv(
  model_errors_df,
  file.path(
    output_dir,
    "SDM_spatial_CV_model_errors.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------
# 8. FINAL CHECKS
# ------------------------------------------------------------

cat("\n============================================\n")
cat("SPATIAL CROSS-VALIDATION COMPLETED\n")
cat("============================================\n")

cat("Species:", length(unique(results_df$species)), "\n")
cat("Models:", length(unique(results_df$model)), "\n")
cat("Fold-level results:", nrow(results_df), "\n")
cat("Saved predictions:", nrow(predictions_df), "\n")
cat("Recorded model errors:", nrow(model_errors_df), "\n")

cat("\nModel names:\n")
print(unique(results_df$model))

cat("\nAUC summary:\n")
print(
  summary_df[, c(
    "species", "model",
    "AUC_mean", "AUC_sd", "AUC_n"
  )]
)

cat("\nBoyce summary:\n")
print(
  summary_df[, c(
    "species", "model",
    "Boyce_mean", "Boyce_sd", "Boyce_n"
  )]
)

if (nrow(model_errors_df) > 0) {
  cat("\nWARNING: Some model fits or predictions failed.\n")
  print(model_errors_df)
}

cat("\nOutputs saved in:", output_dir, "\n")

# Record software versions for reproducibility
writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo.txt")
)


# ==============================================================
# comprasion AUC of different model in the 10-selected species
# ==============================================================

# ============================================================
# 0. Setup
# ============================================================
library(tidyverse)
library(ggplot2)

# ---- Read + clean ----
dat <- read_csv("SDM_spatial_CV_repository_models/SDM_spatial_CV_fold_metrics.csv") %>%
  mutate(model = if_else(model == "" | is.na(model), "DL_unnamed", model)) %>%
  filter(!is.na(AUC))

# ---- Sanity checks ----
stopifnot("occ" %in% names(dat))          # make sure the column exists
print(table(dat$model, useNA = "ifany"))  # confirm blank model captured
print(sum(is.na(dat$AUC)))                # should be 0

# ---- Build species label with occurrence count ----
# occ must be constant within species; verify then collapse to one label per species
occ_check <- dat %>%
  group_by(species) %>%
  summarise(n_occ_values = n_distinct(occ), occ = first(occ), .groups = "drop")

if (any(occ_check$n_occ_values > 1)) {
  warning("occ is NOT constant within some species — check these rows:")
  print(filter(occ_check, n_occ_values > 1))
}

species_labs <- occ_check %>%
  mutate(species_label = sprintf("%s (n = %d)", species, occ)) %>%
  dplyr:: select(species, species_label)

# Pretty-print species names: replace underscores with spaces (optional)
species_labs <- species_labs %>%
  mutate(species_label = str_replace_all(species_label, "_", " "))

dat <- dat %>%
  left_join(species_labs, by = "species") %>%
  mutate(
    species_label = factor(species_label,
                           levels = species_labs$species_label[order(species_labs$species)]),
    model = factor(model,
                   levels = c("GLM","GAM","GBM","RF","Maxent","Ensemble", "DL"))
  )

# ---- Global palette (reused across plots) ----
model_pal <- c(
  GLM = "#66c2a5", GAM = "#fc8d62", GBM = "#8da0cb", RF = "#e78ac3",
  Maxent = "#a6d854", DL = "#ffd92f", DL_unnamed = "#b3b3b3", Ensemble = "#e5c494"
)

# ============================================================
# 1. HEATMAP of mean AUC (species x model)
# ============================================================
heat_df <- dat %>%
  group_by(species_label, model) %>%
  summarise(mean_AUC = mean(AUC, na.rm = TRUE), .groups = "drop")

p_heat <- ggplot(heat_df, aes(x = model, y = species_label, fill = mean_AUC)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", mean_AUC)), size = 3, color = "black") +
  scale_fill_gradientn(
    colors = c("#d73027","#fee090","#ffffbf","#e0f3f8","#4575b4"),
    limits = c(0.5, 1), oob = scales::squish, name = "Mean AUC"
  ) +
  labs(
    title = "Mean spatial-CV AUC by species and model (5 folds)",
    #subtitle = "Species labels include total occurrence records (n)",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 8),
    panel.grid = element_blank()
  )
print(p_heat)
ggsave("AUC_heatmap.png", p_heat, width = 8, height = 6, dpi = 300)

# ============================================================
# 2. BOXPLOT showing fold variability (facet = species + n)
# ============================================================
p_box <- ggplot(dat, aes(x = model, y = AUC, fill = model)) +
  geom_boxplot(outlier.size = 1, alpha = 0.85) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey40") +
  facet_wrap(~ species_label, ncol = 3, scales = "free_y") +
  scale_fill_manual(values = model_pal, guide = "none") +
  labs(
    title = "AUC across 5 spatial folds, by species and model",
    #subtitle = "Dashed line = 0.5 (random). Wide boxes = unstable folds (small test sets).",
    x = NULL, y = "AUC"
  ) +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(p_box)
ggsave("AUC_boxplot2.png", p_box, width = 10, height = 7, dpi = 300)

# ============================================================
# 3. LINE GRAPH of fold means +/- SE
# ============================================================
summ <- dat %>%
  group_by(species_label, model) %>%
  summarise(mean = mean(AUC, na.rm = TRUE),
            se   = sd(AUC, na.rm = TRUE) / sqrt(n()),
            .groups = "drop")

p_line <- ggplot(summ, aes(x = model, y = mean, group = species_label,
                           color = species_label)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.15, alpha = 0.5) +
  labs(
    title = "Mean AUC ± SE across folds",
    #subtitle = "Species labels include total occurrence records (n)",
    x = NULL, y = "Mean AUC", color = "Species (n)"
  ) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(p_line)
ggsave("AUC_line_SE2.png", p_line, width = 10, height = 6, dpi = 300)
