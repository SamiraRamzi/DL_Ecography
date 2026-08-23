# =============================================================================
# FIGURE 2: Richness Maps for Current and Future Scenarios (3 SSPs)

# Panel a: PCA biplot of environmental variables
# Panel b: Richness in PC1-PC2 environmental space (NEW)
# Panel c: Current richness map
# Panel d: Future SSP1-2.6 richness map with MESS boundary
# Panel e: Future SSP3-7.0 richness map with MESS boundary
# Panel f: Future SSP5-8.5 richness map with MESS boundary
# =============================================================================


# Load required libraries
library(terra)
library(ggplot2)
library(tidyterra)
library(ggspatial)
library(sf)
library(cowplot)
library(viridis)
library(dplyr)
library(tidyr)
library(ggrepel)

install.packages("ggspatial")

# Set paths
base_dir <- "D:/R_projects/DL_Ecography"  # Adjust to your project path
setwd(base_dir)

# Define paths
richness_dir <- "outputs/richness_maps/richness"
env_dir <- "data/raster_for_predict/env"
output_dir <- "Figures"


# PART 1: LOAD DATA AND SET PROJECTION
# =============================================================================

# Define CRS (Lambert Conformal Conic for Iran)
lambert_crs <- "+proj=lcc +lat_1=33 +lat_2=45 +lat_0=39 +lon_0=53 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

# Load richness rasters
richness_files <- list.files(richness_dir, pattern = "\\.tif$", full.names = TRUE)
richness_names <- c("Current", "SSP1", "SSP3", "SSP5")

richness_rasters <- list()
for (i in seq_along(richness_files)) {
  r <- rast(richness_files[i])
  names(r) <- richness_names[i]
  # Project to Lambert CRS
  richness_rasters[[i]] <- project(r, lambert_crs)
}
names(richness_rasters) <- richness_names

# Load environmental rasters
env_files <- list.files(env_dir, pattern = "\\.tif$", full.names = TRUE)
env_names <- c("BIO15", "BIO17", "BIO19", "BIO3", "BIO5", "BIO7", 
               "Nitrogen", "Northness", "pH", "Sand", "TPI", "TWI")

env_stack <- rast(env_files)

names(env_stack)
names(env_stack) <- env_names


# =============================================================================
# PART 2: PCA ON ENVIRONMENTAL VARIABLES
# =============================================================================

# Perform PCA
pca_env <- terra::prcomp(env_stack)
summary(pca_env)

# Get PCA loadings
pca_loadings <- as.data.frame(pca_env$rotation)
pca_loadings$Variable <- rownames(pca_loadings)
pca_loadings$Contribution <- abs(pca_loadings$PC1) + abs(pca_loadings$PC2)

# Calculate variance explained
var_explained <- summary(pca_env)$importance[2, 1:2] * 100
pc1_var <- round(var_explained[1], 2)
pc2_var <- round(var_explained[2], 2)

# Predict PC1 and PC2 as raster layers
pca_pred <- terra::predict(env_stack, pca_env, index = 1:2)
names(pca_pred) <- c("PC1", "PC2")

# =============================================================================
# PART 3: CREATE PCA BIPLOT PANEL (Top Left)
# =============================================================================

# Create circle for reference
circle <- data.frame(
  x = cos(seq(0, 2 * pi, length.out = 100)),
  y = sin(seq(0, 2 * pi, length.out = 100))
)

# Scaling factor for biplot arrows
scale_factor <- 1.2

# Create readable labels for variables
predictor_labels <- c(
  "BIO3" = "BIO3",
  "BIO5" = "BIO5",
  "BIO7" = "BIO7",
  "BIO15" = "BIO15",
  "BIO17" = "BIO17",
  "BIO19" = "BIO19",
  "pH" = "pH",
  "Sand" = "Sand",
  "Nitrogen" = "Nitrogen",
  "Northness" = "Northness",
  "TPI" = "TPI",
  "TWI" = "TWI"
)

# PCA Biplot
pca_biplot <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", alpha = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", alpha = 0.5) +
  geom_path(data = circle, aes(x = x, y = y), color = "#808080", linetype = "dotted", alpha = 0.6) +
  geom_segment(
    data = pca_loadings, 
    aes(x = 0, y = 0, xend = PC1 * scale_factor, yend = PC2 * scale_factor, color = Contribution),
    arrow = arrow(length = unit(0.2, "cm")), 
    size = 1.2
  ) +
  geom_text_repel(
    data = pca_loadings,
    aes(x = PC1 * scale_factor, y = PC2 * scale_factor, label = predictor_labels[Variable], color = Contribution),
    size = 4.5,
    max.overlaps = 5,
    force = 10,
    force_pull = 3,
    direction = "both",
    box.padding = 0.5,
    segment.size = 0.3,
    seed = 123,
    show.legend = FALSE
  ) +
  scale_color_gradientn(
    colors = c("#F4A3A8", "#E38191", "#AD466C", "#672044"), 
    name = "Contribution"
  ) +
  coord_fixed() +
  labs(
    x = paste0("PC1 (", pc1_var, "% Variance)"),
    y = paste0("PC2 (", pc2_var, "% Variance)")
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 11),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey90"),
    plot.background = element_rect(fill = "white", color = NA),
    legend.position = "none"
  )

print(pca_biplot)



# =============================================================================
# PART 7: SAVE PCA RESULTS FOR REFERENCE
# =============================================================================

# Save PCA loadings
write.csv(pca_loadings, file.path("outputs/pca_loadings_env.csv"), row.names = FALSE)

# Save variance explained
variance_df <- data.frame(
  PC = paste0("PC", 1:length(pca_env$sdev)),
  Standard_Deviation = pca_env$sdev,
  Variance_Explained = summary(pca_env)$importance[2, ] * 100,
  Cumulative_Variance = summary(pca_env)$importance[3, ] * 100
)
write.csv(variance_df, file.path(output_dir, "pca_variance_explained.csv"), row.names = FALSE)


#======================================================
# Panle B

#============================================================

# Get current richness raster
richness_cur <- rast("outputs/richness_maps/richness/richness_cur.tif")

pca_env_df <- as.data.frame(pca_pred, xy = TRUE)
richness_cur_df <- as.data.frame(richness_cur, xy = TRUE)
colnames(richness_cur_df)[3] <- 'Richness'



# Merge data
dat_fig4b <- merge(pca_env_df, richness_cur_df, by = c('x', 'y'))

head(dat_fig4b, 2)

# Remove rows with NA values in PCA or Richness
#dat_fig4b <- dat_fig4b[complete.cases(dat_fig4b), ]

# Define binning parameters
bin_size <- 0.5

# Create bins for PC1 and PC2
dat_fig4b <- dat_fig4b %>%
  mutate(
    PC1_bin = cut(PC1, breaks = seq(min(PC1), max(PC1), by = bin_size), include.lowest = TRUE),
    PC2_bin = cut(PC2, breaks = seq(min(PC2), max(PC2), by = bin_size), include.lowest = TRUE)
  ) %>%
  group_by(PC1_bin, PC2_bin) %>%
  summarise(Richness = max(Richness, na.rm = TRUE), .groups = 'drop')

# Extract bin centers for plotting
dat_fig4b <- dat_fig4b %>%
  mutate(
    PC1_center = as.numeric(sub("^\\((.+),.+\\]$", "\\1", PC1_bin)),
    PC2_center = as.numeric(sub("^\\((.+),.+\\]$", "\\1", PC2_bin))
  )

# Plot as tile grid
pca_rich <- ggplot(dat_fig4b, aes(x = PC1_center, y = PC2_center, fill = Richness)) +
  geom_tile() +
  scale_fill_viridis(option = 'turbo', name = 'Richness') +
  theme_minimal() +
  labs(x = 'PC1', 
       y = 'PC2') + #i remove title = 'b' since i used the  plot_grid finally, it can add labels for each panel
  theme(
    plot.title = element_text(size = 20, face = "bold"),
    axis.title.x = element_text(size = 16),      # Axis label size face= "bold"
    axis.title.y = element_text(size = 16),
    axis.text = element_text(size = 13),
    legend.title = element_text(size = 16, face = "bold"),  # <-- CHANGE THIS
    legend.text = element_text(size = 12),
  )

print(pca_rich)

# =============================================================================
# PART 5: CREATE PANELS C-F - RICHNESS MAPS (NO LEGEND)
# =============================================================================

# Determine common color scale for ALL richness maps
all_map_values <- unlist(lapply(richness_rasters, values))
common_min <- min(all_map_values, na.rm = TRUE)
common_max <- max(all_map_values, na.rm = TRUE)
all_map_values
common_max <- 250
common_min

scenario_labels <- c(
  "Current" = "Current",
  "SSP1" = "Future, SSP2.6",
  "SSP3" = "Future, SSP3-7.0",
  "SSP5" = "Future, SSP5-8.5"
)

# Function to create richness map (NO legend)
create_richness_map <- function(raster_data, title, mess_polygon = NULL) {
  
  p <- ggplot() +
    geom_spatraster(data = raster_data) +
    scale_fill_viridis_c(
      option = "turbo", 
      name = "Richness", 
      na.value = NA,
      limits = c(common_min, common_max),
      oob = scales::squish,
      guide = "none"
    ) +
    labs(title = title) +
    coord_sf(crs = lambert_crs) +
    theme_minimal() +
    theme(
      legend.position = "none",
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      plot.title = element_text(size = 15, face = "bold", hjust = 0.5),
      plot.background = element_rect(fill = "white", color = NA)
    )
  
  # Add MESS boundary if provided
  if (!is.null(mess_polygon)) {
    if (st_crs(mess_polygon) != st_crs(lambert_crs)) {
      mess_polygon <- st_transform(mess_polygon, lambert_crs)
    }
    p <- p +
      geom_sf(data = mess_polygon, 
              fill = NA, 
              color = "black", 
              linewidth = 0.8,
              linetype = "solid")
  }
  
  return(p)
}

# Create maps for each scenario (NO legends)
richness_maps <- list()
for (i in seq_along(richness_names)) {
  scenario <- richness_names[i]
  
  # Get MESS polygon for future scenarios
  mess_poly <- NULL
  if (scenario != "Current") {
    ssp_num <- switch(scenario,
                      "SSP1" = "1",
                      "SSP3" = "3", 
                      "SSP5" = "5")
    poly_name <- paste0("novel_plg_", ssp_num)
    if (exists(poly_name)) {
      mess_poly <- get(poly_name)
    }
  }
  
  p <- create_richness_map(
    richness_rasters[[i]], 
    title = scenario_labels[scenario],
    mess_polygon = mess_poly
  )
  richness_maps[[i]] <- p
}
names(richness_maps) <- richness_names

# =============================================================================
# PART 6: COMBINE PANELS
# =============================================================================

# Row 1: Panel A (PCA) + Panel B (Environmental Space with right legend)
row1 <- plot_grid(
  pca_biplot,
  pca_rich,
  ncol = 2,
  rel_widths = c(1, 1.2),  # Give slightly more space to Panel B for legend
  labels = c("a", "b"),
  label_size = 20
)

# Row 2: Panel C (Current) + Panel D (SSP1)
row2 <- plot_grid(
  richness_maps[["Current"]],
  richness_maps[["SSP1"]],
  ncol = 2,
  rel_widths = c(1, 1),
  labels = c("c", "d"),
  label_size = 20
)

print (row2)

# Row 3: Panel E (SSP3) + Panel F (SSP5)
row3 <- plot_grid(
  richness_maps[["SSP3"]],
  richness_maps[["SSP5"]],
  ncol = 2,
  rel_widths = c(1, 1),
  labels = c("e", "f"),
  label_size = 20
)

print (row3)

# Combine all rows
figure2 <- plot_grid(
  row1,
  row2,
  row3,
  ncol = 1,
  rel_heights = c(1, 1, 1)
)

# =============================================================================
# PART 7: SAVE FIGURE
# =============================================================================

ggsave(
  file.path(output_dir, "Figure4_6panel_with_legend_2.png"),
  plot = figure2,
  width = 13,
  height = 15,
  dpi = 300,
  bg = "white"
)
