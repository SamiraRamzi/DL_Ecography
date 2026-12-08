# ============================================================================
# PCA RGB MAPS AND INDIVIDUAL PC MAPS FOR CURRENT + 3 SSPs
# ============================================================================

library(terra)
library(tidyterra)
library(ggplot2)
library(patchwork)
library(cowplot)

# Define Lambert CRS
lambert_crs <- "+proj=lcc +lat_1=33 +lat_2=45 +lat_0=39 +lon_0=53 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

# ============================================================================
# STEP 1: Load PCA rasters
# ============================================================================

pca_cur <- rast("outputs/PCA_sp/pcaRast_cur.tiff")
pca_ssp1 <- rast("outputs/PCA_sp/pcaRast_ssp1.tiff")
pca_ssp3 <- rast("outputs/PCA_sp/pcaRast_ssp3.tiff")
pca_ssp5 <- rast("outputs/PCA_sp/pcaRast_ssp5.tiff")

# ============================================================================
# STEP 2: Project to Lambert CRS
# ============================================================================

pca_cur_lcc <- project(pca_cur, lambert_crs)
pca_ssp1_lcc <- project(pca_ssp1, lambert_crs)
pca_ssp3_lcc <- project(pca_ssp3, lambert_crs)
pca_ssp5_lcc <- project(pca_ssp5, lambert_crs)

# ============================================================================
# STEP 3: Get min/max values from current PCA for consistent stretching
# ============================================================================

minmax_vals <- terra::minmax(pca_cur_lcc)
min_vals <- minmax_vals[1, ]
max_vals <- minmax_vals[2, ]

cat("PCA min values:", min_vals, "\n")
cat("PCA max values:", max_vals, "\n")

# ============================================================================
# STEP 4: Custom stretching function
# ============================================================================

stretch_manual <- function(rast, minv, maxv) {
  scaled <- (rast - minv) / (maxv - minv)
  scaled <- terra::clamp(scaled, 0, 1)
  scaled * 255
}

# ============================================================================
# STEP 5: Apply stretching to all PCA rasters
# ============================================================================

# Function to stretch all 3 PCs
stretch_pca <- function(pca_rast, min_vals, max_vals) {
  pca_str <- rast(pca_rast)
  for(i in 1:3) {
    pca_str[[i]] <- stretch_manual(pca_rast[[i]], min_vals[i], max_vals[i])
  }
  return(pca_str)
}

pca_cur_str <- stretch_pca(pca_cur_lcc, min_vals, max_vals)
pca_ssp1_str <- stretch_pca(pca_ssp1_lcc, min_vals, max_vals)
pca_ssp3_str <- stretch_pca(pca_ssp3_lcc, min_vals, max_vals)
pca_ssp5_str <- stretch_pca(pca_ssp5_lcc, min_vals, max_vals)

# ============================================================================
# STEP 6: Reorder bands for RGB (Red=PC2, Green=PC3, Blue=PC1)
# ============================================================================

reorder_rgb <- function(pca_str) {
  return(c(pca_str[[1]], pca_str[[2]], pca_str[[3]]))
}

pca_cur_rgb <- reorder_rgb(pca_cur_str)
pca_ssp1_rgb <- reorder_rgb(pca_ssp1_str)
pca_ssp3_rgb <- reorder_rgb(pca_ssp3_str)
pca_ssp5_rgb <- reorder_rgb(pca_ssp5_str)

# ============================================================================
# STEP 7: Function to create RGB plot
# ============================================================================

create_rgb_plot <- function(rgb_rast, title) {
  ggplot() +
    geom_spatraster_rgb(data = rgb_rast) +
    coord_sf(crs = lambert_crs) +
    labs(title = title) +
    theme_minimal() +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      plot.margin = margin(2, 2, 2, 2)
    )
}

# ============================================================================
# STEP 8: Create individual RGB plots
# ============================================================================

p_cur <- create_rgb_plot(pca_cur_rgb, "Current")
p_ssp1 <- create_rgb_plot(pca_ssp1_rgb, "SSP1-2.6")
p_ssp3 <- create_rgb_plot(pca_ssp3_rgb, "SSP3-7.0")
p_ssp5 <- create_rgb_plot(pca_ssp5_rgb, "SSP5-8.5")

# ============================================================================
# STEP 9: Combine for main text (2x2 layout)
# ============================================================================

figure_pca_main <- (p_cur | p_ssp1) / (p_ssp3 | p_ssp5) +
  plot_annotation(
    #title = "PCA-based Environmental Space",
    theme = theme(
      plot.title = element_text(hjust = 0.5, size = 20, face = "bold")
    )
  )

# Display
print(figure_pca_main)

# Save
ggsave("Figures/Figure5.png",
       figure_pca_main,
       width = 12,
       height = 10,
       dpi = 300)

cat("Main PCA figure saved: outputs/figures/Figure_PCA_4panel.png\n")

# ============================================================================
# STEP 10: Individual PC maps for supplementary
# ============================================================================

# Extract individual PCs for all scenarios
scenarios <- list(
  cur = pca_cur_lcc,
  ssp1 = pca_ssp1_lcc,
  ssp3 = pca_ssp3_lcc,
  ssp5 = pca_ssp5_lcc
)

# Create stretched versions for each PC
pc_stretched <- list()

for (name in names(scenarios)) {
  pc_stretched[[name]] <- list(
    pc1 = stretch_manual(scenarios[[name]][[1]], min_vals[1], max_vals[1]),
    pc2 = stretch_manual(scenarios[[name]][[2]], min_vals[2], max_vals[2]),
    pc3 = stretch_manual(scenarios[[name]][[3]], min_vals[3], max_vals[3])
  )
}

# ============================================================================
# STEP 11: Function to create individual PC plot
# ============================================================================

create_pc_plot <- function(pc_rast, pc_name, color_vals, title = NULL) {
  p <- ggplot() +
    geom_spatraster(data = pc_rast) +
    scale_fill_gradientn(
      colours = color_vals,
      limits = c(0, 255),
      na.value = "white",
      name = pc_name,
      breaks = c(0, 255),
      labels = c("Low", "High")
    ) +
    coord_sf(crs = lambert_crs) +
    labs(title = title) +
    theme_minimal() +
    theme(
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      legend.position = "right",
      legend.title = element_text(size = 10, face = "bold"),
      legend.text = element_text(size = 8),
      legend.key.height = unit(0.6, "cm"),
      legend.key.width = unit(0.4, "cm"),
      plot.title = element_text(hjust = 0.5, size = 10, face = "bold"),
      plot.margin = margin(2, 2, 2, 2)
    )
  return(p)
}

# Define color schemes
colors_pc1 <- c("#4575b4", "#ffffbf", "#d73027")  # Blue-White-Red
colors_pc2 <- c("#4575b4", "#a6edff", "#00cc00")  # Blue-Cyan-Green
colors_pc3 <- c("#ffffbf", "#33ff00", "#0000ff")  # Yellow-Green-Blue

# ============================================================================
# STEP 12: Create supplementary figure (4 scenarios × 3 PCs = 12 panels)
# ============================================================================

# Create plots for each scenario and PC
plot_list <- list()

scenario_labels <- c("Current", "SSP1-2.6", "SSP3-7.0", "SSP5-8.5")
scenario_names <- c("cur", "ssp1", "ssp3", "ssp5")

for (i in 1:4) {
  name <- scenario_names[i]
  label <- scenario_labels[i]
  
  plot_list[[paste0(name, "_pc1")]] <- create_pc_plot(
    pc_stretched[[name]]$pc1, "PC1", colors_pc1, label
  )
  plot_list[[paste0(name, "_pc2")]] <- create_pc_plot(
    pc_stretched[[name]]$pc2, "PC2", colors_pc2, NULL
  )
  plot_list[[paste0(name, "_pc3")]] <- create_pc_plot(
    pc_stretched[[name]]$pc3, "PC3", colors_pc3, NULL
  )
}

# Arrange in grid: rows = scenarios, columns = PCs
figure_pc_supp <- (
  (plot_list$cur_pc1 + plot_list$cur_pc2 + plot_list$cur_pc3) /
  (plot_list$ssp1_pc1 + plot_list$ssp1_pc2 + plot_list$ssp1_pc3) /
  (plot_list$ssp3_pc1 + plot_list$ssp3_pc2 + plot_list$ssp3_pc3) /
  (plot_list$ssp5_pc1 + plot_list$ssp5_pc2 + plot_list$ssp5_pc3)
) +
  plot_annotation(
    #title = "Principal Components of Environmental Space",
    theme = theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold")
    )
  ) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "bottom",
    legend.box.margin = margin(0, 0, 0, 0)
  )

# Display
print(figure_pc_supp)

# Save
ggsave("Figures/FigureS_PCs_4scenarios.png",
       figure_pc_supp,
       width = 12,
       height = 14,
       dpi = 300)

cat("Supplementary PC figure saved: outputs/figures/FigureS_PCs_4scenarios.png\n")

# ============================================================================
# STEP 13: (Optional) Individual PC plots for just current (if needed)
# ============================================================================

pc_cur1 <- create_pc_plot(pc_stretched$cur$pc1, "PC1", colors_pc1, "Current - PC1")
pc_cur2 <- create_pc_plot(pc_stretched$cur$pc2, "PC2", colors_pc2, "Current - PC2")
pc_cur3 <- create_pc_plot(pc_stretched$cur$pc3, "PC3", colors_pc3, "Current - PC3")

figure_pc_cur <- (pc_cur1 | pc_cur2 | pc_cur3)

ggsave("outputs/figures/FigureS_PCs_current.png",
       figure_pc_cur,
       width = 12,
       height = 4,
       dpi = 300)

cat("All figures saved!\n")




# ============================================================================
# Extract PCA values (one row per pixel, one column per PC)


scenarios <- list(
  current = "outputs/PCA_sp/pcaRast_cur.tiff",
  ssp1 = "outputs/PCA_sp/pcaRast_ssp1.tiff",
  ssp3 = "outputs/PCA_sp/pcaRast_ssp3.tiff",
  ssp5 = "outputs/PCA_sp/pcaRast_ssp5.tiff"
)


scenarios <- list(
  current = pca_cur,
  ssp1 = pca_ssp1,
  ssp3 = pca_ssp3,
  ssp5 = pca_ssp5
)

plot (pca_cur)

scenario_labels <- c("Current", "SSP1-2.6", "SSP3-7.0", "SSP5-8.5")


pca_vals <- list()

for (i in 1:length(scenarios)) {
  name <- names(scenarios)[i]
  pca_rast <- rast(scenarios[[i]])
  pca_vals[[name]] <- terra::as.data.frame(pca_rast, na.rm = TRUE)
  cat("Loaded", name, "-", nrow(pca_vals[[name]]), "pixels\n")
}

# ============================================================================
# STEP 2: Calculate variance for each component


var_metrics <- list()

for (name in names(pca_vals)) {
  var_metrics[[name]] <- apply(pca_vals[[name]], 2, var)
  cat(name, "variances:", round(var_metrics[[name]], 2), "\n")
}


# STEP 3: Calculate total variance for each scenario


total_var <- sapply(var_metrics, sum)
cat("\nTotal variance:\n")
print(round(total_var, 2))

# STEP 4: Calculate reduction relative to current


# Get current variances
current_vars <- var_metrics[["current"]]

# Calculate reductions
reduction <- list()
reduction_pct <- list()

for (name in names(var_metrics)) {
  if (name != "current") {
    reduction[[name]] <- current_vars - var_metrics[[name]]
    reduction_pct[[name]] <- 100 * (current_vars - var_metrics[[name]]) / current_vars
  }
}

pc_names <- paste0("PC", 1:3)

detailed_table <- data.frame(
  Component = pc_names
)

# Add variance for each scenario
for (name in names(var_metrics)) {
  detailed_table[[paste0(toupper(name), " Variance")]] <- round(var_metrics[[name]], 2)
}

# Add reduction from current for each future scenario
for (name in c("ssp1", "ssp3", "ssp5")) {
  detailed_table[[paste0(toupper(name), " Reduction")]] <- round(reduction[[name]], 2)
  detailed_table[[paste0(toupper(name), " Reduction (%)")]] <- round(reduction_pct[[name]], 1)
}

# Add total variance row
total_row <- data.frame(Component = "Total Variance")
for (name in names(var_metrics)) {
  total_row[[paste0(toupper(name), " Variance")]] <- round(total_var[name], 2)
}
for (name in c("ssp1", "ssp3", "ssp5")) {
  total_row[[paste0(toupper(name), " Reduction")]] <- NA
  total_row[[paste0(toupper(name), " Reduction (%)")]] <- NA
}

detailed_table <- rbind(detailed_table, total_row)

print(detailed_table)

write.csv(detailed_table, "outputs/Variance metrics .csv", row.names = FALSE)
