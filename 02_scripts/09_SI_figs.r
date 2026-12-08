# ============================================================================
##  figures of supplementary information
# ============================================================================
# libraries

library(terra)
library(ggplot2)
library(tidyterra)
library(sf)




### 



#load species data
occ <- read.csv("data/data_End_LF.csv")
community_end <- read.csv("data/community_end.csv")
bg_points <- read.csv("data/bg_data.csv")

length(community_end$new_x)

# convert to sf
occ_sf <- st_as_sf(occ, coords = c("x", "y"), crs = 4326)
community_end_sf <- st_as_sf(community_end, coords = c("new_x", "new_y"), crs = 4326)
bg_point_sf <- st_as_sf(bg_points, coords = c("new_x", "new_y"), crs = 4326)


plot (bg_point_sf)

# projected crs
lambert_crs <- "+proj=lcc +lat_1=33 +lat_2=45 +lat_0=39 +lon_0=53 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
occ_lcc <- st_transform(occ_sf, crs = lambert_crs)

community_end_sf_lcc <- st_transform(community_end_sf, crs = lambert_crs)

bg_point_lcc <- st_transform(bg_point_sf, crs = lambert_crs)

iran <- vect(
  "D:/E/GIS/IRAN-GIS/IRAN BOUNDRY.shp"
)

ir_br_lcc <- project(iran, lambert_crs)

mess_ssp5 <- rast("outputs/mess_maps/MESS_fut8.5.tif")

mess_lcc_ssp5 <- project(mess_ssp5, lambert_crs)
novel_binary_5 <- mess_lcc_ssp5 < 0

novel_plg_5 <- as.polygons(novel_binary_5, dissolve = TRUE)  # dissolve to merge adjacent cells
novel_plg_5 <- st_as_sf(novel_plg_5)
novel_plg_5 <- novel_plg_5[novel_plg_5$MESS_fut8.5 ==1, ]  # Keep only the novel condition (1 = MESS < 0)

terra::plot (novel_plg_5)

print (novel_plg_5)


print(names(novel_plg_5))

#figure S1
point_fig <- ggplot() +
  geom_sf(data = occ_lcc, color = "#053061", size = 0.3) +
  geom_sf(data = community_end_sf_lcc, color = "yellow", size = 0.3) + #alpha = 0.3
  geom_sf(data = ir_br_lcc, fill = NA, color = "black") +
  geom_sf(data = novel_plg_5, fill = NA, color = "brown", linewidth = 0.3) + #novel area from mess (section5 spatial analysis)
  coord_sf(crs = lambert_crs) +
  theme_minimal() +
  labs(title = "")


ggsave("Figures/figS1_point3.png", point_fig, width = 6, height = 5, dpi = 300, bg= "white")


#bg_point_sf

#figure S2
bg_point_fig <- ggplot() +
  geom_sf(data = bg_point_lcc, color = "brown", size = 0.3) +
  geom_sf(data = ir_br_lcc, fill = NA, color = "black") +
  geom_sf(data = novel_plg_5, fill = NA, color = "blue", linewidth = 0.3) + #novel area from mess (section5 spatial analysis)
  coord_sf(crs = lambert_crs) +
  theme_minimal() +
  labs(title = "")

ggsave("Figures/figS2_bg_points.png", bg_point_fig, width = 6, height = 5, dpi = 300, bg= "white")

plot (bg_point_fig)


# ============================================================================
# Fgiure S8. MESS 3-panel figure
# ============================================================================

library(ggplot2)
library(tidyterra)
library(terra)
library(patchwork)

# mess1 <- rast("outputs/mess_maps/MESS_fut2.6.tif")
# mess3 <- rast("outputs/mess_maps/MESS_fut3.4.tif")
# mess5 <- rast("outputs/mess_maps/MESS_fut8.5.tif")

# mess1_lcc <- project(mess1, lambert_crs)
# mess3_lcc <- project(mess3, lambert_crs)
# mess5_lcc <- project(mess5, lambert_crs)

names(mess1_lcc) <- "MESS"
names(mess3_lcc) <- "MESS"
names(mess5_lcc) <- "MESS"

# Find global limits
global_vals <- c(
  values(mess1_lcc),
  values(mess3_lcc),
  values(mess5_lcc)
)
global_vals <- global_vals[!is.na(global_vals)]
max_abs <- max(abs(global_vals))
limits <- c(-max_abs, max_abs)

# Create plots
create_mess_plot <- function(raster, title) {
  ggplot() +
    geom_spatraster(data = raster) +
    scale_fill_gradient2(
      low = "#d73027",   # Red d73027
      mid = "#f7f7f7",   # White
      high = "#4575b4",  # Blue
      midpoint = 0,
      limits = limits,
      oob = scales::squish,
      na.value = "white",
      name = "MESS",
      breaks = c(limits[1], 0, limits[2]),
      labels = c(round(limits[1], 0), "0", round(limits[2], 0))
    ) +
    labs(title = title) +
    theme_minimal() +
    theme(
      legend.position = "none",
      axis.title = element_blank(),
      axis.text = element_blank(),
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      plot.margin = margin(5, 5, 5, 5)
    )
}

p1_mess <- create_mess_plot(mess1_lcc, "SSP1-2.6")
p2_mess <- create_mess_plot(mess3_lcc, "SSP3-7.0")
p3_mess <- create_mess_plot(mess5_lcc, "SSP5-8.5")

# Extract legend from one plot
legend_plot <- ggplot() +
  geom_spatraster(data = mess1_lcc) +
  scale_fill_gradient2(
    low = "#d73027",
    mid = "#f7f7f7",
    high = "#4575b4",
    midpoint = 0,
    limits = limits,
    oob = scales::squish,
    name = "MESS",
    breaks = c(limits[1], 0, limits[2]),
    labels = c(round(limits[1], 0), "0", round(limits[2], 0))
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    legend.key.width = unit(3, "cm"),
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 10)
  )

legend <- cowplot::get_legend(legend_plot)

# Combine
figS_mess <- (p1_mess | p2_mess | p3_mess) /
  legend +
  plot_annotation(
    #title = "Multivariate Environmental Similarity Surface (MESS)",
    theme = theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold")
    )
  ) +
  plot_layout(heights = c(10, 1))

# Display
print(figS_mess)

# Save
ggsave("Figures/MESS_3panel.png", 
       figS_mess, 
       width = 12, 
       height = 6, 
       dpi = 300)



#===================== KDE figure

kde_g <- terra::rast("outputs/KDE.tif")

kde_lcc <- project(kde_g, lambert_crs)

kde_figS4 <- ggplot() +
  geom_spatraster(data = kde_lcc) +
  scale_fill_viridis_c(option = "turbo", name = "Density", na.value = NA, 
                       ) +
  #labs(title = "c") +
  coord_sf(crs = lambert_crs) +  # or use coord_equal() if no sf geometries are used
  theme_minimal() +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(size = 20, face = "bold")
  )


ggsave("Figures/kde_figS4.png", kde_figS4, width = 7, height = 4, dpi = 300, bg= "white")


#==================================================================================================
# figure S10 Mean permutation importance
#==================================================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

im <- read.csv("outputs/species_importance_cv.csv") #this is result of calculating importance value in CV

#bio15	bio17	bio19	bio3	bio5	bio7	nitrogen	north	ph	sand	tpi	twi


# Variable groups
clim_vars <- c('Feature_1', 'Feature_2', 'Feature_3', 'Feature_4', 'Feature_5', 'Feature_6')
soil_vars <- c('Feature_7', 'Feature_9', 'Feature_10')
topo_vars <- c('Feature_8', 'Feature_11', 'Feature_12')

predictor_labels <- c(
  Feature_1 = "BIO15", 
  Feature_2 = "BIO17",
  Feature_3 = "BIO19",
  Feature_4 = "BIO3",
  Feature_5 = "BIO5",
  Feature_6 = "BIO7",
  Feature_7 = "Nitrogen",
  Feature_8 = "Northness",
  Feature_9 = "pH", 
  Feature_10 = "Sand", 
  Feature_11 = "TPI",
  Feature_12 = "TWI"
)


# Assign group to each variable
var_groups <- data.frame(
  Predictor = c(clim_vars, soil_vars, topo_vars),
  Group = c(rep("Climate", length(clim_vars)),
            rep("Soil", length(soil_vars)),
            rep("Topography", length(topo_vars)))
)

ordered_labels <- c(
  predictor_labels[clim_vars],
  predictor_labels[soil_vars],
  predictor_labels[topo_vars]
)


# Define life forms
life_forms <- c('Phanerophyte', 'Chamaephyte', 'Hemicryptophyte', 'Geophyte', 'Therophyte')


# Reshape to long format, add custom label and group, and order levels
long_data <- im %>%
  pivot_longer(cols = -c(species_name, life_form), names_to = "Predictor", values_to = "Importance") %>%
  mutate(
    PredictorLabel = predictor_labels[Predictor],  # Add new labels
    Group = case_when(
      Predictor %in% clim_vars ~ "Climate",
      Predictor %in% soil_vars ~ "Soil",
      Predictor %in% topo_vars ~ "Topography"
    ),
    PredictorLabel = factor(PredictorLabel, levels = ordered_labels)  # Set the order
  )




# Define colors
group_colors <- c('Climate' = '#1f77b4', 'Soil' = '#ff7f0e', 'Topography' = '#2ca02c')

# Jitter plot for all species
im_plot <- ggplot(long_data, aes(x = PredictorLabel, y = Importance, color = Group)) +
  geom_jitter(width = 0.2, alpha = 0.6) +
  geom_boxplot(outlier.shape = NA, fill = NA, alpha = 1, color = 'black') +
  scale_color_manual(values = group_colors) + 
  labs(title = 'All species', y = 'Importance', x = '') +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 22, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 16, color = "black"),
    axis.text.y = element_text(size = 16, color = "black"),
    axis.title = element_text(size = 16, face = "bold"),
    legend.position = 'none'
  )


# Function to create a plot for a single life form
create_im_plot <- function(lf) {
  data_subset <- subset(long_data, life_form == lf)
  
  ggplot(data_subset, aes(x = PredictorLabel, y = Importance, color = Group)) +
    geom_jitter(width = 0.2, alpha = 0.6) +
    geom_boxplot(outlier.shape = NA, fill = NA, alpha = 1, color = 'black') +
    scale_color_manual(values = group_colors) +
    labs(title = lf, y = 'Importance', x = '') +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 22, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 16),
      axis.text.y = element_text(size = 16),
      axis.title = element_text(size = 16, face = "bold"),
      legend.position = 'none'
    )
}

# Create individual plots for each life form
im_lf <- lapply(life_forms, create_im_plot)


##combine all plots

final_im <- wrap_plots(im_plot, im_lf[[1]], im_lf[[2]], im_lf[[3]], im_lf[[4]], im_lf[[5]], ncol = 2)


print(final_im)


# Save 
ggsave('Figures/importanc_cv.png', plot = final_im, width = 15, height = 12, units = "in",  dpi = 300)



#=====================================

uncertaninty

#===========================================

list.files("outputs/richness_maps/uncertainty")
# ============================================================================
# Figure S11. 4-PANEL UNCERTAINTY FIGURE (CV) - CURRENT + SSP1, SSP3, SSP5
# ============================================================================

library(ggplot2)
library(tidyterra)
library(terra)
library(patchwork)
library(cowplot)

#  Lambert CRS
lambert_crs <- "+proj=lcc +lat_1=33 +lat_2=45 +lat_0=39 +lon_0=53 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

# ============================================================================
# Load uncertainty rasters

uncertainty_cur <- rast("outputs/richness_maps/uncertainty/uncertainty_cur.tif")
uncertainty_ssp1 <- rast("outputs/richness_maps/uncertainty/uncertainty_ssp1.tif")
uncertainty_ssp3 <- rast("outputs/richness_maps/uncertainty/uncertainty_ssp3.tif")
uncertainty_ssp5 <- rast("outputs/richness_maps/uncertainty/uncertainty_ssp5.tif")

uncertainty_cur <- mask(uncertainty_cur, mask_layer)
uncertainty_ssp1 <- mask(uncertainty_ssp1, mask_layer)
uncertainty_ssp3 <- mask(uncertainty_ssp3, mask_layer)
uncertainty_ssp5 <- mask(uncertainty_ssp5, mask_layer)




plot (uncertainty_cur)


# ============================================================================
# Project to Lambert CRS

uncertainty_cur_lcc <- project(uncertainty_cur, lambert_crs)
uncertainty_ssp1_lcc <- project(uncertainty_ssp1, lambert_crs)
uncertainty_ssp3_lcc <- project(uncertainty_ssp3, lambert_crs)
uncertainty_ssp5_lcc <- project(uncertainty_ssp5, lambert_crs)

# Rename layers
names(uncertainty_cur_lcc) <- "CV"
names(uncertainty_ssp1_lcc) <- "CV"
names(uncertainty_ssp3_lcc) <- "CV"
names(uncertainty_ssp5_lcc) <- "CV"

# ============================================================================
 Find common color scale across all maps

all_vals <- c(
  values(uncertainty_cur_lcc),
  values(uncertainty_ssp1_lcc),
  values(uncertainty_ssp3_lcc),
  values(uncertainty_ssp5_lcc)
)

common_min <- min(all_vals, na.rm = TRUE)
common_max <- max(all_vals, na.rm = TRUE)

cat("Common CV range:", common_min, "to", common_max, "\n")

# ============================================================================
# Create plotting function

create_uncertainty_plot <- function(raster, title) {
  ggplot() +
    geom_spatraster(data = raster) +
    scale_fill_viridis_c(
      option = "turbo",
      name = "CV (%)",
      na.value = NA,
      limits = c(common_min, common_max),
      breaks = round(seq(common_min, common_max, length.out = 5), 1)
    ) +
    coord_sf(crs = lambert_crs) +
    ggtitle(title) +
    theme_minimal() +
    theme(
      legend.position = "right",
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.margin = margin(5, 5, 5, 5)
    )
}

# ============================================================================
# Create individual plots


library(ggplot2)
p_cur <- create_uncertainty_plot(uncertainty_cur_lcc, "Current")
p_ssp1 <- create_uncertainty_plot(uncertainty_ssp1_lcc, "SSP1-2.6")
p_ssp3 <- create_uncertainty_plot(uncertainty_ssp3_lcc, "SSP3-7.0")
p_ssp5 <- create_uncertainty_plot(uncertainty_ssp5_lcc, "SSP5-8.5")

# ============================================================================
# Combine using patchwork

figure_unc <- (p_cur | p_ssp1) / (p_ssp3 | p_ssp5) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "right",
    legend.box.margin = margin(0, 0, 0, 0, "pt"),
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 10)
  )

# Display
print(figure_unc)

# ============================================================================
# Save
# ============================================================================

ggsave("Figures/Figure_Uncertainty_new2.png",
       figure_unc,
       width = 14,
       height = 10,
       dpi = 300)

cat("Figure saved: outputs/figures/Figure_Uncertainty_4panel.png\n")


#### Figure S16-S18


library(terra)

## pecies that have highest loading in PC1-PC3 
species_list <- c(
  "Fortuynia_garcinii", "Astragalus_anserinaefolius", "Astragalus_laristanicus",
  "Bufonia_kotschyana", "Astragalus_vegetus", "Linaria_elymaitica",
  "Glaucium_contortuplicatum", "Alcea_wilhelminae", "Halimocnemis_mamamensis",
  "Astragalus_myriacanthus", "Cousinia_farsistanica", "Astragalus_cephalanthus",
  "Helianthemum_assadii", "Convolvulus_gonocladus", "Hyoscyamus_tenuicaulis",
  "Astragalus_pellitus", "Tragopogon_jezdianus", "Jurinea_radians"
)

for (sp in species_list) {
  
  # Check if species exists
  if (!sp %in% names(species_stack) | !sp %in% names(species_stack_ssp5)) {
    print(paste("WARNING:", sp, "not found in both stacks - skipping"))
    next
  }
  
  # Save as PNG (wider for side by side)
  png(paste0(sp, "_current_future.png"), 
      width = 1600, height = 600)
  
  # Side-by-side layout
  par(mfrow = c(1, 2))
  
  # Current
  plot(species_stack[[sp]], 
       zlim = c(0, 1),
       main = paste(sp, "(Current)"),
       cex.main = 1.2)
  
  # Future (SSP5)
  plot(species_stack_ssp5[[sp]], 
       zlim = c(0, 1),
       main = paste(sp, "(Future - SSP5)"),
       cex.main = 1.2)
  
  dev.off()
  
  print(paste("Done:", sp))
}


###