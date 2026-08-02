# ============================================================
# 04. Ensemble Species Predictions
#
# Purpose:
# Calculate the ensemble mean and standard deviation of
# predicted habitat suitability for each species from
# five independent deep learning runs.
#
# Outputs:
#   - Current climate
#   - Future climate (all GCMs combined)
#
# The standard deviation represents the uncertainty among
# repeated model runs.
# ============================================================


# ============================================================
# Load packages
# ============================================================

library(terra)

# ============================================================
# Define directories
# ============================================================

base_path <- "data/DL_predictions"

output_path <- "output/final_ensemble"

rounds <- paste0("round", 1:5)

current_folder <- "current"

future_gcms <- c(
  "cm6a",
  "esm1",
  "esm2",
  "gfdl",
  "ukesm"
)



















library(terra)

ras_dl <- list.files(
  path = "predicted_sp_map_2/", 
  pattern = "\\.tif$", 
  full.names = TRUE
)


all_ras_dl<- rast(ras_dl)
richness_cur <- sum(all_ras_dl, na.rm = TRUE)

plot (richness_cur)
print (richness_cur)

richness_end_dl <- mask(richness_end_dl, mask_layer)

writeRaster(richness_end_dl, filename = "output/final_ens_10km/raster_result/rich_cur_10km_fut_ens.tiff", overwrite=TRUE)



ras_dl <- list.files(
  path = "predicted_sp_map/fut/", 
  pattern = "\\.tif$", 
  full.names = TRUE
)


all_ras_dl<- rast(ras_dl)
richness_fut <- sum(all_ras_dl, na.rm = TRUE)

plot (richness_fut)
print (richness_fut)


#--------------------------------------------------------------


lambert_crs <- "+proj=lcc +lat_1=33 +lat_2=45 +lat_0=39 +lon_0=53 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

richness_fu <- rast("D:/Thesis/Endemic/SDM_endemic/final_single_SDM/output/final_ens_10km/raster_result/rich_cur_10km_fut_ens.tiff")


r.pat <- rast("data/raster_for_predict/bio3.tif")

plot (richness_fut)
richness_cur <- terra::mask (richness_cur, r.pat)
richness_fut <- terra::mask (richness_fut, r.pat)

richness_lcc <- project(richness_cur, lambert_crs)

plot (richness_fut_lcc)

richness_fut_lcc <- project(richness_fut, lambert_crs)



# Combine values from both current and future richness rasters
all_vals <- c(values(richness_lcc), values(richness_fut_lcc))
common_min <- min(all_vals, na.rm = TRUE)
common_max <- max(all_vals, na.rm = TRUE)

library(tidyterra)
library(ggplot2)


rich_cur_fig4c <- ggplot() +
  geom_spatraster(data = richness_lcc) +
  scale_fill_viridis_c(option = "turbo", name = "Richness", na.value = NA, 
                       limits = c(common_min, common_max)) +
  #labs(title = "c") +
  coord_sf(crs = lambert_crs) +  # or use coord_equal() if no sf geometries are used
  theme_minimal() +
  theme(
    #legend.position = "none",
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(size = 20, face = "bold")
  )

print(rich_cur_fig4c)

##### panel d

richness_fu <- rast("D:/Thesis/Endemic/SDM_endemic/final_single_SDM/output/final_ens_10km/raster_result/rich_cur_10km_fut_ens.tiff")

mess <- rast("D:\\Thesis\\Endemic\\SDM_endemic\\final_single_SDM\\mess_map.tif")

mess_lcc <- project(mess, lambert_crs)
novel_binary <- mess_lcc < 0

novel_plg <- as.polygons(novel_binary, dissolve = TRUE)  # dissolve to merge adjacent cells
novel_plg <- st_as_sf(novel_plg)
novel_plg <- novel_plg[novel_plg$mess_map == 1, ]  # Keep only the novel condition (1 = MESS < 0)

terra::plot (novel_plg)

novel_plg$geometry
novel_plg$mess_map


richness_fut_lcc <- project(richness_fu, lambert_crs)

rich_fut_fig4d <- ggplot() +
  geom_spatraster(data = richness_fut_lcc) +
  scale_fill_viridis_c(option = "turbo", name = "Richness", na.value = NA,
                       limits = c(common_min, common_max)) +
  #geom_sf(data = novel_plg, fill = NA, color = "black", linewidth = 0.6) +  # boundary overlay
  #labs(title = "d") +
  coord_sf(crs = lambert_crs) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(size = 20, face = "bold")
  )

print(rich_fut_fig4d)

library(RColorBrewer)
library(grid)

figure4 <- plot_grid(
  #pca_biplot_env, pca_rich,
  rich_cur_fig4c, rich_fut_fig4d,
  labels = c("a", "b"), # optional subplot labels
  label_size = 16, 
  ncol = 1
)
figure4 <- plot_grid(rich_cur_fig4c, rich_fut_fig4d, ncol = 2)

library(patchwork)

figure4 <- (rich_cur_fig4c | rich_fut_fig4d)

figure4

