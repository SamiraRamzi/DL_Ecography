# ============================================================
# Ensemble Species Predictions
#
# Calculate the ensemble mean 
# predicted habitat suitability for each species from
# five independent deep learning runs.
#
# Outputs:
#   - Current climate
#   - Future climate  SSP1 (all GCMs combined)
#   - Future climate  SSP3 (all GCMs combined)
#   - Future climate  SSP5 (all GCMs combined)
# ============================================================


# ============================================================================
# 01. CALCULATE MEAN & SD FOR CURRENT AND 3 FUTURE SSPs
# ============================================================================

library(terra)
library(purrr)

# Paths
base_path <- "outputs/predicted_rast/"
output_path <- "outputs/final_ens"

rounds <- paste0("round", 1:5)
current_scenario <- "current"
future_scenarios <- c("cm6a", "esm1", "esm2", "gfdl", "ukesm")

# NEW: Define SSPs
ssps <- c("ssp1", "ssp3", "ssp5")

# Create output folders
dir.create(output_path, showWarnings = FALSE, recursive = TRUE)

# Current output folders
dir.create(file.path(output_path, "current/mean"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_path, "current/sd"), recursive = TRUE, showWarnings = FALSE)

# NEW: Future output folders for each SSP
for (ssp in ssps) {
  dir.create(file.path(output_path, "future", ssp, "mean"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(output_path, "future", ssp, "sd"), recursive = TRUE, showWarnings = FALSE)
}

# Function to calculate mean & SD
calc_mean_sd_species <- function(species_files){
  rasters <- rast(species_files)
  mean_r <- app(rasters, mean, na.rm = TRUE)
  sd_r <- app(rasters, sd, na.rm = TRUE)
  return(list(mean = mean_r, sd = sd_r))
}


urm <- vect("D:\\Thesis\\Endemic\\SDM_endemic\\HSDM\\data\\urmi_shp\\urm.shp")

bio3_ptoj <- rast("data/raster_for_predict/cur_clm/bio3.tif")
urm_ras <- rasterize(urm, bio3_ptoj, field = 1)

mask_layer <- mask(bio3_ptoj, urm_ras, inverse = TRUE)

plot (mask_layer)


# ============================================================================
#Current species rasters (mean & SD across 5 rounds)

# Get species files from first round to get species names
species_files_current <- list.files(file.path(base_path, rounds[1], current_scenario),
                                    pattern = "\\.tif$", full.names = TRUE)

# Get species names from filenames
species_names <- tools::file_path_sans_ext(basename(species_files_current))

cat("Processing current scenario for", length(species_names), "species...\n")

for(sp in species_names){
  
  # Get all rounds for this species
  sp_files <- unlist(lapply(rounds, function(r) {
    list.files(file.path(base_path, r, current_scenario), 
               pattern = paste0("^", sp, "\\.tif$"), full.names = TRUE)
  }))
  
  # Calculate mean & SD
  res <- calc_mean_sd_species(sp_files)
  
  # Apply mask - THIS WAS MISSING!
  res$mean <- terra::mask(res$mean, mask_layer)
  res$sd <- terra::mask(res$sd, mask_layer)
  
  # Save masked rasters
  writeRaster(res$mean, file.path(output_path, "current/mean", paste0(sp, "_mean.tif")), overwrite = TRUE)
  writeRaster(res$sd, file.path(output_path, "current/sd", paste0(sp, "_sd.tif")), overwrite = TRUE)
  
  # Progress
  cat("  Current:", sp, "done\n")
}

cat("Current scenario complete!\n")

# ============================================================================
Future species rasters (mean & SD across rounds × CGMs) for each SSP

for (ssp in ssps) {
  
  cat("\n", "=", 60, "\n")
  cat("Processing SSP:", ssp, "\n")
  cat("=", 60, "\n")
  
  for(sp in species_names) {
    
    # Get all files for this species across rounds and GCMs for this SSP
    sp_files_future <- unlist(lapply(rounds, function(r){
      lapply(future_scenarios, function(f){
        list.files(file.path(base_path, r, ssp, f), 
                   pattern = paste0("^", sp, "\\.tif$"), full.names = TRUE)
      })
    }))
    
    sp_files_future <- unlist(sp_files_future)
    
    # Check if files exist
    if (length(sp_files_future) == 0) {
      cat("  WARNING: No files found for", sp, "in", ssp, "- skipping\n")
      next
    }
    
    # Calculate mean & SD
    res <- calc_mean_sd_species(sp_files_future)
    
    # Apply mask
    res$mean <- mask(res$mean, mask_layer)
    res$sd <- mask(res$sd, mask_layer)
    
    # Save
    writeRaster(res$mean, file.path(output_path, "future", ssp, "mean", paste0(sp, "_mean.tif")), overwrite = TRUE)
    writeRaster(res$sd, file.path(output_path, "future", ssp, "sd", paste0(sp, "_sd.tif")), overwrite = TRUE)
    
    cat("  Future", ssp, ":", sp, "done (from", length(sp_files_future), "files)\n")
  }
}

cat("\n", "=", 60, "\n")
cat("All processing complete!\n")
cat("=", 60, "\n")




# ============================================================================
# 02. CREATE RICHNESS MAPS AND UNCERTAINTY MAPS (CV)
# ============================================================================


library(terra)

# Paths
base_path <- "outputs/predicted_rast/"
richness_output <- "outputs/richness_maps"

# Create output directories
dir.create(richness_output, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(richness_output, "richness"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(richness_output, "uncertainty"), showWarnings = FALSE, recursive = TRUE)

rounds <- paste0("round", 1:5)
scenarios <- c("current", "ssp1", "ssp3", "ssp5")
gcms <- c("cm6a", "esm1", "esm2", "gfdl", "ukesm")

# ============================================================================
 # Calculate richness for all realizations and get mean/SD


calc_richness_uncertainty_direct <- function(base_path, scenario, rounds, gcms = NULL) {
  
  # Get species names from first round
  if (scenario == "current") {
    first_files <- list.files(file.path(base_path, rounds[1], scenario), 
                              pattern = "\\.tif$", full.names = TRUE)
  } else {
    first_files <- list.files(file.path(base_path, rounds[1], scenario, gcms[1]), 
                              pattern = "\\.tif$", full.names = TRUE)
  }
  species_names <- tools::file_path_sans_ext(basename(first_files))
  cat("  Number of species:", length(species_names), "\n")
  
  # Store all richness realizations
  richness_realizations <- list()
  realization_count <- 1
  
  if (scenario == "current") {
    # Current: only across rounds (5 realizations)
    for (r in rounds) {
      cat("    Processing round:", r, "\n")
      
      # Get all species files for this round
      sp_files <- list.files(file.path(base_path, r, scenario), 
                             pattern = "\\.tif$", full.names = TRUE)
      
      if (length(sp_files) == 0) {
        cat("      Warning: No files found for", r, scenario, "\n")
        next
      }
      
      # Calculate richness for this realization
      richness_stack <- rast(sp_files)
      richness_realizations[[realization_count]] <- sum(richness_stack, na.rm = TRUE)
      realization_count <- realization_count + 1
    }
  } else {
    # Future: across rounds × GCMs (25 realizations)
    for (r in rounds) {
      for (gcm in gcms) {
        cat("    Processing round:", r, "GCM:", gcm, "\n")
        
        # Get all species files for this round, scenario, and GCM
        sp_files <- list.files(file.path(base_path, r, scenario, gcm), 
                               pattern = "\\.tif$", full.names = TRUE)
        
        if (length(sp_files) == 0) {
          cat("      Warning: No files found for", r, scenario, gcm, "\n")
          next
        }
        
        # Calculate richness for this realization
        richness_stack <- rast(sp_files)
        richness_realizations[[realization_count]] <- sum(richness_stack, na.rm = TRUE)
        realization_count <- realization_count + 1
      }
    }
  }
  
  # Check if any realizations were created
  if (length(richness_realizations) == 0) {
    cat("  ERROR: No richness realizations created for", scenario, "\n")
    return(NULL)
  }
  
  cat("  Total realizations:", length(richness_realizations), "\n")
  
  # Stack all richness realizations
  richness_stack_all <- rast(richness_realizations)
  
  # Calculate mean and SD across realizations
  richness_mean <- app(richness_stack_all, mean, na.rm = TRUE)
  richness_sd <- app(richness_stack_all, sd, na.rm = TRUE)
  
  # Calculate CV
  richness_cv <- (richness_sd / richness_mean) * 100
  richness_cv[richness_mean == 0] <- NA
  
  return(list(
    mean = richness_mean,
    sd = richness_sd,
    cv = richness_cv,
    n_realizations = length(richness_realizations)
  ))
}

# ============================================================================
# PROCESS EACH SCENARIO

# Current
cat("\n", "=", 60, "\n")
cat("Processing CURRENT...\n")
cat("=", 60, "\n")

current_results <- calc_richness_uncertainty_direct(
  base_path = base_path,
  scenario = "current",
  rounds = rounds
)

if (!is.null(current_results)) {
  writeRaster(current_results$mean, 
              file.path(richness_output, "richness", "richness_cur.tif"), 
              overwrite = TRUE)
  
  writeRaster(current_results$cv, 
              file.path(richness_output, "uncertainty", "uncertainty_cur.tif"), 
              overwrite = TRUE)
  
  cat("  Current complete! (", current_results$n_realizations, "realizations)\n")
}

# Future SSPs
for (ssp in c("ssp1", "ssp3", "ssp5")) {
  
  cat("\n", "=", 60, "\n")
  cat("Processing SSP:", ssp, "\n")
  cat("=", 60, "\n")
  
  ssp_results <- calc_richness_uncertainty_direct(
    base_path = base_path,
    scenario = ssp,
    rounds = rounds,
    gcms = gcms
  )
  
  if (!is.null(ssp_results)) {
    writeRaster(ssp_results$mean, 
                file.path(richness_output, "richness", paste0("richness_", ssp, ".tif")), 
                overwrite = TRUE)
    
    writeRaster(ssp_results$cv, 
                file.path(richness_output, "uncertainty", paste0("uncertainty_", ssp, ".tif")), 
                overwrite = TRUE)
    
    cat("  SSP", ssp, "complete! (", ssp_results$n_realizations, "realizations)\n")
  }
}

cat("\n", "=", 60, "\n")
cat("All richness and uncertainty maps created!\n")
cat("=", 60, "\n")


# ============================================================================
#  03. MESS 
# ============================================================================


library(terra)
library(dismo)
library(raster)

# Paths
base_path <- "data/raster_for_predict/"
current_path <- file.path(base_path, "cur_clm/")
mess_output <- "outputs/mess_maps"

dir.create(mess_output, showWarnings = FALSE, recursive = TRUE)

# Define SSPs and GCMs
ssps <- c("fut2.6", "fut3.4", "fut8.5")
gcms <- c("cm6a", "esm1", "esm2", "gfdl", "ukesm1")

# ============================================================================
#Load current climate


current_clm_files <- list.files(current_path, pattern = "\\.tif$", full.names = TRUE)
current_clm <- rast(current_clm_files)
current_values <- na.omit(values(current_clm))
current_clm_r <- raster::stack(as(current_clm, "Raster"))

cat("Current climate layers:", nlyr(current_clm), "\n")
cat("Layer names:", names(current_clm), "\n")

# ============================================================================
# Function to create ensemble mean per SSP

create_ensemble_mean <- function(ssp_path, gcms) {
  
  # Initialize list to store rasters for each GCM
  gcm_rasters <- list()
  
  for (gcm in gcms) {
    gcm_path <- file.path(ssp_path, gcm)
    
    if (!dir.exists(gcm_path)) {
      cat("  WARNING: GCM folder not found:", gcm_path, "\n")
      next
    }
    
    gcm_files <- list.files(gcm_path, pattern = "\\.tif$", full.names = TRUE)
    
    if (length(gcm_files) > 0) {
      cat("  Found", length(gcm_files), "files for", gcm, "\n")
      
      # Load the GCM rasters (these are the 6 climate variables)
      gcm_rast <- rast(gcm_files)
      
      # Store in list
      gcm_rasters[[gcm]] <- gcm_rast
    }
  }
  
  if (length(gcm_rasters) == 0) {
    return(NULL)
  }
  
  # Get the number of layers from first GCM
  n_layers <- nlyr(gcm_rasters[[1]])
  cat("  Number of layers per GCM:", n_layers, "\n")
  
  # Create a list to store mean for each layer
  layer_means <- list()
  
  # For each climate variable (layer)
  for (layer_idx in 1:n_layers) {
    
    # Extract this layer from each GCM
    layer_stack <- rast()
    
    for (gcm in names(gcm_rasters)) {
      # Get the specific layer
      layer <- gcm_rasters[[gcm]][[layer_idx]]
      layer_stack <- c(layer_stack, layer)
    }
    
    # Calculate mean across GCMs for this layer
    layer_mean <- app(layer_stack, mean, na.rm = TRUE)
    layer_means[[layer_idx]] <- layer_mean
  }
  
  # Combine all layers into a single SpatRaster
  ensemble_mean <- rast(layer_means)
  
  # Rename layers to match current climate
  names(ensemble_mean) <- names(current_clm)
  
  return(ensemble_mean)
}

# ============================================================================
# Process each SSP


for (ssp in ssps) {
  
  cat("\n", "=", 60, "\n")
  cat("Processing SSP:", ssp, "\n")
  cat("=", 60, "\n")
  
  ssp_path <- file.path(base_path, ssp)
  
  if (!dir.exists(ssp_path)) {
    cat("  WARNING: SSP folder not found:", ssp_path, "\n")
    next
  }
  
  # Create ensemble mean
  ensemble_mean <- create_ensemble_mean(ssp_path, gcms)
  
  if (is.null(ensemble_mean)) {
    cat("  No ensemble mean created for", ssp, "- skipping\n")
    next
  }
  
  cat("  Ensemble mean has", nlyr(ensemble_mean), "layers\n")
  
  # Save ensemble mean
  ensemble_path <- file.path(mess_output, paste0("ensemble_mean_", ssp, ".tif"))
  writeRaster(ensemble_mean, ensemble_path, overwrite = TRUE)
  cat("  Ensemble mean saved:", ensemble_path, "\n")
  
  # Calculate MESS
  cat("  Calculating MESS...\n")
  ensemble_mean_r <- raster::stack(as(ensemble_mean, "Raster"))
  mess_map <- dismo::mess(ensemble_mean_r, current_values)
  
  # Save MESS
  mess_path <- file.path(mess_output, paste0("MESS_", ssp, ".tif"))
  raster::writeRaster(mess_map, mess_path, format = "GTiff", overwrite = TRUE)
  cat("  MESS saved:", mess_path, "\n")
}

cat("\nAll MESS maps created!\n")



mess_1 <- rast("outputs/mess_maps/MESS_fut2.6.tif")
mess_1 <- mask (mess_1, bio3_ptoj)

mess_3 <- rast("outputs/mess_maps/MESS_fut3.4.tif")

mess_3 <- mask (mess_3, bio3_ptoj)

mess_5 <- rast("outputs/mess_maps/MESS_fut8.5.tif")
mess_5 <- mask (mess_5, bio3_ptoj)

lambert_crs <- "+proj=lcc +lat_1=33 +lat_2=45 +lat_0=39 +lon_0=53 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

library(sf)
#novel area ssp1
mess1_lcc <- project(mess_1, lambert_crs)
novel_binary_1 <- mess1_lcc < 0
novel_plg_1 <- as.polygons(novel_binary_1, dissolve = TRUE)  # dissolve to merge adjacent cells
novel_plg_1 <- st_as_sf(novel_plg_1)
novel_plg_1 <- novel_plg_1[novel_plg_1$MESS_fut2.6 ==1, ]  # Keep only the novel condition 

plot(novel_plg_1)

#novel area ssp3
mess3_lcc <- project(mess_3, lambert_crs)
novel_binary_3 <- mess3_lcc < 0
novel_plg_3 <- as.polygons(novel_binary_3, dissolve = TRUE)  # dissolve to merge adjacent cells
novel_plg_3 <- st_as_sf(novel_plg_3)
novel_plg_3 <- novel_plg_3[novel_plg_3$MESS_fut3.4 ==1, ]  # Keep only the novel condition 


#novel area ssp5
mess5_lcc <- project(mess_5, lambert_crs)
novel_binary_5 <- mess5_lcc < 0
novel_plg_5 <- as.polygons(novel_binary_5, dissolve = TRUE)  # dissolve to merge adjacent cells
novel_plg_5 <- st_as_sf(novel_plg_5)
novel_plg_5 <- novel_plg_5[novel_plg_5$MESS_fut8.5 ==1, ]  # Keep only the novel condition 


print (novel_plg_5)

============================================================================
# 05. PCA species
============================================================================

library(terra)

ras_cur <- list.files(
  path = "outputs/final_ens/current/mean/", 
  pattern = "\\.tif$", 
  full.names = TRUE
)


ras_ssp1 <- list.files(
  path = "outputs/final_ens/future/ssp1/mean/", 
  pattern = "\\.tif$", 
  full.names = TRUE
)

ras_ssp3 <- list.files(
  path = "outputs/final_ens/future/ssp3/mean/", 
  pattern = "\\.tif$", 
  full.names = TRUE
)

ras_ssp5 <- list.files(
  path = "outputs/final_ens/future/ssp5/mean/", 
  pattern = "\\.tif$", 
  full.names = TRUE
)

species_names <- gsub("_mean\\.tif$", "", basename(ras_cur))

# Assign names to the stack

species_stack <- rast(ras_cur)
species_stack_ssp1 <- rast(ras_ssp1)
species_stack_ssp3 <- rast(ras_ssp3)
species_stack_ssp5 <- rast(ras_ssp5)

names(species_stack) <- species_names

names(species_stack_ssp5) <- species_names

# terra::plot (species_stack)
# plot (species_stack_fut$Astragalus_echidna )
# plot(pcaRast_c$PC3)

#plot(bio3_sca)
# Run PCA on a sampled subset of the raster data

pca <- terra::prcomp(species_stack, scale.= FALSE, center=TRUE )

head (pca$rotation)


# Extract PCA loadings

print (pca)

summary(pca)$importance[2, 1:3]



pc1_loadings <- pca$rotation[, 1]
pc2_loadings <- pca$rotation[, 2]
pc3_loadings <- pca$rotation[, 3]

sort(pc3_loadings, decreasing = TRUE)[1:3] 
sort(pc3_loadings, decreasing = FALSE)[1:3]

png("pc1_Fortuynia_garcinii.png", width = 800, height = 600)
terra:: plot (species_stack_ssp5$Fortuynia_garcinii, zlim = c(0, 1),
main= "Fortuynia garcinii - Future")
dev.off()

#species_stack
#species_stack_ssp5


valid.names
head (valid_names)

names(species_stack)

valid_names <- rownames(pca$rotation)

names(species_stack_ssp1) <- valid_names

names(species_stack_ssp5) <- valid_names #repeat it for each one

pcaRast_c <- terra::predict(species_stack, pca, index=1:3)

pcaRast_ssp1 <- terra::predict(species_stack_ssp1, pca, index=1:3)
pcaRast_ssp3 <- terra::predict(species_stack_ssp3, pca, index=1:3)
pcaRast_ssp5 <- terra::predict(species_stack_ssp5, pca, index=1:3)


plot(pcaRast_c)


# Stretch the PCA rasters to make full use of the colour spectrum
pcaRast <- terra::stretch(pcaRast_f)
plot (pcaRast_f)




writeRaster(pcaRast_ssp1, filename = "outputs/PCA_sp/pcaRast_ssp1.tiff", overwrite=TRUE)

list.files("outputs/PCA_sp")

plot (rast("pcaRast_5km_f.tiff"))

#pca_rst <- rast("pca_cur_1.tiff")

plot (pca_rst$PC3)

minmax_vals <- terra::minmax(pcaRast_c)
min_vals <- minmax_vals[1,]
max_vals <- minmax_vals[2,]


# Custom stretching function
stretch_manual <- function(rast, minv, maxv) {
  scaled <- (rast - minv) / (maxv - minv)
  scaled <- terra::clamp(scaled, 0, 1)
  scaled * 255
}


# Apply manual stretch on current and future PCA rasters
pcaRast_cur_str <- rast(pcaRast_c)
pcaRast_fut_str <- rast(pcaRast_f)

for(i in 1:3) {
  pcaRast_cur_str[[i]] <- stretch_manual(pcaRast_c[[i]], min_vals[i], max_vals[i])
  pcaRast_fut_str[[i]] <- stretch_manual(pcaRast_f[[i]], min_vals[i], max_vals[i])
}

terra::plotRGB(pcaRast_cur_str, r=1, g=2, b=3)
terra::plotRGB(pcaRast_fut_str, r=1, g=2, b=3)
plot (pcaRast_fut_str)



#============================================================================

