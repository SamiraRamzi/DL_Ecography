
# ============================================================
# 01. Prepare Environmental Predictors
#
# Purpose:
# Prepare current environmental predictor rasters for the
# deep learning species distribution model.
#
# Main steps:
#   1. Load packages
#   2. Import boundaries
#   3. Import climate variables
#   4. Import soil variables
#   5. Prepare topographic variables
#   6. Aggregate rasters to modelling resolution
#   7. Standardize predictors
#   8. Create raster stack
#   9. Save rasters for prediction
# ============================================================


# ============================================================
# Load required packages
# ============================================================

library(terra)
library(raster)
library(dplyr)
library(tidyr)


current_dir <- "E:/global_rasters/rasters/current_bios"
topo_dir    <- "C:/Users/home/Downloads/global_rasters/topo"


# ============================================================
# Import species  occ data
# ============================================================
occ <- read.csv("data/data_End_LF.csv")

head(occ)

length(unique(occ$species))

length(occ$species)

#remove sp with occ <5
occ_fil <- occ %>%
  group_by(species) %>%
  filter(n() >= 5) %>%
  ungroup()


# ============================================================
# Import study area
# ============================================================

ir_bound <- vect(
  "D:/E/GIS/IRAN-GIS/taqsiamt 1400/1400/Provinc_1400.shp"
)

iran <- vect(
  "D:/E/GIS/IRAN-GIS/IRAN BOUNDRY.shp"
)

iran <- project(iran, ir_bound)

ir_buf <- buffer(iran, width = 30000)


prepare_climate <- function(file_name){

  r <- rast(file.path(current_dir, file_name))

  r <- crop(r, bios_ex)

  r <- mask(r, ir_buf)

  return(r)

}

bio3 <- prepare_climate("CHELSA_bio3_1981-2010_V.2.1.tif")
bio5 <- prepare_climate("CHELSA_bio5_1981-2010_V.2.1.tif")
bio7 <- prepare_climate("CHELSA_bio7_1981-2010_V.2.1.tif")
bio15 <- prepare_climate("CHELSA_bio15_1981-2010_V.2.1.tif")
bio17 <- prepare_climate("CHELSA_bio17_1981-2010_V.2.1.tif")
bio19 <- prepare_climate("CHELSA_bio19_1981-2010_V.2.1.tif")




prepare_soil <- function(file_name){

    r <- rast(file_name)

    r <- resample(r, bio3, method="near")

    r <- mask(r, bio3)

    return(r)

}

ph <- prepare_soil("soil_ph_5-15cm_Iran.tif")
sand <- prepare_soil("sand.tif")
nitrogen <- prepare_soil("Nitrogen.tif")


### topography

dem1km <- rast("C:\\Users\\home\\Downloads\\global_rasters\\rasters\\Elevation_DEM-1KMmn_SRTM.tif")
dem1km <- crop (dem1km, ir_buf)
dem1km <- mask (dem1km, ir_buf)
dem10km <- terra::aggregate(dem, fact= 10, fun= mean)

aspect <- terrain(dem10km, "aspect", unit = "degrees")

north <- terra::app(aspect, function(x) cos(x*pi/180))

tpi <- rast("C:\\Users\\home\\Downloads\\global_rasters\\topo\\tpi_10KMmd_SRTM.tif") # TPI in 10 km

##twi is created by SAGAGIS
twi <- rast("C:\\Users\\home\\Downloads\\twi.saga_new\\filled\\twi_iran_30buf\\Topographic Wetness Index.sdat")
twi <- crop (twi, bio3)
twi_m <- mask (twi, bio3)


# aggrigate in 10 km

bio3_ag <- aggregate(bio3, fact = 10, fun = mean)
bio5_ag <- aggregate(bio5, fact = 10, fun = mean)
bio7_ag <- aggregate(bio7, fact = 10, fun = mean)
bio15_ag <- aggregate(bio15, fact = 10, fun = mean)
bio17_ag <- aggregate(bio17, fact = 10, fun = mean)
bio19_ag <- aggregate(bio19, fact = 10, fun = mean)

ph_ag <- aggregate(ph, fact = 10, fun = mean)
sand_ag <- aggregate(sand, fact = 10, fun = mean)
nitrogen_ag <- aggregate(nitrogen, fact = 10, fun = mean)

twi_ag <- aggregate(twi, fact = 10, fun = mean)

north <- resample(north, bio3_ag, method = "near") #to ensure similar extent
tpi <- crop (tpi, bio3_sg)
tpi <- mask (tpi, bio3_sg)


# scale 
scale_raster <- function(r){

    terra::scale(r,
                 center = TRUE,
                 scale = TRUE)

}

bio3_sca <- scale_raster(bio3_ag)
bio5_sca <- scale_raster(bio5_ag)
bio7_sca <- scale_raster(bio7_ag)
bio15_sca <- scale_raster(bio15_ag)
bio17_sca <- scale_raster(bio17_ag)
bio19_sca <- scale_raster(bio19_ag)
ph_sca <- scale_raster(ph_ag)
sand_sca <- scale_raster(sand_ag)
nitrogen_sca <- scale_raster(nitrogen_ag)
north_sca <- scale_raster(north)
tpi_sca <- scale_raster(tpi)
twi_sca <- scale_raster(twi_ag)


env_sca <- c(
    bio3_sca,
    bio5_sca,
    bio7_sca,
    bio15_sca,
    bio17_sca,
    bio19_sca,
    ph_sca,
    sand_sca,
    nitrogen_sca,
    north_sca,
    tpi_sca,
    twi_sca
)

names(env_sca) <- c(
    "bio3",
    "bio5",
    "bio7",
    "bio15",
    "bio17",
    "bio19",
    "ph",
    "sand",
    "nitrogen",
    "north",
    "tpi",
    "twi"
)

#
# ============================================================
# Save standardized environmental rasters

# Put standardized rasters into a named list
ras_list <- list(
  bio3      = bio3_sca,
  bio5      = bio5_sca,
  bio7      = bio7_sca,
  bio15     = bio15_sca,
  bio17     = bio17_sca,
  bio19     = bio19_sca,
  ph         = ph_sca,
  sand       = sand_sca,
  nitrogen   = nitrogen_sca,
  north      = north_sca,
  tpi        = tpi_sca,
  twi        = twi_sca
)

# Output folder
out_dir <- "data/raster_sca"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Save rasters
for (nm in names(ras_list)) {

  out_file <- file.path(out_dir, paste0(nm, ".tif"))

  writeRaster(
    ras_list[[nm]],
    filename = out_file,
    overwrite = TRUE
  )

}


# ============================================================
### mask in close boundy of Iran and save raster for prediction (remowing buffer around boundry)

bio3_sca_m <- mask (bio3_sca, iran)
bio5_sca_m <- mask (bio5_sca, iran)
bio7_sca_m <- mask (bio7_sca, iran)
bio15_sca_m <- mask (bio15_sca, iran)
bio17_sca_m <- mask (bio17_sca, iran)
bio19_sca_m <- mask (bio19_sca, iran)
ph_sca_m <- mask (ph_sca, iran)
sand_sca_m <- mask (sand_sca, iran)
nitrogen_sca_m <- mask (nitrogen_sca, iran)
north_sca_m <- mask (north_sca, iran)
tpi_sca_m <- mask (tpi_sca, iran)
twi_sca_m <- mask (twi_sca, iran)

ras_list <- list(bio3_sca_m = bio3_sca_m,
                 bio5_sca_m = bio5_sca_m,
                 bio7_sca_m = bio7_sca_m,
                 bio15_sca_m = bio15_sca_m,
                 bio17_sca_m = bio17_sca_m,
                 bio19_sca_m = bio19_sca_m,
                 ph_sca_m = ph_sca_m,
                 sand_sca_m = sand_sca_m,
                 nitrogen_sca_m = nitrogen_sca_m,
                 north_sca_m = north_sca_m,
                 tpi_sca_m = tpi_sca_m,
                 twi_sca_m = twi_sca_m)



for (nm in names(ras_list)) {

    clean_name <- sub("_sca_m$", "", nm)

    out_file <- file.path(
        "data/raster_for_predict",
        paste0(clean_name, ".tif")
    )

    writeRaster(
        ras_list[[nm]],
        out_file,
        overwrite = TRUE
    )
}                 


## vif

## MESS


# ============================================================
# 02. Prepare Future Climate Predictors
#
# Purpose:
# Prepare standardized future climate predictors for
# spatial prediction.
#
# Climate scenarios:
#   - SSP2-4.5
#   - SSP5-8.5
#
# GCMs:
#   - CM6A-LR
#   - MPI-ESM1-2-HR
#   - GFDL-ESM4
#   - UKESM1-0-LL
#
# Output:
# data/raster_prediction/future/
# ============================================================

future_dir <- "E:/global_rasters/future/CMIP6"

prediction_dir <- "data/raster_prediction/future"

#Load current aggregated rasters
# bio3_ag  <- rast("data/raster_ag/bio3.tif")
# bio5_ag  <- rast("data/raster_ag/bio5.tif")
# bio7_ag  <- rast("data/raster_ag/bio7.tif")
# bio15_ag <- rast("data/raster_ag/bio15.tif")
# bio17_ag <- rast("data/raster_ag/bio17.tif")
# bio19_ag <- rast("data/raster_ag/bio19.tif")

#Load modelling mask
mask_10km <- rast("data/raster_prediction/current/bio3.tif")

#Scaling function
scale_future_raster <- function(current, future){

    mean_val <- global(current,
                       fun="mean",
                       na.rm=TRUE)[1,1]

    sd_val <- global(current,
                     fun="sd",
                     na.rm=TRUE)[1,1]

    (future-mean_val)/sd_val

}

#function for importing future raster

prepare_future <- function(variable, scenario, gcm, model_name){

    file_name <- paste0(
        "CHELSA_",
        variable,
        "_2071-2100_",
        model_name,
        "_",
        scenario,
        "_V.2.1.tif"
    )

    r <- rast(file.path(
        future_dir,
        scenario,
        gcm,
        file_name
    ))

    r <- crop(r, bio3)
    r <- mask(r, bio3)
    r <- aggregate(r, fact = 10, fun = mean)
    
    return(r)

}

process_gcm <- function(gcm_name,
                        scenario,
                        output_folder){

    cat("Processing:", gcm_name, "-", scenario,"\n")

    bio3 <- prepare_future(
        file.path(future_dir,
                  scenario,
                  gcm_name,
                  "bio3.tif")
    )

    bio5 <- prepare_future(
        file.path(future_dir,
                  scenario,
                  gcm_name,
                  "bio5.tif")
    )

    bio7 <- prepare_future(
        file.path(future_dir,
                  scenario,
                  gcm_name,
                  "bio7.tif")
    )

    bio15 <- prepare_future(
        file.path(future_dir,
                  scenario,
                  gcm_name,
                  "bio15.tif")
    )

    bio17 <- prepare_future(
        file.path(future_dir,
                  scenario,
                  gcm_name,
                  "bio17.tif")
    )

    bio19 <- prepare_future(
        file.path(future_dir,
                  scenario,
                  gcm_name,
                  "bio19.tif")
    )


##Apply scaleing

    bio3 <- scale_future_raster(bio3_ag,bio3)
    bio5 <- scale_future_raster(bio5_ag,bio5)
    bio7 <- scale_future_raster(bio7_ag,bio7)
    bio15 <- scale_future_raster(bio15_ag,bio15)
    bio17 <- scale_future_raster(bio17_ag,bio17)
    bio19 <- scale_future_raster(bio19_ag,bio19)

# Apply modelling mask

    bio3 <- mask(bio3,mask_10km)
    bio5 <- mask(bio5,mask_10km)
    bio7 <- mask(bio7,mask_10km)
    bio15 <- mask(bio15,mask_10km)
    bio17 <- mask(bio17,mask_10km)
    bio19 <- mask(bio19,mask_10km)

### SAVING _____________________________________

prediction_dir <- "data/raster_for_predict"

    rasters <- list(
        bio3=bio3,
        bio5=bio5,
        bio7=bio7,
        bio15=bio15,
        bio17=bio17,
        bio19=bio19
    )

    dir.create(output_folder,
               recursive=TRUE,
               showWarnings=FALSE)

    for(nm in names(rasters)){

        writeRaster(
            rasters[[nm]],
            file.path(output_folder,
                      paste0(nm,".tif")),
            overwrite=TRUE
        )

    }

}

#run for ssp245
gcms <- c(
  "IPSL-CM6A-LR",
  "MPI-ESM1-2-HR",
  "GFDL-ESM4",
  "UKESM1-0-LL"
)

for (gcm in gcms) {

  process_gcm(
    gcm_name = gcm,
    scenario = "ssp245",
    output_folder = file.path(
      prediction_dir,
      "fut4.5",
      gcm
    )
  )

}

##run for ssp 585

for (gcm in gcms) {

  process_gcm(
    gcm_name = gcm,
    scenario = "ssp585",
    output_folder = file.path(
      prediction_dir,
      "fut8.5",
      gcm
    )
  )

}




#------------------------------------------------------------------------------------
### Load final selected env. data (masked, aggrigated and scaled rasters)

env_path <- "D:/R_projects/DL_Ecography/data/raster_sca"


env_files <- list.files(env_path, pattern = "\\.tif$", full.names = TRUE)

length (env_files)

env_sca <- lapply(env_files, rast)
env_sca <- rast (env_sca)


names(env_sca) <- tools::file_path_sans_ext(basename(env_files))
names(env_sca)

names(env_sca)[8] <- "north" 

names(env_sca)





### species data

occ <- read.csv("data/data_End_LF.csv")

head(occ)

length(unique(occ$species))

length(occ$species)


#remove sp with occ <5
occ_fil <- occ %>%
  group_by(species) %>%
  filter(n() >= 5) %>%
  ungroup()

#

length(unique(occ_fil$species))

#aggregated into a ~10 km resolution grid

cell_numbers <- cellFromXY(env_sca$bio15, cbind(occ_fil$x, occ_fil$y)) # Get the cell numbers

cell_centers <- xyFromCell(env_sca$bio15, cell_numbers) # Get the center coordinates

# Add the new coordinates to the data frame
occ_fil$new_x <- cell_centers[,1]
occ_fil$new_y <- cell_centers[,2]

occ_fil$occ <- 1


## --------------------------------------------community function
community <- function(x,
                      species = "spid",
                      occ = "occ",
                      xcoord = "x",
                      ycoord = "y") {

  # Keep only required columns
  df <- x[, c(xcoord, ycoord, species, occ)]

  # Convert to community matrix
  comm <- df %>%
    tidyr::pivot_wider(
      id_cols = c(all_of(xcoord), all_of(ycoord)),
      names_from = all_of(species),
      values_from = all_of(occ),
      values_fill = 0,
      values_fn = max      # if a species occurs multiple times in one cell, keep 1
    )

  return(as.data.frame(comm))
}

# ------------------------------------------
#creatign site-species matrix

community_end <- community(occ_fil,
species = "species", occ = "occ", 
xcoord = "new_x", ycoord = "new_y")

length(community_end$new_x)

point_end <- terra::vect(
  community_end,
  geom = c("new_x", "new_y"),
  crs = "EPSG:4326"
)

sum(duplicated(terra::crds(point_end)))

write.csv(community_end, 
file = file.path("data/community_end.csv"), 
row.names = FALSE)


#creating spatial point data 
point_end <- vect(community_end, geom = c("new_x", "new_y"), crs = "EPSG:4326")

terra::plot(point_end)

ncell(env_sca$bio15)


pred_end <- terra::extract(env_sca, point_end)  #extract env. value of each site


str(pred_end)
sum(is.na(pred_end))



#------------------------------------- KDE ----------------------------------


occ_fil_sf <- st_as_sf(occ_fil, coords = c("x", "y"), crs = 4326)  


# get the largest extent of the region
#bio1<- terra::rast ("D:\\Thesis\\Endemic\\SDM_endemic\\raster_ir_1km\\bio1")
#as a pettern raster in 1 km resolution

yext <- (ext(bio1)[4] - ext(bio1)[3]) / 5  # y range
xext <- (ext(bio1)[2] - ext(bio1)[1]) / 5  # x range
max_ext <- max(c(yext, xext))  # Maximum extent



kde_rs <- spatialEco::sp.kde(x = occ_fil_sf,
                               bw = round(max_ext, 2),
                               ref = bio1,
                               res = 0.008333333,
                               standardize = TRUE,
                               scale.factor = 10000)

#write raster

#load the creted KDE
kde <- raster::raster("D:\\Thesis\\Endemic\\SDM_endemic\\HSDM\\kde_rs.tif")


#-------------------------------------------------------------------------------

# Generate background points 

set.seed(123)  # Set seed for reproducibility
bg_points <- dismo::randomPoints(kde, n = 10000, prob = TRUE)
bg_data_template <- data.frame(x = bg_points[, 1], y = bg_points[, 2], occ = 0)

write.csv(bg_data_template, 
file = file.path("data/bg_data_template.csv"), 
row.names = FALSE)

head(bg_data_template)

point_bg <- vect(bg_data_template, geom = c("x", "y"), crs = "EPSG:4326")

terra::plot(point_bg)
#extract env. value for bg points
pred_bg <- terra::extract(env_sca, point_bg)

head(pred_bg)

colnames(pred_bg)

pred_end <- pred_end[, -1]
pred_bg <- pred_bg[ ,-1]

pred_bg$bg_flag <- 1
pred_end$bg_flag <- 0


pred_end <- rbind(pred_end, pred_bg)

head(pred_end)

write.csv(pred_end, 
file = file.path("data/pred_end_bg.csv"), 
row.names = FALSE)

## remove "bg_flag" column for final data to in DL.



str(community_end)

community_end <- read.csv("data/community_end.csv")


# corelation check on final dataset-----------------------------------------------------------

cor_pred <- cor(pred_end)
cor_pred
library(corrplot)

corrplot(cor_pred, method = "number", type= "upper")

library(usdm)

vifset <- vifstep(pred_end)
vifset


vifcor <- vifcor(pred_end)
vifcor



#----------------------------------------------------------------

#adding bg to community df and save the final dataset

bg_data <- bg_data_template
names(bg_data)[names(bg_data) == "x"] <- "new_x"
names(bg_data)[names(bg_data) == "y"] <- "new_y"

colnames(bg_data)
bg_data$occ <- NULL  # Remove occ
bg_data$bg_flag <- 1 # add bg flag col.

head(bg_data)

community_end <- cbind(bg_flag = 1, community_end)


species_cols <- names(community_end)[!names(community_end) %in% c("bg_flag", "new_x", "new_y")]
for(col in species_cols) {
  bg_data[[col]] <- 0
}

head(bg_data$)


colnames(bg_data [ ,1:4])

bg_data <- bg_data[, colnames(community_end)]


community_end_bg <- rbind(community_end, bg_data)

length(community_end_bg$Acantholimon_acmostegium)

write.csv(bg_data, 
file = file.path("data/bg_data.csv"), 
row.names = FALSE)

write.csv(community_end_bg, 
file = file.path("data/community_end_bg.csv"), 
row.names = FALSE)

#community_end_bg is include x.y and bg_flag columns

#------------------------------------------------------------------------
library (terra)

remotes::install_github("rvalavi/blockCV", build_vignettes = TRUE, dependencies = TRUE)
devtools::install_github("rvalavi/blockCV", build_vignettes = FALSE)

install.packages("pandoc")
install.packages("rmarkdown")
library(blockCV)

community_end_bg <- read.csv("data/community_end_bg.csv")

pts <- terra::vect(
  community_end_bg,
  geom = c("new_x", "new_y"),
  crs = "EPSG:4326"
)


env_files <- list.files("data/raster_sca", pattern = "\\.tif$", full.names = TRUE)
env_sca <- lapply(env_files, terra::rast)
names(env_sca) <- tools::file_path_sans_ext(basename(env_files))
names(env_sca)

summary(env_sca$bio15)
plot (env_sca$bio15)


sp_cv <- cv_spatial(
  x = pts,
  r = env_sca,
  k = 5,
  size = 300000,      # 200 km
  selection = "random",
  iteration = 100
)

?cv_spatial
plot(sp_cv)

plot(sp_cv, pts, combine_folds = TRUE)

community_end_bg$fold <- sp_cv$folds_ids
head(community_end_bg$fold)

write.csv(
    community_end_bg,
    "data/community_end_bg_spatialCV.csv",
    row.names = FALSE
)

cv_spatial_autocor(
    r = env_sca
)

names(env_sca)
crs(env_sca)
res(env_sca)

pred_end_bg <- read.csv("data/pred_end_bg.csv")

pred_end_bg$fold <- sp_cv$folds_ids

head(pred_end_bg)

write.csv(
    pred_end_bg,
    "data/pred_end_bg_spatialCV.csv",
    row.names = FALSE
)

### use it  in 
