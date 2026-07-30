


library (terra)

### import Env. rasters

### preprossessing raster data. crop, mask (with buffer to avoid missing data for point on borders),

# aggrigate in 10 km

# scale 

## vif

## MESS

### 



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

library(dplyr)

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
