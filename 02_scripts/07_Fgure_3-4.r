
# ============================================================================
# LIFE FORM RICHNESS, PROPORTIONS, AND CHANGE ANALYSIS

# including:.
#prepare raster of richness and proportion for each life form in all senarios
# raster of richness change of life forms and all species
# create figure 3 and Fifure 4
# creat supplementary figures

# ============================================================================



sp_name <- read.csv("outputs/sp_list.csv")

head(sp_name)

sp_pha <- sp_name$species
species_by_lf <- split(sp_name$species, sp_name$lf)
sp_cham <- species_by_lf$Chamaephyte
sp_geo <- species_by_lf$Geophyte
sp_hem <- species_by_lf$Hemicryptophyte
sp_pha <- species_by_lf$Phanerophyte
sp_ther <- species_by_lf$Therophyte

list.files("outputs/final_ens/future/ssp1")





library(terra)



# You already have:
# sp_cham, sp_geo, sp_hem, sp_pha, sp_ther

# Combine into a list for easy looping
species_by_lf <- list(
  Chamaephyte = sp_cham,
  Geophyte = sp_geo,
  Hemicryptophyte = sp_hem,
  Phanerophyte = sp_pha,
  Therophyte = sp_ther
)

lf_names <- names(species_by_lf)

# ============================================================================
# Load species rasters for each scenario

load_species_stack <- function(path) {
  files <- list.files(path, pattern = "_mean\\.tif$", full.names = TRUE)
  stack <- rast(files)
  names(stack) <- gsub("_mean\\.tif$", "", basename(files))
  return(stack)
}

# Load all scenarios
s_cur <- load_species_stack("outputs/final_ens/current/mean/")
s_ssp1 <- load_species_stack("outputs/final_ens/future/ssp1/mean/")
s_ssp3 <- load_species_stack("outputs/final_ens/future/ssp3/mean/")
s_ssp5 <- load_species_stack("outputs/final_ens/future/ssp5/mean/")

# ============================================================================
# Calculate total richness for each scenario

total_cur <- sum(s_cur, na.rm = TRUE)
total_ssp1 <- sum(s_ssp1, na.rm = TRUE)
total_ssp3 <- sum(s_ssp3, na.rm = TRUE)
total_ssp5 <- sum(s_ssp5, na.rm = TRUE)

# ============================================================================
#Calculate richness and proportion for each life form

# Function to calculate for one scenario
calc_lf <- function(species_stack, total_richness, species_by_lf) {
  
  lf_rich <- list()
  lf_prop <- list()
  
  for (lf in names(species_by_lf)) {
    # Get species for this life form that exist in the stack
    lf_species <- intersect(species_by_lf[[lf]], names(species_stack))
    
    if (length(lf_species) > 0) {
      # Richness
      lf_rich[[lf]] <- sum(species_stack[[lf_species]], na.rm = TRUE)
      
      # Proportion
      lf_prop[[lf]] <- lf_rich[[lf]] / total_richness
      lf_prop[[lf]][total_richness == 0] <- NA
    }
  }
  
  return(list(richness = lf_rich, proportion = lf_prop))
}

# Calculate for each scenario
lf_cur <- calc_lf(s_cur, total_cur, species_by_lf)
lf_ssp1 <- calc_lf(s_ssp1, total_ssp1, species_by_lf)
lf_ssp3 <- calc_lf(s_ssp3, total_ssp3, species_by_lf)
lf_ssp5 <- calc_lf(s_ssp5, total_ssp5, species_by_lf)

# ============================================================================
# Save rasters

output_path <- "outputs/life_form/"
dir.create(output_path, showWarnings = FALSE, recursive = TRUE)

# Save current
for (lf in names(lf_cur$richness)) {
  writeRaster(lf_cur$richness[[lf]], 
              file.path(output_path, paste0(lf, "_richness_cur.tif")), 
              overwrite = TRUE)
  writeRaster(lf_cur$proportion[[lf]], 
              file.path(output_path, paste0(lf, "_proportion_cur.tif")), 
              overwrite = TRUE)
}

# Save future SSPs
scenarios <- list(ssp1 = lf_ssp1, ssp3 = lf_ssp3, ssp5 = lf_ssp5)

for (ssp in names(scenarios)) {
  for (lf in names(scenarios[[ssp]]$richness)) {
    writeRaster(scenarios[[ssp]]$richness[[lf]], 
                file.path(output_path, paste0(lf, "_richness_", ssp, ".tif")), 
                overwrite = TRUE)
    writeRaster(scenarios[[ssp]]$proportion[[lf]], 
                file.path(output_path, paste0(lf, "_proportion_", ssp, ".tif")), 
                overwrite = TRUE)
  }
}

cat("Rasters saved!\n")

# ============================================================================
# Calculate percent change for each life form

for (ssp in names(scenarios)) {
  for (lf in names(lf_cur$richness)) {
    
    cur_rich <- lf_cur$richness[[lf]]
    fut_rich <- scenarios[[ssp]]$richness[[lf]]
    
    # Percent change: ((future - current) / current) * 100
    pct_change <- ((fut_rich - cur_rich) / cur_rich) * 100
    pct_change[cur_rich == 0] <- NA
    
    writeRaster(pct_change, 
                file.path(output_path, paste0(lf, "_", ssp, "_pct_change.tif")), 
                overwrite = TRUE)
  }
}

cat("Percent change rasters saved!\n")

# ============================================================================
# Summary table

# Create summary
summary_df <- data.frame(
  Life_Form = character(),
  N_Species = integer(),
  Current_Mean_Richness = numeric(),
  Current_Mean_Prop = numeric(),
  SSP1_Mean_Richness = numeric(),
  SSP1_Mean_Prop = numeric(),
  SSP3_Mean_Richness = numeric(),
  SSP3_Mean_Prop = numeric(),
  SSP5_Mean_Richness = numeric(),
  SSP5_Mean_Prop = numeric(),
  stringsAsFactors = FALSE
)

for (lf in names(lf_cur$richness)) {
  
  n_sp <- length(intersect(species_by_lf[[lf]], names(s_cur)))
  
  summary_df <- rbind(summary_df, data.frame(
    Life_Form = lf,
    N_Species = n_sp,
    Current_Mean_Richness = round(global(lf_cur$richness[[lf]], "mean", na.rm = TRUE)[1,1], 2),
    Current_Mean_Prop = round(global(lf_cur$proportion[[lf]], "mean", na.rm = TRUE)[1,1] * 100, 2),
    SSP1_Mean_Richness = round(global(lf_ssp1$richness[[lf]], "mean", na.rm = TRUE)[1,1], 2),
    SSP1_Mean_Prop = round(global(lf_ssp1$proportion[[lf]], "mean", na.rm = TRUE)[1,1] * 100, 2),
    SSP3_Mean_Richness = round(global(lf_ssp3$richness[[lf]], "mean", na.rm = TRUE)[1,1], 2),
    SSP3_Mean_Prop = round(global(lf_ssp3$proportion[[lf]], "mean", na.rm = TRUE)[1,1] * 100, 2),
    SSP5_Mean_Richness = round(global(lf_ssp5$richness[[lf]], "mean", na.rm = TRUE)[1,1], 2),
    SSP5_Mean_Prop = round(global(lf_ssp5$proportion[[lf]], "mean", na.rm = TRUE)[1,1] * 100, 2)
  ))
}

print(summary_df)
write.csv(summary_df, file.path(output_path, "life_form_summary.csv"), row.names = FALSE)

cat("\nSummary saved to:", file.path(output_path, "life_form_summary.csv"), "\n")


list.files("outputs/life_form")

#==============================================================================================

# ============================================================================
# FIGURE 3: LIFE FORM RICHNESS - CURRENT + SSP5 
# ============================================================================


library(terra)
library(ggplot2)
library(dplyr)
library(tidyr)
library(viridis)
library(patchwork)
library(tidyterra)
library(sf)

# Define Lambert CRS
lambert_crs <- "+proj=lcc +lat_1=33 +lat_2=45 +lat_0=39 +lon_0=53 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

# Paths to your richness rasters
richness_path <- "outputs/life_form/"

# CORRECT ORDER: Phanerophytes, Chamaephytes, Hemicryptophytes, Geophytes, Therophytes
lf <- c("Phanerophyte", "Chamaephyte", "Hemicryptophyte", "Geophyte", "Therophyte")

# Full names for labels (in the same order)
full_names <- c(
  Phanerophyte = "Phanerophytes",
  Chamaephyte = "Chamaephytes",
  Hemicryptophyte = "Hemicryptophytes",
  Geophyte = "Geophytes",
  Therophyte = "Therophytes"
)

color_palette <- "turbo"

# ============================================================================
# FUNCTION: Create PCA plot (WITH LEGEND)
# ============================================================================

create_pca_plot <- function(richness_path, lf_name, label, palette_option, common_limits, pca_env_df) {
  
  richness_rast <- rast(richness_path)
  richness_df <- as.data.frame(richness_rast, xy = TRUE)
  colnames(richness_df)[3] <- "Richness"
  
  # Merge with PCA data
  plot_data <- merge(pca_env_df, richness_df, by = c("x", "y"))
  plot_data <- plot_data[complete.cases(plot_data), ]
  
  if (nrow(plot_data) == 0) {
    return(ggplot() + 
             annotate("text", x = 0.5, y = 0.5, label = "No PCA data available") +
             theme_void())
  }
  
  bin_size <- 0.5
  plot_data <- plot_data %>%
    mutate(
      PC1_bin = cut(PC1, breaks = seq(min(PC1, na.rm = TRUE), max(PC1, na.rm = TRUE), by = bin_size), include.lowest = TRUE),
      PC2_bin = cut(PC2, breaks = seq(min(PC2, na.rm = TRUE), max(PC2, na.rm = TRUE), by = bin_size), include.lowest = TRUE)
    ) %>%
    group_by(PC1_bin, PC2_bin) %>%
    summarise(Richness = max(Richness, na.rm = TRUE), .groups = 'drop') %>%
    mutate(
      PC1_center = as.numeric(sub("^\\((.+),.+\\]$", "\\1", PC1_bin)),
      PC2_center = as.numeric(sub("^\\((.+),.+\\]$", "\\1", PC2_bin))
    )
  
  ggplot(plot_data, aes(x = PC1_center, y = PC2_center, fill = Richness)) +
    geom_tile() +
    scale_fill_viridis_c(
      name = "Richness",
      option = palette_option,
      na.value = "white",
      limits = common_limits
    ) +
    theme_minimal(base_size = 16) +
    labs(title = label, x = "PC1", y = "PC2") +
    theme(
      legend.position = "right",  # KEEP LEGEND ON PCA PLOTS
      legend.title = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 12),
      legend.key.height = unit(0.6, "cm"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 18)
    )
}

# ============================================================================
# Create richness map 

create_richness_map <- function(richness_path, label, palette_option, common_limits, 
                                 add_mess = FALSE, mess_polygon = NULL) {
  
  if (!file.exists(richness_path)) {
    return(ggplot() + 
             annotate("text", x = 0.5, y = 0.5, label = paste("File not found:", basename(richness_path))) +
             theme_void())
  }
  
  richness_rast <- rast(richness_path)
  richness_lcc <- project(richness_rast, lambert_crs)
  
  p <- ggplot() +
    geom_spatraster(data = richness_lcc) +
    scale_fill_viridis_c(
      name = "Richness",
      option = palette_option,
      na.value = NA,
      limits = common_limits,
      guide = "none"  # NO LEGEND ON MAPS
    ) +
    coord_sf(crs = lambert_crs) +
    labs(title = label) +
    theme_minimal(base_size = 14) +
    theme(
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_blank(),
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      legend.position = "none"  # NO LEGEND ON MAPS
    )
  
  if (add_mess && !is.null(mess_polygon) && nrow(mess_polygon) > 0) {
    p <- p + geom_sf(data = mess_polygon, fill = NA, color = "black", linewidth = 0.4)
  }
  
  return(p)
}

# ============================================================================
# FIGURE 3: Current + SSP5 (with PCA)
# ============================================================================

cat("Creating Figure 3 (Current + SSP5)...\n")

# Check if pca_env_df exists
if (!exists("pca_env_df")) {
  if (file.exists("outputs/pca_loadings_env.csv")) {
    pca_env_df <- read.csv("outputs/pca_loadings_env.csv")
  } else {
    pca_env_df <- NULL
    cat("Warning: pca_env_df not found. PCA plots will be skipped.\n")
  }
}

plot_list <- list()

for (life_form in lf) {
  
  cat("  Processing:", life_form, "\n")
  
  cur_file <- file.path(richness_path, paste0(life_form, "_richness_cur.tif"))
  ssp5_file <- file.path(richness_path, paste0(life_form, "_richness_ssp5.tif"))
  
  cat("    Current file:", basename(cur_file), "\n")
  cat("    SSP5 file:", basename(ssp5_file), "\n")
  
  # Check if files exist
  if (!file.exists(cur_file)) {
    cat("    Warning: Current file not found:", cur_file, "\n")
    next
  }
  if (!file.exists(ssp5_file)) {
    cat("    Warning: SSP5 file not found:", ssp5_file, "\n")
    next
  }
  
  cur_rast <- rast(cur_file)
  ssp5_rast <- rast(ssp5_file)
  
  # Common color scale
  combined_max <- max(global(cur_rast, "max", na.rm = TRUE)[1,1], 
                      global(ssp5_rast, "max", na.rm = TRUE)[1,1])
  combined_min <- min(global(cur_rast, "min", na.rm = TRUE)[1,1], 
                      global(ssp5_rast, "min", na.rm = TRUE)[1,1])
  common_limits <- c(combined_min, combined_max)
  
  cat("    Color limits:", round(common_limits, 2), "\n")
  
  # Create PCA plot (if pca_env_df exists) - WITH LEGEND
  if (!is.null(pca_env_df) && nrow(pca_env_df) > 0) {
    pca_plot <- create_pca_plot(cur_file, life_form, full_names[life_form], 
                                color_palette, common_limits, pca_env_df)
  } else {
    pca_plot <- ggplot() + 
      annotate("text", x = 0.5, y = 0.5, label = "PCA plot\n(not available)") +
      theme_void()
  }
  
  # Create current and future maps - NO LEGEND
  cur_map <- create_richness_map(cur_file, "Current", color_palette, common_limits, 
                                  add_mess = FALSE)
  
  # Check if novel_plg_5 exists
  if (exists("novel_plg_5") && !is.null(novel_plg_5) && nrow(novel_plg_5) > 0) {
    fut_map <- create_richness_map(ssp5_file, "SSP5-8.5", color_palette, common_limits, 
                                    add_mess = TRUE, mess_polygon = novel_plg_5)
  } else {
    cat("    Warning: novel_plg_5 not found or empty\n")
    fut_map <- create_richness_map(ssp5_file, "SSP5-8.5", color_palette, common_limits, 
                                    add_mess = FALSE)
  }
  
  # Combine row (3 columns: PCA + Current + SSP5)
  row_plot <- pca_plot + cur_map + fut_map + 
    plot_layout(ncol = 3, widths = c(1, 1.2, 1.2)) +
    plot_annotation(title = full_names[life_form],
                    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16)))
  
  plot_list[[life_form]] <- row_plot
}

# Check if any plots were created
if (length(plot_list) == 0) {
  stop("No plots created! Check your file paths and data.")
}

# Combine all rows
figure3 <- wrap_plots(plot_list, ncol = 1) +
  plot_annotation(
    theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
  )

print(figure3)

# Save

ggsave("Figures/Figure3_lifeform_rich2.png", 
       figure3, width = 18, height = 24, dpi = 400)

cat("Figure 3 saved!\n")



# ============================================================================
# SUPPLEMENTARY FIGURE: LIFE FORM RICHNESS - ALL SSPs 

# ============================================================================

library(terra)
library(ggplot2)
library(dplyr)
library(tidyr)
library(viridis)
library(patchwork)
library(tidyterra)
library(sf)

# Define Lambert CRS
lambert_crs <- "+proj=lcc +lat_1=33 +lat_2=45 +lat_0=39 +lon_0=53 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

# Paths to your richness rasters
richness_path <- "outputs/life_form/"

# CORRECT ORDER: Phanerophytes, Chamaephytes, Hemicryptophytes, Geophytes, Therophytes
lf <- c("Phanerophyte", "Chamaephyte", "Hemicryptophyte", "Geophyte", "Therophyte")

# Full names for labels (in the same order)
full_names <- c(
  Phanerophyte = "Phanerophytes",
  Chamaephyte = "Chamaephytes",
  Hemicryptophyte = "Hemicryptophytes",
  Geophyte = "Geophytes",
  Therophyte = "Therophytes"
)

# SSPs and their labels
ssps <- c("cur", "ssp1", "ssp3", "ssp5")
ssp_labels <- c("Current", "SSP1-2.6", "SSP3-7.0", "SSP5-8.5")

color_palette <- "turbo"

# ============================================================================
#  Create richness map

create_richness_map <- function(richness_path, label, palette_option, common_limits, 
                                 add_legend = FALSE, add_mess = FALSE, mess_polygon = NULL,
                                 show_title = TRUE) {  # NEW: parameter to control title
  

  if (!file.exists(richness_path)) {
    return(ggplot() + 
             annotate("text", x = 0.5, y = 0.5, label = paste("File not found:", basename(richness_path))) +
             theme_void())
  }
  
  richness_rast <- rast(richness_path)
  richness_lcc <- project(richness_rast, lambert_crs)
  
  p <- ggplot() +
    geom_spatraster(data = richness_lcc) +
    scale_fill_viridis_c(
      name = "Richness",
      option = palette_option,
      na.value = NA,
      limits = common_limits,
      guide = ifelse(add_legend, "colorbar", "none")
    ) +
    coord_sf(crs = lambert_crs) +
    # CHANGE: Only add title if show_title is TRUE
    {if(show_title) labs(title = label) else labs(title = NULL)} +
    theme_minimal(base_size = 16) +
    theme(
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_blank(),
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 20),
      legend.position = ifelse(add_legend, "left", "none"),
      legend.title = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 14),
      legend.key.height = unit(0.5, "cm")
    )
  
  if (add_mess && !is.null(mess_polygon) && nrow(mess_polygon) > 0) {
    p <- p + geom_sf(data = mess_polygon, fill = NA, color = "black", linewidth = 0.4)
  }
  
  return(p)
}

# ============================================================================
# GET MESS POLYGONS

mess_polygons <- list(
  cur = NULL,
  ssp1 = if (exists("novel_plg_1") && !is.null(novel_plg_1) && nrow(novel_plg_1) > 0) novel_plg_1 else NULL,
  ssp3 = if (exists("novel_plg_3") && !is.null(novel_plg_3) && nrow(novel_plg_3) > 0) novel_plg_3 else NULL,
  ssp5 = if (exists("novel_plg_5") && !is.null(novel_plg_5) && nrow(novel_plg_5) > 0) novel_plg_5 else NULL
)

# ============================================================================
# CREATE SUPPLEMENTARY FIGURE: ALL SSPs

cat("Creating Supplementary Figure (All SSPs)...\n")

supp_plot_list <- list()

for (row_idx in 1:length(lf)) {
  
  life_form <- lf[row_idx]
  
  cat("  Processing:", life_form, "\n")
  
  # Load all scenario rasters
  scenario_rasts <- list()
  for (i in 1:4) {
    ssp <- ssps[i]
    ssp_file <- file.path(richness_path, paste0(life_form, "_richness_", ssp, ".tif"))
    if (file.exists(ssp_file)) {
      scenario_rasts[[i]] <- rast(ssp_file)
    } else {
      cat("    Warning: File not found for", life_form, ssp, "\n")
      scenario_rasts[[i]] <- NULL
    }
  }
  
  # Check if any files exist
  if (all(sapply(scenario_rasts, is.null))) {
    cat("    No files found for", life_form, "- skipping\n")
    next
  }
  
  # Common color scale across all scenarios
  all_max <- -Inf
  all_min <- Inf
  
  for (i in 1:4) {
    if (!is.null(scenario_rasts[[i]])) {
      all_max <- max(all_max, global(scenario_rasts[[i]], "max", na.rm = TRUE)[1,1])
      all_min <- min(all_min, global(scenario_rasts[[i]], "min", na.rm = TRUE)[1,1])
    }
  }
  common_limits <- c(all_min, all_max)
  
  cat("    Color limits:", round(common_limits, 2), "\n")
  
  # Create maps for each scenario
  scenario_maps <- list()
  
  for (i in 1:4) {
    ssp <- ssps[i]
    label <- ssp_labels[i]
    
    if (!is.null(scenario_rasts[[i]])) {
      # CHANGE: Only show titles on the first row (row_idx == 1)
      show_title <- (row_idx == 1)
      
      # CHANGE: Only add legend to the first map of the first row
      add_legend <- (i == 1)
      
      scenario_maps[[i]] <- create_richness_map(
        file.path(richness_path, paste0(life_form, "_richness_", ssp, ".tif")),
        label, 
        color_palette, 
        common_limits,
        add_legend = add_legend,
        add_mess = (ssp != "cur" && !is.null(mess_polygons[[ssp]])),
        mess_polygon = mess_polygons[[ssp]],
        show_title = show_title  # NEW: pass the parameter
      )
    }
  }
  
  # CHANGE: Add life form label as a row title (left side)
  # This will be handled by plot_annotation title for each row
  
  # Combine SSP maps in a row
  ssp_row <- wrap_plots(scenario_maps, ncol = 4, widths = c(1, 1, 1, 1)) +
    plot_annotation(title = full_names[life_form],
                    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16)))
  
  supp_plot_list[[life_form]] <- ssp_row
}

# ============================================================================
# COMBINE ALL LIFE FORMS

if (length(supp_plot_list) == 0) {
  stop("No plots created! Check your file paths and data.")
}

figure_supp <- wrap_plots(supp_plot_list, ncol = 1) +
  plot_annotation(
    theme = theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5))
  )

print(figure_supp)

# ============================================================================
# SAVE SUPPLEMENTARY FIGURE
# 

ggsave("Figures/FigureS_lf_rich_all_SSPs3.png", 
       figure_supp, 
       width = 18, 
       height = 22, 
       dpi = 400)

list.files("outputs/life_form")



# ============================================================================
# FIGURE 4: LIFE FORM PROPORTION MAPS - CURRENT + SSP5
# ============================================================================

library(terra)
library(ggplot2)
library(tidyterra)
library(patchwork)
library(scico)
library(sf)
library(dplyr)
library(tidyr)

# Define Lambert CRS
lambert_crs <- "+proj=lcc +lat_1=33 +lat_2=45 +lat_0=39 +lon_0=53 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

# Paths to proportion rasters
prop_path <- "outputs/life_form/"

# Life forms - CORRECT ORDER
lf <- c("Phanerophyte", "Chamaephyte", "Hemicryptophyte", "Geophyte", "Therophyte")

# Full names for labels
full_names <- c(
  Phanerophyte = "Phanerophytes",
  Chamaephyte = "Chamaephytes",
  Hemicryptophyte = "Hemicryptophytes",
  Geophyte = "Geophytes",
  Therophyte = "Therophytes"
)

# Scenarios
scenarios <- c("cur", "ssp5")
scenario_labels <- c("cur" = "Current", "ssp5" = "SSP5-8.5")

# ============================================================================
# LOAD PROPORTION RASTERS

load_proportion_rasters <- function(prop_path, lf_names, scenarios) {
  prop_rasters <- list()
  
  for (lf_name in lf_names) {
    for (sc in scenarios) {
      fname <- paste0(lf_name, "_proportion_", sc, ".tif")
      file_path <- file.path(prop_path, fname)
      
      if (file.exists(file_path)) {
        r <- rast(file_path)
        r <- project(r, lambert_crs)
        prop_rasters[[paste0(lf_name, "_", sc)]] <- r
      } else {
        cat("Warning: File not found:", fname, "\n")
      }
    }
  }
  return(prop_rasters)
}

prop_rasters <- load_proportion_rasters(prop_path, lf, scenarios)

# ============================================================================
# GET MAX VALUES PER LIFE FORM FOR COLOR SCALE
# 

max_values <- sapply(lf, function(lf_name) {
  relevant <- prop_rasters[grep(paste0("^", lf_name, "_"), names(prop_rasters))]
  if (length(relevant) > 0) {
    max(sapply(relevant, function(r) global(r, "max", na.rm = TRUE)[1, 1]))
  } else {
    NA
  }
})
names(max_values) <- lf

# ============================================================================
# FUNCTION: Create proportion map
# 

plot_proportion_map <- function(raster, name, life_form, scenario, 
                                 max_val, show_title = FALSE, add_mess = FALSE, 
                                 mess_polygon = NULL, show_mean = TRUE,
                                 show_legend = FALSE) {
  
  # Calculate mean value
  mean_val <- global(raster, "mean", na.rm = TRUE)[1, 1]
  mean_label <- paste0("Mean: ", sprintf("%.2f", mean_val * 100), "%")
  
  # Start building the plot
  p <- ggplot() +
    geom_spatraster(data = raster) +
    coord_sf(crs = lambert_crs)
  
  # Add MESS polygon for future scenario
  if (add_mess && !is.null(mess_polygon) && nrow(mess_polygon) > 0) {
    p <- p + geom_sf(data = mess_polygon, fill = NA, color = "black", linewidth = 0.5)
  }
  
  # Add scale and theme
  p <- p +
    scale_fill_scico(
      name = "Proportion",
      palette = "roma",
      direction = -1,
      limits = c(0, max_val),
      na.value = "white",
      guide = if(show_legend) {
        guide_colorbar(
          barheight = unit(4, "cm"),
          barwidth = unit(0.6, "cm"),
          title.position = "top",
          title.theme = element_text(size = 14, face = "bold"),
          label.theme = element_text(size = 12)
        )
      } else {
        "none"
      }
    ) +
    theme_minimal(base_size = 14) +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      plot.margin = margin(0, 0, 0, 0, "mm"),
      legend.position = if(show_legend) "left" else "none",
      legend.title = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 12),
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold",
                                margin = margin(b = 5))
    )
  
  # Add title if requested
  if (show_title) {
    p <- p + labs(title = scenario_labels[scenario])
  }
  
  # Add mean label
  if (show_mean) {
    p <- p + annotate("text", x = Inf, y = Inf, label = mean_label,
                      hjust = 1.1, vjust = 2, size = 4.5, fontface = "bold")
  }
  
  return(p)
}

# ============================================================================
# CREATE MAPS FOR FIGURE 4 (CURRENT + SSP5)

cat("Creating Figure 4 (Current + SSP5 proportions)...\n")

# Get MESS polygon for SSP5
mess_polygon_ssp5 <- NULL
if (exists("novel_plg_5") && !is.null(novel_plg_5) && nrow(novel_plg_5) > 0) {
  mess_polygon_ssp5 <- novel_plg_5
}

# Create maps - store in a list for each row
map_rows <- list()

for (i in seq_along(lf)) {
  lf_name <- lf[i]
  
  # Current map
  cur_key <- paste0(lf_name, "_cur")
  if (cur_key %in% names(prop_rasters)) {
    # Show title only on first row
    show_title <- (i == 1)
    # Show legend on ALL Current maps (entire first column)
    show_legend <- TRUE  # CHANGED: legend on all Current maps
    
    p_cur <- plot_proportion_map(
      prop_rasters[[cur_key]], 
      cur_key,
      lf_name, 
      "cur", 
      max_values[lf_name],
      show_title = show_title,
      add_mess = FALSE,
      show_mean = TRUE,
      show_legend = show_legend
    )
  } else {
    p_cur <- ggplot() + theme_void()
  }
  
  # SSP5 map
  ssp5_key <- paste0(lf_name, "_ssp5")
  if (ssp5_key %in% names(prop_rasters)) {
    p_ssp5 <- plot_proportion_map(
      prop_rasters[[ssp5_key]], 
      ssp5_key,
      lf_name, 
      "ssp5", 
      max_values[lf_name],
      show_title = TRUE,  # No titles on SSP5 column
      add_mess = TRUE,
      mess_polygon = mess_polygon_ssp5,
      show_mean = TRUE,
      show_legend = FALSE  # No legend on SSP5 column
    )
  } else {
    p_ssp5 <- ggplot() + theme_void()
  }
  
  # Combine row: Current + SSP5
  row_plot <- p_cur + p_ssp5 +
    plot_layout(ncol = 2, widths = c(1, 1))
  
  map_rows[[i]] <- row_plot
}

# Combine all rows
figure4_maps <- wrap_plots(map_rows, ncol = 1) +
  plot_annotation(
    #title = "Life Form Proportions: Current vs SSP5-8.5",
    theme = theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5))
  )

print(figure4_maps)

ggsave("Figures/Figure4_maps.png", 
       figure4_maps, 
       width = 12,      # WIDE for side-by-side
       height = 16,     # TALL for 5 rows
       dpi = 400)

# ============================================================================
# CREATE HISTOGRAMS (Current vs SSP5 for each life form)

cat("Creating histograms...\n")

plot_histogram <- function(lf_name, prop_rasters) {
  
  cur_key <- paste0(lf_name, "_cur")
  ssp5_key <- paste0(lf_name, "_ssp5")
  
  if (!(cur_key %in% names(prop_rasters)) || !(ssp5_key %in% names(prop_rasters))) {
    return(ggplot() + theme_void())
  }
  
  # Extract values
  cur_vals <- values(prop_rasters[[cur_key]])
  ssp5_vals <- values(prop_rasters[[ssp5_key]])
  
  # Create data frame
  df <- data.frame(
    value = c(cur_vals, ssp5_vals),
    scenario = rep(c("Current", "SSP5-8.5"), times = c(length(cur_vals), length(ssp5_vals)))
  )
  df <- na.omit(df)
  
  # Calculate mean for each scenario
  mean_cur <- mean(df$value[df$scenario == "Current"], na.rm = TRUE)
  mean_ssp5 <- mean(df$value[df$scenario == "SSP5-8.5"], na.rm = TRUE)
  
  # Create plot
  p <- ggplot(df, aes(x = value * 100, fill = scenario)) +
    geom_histogram(position = "identity", alpha = 0.6, bins = 30) +
    geom_vline(xintercept = mean_cur * 100, color = "#1b9e77", linetype = "dashed", linewidth = 0.8) +
    geom_vline(xintercept = mean_ssp5 * 100, color = "#d95f02", linetype = "dashed", linewidth = 0.8) +
    scale_fill_manual(values = c("Current" = "#1b9e77", "SSP5-8.5" = "#d95f02")) +
    coord_cartesian(xlim = c(0, 100)) +
    labs(title = full_names[lf_name], x = "Proportion (%)", y = "") +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.title = element_blank(),
      legend.text = element_text(size = 12),
      axis.title.x = element_text(size = 12),
      axis.text = element_text(size = 14)
    )
  
  return(p)
}

# Create histograms for each life form
histogram_list <- list()
for (i in seq_along(lf)) {
  p <- plot_histogram(lf[i], prop_rasters)
  # Remove legend from all but last
  if (i != length(lf)) {
    p <- p + theme(legend.position = "none")
  }
  histogram_list[[i]] <- p
}

figure4_hist <- wrap_plots(histogram_list, ncol = 1) +
  plot_annotation(
    theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))
  )

print(figure4_hist)

ggsave("Figures/Figure4_hist_new.png", 
       figure4_hist, 
       width = 8,       # NARROW for side-by-side
       height = 16,     # TALL for 5 rows
       dpi = 400)



# ============================================================================
# SUPPLEMENTARY FIGURE: ALL SSPs PROPORTION MAPS


cat("\nCreating Supplementary Figure (All SSPs proportions)...\n")

# Load all SSPs
all_scenarios <- c("cur", "ssp1", "ssp3", "ssp5")
all_scenario_labels <- c("cur" = "Current", "ssp1" = "SSP1-2.6", 
                         "ssp3" = "SSP3-7.0", "ssp5" = "SSP5-8.5")

# Load all proportion rasters
all_prop_rasters <- load_proportion_rasters(prop_path, lf, all_scenarios)

# Get max values for all SSPs
all_max_values <- sapply(lf, function(lf_name) {
  relevant <- all_prop_rasters[grep(paste0("^", lf_name, "_"), names(all_prop_rasters))]
  if (length(relevant) > 0) {
    max(sapply(relevant, function(r) global(r, "max", na.rm = TRUE)[1, 1]))
  } else {
    NA
  }
})
names(all_max_values) <- lf

# Get MESS polygons for each SSP
mess_polygons <- list(
  ssp1 = if (exists("novel_plg_1") && !is.null(novel_plg_1) && nrow(novel_plg_1) > 0) novel_plg_1 else NULL,
  ssp3 = if (exists("novel_plg_3") && !is.null(novel_plg_3) && nrow(novel_plg_3) > 0) novel_plg_3 else NULL,
  ssp5 = if (exists("novel_plg_5") && !is.null(novel_plg_5) && nrow(novel_plg_5) > 0) novel_plg_5 else NULL
)

# ============================================================================
# Create proportion map

plot_proportion_map_supp <- function(raster, name, life_form, scenario, 
                                      max_val, show_title = FALSE, add_mess = FALSE, 
                                      mess_polygon = NULL, show_mean = TRUE,
                                      show_legend = FALSE) {
  
  # Calculate mean value
  mean_val <- global(raster, "mean", na.rm = TRUE)[1, 1]
  mean_label <- paste0("Mean: ", sprintf("%.2f", mean_val * 100), "%")
  
  # Start building the plot
  p <- ggplot() +
    geom_spatraster(data = raster) +
    coord_sf(crs = lambert_crs)
  
  # Add MESS polygon for future scenario
  if (add_mess && !is.null(mess_polygon) && nrow(mess_polygon) > 0) {
    p <- p + geom_sf(data = mess_polygon, fill = NA, color = "black", linewidth = 0.5)
  }
  
  # Add scale and theme
  p <- p +
    scale_fill_scico(
      name = "Proportion",
      palette = "roma",
      direction = -1,
      limits = c(0, max_val),
      na.value = "white",
      guide = if(show_legend) {
        guide_colorbar(
          barheight = unit(4, "cm"),
          barwidth = unit(0.6, "cm"),
          title.position = "top",
          title.theme = element_text(size = 14, face = "bold"),
          label.theme = element_text(size = 12)
        )
      } else {
        "none"
      }
    ) +
    theme_minimal(base_size = 14) +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      plot.margin = margin(0, 0, 0, 0, "mm"),
      legend.position = if(show_legend) "left" else "none",
      legend.title = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 12),
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold",
                                margin = margin(b = 5))
    )
  
  # FIX: Show title ONLY on first row
  if (show_title) {
    p <- p + labs(title = all_scenario_labels[scenario])
  }
  
  # Add mean label
  if (show_mean) {
    p <- p + annotate("text", x = Inf, y = Inf, label = mean_label,
                      hjust = 1.1, vjust = 2, size = 4.5, fontface = "bold")
  }
  
  return(p)
}

# ============================================================================
# CREATE SUPPLEMENTARY FIGURE
# ============================================================================

supp_map_list <- list()

for (i in seq_along(lf)) {
  lf_name <- lf[i]
  
  scenario_maps <- list()
  
  for (j in seq_along(all_scenarios)) {
    sc <- all_scenarios[j]
    key <- paste0(lf_name, "_", sc)
    
    if (key %in% names(all_prop_rasters)) {
      # FIX: Show titles ONLY on first row (i == 1)
      show_title <- (i == 1)  # CHANGED: Only first row shows titles
      
      add_mess <- (sc != "cur" && !is.null(mess_polygons[[sc]]))
      
      # Legend on ALL rows of first column (Current)
      show_legend <- (sc == "cur")
      
      p <- plot_proportion_map_supp(
        all_prop_rasters[[key]],
        key,
        lf_name,
        sc,
        all_max_values[lf_name],
        show_title = show_title,
        add_mess = add_mess,
        mess_polygon = mess_polygons[[sc]],
        show_mean = TRUE,
        show_legend = show_legend
      )
    } else {
      p <- ggplot() + theme_void()
    }
    
    scenario_maps[[j]] <- p
  }
  
  # Combine row: Current + SSP1 + SSP3 + SSP5
  row_plot <- scenario_maps[[1]] + scenario_maps[[2]] + scenario_maps[[3]] + scenario_maps[[4]] +
    plot_layout(ncol = 4, widths = c(1, 1, 1, 1))
  
  supp_map_list[[i]] <- row_plot
}

# Combine all rows
figure_supp_prop <- wrap_plots(supp_map_list, ncol = 1) +
  plot_annotation(
    theme = theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5))
  )

print(figure_supp_prop)

# ============================================================================
# SAVE

ggsave("Figures/FigureS_proportion_maps_all_SSPs.png", 
       figure_supp_prop, 
       width = 18, 
       height = 16, 
       dpi = 400)

cat("Supplementary figure saved: Figures/FigureS_proportion_maps_all_SSPs.png\n")

list.files("outputs/richness_maps/richness")



# ============================================================================
# FIGURE: RICHNESS CHANGE MAPS FOR ALL LIFE FORMS ACROSS SSPs
# ============================================================================


library(terra)
library(ggplot2)
library(tidyterra)
library(sf)
library(patchwork)

# Define Lambert CRS
lambert_crs <- "+proj=lcc +lat_1=33 +lat_2=45 +lat_0=39 +lon_0=53 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

# Paths
richness_path <- "outputs/richness_maps/richness/"
change_path <- "outputs/life_form/"

# Life forms
lf <- c("Total", "Phanerophyte", "Chamaephyte", "Hemicryptophyte", "Geophyte", "Therophyte")

# Full names for labels
full_names <- c(
  Total = "Total Species",
  Phanerophyte = "Phanerophytes",
  Chamaephyte = "Chamaephytes",
  Hemicryptophyte = "Hemicryptophytes",
  Geophyte = "Geophytes",
  Therophyte = "Therophytes"
)

# SSPs - named vector for proper mapping
ssps <- c("ssp1", "ssp3", "ssp5")
ssp_labels <- c(
  "ssp1" = "SSP1-2.6",
  "ssp3" = "SSP3-7.0", 
  "ssp5" = "SSP5-8.5"
)

# MESS polygons
mess_polygons <- list(
  ssp1 = if (exists("novel_plg_1") && !is.null(novel_plg_1) && nrow(novel_plg_1) > 0) novel_plg_1 else NULL,
  ssp3 = if (exists("novel_plg_3") && !is.null(novel_plg_3) && nrow(novel_plg_3) > 0) novel_plg_3 else NULL,
  ssp5 = if (exists("novel_plg_5") && !is.null(novel_plg_5) && nrow(novel_plg_5) > 0) novel_plg_5 else NULL
)

# ============================================================================
# FUNCTION: Load change raster

load_change_raster <- function(lf_name, ssp, change_path, richness_path) {
  
  if (lf_name == "Total") {
    cur_file <- file.path(richness_path, "richness_cur.tif")
    ssp_file <- file.path(richness_path, paste0("richness_", ssp, ".tif"))
    
    if (file.exists(cur_file) && file.exists(ssp_file)) {
      cur_rast <- rast(cur_file)
      ssp_rast <- rast(ssp_file)
      change_rast <- ((ssp_rast - cur_rast) / cur_rast) * 100
      change_rast[cur_rast == 0] <- NA
      return(change_rast)
    } else {
      return(NULL)
    }
  } else {
    change_file <- file.path(change_path, paste0(lf_name, "_", ssp, "_pct_change.tif"))
    
    if (file.exists(change_file)) {
      return(rast(change_file))
    } else {
      cur_file <- file.path(change_path, paste0(lf_name, "_richness_cur.tif"))
      ssp_file <- file.path(change_path, paste0(lf_name, "_richness_", ssp, ".tif"))
      
      if (file.exists(cur_file) && file.exists(ssp_file)) {
        cur_rast <- rast(cur_file)
        ssp_rast <- rast(ssp_file)
        change_rast <- ((ssp_rast - cur_rast) / cur_rast) * 100
        change_rast[cur_rast == 0] <- NA
        return(change_rast)
      } else {
        return(NULL)
      }
    }
  }
}

# ============================================================================
# FUNCTION: Create change map - FIXED LEGEND

create_change_map <- function(change_raster, ssp, show_title = FALSE, add_mess = FALSE, 
                               mess_polygon = NULL, show_legend = FALSE) {
  
  if (is.null(change_raster)) {
    return(ggplot() + 
             annotate("text", x = 0.5, y = 0.5, label = "Data not available") +
             theme_void())
  }
  
  change_raster_lcc <- project(change_raster, lambert_crs)
  
  # Define breakpoints (in % change)
  breaks <- c(-Inf, -50, -20, 20, 50, Inf)
  
  # Reclassify raster
  change_raster_class <- classify(change_raster_lcc, 
                                   rcl = matrix(c(breaks[-length(breaks)], breaks[-1], 1:5), ncol = 3))
  
  labels <- c("Strong Loss (<-50%)", 
              "Moderate Loss (-50% to -20%)", 
              "Stable (-20% to +20%)", 
              "Moderate Gain (+20% to +50%)", 
              "Strong Gain (>+50%)")
  
  change_raster_class <- as.factor(change_raster_class)
  levels(change_raster_class) <- data.frame(ID = 1:5, class = labels)
  names(change_raster_class) <- "class"
  
  p <- ggplot() +
    geom_spatraster(data = change_raster_class) +
    coord_sf(crs = lambert_crs)
  
  if (add_mess && !is.null(mess_polygon) && nrow(mess_polygon) > 0) {
    p <- p + geom_sf(data = mess_polygon, fill = NA, color = "black", linewidth = 0.4)
  }
  
  p <- p +
    scale_fill_manual(
      values = c(
        "Strong Loss (<-50%)" = "#d73027",
        "Moderate Loss (-50% to -20%)" = "#fc8d59",
        "Stable (-20% to +20%)" = "#ffffbf",
        "Moderate Gain (+20% to +50%)" = "#91bfdb",
        "Strong Gain (>+50%)" = "#4575b4"
      ),
      drop = FALSE,
      na.value = "transparent",  # FIXED: Use transparent for NA
      na.translate = FALSE,       # Don't show NA in legend
      name = "Richness Change",
      guide = if(show_legend) {
        guide_legend(nrow = 2, byrow = TRUE, title.position = "top")
      } else {
        "none"
      }
    ) +
    theme_minimal(base_size = 12) +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.margin = margin(0, 0, 0, 0, "mm"),
      legend.position = if(show_legend) "bottom" else "none",
      legend.justification = "center",
      legend.title = element_text(size = 11, face = "bold"),
      legend.text = element_text(size = 9),
      legend.box = "horizontal",
      legend.margin = margin(t = 5, b = 5)
    )
  
  if (show_title) {
    p <- p + labs(title = ssp_labels[ssp])
  }
  
  return(p)
}

# ============================================================================
# CREATE CHANGE MAPS - WITHOUT LIFE FORM LABELS
# 

cat("Creating change maps...\n")

all_rows <- list()

for (row_idx in 1:length(lf)) {
  lf_name <- lf[row_idx]
  
  cat("  Processing:", lf_name, "\n")
  
  ssp_maps <- list()
  
  for (col_idx in 1:length(ssps)) {
    ssp <- ssps[col_idx]
    
    change_raster <- load_change_raster(lf_name, ssp, change_path, richness_path)
    
    if (!is.null(change_raster)) {
      show_title <- (row_idx == 1)
      show_legend <- (row_idx == length(lf) && col_idx == 1)
      add_mess <- TRUE
      
      p <- create_change_map(
        change_raster,
        ssp,
        show_title = show_title,
        add_mess = add_mess,
        mess_polygon = mess_polygons[[ssp]],
        show_legend = show_legend
      )
    } else {
      p <- ggplot() + 
        annotate("text", x = 0.5, y = 0.5, label = "No data") +
        theme_void()
    }
    
    ssp_maps[[col_idx]] <- p
  }
  
  # Combine SSPs in a row
  row_plot <- ssp_maps[[1]] + ssp_maps[[2]] + ssp_maps[[3]] +
    plot_layout(ncol = 3, widths = c(1, 1, 1))
  
  all_rows[[row_idx]] <- row_plot
}

# Combine all rows
figure_change <- wrap_plots(all_rows, ncol = 1) +
  plot_annotation(
    theme = theme(plot.title = element_blank())
  )

print(figure_change)

# ============================================================================
# SAVE
# ============================================================================

dir.create("Figures", showWarnings = FALSE, recursive = TRUE)

ggsave("Figures/Figure_change_maps_no_labels.png", 
       figure_change, 
       width = 8, 
       height = 15, 
       dpi = 400)

cat("Change maps saved: Figures/Figure_change_maps_no_labels.png\n")



### more details add by using photoshop