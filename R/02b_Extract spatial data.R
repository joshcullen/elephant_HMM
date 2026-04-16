
### Extract values of spatial layers for elephant locs ###

library(tidyverse)
library(terra)
library(tidyterra)



# 1. List all raw tif files
ndvi_dir <- "rasters/NDVI_300m"
tif_files <- list.files(ndvi_dir, pattern = "tif$", full.names = TRUE)

# 2. Extract unique date strings from the filenames (e.g., "20220301")
# Using regex to grab the 8 digits between underscores
date_strings <- sub(".*_(\\d{8})_.*", "\\1", basename(tif_files))
unique_dates <- unique(date_strings)

# 3. Create a directory to store the lightweight VRT files
ndvi_vrt_dir <- "rasters/ndvi_vrt_mosaics"
# dir.create(ndvi_vrt_dir, showWarnings = FALSE)

# 4. Loop through each unique date, find the matching tiles, and build a VRT
for (d in unique_dates) {
  # Find all files (tile0, tile1) that match this specific date
  date_files <- tif_files[grep(d, tif_files)]
  reg <- unique(str_extract(basename(date_files), "^[A-Z]*"))
  
  # Define the output VRT filename
  out_vrt <- file.path(ndvi_vrt_dir, paste0(reg, "_NDVI_", d, ".vrt"))
  
  # Create the virtual mosaic
  vrt(date_files, out_vrt)
}


# Build VRT time series stack
reg <- unique(str_extract(basename(tif_files), "^[A-Z]*"))
ndvi_stack <- vector("list", length = 2) |> 
  set_names(reg)

for (r in reg) {
  vrt_files <- list.files(ndvi_vrt_dir, pattern = r, full.names = TRUE)
  ndvi_stack[[r]] <- rast(vrt_files)
  
  # Assign actual Date attributes to the layers
  vrt_dates_str <- sub(".*_(\\d{8})\\.vrt$", "\\1", basename(vrt_files))
  raster_dates <- as.Date(vrt_dates_str, format = "%Y%m%d")
  time(ndvi_stack[[r]]) <- raster_dates
  names(ndvi_stack[[r]]) <- paste0("NDVI_", vrt_dates_str)
}

ggplot() + 
  tidyterra::geom_spatraster(data = ndvi_stack[["GL"]][[1:4]]) + 
  scale_fill_viridis_c() +
  theme_bw() + 
  facet_wrap(~lyr)

ggplot() + 
  tidyterra::geom_spatraster(data = ndvi_stack[["KAZA"]][[1:4]]) + 
  scale_fill_viridis_c() +
  theme_bw() + 
  facet_wrap(~lyr)


###PICK BACK UP FROM HERE###

# Assuming your data.frame is called 'df' and has columns:
# 'lon', 'lat', and 'obs_date' (as a Date object)

# 1. Function to find the index of the closest NDVI date
find_closest_layer <- function(obs_date, available_dates) {
  which.min(abs(available_dates - obs_date))
}

# 2. Assign the target layer index to your dataframe
df$target_layer <- sapply(df$obs_date, find_closest_layer, available_dates = raster_dates)

# 3. Extract efficiently by unique layer
unique_target_layers <- unique(df$target_layer)

# Create an empty vector in your dataframe to hold the results
df$NDVI_value <- NA 

for (i in unique_target_layers) {
  # Identify which rows in your dataframe need this specific raster layer
  row_indices <- which(df$target_layer == i)
  
  # Isolate the coordinates for just those rows (Must be in order: Longitude, Latitude)
  # cbind() creates the matrix format that terra::extract() loves
  xy_matrix <- cbind(df$lon[row_indices], df$lat[row_indices])
  
  # Extract values directly from the specific raster layer
  # We use ID = FALSE to return just a vector of values
  vals <- extract(ndvi_stack[[i]], xy_matrix, ID = FALSE)
  
  # Assign the values back to those specific rows in the main dataframe
  # Check if vals is a dataframe/matrix and extract the first column
  df$NDVI_value[row_indices] <- vals[, 1] 
}

# Optional: clean up the target_layer column if you don't need it anymore
df$target_layer <- NULL