
### Extract values of spatial layers for elephant locs ###

library(tidyverse)
library(terra)
library(tidyterra)
library(sf)
library(duckspatial)
library(tictoc)


### Load elephant data
dat <- read_csv("data_processed/Regularized_tracks.csv") |> 
  mutate(datetime = date,
         date = as_date(datetime))



### Process NDVI files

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
# for (d in unique_dates) {
#   # Find all files (tile0, tile1) that match this specific date
#   date_files <- tif_files[grep(d, tif_files)]
#   reg <- unique(str_extract(basename(date_files), "^[A-Z]*"))
  
#   # Define the output VRT filename
#   out_vrt <- file.path(ndvi_vrt_dir, paste0(reg, "_NDVI_", d, ".vrt"))
  
#   # Create the virtual mosaic
#   vrt(date_files, out_vrt)
# }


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


### Calculate rate of change in NDVI (per 10-day period)

# Calculate the difference between consecutive layers
# we subtract layers 1 to (n-1) from layers 2 to n
diff_stack <- ndvi_stack |> 
  map(~{.x[[2:nlyr(.x)]] - .x[[1:(nlyr(.x) - 1)]]})

# Divide by the time interval (10 days) to get the daily rate of change
# This standardizes the metric
# roc_stack <- map(diff_stack, ~{.x / 10})

ggplot() + 
  tidyterra::geom_spatraster(data = diff_stack[["KAZA"]][[1:4]]) + 
  scale_fill_gradientn(
    colors = wesanderson::wes_palette("Zissou1", 100, type = "continuous"),
    values = scales::rescale(c(min(values(diff_stack$KAZA[[1:4]]), na.rm=TRUE),
                               0,
                               max(values(diff_stack$KAZA[[1:4]]), na.rm=TRUE)
                              )),
    limits = c(min(values(diff_stack$KAZA[[1:4]]), na.rm=TRUE),
               max(values(diff_stack$KAZA[[1:4]]), na.rm=TRUE)),
    name = "NDVI Change",
    na.value = "transparent"
  ) +
  theme_bw() + 
  facet_wrap(~lyr)



### Extract NDVI values for closest date

# 1. Function to find the index of the closest NDVI date
find_closest_layer <- function(obs_date, available_dates) {
  which.min(abs(available_dates - obs_date))
}

# 2. Assign the target layer index to your dataframe
reg_times <- map(ndvi_stack, time)
dat_list <- dat |> 
  split(~region) |> 
  set_names(reg) |> 
  map2(.y = reg_times,
     .f = ~{
      idx <- sapply(.x$date, find_closest_layer, available_dates = .y)
      .x$target_layer <- idx
       
       return(.x)
     })

# 3. Extract efficiently by unique layer
unique_target_layers <- map(dat_list,
                            ~unique(.x$target_layer) |> sort()) |> 
  set_names(reg)

# Create an empty vector in your dataframe to hold the results
dat_list <- dat_list |> 
  map(~{
    .x |> 
      mutate(ndvi = NA,
             diff_ndvi = NA)
  })



for (r in reg) {

  # Filter by region
  df <- dat_list[[r]]
  lyrs <- unique_target_layers[[r]]

  for (i in lyrs) {
    
    # Identify which rows in your dataframe need this specific raster layer
    row_indices <- which(df$target_layer == i)
    
    # Isolate the coordinates for just those rows (Must be in order: Longitude, Latitude)
    # cbind() creates the matrix format that terra::extract() loves
    xy_matrix <- cbind(df$lon[row_indices], df$lat[row_indices])
    
    # Extract values directly from the specific raster layer
    # We use ID = FALSE to return just a vector of values
    ndvi_vals <- extract(ndvi_stack[[r]][[i]], xy_matrix)
    diff_vals <- extract(diff_stack[[r]][[i]], xy_matrix)
    
    # Assign the values back to those specific rows in the main dataframe
    # Check if vals is a dataframe/matrix and extract the first column
    df$ndvi[row_indices] <- ndvi_vals[, 1] 
    df$diff_ndvi[row_indices] <- diff_vals[, 1] 
  }

  dat_list[[r]] <- df
}

dat2 <- bind_rows(dat_list)

# Remove the target_layer column
dat2$target_layer <- NULL


# Viz NDVI by region
ggplot(dat2) +
  geom_density(aes(ndvi, fill = region), alpha = 0.6) +
  scale_fill_brewer("Region", palette = "Dark2") +
  theme_bw(base_size = 16)

# Viz NDVI by yday
ggplot(dat2 |> 
  mutate(yday = yday(date),
         year = year(date))) +
  geom_path(aes(yday, ndvi, color = region, group = id), linewidth = 0.25, alpha = 0.5) +
  scale_color_brewer("Region", palette = "Dark2", guide = "none") +
  theme_bw(base_size = 16) +
  facet_grid(region ~ year)



# Viz change in NDVI by region
ggplot(dat2) +
  geom_density(aes(diff_ndvi, fill = region), alpha = 0.6) +
  geom_rug(aes(diff_ndvi, color = region), alpha = 0.6, linewidth = 0.2) +
  scale_fill_brewer("Region", palette = "Dark2") +
  theme_bw(base_size = 16)

# Viz change in NDVI by yday
ggplot(dat2 |> 
  mutate(yday = yday(date),
         year = year(date))) +
  geom_path(aes(yday, diff_ndvi, color = region, group = id), linewidth = 0.25, alpha = 0.5) +
  scale_color_brewer("Region", palette = "Dark2", guide = "none") +
  theme_bw(base_size = 16) +
  facet_grid(region ~ year)



### Extract HFI (2020) ###

## Create VRT

# 1. List all the COG files
# (Assuming they still use a .tif or .tiff extension)
hfi_dir <- "rasters/HFI_2020"
hfi_files <- list.files(hfi_dir, pattern = "tif$", full.names = TRUE)

# 2. Define the output path for your new VRT
hfi_vrt_path <- "rasters/hfi_vrt_mosaics"
# dir.create(hfi_vrt_path, showWarnings = FALSE)
hfi_vrt_file <- paste0(hfi_vrt_path, "/hfi.vrt")

# 3. Create the virtual mosaic
# This single VRT will encompass all your regional tiles
# vrt(hfi_files, hfi_vrt_file)


## Extract values

# 1. Load the HFI VRT as a SpatRaster
hfi_rast <- rast(hfi_vrt_file)

# 2. Convert your dataframe coordinates into a SpatVector
# We explicitly state the original CRS is WGS84 (EPSG:4326)
# Ensure your column names match exactly (e.g., "lon", "lat")
pts_wgs84 <- vect(dat2, geom = c("lon", "lat"), crs = "EPSG:4326")

# 3. Reproject the points to match the raster's CRS
# We extract the CRS directly from the raster so it's a perfect match
pts_mollweide <- project(pts_wgs84, crs(hfi_rast))

# 4. Extract the values using the projected points
# ID = FALSE keeps the output clean
static_vals <- extract(hfi_rast, pts_mollweide, ID = FALSE) |> 
  unlist()

# Transform values to original scale (and replace 65535 (i.e. No Data) as NA)
hfi_vals <- ifelse(static_vals == 65535, NA, static_vals / 1000)

# 5. Attach the new values directly to your original dataframe
dat2$hfi <- hfi_vals



# Viz HFI by region
ggplot(dat2) +
  geom_density(aes(hfi, fill = region), alpha = 0.6) +
  scale_fill_brewer("Region", palette = "Dark2") +
  theme_bw(base_size = 16)

# Viz HFI by yday
ggplot(dat2 |> 
  mutate(yday = yday(date),
         year = year(date))) +
  geom_path(aes(yday, hfi, color = region, group = id), linewidth = 0.25, alpha = 0.5) +
  scale_color_brewer("Region", palette = "Dark2", guide = "none") +
  theme_bw(base_size = 16) +
  facet_grid(region ~ year)

# Viz HFI by hour
ggplot(dat2 |> 
  mutate(hour = hour(datetime),
         year = year(date)))  +
  geom_point(aes(hour, hfi, color = region), size = 0.25, alpha = 0.5) +
  scale_color_brewer("Region", palette = "Dark2", guide = "none") +
  theme_bw(base_size = 16) +
  facet_grid(region ~ year)


# Viz map of HFI for GL TFCA
gl_moll <- pts_mollweide |> 
                  filter(region == 'GL TFCA')
NAflag(hfi_rast) <- 64536  #Define "No Data" value for layer
gl_hfi <- crop(hfi_rast, gl_moll)

ggplot() +
  geom_spatraster(data = gl_hfi / 1000) +
  geom_sf(data = gl_moll, color = "chartreuse", pch = 21, fill = "transparent",
          size = 0.2, alpha = 0.1) +
  scale_fill_viridis_c("HFI (0-50)", option = "rocket") +
  theme_bw()


# Viz map of HFI for KAZA TFCA
kaza_moll <- pts_mollweide |> 
                  filter(region == 'KAZA TFCA')
kaza_hfi <- crop(hfi_rast, kaza_moll)

ggplot() +
  geom_spatraster(data = kaza_hfi / 1000) +
  geom_sf(data = kaza_moll, color = "chartreuse", pch = 21, fill = "transparent",
          size = 0.2, alpha = 0.1) +
  scale_fill_viridis_c("HFI (0-50)", option = "rocket") +
  theme_bw()






### Extract distance from water features ###

# Load water layers
gl_hydro <- st_read("data_raw/spatial_layers/GL_TFCA/Hydrology/Hydrology/gltp_hydrologyAlign.shp") |> 
  st_transform("+proj=utm +zone=36 +ellps=WGS84 +units=km +no_defs +south")

kaza_wb <- st_read("data_raw/spatial_layers/KAZA_TFCA/Hydrology/t4a_features_waterbodiesClip.shp") |> 
  st_transform("+proj=utm +zone=35 +ellps=WGS84 +units=km +no_defs +south") |> 
  select(OBJECTID)
kaza_rivers <- st_read("data_raw/spatial_layers/KAZA_TFCA/Hydrology/kztfca_riversAll.shp") |> 
  st_transform("+proj=utm +zone=35 +ellps=WGS84 +units=km +no_defs +south") |> 
  select(OBJECTID)
kaza_hydro <- rbind(kaza_wb, kaza_rivers)


ggplot() +
  geom_sf(data = gl_hydro) +
  theme_bw()

ggplot() +
  # geom_sf(data = kaza_hydro, linewidth = 0.1) +
  geom_sf(data = kaza_wb) +
  # geom_sf(data = kaza_rivers, linewidth = 0.1) +
  theme_bw()




# Calculate min dist 2 water (per region)
dat_list2 <- split(dat2, ~region)

tic()
dat3 <- pmap(list(dat = dat_list2,
                  proj = list("+proj=utm +zone=36 +ellps=WGS84 +units=km +no_defs +south",
                              "+proj=utm +zone=35 +ellps=WGS84 +units=km +no_defs +south"),
                  hydro = list(gl_hydro, kaza_wb)),
             .f = \(dat, proj, hydro) {
               
               dat_sf <- st_as_sf(dat, coords = c("x","y"), crs = proj, remove = FALSE)
               dist <- ddbs_distance(dat_sf, hydro) |> 
                 group_by(id_x) |>
                 summarize(dist = min(distance, na.rm = TRUE)) |>
                 collect() |> 
                 arrange(id_x)
               
               dat |> 
                 mutate(dist2water = dist$dist)
       }, .progress = TRUE) |> 
  bind_rows()
toc()  #took 2.5 min

summary(dat3)


# Viz dist 2 water by yday
dat3 |> 
  mutate(yday = yday(date)) |>
  
ggplot() +
  geom_point(aes(yday, dist2water), alpha = 0.01) +
  theme_bw(base_size = 14) +
  facet_wrap(~ id)



######################
### Export dataset ###
######################

write_csv(dat3, file = "data_processed/Covar_tracks.csv")
