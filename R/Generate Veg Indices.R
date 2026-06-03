
### Script to download MSAVI from HLS VI product ###

library(earthdatalogin)
library(rstac)
library(imager)
library(tidyverse)
library(xts)
library(dygraphs)
library(leaflet)
library(terra)
library(tidyterra)



# Set up auth for earthdata
earthdatalogin::edl_netrc()

# Create output dir
outdir <- "rasters/MSAVI_30m"
if(!dir.exists(outdir)) {
  dir.create(outdir)
}



### Explore feature collection ###

# Define CMR-STAC endpoint
s = stac("https://cmr.earthdata.nasa.gov/stac/LPCLOUD/")

# Define product names for Landsat 8/9 and Sentinel 2-A/2-B
HLS_col <- list("HLSS30_2.0", "HLSL30_2.0")

# Define ROI
gl_bbox <- ext(22.8, 27.0, -19.1, -14.9)
gl_roi <- gl_bbox |> 
  vect(crs = 'epsg:4326')


# Viz ROI on interactive map
leaflet() |> 
  addPolygons(data = gl_roi, fill = FALSE) |> 
  addProviderTiles(providers$Esri.WorldImagery) |> 
  addMiniMap(zoomLevelFixed = 5)


# Define bbox for querying tiles
gl_bbox2 <- gl_bbox[c(1,3,2,4)]

# Define time period
# gl_datetime <- '2022-03-01T00:00:00Z/2025-07-31T23:59:59Z'
gl_datetime <- '2022-03-01T00:00:00Z/2022-03-31T23:59:59Z'


# Query STAC endpoint
initial_query <- s |>
    stac_search(collections = HLS_col,
                bbox = gl_bbox2,
                datetime = gl_datetime,
                limit = 100) |>
    post_request()
print(initial_query)

# 2. Automatically loop through and fetch all remaining pages (the full 599)
all_items <- initial_query |> 
  items_fetch()
print(all_items)

# Look what's inside product query
all_items$features[[1]]

# And view assets of each item
assets <- items_assets(all_items)
print(assets)


# Extract browse image from first feature
browse_image_url <- items$features[[1]]$assets$browse$href
browse <- load.image(browse_image_url)
plot(browse)


# Store results in 'sf' format
sf_items <- items_as_sf(all_items)
View(sf_items)

ggplot() +
  geom_sf(data = sf_items, aes(fill = `eo:cloud_cover`), alpha = 0.1) +
  theme_bw() +
  theme(panel.grid = element_blank())



# Retrieve Granule ID for each feature
granule_id <- sapply(all_items$features, function(feature) feature$id)
# Add as first column in sf_items
sf_items <- cbind(granule = granule_id, sf_items)
View(sf_items)



# Define a function to extract asset urls for selected bands
# # This also includes a check to ensure the correct bands are extracted
# # # depending on the collection (HLSL30 or HLSS30)
extract_asset_urls <- function(feature) {
    collection_id <- feature$collection
    if (collection_id == "HLSS30_2.0") {
        bands = c('B8A','B04','Fmask')
    } else if (collection_id == "HLSL30_2.0") {
        bands = c('B05','B04','Fmask')}
    sapply(bands, function(band) feature$assets[[band]]$href)
}
# Retrieve Asset URLs for each feature using our extract_asset_urls function and transpose them to columns
asset_urls <- t(sapply(all_items$features, extract_asset_urls))
View(asset_urls)


#rename cols for clarity and add to sf object
colnames(asset_urls) <- c('nir', 'red', 'fmask')
sf_items <- cbind(sf_items, asset_urls)
View(sf_items)

# Filter based on cloud cover
sf_items2 <- sf_items[sf_items$eo.cloud_cover < 75,]  #lower than 30%
# Reset Row Indices
row.names(sf_items2) <- NULL
View(sf_items2)

ggplot() +
  geom_sf(data = sf_items2, aes(fill = eo.cloud_cover), alpha = 0.1) +
  theme_bw() +
  theme(panel.grid = element_blank())





### Query data ###

# setGDALconfig("GDAL_HTTP_UNSAFESSL", value = "YES")
# setGDALconfig("GDAL_HTTP_COOKIEFILE", value = ".rcookies")
# setGDALconfig("GDAL_HTTP_COOKIEJAR", value = ".rcookies")
# setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", value = "EMPTY_DIR")
# setGDALconfig("CPL_VSIL_CURL_ALLOWED_EXTENSIONS", value = "TIF")

# This function reads an HLS scene from a URL, applies the scale factor if necessary, and optionally crops and
# masks the scene based on a polygon. It requries the above GDAL configurations and a .netrc file. A .netrc
# can be created by running `earthdatalogin::edl_netrc()`.
open_hls <- function(url, roi = NULL) {
  # Add VSICURL prefix
  # url <- paste0('/vsicurl/', url)
  # Retrieve metadata
  meta <- describe(url)
  # Check if dataset is Quality Layer (Fmask) - no scaling this asset (int8 datatype)
  is_fmask <- any(grep("Fmask", meta))
  # Check if Scale is present in band metadata
  will_autoscale <- any(grep("Scale:", meta))
  # Read the raster
  r <- rast(url)
  # Apply Scale Factor if necessary
  if (!will_autoscale && !is_fmask){
    print(paste("No scale factor found in band metadata. Applying scale factor of 0.0001 to", basename(url)))
    r <- r * 0.0001
  }
  # Crop if roi specified
  if (!is.null(roi)){
    # Reproject roi to match crs of r
    roi_reproj <- project(roi, crs(r))
    r <- mask(crop(r, roi_reproj), roi_reproj)
  }
return(r)
}


# Test opening and crop
red <- open_hls(sf_items2$red[1], gl_roi)
plot(red)


# Read in all bands
red_stack <- map(sf_items2$red, open_hls, roi = gl_roi, .progress = TRUE)
nir_stack <- map(sf_items2$nir, open_hls, roi = gl_roi, .progress = TRUE)
fmask_stack <- map(sf_items2$fmask, open_hls, roi = gl_roi, .progress = TRUE)



### Process rasters to calculate MSAVI and NDVI ###

calculate_NDVI <- function(nir, red){
  ndvi <- (nir - red) / (nir + red)
  
  return(ndvi)
}

calculate_MSAVI <- function(nir, red){
  msavi <- (2 * nir + 1 - sqrt((2 * nir + 1)^2 - 8 * (nir - red))) / 2
  
  return(msavi)
}

# Calculate MSAVI For All of our Scenes
msavi_stack <- mapply(calculate_MSAVI, nir_stack, red_stack, SIMPLIFY = FALSE)
# Rename the Scenes in our List
names(msavi_stack) <- as_date(sf_items2$datetime)
# Create a single Rast Object from our list
# msavi_stacks <- terra::rast(msavi_stack)


# Create a color palette 
pal <- colorNumeric(terrain.colors(n = 100), c(0,1) ,na.color = "transparent", reverse = TRUE)

leaflet() |> 
    addProviderTiles(providers$Esri.WorldImagery) |>
    addRasterImage(msavi_stack[[1]], color = pal, opacity = 1) |>
    addPolygons(data = gl_roi, fill = FALSE) |>
    addMiniMap(zoomLevelFixed = 5) |>
    leaflet::addLegend(pal = pal, values = c(0,1), title = "NDVI")



# Test fmask
fmask <- fmask_stack[[23]]
plot(fmask)


# Filter based on quality
build_mask <- function(fmask, selected_bit_nums){
  # Create a mask of all zeros
  mask <- rast(fmask, vals=0)
  for (b in selected_bit_nums){
    # Apply Bitwise AND to fmask values and selected bit numbers
    mask_temp <- app(fmask, function(x) bitwAnd(x, bitwShiftL(1,b)) >0)
    # Update Mask to maintain only 1 layer with bitwise OR
    mask <- mask | mask_temp
  }
  return(mask)
}

selected_bit_nums <- c(1,2,3,4,5)
qmask <- build_mask(fmask[[1]], selected_bit_nums)
plot(qmask)


# Create List of Masks
qmask_stack <- lapply(fmask_stack, build_mask, selected_bit_nums=selected_bit_nums)

# Apply Mask to NDVI using NA Values
msavi_masked <- mapply(function(x, y) {
  mask(x, y, maskvalue = TRUE, updatevalue = NA)
}, msavi_stack, qmask_stack, SIMPLIFY = FALSE)



plot(msavi_masked[[23]])

leaflet() |> 
    addProviderTiles(providers$Esri.WorldImagery) |>
    addRasterImage(msavi_masked[[23]] |> 
      project('epsg:4326') |> 
      aggregate(fact = 2, fun = "mean"), color = pal, opacity = 1) |>
    addPolygons(data = gl_roi, fill = FALSE) |>
    addMiniMap(zoomLevelFixed = 5) |>
    leaflet::addLegend(pal = pal, values = c(0,1), title = "NDVI")


# 1. Define your target CRS (Let's use UTM Zone 35N / EPSG:32635)
target_crs <- "EPSG:32635"

# 2. Iterate through your list of tiles and reproject if necessary
# Assuming 'msavi_masked' is a standard R list of SpatRasters
projected_list <- lapply(msavi_masked, function(tile) {
  
  # Check if the tile's CRS is different from the target
  # We use same.crs() to safely compare them
  if (!same.crs(tile, target_crs)) {
    # Project the tile to the new CRS. 
    # Use method = "near" for discrete data or "bilinear" for continuous (like MSAVI/NDVI)
    return(project(tile,
      target_crs,
      method = "bilinear",
      res = 30,          # FORCE 30m resolution
      origin = c(0, 0)   # FORCE grid alignment
      ))
  } else {
    return(tile)
  }
})


msavi_masked2 <- mosaic(sprc(projected_list), fun = "mean")


ggplot() +
  geom_spatraster(data = project(msavi_masked2, 'epsg:4326')) +
  scale_fill_viridis_c("MSAVI") +
  geom_spatvector(data = gl_roi, fill = NA, color = "blue") +
  theme_bw()


