
library(earthdatalogin)
library(furrr)
library(terra)
library(tidyterra)
library(tidyverse)
library(sf)
library(rstac)
library(tictoc)
library(progressr)


# Set up auth for earthdata
earthdatalogin::edl_netrc()

# Create output dir
outdir <- "rasters/MSAVI_30m"
if(!dir.exists(outdir)) {
  dir.create(outdir)
}

# Define CMR-STAC endpoint
s = stac("https://cmr.earthdata.nasa.gov/stac/LPCLOUD/")

# Define product names for Landsat 8/9 and Sentinel 2-A/2-B
HLS_col <- list("HLSS30_2.0", "HLSL30_2.0")




bad_fmask_values <- which(sapply(0:255, function(x) bitwAnd(x, 62) > 0)) - 1
# base_out_dir <- "MSAVI_Monthly_Series"

# Define parameters for all regions
regions_config <- list(
  
  KAZA = list(
    bbox = c(xmin = 22.8, ymin = -19.1, xmax = 27.0, ymax = -14.9),
    datetime = "2022-12-01T00:00:00Z/2025-07-31T23:59:59Z",
    crs = "EPSG:32635"
  ),
  
  GL = list(
    bbox = c(xmin = 30.9, ymin = -25.6, xmax = 35.4, ymax = -21.8), 
    datetime = "2022-03-01T00:00:00Z/2025-07-31T23:59:59Z",       
    crs = "EPSG:32636"
  )
)

# Convert to a standard sf object for safe travel across parallel workers
# gl_roi_sf <- sf::st_as_sf(gl_roi)

# ==============================================================================
# OPTIMIZATION A: Lightning-Fast, Clean HLS Opener (Zero Redundant Network Calls)
# ==============================================================================
open_hls_fast <- function(url, roi = NULL) {
  # Instantly open the stream pointer without fetching metadata text first
  r <- terra::rast(url)
  
  # HLS imagery bands are always scaled by 0.0001; Fmask is never scaled.
  # if (!grepl("Fmask", url)) {
  #   r <- r * 0.0001
  # }
  
  # Handle virtual cropping if an ROI is provided
  if (!is.null(roi)) {
    roi_reproj <- terra::project(roi, terra::crs(r))
    r <- terra::mask(terra::crop(r, roi_reproj), roi_reproj)
  }
  return(r)
}

# ==============================================================================
# OPTIMIZATION B: Heavily Optimized Parallel Worker
# ==============================================================================
# Pre-calculate the "bad" integer values for Fmask natively in R *once*.
# This targets bits 1, 2, 3, 4, and 5 (Cloud, Shadow, Adjacent, Snow, Water).
# The bitmask for these combined bits is 2^1 + 2^2 + 2^3 + 2^4 + 2^5 = 62.
# bad_fmask_values <- which(sapply(0:255, function(x) bitwAnd(x, 62) > 0)) - 1

process_hls_scene_fast <- function(row_idx, sf_dataframe, roi_sf, target_crs, bad_vals) {
  
  # Optimize GDAL settings for massive RAM allocation
  terra::setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
  terra::setGDALconfig("CPL_VSIL_CURL_ALLOWED_EXTENSIONS", "TIF")
  
  # Allocate 4GB of cache PER CORE (e.g., 12 workers * 4GB = 48GB, well within your 192GB ceiling)
  terra::setGDALconfig("GDAL_CACHEMAX", "4096")

  # Network tolerance settings
  terra::setGDALconfig("GDAL_HTTP_TIMEOUT", "300")     # Wait up to 5 minutes before timing out
  terra::setGDALconfig("GDAL_HTTP_MAX_RETRY", "5")     # Retry 5 times if a connection drops
  terra::setGDALconfig("GDAL_HTTP_RETRY_DELAY", "3")   # Wait 3 seconds between retries
  
  # Safe pointer initialization for parallel workers
  roi_local <- terra::vect(roi_sf)
  
  # Stream bands using our lean function
  r_red   <- open_hls_fast(sf_dataframe$red[row_idx], roi = roi_local)
  r_nir   <- open_hls_fast(sf_dataframe$nir[row_idx], roi = roi_local)
  r_fmask <- open_hls_fast(sf_dataframe$fmask[row_idx], roi = roi_local)
  
  # Calculate MSAVI
  msavi <- (2 * r_nir + 1 - sqrt((2 * r_nir + 1)^2 - 8 * (r_nir - r_red))) / 2
  
  # Lightning fast vectorized masking (No app() loop, pure C++)
  qmask <- r_fmask %in% bad_vals
  msavi_masked <- terra::mask(msavi, qmask, maskvalue = TRUE, updatevalue = NA)
  
  # Grid alignment and projection
  if (!terra::same.crs(msavi_masked, target_crs)) {
    msavi_projected <- terra::project(
      msavi_masked, target_crs, method = "bilinear", res = 30, origin = c(0, 0)
    )
  } else {
    msavi_projected <- msavi_masked
  }
  
  return(terra::wrap(msavi_projected))
}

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


# 2. Define the unified parallel processing worker function
# process_hls_scene <- function(row_idx, sf_dataframe, roi, target_crs) {
  
#   # Set GDAL stream configs inside the isolated worker environment
#   # terra::setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
#   # terra::setGDALconfig("CPL_VSIL_CURL_ALLOWED_EXTENSIONS", "TIF")

#   # Re-instantiate the SpatVector safely inside the worker session
#   roi <- terra::vect(roi)
  
#   # Stream the three required assets
#   r_red   <- open_hls(sf_dataframe$red[row_idx], roi = roi)
#   r_nir   <- open_hls(sf_dataframe$nir[row_idx], roi = roi)
#   r_fmask <- open_hls(sf_dataframe$fmask[row_idx], roi = roi)
  
#   # Calculate MSAVI
#   msavi <- (2 * r_nir + 1 - sqrt((2 * r_nir + 1)^2 - 8 * (r_nir - r_red))) / 2
  
#   # Build quality mask using your bitwise logic
#   selected_bit_nums <- c(1, 2, 3, 4, 5)
#   qmask <- rast(r_fmask, vals = 0)
#   for (b in selected_bit_nums) {
#     mask_temp <- app(r_fmask, function(x) bitwAnd(x, bitwShiftL(1, b)) > 0)
#     qmask <- qmask | mask_temp
#   }
  
#   # Mask out clouds/shadows to NA
#   msavi_masked <- mask(msavi, qmask, maskvalue = TRUE, updatevalue = NA)
  
#   # Reproject and force strict grid-alignment
#   if (!same.crs(msavi_masked, target_crs)) {
#     msavi_projected <- project(
#       msavi_masked, 
#       target_crs, 
#       method = "bilinear", 
#       res = 30, 
#       origin = c(0, 0)
#     )
#   } else {
#     msavi_projected <- msavi_masked
#   }
  
#   # Wrap the C++ pointer object so it can cross the parallel finish line
#   return(wrap(msavi_projected))
# }


#--------------------------
# 3. Run the parallel pipeline over your 357 tiles
# cat(paste("Processing", nrow(sf_items2), "tiles across 5 CPU cores... This will take a few minutes.\n"))

# plan(multisession, workers = 8)

# tic()
# wrapped_tiles <- future_map(
#   1:nrow(sf_items2),
#   ~ process_hls_scene_fast(.x, sf_items2, gl_roi_sf, "EPSG:32635", bad_fmask_values),
#   .options = furrr_options(seed = TRUE),
#   .progress = TRUE
# )
# toc()  #took 32 min

# plan(sequential)

# # 4. Unwrap back into standard SpatRasters in your main session
# msavi_clean_list <- lapply(wrapped_tiles, unwrap)

# # 5. Extract unique dates from your dataframe to handle daily grouping
# tile_dates <- as.Date(substr(sf_items2$datetime, 1, 10))
# unique_days <- unique(tile_dates)

# daily_mosaics <- list()

# # 6. Group by day and mosaic overlapping tiles
# cat("Stitching daily passes...\n")
# for (d in seq_along(unique_days)) {
#   current_day <- unique_days[d]
#   day_indices <- which(tile_dates == current_day)
  
#   # Pull the processed rasters for this specific day
#   date_tiles <- msavi_clean_list[day_indices]
  
#   # Mosaic them using mean to handle overlapping edges smoothly
#   daily_mosaics[[d]] <- mosaic(sprc(date_tiles), fun = "mean")
# }

# # 7. Stack the daily mosaics and compress into the final Monthly Average
# march_2022_stack <- rast(daily_mosaics)
# march_2022_avg   <- mean(march_2022_stack, na.rm = TRUE)
# names(march_2022_avg) <- "MSAVI_2022-03"

# # 8. Check out your beautiful, gap-free final product!
# print(march_2022_avg)
# plot(march_2022_avg, col = terrain.colors(100, reverse = TRUE))
#-------------------------------


for (reg_name in names(regions_config)) {
  
  cat("\n======================================================\n")
  cat("INITIALIZING REGION:", reg_name, "\n")
  cat("======================================================\n")
  
  # Extract current region's parameters
  reg <- regions_config[[reg_name]]
  
  # 1. Create a dedicated output folder for this region
  # reg_out_dir <- file.path(base_out_dir, reg_name)
  # dir.create(reg_out_dir, recursive = TRUE, showWarnings = FALSE)
  
  # 2. Build the sf ROI safely from the bounding box
  reg_bbox <- sf::st_bbox(reg$bbox, crs = 4326)
  roi_sf <- sf::st_as_sfc(reg_bbox) |> 
    sf::st_as_sf()
  
  # 3. Dynamic STAC Query for this specific region
  cat("Querying STAC catalog for", reg_name, "...\n")
  
  # Use reg$bbox and reg$datetime in your stac_search() function.
  # Convert the STAC response into your 'sf_all_items' dataframe.
  all_items <- s |>
    stac_search(collections = HLS_col,
                bbox = reg$bbox,
                datetime = reg$datetime,
                limit = 100) |>
    post_request() |> 
    items_fetch()
    
  
  # Retrieve Asset URLs for each feature using our extract_asset_urls function and transpose them to columns
  asset_urls <- t(sapply(all_items$features, extract_asset_urls))

  #rename cols for clarity and add to sf object
  colnames(asset_urls) <- c('nir', 'red', 'fmask')

  # Convert to 'sf' object and add urls
  sf_all_items <- all_items |> 
    items_as_sf() |> 
    cbind(asset_urls)
  
  # 4. Extract Year-Month for processing batches
  sf_all_items$year_month <- substr(sf_all_items$datetime, 1, 7)
  unique_months <- sort(unique(sf_all_items$year_month))
  
  # ------------------------------------------------------------------
  # THE MONTHLY PROCESSING INNER LOOP
  # ------------------------------------------------------------------
  for (current_ym in unique_months) {
    
    cat("\n  -> Processing:", current_ym, "for", reg_name, "\n")
    
    # Filter catalog for current month & cloud cover
    month_items <- sf_all_items[sf_all_items$year_month == current_ym & 
                                  sf_all_items$eo.cloud_cover < 75, ]
    row.names(month_items) <- NULL
    
    if (nrow(month_items) == 0) {
      cat("     No clear tiles available. Skipping.\n")
      next
    }
    
    # Create the safe wrapper right before the loop
    safe_process_hls <- purrr::possibly(process_hls_scene_fast, otherwise = NULL)

    # Setup Global Parallel Settings
    plan(multisession, workers = 8)
    handlers(handler_progress(format = ":spin :current/:total [:bar] :percent in :elapsed",
                                  width = 100,
                                  clear = FALSE))

progressr::with_progress({
  p <- progressr::progressor(steps = nrow(month_items))  
  
  wrapped_tiles <- future_map(
    1:nrow(month_items),
    ~ {
      # Run the heavy spatial work
      res <- safe_process_hls(.x, month_items, roi_sf, reg$crs, bad_fmask_values)
      p() # Update progress bar
      return(res)
    },
    .options = furrr_options(seed = TRUE)
  )
})
    plan(sequential)

    # Clean out the NULLs (the tiles NASA failed to serve) before mosaicking
    msavi_clean_list <- map(wrapped_tiles, function(x) {
      if (is.null(x)) return(NULL) # Leave failures as NULL placeholders
      terra::unwrap(x)             # Unwrap the successful ones
    })
    
    
    # Project the sf bounding box to the target CRS
    roi_projected <- sf::st_transform(roi_sf, reg$crs)

    # 1. Extract the raw bounding box extent
    raw_ext <- terra::ext(roi_projected)
    
    # 2. Snap the extent to perfect multiples of 30 meters
    # xmin/ymin are rounded down; xmax/ymax are rounded up
    snapped_ext <- terra::ext(
      floor(raw_ext[1] / 30) * 30,
      ceiling(raw_ext[2] / 30) * 30,
      floor(raw_ext[3] / 30) * 30,
      ceiling(raw_ext[4] / 30) * 30
    )
    
    # Create an empty template raster at 30m resolution 
    main_template <- terra::rast(snapped_ext, crs = reg$crs, res = 30)
    
    # Group by exact date for daily mosaics
    tile_dates <- as_date(month_items$datetime)
    unique_days <- unique(tile_dates)
    daily_mosaics_extended <- list()
    
    for (d in seq_along(unique_days)) {
      current_day <- unique_days[d]
      day_indices <- which(tile_dates == current_day)

      # message(paste("Processing data for", current_day))

      # Pull raster from list
      day_rasters <- msavi_clean_list[day_indices]

      # Remove any NULLs (NASA failures) just for this specific day
      day_rasters2 <- purrr::compact(day_rasters)

      # Check if ALL tiles for this day failed, skip to the next day
      if (length(day_rasters) == 0) {
        cat("       - Skipping", as.character(current_day), "(All tiles failed to download)\n")
        next
      }

      # 1. Mosaic the tiles for this specific day
      daily_mosaic <- terra::mosaic(terra::sprc(day_rasters2), fun = "mean")
      
      # 2. Chop off any pixels that hang outside the template
      daily_cropped <- terra::crop(daily_mosaic, main_template)
      
      # 3. Pad any missing edges with NA to guarantee a perfect match
      daily_mosaics_extended[[as.character(current_day)]] <- terra::extend(daily_cropped, main_template)
      # daily_mosaics[[d]] <- terra::mosaic(terra::sprc(msavi_clean_list[day_indices]), fun = "mean")
    }
    
    # Average all days into the final monthly map
    monthly_stack <- terra::rast(daily_mosaics_extended)
    monthly_avg   <- terra::mean(monthly_stack, na.rm = TRUE)
    names(monthly_avg) <- paste(reg_name, "MSAVI", current_ym, sep = "_")
    
    # Save to the region-specific folder
    out_file <- file.path(outdir, paste0(reg_name, "_MSAVI_", current_ym, ".tif"))
    terra::writeRaster(monthly_avg, out_file, overwrite = TRUE, 
                       wopt = list(gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2")))
    
    cat("     Saved:", out_file, "\n")
    
    # ------------------------------------------------------------------
    # AGGRESSIVE MEMORY CLEANUP
    # ------------------------------------------------------------------
    rm(wrapped_tiles, msavi_clean_list, daily_mosaics, monthly_stack, monthly_avg, month_items)
    gc(reset = TRUE, full = TRUE)
    terra::tmpFiles(remove = TRUE)
  }
}

cat("\nAll regions processed successfully!\n")
# plan(sequential)
