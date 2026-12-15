
### Fix buffered border for Limpopo National Park ### 
## (from data_raw/spatial_layers/GL_TFCA/PAandTFCABoundaries/gltfca_protectedAreasDetailed.shp)

library(sf)



############################
### Load park boundaries ###
############################

gl_tfca <- st_read("data_raw/spatial_layers/GL_TFCA/PAandTFCABoundaries/gltfca_boundary.shp")
gl_pa <- st_read("data_raw/spatial_layers/GL_TFCA/PAandTFCABoundaries/gltfca_protectedAreasDetailed.shp")

# Define projected CRS (UTM Zone 36S)
target_crs <- 32736

pas  <- gl_pa |> st_transform(target_crs) |> st_make_valid()
tfca <- gl_tfca |> st_transform(target_crs) |> st_make_valid()


# Viz boundaries
plot(tfca$geometry, lwd = 2)
plot(pas$geometry, col = "grey", add = TRUE)
plot(pas[pas$Name == 'Limpopo', 'geometry'], col = "red", add = TRUE)  #notice gap for Limpopo NP (red)





########################################################################
### Conduct geoprocessing so that Limpopo PA bounds match TFCA layer ###
########################################################################

# Isolate Limpopo NP
park_idx <- which(pas$Name == "Limpopo")
park <- pas[park_idx, ]

# Subtract ALL protected areas from the TFCA so you don't swallow adjacent parks
all_pas <- st_union(st_geometry(pas)) |> 
  st_make_valid()

# Identify gaps between TFCA and PA layers
gaps <- st_difference(tfca, all_pas) |>
  st_collection_extract("POLYGON") |>
  st_cast("POLYGON")

plot(gaps$geometry)


# Measure which gaps touch the target park and estimate their mean width (2 * A / P)
touches_park <- lengths(st_is_within_distance(gaps, park, dist = 1)) > 0
mean_width_m <- as.numeric(2 * st_area(gaps) / st_length(st_boundary(gaps)))

# Keep only thin sliver gaps adjacent to the park (threshold manually chosen to isolate slivers of interest)
park_slivers <- gaps[touches_park & mean_width_m < 5000,]
plot(park_slivers$geometry, col = "red")

# Union slivers into the park and remove any small holes
park_fixed <- c(st_geometry(park), st_geometry(park_slivers)) |>
  st_buffer(1) |>  #add buffer to capture very small features that weren't unioned
  st_union() |>
  st_buffer(-1) |>  #remove buffer to return to original shape
  st_make_valid()
plot(park_fixed)



###################################################
### Update original PA vector layer for Limpopo ###
###################################################

plot(park$geometry)
plot(park_slivers$geometry, col = "red", add = T)
plot(park_fixed, col = NA, border = "blue", add = T)


# Copy original layer
pas_updated <- pas

# Find Limpopo NP index
park_idx <- which(pas_updated$Name == "Limpopo")

# Replace ONLY that row's geometry
st_geometry(pas_updated)[park_idx] <- park_fixed

# Update area field to match new geometry
new_area_m2 <- as.numeric(st_area(pas_updated[park_idx, ]))
pas_updated$Area_km2[park_idx] <- round(new_area_m2 / 1e6)

# Verify validity and ensure homogeneous geometry type (required for shapefiles)
stopifnot(all(st_is_valid(pas_updated)))
pas_updated <- st_cast(pas_updated, "MULTIPOLYGON")

# Viz updates compared to original
plot(st_geometry(pas_updated[park_idx, ]), col = adjustcolor("steelblue", 0.4), border = "navy")
plot(st_geometry(park), border = "red", lwd = 1.5, add = TRUE)


# Convert back to WGS84 (like original layer)
pas_updated <- st_transform(pas_updated, 4326)



##############
### Export ###
##############

st_write(pas_updated, "data_raw/spatial_layers/GL_TFCA/PAandTFCABoundaries/gltfca_protectedAreasDetailed_fixed.fgb")
