
### Create informative maps of ESWr per region ###

library(tidyverse)
library(terra)
library(tidyterra)
library(sf)
library(rnaturalearth)


### Load data ###

# Elephant tracks
dat <- read_csv("data_processed/Regularized_tracks.csv") |> 
  mutate(datetime = date,
         date = as_date(datetime))

# ESWr
gl_eswr <- rast("rasters/GL_ESWr.tif")
kz_eswr <- rast("rasters/KAZA_ESWr.tif")

# Country boundaries
africa_bounds <- ne_countries(scale = 10, continent = "Africa")
af_bds_gl <- africa_bounds |> 
  filter(admin %in% c("South Africa", "Mozambique", "Zimbabwe"))
af_bds_kz <- africa_bounds |> 
  filter(admin %in% c("Zambia", "Zimbabwe", "Botswana", "Namibia", "Angola"))

# Park boundaries
gl_fence <- st_read("data_raw/spatial_layers/GL_TFCA/Barriers/GLTFCA_Fence/gltp_lnpCommunityBarrierFenceLine.shp")
gl_tfca <- st_read("data_raw/spatial_layers/GL_TFCA/PAandTFCABoundaries/gltfca_boundary.shp")
gl_pa <- st_read("data_raw/spatial_layers/GL_TFCA/PAandTFCABoundaries/gltfca_protectedAreasDetailed.shp")

kz_tfca <- st_read("data_raw/spatial_layers/KAZA_TFCA/PA & TFCA Boundaries/kaza_tfcaBoundary.shp")
kz_sanc <- st_read("data_raw/spatial_layers/KAZA_TFCA/PA & TFCA Boundaries/kazaZB_simalaha_sanctuaries.shp")
kz_wda <- st_read("data_raw/spatial_layers/KAZA_TFCA/Wildlife Dispersal Areas/kztfca_WDAs_2017.shp")




### Create maps ###

# Mask GL ESWr based on land
gl_eswr_mask <- mask(gl_eswr, africa_bounds)

# Country name placement
gl_ctry_nm <- data.frame(name = af_bds_gl$admin,
                        lon = c(31.5, 31.5, 34),
                        lat = c(-25, -22, -23.5))
kz_ctry_nm <- data.frame(name = af_bds_kz$admin,
                        lon = c(24, 25.5, 23, 24.5, 26.3),
                        lat = c(-17.8, -17, -17.5, -18.8, -18.5))

## GL
ggplot() +
  geom_spatraster(data = gl_eswr_mask) +
  scale_fill_distiller("ESWr", palette = "Blues", direction = 1, na.value = "transparent") +
  geom_sf(data = af_bds_gl, fill = "transparent") +
  geom_text(data = gl_ctry_nm, aes(x = lon, y = lat, label = name), fontface = "italic") +
  geom_sf(data = gl_tfca, fill = "transparent", linewidth = 0.5) +
  # geom_sf_text(data = gl_tfca, aes(label = name_gis)) +
  # geom_sf(data = gl_pa, fill = "transparent", linewidth = 0.5) +
  geom_sf(data = gl_fence, fill = "transparent", linetype = "dashed") +
  theme_bw() +
  coord_sf(xlim = ext(gl_eswr)[1:2],
           ylim = ext(gl_eswr)[3:4],
           expand = FALSE)


## KAZA
ggplot() +
  geom_spatraster(data = kz_eswr) +
  scale_fill_distiller("ESWr", palette = "Blues", direction = 1, na.value = "transparent") +
  geom_sf(data = af_bds_kz, fill = "transparent") +
  geom_text(data = kz_ctry_nm, aes(x = lon, y = lat, label = name), fontface = "italic") +
  geom_sf(data = kz_tfca, fill = "transparent", linewidth = 0.5) +
  # geom_sf_text(data = kz_tfca, aes(label = ABBR)) +
  # geom_sf(data = kz_wda, fill = "transparent", linewidth = 0.3) +
  geom_sf(data = kz_sanc, fill = "transparent", linetype = "dashed") +
  theme_bw() +
  coord_sf(xlim = ext(kz_eswr)[1:2],
           ylim = ext(kz_eswr)[3:4],
           expand = FALSE)




## Plot of ESWr w/ tracks

ggplot() +
  geom_spatraster(data = kz_eswr) +
  scale_fill_distiller("ESWr", palette = "Blues", direction = 1, na.value = "transparent") +
  geom_sf(data = af_bds_kz, fill = "transparent", linewidth = 0.5) +
  # geom_sf(data = kz_sanc, fill = "transparent", linetype = "dashed") +
  geom_path(data = dat |> 
              filter(region == 'KAZA TFCA'),
            aes(lon, lat, group = id, color = factor(id)), linewidth = 0.25, alpha = 0.5) +
  theme_void() +
  theme(legend.position = "none") +
  coord_sf(xlim = c(24.2, 25.4),
           ylim = c(-18, -17.4),
           expand = FALSE)

# ggsave("/Users/joshcullen/Documents/Elephant Projects/Workshop/Advanced Animal Movement Modeling/advanced_animal_movement_workshop/website/images/workshop_hero_img.png", units = "in", width = 9, height = 5, dpi = 400)
