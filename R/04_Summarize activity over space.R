
### Summarize where elephants exhibit each behavior ###

library(tidyverse)
library(sf)
library(exactextractr)
library(rnaturalearth)
library(MetBrewer)
library(wesanderson)

source("R/utils.R")



###################
#### Load data ####
###################

dat <- read_csv("data_processed/annotated_tracks.csv")

gl_dat <- dat |> 
  filter(region == 'GL TFCA')
kz_dat <- dat |> 
  filter(region == 'KAZA TFCA')


# Country boundaries
africa_bounds <- ne_countries(scale = 10, continent = "Africa")
af_bds_gl <- africa_bounds |> 
  filter(admin %in% c("South Africa", "Mozambique", "Zimbabwe"))
af_bds_kz <- africa_bounds |> 
  filter(admin %in% c("Zambia", "Zimbabwe", "Botswana", "Namibia", "Angola"))

# Park boundaries
# gl_fence <- st_read("data_raw/spatial_layers/GL_TFCA/Barriers/GLTFCA_Fence/gltp_lnpCommunityBarrierFenceLine.shp")
gl_tfca <- st_read("data_raw/spatial_layers/GL_TFCA/PAandTFCABoundaries/gltfca_boundary.shp")
gl_pa <- st_read("data_raw/spatial_layers/GL_TFCA/PAandTFCABoundaries/gltfca_protectedAreasDetailed.shp")

kz_tfca <- st_read("data_raw/spatial_layers/KAZA_TFCA/PA & TFCA Boundaries/kaza_tfcaBoundary.shp")
kz_pa <- st_read("data_raw/spatial_layers/KAZA_TFCA/PA & TFCA Boundaries/kaza_protectedAreasDetailed.shp")
# kz_sanc <- st_read("data_raw/spatial_layers/KAZA_TFCA/PA & TFCA Boundaries/kazaZB_simalaha_sanctuaries.shp")
# kz_wda <- st_read("data_raw/spatial_layers/KAZA_TFCA/Wildlife Dispersal Areas/kztfca_WDAs_2017.shp")




################
### Viz data ###
################

## GL
ggplot() +
  geom_sf(data = af_bds_gl) +
  geom_sf(data = gl_tfca, fill = "transparent", color = 'black', linewidth = 0.5) +
  geom_point(data = gl_dat |> 
               drop_na(state_est), aes(lon, lat, color = state_est), size = 0.2) +
  theme_bw() +
  coord_sf(xlim = range(gl_dat$lon),
           ylim = range(gl_dat$lat),
           expand = TRUE)


ggplot() +
  geom_sf(data = af_bds_gl) +
  geom_sf(data = gl_pa, fill = "transparent", color = 'black', linewidth = 0.5) +
  geom_point(data = gl_dat |> 
               drop_na(state_est), aes(lon, lat, color = state_est), size = 0.2) +
  theme_bw() +
  coord_sf(xlim = range(gl_dat$lon),
           ylim = range(gl_dat$lat),
           expand = TRUE)



## KAZA
ggplot() +
  geom_sf(data = af_bds_kz) +
  geom_sf(data = kz_tfca, fill = "transparent", color = 'black', linewidth = 0.5) +
  geom_point(data = kz_dat |> 
               drop_na(state_est), aes(lon, lat, color = state_est), size = 0.2) +
  theme_bw() +
  coord_sf(xlim = range(kz_dat$lon),
           ylim = range(kz_dat$lat),
           expand = TRUE)


ggplot() +
  geom_sf(data = af_bds_kz) +
  geom_sf(data = kz_pa, fill = "transparent", color = 'black', linewidth = 0.5) +
  geom_point(data = kz_dat |> 
               drop_na(state_est), aes(lon, lat, color = state_est), size = 0.2) +
  theme_bw() +
  coord_sf(xlim = range(kz_dat$lon),
           ylim = range(kz_dat$lat),
           expand = TRUE)



## Create maps per state
ggplot() +
  geom_sf(data = af_bds_gl) +
  geom_sf(data = gl_tfca, fill = "transparent", color = 'black', linewidth = 0.5) +
  geom_sf(data = gl_pa |> 
            filter(Designatio == 'National Park'), fill = "grey", color = 'black',
          linewidth = 0.3) +
  geom_point(data = gl_dat |> 
               drop_na(state_est), aes(lon, lat, color = state_est), size = 0.2) +
  scale_color_manual("State", values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  scale_x_continuous(breaks = 32:35) +
  scale_y_continuous(breaks = -25:-23) +
  labs(x = "", y = "") +
  theme_bw() +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        panel.grid = element_blank()) +
  coord_sf(xlim = range(gl_dat$lon),
           ylim = range(gl_dat$lat),
           expand = TRUE) +
  facet_wrap(~ state_est)



ggplot() +
  geom_sf(data = af_bds_kz) +
  geom_sf(data = kz_tfca, fill = "transparent", color = 'black', linewidth = 0.5) +
  geom_sf(data = kz_pa |> 
            filter(Designatio == 'National Park'), , fill = "grey", color = 'black',
          linewidth = 0.3) +
  geom_point(data = kz_dat |> 
               drop_na(state_est), aes(lon, lat, color = state_est), size = 0.2) +
  scale_color_manual("State", values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  scale_x_continuous(breaks = 24:26) +
  scale_y_continuous(breaks = -18:-16) +
  labs(x = "", y = "") +
  theme_bw() +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        panel.grid = element_blank()) +
  coord_sf(xlim = range(kz_dat$lon),
           ylim = range(kz_dat$lat),
           expand = TRUE) +
  facet_wrap(~ state_est)




######################
### Summarize data ###
######################

gl_dat_sf <- gl_dat |> 
  st_as_sf(coords = c('lon','lat'), crs = 4326)

gl_pa_summ <- gl_dat_sf |> 
  st_join(st_make_valid(gl_pa), join = st_within)

gl_pa_summ_tbl <- gl_pa_summ |> 
  st_drop_geometry() |> 
  summarize(.by = c(Name, Designatio, IUCN, Country, state_est),
            n = n()) |> 
  mutate(perc = (n / sum(n)) * 100,
         perc = round(perc, 2)) |> 
  select(-n) |> 
  pivot_wider(names_from = state_est, values_from = perc) |> 
  arrange(Designatio, Name)




kz_dat_sf <- kz_dat |> 
  st_as_sf(coords = c('lon','lat'), crs = 4326)

kz_pa_summ <- kz_dat_sf |> 
  st_join(st_make_valid(kz_pa), join = st_within)

kz_pa_summ_tbl <- kz_pa_summ |> 
  st_drop_geometry() |> 
  summarize(.by = c(Name, Designatio, IUCN, Country, state_est),
            n = n()) |> 
  mutate(perc = (n / sum(n)) * 100,
         perc = round(perc, 2)) |> 
  select(-n) |> 
  pivot_wider(names_from = state_est, values_from = perc) |> 
  arrange(Designatio, Name)
#52 total areas; let's try trimming this to the main areas for now


kz_pa_summ_tbl2 <- kz_pa_summ_tbl |> 
  rowwise() |> 
  mutate(behav_sum = sum(Transit + Encamped + Exploratory)) |> 
  filter(behav_sum > 0.1 & !is.na(behav_sum),
         !is.na(IUCN) & IUCN != "None")
