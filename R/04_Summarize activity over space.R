
### Summarize where elephants exhibit each behavior ###

library(tidyverse)
library(sf)
library(exactextractr)
library(rnaturalearth)
library(MetBrewer)
library(wesanderson)
library(janitor)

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
gl_pa <- st_read("data_raw/spatial_layers/GL_TFCA/PAandTFCABoundaries/gltfca_protectedAreasDetailed_fixed.fgb")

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

# Park-level stats
gl_pa_summ |> 
  st_drop_geometry() |> 
  summarize(.by = c(Name, Designatio, IUCN, Country, state_est),
            n = n()) |> 
  mutate(perc = (n / sum(n)) * 100) |> 
  select(-n) |> 
  pivot_wider(names_from = state_est, values_from = perc) |> 
  arrange(Designatio, Name) |> 
  rename(Unclassified = `NA`) |> 
  mutate(Designatio = ifelse(is.na(Designatio), 'Unprotected', Designatio),
         Designatio = factor(Designatio, levels = c("National Park", "Conservancy", "Unprotected"))) |> 
  relocate(c(Exploratory, Transit), .after = Encamped) |> 
  arrange(Designatio, Name) |> 
  adorn_totals(c("row", "col")) |> 
  mutate(across(where(is.numeric), \(x) round(x, 2)))


# Designation-level stats
gl_pa_summ |> 
  st_drop_geometry() |> 
  summarize(.by = c(Designatio, state_est),
            n = n()) |> 
  mutate(perc = (n / sum(n)) * 100) |> 
  select(-n) |> 
  pivot_wider(names_from = state_est, values_from = perc) |> 
  rename(Unclassified = `NA`) |> 
  mutate(Designatio = ifelse(is.na(Designatio), 'Unprotected', Designatio),
         Designatio = factor(Designatio, levels = c("National Park", "Conservancy", "Unprotected"))) |> 
  relocate(c(Exploratory, Transit), .after = Encamped) |> 
  arrange(Designatio) |> 
  adorn_totals(c("row", "col")) |> 
  mutate(across(where(is.numeric), \(x) round(x, 2)))
  




kz_dat_sf <- kz_dat |> 
  st_as_sf(coords = c('lon','lat'), crs = 4326)

kz_pa_summ <- kz_dat_sf |> 
  st_join(st_make_valid(kz_pa), join = st_within)

# Park-level stats
kz_pa_summ |> 
  st_drop_geometry() |> 
  mutate(Designatio = case_when(str_detect(Designatio, "Forest Reserve") ~ "Forest Reserve",
                                TRUE ~ Designatio)) |> 
  summarize(.by = c(Name, Designatio, IUCN, Country, state_est),
            n = n()) |> 
  mutate(perc = (n / sum(n)) * 100) |> 
  select(-n) |> 
  mutate(Designatio = ifelse(is.na(Designatio), 'Unprotected', Designatio)) |> 
  pivot_wider(names_from = state_est, values_from = perc) |> 
  select(-Country) |> 
  rename(Unclassified = `NA`) |>
  relocate(c(Exploratory, Transit), .after = Encamped) |> 
  arrange(Designatio, Name) |> 
  adorn_totals(c("row", "col")) |> 
  mutate(across(where(is.numeric), \(x) round(x, 2))) |> 
  clipr::write_clip()  #to copy table to clipboard (for adding to manuscript)
#52 total areas


# Designation-level stats
kz_pa_summ |> 
  st_drop_geometry() |> 
  mutate(Designatio = case_when(str_detect(Designatio, "Forest Reserve") ~ "Forest Reserve",
                                TRUE ~ Designatio)) |> 
  summarize(.by = c(Designatio, state_est),
            n = n()) |> 
  mutate(perc = (n / sum(n)) * 100) |> 
  select(-n) |> 
  mutate(Designatio = ifelse(is.na(Designatio), 'Unprotected', Designatio)) |> 
  pivot_wider(names_from = state_est, values_from = perc) |> 
  rename(Unclassified = `NA`,
         `Land Tenure` = Designatio) |>
  relocate(c(Exploratory, Transit), .after = Encamped) |> 
  arrange(`Land Tenure`) |> 
  adorn_totals(c("row", "col")) |> 
  mutate(across(where(is.numeric), \(x) round(x, 2))) |> 
  clipr::write_clip()  #to copy table to clipboard (for adding to manuscript)


kz_pa_summ_tbl2 <- kz_pa_summ_tbl |> 
  rowwise() |> 
  mutate(behav_sum = sum(Transit + Encamped + Exploratory)) |> 
  filter(behav_sum > 0.1 & !is.na(behav_sum),
         !is.na(IUCN) & IUCN != "None")

kz_pa_summ_tbl3 <- kz_pa_summ_tbl |> 
  mutate(Designatio = ifelse(is.na(Designatio), 'Unprotected', Designatio)) |> 
  relocate(c(Exploratory, Transit), .after = Encamped) |> 
  select(Designatio, Encamped:Transit) |> 
  summarize(.by = Designatio,
            Encamped = sum(Encamped),
            Exploratory = sum(Exploratory),
            Transit = sum(Transit))

kz_pa_summ_tbl3 |> 
  # filter(Designatio != 'Unprotected') |> 
  select(Encamped:Transit) |> 
  colSums(na.rm = TRUE)





################################################
### Create maps focused on areas outside NPs ###
################################################

table(gl_pa_summ$Designatio)
table(kz_pa_summ$Designatio)
# Need to aggregate designations for KAZA

kz_pa_summ2 <- kz_pa_summ |> 
  mutate(designation = case_when(str_detect(Designatio, 'Conservancy') ~ 'Conservancy',
                                 str_detect(Designatio, 'Forest Reserve') ~ 'Forest Reserve',
                                 TRUE ~ Designatio)) |> 
  filter(designation %in% c('Conservancy','Forest Reserve', 'Game Management Area'))





## GL
gl_pa_map <- ggplot() +
  geom_sf(data = af_bds_gl) +
  geom_sf(data = gl_tfca, fill = "transparent", color = 'black', linewidth = 0.5) +
  geom_sf(data = gl_hydro, color = "lightblue", fill = "lightblue") +
  geom_sf(data = gl_pa |> 
            filter(str_detect(Designatio, "Conservancy|Forest Reserve|Game Management")) |> 
            mutate(designation = case_when(str_detect(Designatio, 'Conservancy') ~ 'Conservancy',
                                           str_detect(Designatio, 'Forest Reserve') ~ 'Forest Reserve',
                                           TRUE ~ Designatio)),
          aes(fill = designation), color = 'black', linewidth = 0.1) +
  geom_sf(data = gl_pa |> 
            filter(Designatio == 'National Park'), fill = "grey", color = 'black',
          linewidth = 0.3) +
  geom_sf(data = gl_pa_summ |> 
               filter(Designatio != 'National Park') |> 
               drop_na(state_est), size = 0.1, alpha = 0.2) +
  # scale_color_manual("State", values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  scale_fill_manual("Land\nDesignation", values = c('orange')) +
  scale_x_continuous(breaks = 32:35) +
  scale_y_continuous(breaks = -25:-23) +
  labs(x = "", y = "") +
  theme_bw() +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        panel.grid = element_blank()) +
  coord_sf(xlim = range(gl_dat$lon),
           ylim = range(gl_dat$lat),
           expand = TRUE) #+
  # facet_wrap(~ state_est, nrow = 2)

# gl_pa_map2 <- lemon::reposition_legend(gl_pa_map, 'center', panel='panel-2-2')


# ggsave("figures/GL map out NPs.png", plot = gl_pa_map2, width = 6, height = 5, units = "in", dpi = 400)
ggsave("figures/GL map out NPs2.png", plot = gl_pa_map, width = 6, height = 5, units = "in", dpi = 400)




## KAZA
kz_pa_map <- ggplot(kz_pa_summ2 |> 
                      drop_na(state_est)) +
  geom_sf(data = af_bds_kz) +
  geom_sf(data = kz_water, color = "lightblue", fill = "lightblue") +
  geom_sf(data = kz_rivers_clip, color = "lightblue", fill = "lightblue", linewidth = (1 / as.integer(kz_rivers_clip$PPF_CLASS))) +
  geom_sf(data = kz_pa |> 
            filter(str_detect(Designatio, "Conservancy|Forest Reserve|Game Management")) |> 
            mutate(designation = case_when(str_detect(Designatio, 'Conservancy') ~ 'Conservancy',
                                           str_detect(Designatio, 'Forest Reserve') ~ 'Forest Reserve',
                                           TRUE ~ Designatio)),
          aes(fill = designation), color = 'black', linewidth = 0.1) +
  geom_sf(data = kz_pa |> 
            filter(Designatio == 'National Park'), fill = "grey", color = 'black',
          linewidth = 0.3) +
  geom_sf(data = kz_tfca, fill = "transparent", color = 'black', linewidth = 0.5) +
  geom_sf(data = kz_pa_summ2 |> 
               drop_na(state_est), size = 0.1, alpha = 0.2) +
  # scale_color_manual("State", values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  scale_fill_manual("Land\nDesignation", values = c('orange','forestgreen','gold')) +
  scale_x_continuous(breaks = 24:26) +
  scale_y_continuous(breaks = -18:-16) +
  labs(x = "", y = "") +
  theme_bw() +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        panel.grid = element_blank()) +
  coord_sf(xlim = range(kz_dat$lon),
           ylim = range(kz_dat$lat),
           expand = TRUE) #+
  # facet_wrap(~ state_est, nrow = 2)

# kz_pa_map2 <- lemon::reposition_legend(kz_pa_map, 'center', panel='panel-2-2')


# ggsave("figures/KAZA map out NPs.png", plot = kz_pa_map2, width = 6, height = 5, units = "in", dpi = 400)
ggsave("figures/KAZA map out NPs2.png", plot = kz_pa_map, width = 6, height = 4, units = "in", dpi = 400)
