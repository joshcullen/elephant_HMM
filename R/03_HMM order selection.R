
#############################################
### Fit HMM to estimate behavioral states ###
#############################################

library(tidyverse)
library(hmmTMB)
library(rnaturalearth)
library(sf)
library(tictoc)
library(MetBrewer)
library(ggh4x)
library(maptiles)
library(tidyterra)
library(patchwork)
library(grid)
library(ggspatial)
library(RColorBrewer)

# source("R/utils.R")

###################
#### Load data ####
###################

dat <- read_csv("data_processed/Covar_tracks.csv")  #should be only males for now

dat2 <- dat |> 
  mutate(region = factor(region),
         id = factor(id),
         hr = hour(date),
         yday = yday(date))

# Generate color palette for tracks
set.seed(2026)
col.pal <- sapply(names(MetPalettes),
                  function(x) met.brewer(name = x, n = 4, type = "discrete")) |>
  as.vector() |>
  sample(size = n_distinct(dat2$id), replace = FALSE)

# Viz tracks (flagged gaps already filtered out)
ggplot(dat2) +
  geom_path(aes(x, y, color = factor(id))) +
  scale_color_manual(values = col.pal, guide = "none") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")



# Country boundaries
africa_bounds <- ne_countries(scale = 10, continent = "Africa")
af_bds_gl <- africa_bounds |> 
  filter(admin %in% c("South Africa", "Mozambique", "Zimbabwe"))
af_bds_kz <- africa_bounds |> 
  filter(admin %in% c("Zambia", "Zimbabwe", "Botswana", "Namibia", "Angola"))

# Park boundaries
gl_tfca <- st_read("data_raw/spatial_layers/GL_TFCA/PAandTFCABoundaries/gltfca_boundary.shp")
gl_pa <- st_read("data_raw/spatial_layers/GL_TFCA/PAandTFCABoundaries/gltfca_protectedAreasDetailed.shp")

kz_tfca <- st_read("data_raw/spatial_layers/KAZA_TFCA/PA & TFCA Boundaries/kaza_tfcaBoundary.shp")
kz_pa <- st_read("data_raw/spatial_layers/KAZA_TFCA/PA & TFCA Boundaries/kaza_protectedAreasDetailed.shp")






#####################
### 2-state model ###
#####################

### Explore data for initial values ###

# Viz density plots of step length and displacement
ggplot(dat2) +
  geom_density(aes(step), fill = "cadetblue") +
  labs(x = "Step Length (km)") +
  theme_bw()

ggplot(dat2) +
  geom_density(aes(angle), fill = "firebrick") +
  labs(x = "Turning Angle (rad)") +
  theme_bw()


## Do exploratory analysis to determine initial values
ggplot(dat2, aes(date, step)) +  #step length
  geom_path(aes(group = id)) +
  theme_bw() +
  facet_wrap(~id, scales = "free")

ggplot(dat2, aes(date, angle)) +  #turning angle
  geom_path(aes(group = id)) +
  theme_bw() +
  facet_wrap(~id, scales = "free")



### Pre-define states to set "good" initial values ###

dat2 <- dat2 |>
  mutate(phase = case_when(step > 0.5 ~ 'Transit',
                           TRUE ~ 'ARS'))

ggplot(dat2, aes(date, step)) +
  geom_path(aes(group = id, color = phase)) +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")

ggplot(dat2, aes(date, NSD)) +
  geom_path(aes(group = id, color = phase)) +
  theme_bw() +
  facet_wrap(~id, scales = "free")
#looks like it does a decent job


# Check for obs w/ SL = 0
sum(dat2$step == 0)  #36

# Replace zeroes w/ small non-zero value (i.e., 1 m; current min value)
dat2$step <- ifelse(dat2$step == 0, 0.001, dat2$step)


# Get summary stats
dat2 |>
  group_by(phase) |>
  summarize(mean.step = mean(step, na.rm = T),
            sd.step = sd(step, na.rm = T))
#ARS: mean = 0.2; SD = 0.15
#Transit: mean = 1.15; SD = 0.7

dat2 <- dat2 |> 
  select(-phase)  #remove extra col




### Prep HMM components ###

# Define distributions of movement metrics
dists <- list(step = "gamma2", angle = "wrpcauchy")

# Define tpm
hid_2states <- MarkovChain$new(data = dat2, n_states = 2)

# Initial observation parameters
par0_2states <- list(step = list(mean = c(0.2, 1.15), sd = c(0.15, 0.7)),  #step length params
                     angle = list(mu = c(0, 0), rho = c(0.5, 0.9)))  #turning angle params

# Define observation model
obs_2states <- Observation$new(data = dat2, dists = dists, par = par0_2states)

### Create model object
fit_2states <- HMM$new(obs = obs_2states, hid = hid_2states)
fit_2states



### Fit HMM ###

# Set the number of threads
TMB::openmp(n = 4)

tic()
fit_2states$fit(silent = FALSE)
toc()  #took 40 sec

fit_2states


## Explore results

# Plot state-dependent distributions of steps and angles
fit_2states$plot_dist("step") +
  coord_cartesian(ylim = c(0, 3)) +
  labs(x = "Step Length (km)") +
  theme_bw(base_size = 16)

fit_2states$plot_dist("angle") +
  theme_bw(base_size = 16) +
  theme(legend.position = "none") +
  scale_x_continuous(breaks = seq(-pi, pi, by = pi/2),
    labels = expression(-pi, -pi/2, 0, pi/2, pi))






#####################
### 3-state model ###
#####################

### Explore data for initial values ###

# Viz density plots of step length and displacement
ggplot(dat2) +
  geom_density(aes(step), fill = "cadetblue") +
  labs(x = "Step Length (km)") +
  theme_bw()

ggplot(dat2) +
  geom_density(aes(angle), fill = "firebrick") +
  labs(x = "Turning Angle (rad)") +
  theme_bw()


## Do exploratory analysis to determine initial values
ggplot(dat2, aes(date, step)) +  #step length
  geom_path(aes(group = id)) +
  theme_bw() +
  facet_wrap(~id, scales = "free")

ggplot(dat2, aes(date, angle)) +  #turning angle
  geom_path(aes(group = id)) +
  theme_bw() +
  facet_wrap(~id, scales = "free")



### Pre-define states to set "good" initial values ###

dat2 <- dat2 |>
  mutate(phase = case_when(step < 0.5 ~ 'Encamped',
                           step > 0.5 & step < 1.5 ~ 'Exploratory',
                           step > 1.5 ~ 'Transit',
                           TRUE ~ NA))

ggplot(dat2, aes(date, step)) +
  geom_path(aes(group = id, color = phase)) +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")

ggplot(dat2, aes(date, NSD)) +
  geom_path(aes(group = id, color = phase)) +
  theme_bw() +
  facet_wrap(~id, scales = "free")
#looks like it does a decent job


# Check for obs w/ SL = 0
# sum(dat2$step == 0)  #36

# Replace zeroes w/ small non-zero value (i.e., 1 m; current min value)
# dat2$step <- ifelse(dat2$step == 0, 0.001, dat2$step)


# Get summary stats
dat2 |>
  group_by(phase) |>
  summarize(mean.step = mean(step, na.rm = T),
            sd.step = sd(step, na.rm = T))
#Encamped: mean = 0.2; SD = 0.15
#Exploratory: mean = 0.85; SD = 0.25
#Transit: mean = 2.25; SD = 0.75

dat2 <- dat2 |> 
  select(-phase)  #remove extra col




### Prep HMM components ###

# Define distributions of movement metrics
dists <- list(step = "gamma2", angle = "wrpcauchy")

# Define tpm
hid_3states <- MarkovChain$new(data = dat2, n_states = 3)

# Initial observation parameters
par0_3states <- list(step = list(mean = c(0.2, 1, 2.25), sd = c(0.15, 0.25, 0.75)),  #step length params
                     angle = list(mu = c(0, 0, 0), rho = c(0.8, 0.8, 0.95)))  #turning angle params

# Define observation model
obs_3states <- Observation$new(data = dat2, dists = dists, par = par0_3states)

### Create model object
fit_3states <- HMM$new(obs = obs_3states, hid = hid_3states)
fit_3states



### Fit HMM ###

# Set the number of threads
# TMB::openmp(n = 4)

tic()
fit_3states$fit(silent = FALSE)
toc()  #took 1.5 min

fit_3states


## Explore results

# Plot state-dependent distributions of steps and angles
fit_3states$plot_dist("step") +
  coord_cartesian(ylim = c(0, 3)) +
  labs(x = "Step Length (km)") +
  theme_bw(base_size = 16)

fit_3states$plot_dist("angle") +
  theme_bw(base_size = 16) +
  theme(legend.position = "none") +
  scale_x_continuous(breaks = seq(-pi, pi, by = pi/2),
    labels = expression(-pi, -pi/2, 0, pi/2, pi))






#####################
### 4-state model ###
#####################

### Explore data for initial values ###

# Viz density plots of step length and displacement
ggplot(dat2) +
  geom_density(aes(step), fill = "cadetblue") +
  labs(x = "Step Length (km)") +
  theme_bw()

ggplot(dat2) +
  geom_density(aes(angle), fill = "firebrick") +
  labs(x = "Turning Angle (rad)") +
  theme_bw()


## Do exploratory analysis to determine initial values
ggplot(dat2, aes(date, step)) +  #step length
  geom_path(aes(group = id)) +
  theme_bw() +
  facet_wrap(~id, scales = "free")

ggplot(dat2, aes(date, angle)) +  #turning angle
  geom_path(aes(group = id)) +
  theme_bw() +
  facet_wrap(~id, scales = "free")



### Pre-define states to set "good" initial values ###

dat2 <- dat2 |>
  mutate(phase = case_when(step < 0.5 ~ 'Encamped',
                           step >= 0.5 & step < 1.5 ~ 'Exploratory',
                           step >= 1.5 & step < 3 ~ 'Transit',
                           step >= 3 ~ 'Dispersal',
                           TRUE ~ NA))

ggplot(dat2, aes(date, step)) +
  geom_path(aes(group = id, color = phase)) +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")

ggplot(dat2, aes(date, NSD)) +
  geom_path(aes(group = id, color = phase)) +
  theme_bw() +
  facet_wrap(~id, scales = "free")
#looks like it does a decent job


# Check for obs w/ SL = 0
# sum(dat2$step == 0)  #36

# Replace zeroes w/ small non-zero value (i.e., 1 m; current min value)
# dat2$step <- ifelse(dat2$step == 0, 0.001, dat2$step)


# Get summary stats
dat2 |>
  group_by(phase) |>
  summarize(mean.step = mean(step, na.rm = T),
            sd.step = sd(step, na.rm = T))
#Encamped: mean = 0.2; SD = 0.15
#Exploratory: mean = 0.85; SD = 0.25
#Transit: mean = 2; SD = 0.4
#Dispersal: mean = 3.75; SD = 0.75

dat2 <- dat2 |> 
  select(-phase)  #remove extra col




### Prep HMM components ###

# Define distributions of movement metrics
dists <- list(step = "gamma2", angle = "wrpcauchy")

# Define tpm
hid_4states <- MarkovChain$new(data = dat2, n_states = 4)

# Initial observation parameters
par0_4states <- list(step = list(mean = c(0.08, 0.38, 1, 2.8), sd = c(0.05, 0.24, 0.6, 1.5)),  #step length params
                     angle = list(mu = c(0, 0, 0, 0), rho = c(0.35, 0.65, 0.7, 0.85)))  #turning angle params

# Define observation model
obs_4states <- Observation$new(data = dat2, dists = dists, par = par0_4states)

### Create model object
fit_4states <- HMM$new(obs = obs_4states, hid = hid_4states)
fit_4states



### Fit HMM ###

# Set the number of threads
# TMB::openmp(n = 4)

tic()
fit_4states$fit(silent = FALSE)
toc()  #couldn't get model to converge

fit_4states


## Explore results

# Plot state-dependent distributions of steps and angles
# fit_4states$plot_dist("step") +
#   coord_cartesian(ylim = c(0, 3)) +
#   labs(x = "Step Length (km)") +
#   theme_bw(base_size = 16)
# 
# fit_4states$plot_dist("angle") +
#   theme_bw(base_size = 16) +
#   theme(legend.position = "none") +
#   scale_x_continuous(breaks = seq(-pi, pi, by = pi/2),
#                      labels = expression(-pi, -pi/2, 0, pi/2, pi))






######################
### Compare models ###
######################

### By AIC
aic_df <- data.frame(k = 2:3,
                     AIC_cond = c(fit_2states$AIC_conditional(), fit_3states$AIC_conditional()),
                     AIC_marg = c(fit_2states$AIC_marginal(), fit_3states$AIC_marginal())) |> 
  mutate(delta_AIC_cond = AIC_cond - min(AIC_cond),
         delta_AIC_marg = AIC_marg - min(AIC_marg))
aic_df
## 3-state model far and away the best
##delta_AIC_cond = 129658


### By inspection of state-dependent distribs

# Step lengths
fit_2states$plot_dist("step") +
  coord_cartesian(ylim = c(0, 3)) +
  labs(x = "Step Length (km)") +
  theme_bw(base_size = 16)

fit_3states$plot_dist("step") +
  coord_cartesian(ylim = c(0, 3)) +
  labs(x = "Step Length (km)") +
  theme_bw(base_size = 16)


# Turning angles
fit_2states$plot_dist("angle") +
  theme_bw(base_size = 16) +
  theme(legend.position = "none") +
  scale_x_continuous(breaks = seq(-pi, pi, by = pi/2),
                     labels = expression(-pi, -pi/2, 0, pi/2, pi))

fit_3states$plot_dist("angle") +
  theme_bw(base_size = 16) +
  theme(legend.position = "none") +
  scale_x_continuous(breaks = seq(-pi, pi, by = pi/2),
                     labels = expression(-pi, -pi/2, 0, pi/2, pi))

# Both sets of plots seem reasonable, but the 3-state model is more readily interpretable
# Especially at 1-hr time step



# 1. Update helper function to accept a variable label
extract_density_lines <- function(plot_obj, model_label, var_label) {
  built_data <- ggplot_build(plot_obj)$data
  line_layers <- Filter(function(df) "y" %in% names(df) && !"xmin" %in% names(df), built_data)
  
  bind_rows(line_layers) |>
    select(x, y, group) |>
    mutate(model = model_label, variable = var_label)
}

# 2. Generate all 4 baseline plots from hmmTMB
p_2_step  <- fit_2states$plot_dist("step")
p_2_angle <- fit_2states$plot_dist("angle")
p_3_step  <- fit_3states$plot_dist("step")
p_3_angle <- fit_3states$plot_dist("angle")

# 3. Extract and name states for the 2-State Model
curves_2state <- bind_rows(
  extract_density_lines(p_2_step, "2-State Model", "Step Length (km)"),
  extract_density_lines(p_2_angle, "2-State Model", "Turning Angle (rad)")
) |>
  mutate(State = case_when(
    group == 1 ~ "Encamped",
    group == 2 ~ "Transit",
    group == 3 ~ "Total Mixture"
  ))

# 4. Extract and name states for the 3-State Model
curves_3state <- bind_rows(
  extract_density_lines(p_3_step, "3-State Model", "Step Length (km)"),
  extract_density_lines(p_3_angle, "3-State Model", "Turning Angle (rad)")
) |>
  mutate(State = case_when(
    group == 1 ~ "Encamped",
    group == 2 ~ "Exploratory",
    group == 3 ~ "Transit",
    group == 4 ~ "Total Mixture"
  ))

# 5. Combine into one master line dataset
combined_curves <- bind_rows(curves_2state, curves_3state) |> 
  mutate(State = factor(State, levels = c('Encamped','Exploratory','Transit','Total Mixture')))



# Convert raw data to match your facet variables exactly
dat_long <- dat2 |>
  select(step, angle) |>
  pivot_longer(cols = everything(), names_to = "variable", values_to = "value") |>
  mutate(variable = case_when(
    variable == "step"  ~ "Step Length (km)",
    variable == "angle" ~ "Turning Angle (rad)"
  ))


ggplot() +
  # 1. Background Histograms (mapped to 'value' instead of step/angle directly)
  geom_histogram(data = dat_long, aes(x = value, y = after_stat(density)), 
                 binwidth = NULL, fill = "gray", color = "white", alpha = 0.9) +
  
  # 2. Extracted Model Fit Curves
  geom_line(data = combined_curves, aes(x = x, y = y, color = State, linetype = State), 
            linewidth = 1.1) +
  
  # 3. The Grid Magic (Rows = Models, Columns = Data Streams)
  ggh4x::facet_grid2(model ~ variable, scales = "free", independent = "all", switch = "x") + 
  
  ggh4x::facetted_pos_scales(
    x = list(
      # Column 1 (Step Length): Leave it completely automatic
      variable == "Step Length (km)" ~ scale_x_continuous(),
      
      # Column 2 (Turning Angle): Apply your custom math/pi expressions
      variable == "Turning Angle (rad)" ~ scale_x_continuous(
        breaks = seq(-pi, pi, by = pi/2),
        labels = c("-\u03c0", "-\u03c0/2", "0", "\u03c0/2", "\u03c0")
      )
    )
  ) +
  
  # 4. Custom Aesthetics & Styling
  scale_color_manual(values = c(
    "Encamped" = "#1b9e77", 
    "Exploratory" = "#d95f02", 
    "Transit" = "#7570b3", 
    "Total Mixture" = "black"
  )) +
  scale_linetype_manual(values = c(
    "Encamped" = "solid", 
    "Exploratory" = "solid", 
    "Transit" = "solid", 
    "Total Mixture" = "dashed"
  )) +
  labs(x = NULL, y = "Density") +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "right",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    strip.placement = "outside",
    panel.grid = element_blank()
  )

ggsave("figures/Fig S2.png", width = 10, height = 8, units = "in", dpi = 400)





#############################
### Create maps of tracks ###
#############################

# Country name placement
gl_ctry_nm <- data.frame(name = af_bds_gl$admin,
                         lon = c(31.33, 31.28, 33.8),
                         lat = c(-24.8, -22.1, -24))
kz_ctry_nm <- data.frame(name = af_bds_kz$admin,
                         lon = c(24, 25.5, 23, 24.5, 26.3),
                         lat = c(-17.8, -17, -17.5, -18.8, -18.5))

### Get ESRI World Topography basemap
# gl_aoi <- st_bbox(c(xmin = 31, ymin = -25.5, xmax = 35, ymax = -22), crs = 4326) |> 
#   st_as_sfc()
# gl_tiles <- get_tiles(x = gl_aoi, provider = "Esri.WorldImagery", zoom = 8)
# 
# 
# kz_aoi <- st_bbox(c(xmin = 22.8, ymin = -19.1, xmax = 27, ymax = -14.9), crs = 4326) |> 
#   st_as_sfc()
# kz_tiles <- get_tiles(x = kz_aoi, provider = "Esri.WorldImagery", zoom = 8)




## GL
gl_bbox <- st_bbox(
  c(xmin = 31, ymin = -25.5, xmax = 35, ymax = -22),
  crs = 4326
) |>
  st_as_sfc() |>
  st_transform(3857) |>
  st_bbox()

gl_paths <- dat |>
  filter(region == "GL TFCA") |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326) |>
  group_by(id) |>
  summarise(do_union = FALSE) |>
  st_cast("LINESTRING")



gl_map <- ggplot() +
  ggspatial::annotation_map_tile(type = "osm", zoom = 8) +
  # geom_spatraster_rgb(data = gl_tiles) +
  # geom_sf(data = af_bds_gl, color = "grey90", fill = NA) +
  geom_sf(data = gl_tfca, fill = NA, color = 'black', linewidth = 0.5) +
  # geom_text(data = gl_ctry_nm, aes(x = lon, y = lat, label = name), fontface = "italic",
  #           size = 4, color = "black") +
  geom_sf(data = gl_paths, aes(color = factor(id))) +
  # geom_path(dat = dat |>
  #             filter(region == 'GL TFCA'), aes(lon, lat, color = factor(id))) +
  scale_color_manual(values = met.brewer('Archambault', n = 7)[c(1:2,4,6:7)], guide = "none") +
  scale_x_continuous(breaks = 31:35) +
  scale_y_continuous(breaks = -25:-22) +
  theme_bw() +
  labs(x = NULL, y = NULL) +
  theme(panel.grid = element_blank(),
        plot.tag.position = "topright") +
  coord_sf(xlim = c(gl_bbox["xmin"], gl_bbox["xmax"]),
           ylim = c(gl_bbox["ymin"], gl_bbox["ymax"]),
           expand = FALSE,
           crs = 3857) +
  labs(tag = "C")




## KAZA
kz_bbox <- st_bbox(
  c(xmin = 22.8, xmax = 27, ymin = -19.1, ymax = -14.9),
  crs = 4326
) |>
  st_as_sfc() |>
  st_transform(3857) |>
  st_bbox()

kaza_paths <- dat |>
  filter(region == "KAZA TFCA") |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326) |>
  group_by(id) |>
  summarise(do_union = FALSE) |>
  st_cast("LINESTRING")

kz_pal <- brewer.pal(nrow(kaza_paths), "Set1")
kz_pal[3] <- "darkgreen"  #replace w/ darker green to distinguish from basemap

kz_map <- ggplot() +
  ggspatial::annotation_map_tile(type = "osm", zoom = 8) +
  # geom_spatraster_rgb(data = kz_tiles) +
  # geom_sf(data = af_bds_kz, color = "grey90", fill = NA) +
  geom_sf(data = kz_tfca, fill = NA, color = 'black', linewidth = 0.5) +
  # geom_text(data = kz_ctry_nm, aes(x = lon, y = lat, label = name), fontface = "italic",
  #           color = "grey90") +
  geom_sf(data = kaza_paths, aes(color = factor(id))) +
  # geom_path(dat = dat |>
  #             filter(region == 'KAZA TFCA'), aes(lon, lat, color = factor(id))) +
  scale_color_manual(values = kz_pal) +
  labs(x = NULL, y = NULL) +
  scale_x_continuous(breaks = 23:27) +
  scale_y_continuous(breaks = -19:-15) +
  theme_bw() +
  theme(legend.position = "none") +
  coord_sf(xlim = c(kz_bbox["xmin"], kz_bbox["xmax"]),
           ylim = c(kz_bbox["ymin"], kz_bbox["ymax"]),
           expand = FALSE,
           crs = 3857) +
  labs(tag = "B")


## Africa inset map
sf_use_s2(FALSE)

af_map <- ggplot() +
  geom_sf(data = africa_bounds |> 
            st_crop(xmin = -20, xmax = 50, ymin = -40, ymax = 40), color = "grey30", fill = "grey80") +
  geom_sf(data = gl_aoi, color = met.brewer('Egypt', n = 4)[1], fill = NA, linewidth = 1) +
  geom_sf(data = kz_aoi, color = met.brewer('Egypt', n = 4)[2], fill = NA, linewidth = 1) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        plot.margin = margin(t = 20, r = 5.5, b = 5.5, l = 5.5, unit = "pt")) +
  scale_x_continuous(breaks = seq(-20, 40, by = 20)) +
  coord_sf(xlim = c(-20, 50),
           ylim = c(-40, 40),
           clip = "off") +
  annotate("text", x = -40, y = 49, label = "A", size = 5)

sf_use_s2(TRUE)



# Create composite fig
composite_plot <- af_map / (kz_map | gl_map) +
  plot_layout(heights = c(1, 1.5))

ggsave("figures/Fig 1.png", plot = composite_plot, width = 10, height = 8, units = "in", dpi = 400)


