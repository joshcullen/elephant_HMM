
#############################################
### Fit HMM to estimate behavioral states ###
#############################################

library(tidyverse)
# library(bayesmove)
library(hmmTMB)
# library(furrr)
library(rnaturalearth)
library(sf)
library(tictoc)
library(MetBrewer)
library(ggh4x)
library(terra)
library(tidyterra)

source("R/utils.R")



###################
#### Load data ####
###################

dat <- read_csv("data_processed/Covar_tracks.csv")  #should be only males for now

dat2 <- dat |> 
  mutate(region = factor(region),
         id = factor(id),
         hr = hour(datetime),
         yday = yday(date))


# Load ESWr layers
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



### Explore how SL changes by time-of-day
ggplot(dat2) +
  geom_boxplot(aes(factor(hr), step)) +
  theme_bw(base_size = 14) +
  facet_wrap(~region)

# Explore how dist2water varies by yday
ggplot(dat2) +
  geom_point(aes(yday, dist2water, color = temperature), size = 0.25) +
  scale_color_viridis_c(option = "inferno") +
  theme_bw(base_size = 14) +
  facet_wrap(~id)

dat2 |> 
  filter(id == 6422) |> 
  ggplot() +
  geom_point(aes(date, dist2water, color = temperature), size = 0.25) +
  scale_color_viridis_c(option = "inferno") +
  theme_bw(base_size = 14) +
  facet_wrap(~id)





###########################
### Prep HMM components ###
###########################

# Viz density plots of step length and displacement
ggplot(dat2) +
  geom_density(aes(step), fill = "cadetblue") +
  labs(x = "Step Length (km)") +
  theme_bw()

ggplot(dat2) +
  geom_density(aes(angle), fill = "firebrick") +
  labs(x = "Turning Angle (rad)") +
  theme_bw()


## Do exploratory analysis to determine initial values for 3 states
ggplot(dat2, aes(date, step)) +  #step length
  geom_path(aes(group = id)) +
  theme_bw() +
  facet_wrap(~id, scales = "free")

ggplot(dat2, aes(date, angle)) +  #turning angle
  geom_path(aes(group = id)) +
  theme_bw() +
  facet_wrap(~id, scales = "free")



# Pre-define states to set "good" initial values
dat2 <- dat2 |>
  mutate(phase = case_when(step < 0.5 ~ 'Encamped',
                           step > 0.5 & step < 1.5 ~ 'ARS',
                           step > 1.5 ~ 'Transit',
                           TRUE ~ NA))

ggplot(dat2, aes(date, step)) +
  geom_path(aes(group = id, color = phase)) +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")

ggplot(dat2, aes(date, NSD)) +
  geom_path(aes(group = id, color = phase)) +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")
#looks like it does a decent job


ggplot(dat2, aes(step, fill = phase)) +
  geom_histogram(alpha = 0.6) +
  theme_bw()

ggplot(dat2, aes(angle, fill = phase)) +
  geom_histogram(alpha = 0.6) +
  theme_bw()


dat2 |>
  group_by(phase) |>
  summarize(mean.step = mean(step, na.rm = T),
            sd.step = sd(step, na.rm = T))

# Check for obs w/ SL = 0
sum(dat2$step == 0)  #36

# Replace zeroes w/ small non-zero value (i.e., 1 m; current min value)
dat2$step <- ifelse(dat2$step == 0, 0.001, dat2$step)


# Observation distributions
# dists <- list(step = "zigamma2", angle = "wrpcauchy")
dists <- list(step = "gamma2", angle = "wrpcauchy")

# Formula for covars on tpm
form_hid <- ~ #momentuHMM:::cosinorCos(hr, period = 24) +
  # momentuHMM:::cosinorSin(hr, period = 24) +
  temperature + dist2water + ndvi + hfi

# Define tpm
hid1 <- MarkovChain$new(data = dat2, n_states = 3, formula = form_hid)


# Initial observation parameters
par0 <- list(step = list(mean = c(0.2, 1, 2.25), sd = c(0.15, 0.25, 0.75), z = c(0.001, 0, 0)),  #step length params
             angle = list(mu = c(0, 0, 0), rho = c(0.8, 0.8, 0.95)))  #turning angle params

# Formula for covars on data stream params
form_obs <- list(step = list(mean = ~ region),
                 angle = list(rho = ~ region))

# Define observation model
obs1 <- Observation$new(data = dat2, dists = dists, par = par0, formulas = form_obs)
fixpar <- list(obs = c("step.z.state2.(Intercept)" = NA,
                       "step.z.state3.(Intercept)" = NA))  #need this since State 2 can't (computationally) have prob of exactly 0 for zero-mass

### Create model object
fit1 <- HMM$new(obs = obs1, hid = hid1, fixpar = fixpar)
fit1



### Fit HMM ###

# Set the number of threads
TMB::openmp(n = 4)

tic()
fit1$fit(silent = FALSE)
toc()  #took 5 min; 1.5 min

fit1

# Check estimated stationary state distrib
fit1$hid()$delta()
# State 1 = 0.48; State 2 = 0.44; State 3 = 0.08


# Check regression coeffs on pars
fit1$coeff_fe()


# Viz effect of covars
data_plot <- dat2
data_plot$state <- factor(paste0("State ", fit1$viterbi()))

fit1$plot("obspar", "region", i = "step.mean", covs = data.frame(temperature = 25,
                                                                 dist2water = 0))
fit1$plot("obspar", "region", i = "angle.rho", covs = data.frame(temperature = 25,
                                                                 dist2water = 0))


# Plot transition probabilities as functions of 'Dist2Water'
plot_hmm_effect(
  fit1,
  var = "dist2water",
  covs = list(
    region = "KAZA TFCA",
    temperature = 25,
    ndvi = 1,
    hfi = 0
  ),
  what = "delta",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit"),
  rug = TRUE
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Dist to water (km)",
       y = "Stationary state probability",
      title = "Region = KAZA; temp = 25°C; ndvi = 1; hfi = 0") +
  theme_bw(base_size = 14)


plot_hmm_effect(
  fit1,
  var = "dist2water",
  covs = list(
    region = "KAZA TFCA",
    temperature = 25,
    ndvi = 1,
    hfi = 0
  ),
  what = "tpm",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit")
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Dist to water (km)",
       y = "Transition probability") +
  theme_bw(base_size = 14)


# Plot transition probabilities as functions of 'temperature'
plot_hmm_effect(
  fit1,
  var = "temperature",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    ndvi = 1,
    hfi = 0
  ),
  what = "delta",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit"),
  rug = TRUE
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Temperature (°C)",
       y = "Stationary state probability",
      title = "Region = KAZA; dist2water = 5 km; ndvi = 1; hfi = 0") +
  theme_bw(base_size = 14)


plot_hmm_effect(
  fit1,
  var = "temperature",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    ndvi = 1,
    hfi = 0
  ),
  what = "tpm",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit")
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Temperature (°C)",
       y = "Transition probability") +
  theme_bw(base_size = 14)


# Plot transition probabilities as functions of 'NDVI'
plot_hmm_effect(
  fit1,
  var = "ndvi",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    temperature = 25,
    hfi = 0
  ),
  what = "delta",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit"),
  rug = TRUE
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "NDVI",
       y = "Stationary state probability",
      title = "dist2water = 5 km; temp = 25°C; hfi = 0") +
  theme_bw(base_size = 14)


plot_hmm_effect(
  fit1,
  var = "ndvi",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    temperature = 25,
    hfi = 0
  ),
  what = "tpm",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit")
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "NDVI",
       y = "Transition probability") +
  theme_bw(base_size = 14)


# Plot transition probabilities as functions of 'HFI'
plot_hmm_effect(
  fit1,
  var = "hfi",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    temperature = 25,
    ndvi = 1
  ),
  what = "delta",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit"),
  rug = TRUE
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "HFI",
       y = "Stationary state probability",
      title = "dist2water = 5 km; temp = 25°C; ndvi = 1") +
  theme_bw(base_size = 14)


plot_hmm_effect(
  fit1,
  var = "hfi",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    temperature = 25,
    ndvi = 1
  ),
  what = "tpm",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit")
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "HFI",
       y = "Transition probability") +
  theme_bw(base_size = 14)



# Plot state-dependent distributions of steps and angles
fit1$plot_dist("step") +
  # scale_color_brewer(palette = "Dark2",
  #                    labels = c("State 1" = "Encamped",
  #                               "State 2" = "Exploratory",
  #                               "State 3" = "Transit",
  #                               "Total" = "Total")) +
  coord_cartesian(ylim = c(0, 3)) +
  labs(x = "Step Length (km)") +
  theme_bw(base_size = 16) +
  theme(legend.position = c(0.85, 0.8),
        legend.title = element_blank())

fit1$plot_dist("angle") +
  theme_bw(base_size = 16) +
  theme(legend.position = "none") +
  labs(x = "Angle (rad)") +
  scale_x_continuous(breaks = seq(-pi, pi, by = pi/2),
    labels = expression(-pi, -pi/2, 0, pi/2, pi))


### Assign behavioral state estimates ###

# Estimate posterior probs of state estimates
state_probs <- fit1$state_probs()
# state_est <- fit_2state$viterbi()

# Add estimates to data
tmp <- dat2 |> 
  cbind(as.data.frame(state_probs)) |> 
  mutate(states = fit1$viterbi(),
         state_est = case_when(state1 > 0.5 ~ 'Encamped',
                               state2 > 0.5 ~ 'Exploratory',
                               state3 > 0.5 ~ 'Transit',
                               TRUE ~ NA)
                              ) |> 
  mutate(across(state_est, \(x) factor(x, levels = c('Encamped','Exploratory','Transit'))))


# Plot all tracks and states
ggplot(tmp) +
  geom_path(aes(x, y, group = id), color = "grey60") +
  geom_point(aes(x, y, color = factor(state_est)), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

# Plot only Encamped locs
tmp_encamped_gl <- tmp |> 
         filter(state_est == "Encamped",
                region == 'GL TFCA')
tmp_encamped_kz <- tmp |> 
         filter(state_est == "Encamped",
                region == 'KAZA TFCA')

## GL
ggplot(tmp_encamped_gl) +
  geom_sf(data = af_bds_gl) +
  geom_point(aes(lon, lat, color = factor(id)), size = 0.25, alpha = 0.6) +
  # scale_color_manual("ID", values = col.pal) +
  # geom_text(data = gl_ctry_nm, aes(x = lon, y = lat, label = name), fontface = "italic") +
  geom_sf(data = gl_tfca, fill = "transparent", linewidth = 0.5) +
  # geom_sf_text(data = gl_tfca, aes(label = name_gis)) +
  # geom_sf(data = gl_pa, fill = "transparent", linewidth = 0.5) +
  geom_sf(data = gl_fence, fill = "transparent", linetype = "dashed") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region) +
  coord_sf(xlim = range(tmp_encamped_gl$lon),
           ylim = range(tmp_encamped_gl$lat),
           expand = TRUE)

## KAZA
ggplot(tmp_encamped_kz) +
  geom_sf(data = af_bds_kz) +
  geom_point(aes(lon, lat, color = factor(id)), size = 0.25, alpha = 0.6) +
  # scale_color_manual("ID", values = col.pal) +
  # geom_text(data = gl_ctry_nm, aes(x = lon, y = lat, label = name), fontface = "italic") +
  geom_sf(data = kz_tfca, fill = "transparent", linewidth = 0.5) +
  # geom_sf_text(data = gl_tfca, aes(label = name_gis)) +
  # geom_sf(data = gl_pa, fill = "transparent", linewidth = 0.5) +
  geom_sf(data = kz_sanc, fill = "transparent", linetype = "dashed") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region) +
  coord_sf(xlim = range(tmp_encamped_kz$lon),
           ylim = range(tmp_encamped_kz$lat),
           expand = TRUE)



# Plot only Transit locs
tmp_transit_gl <- tmp |> 
         filter(state_est == "Transit",
                region == 'GL TFCA')
tmp_transit_kz <- tmp |> 
         filter(state_est == "Transit",
                region == 'KAZA TFCA')

## GL
ggplot(tmp_transit_gl) +
  geom_sf(data = af_bds_gl) +
  geom_point(aes(lon, lat, color = factor(id)), size = 0.25, alpha = 0.6) +
  # scale_color_manual("ID", values = col.pal) +
  # geom_text(data = gl_ctry_nm, aes(x = lon, y = lat, label = name), fontface = "italic") +
  geom_sf(data = gl_tfca, fill = "transparent", linewidth = 0.5) +
  # geom_sf_text(data = gl_tfca, aes(label = name_gis)) +
  # geom_sf(data = gl_pa, fill = "transparent", linewidth = 0.5) +
  geom_sf(data = gl_fence, fill = "transparent", linetype = "dashed") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region) +
  coord_sf(xlim = range(tmp_transit_gl$lon),
           ylim = range(tmp_transit_gl$lat),
           expand = TRUE)

## KAZA
ggplot(tmp_transit_kz) +
  geom_sf(data = af_bds_kz) +
  geom_point(aes(lon, lat, color = factor(id)), size = 0.25, alpha = 0.6) +
  # scale_color_manual("ID", values = col.pal) +
  # geom_text(data = gl_ctry_nm, aes(x = lon, y = lat, label = name), fontface = "italic") +
  geom_sf(data = kz_tfca, fill = "transparent", linewidth = 0.5) +
  # geom_sf_text(data = gl_tfca, aes(label = name_gis)) +
  # geom_sf(data = gl_pa, fill = "transparent", linewidth = 0.5) +
  geom_sf(data = kz_sanc, fill = "transparent", linetype = "dashed") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region) +
  coord_sf(xlim = range(tmp_transit_kz$lon),
           ylim = range(tmp_transit_kz$lat),
           expand = TRUE)



# Plot ID 5605
tmp_5606 <- tmp |> 
         filter(id == 5605)

ggplot(tmp_5606) +
  # geom_spatraster(data = gl_eswr) +
  # scale_fill_distiller("ESWr", palette = "Blues", direction = 1) +
  geom_path(aes(lon, lat, color = factor(states), group = id), size = 0.25, alpha = 0.6) +
  geom_point(aes(lon, lat, color = factor(states)), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  coord_sf(xlim = range(tmp_5606$lon),
           ylim = range(tmp_5606$lat))

ggplot(tmp_5606) +
  geom_spatraster(data = gl_eswr) +
  scale_fill_viridis_c("ESWr", option = "inferno", direction = 1) +
  geom_path(aes(lon, lat, color = factor(states), group = id), size = 0.25, alpha = 0.6) +
  geom_point(aes(lon, lat, color = factor(states)), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  coord_sf(xlim = range(tmp_5606$lon),
           ylim = range(tmp_5606$lat))

ggplot(tmp_5606) +
  geom_spatraster(data = gl_eswr) +
  scale_fill_distiller("ESWr", palette = "Blues", direction = 1) +
  geom_path(aes(lon, lat, group = id), size = 0.25, alpha = 0.6) +
  theme_bw(base_size = 14) +
  coord_sf(xlim = range(tmp_5606$lon),
           ylim = range(tmp_5606$lat))


# Export shapefiles of Encamped and Transit locs
tmp_encamped <- tmp |> 
  filter(state_est == "Encamped") |> 
  st_as_sf(coords = c("lon","lat"), crs = 4326, remove = FALSE)

tmp_transit <- tmp |> 
  filter(state_est == "Transit") |> 
  st_as_sf(coords = c("lon","lat"), crs = 4326, remove = FALSE)


st_write(tmp_encamped, "data_processed/encamped_tracks.fgb")
st_write(tmp_transit, "data_processed/transit_tracks.fgb")



### Fit new model w/ inter btw dist2water, ndvi, hfi and szn ###

dat2 <- dat2 |> 
  mutate(szn = case_when(month(date) %in% c(11:12,1:4) ~ "Wet",
                         month(date) %in% c(5:10) ~ "Dry"),
         szn = factor(szn, levels = c("Dry","Wet")))

# Formula for covars on tpm
form_hid <- ~ #momentuHMM:::cosinorCos(hr, period = 24) +
  # momentuHMM:::cosinorSin(hr, period = 24) +
  temperature + dist2water + ndvi + hfi + szn +
    dist2water:szn + ndvi:szn + hfi:szn

# Define tpm
hid2 <- MarkovChain$new(data = dat2, n_states = 3, formula = form_hid)


# Initial observation parameters
par0 <- list(step = list(mean = c(0.2, 1, 2.25), sd = c(0.15, 0.25, 0.75), z = c(0.001, 0, 0)),  #step length params
             angle = list(mu = c(0, 0, 0), rho = c(0.8, 0.8, 0.95)))  #turning angle params

# Formula for covars on data stream params
form_obs <- list(step = list(mean = ~ region),
                 angle = list(rho = ~ region))

# Define observation model
obs1 <- Observation$new(data = dat2, dists = dists, par = par0, formulas = form_obs)
fixpar <- list(obs = c("step.z.state2.(Intercept)" = NA,
                       "step.z.state3.(Intercept)" = NA))  #need this since State 2 can't (computationally) have prob of exactly 0 for zero-mass

### Create model object
fit2 <- HMM$new(obs = obs1, hid = hid2, fixpar = fixpar)
fit2



### Fit HMM ###

# Set the number of threads
TMB::openmp(n = 4)

tic()
fit2$fit(silent = FALSE)
toc()  #took 6.75 min

fit2

# Check estimated stationary state distrib
fit2$hid()$delta()
# State 1 = 0.47; State 2 = 0.45; State 3 = 0.08


# Check regression coeffs on pars
fit2$coeff_fe()


# Viz effect of covars
data_plot <- dat2
data_plot$state <- factor(paste0("State ", fit2$viterbi()))

fit1$plot("obspar", "region", i = "step.mean", covs = data.frame(temperature = 25,
                                                                 dist2water = 0))
fit1$plot("obspar", "region", i = "angle.rho", covs = data.frame(temperature = 25,
                                                                 dist2water = 0))


# Plot transition probabilities as functions of 'Dist2Water'
plot_hmm_effect(
  fit2,
  var = "dist2water",
  covs = list(
    region = "KAZA TFCA",
    temperature = 25,
    szn = c("Dry", "Wet"),
    ndvi = 1,
    hfi = 0
  ),
  what = "delta",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit"),
  rug = TRUE
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Dist to water (km)",
       y = "Stationary state probability",
      title = "Region = KAZA; temp = 25°C, ndvi = 1; hfi = 0") +
  theme_bw(base_size = 14)


plot_hmm_effect(
  fit2,
  var = "dist2water",
  covs = list(
    region = "KAZA TFCA",
    temperature = 25,
    szn = c("Dry", "Wet"),
    ndvi = 1,
    hfi = 0
  ),
  what = "tpm",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit")
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Dist to water (km)",
       y = "Transition probability") +
  theme_bw(base_size = 16)


# Plot transition probabilities as functions of 'temperature'
plot_hmm_effect(
  fit2,
  var = "temperature",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    szn = "Dry",
    ndvi = 1,
    hfi = 0
  ),
  what = "delta",
  # group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit"),
  rug = TRUE
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Temperature (°C)",
       y = "Stationary state probability",
      title = "Region = KAZA; dist2water = 5 km; ndvi = 1; hfi = 0") +
  theme_bw(base_size = 14)


plot_hmm_effect(
  fit2,
  var = "temperature",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    szn = "Dry",
    ndvi = 1,
    hfi = 0
  ),
  what = "tpm",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit")
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Temperature (°C)",
       y = "Transition probability") +
  theme_bw(base_size = 16)


# Plot transition probabilities as functions of 'NDVI'
plot_hmm_effect(
  fit2,
  var = "ndvi",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    temperature = 25,
    szn = c("Dry", "Wet"),
    hfi = 0
  ),
  what = "delta",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit"),
  rug = TRUE
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "NDVI",
       y = "Stationary state probability",
      title = "temp = 25°C, dist2water = 5 km; hfi = 0") +
  theme_bw(base_size = 14)


plot_hmm_effect(
  fit2,
  var = "ndvi",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    temperature = 25,
    szn = c("Dry", "Wet"),
    hfi = 0
  ),
  what = "tpm",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit")
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "NDVI",
       y = "Transition probability") +
  theme_bw(base_size = 16)


# Plot transition probabilities as functions of 'HFI'
plot_hmm_effect(
  fit2,
  var = "hfi",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    temperature = 25,
    szn = c("Dry", "Wet"),
    ndvi = 1
  ),
  what = "delta",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit"),
  rug = TRUE
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "HFI",
       y = "Stationary state probability",
      title = "temp = 25°C, dist2water = 5 km; ndvi = 1") +
  theme_bw(base_size = 14)


plot_hmm_effect(
  fit2,
  var = "hfi",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    temperature = 25,
    szn = c("Dry", "Wet"),
    ndvi = 1
  ),
  what = "tpm",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit")
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "HFI",
       y = "Transition probability") +
  theme_bw(base_size = 16)


# Plot state-dependent distributions of steps and angles
fit2$plot_dist("step") +
  coord_cartesian(ylim = c(0, 3)) +
  labs(x = "Step Length (km)") +
  theme_bw(base_size = 16) +
  theme(legend.position = c(0.85, 0.8))

fit2$plot_dist("angle") +
  theme_bw(base_size = 16) +
  theme(legend.position = "none") +
  labs(x = "Angle (rad)") +
  scale_x_continuous(breaks = seq(-pi, pi, by = pi/2),
    labels = expression(-pi, -pi/2, 0, pi/2, pi))


### Assign behavioral state estimates ###

# Estimate posterior probs of state estimates
state_probs <- fit2$state_probs()
# state_est <- fit_2state$viterbi()

# Add estimates to data
tmp2 <- dat2 |> 
  cbind(as.data.frame(state_probs)) |> 
  mutate(states = fit2$viterbi(),
         state_est = case_when(state1 > 0.5 ~ 'Encamped',
                               state2 > 0.5 ~ 'Exploratory',
                               state3 > 0.5 ~ 'Transit',
                               TRUE ~ NA)
                              ) |> 
  mutate(across(state_est, \(x) factor(x, levels = c('Encamped','Exploratory','Transit'))))


# Plot all tracks and states
ggplot(tmp2) +
  geom_path(aes(x, y, group = id), color = "grey60") +
  geom_point(aes(x, y, color = factor(state_est)), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

# Plot only Encamped locs
tmp_encamped_gl2 <- tmp2 |> 
         filter(state_est == "Encamped",
                region == 'GL TFCA')
tmp_encamped_kz2 <- tmp2 |> 
         filter(state_est == "Encamped",
                region == 'KAZA TFCA')

## GL
ggplot(tmp_encamped_gl2) +
  geom_sf(data = af_bds_gl) +
  geom_point(aes(lon, lat, color = factor(id)), size = 0.25, alpha = 0.6) +
  # scale_color_manual("ID", values = col.pal) +
  # geom_text(data = gl_ctry_nm, aes(x = lon, y = lat, label = name), fontface = "italic") +
  geom_sf(data = gl_tfca, fill = "transparent", linewidth = 0.5) +
  # geom_sf_text(data = gl_tfca, aes(label = name_gis)) +
  # geom_sf(data = gl_pa, fill = "transparent", linewidth = 0.5) +
  geom_sf(data = gl_fence, fill = "transparent", linetype = "dashed") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region) +
  coord_sf(xlim = range(tmp_encamped_gl2$lon),
           ylim = range(tmp_encamped_gl2$lat),
           expand = TRUE)

## KAZA
ggplot(tmp_encamped_kz2) +
  geom_sf(data = af_bds_kz) +
  geom_point(aes(lon, lat, color = factor(id)), size = 0.25, alpha = 0.6) +
  # scale_color_manual("ID", values = col.pal) +
  # geom_text(data = gl_ctry_nm, aes(x = lon, y = lat, label = name), fontface = "italic") +
  geom_sf(data = kz_tfca, fill = "transparent", linewidth = 0.5) +
  # geom_sf_text(data = gl_tfca, aes(label = name_gis)) +
  # geom_sf(data = gl_pa, fill = "transparent", linewidth = 0.5) +
  geom_sf(data = kz_sanc, fill = "transparent", linetype = "dashed") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region) +
  coord_sf(xlim = range(tmp_encamped_kz2$lon),
           ylim = range(tmp_encamped_kz2$lat),
           expand = TRUE)



# Plot only Transit locs
tmp_transit_gl2 <- tmp2 |> 
         filter(state_est == "Transit",
                region == 'GL TFCA')
tmp_transit_kz2 <- tmp2 |> 
         filter(state_est == "Transit",
                region == 'KAZA TFCA')

## GL
ggplot(tmp_transit_gl2) +
  geom_sf(data = af_bds_gl) +
  geom_point(aes(lon, lat, color = factor(id)), size = 0.25, alpha = 0.6) +
  # scale_color_manual("ID", values = col.pal) +
  # geom_text(data = gl_ctry_nm, aes(x = lon, y = lat, label = name), fontface = "italic") +
  geom_sf(data = gl_tfca, fill = "transparent", linewidth = 0.5) +
  # geom_sf_text(data = gl_tfca, aes(label = name_gis)) +
  # geom_sf(data = gl_pa, fill = "transparent", linewidth = 0.5) +
  geom_sf(data = gl_fence, fill = "transparent", linetype = "dashed") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region) +
  coord_sf(xlim = range(tmp_transit_gl2$lon),
           ylim = range(tmp_transit_gl2$lat),
           expand = TRUE)

## KAZA
ggplot(tmp_transit_kz2) +
  geom_sf(data = af_bds_kz) +
  geom_point(aes(lon, lat, color = factor(id)), size = 0.25, alpha = 0.6) +
  # scale_color_manual("ID", values = col.pal) +
  # geom_text(data = gl_ctry_nm, aes(x = lon, y = lat, label = name), fontface = "italic") +
  geom_sf(data = kz_tfca, fill = "transparent", linewidth = 0.5) +
  # geom_sf_text(data = gl_tfca, aes(label = name_gis)) +
  # geom_sf(data = gl_pa, fill = "transparent", linewidth = 0.5) +
  geom_sf(data = kz_sanc, fill = "transparent", linetype = "dashed") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region) +
  coord_sf(xlim = range(tmp_transit_kz2$lon),
           ylim = range(tmp_transit_kz2$lat),
           expand = TRUE)





# Plot ID 5605
tmp2_5606 <- tmp2 |> 
         filter(id == 5605)

ggplot(tmp2_5606) +
  # geom_spatraster(data = gl_eswr) +
  # scale_fill_distiller("ESWr", palette = "Blues", direction = 1) +
  geom_path(aes(lon, lat, color = factor(states), group = id), size = 0.25, alpha = 0.6) +
  geom_point(aes(lon, lat, color = factor(states)), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  coord_sf(xlim = range(tmp_5606$lon),
           ylim = range(tmp_5606$lat))

ggplot(tmp2_5606) +
  geom_spatraster(data = gl_eswr) +
  scale_fill_viridis_c("ESWr", option = "inferno", direction = 1) +
  geom_path(aes(lon, lat, color = factor(states), group = id), size = 0.25, alpha = 0.6) +
  geom_point(aes(lon, lat, color = factor(states)), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  coord_sf(xlim = range(tmp_5606$lon),
           ylim = range(tmp_5606$lat))

ggplot(tmp2_5606) +
  geom_spatraster(data = gl_eswr) +
  scale_fill_distiller("ESWr", palette = "Blues", direction = 1) +
  geom_path(aes(lon, lat, group = id), size = 0.25, alpha = 0.6) +
  theme_bw(base_size = 14) +
  coord_sf(xlim = range(tmp_5606$lon),
           ylim = range(tmp_5606$lat))





### Fit model w/ cyclic effect of 'hour' ###

dat2 <- dat2 |> 
  mutate(cos_hr = cos(2*pi*hr / 24),
         sin_hr = sin(2*pi*hr / 24))

# Formula for covars on tpm
form_hid <- ~ dist2water + ndvi + hfi + szn +
  ndvi:szn + hfi:szn +
  cos_hr + sin_hr

# Define tpm
hid3 <- MarkovChain$new(data = dat2, n_states = 3, formula = form_hid)


# Initial observation parameters
par0 <- list(step = list(mean = c(0.2, 1, 2.25), sd = c(0.15, 0.25, 0.75), z = c(0.001, 0, 0)),  #step length params
             angle = list(mu = c(0, 0, 0), rho = c(0.8, 0.8, 0.95)))  #turning angle params

# Formula for covars on data stream params
form_obs <- list(step = list(mean = ~ region + temperature),
                 angle = list(rho = ~ region + temperature))

# Define observation model
obs3 <- Observation$new(data = dat2, dists = dists, par = par0, formulas = form_obs)
fixpar <- list(obs = c("step.z.state2.(Intercept)" = NA,
                       "step.z.state3.(Intercept)" = NA))  #need this since State 2 can't (computationally) have prob of exactly 0 for zero-mass

### Create model object
fit3 <- HMM$new(obs = obs3, hid = hid3, fixpar = fixpar)
fit3



### Fit HMM ###

# Set the number of threads
TMB::openmp(n = 4)

tic()
fit3$fit(silent = FALSE)
toc()  #took 8.25 min

fit3

# Check estimated stationary state distrib
fit3$hid()$delta()
# State 1 = 0.47; State 2 = 0.47; State 3 = 0.06


# Check regression coeffs on pars
fit3$coeff_fe()


# Viz effect of covars
data_plot <- dat2
data_plot$state <- factor(paste0("State ", fit2$viterbi()))

fit3$plot("obspar", "region", i = "step.mean", covs = data.frame(temperature = 25,
                                                                 dist2water = 0))
fit3$plot("obspar", "region", i = "angle.rho", covs = data.frame(temperature = 25,
                                                                 dist2water = 0))


# Plot transition probabilities as functions of 'Dist2Water'
plot_hmm_effect(
  fit3,
  var = "dist2water",
  covs = list(
    region = "KAZA TFCA",
    temperature = 25,
    szn = c("Dry", "Wet"),
    ndvi = 1,
    hfi = 0,
    hour = c(2, 8, 14, 20)
    # cos_hr = 0, #avg time (set to -1 for noon, 1 for midnight)
    # sin_hr = 0  #avg time
  ),
  what = "delta",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit"),
  rug = TRUE
) +
  facet_grid(szn ~ hour, labeller = label_both) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Dist to water (km)",
       y = "Stationary state probability",
      title = "Region = KAZA; temp = 25°C, ndvi = 1; hfi = 0") +
  theme_bw(base_size = 14)


plot_hmm_effect(
  fit3,
  var = "dist2water",
  covs = list(
    region = "KAZA TFCA",
    temperature = 25,
    szn = c("Dry", "Wet"),
    ndvi = 1,
    hfi = 0,
    cos_hr = 0, #avg time (set to -1 for noon, 1 for midnight) 
    sin_hr = 0  #avg time
  ),
  what = "tpm",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit")
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Dist to water (km)",
       y = "Transition probability") +
  theme_bw(base_size = 16)


# Plot transition probabilities as functions of 'NDVI'
plot_hmm_effect(
  fit3,
  var = "ndvi",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    szn = c("Dry", "Wet"),
    temperature = 25,
    hfi = 0,
    hour = c(2, 8, 14, 20)
    # cos_hr = 0,
    # sin_hr = 0
  ),
  what = "delta",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit"),
  rug = TRUE
) +
  facet_grid(szn ~ hour, labeller = label_both) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "NDVI",
       y = "Stationary state probability",
      title = "dist2water = 5 km, temp = 25°C; hfi = 0") +
  theme_bw(base_size = 14)


plot_hmm_effect(
  fit3,
  var = "ndvi",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    szn = c("Dry", "Wet"),
    temperature = 25,
    hfi = 0,
    cos_hr = 0,
    sin_hr = 0
  ),
  what = "tpm",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit")
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "NDVI",
       y = "Transition probability") +
  theme_bw(base_size = 16)



# Plot transition probabilities as functions of 'time-of-day'
plot_hmm_effect(
  model = fit3,
  var = "hr", # Tell the function to map out the 24-hour cycle
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    temperature = 25,
    szn = c("Dry", "Wet"),
    ndvi = 1,
    hfi = 0
  ),
  what = "delta",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit"),
  rug = TRUE
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  scale_x_continuous(breaks = seq(0, 24, by = 4)) + # Optional: clean up the time axis
  labs(x = "Time of Day (Hour)",
       y = "Stationary state probability",
       title = "Daily Activity Budget",
       subtitle = "Region = KAZA; temp = 25°C, ndvi = 1; hfi = 0; dist2water = 5 km") +
  theme_bw(base_size = 14)


plot_hmm_effect(
  model = fit3,
  var = "hr", # Tell the function to map out the 24-hour cycle
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    temperature = 25,
    szn = c("Dry", "Wet"),
    ndvi = 1,
    hfi = 0
  ),
  what = "tpm",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit"),
  rug = TRUE
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  scale_x_continuous(breaks = seq(0, 24, by = 4)) + # Optional: clean up the time axis
  labs(x = "Time of Day (Hour)",
       y = "Stationary state probability",
       title = "Daily Activity Budget",
       subtitle = "Region = KAZA; temp = 25°C, ndvi = 1; hfi = 0; dist2water = 5 km") +
  theme_bw(base_size = 14)



# Plot transition probabilities as functions of 'HFI'
plot_hmm_effect(
  fit3,
  var = "hfi",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    szn = c("Dry", "Wet"),
    temperature = 25,
    ndvi = 1,
    hour = c(2, 8, 14, 20)
    # cos_hr = 0,
    # sin_hr = 0
  ),
  what = "delta",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit"),
  rug = TRUE
) +
  facet_grid(szn ~ hour, labeller = label_both) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "HFI",
       y = "Stationary state probability",
       title = "dist2water = 5 km, temp = 25°C; ndvi = 1") +
  theme_bw(base_size = 14)


plot_hmm_effect(
  fit3,
  var = "ndvi",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    szn = c("Dry", "Wet"),
    temperature = 25,
    hfi = 0,
    cos_hr = 0,
    sin_hr = 0
  ),
  what = "tpm",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit")
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "NDVI",
       y = "Transition probability") +
  theme_bw(base_size = 16)




# Run the function to visualize the effect of temperature
plot_obs_marginals(
  hmm_model = fit3, 
  data = dat2, 
  var = "temperature",       # The variable mapping to the X-axis
  target_par = "step.mean",  # The observation parameter to extract
  group = "region",          # What to facet by
  state_names = c("Encamped", "Exploratory", "Transit"), # Optional naming
  covs = list(
    region = c("GL TFCA", "KAZA TFCA"), # Pass both regions so cross_join creates panels for them
    dist2water = 5,
    szn = "Dry",
    ndvi = 1,
    hfi = 0,
    cos_hr = 0,
    sin_hr = 0
  )
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Temperature (°C)",
       y = "Est. mean step length",
       title = "dist2water = 5 km, temp = 25°C; ndvi = 1; hfi = 0") +
  theme_bw(base_size = 14)


plot_obs_marginals(
  hmm_model = fit3, 
  data = dat2, 
  var = "temperature",       # The variable mapping to the X-axis
  target_par = "angle.rho",  # The observation parameter to extract
  group = "region",          # What to facet by
  state_names = c("Encamped", "Exploratory", "Transit"), # Optional naming
  covs = list(
    region = c("GL TFCA", "KAZA TFCA"), # Pass both regions so cross_join creates panels for them
    dist2water = 5,
    szn = "Dry",
    ndvi = 1,
    hfi = 0,
    cos_hr = 0,
    sin_hr = 0
  )
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Temperature (°C)",
       y = "Est. conc. turning angle",
       title = "dist2water = 5 km, temp = 25°C; ndvi = 1; hfi = 0") +
  theme_bw(base_size = 14)




# Run the function to visualize the effect of region
plot_obs_marginals(
  hmm_model = fit3, 
  data = dat2, 
  var = "region",       # The variable mapping to the X-axis
  target_par = "step.mean",  # The observation parameter to extract
  # group = "region",          # What to facet by
  state_names = c("Encamped", "Exploratory", "Transit"), # Optional naming
  covs = list(
    dist2water = 5,
    szn = "Dry",
    ndvi = 1,
    hfi = 0,
    cos_hr = 0,
    sin_hr = 0,
    temperature = 25
  )
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Region",
       y = "Est. mean step length",
       title = "dist2water = 5 km, temp = 25°C; ndvi = 1; hfi = 0") +
  theme_bw(base_size = 14)


plot_obs_marginals(
  hmm_model = fit3, 
  data = dat2, 
  var = "region",       # The variable mapping to the X-axis
  target_par = "angle.rho",  # The observation parameter to extract
  group = "region",          # What to facet by
  state_names = c("Encamped", "Exploratory", "Transit"), # Optional naming
  covs = list(
    dist2water = 5,
    szn = "Dry",
    ndvi = 1,
    hfi = 0,
    cos_hr = 0,
    sin_hr = 0,
    temperature = 25
  )
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Region",
       y = "Est. conc. turning angle",
       title = "dist2water = 5 km, temp = 25°C; ndvi = 1; hfi = 0") +
  theme_bw(base_size = 14)







# Plot state-dependent distributions of steps and angles
fit3$plot_dist("step") +
  coord_cartesian(ylim = c(0, 3)) +
  labs(x = "Step Length (km)") +
  theme_bw(base_size = 16) +
  theme(legend.position = c(0.85, 0.8))

fit3$plot_dist("angle") +
  theme_bw(base_size = 16) +
  theme(legend.position = "none") +
  labs(x = "Angle (rad)") +
  scale_x_continuous(breaks = seq(-pi, pi, by = pi/2),
                     labels = expression(-pi, -pi/2, 0, pi/2, pi))


### Assign behavioral state estimates ###

# Estimate posterior probs of state estimates
state_probs <- fit3$state_probs()
# state_est <- fit_2state$viterbi()

# Add estimates to data
tmp3 <- dat2 |> 
  cbind(as.data.frame(state_probs)) |> 
  mutate(states = fit3$viterbi(),
         state_est = case_when(state1 > 0.5 ~ 'Encamped',
                               state2 > 0.5 ~ 'Exploratory',
                               state3 > 0.5 ~ 'Transit',
                               TRUE ~ NA)
  ) |> 
  mutate(across(state_est, \(x) factor(x, levels = c('Encamped','Exploratory','Transit'))))


# Plot all tracks and states
ggplot(tmp3) +
  geom_path(aes(x, y, group = id), color = "grey60") +
  geom_point(aes(x, y, color = factor(state_est)), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

# Plot only Encamped locs
tmp_encamped_gl3 <- tmp3 |> 
  filter(state_est == "Encamped",
         region == 'GL TFCA')
tmp_encamped_kz3 <- tmp3 |> 
  filter(state_est == "Encamped",
         region == 'KAZA TFCA')

## GL
ggplot(tmp_encamped_gl3) +
  geom_sf(data = af_bds_gl) +
  geom_point(aes(lon, lat, color = factor(id)), size = 0.25, alpha = 0.6) +
  # scale_color_manual("ID", values = col.pal) +
  # geom_text(data = gl_ctry_nm, aes(x = lon, y = lat, label = name), fontface = "italic") +
  geom_sf(data = gl_tfca, fill = "transparent", linewidth = 0.5) +
  # geom_sf_text(data = gl_tfca, aes(label = name_gis)) +
  # geom_sf(data = gl_pa, fill = "transparent", linewidth = 0.5) +
  geom_sf(data = gl_fence, fill = "transparent", linetype = "dashed") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region) +
  coord_sf(xlim = range(tmp_encamped_gl3$lon),
           ylim = range(tmp_encamped_gl3$lat),
           expand = TRUE)

## KAZA
ggplot(tmp_encamped_kz3) +
  geom_sf(data = af_bds_kz) +
  geom_point(aes(lon, lat, color = factor(id)), size = 0.25, alpha = 0.6) +
  # scale_color_manual("ID", values = col.pal) +
  # geom_text(data = gl_ctry_nm, aes(x = lon, y = lat, label = name), fontface = "italic") +
  geom_sf(data = kz_tfca, fill = "transparent", linewidth = 0.5) +
  # geom_sf_text(data = gl_tfca, aes(label = name_gis)) +
  # geom_sf(data = gl_pa, fill = "transparent", linewidth = 0.5) +
  geom_sf(data = kz_sanc, fill = "transparent", linetype = "dashed") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region) +
  coord_sf(xlim = range(tmp_encamped_kz3$lon),
           ylim = range(tmp_encamped_kz3$lat),
           expand = TRUE)



# Plot only Transit locs
tmp_transit_gl3 <- tmp3 |> 
  filter(state_est == "Transit",
         region == 'GL TFCA')
tmp_transit_kz3 <- tmp3 |> 
  filter(state_est == "Transit",
         region == 'KAZA TFCA')

## GL
ggplot(tmp_transit_gl3) +
  geom_sf(data = af_bds_gl) +
  geom_point(aes(lon, lat, color = factor(id)), size = 0.25, alpha = 0.6) +
  # scale_color_manual("ID", values = col.pal) +
  # geom_text(data = gl_ctry_nm, aes(x = lon, y = lat, label = name), fontface = "italic") +
  geom_sf(data = gl_tfca, fill = "transparent", linewidth = 0.5) +
  # geom_sf_text(data = gl_tfca, aes(label = name_gis)) +
  # geom_sf(data = gl_pa, fill = "transparent", linewidth = 0.5) +
  geom_sf(data = gl_fence, fill = "transparent", linetype = "dashed") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region) +
  coord_sf(xlim = range(tmp_transit_gl3$lon),
           ylim = range(tmp_transit_gl3$lat),
           expand = TRUE)

## KAZA
ggplot(tmp_transit_kz3) +
  geom_sf(data = af_bds_kz) +
  geom_point(aes(lon, lat, color = factor(id)), size = 0.25, alpha = 0.6) +
  # scale_color_manual("ID", values = col.pal) +
  # geom_text(data = gl_ctry_nm, aes(x = lon, y = lat, label = name), fontface = "italic") +
  geom_sf(data = kz_tfca, fill = "transparent", linewidth = 0.5) +
  # geom_sf_text(data = gl_tfca, aes(label = name_gis)) +
  # geom_sf(data = gl_pa, fill = "transparent", linewidth = 0.5) +
  geom_sf(data = kz_sanc, fill = "transparent", linetype = "dashed") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region) +
  coord_sf(xlim = range(tmp_transit_kz3$lon),
           ylim = range(tmp_transit_kz3$lat),
           expand = TRUE)





# Plot ID 5605
tmp3_5606 <- tmp3 |> 
  filter(id == 5605)

ggplot(tmp3_5606) +
  # geom_spatraster(data = gl_eswr) +
  # scale_fill_distiller("ESWr", palette = "Blues", direction = 1) +
  geom_path(aes(lon, lat, color = factor(states), group = id), size = 0.25, alpha = 0.6) +
  geom_point(aes(lon, lat, color = factor(states)), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  coord_sf(xlim = range(tmp3_5606$lon),
           ylim = range(tmp3_5606$lat))

ggplot(tmp3_5606) +
  geom_spatraster(data = gl_eswr) +
  scale_fill_viridis_c("ESWr", option = "inferno", direction = 1) +
  geom_path(aes(lon, lat, color = factor(states), group = id), size = 0.25, alpha = 0.6) +
  geom_point(aes(lon, lat, color = factor(states)), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  coord_sf(xlim = range(tmp3_5606$lon),
           ylim = range(tmp3_5606$lat))

ggplot(tmp3_5606) +
  geom_spatraster(data = gl_eswr) +
  scale_fill_distiller("ESWr", palette = "Blues", direction = 1) +
  geom_path(aes(lon, lat, group = id), size = 0.25, alpha = 0.6) +
  theme_bw(base_size = 14) +
  coord_sf(xlim = range(tmp3_5606$lon),
           ylim = range(tmp3_5606$lat))
