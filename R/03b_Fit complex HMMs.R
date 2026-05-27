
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


# Load ESWr layers
gl_eswr <- rast("rasters/GL_ESWr.tif")
kz_eswr <- rast("rasters/KAZA_ESWr.tif")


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




# Observation distributions
dists <- list(step = "zigamma2", angle = "wrpcauchy")

# Formula for covars on tpm
form_hid <- ~ #momentuHMM:::cosinorCos(hr, period = 24) +
  # momentuHMM:::cosinorSin(hr, period = 24) +
  temperature + dist2water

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
# TMB::openmp(n = 4)

tic()
fit1$fit(silent = FALSE)
toc()  #took 3.33 min

fit1

# Check estimated stationary state distrib
fit1$hid()$delta()
# State 1 = 0.33; State 2 = 0.49; State 3 = 0.18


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
    temperature = 25
  ),
  what = "delta",
  n_post = 100
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Dist to water (km)",
       y = "Stationary state probability",
      title = "Region = KAZA; temp = 25°C") +
  theme_bw(base_size = 16)


plot_hmm_effect(
  fit1,
  var = "dist2water",
  covs = list(
    region = "KAZA TFCA",
    temperature = 25
  ),
  what = "tpm",
  n_post = 100
) +
  scale_color_manual(values = rep("black", 9), guide = FALSE) +
  scale_fill_manual(values = rep("black", 9), guide = FALSE) +
  labs(x = "Dist to water (km)",
       y = "Transition probability") +
  theme_bw(base_size = 16)


# Plot transition probabilities as functions of 'temperature'
plot_hmm_effect(
  fit1,
  var = "temperature",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5
  ),
  what = "delta",
  n_post = 100
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Temperature (°C)",
       y = "Stationary state probability",
      title = "Region = KAZA; dist2water = 5 km") +
  theme_bw(base_size = 16)


plot_hmm_effect(
  fit1,
  var = "temperature",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5
  ),
  what = "tpm",
  n_post = 100
) +
  scale_color_manual(values = rep("black", 9), guide = FALSE) +
  scale_fill_manual(values = rep("black", 9), guide = FALSE) +
  labs(x = "Temperature (°C)",
       y = "Transition probability") +
  theme_bw(base_size = 16)



# Plot state-dependent distributions of steps and angles
fit1$plot_dist("step") +
  coord_cartesian(ylim = c(0, 3)) +
  labs(x = "Step Length (km)") +
  theme_bw(base_size = 16) +
  theme(legend.position = c(0.85, 0.8))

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
                               state2 > 0.5 ~ 'ARS',
                               state3 > 0.5 ~ 'Transit',
                               TRUE ~ NA)
                              ) |> 
  mutate(across(state_est, \(x) factor(x, levels = c('Encamped','ARS','Transit'))))


# Plot all tracks and states
ggplot(tmp) +
  geom_path(aes(x, y, group = id), color = "grey60") +
  geom_point(aes(x, y, color = factor(state_est)), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

# Plot only Encamped locs
ggplot(tmp |> 
         filter(state_est == "Encamped")) +
  geom_point(aes(x, y, color = factor(id)), size = 0.25, alpha = 0.6) +
  scale_color_manual("ID", values = col.pal) +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

# Plot ID 5605
tmp_5606 <- tmp |> 
         filter(id == 5605)

ggplot(tmp_5606) +
  geom_spatraster(data = gl_eswr) +
  scale_fill_distiller("ESWr", palette = "Blues", direction = 1) +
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






### Fit new model w/ inter btw dist2water and szn ###

dat2 <- dat2 |> 
  mutate(szn = case_when(month(date) %in% c(11:12,1:4) ~ "Wet",
                         month(date) %in% c(5:10) ~ "Dry"),
         szn = factor(szn, levels = c("Dry","Wet")))

# Formula for covars on tpm
form_hid <- ~ #momentuHMM:::cosinorCos(hr, period = 24) +
  # momentuHMM:::cosinorSin(hr, period = 24) +
  temperature + dist2water * szn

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
# TMB::openmp(n = 4)

tic()
fit2$fit(silent = FALSE)
toc()  #took 3.85 min

fit2

# Check estimated stationary state distrib
fit2$hid()$delta()
# State 1 = 0.33; State 2 = 0.49; State 3 = 0.18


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
    szn = c("Dry", "Wet")
  ),
  what = "delta",
  group = "szn",
  n_post = 100
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Dist to water (km)",
       y = "Stationary state probability",
      title = "Region = KAZA; temp = 25°C") +
  theme_bw(base_size = 16)


plot_hmm_effect(
  fit2,
  var = "dist2water",
  covs = list(
    region = "KAZA TFCA",
    temperature = 25,
    szn = c("Dry", "Wet")
  ),
  what = "tpm",
  group = "szn",
  n_post = 100
) +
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
    szn = "Dry"
  ),
  what = "delta",
  # group = "szn",
  n_post = 100
) +
  scale_color_brewer(palette = "Dark2") +
  scale_fill_brewer(palette = "Dark2") +
  labs(x = "Temperature (°C)",
       y = "Stationary state probability",
      title = "Region = KAZA; dist2water = 5 km; szn = Dry") +
  theme_bw(base_size = 14)


plot_hmm_effect(
  fit2,
  var = "temperature",
  covs = list(
    region = "KAZA TFCA",
    dist2water = 5,
    szn = "Dry"
  ),
  what = "tpm",
  n_post = 100
) +
  # scale_color_manual(values = rep("black", 9), guide = FALSE) +
  # scale_fill_manual(values = rep("black", 9), guide = FALSE) +
  labs(x = "Temperature (°C)",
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
                               state2 > 0.5 ~ 'ARS',
                               state3 > 0.5 ~ 'Transit',
                               TRUE ~ NA)
                              ) |> 
  mutate(across(state_est, \(x) factor(x, levels = c('Encamped','ARS','Transit'))))


# Plot all tracks and states
ggplot(tmp2) +
  geom_path(aes(x, y, group = id), color = "grey60") +
  geom_point(aes(x, y, color = factor(state_est)), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

# Plot only Encamped locs
ggplot(tmp2 |> 
         filter(state_est == "Encamped")) +
  geom_point(aes(x, y, color = factor(id)), size = 0.25, alpha = 0.6) +
  scale_color_manual("ID", values = col.pal) +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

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