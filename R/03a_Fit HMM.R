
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



### Explore how SL changes by time-of-day
ggplot(dat2) +
  geom_boxplot(aes(factor(hr), step)) +
  theme_bw(base_size = 14) +
  facet_wrap(~region)



###########################
### Prep HMM components ###
###########################

# For 2-state HMM
hid1 <- MarkovChain$new(data = dat2 |> 
                        drop_na(step, angle),
                        n_states = 2)

# Observation distributions
dists <- list(step = "zigamma2", angle = "wrpcauchy")


# Viz density plots of step length and displacement
ggplot(dat2) +
  geom_density(aes(step), fill = "cadetblue") +
  labs(x = "Step Length (km)") +
  theme_bw()

ggplot(dat2) +
  geom_density(aes(angle), fill = "firebrick") +
  labs(x = "Turning Angle (rad)") +
  theme_bw()





### Do exploratory analysis to determine initial values across states ###

## For 2 states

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
  mutate(phase = case_when(step > 1.5 ~ 'Transit',
                           TRUE ~ 'ARS'))

ggplot(dat2, aes(date, step)) +
  geom_path(aes(group = id, color = phase)) +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")

ggplot(dat2, aes(date, Disp)) +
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



# Initial observation parameters
par0 <- list(step = list(mean = c(0.35, 2.25), sd = c(0.35, 0.75), z = c(0.0001, 0)),  #step length params
             angle = list(mu = c(0, 0), rho = c(0.8, 0.95)))  #turning angle params
obs1 <- Observation$new(data = dat2 |> 
                          drop_na(step, angle),
                        dists = dists,
                        par = par0)
fixpar <- list(obs = c("step.z.state2.(Intercept)" = NA))  #need this since State 2 can't (computationally) have prob of exactly 0 for zero-mass

### Create model object
fit_2state <- HMM$new(obs = obs1, hid = hid1, fixpar = fixpar)
fit_2state




###############
### Fit HMM ###
###############

# Set the number of threads
# TMB::openmp(n = 4)

tic()
fit_2state$fit(silent = FALSE)
toc()  #took 30 sec

fit_2state

# Check estimated stationary state distrib
fit_2state$hid()$delta()
# State 1 = 0.60; State 2 = 0.40


# Plot state-dependent distributions of steps and angles
fit_2state$plot_dist("step") +
  coord_cartesian(ylim = c(0, 3)) +
  labs(x = "Step Length (km)") +
  theme_bw(base_size = 16)

fit_2state$plot_dist("angle") +
  # coord_cartesian(ylim = c(0, 2.2)) +
  theme_bw(base_size = 16) +
  theme(legend.position = "none") +
  scale_x_continuous(breaks = seq(-pi, pi, by = pi/2),
    labels = expression(-pi, -pi/2, 0, pi/2, pi))

# Plot track coloured by estimated states
fit_2state$plot_ts("x", "y") +
  geom_point(size = 0.5) +
  coord_equal()





#########################################
### Assign behavioral state estimates ###
#########################################

# Estimate posterior probs of state estimates
state_probs <- fit_2state$state_probs()
# state_est <- fit_2state$viterbi()

# Add estimates to data
dat3 <- dat2 |> 
  # drop_na(step, angle) |> 
  cbind(as.data.frame(state_probs)) |> 
  mutate(states = fit_2state$viterbi(),
         state_est = case_when(state1 > 0.5 ~ 'ARS',
                               state2 > 0.5 ~ 'Transit',
                               TRUE ~ NA))


# Plot all tracks and states
ggplot(dat3) +
  geom_path(aes(x, y, group = id), color = "grey60") +
  geom_point(aes(x, y, color = state_est), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

# Plot only ARS locs
ggplot(dat3 |> 
         filter(state_est == "ARS")) +
  geom_point(aes(x, y, color = state_est), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

# Plot ID 5605
ggplot(dat3 |> 
         filter(id == 5605)) +
  geom_path(aes(x, y, color = state_est, group = id), size = 0.25, alpha = 0.6) +
  geom_point(aes(x, y, color = state_est), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14)





###################
### 3-state HMM ###
###################

hid2 <- MarkovChain$new(data = dat2, #|> 
                          # drop_na(step, angle),
                        n_states = 3)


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

ggplot(dat2, aes(date, Disp)) +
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

# Initial observation parameters
par0 <- list(step = list(mean = c(0.2, 1, 2.25), sd = c(0.15, 0.25, 0.75), z = c(0.001, 0, 0)),  #step length params
             angle = list(mu = c(0, 0, 0), rho = c(0.8, 0.8, 0.95)))  #turning angle params
obs2 <- Observation$new(data = dat2, #|> 
                          # drop_na(step, angle),
                        dists = dists,
                        par = par0)
fixpar <- list(obs = c("step.z.state2.(Intercept)" = NA,
                       "step.z.state3.(Intercept)" = NA))  #need this since State 2 can't (computationally) have prob of exactly 0 for zero-mass

### Create model object
fit_3state <- HMM$new(obs = obs2, hid = hid2, fixpar = fixpar)
fit_3state




### Fit HMM ###

# Set the number of threads
# TMB::openmp(n = 4)

tic()
fit_3state$fit(silent = FALSE)
toc()  #took 1.5 min

fit_3state

# Check estimated stationary state distrib
fit_3state$hid()$delta()
# State 1 = 0.30; State 2 = 0.49; State 3 = 0.21


# Plot state-dependent distributions of steps and angles
fit_3state$plot_dist("step") +
  coord_cartesian(ylim = c(0, 3)) +
  labs(x = "Step Length (km)") +
  theme_bw(base_size = 16)

fit_3state$plot_dist("angle") +
  # coord_cartesian(ylim = c(0, 2.2)) +
  theme_bw(base_size = 16) +
  theme(legend.position = "none") +
  labs(x = "Angle (rad)") +
  scale_x_continuous(breaks = seq(-pi, pi, by = pi/2),
    labels = expression(-pi, -pi/2, 0, pi/2, pi))

# Plot track coloured by estimated states
fit_3state$plot_ts("x", "y") +
  geom_point(size = 0.5) +
  coord_equal()



### Assign behavioral state estimates ###

# Estimate posterior probs of state estimates
state_probs <- fit_3state$state_probs()
# state_est <- fit_2state$viterbi()

# Add estimates to data
dat4 <- dat2 |> 
  # drop_na(step, angle) |> 
  cbind(as.data.frame(state_probs)) |> 
  mutate(states = fit_3state$viterbi() |> 
    recode_values(1 ~ "Encamped",
                  2 ~ "ARS",
                  3 ~ "Transit"),
         state_est = case_when(state1 > 0.5 ~ 'Encamped',
                               state2 > 0.5 ~ 'ARS',
                               state3 > 0.5 ~ 'Transit',
                               TRUE ~ NA)) |> 
  mutate(across(states:state_est, \(x) factor(x, levels = c('Encamped','ARS','Transit'))))


# Plot all tracks and states
ggplot(dat4) +
  geom_path(aes(x, y, group = id), color = "grey60") +
  geom_point(aes(x, y, color = state_est), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

# Plot only ARS locs
ggplot(dat4 |> 
         filter(state_est == "Encamped")) +
  geom_point(aes(x, y, color = factor(id)), size = 0.25, alpha = 0.6) +
  scale_color_manual("ID", values = col.pal) +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

# Plot states separately
ggplot(dat4) +
  geom_point(aes(x, y, color = factor(id)), size = 0.25, alpha = 0.6) +
  scale_color_manual("ID", values = col.pal) +
  theme_bw(base_size = 14) +
  facet_grid2(state_est ~ region, scales = "free", independent = TRUE)

# Plot ID 5605
ggplot(dat4 |> 
         filter(id == 5605)) +
  geom_path(aes(x, y, color = state_est, group = id), size = 0.25, alpha = 0.6) +
  geom_point(aes(x, y, color = state_est), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14)





###################################
### Fit 3-state model w/ covars ###
###################################

form_hid <- ~ s(hr, k = 4, bs = "cc") #+ s(yday, k = 4, bs = "cc")
# form_hid <- ~ momentuHMM:::cosinorCos(hr, period = 24) +
#   momentuHMM:::cosinorSin(hr, period = 24) +
#   momentuHMM:::cosinorCos(yday, period = 365.25) +
#   momentuHMM:::cosinorSin(yday, period = 365.25)
hid3 <- MarkovChain$new(data = dat2, #|> 
                          # drop_na(step, angle),
                        n_states = 3,
                        formula = form_hid)

# Use values from simple 3-state model as inits
fit_3state$par()$obspar


# Initial observation parameters
par0 <- list(step = list(mean = c(0.08, 0.38, 1.38),
                         sd = c(0.08, 0.25, 0.75),
                         z = c(0.001, 0, 0)),  #step length params
             angle = list(mu = c(0, 0, 0),
                          rho = c(0.37, 0.66, 0.73)))  #turning angle params

form_obs <- list(step = list(mean = ~ region),
                 angle = list(rho = ~ region))
obs3 <- Observation$new(data = dat2, #|> 
                          # drop_na(step, angle),
                        dists = dists,
                        par = par0,
                        formulas = form_obs)
fixpar <- list(obs = c("step.z.state2.(Intercept)" = NA,
                       "step.z.state3.(Intercept)" = NA))  #need this since State 2 can't (computationally) have prob of exactly 0 for zero-mass

### Create model object
fit_3state_covars <- HMM$new(obs = obs3, hid = hid3, fixpar = fixpar)




### Fit HMM ###

# Set the number of threads
# TMB::openmp(n = 4)

tic()
fit_3state_covars$fit(silent = FALSE)
toc()  #took 1.5 hrs w/ spline

fit_3state_covars

# Check estimated stationary state distrib
fit_3state_covars$hid()$delta()
# State 1 = 0.36; State 2 = 0.48; State 3 = 0.15

# Check regression coeffs on pars
fit_3state_covars$coeff_fe()


# Viz effect of covars
data_plot <- dat2 #|> 
  # drop_na(step, angle)
data_plot$state <- factor(paste0("State ", fit_3state_covars$viterbi()))

fit_3state_covars$plot("obspar", "region", i = "step.mean", covs = data.frame(hr = 12)) #+
  # geom_point(aes(x = region, y = step, fill = state, col = state),
  #            data = data_plot, alpha = 0.3)
fit_3state_covars$plot("obspar", "region", i = "angle.rho", covs = data.frame(hr = 12)) #+
  # geom_point(aes(x = region, y = angle, fill = state, col = state),
  #            data = data_plot, alpha = 0.3)

# Plot transition probabilities as functions of 'hour'
fit_3state_covars$plot("tpm", var = "hr", n_grid = 24, covs = data.frame(region = "KAZA TFCA"))
fit_3state_covars$plot("delta", var = "hr", n_grid = 24, covs = data.frame(region = "KAZA TFCA"))

# Plot transition probabilities as functions of 'yday'
# fit_3state_covars$plot("tpm", var = "yday", n_grid = 366, covs = data.frame(hr = 12))
# fit_3state_covars$plot("delta", var = "yday", n_grid = 366, covs = data.frame(hr = 12))



# Plot state-dependent distributions of steps and angles
fit_3state_covars$plot_dist("step") +
  coord_cartesian(ylim = c(0, 3)) +
  labs(x = "Step Length (km)") +
  theme_bw(base_size = 16) +
  theme(legend.position = c(0.85, 0.8))

fit_3state_covars$plot_dist("angle") +
  theme_bw(base_size = 16) +
  theme(legend.position = "none") +
  labs(x = "Angle (rad)") +
  scale_x_continuous(breaks = seq(-pi, pi, by = pi/2),
    labels = expression(-pi, -pi/2, 0, pi/2, pi))

# Plot track coloured by estimated states
fit_3state_covars$plot_ts("x", "y", ) +
  geom_point(size = 0.5) +
  coord_equal()



### Assign behavioral state estimates ###

# Estimate posterior probs of state estimates
state_probs <- fit_3state_covars$state_probs()
# state_est <- fit_2state$viterbi()

# Add estimates to data
dat5 <- dat2 |> 
  # drop_na(step, angle) |> 
  cbind(as.data.frame(state_probs)) |> 
  mutate(states = fit_3state_covars$viterbi(),
         state_est = case_when(state1 > 0.5 ~ 'Encamped',
                               state2 > 0.5 ~ 'ARS',
                               state3 > 0.5 ~ 'Transit',
                               TRUE ~ NA)) |> 
  mutate(across(states:state_est, \(x) factor(x, levels = c('Encamped','ARS','Transit'))))


# Plot all tracks and states
ggplot(dat5) +
  geom_path(aes(x, y, group = id), color = "grey60") +
  geom_point(aes(x, y, color = state_est), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

# Plot only Encamped locs
ggplot(dat5 |> 
         filter(state_est == "Encamped")) +
  geom_point(aes(x, y, color = factor(id)), size = 0.25, alpha = 0.6) +
  scale_color_manual("ID", values = col.pal) +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

# Plot ID 5605
ggplot(dat5 |> 
         filter(id == 5605)) +
  geom_path(aes(x, y, color = state_est, group = id), size = 0.25, alpha = 0.6) +
  geom_point(aes(x, y, color = state_est), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14)






####################################################
### Fit 3-state model w/ covars (cosinor for hr) ###
####################################################

# form_hid <- ~ s(hr, k = 4, bs = "cc") #+ s(yday, k = 4, bs = "cc")
form_hid <- ~ momentuHMM:::cosinorCos(hr, period = 24) +
  momentuHMM:::cosinorSin(hr, period = 24) #+
  # momentuHMM:::cosinorCos(yday, period = 365.25) +
  # momentuHMM:::cosinorSin(yday, period = 365.25)
hid4 <- MarkovChain$new(data = dat2, #|> 
                          # drop_na(step, angle),
                        n_states = 3,
                        formula = form_hid)

# Use values from simple 3-state model as inits
fit_3state$par()$obspar


# Initial observation parameters
par0 <- list(step = list(mean = c(0.08, 0.38, 1.38),
                         sd = c(0.08, 0.25, 0.75),
                         z = c(0.001, 0, 0)),  #step length params
             angle = list(mu = c(0, 0, 0),
                          rho = c(0.37, 0.66, 0.73)))  #turning angle params

form_obs <- list(step = list(mean = ~ region),
                 angle = list(rho = ~ region))
obs4 <- Observation$new(data = dat2, #|> 
                          # drop_na(step, angle),
                        dists = dists,
                        par = par0,
                        formulas = form_obs)
fixpar <- list(obs = c("step.z.state2.(Intercept)" = NA,
                       "step.z.state3.(Intercept)" = NA))  #need this since State 2 can't (computationally) have prob of exactly 0 for zero-mass

### Create model object
fit_3state_covars2 <- HMM$new(obs = obs4, hid = hid4, fixpar = fixpar)




### Fit HMM ###

# Set the number of threads
# TMB::openmp(n = 4)

tic()
fit_3state_covars2$fit(silent = FALSE)
toc()  #took 2.5 min using cosinor

fit_3state_covars2

# Check estimated stationary state distrib
fit_3state_covars2$hid()$delta()
# State 1 = 0.36; State 2 = 0.48; State 3 = 0.15

# Check regression coeffs on pars
fit_3state_covars2$coeff_fe()


# Viz effect of covars
data_plot <- dat2 #|> 
  # drop_na(step, angle)
data_plot$state <- factor(paste0("State ", fit_3state_covars2$viterbi()))

fit_3state_covars2$plot("obspar", "region", i = "step.mean", covs = data.frame(hr = 12)) #+
  # geom_point(aes(x = region, y = step, fill = state, col = state),
  #            data = data_plot, alpha = 0.3)
fit_3state_covars2$plot("obspar", "region", i = "angle.rho", covs = data.frame(hr = 12)) #+
  # geom_point(aes(x = region, y = angle, fill = state, col = state),
  #            data = data_plot, alpha = 0.3)

# Plot transition probabilities as functions of 'hour'
fit_3state_covars2$plot("tpm", var = "hr", n_grid = 24, covs = data.frame(region = "KAZA TFCA"))
fit_3state_covars2$plot("delta", var = "hr", n_grid = 24, covs = data.frame(region = "KAZA TFCA"))

# Plot transition probabilities as functions of 'yday'
# fit_3state_covars$plot("tpm", var = "yday", n_grid = 366, covs = data.frame(hr = 12))
# fit_3state_covars$plot("delta", var = "yday", n_grid = 366, covs = data.frame(hr = 12))



# Plot state-dependent distributions of steps and angles
fit_3state_covars2$plot_dist("step") +
  coord_cartesian(ylim = c(0, 3)) +
  labs(x = "Step Length (km)") +
  theme_bw(base_size = 16) +
  theme(legend.position = c(0.85, 0.8))

fit_3state_covars2$plot_dist("angle") +
  theme_bw(base_size = 16) +
  theme(legend.position = "none") +
  labs(x = "Angle (rad)") +
  scale_x_continuous(breaks = seq(-pi, pi, by = pi/2),
    labels = expression(-pi, -pi/2, 0, pi/2, pi))

# Plot track coloured by estimated states
fit_3state_covars2$plot_ts("x", "y", ) +
  geom_point(size = 0.5) +
  coord_equal()



### Assign behavioral state estimates ###

# Estimate posterior probs of state estimates
state_probs <- fit_3state_covars2$state_probs()
# state_est <- fit_2state$viterbi()

# Add estimates to data
dat6 <- dat2 |> 
  # drop_na(step, angle) |> 
  cbind(as.data.frame(state_probs)) |> 
  mutate(states = fit_3state_covars2$viterbi(),
         state_est = case_when(state1 > 0.5 ~ 'Encamped',
                               state2 > 0.5 ~ 'ARS',
                               state3 > 0.5 ~ 'Transit',
                               TRUE ~ NA)) |> 
  mutate(across(states:state_est, \(x) factor(x, levels = c('Encamped','ARS','Transit'))))


# Plot all tracks and states
ggplot(dat6) +
  geom_path(aes(x, y, group = id), color = "grey60") +
  geom_point(aes(x, y, color = state_est), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

# Plot only Encamped locs
ggplot(dat6 |> 
         filter(state_est == "Encamped")) +
  geom_point(aes(x, y, color = factor(id)), size = 0.25, alpha = 0.6) +
  scale_color_manual("ID", values = col.pal) +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

# Plot ID 5605
ggplot(dat6 |> 
         filter(id == 5605)) +
  geom_path(aes(x, y, color = state_est, group = id), size = 0.25, alpha = 0.6) +
  geom_point(aes(x, y, color = state_est), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14)






###################################
### Fit 3-state model w/ covars ###
###################################

# form_hid <- ~ s(hr, k = 4, bs = "cc") #+ s(yday, k = 4, bs = "cc")
form_hid <- ~ momentuHMM:::cosinorCos(hr, period = 24) +
  momentuHMM:::cosinorSin(hr, period = 24) +
  # momentuHMM:::cosinorCos(yday, period = 365.25) +
  # momentuHMM:::cosinorSin(yday, period = 365.25)
  ndvi + hfi + dist2water
hid5 <- MarkovChain$new(data = dat2, #|> 
                          # drop_na(step, angle),
                        n_states = 3,
                        formula = form_hid)

# Use values from simple 3-state model as inits
# fit_3state$par()$obspar


# Initial observation parameters
par0 <- list(step = list(mean = c(0.08, 0.38, 1.38),
                         sd = c(0.08, 0.25, 0.75),
                         z = c(0.001, 0, 0)),  #step length params
             angle = list(mu = c(0, 0, 0),
                          rho = c(0.37, 0.66, 0.73)))  #turning angle params

form_obs <- list(step = list(mean = ~ region),
                 angle = list(rho = ~ region))
obs5 <- Observation$new(data = dat2, #|> 
                          # drop_na(step, angle),
                        dists = dists,
                        par = par0,
                        formulas = form_obs)
fixpar <- list(obs = c("step.z.state2.(Intercept)" = NA,
                       "step.z.state3.(Intercept)" = NA))  #need this since State 2 can't (computationally) have prob of exactly 0 for zero-mass

### Create model object
fit_3state_covars3 <- HMM$new(obs = obs5, hid = hid5, fixpar = fixpar)




### Fit HMM ###

# Set the number of threads
# TMB::openmp(n = 4)

tic()
fit_3state_covars3$fit(silent = FALSE)
toc()  #took 4 min using cosinor

fit_3state_covars3

# Check estimated stationary state distrib
fit_3state_covars3$hid()$delta()
# State 1 = 0.45; State 2 = 0.46; State 3 = 0.09

# Check regression coeffs on pars
fit_3state_covars3$coeff_fe()


# Viz effect of covars
data_plot <- dat2 #|> 
  # drop_na(step, angle)
data_plot$state <- factor(paste0("State ", fit_3state_covars3$viterbi()))

fit_3state_covars3$plot("obspar", "region", i = "step.mean", covs = data.frame(hr = 12,
                                                                               ndvi = 0.5,
                                                                               hfi = 25,
                                                                               dist2water = 0)) #+
  # geom_point(aes(x = region, y = step, fill = state, col = state),
  #            data = data_plot, alpha = 0.3)
fit_3state_covars3$plot("obspar", "region", i = "angle.rho", covs = data.frame(hr = 12,
                                                                               ndvi = 0.5,
                                                                               hfi = 25,
                                                                               dist2water = 0)) #+
  # geom_point(aes(x = region, y = angle, fill = state, col = state),
  #            data = data_plot, alpha = 0.3)

# Plot transition probabilities as functions of 'hour'
fit_3state_covars3$plot("tpm", var = "hr", n_grid = 24, covs = data.frame(region = "KAZA TFCA",
                                                                          ndvi = 0.5,
                                                                          hfi = 25,
                                                                          dist2water = 0))
fit_3state_covars3$plot("delta", var = "hr", n_grid = 24, covs = data.frame(region = "KAZA TFCA",
                                                                            ndvi = 0.5,
                                                                            hfi = 25,
                                                                            dist2water = 0))

# Plot transition probabilities as functions of 'NDVI'
fit_3state_covars3$plot("tpm", var = "ndvi", n_grid = 197, covs = data.frame(region = "KAZA TFCA",
                                                                            hr = 12,
                                                                            hfi = 25,
                                                                            dist2water = 0))
fit_3state_covars3$plot("delta", var = "ndvi", n_grid = 197, covs = data.frame(region = "KAZA TFCA",
                                                                            hr = 12,
                                                                            hfi = 25,
                                                                            dist2water = 0))

# Plot transition probabilities as functions of 'HFI'
fit_3state_covars3$plot("tpm", var = "hfi", n_grid = 14631, covs = data.frame(region = "KAZA TFCA",
                                                                            hr = 12,
                                                                            ndvi = 0.5,
                                                                            dist2water = 0))
fit_3state_covars3$plot("delta", var = "hfi", n_grid = 14631, covs = data.frame(region = "KAZA TFCA",
                                                                            hr = 12,
                                                                            ndvi = 0.5,
                                                                            dist2water = 0))

# Plot transition probabilities as functions of 'Dist2Water'
fit_3state_covars3$plot("tpm", var = "dist2water", n_grid = 186220, covs = data.frame(region = "KAZA TFCA",
                                                                            hr = 12,
                                                                            ndvi = 0.5,
                                                                            hfi = 25))
fit_3state_covars3$plot("delta", var = "dist2water", n_grid = 186220, covs = data.frame(region = "KAZA TFCA",
                                                                            hr = 12,
                                                                            ndvi = 0.5,
                                                                            hfi = 25))



# Plot state-dependent distributions of steps and angles
fit_3state_covars3$plot_dist("step") +
  coord_cartesian(ylim = c(0, 3)) +
  labs(x = "Step Length (km)") +
  theme_bw(base_size = 16) +
  theme(legend.position = c(0.85, 0.8))

fit_3state_covars3$plot_dist("angle") +
  theme_bw(base_size = 16) +
  theme(legend.position = "none") +
  labs(x = "Angle (rad)") +
  scale_x_continuous(breaks = seq(-pi, pi, by = pi/2),
    labels = expression(-pi, -pi/2, 0, pi/2, pi))

# Plot track coloured by estimated states
fit_3state_covars3$plot_ts("x", "y", ) +
  geom_point(size = 0.5) +
  coord_equal()



### Assign behavioral state estimates ###

# Estimate posterior probs of state estimates
state_probs <- fit_3state_covars3$state_probs()
# state_est <- fit_2state$viterbi()

# Add estimates to data
dat7 <- dat2 |> 
  # drop_na(step, angle) |> 
  # cbind(as.data.frame(state_probs)) |> 
  mutate(states = fit_3state_covars3$viterbi()#,
        #  state_est = case_when(state1 > 0.5 ~ 'Encamped',
        #                        state2 > 0.5 ~ 'ARS',
        #                        state3 > 0.5 ~ 'Transit',
        #                        TRUE ~ NA)
                              ) #|> 
  # mutate(across(states:state_est, \(x) factor(x, levels = c('Encamped','ARS','Transit'))))


# Plot all tracks and states
ggplot(dat7) +
  geom_path(aes(x, y, group = id), color = "grey60") +
  geom_point(aes(x, y, color = factor(states)), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

# Plot only Encamped locs
ggplot(dat7 |> 
         filter(state_est == "Encamped")) +
  geom_point(aes(x, y, color = factor(id)), size = 0.25, alpha = 0.6) +
  scale_color_manual("ID", values = col.pal) +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

# Plot ID 5605
ggplot(dat7 |> 
         filter(id == 5605)) +
  geom_path(aes(x, y, color = factor(states), group = id), size = 0.25, alpha = 0.6) +
  geom_point(aes(x, y, color = factor(states)), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14)








###############################################
### Plot tracks related to spatial features ###
###############################################

library(sf)
library(terra)

### GL TFCA

# Load spatial layers
gltfca_bound <- st_read("data_raw/spatial_layers/GL_TFCA/PAandTFCABoundaries/gltfca_boundary.shp")
plot(gltfca_bound)

gl_fence <- st_read("data_raw/spatial_layers/GL_TFCA/Barriers/GLTFCA_Fence/gltp_lnpCommunityBarrierFenceLine.shp")
plot(gl_fence$geometry)

moz_rds <- st_read("data_raw/spatial_layers/GL_TFCA/Barriers/Mozambique Roads/Mozambique_Roads.shp")
plot(moz_rds$geometry)

gl_hydro <- st_read("data_raw/spatial_layers/GL_TFCA/Hydrology/Hydrology/gltp_hydrologyAlign.shp")
plot(gl_hydro$geometry)

gl_rivers <- st_read("data_raw/spatial_layers/GL_TFCA/Hydrology/Rivers/gltp_riversAlign.shp")
plot(gl_rivers$geometry)

# gl_pan <- st_read("data_raw/spatial_layers/GL_TFCA/Hydrology/Pans/gltfca_poiBio_pans.shp")
# plot(gl_pan$geometry)

moz_settle <- st_read("data_raw/spatial_layers/GL_TFCA/Mozambique Settlements/MOZ_Settlements.shp")
plot(moz_settle)


gl_tracks <- dat6 |> 
  filter(region == 'GL TFCA')

# All states
ggplot() +
  geom_sf(data = gltfca_bound) +
  geom_sf(data = gl_hydro, color = "lightblue", fill = "lightblue") +
  geom_sf(data = moz_rds, linewidth = 1.5 / moz_rds$RDLNTYPE) +
  geom_sf(data = moz_settle, size = 1, alpha = 0.5) +
  geom_path(data = gl_tracks, aes(lon, lat, group = id), color = "grey60") +
  geom_point(data = gl_tracks, aes(lon, lat, color = state_est), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank()) +
  coord_sf(xlim = range(gl_tracks$lon),
           ylim = range(gl_tracks$lat))

# Separated by state
ggplot() +
  geom_sf(data = gltfca_bound) +
  geom_sf(data = gl_hydro, color = "lightblue", fill = "lightblue") +
  # geom_sf(data = moz_rds, linewidth = (1.5 / moz_rds$RDLNTYPE)) +
  geom_sf(data = moz_settle, size = 1, alpha = 0.25) +
  # geom_path(data = gl_tracks, aes(lon, lat, group = id), color = "grey60") +
  geom_point(data = gl_tracks |> 
    filter(!is.na(state_est)), aes(lon, lat, color = state_est), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank()) +
  coord_sf(xlim = range(gl_tracks$lon),
           ylim = range(gl_tracks$lat)) +
  facet_wrap(~ state_est, nrow = 2)





### KAZA TFCA

# Load spatial layers
kztfca_bound <- st_read("data_raw/spatial_layers/KAZA_TFCA/PA & TFCA Boundaries/kaza_tfcaBoundary.shp")
plot(kztfca_bound$geometry)

kz_wda <- st_read("data_raw/spatial_layers/KAZA_TFCA/Wildlife Dispersal Areas/kztfca_WDAs_2017.shp")
plot(kz_wda$geometry)

kz_rivers_clip <- st_read("data_raw/spatial_layers/KAZA_TFCA/Hydrology/mapstudioSADC_riversClip.shp")
plot(kz_rivers_clip$geometry)

kz_water <- st_read("data_raw/spatial_layers/KAZA_TFCA/Hydrology/t4a_features_waterbodiesClip.shp")
plot(kz_water$geometry)

zam_settle <- st_read("data_raw/spatial_layers/KAZA_TFCA/Settlements/zambia_settlements.shp")
plot(zam_settle$geometry)


kz_tracks <- dat6 |> 
  filter(region == 'KAZA TFCA')

# All states
ggplot() +
  geom_sf(data = kztfca_bound) +
  geom_sf(data = kz_water, color = "lightblue", fill = "lightblue") +
  geom_sf(data = kz_rivers_clip, color = "lightblue", fill = "lightblue", linewidth = (1 / as.integer(kz_rivers_clip$PPF_CLASS))) +
  geom_sf(data = zam_settle, size = 1, alpha = 0.5) +
  geom_path(data = kz_tracks, aes(lon, lat, group = id), color = "grey60") +
  geom_point(data = kz_tracks, aes(lon, lat, color = state_est), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank()) +
  coord_sf(xlim = range(kz_tracks$lon),
           ylim = range(kz_tracks$lat))

# Separated by state
ggplot() +
  geom_sf(data = kztfca_bound) +
  geom_sf(data = kz_water, color = "lightblue", fill = "lightblue") +
  # geom_sf(data = kz_rivers_clip, color = "lightblue", fill = "lightblue", linewidth = (1 / as.integer(kz_rivers_clip$PPF_CLASS))) +
  geom_sf(data = zam_settle, size = 1, alpha = 0.5) +
  # geom_path(data = kz_tracks, aes(lon, lat, group = id), color = "grey60") +
  geom_point(data = kz_tracks |> 
    filter(!is.na(state_est)), aes(lon, lat, color = state_est), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank()) +
  coord_sf(xlim = range(kz_tracks$lon),
           ylim = range(kz_tracks$lat)) +
  facet_wrap(~ state_est, nrow = 2)
