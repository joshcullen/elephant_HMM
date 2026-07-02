
#############################################
### Fit HMM to estimate behavioral states ###
#############################################

library(tidyverse)
# library(bayesmove)
library(momentuHMM)
# library(furrr)
library(rnaturalearth)
library(sf)
library(tictoc)
library(MetBrewer)

source("R/utils.R")


#### Load data ####

dat <- read_csv("data_processed/Covar_tracks.csv")  #should be only males for now

dat2 <- dat |> 
  mutate(region = factor(region),
         id = factor(id),
         hr = hour(datetime),
         yday = yday(date))


# Generate color palette for tracks
set.seed(2026)
col.pal <- sapply(names(MetPalettes),
                  function(x) met.brewer(name = x, n = 4, type = "discrete")) |>
  as.vector() |>
  sample(size = n_distinct(dat2$id), replace = FALSE)

# Viz tracks (BEFORE filtering flagged gaps)
ggplot(dat2) +
  geom_path(aes(x, y, color = factor(id))) +
  scale_color_manual(values = col.pal, guide = "none") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")



### Process tracks ###

# Calc movement metrics
dat3 <- dat2 |> 
  select(id, burst_id, date, datetime, lon, lat, x, y, region, temperature, ndvi, hfi, dist2water, hr) |> 
  mutate(ID = paste(id, burst_id, sep = "_")) |> 
  group_by(ID) |> 
  filter_out(n() < 3) |> 
  mutate(disp = calc_disp(pick(x, y))) |> 
  ungroup() |> 
  arrange(ID, datetime) |> 
  data.frame() |>  #need to convert to data.frame, otherwise prep_data() fails
  # rename(ID = burst_id) |> 
  # dplyr::select(-c(step, angle)) |> 
  prepData(coordNames = c("x","y"), type = "UTM")

# Remove bouts that had 8+ hr gaps (even-numbered bouts) and keeps NA bouts
# dat2 <- dat |> 
#   filter(bout %% 2 != 0 | is.na(bout))

# Viz tracks (AFTER filtering flagged gaps)
ggplot(dat3) +
  geom_path(aes(x, y, color = factor(id))) +
  scale_color_manual(values = col.pal, guide = "none") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")






### Do exploratory analysis to determine initial values across states ###

## For 2 states

# ggplot(dat3, aes(date, Disp)) +  #displacement
#   geom_path(aes(group = ID)) +
#   theme_bw() +
#   facet_wrap(~ID, scales = "free")

ggplot(dat3, aes(date, step)) +  #step length
  geom_path(aes(group = id)) +
  theme_bw() +
  facet_wrap(~id, scales = "free")

ggplot(dat3, aes(date, angle)) +  #turning angle
  geom_path(aes(group = id)) +
  theme_bw() +
  facet_wrap(~id, scales = "free")



# Pre-define states to set "good" initial values
dat4 <- dat3 |>
  mutate(phase = case_when(step > 1 ~ 'Transit',
                           TRUE ~ 'ARS'))

ggplot(dat4, aes(date, step)) +
  geom_path(aes(group = id, color = phase)) +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")

ggplot(dat4, aes(date, disp)) +
  geom_path(aes(group = ID, color = phase)) +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")
#looks like it does a decent job


ggplot(dat4, aes(step, fill = phase)) +
  geom_histogram(alpha = 0.6) +
  theme_bw()

ggplot(dat4, aes(angle, fill = phase)) +
  geom_histogram(alpha = 0.6) +
  theme_bw()


dat4 |>
  group_by(phase) |>
  summarize(mean.step = mean(step, na.rm = T),
            sd.step = sd(step, na.rm = T))



### Fit 2-state HMM ###

# initial step distribution natural scale parameters
sum(dat4$step == 0)  #check if any SL equal to 0
stepPar0 <- c(0.3, 1.75, 0.25, 0.75) # (mu_1, mu_2, sd_1, sd_2)

# initial angle distribution natural scale parameters
anglePar0 <- c(0, 0, 0.8, 0.9) # (mean_1, mean_2, concentration_1, concentration_2)

# Define model params
Par0 <- list(step = stepPar0, angle = anglePar0)

# Remove 'phase' column to directly compare models by AIC
dat4 <- dat4 |>
  dplyr::select(-phase)



set.seed(2026)
tic()
fit_2states <- fitHMM(data = dat4, nbStates = 2, Par0 = Par0,
                      stateNames = c('ARS','Transit'),
                      dist = list(step = 'gamma', angle = 'wrpcauchy'),
                      estAngleMean = list(angle = TRUE),
                      retryFits = 0)
toc()  #took 74 sec on desktop


fit_2states

plot(fit_2states)
# plotSat(data = dat |> select(-c(x, y)) |> rename(x = lon, y = lat, ID = id),
#         zoom = 8)
plotStates(fit_2states)
plotPR(fit_2states, ncores = 20)  #plot of pseudo-residuals look pretty good besides SL ACF; looks like daily pattern
timeInStates(fit_2states, ncores = 20)

# Add state assignments to data
dat4 <- dat4 |> 
  mutate(state2 = viterbi(fit_2states),
         state2 = case_when(state2 == 1 ~ "ARS",
                            state2 == 2 ~ "Transit"))

ggplot(dat4) +
  geom_path(aes(x, y, color = state2, group = ID)) +
  scale_color_brewer(palette = "Dark2") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")



### Fit 2-state HMM w/ hr covar ###

# Define formula for tpm
formula1 <- ~ cosinor(hr, period = 24)

# initial parameters (obtained from nested model first model)
Par0_covar <- getPar0(model = fit_2states, formula = formula1)
# Par0_covar$beta[1,2] <- -100
# Par0_covar$beta[-1,2] <- 0
# beta.fixpar <- Par0_covar$beta
# beta.fixpar[,-2] <- NA


set.seed(2026)
tic()
fit_2states_hr <- fitHMM(data = dat2,
                         nbStates = 2,
                         Par0 = list(step = Par0_covar$Par$step,
                                     angle = Par0_covar$Par$angle),
                         beta0 = Par0_covar$beta,
                         formula = formula1,
                         # fixPar = list(beta = beta.fixpar),
                         stateNames = c('ARS','Transit'),
                         dist = list(step = 'gamma', angle = 'wrpcauchy'),
                         estAngleMean = list(angle = TRUE),
                         retryFits = 0)
toc()  #took 1 min

fit_2states_hr

plot(fit_2states_hr)
plotStationary(fit_2states_hr, plotCI = TRUE)
plotStates(fit_2states_hr)
plotPR(fit_2states_hr, ncores = 20)  #plot of pseudo-residuals look pretty good besides SL ACF
timeInStates(fit_2states_hr, ncores = 20)





### Fit 2-state HMM w/ hr and yday covars ###

# Define formula for tpm
formula2 <- ~ cosinor(hr, period = 24) + cosinor(yday, period = 365.25)

# initial parameters (obtained from nested model first model)
Par0_covar2 <- getPar0(model = fit_2states_hr, formula = formula2)


set.seed(2026)
tic()
fit_2states_t <- fitHMM(data = dat2,
                        nbStates = 2,
                        Par0 = Par0_covar2$Par,
                        beta0 = Par0_covar2$beta,
                        formula = formula2,
                        stateNames = c('ARS','Transit'),
                        dist = list(step = 'gamma', angle = 'wrpcauchy'),
                        estAngleMean = list(angle = TRUE),
                        retryFits = 0)
toc()  #took 1.25 min

fit_2states_t

plot(fit_2states_t)
plotStationary(fit_2states_t, plotCI = TRUE)
plotStates(fit_2states_t)
plotPR(fit_2states_t, ncores = 20)  #plot of pseudo-residuals look pretty good besides SL ACF
timeInStates(fit_2states_t, ncores = 20)





### Fit 3-state HMM ###

# Pre-define states to set "good" initial values
dat4 <- dat4 |>
  mutate(phase = case_when(between(step, left = 1, right = 3)  ~ 'Exploratory',
                           step > 3 ~ 'Transit',
                           TRUE ~ 'Encamped'))

ggplot(dat4, aes(date, step)) +
  geom_path(aes(group = ID, color = phase)) +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")

ggplot(dat4, aes(date, disp)) +
  geom_path(aes(group = ID, color = phase)) +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")
#looks like it does a decent job


ggplot(dat4, aes(step, fill = phase)) +
  geom_histogram(alpha = 0.6) +
  theme_bw()

ggplot(dat4, aes(angle, fill = phase)) +
  geom_histogram(alpha = 0.6) +
  theme_bw()


dat4 |>
  group_by(phase) |>
  summarize(mean.step = mean(step, na.rm = T),
            sd.step = sd(step, na.rm = T))

# initial step distribution natural scale parameters
sum(dat4$step == 0)  #check if any SL equal to 0
stepPar0 <- c(0.3, 1.5, 3.75, 0.25, 0.5, 0.75) # (mu_1, mu_2, mu_3, sd_1, sd_2, sd_3)

# initial angle distribution natural scale parameters
anglePar0 <- c(0, 0, 0, 0.5, 0.9, 0.9) # (mean_1, mean_2, mean_3, conc_1, conc_2, conc_3)


Par0 <- list(step = stepPar0, angle = anglePar0)

# Remove 'phase' column to directly compare models by AIC
dat4 <- dat4 |>
  dplyr::select(-phase)



set.seed(2026)
tic()
fit_3states <- fitHMM(data = dat4,
                      nbStates = 3,
                      Par0 = Par0,
                      stateNames = c('Enacmped','Exploratory','Transit'),
                      dist = list(step = 'gamma', angle = 'wrpcauchy'),
                      estAngleMean = list(angle = TRUE),
                      retryFits = 0)
toc()  #took 6.75 min


fit_3states

plot(fit_3states, plotTracks = F)
# plotSat(data = dat |> select(-c(x, y)) |> rename(x = lon, y = lat, ID = id),
#         zoom = 8)
plotStates(fit_3states)
plotPR(fit_3states, ncores = 20)  #plot of pseudo-residuals look pretty good besides SL ACF
timeInStates(fit_3states, ncores = 20)





### Fit 3-state HMM w/ hr covar ###

# Define formula for tpm
formula1 <- ~ cosinor(hr, period = 24)

# initial parameters (obtained from nested model first model)
Par0_covar <- getPar0(model = fit_3states, formula = formula1)


set.seed(2026)
tic()
fit_3states_hr <- fitHMM(data = dat2,
                         nbStates = 3,
                         Par0 = Par0_covar$Par,
                         beta0 = Par0_covar$beta,
                         formula = formula1,
                         stateNames = c('Encamped','Exploratory','Transit'),
                         dist = list(step = 'gamma', angle = 'wrpcauchy'),
                         estAngleMean = list(angle = TRUE),
                         retryFits = 0)
toc()  #took 6.75 min

fit_3states_hr

plot(fit_3states_hr)
plotStationary(fit_3states_hr, plotCI = TRUE)
plotStates(fit_3states_hr)
plotPR(fit_3states_hr, ncores = 20)  #plot of pseudo-residuals look pretty good besides SL ACF
timeInStates(fit_3states_hr, ncores = 20)





### Fit 3-state HMM w/ hr and yday covars ###

# Define formula for tpm
formula2 <- ~ cosinor(hr, period = 24) + cosinor(yday, period = 365.25)

# initial parameters (obtained from nested model first model)
Par0_covar2 <- getPar0(model = fit_3states_hr, formula = formula2)


set.seed(2026)
tic()
fit_3states_t <- fitHMM(data = dat2,
                        nbStates = 3,
                        Par0 = Par0_covar2$Par,
                        beta0 = Par0_covar2$beta,
                        formula = formula2,
                        stateNames = c('Encamped','Exploratory','Transit'),
                        dist = list(step = 'gamma', angle = 'wrpcauchy'),
                        estAngleMean = list(angle = TRUE),
                        retryFits = 0)
toc()  #took 11 min

fit_3states_t

plot(fit_3states_t)
plotStationary(fit_3states_t, plotCI = TRUE)
plotStates(fit_3states_t)
plotPR(fit_3states_t, ncores = 20)  #plot of pseudo-residuals look pretty good besides SL ACF
timeInStates(fit_3states_t, ncores = 20)



#---------------------

# Add state assignments to data
dat4 <- dat4 |> 
  mutate(state3 = viterbi(fit_3states),
         state3 = case_when(state3 == 1 ~ "Encamped",
                            state3 == 2 ~ "Exploratory",
                            state3 == 3 ~ "Transit"))

ggplot(dat4) +
  geom_path(aes(x, y, color = state3, group = ID)) +
  scale_color_brewer(palette = "Dark2") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

ggplot(dat4 |> 
         filter(state3 == "Encamped")) +
  geom_point(aes(x, y, color = factor(id)), size = 0.5, alpha = 0.6) +
  scale_color_manual(values = col.pal) +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")
