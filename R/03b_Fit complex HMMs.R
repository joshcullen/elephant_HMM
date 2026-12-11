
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
library(patchwork)
library(ggspatial)

source("R/utils.R")



###################
#### Load data ####
###################

dat <- read_csv("data_processed/Covar_tracks.csv")  #should be only males for now

dat2 <- dat |> 
  mutate(region = factor(region),
         id = factor(id),
         hr = hour(datetime),
         yday = yday(date),
         szn = case_when(month(date) %in% c(11:12,1:4) ~ "Wet",
                         month(date) %in% c(5:10) ~ "Dry"),
         szn = factor(szn, levels = c("Dry","Wet")),
         cos_hr = cos(2*pi*hr / 24),
         sin_hr = sin(2*pi*hr / 24))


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
gl_hydro <- st_read("data_raw/spatial_layers/GL_TFCA/Hydrology/Hydrology/gltp_hydrologyAlign.shp")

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




#####################################################
### Explore differences in covars between regions ###
#####################################################

## Distance-to-water
t.test(dist2water ~ region, data = dat, var.equal = F)
# *signif diff; only by 0.5°C higher for KAZA (on avg)

## Temperature
t.test(temperature ~ region, data = dat, var.equal = F)
# *signif diff; GL elephants are 2.2 km closer to water (on avg)

## NDVI
t.test(ndvi ~ region, data = dat, var.equal = F)
# *signif diff; NDVI only 0.05 higher in GL (on avg)

## HFI
t.test(hfi ~ region, data = dat, var.equal = F)
# *signif diff; HFI only 0.8 higher in KAZA (on avg)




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
                           step >= 0.5 & step < 1.5 ~ 'Exploratory',
                           step >= 1.5 ~ 'Transit',
                           TRUE ~ NA))

ggplot(dat2, aes(date, step)) +
  geom_path(aes(group = id, color = phase)) +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")

ggplot(dat2, aes(date, NSD)) +
  geom_path(aes(group = id, color = phase)) +
  theme_bw() +
  facet_wrap(~id, scales = "free", )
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



###################################
### Model 1: Simple 3-state HMM ###
###################################

### Prep HMM components ###

# Define distributions of movement metrics
dists <- list(step = "gamma2", angle = "wrpcauchy")

# Define tpm
hid <- MarkovChain$new(data = dat2, n_states = 3)

# Initial observation parameters
par0 <- list(step = list(mean = c(0.2, 1, 2.25), sd = c(0.15, 0.25, 0.75)),  #step length params
             angle = list(mu = c(0, 0, 0), rho = c(0.5, 0.8, 0.95)))  #turning angle params

# Define observation model
obs <- Observation$new(data = dat2, dists = dists, par = par0)

### Create model object
fit1 <- HMM$new(obs = obs, hid = hid)
fit1



### Fit HMM ###

# Set the number of threads
# TMB::openmp(n = 4)

tic()
fit1$fit(silent = FALSE)
toc()  #took 1.5 min

fit1





###################################################
### Model 2: 3-state HMM w/ basic set of covars ###
###################################################

### Prep HMM components ###

# Define distributions of movement metrics
# dists <- list(step = "gamma2", angle = "wrpcauchy")

# Formula for covars on tpm
form_hid <- ~ temperature + dist2water + ndvi + hfi

# Define tpm
hid_covars <- MarkovChain$new(data = dat2, n_states = 3, formula = form_hid)

# Initial observation parameters
# par0 <- list(step = list(mean = c(0.2, 1, 2.25), sd = c(0.15, 0.25, 0.75)),  #step length params
#              angle = list(mu = c(0, 0, 0), rho = c(0.5, 0.8, 0.8)))  #turning angle params

# Formula for covars on data stream params
form_obs <- list(step = list(mean = ~ region),
                 angle = list(rho = ~ region))

# Define observation model
obs_covars <- Observation$new(data = dat2, dists = dists, par = par0, formulas = form_obs)

### Create model object
fit2 <- HMM$new(obs = obs_covars, hid = hid_covars)
fit2



### Fit HMM ###

# Set the number of threads
# TMB::openmp(n = 1)

tic()
fit2$fit(silent = FALSE)
toc()  #took 4 min

fit2




################################################################
### Model 3: 3-state HMM w/ covars and effect of time-of-day ###
################################################################

# dat3 <- dat2 |> 
#   mutate(across(.cols = c(temperature, dist2water, hfi),
#                 .fns = ~{scale(.x) |>
#                     c()},
#                 .names = "{.col}_s"))

### Prep HMM components ###

# Define distributions of movement metrics
dists <- list(step = "gamma2", angle = "wrpcauchy")

# Formula for covars on tpm
form_hid2 <- ~ temperature + dist2water + ndvi + hfi + szn +
  dist2water:szn + ndvi:szn + hfi:szn

# Define tpm
hid_covars2 <- MarkovChain$new(data = dat2, n_states = 3, formula = form_hid2)

# Initial observation parameters
par0 <- list(step = list(mean = c(0.2, 1, 2.25), sd = c(0.15, 0.25, 0.75)),  #step length params
             angle = list(mu = c(0, 0, 0), rho = c(0.5, 0.8, 0.8)))  #turning angle params

# Formula for covars on data stream params
form_obs <- list(step = list(mean = ~ region),
                 angle = list(rho = ~ region))

# Define observation model
obs_covars <- Observation$new(data = dat2, dists = dists, par = par0, formulas = form_obs)

### Create model object
fit3 <- HMM$new(obs = obs_covars, hid = hid_covars2)
fit3



### Fit HMM ###

# Set the number of threads
# TMB::openmp(n = 1)

tic()
fit3$fit(silent = FALSE)
toc()  #took 5.5 min

fit3




################################################################
### Model 4: 3-state HMM w/ covars and effect of time-of-day ###
################################################################

### Prep HMM components ###

# Define distributions of movement metrics
dists <- list(step = "gamma2", angle = "wrpcauchy")

# Formula for covars on tpm
form_hid3 <- ~ cos_hr + sin_hr + dist2water + ndvi + hfi + szn +
  dist2water:szn + ndvi:szn + hfi:szn

# Define tpm
hid_covars3 <- MarkovChain$new(data = dat2, n_states = 3, formula = form_hid3)

# Initial observation parameters
par0 <- list(step = list(mean = c(0.2, 1, 2.25), sd = c(0.15, 0.25, 0.75)),  #step length params
             angle = list(mu = c(0, 0, 0), rho = c(0.5, 0.8, 0.8)))  #turning angle params

# Formula for covars on data stream params
form_obs2 <- list(step = list(mean = ~ region + temperature),
                 angle = list(rho = ~ region + temperature))

# Define observation model
obs_covars2 <- Observation$new(data = dat2, dists = dists, par = par0, formulas = form_obs2)

### Create model object
fit4 <- HMM$new(obs = obs_covars2, hid = hid_covars3)
fit4



### Fit HMM ###

# Set the number of threads
# TMB::openmp(n = 1)

tic()
fit4$fit(silent = FALSE)
toc()  #took 7 min

fit4


# Export model
# saveRDS(fit4, "data_processed/final_3state_hmm.rds")



###############################
### Perform model selection ###
###############################

### By AIC
aic_df <- data.frame(model = 1:4,
                     AIC_cond = map(list(fit1, fit2, fit3, fit4),
                                    ~{.x$AIC_conditional()}) |> 
                       unlist()
                     ) |> 
  mutate(delta_AIC_cond = AIC_cond - min(AIC_cond))
aic_df
## Model 4 far and away the best
## Next closest delta_AIC_cond = 3375


### By GOF

## Get pseudoresiduals per model (for step length since not possible for Wrapped Cauchy)
pr <- map(list(fit1, fit2, fit3, fit4),
          ~{.x$pseudores()})

# Viz qqplot and ACF per model
par(mfrow = c(2,2), ask = TRUE)

walk(pr,
    ~{
      qqnorm(.x$step); abline(0, 1, col = "red")
      acf(.x$step)
    })

par(mfrow = c(1,1), ask = FALSE)
#All look about the same, although Model 4 better captures lower tail


## Do posterior predictive checks
# gof <- function(data) {
#   s <- c(quantile(data$step, seq(0, 1, by = 0.25)),
#          autocor = cor(data$step[-1], data$step[-nrow(data)]))
# }
# tic()
# checks <- map(list(fit1, fit2, fit3, fit4),
#               ~{.x$check(check_fn = gof, silent = FALSE, nsims = 50)})
# toc()  #took 58 min

# Plot histograms of simulated statistics
# checks[[1]]$plot
# checks[[2]]$plot
# checks[[3]]$plot
# checks[[4]]$plot




###########################################
### Annotate tracks and inspect results ###
###########################################


# Check estimated stationary state distrib
fit4$hid()$delta()
# State 1 = 0.47; State 2 = 0.47; State 3 = 0.06


# Check regression coeffs on pars
fit4$coeff_fe()


## Define mean values for covars
covar_means <- dat2 |> 
  select(temperature, ndvi, dist2water, hfi) |> 
  colMeans() |> 
  t() |> 
  data.frame()


## Viz state-dependent distributions
v_states <- fit4$viterbi()  #Get state sequence for weighting curves

# Calculate the proportional weight of each state
n_states <- fit4$obs()$nstates()
state_weights <- sapply(1:n_states, function(s) {
  length(which(v_states == s)) / length(v_states)
})


# Generate marginal effects of Obs params per region
covs_df <- data.frame(
  temperature = covar_means$temperature,
  region = c("GL TFCA", "KAZA TFCA"), # Replace with your actual region names
  cos_hr = 0,
  sin_hr = 0,
  dist2water = covar_means$dist2water,
  ndvi = covar_means$ndvi,
  hfi = covar_means$hfi,
  szn = 'Dry'
)

obs_preds <- fit4$predict(what = "obspar", newdata = covs_df)


# Define the continuous grids for drawing smooth lines
step_grid <- seq(0, max(dat2$step, na.rm = TRUE), length.out = 1000)
angle_grid <- seq(-pi, pi, length.out = 1000)

# Build curves for state-dependent distributions per region
combined_cov_curves <- bind_rows(
  build_statedep_curves(row_idx = 1, var_name = "step", grid = step_grid, region_name = "GL TFCA"),
  build_statedep_curves(row_idx = 1, var_name = "angle", grid = angle_grid, region_name = "GL TFCA"),
  build_statedep_curves(row_idx = 2, var_name = "step", grid = step_grid, region_name = "KAZA TFCA"),
  build_statedep_curves(row_idx = 2, var_name = "angle", grid = angle_grid, region_name = "KAZA TFCA")
) |> 
  mutate(State = factor(State, levels = c('Encamped','Exploratory','Transit','Total Mixture')))

# 3. Plot!
ggplot() +
  # Background raw data histograms (Ensure tracking_long has the 'region' column!)
  geom_histogram(data = dat2 |> 
                   pivot_longer(cols = c(step, angle), names_to = "variable", values_to = "value") |> 
                   mutate(variable = ifelse(variable == 'step', 'Step Length (km)', 'Turning Angle (rad)')),
                 aes(x = value, y = after_stat(density)), 
                 binwidth = NULL, fill = "gray60", color = "white", alpha = 0.9) +
  
  # Custom mathematically predicted curves
  geom_line(data = combined_cov_curves, aes(x = x, y = y, color = State, linetype = State,
                                            linewidth = State)) +
  scale_color_manual(values = c(wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)], "black")) +
  
  # Grid layout
  ggh4x::facet_grid2(region ~ variable, scales = "free", independent = "all", switch = "x") + 
  
  # X-axis scales
  ggh4x::facetted_pos_scales(
    x = list(
      variable == "Step Length (km)" ~ scale_x_continuous(),
      variable == "Turning Angle (rad)" ~ scale_x_continuous(
        breaks = seq(-pi, pi, by = pi/2),
        labels = c("-\u03c0", "-\u03c0/2", "0", "\u03c0/2", "\u03c0")
      )
    )
  ) +
  
  # Styling
  # scale_color_manual(values = c(
  #   "Encamped" = "#1b9e77", 
  #   "Exploratory" = "#d95f02", 
  #   "Transit" = "#7570b3", 
  #   "Total Mixture" = "black"
  # )) +
  scale_linetype_manual(values = c(
    "Encamped" = "solid", 
    "Exploratory" = "solid", 
    "Transit" = "solid", 
    "Total Mixture" = "dashed"
  )) +
  scale_linewidth_manual(values = c(
    "Encamped" = 1.1, 
    "Exploratory" = 1.1, 
    "Transit" = 1.1, 
    "Total Mixture" = 0.5  # Thinner line to de-emphasize
  )) +
  labs(x = NULL, y = "Density") +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "right",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    panel.grid = element_blank(),
    strip.placement = "outside" 
  )


ggsave("figures/State-dependent distribs.png", width = 10, height = 8, units = "in", dpi = 400)







# Plot transition probabilities as functions of 'Dist2Water'
dist2water_hr_p <- plot_hmm_effect(
  fit4,
  var = "dist2water",
  covs = list(
    region = "KAZA TFCA",
    temperature = covar_means$temperature,
    szn = c("Dry", "Wet"),
    ndvi = covar_means$ndvi,
    hfi = covar_means$hfi,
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
  scale_y_continuous(limits = c(0,1)) +
  facet_grid(szn ~ hour, labeller = labeller(.cols = label_both)) +
  scale_color_manual(values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  scale_fill_manual(values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  # scale_color_manual(values = met.brewer("Egypt", n = 3)) +
  # scale_fill_manual(values = met.brewer("Egypt", n = 3)) +
  # scale_color_brewer(palette = "Dark2") +
  # scale_fill_brewer(palette = "Dark2") +
  labs(x = "Dist to water (km)",
       y = "Stationary state probability"#,
       # title = "Region = KAZA; temp = 25°C, ndvi = 1; hfi = 0"
       ) +
  theme_bw(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        panel.grid = element_blank())


dist2water_p <- plot_hmm_effect(
  fit4,
  var = "dist2water",
  covs = list(
    region = "KAZA TFCA",
    temperature = covar_means$temperature,
    szn = c("Dry", "Wet"),
    ndvi = covar_means$ndvi,
    hfi = covar_means$hfi,
    # hour = c(2, 8, 14, 20)
    cos_hr = 0, #avg time (set to -1 for noon, 1 for midnight)
    sin_hr = 0  #avg time
  ),
  what = "delta",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit"),
  rug = TRUE
) +
  scale_y_continuous(limits = c(0,1)) +
  facet_grid(~ szn) +
  scale_color_manual(values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  scale_fill_manual(values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  labs(x = "Dist to water (km)",
       y = "Stationary state probability"
  ) +
  theme_bw(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        panel.grid = element_blank())

# Create composite
dist2water_p + dist2water_hr_p +
  plot_layout(nrow = 2, guides = "collect") +
  plot_annotation(tag_levels = 'A') &
  theme(legend.position = "right")

ggsave("figures/dist2water_marg.png", width = 10, height = 8, units = 'in', dpi = 400)


# plot_hmm_effect(
#   fit4,
#   var = "dist2water",
#   covs = list(
#     region = "KAZA TFCA",
#     temperature = covar_means$temperature,
#     szn = c("Dry", "Wet"),
#     ndvi = covar_means$ndvi,
#     hfi = covar_means$hfi,
#     cos_hr = 0, #avg time (set to -1 for noon, 1 for midnight)
#     sin_hr = 0  #avg time
#   ),
#   what = "tpm",
#   group = "szn",
#   n_post = 100,
#   state_names = c("Encamped", "Exploratory", "Transit")
# ) +
#   scale_color_brewer(palette = "Dark2") +
#   scale_fill_brewer(palette = "Dark2") +
#   labs(x = "Dist to water (km)",
#        y = "Transition probability") +
#   theme_bw(base_size = 16)





# Plot transition probabilities as functions of 'NDVI'
ndvi_hr_p <- plot_hmm_effect(
  fit4,
  var = "ndvi",
  covs = list(
    region = "KAZA TFCA",
    dist2water = covar_means$dist2water,
    szn = c("Dry", "Wet"),
    temperature = covar_means$temperature,
    hfi = covar_means$hfi,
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
  scale_y_continuous(limits = c(0,1)) +
  facet_grid(szn ~ hour, labeller = labeller(.cols = label_both)) +
  scale_color_manual(values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  scale_fill_manual(values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  labs(x = "NDVI",
       y = "Stationary state probability") +
  theme_bw(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        panel.grid = element_blank())


ndvi_p <- plot_hmm_effect(
  fit4,
  var = "ndvi",
  covs = list(
    region = "KAZA TFCA",
    dist2water = covar_means$dist2water,
    szn = c("Dry", "Wet"),
    temperature = covar_means$temperature,
    hfi = covar_means$hfi,
    cos_hr = 0,
    sin_hr = 0
  ),
  what = "delta",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit"),
  rug = TRUE
) +
  scale_y_continuous(limits = c(0,1)) +
  facet_grid(~ szn) +
  scale_color_manual(values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  scale_fill_manual(values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  labs(x = "NDVI",
       y = "Stationary state probability"
  ) +
  theme_bw(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        panel.grid = element_blank())

# Create composite
ndvi_p + ndvi_hr_p +
  plot_layout(nrow = 2, guides = "collect") +
  plot_annotation(tag_levels = 'A') &
  theme(legend.position = "right")

ggsave("figures/ndvi_marg.png", width = 10, height = 8, units = 'in', dpi = 400)


# plot_hmm_effect(
#   fit4,
#   var = "ndvi",
#   covs = list(
#     region = "KAZA TFCA",
#     temperature = covar_means$temperature,
#     szn = c("Dry", "Wet"),
#     dist2water = covar_means$dist2water,
#     hfi = covar_means$hfi,
#     cos_hr = 0, #avg time (set to -1 for noon, 1 for midnight)
#     sin_hr = 0  #avg time
#   ),
#   what = "tpm",
#   group = "szn",
#   n_post = 100,
#   state_names = c("Encamped", "Exploratory", "Transit")
# ) +
#   scale_color_brewer(palette = "Dark2") +
#   scale_fill_brewer(palette = "Dark2") +
#   labs(x = "NDVI",
#        y = "Transition probability") +
#   theme_bw(base_size = 16)




# Plot transition probabilities as functions of 'time-of-day'
night_df <- data.frame(
  region = rep(c("KAZA", "GL"), each = 4),
  szn = rep(c("Wet", "Wet", "Dry", "Dry"), 2),
  xmin   = c(0, 19, 0, 18, 0, 18.5, 0, 17.25),
  xmax   = c(6, 24, 7, 24, 5, 24.0, 6.5, 24)
)

night_layer <- geom_rect(
  data = night_df,
  aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
  fill = "grey80",
  alpha = 0.5,
  inherit.aes = FALSE
)

time_plot <- plot_hmm_effect(
  model = fit4,
  var = "hr", # Tell the function to map out the 24-hour cycle
  covs = list(
    region = "KAZA TFCA",
    dist2water = covar_means$dist2water,
    temperature = covar_means$temperature,
    szn = c("Dry", "Wet"),
    ndvi = covar_means$ndvi,
    hfi = covar_means$hfi
  ),
  what = "delta",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit"),
  rug = FALSE
) +
  # scale_y_continuous(limits = c(0,1)) +
  # gginnards::append_layers(night_layer, position = "bottom") +
  facet_grid(~ szn) +
  scale_color_manual(values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  scale_fill_manual(values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  scale_x_continuous(breaks = seq(0, 24, by = 4)) + # Optional: clean up the time axis
  labs(x = "Time of Day (Hour)",
       y = "Stationary state probability") +
  theme_bw(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        panel.grid = element_blank())

time_plot$layers <- c(night_layer, time_plot$layers)
time_plot

ggsave("figures/Fig 4.png", width = 10, height = 5, units = 'in', dpi = 400)


# plot_hmm_effect(
#   model = fit4,
#   var = "hr", # Tell the function to map out the 24-hour cycle
#   covs = list(
#     region = "KAZA TFCA",
#     dist2water = covar_means$dist2water,
#     temperature = covar_means$temperature,
#     szn = c("Dry", "Wet"),
#     ndvi = covar_means$ndvi,
#     hfi = covar_means$hfi
#   ),
#   what = "tpm",
#   group = "szn",
#   n_post = 100,
#   state_names = c("Encamped", "Exploratory", "Transit"),
#   rug = TRUE
# ) +
#   scale_color_manual(values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
#   scale_fill_manual(values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
#   scale_x_continuous(breaks = seq(0, 24, by = 4)) + # Optional: clean up the time axis
#   labs(x = "Time of Day (Hour)",
#        y = "Stationary state probability",
#        title = "Daily Activity Budget") +
#   theme_bw(base_size = 14)




# Plot transition probabilities as functions of 'HFI'
hfi_hr_p <- plot_hmm_effect(
  fit4,
  var = "hfi",
  covs = list(
    region = "KAZA TFCA",
    dist2water = covar_means$dist2water,
    szn = c("Dry", "Wet"),
    temperature = covar_means$temperature,
    ndvi = covar_means$ndvi,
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
  scale_y_continuous(limits = c(0,1)) +
  facet_grid(szn ~ hour, labeller = labeller(.cols = label_both)) +
  scale_color_manual(values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  scale_fill_manual(values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  labs(x = "HFI",
       y = "Stationary state probability") +
  theme_bw(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        panel.grid = element_blank())


hfi_p <- plot_hmm_effect(
  fit4,
  var = "hfi",
  covs = list(
    region = "KAZA TFCA",
    dist2water = covar_means$dist2water,
    szn = c("Dry", "Wet"),
    temperature = covar_means$temperature,
    ndvi = covar_means$ndvi,
    cos_hr = 0,
    sin_hr = 0
  ),
  what = "delta",
  group = "szn",
  n_post = 100,
  state_names = c("Encamped", "Exploratory", "Transit"),
  rug = TRUE
) +
  scale_y_continuous(limits = c(0,1)) +
  facet_grid(~ szn) +
  scale_color_manual(values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  scale_fill_manual(values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  labs(x = "HFI",
       y = "Stationary state probability") +
  theme_bw(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        panel.grid = element_blank())

# Create composite
hfi_p + hfi_hr_p +
  plot_layout(nrow = 2, guides = "collect") +
  plot_annotation(tag_levels = 'A') &
  theme(legend.position = "right")

ggsave("figures/hfi_marg.png", width = 10, height = 8, units = 'in', dpi = 400)


# plot_hmm_effect(
#   fit4,
#   var = "hfi",
#   covs = list(
#     region = "KAZA TFCA",
#     dist2water = covar_means$dist2water,
#     szn = c("Dry", "Wet"),
#     temperature = covar_means$temperature,
#     ndvi = covar_means$ndvi,
#     cos_hr = 0,
#     sin_hr = 0
#   ),
#   what = "tpm",
#   group = "szn",
#   n_post = 100,
#   state_names = c("Encamped", "Exploratory", "Transit")
# ) +
#   scale_color_brewer(palette = "Dark2") +
#   scale_fill_brewer(palette = "Dark2") +
#   labs(x = "HFI",
#        y = "Transition probability") +
#   theme_bw(base_size = 16)





# Run the function to visualize the effect of temperature
temp_step_p <- plot_obs_marginals(
  hmm_model = fit4, 
  data = dat2, 
  var = "temperature",       # The variable mapping to the X-axis
  target_par = "step.mean",  # The observation parameter to extract
  group = "region",          # What to facet by
  state_names = c("Encamped", "Exploratory", "Transit"), # Optional naming
  covs = list(
    region = c("GL TFCA", "KAZA TFCA"), # Pass both regions so cross_join creates panels for them
    dist2water = covar_means$dist2water,
    szn = "Dry",
    ndvi = covar_means$ndvi,
    hfi = covar_means$hfi,
    cos_hr = 0,
    sin_hr = 0
  )
) +
  scale_color_manual("State", values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  scale_fill_manual("State", values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  labs(x = "Temperature (°C)",
       y = "Est. mean step length") +
  theme_bw(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        panel.grid = element_blank())


temp_angle_p <- plot_obs_marginals(
  hmm_model = fit4, 
  data = dat2, 
  var = "temperature",       # The variable mapping to the X-axis
  target_par = "angle.rho",  # The observation parameter to extract
  group = "region",          # What to facet by
  state_names = c("Encamped", "Exploratory", "Transit"), # Optional naming
  covs = list(
    region = c("GL TFCA", "KAZA TFCA"), # Pass both regions so cross_join creates panels for them
    dist2water = covar_means$dist2water,
    szn = "Dry",
    ndvi = covar_means$ndvi,
    hfi = covar_means$hfi,
    cos_hr = 0,
    sin_hr = 0
  )
) +
  scale_color_manual("State", values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  scale_fill_manual("State", values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  labs(x = "Temperature (°C)",
       y = "Est. conc. turning angle") +
  theme_bw(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        panel.grid = element_blank())

# Create composite
temp_step_p + temp_angle_p +
  plot_layout(nrow = 2, guides = "collect") +
  plot_annotation(tag_levels = 'A') &
  theme(legend.position = "right")

ggsave("figures/temp_marg.png", width = 10, height = 8, units = 'in', dpi = 400)





# Run the function to visualize the effect of region
reg_step_p <- plot_obs_marginals(
  hmm_model = fit4, 
  data = dat2, 
  var = "region",       # The variable mapping to the X-axis
  target_par = "step.mean",  # The observation parameter to extract
  # group = "region",          # What to facet by
  state_names = c("Encamped", "Exploratory", "Transit"), # Optional naming
  covs = list(
    dist2water = covar_means$dist2water,
    szn = "Dry",
    ndvi = covar_means$ndvi,
    hfi = covar_means$hfi,
    cos_hr = 0,
    sin_hr = 0,
    temperature = covar_means$temperature
  )
) +
  scale_color_manual("State", values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  scale_fill_manual("State", values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  labs(x = "Region",
       y = "Est. mean step length") +
  theme_bw(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        panel.grid = element_blank())


reg_angle_p <- plot_obs_marginals(
  hmm_model = fit4, 
  data = dat2, 
  var = "region",       # The variable mapping to the X-axis
  target_par = "angle.rho",  # The observation parameter to extract
  # group = "region",          # What to facet by
  state_names = c("Encamped", "Exploratory", "Transit"), # Optional naming
  covs = list(
    dist2water = covar_means$dist2water,
    szn = "Dry",
    ndvi = covar_means$ndvi,
    hfi = covar_means$hfi,
    cos_hr = 0,
    sin_hr = 0,
    temperature = covar_means$temperature
  )
) +
  scale_color_manual("State", values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  scale_fill_manual("State", values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  labs(x = "Region",
       y = "Est. conc. turning angle") +
  theme_bw(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = 'bold'),
        panel.grid = element_blank())

# Create composite
reg_step_p + reg_angle_p +
  plot_layout(nrow = 2, guides = "collect") +
  plot_annotation(tag_levels = 'A') &
  theme(legend.position = "right")

ggsave("figures/region_marg.png", width = 10, height = 8, units = 'in', dpi = 400)




### Assign behavioral state estimates ###

# Estimate posterior probs of state estimates
state_probs <- fit4$state_probs()
# state_est <- fit_2state$viterbi()

# Add estimates to data
dat3 <- dat2 |> 
  cbind(as.data.frame(state_probs)) |> 
  mutate(states = fit4$viterbi(),
         state_est = case_when(state1 >= 0.5 ~ 'Encamped',
                               state2 >= 0.5 ~ 'Exploratory',
                               state3 >= 0.5 ~ 'Transit',
                               TRUE ~ NA)
  ) |> 
  mutate(across(state_est, \(x) factor(x, levels = c('Encamped','Exploratory','Transit'))))


# Plot all tracks and states
ggplot(dat3) +
  geom_path(aes(x, y, group = id), color = "grey60") +
  geom_point(aes(x, y, color = factor(state_est)), size = 0.25, alpha = 0.6) +
  scale_color_brewer("State", palette = "Set1") +
  theme_bw(base_size = 14) +
  facet_wrap(~ region, scales = "free")

# Plot only Encamped locs
tmp_encamped_gl3 <- dat3 |> 
  filter(state_est == "Encamped",
         region == 'GL TFCA')
tmp_encamped_kz3 <- dat3 |> 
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
dat3_5606 <- dat3 |> 
  filter(id == 5605)

sf_5606_pts <- dat3_5606 |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326)

sf_5606_traj <- sf_5606_pts |>
  summarise(do_union = FALSE) |>
  st_cast("LINESTRING")

bbox_5606 <- st_bbox(
  c(xmin = 31.75620, xmax = 33.12534, ymin = -24.21821, ymax = -23.28),
  crs = 4326
) |>
  st_as_sfc() |>
  st_transform(3857) |>
  st_bbox()

# kz_aoi <- st_bbox(c(xmin = 22.8, ymin = -19.1, xmax = 27, ymax = -14.9), crs = 4326) |> 
#   st_as_sfc()
tiles_5606 <- maptiles::get_tiles(x = bbox_5606, provider = "Esri.WorldImagery", zoom = 10)

za <- st_read("~/Downloads/zaf_admin_boundaries/zaf_admin0.geojson")


ggplot(dat3_5606) +
  # geom_spatraster(data = gl_eswr) +
  # scale_fill_distiller("ESWr", palette = "Blues", direction = 1) +
  geom_path(aes(lon, lat, color = factor(states), group = id), linewidth = 0.25, alpha = 0.6) +
  geom_point(aes(lon, lat, color = factor(states)), size = 0.25, alpha = 0.6) +
  scale_color_manual("State", values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  theme_bw(base_size = 14) +
  coord_sf(xlim = range(dat3_5606$lon),
           ylim = range(dat3_5606$lat))

ggplot(dat3_5606) +
  geom_spatraster(data = gl_eswr) +
  scale_fill_viridis_c("ESWr", option = "inferno", direction = 1) +
  geom_path(aes(lon, lat, color = factor(states), group = id), size = 0.25, alpha = 0.6) +
  geom_point(aes(lon, lat, color = factor(states)), size = 0.25, alpha = 0.6) +
  scale_color_manual("State", values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)]) +
  theme_bw(base_size = 14) +
  coord_sf(xlim = range(dat3_5606$lon),
           ylim = range(dat3_5606$lat))

ggplot(dat3_5606) +
  geom_spatraster(data = gl_eswr) +
  scale_fill_distiller("ESWr", palette = "Blues", direction = 1) +
  geom_path(aes(lon, lat, group = id), size = 0.25, alpha = 0.6) +
  theme_bw(base_size = 14) +
  coord_sf(xlim = range(dat3_5606$lon),
           ylim = range(dat3_5606$lat))

ggplot() +
  # geom_sf(data = af_bds_gl) +
  # geom_sf(data = gl_pa, color = 'black', linewidth = 1) +
  # geom_sf(data = gl_hydro, color = "lightblue", fill = "lightblue") +
  # annotation_map_tile(type = "osm", zoom = 10) +
  geom_spatraster_rgb(data = tiles_5606) +
  geom_sf(data = za, color = 'grey70', linewidth = 0.75, fill = NA) +
  geom_sf(data = gl_tfca, color = 'white', linewidth = 0.5, fill = NA) +
  # geom_path(aes(lon, lat, group = id), linewidth = 0.25, alpha = 0.6) +
  # geom_point(aes(lon, lat, color = factor(states)), size = 0.25, alpha = 0.6) +
  geom_sf(data = sf_5606_traj, linewidth = 0.25, alpha = 0.6) +
  geom_sf(data = sf_5606_pts, aes(color = factor(states)), size = 0.25, alpha = 0.6) +
  scale_color_manual("State", values = wesanderson::wes_palette("Zissou1", n = 5)[c(1,3,5)],
                     labels = c('Encamped','Exploratory','Transit')) +
  labs(x = NULL, y = NULL) +
  scale_x_continuous(breaks = c(32, 32.5, 33)) +
  scale_y_continuous(breaks = c(-24, -23.5)) +
  theme_bw(base_size = 14) +
  theme(legend.position = "top") +
  annotation_scale(line_width = 2, height = unit(0.25, "cm"), text_cex = 0.9, text_face = "bold",
                   location = "br", width_hint = 0.25, style = "ticks"#,
                   # text_col = "grey90", line_col = "grey90"
                   ) +
  guides(color = guide_legend(override.aes = list(size = 3))) +
  coord_sf(xlim = c(bbox_5606["xmin"], bbox_5606["xmax"]),
           ylim = c(bbox_5606["ymin"], bbox_5606["ymax"]),
           # expand = FALSE,
           crs = 3857)

ggsave("figures/Fig 3.png", width = 10, height = 8, units = "in", dpi = 400)


###############################
### Export annotated tracks ###
###############################

write_csv(dat3, "data_processed/annotated_tracks.csv")
