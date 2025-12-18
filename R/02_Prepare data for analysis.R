
#################################
### Prepare data for analysis ###
#################################

library(tidyverse)
library(bayesmove)
library(rnaturalearth)
library(sf)

source("R/utils.R")


#### Load data ####

dat <- read_csv("data_processed/Cleaned tracks_all.csv") |> 
  arrange(id, date)  #make sure data is properly sorted




#### Inspect time steps of transmissions for making predictions ####

tmp <- dat |>
  split(~id) |>
  map(~mutate(.x,
              dt = difftime(c(date[-1], NA),
                            date,
                            units = "hours") |>
                as.numeric())
  ) |>
  bind_rows()


# Check bulls
ggplot(tmp |> 
         filter(sex == "M"), aes(date, dt)) +
  geom_point() +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")

ggplot(tmp |> 
         filter(sex == "M"), aes(date, dt)) +
  geom_point() +
  theme_bw() +
  facet_wrap(~id, scales = "free")
#dt is far from consistent; will need to use multiple imputation or regularize tracks (unless using continuous-time model)

tmp |> 
  filter(sex == "M") |> 
  pull(dt) |> 
  summary()
#1 hr is mean/median/mode



# Check cows
ggplot(tmp |> 
         filter(sex == "F"), aes(date, dt)) +
  geom_point() +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")

ggplot(tmp |> 
         filter(sex == "F"), aes(date, dt)) +
  geom_point() +
  theme_bw() +
  ylim(0, 24) +
  facet_wrap(~id, scales = "free_x")
#dt is far from consistent, even w/in first year where it's supposed to be 1 hr; will need to use multiple imputation or regularize tracks (unless using continuous-time model)

tmp |> 
  filter(sex == "F",
         date < "2018-06-01") |> 
  pull(dt) |> 
  summary()
#1 hr is mean/median/mode for first year of data

tmp |> 
  filter(sex == "F",
         date > "2018-06-01") |> 
  pull(dt) |> 
  summary()
#1 hr is mean/median/mode for first year of data




### Calc SL, TA, Disp ###
# Will require track regularization or multiple imputation to fit discrete-time HMM

# Convert coords from long/lat to UTM
dat2 <- dat |> 
  add_trans_coords(coords = c("lon","lat"), proj = 4326, new_proj = 32734)
#to reproject properly, F in Malawi will need to be in EPSG 32736

dat3 <- dat2 |> 
  prep_data(coord.names = c("x","y"), id = "id") |> 
  mutate(dt = dt / 3600,  #convert time step to hours
         step = step / 1000,  #convert from m to km
         Disp = sqrt(NSD) / 1000)  #create var of net displacement (in km)


# Filter out all obs > 1 hr (+/- 0.5 hr) for direct comparison
dat4 <- dat3 |> 
  filter(dt >= 0.5 & dt <= 1.5)




### Viz summary of metrics per dataset ###
dat4 |> 
  select(region, step, angle, Disp) |> 
  pivot_longer(cols = -region, names_to = "var", values_to = "value") |> 
  
ggplot() +
  geom_density(aes(value, color = region), linewidth = 0.75) +
  theme_bw(base_size = 16) +
  facet_wrap(~ var, scales = "free", ncol = 1)
