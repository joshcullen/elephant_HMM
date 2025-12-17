
#################################
### Prepare data for analysis ###
#################################

library(tidyverse)
library(bayesmove)
library(rnaturalearth)
library(sf)
library(momentuHMM)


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