
library(tidyverse)
# library(bayesmove)
# library(rnaturalearth)
# library(sf)
library(readxl)


#### Load data ####
files <- list.files("data_raw/Malawi", full.names = T)
boop <- files |> 
  map(~read_xlsx(.x, sheet = "SKY")) |> 
  list_rbind()

summary(boop)
glimpse(boop)

boop2 <- boop |> 
  mutate(date = as_datetime(`IM Time`),
         date2 = as_datetime(`Epoch Time`),
         diff = difftime(date, date2, units = "hours"))

summary(boop2$diff)
