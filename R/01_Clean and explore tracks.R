
##############################
### Clean and explore data ###
##############################

library(tidyverse)
library(bayesmove)
library(rnaturalearth)
library(sf)
library(readxl)


#### Load data ####

mal_dat <- read_csv("data_raw/FemaleElephants_Malawi.csv")
gl_dat <- read_xlsx("data_raw/GL Bulls.xlsx")
kaza_dat <- read_csv("data_raw/KazaBulls_raw.csv")

# Explore data summaries
glimpse(mal_dat); glimpse(gl_dat); glimpse(kaza_dat)
summary(mal_dat); summary(gl_dat); summary(kaza_dat)  #doesn't appear to be any NAs
n_distinct(mal_dat$eleNameF); n_distinct(gl_dat$`Elephant Id`); n_distinct(kaza_dat$Ptt)
# 10 Malawi females; 5 GL bulls; 8 KAZA bulls


# Convert to proper datetime format
mal_dat <- mal_dat |> 
  mutate(date = as_date(date, format = "%m/%d/%Y"),
         dateTime = as_datetime(dateTime, format = "%m/%d/%Y %H:%M"))

gl_dat <- gl_dat |> 
  mutate(Date = as_date(Date))

kaza_dat <- kaza_dat |> 
  mutate(date = as_date(Date, format = "%m/%d/%Y %H:%M"),
         datetime = as_datetime(Date, format = "%m/%d/%Y %H:%M"))

# Inspect N per dataset
table(mal_dat$eleNameF); table(gl_dat$`Elephant Id`); table(kaza_dat$Ptt)
# all datasets have comparable number of records per ID, but slightly larger for GL bulls




#### Join datasets together ####

# Create common set of columns on which to bind DFs
mal_dat2 <- mal_dat |> 
  dplyr::select(eleNameF, dateTime, x_geo, y_geo) |> 
  rename(id = eleNameF,
         date = dateTime,
         lon = x_geo,
         lat = y_geo) |> 
  mutate(temp = NA,
         sex = "F",
         region = "Malawi")

gl_dat2 <- gl_dat |> 
  dplyr::select(`Elephant Id`, `Time Stamp`, Longitude, Latitude, Temperature) |> 
  rename(id = `Elephant Id`,
         date = `Time Stamp`,
         lon = Longitude,
         lat = Latitude,
         temp = Temperature) |> 
  mutate(temp = str_remove(temp, pattern = "(?<=^..).*$") |>  #remove all but first two chars
                     as.numeric(),
         sex = "M",
         region = "GL TFCA")

kaza_dat2 <- kaza_dat |> 
  dplyr::select(Ptt, datetime, Longitude, Latitude, Temperature) |> 
  rename(id = Ptt,
         date = datetime,
         lon = Longitude,
         lat = Latitude,
         temp = Temperature) |> 
  mutate(temp = str_remove(temp, pattern = "(?<=^..).*$") |>  #remove all but first two chars
                     as.numeric(),
         sex = "M",
         region = "KAZA TFCA")


# Bind all datasets
dat <- rbind(mal_dat2, gl_dat2, kaza_dat2)

# Determine full time period of data
range(dat$date)  #2017-2025






#### Visualize tracks to determine if any anomalies ####

# Let's add some land layers to give better context
africa <- ne_countries(scale = 10, continent = c("Africa"),
                      returnclass = "sf")

# Viz all tracks together
ggplot() +
  geom_sf(data = africa) +
  geom_path(data = dat, aes(lon, lat, group = id, color = id), linewidth = 0.25) +
  scale_color_viridis_d(guide = "none") +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  coord_sf(xlim = c(min(dat$lon) - 1, max(dat$lon) + 1),
           ylim = c(min(dat$lat) - 1, max(dat$lat) + 1))




# Let's use a Shiny app from {bayesmove} to explore a little further
dat |>
  rename(x = lon, y = lat) |>
  bayesmove::shiny_tracks(epsg = 4326)



#### Explore temperature data for males ####

# By datetime
kaza_dat2 |> 
#   mutate(Temperature = str_extract(Temperature, "[0-9]*")) |> #convert to integer
#   mutate(month = month(date),
#          Temperature = as.integer(Temperature)) |> 
  ggplot() +
  geom_point(aes(date, temp), alpha = 0.05) +
#   scale_color_viridis_c(option = "inferno") +
  labs(title = "KAZA") +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")

gl_dat2 |> 
#   mutate(Temperature = str_extract(Temperature, "[0-9]*")) |> #convert to integer
#   mutate(#month = month(Date),
#          Temperature = as.integer(Temperature)) |> 
  ggplot() +
  geom_point(aes(date, temp), alpha = 0.05) +
#   scale_color_viridis_c(option = "inferno") +
  labs(title = "GL") +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")


# By hour of day
kaza_dat2 |> 
#   mutate(Temperature = str_extract(Temperature, "[0-9]*")) |> #convert to integer
#   mutate(hour = hour(datetime),
#          Temperature = as.integer(Temperature)) |> 
  ggplot() +
  geom_point(aes(hour(date), temp, color = month(date)), alpha = 0.05) +
  scico::scale_color_scico(palette = "romaO") +
  labs(title = "KAZA") +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")

gl_dat2 |> 
#   mutate(Temperature = str_extract(Temperature, "[0-9]*")) |> #convert to integer
#   mutate(hour = hour(`Time Stamp`),
#          Temperature = as.integer(Temperature)) |> 
  ggplot() +
  geom_point(aes(hour(date), temp, color = month(date)), alpha = 0.05) +
  scico::scale_color_scico(palette = "romaO") +
  labs(title = "GL") +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")



#### Export cleaned data ####

write_csv(dat, "data_processed/Cleaned tracks_all.csv")
