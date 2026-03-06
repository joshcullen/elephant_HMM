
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


boop2 |> 
  group_by(`Tag ID`) |> 
  mutate(dt = c(NA, diff(date, units = "hours")),
         dt2 = c(NA, diff(date2, units = "hours"))) |> 
  summarize(min_temp = min(Temperature),
            max_temp = max(Temperature),
            mean_dt = mean(dt, na.rm = T),
            median_dt = median(dt, na.rm = T),
            mean_dt2 = mean(dt2, na.rm = T),
            median_dt2 = median(dt2, na.rm = T))
#temp ranges from 3 - 49°C (across all IDs); median dt and dt2 almost exactly 1



# Take a look at AWT sheets
foo <- files |> 
  map(~read_xlsx(.x, sheet = "AWT")) |> 
  list_rbind()

summary(foo)
glimpse(foo)

# Convert 'Temperature' to numeric and summarize (since all 0s at the top)
foo$Temperature |> 
  str_remove(pattern = "°C") |> 
  as.numeric() |> 
  summary()  #ranges from 0-51°C

foo |> 
  mutate(temp = as.numeric(str_remove(Temperature, pattern = "°C")),
         date = as_datetime(`Time Stamp`)) |> 
  group_by(Tag) |> 
  mutate(dt = c(NA, diff(date, units = "hours"))) |> 
  summarize(min_temp = min(temp),
            max_temp = max(temp),
            mean_dt = mean(dt, na.rm = T),
            median_dt = median(dt, na.rm = T))
#all tags have min temp of 0; mean/median dt is ~4 hours per elephant




# Viz tracks for each dataset and then show combined
tmp <- rbind(boop2 |> 
               filter(str_detect(`Tag ID`, "1226914")) |> 
               mutate(sat = "SKY") |> 
               rename(lon = Longitude,
                      lat = Latitude) |> 
               arrange(date2) |> 
               select(sat, date2, lon, lat) |> 
               rename(date = date2),
             foo |> 
               filter(str_detect(Tag, "1226914")) |> 
               mutate(sat = "AWT",
                      date = as_datetime(`Time Stamp`),
                      lon = as.numeric(str_remove(Longitude, "°")),
                      lat = as.numeric(str_remove(Latitude, "°"))) |> 
               arrange(date) |> 
               select(sat, date, lon, lat))


# Viz for ID 1226914
ggplot(tmp |> 
         filter(lon < 100 & lon > 20)) +
  geom_path(aes(lon, lat), linewidth = 0.25, alpha = 0.5) +
  geom_point(aes(lon, lat, color = date), size = 1, alpha = 0.6) +
  theme_bw() +
  facet_wrap(~ sat)

ggplot(tmp |> 
         filter(lon < 100 & lon > 20)) +
  geom_path(aes(lon, lat), linewidth = 0.25, alpha = 0.5) +
  geom_point(aes(lon, lat, color = date), size = 1, alpha = 0.6) +
  theme_bw() +
  lims(x = c(33.9, 34.15),
       y = c(-13.17, -13.02)) +
  facet_wrap(~ sat)


# Plot time series of coords by sat
tmp2 <- tmp |> 
  pivot_longer(cols = c(lon, lat), names_to = "coord", values_to = "value")

## lon
ggplot(tmp2) +
  geom_point(aes(date, value, color = sat), size = 1, alpha = 0.25) +
  theme_bw(base_size = 14) +
  facet_grid(coord ~ sat, scales = "free_y")

ggplot(tmp2 |> 
       filter(!(coord == "lon" & value > 100),
              !(coord == "lon" & value < 20),
              !(coord == "lat" & value > -10))) +
  geom_point(aes(date, value, color = sat), size = 1, alpha = 0.25) +
  theme_bw(base_size = 14) +
  facet_grid(sat ~ coord, scales = "free_y")




## Explore how locs and times compare between sources
tmp2 <- rbind(boop2 |> 
               filter(str_detect(`Tag ID`, "1226717")) |> 
               mutate(sat = "SKY") |> 
               rename(lon = Longitude,
                      lat = Latitude) |> 
               arrange(date2) |> 
               select(sat, date2, lon, lat) |> 
               rename(date = date2),
             foo |> 
               filter(str_detect(Tag, "1226717")) |> 
               mutate(sat = "AWT",
                      date = as_datetime(`Time Stamp`),
                      lon = as.numeric(str_remove(Longitude, "°")),
                      lat = as.numeric(str_remove(Latitude, "°"))) |> 
               arrange(date) |> 
               select(sat, date, lon, lat))



tmp2 |> 
  group_by(sat) |> 
  summarize(start = first(date))
# 2017-09-06 is first date of AWT data


tmp2 |> 
  filter(as_date(date) == "2017-09-09") |> 
  print(n = 29)
