
#################################
### Prepare data for analysis ###
#################################

library(aniMotum)
library(tidyverse)
library(bayesmove)
library(rnaturalearth)
library(sf)
library(tictoc)
library(MetBrewer)
# library(mgcv)

source("R/utils.R")


#### Load data ####

dat <- read_csv("data_processed/Cleaned tracks_all.csv") |> 
  arrange(id, date)  #make sure data is properly sorted




#### Inspect time steps of transmissions for making predictions ####

dat <- dat |>
  split(~id) |>
  purrr::map(~mutate(.x,
              dt = difftime(c(date[-1], NA),
                            date,
                            units = "hours") |>
                as.numeric())
  ) |>
  bind_rows()


# Check bulls
ggplot(dat |> 
         filter(sex == "M"), aes(date, dt)) +
  geom_point() +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")

ggplot(dat |> 
         filter(sex == "M"), aes(date, dt)) +
  geom_point() +
  theme_bw() +
  facet_wrap(~id, scales = "free")
#dt is far from consistent; will need to use multiple imputation or regularize tracks (unless using continuous-time model)

dat |> 
  filter(sex == "M") |> 
  pull(dt) |> 
  summary()
#1 hr is mean/median/mode



# Check cows
ggplot(dat |> 
         filter(sex == "F"), aes(date, dt)) +
  geom_point() +
  theme_bw() +
  facet_wrap(~id, scales = "free_x")

ggplot(dat |> 
         filter(sex == "F"), aes(date, dt)) +
  geom_point() +
  theme_bw() +
  ylim(0, 24) +
  facet_wrap(~id, scales = "free_x")
#dt is far from consistent, even w/in first year where it's supposed to be 1 hr; will need to use multiple imputation or regularize tracks (unless using continuous-time model)

dat |> 
  filter(sex == "F",
         date < "2018-06-01") |> 
  pull(dt) |> 
  summary()
#1 hr is mean/median/mode for first year of data

dat |> 
  filter(sex == "F",
         date > "2018-06-01") |> 
  pull(dt) |> 
  summary()
#4 hr is median/mode for subsequent years



### Filter data after large time gap (~9 days) for ID 6425 ###

tmp <- dat |> 
  filter(dt > 200 & sex == 'M') |> 
  pull(date)

dat2 <- dat |> 
  filter(!(id == 6425 & date >= tmp))
  


# Define EPSG to be used for each dataset
reg_crs <- data.frame(region = unique(dat2$region),
                      epsg = c("+proj=utm +zone=36 +ellps=WGS84 +units=km +no_defs +south",
                               "+proj=utm +zone=35 +ellps=WGS84 +units=km +no_defs +south",
                               "+proj=utm +zone=36 +ellps=WGS84 +units=km +no_defs +south"))

# Convert coords from long/lat to UTM by region/dataset
dat2 <- dat2 |> 
  df_to_list(ind = "region") |> 
  purrr::map2(.y = reg_crs$epsg,
       .f = ~{.x |> 
           add_trans_coords(coords = c("lon","lat"),
                            proj = 4326,
                            new_proj = .y)
         })


### Check that all IDs have sufficient data for analysis ###

## GL TFCA
dat2$`GL TFCA` |>
  group_by(id) |>
  count()
#min of 4821 obs for ID 6470

dat2$`GL TFCA` |>
  group_by(id) |>
  summarize(duration = last(date) - first(date))
#min is 376 days for ID 5605


## KAZA TFCA
dat2$`KAZA TFCA` |>
  group_by(id) |>
  count()
#min of 7563 obs for ID 6428

dat2$`KAZA TFCA` |>
  group_by(id) |>
  summarize(duration = last(date) - first(date))
#min is 317 days for ID 6428



# Flag large gaps (dt > 8 h) in the data to remove after regularization
t_thresh <- 8

# Define a new burst ID every time the threshold is exceeded.
dat3 <- dat2 |>
  map(~{
    .x |>
      group_by(id) |>
      arrange(date) |>
      mutate(
        # Calculate time diff in hours
        gap = as.numeric(difftime(date, lag(date, default = first(date)), units = "hours")),
        # Increment burst ID whenever a gap > threshold occurs
        burst_id = cumsum(gap > t_thresh)
      ) |>
      ungroup()
  })
# dat3 <- dat2 |> 
#   map(~{.x |> 
#       split(~id) |>
#       purrr::map(~{
#         ind <- which(round(.x$dt) > t_thresh)  #find row ID of large gaps
        
#         if (length(ind > 0)) {
          
#           # assign values to bouts, where even numbers represent large gaps
#           bout.segs <- ifelse(.x$dt <= t_thresh, 1, 0)  #0s denote dt > 8 hrs
#           bout.segs[length(bout.segs)] <- 1  #replace NA w/ 1
          
#           bout.rle <- rle(bout.segs)  #define segment lengths and values
          
#           lengths1 <- bout.rle$lengths
#           bouts <- rep(seq_along(lengths1), lengths1)
          
#           .x$bout <- bouts
          
#           return(.x)
          
#         } else {
#           .x$bout <- NA
          
#           return(.x)
#         }
#       }) |>
#       bind_rows()
#       })


# Create reference table of start and stop times per burst (for later filtering)
keep_windows <- dat3 |>
  map(~{
    .x |>
      group_by(id, burst_id) |>
      summarize(
        start_time = min(date),
        end_time = max(date),
        .groups = "drop"
      )
  })
# bout_times <- dat3 |> 
#   map(~{.x |> 
#       group_by(id, bout) |> 
#       summarize(start = first(date),
#                 end = last(date) + dhours(last(dt))) |> 
#       st_drop_geometry() |> 
#       ungroup()
#     })


# Check for any duplicate records
dat3 |> 
  map(~{.x |> 
      group_by(id, date) |> 
      filter(n() > 1) |> 
      ungroup()
      })
#6 pairs (GL); 8 pairs (KAZA); 0 pairs (Malawi)

# Remove duplicate records
dat4 <- dat3 |>
  map(~{.x |> 
      group_by(id, date) |>
      distinct(date, .keep_all = TRUE) |>
      ungroup()
  })




###############
### Fit SSM ###
###############

# Fit SSM by region (due to differences in CRS) and regularize at most common time interval
GL_dat <- dat4$`GL TFCA` |> 
  mutate(lc = 'G', .after = date) |>
  st_as_sf(coords = c('x','y'), crs = "+proj=utm +zone=36 +ellps=WGS84 +units=km +no_defs +south")

KAZA_dat <- dat4$`KAZA TFCA` |> 
  mutate(lc = 'G', .after = date) |>
  st_as_sf(coords = c('x','y'), crs = "+proj=utm +zone=35 +ellps=WGS84 +units=km +no_defs +south")



tic()
GL_fit <- fit_ssm(GL_dat, 
                  model = "rw", 
                  time.step = 1,
                  spdf = FALSE,
                  control = ssm_control(verbose = 1))
toc()  #took 3 min to fit rw; 4.5 for crw; 8 min for mp


print(GL_fit, n = nrow(GL_fit))  #all indiv. models converged
# summary(GL_fit)

# Viz the fitted vs observed pts
plot(GL_fit, what = "predicted", type = 1, ask = TRUE)
plot(GL_fit, what = "predicted", type = 2, alpha = 0.1, ask = TRUE)




tic()
KAZA_fit <- fit_ssm(KAZA_dat, 
                    model = "rw", 
                    time.step = 1,
                    spdf = FALSE,
                    control = ssm_control(verbose = 1))
toc()  #took 4 min to fit rw


print(KAZA_fit, n = nrow(KAZA_fit))  #all indiv. models converged
# summary(KAZA_fit)

# Viz the fitted vs observed pts
plot(KAZA_fit, what = "predicted", type = 1, ask = TRUE)
plot(KAZA_fit, what = "predicted", type = 2, alpha = 0.1, ask = TRUE)





############################
### Viz predicted tracks ###
############################

# Grab results and create data.frame
ssm_res <- rbind(grab(GL_fit, what = "predicted") |> 
                  mutate(region = "GL TFCA",
                         sex = "M"),
                 grab(KAZA_fit, what = "predicted") |> 
                  mutate(region = "KAZA TFCA",
                         sex = "M"))


# Viz all predicted tracks by ID
# dat.sf <- ssm_res2 |> 
#   st_as_sf(coords = c('lon','lat'), crs = 4326) |> 
#   group_by(id) |> 
#   summarize(do_union = FALSE) |> 
#   st_cast('MULTILINESTRING')

# Generate color palette for tracks
set.seed(123)
col.pal <- sapply(names(MetPalettes),
                  function(x) met.brewer(name = x, n = 5, type = "continuous")) |>
  as.vector() |>
  sample(size = n_distinct(ssm_res$id), replace = TRUE)

# GL TFCA
ggplot() +
  geom_path(data = ssm_res |> 
            filter(region == 'GL TFCA'), aes(lon, lat, color = id)) +
  scale_color_manual(values = col.pal, guide = "none") +
  labs(x = "", y = "") +
  theme_bw() +
  theme(strip.text = element_text(size = 16, face = "bold"),
        strip.background = element_blank(),
        panel.grid = element_blank()) +
  coord_equal()

# KAZA TFCA
ggplot() +
  geom_path(data = ssm_res |> 
              filter(region == 'KAZA TFCA'), aes(lon, lat, color = id)) +
  scale_color_manual(values = col.pal, guide = "none") +
  labs(x = "", y = "") +
  theme_bw() +
  theme(strip.text = element_text(size = 16, face = "bold"),
        strip.background = element_blank(),
        panel.grid = element_blank()) +
  coord_equal()


#########################
### Calc SL, TA, Disp ###
#########################

dat_hmm <- ssm_res |> 
  # mutate(burst_id = paste(id, burst_id, sep = "_")) |> 
  # split(~burst_id) |> 
  # discard( ~ nrow(.x) < 2) |>  #remove bursts w/ < 2 obs
  # bind_rows() |> 
  prep_data(coord.names = c("x","y"), id = "id") |> 
  mutate(dt = dt / 3600,  #convert time step to hours
         dt = dt |> 
           replace_na(1))  #ensure that time steps all reflect regularized interval


# Join SSM results w/ additional columns from dat6
dat_hmm2 <- dat_hmm |> 
  # left_join(dat4 |> 
  #             bind_rows() |> 
  #             dplyr::select(id, sex, region) |> 
  #             distinct(),
  #           by = "id") |> 
  inner_join(bind_rows(keep_windows),
             by = join_by(id, between(date, start_time, end_time)))



### Viz summary of metrics per dataset ###
dat_hmm2 |> 
  select(region, step, angle, NSD) |> 
  pivot_longer(cols = -region, names_to = "var", values_to = "value") |> 
  
ggplot() +
  geom_density(aes(value, color = region), linewidth = 0.75) +
  theme_bw(base_size = 16) +
  facet_wrap(~ var, scales = "free", ncol = 1)




###############################
### Interpolate temperature ###
###############################

# Select non-modeled data for bulls
dat5 <- dat4[c('GL TFCA', 'KAZA TFCA')] |> 
  bind_rows() |> 
  select(id, date, temp) |> 
  mutate(type = "raw")

dat_hmm3 <- dat_hmm2 |> 
  select(id, date) |> 
  mutate(id = as.character(id),
         temp = NA,
         type = "ssm")

# Combine raw and modeled data
combined <- rbind(dat5, dat_hmm3) |> 
  arrange(id, date)

temp_interp <- combined |> 
  group_by(id) |> 
  mutate(temperature = approx(x = date, y = temp, xout = date)$y,
         id = as.numeric(id)) |> 
  ungroup()

# Viz interp points compared to measurements
temp_interp |> 
  group_by(id) |> 
  slice(1:200) |> 
  ungroup() |> 

  ggplot() +
  geom_point(aes(date, temperature, color = type)) +
  scale_color_brewer("Data type", palette = "Dark2") +
  labs(x = "Date", y = "Temperature (°C)") +
  theme_bw(base_size = 14) +
  facet_wrap(~ id, scales = "free_x")

ggsave("figures/Fig S1.png", width = 12, height = 8, units = "in", dpi = 400)


# Join interpolated temp to full SSM data
dat_hmm4 <- dat_hmm2 |> 
  left_join(temp_interp |> 
              filter(type == 'ssm') |> 
              select(id, date, temperature),
            by = c("id","date")
    )

summary(dat_hmm4)


# Explore relationship between temp and hour
ggplot(dat_hmm4 |> 
        mutate(hr = hour(date))) +
  geom_hex(aes(hr, temperature)) +
  scale_fill_viridis_c() +
  theme_bw(base_size = 14) +
  facet_wrap(~id)




############################
### Export model results ###
############################

write_csv(dat_hmm4, file = "data_processed/Regularized_tracks.csv")

