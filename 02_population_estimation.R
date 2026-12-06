# -----------------------------------------------------------------------------

# Project: Flesh-Footed Shearwater population surveys with Undalup Rangers
# Data:    Spatial data
# Task:    Get population estimate
# Author:  Lise Fournier-Carnoy
# Date:    October 2024

# -----------------------------------------------------------------------------

# Status: formatting data.

library(sf) # for spatial files
library(tidyverse) # for data manipulation
library(mgcv) # to fit models
library(stringr) # to deal with transect sections

rm(list=ls())

cols <- c("#37393A", "#D6C9C9", "#E8EEF2", "#97B8D3", "#4682B4", "#294D6B")

## 0. files -------------------------------------------------------------------

file_occupancy <- 'data/Lise F-C. PhD fieldwork sheets - SEABIRD occupancy data.csv'
file_islands <- "data/spatial/study_area_land.shp"
file_vegetated_land <- "data/spatial/sampled_islands_area_calculated.shp"
file_island_rough_veg_height <- "data/spatial/rough_veg_height.shp"

common_crs <- 3577 # https://epsg.io/3577 for best area (m2) calculation

## 1. read in the data --------------------------------------------------------

### 1.1 observed data ---------------------------------------------------------

dat <- read.csv(file_occupancy) |> 
  mutate(across(contains("burrow"), as.numeric),
         Island = as.factor(Island)) |> 
  glimpse()

flat_mean_veg_height <- mean(dat$veg[dat$Island == "flat"])
sandy_mean_veg_height <- mean(dat$veg[dat$Island == "sandy"])


### 1.2 format land data into vegetation heights ------------------------------

land <-  st_read(file_islands) |> # all land above water
  st_transform(common_crs) |> 
  st_make_valid()

vegetated_land <- st_read(file_vegetated_land) |> # excludes rocks and bare sand
  st_transform(common_crs) |> 
  st_union() |>  
  st_make_valid()

rough_veg_height <- st_read(file_island_rough_veg_height) |> # roughly estimated from memory - not based on data
  st_transform(common_crs) |> 
  st_make_valid()

# piece together the rough estimations and the rest
categorised_vegetated_land_1 <- st_intersection(rough_veg_height, vegetated_land) |> 
  mutate(island = ifelse(grepl("flat island", area_name), "flat", "sandy"))

categorised_vegetated_land_2 <- st_difference(vegetated_land, st_union(rough_veg_height)) |> 
  st_cast("POLYGON") |> 
  st_as_sf() |> 
  rename(geometry = x) |> 
  mutate(
    lon = st_coordinates(st_transform(st_point_on_surface(geometry), 4326))[, "X"],
    island = ifelse(lon < 116, "flat", "sandy"),
    veg_height = ifelse(island == "flat", flat_mean_veg_height, sandy_mean_veg_height)
    )

veg_height <- plyr::rbind.fill(categorised_vegetated_land_1, categorised_vegetated_land_2) |> 
  st_as_sf() |> 
  mutate(veg = as.numeric(veg_height),
         lon = st_coordinates(
           st_transform(st_point_on_surface(geometry), 4326)
         )[, "X"],
         island = ifelse(lon < 116, "flat", "sandy"))

# visualise to check
ggplot() +
  geom_sf(data = veg_height |> dplyr::filter(island == "flat"), aes(fill = veg))
ggplot() +
  geom_sf(data = veg_height |> dplyr::filter(island == "sandy"), aes(fill = veg))


## 2. format occupancy data ---------------------------------------------------

# Bird et al. 2022 use package dsm to model the abundance. 
# this won't work with us because we don't have environmental data as detailed as they did
# we also didn't check the burrow distance from the transect line so can't get a detection function in.
# we'll simply approach their method as best we can


### 2.1 extract relevant columns ----------------------------------------------

# we want rows as transect sections, with n_burrows, n_investigated, n_occupied, and veg

glimpse(dat)
occupancy <- data.frame(
  island = dat$Island,
  transect = dat$transect_number,
  section = dat$transect_section,
  n_burrows = dat$tot_burrow,
  n_investigated = rowSums(dat[, c("burrow_adult", "burrow_egg", "burrow_empty", "burrow_deadend", 
                                   "burrow_unknowntoodeep", "burrow_tunnel")], na.rm = TRUE),
  n_occupied = (replace_na(dat$burrow_adult, 0) + replace_na(dat$burrow_egg, 0)),
  veg = dat$veg
) |> 
  mutate(id = as.factor(paste0(island, "_", transect)),
         section_area = ifelse(section == "0-10", 20, 10)
  )

plot(occupancy$n_occupied ~occupancy$veg)
plot(occupancy$n_burrows ~occupancy$veg)

hist(occupancy$n_burrows)
hist(occupancy$n_occupied)


### 2.2 obtain the lat and long for every transect section --------------------

parse_dm <- function(x) { 
  m <- str_match(x, "^\\s*(\\d+)\\D+([0-9.]+)")
  as.numeric(m[, 2]) + as.numeric(m[, 3]) / 60
} # function to transform the gps points to something that we can calculate with

transect_section_lat_long <- dat |> # transform the start & end of the transect and obtain lat long for every section
  mutate(
    lat_s = -parse_dm(lat_start),  lon_s = parse_dm(long_start),
    lat_e = -parse_dm(lat_end),    lon_e = parse_dm(long_end),
    sec_from = as.numeric(str_extract(transect_section, "^\\d+")),
    sec_to   = as.numeric(str_extract(transect_section, "\\d+$")),
    sec_mid  = (sec_from + sec_to) / 2
  ) |>
  group_by(Island, transect_number) |>
  mutate(
    transect_len = max(sec_to),
    frac = sec_mid / transect_len,  # 0 to 1 along the transect
    lon  = lon_s + frac * (lon_e - lon_s),
    lat  = lat_s + frac * (lat_e - lat_s)
  ) |>
  ungroup() |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) |>
  st_transform(common_crs)

# occupancy$transect_section_lon <- transect_section_lat_long$lon
# occupancy$transect_section_lat <- transect_section_lat_long$lat
# occupancy$transect_section_area <- 2 * 5


## 3. modelling ---------------------------------------------------------------

# we need to model burrow density first, because that'll give us an approximation over the whole island,
# on top of which we can apply burrow occupancy


### 3.1 burrow density --------------------------------------------------------

burrow_density <- gam(n_burrows ~ veg + # here we do burrows per m2 (1 transect section is 2m wide by 5m long)
                        island + 
                        s(id, bs = "re") +
                        offset(log(section_area)), # area of the transect section
                      data = occupancy, family = nb(), method = "REML")
summary(burrow_density)

# visualise the relationship
nd <- expand.grid(veg = seq(min(occupancy$veg), max(occupancy$veg), length.out = 100),
                  island = levels(occupancy$island),
                  section_area = 1,
                  id = occupancy$id[1])
p <- predict(burrow_density, 
             newdata = nd, 
             type = "link", 
             se.fit = TRUE,
             exclude = "s(id)", 
             newdata.guaranteed = TRUE)

nd$fit <- exp(p$fit)
nd$lwr <- exp(p$fit - 1.96 * p$se.fit)
nd$upr <- exp(p$fit + 1.96 * p$se.fit)


ggplot() +
  geom_ribbon(data = nd, 
              aes(veg, ymin = lwr, ymax = upr, fill = island), 
              alpha = 0.2) +
  geom_line(data = nd, 
            aes(veg, fit, colour = island), 
            linewidth = 1) +
  geom_point(data = occupancy,
             aes(veg, n_burrows / section_area, colour = island),
             alpha = 0.6) +
  scale_colour_manual(values = cols[c(4, 5)]) +
  scale_fill_manual(values = cols[c(4, 5)]) +
  
  labs(x = "Vegetation height (cm)", y = "Burrows per m2",
       colour = "Island", fill = "Island") +
  theme_classic()


### 3.2 burrow occupancy ------------------------------------------------------

glimpse(occupancy)
#occupancy <- subset(occupancy, n_investigated > 0)
occupancy$success <- occupancy$n_occupied/occupancy$n_investigated
occupancy$success[!is.finite(occupancy$success)] <- 0
hist(occupancy$success)

burrow_occupancy <- gam(
  cbind(n_occupied, n_investigated - n_occupied) ~ 
    veg + 
    island + 
    s(id, bs = "re"),
  data = occupancy,
  family = binomial(link = "logit"),
  method = "REML"
)
summary(burrow_occupancy)


# visualise the relationship
nd <- expand.grid(veg = seq(min(occupancy$veg), max(occupancy$veg), length.out = 100),
                  island = levels(occupancy$island),
                  id = occupancy$id[1])
p <- predict(burrow_occupancy, 
             newdata = nd, 
             type = "link", 
             se.fit = TRUE,
             exclude = "s(id)", 
             newdata.guaranteed = TRUE)

nd$fit <- plogis(p$fit)
nd$lwr <- plogis(p$fit - 1.96 * p$se.fit)
nd$upr <- plogis(p$fit + 1.96 * p$se.fit)

ggplot() +
  geom_ribbon(data = nd, 
              aes(veg, ymin = lwr, ymax = upr, fill = island), 
              alpha = 0.2) +
  geom_line(data = nd, 
            aes(veg, fit, colour = island), 
            linewidth = 1) +
  geom_point(data = occupancy,
             aes(veg, success, colour = island),
             alpha = 0.6) +
  scale_colour_manual(values = cols[c(4, 5)]) +
  scale_fill_manual(values = cols[c(4, 5)]) +
  
  labs(x = "Vegetation height (cm)", y = "Probability of burrow occupancy",
       colour = "Island", fill = "Island") +
  theme_classic()


## 4. predicting --------------------------------------------------------------

### 4.1 burrow density --------------------------------------------------------

glimpse(veg_height)

predict_dat <- data.frame(
  island = veg_height$island,
  area = veg_height$area_name,
  area_m2 = as.numeric(st_area(veg_height)),
  veg = veg_height$veg,
  section_area = 1, # predictions come out per m2
  id = occupancy$id[1] # ignored, but needed
)
predict_dat$veg <- pmin(pmax(predict_dat$veg, min(occupancy$veg)), max(occupancy$veg))

pred <- predict(burrow_density, 
                newdata = predict_dat, 
                type = "link",
                se.fit = TRUE, 
                exclude = "s(id)")


predict_dat <- predict_dat |>
  mutate(density_fit = as.numeric(exp(pred$fit) * predict_dat$area_m2),
         density_lwr = as.numeric(exp(pred$fit - 1.96 * pred$se.fit) * predict_dat$area_m2),
         density_upr = as.numeric(exp(pred$fit + 1.96 * pred$se.fit) * predict_dat$area_m2)
         )

ggplot() +
  geom_sf(data = veg_height |> 
            dplyr::mutate(pred = predict_dat$density_fit) |> 
            dplyr::filter(island == "flat"), 
          aes(fill = pred))
ggplot() +
  geom_sf(data = veg_height |> 
            dplyr::mutate(pred = predict_dat$density_fit) |>
            dplyr::filter(island == "sandy"), 
          
          aes(fill = pred))


### 4.2 population, derived from occupancy ------------------------------------

glimpse(predict_dat)


pred <- predict(burrow_occupancy, 
                newdata = predict_dat, 
                type = "link",
                se.fit = TRUE, 
                exclude = "s(id)")

predict_dat <- predict_dat |>
  mutate(occupancy_fit = plogis(pred$fit),
         occupancy_lwr = plogis(pred$fit - 1.96 * pred$se.fit),
         occupancy_upr = plogis(pred$fit + 1.96 * pred$se.fit)
  )

area_pop_estimate <- predict_dat |> 
  mutate(
    pop_est = density_fit * occupancy_fit, 
    pop_se = pop_est - (density_lwr * occupancy_lwr)
  )

### 4.2.2 final estimates -----------------------------------------------------

# final estimates
flat_island_est <- sum(area_pop_estimate$pop_est[area_pop_estimate$island == "flat"])

sandy_island_est <- sum(area_pop_estimate$pop_est[area_pop_estimate$island == "sandy"])

cat("Estimated population for Flat Island (WA) is:", flat_island_est, "pairs")
cat("Estimated population for Sandy Island (WA) is:", sandy_island_est, "pairs")

### END ###
