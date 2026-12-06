# -----------------------------------------------------------------------------

# Project: Flesh-Footed Shearwater population surveys with Undalup Rangers
# Data:    Spatial data
# Task:    Make sampling plan
# Author:  Lise Fournier-Carnoy
# Date:    October 2024

# -----------------------------------------------------------------------------

# Status: done..

library(sf) # for spatial files
library(tidyverse) # for data manipulation
library(lwgeom)   # for transect line rotation
library(units)    # To handle units like meters
library(spsurvey) # for spatially balanced sampling designs
library(pgirmess) # for writing GPX file for the GPS

rm(list=ls())

## Load data ------------------------------------------------------------------

bbox <- c(xmin = 115.981192, xmax = 116.057756, 
          ymin = -34.874453, ymax = -34.831440)
bbox_ll <- st_bbox(bbox, crs = 4326); bbox_sf <- st_as_sfc(bbox_ll); bbox_3857 <- st_transform(bbox_sf, crs = 3857)
bbox_m <- st_bbox(bbox_3857)

# Read shapefiles
sample_area <- st_read("data/spatial/sampled_islands_area_calculated.shp") %>% st_transform(3857) %>% st_make_valid()
land <- st_read("data/spatial/study_area_land.shp") %>% st_transform(3857) %>% st_make_valid()

# Crop both layers using the bbox
sample_area <- st_crop(sample_area, bbox_m)
land        <- st_crop(land, bbox_m)

plot(sample_area$geometry)
plot(land$geometry, add = T)

myScalebar <- function(length_m, yadj = 1.5) {
  pc <- par("usr")  # xmin, xmax, ymin, ymax
  
  # Place scalebar in lower-left
  x_start <- pc[1] + 0.05 * (pc[2] - pc[1])
  x_end   <- x_start + length_m
  y_pos   <- pc[3] + 0.05 * (pc[4] - pc[3])
  
  # Draw scale line
  lines(c(x_start, x_end), c(y_pos, y_pos), lwd = 2)
  
  # Label in meters if < 1000, else in km
  if (length_m < 1000) {
    label <- paste0(length_m, " m")
  } else {
    label <- paste0(length_m / 1000, " km")
  }
  
  text(x = (x_start + x_end) / 2,
       y = y_pos - 0.02 * (pc[4] - pc[3]),
       labels = label,
       adj = c(0.5, yadj-0.75),
       cex = 0.8)
} # function to add a scalebar


## Sandy Island sampling plan -------------------------------------------------

sandy <- sample_area[sample_area$island_nam == "Sandy Island",]

sandy_hbda <- st_read("data/spatial/sandy_island_high_burrow_density_area.shp") %>% 
  st_transform(st_crs(sandy)) %>% 
  st_intersection(sandy) %>% st_make_valid(); plot(sandy_hbda)

sandy_lbda <- st_difference(sandy, sandy_hbda); plot(sandy_lbda)
sandy_hbda$strata <- "hbda"
sandy_lbda$strata <- "lbda"

plot(sandy_lbda$geometry, col = "blue"); plot(sandy_hbda$geometry, col = "red", add = T)
sandy_stratified <- bind_rows(sandy_hbda, sandy_lbda) %>% mutate(strata = as.factor(strata))
plot(sandy_stratified[sandy_stratified$strata == "lbda",]$geometry)
plot(sandy_stratified[sandy_stratified$strata == "hbda",]$geometry)

sandy_inner <- st_buffer(sandy_stratified, dist = -10) %>% st_transform(7850); plot(sandy_inner)
sandy_inner <- st_sf(geometry = sandy_inner)
design <- tibble(
  "hbda" = 3,
  "lbda" = 8)

set.seed(2) # for reproducibility
design_points <- grts(
  sframe = sandy_inner,
  stratum_var = "strata",
  n_base = design,
  n_over = 2,
  maxtry = 20,
  mindis = 30
)

plot(design_points$sites_base$geometry)
# Extract base points and reproject to match sandy
design_points <- design_points$sites_base
design_points <- st_transform(design_points, st_crs(sandy))

plot(sandy_stratified$geometry); plot(design_points$geometry, col = "red", pch = 3, add = T)



set.seed(2) # for reproducibility
generate_transect_at_point <- function(point, polygon, length = 30, max_attempts = 20) {
  for (i in 1:max_attempts) {
    angle <- runif(1, 0, 180)
    x0 <- st_coordinates(point)[1]
    y0 <- st_coordinates(point)[2]
    dx <- (length / 2) * cos(angle * pi / 180)
    dy <- (length / 2) * sin(angle * pi / 180)
    
    start <- c(x0 - dx, y0 - dy)
    end   <- c(x0 + dx, y0 + dy)
    
    line <- st_sfc(st_linestring(rbind(start, end)), crs = st_crs(point))
    
    # Check if fully within the polygon
    if (st_within(line, polygon, sparse = FALSE)[1]) {
      return(line)
    }
  }
  return(NULL)
}
# Generate transects for all sampled points
transect_lines <- lapply(1:nrow(design_points), function(i) {
  point <- st_geometry(design_points[i,])
  generate_transect_at_point(point)
})

transects_sf_list <- lapply(transect_lines, function(geom) {
  st_sf(geometry = geom)
})
transects <- bind_rows(transects_sf_list, .id = "transect_id"); transects <- st_as_sf(transects)
plot(sandy$geometry); plot(land$geometry, add = T); plot(transects$geometry, col = "red", lwd = 2, add = T)
transect_labels <- sf::st_line_sample(transects, sample = 0.5)  # 0.5 = midpoint
transect_coords <- sf::st_coordinates(transect_labels)
text(transect_coords[,1], transect_coords[,2], labels = transects$transect_id, col = "red", cex = 1, pos = 2)

# save the map plot
png(filename ="data/transect_coordinates/sandy_transect_locations_map.png")
plot(sandy$geometry); plot(land$geometry, add = T); plot(transects$geometry, col = "red", lwd = 2, add = T)
myScalebar(length_m = 100)
transect_labels <- sf::st_line_sample(transects, sample = 0.5)  # 0.5 = midpoint
transect_coords <- sf::st_coordinates(transect_labels)
text(transect_coords[,1], transect_coords[,2], labels = transects$transect_id, col = "red", cex = 1, pos = 2)
dev.off()


# convert to usable GPS points
transects <- as.data.frame(transects)
transects_4326 <- st_transform(st_as_sf(transects), 4326)
transects_4326$geometry
coords_matrix <- st_coordinates(transects_4326)
transect_ids <- unique(coords_matrix[, "L1"])

start_coords <- coords_matrix %>% 
  as_tibble() %>%
  group_by(L1) %>%
  slice(1) %>%
  ungroup() %>%
  rename(start_x = X, start_y = Y)

end_coords <- coords_matrix %>% 
  as_tibble() %>%
  group_by(L1) %>%
  slice(n()) %>%
  ungroup() %>%
  rename(end_x = X, end_y = Y)

coords_df <- bind_cols(start_coords %>% select(L1, start_x, start_y),
                       end_coords %>% select(end_x, end_y))
transects_4326_coords <- bind_cols(transects_4326, coords_df) %>% 
  as.data.frame() %>% 
  dplyr::select(transect_id, start_x, start_y, end_x, end_y)
transects_4326_coords

deg_to_dmm <- function(coord, is_lat = TRUE) {
  dir <- if (is_lat) ifelse(coord < 0, "S", "N") else ifelse(coord < 0, "W", "E")
  abs_coord <- abs(coord)
  deg <- floor(abs_coord)
  min <- (abs_coord - deg) * 60
  sprintf("%s%d°%06.3f′", dir, deg, min)
}

transects_dmm <- transects_4326_coords |>
  dplyr::mutate(
    start_lat_dmm = deg_to_dmm(start_y, is_lat = TRUE),
    start_lon_dmm = deg_to_dmm(start_x, is_lat = FALSE),
    end_lat_dmm   = deg_to_dmm(end_y, is_lat = TRUE),
    end_lon_dmm   = deg_to_dmm(end_x, is_lat = FALSE)
  ) %>% 
  dplyr::select(
    transect_id, start_lat_dmm, start_lon_dmm, end_lat_dmm, end_lon_dmm
  )

# View result
transects_dmm
saveRDS(transects_dmm, file = "data/transect_coordinates/sandy_island_transect_coordinates.rds")
readr::write_excel_csv(transects_dmm, "data/transect_coordinates/sandy_island_transect_coordinates.csv")

readr::write_excel_csv(transects_4326_coords, "data/transect_coordinates/sandy_island_transect_coordinates_for_QGIS.csv")


## Flat Island sampling plan --------------------------------------------------

par(mfrow = c(1,1))
flat <- sample_area[sample_area$island_nam == "Flat Island",]
plot(flat$geometry)#; plot(land$geometry, add = T)
myScalebar <- function(length_m, yadj = 1.5) {
  pc <- par("usr")  # xmin, xmax, ymin, ymax
  
  # Place scalebar in lower-left
  x_start <- pc[1] + 0.05 * (pc[2] - pc[1])
  x_end   <- x_start + length_m
  y_pos   <- pc[3] + 0.05 * (pc[4] - pc[3])
  
  # Draw scale line
  lines(c(x_start, x_end), c(y_pos, y_pos), lwd = 2)
  
  # Label in meters if < 1000, else in km
  if (length_m < 1000) {
    label <- paste0(length_m, " m")
  } else {
    label <- paste0(length_m / 1000, " km")
  }
  
  text(x = (x_start + x_end) / 2,
       y = y_pos - 0.02 * (pc[4] - pc[3]),
       labels = label,
       adj = c(0.5, yadj-0.75),
       cex = 0.8)
}
myScalebar(length_m = 100)

grid_size <- 75  # meters
grid <- st_make_grid(flat, cellsize = c(grid_size, grid_size), what = "polygons"); plot(grid, add = T)
grid_sf <- st_sf(geometry = grid)
grid_clipped <- st_intersection(grid_sf, flat) %>% 
  mutate(area_km2 = st_area(geometry)) %>% 
  dplyr::filter(sqrt(as.numeric(area_km2)) >= 30)

plot(grid_clipped$geometry)


generate_transect <- function(polygon, length = 30, max_attempts = 50) {
  for (attempt in 1:max_attempts) {
    point <- st_sample(polygon, size = 1)
    if (length(point) == 0) next
    
    angle <- runif(1, 0, 180)
    
    x0 <- st_coordinates(point)[1]
    y0 <- st_coordinates(point)[2]
    dx <- (length / 2) * cos(angle * pi / 180)
    dy <- (length / 2) * sin(angle * pi / 180)
    
    start <- c(x0 - dx, y0 - dy)
    end   <- c(x0 + dx, y0 + dy)
    
    line <- st_sfc(st_linestring(rbind(start, end)), crs = st_crs(polygon))
    
    if (st_within(line, polygon, sparse = FALSE)[1]) {
      # Create sf object with attributes
      transect_sf <- st_sf(
        start_x = start[1],
        start_y = start[2],
        end_x = end[1],
        end_y = end[2],
        geometry = line
      )
      return(transect_sf)
    }
  }
  return(NULL)
}

transects_list <- lapply(1:nrow(grid_clipped), function(i) {
  generate_transect(grid_clipped[i, ])
})

transects_sf_list <- lapply(transects_list, function(geom) {
  st_sf(geometry = geom)
})
transects <- bind_rows(transects_sf_list, .id = "transect_id"); transects <- as.data.frame(transects)
plot(grid_clipped$geometry); plot(transects$geometry, col = 'red', lwd = 3, add = T)

# convert to usable GPS points
transects_4326 <- st_transform(st_as_sf(transects), 4326)

start_points <- st_sfc(lapply(1:nrow(transects_4326), function(i) {
  st_point(c(transects_4326$start_x[i], transects_4326$start_y[i]))
}), crs = 3857)
end_points <- st_sfc(lapply(1:nrow(transects_4326), function(i) {
  st_point(c(transects_4326$end_x[i], transects_4326$end_y[i]))
}), crs = 3857)

start_points_4326 <- st_transform(start_points, 4326)
end_points_4326 <- st_transform(end_points, 4326)

start_coords <- st_coordinates(start_points_4326)
end_coords <- st_coordinates(end_points_4326)

transects_4326 <- transects_4326 %>%
  mutate(
    start_x = start_coords[,1],
    start_y = start_coords[,2],
    end_x = end_coords[,1],
    end_y = end_coords[,2]
  )


## TRYING WITHOUT GRID ----
flat <- sample_area[sample_area$island_nam == "Flat Island",]

flat_inner <- st_buffer(flat, dist = -10) %>% st_transform(7850); plot(flat_inner$geometry)
flat_inner <- st_sf(geometry = flat_inner)

set.seed(2)
design_points <- grts(
  sframe = flat_inner,
  n_base = 7,
  n_over = 1,
  maxtry = 20,
  mindis = 30
)
plot(design_points$sites_base$geometry)

# Extract base points and reproject to match sandy
design_points <- design_points$sites_base
design_points <- st_transform(design_points, st_crs(flat))

plot(flat$geometry); plot(design_points$geometry, col = "red", pch = 3, add = T)

set.seed(2)
generate_transect_at_point <- function(point, polygon, length = 30, max_attempts = 20) {
  for (i in 1:max_attempts) {
    angle <- runif(1, 0, 180)
    x0 <- st_coordinates(point)[1]
    y0 <- st_coordinates(point)[2]
    dx <- (length / 2) * cos(angle * pi / 180)
    dy <- (length / 2) * sin(angle * pi / 180)
    
    start <- c(x0 - dx, y0 - dy)
    end   <- c(x0 + dx, y0 + dy)
    
    line <- st_sfc(st_linestring(rbind(start, end)), crs = st_crs(point))
    
    # Check if fully within the polygon
    if (st_within(line, polygon, sparse = FALSE)[1]) {
      return(line)
    }
  }
  return(NULL)
}
transect_lines <- lapply(1:nrow(design_points), function(i) {
  point <- st_geometry(design_points[i,])
  generate_transect_at_point(point)
})

transects_sf_list <- lapply(transect_lines, function(geom) {
  st_sf(geometry = geom)
})
transects <- bind_rows(transects_sf_list, .id = "transect_id"); transects <- st_as_sf(transects)
plot(transects$geometry)

# save the map plot
png(filename ="data/transect_coordinates/flat_transect_locations_map.png")
plot(flat$geometry); plot(land$geometry, add = T); plot(transects$geometry, col = "red", lwd = 2, add = T)
myScalebar(length_m = 100)
transect_labels <- sf::st_line_sample(transects, sample = 0.5)  # 0.5 = midpoint
transect_coords <- sf::st_coordinates(transect_labels)
text(transect_coords[,1], transect_coords[,2], labels = transects$transect_id, col = "red", cex = 1, pos = 1)
dev.off()


# convert to usable GPS points
transects <- as.data.frame(transects)
transects_4326 <- st_transform(st_as_sf(transects), 4326)
transects_4326$geometry
coords_matrix <- st_coordinates(transects_4326)
transect_ids <- unique(coords_matrix[, "L1"])

start_coords <- coords_matrix %>% 
  as_tibble() %>%
  group_by(L1) %>%
  slice(1) %>%
  ungroup() %>%
  rename(start_x = X, start_y = Y)

end_coords <- coords_matrix %>% 
  as_tibble() %>%
  group_by(L1) %>%
  slice(n()) %>%
  ungroup() %>%
  rename(end_x = X, end_y = Y)

coords_df <- bind_cols(start_coords %>% select(L1, start_x, start_y),
                       end_coords %>% select(end_x, end_y))
transects_4326_coords <- bind_cols(transects_4326, coords_df) %>% 
  as.data.frame() %>% 
  dplyr::select(transect_id, start_x, start_y, end_x, end_y)
transects_4326_coords

deg_to_dmm <- function(coord, is_lat = TRUE) {
  dir <- if (is_lat) ifelse(coord < 0, "S", "N") else ifelse(coord < 0, "W", "E")
  abs_coord <- abs(coord)
  deg <- floor(abs_coord)
  min <- (abs_coord - deg) * 60
  sprintf("%s%d°%06.3f′", dir, deg, min)
}

transects_dmm <- transects_4326_coords |>
  dplyr::mutate(
    start_lat_dmm = deg_to_dmm(start_y, is_lat = TRUE),
    start_lon_dmm = deg_to_dmm(start_x, is_lat = FALSE),
    end_lat_dmm   = deg_to_dmm(end_y, is_lat = TRUE),
    end_lon_dmm   = deg_to_dmm(end_x, is_lat = FALSE)
  ) %>% 
  dplyr::select(
    transect_id, start_lat_dmm, start_lon_dmm, end_lat_dmm, end_lon_dmm
  )

# View result
transects_dmm
saveRDS(transects_dmm, file = "data/transect_coordinates/flat_island_transect_coordinates.rds")
readr::write_excel_csv(transects_dmm, "data/transect_coordinates/flat_island_transect_coordinates.csv")

readr::write_excel_csv(transects_4326_coords, "data/transect_coordinates/flat_island_transect_coordinates_for_QGIS.csv")
