##################
#title: Whale_activity_map.R
#Author: Joshua Soll
#Description: For both mission 6 and 7 where whales were detected, plot call density maps and kernel density estimator maps. This is the Final and official code for these plots.
##################

########################
# RUN SETTINGS: choose one mission and one species here for data selection
########################
mission_code <- "M7"          # "M6" (mission 6) or "M7" (mission 7)
species_code <- "MIWH"        # "MIWH" (minke) or "HUWH" (humpback)

base_dir_nc <- "mission-nc-files/"
base_dir_csv <- "annotated-detection-spreadsheets/"
map_output_dir <- file.path(base_dir, "insert/desired/output/directory")
dir.create(map_output_dir, recursive = TRUE, showWarnings = FALSE)

# Load Libraries
library(ncdf4)
library(dplyr)
library(lubridate)
library(ggplot2)
library(sf)
library(readr)
library(marmap)
library(tigris)
library(rnaturalearth)
library(rnaturalearthdata)
library(ggspatial)
library(ks)
library(ggnewscale)

######## 1. Glider Timeseries netCDF4 Prep #######
# Select the correct mission file automatically.
nc_paths <- c(
  M6 = file.path(base_dir_nc, "Mission6_TimeSeries.nc"),
  M7 = file.path(base_dir_nc, "Mission7_TimeSeries.nc")
)
stopifnot(mission_code %in% names(nc_paths), species_code %in% c("HUWH", "MIWH"))
nc <- nc_open(nc_paths[[mission_code]])

# Extract variables
glider_time <- ncvar_get(nc, "time")
depth <- ncvar_get(nc, "depth")
latitude <- ncvar_get(nc, "latitude")
longitude <- ncvar_get(nc, "longitude")

nc_close(nc)

# Convert time from UNIX to POSIXct and shift to AST (UTC -4)
glider_df <- data.frame(
  time_utc = as.POSIXct(glider_time, origin = "1970-01-01", tz = "UTC"),
  depth = depth,
  latitude = latitude,
  longitude = longitude
) %>%
  mutate(time_ast = with_tz(time_utc, tzone = "America/Port_of_Spain"))  # AST

# Filter to the mission time window (local AST).
# Verify the Mission 6 recovery time against your mission log.
mission_windows <- list(
  M6 = c("2025-02-11 09:26:37", "2025-03-04 13:17:47"),
  M7 = c("2025-03-06 16:57:46", "2025-03-24 08:13:18")
)
start_time <- as.POSIXct(mission_windows[[mission_code]][1], tz = "America/Port_of_Spain")
end_time   <- as.POSIXct(mission_windows[[mission_code]][2], tz = "America/Port_of_Spain")

glider_df <- glider_df %>%
  filter(time_ast >= start_time & time_ast <= end_time)

######## 2. Whale Call Count Data CSV Prep ######

# Select the correct hourly confirmed-call CSV automatically.
whale_paths <- c(
  M6_HUWH = file.path(base_dir_csv, "Mission6_HUWH.csv"),
  M6_MIWH = file.path(base_dir_csv, "Mission6_MIWH.csv"),
  M7_HUWH = file.path(base_dir_csv, "Mission7_HUWH.csv"),
  M7_MIWH = file.path(base_dir_csv, "Mission7_HUWH.csv")
)
whale_df <- read.csv(whale_paths[[paste(mission_code, species_code, sep = "_")]], stringsAsFactors = FALSE)

# Parse and convert from UTC to AST
whale_df <- whale_df %>%
  mutate(
    # Combine date and time, explicitly set tz = "UTC"
    start_datetime_utc = mdy_hms(paste(start_date, start_time), tz = "UTC"),
    end_datetime_utc = mdy_hms(paste(end_date, end_time), tz = "UTC"),
    
    # Convert to AST (Atlantic Standard Time)
    start_datetime_ast = with_tz(start_datetime_utc, tzone = "America/Port_of_Spain"),
    end_datetime_ast   = with_tz(end_datetime_utc, tzone = "America/Port_of_Spain"),
    
    # Create hourly bin based on AST time
    hour_bin = floor_date(start_datetime_ast, unit = "hour")
  )

####### 3. Getting the Average Glider Position Per Hour #######
glider_hourly <- glider_df %>%
  mutate(hour_bin = floor_date(time_ast, unit = "hour")) %>%
  group_by(hour_bin) %>%
  summarise(
    lat_avg = mean(latitude, na.rm = TRUE),
    lon_avg = mean(longitude, na.rm = TRUE)
  )

####### 4. Join Whale Data with Hourly Position per Hour #######
whale_mapped <- whale_df %>%
  left_join(glider_hourly, by = "hour_bin") %>%
  filter(!is.na(lat_avg) & !is.na(lon_avg))  # keep only those with location data

####### 5. Create the Map ########

#Preparing the basemap here
# install.packages(c("geodata","terra"))  # run once if needed
library(geodata)
library(terra)
library(sf)

# GADM admin-0 (country/territory) polygons — crisp coastlines
usvi_spat <- geodata::gadm("VIR", level = 0, path = tempdir())  # U.S. Virgin Islands
bvi_spat  <- geodata::gadm("VGB", level = 0, path = tempdir())  # British Virgin Islands

usvi <- sf::st_as_sf(usvi_spat) |> sf::st_transform(4326)
bvi  <- sf::st_as_sf(bvi_spat)  |> sf::st_transform(4326)

# Optional automatic label points from the polygons
usvi_lbl <- sf::st_coordinates(sf::st_point_on_surface(sf::st_union(usvi))) |> as.data.frame()
bvi_lbl  <- sf::st_coordinates(sf::st_point_on_surface(sf::st_union(bvi)))  |> as.data.frame()
usvi_label <- data.frame(name = "U.S. Virgin Islands", lon = usvi_lbl$X, lat = usvi_lbl$Y)
bvi_label  <- data.frame(name = "British Virgin Islands", lon = bvi_lbl$X,  lat = bvi_lbl$Y)

boundary_url <- paste0(
  "https://geo.vliz.be/geoserver/MarineRegions/ows",
  "?service=WFS&version=1.0.0&request=GetFeature",
  "&typeName=MarineRegions:eez_boundaries_v11",
  "&outputFormat=application/json"
)

bvi_usvi_boundary <- tryCatch({
  sf::st_read(boundary_url, quiet = TRUE) |>
    dplyr::filter(
      ISO_TER1 %in% c("VI","VIR","VG","VGB") & ISO_TER2 %in% c("VI","VIR","VG","VGB") |
        (grepl("Virgin Islands", TERRITORY1) & grepl("Virgin Islands", TERRITORY2))
    ) |>
    sf::st_make_valid()
}, error = function(e) {
  message("Boundary download failed: ", e$message)
  NULL
})


## upload bathy for maps

library(terra)
library(ncdf4)
library(rerddap)

# bbox = c(west, east, south, north)
get_srtm15 <- function(bbox, server = "https://hfr.marine.rutgers.edu/erddap") {
  info <- rerddap::info("bathymetry_srtm15_v24", url = server)  # SRTM15+ v2.4
  nc <- griddap(info,
                longitude = c(bbox[1], bbox[2]),
                latitude  = c(bbox[3], bbox[4]),
                fields    = "z",     # elevation (m)
                fmt       = "nc")
  r <- rast(nc$summary$filename)
  # Ensure exact crop to your plot window if you want
  r <- crop(r, ext(bbox[1], bbox[2], bbox[3], bbox[4]))
  r
}

# Mission-specific bathymetry window.
bathy_bbox <- if (mission_code == "M6") {
  c(-65.07, -64.63, 18.07, 18.43)
} else {
  c(-65.2, -63.8, 17.0, 18.6)
}
bathy_r <- get_srtm15(bathy_bbox)

# Convert to data.frame for ggplot
bathy_df <- as.data.frame(bathy_r, xy = TRUE, na.rm = TRUE)
names(bathy_df)[3] <- "z"

# Build the track in time order so buffers follow the actual glider path.
track_coordinates <- glider_df %>%
  filter(is.finite(longitude), is.finite(latitude)) %>%
  arrange(time_ast) %>%
  select(longitude, latitude) %>%
  as.matrix()
track_line <- sf::st_sf(
  geometry = sf::st_sfc(sf::st_linestring(track_coordinates), crs = 4326)
)

# Plot the whole map. Select the specific chunk of code depending on whether you want to look at M6 or M7

#Mission 6 Config
island_labels <- data.frame(
  name = c("St. Thomas", "St. John", "St. Croix"),
  lon = c(-64.89, -64.75, -64.8),
  lat = c(18.335, 18.34, 17.73)
)

# Mission 7 config
# island_labels <- data.frame(
#   name = c("St. Thomas", "St. John", "St. Croix"),
#   lon = c(-65, -64.79, -64.8),
#   lat = c(18.27, 18.27, 17.73)
# )

#filter out zeros so they dont appear on map
whale_mapped_nonzero <- whale_mapped %>%
  filter(
    is.finite(num_true_positives_pitchtracked),
    num_true_positives_pitchtracked > 0
  )

mymap <- ggplot() +
  geom_raster(data = bathy_df, aes(x = x, y = y, fill = z)) +
  scale_fill_gradientn(
    colors = c(
      "royalblue4",
      "royalblue3",
      "dodgerblue1",
      "lightskyblue2",
      "grey90"
    ),
    limits = c(min(bathy_df$z, na.rm = TRUE), 0),
    oob = scales::squish,
    name = "Water depth (m)",
    na.value = NA,
    labels = function(x) {
      scales::label_number(
        big.mark = "",
        decimal.mark = "."
      )(abs(x))
    },
    guide = guide_colorbar(
      order = 2,
      title.position = "top",
      title.hjust = 0
    )
  ) +
  geom_contour(data = bathy_df, aes(x = x, y = y, z = z), breaks = c(-50, -200, -1000), color = "gray30", size = 0.3) +
  geom_sf(data = usvi, fill = "gray90", color = "black") +
  geom_sf(data = track_line, color = "gray90", linewidth = 1.2) +
  # Replace/augment land polygons with crisp GADM shapes
  geom_sf(data = usvi, fill = "seagreen", color = "black") +
  geom_sf(data = bvi,  fill = "seagreen", color = "black") +
  
  # Maritime boundary (if it loaded)
  { if (!is.null(bvi_usvi_boundary))
    geom_sf(data = bvi_usvi_boundary, color = "firebrick",
            linetype = "dashed", linewidth = 0.7)
    else NULL } +
  
  # Labels from polygon centroids (or keep your manual ones)
  geom_text(data = bvi_label,  aes(x = lon, y = lat, label = name),
            color = "gray20", size = 3, fontface = "italic") +
  geom_point(
    data = whale_mapped_nonzero,
    aes(x = lon_avg, y = lat_avg, size = num_true_positives_pitchtracked),
    color = "tomato2", alpha = 0.7
  ) + 
  scale_size_area(
    name = "Detections\n(per hour)",
    limits = c(0, 500),
    max_size = 20,
    breaks = c(25, 50, 75, 100),
    guide = guide_legend(
      order = 1,
      title.position = "top",
      title.hjust = 0,
      override.aes = list(
        color = "tomato2",
        alpha = 0.7
      )
    )
  ) +
  coord_sf(
    xlim = if (mission_code == "M6") c(-64.85, -64.65) else c(-65.025, -64),
    ylim = if (mission_code == "M6") c(18.10, 18.20) else c(17.05, 18.2),
    expand = FALSE
  ) +
  labs(
    x = "Longitude",
    y = "Latitude",
    size = "Detections\n(per hour)" #adjust this too
  ) +
  annotation_north_arrow(
    location = "tr",        # top right corner
    which_north = "true",   # use true north
    style = north_arrow_fancy_orienteering(
      line_col = "black",
      fill = c("gray90", "black")
    ),  # there are several styles available
    height = unit(1, "cm"),
    width = unit(1, "cm")
  ) +
  annotation_scale(
    location = "bl",
    width_hint = 0.2,
    style = "ticks",              # "ticks" also available
    text_col = "gray90",
    line_col = "gray90"
  ) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    legend.position = "right",
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 16, hjust = 0.5),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    axis.text.x = element_text(size = 15),
    axis.text.y = element_text(size = 15)
  )

plot(mymap)

# Save correctly named raw hourly-call map.
raw_output_file <- file.path(map_output_dir, paste0("Hourly_Calls_", species_code, "_", mission_code, ".png"))
ggsave(raw_output_file, plot = mymap, width = 10, height = 8, dpi = 600)


####### 6. Kernel Density Estimation of relative detection concentration — NO ISOPLETHS #######

###################
# KDE CONFIGURATION: CHANGE THESE FOR EACH MAP
####################

# Mission and species are selected at the beginning of this script.

species_label <- dplyr::case_when(
  species_code == "MIWH" ~ "Minke Whale",
  species_code == "HUWH" ~ "Humpback Whale",
  TRUE ~ "Whale"
)

mission_label <- dplyr::case_when(
  mission_code == "M6" ~ "Mission 6",
  mission_code == "M7" ~ "Mission 7",
  TRUE ~ mission_code
)

# KDE maps are normalized individually after masking:
# 0 = low relative concentration, 1 = maximum visible value.
# The colorbar is descriptive, NOT comparable in magnitude across maps.
kde_breaks <- c(0, 0.25, 0.50, 0.75, 1.00)

# KDE smoothing
bw_mult <- 0.9

# Corridor half-width around the glider track
buffer_km <- dplyr::case_when(
  mission_code == "M6" ~ 2.0,
  mission_code == "M7" ~ 3.0,
  TRUE ~ 2.0
)

# Output file
kde_output_file <- file.path(
  map_output_dir,
  paste0("KDE_Relative_", species_code, "_", mission_code, ".png")
)

# Legend title
kde_legend_title <- "Relative detection\nconcentration"


# Required packages here
if (!requireNamespace("ks", quietly = TRUE)) install.packages("ks")
if (!requireNamespace("ggnewscale", quietly = TRUE)) install.packages("ggnewscale")
if (!requireNamespace("scales", quietly = TRUE)) install.packages("scales")

library(ks)
library(ggnewscale)
library(scales)


##########
# Points & weights
##########

kde_pts <- whale_mapped %>%
  dplyr::filter(
    is.finite(lon_avg),
    is.finite(lat_avg),
    is.finite(num_true_positives_pitchtracked),
    num_true_positives_pitchtracked > 0
  )

stopifnot(nrow(kde_pts) > 1)

kde_sf  <- sf::st_as_sf(kde_pts, coords = c("lon_avg", "lat_avg"), crs = 4326)
kde_utm <- sf::st_transform(kde_sf, 32620)

XY <- sf::st_coordinates(kde_utm)
wts <- kde_pts$num_true_positives_pitchtracked
total_calls <- sum(wts, na.rm = TRUE)


########
# UTM bbox from map window
########

bbox_ll <- sf::st_as_sfc(
  sf::st_bbox(
    c(
      xmin = bathy_bbox[1],
      xmax = bathy_bbox[2],
      ymin = bathy_bbox[3],
      ymax = bathy_bbox[4]
    ),
    crs = 4326
  )
)

bbox_utm <- sf::st_bbox(sf::st_transform(bbox_ll, 32620))

xmin <- as.numeric(bbox_utm["xmin"])
xmax <- as.numeric(bbox_utm["xmax"])
ymin <- as.numeric(bbox_utm["ymin"])
ymax <- as.numeric(bbox_utm["ymax"])


##########
# 6.3 Bandwidth and KDE
##########

H <- ks::Hpi(XY) * bw_mult

gridsize <- c(200, 200)

kde_res <- ks::kde(
  x = XY,
  H = H,
  w = wts,
  xmin = c(xmin, ymin),
  xmax = c(xmax, ymax),
  gridsize = gridsize,
  binned = TRUE
)


#########
# Make raster and scale KDE values
#########

# ks gives a probability-density surface.
# For the internal pre-normalization calculation, scale by the call
# total and convert m^-2 to km^-2. This is NOT a whale density estimate.
# Displayed values are normalized to 0-1 after masking.
z_mat <- kde_res$estimate * total_calls * 1e6

z_mat <- t(z_mat)
z_mat <- z_mat[nrow(z_mat):1, , drop = FALSE]

xr <- kde_res$eval.points[[1]]
yr <- kde_res$eval.points[[2]]

r_kde <- terra::rast(
  z_mat,
  extent = terra::ext(min(xr), max(xr), min(yr), max(yr)),
  crs = "EPSG:32620"
)


##########
# Optional KDE sanity check
##########

cell_km2 <- prod(terra::res(r_kde)) / 1e6
approx_calls <- sum(terra::values(r_kde), na.rm = TRUE) * cell_km2

message(sprintf(
  "%s %s: Total calls = %.1f; KDE integral ≈ %.1f",
  species_label,
  mission_label,
  total_calls,
  approx_calls
))


#########
# Mask to water and glider-track corridor
##########

track_buf_ll <- sf::st_transform(track_line, 32620) |>
  sf::st_buffer(buffer_km * 1000) |>
  sf::st_transform(4326)

r_kde_ll <- terra::project(r_kde, "EPSG:4326", method = "bilinear")
r_kde_ll <- terra::resample(r_kde_ll, bathy_r, method = "bilinear")

# Ocean only
r_kde_ll <- terra::mask(r_kde_ll, bathy_r < 0)

# Glider corridor only
r_kde_ll <- terra::mask(r_kde_ll, terra::vect(track_buf_ll))

kde_df <- as.data.frame(r_kde_ll, xy = TRUE, na.rm = TRUE)
names(kde_df)[3] <- "kde_raw"

kde_df <- kde_df %>%
  dplyr::filter(is.finite(kde_raw)) %>%
  dplyr::mutate(kde_raw = pmax(kde_raw, 0))

if (nrow(kde_df) == 0 || max(kde_df$kde_raw, na.rm = TRUE) <= 0) {
  stop("No positive KDE values after masking. Check selected mission, species, and map bounds.")
}

# IMPORTANT: normalize only after ocean / track masks are applied.
# This preserves the KDE's spatial pattern but makes the displayed
# values dimensionless and relative to the peak visible on this map.
# Use only cells within the FINAL displayed map extent for normalization.
# This ensures 1.0 actually appears in the visible map.
visible_xlim <- if (mission_code == "M6") c(-64.85, -64.65) else c(-65.025, -63.975)
visible_ylim <- if (mission_code == "M6") c(18.10, 18.20) else c(17.05, 18.2)
visible_kde <- kde_df %>%
  filter(x >= visible_xlim[1], x <= visible_xlim[2],
         y >= visible_ylim[1], y <= visible_ylim[2])
if (nrow(visible_kde) == 0 || max(visible_kde$kde_raw) <= 0) {
  stop("No KDE data in the displayed map extent.")
}
raw_kde_max <- max(visible_kde$kde_raw, na.rm = TRUE)
kde_df <- kde_df %>%
  dplyr::mutate(relative_detection_concentration = kde_raw / raw_kde_max)

message(sprintf(
  "%s %s: normalized relative KDE range = %.3f to %.3f (peak raw value %.4f)",
  species_label, mission_label,
  min(kde_df$relative_detection_concentration),
  max(kde_df$relative_detection_concentration), raw_kde_max
))

##########
# KDE MAP BOUNDS
##########

# Final display window for each mission.
kde_plot_bbox <- if (mission_code == "M6") {
  c(-64.85, -64.65, 18.10, 18.20)
} else {
  c(-65.025, -63.975, 17.05, 18.2)
}

##########
# Plot KDE map with standardized heatmap legend
########

kde_map <- ggplot() +
  
  # Bathymetry
  geom_raster(
    data = bathy_df,
    aes(x = x, y = y, fill = z)
  ) +
  scale_fill_gradientn(
    colors = c(
      "royalblue4",
      "royalblue3",
      "dodgerblue1",
      "lightskyblue2",
      "grey90"
    ),
    limits = c(min(bathy_df$z, na.rm = TRUE), 0),
    oob = scales::squish,
    name = "Water depth (m)",
    labels = function(x) scales::comma(abs(x)),
    na.value = "transparent",
    guide = guide_colorbar(
      order = 2,
      title.position = "top",
      title.hjust = 0,
      barheight = unit(4.2, "cm"),
      barwidth = unit(0.55, "cm"),
      ticks = TRUE
    )
  ) +
  geom_contour(
    data = bathy_df,
    aes(x = x, y = y, z = z),
    breaks = c(-50, -200, -1000),
    color = "gray30",
    size = 0.3
  ) +
  
  ggnewscale::new_scale_fill() +
  
  # KDE surface
  geom_raster(
    data = kde_df,
    aes(x = x, y = y, fill = relative_detection_concentration),
    alpha = 0.85
  ) +
  scale_fill_viridis_c(
    name = kde_legend_title,
    option = "viridis",
    trans = "identity",
    limits = c(0, 1),
    breaks = kde_breaks,
    labels = scales::label_number(accuracy = 0.01),
    oob = scales::squish,
    na.value = "transparent",
    guide = guide_colorbar(
      order = 1,
      title.position = "top",
      title.hjust = 0,
      barheight = unit(4.2, "cm"),
      barwidth = unit(0.55, "cm"),
      ticks = TRUE
    )
  ) +
  
  # Land
  geom_sf(data = usvi, fill = "seagreen", color = "black") +
  geom_sf(data = bvi, fill = "seagreen", color = "black") +
  
  # Optional track line
  # geom_sf(data = track_line, color = "white", linewidth = 0.8) +
  
  coord_sf(
    xlim = c(kde_plot_bbox[1], kde_plot_bbox[2]),
    ylim = c(kde_plot_bbox[3], kde_plot_bbox[4]),
    expand = FALSE
  ) +
  
  labs(
    x = "Longitude",
    y = "Latitude"
  ) +
  
  annotation_north_arrow(
    location = "tl",
    which_north = "true",
    style = north_arrow_fancy_orienteering(
      line_col = "black",
      fill = c("gray90", "black")
    ),
    height = unit(1, "cm"),
    width = unit(1, "cm")
  ) +
  
  annotation_scale(
    location = "bl",
    width_hint = 0.2,
    style = "ticks",
    text_col = "gray90",
    line_col = "gray90"
  ) +
  
  theme_classic() +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    legend.position = "right",
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 10),
    plot.title = element_text(size = 16, hjust = 0.5),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20),
    axis.text.x = element_text(size = 15),
    axis.text.y = element_text(size = 15)
  )


print(kde_map)

ggsave(
  kde_output_file,
  plot = kde_map,
  width = 10,
  height = 8,
  dpi = 600
)