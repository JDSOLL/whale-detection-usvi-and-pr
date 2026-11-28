##################
#title: V4_Whale_activity_map_betterbathy.R
#Author: Joshua Soll
#Description: For both mission 6 and 7 where whales were detected, plot call density maps and kernel density estimator maps. This is the Final and official code for these plots.
##################

# Load Libaries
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
#Load netCDF4 file
#AroundSTX 20250306 Mission
nc <- nc_open("/Users/JoshSoll/Desktop/Glider_Lab/Glider_Coding/RCoding/GliderMapping/ncfiles/UVI2_AroundSTX_20250306_TimeSeries.nc")

#TS South 20250211 Mission
# nc <- nc_open("/Users/JoshSoll/Desktop/Glider_Lab/Glider_Coding/RCoding/GliderMapping/ncfiles/UVI2_TS_South_20250211_TimeSeries.nc")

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

# Optional step: filter time range in dataset (may be some time artifacts at start or end)
# AroundSTX mission filtering
start_time <- as.POSIXct("2025-03-06 16:57:46", tz = "America/Port_of_Spain")
end_time   <- as.POSIXct("2025-03-24 08:13:18", tz = "America/Port_of_Spain")

# TS_South mission filtering
# start_time <- as.POSIXct("2025-02-11 09:26:37", tz = "America/Port_of_Spain")
# end_time   <- as.POSIXct("2025-03-04 013:17:47", tz = "America/Port_of_Spain")

glider_df <- glider_df %>%
  filter(time_ast >= start_time & time_ast <= end_time)

######## 2. Whale Call Count Data CSV Prep ######

# Read the whale detection CSV
# Humpback whale data, AroundSTX mission
whale_df <- read.csv("/Users/JoshSoll/Desktop/Glider_Lab/Glider_Coding/RCoding/Whale_Analysis/UVI2_Around_STX_20250306_HUWH.csv", stringsAsFactors = FALSE)

#Minke whale data, AroundSTX mission
#whale_df <- read.csv("/Users/JoshSoll/Desktop/Glider_Lab/Glider_Coding/RCoding/Whale_Analysis/UVI2_AroundSTX_20250306_MIWH_HOURLYCOUNT.csv", stringsAsFactors = FALSE)

#Humpback whale data, TS South mission
#whale_df <- read.csv("/Users/JoshSoll/Desktop/Glider_Lab/Glider_Coding/RCoding/Whale_Analysis/UVI2_TS_South_20250211_HUWH.csv", stringsAsFactors = FALSE)

#minke whale data, TS South mission
# whale_df <- read.csv("/Users/JoshSoll/Desktop/Glider_Lab/Glider_Coding/RCoding/Whale_Analysis/UVI2_TS_South_20250211_MIWH_HOURLYCOUNT.csv", stringsAsFactors = FALSE)

# Parse and convert from UTC to AST
whale_df <- whale_df %>%
  mutate(
    # Combine date and time, explicitly set tz = "UTC"
    start_datetime_utc = mdy_hms(paste(start_date, start_time), tz = "UTC"),
    end_datetime_utc   = mdy_hms(paste(end_date, end_time), tz = "UTC"),
    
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

#Mission 7 map window
bathy_bbox <- c(-65.2, -63.8, 17.0, 18.6)
bathy_r <- get_srtm15(bathy_bbox)

# Mission 6 map window
# bathy_bbox <- c(-65.07, -64.63, 18.07, 18.43)
# bathy_r <- get_srtm15(bathy_bbox)

# Convert to data.frame for ggplot
bathy_df <- as.data.frame(bathy_r, xy = TRUE, na.rm = TRUE)
names(bathy_df)[3] <- "z"

# Then replace your bathy layers:
# geom_raster(data = bathy_df, aes(x = x, y = y, fill = z)) +
# geom_contour(data = bathy_df, aes(x = x, y = y, z = z), breaks = c(-50, -200, -1000), ...)


# Generate the glider's tracklines
track_line <- glider_df %>%
  select(longitude, latitude) %>%
  distinct() %>%
  st_as_sf(coords = c("longitude", "latitude"), crs = 4326) %>%
  summarise(geometry = st_combine(geometry)) %>%
  st_cast("LINESTRING")

# Plot the whole map
# Mission 7 config
island_labels <- data.frame(
  name = c("St. Thomas", "St. John", "St. Croix"),
  lon = c(-65, -64.79, -64.8),
  lat = c(18.27, 18.27, 17.73)
)

#Mission 6 Config
# island_labels <- data.frame(
#   name = c("St. Thomas", "St. John", "St. Croix"),
#   lon = c(-64.89, -64.75, -64.8),
#   lat = c(18.335, 18.34, 17.73)
# )

#Mission 7 config
# territory_label <- data.frame(
#   name = "U.S. Virgin Islands",
#   lon = -64.55,
#   lat = 18.55
# )

#mission 6 config
# territory_label <- data.frame(
#   name = "U.S. Virgin Islands",
#   lon = -64.8,
#   lat = 18.405
# )

mymap <- ggplot() +
  geom_raster(data = bathy_df, aes(x = x, y = y, fill = z)) +
  scale_fill_gradientn(
    #colors  = c("navy","blue","skyblue"),
    colors = c("royalblue4", "royalblue3", "dodgerblue1", "lightskyblue2", "grey90"),
    limits  = c(min(bathy_df$z, na.rm = TRUE), 0),
    oob     = scales::squish,
    name    = "Water Depth (m)",
    na.value = NA,
    labels  = function(x) scales::label_number(big.mark = "", decimal.mark = ".")(abs(x))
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
    data = whale_mapped,
    aes(x = lon_avg, y = lat_avg, size = num_true_positives_pitchtracked),
    color = "tomato2", alpha = 0.7
  ) + # bounds for AroundSTX mission below
coord_sf(xlim = c(-65.2, -63.9), ylim = c(17, 18.6), expand = FALSE)  + #bounds for TS South mission in line below
  #coord_sf(xlim = c(-65.07, -64.63), ylim = c(18.07, 18.43), expand = FALSE) + # zoomed in TS South below
  #coord_sf(xlim = c(-65.1, -64.6), ylim = c(18.10, 18.42), expand = FALSE) +
  labs(
    x = "Longitude",
    y = "Latitude",
    size = "Humpback Whale \nDetections (per hour)" #adjust this too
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
  geom_text(data = island_labels, aes(x = lon, y = lat, label = name),
            color = "gray20", size = 3, fontface = "italic") +
  theme_classic() +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    plot.title = element_text(size = 16, hjust = 0.5)
  )

plot(mymap)

#Save the plot above 
# HUWHs mission 6 or 7
ggsave("/Users/JoshSoll/Desktop/Glider_Lab/Glider_Coding/RCoding/GliderMapping/CompleteMaps/FINAL_MIWHMap_UVI2_Mission6.png", plot = mymap, width = 10, height = 8, dpi = 600)

#MIWHs mission 6 or 7
#ggsave("/Users/JoshSoll/Desktop/Glider_Lab/Glider_Coding/RCoding/GliderMapping/CompleteMaps/FINAL_MIWHMap_Mission7.png", plot = mymap, width = 10, height = 8, dpi = 600)


####### 6. Kernel Density Estimation of detections (calls per km^2) — NO ISOPLETHS #######

# knobs
bw_mult   <- 0.9       # >1 smoother, <1 sharper
buffer_km <- 5.0         # corridor half-width around the track. 2 km for M6 and 5 for M7 at the moment. ADJUST THIS

if (!requireNamespace("ks", quietly = TRUE)) install.packages("ks")
if (!requireNamespace("ggnewscale", quietly = TRUE)) install.packages("ggnewscale")
if (!requireNamespace("scales", quietly = TRUE)) install.packages("scales")
library(ks); library(ggnewscale); library(scales)

# 6.1 points + weights (detections with positions)
kde_pts <- whale_mapped %>%
  dplyr::filter(is.finite(lon_avg), is.finite(lat_avg),
                is.finite(num_true_positives_pitchtracked),
                num_true_positives_pitchtracked > 0)
stopifnot(nrow(kde_pts) > 1)

kde_sf  <- sf::st_as_sf(kde_pts, coords = c("lon_avg","lat_avg"), crs = 4326)
kde_utm <- sf::st_transform(kde_sf, 32620)                 # meters
XY      <- sf::st_coordinates(kde_utm)
wts     <- kde_pts$num_true_positives_pitchtracked
total_calls <- sum(wts, na.rm = TRUE)

# 6.2 UTM bbox from map window
bbox_ll  <- sf::st_as_sfc(sf::st_bbox(c(xmin=bathy_bbox[1], xmax=bathy_bbox[2],
                                        ymin=bathy_bbox[3], ymax=bathy_bbox[4]), crs=4326))
bbox_utm <- sf::st_bbox(sf::st_transform(bbox_ll, 32620))
xmin <- as.numeric(bbox_utm["xmin"]); xmax <- as.numeric(bbox_utm["xmax"])
ymin <- as.numeric(bbox_utm["ymin"]); ymax <- as.numeric(bbox_utm["ymax"])

# 6.3 bandwidth and KDE (weights only used in kde())
H <- ks::Hpi(XY) * bw_mult
gridsize <- c(200, 200)
kde_res <- ks::kde(
  x = XY, H = H, w = wts,
  xmin = c(xmin, ymin), xmax = c(xmax, ymax),
  gridsize = gridsize, binned = TRUE
)

# 6.4 make raster with correct orientation; scale to calls/km^2
# note: ks gives a probability density; multiply by total_calls to get calls/m^2,
# then by 1e6 to get calls/km^2.
z_mat <- kde_res$estimate * total_calls * 1e6
z_mat <- t(z_mat)                                # rows = y, cols = x
z_mat <- z_mat[nrow(z_mat):1, , drop = FALSE]    # flip vertically (top row first)

xr <- kde_res$eval.points[[1]]; yr <- kde_res$eval.points[[2]]
r_kde <- terra::rast(z_mat,
                     extent = terra::ext(min(xr), max(xr), min(yr), max(yr)),
                     crs = "EPSG:32620")

# 6.5 (optional sanity check): integral ≈ total calls
cell_km2 <- prod(terra::res(r_kde)) / 1e6
approx_calls <- sum(terra::values(r_kde), na.rm = TRUE) * cell_km2
message(sprintf("Total calls = %.1f; KDE integral ≈ %.1f", total_calls, approx_calls))

# 6.6 mask to water & track corridor, then project for plotting
track_buf_ll <- sf::st_transform(track_line, 32620) |>
  sf::st_buffer(buffer_km * 1000) |>
  sf::st_transform(4326)

r_kde_ll <- terra::project(r_kde, "EPSG:4326", method = "bilinear")
r_kde_ll <- terra::resample(r_kde_ll, bathy_r, method = "bilinear")
r_kde_ll <- terra::mask(r_kde_ll, bathy_r < 0)                 # ocean only
r_kde_ll <- terra::mask(r_kde_ll, terra::vect(track_buf_ll))   # corridor only

kde_df <- as.data.frame(r_kde_ll, xy = TRUE, na.rm = TRUE)
names(kde_df)[3] <- "calls_km2"

# 6.7 plot (NO isopleths)
kde_map <- ggplot() +
  # bathymetry (comma-separated positive depths)
  geom_raster(data = bathy_df, aes(x = x, y = y, fill = z)) +
  scale_fill_gradientn(
    colors  = c("royalblue4","royalblue3","dodgerblue1","lightskyblue2","grey90"),
    limits  = c(min(bathy_df$z, na.rm = TRUE), 0),
    oob     = scales::squish,
    name    = "Water Depth (m)",
    labels  = function(x) scales::comma(abs(x)),
    guide   = guide_colorbar(order = 2)
  ) +
  geom_contour(data = bathy_df, aes(x = x, y = y, z = z),
               breaks = c(-50, -200, -1000), color = "gray30", size = 0.3) +
  
  ggnewscale::new_scale_fill() +
  
  # KDE surface only
  geom_raster(data = kde_df, aes(x = x, y = y, fill = calls_km2), alpha = 0.85) +
  scale_fill_viridis_c(name = "Humpback Whale \nCalls per km²", trans = "sqrt", guide   = guide_colorbar(order = 1)) +
  
  # land, track, detections, and island labels
  geom_sf(data = usvi, fill = "seagreen", color = "black") +
  geom_sf(data = bvi,  fill = "seagreen", color = "black") +
  # geom_sf(data = track_line, color = "white", linewidth = 1.0) +
  # geom_point(data = kde_pts, aes(lon_avg, lat_avg, size = num_true_positives_pitchtracked),
  #            color = "gold", alpha = 0.9, show.legend = TRUE) +
  # geom_text(data = island_labels, aes(x = lon, y = lat, label = name),
  #           color = "gray20", size = 3, fontface = "italic") +
  # scale_size_continuous(
  #   name  = "Humpback Whale Detections (per hour)",  # legend title
  #   range = c(1.5, 6)                      # point-size range on the map
  # ) +
  guides(
    size = guide_legend(order = 1, override.aes = list(color = "gold"))
  ) +
  coord_sf(xlim = c(bathy_bbox[1], bathy_bbox[2]),
           ylim = c(bathy_bbox[3], bathy_bbox[4]), expand = FALSE) +
  labs(
       x = "Longitude",
       y = "Latitude") +
  annotation_north_arrow(location = "tl", which_north = "true",
                         style = north_arrow_fancy_orienteering(
                           line_col = "black", fill = c("gray90","black")),
                         height = unit(1,"cm"), width = unit(1,"cm")) +
  annotation_scale(location = "bl", width_hint = 0.2, style = "ticks",
                   text_col = "gray90", line_col = "gray90") +
  theme_classic() +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    plot.title = element_text(size = 16, hjust = 0.5)
  )

print(kde_map)

ggsave("/Users/JoshSoll/Desktop/Glider_Lab/Glider_Coding/RCoding/GliderMapping/CompleteMaps/KDEs/FINAL_KDE_HUWH_Mission7.png",
       plot = kde_map, width = 10, height = 8, dpi = 600)


#########TEST, get rid of grey NaN boxes in plots where exist
####### 6. Kernel Density Estimation of detections (calls per km^2) — NO ISOPLETHS #######

# knobs
bw_mult   <- 0.9       # >1 smoother, <1 sharper
buffer_km <- 2.0         # corridor half-width around the track. 2 km for M6 and 5 for M7 at the moment. ADJUST THIS

if (!requireNamespace("ks", quietly = TRUE)) install.packages("ks")
if (!requireNamespace("ggnewscale", quietly = TRUE)) install.packages("ggnewscale")
if (!requireNamespace("scales", quietly = TRUE)) install.packages("scales")
library(ks); library(ggnewscale); library(scales)

# 6.1 points + weights (detections with positions)
kde_pts <- whale_mapped %>%
  dplyr::filter(is.finite(lon_avg), is.finite(lat_avg),
                is.finite(num_true_positives_pitchtracked),
                num_true_positives_pitchtracked > 0)
stopifnot(nrow(kde_pts) > 1)

kde_sf  <- sf::st_as_sf(kde_pts, coords = c("lon_avg","lat_avg"), crs = 4326)
kde_utm <- sf::st_transform(kde_sf, 32620)                 # meters
XY      <- sf::st_coordinates(kde_utm)
wts     <- kde_pts$num_true_positives_pitchtracked
total_calls <- sum(wts, na.rm = TRUE)

# 6.2 UTM bbox from map window
bbox_ll  <- sf::st_as_sfc(sf::st_bbox(c(xmin=bathy_bbox[1], xmax=bathy_bbox[2],
                                        ymin=bathy_bbox[3], ymax=bathy_bbox[4]), crs=4326))
bbox_utm <- sf::st_bbox(sf::st_transform(bbox_ll, 32620))
xmin <- as.numeric(bbox_utm["xmin"]); xmax <- as.numeric(bbox_utm["xmax"])
ymin <- as.numeric(bbox_utm["ymin"]); ymax <- as.numeric(bbox_utm["ymax"])

# 6.3 bandwidth and KDE (weights only used in kde())
H <- ks::Hpi(XY) * bw_mult
gridsize <- c(200, 200)
kde_res <- ks::kde(
  x = XY, H = H, w = wts,
  xmin = c(xmin, ymin), xmax = c(xmax, ymax),
  gridsize = gridsize, binned = TRUE
)

# 6.4 make raster with correct orientation; scale to calls/km^2
# note: ks gives a probability density; multiply by total_calls to get calls/m^2,
# then by 1e6 to get calls/km^2.
z_mat <- kde_res$estimate * total_calls * 1e6
z_mat <- t(z_mat)                                # rows = y, cols = x
z_mat <- z_mat[nrow(z_mat):1, , drop = FALSE]    # flip vertically (top row first)

xr <- kde_res$eval.points[[1]]; yr <- kde_res$eval.points[[2]]
r_kde <- terra::rast(z_mat,
                     extent = terra::ext(min(xr), max(xr), min(yr), max(yr)),
                     crs = "EPSG:32620")

# 6.5 (optional sanity check): integral ≈ total calls
cell_km2 <- prod(terra::res(r_kde)) / 1e6
approx_calls <- sum(terra::values(r_kde), na.rm = TRUE) * cell_km2
message(sprintf("Total calls = %.1f; KDE integral ≈ %.1f", total_calls, approx_calls))

# 6.6 mask to water & track corridor, then project for plotting
track_buf_ll <- sf::st_transform(track_line, 32620) |>
  sf::st_buffer(buffer_km * 1000) |>
  sf::st_transform(4326)

r_kde_ll <- terra::project(r_kde, "EPSG:4326", method = "bilinear")
r_kde_ll <- terra::resample(r_kde_ll, bathy_r, method = "bilinear")
r_kde_ll <- terra::mask(r_kde_ll, bathy_r < 0)                 # ocean only
r_kde_ll <- terra::mask(r_kde_ll, terra::vect(track_buf_ll))   # corridor only

kde_df <- as.data.frame(r_kde_ll, xy = TRUE, na.rm = TRUE)
names(kde_df)[3] <- "calls_km2"

# Clean surface values for plotting under sqrt() transform
kde_df <- kde_df %>%
  dplyr::mutate(
    # convert non-finite (NaN/Inf) to NA so they can be transparent
    calls_km2 = dplyr::if_else(is.finite(calls_km2), calls_km2, NA_real_),
    # clamp tiny negatives from interpolation to 0
    calls_km2 = pmax(calls_km2, 0)
  )

kde_max <- max(kde_df$calls_km2, na.rm = TRUE)


# 6.7 plot (NO isopleths)
kde_map <- ggplot() +
  # bathymetry (comma-separated positive depths)
  geom_raster(data = bathy_df, aes(x = x, y = y, fill = z)) +
  scale_fill_gradientn(
    colors  = c("royalblue4","royalblue3","dodgerblue1","lightskyblue2","grey90"),
    limits  = c(min(bathy_df$z, na.rm = TRUE), 0),
    oob     = scales::squish,
    name    = "Water Depth (m)",
    labels  = function(x) scales::comma(abs(x)),
    na.value = "transparent"
  ) +
  geom_contour(data = bathy_df, aes(x = x, y = y, z = z),
               breaks = c(-50, -200, -1000), color = "gray30", size = 0.3) +
  
  ggnewscale::new_scale_fill() +
  
  # KDE surface only
  geom_raster(data = kde_df, aes(x = x, y = y, fill = calls_km2), alpha = 0.85) +
  scale_fill_viridis_c(
    name   = "Minke Whale \nCalls per km²",
    trans  = "sqrt",
    limits = c(0, kde_max),
    oob    = scales::squish,   # keep anything outside limits in-bounds
    na.value = "transparent"   # hide NA cells
  ) +
  
  # land, track, detections, and island labels
  geom_sf(data = usvi, fill = "seagreen", color = "black") +
  geom_sf(data = bvi,  fill = "seagreen", color = "black") +
  # geom_sf(data = track_line, color = "white", linewidth = 1.0) +
  # geom_point(data = kde_pts, aes(lon_avg, lat_avg, size = num_true_positives_pitchtracked),
  #            color = "gold", alpha = 0.9, show.legend = TRUE) +
  # geom_text(data = island_labels, aes(x = lon, y = lat, label = name),
  #           color = "gray20", size = 3, fontface = "italic") +
  # scale_size_continuous(
  #   name  = "Humpback Whale Detections (per hour)",  # legend title
  #   range = c(1.5, 6)                      # point-size range on the map
  # ) +
  guides(
    size = guide_legend(order = 1, override.aes = list(color = "gold"))
  ) +
  coord_sf(xlim = c(bathy_bbox[1], bathy_bbox[2]),
           ylim = c(bathy_bbox[3], bathy_bbox[4]), expand = FALSE) +
  labs(
    x = "Longitude",
    y = "Latitude") +
  annotation_north_arrow(location = "tl", which_north = "true",
                         style = north_arrow_fancy_orienteering(
                           line_col = "black", fill = c("gray90","black")),
                         height = unit(1,"cm"), width = unit(1,"cm")) +
  annotation_scale(location = "bl", width_hint = 0.2, style = "ticks",
                   text_col = "gray90", line_col = "gray90") +
  theme_classic() +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    plot.title = element_text(size = 16, hjust = 0.5)
  )

print(kde_map)

ggsave("/Users/JoshSoll/Desktop/Glider_Lab/Glider_Coding/RCoding/GliderMapping/CompleteMaps/KDEs/FINAL_KDE_MIWH_Mission6.png",
       plot = kde_map, width = 10, height = 8, dpi = 600)
