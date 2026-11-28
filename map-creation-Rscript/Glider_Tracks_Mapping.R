###############################################
# Author: Joshua Soll, Ocean Glider Lab, University of the Virgin Islands; joshuasoll440@gmail.com
# Filename: Glider_Tracks_Mapping.R
# Date last modified: March 16, 2026
# Description: A script for the generation of glider tracks from all 8 missions conducted for this project.
###############################################

####### Load libraries ######
library(sf)
library(tidyverse)
library(ggplot2)
library(units)
library(geosphere)
library(RColorBrewer)
library(rnaturalearth)
library(rnaturalearthdata)
library(tigris)
library(lubridate)
library(marmap)
library(purrr)
library(grid)       # unit()
library(mapview)
library(mapedit)
library(ggspatial)
options(tigris_use_cache = TRUE)

## Interactive guard
.need_interactive <- !(interactive() == FALSE)
if (.need_interactive) {
  have_mv  <- requireNamespace("mapview", quietly = TRUE)
  have_me  <- requireNamespace("mapedit", quietly = TRUE)
  if (!have_mv || !have_me) stop("Please install: install.packages(c('mapview','mapedit'))")
  library(mapview); library(mapedit)
}

###### Pull kmz files with data on glider paths #####
kmz_dir <- "map-creation-Rscript/glider_path_kmzs"

###### Helper Functions ####
unzip_kmz <- function(kmz_path) {
  td <- tempfile(pattern = tools::file_path_sans_ext(basename(kmz_path)))
  dir.create(td, showWarnings = FALSE, recursive = TRUE)
  unzip(kmz_path, exdir = td)
  kmls <- list.files(td, pattern = "\\.kml$", full.names = TRUE, recursive = TRUE)
  if (length(kmls) == 0) stop("No KML found inside: ", basename(kmz_path))
  kmls[1]
}


.extract_time <- function(df) {
  cand <- names(df)
  hits <- cand[ grepl("when|time|timestamp|date", cand, ignore.case = TRUE) ]
  if (length(hits) == 0) return(NULL)
  v <- df[[hits[1]]]
  suppressWarnings(lubridate::parse_date_time(v, orders = c(
    "Ymd HMS","Ymd HM","YmdHMS","Ymd",
    "Y-m-d H:M:S","Y-m-d H:M",
    "Y-m-dTH:M:S","Y-m-dTH:M:SZ",
    "mdY HMS","mdY HM"
  )))
}

read_kml_points_ordered <- function(kml_file) {
  dat <- suppressMessages(st_read(kml_file, quiet = TRUE))
  pts <- dat %>% dplyr::filter(as.character(st_geometry_type(.)) == "POINT")
  if (nrow(pts) < 2) return(NULL)
  if (is.na(st_crs(pts))) st_crs(pts) <- 4326
  if (st_crs(pts)$epsg != 4326) pts <- st_transform(pts, 4326)
  
  tt <- .extract_time(pts)
  if (!is.null(tt)) pts <- pts %>% mutate(.t = tt) %>% arrange(.t)
  else pts <- pts %>% mutate(.t = NA_real_)
  
  # drop exact duplicate coords
  xy <- st_coordinates(pts)[, c("X","Y")]
  n  <- nrow(xy)
  dup <- c(FALSE, apply(xy[-1, , drop=FALSE] == xy[-n, , drop=FALSE], 1, all))
  if (any(dup)) pts <- pts[!dup, ]
  pts
}

build_line <- function(pts_sf) {
  xy <- st_coordinates(pts_sf)[, c("X","Y")]
  st_sf(geometry = st_sfc(st_linestring(xy), crs = 4326))
}

manual_trim_points <- function(pts_sf, preview = TRUE) {
  stopifnot(requireNamespace("mapview"), requireNamespace("mapedit"))
  pts_sf$idx <- seq_len(nrow(pts_sf))
  mv <- mapview::mapview(pts_sf, zcol = "idx", legend = FALSE)
  message("\nUse the point tool, click where the tow/tail begins, then click 'Done' at the bottom.")
  drawn <- mapedit::drawFeatures(mv)
  if (is.null(drawn) || nrow(drawn) == 0) stop("No point drawn; aborting manual trim.")
  cut_lonlat <- st_coordinates(st_transform(drawn, 4326))[1, 1:2]
  d_m <- geosphere::distHaversine(st_coordinates(pts_sf)[,1:2], cut_lonlat)
  cut_at <- which.min(d_m)
  keep_idx <- seq_len(max(1, cut_at - 1))
  pts_keep <- pts_sf[keep_idx, ]
  if (preview) {
    mapview::mapview(list(
      "Kept points"   = pts_keep,
      "Dropped tail"  = pts_sf[-keep_idx, ]
    ), legend = FALSE)
  }
  pts_keep
}

prefer_cleaned_kmz <- function(base_name, dir_path) {
  cleaned  <- file.path(dir_path, paste0(base_name, "_cleaned.kmz"))
  original <- file.path(dir_path, paste0(base_name, ".kmz"))
  if (file.exists(cleaned)) cleaned else original
}

calculate_line_length_km <- function(track_sf) {
  if (st_crs(track_sf)$epsg != 4326) track_sf <- st_transform(track_sf, 4326)
  st_length(track_sf) %>% set_units("km") %>% drop_units()
}

## -------- Basemap --------
territories <- tigris::states(cb = TRUE, year = 2022, class = "sf")
pr_usvi <- territories[territories$STUSPS %in% c("PR", "VI"), ]

## -------- Missions --------
mission5_name <- "UVI2_GMK_1"
mission7_name <- "UVI2_AroundSTX_20250306"
missions_needing_trim <- c(mission5_name, mission7_name)
write_clean_kmz <- TRUE

## -------- Discover missions from originals AND cleaned --------
all_kmz <- list.files(kmz_dir, pattern = "\\.kmz$", full.names = TRUE)

# Strip the _cleaned suffix from basenames to get canonical mission names
strip_cleaned <- function(f) sub("_cleaned$", "", tools::file_path_sans_ext(basename(f)))

# Unique canonical mission names present in the folder (works even if only _cleaned exists)
base_names <- unique(strip_cleaned(all_kmz))


## -------- Read, trim (if needed), assemble --------
all_tracks <- map_dfr(seq_along(base_names), function(i) {
  base <- base_names[i]
  
  # choose file to use (prefer cleaned if present)
  kmz_use <- prefer_cleaned_kmz(base, kmz_dir)
  kml     <- unzip_kmz(kmz_use)
  
  if (base %in% missions_needing_trim && .need_interactive && !grepl("_cleaned\\.kmz$", basename(kmz_use))) {
    # manual trim this mission (first time only)
    pts <- read_kml_points_ordered(kml)
    if (is.null(pts)) { message("No points found for: ", basename(kmz_use)); return(NULL) }
    pts_keep <- manual_trim_points(pts, preview = TRUE)
    track <- build_line(pts_keep)
    
    if (isTRUE(write_clean_kmz)) {
      out_kml <- file.path(tempdir(), paste0(base, "_cleaned.kml"))
      suppressWarnings(st_write(pts_keep, out_kml, driver = "KML", delete_dsn = TRUE, quiet = TRUE))
      out_kmz <- file.path(kmz_dir, paste0(base, "_cleaned.kmz"))
      old_wd <- getwd(); setwd(dirname(out_kml)); on.exit(setwd(old_wd), add = TRUE)
      utils::zip(zipfile = out_kmz, files = basename(out_kml))
      message("Wrote cleaned KMZ: ", out_kmz)
    }
  } else {
    # straight build
    pts <- read_kml_points_ordered(kml)
    if (is.null(pts)) { message("No points found for: ", basename(kmz_use)); return(NULL) }
    track <- build_line(pts)
  }
  
  distance <- calculate_line_length_km(track)
  track$glider_name <- base          # ALWAYS the canonical mission name
  track$distance_km <- distance
  track
})

## -------- Labels (only for missions present) --------
label_master <- c(
  "UVI1_PR_W_Southside_1"      = "Mission 1",
  "UVI1_PR_E_Southside_1"      = "Mission 2",
  "UVI1_PR_W_Northside_1"      = "Mission 3",
  "UVI1_PR_E_Northside_1"      = "Mission 4",
  "UVI2_GMK_1"                 = "Mission 5",
  "UVI2_TS_South_20250211"     = "Mission 6",
  "UVI2_AroundSTX_20250306"    = "Mission 7",
  "UVI1_TS_STX_GRAM_20250318"  = "Mission 8"
)
present <- sort(unique(all_tracks$glider_name))
glider_labels <- label_master[present]

# order in your preferred sequence but keep only present ones
ordered_names <- c(
  "UVI1_PR_W_Southside_1",
  "UVI1_PR_E_Southside_1",
  "UVI1_PR_W_Northside_1",
  "UVI1_PR_E_Northside_1",
  "UVI2_GMK_1",
  "UVI2_TS_South_20250211",
  "UVI2_AroundSTX_20250306",
  "UVI1_TS_STX_GRAM_20250318"
)
ordered_names <- ordered_names[ordered_names %in% present]
all_tracks$glider_name <- factor(all_tracks$glider_name, levels = ordered_names)

## -------- Bathymetry (convert -z to positive meters for legend) --------
bathy <- getNOAA.bathy(lon1 = -68, lon2 = -63.8, lat1 = 17, lat2 = 19, resolution = 1)
bathy_df <- fortify.bathy(bathy) %>% mutate(depth_pos = pmax(0, -z))

### plot everything with custom colors
# ---- Custom palette + legend order (put this right before the plot) ----
colset <- c("tomato1","khaki1","lawngreen","plum2","orange4","black","cyan1","gold")

# Your preferred mission order (keep as-is, we'll subset to what's present)
ordered_names <- c(
  "UVI1_PR_W_Southside_1",
  "UVI1_PR_E_Southside_1",
  "UVI1_PR_W_Northside_1",
  "UVI1_PR_E_Northside_1",
  "UVI2_GMK_1",
  "UVI2_TS_South_20250211",
  "UVI2_AroundSTX_20250306",
  "UVI1_TS_STX_GRAM_20250318"
)

# Only include missions that actually exist in the data, in that order
present <- ordered_names[ordered_names %in% unique(as.character(all_tracks$glider_name))]

# Lock factor order to `present`
all_tracks$glider_name <- factor(all_tracks$glider_name, levels = present)

# Name your colors by the levels and recycle if needed
pal <- setNames(rep_len(colset, length(present)), present)

# Labels in the same order
labels_use <- glider_labels[present]

# -------------------- PLOT (replace your current block with this) --------------------
p <- ggplot() +
  geom_raster(data = bathy_df, aes(x = x, y = y, fill = depth_pos)) +
  scale_fill_gradientn(
    colours = c("lightskyblue2","dodgerblue1","royalblue2","royalblue3","royalblue4"),
    limits  = c(0, 6000),
    breaks  = seq(0, 6000, 2000),
    labels  = scales::label_number(accuracy = 1, big.mark = ""),  # <- no space/comma
    name    = "Depth (m)",
    oob     = scales::squish
  ) +
  guides(fill = guide_colorbar(reverse = TRUE)) +
  geom_contour(data = bathy_df, aes(x = x, y = y, z = z),
               breaks = c(-50, -200, -1000), color = "gray20", size = 0.3) +
  geom_sf(data = pr_usvi, fill = "gray90", color = "black") +
  geom_sf(data = all_tracks, aes(color = glider_name), linewidth = 1.25) +
  coord_sf(xlim = c(-68, -63.8), ylim = c(17, 19), expand = FALSE) +
  
  ## scale bar + north arrow
  ggspatial::annotation_scale(
    location  = "bl",
    width_hint = 0.25,
    style     = "ticks",
    line_col  = "gray90",
    text_col  = "gray90",
    pad_x     = unit(0.15, "in"),
    pad_y     = unit(0.15, "in")
  ) +
  ggspatial::annotation_north_arrow(
    location   = "tl",
    which_north = "true",
    height     = unit(1.1, "cm"),
    width      = unit(1.1, "cm"),
    style      = ggspatial::north_arrow_fancy_orienteering(
      fill     = c("gray90", "black"),
      line_col = "black"
    ),
    pad_x      = unit(0.15, "in"),
    pad_y      = unit(0.15, "in")
  ) +
  
  labs(
    title = "All Glider Tracks - USVI and Puerto Rico",
    color = "Glider Track",
    fill  = "Depth (m)",
    x = "Longitude",
    y = "Latitude"
  ) +
  # >>> Custom track colors + ordered legend <<<
  scale_color_manual(
    values = pal,       # your palette, named by factor levels
    breaks = present,   # enforce legend order
    labels = labels_use # matching labels
  ) +
  guides(
    color = guide_legend(override.aes = list(linewidth = 3)),
    fill  = guide_colorbar(
      direction = "vertical",
      reverse   = TRUE,      # 0 at the TOP
      barheight = unit(90, "pt"),
      title.position = "top",
      title.hjust = 0.5
    )
  ) +
  theme_classic() +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    legend.position = "right",   # moves BOTH legends off the map
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 9),
    plot.title   = element_text(size = 16, hjust = 0.5)
  )

print(p)


## -------- Save --------
ggsave("/Users/JoshSoll/Desktop/Glider_Lab/Glider_Coding/RCoding/GliderMapping/CompleteMaps/V5_allglidertracks_highres.png", plot = p,
       width = 12, height = 8, dpi = 600)
