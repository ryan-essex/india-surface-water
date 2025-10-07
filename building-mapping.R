
pacman::p_load(rgee, terra, sf, tidyverse, exactextractr, rayshader, osmdata)

# 0) Point reticulate to the *exact* Python you used before (no "...")
Sys.setenv(RETICULATE_PYTHON =
             "C:/Users/ryan_/AppData/Local/R/cache/R/reticulate/uv/cache/archive-v0/WDOO-6LGVUS-mo-C-7WAs/Scripts/python.exe")

# 1) Tell EE to use Application Default Credentials (ADC)
Sys.setenv(GOOGLE_APPLICATION_CREDENTIALS =
             "C:/Users/ryan_/AppData/Roaming/gcloud/application_default_credentials.json")

library(reticulate)
py_config()  # sanity check the Python path

# 2) Use the Python EE client directly (skip rgee auth entirely)
ee <- import("ee")
ee$Initialize(project = "building-mapping-trial")

# 3) Smoke tests (should print outputs if all good)
print( ee$Image("JRC/GSW1_4/GlobalSurfaceWater")$bandNames()$getInfo() )
print( ee$Number(1)$add(41)$getInfo() )

###########################################################################

# 0) Packages -------------------------------------------------
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(reticulate, googledrive, sf, terra, tidyverse, exactextractr, rayshader, osmdata)

# 1) EE (Python) via ADC --------------------------------------
# Make sure ADC is set (this file is created by `gcloud auth application-default login`)
# Sys.setenv(GOOGLE_APPLICATION_CREDENTIALS = "C:/Users/ryan_/AppData/Roaming/gcloud/application_default_credentials.json")

proj_id <- "building-mapping-trial"

library(reticulate)
ee <- import("ee")
ee$Initialize(project = proj_id)

# 2) Area of interest (1 km circle around point) ---------------
lat <- 19.0623444
lon <- 72.8650271
buf_km <- 1

cents  <- sf::st_as_sf(data.frame(lat=lat, lon=lon), coords = c("lon","lat"), crs = 4326)
circle <- sf::st_buffer(sf::st_transform(cents, 3857), buf_km*1000) |> sf::st_transform(4326)
bbox   <- sf::st_bbox(circle)

city_bounds <- ee$Geometry$Rectangle(
  c(bbox[["xmin"]], bbox[["ymin"]], bbox[["xmax"]], bbox[["ymax"]]),
  geodetic = TRUE, proj = "EPSG:4326"
)

# 3) Open Buildings (temporal) -> median height/presence -------
ob_col <- ee$ImageCollection("GOOGLE/Research/open-buildings-temporal/v1")$
  filterBounds(city_bounds)

# Median is simple & robust (no string prefixes to manage)
height_img   <- ob_col$select("building_height")$median()$toFloat()$rename("building_height")$clip(city_bounds)
presence_img <- ob_col$select("building_presence")$median()$toFloat()$rename("building_presence")$clip(city_bounds)

buildings_img <- height_img$addBands(presence_img)

# 4) Export (EE -> Drive) -------------------------------------
folder_name  <- "ee_buildings_exports"
file_prefix  <- sprintf("mumbai_ob_%dkm", buf_km)

img_task <- ee$batch$Export$image$toDrive(
  image          = buildings_img,
  description    = paste0("export_", file_prefix),
  folder         = folder_name,
  fileNamePrefix = file_prefix,
  region         = city_bounds,
  scale          = 10L,                # OB is at 10 m
  fileFormat     = "GeoTIFF",
  formatOptions  = dict(cloudOptimized = TRUE),
  maxPixels      = as.double(5e8),     # plenty
  fileDimensions = c(2048L, 2048L)     # tile-friendly
)
img_task$start()

# 5) (Optional) export polygons (confidence-filtered) ----------
conf_min <- 0.7
ob_poly <- ee$FeatureCollection("GOOGLE/Research/open-buildings/v3/polygons")$
  filterBounds(city_bounds)$
  filter(ee$Filter$gte("confidence", conf_min))$
  limit(5000L)

poly_task <- ee$batch$Export$table$toDrive(
  collection     = ob_poly,
  description    = paste0("export_polys_", file_prefix),
  folder         = folder_name,
  fileNamePrefix = paste0(file_prefix, "_polys"),
  fileFormat     = "GeoJSON"
)
poly_task$start()

# 6) Tiny poller (prints until done; you can keep working in R)-
py_run_string("
import ee, time, json
def _wait(task_id, poll=10):
    while True:
        st = ee.data.getTaskStatus(task_id)[0]
        state = st.get('state','UNKNOWN')
        print('[EE]', state)
        if state in ('COMPLETED','FAILED','CANCELLED'):
            print(json.dumps(st, indent=2))
            return state
        time.sleep(poll)
")
# Uncomment to watch:
# py_eval(sprintf("_wait('%s', 10)", img_task$id))
# py_eval(sprintf("_wait('%s', 10)", poly_task$id))

library(googledrive)
library(dplyr)
library(terra)
library(sf)
library(ggplot2)
library(exactextractr)

dl_dir <- getwd()

# --- 1) Download the two known files by exact name ---------------------------
tif_row     <- all_hits %>% filter(name == "mumbai_ob_1km.tif")     %>% slice(1)
geojson_row <- all_hits %>% filter(name == "mumbai_ob_1km_polys.geojson") %>% slice(1)

stopifnot(nrow(tif_row) == 1)
tif_path <- file.path(dl_dir, tif_row$name)
googledrive::drive_download(tif_row, path = tif_path, overwrite = TRUE)

geojson_path <- NULL
if (nrow(geojson_row) == 1) {
  geojson_path <- file.path(dl_dir, geojson_row$name)
  googledrive::drive_download(geojson_row, path = geojson_path, overwrite = TRUE)
}

message("Downloaded to: ", dl_dir)

# ====================== 0) Packages ======================
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(terra, sf, dplyr, ggplot2, exactextractr, osmdata, raster, rayshader, rayrender, rgl)

# ====================== 1) Inputs ========================
tif_path     <- "mumbai_ob_1km.tif"
geojson_path <- "mumbai_ob_1km_polys.geojson"
stopifnot(file.exists(tif_path))

conf_min <- 0.7                 # building_presence threshold & polygons' confidence
lat <- 19.0623444; lon <- 72.8650271; buf_km <- 1

# ====================== 2) Raster ========================
r <- terra::rast(tif_path)
if (nlyr(r) >= 2) names(r)[1:2] <- c("building_height","building_presence") else names(r)[1] <- "building_height"

height_masked <- if ("building_presence" %in% names(r)) {
  terra::mask(r[["building_height"]], r[["building_presence"]] < conf_min,
              maskvalues = TRUE, updatevalue = NA)
} else r[["building_height"]]

# ====================== 3) Polygons ======================
building_height_sf <- NULL
if (file.exists(geojson_path)) {
  ob <- tryCatch(sf::read_sf(geojson_path), error = function(e) NULL)
  if (!is.null(ob) && nrow(ob)) {
    if ("confidence" %in% names(ob)) ob <- dplyr::filter(ob, confidence >= conf_min)
    if (sf::st_crs(ob)$wkt != terra::crs(height_masked)) ob <- sf::st_transform(ob, terra::crs(height_masked))
    vals_max <- exactextractr::exact_extract(height_masked, ob, fun = "max")
    building_height_sf <- dplyr::bind_cols(ob, tibble::tibble(height = vals_max)) |> sf::st_as_sf()
  }
}

# ====================== 4) AOI + Roads ===================
# accurate 1km buffer in metres
cents  <- sf::st_as_sf(data.frame(lat=lat, lon=lon), coords = c("lon","lat"), crs = 4326)
circle <- sf::st_buffer(sf::st_transform(cents, 3857), buf_km * 1000) |> sf::st_transform(4326)
city_bbox <- sf::st_bbox(circle)

# OSM roads inside the circle
roads <- sf::st_as_sfc(city_bbox) |>
  osmdata::opq() |>
  osmdata::add_osm_feature(key = "highway") |>
  osmdata::osmdata_sf()

city_roads <- tryCatch({
  rl <- roads$osm_lines
  if (is.null(rl) || !nrow(rl)) return(NULL)
  rl <- sf::st_make_valid(rl)
  rl <- sf::st_transform(rl, 4326)
  rl <- suppressWarnings(sf::st_intersection(rl, circle))
  rl <- sf::st_collection_extract(rl, "LINESTRING", warn = FALSE)
  rl
}, error = function(e) NULL)

# ====================== 5) 2D map (roads + buildings) ===
cols <- hcl.colors(6, "Inferno")
theme_for_the_win <- function() {
  theme_minimal() +
    theme(
      axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
      panel.grid = element_blank(),
      legend.position = c(.25, .10),
      legend.title = element_text(size = 8, color = "grey80"),
      legend.text  = element_text(size = 7, color = "grey80"),
      plot.background = element_rect(fill = cols[1]),
      plot.margin = unit(c(-1,-1,-1,-1), "cm")
    )
}

if (!is.null(building_height_sf) && nrow(building_height_sf)) {
  map2d <- ggplot() +
    geom_sf(data = building_height_sf, aes(fill = height), color = NA, linewidth = 0) +
    { if (!is.null(city_roads)) geom_sf(data = city_roads, linewidth = .2, color = "white") } +
    scale_fill_gradientn(name = "Max height (m)", colors = cols, na.value = cols[1]) +
    coord_sf(expand = FALSE) +
    theme_for_the_win()
  print(map2d)
} else {
  # fallback: raster-only view
  plot(height_masked, col = hcl.colors(50, "Inferno"), main = "Masked building height (m)")
  if (!is.null(city_roads)) plot(sf::st_geometry(city_roads), add = TRUE, col = "white", lwd = 0.8)
}

# ====================== 6) 3D map (with roads) ==========
# ggplot to 3D (buildings)
map3d <- ggplot() +
  geom_sf(data = building_height_sf, aes(fill = height), color = NA, linewidth = 0) +
  scale_fill_gradientn(name = "", colors = cols, na.value = cols[1]) +
  theme_for_the_win() + theme(legend.position = "none")

rayshader::plot_gg(
  ggobj       = map3d,
  width       = 7, height = 7, windowsize = c(900,900),
  background  = cols[1],
  scale       = 150,   # vertical exaggeration
  solid       = FALSE,
  shadow      = TRUE, shadow_intensity = 1,
  phi         = 87, theta = 0, zoom = 0.55
)
rayshader::render_camera(phi = 45, theta = 0, zoom = 0.5)

# helper to draw roads on top of current 3D scene (robust to L1 column)
extent_ref <- raster::raster(height_masked)
draw_roads_3d <- function(lines_sf, extent_ref, color = "white", linewidth = 2, altitude = 2, zscale = 1) {
  if (is.null(lines_sf) || !nrow(lines_sf)) return(invisible(NULL))
  geoms <- sf::st_geometry(lines_sf)
  for (i in seq_along(geoms)) {
    coords <- sf::st_coordinates(geoms[i])
    if (!is.matrix(coords) || nrow(coords) < 2) next
    if ("L1" %in% colnames(coords)) {
      idx_list <- split(seq_len(nrow(coords)), coords[, "L1"])
      for (idx in idx_list) {
        p <- coords[idx, , drop = FALSE]; if (nrow(p) < 2) next
        rayshader::render_path(long = p[, "X"], lat = p[, "Y"],
                               extent = extent_ref, altitude = altitude, zscale = zscale,
                               color = color, linewidth = linewidth)
      }
    } else {
      rayshader::render_path(long = coords[, "X"], lat = coords[, "Y"],
                             extent = extent_ref, altitude = altitude, zscale = zscale,
                             color = color, linewidth = linewidth)
    }
  }
}
if (rgl::rgl.cur() == 0) stop("Open the 3D scene with plot_gg() first.")
draw_roads_3d(city_roads, extent_ref, color = "white", linewidth = 2, altitude = 2, zscale = 1)

# Optional: HDRI studio lighting + final render
hdri_url  <- "https://dl.polyhaven.org/file/ph-assets/HDRIs/hdr/4k/brown_photostudio_02_4k.hdr"
hdri_file <- basename(hdri_url)
if (!file.exists(hdri_file)) download.file(hdri_url, hdri_file, mode = "wb")
rayshader::render_highquality(
  filename          = "3d_mumbai_buildings.png",
  preview           = TRUE,
  light             = FALSE,
  environment_light = hdri_file,
  intensity_env     = 1.25,
  ground_material   = rayrender::diffuse(color = cols[1]),
  line_radius       = 2,
  width             = 3000, height = 3000, parallel = TRUE
)

# ====================== 7) Save outputs (optional) ======
terra::writeRaster(height_masked, "mumbai_ob_1km_height_masked.tif", overwrite = TRUE)
if (!is.null(building_height_sf)) sf::write_sf(building_height_sf, "mumbai_ob_1km_poly_height_max.geojson", delete_dsn = TRUE)


##############################################################
## Add water
#############################################################

library(sf)
library(osmdata)
library(units)
library(dplyr)
water_blue <- "#3BA3FF"
line_buffer_m <- 8  # set 0 to skip buffering lines into polygons

# helper: fetch polygon features for key/value(s)
fetch_poly <- function(key, value) {
  out <- tryCatch(
    st_as_sfc(city_bbox) |>
      opq() |>
      add_osm_feature(key = key, value = value) |>
      osmdata_sf(),
    error = function(e) NULL
  )
  if (is.null(out)) return(NULL)
  pols <- bind_rows(
    if (!is.null(out$osm_polygons)) out$osm_polygons else NULL,
    if (!is.null(out$osm_multipolygons)) out$osm_multipolygons else NULL
  )
  if (is.null(pols) || !nrow(pols)) return(NULL)
  pols
}

# 1) true polygonal water
poly_list <- list(
  fetch_poly("natural", c("water","wetland")),
  fetch_poly("landuse", c("reservoir","basin")),
  fetch_poly("water",   c("river","canal","lake","pond","reservoir","lagoon")),
  fetch_poly("waterway","riverbank")
)
# keep only non-null, non-empty
poly_list <- Filter(function(x) !is.null(x) && nrow(x) > 0, poly_list)

water_polygons <- if (length(poly_list)) bind_rows(poly_list) else NULL
if (!is.null(water_polygons)) {
  water_polygons <- st_make_valid(water_polygons)
  water_polygons <- suppressWarnings(st_intersection(water_polygons, circle))
  water_polygons <- st_collection_extract(water_polygons, "POLYGON", warn = FALSE)
  if (nrow(water_polygons)) {
    areas <- st_area(water_polygons)
    water_polygons <- water_polygons[areas > set_units(20, m^2), ]
    if (!nrow(water_polygons)) water_polygons <- NULL
  } else water_polygons <- NULL
}

# 2) line waterways (for optional buffering +/or thin lines)
lines_obj <- tryCatch(
  st_as_sfc(city_bbox) |>
    opq() |>
    add_osm_feature(key = "waterway") |>
    osmdata_sf(),
  error = function(e) NULL
)
water_lines <- if (!is.null(lines_obj) && !is.null(lines_obj$osm_lines) && nrow(lines_obj$osm_lines)) {
  suppressWarnings(st_intersection(lines_obj$osm_lines, circle))
} else NULL

# 3) optional: buffer line waterways into polygons
if (line_buffer_m > 0 && !is.null(water_lines) && nrow(water_lines)) {
  wl_m   <- st_transform(water_lines, 3857)                               # metric
  wl_buf <- suppressWarnings(st_buffer(wl_m, dist = line_buffer_m))       # ~ half width
  wl_buf <- st_make_valid(wl_buf)
  wl_buf <- st_transform(wl_buf, 4326)
  wl_buf <- st_collection_extract(wl_buf, "POLYGON", warn = FALSE)
  
  if (!is.null(wl_buf) && nrow(wl_buf)) {
    if (is.null(water_polygons)) water_polygons <- wl_buf
    else {
      water_polygons <- st_make_valid(
        st_union(st_make_valid(bind_rows(water_polygons, wl_buf)))
      )
      water_polygons <- st_as_sf(water_polygons)
    }
  }
}

map2d <- ggplot() +
  { if (!is.null(water_polygons) && nrow(water_polygons)) geom_sf(data = water_polygons, fill = water_blue, color = NA) } +
  geom_sf(data = building_height_sf, aes(fill = height), color = NA, linewidth = 0) +
  { if (!is.null(city_roads) && nrow(city_roads)) geom_sf(data = city_roads, linewidth = .2, color = "white") } +
  scale_fill_gradientn(name = "Max height (m)", colors = cols, na.value = cols[1]) +
  coord_sf(expand = FALSE) + theme_for_the_win()
print(map2d)


#############################################################
## Lodnon
##############################################################

# ====================== 0) Packages & Switches ===============================
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(reticulate, googledrive, sf, terra, dplyr, ggplot2,
               exactextractr, osmdata, raster, rayshader, rayrender, rgl)

DO_EE <- TRUE   # << set FALSE to skip Earth Engine and only download from Drive

# ---------------------- AOI & naming (LONDON) --------------------------------
lat     <- 51.5074         # Trafalgar/central London
lon     <- -0.1278
buf_km  <- 10
folder_name <- "ee_buildings_exports"
file_prefix <- sprintf("london_ob_%dkm", buf_km) # all outputs use this

conf_min <- 0.7  # OB presence/confidence threshold

# Accurate 1km circle
cents  <- sf::st_as_sf(data.frame(lat=lat, lon=lon), coords = c("lon","lat"), crs = 4326)
circle <- sf::st_buffer(sf::st_transform(cents, 3857), buf_km*10000) |> sf::st_transform(4326)
bbox   <- sf::st_bbox(circle)

# ====================== 1) (Optional) EE export ==============================
if (DO_EE) {
  # --- reticulate + ADC (same as yours)
  Sys.setenv(
    RETICULATE_PYTHON =
      "C:/Users/ryan_/AppData/Local/R/cache/R/reticulate/uv/cache/archive-v0/WDOO-6LGVUS-mo-C-7WAs/Scripts/python.exe",
    GOOGLE_APPLICATION_CREDENTIALS =
      "C:/Users/ryan_/AppData/Roaming/gcloud/application_default_credentials.json"
  )
  ee <- import("ee")
  ee$Initialize(project = "building-mapping-trial")
  
  city_bounds <- ee$Geometry$Rectangle(
    c(bbox[["xmin"]], bbox[["ymin"]], bbox[["xmax"]], bbox[["ymax"]]),
    geodetic = TRUE, proj = "EPSG:4326"
  )
  
  # --- Try Open Buildings Temporal first (but it has no UK coverage)
  ob_col <- ee$ImageCollection("GOOGLE/Research/open-buildings-temporal/v1")$
    filterBounds(city_bounds)
  
  has_ob <- tryCatch({
    as.integer(reticulate::py_to_r(ob_col$size()$getInfo())) > 0
  }, error = function(e) FALSE)
  
  if (has_ob) {
    # (Won't happen in London, but keeps your original logic intact)
    height_img    <- ob_col$select("building_height")$median()$toFloat()$rename("building_height")$clip(city_bounds)
    presence_img  <- ob_col$select("building_presence")$median()$toFloat()$rename("building_presence")$clip(city_bounds)
    buildings_img <- height_img$addBands(presence_img)
    
    # Polygons from Google OB v3 (also no UK coverage, but keep for completeness)
    ob_poly <- ee$FeatureCollection("GOOGLE/Research/open-buildings/v3/polygons")$
      filterBounds(city_bounds)$filter(ee$Filter$gte("confidence", conf_min))$limit(5000L)
    
    export_scale <- 10L
  } else {
    message("Open Buildings (temporal) has no coverage here; switching to GHSL 2018 + MS footprints.")
    
    # ---- Fallback 1: GHSL global building height (100 m), global coverage
    ghsl <- ee$Image("JRC/GHSL/P2023A/GHS_BUILT_H/2018")$
      select("built_height")$toFloat()$rename("building_height")$clip(city_bounds)
    buildings_img <- ghsl
    export_scale  <- 100L  # native GHSL resolution
    
    # ---- Fallback 2: Microsoft Global ML Building Footprints (community)
    # Find a UK asset under projects/sat-io/open-datasets/MSBuildings/*
    ms_root <- "projects/sat-io/open-datasets/MSBuildings"
    assets  <- tryCatch(ee$data$listAssets(ms_root), error = function(e) NULL)
    
    # pick plausible country folder name
    pick_ms_uk <- function(aslist) {
      if (is.null(aslist) || is.null(aslist$assets)) return(NULL)
      ids <- vapply(aslist$assets, function(a) a$id, "")
      cand <- ids[grepl("(United[_ ]Kingdom|Great[_ ]Britain|England|UK)", ids, ignore.case = TRUE)]
      if (length(cand)) cand[[1]] else NULL
    }
    uk_asset <- pick_ms_uk(assets)
    
    ob_poly <- tryCatch({
      if (!is.null(uk_asset)) {
        ee$FeatureCollection(uk_asset)$filterBounds(city_bounds)
      } else {
        message("Couldn’t auto-resolve MSBuildings UK asset; continuing without polygons.")
        NULL
      }
    }, error = function(e) { message("MSBuildings not available: ", e$message); NULL })
  }
  
  # --- Export image (heights) to Drive
  img_task <- ee$batch$Export$image$toDrive(
    image          = buildings_img,
    description    = paste0("export_", file_prefix),
    folder         = folder_name,
    fileNamePrefix = file_prefix,
    region         = city_bounds,
    scale          = export_scale,
    fileFormat     = "GeoTIFF",
    formatOptions  = dict(cloudOptimized = TRUE),
    maxPixels      = as.double(1e9)
  ); img_task$start()
  
  # --- Export polygons if we have any
  if (!is.null(ob_poly)) {
    poly_task <- ee$batch$Export$table$toDrive(
      collection      = ob_poly,
      description     = paste0("export_polys_", file_prefix),
      folder          = folder_name,
      fileNamePrefix  = paste0(file_prefix, "_polys"),
      fileFormat      = "GeoJSON"
    ); poly_task$start()
  }
}

# ====================== 2) Wait for EE & download from Drive =================
options(gargle_oauth_email = "ryan_essex@hotmail.com",
        gargle_oauth_cache = TRUE)

suppressMessages({
  if (is.null(tryCatch(googledrive::drive_user(), error = function(e) NULL))) {
    googledrive::drive_auth(email = "ryan_essex@hotmail.com")
  }
})

dl_dir <- getwd()

# --- (2a) POLL EE TASKS UNTIL DONE (safe no-op if ee not loaded) -------------
try({
  ee <- reticulate::import("ee")
  reticulate::py_run_string("
import time, ee
def _poll_ee_tasks(max_wait_sec=600, every_sec=5):
    try:
        lst = ee.batch.Task.list()
    except Exception:
        return
    if not lst:
        return
    waited = 0
    while waited < max_wait_sec:
        states = {}
        any_running = False
        for t in lst:
            st = t.status().get('state','UNKNOWN')
            states[st] = states.get(st,0)+1
            if st in ('READY','RUNNING','CANCELLING'):
                any_running = True
        print('[EE]', ' '.join([f'{k}:{v}' for k,v in sorted(states.items())]))
        if not any_running:
            break
        time.sleep(every_sec)
        waited += every_sec
")
  reticulate::py_eval("_poll_ee_tasks(900, 10)")
}, silent = TRUE)

# --- (2b) Resolve the export folder (handle duplicates; create if none) ------
get_modtime <- function(drib) {
  mt <- purrr::map_chr(drib$drive_resource, function(x) {
    if (is.null(x)) return(NA_character_)
    if (!is.null(x$modifiedTime)) return(x$modifiedTime)
    if (!is.null(x$createdTime))  return(x$createdTime)
    NA_character_
  })
  suppressWarnings(as.POSIXct(mt, tz = "UTC", format = "%Y-%m-%dT%H:%M:%OSZ"))
}

pick_folder <- function(name) {
  # Find folders with this exact name; pick the newest
  all_named <- tryCatch(
    googledrive::drive_find(pattern = paste0("^", name, "$"),
                            type = "folder", n_max = 400),
    error = function(e) NULL
  )
  if (!is.null(all_named) && nrow(all_named)) {
    all_named$.mod_time <- get_modtime(all_named)
    return(dplyr::arrange(all_named, dplyr::desc(.mod_time)) |> dplyr::slice(1))
  }
  # None found → create at root
  message("Creating Drive folder at root: ", name)
  googledrive::drive_mkdir(name = name, path = googledrive::as_id("root"))
}

fld <- pick_folder(folder_name)

# --- (2c) Search in folder and globally; accept export_<prefix> ---------------
in_folder <- tryCatch(googledrive::drive_ls(path = fld), error = function(e) NULL)
cand1 <- if (!is.null(in_folder) && nrow(in_folder)) {
  dplyr::filter(in_folder, grepl(file_prefix, name, ignore.case = TRUE))
} else tibble::tibble()

glob_pat <- paste0("(", file_prefix, "|export_", file_prefix, ")")
cand2 <- tryCatch(
  googledrive::drive_find(pattern = glob_pat, n_max = 400),
  error = function(e) tibble::tibble()
)

all_hits <- dplyr::bind_rows(cand1, cand2) |>
  dplyr::distinct(id, .keep_all = TRUE)

if (!nrow(all_hits)) stop("No Drive hits at all — check EE/Drive account identity.")

# --- Pick latest raster + polygons and download ------------------------------
all_hits$.mod_time <- get_modtime(all_hits)

tif_row <- all_hits |>
  dplyr::filter(grepl("\\.(tif|tiff)$", name, ignore.case = TRUE),
                grepl(glob_pat, name, ignore.case = TRUE)) |>
  dplyr::arrange(dplyr::desc(.mod_time)) |>
  dplyr::slice_head(n = 1)

if (!nrow(tif_row)) {
  stop("Found Drive items but no GeoTIFF matching ", glob_pat,
       ". Check the EE export fileNamePrefix and folder.")
}

poly_row <- all_hits |>
  dplyr::filter(grepl("_polys\\.geojson$", name, ignore.case = TRUE),
                grepl(file_prefix, name, ignore.case = TRUE)) |>
  dplyr::arrange(dplyr::desc(.mod_time)) |>
  dplyr::slice_head(n = 1)

tif_path <- file.path(dl_dir, tif_row$name)
googledrive::drive_download(tif_row, path = tif_path, overwrite = TRUE)

geojson_path <- NULL
if (nrow(poly_row)) {
  geojson_path <- file.path(dl_dir, poly_row$name)
  googledrive::drive_download(poly_row, path = geojson_path, overwrite = TRUE)
}

message("Downloaded: ", basename(tif_path),
        if (!is.null(geojson_path)) paste0(", ", basename(geojson_path)) else "")

# --- London fallback: MS footprints + GLO-30 relative height -----------------
Sys.setenv(
  RETICULATE_PYTHON =
    "C:/Users/ryan_/AppData/Local/R/cache/R/reticulate/uv/cache/archive-v0/WDOO-6LGVUS-mo-C-7WAs/Scripts/python.exe",
  GOOGLE_APPLICATION_CREDENTIALS =
    "C:/Users/ryan_/AppData/Roaming/gcloud/application_default_credentials.json"
)
ee <- import("ee"); ee$Initialize(project = "building-mapping-trial")

city_bounds <- ee$Geometry$Rectangle(
  c(bbox[["xmin"]], bbox[["ymin"]], bbox[["xmax"]], bbox[["ymax"]]),
  geodetic = TRUE, proj = "EPSG:4326"
)

# 1) Microsoft Global Building Footprints (UK subset)
# List available MSBuildings assets and pick a UK one (hard-wire once you see it)
ms_root <- "projects/sat-io/open-datasets/MSBuildings"
assets  <- tryCatch(ee$data$listAssets(ms_root), error = function(e) NULL)

pick_ms_uk <- function(aslist) {
  if (is.null(aslist) || is.null(aslist$assets)) return(NULL)
  ids <- vapply(aslist$assets, function(a) a$id, "")
  cand <- ids[grepl("(United[_ ]Kingdom|Great[_ ]Britain|England|UK)", ids, ignore.case = TRUE)]
  if (length(cand)) cand[[1]] else NULL
}
uk_asset <- pick_ms_uk(assets)
stopifnot(!is.null(uk_asset))  # if NULL, we’ll need to paste the exact asset id once

ms_fc <- ee$FeatureCollection(uk_asset)$filterBounds(city_bounds)

# 2) 30 m Copernicus DEM (DSM); make a local-relief "height above ground"
dem    <- ee$Image("COPERNICUS/DEM/GLO-30")$clip(city_bounds)
ground <- dem$focal_min(radius = 60, units = "meters")  # 60 m neighborhood
h_rel  <- dem$subtract(ground)$max(0)$rename("building_height")$toFloat()

# 3) Export raster (relative height)
img_task <- ee$batch$Export$image$toDrive(
  image          = h_rel,
  description    = paste0("export_", file_prefix),
  folder         = folder_name,
  fileNamePrefix = file_prefix,
  region         = city_bounds,
  scale          = 30L,                 # native GLO-30
  fileFormat     = "GeoTIFF",
  formatOptions  = dict(cloudOptimized = TRUE),
  maxPixels      = as.double(1e9)
); img_task$start()

# 4) Attach per-polygon max height and export polygons
ms_fc_ht <- h_rel$reduceRegions(
  collection = ms_fc, reducer = ee$Reducer$max(), scale = 30L
)$map(function(f) f$rename(list("max"), list("height")))

poly_task <- ee$batch$Export$table$toDrive(
  collection      = ms_fc_ht,
  description     = paste0("export_polys_", file_prefix),
  folder          = folder_name,
  fileNamePrefix  = paste0(file_prefix, "_polys"),
  fileFormat      = "GeoJSON"
); poly_task$start()


# ====================== 3) Load, mask, polygon stats =========================
r <- terra::rast(tif_path)
if (terra::nlyr(r) >= 2) {
  names(r)[1:2] <- c("building_height","building_presence")
} else {
  names(r)[1] <- "building_height"
}

height_masked <- if ("building_presence" %in% names(r)) {
  terra::mask(r[["building_height"]],
              r[["building_presence"]] < conf_min,
              maskvalues = TRUE, updatevalue = NA)
} else {
  r[["building_height"]]
}

# Visual upsampling for smoother display only (doesn't create new information)
height_masked_smooth <- terra::disagg(height_masked, fact = 4, method = "bilinear")

# If you want more pixels in the scene, use a bigger buffer (e.g., 3 km)
buf_km <- 10  # <-- set earlier before you build circle/bbox


building_height_sf <- NULL
if (!is.null(geojson_path)) {
  ob <- tryCatch(sf::read_sf(geojson_path), error = function(e) NULL)
  if (!is.null(ob)) {
    message("Polygons loaded: ", nrow(ob))
    # Confidence filter only if present
    if ("confidence" %in% names(ob)) {
      ob <- dplyr::filter(ob, confidence >= conf_min)
      message("After confidence filter: ", nrow(ob))
    }
    # Keep only polygons within your AOI circle
    ob <- tryCatch(
      suppressWarnings(sf::st_intersection(sf::st_make_valid(ob), sf::st_make_valid(circle))),
      error = function(e) ob
    )
    if (!is.null(ob) && nrow(ob)) {
      # Align CRS with raster
      if (sf::st_crs(ob)$wkt != terra::crs(height_masked)) {
        ob <- sf::st_transform(ob, terra::crs(height_masked))
      }
      vals_max <- exactextractr::exact_extract(height_masked, ob, fun = "max")
      building_height_sf <- dplyr::bind_cols(ob, tibble::tibble(height = vals_max)) |> sf::st_as_sf()
      # Drop NA heights
      building_height_sf <- dplyr::filter(building_height_sf, !is.na(height))
      message("Polygons with height values: ", nrow(building_height_sf))
    } else {
      message("No polygons remain after intersection — using raster-only workflow.")
    }
  }
}


# ====================== 4) OSM roads for London AOI ==========================
roads <- sf::st_as_sfc(bbox) |>
  osmdata::opq() |>
  osmdata::add_osm_feature(key = "highway") |>
  osmdata::osmdata_sf()

city_roads <- tryCatch({
  rl <- roads$osm_lines
  if (is.null(rl) || !nrow(rl)) return(NULL)
  rl <- sf::st_make_valid(rl)
  rl <- sf::st_transform(rl, 4326)
  rl <- suppressWarnings(sf::st_intersection(rl, circle))
  sf::st_collection_extract(rl, "LINESTRING", warn = FALSE)
}, error = function(e) NULL)

# ====================== 5) 2D map (roads + buildings) ========================
cols <- hcl.colors(6, "Inferno")
theme_for_the_win <- function() {
  theme_minimal() +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      legend.position = c(.25, .10),
      legend.title = element_text(size = 8, color = "grey80"),
      legend.text  = element_text(size = 7, color = "grey80"),
      plot.background = element_rect(fill = cols[1]),
      plot.margin = unit(c(-1,-1,-1,-1), "cm")
    )
}

if (!is.null(building_height_sf) && nrow(building_height_sf)) {
  map2d <- ggplot() +
    geom_sf(data = building_height_sf, aes(fill = height), color = NA, linewidth = 0) +
    { if (!is.null(city_roads)) geom_sf(data = city_roads, linewidth = .2, color = "white") } +
    scale_fill_gradientn(name = "Max height (m)", colors = cols, na.value = cols[1]) +
    coord_sf(expand = FALSE) + theme_for_the_win()
  print(map2d)
} else {
  plot(height_masked_smooth, col = hcl.colors(50,"Inferno"),
       main = "Masked building height (m) — display smoothed")
  if (!is.null(city_roads)) plot(sf::st_geometry(city_roads), add = TRUE, col = "white", lwd = 0.8)
}


# ====================== 6) 3D map (roads on top) =============================
map3d <- ggplot() +
  geom_sf(data = building_height_sf, aes(fill = height), color = NA, linewidth = 0) +
  scale_fill_gradientn(name = "", colors = cols, na.value = cols[1]) +
  theme_for_the_win() + theme(legend.position = "none")

rayshader::plot_gg(
  ggobj = map3d, width = 7, height = 7, windowsize = c(900,900),
  background = cols[1], scale = 150, solid = FALSE,
  shadow = TRUE, shadow_intensity = 1, phi = 87, theta = 0, zoom = 0.55
)
rayshader::render_camera(phi = 45, theta = 0, zoom = 0.5)

# draw roads over current scene (robust to L1)
extent_ref <- raster::raster(height_masked)
draw_roads_3d <- function(lines_sf, extent_ref, color = "white", linewidth = 2, altitude = 2, zscale = 1) {
  if (is.null(lines_sf) || !nrow(lines_sf)) return(invisible(NULL))
  geoms <- sf::st_geometry(lines_sf)
  for (i in seq_along(geoms)) {
    coords <- sf::st_coordinates(geoms[i])
    if (!is.matrix(coords) || nrow(coords) < 2) next
    if ("L1" %in% colnames(coords)) {
      idx_list <- split(seq_len(nrow(coords)), coords[,"L1"])
      for (idx in idx_list) {
        p <- coords[idx,, drop = FALSE]; if (nrow(p) < 2) next
        rayshader::render_path(long = p[,"X"], lat = p[,"Y"],
                               extent = extent_ref, altitude = altitude, zscale = zscale,
                               color = color, linewidth = linewidth)
      }
    } else {
      rayshader::render_path(long = coords[,"X"], lat = coords[,"Y"],
                             extent = extent_ref, altitude = altitude, zscale = zscale,
                             color = color, linewidth = linewidth)
    }
  }
}
if (rgl::rgl.cur() == 0) stop("Open the 3D scene with plot_gg() first.")
draw_roads_3d(city_roads, extent_ref, color = "white", linewidth = 2, altitude = 2, zscale = 1)

# Optional HDRI studio light + final render
hdri_url  <- "https://dl.polyhaven.org/file/ph-assets/HDRIs/hdr/4k/brown_photostudio_02_4k.hdr"
hdri_file <- basename(hdri_url); if (!file.exists(hdri_file)) download.file(hdri_url, hdri_file, mode = "wb")
rayshader::render_highquality(
  filename = "3d_london_buildings.png", preview = TRUE, light = FALSE,
  environment_light = hdri_file, intensity_env = 1.25,
  ground_material = rayrender::diffuse(color = cols[1]),
  line_radius = 2, width = 3000, height = 3000, parallel = TRUE
)

# ====================== 7) Save derived outputs (optional) ===================
terra::writeRaster(height_masked, paste0(file_prefix, "_height_masked.tif"), overwrite = TRUE)
if (!is.null(building_height_sf)) {
  sf::write_sf(building_height_sf, paste0(file_prefix, "_poly_height_max.geojson"), delete_dsn = TRUE)
}


#############################################################
## London (LiDAR-first with EE fallbacks)
#############################################################

# ====================== 0) Packages & Switches ===============================
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(reticulate, googledrive, sf, terra, dplyr, ggplot2,
               exactextractr, osmdata, raster, rayshader, rayrender, rgl, tibble, purrr)

DO_LIDAR <- TRUE   # << try LiDAR 1 m DSM/DTM first (set paths below)
DO_EE    <- TRUE   # << if LiDAR unavailable, use Earth Engine fallbacks

# ---------------------- AOI & naming (LONDON) --------------------------------
lat     <- 51.5074         # Trafalgar/central London
lon     <- -0.1278
buf_km  <- 10              # map radius
folder_name <- "ee_buildings_exports"
file_prefix <- sprintf("london_ob_%dkm", buf_km) # all outputs use this
conf_min <- 0.7            # for OB presence/confidence when available

# Accurate circle in metres (NOTE: *1000, not *10000)
cents  <- sf::st_as_sf(data.frame(lat=lat, lon=lon), coords = c("lon","lat"), crs = 4326)
circle <- sf::st_buffer(sf::st_transform(cents, 3857), buf_km*1000) |> sf::st_transform(4326)
bbox   <- sf::st_bbox(circle)

# ---------------------- LiDAR local files (OPTIONAL) -------------------------
# Set to the local paths of EA LiDAR DSM & DTM (1 m). If NULL or files missing, we’ll fall back to EE.
lidar_dsm_path <- NULL  # e.g., "D:/elevation/EA_LiDAR_DSM_1m_London.tif"
lidar_dtm_path <- NULL  # e.g., "D:/elevation/EA_LiDAR_DTM_1m_London.tif"

# Small helper
has_file <- function(p) !is.null(p) && is.character(p) && file.exists(p)

# ============================================================================#
# 1) HEIGHT RASTER + POLYGONS (LiDAR → EE fallback chain)
# ============================================================================#

tif_path     <- NULL
geojson_path <- NULL
building_source <- NULL

if (DO_LIDAR && has_file(lidar_dsm_path) && has_file(lidar_dtm_path)) {
  message("Using LiDAR DSM/DTM (nDSM) for building heights…")
  
  # Compute nDSM = DSM − DTM (clip to AOI later)
  dsm <- terra::rast(lidar_dsm_path)
  dtm <- terra::rast(lidar_dtm_path)
  if (!terra::compareGeom(dsm, dtm, stopOnError = FALSE)) {
    dtm <- terra::resample(dtm, dsm, method = "bilinear")
  }
  ndsm <- dsm - dtm
  ndsm[ndsm < 0] <- 0
  ndsm <- terra::mask(ndsm, terra::vect(circle))  # clip to AOI
  names(ndsm) <- "building_height"
  
  # Save a working GeoTIFF so the rest of the script can read from disk
  tif_path <- paste0(file_prefix, "_lidar_ndsm.tif")
  terra::writeRaster(ndsm, tif_path, overwrite = TRUE)
  
  # For polygons, we’ll fetch **Microsoft Global Building Footprints** via EE (fast) OR
  # you can point to your own polygons file here by setting geojson_path to a local path.
  building_source <- "lidar"
  
} else if (DO_EE) {
  message("LiDAR not available or disabled. Falling back to Earth Engine…")
  
  # --- reticulate + ADC
  Sys.setenv(
    RETICULATE_PYTHON =
      "C:/Users/ryan_/AppData/Local/R/cache/R/reticulate/uv/cache/archive-v0/WDOO-6LGVUS-mo-C-7WAs/Scripts/python.exe",
    GOOGLE_APPLICATION_CREDENTIALS =
      "C:/Users/ryan_/AppData/Roaming/gcloud/application_default_credentials.json"
  )
  ee <- import("ee"); ee$Initialize(project = "building-mapping-trial")
  
  city_bounds <- ee$Geometry$Rectangle(
    c(bbox[["xmin"]], bbox[["ymin"]], bbox[["xmax"]], bbox[["ymax"]]),
    geodetic = TRUE, proj = "EPSG:4326"
  )
  
  # Try Open Buildings temporal (10 m). This will be zero in London.
  ob_col <- ee$ImageCollection("GOOGLE/Research/open-buildings-temporal/v1")$
    filterBounds(city_bounds)
  has_ob <- tryCatch({
    as.integer(reticulate::py_to_r(ob_col$size()$getInfo())) > 0
  }, error = function(e) FALSE)
  
  if (has_ob) {
    message("Open Buildings temporal FOUND — using 10 m OB heights/presence.")
    height_img    <- ob_col$select("building_height")$median()$toFloat()$rename("building_height")$clip(city_bounds)
    presence_img  <- ob_col$select("building_presence")$median()$toFloat()$rename("building_presence")$clip(city_bounds)
    buildings_img <- height_img$addBands(presence_img)
    ob_poly <- ee$FeatureCollection("GOOGLE/Research/open-buildings/v3/polygons")$
      filterBounds(city_bounds)$filter(ee$Filter$gte("confidence", conf_min))
    export_scale <- 10L
    building_source <- "ee_ob10m"
  } else {
    message("OB temporal not available here. Using 30 m DEM relative height + MS footprints.")
    # 30 m Copernicus DEM relative height
    dem    <- ee$Image("COPERNICUS/DEM/GLO-30")$clip(city_bounds)
    ground <- dem$focal_min(radius = 60, units = "meters")
    buildings_img <- dem$subtract(ground)$max(0)$rename("building_height")$toFloat()
    export_scale  <- 30L
    
    # Microsoft footprints (pick a UK asset)
    ms_root <- "projects/sat-io/open-datasets/MSBuildings"
    assets  <- tryCatch(ee$data$listAssets(ms_root), error = function(e) NULL)
    pick_ms_uk <- function(aslist) {
      if (is.null(aslist) || is.null(aslist$assets)) return(NULL)
      ids <- vapply(aslist$assets, function(a) a$id, "")
      cand <- ids[grepl("(United[_ ]Kingdom|Great[_ ]Britain|England|UK)", ids, ignore.case = TRUE)]
      if (length(cand)) cand[[1]] else NULL
    }
    uk_asset <- pick_ms_uk(assets)
    ob_poly <- tryCatch({
      if (!is.null(uk_asset)) ee$FeatureCollection(uk_asset)$filterBounds(city_bounds) else NULL
    }, error = function(e) NULL)
    building_source <- "ee_dem30_ms"
  }
  
  # Export image to Drive
  img_task <- ee$batch$Export$image$toDrive(
    image          = buildings_img,
    description    = paste0("export_", file_prefix),
    folder         = folder_name,
    fileNamePrefix = file_prefix,
    region         = city_bounds,
    scale          = export_scale,
    fileFormat     = "GeoTIFF",
    formatOptions  = dict(cloudOptimized = TRUE),
    maxPixels      = as.double(1e9)
  ); img_task$start()
  
  # Export polygons (OB v3 where available, else MS footprints with max-height)
  if (!is.null(ob_poly)) {
    if (building_source == "ee_ob10m") {
      poly_to_export <- ob_poly
    } else {
      # attach per-polygon max height from the relative-height raster
      poly_to_export <- buildings_img$reduceRegions(
        collection = ob_poly, reducer = ee$Reducer$max(), scale = export_scale
      )$map(function(f) f$rename(list("max"), list("height")))
    }
    poly_task <- ee$batch$Export$table$toDrive(
      collection      = poly_to_export,
      description     = paste0("export_polys_", file_prefix),
      folder          = folder_name,
      fileNamePrefix  = paste0(file_prefix, "_polys"),
      fileFormat      = "GeoJSON"
    ); poly_task$start()
  }
  
  # ====================== 2) Wait for EE & download from Drive =================
  options(gargle_oauth_email = "ryan_essex@hotmail.com", gargle_oauth_cache = TRUE)
  suppressMessages({
    if (is.null(tryCatch(googledrive::drive_user(), error = function(e) NULL))) {
      googledrive::drive_auth(email = "ryan_essex@hotmail.com")
    }
  })
  dl_dir <- getwd()
  
  # Poll EE tasks a bit (non-fatal if this no-ops)
  try({
    reticulate::py_run_string("
import time, ee
def _poll_ee_tasks(max_wait_sec=600, every_sec=10):
    try: lst = ee.batch.Task.list()
    except Exception: return
    if not lst: return
    waited = 0
    while waited < max_wait_sec:
        states = {}
        any_running = False
        for t in lst:
            st = t.status().get('state','UNKNOWN')
            states[st] = states.get(st,0)+1
            if st in ('READY','RUNNING','CANCELLING'):
                any_running = True
        print('[EE]', ' '.join([f'{k}:{v}' for k,v in sorted(states.items())]))
        if not any_running: break
        time.sleep(every_sec); waited += every_sec
"); reticulate::py_eval("_poll_ee_tasks(600, 10)")
  }, silent = TRUE)
  
  # Find the folder (handle duplicates) and search for our files
  get_modtime <- function(drib) {
    mt <- purrr::map_chr(drib$drive_resource, function(x) {
      if (is.null(x)) return(NA_character_)
      if (!is.null(x$modifiedTime)) return(x$modifiedTime)
      if (!is.null(x$createdTime))  return(x$createdTime)
      NA_character_
    })
    suppressWarnings(as.POSIXct(mt, tz = "UTC", format = "%Y-%m-%dT%H:%M:%OSZ"))
  }
  pick_folder <- function(name) {
    all_named <- tryCatch(
      googledrive::drive_find(pattern = paste0("^", name, "$"), type = "folder", n_max = 400),
      error = function(e) NULL
    )
    if (!is.null(all_named) && nrow(all_named)) {
      all_named$.mod_time <- get_modtime(all_named)
      return(dplyr::arrange(all_named, dplyr::desc(.mod_time)) |> dplyr::slice(1))
    }
    message("Creating Drive folder at root: ", name)
    googledrive::drive_mkdir(name = name, path = googledrive::as_id("root"))
  }
  fld <- pick_folder(folder_name)
  
  in_folder <- tryCatch(googledrive::drive_ls(path = fld), error = function(e) NULL)
  cand1 <- if (!is.null(in_folder) && nrow(in_folder)) {
    dplyr::filter(in_folder, grepl(file_prefix, name, ignore.case = TRUE))
  } else tibble::tibble()
  
  glob_pat <- paste0("(", file_prefix, "|export_", file_prefix, ")")
  cand2 <- tryCatch(googledrive::drive_find(pattern = glob_pat, n_max = 400),
                    error = function(e) tibble::tibble())
  all_hits <- dplyr::bind_rows(cand1, cand2) |>
    dplyr::distinct(id, .keep_all = TRUE)
  stopifnot(nrow(all_hits) > 0)
  all_hits$.mod_time <- get_modtime(all_hits)
  
  tif_row <- all_hits |>
    dplyr::filter(grepl("\\.(tif|tiff)$", name, ignore.case = TRUE),
                  grepl(glob_pat, name, ignore.case = TRUE)) |>
    dplyr::arrange(dplyr::desc(.mod_time)) |>
    dplyr::slice_head(n = 1)
  stopifnot(nrow(tif_row) == 1)
  
  poly_row <- all_hits |>
    dplyr::filter(grepl("_polys\\.geojson$", name, ignore.case = TRUE),
                  grepl(file_prefix, name, ignore.case = TRUE)) |>
    dplyr::arrange(dplyr::desc(.mod_time)) |>
    dplyr::slice_head(n = 1)
  
  tif_path <- file.path(dl_dir, tif_row$name)
  googledrive::drive_download(tif_row, path = tif_path, overwrite = TRUE)
  
  if (nrow(poly_row)) {
    geojson_path <- file.path(dl_dir, poly_row$name)
    googledrive::drive_download(poly_row, path = geojson_path, overwrite = TRUE)
  }
  
  message("Downloaded: ", basename(tif_path),
          if (!is.null(geojson_path)) paste0(", ", basename(geojson_path)) else "")
}

# ============================================================================#
# 3) Load, mask, polygon stats
# ============================================================================#
r <- terra::rast(tif_path)
if (terra::nlyr(r) >= 2) {
  names(r)[1:2] <- c("building_height","building_presence")
} else names(r)[1] <- "building_height"

height_masked <- if ("building_presence" %in% names(r)) {
  terra::mask(r[["building_height"]],
              r[["building_presence"]] < conf_min,
              maskvalues = TRUE, updatevalue = NA)
} else r[["building_height"]]

# If LiDAR path: polygon set may not exist yet → grab footprints via EE if needed
if (is.null(geojson_path) && building_source == "lidar" && DO_EE) {
  message("Fetching Microsoft building footprints for polygon stats…")
  ee <- import("ee"); ee$Initialize(project = "building-mapping-trial")
  city_bounds <- ee$Geometry$Rectangle(
    c(bbox[["xmin"]], bbox[["ymin"]], bbox[["xmax"]], bbox[["ymax"]]),
    geodetic = TRUE, proj = "EPSG:4326"
  )
  ms_root <- "projects/sat-io/open-datasets/MSBuildings"
  assets  <- tryCatch(ee$data$listAssets(ms_root), error = function(e) NULL)
  pick_ms_uk <- function(aslist) {
    if (is.null(aslist) || is.null(aslist$assets)) return(NULL)
    ids <- vapply(aslist$assets, function(a) a$id, "")
    cand <- ids[grepl("(United[_ ]Kingdom|Great[_ ]Britain|England|UK)", ids, ignore.case = TRUE)]
    if (length(cand)) cand[[1]] else NULL
  }
  uk_asset <- pick_ms_uk(assets)
  if (!is.null(uk_asset)) {
    ob_poly <- ee$FeatureCollection(uk_asset)$filterBounds(city_bounds)
    poly_task <- ee$batch$Export$table$toDrive(
      collection      = ob_poly,
      description     = paste0("export_polys_", file_prefix),
      folder          = folder_name,
      fileNamePrefix  = paste0(file_prefix, "_polys"),
      fileFormat      = "GeoJSON"
    ); poly_task$start()
    
    # quick poll and download
    try({ reticulate::py_eval("_poll_ee_tasks(300, 10)") }, silent = TRUE)
    # re-use the same Drive find/download snippet
    # (to keep this short, you can re-run the download block above for _polys)
  }
}

# Build polygon stats if we have polygons
building_height_sf <- NULL
if (!is.null(geojson_path) && file.exists(geojson_path)) {
  ob <- tryCatch(sf::read_sf(geojson_path), error = function(e) NULL)
  if (!is.null(ob)) {
    if ("confidence" %in% names(ob)) ob <- dplyr::filter(ob, confidence >= conf_min)
    # Intersect AOI to be safe
    ob <- tryCatch(
      suppressWarnings(sf::st_intersection(sf::st_make_valid(ob), sf::st_make_valid(circle))),
      error = function(e) ob
    )
    if (!is.null(ob) && nrow(ob)) {
      if (sf::st_crs(ob)$wkt != terra::crs(height_masked)) {
        ob <- sf::st_transform(ob, terra::crs(height_masked))
      }
      vals_max <- exactextractr::exact_extract(height_masked, ob, fun = "max")
      building_height_sf <- dplyr::bind_cols(ob, tibble::tibble(height = vals_max)) |> sf::st_as_sf()
      building_height_sf <- dplyr::filter(building_height_sf, !is.na(height))
    }
  }
}

# ============================================================================#
# 4) OSM roads (resilient fetch with retries/alt servers)
# ============================================================================#
get_osm_roads <- function(bbox_sfc, circle, timeout_sec = 120, max_tries = 3) {
  urls <- c(
    "https://overpass-api.de/api/interpreter",
    "https://overpass.kumi.systems/api/interpreter",
    "https://overpass.openstreetmap.ru/api/interpreter"
  )
  for (i in seq_len(max_tries)) {
    u <- urls[((i-1) %% length(urls)) + 1]
    try({
      osmdata::set_overpass_url(u)
      q <- osmdata::opq(bbox = sf::st_bbox(bbox_sfc), timeout = timeout_sec) |>
        osmdata::add_osm_feature(key = "highway")
      dat <- osmdata::osmdata_sf(q)
      rl  <- dat$osm_lines
      if (!is.null(rl) && nrow(rl)) {
        rl <- sf::st_make_valid(rl)
        rl <- sf::st_transform(rl, 4326)
        rl <- suppressWarnings(sf::st_intersection(rl, circle))
        return(sf::st_collection_extract(rl, "LINESTRING", warn = FALSE))
      }
    }, silent = TRUE)
    Sys.sleep(2 + i)  # backoff
  }
  return(NULL)
}
city_roads <- get_osm_roads(sf::st_as_sfc(bbox), circle)

# ============================================================================#
# 5) 2D map (roads + buildings)
# ============================================================================#
cols <- hcl.colors(6, "Inferno")
theme_for_the_win <- function() {
  theme_minimal() +
    theme(
      axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
      panel.grid = element_blank(), legend.position = c(.25, .10),
      legend.title = element_text(size = 8, color = "grey80"),
      legend.text  = element_text(size = 7, color = "grey80"),
      plot.background = element_rect(fill = cols[1]),
      plot.margin = unit(c(-1,-1,-1,-1), "cm")
    )
}

# Smoother display when the raster is coarse
height_masked_smooth <- tryCatch(terra::disagg(height_masked, fact = 4, method = "bilinear"),
                                 error = function(e) height_masked)

if (!is.null(building_height_sf) && nrow(building_height_sf)) {
  map2d <- ggplot() +
    geom_sf(data = building_height_sf, aes(fill = height), color = NA, linewidth = 0) +
    { if (!is.null(city_roads)) geom_sf(data = city_roads, linewidth = .2, color = "white") } +
    scale_fill_gradientn(name = "Max height (m)", colors = cols, na.value = cols[1]) +
    coord_sf(expand = FALSE) + theme_for_the_win()
  print(map2d)
} else {
  plot(height_masked_smooth, col = hcl.colors(50,"Inferno"),
       main = "Building height (m)")
  if (!is.null(city_roads)) plot(sf::st_geometry(city_roads), add = TRUE, col = "white", lwd = 0.8)
}

# ============================================================================#
# 6) 3D map (roads on top) — raster/polygon safe
# ============================================================================#
if (!is.null(building_height_sf) &&
    nrow(building_height_sf) &&
    "height" %in% names(building_height_sf) &&
    any(!is.na(building_height_sf$height))) {
  
  map3d <- ggplot() +
    geom_sf(data = building_height_sf, aes(fill = height), color = NA, linewidth = 0) +
    scale_fill_gradientn(name = "", colors = cols, na.value = cols[1]) +
    theme_for_the_win() + theme(legend.position = "none")
  
  rayshader::plot_gg(
    ggobj = map3d, width = 7, height = 7, windowsize = c(900,900),
    background = cols[1], scale = 150, solid = FALSE,
    shadow = TRUE, shadow_intensity = 1, phi = 87, theta = 0, zoom = 0.55
  )
  rayshader::render_camera(phi = 45, theta = 0, zoom = 0.5)
  
  extent_ref <- raster::raster(height_masked)
  # draw roads
  draw_roads_3d <- function(lines_sf, extent_ref, color = "white", linewidth = 2, altitude = 2, zscale = 1) {
    if (is.null(lines_sf) || !nrow(lines_sf)) return(invisible(NULL))
    geoms <- sf::st_geometry(lines_sf)
    for (i in seq_along(geoms)) {
      coords <- sf::st_coordinates(geoms[i]); if (!is.matrix(coords) || nrow(coords) < 2) next
      if ("L1" %in% colnames(coords)) {
        idx_list <- split(seq_len(nrow(coords)), coords[,"L1"])
        for (idx in idx_list) {
          p <- coords[idx,, drop = FALSE]; if (nrow(p) < 2) next
          rayshader::render_path(long = p[,"X"], lat = p[,"Y"],
                                 extent = extent_ref, altitude = altitude, zscale = zscale,
                                 color = color, linewidth = linewidth)
        }
      } else {
        rayshader::render_path(long = coords[,"X"], lat = coords[,"Y"],
                               extent = extent_ref, altitude = altitude, zscale = zscale,
                               color = color, linewidth = linewidth)
      }
    }
  }
  if (rgl::rgl.cur() == 0) stop("Open the 3D scene with plot_gg() first.")
  draw_roads_3d(city_roads, extent_ref, color = "white", linewidth = 2, altitude = 2, zscale = 1)
  
} else {
  # Raster 3D fallback
  hm <- height_masked; hm[is.na(hm)] <- 0
  elmat <- rayshader::raster_to_matrix(hm)
  rayshader::height_shade(elmat) |>
    rayshader::plot_3d(elmat, zscale = 10, solid = FALSE,
                       shadow = TRUE, shadow_intensity = 1,
                       background = cols[1], windowsize = c(900,900),
                       zoom = 0.55, phi = 87, theta = 0)
  rayshader::render_camera(phi = 45, theta = 0, zoom = 0.5)
}

# Optional HDRI studio light + final render
hdri_url  <- "https://dl.polyhaven.org/file/ph-assets/HDRIs/hdr/4k/brown_photostudio_02_4k.hdr"
hdri_file <- basename(hdri_url); if (!file.exists(hdri_file)) download.file(hdri_url, hdri_file, mode = "wb")
rayshader::render_highquality(
  filename = paste0("3d_london_buildings_", building_source, ".png"), preview = TRUE, light = FALSE,
  environment_light = hdri_file, intensity_env = 1.25,
  ground_material = rayrender::diffuse(color = cols[1]),
  line_radius = 2, width = 3000, height = 3000, parallel = TRUE
)

# ============================================================================#
# 7) Save derived outputs (optional)
# ============================================================================#
terra::writeRaster(height_masked, paste0(file_prefix, "_height_masked.tif"), overwrite = TRUE)
if (!is.null(building_height_sf) && nrow(building_height_sf))
  sf::write_sf(building_height_sf, paste0(file_prefix, "_poly_height_max.geojson"), delete_dsn = TRUE)

message("Done. Source used: ", building_source %||% "unknown")


