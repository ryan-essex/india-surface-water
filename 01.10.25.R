library(reticulate)

# Ensure packages are present (no harm if already installed)
reticulate::py_require(c(
  "earthengine-api>=0.1.390",
  "google-auth>=2.30.0",
  "google-api-python-client>=2.140.0",
  "google-cloud-storage>=2.16.0",
  "numpy"
))

# Hard-reload 'ee' so nothing points to the old module
importlib <- import("importlib")
py_run_string("import sys; sys.modules.pop('ee', None)")

ee <- import("ee", delay_load = FALSE)

Sys.setenv(GOOGLE_APPLICATION_CREDENTIALS =
             "C:/Users/ryan_/AppData/Roaming/gcloud/application_default_credentials.json")
ee$Initialize(project = "india-surface-water")
ee$data$setDeadline(1800000L)  # ms

# One-time import as a *statement*
reticulate::py_run_string("import ee")

# Now evaluate a single expression
reticulate::py_eval("hasattr(ee.data, 'computeValue')")

# -----------------------------------------------------------------------------

library(tidyverse)

# -------------------------
# 1) Load GBD + prep
# -------------------------
gbd_data <- read.csv("data/IHME-GBD_2021_DATA-8a059137-1.csv")

gbd_sub <- gbd_data %>%
  filter(
    measure == "Deaths",
    cause   == "Drowning",
    sex     == "Both",
    age     == "Age-standardized",
    metric  == "Rate"
  ) %>%
  transmute(
    adm0_name    = NA_character_,   # will attach via crosswalk
    adm1_name    = location,
    year         = as.integer(year),
    rate_per100k = as.numeric(val)
  )

stopifnot(nrow(gbd_sub) > 0)
#########################
# 2) GAUL ↔ GBD crosswalk
#########################

# Canonical normalizer for robust string matching
canon <- function(x){
  x <- ifelse(is.na(x), "", x)
  x %>%
    tolower() %>%
    stringi::stri_trans_general("Latin-ASCII") %>%
    str_replace_all("&", " and ") %>%
    str_replace_all("@", " at ") %>%
    str_replace_all("[’'`]", "") %>%
    str_replace_all("[^a-z0-9]+", "") %>%
    trimws()
}

# 2.1 GAUL L1 properties via aggregate_array() (tiny responses)
gaul_l1 <- ee$FeatureCollection("FAO/GAUL/2015/level1")$select(
  c("ADM0_NAME","ADM1_NAME","ADM1_CODE")
)

gaul_adm0 <- reticulate::py_to_r(gaul_l1$aggregate_array("ADM0_NAME")$getInfo())
gaul_adm1 <- reticulate::py_to_r(gaul_l1$aggregate_array("ADM1_NAME")$getInfo())
gaul_code <- reticulate::py_to_r(gaul_l1$aggregate_array("ADM1_CODE")$getInfo())

stopifnot(length(gaul_adm0) == length(gaul_adm1), length(gaul_adm0) == length(gaul_code))

gaul_prop_df <- tibble(
  gaul_adm0_name = gaul_adm0,
  gaul_adm1_name = gaul_adm1,
  ADM1_CODE      = as.character(gaul_code)
) %>%
  mutate(
    key_norm = paste0(canon(gaul_adm0_name), "|", canon(gaul_adm1_name)),
    key_adm1_only = canon(gaul_adm1_name)
  ) %>%
  distinct()

# 2.2 If you already have a (adm0_name, adm1_name) mapping from elsewhere,
# define gbd_matched before this script and it will be used.
if (!exists("gbd_matched")) {
  message("No 'gbd_matched' found; attempting a conservative fallback crosswalk")
  
  # Conservative fallback: only accept GAUL matches where ADM1 name is UNIQUE in GAUL
  gaul_unique_adm1 <- gaul_prop_df %>%
    group_by(key_adm1_only) %>%
    filter(n() == 1L) %>%
    ungroup() %>%
    select(ADM1_CODE, gaul_adm0_name, gaul_adm1_name, key_adm1_only)
  
  gbd_matched <- gbd_sub %>%
    distinct(adm1_name) %>%
    mutate(key_adm1_only = canon(adm1_name)) %>%
    left_join(gaul_unique_adm1, by = "key_adm1_only") %>%
    transmute(
      adm0_name = gaul_adm0_name,
      adm1_name = gaul_adm1_name,
      adm1_code = ADM1_CODE
    ) %>%
    filter(!is.na(adm1_code)) %>%
    distinct()
}

# 2.3 If gbd_matched exists, build a strong crosswalk using both adm0 & adm1 (preferred)
if (all(c("adm0_name","adm1_name") %in% names(gbd_matched))) {
  gbd_keys <- gbd_matched %>%
    transmute(
      adm0_name, adm1_name,
      key_norm = paste0(canon(adm0_name), "|", canon(adm1_name))
    ) %>% distinct()
  
  xwalk <- gbd_keys %>%
    left_join(
      gaul_prop_df %>% select(key_norm, ADM1_CODE, gaul_adm0_name, gaul_adm1_name),
      by = "key_norm"
    )
  
  matched_codes_chr <- xwalk %>%
    filter(!is.na(ADM1_CODE)) %>%
    distinct(ADM1_CODE) %>%
    pull(ADM1_CODE)
} else {
  # fallback already produced a matched subset with 'adm1_code'
  matched_codes_chr <- gbd_matched$adm1_code
}

stopifnot(length(matched_codes_chr) > 0)

# 2.4 Build EE regions_fc filtered by those ADM1_CODEs, and pin identity props as strings
matched_codes_int <- suppressWarnings(as.integer(matched_codes_chr))
stopifnot(!any(is.na(matched_codes_int)))

regions_fc <- ee$FeatureCollection("FAO/GAUL/2015/level1")$select(
  c("ADM0_NAME","ADM1_NAME","ADM1_CODE")
)$
  filter(ee$Filter$inList("ADM1_CODE", ee$List(as.list(matched_codes_int))))$
  map(function(f) {
    f <- ee$Feature(f)
    f$set(
      "adm1_code", ee$String(ee$Number(f$get("ADM1_CODE"))$format()),
      "adm1_name", ee$String(f$get("ADM1_NAME")),
      "adm0_name", ee$String(f$get("ADM0_NAME"))
    )
  })

# Quick check
size_ok <- tryCatch(regions_fc$size()$getInfo(), error = function(e) 0)
message(sprintf("Matched GAUL regions: %s", size_ok))
stopifnot(size_ok > 0)

## ===============================
## QC BATCH EXPORTER (server-side)
## ===============================

# ---- config knobs ----
QC_BUFFER_M            <- 50000L     # AOI buffer for ships/near-water
QC_TILE_SCALE          <- 4L
QC_MAX_PIX             <- 1e13
QC_REGIONS_PER_CHUNK   <- 50L        # how many ADM1s per export file
QC_PAUSE_BETWEEN_TASKS <- 0.3        # seconds, to avoid request_id collisions
QC_GHSL_SCALE_M <- 100L   # GHSL built_surface native scale (m)
QC_GEOM_SIMPLIFY_M   <- 3000L    # simplify region geoms before reduceRegion

# Reuse datasets / helpers from your QC block (already defined above):
# - gsw/occ/sea, wpop, era5, chirps, viirs, dmsp
# - WATER_THRESH, PROJ_M500, PROJ_M10000
# - pop_native_for_year(), ghsl_m2_for_year(), era_bands_for_year(),
#   precip_for_year(), nl_image_for_year(), vessels_img_for_year(),
#   sar_ship_idx_for_year(), wealth_img_base
# - region_aoi()

# Small helper for NA (NaN) on server
.ee_nan <- function() ee$Number(0)$divide(ee$Number(0))

# Build one EE mapper that turns a region Feature into a QC Feature (server-side)

# keep your knobs as-is, incl. QC_GHSL_SCALE_M <- 100L

ee_qc_mapper <- function(y_int) {
  function(f) {
    f <- ee$Feature(f)
    
    # ---- local constants/knobs (no free vars) ----
    water_thresh <- 10L
    buffer_m     <- QC_BUFFER_M
    ghsl_scale_m <- QC_GHSL_SCALE_M
    proj_m500    <- ee$Projection("EPSG:3857")$atScale(500L)
    proj_m10000  <- ee$Projection("EPSG:3857")$atScale(10000L)
    gfw_id       <- "GFW/GFF/V1/vessel_hours"
    include_sar  <- FALSE    # flip to TRUE when you actually implement SAR
    
    # ---- datasets (all local) ----
    gsw   <- ee$Image("JRC/GSW1_4/GlobalSurfaceWater")
    occ_  <- gsw$select("occurrence")
    sea_  <- gsw$select("seasonality")
    chirp <- ee$ImageCollection("UCSB-CHG/CHIRPS/DAILY")
    era5c <- ee$ImageCollection("ECMWF/ERA5_LAND/HOURLY")
    viir  <- ee$ImageCollection("NOAA/VIIRS/DNB/MONTHLY_V1/VCMSLCFG")
    dmsp  <- ee$ImageCollection("NOAA/DMSP-OLS/NIGHTTIME_LIGHTS")
    wpopc <- ee$ImageCollection("WorldPop/GP/100m/pop")
    
    # wealth (optional RWI asset) -> NA image if not provided
    wealth_img <- {
      if (exists("RWI_IMAGE_ASSET") && is.character(RWI_IMAGE_ASSET) && nzchar(RWI_IMAGE_ASSET)) {
        ee$Image(RWI_IMAGE_ASSET)$toFloat()$rename("wealth")
      } else {
        ee$Image$constant(0)$updateMask(ee$Image$constant(0))$rename("wealth")
      }
    }
    
    # ---- identities / AOI ----
    geom_raw <- f$geometry()
    geom     <- geom_raw$simplify(ee$Number(QC_GEOM_SIMPLIFY_M))     # << new
    aoi      <- geom$transform("EPSG:3857", 1)$buffer(as.integer(buffer_m))$
      transform("EPSG:4326", 1)     
    
    # ---- near-water mask @ true 500 m ----
    any_m  <- occ_$gt(water_thresh)$reproject(proj_m500)
    dist_m <- any_m$distance(ee$Kernel$euclidean(1))
    m500   <- dist_m$lte(500L)
    
    # ---- per-year images (inline helpers) ----
    y_i <- as.integer(y_int)
    
    # WorldPop native (2000..2020)
    y_pop  <- max(min(y_i, 2020L), 2000L)
    pop_nat <- wpopc$filterDate(sprintf("%d-01-01", y_pop), sprintf("%d-12-31", y_pop))$
      mosaic()$toFloat()$clip(aoi)$rename("pop_nat")
    
    # GHSL built_surface m² @ ~100 m (multi-epoch snapped to 5y)
    snap5 <- max(min(round(y_i/5)*5, 2030L), 1975L)
    ghsl_m2 <- ee$Image(sprintf("JRC/GHSL/P2023A/GHS_BUILT_S/%d", snap5))$
      select("built_surface")$toFloat()$clip(aoi)
    
    # ERA5 bands (tmean °C, hot days >=30 °C, wind p95)
    era_y <- era5c$
      filterDate(sprintf("%d-01-01", y_i), sprintf("%d-12-31", y_i))$
      filter(ee$Filter$calendarRange(12L, 12L, "hour"))$
      select(c("temperature_2m","u_component_of_wind_10m","v_component_of_wind_10m"))$
      map(function(img){
        t <- img$select("temperature_2m")$subtract(273.15)$rename("t_mean_c")
        w <- img$select("u_component_of_wind_10m")$hypot(img$select("v_component_of_wind_10m"))$rename("wind10m")
        t$addBands(w)
      })
    era_img <- era_y$select("t_mean_c")$mean()$
      addBands(era_y$select("t_mean_c")$map(function(i) i$gte(30))$sum()$toFloat()$rename("hot_days_ge30"))$
      addBands(era_y$select("wind10m")$reduce(ee$Reducer$percentile(list(95)))$toFloat()$rename("wind10m_p95"))
    
    # CHIRPS yearly precip (mm)
    prcp_img <- chirp$filterDate(sprintf("%d-01-01", y_i), sprintf("%d-12-31", y_i))$sum()$toFloat()$rename("prcp")
    
    # Night lights (prefer VIIRS else DMSP else 0)
    viirs_y <- viir$filterDate(sprintf("%d-01-01", y_i), sprintf("%d-12-31", y_i))$select("avg_rad")
    y_dmsp  <- max(min(y_i, 2013L), 2000L)
    dmsp_y  <- dmsp$filter(ee$Filter$eq("year", y_dmsp))$select("stable_lights")
    nl_img  <- ee$Image(ee$Algorithms$If(
      viirs_y$size()$gt(0), viirs_y$mean()$toFloat()$rename("nl"),
      ee$Algorithms$If(dmsp_y$size()$gt(0), dmsp_y$mosaic()$toFloat()$rename("nl"),
                       ee$Image$constant(0)$toFloat()$rename("nl"))
    ))
    
    # Ships (pure EE path; cannot “catch” TOU errors here)
    ship_img <- {
      gfw <- ee$ImageCollection(gfw_id)$
        filterDate(sprintf("%d-01-01", y_i), sprintf("%d-12-31", y_i))$
        filterBounds(aoi)
      
      zeros3 <- ee$Image$constant(list(0,0,0))$toFloat()$rename(c("vess_km2","gfw_imgs","vhours_sum"))$reproject(proj_m10000)
      flag   <- ee$Image$constant(0)$toFloat()$rename("gfw_eval_failed")$reproject(proj_m10000)
      
      ee$Image(ee$Algorithms$If(
        gfw$size()$gt(0),
        {
          vh  <- gfw$sum()$unmask(0)$reproject(proj_m10000)
          vh1 <- ee$Image(ee$Algorithms$If(
            vh$bandNames()$size()$gt(1),
            vh$reduce(ee$Reducer$sum())$rename("vhours"),
            vh$rename("vhours")))$reproject(proj_m10000)
          pxk2 <- ee$Image$pixelArea()$divide(1e6)$reproject(proj_m10000)
          vess <- vh1$divide(pxk2)$rename("vess_km2")$unmask(0)$reproject(proj_m10000)
          imgs <- ee$Image$constant(ee$Number(gfw$size()))$toFloat()$rename("gfw_imgs")$reproject(proj_m10000)
          vess$addBands(imgs)$addBands(vh1$rename("vhours_sum"))$addBands(flag)$unmask(0)$reproject(proj_m10000)
        },
        zeros3$addBands(flag)
      ))
    }
    
    # SAR (placeholder → zeros)
    sar_img <- if (include_sar) {
      # TODO: implement if/when needed
      ee$Image$constant(0)$rename("sar_ship")$reproject(proj_m10000)
    } else {
      ee$Image$constant(0)$rename("sar_ship")$reproject(proj_m10000)
    }
    
    # ---- totals/sums ----
    area_km2 <- ee$Number(
      ee$Image$pixelArea()$rename("a")$
        reduceRegion(ee$Reducer$sum(), geom, scale = 100L,
                     maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE)$
        get("a")
    )$divide(1e6)
    
    pop_total <- pop_nat$unmask(0)$reduceRegion(
      ee$Reducer$sum(), geom, scale = 100L,
      maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE
    )$get("pop_nat")
    
    pop_n500 <- pop_nat$updateMask(m500)$unmask(0)$reduceRegion(
      ee$Reducer$sum(), geom, scale = 100L,
      maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE
    )$get("pop_nat")
    
    built_m2 <- ghsl_m2$unmask(0)$reduceRegion(
      ee$Reducer$sum(), geom, scale = ghsl_scale_m,
      maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE
    )$get("built_surface")
    built_km2 <- ee$Algorithms$If(
      ee$Number(built_m2)$gte(0), ee$Number(built_m2)$divide(1e6),
      ee$Number(0)$divide(ee$Number(0))
    )
    
    # BUGFIX: rename before reduce so the band exists
    built_n500_m2 <- ghsl_m2$updateMask(m500)$rename("built_m2_n500")$unmask(0)$reduceRegion(
      ee$Reducer$sum(), geom, scale = ghsl_scale_m,
      maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE
    )$get("built_m2_n500")
    built_n500 <- ee$Algorithms$If(
      ee$Number(built_n500_m2)$gte(0), ee$Number(built_n500_m2)$divide(1e6),
      ee$Number(0)$divide(ee$Number(0))
    )
    
    water_any_km2 <- occ_$gt(water_thresh)$selfMask()$
      multiply(ee$Image$pixelArea()$divide(1e6))$rename("w")$
      reduceRegion(ee$Reducer$sum(), geom, scale = 30L,
                   maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE)$
      get("w")
    
    water_perm_km2 <- sea_$eq(12)$selfMask()$
      multiply(ee$Image$pixelArea()$divide(1e6))$rename("wp")$
      reduceRegion(ee$Reducer$sum(), geom, scale = 30L,
                   maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE)$
      get("wp")
    
    shoreline_km <- ee$Algorithms$CannyEdgeDetector(
      occ_$gt(water_thresh)$selfMask()$toUint8(), 0.7, 1
    )$focal_max(1)$gt(0)$
      multiply(ee$Image$pixelArea()$sqrt())$divide(1000)$rename("L")$
      reduceRegion(ee$Reducer$sum(), geom, scale = 30L,
                   maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE)$
      get("L")
    
    # flood pop (<=5 m + within 500 m of water)
    fab <- ee$ImageCollection("projects/sat-io/open-datasets/FABDEM")$select("b1")$mosaic()$clip(aoi)
    flood_mask <- fab$lt(5)$And(dist_m$lte(500))$selfMask()
    pop_flood <- pop_nat$updateMask(flood_mask)$unmask(0)$reduceRegion(
      ee$Reducer$sum(), geom, scale = 100L,
      maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE
    )$get("pop_nat")
    
    # ---- means ----
    tmean    <- era_img$reduceRegion(ee$Reducer$mean(), geom, scale = 10000L,
                                     maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE)$get("t_mean_c")
    hot30    <- era_img$reduceRegion(ee$Reducer$mean(), geom, scale = 10000L,
                                     maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE)$get("hot_days_ge30")
    wind_p95 <- era_img$reduceRegion(ee$Reducer$mean(), geom, scale = 10000L,
                                     maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE)$get("wind10m_p95")
    prcp     <- prcp_img$reduceRegion(ee$Reducer$mean(), geom, scale = 5000L,
                                      maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE)$get("prcp")
    nl       <- nl_img$reduceRegion(ee$Reducer$mean(),  geom, scale = 500L,
                                    maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE)$get("nl")
    rwi_n500 <- wealth_img$updateMask(m500)$reduceRegion(
      ee$Reducer$mean(), geom, scale = 10000L,
      maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE)$get("wealth")
    
    vess_km2 <- ship_img$select("vess_km2")$reduceRegion(ee$Reducer$mean(), geom, scale = 10000L,
                                                         maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE)$get("vess_km2")
    gfw_imgs <- ship_img$select("gfw_imgs")$reduceRegion(ee$Reducer$mean(), geom, scale = 10000L,
                                                         maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE)$get("gfw_imgs")
    vhours_sum <- ship_img$select("vhours_sum")$reduceRegion(ee$Reducer$sum(), geom, scale = 10000L,
                                                             maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE)$get("vhours_sum")
    gfw_eval_failed <- ship_img$select("gfw_eval_failed")$reduceRegion(ee$Reducer$mean(), geom, scale = 10000L,
                                                                       maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE)$get("gfw_eval_failed")
    sar_ship <- sar_img$reduceRegion(ee$Reducer$mean(), geom, scale = 10000L,
                                     maxPixels = QC_MAX_PIX, bestEffort = TRUE, tileScale = QC_TILE_SCALE)$get("sar_ship")
    
    # ---- derived ----
    nan <- ee$Number(0)$divide(ee$Number(0))
    water_any_share  <- ee$Algorithms$If(ee$Number(area_km2)$gt(0), ee$Number(water_any_km2)$divide(area_km2), nan)
    water_perm_share <- ee$Algorithms$If(ee$Number(area_km2)$gt(0), ee$Number(water_perm_km2)$divide(area_km2), nan)
    shore_dens       <- ee$Algorithms$If(ee$Number(area_km2)$gt(0), ee$Number(shoreline_km)$divide(area_km2), nan)
    crowd            <- ee$Algorithms$If(ee$Number(built_km2)$gt(0), ee$Number(pop_total)$divide(built_km2), nan)
    crowd_n500       <- ee$Algorithms$If(ee$Number(built_n500)$gt(0), ee$Number(pop_n500)$divide(built_n500), nan)
    wealth_nl        <- nl  # night-lights as wealth proxy
    
    f$set(list(
      a0 = f$get("adm0_name"),
      a1 = f$get("adm1_name"),
      ac = f$get("adm1_code"),
      yr = y_i,
      
      pop_total = pop_total,
      built_km2 = built_km2,
      water_any_km2 = water_any_km2,
      water_perm_km2 = water_perm_km2,
      water_any_share = water_any_share,
      water_perm_share = water_perm_share,
      shoreline_km = shoreline_km,
      shore_dens = shore_dens,
      pop_flood = pop_flood,
      pop_n500 = pop_n500,
      crowd = crowd,
      crowd_n500 = crowd_n500,
      
      rwi_n500 = rwi_n500,
      wealth_nl = wealth_nl,
      
      tmean = tmean, hot30 = hot30, wind_p95 = wind_p95, prcp = prcp, nl = nl,
      
      vess_km2 = vess_km2, sar_ship = sar_ship,
      gfw_imgs = gfw_imgs, vhours_sum = vhours_sum, gfw_eval_failed = gfw_eval_failed
    ))$setGeometry(NULL)
  }
}


# Build an EE FeatureCollection for a chunk of ADM1 codes in a given year
ee_qc_fc_for_codes_year <- function(codes_chr, y_int) {
  subfc <- regions_fc$filter(
    ee$Filter$inList("adm1_code", ee$List(as.list(as.character(codes_chr))))
  )
  subfc$map(ee_qc_mapper(as.integer(y_int)))$
    map(function(f) ee$Feature(NULL, ee$Feature(f)$toDictionary()))
}

# Ordered column list for export
QC_COLS <- c(
  "a0","a1","ac","yr",
  "pop_total","built_km2",
  "water_any_km2","water_perm_km2","water_any_share","water_perm_share",
  "shoreline_km","shore_dens",
  "pop_flood",
  "pop_n500","crowd","crowd_n500",
  "rwi_n500","wealth_nl",
  "tmean","hot30","wind_p95","prcp","nl",
  "vess_km2","sar_ship","gfw_imgs","vhours_sum","gfw_eval_failed"
)

# --- launcher: per-year, chunked over ADM1s ---
launch_qc_exports <- function(years,
                              regions_per_chunk = QC_REGIONS_PER_CHUNK,
                              folder = "ee_drowning_exports",
                              prefix_base = "qc_full",
                              pause_between_tasks = QC_PAUSE_BETWEEN_TASKS) {
  codes <- as.character(reticulate::py_to_r(regions_fc$aggregate_array("adm1_code")$getInfo()))
  yrs   <- sort(unique(as.integer(years)))
  
  tasks <- list()
  for (yy in yrs) {
    message("=== Year ", yy, " ===")
    idx <- seq_along(codes)
    chunks <- split(codes, ceiling(idx / regions_per_chunk))
    for (i in seq_along(chunks)) {
      fc  <- ee_qc_fc_for_codes_year(chunks[[i]], yy)
      suf <- sprintf("y%04d_chunk%03d", yy, i)
      desc <- sprintf("qc_%s", suf)
      pfx  <- sprintf("%s_%s", prefix_base, suf)
      
      # Use your Python Drive exporter with retry
      task <- .py_export_table_to_drive(
        fc, description = desc, folder = folder,
        prefix = pfx, selectors = reticulate::r_to_py(QC_COLS)
      )
      tasks <- c(tasks, list(task))
      if (pause_between_tasks > 0) Sys.sleep(pause_between_tasks)
    }
  }
  invisible(tasks)
}

# --- Ensure the Python Drive exporter exists ---
ensure_py_exporter <- function() {
  if (!exists(".py_export_table_to_drive", inherits = TRUE)) {
    reticulate::py_run_string(
      "import ee, time, random
def _export_table_to_drive(fc, description, folder, prefix, selectors, max_retries=3):
    base_desc = description
    base_pfx  = prefix
    attempt = 0
    while True:
        suf = hex(random.getrandbits(16))[2:]
        desc = f'{base_desc}_{suf}'
        pfx  = f'{base_pfx}_{suf}'
        try:
            task = ee.batch.Export.table.toDrive(
                collection=fc, description=desc, folder=folder,
                fileNamePrefix=pfx, fileFormat='CSV', selectors=selectors
            )
            task.start()
            return task
        except Exception as e:
            msg = str(e)
            attempt += 1
            if ('request_id' in msg) or ('Operation was already started' in msg):
                if attempt <= max_retries:
                    time.sleep((2 ** attempt) + random.random())
                    continue
            raise
")
    assign(".py_export_table_to_drive",
           reticulate::py_eval("_export_table_to_drive"),
           envir = .GlobalEnv)
  }
}

ensure_py_exporter()


# ===== RUN IT =====
# years_to_run <- sort(unique(gbd_sub$year))     # or set explicit years
# tasks <- launch_qc_exports(years_to_run, regions_per_chunk = 50)
# Optionally: lapply(tasks, ee_wait_task)   # if you want to poll

########################################################################
## Download
########################################################################

suppressPackageStartupMessages({
  library(googledrive)
  library(dplyr)
  library(stringr)
  library(readr)
  library(purrr)
  library(tidyr)
  library(janitor)
})

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x

# ------------------------------------------------------------------------------
# Config
# ------------------------------------------------------------------------------
# If you know specific export folder IDs, put them here (can be length>1):
FOLDER_IDS <- c("1Gsy4-DN8riER2EhLSYyYgFYLvHAjJHox")  # your example
# If you also want auto-discovery by name fragment, leave this TRUE:
AUTO_DISCOVER_FOLDERS <- TRUE
EE_FOLDER_NAME_FRAGMENT <- "ee_drowning_exports"

# Accept both new and old file prefixes:
ACCEPT_PREFIXES <- c("qc_full_", "drowning_features_")

# Local destination
local_export_dir <- "C:/Users/ryan_/Documents/R/india-surface-water/ee_exports"
dir.create(local_export_dir, recursive = TRUE, showWarnings = FALSE)

# Output filenames
collated_rds <- file.path(local_export_dir, "ee_features_collated.rds")
collated_csv <- file.path(local_export_dir, "ee_features_collated.csv.gz")
joined_rds   <- file.path(local_export_dir, "ee_features_gbd_joined.rds")
joined_csv   <- file.path(local_export_dir, "ee_features_gbd_joined.csv.gz")

# ------------------------------------------------------------------------------
# 1) Find export folders  (no use of dribble(); safe empties via tibble())
# ------------------------------------------------------------------------------
#find_ee_export_folders <- function(fragment = EE_FOLDER_NAME_FRAGMENT) {
#  # returns a tibble of folders containing the fragment in their name
#  tryCatch(
#    googledrive::drive_find(
#      q = sprintf("mimeType = 'application/vnd.google-apps.folder' and name contains '%s'", fragment),
#      type = "folder",
#      n_max = 1000
#    ),
#    error = function(e) tibble::tibble()
#  )
#}

# If you often see auth prompts, pre-auth once near the top of your script:
# googledrive::drive_auth(email = "ryan_essex@hotmail.com")

#folders_auto <- if (isTRUE(AUTO_DISCOVER_FOLDERS)) find_ee_export_folders() else tibble::tibble()

#folders_by_id <- purrr::map_dfr(FOLDER_IDS, function(fid) {
#  tryCatch(
#    googledrive::drive_get(googledrive::as_id(fid)),
#    error = function(e) tibble::tibble()
#  )
#})

#folders_drib <- dplyr::bind_rows(folders_auto, folders_by_id) |>
#  dplyr::distinct(id, .keep_all = TRUE)

#if (!nrow(folders_drib)) {
#  stop("No Drive folders found. Check FOLDER_IDS or set AUTO_DISCOVER_FOLDERS = TRUE.")
#}
#message("Found ", nrow(folders_drib), " export folder(s).")

# ------------------------------------------------------------------------------
# 2) List matching CSVs in each folder  (error handlers return tibble(), not dribble())
# ------------------------------------------------------------------------------
#list_csvs_in_folder <- function(folder_drib, prefixes = ACCEPT_PREFIXES) {
#  files <- tryCatch(
#    googledrive::drive_ls(path = folder_drib, pattern = "\\.csv$", recursive = FALSE),
#    error = function(e) tibble::tibble()
#  )
#  if (!nrow(files)) return(tibble::tibble())
#  files |>
#    dplyr::mutate(
#      parent_folder = folder_drib$name,
#      parent_id     = folder_drib$id,
#      is_match      = purrr::map_lgl(name, function(nm) any(startsWith(nm, prefixes))),
#      year          = suppressWarnings(readr::parse_integer(stringr::str_extract(name, "(?<!\\d)\\d{4}(?!\\d)")))
#    ) |>
#    dplyr::filter(is_match) |>
#    dplyr::select(name, id, parent_folder, parent_id, drive_resource, year)
#}

# Build the file manifest (no dependency on dribble())
#files_all <- purrr::map_dfr(seq_len(nrow(folders_drib)), function(i) {
#  list_csvs_in_folder(folders_drib[i, ])
#})

#if (!nrow(files_all)) {
#  stop("No matching CSV files found in the discovered folders.")
#}
#message("Discovered ", nrow(files_all), " CSV(s) in Drive.")

# ------------------------------------------------------------------------------
# 3) Download anything missing
# ------------------------------------------------------------------------------
#download_ee_exports <- function(files_drib, local_dir = local_export_dir, overwrite = FALSE) {
#  if (!nrow(files_drib)) return(invisible(character(0)))
#  paths <- character(nrow(files_drib))
#  for (i in seq_len(nrow(files_drib))) {
#    nm <- files_drib$name[i]
#    id <- files_drib$id[i]
#    out_path <- file.path(local_dir, nm)
#    paths[i] <- out_path
#    if (!file.exists(out_path) || isTRUE(overwrite)) {
#      message(sprintf("Downloading: %s → %s", nm, out_path))
#      drive_download(as_id(id), path = out_path, overwrite = TRUE)
#    } else {
#      message(sprintf("Exists (skip): %s", nm))
#    }
#  }
#  invisible(paths)
#}

#download_ee_exports(files_all, overwrite = FALSE)

# ------------------------------------------------------------------------------
# 4) Collate & normalize
# ------------------------------------------------------------------------------
#QC_COLS <- c(
#  "a0","a1","ac","yr",
#  "pop_total","built_km2",
#  "water_any_km2","water_perm_km2","water_any_share","water_perm_share",
#  "shoreline_km","shore_dens",
#  "pop_flood",
#  "pop_n500","crowd","crowd_n500",
#  "rwi_n500","wealth_nl",
#  "tmean","hot30","wind_p95","prcp","nl",
#  "vess_km2","sar_ship","gfw_imgs","vhours_sum","gfw_eval_failed"
#)

#read_one_csv <- function(path) {
#  suppressWarnings(readr::read_csv(path, show_col_types = FALSE)) |>
#    janitor::clean_names()
#}

#coerce_types_safely <- function(df) {
#  df <- df |>
#    mutate(
#      a0 = as.character(.data$a0 %||% NA_character_),
#      a1 = as.character(.data$a1 %||% NA_character_),
#      ac = as.character(.data$ac %||% NA_character_),
#      yr = suppressWarnings(as.integer(.data$yr %||% NA_integer_))
#    )
#  num_cols <- setdiff(intersect(QC_COLS, names(df)), c("a0","a1","ac","yr"))
#  for (nm in num_cols) if (nm %in% names(df)) df[[nm]] <- suppressWarnings(as.numeric(df[[nm]]))
#  df
#}

# Read everything that matches either prefix
#local_csvs <- list.files(local_export_dir, pattern = "\\.csv$", full.names = TRUE)
#local_csvs <- local_csvs[basename(local_csvs) %in% files_all$name]

#if (!length(local_csvs)) stop("No local CSVs present after download.")

#features_raw <- map_dfr(local_csvs, \(p) read_one_csv(p))

# Keep only columns we know about (but don't crash if extras present)
#keep_cols <- intersect(QC_COLS, names(features_raw))
#features <- features_raw |>
#  mutate(across(everything(), identity)) |>
#  select(any_of(keep_cols)) |>
#  coerce_types_safely() |>
#  distinct(ac, yr, .keep_all = TRUE) # de-dup if overlapping chunks

# Save collated features
#write_rds(features, collated_rds, compress = "xz")
#write_csv(features, collated_csv)
#message("Saved collated EE features to:\n- ", collated_rds, "\n- ", collated_csv)

#############################################################################
## Local collate and join
#############################################################################

###############################################################################
## EE exports → Local → Collate → (optional) Join with GBD
## - No Drive calls. Works only from local CSVs you've already downloaded.
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(stringr); library(readr); library(purrr)
  library(tidyr); library(janitor)
})

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x

# ------------------------------------------------------------------------------
# Config (edit path/prefixes as needed)
# ------------------------------------------------------------------------------
local_export_dir <- "C:/Users/ryan_/Documents/R/india-surface-water/ee_exports"
ACCEPT_PREFIXES  <- c("qc_full_", "drowning_features_", "qc_ADM2_", "qc_CITY_")  # include any you use
SAVE_OUTPUTS     <- TRUE

# Output filenames
collated_rds <- file.path(local_export_dir, "ee_features_collated.rds")
collated_csv <- file.path(local_export_dir, "ee_features_collated.csv.gz")
joined_rds   <- file.path(local_export_dir, "ee_features_gbd_joined.rds")
joined_csv   <- file.path(local_export_dir, "ee_features_gbd_joined.csv.gz")

dir.create(local_export_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1) Build local file manifest (this replaces Drive discovery)
# ------------------------------------------------------------------------------
all_csvs <- list.files(local_export_dir, pattern = "\\.csv$", full.names = TRUE)
if (!length(all_csvs)) stop("No CSVs found in: ", local_export_dir)

# keep only accepted prefixes
prefix_regex <- paste0("^(", paste0(stringr::str_replace_all(ACCEPT_PREFIXES, "([\\W])", "\\\\\\1"), collapse = "|"), ")")
keep_idx     <- grepl(prefix_regex, basename(all_csvs))
if (!any(keep_idx)) {
  stop("No CSVs match accepted prefixes in ", local_export_dir, 
       ". Prefixes: ", paste(ACCEPT_PREFIXES, collapse = ", "))
}

files_all <- tibble::tibble(
  name = basename(all_csvs[keep_idx]),
  path = all_csvs[keep_idx],
  year = suppressWarnings(readr::parse_integer(stringr::str_extract(basename(all_csvs[keep_idx]), "(?<!\\d)\\d{4}(?!\\d)")))
)
message("Found ", nrow(files_all), " local CSV(s) to collate.")

# ------------------------------------------------------------------------------
# 2) Collate & normalize
# ------------------------------------------------------------------------------
QC_COLS <- c(
  "a0","a1","ac","yr",
  "pop_total","built_km2",
  "water_any_km2","water_perm_km2","water_any_share","water_perm_share",
  "shoreline_km","shore_dens",
  "pop_flood",
  "pop_n500","crowd","crowd_n500",
  "rwi_n500","wealth_nl",
  "tmean","hot30","wind_p95","prcp","nl",
  "vess_km2","sar_ship","gfw_imgs","vhours_sum","gfw_eval_failed"
)

char_cols <- c("a0","a1","ac")
int_cols  <- c("yr")
num_cols  <- setdiff(QC_COLS, c(char_cols, int_cols))

read_and_normalize <- function(path) {
  df <- suppressWarnings(readr::read_csv(path, show_col_types = FALSE))
  df <- janitor::clean_names(df)
  
  # Add missing columns with correct type
  missing <- setdiff(QC_COLS, names(df))
  for (nm in missing) {
    if (nm %in% char_cols)      df[[nm]] <- NA_character_
    else if (nm %in% int_cols)  df[[nm]] <- NA_integer_
    else                        df[[nm]] <- NA_real_
  }
  
  # Keep exactly the QC columns (canonical order)
  df <- df[, QC_COLS, drop = FALSE]
  
  # Coerce types BEFORE binding
  df <- df %>%
    mutate(
      a0 = as.character(.data$a0),
      a1 = as.character(.data$a1),
      ac = as.character(.data$ac),
      yr = suppressWarnings(as.integer(.data$yr))
    )
  for (nm in num_cols) df[[nm]] <- suppressWarnings(as.numeric(df[[nm]]))
  
  df$src_file <- basename(path)
  df
}

features_raw <- purrr::map_dfr(files_all$path, read_and_normalize)

# Collate: if multiple files have the same (ac, yr), keep the last by filename
features <- features_raw %>%
  arrange(ac, yr, desc(src_file)) %>%
  filter(!is.na(ac), !is.na(yr)) %>%
  distinct(ac, yr, .keep_all = TRUE)

message("Collated rows: ", nrow(features),
        " | ADM codes: ", n_distinct(features$ac),
        " | years: ", n_distinct(features$yr))

# quick peek
features %>% count(yr, sort = TRUE) %>% print(n = 20)

# ---- (optional) save collated features
if (isTRUE(SAVE_OUTPUTS)) {
  readr::write_rds(features, collated_rds, compress = "xz")
  readr::write_csv(features, collated_csv)
  message("Saved collated features to:\n- ", collated_rds, "\n- ", collated_csv)
}

##############
##############

# ------------------------------------------------------------------------------
# 5) Join with your GBD slice
# ------------------------------------------------------------------------------
# Assumes you have 'gbd_data' and the GBD slice `gbd_sub` from earlier in your script.
# Also assumes you've built `gbd_matched` (adm1_name → adm1_code + adm0_name).

if (!exists("gbd_sub")) stop("gbd_sub not found in the environment.")
if (!exists("gbd_matched")) stop("gbd_matched not found; build your crosswalk first.")

gbd_join <- gbd_sub %>%
  left_join(gbd_matched %>% select(adm1_name, adm1_code, adm0_name), by = "adm1_name") %>%
  filter(!is.na(adm1_code)) %>%
  mutate(adm1_code = as.character(adm1_code),
         year = as.integer(year))

# Align names for join keys with features (ac, yr)
features2 <- features %>% rename(adm1_code = ac, year = yr)

dat_joined <- gbd_join %>%
  inner_join(features2, by = c("adm1_code","year"))

message("Joined rows: ", nrow(dat_joined),
        " | ADM1: ", dplyr::n_distinct(dat_joined$adm1_code),
        " | years: ", dplyr::n_distinct(dat_joined$year))

# Save joined data
write_rds(dat_joined, joined_rds, compress = "xz")
write_csv(dat_joined, joined_csv)
message("Saved GBD-joined dataset to:\n- ", joined_rds, "\n- ", joined_csv)

# Optional: response var for modelling (as you had)
dat_joined <- dat_joined %>%
  mutate(y = log(pmax(rate_per100k, 0) + 1e-6))

########################################################################
## Descriptive
########################################################################

################################################################################
## Descriptives & visuals
## - Water exposure: levels & change
## - Maritime coverage: treat “no imagery” → NA (not 0)
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(scales)
  library(readr)
  library(purrr)
})

out_dir <- file.path(local_export_dir, "figs")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

d <- dat_joined %>%
  # Maritime coverage fix:
  mutate(
    gfw_has_coverage = !is.na(gfw_imgs) & is.finite(gfw_imgs) & gfw_imgs > 0 & (is.na(gfw_eval_failed) | gfw_eval_failed == 0),
    vess_km2_adj     = if_else(gfw_has_coverage, as.numeric(vess_km2), NA_real_),
    vhours_sum_adj   = if_else(gfw_has_coverage, as.numeric(vhours_sum), NA_real_)
  )

# ----------------------- quick high-level checks ------------------------------
message("# ADM1: ", n_distinct(d$adm1_code),
        " | years: ", n_distinct(d$year),
        " | coverage (GFW imgs>0): ", percent(mean(d$gfw_has_coverage, na.rm = TRUE)))

# Save a small coverage table by year
cov_year <- d %>%
  group_by(year) %>%
  summarise(
    n_regions = n_distinct(adm1_code),
    n_with_coverage = sum(gfw_has_coverage, na.rm = TRUE),
    share_with_coverage = n_with_coverage / n_regions
  ) %>% ungroup()

#write_csv(cov_year, file.path(local_export_dir, "gfw_coverage_by_year.csv"))

# ====================== 1) Regions with MOST/LEAST water ======================

# Choose latest year per region (so each ADM1 contributes once)
d_latest <- d %>%
  group_by(adm1_code) %>%
  filter(year == max(year, na.rm = TRUE)) %>%
  slice_tail(n = 1) %>%
  ungroup()

# Top/bottom by ANY water share
top_any <- d_latest %>%
  arrange(desc(water_any_share)) %>%
  slice_head(n = 15) %>%
  mutate(label = sprintf("%s — %s", a0, a1))

bot_any <- d_latest %>%
  arrange(water_any_share) %>%
  slice_head(n = 15) %>%
  mutate(label = sprintf("%s — %s", a0, a1))

# Plot: Top 15 water_any_share (latest year)
p_top <- ggplot(top_any, aes(x = reorder(label, water_any_share), y = water_any_share)) +
  geom_col() +
  coord_flip() +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(x = NULL, y = "Share of area that is water (any, %)",
       title = "ADM1 with highest water share (latest year)") +
  theme_minimal(base_size = 12)

print(p_top)

#ggsave(file.path(out_dir, "water_any_share_top15_latest.png"), p_top, width = 8, height = 6, dpi = 200)

# Plot: Bottom 15 water_any_share (latest year)
p_bot <- ggplot(bot_any, aes(x = reorder(label, -water_any_share), y = water_any_share)) +
  geom_col() +
  coord_flip() +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(x = NULL, y = "Share of area that is water (any, %)",
       title = "ADM1 with lowest water share (latest year)") +
  theme_minimal(base_size = 12)

#ggsave(file.path(out_dir, "water_any_share_bottom15_latest.png"), p_bot, width = 8, height = 6, dpi = 200)

print(p_bot)

# ====================== 2) Change over time (trends) ==========================
# Compute first/last and deltas per ADM1 for water_any_share & water_perm_share
delta_tbl <- d %>%
  arrange(adm1_code, year) %>%
  group_by(adm1_code, a0, a1) %>%
  summarise(
    yr_first = min(year, na.rm = TRUE),
    yr_last  = max(year, na.rm = TRUE),
    any_first  = water_any_share[which.min(year)],
    any_last   = water_any_share[which.max(year)],
    perm_first = water_perm_share[which.min(year)],
    perm_last  = water_perm_share[which.max(year)],
    any_delta  = any_last - any_first,
    perm_delta = perm_last - perm_first,
    .groups = "drop"
  )

#write_csv(delta_tbl, file.path(local_export_dir, "water_share_deltas_by_adm1.csv"))

# Top movers (increase) and decliners for ANY water share
top_up   <- delta_tbl %>% arrange(desc(any_delta)) %>% slice_head(n = 12)
top_down <- delta_tbl %>% arrange(any_delta)        %>% slice_head(n = 12)

# Plot deltas (ANY water share)
plot_delta_bar <- function(df, title) {
  ggplot(df, aes(x = reorder(sprintf("%s — %s", a0, a1), any_delta), y = any_delta)) +
    geom_col() +
    coord_flip() +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    labs(x = NULL, y = "Δ any-water share (pp)", title = title,
         subtitle = "First vs last observed year per region") +
    theme_minimal(base_size = 12)
}

p_up   <- plot_delta_bar(top_up,   "Largest increases in water share")
p_down <- plot_delta_bar(top_down, "Largest decreases in water share")

print(p_up)
print(p_down)

#ggsave(file.path(out_dir, "water_any_share_top_increases.png"), p_up, width = 8, height = 6, dpi = 200)
#ggsave(file.path(out_dir, "water_any_share_top_decreases.png"), p_down, width = 8, height = 6, dpi = 200)

# Time-series lines for the top movers (ANY water share)
plot_ts_for <- function(codes, title) {
  dd <- d %>% filter(adm1_code %in% codes)
  ggplot(dd, aes(x = year, y = water_any_share, group = a1)) +
    geom_line() +
    facet_wrap(vars(a0, a1), scales = "free_y") +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    labs(x = NULL, y = "Any-water share (%)", title = title) +
    theme_minimal(base_size = 11)
}

p_ts_up   <- plot_ts_for(top_up$adm1_code,   "Time series: regions with largest increases")
p_ts_down <- plot_ts_for(top_down$adm1_code, "Time series: regions with largest decreases")

print(p_ts_down)
print(p_ts_up)

#ggsave(file.path(out_dir, "water_any_share_ts_top_increases.png"), p_ts_up,   width = 10, height = 8, dpi = 200)
#ggsave(file.path(out_dir, "water_any_share_ts_top_decreases.png"), p_ts_down, width = 10, height = 8, dpi = 200)

# ====================== 3) Maritime data quality & descriptives ===============
# Coverage share over time
p_cov <- ggplot(cov_year, aes(x = year, y = share_with_coverage)) +
  geom_line() +
  geom_point() +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0,1)) +
  labs(x = NULL, y = "Regions with GFW coverage (%)",
       title = "GFW vessel-hours coverage (imagery present)") +
  theme_minimal(base_size = 12)

print(p_cov)
#ggsave(file.path(out_dir, "gfw_coverage_share_by_year.png"), p_cov, width = 8, height = 5, dpi = 200)

# Distribution of vessel density (only where coverage exists)
p_vess <- d %>%
  filter(gfw_has_coverage) %>%
  ggplot(aes(x = factor(year), y = vess_km2_adj)) +
  geom_boxplot(outlier.alpha = 0.3) +
  scale_y_continuous(labels = comma) +
  labs(x = "Year", y = "Vessel-hours per km² (where coverage > 0 images)",
       title = "Vessel activity (coverage-filtered)") +
  theme_minimal(base_size = 12)

print(p_vess)
#ggsave(file.path(out_dir, "vessel_hours_km2_box_by_year.png"), p_vess, width = 10, height = 5.5, dpi = 200)

# Optional: a quick table to verify zeros wiped to NA where no imagery
mar_summary <- d %>%
  summarise(
    rows_total = n(),
    rows_with_imgs = sum(gfw_has_coverage, na.rm = TRUE),
    vess_non_na_after = sum(!is.na(vess_km2_adj)),
    vhours_non_na_after = sum(!is.na(vhours_sum_adj)),
    vess_all_na_share = mean(is.na(vess_km2_adj)),
    vhours_all_na_share = mean(is.na(vhours_sum_adj))
  )

print(mar_summary)
#write_csv(mar_summary, file.path(local_export_dir, "maritime_summary_after_na_fix.csv"))

# ====================== 4) Optional CSVs with top/bottom lists ================
#write_csv(top_any  %>% select(a0, a1, water_any_share, year), file.path(local_export_dir, "top15_water_share_latest.csv"))
#write_csv(bot_any  %>% select(a0, a1, water_any_share, year), file.path(local_export_dir, "bottom15_water_share_latest.csv"))


################################################################################
## Descriptives for modelling GBD drowning rates vs environmental exposures
################################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(stringr)
})

stopifnot(exists("dat_joined"))

# --------------------- 1) Maritime coverage fix -------------------------------
# Coverage: we treat imagery as present only if gfw_imgs>0 AND no eval failure.
d0 <- dat_joined %>%
  mutate(
    gfw_has_coverage = !is.na(gfw_imgs) & is.finite(gfw_imgs) &
      gfw_imgs > 0 & (is.na(gfw_eval_failed) | gfw_eval_failed == 0),
    vess_km2_fixed   = if_else(gfw_has_coverage, as.numeric(vess_km2), NA_real_),
    vhours_sum_fixed = if_else(gfw_has_coverage, as.numeric(vhours_sum), NA_real_)
  )

cat("\n# Maritime coverage check (share of rows with imagery by year)\n")
d0 %>%
  group_by(year) %>%
  summarise(
    n = n(),
    with_coverage = sum(gfw_has_coverage, na.rm = TRUE),
    share = with_coverage / n
  ) %>%
  arrange(year) %>%
  print(n = 50)

cat("\n# Maritime zeros that are likely 'no data' (pre-fix vs post-fix)\n")
mar_zero_tbl <- tibble(
  metric = c("vess_km2", "vhours_sum"),
  zeros_before = c(sum(d0$vess_km2 == 0, na.rm = TRUE),
                   sum(d0$vhours_sum == 0, na.rm = TRUE)),
  NAs_after = c(sum(is.na(d0$vess_km2_fixed)),
                sum(is.na(d0$vhours_sum_fixed))),
  coverage_rows = sum(d0$gfw_has_coverage, na.rm = TRUE),
  total_rows = nrow(d0)
)
print(mar_zero_tbl)

# --------------------- 2) Candidate predictors & outcome ----------------------
# Choose a clean set of environmental exposures (adjust as you like)
predictors <- c(
  "water_any_share","water_perm_share","shore_dens",
  "pop_total","pop_n500","crowd","crowd_n500",
  "rwi_n500","wealth_nl",   # either/both; you can drop one later
  "tmean","hot30","wind_p95","prcp","nl",
  "vess_km2_fixed"          # coverage-adjusted maritime metric
)

# Keep only columns that actually exist in your current dataset
predictors <- intersect(predictors, names(d0))

# Outcome from GBD (keep both raw rate and your log(y))
outcome <- c("rate_per100k","y")
outcome <- intersect(outcome, names(d0))

cat("\n# Using predictors:\n"); print(predictors)
cat("\n# Using outcome(s):\n"); print(outcome)

# Modelling frame (do NOT drop NAs yet; we want to see missingness)
df <- d0 %>%
  select(a0, a1, adm1_code, year, all_of(outcome), all_of(predictors))

# --------------------- 3) Missingness (overall & by year) --------------------
cat("\n# Missingness by variable (overall)\n")
miss_overall <- df %>%
  summarise(across(all_of(c(outcome, predictors)), ~sum(is.na(.)))) %>%
  pivot_longer(everything(), names_to = "variable", values_to = "n_na") %>%
  mutate(pct_na = n_na / nrow(df))
miss_overall %>%
  arrange(desc(pct_na)) %>%
  print(n = 100)

cat("\n# Missingness by variable & year (first 200 rows)\n")
miss_by_year <- df %>%
  group_by(year) %>%
  summarise(across(all_of(c(outcome, predictors)), ~sum(is.na(.))), .groups = "drop") %>%
  arrange(year)
print(miss_by_year, n = 200)

# --------------------- 4) Basic descriptives (median, IQR, etc.) -------------
desc_stats <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (!length(x)) return(c(n=0, min=NA, q1=NA, med=NA, mean=NA, q3=NA, max=NA))
  qs <- quantile(x, probs = c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE)
  c(n=length(x), min=min(x), q1=qs[1], med=qs[2], mean=mean(x), q3=qs[3], max=max(x))
}

cat("\n# Descriptives for predictors (using available values)\n")
desc_tbl <- map_dfr(predictors, function(v) {
  as_tibble_row(setNames(list(v), "variable")) %>%
    bind_cols(as_tibble_row(desc_stats(df[[v]])))
})
print(desc_tbl, n = 200)

cat("\n# Descriptives for outcome(s)\n")
desc_out <- map_dfr(outcome, function(v) {
  as_tibble_row(setNames(list(v), "variable")) %>%
    bind_cols(as_tibble_row(desc_stats(df[[v]])))
})
print(desc_out, n = 50)

# --------------------- 5) Spearman correlations with outcome -----------------
# Use complete cases pairwise vs outcome; this is *not* a model yet.
if ("rate_per100k" %in% outcome) {
  cat("\n# Spearman rho with rate_per100k\n")
  cor_rate <- map_dfr(predictors, function(v) {
    ok <- complete.cases(df[[v]], df$rate_per100k)
    if (!any(ok)) return(tibble(variable = v, rho = NA_real_, p_value = NA_real_, n = 0))
    ct <- suppressWarnings(cor.test(df[[v]][ok], df$rate_per100k[ok], method = "spearman", exact = FALSE))
    tibble(variable = v, rho = unname(ct$estimate), p_value = unname(ct$p.value), n = sum(ok))
  }) %>% arrange(desc(abs(rho)))
  print(cor_rate, n = 200)
}

if ("y" %in% outcome) {
  cat("\n# Spearman rho with log outcome y\n")
  cor_y <- map_dfr(predictors, function(v) {
    ok <- complete.cases(df[[v]], df$y)
    if (!any(ok)) return(tibble(variable = v, rho = NA_real_, p_value = NA_real_, n = 0))
    ct <- suppressWarnings(cor.test(df[[v]][ok], df$y[ok], method = "spearman", exact = FALSE))
    tibble(variable = v, rho = unname(ct$estimate), p_value = unname(ct$p.value), n = sum(ok))
  }) %>% arrange(desc(abs(rho)))
  print(cor_y, n = 200)
}

# --------------------- 6) Collinearity scan among predictors -----------------
cat("\n# High-collinearity predictor pairs (|rho| >= 0.80)\n")

# Optionally prune predictors that are all-NA or duplicates before scanning
pred_use <- predictors
# Drop rwi_n500 (all NA)
pred_use <- setdiff(pred_use, "rwi_n500")
# If nl and wealth_nl are the same series, keep only one (we'll auto-check)
same_series <- function(a, b, df) {
  xa <- df[[a]]; xb <- df[[b]]
  ok <- complete.cases(xa, xb)
  if (!any(ok)) return(FALSE)
  # Treat as "same" if correlation ~1 and values match on complete cases
  suppressWarnings(abs(cor(xa[ok], xb[ok])) > 0.999 & all(xa[ok] == xb[ok]))
}
if ("nl" %in% pred_use && "wealth_nl" %in% pred_use && same_series("nl","wealth_nl", df)) {
  message("`nl` and `wealth_nl` are identical on observed rows → dropping `wealth_nl`.")
  pred_use <- setdiff(pred_use, "wealth_nl")
}

# Pairwise Spearman using combn()
pair_list <- combn(pred_use, 2, simplify = FALSE)
pairs_tbl <- purrr::map_dfr(pair_list, function(pr) {
  v1 <- pr[1]; v2 <- pr[2]
  x1 <- df[[v1]]; x2 <- df[[v2]]
  ok <- stats::complete.cases(x1, x2)
  if (!any(ok)) return(tibble::tibble(var1 = v1, var2 = v2, rho = NA_real_, n = 0))
  tibble::tibble(
    var1 = v1,
    var2 = v2,
    rho  = suppressWarnings(cor(x1[ok], x2[ok], method = "spearman")),
    n    = sum(ok)
  )
})

pairs_tbl %>%
  dplyr::filter(is.finite(rho), abs(rho) >= 0.60) %>%
  dplyr::arrange(dplyr::desc(abs(rho))) %>%
  print(n = 200)

# --------------------- 7) Build a clean modelling frame (in-memory only) -----
# Final predictor set for modelling (after the pruning above)
pred_final <- pred_use

model_df <- df %>%
  dplyr::transmute(
    a0, a1, adm1_code, year,
    rate_per100k = rate_per100k,
    y = if ("y" %in% names(df)) y else log(pmax(rate_per100k, 0) + 1e-6),
    !!!rlang::syms(pred_final)
  )

cat("\n# Modelling frame summary (non-missing outcome)\n")
model_df %>%
  dplyr::filter(!is.na(rate_per100k)) %>%
  dplyr::summarise(
    rows = dplyr::n(),
    adm1 = dplyr::n_distinct(adm1_code),
    years = dplyr::n_distinct(year),
    min_year = min(year, na.rm = TRUE),
    max_year = max(year, na.rm = TRUE)
  ) %>% print()

cat("\n# Head (12 rows)\n")
print(head(model_df, 12))

########################################################################
## Modelling - Identifying most influential variables re. environemental exposure
########################################################################

###############################################################################
## Modelling: Between (A), Within FE (B), Maritime FE (C: all vs coastal)
## - Keep only `nl` (drop RWI)
## - Use log1p(pop_n500)
## - Compare linear vs spline specifications
## - Model C: run for all regions and coastal-only
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(stringr)
  library(mgcv)       # GAM
  library(fixest)     # FE models + etable
  library(splines)    # ns() bases
})

stopifnot(exists("dat_joined"))

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x

## ---------------------------------------------------------------------------
## 0) Prep: ensure maritime coverage-fix object `d0` exists; define coastal flag
## ---------------------------------------------------------------------------
if (!exists("d0")) {
  d0 <- dat_joined %>%
    mutate(
      gfw_has_coverage = !is.na(gfw_imgs) & is.finite(gfw_imgs) &
        gfw_imgs > 0 & (is.na(gfw_eval_failed) | gfw_eval_failed == 0),
      vess_km2_fixed   = if_else(gfw_has_coverage, as.numeric(vess_km2), NA_real_)
    )
}

# Coastal definition (tunable):
COASTAL_MIN_SHORE_DENS <- 0.05  # km coastline per km^2; set to 0.00 to be permissive
d0 <- d0 %>%
  mutate(
    coastal = dplyr::coalesce( shore_dens > COASTAL_MIN_SHORE_DENS,
                               shoreline_km > 0,            # fallback if shore_dens missing
                               water_any_share > 0,         # last-resort fallback
                               FALSE)
  )

cat("\n# Coastal flag summary (current threshold = ", COASTAL_MIN_SHORE_DENS, ")\n", sep = "")
d0 %>% distinct(adm1_code, coastal) %>% count(coastal) %>% print()

## ---------------------------------------------------------------------------
## A) BETWEEN-ADM1 models (one row per ADM1): Linear vs GAM (splines)
## ---------------------------------------------------------------------------
between <- dat_joined %>%
  mutate(log1p_pop_n500 = log1p(pop_n500)) %>%
  group_by(adm1_code) %>%
  summarise(
    y = mean(y),  # log(rate)
    water_perm_share = first(water_perm_share),
    nl = mean(nl),
    tmean = mean(tmean),
    prcp = mean(prcp, na.rm = TRUE),
    wind_p95 = mean(wind_p95),
    log1p_pop_n500 = mean(log1p_pop_n500, na.rm = TRUE),
    .groups = "drop"
  ) %>% 
  select(adm1_code, y, tmean, prcp, log1p_pop_n500, water_perm_share, nl, wind_p95) %>%
  na.omit()

cat("\n# BETWEEN data: ADM1 n = ", nrow(between), "\n", sep = "")
print(summary(between[, -1]))

# Linear OLS
mA_lin <- lm(y ~ tmean + prcp + log1p_pop_n500 + water_perm_share + nl + wind_p95,
             data = between)

# GAM with smooths for the variables most likely nonlinear
mA_gam <- gam(y ~ s(tmean, k = 5) + s(prcp, k = 5) + s(log1p_pop_n500, k = 5) +
                water_perm_share + nl + wind_p95,
              data = between, method = "REML")

cat("\n## Model A: Linear OLS vs GAM (Between)\n")
cat("\n-- OLS summary --\n"); print(summary(mA_lin))
cat("\n-- GAM summary --\n"); print(summary(mA_gam))

# Quick fit comparison
cat("\n-- Model AIC/BIC --\n")
AIC_BIC_A <- data.frame(
  model = c("A_linear","A_gam"),
  AIC   = c(AIC(mA_lin), AIC(mA_gam)),
  BIC   = c(BIC(mA_lin), BIC(mA_gam))
)
print(AIC_BIC_A, row.names = FALSE)

## ---------------------------------------------------------------------------
## B) WITHIN (Two-way FE): Linear vs NS() splines for key time-varying vars
## ---------------------------------------------------------------------------
panel <- dat_joined %>%
  mutate(log1p_pop_n500 = log1p(pop_n500)) %>%
  select(adm1_code, year, y, tmean, prcp, wind_p95, nl, log1p_pop_n500) %>%
  na.omit()

cat("\n# PANEL data: rows = ", nrow(panel),
    " | ADM1 = ", dplyr::n_distinct(panel$adm1_code),
    " | years = ", dplyr::n_distinct(panel$year), "\n", sep = "")

# Linear FE
mB_lin <- feols(y ~ tmean + prcp + wind_p95 + nl + log1p_pop_n500 |
                  adm1_code + year,
                data = panel, cluster = ~adm1_code)

# FE with natural splines for possible nonlinearity
mB_ns  <- feols(y ~ ns(tmean, df = 4) + ns(prcp, df = 4) + ns(log1p_pop_n500, df = 4) +
                  wind_p95 + nl |
                  adm1_code + year,
                data = panel, cluster = ~adm1_code)

cat("\n## Model B: Linear FE vs FE with spline bases (Within)\n")
etable(list(mB_lin, mB_ns), se = "cluster", tex = FALSE,
       headers = c("B_linear","B_ns_splines"))

## ---------------------------------------------------------------------------
## C) Maritime 2012–2016 FE: All regions vs Coastal-only; Linear vs Splines
## ---------------------------------------------------------------------------
mar_base <- d0 %>%
  filter(year %in% 2012:2016) %>%
  mutate(
    log1p_pop_n500 = log1p(pop_n500),
    log1p_vess     = log1p(pmax(vess_km2_fixed %||% NA_real_, 0))
  ) %>%
  select(adm1_code, year, y, tmean, prcp, wind_p95, nl,
         log1p_pop_n500, log1p_vess, coastal)

# ALL regions with non-missing features
mar_all <- mar_base %>% drop_na(y, tmean, prcp, wind_p95, nl, log1p_pop_n500, log1p_vess)
cat("\n# Maritime ALL: rows = ", nrow(mar_all),
    " | ADM1 = ", n_distinct(mar_all$adm1_code),
    " | years = ", n_distinct(mar_all$year), "\n", sep = "")

# COASTAL-only subset
mar_coast <- mar_all %>% filter(coastal)
cat("# Maritime COASTAL: rows = ", nrow(mar_coast),
    " | ADM1 = ", n_distinct(mar_coast$adm1_code),
    " | years = ", n_distinct(mar_coast$year), "\n", sep = "")

# Linear FE (ALL and COASTAL)
mC_all_lin <- feols(y ~ tmean + prcp + wind_p95 + nl + log1p_pop_n500 + log1p_vess |
                      adm1_code + year,
                    data = mar_all, cluster = ~adm1_code)

mC_coast_lin <- feols(y ~ tmean + prcp + wind_p95 + nl + log1p_pop_n500 + log1p_vess |
                        adm1_code + year,
                      data = mar_coast, cluster = ~adm1_code)

# FE with spline bases for climate/pop (ALL and COASTAL)
mC_all_ns <- feols(y ~ ns(tmean, 4) + ns(prcp, 4) + ns(log1p_pop_n500, 4) +
                     wind_p95 + nl + log1p_vess |
                     adm1_code + year,
                   data = mar_all, cluster = ~adm1_code)

mC_coast_ns <- feols(y ~ ns(tmean, 4) + ns(prcp, 4) + ns(log1p_pop_n500, 4) +
                       wind_p95 + nl + log1p_vess |
                       adm1_code + year,
                     data = mar_coast, cluster = ~adm1_code)

cat("\n## Model C: FE with maritime (2012–2016) — All vs Coastal; Linear vs Splines\n")
etable(list(mC_all_lin, mC_all_ns, mC_coast_lin, mC_coast_ns),
       se = "cluster", tex = FALSE,
       headers = c("C_all_linear","C_all_ns","C_coast_linear","C_coast_ns"))

# === D′) Between-ADM1 Elastic Net with LOCO CV ===
suppressPackageStartupMessages({ library(dplyr); library(glmnet); library(splines); })

# Build between-ADM1 means (one row per ADM1)
between_en <- dat_joined %>%
  mutate(
    log1p_pop_n500 = log1p(pop_n500),
    nearwater_share = pmin(1, pmax(0, pop_n500 / pmax(pop_total, 1))),   # scale-free exposure
    water_perm_ratio = water_perm_share / pmax(water_any_share, 1e-9)
  ) %>%
  group_by(adm1_code) %>%
  summarise(
    a0 = dplyr::first(a0),
    y  = mean(y),
    tmean = mean(tmean),
    prcp  = mean(prcp, na.rm = TRUE),
    nl    = mean(nl),
    wind_p95 = mean(wind_p95),
    log1p_pop_n500 = mean(log1p_pop_n500),
    nearwater_share = mean(nearwater_share),
    water_perm_ratio = mean(water_perm_ratio),
    .groups = "drop"
  ) %>% tidyr::drop_na()

# Design: ns() splines (portable) + linear terms
X_en <- cbind(
  ns(between_en$tmean, df = 4),
  ns(between_en$prcp,  df = 4),
  ns(between_en$log1p_pop_n500, df = 4),
  nl           = between_en$nl,
  wind_p95     = between_en$wind_p95,
  nearwater_share = between_en$nearwater_share,
  water_perm_ratio = between_en$water_perm_ratio
)
colnames(X_en)[1:4]  <- paste0("s_tmean_", 1:4)
colnames(X_en)[5:8]  <- paste0("s_prcp_",  1:4)
colnames(X_en)[9:12] <- paste0("s_logp_",  1:4)

y_en <- between_en$y

# Country-blocked folds (LOCO) using 'a0' (country name)
set.seed(1)
cid      <- as.integer(as.factor(between_en$a0))
fold_map <- sample.int(5, length(unique(cid)), replace = TRUE)
foldid   <- fold_map[cid]

set.seed(42)
cv_en <- cv.glmnet(X_en, y_en, alpha = 0.5, family = "gaussian",
                   standardize = TRUE, foldid = foldid)

cat("\n[Between EN] LOCO RMSE (log rate):", sqrt(min(cv_en$cvm)), "\n")
coefs <- as.matrix(coef(cv_en, s = "lambda.min"))
print(coefs[coefs[,1] != 0, , drop = FALSE])

###############################################################################
## Risk scoring for new regions + Risk-adjusted benchmarking for existing ones
## Depends on your existing objects: dat_joined, d0 (has gfw_has_coverage / vess_km2_fixed)
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(stringr)
  library(glmnet); library(splines); library(fixest)
})

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x
safe_div <- function(a, b, eps = 1e-9) a / pmax(b, eps)

## ---------------------------------------------------------------------------
## 0) Build BETWEEN data with portable features (one row per ADM1)
## ---------------------------------------------------------------------------
between_en <- dat_joined %>%
  mutate(
    log1p_pop_n500 = log1p(pop_n500),
    nearwater_share = pmin(1, pmax(0, pop_n500 / pmax(pop_total, 1e-9))),
    water_perm_ratio = safe_div(water_perm_share, pmax(water_any_share, 1e-9))
  ) %>%
  group_by(a0, adm1_code) %>%
  summarise(
    y  = mean(y),  # log(rate) average across years
    tmean  = mean(tmean),
    prcp   = mean(prcp, na.rm = TRUE),
    nl     = mean(nl),
    wind_p95 = mean(wind_p95),
    log1p_pop_n500 = mean(log1p_pop_n500, na.rm = TRUE),
    nearwater_share = mean(nearwater_share, na.rm = TRUE),
    water_perm_ratio = mean(water_perm_ratio, na.rm = TRUE),
    .groups = "drop"
  ) %>% tidyr::drop_na()

## Helper to make & apply portable spline specs
mk_spline_spec <- function(x, df = 4, min_unique = 6) {
  xf <- x[is.finite(x)]
  if (length(unique(xf)) < min_unique) return(list(type = "linear"))
  basis <- ns(xf, df = df)
  list(type = "spline",
       df = df,
       knots = attr(basis, "knots"),
       Boundary.knots = attr(basis, "Boundary.knots"),
       intercept = isTRUE(attr(basis, "intercept")))
}
apply_spec <- function(x, spec) {
  if (identical(spec$type, "linear")) return(matrix(x, ncol = 1))
  ns(x,
     df = spec$df,
     knots = spec$knots,
     Boundary.knots = spec$Boundary.knots,
     intercept = spec$intercept)
}

## Build specs on training data
S_t     <- mk_spline_spec(between_en$tmean,  df = 4)
S_prcp  <- mk_spline_spec(between_en$prcp,   df = 4)
S_logp  <- mk_spline_spec(between_en$log1p_pop_n500, df = 4)

## Design matrix for EN (Between)
X_en <- cbind(
  apply_spec(between_en$tmean,  S_t),
  apply_spec(between_en$prcp,   S_prcp),
  apply_spec(between_en$log1p_pop_n500, S_logp),
  nl               = between_en$nl,
  wind_p95         = between_en$wind_p95,
  nearwater_share  = between_en$nearwater_share,
  water_perm_ratio = between_en$water_perm_ratio
)
colnames(X_en)[1:4]  <- paste0("s_tmean_", 1:4)
colnames(X_en)[5:8]  <- paste0("s_prcp_",  1:4)
colnames(X_en)[9:12] <- paste0("s_logp_",  1:4)

y_en <- between_en$y

## Country-blocked folds (LOCO)
set.seed(1)
cid      <- as.integer(as.factor(between_en$a0))
fold_map <- sample.int(5, length(unique(cid)), replace = TRUE)
foldid   <- fold_map[cid]

set.seed(42)
cv_en <- cv.glmnet(X_en, y_en, alpha = 0.5, family = "gaussian",
                   standardize = TRUE, foldid = foldid)

cat("\n[Between EN] LOCO RMSE (log rate):", sqrt(min(cv_en$cvm)), "\n")
coefs <- as.matrix(coef(cv_en, s = "lambda.min"))
cat("\n[Between EN] Nonzero coefficients:\n")
print(coefs[coefs[,1] != 0, , drop = FALSE])

## ---------------------------------------------------------------------------
## 1) Portable SCORER for new regions with exposures but no outcomes
##    - Provide a data.frame with columns:
##      tmean, prcp, nl, wind_p95, pop_n500, pop_total,
##      water_any_share, water_perm_share

### NOTE NO DATA FOR THIS - EXAMPLE

## ---------------------------------------------------------------------------
score_new_regions <- function(new_df) {
  stopifnot(all(c("tmean","prcp","nl","wind_p95",
                  "pop_n500","pop_total","water_any_share","water_perm_share") %in% names(new_df)))
  new_df <- new_df %>%
    mutate(
      log1p_pop_n500 = log1p(pop_n500),
      nearwater_share = pmin(1, pmax(0, pop_n500 / pmax(pop_total, 1e-9))),
      water_perm_ratio = safe_div(water_perm_share, pmax(water_any_share, 1e-9))
    )
  X_new <- cbind(
    apply_spec(new_df$tmean,  S_t),
    apply_spec(new_df$prcp,   S_prcp),
    apply_spec(new_df$log1p_pop_n500, S_logp),
    nl               = new_df$nl,
    wind_p95         = new_df$wind_p95,
    nearwater_share  = new_df$nearwater_share,
    water_perm_ratio = new_df$water_perm_ratio
  )
  colnames(X_new)[1:4]  <- paste0("s_tmean_", 1:4)
  colnames(X_new)[5:8]  <- paste0("s_prcp_",  1:4)
  colnames(X_new)[9:12] <- paste0("s_logp_",  1:4)
  yhat_log <- as.numeric(predict(cv_en, newx = X_new, s = "lambda.min"))
  tibble::as_tibble(new_df) %>%
    mutate(pred_log_rate = yhat_log,
           pred_rate_per100k = pmax(exp(pred_log_rate) - 1e-6, 0))
}

## Example (dummy numbers — replace with real satellite exposures)
## new_regions <- tibble::tibble(
##   name = c("Fictionland Coastal L1"),
##   tmean = 22, prcp = 1200, nl = 0.2, wind_p95 = 6.0,
##   pop_n500 = 250000, pop_total = 2e6,
##   water_any_share = 0.03, water_perm_share = 0.005
## )
## score_new_regions(new_regions) %>% select(name, pred_rate_per100k) %>% print()

## ---------------------------------------------------------------------------
## 2) Risk-adjusted performance: who’s better/worse than expected?
##    Two-way FE with splines. ADM1 fixed effect = performance offset.
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(fixest)
  library(splines)  # for ns()
})

stopifnot(exists("dat_joined"))

# Build panel (keep only variables we need; no NAs)
panel <- dat_joined %>%
  mutate(log1p_pop_n500 = log1p(pop_n500)) %>%
  select(a0, a1, adm1_code, year, y, tmean, prcp, wind_p95, nl, log1p_pop_n500) %>%
  tidyr::drop_na()

# Helper: robust Within R^2 extractor across fixest versions
get_wr2 <- function(m) {
  out <- tryCatch(fixest::r2(m, type = "within"), error = function(e) NA_real_)
  if (!is.numeric(out) || length(out) != 1) {
    # Fallbacks if needed
    out <- tryCatch(as.numeric(fixest::fitstat(m, "wr2")), error = function(e) NA_real_)
  }
  out
}

# Fit two-way FE with spline bases for likely non-linear covariates
m_within_ns <- feols(
  y ~ ns(tmean, 4) + ns(prcp, 4) + ns(log1p_pop_n500, 4) + wind_p95 + nl | adm1_code + year,
  data = panel,
  cluster = ~ adm1_code
)

# Print diagnostics (no rounding shenanigans)
cat("\n[Within FE] Obs:", nobs(m_within_ns), "\n")
wr2_val <- get_wr2(m_within_ns)
cat("[Within FE] Within R2:", if (is.finite(wr2_val)) sprintf("%.4f", wr2_val) else "(NA)", "\n\n")

# ---------------------------------------------------------------------------
# Risk-adjusted performance by ADM1:
#   - The ADM1 fixed effect (in log space) is the performance offset
#   - Negative offset = lower observed drowning than expected given exposures
# ---------------------------------------------------------------------------
fe_adm1 <- fixef(m_within_ns)$adm1_code  # named vector

perf_tbl <- tibble::tibble(
  adm1_code        = names(fe_adm1),
  perf_log_offset  = as.numeric(fe_adm1)
) %>%
  left_join(panel %>% distinct(adm1_code, a0, a1), by = "adm1_code") %>%
  arrange(perf_log_offset)

cat("[Risk-adjusted performance] Top 10 better-than-expected (more negative = better)\n")
print(head(perf_tbl, 10))

cat("\n[Risk-adjusted performance] Bottom 10 worse-than-expected (more positive = worse)\n")
print(tail(perf_tbl, 10))

# ---------------------------------------------------------------------------
# US-only league table (change 'a0' value to target another country if needed)
# ---------------------------------------------------------------------------
us_perf <- perf_tbl %>%
  filter(a0 == "United States of America") %>%
  arrange(perf_log_offset)

cat("\n[US] Risk-adjusted performance (ADM1 fixed effects; negative = better):\n")
print(us_perf, n = nrow(us_perf))

## US PLOT

## ================= Diagnostics-friendly US slice + predictions =================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr)
  library(ggplot2); library(sf); library(geodata)
  library(viridisLite); library(stringr)
  # optional, only if you want to combine plots at the end:
  # library(patchwork)
})

stopifnot(exists("m_within_ns"), exists("panel"))

# 1) Pick a US year with coverage
choose_us_year <- function(pnl, min_states = 30) {
  counts <- pnl %>%
    filter(a0 == "United States of America") %>%
    count(year, name = "n_states") %>%
    arrange(desc(year))
  if (!nrow(counts)) stop("No US rows found in panel.")
  pick <- counts %>% filter(n_states >= min_states) %>% slice(1)
  if (!nrow(pick)) pick <- counts %>% slice(1)
  list(year = pick$year[[1]], n_states = pick$n_states[[1]])
}
YEAR_PLOT <- choose_us_year(panel, min_states = 30)$year
message("US plot year chosen: ", YEAR_PLOT)

# 2) Slice one row per state for that year
us_y <- panel %>%
  filter(a0 == "United States of America", year == YEAR_PLOT) %>%
  distinct(adm1_code, a1, year, .keep_all = TRUE)

stopifnot(nrow(us_y) > 0)

# 3) Get linear part and FE contributions
lin_part <- as.numeric(predict(m_within_ns, newdata = us_y, fixef = FALSE))
fe_contrib <- predict(m_within_ns, newdata = us_y, fixef = TRUE)

# Robustly extract FE pieces across fixest versions:
if (is.data.frame(fe_contrib)) {
  fe_year_vec  <- if ("year" %in% names(fe_contrib))  as.numeric(fe_contrib$year)      else rep(0, nrow(us_y))
  fe_state_vec <- if ("adm1_code" %in% names(fe_contrib)) as.numeric(fe_contrib$adm1_code) else rep(0, nrow(us_y))
  # full linear predictor = linear + (state FE + year FE)
  yhat_full_lp     <- lin_part + rowSums(fe_contrib, na.rm = TRUE)
  # exposure-based "expected" = linear + year FE only
  yhat_no_state_lp <- lin_part + fe_year_vec
  perf_log_offset  <- fe_state_vec
} else if (is.numeric(fe_contrib)) {
  # Older fixest can return the SUM of FE; separate them using fixef() maps
  fe_state_map <- fixef(m_within_ns)$adm1_code
  fe_year_map  <- fixef(m_within_ns)$year
  perf_log_offset  <- unname(fe_state_map[as.character(us_y$adm1_code)])
  fe_year_vec      <- unname(fe_year_map[as.character(us_y$year)])
  yhat_no_state_lp <- lin_part + fe_year_vec
  yhat_full_lp     <- yhat_no_state_lp + perf_log_offset
} else {
  stop("Unexpected return type from predict(..., fixef = TRUE).")
}

# 4) Back to rates and compute performance metrics
us_eval <- us_y %>%
  mutate(
    obs_rate        = pmax(exp(y) - 1e-6, 0),
    exp_rate        = pmax(exp(yhat_no_state_lp) - 1e-6, 0),   # expected given exposures + year
    full_rate       = pmax(exp(yhat_full_lp) - 1e-6, 0),       # full (incl. state FE)
    perf_log_offset = perf_log_offset,                          # state FE (log-space)
    perf_rate_diff  = obs_rate - exp_rate,
    perf_rate_ratio = ifelse(exp_rate > 0, obs_rate / exp_rate, NA_real_)
  ) %>%
  arrange(perf_log_offset) %>%
  mutate(perf_rank = row_number())

message("US states in eval: ", nrow(us_eval))

# =======================
# CONUS + Hawaii inset map (rank choropleth)
# =======================

suppressPackageStartupMessages({
  library(dplyr); library(sf); library(geodata); library(ggplot2)
  library(viridisLite); library(stringr)
})

stopifnot(exists("us_eval"))     # needs columns a1 (state name) and perf_rank
stopifnot(exists("YEAR_PLOT"))   # e.g., 2021

# helper for name canonicalization (same as before)
canon <- function(x){
  x <- tolower(trimws(as.character(x)))
  if (requireNamespace("stringi", quietly = TRUE)) x <- stringi::stri_trans_general(x, "Latin-ASCII")
  gsub("\\s+", " ", gsub("[^a-z0-9 ]+", " ", x))
}

# 1) Get GADM L1 states
usa_all <- geodata::gadm(country = "United States of America", level = 1, path = tempdir()) |>
  sf::st_as_sf() |>
  mutate(NAME_1 = as.character(NAME_1))

# 2) Split: drop Alaska + territories AND Hawaii from the "mainland" layer; keep DC
drop_states <- c("Alaska", "Puerto Rico", "Guam", "American Samoa",
                 "United States Virgin Islands", "Northern Mariana Islands", "Hawaii")
usa_mainland <- usa_all |>
  filter(!NAME_1 %in% drop_states)

hawaii <- usa_all |> filter(NAME_1 == "Hawaii")

# 3) Shift Hawaii near the mainland (simple lon/lat translation)
SHIFT_LON <- 35    # degrees east (moves ~-157 → ~-122)
SHIFT_LAT <-  2.5  # degrees north

hawaii <- sf::st_transform(hawaii, sf::st_crs(usa_mainland))
sf::st_geometry(hawaii) <- sf::st_geometry(hawaii) + c(SHIFT_LON, SHIFT_LAT)
sf::st_crs(hawaii) <- sf::st_crs(usa_mainland)    # keep CRS after geometry math
usa_mainland <- sf::st_make_valid(usa_mainland)
hawaii       <- sf::st_make_valid(hawaii)

# 4) Combine back (CONUS + shifted HI)
usa_conus_hi <- dplyr::bind_rows(usa_mainland, hawaii)

# --- helpers (put above step 5) -----------------------------------------------
# normalize common prefixes so "State of Florida" → "Florida", etc.
norm_state_name <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- gsub("[^a-z0-9 ]+", " ", x)
  x <- gsub("\\s+", " ", x)
  x <- sub("^state of ", "", x)
  x <- sub("^commonwealth of ", "", x)
  x <- sub("^territory of ", "", x)
  x <- trimws(x)
  # DC aliases
  x <- ifelse(x %in% c("dc","d c","washington dc","washington d c"),
              "district of columbia", x)
  x
}

# USPS abbreviation from (possibly messy) name; adds DC
name_to_abbr <- function(x) {
  nx <- tools::toTitleCase(norm_state_name(x))
  ab <- state.abb[match(nx, state.name)]     # 50 states
  ab[nx %in% c("District Of Columbia")] <- "DC"
  ab
}

# 5) Join performance ranks (USPS-abbrev primary key + fuzzy fallback)
# --------------------------------------------------------------------
# Build keys on both sides
gadm_keys <- usa_conus_hi |>
  sf::st_drop_geometry() |>
  dplyr::transmute(NAME_1,
                   k_name = norm_state_name(NAME_1),
                   k_abbr = name_to_abbr(NAME_1))

eval_keys <- us_eval |>
  dplyr::transmute(a1, perf_rank,
                   k_name = norm_state_name(a1),
                   k_abbr = name_to_abbr(a1)) |>
  dplyr::distinct(k_abbr, .keep_all = TRUE)  # de-dup just in case

# primary join by USPS abbreviation
j1 <- dplyr::left_join(gadm_keys, eval_keys[, c("k_abbr","perf_rank")],
                       by = "k_abbr")

# any still-unmatched? (e.g., odd names)
unmatched <- j1 |>
  dplyr::filter(is.na(perf_rank)) |>
  dplyr::select(NAME_1, k_name) |>
  dplyr::distinct()

if (nrow(unmatched)) {
  message("Unmatched after USPS join: ", paste(unmatched$NAME_1, collapse = ", "))
  
  # try exact name join on normalized names
  j1 <- j1 |>
    dplyr::left_join(eval_keys[, c("k_name","perf_rank")],
                     by = "k_name", suffix = c("", "_byname")) |>
    dplyr::mutate(perf_rank = dplyr::coalesce(perf_rank, perf_rank_byname)) |>
    dplyr::select(-perf_rank_byname)
  
  # fuzzy fallback if needed
  still <- j1 |>
    dplyr::filter(is.na(perf_rank)) |>
    dplyr::select(NAME_1, k_name) |>
    dplyr::distinct()
  
  if (nrow(still) && requireNamespace("fuzzyjoin", quietly = TRUE)) {
    fj <- fuzzyjoin::stringdist_left_join(
      still, eval_keys[, c("k_name","perf_rank")],
      by = c("k_name" = "k_name"),
      method = "jw", max_dist = 0.12, distance_col = "dist"
    ) |>
      dplyr::group_by(NAME_1) |>
      dplyr::slice_min(dist, n = 1, with_ties = FALSE) |>
      dplyr::ungroup() |>
      dplyr::select(NAME_1, perf_rank)
    
    j1 <- j1 |>
      dplyr::left_join(fj, by = "NAME_1", suffix = c("", "_fuzzy")) |>
      dplyr::mutate(perf_rank = dplyr::coalesce(perf_rank, perf_rank_fuzzy)) |>
      dplyr::select(-perf_rank_fuzzy)
  }
}

# --- Manual patches for stubborn states (insert here, after building j1) -----
manual_states <- c("Florida","Maryland","Montana")  # add more if needed

manual_fix <- us_eval %>%
  dplyr::filter(a1 %in% manual_states) %>%
  dplyr::transmute(NAME_1 = a1, perf_rank_manual = perf_rank)

j1 <- j1 %>%
  dplyr::left_join(manual_fix, by = "NAME_1") %>%
  dplyr::mutate(perf_rank = dplyr::coalesce(perf_rank, perf_rank_manual)) %>%
  dplyr::select(-perf_rank_manual)
# ----------------------------------------------------------------------------- 


# Final attach back to geometry
us_map <- usa_conus_hi %>%
  dplyr::left_join(j1 %>% dplyr::select(NAME_1, perf_rank), by = "NAME_1")

# Quick check
missing_now <- us_map$NAME_1[is.na(us_map$perf_rank)]
if (length(missing_now)) {
  message("Still missing after all joins: ", paste(missing_now, collapse = ", "))
}

# 6) Plot (yellow = worse i.e., higher rank)
#    Crop to a neat bounding box around CONUS + inset Hawaii
x_lim <- c(-128, -65)  # lon
y_lim <- c(  20,  50)  # lat

p_map <- ggplot(us_map) +
  geom_sf(aes(fill = perf_rank), color = "grey30", linewidth = 0.2) +
  scale_fill_gradientn(
    colors = viridisLite::viridis(6, direction = 1),   # yellow at high values = worse
    na.value = "grey90",
    name = "Performance rank\n(yellow = worse)"
  ) +
  coord_sf(xlim = x_lim, ylim = y_lim, expand = FALSE) +
  labs(
    title    = paste0("US risk-adjusted performance (", YEAR_PLOT, ")"),
    subtitle = "Rank by ADM1 fixed effect (log offset). Negative = better than expected.",
    caption  = "Expected = covariates + year FE; full = expected + state FE"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "right",
    panel.grid.major = element_line(color = "grey90", linewidth = 0.3)
  )

print(p_map)

# 6) Observed vs Expected scatter (color by FE; 1:1 line)
# --- pick extremes to label (by rank; change to perf_log_offset if you prefer) ---
best3  <- us_eval %>% arrange(perf_rank, perf_log_offset) %>% slice_head(n = 3)
worst3 <- us_eval %>% arrange(desc(perf_rank), desc(perf_log_offset)) %>% slice_head(n = 3)
lab_df <- dplyr::bind_rows(best3, worst3) %>%
  mutate(label = paste0(a1, " (#", perf_rank, ")"))

# --- Observed vs Expected scatter with precise label anchors ---
p_scatter <- ggplot(us_eval, aes(x = exp_rate, y = obs_rate)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey55") +
  geom_point(aes(color = perf_log_offset), size = 2.6, alpha = 0.95) +
  # halo to make labeled points obvious
  geom_point(
    data = lab_df,
    aes(x = exp_rate, y = obs_rate),
    size = 3.8, color = "black", alpha = 0.9
  ) +
  scale_color_gradientn(colors = viridisLite::viridis(256),
                        name = "State FE (log)\n(neg = better)") +
  labs(title = "Observed vs Expected drowning rate",
       subtitle = "Top 3 (better) and bottom 3 (worse) states labeled",
       x = "Expected (per 100k)", y = "Observed (per 100k)") +
  theme_minimal(base_size = 11)

# labels: explicit x/y mapping + connector to the exact point
if (requireNamespace("ggrepel", quietly = TRUE)) {
  set.seed(42)
  p_scatter <- p_scatter +
    ggrepel::geom_text_repel(
      data = lab_df,
      aes(x = exp_rate, y = obs_rate, label = label),
      size = 3.3,
      box.padding = 0.4,
      point.padding = 0.35,
      min.segment.length = 0,      # always draw a connector
      segment.color = "grey40",
      segment.size = 0.3,
      max.overlaps = Inf
    )
} else {
  # fallback without repel
  p_scatter <- p_scatter +
    geom_text(
      data = lab_df,
      aes(x = exp_rate, y = obs_rate, label = label),
      size = 3.3, vjust = -0.6
    )
}

print(p_scatter)

# 7) Optional lollipop of the state FE (ranked)
p_lollipop <- us_eval %>%
  arrange(perf_log_offset) %>%
  mutate(a1 = factor(a1, levels = a1)) %>%
  ggplot(aes(x = a1, y = perf_log_offset)) +
  geom_segment(aes(xend = a1, y = 0, yend = perf_log_offset), color = "grey70") +
  geom_point(aes(color = perf_log_offset), size = 2.4) +
  scale_color_gradientn(colors = viridisLite::viridis(256), guide = "none") +
  coord_flip() +
  labs(title = "Risk-adjusted performance (state FE, log scale)",
       x = NULL, y = "State fixed effect (log)") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank())

# Print individually (or combine with patchwork if you loaded it)
print(p_map)
print(p_scatter)
print(p_lollipop)









## ---------------------------------------------------------------------------
## 3) Maritime-enhanced FE (2012–2016), ALL and COASTAL  — robust & console-only
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr); library(tidyr)
  library(fixest); library(splines)
})

stopifnot(exists("dat_joined"))

# Build d0 if needed (coverage-aware maritime signal)
if (!exists("d0")) {
  d0 <- dat_joined %>%
    mutate(
      gfw_has_coverage = !is.na(gfw_imgs) & is.finite(gfw_imgs) &
        gfw_imgs > 0 & (is.na(gfw_eval_failed) | gfw_eval_failed == 0),
      vess_km2_fixed   = if_else(gfw_has_coverage, as.numeric(vess_km2), NA_real_)
    )
}

# Coastal flag (tune threshold as needed)
COASTAL_MIN_SHORE_DENS <- 0.05
d0 <- d0 %>%
  mutate(
    coastal = dplyr::coalesce(
      shore_dens > COASTAL_MIN_SHORE_DENS,
      shoreline_km > 0,
      water_any_share > 0,
      FALSE
    )
  )

# Maritime window + features (log1p transforms)
mar_base <- d0 %>%
  filter(year %in% 2012:2016) %>%
  mutate(
    log1p_pop_n500 = log1p(pop_n500),
    # If no coverage -> vess_km2_fixed is NA; log1p keeps it NA
    log1p_vess     = ifelse(is.finite(vess_km2_fixed), log1p(pmax(vess_km2_fixed, 0)), NA_real_)
  ) %>%
  select(a0, a1, adm1_code, year, y, tmean, prcp, wind_p95, nl,
         log1p_pop_n500, log1p_vess, coastal) %>%
  drop_na()

# All vs coastal subsets
mar_all   <- mar_base
mar_coast <- mar_base %>% filter(coastal)

# FE with spline bases (same spec both subsets)
mC_all_ns <- feols(
  y ~ ns(tmean, 4) + ns(prcp, 4) + ns(log1p_pop_n500, 4) + wind_p95 + nl + log1p_vess |
    adm1_code + year,
  data = mar_all, cluster = ~ adm1_code
)

mC_coast_ns <- feols(
  y ~ ns(tmean, 4) + ns(prcp, 4) + ns(log1p_pop_n500, 4) + wind_p95 + nl + log1p_vess |
    adm1_code + year,
  data = mar_coast, cluster = ~ adm1_code
)

# Robust Within-R² extractor (works across fixest versions)
get_wr2 <- function(m) {
  out <- suppressWarnings(tryCatch(fixest::r2(m, type = "within"), error = function(e) NA_real_))
  if (!is.numeric(out) || length(out) != 1 || is.na(out)) {
    out <- suppressWarnings(tryCatch(as.numeric(fixest::fitstat(m, "wr2")), error = function(e) NA_real_))
  }
  out
}

wr2_all   <- get_wr2(mC_all_ns)
wr2_coast <- get_wr2(mC_coast_ns)

cat("\n[Maritime FE] ALL:    Obs =", nobs(mC_all_ns),
    " | Within R2 =", if (is.finite(wr2_all)) sprintf("%.4f", wr2_all) else "(NA)", "\n")
cat(  "[Maritime FE] COASTAL: Obs =", nobs(mC_coast_ns),
      " | Within R2 =", if (is.finite(wr2_coast)) sprintf("%.4f", wr2_coast) else "(NA)", "\n\n")

# Clean one-line readouts for the maritime term
ct_all   <- coeftable(mC_all_ns)
ct_coast <- coeftable(mC_coast_ns)

fmt_row <- function(ct, term = "log1p_vess") {
  if (!term %in% rownames(ct)) return("(term not present)")
  est <- ct[term, "Estimate"]; se <- ct[term, "Std. Error"]; p  <- ct[term, "Pr(>|t|)"]
  sprintf("β=%.3f, se=%.3f, p=%.3g", est, se, p)
}

cat("[Maritime FE] log1p_vess (ALL):    ", fmt_row(ct_all),   "\n")
cat("[Maritime FE] log1p_vess (COASTAL):", fmt_row(ct_coast), "\n")


###############################################################################
## Done.
## - Use score_new_regions(new_df) to predict in places with exposures only.
## - Use perf_tbl/us_perf to see who’s better/worse than expected given exposures.
## - Maritime FE adds signal where GFW coverage exists (2012–2016).
###############################################################################

#############################################################################
## Predict risk/exposure for Uganda and Paraguay - large scale example
#############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(stringr)
  library(readr); library(janitor)
  library(googledrive)
  library(reticulate)
  library(glmnet); library(splines)
})

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x
safe_div <- function(a, b, eps = 1e-9) a / pmax(b, eps)

# ------------------------------------------------------------
# Config
# ------------------------------------------------------------
PROJECT_ID  <- "india-surface-water"
TARGET_YEAR <- 2021L
COUNTRIES   <- c("Uganda", "Paraguay")
EXPORT_FOLDER_NAME_FRAGMENT <- "ee_drowning_exports"
# If you know the exact Drive folder id, put it here; else leave NULL to auto-discover
FOLDER_ID   <- NULL

# Local destination
local_export_dir <- "C:/Users/ryan_/Documents/R/india-surface-water/ee_exports"
dir.create(local_export_dir, recursive = TRUE, showWarnings = FALSE)

# A unique prefix to find just these exports later
PREFIX_BASE <- sprintf("qc_UGA_PRY_y%04d", TARGET_YEAR)

# ------------------------------------------------------------
# 0) Preconditions & helpers
# ------------------------------------------------------------
stopifnot(exists("dat_joined"))

if (!exists("ee_qc_mapper")) stop("ee_qc_mapper not found in the environment. Please source your EE QC mapper first.")
if (!exists(".py_export_table_to_drive")) stop(".py_export_table_to_drive not found. Run ensure_py_exporter() from your earlier script.")

# Initialize EE if needed
if (!exists("ee")) {
  ee <- import("ee", delay_load = FALSE)
  ee$Initialize(project = PROJECT_ID)
  ee$data$setDeadline(1800000L)
}

# GAUL L1 -> Uganda + Paraguay as one FeatureCollection, with identity props
ee_regions_l1_for_countries <- function(countries_chr) {
  fc <- ee$FeatureCollection("FAO/GAUL/2015/level1")$select(
    c("ADM0_NAME","ADM1_NAME","ADM1_CODE")
  )$
    filter(ee$Filter$inList("ADM0_NAME", ee$List(as.list(countries_chr))))$
    map(function(f) {
      f <- ee$Feature(f)
      f$set(
        "adm1_code", ee$String(ee$Number(f$get("ADM1_CODE"))$format()),
        "adm1_name", ee$String(f$get("ADM1_NAME")),
        "adm0_name", ee$String(f$get("ADM0_NAME"))
      )
    })
  fc
}

# Build an EE FeatureCollection of QC rows for a list of ADM1 codes for a given year
ee_qc_fc_for_codes_year <- function(region_fc, codes_chr, y_int) {
  subfc <- region_fc$filter(
    ee$Filter$inList("adm1_code", ee$List(as.list(as.character(codes_chr))))
  )
  subfc$map(ee_qc_mapper(as.integer(y_int)))$
    map(function(f) ee$Feature(NULL, ee$Feature(f)$toDictionary()))
}

# Robust Drive folder resolver
resolve_export_folder <- function(folder_id = FOLDER_ID, fragment = EXPORT_FOLDER_NAME_FRAGMENT) {
  if (!is.null(folder_id) && nzchar(folder_id)) {
    dr <- tryCatch(googledrive::drive_get(googledrive::as_id(folder_id)),
                   error = function(e) NULL)
    if (!is.null(dr) && nrow(dr) == 1) return(dr)
  }
  # auto-discover by name fragment (pick the first hit)
  cand <- tryCatch(
    googledrive::drive_find(
      q = sprintf("mimeType = 'application/vnd.google-apps.folder' and name contains '%s'", fragment),
      type = "folder",
      n_max = 50
    ),
    error = function(e) NULL
  )
  if (is.null(cand) || !nrow(cand)) stop("Could not find a Drive folder containing: ", fragment)
  cand[1, ]
}

# List files in folder that match our prefix
drive_list_prefix <- function(folder_dribble, prefix) {
  stopifnot(nrow(folder_dribble) == 1)
  files <- googledrive::drive_find(
    q = sprintf("'%s' in parents and trashed = false", folder_dribble$id),
    n_max = 2000
  )
  if (!nrow(files)) return(tibble::tibble())
  files %>%
    filter(grepl(paste0("^", prefix, ".*\\.csv$"), name)) %>%
    select(name, id, drive_resource)
}

# Download (skip if already present)
download_prefix_to_local <- function(folder_dribble, prefix, out_dir = local_export_dir) {
  df <- drive_list_prefix(folder_dribble, prefix)
  if (!nrow(df)) { message("No matching CSVs found yet for prefix: ", prefix); return(invisible(NULL)) }
  message("Found ", nrow(df), " file(s) for prefix ", prefix, ". Downloading…")
  for (i in seq_len(nrow(df))) {
    out <- file.path(out_dir, df$name[i])
    if (!file.exists(out)) {
      googledrive::drive_download(file = df$id[i], path = out, overwrite = FALSE)
    }
  }
  invisible(TRUE)
}

# ------------------------------------------------------------
# 1) Launch EE export for Uganda + Paraguay (TARGET_YEAR)
# ------------------------------------------------------------
regions_fc <- ee_regions_l1_for_countries(COUNTRIES)
n_regions  <- tryCatch(regions_fc$size()$getInfo(), error = function(e) 0)
message("Regions matched (GAUL L1) for ", paste(COUNTRIES, collapse = " + "), ": ", n_regions)
stopifnot(n_regions > 0)

adm1_codes <- as.character(
  reticulate::py_to_r(regions_fc$aggregate_array("adm1_code")$getInfo())
)

# Chunk exports if many regions
REGIONS_PER_CHUNK <- 50L
idx <- seq_along(adm1_codes)
chunks <- split(adm1_codes, ceiling(idx / REGIONS_PER_CHUNK))

# Launch tasks (random hex suffix added inside _export_table_to_drive)
#tasks <- list()
#for (i in seq_along(chunks)) {
#  fc  <- ee_qc_fc_for_codes_year(regions_fc, chunks[[i]], TARGET_YEAR)
#  suf <- sprintf("chunk%03d", i)
#  desc <- sprintf("%s_%s", PREFIX_BASE, suf)
#  pfx  <- sprintf("%s_%s", PREFIX_BASE, suf)
#  task <- .py_export_table_to_drive(
#    fc,
#    description = desc,
#    folder      = EXPORT_FOLDER_NAME_FRAGMENT, # go to your usual EE folder
#    prefix      = pfx,
#    selectors   = reticulate::r_to_py(c(
#     "a0","a1","ac","yr",
#      "pop_total",
#      "water_any_km2","water_perm_km2","water_any_share","water_perm_share",
#      "shoreline_km","shore_dens",
#      "pop_n500",
#      "tmean","hot30","wind_p95","prcp","nl"
#    ))
#  )
#  tasks <- c(tasks, list(task))
#  Sys.sleep(0.3) # avoid request_id collisions
#}
#message("Started ", length(tasks), " export task(s).")

# ------------------------------------------------------------
# 2) Download to local once they appear in Drive
# ------------------------------------------------------------
#folder_dribble <- resolve_export_folder()
# (You can re-run this line periodically until files appear)
#download_prefix_to_local(folder_dribble, PREFIX_BASE, out_dir = local_export_dir)

# ------------------------------------------------------------
# 3) Collate, coerce types, and derive scorer inputs
# ------------------------------------------------------------
local_files <- list.files(local_export_dir, pattern = paste0("^", PREFIX_BASE, ".*\\.csv$"), full.names = TRUE)
stopifnot(length(local_files) > 0)

read_one <- function(p) suppressWarnings(readr::read_csv(p, show_col_types = FALSE)) %>% janitor::clean_names()
df_new <- purrr::map_dfr(local_files, read_one)

# Coerce core columns
numify <- function(x) suppressWarnings(as.numeric(x))
df_new <- df_new %>%
  transmute(
    a0 = as.character(a0),
    a1 = as.character(a1),
    adm1_code = as.character(ac),
    year = as.integer(yr),
    pop_total = numify(pop_total),
    pop_n500  = numify(pop_n500),
    water_any_share  = numify(water_any_share),
    water_perm_share = numify(water_perm_share),
    tmean = numify(tmean),
    prcp  = numify(prcp),
    nl    = numify(nl),
    wind_p95 = numify(wind_p95)
  )

# Most recent year rows only (should all be TARGET_YEAR)
df_new <- df_new %>% filter(year == TARGET_YEAR)

# ------------------------------------------------------------
# 4) Ensure we have a portable scorer; build if missing
# ------------------------------------------------------------
ensure_portable_scorer <- function() {
  have_all <- exists("cv_en") && exists("S_t") && exists("S_prcp") && exists("S_logp")
  if (have_all) return(invisible(NULL))
  
  message("Portable scorer not found; training from current dat_joined (Between + splines)…")
  between_en <- dat_joined %>%
    mutate(
      log1p_pop_n500 = log1p(pop_n500),
      nearwater_share = pmin(1, pmax(0, pop_n500 / pmax(pop_total, 1e-9))),
      water_perm_ratio = safe_div(water_perm_share, pmax(water_any_share, 1e-9))
    ) %>%
    group_by(a0, adm1_code) %>%
    summarise(
      y  = mean(y),
      tmean  = mean(tmean),
      prcp   = mean(prcp, na.rm = TRUE),
      nl     = mean(nl),
      wind_p95 = mean(wind_p95),
      log1p_pop_n500 = mean(log1p_pop_n500, na.rm = TRUE),
      nearwater_share = mean(nearwater_share, na.rm = TRUE),
      water_perm_ratio = mean(water_perm_ratio, na.rm = TRUE),
      .groups = "drop"
    ) %>% tidyr::drop_na()
  
  # Build specs + design
  assign("S_t",    {basis <- ns(between_en$tmean,  df = 4); list(type="spline", df=4, knots=attr(basis,"knots"), Boundary.knots=attr(basis,"Boundary.knots"), intercept=isTRUE(attr(basis,"intercept")) )}, envir = .GlobalEnv)
  assign("S_prcp", {basis <- ns(between_en$prcp,   df = 4); list(type="spline", df=4, knots=attr(basis,"knots"), Boundary.knots=attr(basis,"Boundary.knots"), intercept=isTRUE(attr(basis,"intercept")) )}, envir = .GlobalEnv)
  assign("S_logp", {basis <- ns(between_en$log1p_pop_n500, df = 4); list(type="spline", df=4, knots=attr(basis,"knots"), Boundary.knots=attr(basis,"Boundary.knots"), intercept=isTRUE(attr(basis,"intercept")) )}, envir = .GlobalEnv)
  
  apply_spec <- function(x, spec) {
    if (is.list(spec) && identical(spec$type, "spline")) {
      return(ns(x, df = spec$df, knots = spec$knots, Boundary.knots = spec$Boundary.knots, intercept = spec$intercept))
    } else {
      return(matrix(x, ncol = 1))
    }
  }
  
  X_en <- cbind(
    apply_spec(between_en$tmean,  get("S_t",    envir = .GlobalEnv)),
    apply_spec(between_en$prcp,   get("S_prcp", envir = .GlobalEnv)),
    apply_spec(between_en$log1p_pop_n500, get("S_logp", envir = .GlobalEnv)),
    nl               = between_en$nl,
    wind_p95         = between_en$wind_p95,
    nearwater_share  = between_en$nearwater_share,
    water_perm_ratio = between_en$water_perm_ratio
  )
  y_en <- between_en$y
  
  # Country-blocked CV (LOCO)
  set.seed(1)
  cid      <- as.integer(as.factor(between_en$a0))
  fold_map <- sample.int(5, length(unique(cid)), replace = TRUE)
  foldid   <- fold_map[cid]
  
  set.seed(42)
  cv_en_local <- cv.glmnet(X_en, y_en, alpha = 0.5, family = "gaussian",
                           standardize = TRUE, foldid = foldid)
  assign("cv_en", cv_en_local, envir = .GlobalEnv)
  message("[Portable scorer] LOCO RMSE (log-rate): ", signif(sqrt(min(cv_en_local$cvm)), 3))
}

ensure_portable_scorer()

# Reusable apply_spec using global specs
apply_spec <- function(x, spec) {
  if (is.list(spec) && identical(spec$type, "spline")) {
    ns(x, df = spec$df, knots = spec$knots, Boundary.knots = spec$Boundary.knots, intercept = spec$intercept)
  } else {
    matrix(x, ncol = 1)
  }
}

# Scorer
score_new_regions <- function(new_df) {
  stopifnot(all(c("tmean","prcp","nl","wind_p95",
                  "pop_n500","pop_total","water_any_share","water_perm_share") %in% names(new_df)))
  new_df <- new_df %>%
    mutate(
      log1p_pop_n500 = log1p(pop_n500),
      nearwater_share = pmin(1, pmax(0, pop_n500 / pmax(pop_total, 1e-9))),
      water_perm_ratio = safe_div(water_perm_share, pmax(water_any_share, 1e-9))
    )
  
  X_new <- cbind(
    apply_spec(new_df$tmean,  get("S_t",    envir = .GlobalEnv)),
    apply_spec(new_df$prcp,   get("S_prcp", envir = .GlobalEnv)),
    apply_spec(new_df$log1p_pop_n500, get("S_logp", envir = .GlobalEnv)),
    nl               = new_df$nl,
    wind_p95         = new_df$wind_p95,
    nearwater_share  = new_df$nearwater_share,
    water_perm_ratio = new_df$water_perm_ratio
  )
  
  yhat_log <- as.numeric(predict(get("cv_en", envir = .GlobalEnv), newx = X_new, s = "lambda.min"))
  tibble::as_tibble(new_df) %>%
    mutate(pred_log_rate = yhat_log,
           pred_rate_per100k = pmax(exp(pred_log_rate) - 1e-6, 0))
}

# ------------------------------------------------------------
# 5) Predict drowning risk for UGA + PRY regions (2021)
# ------------------------------------------------------------
pred_tbl <- df_new %>%
  group_by(a0, a1, adm1_code, year) %>%    # (rows should already be unique)
  summarise(across(everything(), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  score_new_regions() %>%
  arrange(a0, desc(pred_rate_per100k))

cat("\n### Predictions (top 10 by country) ###\n")
pred_tbl %>%
  group_by(a0) %>%
  slice_max(order_by = pred_rate_per100k, n = 50, with_ties = FALSE) %>%
  ungroup() %>%
  select(a0, a1, year, pred_rate_per100k) %>%
  mutate(pred_rate_per100k = round(pred_rate_per100k, 3)) %>%
  print(n = 50)

#cat("\n(Saved CSV for your convenience)\n")
#out_csv <- file.path(local_export_dir, sprintf("%s_predictions_%s.csv", PREFIX_BASE, format(Sys.time(), "%Y%m%d_%H%M")))
#readr::write_csv(pred_tbl, out_csv)
#cat(out_csv, "\n")

##############################################################################
## Examining accuracy of model (benchmark against GBD)
##############################################################################

# =========================
# 1) Prepare evaluation table
# =========================
stopifnot(exists("pred_tbl"))  # from your scorer output

eval_tbl <- pred_tbl %>%
  # ensure we have pop weights; if missing, fall back to equal weights with a warning
  mutate(w = if ("pop_total" %in% names(.)) pmax(pop_total, 0) else {
    message("WARNING: pop_total not found in pred_tbl; using equal weights.")
    1
  })

country_pred <- eval_tbl %>%
  group_by(a0, year) %>%
  summarise(
    n_units    = n(),
    pred_mean  = mean(pred_rate_per100k, na.rm = TRUE),
    pred_wmean = sum(pred_rate_per100k * w, na.rm = TRUE) / sum(w, na.rm = TRUE),
    .groups = "drop"
  )

# =========================
# 2) GBD "truth" (fill with the definition that matches your training)
#    NOTE: Your modelling used Age-standardized rates. The values below are what you pasted ("All ages").
#    If you have age-standardized country rates, put them in gbd_rate here instead for apples-to-apples.
# =========================
gbd_truth <- tibble::tribble(
  ~a0,       ~year, ~gbd_rate,   ~note,
  "Uganda",   2021L, 3.85,       "GBD: All ages (you pasted)",
  "Paraguay", 2021L, 2.23,       "GBD: All ages (you pasted)"
)

cmp <- country_pred %>%
  inner_join(gbd_truth, by = c("a0","year")) %>%
  mutate(
    abs_err     = pred_wmean - gbd_rate,
    abs_pct_err = 100 * abs(pred_wmean - gbd_rate) / gbd_rate
  ) %>%
  arrange(a0)

cat("\n### Country-level accuracy (population-weighted) ###\n")
print(cmp, n = nrow(cmp))

# =========================
# 3) Optional: per-country calibration
#    Multiply each ADM2 prediction by a scalar so the weighted mean matches GBD.
#    (Equivalent to adding a constant in log space.)
# =========================
cal_factors <- cmp %>%
  transmute(a0, year, k = gbd_rate / pred_wmean)

pred_tbl_cal <- pred_tbl %>%
  inner_join(cal_factors, by = c("a0","year")) %>%
  mutate(pred_rate_cal = pred_rate_per100k * k)

# Re-check post-calibration weighted means = GBD
check_cal <- pred_tbl_cal %>%
  mutate(w = if ("pop_total" %in% names(.)) pmax(pop_total, 0) else 1) %>%
  group_by(a0, year) %>%
  summarise(
    pred_wmean_cal = sum(pred_rate_cal * w, na.rm = TRUE) / sum(w, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  inner_join(gbd_truth, by = c("a0","year"))

cat("\n### Post-calibration check (should match GBD) ###\n")
print(check_cal, n = nrow(check_cal))

# =========================
# 4) Calibrated top-10 per country (optional)
# =========================
cat("\n### Calibrated top-10 (Uganda) ###\n")
pred_tbl_cal %>% filter(a0 == "Uganda") %>%
  arrange(desc(pred_rate_cal)) %>%
  select(a1, year, pred_rate_cal) %>%
  mutate(pred_rate_cal = round(pred_rate_cal, 3)) %>%
  print(n = 10)

cat("\n### Calibrated top-10 (Paraguay) ###\n")
pred_tbl_cal %>% filter(a0 == "Paraguay") %>%
  arrange(desc(pred_rate_cal)) %>%
  select(a1, year, pred_rate_cal) %>%
  mutate(pred_rate_cal = round(pred_rate_cal, 3)) %>%
  print(n = 10)

#######################################################################
## Admin 1 mapping
#######################################################################

###############################################################################
## Paraguay ADM1 choropleth (calibrated if available)
## - Needs: pred_tbl_cal (preferred) or pred_tbl from your scorer section
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(sf); library(leaflet); library(geodata)
  library(classInt); library(viridisLite)
})

# --- pick calibrated if present ---
stopifnot(exists("pred_tbl") || exists("pred_tbl_cal"))
pred_src <- if (exists("pred_tbl_cal")) "cal" else "raw"

paraguay_pred <- {
  if (pred_src == "cal") {
    pred_tbl_cal %>%
      filter(a0 == "Paraguay") %>%
      select(a0, a1, adm1_code, year, pred_rate = pred_rate_cal)
  } else {
    pred_tbl %>%
      filter(a0 == "Paraguay") %>%
      select(a0, a1, adm1_code, year, pred_rate = pred_rate_per100k)
  }
} %>%
  # ensure unique by ADM1
  group_by(a1, adm1_code, year) %>%
  summarise(pred_rate = mean(pred_rate, na.rm = TRUE), .groups = "drop")

# ---- download ADM1 polygons (GADM) ----
message("Downloading GADM L1 for Paraguay (first time only)…")
g1 <- geodata::gadm(country = "Paraguay", level = 1, path = tempdir()) |> sf::st_as_sf()

# ---- name canonicalizer ----
canon <- function(x){
  x <- tolower(trimws(as.character(x)))
  if (requireNamespace("stringi", quietly = TRUE))
    x <- stringi::stri_trans_general(x, "Latin-ASCII")
  x <- gsub("[^a-z0-9 ]+", " ", x)
  x <- gsub("\\s+", " ", x)
  # drop generic admin words
  x <- gsub("\\b(departamento|department|province|region|state|county|municipio|municipalidad|city)\\b", "", x)
  gsub("\\s+", " ", trimws(x))
}

# ---- build keys & join (ADM1 only) ----
gadm_keys <- g1 %>%
  transmute(geometry, NAME_1 = as.character(NAME_1), k1 = canon(NAME_1))

pred_keys <- paraguay_pred %>%
  mutate(k1 = canon(a1)) %>%
  # collapse duplicates (e.g., minor naming variants)
  group_by(k1) %>%
  summarise(pred_rate = mean(pred_rate, na.rm = TRUE), .groups = "drop")

j1 <- gadm_keys %>% left_join(pred_keys, by = "k1")

# ---- quick match report ----
n_ok  <- sum(!is.na(j1$pred_rate))
n_tot <- nrow(j1)
message("Matched ADM1 polygons: ", n_ok, "/", n_tot)

if (n_ok == 0L) stop("No ADM1 polygons matched. Check a1 names in predictions.")

# any prediction names that didn’t match any polygon?
unmatched <- paraguay_pred %>%
  mutate(k1 = canon(a1)) %>%
  anti_join(distinct(gadm_keys, k1), by = "k1") %>%
  distinct(a1)
if (nrow(unmatched)) {
  message("Unmatched prediction names (up to 15):")
  print(head(unmatched, 15))
}

# ---- map palette & labels ----
vals <- j1$pred_rate
brks <- classInt::classIntervals(vals[is.finite(vals)], n = 6, style = "quantile")$brks
pal  <- leaflet::colorBin(viridisLite::viridis(6), domain = vals, bins = brks, pretty = FALSE)

lab  <- sprintf("<b>%s</b><br/>Rate: %s /100k",
                g1$NAME_1,
                ifelse(is.na(j1$pred_rate), "NA", sprintf("%.2f", j1$pred_rate)))

# bbox numerics (avoid [] inside pipes)
bbx  <- sf::st_bbox(g1)
xmin <- unname(bbx[["xmin"]]); xmax <- unname(bbx[["xmax"]])
ymin <- unname(bbx[["ymin"]]); ymax <- unname(bbx[["ymax"]])

# ---- leaflet choropleth ----
m_pry_adm1 <- leaflet::leaflet(options = leaflet::leafletOptions(minZoom = 4)) %>%
  leaflet::addProviderTiles("CartoDB.Positron") %>%
  leaflet::addPolygons(
    data = sf::st_as_sf(dplyr::bind_cols(g1, j1["pred_rate"])),
    fillColor  = ~pal(pred_rate),
    fillOpacity = 0.8,
    color = "#555555", weight = 0.9, opacity = 1,
    label = lapply(lab, htmltools::HTML),
    group = if (pred_src == "cal") "Predicted rate (ADM1, calibrated)"
    else "Predicted rate (ADM1)"
  ) %>%
  leaflet::addLegend("bottomright", pal = pal, values = vals,
                     title = if (pred_src == "cal")
                       "Predicted rate /100k (calibrated)"
                     else "Predicted rate /100k",
                     opacity = 0.9) %>%
  leaflet::fitBounds(xmin, ymin, xmax, ymax)

m_pry_adm1

## Static plot

###############################################################################
## Paraguay ADM1 – static choropleth (calibrated if available)
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(sf); library(geodata); library(ggplot2)
  library(classInt); library(viridisLite)
})

# Pick calibrated predictions if present
stopifnot(exists("pred_tbl") || exists("pred_tbl_cal"))
pred_src <- if (exists("pred_tbl_cal")) "cal" else "raw"

paraguay_pred <- {
  if (pred_src == "cal") {
    pred_tbl_cal %>%
      dplyr::filter(a0 == "Paraguay") %>%
      dplyr::select(a1, adm1_code, year, pred_rate = pred_rate_cal)
  } else {
    pred_tbl %>%
      dplyr::filter(a0 == "Paraguay") %>%
      dplyr::select(a1, adm1_code, year, pred_rate = pred_rate_per100k)
  }
} %>%
  group_by(a1, adm1_code, year) %>%
  summarise(pred_rate = mean(pred_rate, na.rm = TRUE), .groups = "drop")

# Get ADM1 polygons (GADM)
message("Downloading GADM L1 for Paraguay (first time only)…")
g1 <- geodata::gadm(country = "Paraguay", level = 1, path = tempdir()) |> sf::st_as_sf()

# Name canonicalizer to improve matching
canon <- function(x){
  x <- tolower(trimws(as.character(x)))
  if (requireNamespace("stringi", quietly = TRUE))
    x <- stringi::stri_trans_general(x, "Latin-ASCII")
  x <- gsub("[^a-z0-9 ]+", " ", x)
  x <- gsub("\\s+", " ", x)
  x <- gsub("\\b(departamento|department|province|region|state|county|municipio|municipalidad|city)\\b", "", x)
  gsub("\\s+", " ", trimws(x))
}

# Build join keys (ADM1 only)
gadm_keys <- g1 %>%
  transmute(geometry, NAME_1 = as.character(NAME_1), k1 = canon(NAME_1))

pred_keys <- paraguay_pred %>%
  mutate(k1 = canon(a1)) %>%
  group_by(k1) %>%                        # collapse any dup names
  summarise(pred_rate = mean(pred_rate, na.rm = TRUE), .groups = "drop")

# Join and report
j1 <- gadm_keys %>% left_join(pred_keys, by = "k1")
n_ok  <- sum(!is.na(j1$pred_rate))
n_tot <- nrow(j1)
message("Matched ADM1 polygons: ", n_ok, "/", n_tot)
if (n_ok == 0L) stop("No ADM1 polygons matched. Check the ADM1 names in your predictions.")

unmatched <- paraguay_pred %>%
  mutate(k1 = canon(a1)) %>%
  anti_join(distinct(gadm_keys, k1), by = "k1") %>%
  distinct(a1)
if (nrow(unmatched)) {
  message("Unmatched prediction names (up to 15):")
  print(head(unmatched, 15))
}

# Merge back to geometry
map_sf <- sf::st_as_sf(dplyr::bind_cols(g1, j1["pred_rate"]))

# Make quantile bins for a discrete legend (nice for static figures)
vals <- map_sf$pred_rate
vals_ok <- vals[is.finite(vals)]
brks <- classInt::classIntervals(vals_ok, n = 6, style = "quantile")$brks
map_sf$bin <- cut(vals, breaks = brks, include.lowest = TRUE, dig.lab = 6)

# Label points (optional)
label_pts <- sf::st_point_on_surface(map_sf)

# Plot (static)

title_txt <- if (pred_src == "cal") {
  "Predicted drowning rate (calibrated), Paraguay — ADM1"
} else {
  "Predicted drowning rate, Paraguay — ADM1"
}


p <- ggplot() +
  geom_sf(data = map_sf, aes(fill = bin), color = "#555555", size = 0.3) +
  # optional labels: comment out if cluttered
  # geom_sf_text(data = label_pts,
  #              aes(label = NAME_1),
  #              size = 2.8, color = "black", check_overlap = TRUE) +
  scale_fill_viridis_d(option = "viridis", na.value = "grey90",
                       name = "Predicted rate\n(per 100k)") +
  labs(title = title_txt,
       subtitle = "Quantile bins (6). Grey = no match/no prediction.",
       caption  = "Data: EE features + portable scorer; Boundaries: GADM v4.1") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    plot.title = element_text(face = "bold")
  )

print(p)

# Optionally save to file
# ggsave("paraguay_adm1_predicted_rate.png", p, width = 7.5, height = 7, dpi = 300)
# ggsave("paraguay_adm1_predicted_rate.pdf", p, width = 7.5, height = 7)

p <- ggplot() +
  geom_sf(data = map_sf, aes(fill = pred_rate), color = "#555", size = 0.3) +
  scale_fill_viridis_c(option = "viridis", na.value = "grey90",
                       name = "Predicted rate\n(per 100k)")

###############################################################################
## Predicting at ADM2 and neighbourhood level
###############################################################################

###############################################################################
## EE → Drive → Local → Score for TWO countries (ADM2 + City grid)
## Countries: Equatorial Guinea, Paraguay
## Cities:    Malabo (GQ), Asunción (PY)
## - Requires: ee_qc_mapper(), .py_export_table_to_drive(), dat_joined (for scorer)
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(stringr)
  library(readr); library(janitor)
  library(googledrive)
  library(reticulate)
  library(glmnet); library(splines)
})

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x
safe_div <- function(a, b, eps = 1e-9) a / pmax(b, eps)

# ===========================
# User params
# ===========================
PROJECT_ID   <- "india-surface-water"
TARGET_YEAR  <- 2021L

COUNTRIES    <- c("Equatorial Guinea", "Paraguay")

# City AOIs (center lon/lat in WGS84, square AOI with radius_km half-width)
city_aoi <- tibble::tribble(
  ~country,            ~city,      ~lon,       ~lat,    ~radius_km, ~cell_km,
  "Equatorial Guinea", "Malabo",    8.7833,     3.7500,  25,         4,
  "Paraguay",          "Asuncion", -57.5759,  -25.2637,  25,         4
)

# Drive folder for exports (same fragment you’ve used)
EXPORT_FOLDER_NAME_FRAGMENT <- "ee_drowning_exports"
FOLDER_ID   <- NULL  # if you know it, put it here to skip search

# Local destination (already used in your project)
local_export_dir <- "C:/Users/ryan_/Documents/R/india-surface-water/ee_exports"
dir.create(local_export_dir, recursive = TRUE, showWarnings = FALSE)

# Build standardized prefixes
pfx_adm2 <- function(country) sprintf("qc_ADM2_%s_y%04d", gsub("\\s+","_", country), TARGET_YEAR)
pfx_city <- function(city)    sprintf("qc_CITY_%s_y%04d", gsub("\\s+","_", city),    TARGET_YEAR)

# ===========================
# Preconditions
# ===========================
if (!exists("ee_qc_mapper")) stop("ee_qc_mapper not found – please source your EE QC mapper first.")
if (!exists(".py_export_table_to_drive")) stop(".py_export_table_to_drive not found – run your ensure_py_exporter() helper.")
stopifnot(exists("dat_joined"))  # needed to train the portable scorer below

# Initialize EE (Python) if needed
if (!exists("ee")) {
  ee <- import("ee", delay_load = FALSE)
  ee$Initialize(project = PROJECT_ID)
  ee$data$setDeadline(1800000L)
}

# ===========================
# Drive helpers
# ===========================
resolve_export_folder <- function(folder_id = FOLDER_ID, fragment = EXPORT_FOLDER_NAME_FRAGMENT) {
  if (!is.null(folder_id) && nzchar(folder_id)) {
    dr <- tryCatch(googledrive::drive_get(googledrive::as_id(folder_id)),
                   error = function(e) NULL)
    if (!is.null(dr) && nrow(dr) == 1) return(dr)
  }
  cand <- tryCatch(
    googledrive::drive_find(
      q = sprintf("mimeType = 'application/vnd.google-apps.folder' and name contains '%s'", fragment),
      type = "folder", n_max = 50),
    error = function(e) NULL
  )
  if (is.null(cand) || !nrow(cand)) stop("Could not find a Drive folder containing: ", fragment)
  cand[1, ]
}

drive_list_prefix <- function(folder_dribble, prefix) {
  files <- googledrive::drive_find(q = sprintf("'%s' in parents and trashed = false", folder_dribble$id),
                                   n_max = 2000)
  if (!nrow(files)) return(tibble::tibble())
  files %>% filter(grepl(paste0("^", prefix, ".*\\.csv$"), name)) %>%
    select(name, id, drive_resource)
}

download_prefix_to_local <- function(folder_dribble, prefix, out_dir = local_export_dir) {
  df <- drive_list_prefix(folder_dribble, prefix)
  if (!nrow(df)) { message("No matching CSVs found for prefix: ", prefix); return(invisible(NULL)) }
  message("Found ", nrow(df), " file(s) for prefix ", prefix, ". Downloading…")
  for (i in seq_len(nrow(df))) {
    out <- file.path(out_dir, df$name[i])
    if (!file.exists(out)) {
      googledrive::drive_download(file = df$id[i], path = out, overwrite = FALSE)
    }
  }
  invisible(TRUE)
}

# ===========================
# Portable scorer (Between + splines via Elastic Net)
# ===========================
ensure_portable_scorer <- function() {
  have_all <- exists("cv_en") && exists("S_t") && exists("S_prcp") && exists("S_logp")
  if (have_all) return(invisible(NULL))
  message("Training portable scorer from current dat_joined (Between + splines)…")
  between_en <- dat_joined %>%
    mutate(
      log1p_pop_n500 = log1p(pop_n500),
      nearwater_share = pmin(1, pmax(0, pop_n500 / pmax(pop_total, 1e-9))),
      water_perm_ratio = safe_div(water_perm_share, pmax(water_any_share, 1e-9))
    ) %>%
    group_by(a0, adm1_code) %>%
    summarise(
      y  = mean(y),
      tmean  = mean(tmean),
      prcp   = mean(prcp, na.rm = TRUE),
      nl     = mean(nl),
      wind_p95 = mean(wind_p95),
      log1p_pop_n500 = mean(log1p_pop_n500, na.rm = TRUE),
      nearwater_share = mean(nearwater_share, na.rm = TRUE),
      water_perm_ratio = mean(water_perm_ratio, na.rm = TRUE),
      .groups = "drop"
    ) %>% tidyr::drop_na()
  # spline specs
  assign("S_t",    {b <- ns(between_en$tmean,  df = 4); list(type="spline", df=4, knots=attr(b,"knots"), Boundary.knots=attr(b,"Boundary.knots"), intercept=isTRUE(attr(b,"intercept")))}, envir = .GlobalEnv)
  assign("S_prcp", {b <- ns(between_en$prcp,   df = 4); list(type="spline", df=4, knots=attr(b,"knots"), Boundary.knots=attr(b,"Boundary.knots"), intercept=isTRUE(attr(b,"intercept")))}, envir = .GlobalEnv)
  assign("S_logp", {b <- ns(between_en$log1p_pop_n500, df = 4); list(type="spline", df=4, knots=attr(b,"knots"), Boundary.knots=attr(b,"Boundary.knots"), intercept=isTRUE(attr(b,"intercept")))}, envir = .GlobalEnv)
  apply_spec <- function(x, spec) if (is.list(spec) && identical(spec$type, "spline")) ns(x, df = spec$df, knots = spec$knots, Boundary.knots = spec$Boundary.knots, intercept = spec$intercept) else matrix(x, ncol = 1)
  X_en <- cbind(
    apply_spec(between_en$tmean,  get("S_t", envir=.GlobalEnv)),
    apply_spec(between_en$prcp,   get("S_prcp", envir=.GlobalEnv)),
    apply_spec(between_en$log1p_pop_n500, get("S_logp", envir=.GlobalEnv)),
    nl               = between_en$nl,
    wind_p95         = between_en$wind_p95,
    nearwater_share  = between_en$nearwater_share,
    water_perm_ratio = between_en$water_perm_ratio
  )
  y_en <- between_en$y
  # LOCO CV
  set.seed(1)
  cid      <- as.integer(as.factor(between_en$a0))
  fold_map <- sample.int(5, length(unique(cid)), replace = TRUE)
  foldid   <- fold_map[cid]
  set.seed(42)
  cv_en_local <- cv.glmnet(X_en, y_en, alpha = 0.5, family = "gaussian",
                           standardize = TRUE, foldid = foldid)
  assign("cv_en", cv_en_local, envir = .GlobalEnv)
  message("[Portable scorer] LOCO RMSE (log-rate): ", signif(sqrt(min(cv_en_local$cvm)), 3))
}
ensure_portable_scorer()

apply_spec <- function(x, spec) {
  if (is.list(spec) && identical(spec$type, "spline")) {
    ns(x, df = spec$df, knots = spec$knots, Boundary.knots = spec$Boundary.knots, intercept = spec$intercept)
  } else matrix(x, ncol = 1)
}

score_new_regions <- function(new_df) {
  stopifnot(all(c("tmean","prcp","nl","wind_p95",
                  "pop_n500","pop_total","water_any_share","water_perm_share") %in% names(new_df)))
  new_df <- new_df %>%
    mutate(
      log1p_pop_n500 = log1p(pop_n500),
      nearwater_share = pmin(1, pmax(0, pop_n500 / pmax(pop_total, 1e-9))),
      water_perm_ratio = safe_div(water_perm_share, pmax(water_any_share, 1e-9))
    )
  X_new <- cbind(
    apply_spec(new_df$tmean,  get("S_t", envir=.GlobalEnv)),
    apply_spec(new_df$prcp,   get("S_prcp", envir=.GlobalEnv)),
    apply_spec(new_df$log1p_pop_n500, get("S_logp", envir=.GlobalEnv)),
    nl               = new_df$nl,
    wind_p95         = new_df$wind_p95,
    nearwater_share  = new_df$nearwater_share,
    water_perm_ratio = new_df$water_perm_ratio
  )
  yhat_log <- as.numeric(predict(get("cv_en", envir=.GlobalEnv), newx = X_new, s = "lambda.min"))
  tibble::as_tibble(new_df) %>%
    mutate(pred_log_rate = yhat_log,
           pred_rate_per100k = pmax(exp(pred_log_rate) - 1e-6, 0))
}

# ===========================
# A) ADM2 export for a country
# ===========================
ee_adm2_for_country <- function(country_name) {
  ee$FeatureCollection("FAO/GAUL/2015/level2")$
    filter(ee$Filter$eq("ADM0_NAME", country_name))$
    map(function(f) {
      f <- ee$Feature(f)
      a1 <- ee$String(f$get("ADM1_NAME"))
      a2 <- ee$String(f$get("ADM2_NAME"))
      ac <- ee$String(ee$Number(f$get("ADM2_CODE"))$format())
      f$set(list(
        adm1_code = ac, adm1_name = a2, adm0_name = ee$String(country_name),
        a0 = ee$String(country_name),
        a1 = a1$cat(ee$String(" | "))$cat(a2),
        ac = ac, yr = TARGET_YEAR
      ))
    })
}

run_adm2_export <- function(country_name, prefix_base) {
  fc <- ee_adm2_for_country(country_name)
  n  <- tryCatch(fc$size()$getInfo(), error=function(e) 0)
  message("ADM2 regions in ", country_name, ": ", n)
  stopifnot(n > 0)
  codes <- reticulate::py_to_r(fc$aggregate_array("ac")$getInfo())
  REGIONS_PER_CHUNK <- 100L
  chunks <- split(codes, ceiling(seq_along(codes)/REGIONS_PER_CHUNK))
  for (i in seq_along(chunks)) {
    subfc <- fc$filter(ee$Filter$inList("ac", ee$List(as.list(chunks[[i]]))))
    mfc   <- subfc$map(ee_qc_mapper(as.integer(TARGET_YEAR)))$
      map(function(f) ee$Feature(NULL, ee$Feature(f)$toDictionary()))
    pfx <- sprintf("%s_chunk%03d", prefix_base, i)
    .py_export_table_to_drive(
      mfc,
      description = pfx,
      folder      = EXPORT_FOLDER_NAME_FRAGMENT,
      prefix      = pfx,
      selectors   = reticulate::r_to_py(c(
        "a0","a1","ac","yr",
        "pop_total",
        "water_any_km2","water_perm_km2","water_any_share","water_perm_share",
        "shoreline_km","shore_dens",
        "pop_n500","tmean","hot30","wind_p95","prcp","nl"
      ))
    )
    Sys.sleep(0.3)
  }
  message("Started ", length(chunks), " ADM2 export task(s) for ", country_name, ".")
}

# ===========================
# B) City grid export (neighbourhood-like)
# ===========================
deg_per_km_lat <- function() 1/111.32
deg_per_km_lon <- function(lat) 1/(111.32 * cos(lat*pi/180))

ee_city_grid_fc <- function(city_name, center_lon, center_lat, radius_km = 20, cell_km = 4) {
  dlat <- deg_per_km_lat()
  dlon <- deg_per_km_lon(center_lat)
  half_lat_deg <- radius_km * dlat
  half_lon_deg <- radius_km * dlon
  west  <- center_lon - half_lon_deg
  east  <- center_lon + half_lon_deg
  south <- center_lat - half_lat_deg
  north <- center_lat + half_lat_deg
  ncols <- max(1L, ceiling((2*radius_km)/cell_km))
  nrows <- max(1L, ceiling((2*radius_km)/cell_km))
  step_lat <- cell_km * dlat
  step_lon <- cell_km * dlon
  cols <- ee$List$sequence(0L, as.integer(ncols-1L))
  rows <- ee$List$sequence(0L, as.integer(nrows-1L))
  cells <- rows$map(reticulate::py_func(function(r){
    r <- ee$Number(r)
    lat_s <- ee$Number(south)$add(r$multiply(step_lat))
    lat_n <- lat_s$add(step_lat)
    cols$map(reticulate::py_func(function(c){
      c <- ee$Number(c)
      lon_w <- ee$Number(west)$add(c$multiply(step_lon))
      lon_e <- lon_w$add(step_lon)
      geom <- ee$Geometry$Rectangle(list(lon_w, lat_s, lon_e, lat_n), NULL, FALSE)
      id   <- ee$String("GRID_")$cat(ee$String(city_name))$
        cat(ee$String("_r"))$cat(r$format())$
        cat(ee$String("_c"))$cat(c$format())
      ee$Feature(geom, list(
        a0 = ee$String(city_name),
        a1 = ee$String(city_name)$cat(ee$String(" grid")),
        ac = id, yr = TARGET_YEAR,
        adm1_code = id, adm1_name = id, adm0_name = ee$String(city_name)
      ))
    }))
  }))$flatten()
  ee$FeatureCollection(cells)
}

run_city_grid_export <- function(city_name, center_lon, center_lat, radius_km, cell_km, prefix_base) {
  grid_fc <- ee_city_grid_fc(city_name, center_lon, center_lat, radius_km, cell_km)
  n <- tryCatch(grid_fc$size()$getInfo(), error=function(e) 0)
  message("Grid cells for ", city_name, ": ", n)
  stopifnot(n > 0)
  mfc <- grid_fc$map(ee_qc_mapper(as.integer(TARGET_YEAR)))$
    map(function(f) ee$Feature(NULL, ee$Feature(f)$toDictionary()))
  .py_export_table_to_drive(
    mfc,
    description = prefix_base,
    folder      = EXPORT_FOLDER_NAME_FRAGMENT,
    prefix      = prefix_base,
    selectors   = reticulate::r_to_py(c(
      "a0","a1","ac","yr",
      "pop_total",
      "water_any_km2","water_perm_km2","water_any_share","water_perm_share",
      "shoreline_km","shore_dens",
      "pop_n500","tmean","hot30","wind_p95","prcp","nl"
    ))
  )
  message("Started 1 city-grid export task for ", city_name, ".")
}

# ===========================
# 1) Kick off exports for BOTH countries
# ===========================
# ADM2
#walk(COUNTRIES, ~ run_adm2_export(.x, pfx_adm2(.x)))

# City grids
#pwalk(
#  city_aoi %>% select(city, lon, lat, radius_km, cell_km) %>% as.list(),
#  function(city, lon, lat, radius_km, cell_km) {
#    run_city_grid_export(city, as.numeric(lon), as.numeric(lat), radius_km, cell_km, pfx_city(city))
#  }
#)

# ===========================
# 2) Download results (re-run these until files appear)
# ===========================
# folder_dribble <- resolve_export_folder()
# # ADM2 prefixes for both countries
# walk(COUNTRIES, ~ download_prefix_to_local(folder_dribble, pfx_adm2(.x), out_dir = local_export_dir))
# # City prefixes for both cities
# walk(city_aoi$city, ~ download_prefix_to_local(folder_dribble, pfx_city(.x), out_dir = local_export_dir))

# ===========================
# 3) Collate & SCORE (optional now; handy before plotting)
# ===========================
read_one <- function(p) suppressWarnings(readr::read_csv(p, show_col_types = FALSE)) %>% janitor::clean_names()

score_prefix <- function(prefix_label) {
  fns <- list.files(local_export_dir, pattern = paste0("^", prefix_label, ".*\\.csv$"), full.names = TRUE)
  if (!length(fns)) { message("No local CSVs for ", prefix_label); return(invisible(NULL)) }
  df <- purrr::map_dfr(fns, read_one) %>%
    transmute(
      a0 = as.character(a0),
      a1 = as.character(a1),
      adm1_code = as.character(ac),
      year = as.integer(yr),
      pop_total = as.numeric(pop_total),
      pop_n500  = as.numeric(pop_n500),
      water_any_share  = as.numeric(water_any_share),
      water_perm_share = as.numeric(water_perm_share),
      tmean = as.numeric(tmean),
      prcp  = as.numeric(prcp),
      nl    = as.numeric(nl),
      wind_p95 = as.numeric(wind_p95)
    ) %>% filter(year == TARGET_YEAR)
  df %>%
    group_by(a0, a1, adm1_code, year) %>%
    summarise(across(everything(), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
    score_new_regions() %>%
    arrange(desc(pred_rate_per100k))
}

# Build all predictions (ADM2 + City), binding rows with a tag
adm2_pred <- map_dfr(COUNTRIES, \(ctry) {
  out <- score_prefix(pfx_adm2(ctry))
  if (is.null(out)) tibble::tibble() else out
})
city_pred <- map_dfr(city_aoi$city, \(nm) {
  out <- score_prefix(pfx_city(nm))
  if (is.null(out)) tibble::tibble() else out
})

message("\n=== Preview: ADM2 top 10 per country ===")
if (nrow(adm2_pred)) {
  adm2_pred %>% group_by(a0) %>%
    slice_max(order_by = pred_rate_per100k, n = 10, with_ties = FALSE) %>%
    ungroup() %>%
    select(a0, a1, year, pred_rate_per100k) %>%
    mutate(pred_rate_per100k = round(pred_rate_per100k, 3)) %>%
    print(n = 20)
} else message("No ADM2 predictions yet (download may still be running).")

message("\n=== Preview: City grid (top 15 cells) ===")
if (nrow(city_pred)) {
  city_pred %>% group_by(a0) %>%
    slice_max(order_by = pred_rate_per100k, n = 15, with_ties = FALSE) %>%
    ungroup() %>%
    select(a0, adm1_code, year, pred_rate_per100k) %>%
    mutate(pred_rate_per100k = round(pred_rate_per100k, 3)) %>%
    print(n = 30)
} else message("No city-grid predictions yet (download may still be running).")

###############################################################################
## ADM2 (Paraguay) + City maps (Asunción, Malabo) with OSM water/roads
## Needs: adm2_pred, city_pred, TARGET_YEAR defined earlier; packages below.
###############################################################################
###############################################################################
## Paraguay ADM2 + City maps (Asunción, Malabo) with roads & water
## Fixes: numeric fitBounds(), tile fallback, robust ADM2 join
###############################################################################
###############################################################################
## Paraguay ADM2 (stronger matching + audit)  +  Static city map cropped to AOI
## - Needs: adm2_pred, city_pred, TARGET_YEAR (defaults to 2021 if missing)
###############################################################################
###############################################################################
## Paraguay ADM2 (stronger matching + audit) + City static maps (cropped, blended)
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(stringr)
  library(sf); library(geodata); library(osmdata); library(ggplot2)
  library(viridisLite); library(leaflet); library(htmltools)
})

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x

# ---------- Palette for leaflet ----------
pal_from_vals <- function(x, n = 6) {
  v <- x[is.finite(x)]
  if (!length(v)) leaflet::colorNumeric("viridis", domain = c(0,1), na.color = "transparent")
  else leaflet::colorNumeric("viridis", domain = range(v, na.rm = TRUE), na.color = "transparent")
}

# ---------- OSM fetchers (roads + water) ----------
get_osm_layers <- function(bbx, type = c("water","roads")) {
  type <- match.arg(type)
  q <- opq(bbox = c(bbx["xmin"], bbx["ymin"], bbx["xmax"], bbx["ymax"]))
  if (type == "water") {
    q1 <- add_osm_feature(q, key = "waterway", value = c("river","stream","canal"))
    q2 <- add_osm_feature(opq(bbox = c(bbx["xmin"], bbx["ymin"], bbx["xmax"], bbx["ymax"])),
                          key = "natural",   value = c("water","lake","reservoir"))
    d1 <- tryCatch(osmdata_sf(q1), error = function(e) NULL)
    d2 <- tryCatch(osmdata_sf(q2), error = function(e) NULL)
    list(
      sf1 = suppressWarnings(if (!is.null(d1) && !is.null(d1$osm_lines)) st_make_valid(d1$osm_lines) else NULL),
      sf2 = suppressWarnings(if (!is.null(d2) && !is.null(d2$osm_polygons)) st_make_valid(d2$osm_polygons) else NULL)
    )
  } else {
    q3 <- add_osm_feature(q, key = "highway", value = c("motorway","trunk","primary"))
    d3 <- tryCatch(osmdata_sf(q3), error = function(e) NULL)
    list(sf1 = suppressWarnings(if (!is.null(d3) && !is.null(d3$osm_lines)) st_make_valid(d3$osm_lines) else NULL))
  }
}

# ---------- ID cleaners for city grids ----------
clean_id <- function(s) {
  s <- gsub("(r)([0-9]+)\\.0", "\\1\\2", s, perl = TRUE)
  s <- gsub("(c)([0-9]+)\\.0", "\\1\\2", s, perl = TRUE)
  s
}
normalize_city_ids <- function(df, city_name){
  df %>%
    mutate(adm1_code_norm = {
      z <- clean_id(adm1_code)
      gsub("^GRID_([^_]+)_", paste0("GRID_", city_name, "_"), z)
    })
}

build_grid_from_bbox <- function(city_name, bbx, city_pred_city){
  ids_clean <- clean_id(city_pred_city$adm1_code)
  rc <- data.frame(
    r = as.integer(stringr::str_match(ids_clean, "r([0-9]+)")[,2]),
    c = as.integer(stringr::str_match(ids_clean, "c([0-9]+)")[,2])
  )
  rmax <- max(rc$r, na.rm = TRUE); cmax <- max(rc$c, na.rm = TRUE)
  
  xmin <- as.numeric(bbx[["xmin"]]); xmax <- as.numeric(bbx[["xmax"]])
  ymin <- as.numeric(bbx[["ymin"]]); ymax <- as.numeric(bbx[["ymax"]])
  
  nrows <- rmax + 1L; ncols <- cmax + 1L
  step_lon <- (xmax - xmin) / ncols; step_lat <- (ymax - ymin) / nrows
  
  polys <- vector("list", nrows * ncols); ids <- character(length(polys)); k <- 0L
  for (r in 0:(nrows-1L)) {
    lat_s <- ymin + r * step_lat; lat_n <- lat_s + step_lat
    for (c in 0:(ncols-1L)) {
      lon_w <- xmin + c * step_lon; lon_e <- lon_w + step_lon
      k <- k + 1L
      ring <- matrix(c(lon_w, lat_s, lon_e, lat_s, lon_e, lat_n, lon_w, lat_n, lon_w, lat_s),
                     ncol = 2, byrow = TRUE)
      polys[[k]] <- sf::st_polygon(list(ring))
      ids[k]     <- sprintf("GRID_%s_r%d_c%d", city_name, r, c)
    }
  }
  sf::st_sf(adm1_code = ids, geometry = sf::st_sfc(polys, crs = 4326))
}

# ---------- Canon + Paraguay title stripping ----------
canon <- function(x){
  x <- tolower(trimws(as.character(x)))
  if (requireNamespace("stringi", quietly = TRUE)) x <- stringi::stri_trans_general(x, "Latin-ASCII")
  x <- gsub("[^a-z0-9 ]+", " ", x)
  gsub("\\s+", " ", x)
}
rm_titles_py <- function(x){
  x <- tolower(x)
  x <- stringr::str_replace_all(x,
                                c("\\bdr\\.?\\b|\\bdoctor\\b" = "",
                                  "\\bcnel\\.?\\b|\\bcoronel\\b" = "",
                                  "\\bgral\\.?\\b|\\bgeneral\\b" = "",
                                  "\\bpdte\\.?\\b|\\bpresidente\\b" = "",
                                  "\\bmcal\\.?\\b|\\bmariscal\\b" = "",
                                  "\\bcap\\.?\\b|\\bcapitan\\b" = ""))
  x <- stringr::str_replace_all(x, c("\\bsta\\.?\\b" = "santa", "\\bsto\\.?\\b" = "santo"))
  x <- stringr::str_replace_all(x, "ntra\\.?\\s*sra\\.?","nuestra senora")
  gsub("-", " ", x)
}
norm_py <- function(x) canon(rm_titles_py(x))

# ---------- Leaflet: Paraguay ADM2 with stronger matching + audits ----------
make_adm2_map_paraguay <- function(adm2_pred, year = TARGET_YEAR) {
  g2 <- geodata::gadm(country = "Paraguay", level = 2, path = tempdir()) %>% sf::st_as_sf()
  
  gadm_keys <- g2 %>%
    dplyr::transmute(
      geometry,
      NAME_1 = as.character(NAME_1),
      NAME_2 = as.character(NAME_2),
      k1 = norm_py(NAME_1),
      k2 = norm_py(NAME_2)
    )
  
  pr <- adm2_pred %>% dplyr::filter(a0 == "Paraguay", year == !!year)
  
  has_pipe <- any(grepl("\\|", pr$a1 %||% ""))
  pred_keys <- if (has_pipe) {
    pr %>% dplyr::mutate(
      ADM1_NAME = stringr::str_trim(stringr::str_split_fixed(a1, "\\|", 2)[,1]),
      ADM2_NAME = stringr::str_trim(stringr::str_split_fixed(a1, "\\|", 2)[,2])
    )
  } else {
    pr %>% dplyr::mutate(ADM1_NAME = NA_character_, ADM2_NAME = a1)
  } %>%
    dplyr::mutate(k1 = norm_py(ADM1_NAME), k2 = norm_py(ADM2_NAME))
  
  pred_k12 <- pred_keys %>%
    dplyr::filter(!is.na(k1), nzchar(k1), !is.na(k2), nzchar(k2)) %>%
    dplyr::group_by(k1, k2) %>%
    dplyr::summarise(pred_rate_per100k = mean(pred_rate_per100k, na.rm = TRUE), .groups = "drop")
  
  pred_k2  <- pred_keys %>%
    dplyr::filter(!is.na(k2), nzchar(k2)) %>%
    dplyr::group_by(k2) %>%
    dplyr::summarise(pred_rate_per100k_k2 = mean(pred_rate_per100k, na.rm = TRUE), .groups = "drop")
  
  j1  <- dplyr::left_join(gadm_keys, pred_k12, by = c("k1","k2"))
  j2  <- dplyr::left_join(j1, pred_k2, by = "k2")
  j2$pred_rate_per100k <- dplyr::coalesce(j2$pred_rate_per100k, j2$pred_rate_per100k_k2)
  j2$match_mode <- dplyr::case_when(
    !is.na(j1$pred_rate_per100k)                             ~ "adm1+adm2",
    is.na(j1$pred_rate_per100k) & !is.na(j2$pred_rate_per100k) ~ "adm2_only",
    TRUE ~ NA_character_
  )
  j2 <- dplyr::select(j2, -pred_rate_per100k_k2)
  
  g2_join <- sf::st_as_sf(dplyr::bind_cols(g2, j2[, c("pred_rate_per100k","match_mode")]))
  nok <- sum(is.finite(g2_join$pred_rate_per100k))
  message("Paraguay ADM2 matched polygons: ", nok, "/", nrow(g2_join))
  
  # audits (what didn’t match)
  audit_gadm <- gadm_keys %>%
    dplyr::left_join(pred_k12, by = c("k1","k2")) %>%
    dplyr::left_join(pred_k2,  by = "k2") %>%
    dplyr::filter(is.na(pred_rate_per100k) & is.na(pred_rate_per100k_k2)) %>%
    dplyr::distinct(NAME_1, NAME_2) %>% dplyr::arrange(NAME_1, NAME_2)
  
  audit_pred <- pred_keys %>%
    dplyr::anti_join(dplyr::distinct(gadm_keys, k1, k2), by = c("k1","k2")) %>%
    dplyr::distinct(ADM1_NAME, ADM2_NAME) %>% dplyr::arrange(ADM1_NAME, ADM2_NAME)
  
  vals <- g2_join$pred_rate_per100k
  pal  <- pal_from_vals(vals, n = 6)
  bbx  <- sf::st_bbox(g2)
  
  m <- leaflet::leaflet(options = leaflet::leafletOptions(minZoom = 3)) %>%
    leaflet::addProviderTiles("CartoDB.Positron") %>%
    leaflet::addPolygons(
      data = g2_join,
      fillColor = ~pal(pred_rate_per100k), fillOpacity = 0.75,
      color = "#444444", weight = 0.9, opacity = 1,
      label = lapply(
        sprintf("<b>%s</b>, %s<br/>Rate: %s /100k<br/><i>%s</i>",
                g2$NAME_2, g2$NAME_1,
                ifelse(is.finite(g2_join$pred_rate_per100k),
                       sprintf("%.2f", g2_join$pred_rate_per100k), "NA"),
                ifelse(is.na(g2_join$match_mode), "unmatched", g2_join$match_mode)),
        htmltools::HTML
      ),
      group = "Predicted rate (ADM2)"
    ) %>%
    leaflet::addLegend("bottomright", pal = pal, values = vals,
                       title = "Predicted rate /100k", opacity = 0.9) %>%
    leaflet::addLayersControl(overlayGroups = c("Predicted rate (ADM2)"),
                              options = leaflet::layersControlOptions(collapsed = FALSE)) %>%
    leaflet::fitBounds(bbx["xmin"], bbx["ymin"], bbx["xmax"], bbx["ymax"])
  
  list(map = m, g2_join = g2_join, audit_gadm = audit_gadm, audit_pred = audit_pred)
}

# ---------- Safe OSM bbox ----------
safe_osm_bbox <- function(q) {
  bbm <- tryCatch(osmdata::getbb(q), error = function(e) NULL)
  if (is.matrix(bbm) && ncol(bbm) == 2) {
    bbx <- sf::st_bbox(c(xmin = bbm[1,1], ymin = bbm[2,1], xmax = bbm[1,2], ymax = bbm[2,2]), crs = sf::st_crs(4326))
    if (all(is.finite(as.numeric(bbx))) && bbx["xmax"] > bbx["xmin"] && bbx["ymax"] > bbx["ymin"]) return(bbx)
  }
  NULL
}

# ---------- City AOI finder (robust; sets CRS; picks largest polygon) ----------
get_city_aoi <- function(city_name, country_hint = NULL){
  hint <- country_hint
  # (1) GADM by country name or ISO3
  for (lvl in c(2,1)) {
    g <- tryCatch(geodata::gadm(country = hint %||% "", level = lvl, path = tempdir()) %>% sf::st_as_sf(),
                  error = function(e) NULL)
    if (!is.null(g)) {
      k1 <- tolower(trimws(as.character(g$NAME_1)))
      k2 <- if ("NAME_2" %in% names(g)) tolower(trimws(as.character(g$NAME_2))) else NULL
      want <- tolower(trimws(city_name))
      hit  <- if (!is.null(k2)) g[k2 == want | k1 == want, ] else g[k1 == want, ]
      if (nrow(hit)) {
        hit <- sf::st_make_valid(hit)
        sf::st_crs(hit) <- sf::st_crs(4326)
        return(hit)
      }
    }
  }
  # (2) OSM admin polygon (sf_polygon) → pick largest
  qname <- if (is.null(country_hint)) city_name else paste(city_name, country_hint)
  aoi_poly <- tryCatch(osmdata::getbb(qname, format_out = "sf_polygon"), error = function(e) NULL)
  if (!is.null(aoi_poly) && inherits(aoi_poly, "sf") && nrow(aoi_poly)) {
    sf::st_crs(aoi_poly) <- sf::st_crs(4326)
    aoi_poly <- sf::st_make_valid(aoi_poly)
    aoi_poly <- aoi_poly[which.max(as.numeric(sf::st_area(sf::st_transform(aoi_poly, 3857)))), , drop = FALSE]
    return(aoi_poly)
  }
  # (3) Fallback: bbox polygon
  bbx <- safe_osm_bbox(qname)
  if (!is.null(bbx)) return(sf::st_as_sf(sf::st_as_sfc(bbx)))
  stop("Could not resolve AOI for ", city_name, " (", country_hint %||% "no-country", ").")
}

# ---------- City static (cropped to AOI; blended tiles) ----------
city_map_static <- function(city_name, city_pred, country_hint = NULL,
                            alpha_grid = 0.55, file_out = NULL){
  cp <- city_pred %>% dplyr::filter(a0 == city_name, year == TARGET_YEAR)
  stopifnot(nrow(cp) > 0)
  
  aoi <- get_city_aoi(city_name, country_hint)
  
  # bbox (slightly expanded) — force numeric before arithmetic to avoid NA
  bbm  <- suppressWarnings(sf::st_bbox(aoi))
  xmin <- as.numeric(bbm["xmin"]); xmax <- as.numeric(bbm["xmax"])
  ymin <- as.numeric(bbm["ymin"]); ymax <- as.numeric(bbm["ymax"])
  dx <- 0.05 * (xmax - xmin); dy <- 0.05 * (ymax - ymin)
  bbx_vec <- c(xmin = xmin - dx, xmax = xmax + dx, ymin = ymin - dy, ymax = ymax + dy)
  bbx <- sf::st_bbox(bbx_vec, crs = sf::st_crs(4326))
  
  grid_sf <- build_grid_from_bbox(city_name, bbx, cp)
  cp2     <- normalize_city_ids(cp, city_name)
  
  city_join <- grid_sf %>%
    dplyr::left_join(cp2 %>% dplyr::select(adm1_code_norm, pred_rate_per100k),
                     by = c("adm1_code" = "adm1_code_norm")) %>%
    sf::st_make_valid()
  
  # crop to AOI
  city_clip <- tryCatch(
    suppressWarnings(sf::st_intersection(sf::st_make_valid(city_join), sf::st_make_valid(aoi))),
    error = function(e) city_join
  )
  
  # faint lattice to hint boxes
  grid_lines <- tryCatch(
    sf::st_as_sf(sf::st_union(sf::st_boundary(city_clip))),
    error = function(e) NULL
  )
  
  # OSM overlays
  osm_water <- get_osm_layers(bbx, "water")
  osm_roads <- get_osm_layers(bbx, "roads")
  
  p <- ggplot() +
    { if (!is.null(osm_water$sf2) && nrow(osm_water$sf2))
      geom_sf(data = osm_water$sf2, fill = "#A6CEE3", color = NA, alpha = 0.55) } +
    { if (!is.null(osm_water$sf1) && nrow(osm_water$sf1))
      geom_sf(data = osm_water$sf1, color = "#2C7FB8", linewidth = 0.35, alpha = 0.7) } +
    { if (!is.null(osm_roads$sf1) && nrow(osm_roads$sf1))
      geom_sf(data = osm_roads$sf1, color = "#f6a21f", linewidth = 0.45, alpha = 0.85) } +
    # blended tiles (no borders)
    geom_sf(data = city_clip, aes(fill = pred_rate_per100k), color = NA, alpha = alpha_grid) +
    # faint lattice
    { if (!is.null(grid_lines) && nrow(grid_lines))
      geom_sf(data = grid_lines, color = "white", linewidth = 0.12, alpha = 0.25) } +
    scale_fill_viridis_c(option = "D", na.value = "grey90", name = "Predicted rate\n(per 100k)") +
    coord_sf(xlim = c(bbx["xmin"], bbx["xmax"]), ylim = c(bbx["ymin"], bbx["ymax"]), expand = FALSE) +
    labs(title = paste0(city_name, " — predicted drowning risk"),
         subtitle = "Grid cropped to admin boundary",
         caption = "Roads: motorway/trunk/primary; Water: rivers/streams/canals + lakes") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "right", panel.grid = element_blank())
  
  if (!is.null(file_out)) {
    ggsave(file_out, p, width = 7, height = 6, dpi = 300)
    message("Saved: ", file_out)
  }
  p
}

# ============================
# RUN
# ============================
stopifnot(exists("adm2_pred"), exists("city_pred"), exists("TARGET_YEAR"))

# 1) Paraguay ADM2 (interactive) + audits
pry_adm2 <- make_adm2_map_paraguay(adm2_pred, year = TARGET_YEAR)
pry_adm2$map
# quick audits
# pry_adm2$audit_gadm %>% tibble::as_tibble() %>% slice_head(n = 50)
# pry_adm2$audit_pred %>% tibble::as_tibble() %>% slice_head(n = 50)

# 2) City static maps (cropped + blended)
p_asu   <- city_map_static("Asuncion",  city_pred, country_hint = "Paraguay",
                           alpha_grid = 0.55, file_out = "asuncion_grid.png")
p_malab <- city_map_static("Malabo",    city_pred, country_hint = "Equatorial Guinea",
                           alpha_grid = 0.55, file_out = "malabo_grid.png")


# --- helper (unchanged) ---
safe_osm_bbox <- function(q) {
  bbm <- tryCatch(osmdata::getbb(q), error = function(e) NULL)
  if (is.matrix(bbm) && ncol(bbm) == 2) {
    bbx <- sf::st_bbox(c(xmin = bbm[1,1], ymin = bbm[2,1], xmax = bbm[1,2], ymax = bbm[2,2]), crs = sf::st_crs(4326))
    if (all(is.finite(as.numeric(bbx))) && bbx["xmax"] > bbx["xmin"] && bbx["ymax"] > bbx["ymin"]) return(bbx)
  }
  NULL
}

# --- replace your city_map_static() with this version ---
city_map_static <- function(city_name, city_pred, country_hint = NULL,
                            alpha_grid = 0.40, file_out = NULL){
  
  cp <- city_pred %>% dplyr::filter(a0 == city_name, year == TARGET_YEAR)
  stopifnot(nrow(cp) > 0)
  
  # 1) AOI polygon (for clipping only)
  aoi <- get_city_aoi(city_name, country_hint)
  
  # 2) Build the GRID from the ORIGINAL OSM bbox (restores the old cell size)
  qname <- if (is.null(country_hint)) city_name else paste(city_name, country_hint)
  bb_osm <- safe_osm_bbox(qname)
  if (is.null(bb_osm)) stop("Could not resolve OSM bbox for ", qname)
  
  # tiny expansion just for nicer edges
  xmin <- as.numeric(bb_osm["xmin"]); xmax <- as.numeric(bb_osm["xmax"])
  ymin <- as.numeric(bb_osm["ymin"]); ymax <- as.numeric(bb_osm["ymax"])
  dx <- 0.01 * (xmax - xmin); dy <- 0.01 * (ymax - ymin)
  bbx <- sf::st_bbox(c(xmin = xmin - dx, xmax = xmax + dx,
                       ymin = ymin - dy, ymax = ymax + dy), crs = sf::st_crs(4326))
  
  grid_sf <- build_grid_from_bbox(city_name, bbx, cp)
  cp2     <- normalize_city_ids(cp, city_name)
  
  city_join <- grid_sf %>%
    dplyr::left_join(cp2 %>% dplyr::select(adm1_code_norm, pred_rate_per100k),
                     by = c("adm1_code" = "adm1_code_norm")) %>%
    sf::st_make_valid()
  
  # 3) Clip to AOI polygon for visualization (doesn't change cell size/placement)
  city_clip <- tryCatch(
    suppressWarnings(sf::st_intersection(sf::st_make_valid(city_join), sf::st_make_valid(aoi))),
    error = function(e) city_join
  )
  
  # 4) Context layers (drawn ON TOP so they’re clearly visible)
  osm_water <- get_osm_layers(bbx, "water")
  osm_roads <- get_osm_layers(bbx, "roads")
  
  p <- ggplot() +
    # grid first, with no borders (true “blended” tiles look)
    geom_sf(data = city_clip, aes(fill = pred_rate_per100k), color = NA, alpha = alpha_grid) +
    # then context ON TOP
    { if (!is.null(osm_water$sf2) && nrow(osm_water$sf2))
      geom_sf(data = osm_water$sf2, fill = "#A6CEE3", color = NA, alpha = 0.55) } +
    { if (!is.null(osm_water$sf1) && nrow(osm_water$sf1))
      geom_sf(data = osm_water$sf1, color = "#2C7FB8", linewidth = 0.35, alpha = 0.8) } +
    { if (!is.null(osm_roads$sf1) && nrow(osm_roads$sf1))
      geom_sf(data = osm_roads$sf1, color = "#f6a21f", linewidth = 0.55, alpha = 0.95) } +
    scale_fill_viridis_c(option = "D", na.value = "grey92", name = "Predicted rate\n(per 100k)") +
    coord_sf(xlim = c(bbx["xmin"], bbx["xmax"]), ylim = c(bbx["ymin"], bbx["ymax"]), expand = FALSE) +
    labs(title = paste0(city_name, " — predicted drowning risk"),
         subtitle = "Grid built from OSM bbox, clipped to admin boundary; no grid lines",
         caption = "Roads: motorway/trunk/primary; Water: rivers/streams/canals + lakes") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "right", panel.grid = element_blank())
  
  if (!is.null(file_out)) {
    ggsave(file_out, p, width = 7, height = 6, dpi = 300)
    message("Saved: ", file_out)
  }
  p
}






































##############################################################################
## OTHER MAPPING AND ANALYSIS
# 1. Basic population density/water mapping
# 2. Vessel mapping
# 3. Neighborhood exposure
# 4. Identifying vulnerability (mapping schools and walking time)
# 5. Planning intervention (i.e. Identifying all residences within 500m of water)
# 6. Planning intervention (identifying at risk areas)
# 7. Flood mapping....
###############################################################################

##############################################################################
## 1. Mapping - basic water x population density
##############################################################################

# --- deps ---
library(reticulate)
library(leaflet)
library(leafsync)
library(htmltools)

stopifnot(exists("ee"))

# --- GAUL lookup (client-side once) ---
gaul_l1 <- ee$FeatureCollection("FAO/GAUL/2015/level1")

canon <- function(x){
  x <- ifelse(is.na(x), "", x)
  x <- tolower(iconv(x, to = "UTF-8"))
  x <- gsub("[’'`]", "", x)
  x <- gsub("&", " and ", x)
  x <- gsub("[^a-z0-9]+", "", x)
  trimws(x)
}

gaul_df <- {
  a0 <- reticulate::py_to_r(gaul_l1$aggregate_array("ADM0_NAME")$getInfo())
  a1 <- reticulate::py_to_r(gaul_l1$aggregate_array("ADM1_NAME")$getInfo())
  cd <- reticulate::py_to_r(gaul_l1$aggregate_array("ADM1_CODE")$getInfo())
  stopifnot(length(a0) == length(a1), length(a0) == length(cd))
  data.frame(
    adm0 = a0,
    adm1 = a1,
    code = as.integer(cd),
    adm0_c = canon(a0),
    adm1_c = canon(a1),
    stringsAsFactors = FALSE
  )
}

find_gaul_code <- function(adm0, adm1) {
  c0 <- canon(adm0); c1 <- canon(adm1)
  
  # try exact canonical match within country
  sub <- gaul_df[gaul_df$adm0_c == c0, , drop = FALSE]
  if (nrow(sub)) {
    hit <- sub[sub$adm1_c == c1, , drop = FALSE]
    if (nrow(hit)) return(hit[1, c("code","adm0","adm1")])
    # fuzzy within country (smallest edit distance on adm1_c)
    d <- adist(c1, sub$adm1_c)
    i <- which.min(d)
    if (length(i) && is.finite(d[i])) return(sub[i, c("code","adm0","adm1")])
  }
  
  # fallback: fuzzy across all countries on both fields
  d0 <- adist(c0, gaul_df$adm0_c)
  j0 <- which.min(d0)
  sub2 <- gaul_df[gaul_df$adm0_c == gaul_df$adm0_c[j0], , drop = FALSE]
  d1 <- adist(c1, sub2$adm1_c)
  j1 <- which.min(d1)
  sub2[j1, c("code","adm0","adm1")]
}

get_gaul_feat_by_code <- function(code_int) {
  gaul_l1$filter(ee$Filter$eq("ADM1_CODE", as.integer(code_int)))$first()
}

region_aoi_from_feat <- function(f, buffer_km = 40) {
  geom <- ee$Feature(f)$geometry()
  geom$transform("EPSG:3857", 1)$buffer(as.integer(buffer_km * 1000))$transform("EPSG:4326", 1)
}

ee_tile_url <- function(img, vis_params = list()) {
  md <- img$getMapId(reticulate::r_to_py(vis_params))
  # prefer tile_fetcher url_format, fallback to manual
  url_fmt <- tryCatch(reticulate::py_to_r(md$tile_fetcher$url_format), error = function(e) NULL)
  if (is.null(url_fmt)) {
    md_r <- reticulate::py_to_r(md)
    url_fmt <- sprintf("https://earthengine.googleapis.com/map/%s/{z}/{x}/{y}?token=%s",
                       md_r$mapid, md_r$token)
  }
  url_fmt
}

make_water_pop_map <- function(adm0, adm1, water_thresh = 10L, buffer_km = 40) {
  hit <- find_gaul_code(adm0, adm1)
  f   <- get_gaul_feat_by_code(hit$code)
  aoi <- region_aoi_from_feat(f, buffer_km)
  
  # datasets
  gsw  <- ee$Image("JRC/GSW1_4/GlobalSurfaceWater")
  wpop <- ee$ImageCollection("WorldPop/GP/100m/pop")
  
  # layers
  water_mask <- gsw$select("occurrence")$gt(as.integer(water_thresh))$selfMask()
  pop2020    <- wpop$filterDate("2020-01-01", "2020-12-31")$mosaic()$toFloat()
  
  # styling: log1p pop + blue water overlay
  pop_log <- pop2020$add(1)$log()
  pop_vis <- pop_log$visualize(
    min = 0, max = 6,
    palette = c("#ffffff","#fff7bc","#fec44f","#fe9929","#ec7014","#cc4c02","#993404")
  )
  water_vis <- water_mask$visualize(min = 0, max = 1, palette = c("#69b3ff"))
  composite <- pop_vis$blend(water_vis)
  
  url <- ee_tile_url(composite)
  
  # bounds from AOI
  bb <- reticulate::py_to_r(aoi$bounds(1)$coordinates()$getInfo())[[1]]
  lngs <- vapply(bb, function(pt) pt[[1]], numeric(1))
  lats <- vapply(bb, function(pt) pt[[2]], numeric(1))
  lng1 <- min(lngs); lat1 <- min(lats); lng2 <- max(lngs); lat2 <- max(lats)
  
  title_html <- sprintf(
    "<div style='background:rgba(0,0,0,0.5);color:#fff;padding:6px 10px;border-radius:6px;font-weight:600'>
     %s — %s</div>", hit$adm1, hit$adm0)
  
  leaflet(options = leafletOptions(minZoom = 2, preferCanvas = TRUE)) %>%
    addProviderTiles("CartoDB.Positron") %>%
    addTiles(urlTemplate = url, options = tileOptions(opacity = 0.9)) %>%
    fitBounds(lng1, lat1, lng2, lat2) %>%
    addScaleBar(position = "bottomleft") %>%
    addControl(html = HTML(title_html), position = "topleft")
}

# ---- four varied regions (the matching is robust; tweak as you like) ----
regions <- list(
  list(adm0 = "Bangladesh",  adm1 = "Dhaka"),            # dense + watery
  list(adm0 = "Netherlands", adm1 = "Zuid-Holland"),     # dense + estuaries
  list(adm0 = "Peru",        adm1 = "Loreto"),           # wet & sparse
  list(adm0 = "Australia",   adm1 = "Northern Territory")# dry & sparse
)

maps <- lapply(regions, function(r) make_water_pop_map(r$adm0, r$adm1))

# ---- synced 2×2 lattice (streams tiles from EE) ----
leafsync::latticeView(maps[[1]], maps[[2]], maps[[3]], maps[[4]], ncol = 2, sync = TRUE)

####################
##
##############################

# Standalone HTML map: log(population) + water + admin boundaries + labels
# Requires: ee initialized; packages leaflet, htmlwidgets, reticulate

library(reticulate)
library(leaflet)
library(htmlwidgets)

gaul_l1 <- ee$FeatureCollection("FAO/GAUL/2015/level1")

canon <- function(x){
  x <- ifelse(is.na(x), "", x)
  x <- tolower(iconv(x, to = "UTF-8"))
  x <- gsub("[’'`]", "", x)
  x <- gsub("&", " and ", x)
  gsub("[^a-z0-9]+", "", x)
}

.gauld <- local({
  a0 <- reticulate::py_to_r(gaul_l1$aggregate_array("ADM0_NAME")$getInfo())
  a1 <- reticulate::py_to_r(gaul_l1$aggregate_array("ADM1_NAME")$getInfo())
  cd <- reticulate::py_to_r(gaul_l1$aggregate_array("ADM1_CODE")$getInfo())
  data.frame(adm0=a0, adm1=a1, code=as.integer(cd),
             a0c=canon(a0), a1c=canon(a1), stringsAsFactors = FALSE)
})

find_gaul_code <- function(adm0, adm1){
  a0c <- canon(adm0); a1c <- canon(adm1)
  sub <- .gauld[.gauld$a0c == a0c, , drop=FALSE]
  if (nrow(sub)) {
    hit <- sub[sub$a1c == a1c, , drop=FALSE]
    if (nrow(hit)) return(hit[1, c("code","adm0","adm1")])
    i <- which.min(adist(a1c, sub$a1c)); return(sub[i, c("code","adm0","adm1")])
  }
  j0 <- which.min(adist(a0c, .gauld$a0c))
  sub2 <- .gauld[.gauld$a0c == .gauld$a0c[j0], , drop=FALSE]
  j1 <- which.min(adist(a1c, sub2$a1c)); sub2[j1, c("code","adm0","adm1")]
}

make_water_pop_html <- function(adm0, adm1,
                                outfile = "water_pop_map.html",
                                water_thresh = 5L,
                                buffer_km = 40) {
  hit <- find_gaul_code(adm0, adm1)
  stopifnot(nrow(hit) == 1)
  
  f      <- gaul_l1$filter(ee$Filter$eq("ADM1_CODE", as.integer(hit$code)))$first()
  geom   <- ee$Feature(f)$geometry()
  aoi    <- geom$transform("EPSG:3857", 1)$buffer(as.integer(buffer_km*1000))$transform("EPSG:4326", 1)
  
  # datasets (all CLIPPED)
  gsw   <- ee$Image("JRC/GSW1_4/GlobalSurfaceWater")
  wpop  <- ee$ImageCollection("WorldPop/GP/100m/pop")
  
  water_mask <- gsw$select("occurrence")$gt(as.integer(water_thresh))$selfMask()$clip(aoi)
  pop2020    <- wpop$filterDate("2020-01-01","2020-12-31")$mosaic()$toFloat()$clip(aoi)
  
  # --- admin boundaries (painted in EE so they sit above the heat) ---
  gaul_l0 <- ee$FeatureCollection("FAO/GAUL/2015/level0")
  fc_l0   <- gaul_l0$filter(ee$Filter$eq("ADM0_NAME", hit$adm0))
  fc_l1   <- gaul_l1$filter(ee$Filter$eq("ADM0_NAME", hit$adm0))
  # outline image: thin dark country boundary + thin ADM1 boundaries + bold highlight for selected ADM1
  outline_country <- ee$Image()$byte()$paint(fc_l0, 1, 2)
  outline_l1      <- ee$Image()$byte()$paint(fc_l1, 1, 1)
  outline_adm1    <- ee$Image()$byte()$paint(ee$Feature(f), 1, 3)
  
  # visualize layers
  pop_log   <- pop2020$add(1)$log()
  pop_vis   <- pop_log$visualize(min=0, max=6,
                                 palette=c("#ffffff","#fff7bc","#fec44f","#fe9929","#ec7014","#cc4c02","#993404"))
  water_vis <- water_mask$visualize(min=0, max=1, palette=c("#69b3ff"))
  l0_vis    <- outline_country$visualize(min=0, max=1, palette=c("#111111"))
  l1_vis    <- outline_l1$visualize(min=0, max=1, palette=c("#444444"))
  sel_vis   <- outline_adm1$visualize(min=0, max=1, palette=c("#ff00aa"))
  
  # composite order: population → water → ADM boundaries (country, ADM1s, selected)
  composite <- pop_vis$blend(water_vis)$blend(l1_vis)$blend(l0_vis)$blend(sel_vis)$clip(aoi)
  
  # EE tile URL
  md <- reticulate::py_to_r(composite$getMapId(list()))
  tileUrl <- sprintf("https://earthengine.googleapis.com/map/%s/{z}/{x}/{y}?token=%s",
                     md$mapid, md$token)
  
  # bounds for fit
  bb  <- reticulate::py_to_r(aoi$bounds(1)$coordinates()$getInfo())[[1]]
  xs  <- vapply(bb, function(p) p[[1]], numeric(1))
  ys  <- vapply(bb, function(p) p[[2]], numeric(1))
  xmin <- min(xs); xmax <- max(xs); ymin <- min(ys); ymax <- max(ys)
  
  title_html <- sprintf(
    "<div style='font: 16px/1.2 sans-serif; background:#fff;padding:6px 8px;border-radius:6px;
      box-shadow:0 1px 3px rgba(0,0,0,.2);'>
      Water (occ ≥ %d) + log(pop) — %s, %s</div>",
    as.integer(water_thresh), hit$adm1, hit$adm0
  )
  
  # simple legend
  leg <- htmltools::HTML(
    "<div style='background:#fff;padding:6px 8px;border-radius:6px;font:12px sans-serif;
           box-shadow:0 1px 3px rgba(0,0,0,.2);'>
       <div><b>Legend</b></div>
       <div style='margin-top:4px;'><span style='display:inline-block;width:12px;height:12px;background:#69b3ff;margin-right:6px;'></span>Water</div>
       <div style='margin-top:4px;'>Population (log):</div>
       <div style='width:140px;height:10px;background:linear-gradient(to right,#ffffff,#fff7bc,#fec44f,#fe9929,#ec7014,#cc4c02,#993404);border:1px solid #ccc;'></div>
     </div>"
  )
  
  m <- leaflet(options = leafletOptions(minZoom = 2)) |>
    addProviderTiles("CartoDB.PositronNoLabels") |>      # base without labels
    addTiles(tileUrl, options = tileOptions(opacity = 0.95), group = "Water + Pop + Admin") |>
    addProviderTiles("CartoDB.PositronOnlyLabels", group = "Labels") |>
    addControl(html = title_html, position = "topleft") |>
    addControl(leg, position = "bottomleft") |>
    fitBounds(xmin, ymin, xmax, ymax) |>
    addLayersControl(
      overlayGroups = c("Water + Pop + Admin", "Labels"),
      options = layersControlOptions(collapsed = FALSE)
    )
  
  saveWidget(m, outfile, selfcontained = TRUE)
  message("Saved: ", normalizePath(outfile))
  invisible(outfile)
}

# EXAMPLE: tweak to your region of interest
make_water_pop_html("Bangladesh", "Dhaka", "dhaka_water_pop_admin_labels.html")





################################################################
## Vessels
################################################################

suppressPackageStartupMessages({
  library(reticulate)
  library(leaflet)
  library(htmlwidgets)
  library(htmltools)
})

stopifnot(exists("ee"))  # ee must already be initialized

# ---------- helpers: EE tile layer into leaflet (expects RGB / visualized) ----------
ee_tile_url <- function(image_rgb) {
  img <- ee$Image(image_rgb)                     # must already be visualized (RGB)
  md  <- img$getMapId(list())
  url <- tryCatch(reticulate::py_to_r(md$tile_fetcher$url_format), error = function(e) NULL)
  if (is.null(url)) {
    md_r <- reticulate::py_to_r(md)
    url  <- sprintf("https://earthengine.googleapis.com/map/%s/{z}/{x}/{y}?token=%s",
                    md_r$mapid, md_r$token)
  }
  url
}

add_ee_layer <- function(map, image_rgb, name, opacity = 1) {
  leaflet::addTiles(
    map,
    urlTemplate = ee_tile_url(image_rgb),
    attribution = "Google Earth Engine",
    options = tileOptions(opacity = opacity),
    group = name
  )
}

# ---------- main builder ----------
make_vessel_hotspots_map <- function(country = c("Indonesia","Philippines","Vietnam"),
                                     year = 2016L,
                                     near_km = 5,
                                     top_n = 50L,
                                     html_out = sprintf("vessel_hotspots_%s_%d.html", country[1], year)) {
  country <- match.arg(country)
  yy <- as.integer(year)
  
  # ---- styles ----
  vessel_vis <- list(min = 0, max = 5,
                     palette = c("#000000","#0d0887","#6a00a8","#b12a90","#e16462","#fca636","#f0f921"))
  water_vis  <- list(min = 0, max = 1, palette = c("#00000000", "#2b8cbe"))
  
  # ---- GAUL admin lookups ----
  gaul0 <- ee$FeatureCollection("FAO/GAUL/2015/level0")
  gaul2 <- ee$FeatureCollection("FAO/GAUL/2015/level2")
  if (country == "Vietnam") {
    fc0    <- gaul0$filter(ee$Filter$eq("ADM0_NAME", "Viet Nam"))
    admin2 <- gaul2$filter(ee$Filter$eq("ADM0_NAME", "Viet Nam"))
  } else {
    fc0    <- gaul0$filter(ee$Filter$eq("ADM0_NAME", country))
    admin2 <- gaul2$filter(ee$Filter$eq("ADM0_NAME", country))
  }
  
  # ---- AOI / masks ----
  aoi <- ee$Feature(fc0$first())$geometry()$
    transform("EPSG:3857", 1)$buffer(as.integer(near_km*2000))$transform("EPSG:4326", 1)
  
  gsw <- ee$Image("JRC/GSW1_4/GlobalSurfaceWater")
  occ <- gsw$select("occurrence")
  water_thresh <- 10L
  water_any <- occ$gt(water_thresh)
  
  PROJ_M1000  <- ee$Projection("EPSG:3857")$atScale(1000L)
  dist_to_land_m <- water_any$Not()$reproject(PROJ_M1000)$distance(ee$Kernel$euclidean(1))
  nearshore_water <- water_any$And(dist_to_land_m$lte(as.integer(near_km*1000)))$selfMask()
  
  # ---- GFW (date-only) + diagnostics ----
  gfw_date_only <- ee$ImageCollection("GFW/GFF/V1/vessel_hours")$
    filterDate(sprintf("%04d-01-01", yy), sprintf("%04d-12-31", yy))
  
  gfw_n_all <- reticulate::py_to_r(gfw_date_only$size()$getInfo())
  cat(sprintf("GFW images in %d (global): %d\n", yy, gfw_n_all))
  if (gfw_n_all == 0) {
    cat("No GFW images available. Open the EE Code Editor, search 'GFW/GFF/V1/vessel_hours', and accept the terms.\n")
  }
  
  # Sum across the year → vhours (handle zero-image case)
  if (gfw_n_all > 0) {
    vh <- gfw_date_only$sum()
    vh1 <- ee$Image(ee$Algorithms$If(
      vh$bandNames()$size()$gt(1),
      vh$reduce(ee$Reducer$sum())$rename("vhours"),
      vh$rename("vhours")
    ))
  } else {
    vh1 <- ee$Image$constant(0)$toFloat()$rename("vhours")  # safe placeholder
  }
  
  # Vessel-hours per km² (safe even if vhours == 0 everywhere)
  px_km2 <- ee$Image$pixelArea()$divide(1e6)
  vess   <- vh1$divide(px_km2)$rename("vess_km2")
  
  # Diagnostics (rough; skip if gfw_n_all == 0 to avoid wasted work)
  if (gfw_n_all > 0) {
    diag <- try({
      vals <- vh1$reduceRegion(
        reducer   = ee$Reducer$sum(),
        geometry  = aoi,
        scale     = 5000L,
        maxPixels = 1e13,
        bestEffort = TRUE,
        tileScale = 4L
      )
      vhours_total <- suppressWarnings(as.numeric(reticulate::py_to_r(vals$get("vhours"))))
      area_km2 <- suppressWarnings(as.numeric(reticulate::py_to_r(
        ee$Image$pixelArea()$divide(1e6)$reduceRegion(
          ee$Reducer$sum(), aoi, scale = 5000L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4L
        )$get("area")
      )))
      list(vhours_total = vhours_total, area_km2 = area_km2)
    }, silent = TRUE)
    
    if (!inherits(diag, "try-error") && !is.null(diag$vhours_total)) {
      cat(sprintf("~Total vessel-hours in AOI (rough): %.2f | AOI area ~ %.0f km^2\n",
                  diag$vhours_total, diag$area_km2))
    }
  }
  
  # Focus on nearshore only
  vess_near <- vess$updateMask(nearshore_water)$clip(aoi)
  
  # ---- visualize to RGB BEFORE Leaflet ----
  admin2_outline_rgb <- ee$Image()$byte()$paint(admin2, 1, 1)$clip(aoi)$visualize(
    min = 0, max = 1, palette = c("#ffffff")
  )
  water_rgb <- water_any$selfMask()$clip(aoi)$visualize(
    min = water_vis$min, max = water_vis$max, palette = unlist(water_vis$palette)
  )
  vessel_rgb <- vess_near$visualize(
    min = vessel_vis$min, max = vessel_vis$max, palette = unlist(vessel_vis$palette)
  )
  
  # ---- buffer admin-2 for offshore strip & compute hotspots ----
  admin2_buf <- admin2$map(function(f) {
    f$setGeometry(
      ee$Feature(f)$geometry()$
        transform("EPSG:3857", 1)$buffer(as.integer(near_km*1000))$
        transform("EPSG:4326", 1)
    )
  })
  
  stats_fc <- vess_near$reduceRegions(
    collection = admin2_buf,
    reducer   = ee$Reducer$mean(),
    scale     = 10000L,
    tileScale = 4L
  )$map(function(f) {
    f$set("vess_km2", f$get("mean"))$
      set("adm0", f$get("ADM0_NAME"))$
      set("adm1", f$get("ADM1_NAME"))$
      set("adm2", f$get("ADM2_NAME"))$
      set("lon", ee$Feature(f)$geometry()$centroid(1)$coordinates()$get(0))$
      set("lat", ee$Feature(f)$geometry()$centroid(1)$coordinates()$get(1))
  })
  
  stats_sorted <- stats_fc$
    filter(ee$Filter$notNull(list("vess_km2")))$
    sort("vess_km2", FALSE)
  
  top_list <- ee$List(stats_sorted$toList(as.integer(top_n)))
  top_df <- try({
    lst <- reticulate::py_to_r(top_list$getInfo())
    if (length(lst)) {
      dat <- do.call(rbind, lapply(lst, function(x) {
        data.frame(
          adm0 = x$properties$adm0,
          adm1 = x$properties$adm1,
          adm2 = x$properties$adm2,
          vess_km2 = as.numeric(x$properties$vess_km2),
          lon = as.numeric(x$properties$lon),
          lat = as.numeric(x$properties$lat),
          stringsAsFactors = FALSE
        )
      }))
      dat <- dat[is.finite(dat$vess_km2) & !is.na(dat$vess_km2), , drop = FALSE]
      head(dat, 5) |> print(row.names = FALSE)   # preview top-5
      dat
    } else NULL
  }, silent = TRUE)
  
  # ---- build leaflet ----
  m <- leaflet(options = leafletOptions(minZoom = 2)) |>
    addProviderTiles("Esri.OceanBasemap", group = "Basemap") |>
    addProviderTiles("Stamen.TonerLite", group = "Lite") |>
    addProviderTiles("Stamen.TonerLabels", group = "Labels", options = tileOptions(opacity = 0.9))
  
  # Add RGB tiles
  m <- add_ee_layer(m, vessel_rgb,         name = "Near-shore vessel density", opacity = 0.85)
  m <- add_ee_layer(m, water_rgb,          name = "Water (GSW)",               opacity = 0.4)
  m <- add_ee_layer(m, admin2_outline_rgb, name = "Admin-2 boundaries",        opacity = 1.0)
  
  if (!inherits(top_df, "try-error") && !is.null(top_df) && nrow(top_df) > 0) {
    m <- m |>
      addCircleMarkers(
        data = top_df,
        ~lon, ~lat,
        radius = 5,
        stroke = TRUE, weight = 1, color = "#ffffff",
        fillOpacity = 0.9, fillColor = "#e31a1c",
        label = ~sprintf(
          "%s / %s / %s<br>Mean vessel hrs per km² (≤%dkm offshore): <b>%0.2f</b>",
          adm0, adm1, adm2, near_km, vess_km2
        ) |> lapply(htmltools::HTML),
        group = "Top hotspots"
      )
  }
  
  m <- m |>
    addLayersControl(
      baseGroups = c("Basemap","Lite"),
      overlayGroups = c("Near-shore vessel density","Water (GSW)","Admin-2 boundaries","Top hotspots","Labels"),
      options = layersControlOptions(collapsed = FALSE)
    ) |>
    addLegend(
      position = "bottomright",
      title = sprintf("Vessel hours / km² (≤%dkm)", near_km),
      colors = unlist(vessel_vis$palette),
      labels = c("0", "", "", "", "", "", sprintf("%d+", vessel_vis$max)),
      opacity = 0.85
    )
  
  # Fit to country bounds
  b <- ee$Feature(fc0$first())$geometry()$bounds()$getInfo()
  if (!is.null(b) && !is.null(b$coordinates)) {
    coords <- b$coordinates[[1]]
    lngs <- vapply(coords, function(x) x[[1]], numeric(1))
    lats <- vapply(coords, function(x) x[[2]], numeric(1))
    m <- m |> fitBounds(min(lngs), min(lats), max(lngs), max(lats))
  }
  
  # Save HTML
  htmlwidgets::saveWidget(m, file = html_out, selfcontained = TRUE)
  message("Saved: ", normalizePath(html_out))
  invisible(m)
}

# Example
make_vessel_hotspots_map(country = "Philippines", year = 2019, near_km = 5, top_n = 50)

#########################################################################
## Vulnerability mapping - schools
##########################################################################

# ============================================================
# Schools coverage & walking isochrones (+ water) — R / Leaflet
# - Place boundary & schools from OSM
# - Walk network via dodgr
# - Isochrones merged across ALL schools (5/10/15 min)
# - Water polygons/lines from OSM
# ============================================================

suppressPackageStartupMessages({
  library(sf); library(osmdata); library(dodgr)
  library(dplyr); library(purrr); library(tibble)
  library(leaflet); library(units)
})

# ---------------- Settings ----------------
PLACE        <- "Addis Ababa, Ethiopia"
WALK_MIN     <- c(5, 10, 15)       # isochrones (minutes)
WALK_KMH     <- 4.5                # ~1.25 m/s
EDGE_BUFFER  <- 25                 # meters used to buffer edges -> polygons
EXPAND_BBOX  <- 0.05               # grow bbox for network fetch
MAX_SCHOOLS  <- Inf                # set e.g. 200 if the city has thousands of schools

# ---------------- Helpers ----------------
meters_per_min <- function(kmh) (kmh * 1000) / 60

# Make a polygon for bbox if only a numeric bbox is returned
bbox_sf <- function(place) {
  bb_poly <- try(getbb(place, format_out = "sf_polygon"), silent = TRUE)
  if (!inherits(bb_poly, "try-error") && !is.null(bb_poly) && nrow(bb_poly) > 0) {
    st_as_sf(bb_poly)
  } else {
    bb_mat <- getbb(place)
    poly <- rbind(
      c(bb_mat["y","min"], bb_mat["x","min"]),
      c(bb_mat["y","min"], bb_mat["x","max"]),
      c(bb_mat["y","max"], bb_mat["x","max"]),
      c(bb_mat["y","max"], bb_mat["x","min"]),
      c(bb_mat["y","min"], bb_mat["x","min"])
    )
    sf::st_sf(geometry = sf::st_sfc(sf::st_polygon(list(poly[,2:1]))), crs = 4326)
  }
}

# Convert a subset of a dodgr graph to sf LINESTRING quickly
edges_to_sf <- function(gr_df) {
  stopifnot(all(c("from_lon","from_lat","to_lon","to_lat") %in% names(gr_df)))
  geoms <- mapply(
    function(x1,y1,x2,y2) sf::st_linestring(matrix(c(x1,y1,x2,y2), ncol = 2, byrow = TRUE)),
    gr_df$from_lon, gr_df$from_lat, gr_df$to_lon, gr_df$to_lat, SIMPLIFY = FALSE
  )
  sf::st_sf(gr_df %>% dplyr::select(.data$edge_id), geometry = sf::st_sfc(geoms, crs = 4326))
}

# Compute minimum network distance (meters) from ANY origin (schools) to all vertices
min_dist_to_vertices <- function(graph, from_ids, chunk = 50) {
  v_ids <- dodgr::dodgr_vertices(graph)$id
  min_d <- setNames(rep(Inf, length(v_ids)), v_ids)
  if (length(from_ids) == 0) return(min_d)
  
  idx <- split(from_ids, ceiling(seq_along(from_ids) / chunk))
  for (ids in idx) {
    dmat <- dodgr::dodgr_dists(graph, from = ids, to = NULL) # meters
    # colwise min across these origins
    md <- apply(dmat, 2, function(x) suppressWarnings(min(x, na.rm = TRUE)))
    # merge with running minimums
    common <- intersect(names(md), names(min_d))
    min_d[common] <- pmin(min_d[common], md[common])
  }
  min_d
}

# Build merged isochrone polygon from a graph and a named vector of min distances
iso_poly_from_min_dists <- function(graph, min_dists, limit_m, edge_buffer_m = 25, target_crs = 3857) {
  d_from <- min_dists[graph$from_id]
  d_to   <- min_dists[graph$to_id]
  keep   <- is.finite(d_from) & is.finite(d_to) & pmin(d_from, d_to) <= limit_m
  subg   <- graph[keep, ]
  if (!nrow(subg)) return(NULL)
  
  sf_lines <- edges_to_sf(subg)
  sf_lines <- sf::st_transform(sf_lines, target_crs)
  poly <- sf_lines %>%
    sf::st_buffer(edge_buffer_m) %>%
    sf::st_union() %>%
    sf::st_make_valid()
  poly
}

# ---------------- Boundary & Network ----------------
boundary <- bbox_sf(PLACE) %>% dplyr::slice(1)
# Walking street network (lon/lat), slightly expanded bbox for completeness
net <- dodgr::dodgr_streetnet(boundary, expand = EXPAND_BBOX, quiet = TRUE)
graph <- dodgr::weight_streetnet(net, wt_profile = "foot")
graph <- dodgr::contract_graph(graph) # faster routing; keep contracted

# ---------------- Schools from OSM ----------------
q_sch <- osmdata::opq(bbox = st_bbox(boundary)) |>
  osmdata::add_osm_feature(key = "amenity", value = "school") |>
  osmdata::osmdata_sf()

# Keep points + centroids of (multi)polygons
pts   <- q_sch$osm_points
polys <- dplyr::bind_rows(q_sch$osm_polygons, q_sch$osm_multipolygons)
if (!is.null(polys) && nrow(polys) > 0) {
  polys <- sf::st_centroid(polys)
}
schools <- dplyr::bind_rows(pts, polys) |>
  dplyr::distinct(osm_id, .keep_all = TRUE) |>
  dplyr::filter(!sf::st_is_empty(geometry)) |>
  sf::st_as_sf() |>
  dplyr::mutate(name = dplyr::coalesce(name, "")) |>
  dplyr::select(osm_id, name, geometry)

# Optionally limit to avoid huge computations
if (is.finite(MAX_SCHOOLS) && nrow(schools) > MAX_SCHOOLS) {
  schools <- schools %>% dplyr::slice(1:MAX_SCHOOLS)
}

if (!nrow(schools)) stop("No schools found—try a different place or widen the area.")

# Map schools to nearest graph vertices
xy <- sf::st_coordinates(sf::st_transform(schools, 4326))
from_ids <- dodgr::match_pts_to_graph(graph, xy)

# ---------------- Water from OSM ----------------
water_q <- opq(bbox = st_bbox(boundary)) |>
  add_osm_feature(key = "natural", value = "water") |>
  add_osm_feature(key = "waterway", value = c("riverbank","river","stream","canal"), value_exact = FALSE, match_case = FALSE)
water_osm <- osmdata_sf(water_q)

water_poly <- dplyr::bind_rows(
  water_osm$osm_polygons %>% dplyr::mutate(src="poly"),
  water_osm$osm_multipolygons %>% dplyr::mutate(src="multipoly")
) %>% suppressWarnings()
if (!is.null(water_poly) && nrow(water_poly) > 0) {
  water_poly <- water_poly %>% dplyr::select(geometry)
} else {
  water_poly <- sf::st_sf(geometry = sf::st_sfc(), crs = 4326)
}

water_line <- dplyr::bind_rows(
  water_osm$osm_lines %>% dplyr::mutate(src="line")
) %>% suppressWarnings()
if (!is.null(water_line) && nrow(water_line) > 0) {
  water_line <- water_line %>% dplyr::select(geometry)
} else {
  water_line <- sf::st_sf(geometry = sf::st_sfc(), crs = 4326)
}

# ---------------- Isochrones (merged across ALL schools) ----------------
# Min distance to nearest school for every vertex
min_d <- min_dist_to_vertices(graph, from_ids, chunk = 50) # meters
dlims <- setNames(WALK_MIN * meters_per_min(WALK_KMH), paste0(WALK_MIN, "min"))

# Build polygons per threshold (largest first to layer underneath)
iso_list <- lapply(sort(dlims, decreasing = TRUE), function(m) {
  iso <- iso_poly_from_min_dists(graph, min_d, limit_m = m, edge_buffer_m = EDGE_BUFFER, target_crs = 3857)
  if (is.null(iso) || length(iso) == 0) return(NULL)
  sf::st_sf(minutes = as.numeric(names(dlims)[which(dlims == m)] |> sub("min","")), geometry = iso) |>
    sf::st_transform(4326)
})
iso_list <- iso_list[!vapply(iso_list, is.null, logical(1))]
iso_merged <- if (length(iso_list)) do.call(rbind, iso_list) else sf::st_sf(minutes = integer(), geometry = sf::st_sfc(crs = 4326))

# ---------------- Interactive map ----------------
cent <- sf::st_centroid(sf::st_transform(boundary, 4326))
center_xy <- sf::st_coordinates(cent)[1,]

pal <- colorFactor(
  palette = c("#3182bd", "#6baed6", "#9ecae1"),   # 15, 10, 5
  domain  = sort(unique(iso_merged$minutes), decreasing = TRUE)
)

m <- leaflet(options = leafletOptions(preferCanvas = TRUE)) |>
  addProviderTiles(providers$CartoDB.Positron) |>
  setView(lng = center_xy[1], lat = center_xy[2], zoom = 12)

# Isochrones (largest first)
if (nrow(iso_merged)) {
  for (mins in sort(unique(iso_merged$minutes), decreasing = TRUE)) {
    g <- iso_merged %>% dplyr::filter(.data$minutes == mins)
    m <- m |>
      addPolygons(
        data = g,
        fillColor = pal(mins), color = pal(mins),
        weight = 1, fillOpacity = 0.25,
        group = paste0(mins, " min walk"),
        label = ~paste0(mins, " min walk")
      )
  }
}

# Water polygons
if (nrow(water_poly)) {
  m <- m |>
    addPolygons(
      data = water_poly,
      fillColor = "#76bde6", color = "#76bde6",
      weight = 1, fillOpacity = 0.5,
      group = "Water (polygons)"
    )
}

# Water lines (rivers/streams)
if (nrow(water_line)) {
  m <- m |>
    addPolylines(
      data = water_line,
      color = "#2b8cbe", weight = 2, opacity = 0.9,
      group = "Water (rivers/streams)"
    )
}

# Boundary
m <- m |> addPolylines(data = sf::st_cast(sf::st_boundary(boundary), "MULTILINESTRING"),
                       color = "#444444", weight = 1, group = "Boundary")

# Schools
if (nrow(schools)) {
  m <- m |>
    addCircleMarkers(
      data = sf::st_transform(schools, 4326),
      radius = 4, color = "#d95f0e", weight = 1, fillOpacity = 0.9,
      label = ~ifelse(nchar(name) > 0, name, "School"),
      group = "Schools"
    )
}

m <- m |> addLayersControl(
  overlayGroups = c(paste0(sort(unique(iso_merged$minutes), decreasing = TRUE), " min walk"),
                    "Water (polygons)", "Water (rivers/streams)", "Schools", "Boundary"),
  options = layersControlOptions(collapsed = FALSE)
)

m





##########################################################################
## Mapping exposure
##########################################################################



##########################################################################
## Predicting risk
##########################################################################



##########################################################################
## Neighbourhood exposure
##########################################################################


##########################################################################
## Planning intervention (i.e. Identifying all residences within 500m of water)
##########################################################################

##########################################################################
## Planning intervention (identifying at risk areas)
##########################################################################





