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







########################################################################
## Descriptive
########################################################################




########################################################################
## Modelling
########################################################################



































##############################################################################
## Mapping - basic water x population density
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
                                     year = 2019L,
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













































#########################
# 3) EE features (builders) — per-variable, per-region, per-year
#########################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr)
  library(stringr); library(readr)
})

stopifnot(exists("gbd_sub"), exists("regions_fc"))
stopifnot(nrow(gbd_sub) > 0)

years <- sort(unique(gbd_sub$year))

# ----------------- CONFIG -----------------
WATER_THRESH       <- 10L
SCALE_SUM_M        <- 1000L   # 1 km for sums (robust + faster than 100 m)
SCALE_MEAN_M       <- 50000L  # ~50 km for means
SCALE_500_M        <- 500L    # for near-water buffers & GHSL/flood sums
TILE_SCALE         <- 4L
MAX_PIX            <- 1e13

# User-settable assets (leave NULL for none)
RWI_IMAGE_ASSET    <- NULL     # e.g., "projects/<proj>/assets/rwi_2p4km_global" (TIME-INVARIANT)
FLOOD_FC_ASSET     <- NULL     # e.g., "projects/<proj>/assets/global_flood_polys"

# Toggles
INCLUDE_VESSELS    <- TRUE
INCLUDE_SAR        <- FALSE
GFW_COLLECTION_ID  <- "GFW/GFF/V1/vessel_hours"

# ----------------- projections -----------------
# Use meter-based projections everywhere we care about "scale" in meters.
PROJ_M500 <- ee$Projection("EPSG:3857")$atScale(500L)

# ----------------- regions: simplify and per-region getter -----------------
regions_fc_simpl <- regions_fc$map(function(f) {
  f <- ee$Feature(f)
  f$setGeometry(f$geometry()$simplify(50000))  # ~50 km tolerance
})

get_region_feat <- function(adm1_code) {
  regions_fc_simpl$filter(ee$Filter$eq("adm1_code", ee$String(adm1_code)))$first()
}

# ----------------- datasets -----------------
gsw     <- ee$Image("JRC/GSW1_4/GlobalSurfaceWater")
occ     <- gsw$select("occurrence")
sea     <- gsw$select("seasonality")
chirps  <- ee$ImageCollection("UCSB-CHG/CHIRPS/DAILY")
era5    <- ee$ImageCollection("ECMWF/ERA5_LAND/HOURLY")
viirs   <- ee$ImageCollection("NOAA/VIIRS/DNB/MONTHLY_V1/VCMSLCFG")
dmsp    <- ee$ImageCollection("NOAA/DMSP-OLS/NIGHTTIME_LIGHTS")
wpop    <- ee$ImageCollection("WorldPop/GP/100m/pop")

# GHSL (P2023A)
.snap_to_ghsl5 <- function(y) max(min(round(as.integer(y)/5)*5, 2030L), 1975L)
ghsl_built_m2_img_for_year <- function(y) {
  y5 <- .snap_to_ghsl5(y)
  ee$Image(sprintf("JRC/GHSL/P2023A/GHS_BUILT_S/%d", y5))$select("built_surface") # m^2 of built
}

# RWI (time-invariant; NA if not provided)
.na_img <- ee$Image$constant(0)$updateMask(ee$Image$constant(0))
wealth_img <- if (is.null(RWI_IMAGE_ASSET) || !nzchar(RWI_IMAGE_ASSET)) {
  .na_img$rename("wealth")  # will produce nulls on reduce
} else {
  ee$Image(RWI_IMAGE_ASSET)$rename("wealth")$toFloat()
}

# ----------------- helpers -----------------
clip_reduce_sum <- function(img, region_geom, scale_m = SCALE_SUM_M) {
  img$reduceRegion(
    reducer   = ee$Reducer$sum(),
    geometry  = region_geom,
    scale     = scale_m,
    maxPixels = MAX_PIX,
    tileScale = TILE_SCALE,
    bestEffort= TRUE
  )
}

clip_reduce_mean <- function(img, region_geom, scale_m = SCALE_MEAN_M) {
  img$reduceRegion(
    reducer   = ee$Reducer$mean(),
    geometry  = region_geom,
    scale     = scale_m,
    maxPixels = MAX_PIX,
    tileScale = TILE_SCALE,
    bestEffort= TRUE
  )
}

region_area_km2 <- function(region_geom) {
  ee$Number(region_geom$area(1))$divide(1e6)
}

# Water masks at 500 m for near-water + shoreline
any_mask_500 <- occ$reproject(PROJ_M500)$gt(WATER_THRESH)
perm_mask_500 <- sea$reproject(PROJ_M500)$eq(12)

# Near-water buffer (500 m “distance” in 500 m grid units)
dist_any_500 <- any_mask_500$distance(ee$Kernel$euclidean(1))  # meters in 3857
near500 <- dist_any_500$lte(800)  # ~≤800 m

# Shoreline length proxy (edge of any water @ 500 m, length per pixel ~ 500 m)
shoreline_len_m_img <- ee$Algorithms$CannyEdgeDetector(
  any_mask_500$selfMask()$toUint8(), threshold = 0.7, sigma = 1
)$focal_max(1)$reproject(PROJ_M500)$multiply(500)  # meters per lit pixel

# Year-dependent images (only when needed)
era_bands_for_year <- function(y) {
  era_y <- era5$
    filterDate(sprintf("%d-01-01", y), sprintf("%d-12-31", y))$
    filter(ee$Filter$calendarRange(12L, 12L, "hour"))$
    select(c("temperature_2m","u_component_of_wind_10m","v_component_of_wind_10m"))$
    map(function(img){
      t <- img$select("temperature_2m")$subtract(273.15)$rename("t2m")
      s <- img$select("u_component_of_wind_10m")$hypot(img$select("v_component_of_wind_10m"))$rename("wind10m")
      t$addBands(s)
    })
  list(
    tmean   = era_y$select("t2m")$mean(),
    hot30   = era_y$select("t2m")$map(function(i) i$gte(30))$sum(),
    windp95 = era_y$select("wind10m")$reduce(ee$Reducer$percentile(list(95)))
  )
}

precip_img_for_year <- function(y) {
  chirps$filterDate(sprintf("%d-01-01", y), sprintf("%d-12-31", y))$sum()$rename("precip_mm")
}

lights_img_for_year <- function(y) {
  viirs_y <- viirs$filterDate(sprintf("%d-01-01", y), sprintf("%d-12-31", y))$select("avg_rad")
  y_dmsp  <- min(max(as.integer(y), 2000L), 2013L)
  dmsp_y  <- dmsp$filter(ee$Filter$eq("year", y_dmsp))$select("stable_lights")
  ee$Image(ee$Algorithms$If(
    viirs_y$size()$gt(0),
    viirs_y$mean()$rename("night_lights"),
    ee$Algorithms$If(
      dmsp_y$size()$gt(0),
      dmsp_y$mosaic()$toFloat()$rename("night_lights"),
      .na_img$rename("night_lights")
    )
  ))
}

# WorldPop at native (year bounded to 2000..2020)
wpop_native_for_year <- function(y) {
  y2 <- max(min(as.integer(y), 2020L), 2000L)
  wpop$filterDate(sprintf("%d-01-01", y2), sprintf("%d-12-31", y2))$mosaic()$rename("pop_native")
}

# Vessels per km2 (yearly)
vessels_img_for_year <- function(y) {
  if (!INCLUDE_VESSELS) return(.na_img$rename("vessels_km2"))
  gfw <- ee$ImageCollection(GFW_COLLECTION_ID)$
    filterDate(sprintf("%d-01-01", y), sprintf("%d-12-31", y))
  vh_time <- gfw$sum()
  vh_one  <- ee$Image(ee$Algorithms$If(
    vh_time$bandNames()$size()$gt(1),
    vh_time$reduce(ee$Reducer$sum()),
    vh_time
  ))
  px_km2  <- ee$Image$pixelArea()$divide(1e6)
  vh_one$divide(px_km2)$rename("vessels_km2")
}

# SAR (optional)
sar_img_for_year <- function(y) {
  if (!INCLUDE_SAR) return(.na_img$rename("sar_idx"))
  s1 <- ee$ImageCollection("COPERNICUS/S1_GRD")$
    filterDate(sprintf("%d-01-01", y), sprintf("%d-12-31", y))$
    filter(ee$Filter$listContains("transmitterReceiverPolarisation","VV"))$
    filter(ee$Filter$eq("instrumentMode","IW"))
  # toy proxy
  s1$select("VV")$mean()$rename("sar_idx")
}

# Flood mask (500 m)
flood_mask_500 <- {
  if (is.null(FLOOD_FC_ASSET) || !nzchar(FLOOD_FC_ASSET)) {
    fab <- ee$ImageCollection("projects/sat-io/open-datasets/FABDEM")$select("b1")$mosaic()
    low5 <- fab$lt(5)
    low5$And(near500)$selfMask()
  } else {
    ee$Image$paint(ee$FeatureCollection(FLOOD_FC_ASSET), 1)$selfMask()$reproject(PROJ_M500)
  }
}

# ----------------- ONE small row per (year, region, var) -----------------
# Returns FeatureCollection with columns: a0,a1,ac,yr,<var>
ee_fc_for_var_year_region <- function(var_key, y, adm1_code) {
  y  <- as.integer(y)
  reg <- get_region_feat(adm1_code)
  geom <- ee$Feature(reg)$geometry()
  
  # IDs
  a0  <- ee$Feature(reg)$get("adm0_name")
  a1  <- ee$Feature(reg)$get("adm1_name")
  ac  <- ee$Feature(reg)$get("adm1_code")
  
  # Common images ON DEMAND
  if (var_key %in% c("pop_total","pop_n500","crowd","crowd_n500","water_any_km2","water_any_share",
                     "water_perm_km2","water_perm_share","shoreline_km","shoreline_dens","flood_pop")) {
    pop_native <- wpop_native_for_year(y)
    built_m2   <- ghsl_built_m2_img_for_year(y)
  }
  
  feat_from_value <- function(val_name, ee_number) {
    ee$Feature(NULL, ee$Dictionary(list(
      a0 = a0, a1 = a1, ac = ac, yr = y,
      !!val_name := ee_number
    )))
  }
  
  out <- switch(
    var_key,
    
    # --- POPULATION TOTAL ---
    pop_total = {
      pop_sum <- clip_reduce_sum(pop_native, geom, SCALE_SUM_M)$get("pop_native")
      ee$FeatureCollection(list(feat_from_value("pop_total", pop_sum)))
    },
    
    # --- NEAR-WATER POP (≤ ~800 m) ---
    pop_n500 = {
      pop_n <- pop_native$updateMask(near500)
      pop_sum <- clip_reduce_sum(pop_n, geom, SCALE_500_M)$get("pop_native")
      ee$FeatureCollection(list(feat_from_value("pop_n500", pop_sum)))
    },
    
    # --- BUILT AREAS (km²) & CROWDING ---
    crowd = {
      built_km2 <- clip_reduce_sum(built_m2$rename("b"), geom, SCALE_500_M)$get("b")$divide(1e6)
      pop_sum   <- clip_reduce_sum(pop_native,            geom, SCALE_SUM_M)$get("pop_native")
      nan <- ee$Number(0)$divide(ee$Number(0))
      crowd <- ee$Algorithms$If(ee$Number(built_km2)$gt(0), ee$Number(pop_sum)$divide(ee$Number(built_km2)), nan)
      ee$FeatureCollection(list(feat_from_value("crowd", crowd)))
    },
    
    crowd_n500 = {
      built_n <- built_m2$updateMask(near500)$rename("b")
      pop_n   <- pop_native$updateMask(near500)
      b_km2   <- clip_reduce_sum(built_n, geom, SCALE_500_M)$get("b")$divide(1e6)
      p_sum   <- clip_reduce_sum(pop_n,   geom, SCALE_500_M)$get("pop_native")
      nan     <- ee$Number(0)$divide(ee$Number(0))
      c500    <- ee$Algorithms$If(ee$Number(b_km2)$gt(0), ee$Number(p_sum)$divide(ee$Number(b_km2)), nan)
      ee$FeatureCollection(list(feat_from_value("crowd_n500", c500)))
    },
    
    # --- WATER AREA & SHARES (km²) ---
    water_any_km2 = {
      area_km2 <- clip_reduce_sum(ee$Image$pixelArea()$updateMask(any_mask_500), geom, SCALE_500_M)$get("area") # will be NULL
      # robust: compute with a named band
      aimg <- ee$Image$pixelArea()$updateMask(any_mask_500)$rename("a")
      km2  <- clip_reduce_sum(aimg, geom, SCALE_500_M)$get("a")$divide(1e6)
      ee$FeatureCollection(list(feat_from_value("water_any_km2", km2)))
    },
    
    water_any_share = {
      aimg <- ee$Image$pixelArea()$updateMask(any_mask_500)$rename("a")
      w_km2 <- clip_reduce_sum(aimg, geom, SCALE_500_M)$get("a")$divide(1e6)
      reg_km2 <- region_area_km2(geom)
      share <- ee$Algorithms$If(ee$Number(reg_km2)$gt(0), ee$Number(w_km2)$divide(reg_km2), 0)
      ee$FeatureCollection(list(feat_from_value("water_any_share", share)))
    },
    
    water_perm_km2 = {
      aimg <- ee$Image$pixelArea()$updateMask(perm_mask_500)$rename("a")
      km2  <- clip_reduce_sum(aimg, geom, SCALE_500_M)$get("a")$divide(1e6)
      ee$FeatureCollection(list(feat_from_value("water_perm_km2", km2)))
    },
    
    water_perm_share = {
      aimg <- ee$Image$pixelArea()$updateMask(perm_mask_500)$rename("a")
      w_km2 <- clip_reduce_sum(aimg, geom, SCALE_500_M)$get("a")$divide(1e6)
      reg_km2 <- region_area_km2(geom)
      share <- ee$Algorithms$If(ee$Number(reg_km2)$gt(0), ee$Number(w_km2)$divide(reg_km2), 0)
      ee$FeatureCollection(list(feat_from_value("water_perm_share", share)))
    },
    
    # --- SHORELINE length & density ---
    shoreline_km = {
      len_km <- clip_reduce_sum(shoreline_len_m_img$rename("L"), geom, SCALE_500_M)$get("L")$divide(1000)
      ee$FeatureCollection(list(feat_from_value("shoreline_km", len_km)))
    },
    
    shoreline_dens = {
      len_km  <- clip_reduce_sum(shoreline_len_m_img$rename("L"), geom, SCALE_500_M)$get("L")$divide(1000)
      reg_km2 <- region_area_km2(geom)
      dens <- ee$Algorithms$If(ee$Number(reg_km2)$gt(0), ee$Number(len_km)$divide(reg_km2), 0)
      ee$FeatureCollection(list(feat_from_value("shoreline_dens", dens)))
    },
    
    # --- FLOOD POP (≤5 m + near water proxy) ---
    flood_pop = {
      pop_f <- pop_native$updateMask(flood_mask_500)
      val   <- clip_reduce_sum(pop_f, geom, SCALE_500_M)$get("pop_native")
      ee$FeatureCollection(list(feat_from_value("flood_pop", val)))
    },
    
    # --- CLIMATE / LIGHTS (means) ---
    tmean = {
      e <- era_bands_for_year(y)$tmean$rename("t")
      val <- clip_reduce_mean(e, geom, SCALE_MEAN_M)$get("t")
      ee$FeatureCollection(list(feat_from_value("tmean", val)))
    },
    hot30 = {
      e <- era_bands_for_year(y)$hot30$rename("h")
      val <- clip_reduce_mean(e, geom, SCALE_MEAN_M)$get("h")
      ee$FeatureCollection(list(feat_from_value("hot30", val)))
    },
    wind_p95 = {
      e <- era_bands_for_year(y)$windp95$rename("w")
      val <- clip_reduce_mean(e, geom, SCALE_MEAN_M)$get("w")
      ee$FeatureCollection(list(feat_from_value("wind_p95", val)))
    },
    precip = {
      p <- precip_img_for_year(y)$rename("p")
      val <- clip_reduce_mean(p, geom, SCALE_MEAN_M)$get("p")
      ee$FeatureCollection(list(feat_from_value("prcp", val)))
    },
    lights = {
      n <- lights_img_for_year(y)$rename("nl")
      val <- clip_reduce_mean(n, geom, SCALE_MEAN_M)$get("nl")
      ee$FeatureCollection(list(feat_from_value("nl", val)))
    },
    
    # --- RWI (time-invariant) ---
    wealth = {
      # time-invariant; we still write a row per year
      val <- clip_reduce_mean(wealth_img$rename("rwi"), geom, SCALE_MEAN_M)$get("rwi")
      ee$FeatureCollection(list(feat_from_value("rwi", val)))
    },
    wealth_n500 = {
      val <- clip_reduce_mean(wealth_img$updateMask(near500)$rename("rwi"), geom, SCALE_MEAN_M)$get("rwi")
      ee$FeatureCollection(list(feat_from_value("rwi_n500", val)))
    },
    
    # --- VESSELS / SAR (means) ---
    vessels = {
      v <- vessels_img_for_year(y)$rename("v")
      val <- clip_reduce_mean(v, geom, SCALE_MEAN_M)$get("v")
      ee$FeatureCollection(list(feat_from_value("vess_km2", val)))
    },
    sar_ship = {
      s <- sar_img_for_year(y)$rename("s")
      val <- clip_reduce_mean(s, geom, SCALE_MEAN_M)$get("s")
      ee$FeatureCollection(list(feat_from_value("sar_ship", val)))
    },
    
    # default (should not happen)
    { stop("Unknown var_key: ", var_key) }
  )
  
  # Strip geometry for tiny CSVs
  out$map(function(f) ee$Feature(NULL, ee$Feature(f)$toDictionary()))
}

# Vars to run (NO 100 m, NO U5)
VAR_KEYS <- c(
  "pop_total","pop_n500",
  "crowd","crowd_n500",
  "water_any_km2","water_any_share","water_perm_km2","water_perm_share",
  "shoreline_km","shoreline_dens",
  "flood_pop",
  "tmean","hot30","wind_p95","precip","lights",
  "wealth","wealth_n500",
  "vessels","sar_ship"
)


#########################
# 4) EE → Drive — ONE var × ONE region × ONE year (single folder, unique names)
#########################

suppressPackageStartupMessages({
  library(googledrive); library(dplyr); library(stringr); library(reticulate)
})

# --- Drive auth + ensure single folder (no duplicates) ---
drive_user_email  <- "ryan_essex@hotmail.com"
options(gargle_oauth_email = drive_user_email, gargle_oauth_cache = TRUE)
googledrive::drive_auth(email = drive_user_email)

drive_folder_name <- "ee_drowning_exports"

ensure_single_drive_folder <- function(name = drive_folder_name) {
  drs <- suppressMessages(googledrive::drive_get(name))
  if (nrow(drs) == 0) {
    drs <- googledrive::drive_mkdir(name)
    Sys.sleep(1)
  }
  drs <- suppressMessages(googledrive::drive_get(name))
  if (nrow(drs) > 1) {
    stop(sprintf("Multiple Drive folders named '%s' exist (%d). Please dedupe.", name, nrow(drs)))
  }
  drs
}
drive_folder_dribble <- ensure_single_drive_folder(drive_folder_name)

# --- Python shim: unique suffix + light retry (request_id collisions) ---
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
.py_export_table_to_drive <- reticulate::py_eval("_export_table_to_drive")

# --- Poller (optional) ---
reticulate::py_run_string("import ee")
reticulate::py_run_string(
  "def _ee_task_state(t):
    try:
        st = ee.data.getTaskStatus(t.id)[0]
        return {'state': str(st.get('state','UNKNOWN')),
                'description': str(st.get('description','')),
                'id': str(st.get('id',''))}
    except Exception:
        return {'state':'UNKNOWN','description':'','id':''}
")
.ee_state_fn <- reticulate::py_eval("_ee_task_state")
ee_wait_task <- function(task, poll_sec = 10) {
  repeat {
    st <- try(.ee_state_fn(task), silent = TRUE)
    if (inherits(st, "try-error") || is.null(st)) { Sys.sleep(poll_sec); next }
    cat(format(Sys.time()), " ", st$description, " → ", st$state, "\n", sep = "")
    if (st$state %in% c("COMPLETED","FAILED","CANCELLED")) return(invisible(st))
    Sys.sleep(poll_sec)
  }
}

# --- Export helpers ---
ee_export_one <- function(y, adm1_code, var_key,
                          folder = drive_folder_name,
                          prefix_base = "drown") {
  fc <- ee_fc_for_var_year_region(var_key, y, adm1_code)
  # pick the 1 metric column name
  cols <- reticulate::py_to_r(ee$Feature(fc$first())$propertyNames()$getInfo())
  metric_col <- setdiff(cols, c("a0","a1","ac","yr"))
  selectors  <- c("a0","a1","ac","yr", metric_col)
  pfx  <- sprintf("%s_%s_%s_%d", prefix_base, var_key, adm1_code, as.integer(y))
  desc <- sprintf("export_%s_%s_%d", var_key, adm1_code, as.integer(y))
  .py_export_table_to_drive(fc, desc, folder, pfx, selectors = reticulate::r_to_py(selectors))
}

# Get ADM1 codes once (strings)
get_adm1_codes <- local({
  codes <- as.character(reticulate::py_to_r(regions_fc$aggregate_array("adm1_code")$getInfo()))
  function() unique(codes)
})

# --- Launchers ---
launch_var_all_regions_years <- function(years, var_key,
                                         poll_each = FALSE, pause_sec = 0.2) {
  yrs   <- sort(unique(as.integer(years)))
  codes <- get_adm1_codes()
  tasks <- list()
  message("Launching: var=", var_key, " for ", length(codes), " regions × ", length(yrs), " years")
  for (yy in yrs) {
    for (ac in codes) {
      t <- ee_export_one(yy, ac, var_key)
      tasks <- c(tasks, list(t))
      if (poll_each) ee_wait_task(t)
      if (pause_sec > 0) Sys.sleep(pause_sec)
    }
  }
  invisible(tasks)
}

launch_all_vars_all_regions_years <- function(years,
                                              var_keys = VAR_KEYS,
                                              poll_each = FALSE,
                                              pause_between_vars_sec = 1,
                                              pause_each_task_sec = 0.2) {
  all_tasks <- list()
  for (vk in var_keys) {
    message("=== Variable: ", vk, " ===")
    ts <- launch_var_all_regions_years(
      years, var_key = vk, poll_each = poll_each, pause_sec = pause_each_task_sec
    )
    all_tasks <- c(all_tasks, ts)
    if (pause_between_vars_sec > 0) Sys.sleep(pause_between_vars_sec)
  }
  invisible(all_tasks)
}


############################################################
## QC RUNNER — one ADM1 × one year × all variables
## - raw region geometry for reduceRegion
## - EPSG:3857 buffer AOI for clip/filterBounds
## - WorldPop @ 100 m; GHSL built_surface = m² per native cell (100 m in multi-epoch series)
## - Ships hardened to return zeros when empty; adds gfw_eval_failed flag
## - Means computed at dataset-native-ish scales (no coarse coarsen)
############################################################

stopifnot(exists("ee"), exists("regions_fc"))
suppressPackageStartupMessages({ library(dplyr); library(tibble) })

# ---------------- constants / projections ----------------
WATER_THRESH <- 10L
PROJ_M500    <- ee$Projection("EPSG:3857")$atScale(500L)      # for near-water distance
PROJ_M1000   <- ee$Projection("EPSG:3857")$atScale(1000L)
PROJ_M10000  <- ee$Projection("EPSG:3857")$atScale(10000L)    # ships / ERA typical
PROJ_M5000   <- ee$Projection("EPSG:3857")$atScale(5000L)     # shoreline area (optional)

# ---------------- helpers ----------------
.ee_num <- function(x) {
  val <- tryCatch(reticulate::py_to_r(ee$Number(x)$getInfo()), error = function(e) NA_real_)
  if (is.null(val) || length(val) == 0) return(NA_real_)
  suppressWarnings(as.numeric(val))
}
region_geom <- function(adm1_code) {
  ee$Feature(regions_fc$filter(ee$Filter$eq("adm1_code", adm1_code))$first())$geometry()
}
region_aoi <- function(adm1_code, buffer_m = 50000L) {
  g_raw <- region_geom(adm1_code)
  g_raw$transform("EPSG:3857", 1)$buffer(as.integer(buffer_m))$transform("EPSG:4326", 1)
}
pick_one_adm1 <- function() {
  v <- as.character(reticulate::py_to_r(regions_fc$aggregate_array("adm1_code")$getInfo()))
  if (!length(v)) stop("No ADM1 codes in regions_fc"); v[1]
}

# ---------------- datasets ----------------
gsw    <- ee$Image("JRC/GSW1_4/GlobalSurfaceWater")
occ    <- gsw$select("occurrence")   # 0..100, native (~30 m)
sea    <- gsw$select("seasonality")  # 0..12
wpop   <- ee$ImageCollection("WorldPop/GP/100m/pop") # native ~100 m
era5   <- ee$ImageCollection("ECMWF/ERA5_LAND/HOURLY")  # native ~9 km
chirps <- ee$ImageCollection("UCSB-CHG/CHIRPS/DAILY")   # native ~5 km
viirs  <- ee$ImageCollection("NOAA/VIIRS/DNB/MONTHLY_V1/VCMSLCFG") # ~500 m
dmsp   <- ee$ImageCollection("NOAA/DMSP-OLS/NIGHTTIME_LIGHTS")

GFW_COLLECTION_ID <- "GFW/GFF/V1/vessel_hours"
INCLUDE_VESSELS   <- TRUE
INCLUDE_SAR       <- FALSE

# ---------------- year-specific builders ----------------
.snap_to_ghsl5 <- function(y) max(min(round(as.integer(y)/5)*5, 2030L), 1975L)

# WorldPop @ native 100 m (no reproject), clip only
pop_native_for_year <- function(y, aoi) {
  y <- as.integer(y); y_pop <- min(max(y, 2000L), 2020L)
  wpop$filterDate(sprintf("%d-01-01", y_pop), sprintf("%d-12-31", y_pop))$
    mosaic()$toFloat()$clip(aoi)$rename("pop_nat")
}

# GHSL built_surface (m² per native 100 m cell for the multi-epoch series)
ghsl_m2_for_year <- function(y, aoi) {
  y5 <- .snap_to_ghsl5(y)
  ee$Image(sprintf("JRC/GHSL/P2023A/GHS_BUILT_S/%d", y5))$
    select("built_surface")$toFloat()$clip(aoi)  # m² per native px
}

# ERA5 LAND: build bands, keep native-ish (no coarse coarsen)
era_bands_for_year <- function(y) {
  era_y <- era5$
    filterDate(sprintf("%d-01-01", y), sprintf("%d-12-31", y))$
    filter(ee$Filter$calendarRange(12L, 12L, "hour"))$
    select(c("temperature_2m","u_component_of_wind_10m","v_component_of_wind_10m"))$
    map(function(img){
      t <- img$select("temperature_2m")$subtract(273.15)$rename("t_mean_c")
      w <- img$select("u_component_of_wind_10m")$
        hypot(img$select("v_component_of_wind_10m"))$rename("wind10m")
      t$addBands(w)
    })
  tmean  <- era_y$select("t_mean_c")$mean()                            # °C
  hot30  <- era_y$select("t_mean_c")$map(function(i) i$gte(30))$sum()$
    toFloat()$rename("hot_days_ge30")
  wind95 <- era_y$select("wind10m")$reduce(ee$Reducer$percentile(list(95)))$
    toFloat()$rename("wind10m_p95")
  tmean$addBands(hot30)$addBands(wind95)
}

# Precip: CHIRPS yearly total (mm), native-ish
precip_for_year <- function(y) {
  chirps$filterDate(sprintf("%d-01-01", y), sprintf("%d-12-31", y))$
    sum()$toFloat()$rename("prcp")
}

# Night lights: prefer VIIRS, else DMSP
nl_image_for_year <- function(y) {
  viirs_y <- viirs$filterDate(sprintf("%d-01-01", y), sprintf("%d-12-31", y))$select("avg_rad")
  nl_viirs <- viirs_y$mean()$toFloat()$rename("nl")
  y_dmsp   <- min(max(as.integer(y), 2000L), 2013L)
  dmsp_y   <- dmsp$filter(ee$Filter$eq("year", y_dmsp))$select("stable_lights")
  nl_dmsp  <- dmsp_y$mosaic()$toFloat()$rename("nl")
  ee$Image(ee$Algorithms$If(
    viirs_y$size()$gt(0), nl_viirs,
    ee$Algorithms$If(dmsp_y$size()$gt(0), nl_dmsp, ee$Image$constant(0)$rename("nl"))
  ))
}

# Ships: hardened to return zeros when collection empty or evaluation blocked; adds gfw_eval_failed band
# Ships: hardened to return zeros; FIXED the size==0 branch band rename bug
vessels_img_for_year <- function(y, aoi) {
  proj <- PROJ_M10000
  
  # helper to build 3 zero bands + flag
  zero_triplet <- function() {
    ee$Image$constant(list(0, 0, 0))$toFloat()$
      rename(c("vess_km2","gfw_imgs","vhours_sum"))$reproject(proj)
  }
  flag_img <- function(v) ee$Image$constant(v)$toFloat()$rename("gfw_eval_failed")$reproject(proj)
  
  if (!INCLUDE_VESSELS) {
    return(zero_triplet()$addBands(flag_img(0)))
  }
  
  gfw <- ee$ImageCollection(GFW_COLLECTION_ID)$
    filterDate(sprintf("%d-01-01", y), sprintf("%d-12-31", y))$
    filterBounds(aoi)
  
  # Robust client-side size/evaluation check
  gfw_n <- suppressWarnings(tryCatch(
    reticulate::py_to_r(gfw$size()$getInfo()), error = function(e) NA_integer_
  ))
  
  if (is.na(gfw_n)) {
    # Evaluation failed (e.g., permissions/TOU) → zeros with flag = 1
    return(zero_triplet()$addBands(flag_img(1)))
  }
  if (gfw_n == 0) {
    # Truly empty over AOI → zeros with flag = 0
    return(zero_triplet()$addBands(flag_img(0)))
  }
  
  # Aggregate when images exist
  vh   <- gfw$sum()$unmask(0)$reproject(proj)     # vessel_hours (possibly multi-band)
  vh1  <- ee$Image(ee$Algorithms$If(
    vh$bandNames()$size()$gt(1),
    vh$reduce(ee$Reducer$sum())$rename("vhours"),
    vh$rename("vhours")))$reproject(proj)
  pxk2 <- ee$Image$pixelArea()$divide(1e6)$reproject(proj)   # km²
  vess <- vh1$divide(pxk2)$rename("vess_km2")$unmask(0)$reproject(proj)
  imgs <- ee$Image$constant(gfw_n)$toFloat()$rename("gfw_imgs")$reproject(proj)
  
  vess$addBands(imgs)$addBands(vh1$rename("vhours_sum"))$
    addBands(flag_img(0))$unmask(0)$reproject(proj)
}

sar_ship_idx_for_year <- function(y, aoi) {
  if (!INCLUDE_SAR) return(ee$Image$constant(0)$rename("sar_ship")$reproject(PROJ_M10000))
  # TODO: add SAR signal when available; keep reprojected to meters
}

# Wealth (RWI) — time-invariant; default to NA (masked) unless asset provided
RWI_IMAGE_ASSET <- NULL
wealth_img_base <- if (is.null(RWI_IMAGE_ASSET) || !nzchar(RWI_IMAGE_ASSET)) {
  ee$Image$constant(0)$updateMask(ee$Image$constant(0))$rename("wealth")
} else {
  ee$Image(RWI_IMAGE_ASSET)$toFloat()$rename("wealth")
}

# ---------------- shoreline-based coastal picker ----------------
pick_coastal_adm1 <- function(threshold_km = 10) {
  codes <- as.character(reticulate::py_to_r(regions_fc$aggregate_array("adm1_code")$getInfo()))
  water_mask <- occ$gt(WATER_THRESH)$selfMask()
  shoreline_km_img <- ee$Algorithms$CannyEdgeDetector(
    water_mask$toUint8(), 0.7, 1
  )$focal_max(1)$gt(0)$
    multiply(ee$Image$pixelArea()$sqrt())$
    divide(1000)$rename("shoreline_km")
  best_code <- codes[1]; best_val <- -Inf
  for (ac in codes) {
    geom <- region_geom(ac)
    val <- .ee_num(shoreline_km_img$reduceRegion(
      ee$Reducer$sum(), geom, scale = 30L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4
    )$get("shoreline_km"))
    if (!is.na(val) && val > threshold_km) return(ac)
    if (!is.na(val) && val > best_val) { best_val <- val; best_code <- ac }
  }
  best_code
}

# ---------------- main QC function ----------------
# ---------------- main QC function (fixed SAR handling) ----------------
run_qc_one_region_all_vars <- function(y = 2021L, adm1_code = pick_one_adm1()) {
  
  # identities
  f0 <- ee$Feature(regions_fc$filter(ee$Filter$eq("adm1_code", adm1_code))$first())
  a0 <- reticulate::py_to_r(f0$get("adm0_name")$getInfo())
  a1 <- reticulate::py_to_r(f0$get("adm1_name")$getInfo())
  
  geom <- region_geom(adm1_code)
  aoi  <- region_aoi(adm1_code, buffer_m = 50000L)
  
  # near-water mask built in meters (TRUE 500 m buffer)
  any_m <- occ$gt(WATER_THRESH)$reproject(PROJ_M500)  # water occurrence binary in meters
  dist_m <- any_m$distance(ee$Kernel$euclidean(1))
  m500   <- dist_m$lte(500L)
  
  # population (100 m native) and built (GHSL m² native)
  pop_nat <- pop_native_for_year(y, aoi)           # band: pop_nat
  ghsl_m2 <- ghsl_m2_for_year(y, aoi)              # band: built_surface (m²)
  scale_ghsl <- as.integer(round(reticulate::py_to_r(
    ghsl_m2$projection()$nominalScale()$getInfo()
  )))
  
  # near-water images
  pop_n500_i    <- pop_nat$updateMask(m500)$rename("pop_n500")
  built_n500_m2 <- ghsl_m2$updateMask(m500)$rename("built_m2_n500")
  
  # ===== sums =====
  # area (precise): sum pixelArea (km²) at 100 m
  area_km2 <- .ee_num(ee$Image$pixelArea()$divide(1e6)$reduceRegion(
    ee$Reducer$sum(), geom, scale = 100L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4
  )$get("area"))
  
  # population totals at 100 m
  pop_total <- .ee_num(pop_nat$unmask(0)$reduceRegion(
    ee$Reducer$sum(), geom, scale = 100L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4
  )$get("pop_nat"))
  pop_n500 <- .ee_num(pop_n500_i$unmask(0)$reduceRegion(
    ee$Reducer$sum(), geom, scale = 100L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4
  )$get("pop_n500"))
  
  # built totals: sum m² at GHSL's native scale, then to km²
  built_m2 <- .ee_num(ghsl_m2$unmask(0)$reduceRegion(
    ee$Reducer$sum(), geom, scale = scale_ghsl, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4
  )$get("built_surface"))
  built_km2 <- if (is.na(built_m2)) NA_real_ else built_m2 / 1e6
  
  built_n500_m2_sum <- .ee_num(built_n500_m2$unmask(0)$reduceRegion(
    ee$Reducer$sum(), geom, scale = scale_ghsl, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4
  )$get("built_m2_n500"))
  built_n500 <- if (is.na(built_n500_m2_sum)) NA_real_ else built_n500_m2_sum / 1e6
  
  # water area (native ~30 m) & shoreline length (native)
  water_any_km2_img  <- occ$gt(WATER_THRESH)$selfMask()$
    multiply(ee$Image$pixelArea()$divide(1e6))$rename("water_any_km2")
  water_perm_km2_img <- sea$eq(12)$selfMask()$
    multiply(ee$Image$pixelArea()$divide(1e6))$rename("water_perm_km2")
  shoreline_km_img <- ee$Algorithms$CannyEdgeDetector(
    occ$gt(WATER_THRESH)$selfMask()$toUint8(), 0.7, 1
  )$focal_max(1)$gt(0)$
    multiply(ee$Image$pixelArea()$sqrt())$
    divide(1000)$rename("shoreline_km")
  
  wat_any <- .ee_num(water_any_km2_img$reduceRegion(
    ee$Reducer$sum(), geom, scale = 30L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4
  )$get("water_any_km2"))
  wat_perm <- .ee_num(water_perm_km2_img$reduceRegion(
    ee$Reducer$sum(), geom, scale = 30L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4
  )$get("water_perm_km2"))
  shore_km <- .ee_num(shoreline_km_img$reduceRegion(
    ee$Reducer$sum(), geom, scale = 30L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4
  )$get("shoreline_km"))
  
  # flood-exposed pop: FABDEM <5 m & within 500 m of water (pop @ 100 m)
  fab <- ee$ImageCollection("projects/sat-io/open-datasets/FABDEM")$select("b1")$mosaic()$clip(aoi)
  flood_mask <- fab$lt(5)$And(dist_m$lte(500))$selfMask()
  pop_flood <- .ee_num(pop_nat$updateMask(flood_mask)$unmask(0)$reduceRegion(
    ee$Reducer$sum(), geom, scale = 100L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4
  )$get("pop_nat"))
  
  # ===== means (dataset-native scales) =====
  era_img  <- era_bands_for_year(y)
  prcp_img <- precip_for_year(y)
  nl_img   <- nl_image_for_year(y)
  ship_img <- vessels_img_for_year(y, aoi)         # reprojected to meters (10 km)
  rwi_n500_img <- wealth_img_base$updateMask(m500) # NA by default unless asset
  
  # SAR: default to 0 unless INCLUDE_SAR
  sar_ship <- 0
  if (isTRUE(INCLUDE_SAR)) {
    sar_img  <- sar_ship_idx_for_year(y, aoi)
    sar_ship <- .ee_num(sar_img$reduceRegion(
      ee$Reducer$mean(), geom, scale = 10000L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4
    )$get("sar_ship"))
    if (is.na(sar_ship)) sar_ship <- 0
  }
  
  tmean    <- .ee_num(era_img$reduceRegion(ee$Reducer$mean(), geom, scale = 10000L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4)$get("t_mean_c"))
  hot30    <- .ee_num(era_img$reduceRegion(ee$Reducer$mean(), geom, scale = 10000L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4)$get("hot_days_ge30"))
  wind_p95 <- .ee_num(era_img$reduceRegion(ee$Reducer$mean(), geom, scale = 10000L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4)$get("wind10m_p95"))
  prcp     <- .ee_num(prcp_img$reduceRegion(ee$Reducer$mean(), geom, scale = 5000L,  maxPixels = 1e13, bestEffort = TRUE, tileScale = 4)$get("prcp"))
  nl       <- .ee_num(nl_img$reduceRegion(ee$Reducer$mean(),  geom, scale = 500L,   maxPixels = 1e13, bestEffort = TRUE, tileScale = 4)$get("nl"))
  rwi_n500 <- .ee_num(rwi_n500_img$reduceRegion(ee$Reducer$mean(), geom, scale = 10000L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4)$get("wealth"))
  
  vess_km2 <- .ee_num(ship_img$select("vess_km2")$reduceRegion(
    ee$Reducer$mean(), geom, scale = 10000L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4
  )$get("vess_km2"))
  gfw_imgs <- .ee_num(ship_img$select("gfw_imgs")$reduceRegion(
    ee$Reducer$mean(), geom, scale = 10000L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4
  )$get("gfw_imgs"))
  vhours_sum <- .ee_num(ship_img$select("vhours_sum")$reduceRegion(
    ee$Reducer$sum(),  geom, scale = 10000L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4
  )$get("vhours_sum"))
  gfw_eval_failed <- .ee_num(ship_img$select("gfw_eval_failed")$reduceRegion(
    ee$Reducer$mean(), geom, scale = 10000L, maxPixels = 1e13, bestEffort = TRUE, tileScale = 4
  )$get("gfw_eval_failed"))
  
  # derived client-side
  water_any_share  <- if (!is.na(area_km2) && area_km2 > 0) wat_any / area_km2 else NA_real_
  water_perm_share <- if (!is.na(area_km2) && area_km2 > 0) wat_perm / area_km2 else NA_real_
  shore_dens       <- if (!is.na(area_km2) && area_km2 > 0) shore_km / area_km2 else NA_real_
  crowd            <- if (!is.na(built_km2) && built_km2 > 0) pop_total / built_km2 else NA_real_
  crowd_n500       <- if (!is.na(built_n500) && built_n500 > 0) pop_n500 / built_n500 else NA_real_
  
  # Coerce ships to 0 when there were no images over AOI
  if (!is.na(gfw_imgs) && gfw_imgs == 0) {
    vess_km2   <- 0
    vhours_sum <- 0
  }
  
  out <- tibble(
    a0 = a0, a1 = a1, ac = adm1_code, yr = as.integer(y),
    pop_total = pop_total, built_km2 = built_km2,
    water_any_km2 = wat_any, water_perm_km2 = wat_perm,
    water_any_share = water_any_share, water_perm_share = water_perm_share,
    shoreline_km = shore_km, shore_dens = shore_dens,
    pop_flood = pop_flood,
    pop_n500 = pop_n500, crowd = crowd, crowd_n500 = crowd_n500, rwi_n500 = rwi_n500,
    tmean = tmean, hot30 = hot30, wind_p95 = wind_p95, prcp = prcp, nl = nl,
    vess_km2 = vess_km2, sar_ship = sar_ship,
    gfw_imgs = gfw_imgs, vhours_sum = vhours_sum, gfw_eval_failed = gfw_eval_failed
  )
  print(out)
  invisible(out)
}


# ---------------- convenience: pick Addis + 3 others (incl. coastal) ----------------
pick_four_adm1 <- function(addis_code = "1227", coastal_threshold_km = 10) {
  codes <- as.character(reticulate::py_to_r(regions_fc$aggregate_array("adm1_code")$getInfo()))
  codes <- unique(codes)
  out <- character(0)
  if (addis_code %in% codes) out <- c(out, addis_code)
  coast <- pick_coastal_adm1(threshold_km = coastal_threshold_km)
  out <- unique(c(out, coast))
  fill <- setdiff(codes, out)
  out <- c(out, head(fill, 4 - length(out)))
  unique(out)[1:min(4, length(unique(out)))]
}

# ---------------- RUN: Addis + 3 others (2021) ----------------
adm1_list <- pick_four_adm1(addis_code = "1227", coastal_threshold_km = 25)
cat("ADM1s chosen:", paste(adm1_list, collapse = ", "), "\n")

qc_rows <- lapply(adm1_list, function(ac) run_qc_one_region_all_vars(y = 2021L, adm1_code = ac))
options(tibble.print_max = Inf, tibble.width = Inf)
qc_rows





























































































#########################
# 3) EE features (builders) — PROJECTION-SAFE (no 100 m)
#########################

# Ensure required R packages are available, then load quietly
pkgs <- c("dplyr","tidyr","purrr","stringr","readr","glmnet","googledrive")
to_install <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(to_install)) install.packages(to_install)

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr)
  library(stringr); library(readr); library(glmnet)
})


stopifnot(exists("gbd_sub"), exists("regions_fc"))
stopifnot(nrow(gbd_sub) > 0)

years <- sort(unique(gbd_sub$year))

# ----------------- OPTIONAL external/community assets (set if available) -----------------
RWI_IMAGE_ASSET    <- NULL   # e.g., "projects/your-proj/assets/rwi_2p4km_global"
FLOOD_FC_ASSET     <- NULL   # e.g., "projects/your-proj/assets/global_flood_polys"
CHILD_U5_SHARE_IMG <- NULL   # e.g., "projects/your-proj/assets/worldpop_child_share_u5" (0..1)

# Heavy bands: vessels ON, SAR OFF
INCLUDE_VESSELS <- TRUE
INCLUDE_SAR     <- FALSE
GFW_COLLECTION_ID <- "GFW/GFF/V1/vessel_hours"

# ----------------- global knobs (COARSER) -----------------
MAXPIX <- 1e13
BUILD_SUM_SCALE  <- 5000L     # sums at ~5 km
BUILD_MEAN_SCALE <- 50000L    # means at ~50 km
ERA_DAILY_HOUR   <- 12L
WATER_THRESH     <- 10

# ----------------- projections (NO 100 m ANYWHERE) -----------------
PROJ_SUM   <- ee$Projection("EPSG:4326")$atScale(BUILD_SUM_SCALE)   # ~5 km
PROJ_MEAN  <- ee$Projection("EPSG:4326")$atScale(BUILD_MEAN_SCALE)  # ~50 km
PROJ_M500  <- ee$Projection("EPSG:3857")$atScale(500)               # ~500 m

# ----------------- helpers -----------------
coarsen_mean <- function(img, proj) {
  img$setDefaultProjection(proj)$reduceResolution(
    reducer    = ee$Reducer$mean(),
    bestEffort = TRUE,
    maxPixels  = 65535
  )$reproject(proj)
}
coarsen_sum <- function(img, proj) {
  img$setDefaultProjection(proj)$reduceResolution(
    reducer    = ee$Reducer$sum(),
    bestEffort = TRUE,
    maxPixels  = 65535
  )$reproject(proj)
}

# ----------------- simplify regions + AOI -----------------
regions_fc_simpl <- regions_fc$map(function(f) {
  f <- ee$Feature(f)
  f$setGeometry(f$geometry()$simplify(50000))  # heavier simplification
})
AOI_GEOM     <- ee$FeatureCollection(regions_fc)$geometry()
AOI_BUFFER_M <- 5000L
AOI_EXPANDED <- AOI_GEOM$buffer(AOI_BUFFER_M)

# ----------------- datasets -----------------
gsw    <- ee$Image("JRC/GSW1_4/GlobalSurfaceWater")
occ    <- gsw$select("occurrence")
sea    <- gsw$select("seasonality")
chirps <- ee$ImageCollection("UCSB-CHG/CHIRPS/DAILY")
era5   <- ee$ImageCollection("ECMWF/ERA5_LAND/HOURLY")
viirs  <- ee$ImageCollection("NOAA/VIIRS/DNB/MONTHLY_V1/VCMSLCFG")
dmsp   <- ee$ImageCollection("NOAA/DMSP-OLS/NIGHTTIME_LIGHTS")
wpop   <- ee$ImageCollection("WorldPop/GP/100m/pop")

# ----------------- water masks (coarse + 500 m) -----------------
occ_coarse <- coarsen_mean(occ, PROJ_SUM)        # ~5 km occurrence
water_any_coarse  <- occ_coarse$gt(WATER_THRESH)
water_perm_coarse <- coarsen_mean(sea, PROJ_SUM)$eq(12)

pxlen_m_coarse <- ee$Image$pixelArea()$sqrt()$reproject(PROJ_SUM)$setDefaultProjection(PROJ_SUM)
canny_coarse <- ee$Algorithms$CannyEdgeDetector(water_any_coarse$selfMask()$toUint8(), threshold = 0.7, sigma = 1)
edge_coarse  <- canny_coarse$focal_max(1)
shore_m_coarse <- edge_coarse$gt(0)$multiply(pxlen_m_coarse)  # meters

# IMPORTANT: clip before any reprojection; keep at 500 m
occ_500 <- coarsen_mean(occ, PROJ_M500)$clip(AOI_EXPANDED)$reproject(PROJ_M500)
sea_500 <- coarsen_mean(sea, PROJ_M500)$clip(AOI_EXPANDED)$reproject(PROJ_M500)
any_mask_500  <- occ_500$gt(WATER_THRESH)$rename("any_water_500m")
perm_mask_500 <- sea_500$eq(12)$rename("perm_water_500m")

# ----------------- base area (km²) at 5 km -----------------
area_km2_sumscale <- ee$Image$pixelArea()$divide(1e6)$reproject(PROJ_SUM)$setDefaultProjection(PROJ_SUM)

# ----------------- ERA5: t_mean, hot_days, wind p95 (50 km) -----------------
era_bands_for_year <- function(y) {
  era_y <- era5$filterDate(sprintf("%d-01-01", y), sprintf("%d-12-31", y))$
    filter(ee$Filter$calendarRange(ERA_DAILY_HOUR, ERA_DAILY_HOUR, "hour"))$
    select("temperature_2m","u_component_of_wind_10m","v_component_of_wind_10m")$
    map(function(img){
      t <- img$select("temperature_2m")$subtract(273.15)$rename("t2m")
      s <- img$select("u_component_of_wind_10m")$hypot(img$select("v_component_of_wind_10m"))$rename("wind10m")
      t$addBands(s)
    })
  t_mean   <- coarsen_mean(era_y$select("t2m")$mean()$rename("t_mean_c"), PROJ_MEAN)
  hotdays  <- coarsen_mean(era_y$select("t2m")$map(function(i) i$gte(30))$sum()$rename("hot_days_ge30"), PROJ_MEAN)
  wind_p95 <- coarsen_mean(era_y$select("wind10m")$reduce(ee$Reducer$percentile(list(95)))$rename("wind10m_p95"), PROJ_MEAN)
  t_mean$addBands(hotdays)$addBands(wind_p95)
}

# ----------------- precipitation (50 km) -----------------
precip_for_year <- function(y) {
  prc <- chirps$filterDate(sprintf("%d-01-01", y), sprintf("%d-12-31", y))$sum()$rename("precip_mm")
  coarsen_mean(prc, PROJ_MEAN)
}

# ----------------- night lights (50 km) -----------------
nl_image_for_year <- function(y) {
  viirs_y <- viirs$filterDate(sprintf("%d-01-01", y), sprintf("%d-12-31", y))$select("avg_rad")
  nl_viirs  <- coarsen_mean(viirs_y$mean()$rename("night_lights"), PROJ_MEAN)
  y_dmsp <- min(max(y, 2000), 2013)
  dmsp_y <- dmsp$filter(ee$Filter$eq("year", y_dmsp))$select("stable_lights")
  nl_dmsp  <- coarsen_mean(dmsp_y$mosaic()$toFloat()$rename("night_lights"), PROJ_MEAN)
  ee$Image(ee$Algorithms$If(viirs_y$size()$gt(0), nl_viirs,
                            ee$Algorithms$If(dmsp_y$size()$gt(0), nl_dmsp,
                                             ee$Image$constant(0)$rename("night_lights")$reproject(PROJ_MEAN))))
}

# ----------------- population (WorldPop counts) at 5 km -----------------
pop_sum_for_year <- function(y) {
  y_pop <- min(max(y, 2000), 2020)
  pop   <- wpop$filterDate(sprintf("%d-01-01", y_pop), sprintf("%d-12-31", y_pop))$mosaic()
  coarsen_sum(pop$rename("pop_total"), PROJ_SUM)
}

# ----------------- wealth (RWI) -----------------
.na_img <- ee$Image$constant(0)$updateMask(ee$Image$constant(0))  # all-NA fallback
wealth_img <- if (is.null(RWI_IMAGE_ASSET) || !nzchar(RWI_IMAGE_ASSET)) {
  .na_img$rename("wealth")$reproject(PROJ_MEAN)
} else {
  ee$Image(RWI_IMAGE_ASSET)$rename("wealth")$toFloat()$reproject(PROJ_MEAN)
}

# ----------------- GHSL built-up (P2023A) -----------------
.snap_to_ghsl5 <- function(y) {
  y5 <- round(as.integer(y) / 5) * 5
  max(min(y5, 2030L), 1975L)
}
built_km2_sum_for_year <- function(y) {
  y5 <- .snap_to_ghsl5(y)
  ee$Image(sprintf("JRC/GHSL/P2023A/GHS_BUILT_S/%d", y5))$
    select("built_surface")$divide(1e6)$rename("built_km2") |>
    coarsen_sum(PROJ_SUM)
}
built_km2_500m_for_year <- function(y) {
  y5 <- .snap_to_ghsl5(y)
  ee$Image(sprintf("JRC/GHSL/P2023A/GHS_BUILT_S/%d", y5))$
    select("built_surface")$divide(1e6)$rename("built_km2_500m")$
    clip(AOI_EXPANDED)$reproject(PROJ_M500)
}

# ----------------- vessels (ENABLED, 50 km) -----------------
# Ships: hardened to return zeros; FIXED the size==0 branch band rename bug
vessels_img_for_year <- function(y, aoi) {
  proj <- PROJ_M10000
  
  # helper to build 3 zero bands + flag
  zero_triplet <- function() {
    ee$Image$constant(list(0, 0, 0))$toFloat()$
      rename(c("vess_km2","gfw_imgs","vhours_sum"))$reproject(proj)
  }
  flag_img <- function(v) ee$Image$constant(v)$toFloat()$rename("gfw_eval_failed")$reproject(proj)
  
  if (!INCLUDE_VESSELS) {
    return(zero_triplet()$addBands(flag_img(0)))
  }
  
  gfw <- ee$ImageCollection(GFW_COLLECTION_ID)$
    filterDate(sprintf("%d-01-01", y), sprintf("%d-12-31", y))$
    filterBounds(aoi)
  
  # Robust client-side size/evaluation check
  gfw_n <- suppressWarnings(tryCatch(
    reticulate::py_to_r(gfw$size()$getInfo()), error = function(e) NA_integer_
  ))
  
  if (is.na(gfw_n)) {
    # Evaluation failed (e.g., permissions/TOU) → zeros with flag = 1
    return(zero_triplet()$addBands(flag_img(1)))
  }
  if (gfw_n == 0) {
    # Truly empty over AOI → zeros with flag = 0
    return(zero_triplet()$addBands(flag_img(0)))
  }
  
  # Aggregate when images exist
  vh   <- gfw$sum()$unmask(0)$reproject(proj)     # vessel_hours (possibly multi-band)
  vh1  <- ee$Image(ee$Algorithms$If(
    vh$bandNames()$size()$gt(1),
    vh$reduce(ee$Reducer$sum())$rename("vhours"),
    vh$rename("vhours")))$reproject(proj)
  pxk2 <- ee$Image$pixelArea()$divide(1e6)$reproject(proj)   # km²
  vess <- vh1$divide(pxk2)$rename("vess_km2")$unmask(0)$reproject(proj)
  imgs <- ee$Image$constant(gfw_n)$toFloat()$rename("gfw_imgs")$reproject(proj)
  
  vess$addBands(imgs)$addBands(vh1$rename("vhours_sum"))$
    addBands(flag_img(0))$unmask(0)$reproject(proj)
}


# ----------------- SAR ship detection (DISABLED by default) -----------------
sar_ship_idx_for_year <- function(y) {
  if (!INCLUDE_SAR) return(ee$Image$constant(0)$rename("sar_ship_count_idx")$reproject(PROJ_MEAN))
  s1 <- ee$ImageCollection("COPERNICUS/S1_GRD")$
    filterBounds(AOI_EXPANDED)$
    filterDate(sprintf("%d-01-01", y), sprintf("%d-12-31", y))$
    filter(ee$Filter$listContains("transmitterReceiverPolarisation","VV"))$
    filter(ee$Filter$eq("instrumentMode","IW"))$
    map(function(img){
      vv <- img$select("VV")$resample("bilinear")$focal_median(1)
      vv$clip(AOI_EXPANDED)$updateMask(any_mask_500)$gt(-10)$rename("ship_px")
    })
  total_obs <- s1$size()$toFloat()
  sum_sig   <- s1$select("ship_px")$sum()$reproject(PROJ_MEAN)
  ee$Image(ee$Algorithms$If(total_obs$gt(0), sum_sig$divide(total_obs)$rename("sar_ship_count_idx"),
                            ee$Image$constant(0)$rename("sar_ship_count_idx")$reproject(PROJ_MEAN)))
}

# ----------------- flood-risk mask (500 m → 5 km) -----------------
flood_mask_union <- {
  if (is.null(FLOOD_FC_ASSET) || !nzchar(FLOOD_FC_ASSET)) {
    fab <- ee$ImageCollection("projects/sat-io/open-datasets/FABDEM")$
      select("b1")$mosaic()$clip(AOI_EXPANDED)
    low5 <- fab$lt(5)  # < 5 m a.s.l.
    dist_any <- any_mask_500$distance(ee$Kernel$euclidean(1))
    low5$And(dist_any$lte(500))$selfMask()$rename("flood_risk_fallback")
  } else {
    ee$Image$paint(ee$FeatureCollection(FLOOD_FC_ASSET), 1)$selfMask()$clip(AOI_EXPANDED)
  }
}

# ----------------- children U5 share (0..1) -----------------
child_u5_share <- if (is.null(CHILD_U5_SHARE_IMG) || !nzchar(CHILD_U5_SHARE_IMG)) {
  ee$Image$constant(0.12)$toFloat()$rename("child_u5_share")$reproject(PROJ_M500)
} else {
  ee$Image(CHILD_U5_SHARE_IMG)$toFloat()$rename("child_u5_share")$reproject(PROJ_M500)
}

# ----------------- yearly stack -----------------
yearly_images <- function(y) {
  era <- era_bands_for_year(y)
  prc <- precip_for_year(y)
  nl  <- nl_image_for_year(y)
  pop <- pop_sum_for_year(y)
  ves <- vessels_img_for_year(y)
  sar <- sar_ship_idx_for_year(y)
  
  water_any_km2  <- water_any_coarse$multiply(area_km2_sumscale)$rename("water_any_km2")
  water_perm_km2 <- water_perm_coarse$multiply(area_km2_sumscale)$rename("water_perm_km2")
  shoreline_km   <- shore_m_coarse$divide(1000)$rename("shoreline_km")
  built_km2      <- built_km2_sum_for_year(y)$select("built_km2")
  
  ee$Image(0)$
    addBands(area_km2_sumscale$rename("area_km2"))$
    addBands(water_any_km2)$addBands(water_perm_km2)$addBands(shoreline_km)$
    addBands(pop)$addBands(built_km2)$
    addBands(era$select(c("t_mean_c","hot_days_ge30","wind10m_p95")))$
    addBands(prc)$addBands(nl)$addBands(wealth_img)$
    addBands(ves)$addBands(sar)$
    set("year", y)
}

# ----------------- near-water population/U5/built (500 m → 5 km) -----------------
NEAR_100_M <- 200L   # ~0.2 km on 500 m grid
NEAR_500_M <- 800L   # ~0.8 km on 500 m grid

nearwater_pop_children_image <- function(y) {
  y_pop <- min(max(as.integer(y), 2000L), 2020L)
  pop_native_500 <- wpop$
    filterDate(sprintf('%d-01-01', y_pop), sprintf('%d-12-31', y_pop))$
    mosaic()$rename('pop_native')$clip(AOI_EXPANDED)$reproject(PROJ_M500)
  
  dist_any_500 <- any_mask_500$distance(ee$Kernel$euclidean(1))
  m100 <- dist_any_500$lte(NEAR_100_M)
  m500 <- dist_any_500$lte(NEAR_500_M)
  
  u5_500  <- pop_native_500$multiply(child_u5_share$reproject(PROJ_M500))$rename("u5_native")
  
  pop_any_100_500 <- pop_native_500$updateMask(m100)$rename('pop_near_any_100m_count')
  pop_any_500_500 <- pop_native_500$updateMask(m500)$rename('pop_near_any_500m_count')
  u5_any_100_500  <- u5_500$updateMask(m100)$rename('u5_near_any_100m_count')
  u5_any_500_500  <- u5_500$updateMask(m500)$rename('u5_near_any_500m_count')
  
  built_km2_500m <- built_km2_500m_for_year(y)$reproject(PROJ_M500)
  b100_500 <- built_km2_500m$updateMask(m100)$rename("built_km2_near_any_100m")
  b500_500 <- built_km2_500m$updateMask(m500)$rename("built_km2_near_any_500m")
  
  # COARSEN to 5 km for reducers
  ee$Image$cat(
    coarsen_sum(pop_any_100_500, PROJ_SUM),
    coarsen_sum(pop_any_500_500, PROJ_SUM),
    coarsen_sum(u5_any_100_500,  PROJ_SUM),
    coarsen_sum(u5_any_500_500,  PROJ_SUM),
    coarsen_sum(b100_500,        PROJ_SUM),
    coarsen_sum(b500_500,        PROJ_SUM)
  )
}

#########################
# 4’) EE → Google Drive (free) + optional R download  (SAFE POLLER, super light)
#########################

suppressPackageStartupMessages({
  library(googledrive); library(readr); library(dplyr); library(stringr)
  library(reticulate)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

# --- Drive auth ---
drive_user_email  <- "ryan_essex@hotmail.com"
options(gargle_oauth_email = drive_user_email, gargle_oauth_cache = TRUE)
googledrive::drive_auth(email = drive_user_email)

# --- Ensure (exactly one) Drive folder exists and is used for ALL exports ---
drive_folder_name <- "ee_drowning_exports"

ensure_single_drive_folder <- function(name = drive_folder_name) {
  # 1) Pre-create (avoids EE race that makes duplicates)
  drs <- suppressMessages(googledrive::drive_get(name))
  if (nrow(drs) == 0) {
    drs <- googledrive::drive_mkdir(name)
    Sys.sleep(1)  # tiny pause so EE sees it
  }
  # 2) If somehow duplicates exist, stop (so we don’t spray files around)
  drs <- suppressMessages(googledrive::drive_get(name))
  if (nrow(drs) > 1) {
    stop(sprintf(
      "Multiple Drive folders named '%s' exist (%d). Rename or remove duplicates, then re-run.",
      name, nrow(drs)
    ))
  }
  drs
}

drive_folder_dribble <- ensure_single_drive_folder(drive_folder_name)


# --- Ensure (exactly one) Drive folder exists and is used for ALL exports ---
drive_folder_name <- "ee_drowning_exports"

ensure_single_drive_folder <- function(name = drive_folder_name) {
  # 1) Pre-create (avoids EE race that makes duplicates)
  drs <- suppressMessages(googledrive::drive_get(name))
  if (nrow(drs) == 0) {
    drs <- googledrive::drive_mkdir(name)
    Sys.sleep(1)  # tiny pause so EE sees it
  }
  # 2) If somehow duplicates exist, stop (so we don’t spray files around)
  drs <- suppressMessages(googledrive::drive_get(name))
  if (nrow(drs) > 1) {
    stop(sprintf(
      "Multiple Drive folders named '%s' exist (%d). Rename or remove duplicates, then re-run.",
      name, nrow(drs)
    ))
  }
  drs
}

drive_folder_dribble <- ensure_single_drive_folder(drive_folder_name)


# --- Ensure Drive folder exists ---
drive_folder_name <- "ee_drowning_exports"
ensure_drive_folder <- function(name = drive_folder_name) {
  dr <- suppressMessages(googledrive::drive_get(name))
  if (nrow(dr) == 0) dr <- googledrive::drive_mkdir(name)
  dr
}
drive_folder_dribble <- ensure_drive_folder(drive_folder_name)

# --- Feature reducer for a given year (pre-coarsened bands, tileScale<=16) ---
ee_fc_for_year <- function(y) {
  y <- as.integer(y)
  img  <- yearly_images(y)
  near <- nearwater_pop_children_image(y)  # already at PROJ_SUM (5 km)
  
  # distance at ~500 m to build wealth-near masks, then coarsen to PROJ_MEAN (50 km)
  dist_any_500 <- any_mask_500$distance(ee$Kernel$euclidean(1))
  wealth_near100_500 <- wealth_img$updateMask(dist_any_500$lte(NEAR_100_M))$rename("wealth_near100m")
  wealth_near500_500 <- wealth_img$updateMask(dist_any_500$lte(NEAR_500_M))$rename("wealth_near500m")
  wealth_near100 <- coarsen_mean(wealth_near100_500, PROJ_MEAN)
  wealth_near500 <- coarsen_mean(wealth_near500_500, PROJ_MEAN)
  
  # Flood-risk population: compute at 500 m, then COARSEN to PROJ_SUM (5 km)
  y_pop <- min(max(y, 2000L), 2020L)
  pop_native_500 <- wpop$
    filterDate(sprintf('%d-01-01', y_pop), sprintf('%d-12-31', y_pop))$
    mosaic()$rename('pop_native')$clip(AOI_EXPANDED)$reproject(PROJ_M500)
  pop_in_flood_mask_500 <- pop_native_500$updateMask(flood_mask_union$reproject(PROJ_M500))$
    rename("people_in_flood_risk_count")
  pop_in_flood_mask <- coarsen_sum(pop_in_flood_mask_500, PROJ_SUM)
  
  # --- reducers see only 5 km (sums) and 50 km (means) images ---
  sum_bands <- ee$Image$cat(
    img$select(c("area_km2","water_any_km2","water_perm_km2","shoreline_km","pop_total","built_km2")),
    near$select(c("pop_near_any_100m_count","pop_near_any_500m_count",
                  "u5_near_any_100m_count","u5_near_any_500m_count",
                  "built_km2_near_any_100m","built_km2_near_any_500m")),
    pop_in_flood_mask
  )
  
  mean_bands <- ee$Image$cat(
    img$select(c("t_mean_c","hot_days_ge30","wind10m_p95","precip_mm","night_lights",
                 "wealth","vessels_km2_mean","sar_ship_count_idx")),
    wealth_near100, wealth_near500
  )
  
  sum_fc <- sum_bands$reduceRegions(
    collection = regions_fc_simpl, reducer = ee$Reducer$sum(),
    scale = BUILD_SUM_SCALE, tileScale = 16L
  )
  
  mean_fc <- mean_bands$reduceRegions(
    collection = regions_fc_simpl, reducer = ee$Reducer$mean(),
    scale = BUILD_MEAN_SCALE, tileScale = 16L
  )
  
  joined <- ee$Join$inner()$apply(
    sum_fc, mean_fc, ee$Filter$equals(leftField='adm1_code', rightField='adm1_code')
  )
  
  out_fc <- ee$FeatureCollection(
    joined$map(function(j) {
      l <- ee$Feature(j$get('primary')); r <- ee$Feature(j$get('secondary'))
      f <- ee$Feature(NULL, l$toDictionary()$combine(r$toDictionary()))
      
      getN <- function(feat, k) ee$Number(ee$Algorithms$If(feat$propertyNames()$contains(k), feat$get(k), 0))
      
      area <- getN(f,"area_km2_sum"); shore <- getN(f,"shoreline_km_sum")
      waterA <- getN(f,"water_any_km2_sum"); waterP <- getN(f,"water_perm_km2_sum")
      popT <- getN(f,"pop_total_sum"); builtA <- getN(f,"built_km2_sum")
      
      pop100 <- getN(f,"pop_near_any_100m_count_sum")
      pop500 <- getN(f,"pop_near_any_500m_count_sum")
      u5_100 <- getN(f,"u5_near_any_100m_count_sum")
      u5_500 <- getN(f,"u5_near_any_500m_count_sum")
      b100 <- getN(f,"built_km2_near_any_100m_sum")
      b500 <- getN(f,"built_km2_near_any_500m_sum")
      floodp <- getN(f,"people_in_flood_risk_count_sum")
      
      water_any_share      <- ee$Algorithms$If(area$gt(0), waterA$divide(area), 0)
      water_perm_share     <- ee$Algorithms$If(area$gt(0), waterP$divide(area), 0)
      shoreline_km_per_km2 <- ee$Algorithms$If(area$gt(0), shore$divide(area), 0)
      
      # server-side NaN for undefined crowding
      nan_num <- ee$Number(0)$divide(ee$Number(0))
      crowding_overall <- ee$Algorithms$If(builtA$gt(0), popT$divide(builtA), nan_num)
      crowding_100m    <- ee$Algorithms$If(b100$gt(0),  pop100$divide(b100),  nan_num)
      crowding_500m    <- ee$Algorithms$If(b500$gt(0),  pop500$divide(b500),  nan_num)
      
      f$setMulti(ee$Dictionary(list(
        year = y,
        area_km2 = area, shoreline_km = shore,
        water_any_km2 = waterA, water_any_share = water_any_share,
        water_perm_km2 = waterP, water_perm_share = water_perm_share,
        shoreline_km_per_km2 = shoreline_km_per_km2,
        pop_total = popT,
        pop_near_any_100m = pop100, pop_near_any_500m = pop500,
        u5_near_any_100m = u5_100, u5_near_any_500m = u5_500,
        crowding = crowding_overall,
        crowding_near_any_100m = crowding_100m,
        crowding_near_any_500m = crowding_500m,
        people_in_flood_risk = floodp,
        t_mean_c      = f$get("t_mean_c_mean"),
        hot_days_ge30 = f$get("hot_days_ge30_mean"),
        wind10m_p95   = f$get("wind10m_p95_mean"),
        precip_mm     = f$get("precip_mm_mean"),
        night_lights  = f$get("night_lights_mean"),
        wealth_mean   = f$get("wealth_mean"),
        wealth_near_any_100m = f$get("wealth_near100m_mean"),
        wealth_near_any_500m = f$get("wealth_near500m_mean"),
        vessels_km2_mean = f$get("vessels_km2_mean_mean"),
        sar_ship_count_idx = f$get("sar_ship_count_idx_mean")
      )))
    })
  )
  
  out_fc$select(c(
    'adm0_name','adm1_name','adm1_code','year',
    'area_km2','shoreline_km','shoreline_km_per_km2',
    'water_any_km2','water_any_share','water_perm_km2','water_perm_share',
    'pop_total',
    'pop_near_any_100m','pop_near_any_500m',
    'u5_near_any_100m','u5_near_any_500m',
    'crowding','crowding_near_any_100m','crowding_near_any_500m',
    'people_in_flood_risk',
    't_mean_c','hot_days_ge30','wind10m_p95','precip_mm','night_lights',
    'wealth_mean','wealth_near_any_100m','wealth_near_any_500m',
    'vessels_km2_mean','sar_ship_count_idx'
  ))
}

# --- Export a year to Drive ---
ee_export_year_to_drive <- function(y, folder = drive_folder_name, prefix = "drowning_features_") {
  fc  <- ee_fc_for_year(y)
  task <- ee$batch$Export$table$toDrive(
    collection      = fc,
    description     = sprintf("drown_%s", y),
    folder          = folder,
    fileNamePrefix  = sprintf("%s%d", prefix, as.integer(y)),
    fileFormat      = "CSV"
  ); task$start(); task
}

# --- Poller (tileScales fixed <= 16) ---
reticulate::py_run_string("import ee")
reticulate::py_run_string("
def _ee_task_state(t):
    try:
        st = ee.data.getTaskStatus(t.id)[0]
        return {'state': str(st.get('state','UNKNOWN')),
                'description': str(st.get('description','')),
                'id': str(st.get('id',''))}
    except Exception:
        return {'state':'UNKNOWN','description':'','id':''}
")
.ee_state_fn <- reticulate::py_eval("_ee_task_state")

ee_wait_task_safe <- function(task, poll_sec = 12) {
  repeat {
    st <- try(.ee_state_fn(task), silent = TRUE)
    if (inherits(st, "try-error") || is.null(st)) {
      cat(format(Sys.time()), "  [poll] status error; continuing…\n")
      Sys.sleep(poll_sec); next
    }
    cat(format(Sys.time()), "  ", st$description, " → ", st$state, "\n", sep = "")
    if (st$state %in% c("COMPLETED","FAILED","CANCELLED")) return(invisible(st))
    Sys.sleep(poll_sec)
  }
}

launch_drive_exports <- function(years, batch_size = 6, poll = TRUE, poll_sec = 12) {
  yrs <- sort(unique(as.integer(years)))
  tasks_all <- list()
  for (i in seq(1, length(yrs), by = batch_size)) {
    chunk <- yrs[i:min(i + batch_size - 1, length(yrs))]
    message("Submitting years: ", paste(chunk, collapse = ", "))
    tasks <- lapply(chunk, ee_export_year_to_drive)
    tasks_all <- c(tasks_all, tasks)
    if (poll) invisible(lapply(tasks, ee_wait_task_safe, poll_sec = poll_sec))
  }
  invisible(tasks_all)
}

# ---- Drive list / download helpers ----
drive_list_exports <- function(folder_dribble = drive_folder_dribble, prefix = "drowning_features_") {
  fld <- folder_dribble
  if (nrow(fld) != 1) {
    message("Drive folder not found (yet)."); return(dplyr::tibble())
  }
  googledrive::drive_ls(path = fld) |>
    dplyr::transmute(
      name, id,
      size_bytes = suppressWarnings(as.numeric(drive_resource$size)),
      modified   = as.POSIXct(drive_resource$modifiedTime),
      year       = readr::parse_integer(stringr::str_extract(name, "\\d{4}"))
    ) |>
    dplyr::filter(grepl(paste0('^', prefix, '\\\\d{4}\\\\.csv$'), name))
}

local_export_dir <- "C:/Users/ryan_/Documents/R/india-surface-water/ee_exports"
dir.create(local_export_dir, recursive = TRUE, showWarnings = FALSE)

download_drive_exports <- function(folder_dribble = drive_folder_dribble, prefix = "drowning_features_") {
  files <- drive_list_exports(folder_dribble, prefix)
  if (nrow(files) == 0) return(invisible(NULL))
  for (i in seq_len(nrow(files))) {
    nm <- files$name[i]; out <- file.path(local_export_dir, nm)
    if (!file.exists(out)) googledrive::drive_download(file = files$id[i], path = out, overwrite = TRUE)
  }
  invisible(TRUE)
}

reticulate::py_run_string("
import ee
def _ee_get_small(t):
    try:
        st = ee.data.getTaskStatus(t.id)[0]
        return [ str(st.get('description','')), str(st.get('id','')), str(st.get('state','')), str(st.get('error_message','')) ]
    except Exception:
        return ['','','UNKNOWN','']
")
.py_get_small <- reticulate::py_eval("_ee_get_small")

ee_tasks_status_all_safe <- function() {
  lst <- try(ee$batch$Task$list(), silent = TRUE)
  if (inherits(lst, 'try-error') || is.null(lst)) return(dplyr::tibble())
  rows <- lapply(lst, function(t) .py_get_small(t))
  if (!length(rows)) return(dplyr::tibble())
  M <- do.call(rbind, rows)
  dplyr::tibble(
    description = M[,1],
    id          = M[,2],
    state       = M[,3],
    error       = dplyr::na_if(M[,4], "")
  )
}

ee_progress_summary <- function(target_years, folder_dribble = drive_folder_dribble) {
  tdf <- ee_tasks_status_all_safe()
  ddf <- drive_list_exports(folder_dribble)
  tibble::tibble(
    metric = c("Target years","Running/Queued in EE","Done in Drive"),
    values = c(
      paste(sort(unique(as.integer(target_years))), collapse=", "),
      paste(sort(unique(readr::parse_integer(stringr::str_extract(tdf$description, "\\\\d{4}"))[tdf$state %in% c("READY","RUNNING")])), collapse=", ") %||% "(none)",
      paste(sort(unique(ddf$year)), collapse=", ") %||% "(none)"
    )
  )
}


# Make sure your Drive folder exists (Block 4 defines these)
drive_folder_name <- "ee_drowning_exports"
drive_folder_dribble <- ensure_drive_folder(drive_folder_name)

# Kick off exports for all available years, no polling
# (submits every year in a single batch)
tasks <- launch_drive_exports(
  years,
  batch_size = length(years),  # submit all years together
  poll = FALSE,                # do NOT poll
  poll_sec = 12                # ignored when poll=FALSE
)

# Optional: quick snapshot of task states any time
#ee_tasks_status_all_safe()

# Optional: summary of what’s queued/running/done (by year)
#ee_progress_summary(years)




#####################################################################
## Download
#####################################################################

# --- List/Download helpers (unchanged) ---
drive_list_exports <- function(folder_dribble = drive_folder_dribble, prefix = "drowning_features_") {
  fld <- folder_dribble
  if (nrow(fld) != 1) {
    message("Drive folder not found (yet)."); return(dplyr::tibble())
  }
  googledrive::drive_ls(path = fld) |>
    dplyr::transmute(
      name, id,
      size_bytes = suppressWarnings(as.numeric(drive_resource$size)),
      modified   = as.POSIXct(drive_resource$modifiedTime),
      year       = readr::parse_integer(stringr::str_extract(name, "\\d{4}"))
    ) |>
    dplyr::filter(grepl(paste0('^', prefix, '\\\\d{4}\\\\.csv$'), name))
}

local_export_dir <- "C:/Users/ryan_/Documents/R/india-surface-water/ee_exports"
dir.create(local_export_dir, recursive = TRUE, showWarnings = FALSE)

download_drive_exports <- function(folder_dribble = drive_folder_dribble, prefix = "drowning_features_") {
  files <- drive_list_exports(folder_dribble, prefix)
  if (nrow(files) == 0) return(invisible(NULL))
  for (i in seq_len(nrow(files))) {
    nm <- files$name[i]; out <- file.path(local_export_dir, nm)
    if (!file.exists(out)) googledrive::drive_download(file = files$id[i], path = out, overwrite = TRUE)
  }
  invisible(TRUE)
}

reticulate::py_run_string("
import ee
def _ee_get_small(t):
    try:
        st = ee.data.getTaskStatus(t.id)[0]
        return [ str(st.get('description','')), str(st.get('id','')), str(st.get('state','')), str(st.get('error_message','')) ]
    except Exception:
        return ['','','UNKNOWN','']
")
.py_get_small <- reticulate::py_eval("_ee_get_small")

ee_tasks_status_all_safe <- function() {
  lst <- try(ee$batch$Task$list(), silent = TRUE)
  if (inherits(lst, 'try-error') || is.null(lst)) return(dplyr::tibble())
  rows <- lapply(lst, function(t) .py_get_small(t))
  if (!length(rows)) return(dplyr::tibble())
  M <- do.call(rbind, rows)
  dplyr::tibble(
    description = M[,1],
    id          = M[,2],
    state       = M[,3],
    error       = dplyr::na_if(M[,4], "")
  )
}

ee_progress_summary <- function(target_years, folder_dribble = drive_folder_dribble) {
  tdf <- ee_tasks_status_all_safe()
  ddf <- drive_list_exports(folder_dribble)
  tibble::tibble(
    metric = c("Target years","Running/Queued in EE","Done in Drive"),
    values = c(
      paste(sort(unique(as.integer(target_years))), collapse=", "),
      paste(sort(unique(readr::parse_integer(stringr::str_extract(tdf$description, "\\\\d{4}"))[tdf$state %in% c("READY","RUNNING")])), collapse=", ") %||% "(none)",
      paste(sort(unique(ddf$year)), collapse=", ") %||% "(none)"
    )
  )
}








































































































### OLD STEPS - WORKING

#########################
# 3) EE features (builders) — ULTRA LIGHT (projection-safe)
#########################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr)
  library(stringr); library(readr); library(glmnet)
})

stopifnot(exists("gbd_sub"), exists("regions_fc"))
stopifnot(nrow(gbd_sub) > 0)

years <- sort(unique(gbd_sub$year))

# ----------------- global knobs -----------------
MAXPIX <- 1e13

# Build/coarsen scale for images (meters)
BUILD_SUM_SCALE  <- 2000L    # used for area/pop *sums*
BUILD_MEAN_SCALE <- 20000L   # used for precip/tmean/nlights/hotdays *means*

# ERA & water controls
ERA_DAILY_HOUR <- 12L        # 12 UTC only (≈365 imgs/yr)
WATER_THRESH   <- 10         # GSW occurrence threshold (0..100)

# Standard projections for stability
PROJ_SUM  <- ee$Projection("EPSG:4326")$atScale(BUILD_SUM_SCALE)
PROJ_MEAN <- ee$Projection("EPSG:4326")$atScale(BUILD_MEAN_SCALE)

# Base area image (km^2) at the sum scale
area_km2_sumscale <- ee$Image$pixelArea()$divide(1e6)$reproject(PROJ_SUM)$setDefaultProjection(PROJ_SUM)

# ----------------- datasets -----------------
gsw   <- ee$Image("JRC/GSW1_4/GlobalSurfaceWater")
occ   <- gsw$select("occurrence")      # 0..100
sea   <- gsw$select("seasonality")     # 0..12

chirps <- ee$ImageCollection("UCSB-CHG/CHIRPS/DAILY")
era5   <- ee$ImageCollection("ECMWF/ERA5_LAND/HOURLY")
viirs  <- ee$ImageCollection("NOAA/VIIRS/DNB/MONTHLY_V1/VCMSLCFG")
dmsp   <- ee$ImageCollection("NOAA/DMSP-OLS/NIGHTTIME_LIGHTS")
wpop   <- ee$ImageCollection("WorldPop/GP/100m/pop")

# ----------------- coarsening helpers (projection-safe) -----------------
coarsen_mean <- function(img, proj) {
  img$setDefaultProjection(proj)$
    reduceResolution(reducer = ee$Reducer$mean(), maxPixels = 65535)$
    reproject(proj)
}
coarsen_sum <- function(img, proj) {
  img$setDefaultProjection(proj)$
    reduceResolution(reducer = ee$Reducer$sum(),  maxPixels = 65535)$
    reproject(proj)
}

# ----------------- water masks (coarse) -----------------
# Reduce occurrence to PROJ_SUM, then threshold in 0..100 domain
occ_coarse <- coarsen_mean(occ, PROJ_SUM)
water_any_coarse  <- occ_coarse$gt(WATER_THRESH)
water_perm_coarse <- coarsen_mean(sea, PROJ_SUM)$eq(12)

# ----------------- shoreline (on coarse any-water mask) -----------------
pxlen_m_coarse <- ee$Image$pixelArea()$sqrt()$reproject(PROJ_SUM)$setDefaultProjection(PROJ_SUM)
canny_coarse <- ee$Algorithms$CannyEdgeDetector(
  image = water_any_coarse$selfMask()$toUint8(), threshold = 0.7, sigma = 1
)
edge_coarse  <- canny_coarse$focal_max(1)
shore_m_coarse <- edge_coarse$gt(0)$multiply(pxlen_m_coarse)  # meters

# ----------------- ERA5 daily 12:00 UTC → mean temp & hot days -----------------
era_bands_for_year <- function(y) {
  era_y <- era5$filterDate(sprintf("%d-01-01", y), sprintf("%d-12-31", y))$
    filter(ee$Filter$calendarRange(ERA_DAILY_HOUR, ERA_DAILY_HOUR, "hour"))$
    select("temperature_2m")$
    map(function(img) img$subtract(273.15)$rename("t2m"))
  t_mean  <- coarsen_mean(era_y$mean()$rename("t_mean_c"), PROJ_MEAN)
  hotdays <- coarsen_mean(era_y$map(function(img) img$gte(30))$sum()$rename("hot_days_ge30"), PROJ_MEAN)
  t_mean$addBands(hotdays)
}

# ----------------- precipitation (CHIRPS) annual total -----------------
precip_for_year <- function(y) {
  prc <- chirps$filterDate(sprintf("%d-01-01", y), sprintf("%d-12-31", y))$sum()$rename("precip_mm")
  coarsen_mean(prc, PROJ_MEAN)
}

# ----------------- night lights (VIIRS mean, DMSP fallback) -----------------
nl_image_for_year <- function(y) {
  viirs_y <- viirs$filterDate(sprintf("%d-01-01", y), sprintf("%d-12-31", y))$select("avg_rad")
  has_viirs <- viirs_y$size()$gt(0)
  nl_viirs  <- coarsen_mean(viirs_y$mean()$rename("night_lights"), PROJ_MEAN)
  y_dmsp <- min(max(y, 2000), 2013)
  dmsp_y <- dmsp$filter(ee$Filter$eq("year", y_dmsp))$select("stable_lights")
  has_dmsp <- dmsp_y$size()$gt(0)
  nl_dmsp  <- coarsen_mean(dmsp_y$mosaic()$toFloat()$rename("night_lights"), PROJ_MEAN)
  nl_zero  <- ee$Image$constant(0)$rename("night_lights")$reproject(PROJ_MEAN)$setDefaultProjection(PROJ_MEAN)
  ee$Image(ee$Algorithms$If(has_viirs, nl_viirs,
                            ee$Algorithms$If(has_dmsp, nl_dmsp, nl_zero)))
}

# ----------------- population (WorldPop counts) at sum scale -----------------
pop_sum_for_year <- function(y) {
  y_pop <- min(max(y, 2000), 2020)
  pop   <- wpop$filterDate(sprintf("%d-01-01", y_pop), sprintf("%d-12-31", y_pop))$mosaic()
  coarsen_sum(pop$rename("pop_total"), PROJ_SUM)   # keep as counts at 2 km grid
}

# ----------------- yearly stack with consistent bands -----------------
yearly_images <- function(y) {
  era   <- era_bands_for_year(y)
  prc   <- precip_for_year(y)
  nl    <- nl_image_for_year(y)
  pop   <- pop_sum_for_year(y)
  
  # km^2 bands for sums (already at PROJ_SUM)
  water_any_km2  <- water_any_coarse$multiply(area_km2_sumscale)$rename("water_any_km2")
  water_perm_km2 <- water_perm_coarse$multiply(area_km2_sumscale)$rename("water_perm_km2")
  shoreline_km   <- shore_m_coarse$divide(1000)$rename("shoreline_km")
  
  ee$Image(0)$
    # sum bands
    addBands(area_km2_sumscale$rename("area_km2"))$
    addBands(water_any_km2)$
    addBands(water_perm_km2)$
    addBands(shoreline_km)$
    addBands(pop)$
    # mean bands
    addBands(era$select(c("t_mean_c","hot_days_ge30")))$
    addBands(prc)$
    addBands(nl)$
    set("year", y)
}

# ----------------- simplify GAUL geometries (10 km) -----------------
regions_fc_simpl <- regions_fc$map(function(f) {
  f <- ee$Feature(f)
  f$setGeometry(f$geometry()$simplify(10000))
})

#########################
# 4’) EE → Google Drive (free) + optional R download  (SAFE POLLER)
#########################

suppressPackageStartupMessages({
  library(googledrive); library(readr); library(dplyr); library(stringr)
  library(reticulate)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

# --- Drive auth (non-interactive after first time) ---
drive_user_email  <- "ryan_essex@hotmail.com"   # <- change if needed
options(gargle_oauth_email = drive_user_email, gargle_oauth_cache = TRUE)
googledrive::drive_auth(email = drive_user_email)

# --- Ensure Drive folder exists ---
drive_folder_name <- "ee_drowning_exports"      # <- change if you like
ensure_drive_folder <- function(name = drive_folder_name) {
  dr <- suppressMessages(googledrive::drive_get(name))
  if (nrow(dr) == 0) {
    message("Creating Drive folder: ", name)
    dr <- googledrive::drive_mkdir(name)
  }
  dr
}
drive_folder_dribble <- ensure_drive_folder(drive_folder_name)

# ========= New: helpers for “population near water” (100m / 500m) =========
# Assumed band names returned by yearly_images():
POP_BAND       <- "pop_count"        # per-pixel population counts
ANY_MASK_BAND  <- "water_any_mask"   # 0/1 any water
PERM_MASK_BAND <- "water_perm_mask"  # 0/1 permanent water

# Python helpers to build near-water population counts
reticulate::py_run_string("
import ee

def _make_proj_m(scale_m=100):
    # metric projection for distance calculations
    return ee.Projection('EPSG:3857').atScale(scale_m)

def _pop_near_water(pop_img, water_mask, distances_m=(100,500), proj=None):
    # Ensure binary mask and a metric projection before distance()
    m = water_mask.gt(0)
    if proj is not None:
        m = m.reproject(proj=proj, scale=proj.nominalScale())
    # Compute distance-to-water in meters (reproject for consistent meters)
    d = m.Not().distance(ee.Kernel.euclidean(1))
    if proj is not None:
        d = d.reproject(proj=proj, scale=proj.nominalScale())
    # Build masked pop bands for each threshold
    out = {}
    for dist in distances_m:
        band = f'pop_within_{dist}m'
        mask = d.lte(dist)
        out[band] = pop_img.updateMask(mask).rename(band)
    return ee.Image.cat([out[k] for k in sorted(out.keys())])
")
.ee_make_proj_m    <- reticulate::py_eval("_make_proj_m")
.ee_pop_near_water <- reticulate::py_eval("_pop_near_water")

# --- Build final FeatureCollection for a year (re-uses yearly_images & regions_fc_simpl) ---
ee_fc_for_year <- function(y) {
  img <- yearly_images(as.integer(y))
  
  proj_m <- ee$Projection('EPSG:3857')$atScale(100)
  
  # WorldPop at ~100 m
  y_pop <- min(max(as.integer(y), 2000L), 2020L)
  pop_native <- wpop$
    filterDate(sprintf('%d-01-01', y_pop), sprintf('%d-12-31', y_pop))$
    mosaic()$
    rename('pop_native')$
    reproject(proj_m)
  
  # Water masks on the same 100 m metric grid
  occ_100 <- coarsen_mean(occ, PROJ_SUM)$reproject(proj_m)
  sea_100 <- coarsen_mean(sea, PROJ_SUM)$reproject(proj_m)
  any_mask  <- occ_100$gt(WATER_THRESH)  # 1 = water
  perm_mask <- sea_100$eq(12)            # 1 = permanent water
  
  # ✅ Distance **to water** (not to land)
  dist_any  <- any_mask$distance(ee$Kernel$euclidean(1))$reproject(proj_m)
  dist_perm <- perm_mask$distance(ee$Kernel$euclidean(1))$reproject(proj_m)
  
  # Proximity-pop bands
  popbuf_image <- ee$Image$cat(
    pop_native$updateMask(dist_any$lte(100)) $rename('pop_near_any_100m_count'),
    pop_native$updateMask(dist_any$lte(500)) $rename('pop_near_any_500m_count'),
    pop_native$updateMask(dist_perm$lte(100))$rename('pop_near_perm_100m_count'),
    pop_native$updateMask(dist_perm$lte(500))$rename('pop_near_perm_500m_count')
  )
  
  # --- Reduce over your regions (same as before) ---
  selectors_sum <- c(
    'area_km2','water_any_km2','water_perm_km2','shoreline_km','pop_total',
    'pop_near_any_100m_count','pop_near_any_500m_count',
    'pop_near_perm_100m_count','pop_near_perm_500m_count'
  )
  selectors_mean <- c('t_mean_c','hot_days_ge30','precip_mm','night_lights')
  
  sum_fc <- img$addBands(popbuf_image)$select(selectors_sum)$reduceRegions(
    collection = regions_fc_simpl,
    reducer    = ee$Reducer$sum(),
    scale      = BUILD_SUM_SCALE,
    tileScale  = 16L
  )
  
  mean_fc <- img$select(selectors_mean)$reduceRegions(
    collection = regions_fc_simpl,
    reducer    = ee$Reducer$mean(),
    scale      = BUILD_MEAN_SCALE,
    tileScale  = 16L
  )
  
  # Join + derived shares (unchanged)
  join_filter <- ee$Filter$equals(leftField='adm1_code', rightField='adm1_code')
  joined <- ee$Join$inner()$apply(sum_fc, mean_fc, join_filter)
  
  out_fc <- ee$FeatureCollection(
    joined$map(function(j) {
      l <- ee$Feature(j$get('primary')); r <- ee$Feature(j$get('secondary'))
      f <- ee$Feature(NULL, l$toDictionary()$combine(r$toDictionary()))
      getN <- function(feat, k1, k2) ee$Number(ee$Algorithms$If(
        feat$propertyNames()$contains(k1), feat$get(k1),
        ee$Algorithms$If(feat$propertyNames()$contains(k2), feat$get(k2), 0)
      ))
      area0 <- getN(f,'area_km2_sum','area_km2')
      wa0   <- getN(f,'water_any_km2_sum','water_any_km2')
      wp0   <- getN(f,'water_perm_km2_sum','water_perm_km2')
      sh0   <- getN(f,'shoreline_km_sum','shoreline_km')
      pop0  <- getN(f,'pop_total_sum','pop_total')
      f$setMulti(ee$Dictionary(list(
        year = as.integer(y),
        area_km2=area0, water_any_km2=wa0, water_perm_km2=wp0,
        shoreline_km=sh0, pop_total=pop0,
        water_any_share      = ee$Algorithms$If(area0$gt(0), wa0$divide(area0), 0),
        water_perm_share     = ee$Algorithms$If(area0$gt(0), wp0$divide(area0), 0),
        shoreline_km_per_km2 = ee$Algorithms$If(area0$gt(0), sh0$divide(area0), 0)
      )))
    })
  )
  
  out_fc$select(c(
    'adm0_name','adm1_name','adm1_code','year',
    'area_km2','water_any_km2','water_any_share',
    'water_perm_km2','water_perm_share',
    'shoreline_km','shoreline_km_per_km2',
    'pop_total',
    'pop_near_any_100m_count','pop_near_any_500m_count',
    'pop_near_perm_100m_count','pop_near_perm_500m_count',
    't_mean_c','hot_days_ge30','precip_mm','night_lights'
  ))
}



# --- Export a year to Drive (returns a Task) ---
ee_export_year_to_drive <- function(y, folder = drive_folder_name, prefix = "drowning_features_") {
  fc  <- ee_fc_for_year(y)
  task <- ee$batch$Export$table$toDrive(
    collection      = fc,
    description     = sprintf("drown_%s", y),
    folder          = folder,
    fileNamePrefix  = sprintf("%s%d", prefix, as.integer(y)),
    fileFormat      = "CSV"
  )
  task$start()
  task
}

# --- Overflow-safe poller (define Python helper via py_run_string) ---
suppressPackageStartupMessages(library(reticulate))
reticulate::py_run_string("import ee")
reticulate::py_run_string("
def _ee_task_state(t):
    try:
        st = ee.data.getTaskStatus(t.id)[0]
        return {
            'state': str(st.get('state', 'UNKNOWN')),
            'description': str(st.get('description', '')),
            'id': str(st.get('id', ''))
        }
    except Exception:
        return {'state':'UNKNOWN','description':'','id':''}
")
.ee_state_fn <- reticulate::py_eval("_ee_task_state")

ee_wait_task_safe <- function(task, poll_sec = 10) {
  repeat {
    st <- try(.ee_state_fn(task), silent = TRUE)
    if (inherits(st, "try-error") || is.null(st)) {
      cat(format(Sys.time()), "  [poll] status error; continuing…\n")
      Sys.sleep(poll_sec); next
    }
    cat(format(Sys.time()), "  ", st$description, " → ", st$state, "\n", sep = "")
    if (st$state %in% c("COMPLETED","FAILED","CANCELLED")) return(invisible(st))
    Sys.sleep(poll_sec)
  }
}

# --- Launch exports (batch submissions to be nice to EE queues) ---
launch_drive_exports <- function(years, batch_size = 6, poll = TRUE, poll_sec = 10) {
  yrs <- sort(unique(as.integer(years)))
  tasks_all <- list()
  for (i in seq(1, length(yrs), by = batch_size)) {
    chunk <- yrs[i:min(i + batch_size - 1, length(yrs))]
    message("Submitting years: ", paste(chunk, collapse = ", "))
    tasks <- lapply(chunk, ee_export_year_to_drive)
    tasks_all <- c(tasks_all, tasks)
    if (poll) invisible(lapply(tasks, ee_wait_task_safe, poll_sec = poll_sec))
  }
  invisible(tasks_all)
}

# Kick off:
tasks <- launch_drive_exports(years, batch_size = 6, poll = TRUE, poll_sec = 12)

# --- List what’s already in the Drive folder ---
drive_list_exports <- function(folder_dribble = drive_folder_dribble, prefix = "drowning_features_") {
  fld <- folder_dribble
  if (nrow(fld) != 1) {
    message("Drive folder not found (yet).")
    return(dplyr::tibble())
  }
  googledrive::drive_ls(path = fld) |>
    dplyr::transmute(
      name, id,
      size_bytes = suppressWarnings(as.numeric(drive_resource$size)),
      modified   = as.POSIXct(drive_resource$modifiedTime),
      year       = readr::parse_integer(stringr::str_extract(name, "\\d{4}"))
    ) |>
    dplyr::filter(grepl(paste0('^', prefix, '\\\\d{4}\\\\.csv$'), name))
}

# --- Optional: download Drive CSVs to local folder ---
local_export_dir <- "C:/Users/ryan_/Documents/R/india-surface-water/ee_exports"
dir.create(local_export_dir, recursive = TRUE, showWarnings = FALSE)

download_drive_exports <- function(folder_dribble = drive_folder_dribble, prefix = "drowning_features_") {
  files <- drive_list_exports(folder_dribble, prefix)
  if (nrow(files) == 0) return(invisible(NULL))
  for (i in seq_len(nrow(files))) {
    nm <- files$name[i]
    out <- file.path(local_export_dir, nm)
    if (!file.exists(out)) googledrive::drive_download(file = files$id[i], path = out, overwrite = TRUE)
  }
  invisible(TRUE)
}

# --- Progress helpers (EE + Drive) ---
suppressPackageStartupMessages(library(reticulate))

# define once
reticulate::py_run_string("
import ee
def _ee_get_small(t):
    try:
        st = ee.data.getTaskStatus(t.id)[0]
        return [ str(st.get('description','')), str(st.get('id','')), str(st.get('state','')), str(st.get('error_message','')) ]
    except Exception:
        return ['','','UNKNOWN','']
")
.py_get_small <- reticulate::py_eval("_ee_get_small")

ee_tasks_status_all_safe <- function() {
  lst <- try(ee$batch$Task$list(), silent = TRUE)
  if (inherits(lst, 'try-error') || is.null(lst)) return(dplyr::tibble())
  rows <- lapply(lst, function(t) .py_get_small(t))
  if (!length(rows)) return(dplyr::tibble())
  M <- do.call(rbind, rows)
  dplyr::tibble(
    description = M[,1],
    id          = M[,2],
    state       = M[,3],
    error       = dplyr::na_if(M[,4], "")
  )
}


ee_progress_summary <- function(target_years, folder_dribble = drive_folder_dribble) {
  tdf <- ee_tasks_status_all_safe()
  ddf <- drive_list_exports(folder_dribble)
  tibble::tibble(
    metric = c("Target years","Running/Queued in EE","Done in Drive"),
    values = c(
      paste(sort(unique(as.integer(target_years))), collapse=", "),
      paste(sort(unique(readr::parse_integer(stringr::str_extract(tdf$description, "\\\\d{4}"))[tdf$state %in% c("READY","RUNNING")])), collapse=", ") %||% "(none)",
      paste(sort(unique(ddf$year)), collapse=", ") %||% "(none)"
    )
  )
}

# Example usage to check progress (run anytime):
# ee_progress_summary(years)
# drive_list_exports()
# download_drive_exports()

######################## This just cancels the updated - should still run on Google servers

# Cancel tasks whose description matches a substring (e.g., "drown_2010" or just "drown_")
reticulate::py_run_string("
import ee
def _ee_cancel_like(substr):
    try:
        ids = []
        for st in ee.data.getTaskList():
            if substr in str(st.get('description','')) and st.get('state') in ('READY','RUNNING'):
                ids.append(st.get('id'))
        for tid in ids:
            ee.data.cancelTask(tid)
        return ids
    except Exception:
        return []
")
.ee_cancel_like <- reticulate::py_eval("_ee_cancel_like")

.ee_cancel_like('drown_2015')  # cancel a specific year
.ee_cancel_like('drown_')      # cancel all drowning exports still READY/RUNNING

##############################################################################
## Download data
##############################################################################

suppressPackageStartupMessages({
  library(googledrive); library(dplyr); library(stringr); library(readr); library(purrr)
})

local_export_dir <- "C:/Users/ryan_/Documents/R/india-surface-water/ee_exports"
dir.create(local_export_dir, recursive = TRUE, showWarnings = FALSE)

FOLDER_ID <- "1Gsy4-DN8riER2EhLSYyYgFYLvHAjJHox"

# 1) Very robust lister: use a direct Drive v3 query (no type filter)
drive_list_exports_force <- function(folder_id = FOLDER_ID) {
  # Drive v3 query: "'<folder_id>' in parents and trashed = false"
  files <- googledrive::drive_find(
    q = sprintf("'%s' in parents and trashed = false", folder_id),
    n_max = 2000
  )
  if (!nrow(files)) return(tibble::tibble())
  files <- googledrive::drive_reveal(files, "mime_type")
  
  files %>%
    # accept plain csv plus a few server-side variants; match name by regex
    filter(grepl("^drowning_features_\\d{4}.*\\.csv$", name)) %>%
    transmute(name, id, mime_type)
}

# 2) Download everything we see
download_drive_exports_force <- function(folder_id = FOLDER_ID) {
  df <- drive_list_exports_force(folder_id)
  if (!nrow(df)) { message("No matching CSVs found in folder."); return(invisible(NULL)) }
  message("Found ", nrow(df), " CSV(s). Downloading…")
  for (i in seq_len(nrow(df))) {
    out <- file.path(local_export_dir, df$name[i])
    googledrive::drive_download(file = df$id[i], path = out, overwrite = TRUE)
  }
  invisible(TRUE)
}

# Run it
drive_list_exports_force() %>% print(n = 50)
download_drive_exports_force()
list.files(local_export_dir, "^drowning_features_\\d{4}.*\\.csv$")


##################################################################
## Crosswalk, normalise and join
######################################################################

library(dplyr); library(stringr); library(purrr); library(readr)
library(reticulate)

# --- canon from your session ---
# canon <- function(x){ ... }  # (keep your existing definition)

ee <- import("ee", delay_load = FALSE); ee$Initialize(project = "india-surface-water")

# ---- GAUL L1 (full, unfiltered) ----
gaul_l1 <- ee$FeatureCollection("FAO/GAUL/2015/level1")$select(
  c("ADM0_NAME","ADM1_NAME","ADM1_CODE")
)

gaul1_adm0 <- reticulate::py_to_r(gaul_l1$aggregate_array("ADM0_NAME")$getInfo())
gaul1_adm1 <- reticulate::py_to_r(gaul_l1$aggregate_array("ADM1_NAME")$getInfo())
gaul1_code <- reticulate::py_to_r(gaul_l1$aggregate_array("ADM1_CODE")$getInfo())

gaul_l1_df <- tibble(
  adm0_name  = gaul1_adm0,
  adm1_name  = gaul1_adm1,
  ADM1_CODE  = as.character(gaul1_code)
) %>%
  mutate(
    key_norm       = paste0(canon(adm0_name), "|", canon(adm1_name)),
    key_adm1_only  = canon(adm1_name)
  ) %>%
  distinct()

# Only keep L1 names that are globally unique to avoid collisions
gaul_l1_unique <- gaul_l1_df %>%
  count(key_adm1_only, name = "n") %>%
  filter(n == 1L) %>%
  select(key_adm1_only) %>%
  left_join(gaul_l1_df, by = "key_adm1_only") %>%
  select(ADM1_CODE, adm0_name, adm1_name, key_adm1_only)

# ---- GAUL L2 (for rescue by parent ADM1) ----
gaul_l2 <- ee$FeatureCollection("FAO/GAUL/2015/level2")$select(
  c("ADM0_NAME","ADM1_NAME","ADM1_CODE","ADM2_NAME","ADM2_CODE")
)

l2_adm0 <- reticulate::py_to_r(gaul_l2$aggregate_array("ADM0_NAME")$getInfo())
l2_adm1 <- reticulate::py_to_r(gaul_l2$aggregate_array("ADM1_NAME")$getInfo())
l2_adm2 <- reticulate::py_to_r(gaul_l2$aggregate_array("ADM2_NAME")$getInfo())
l2_a1c  <- reticulate::py_to_r(gaul_l2$aggregate_array("ADM1_CODE")$getInfo())

gaul_l2_df <- tibble(
  adm0 = l2_adm0,
  adm1 = l2_adm1,
  adm2 = l2_adm2,
  ADM1_CODE = as.character(l2_a1c)
) %>%
  mutate(key_adm2_only = canon(adm2)) %>%
  distinct()

gaul_l2_unique <- gaul_l2_df %>%
  count(key_adm2_only, name = "n") %>%
  filter(n == 1L) %>%
  select(key_adm2_only) %>%
  left_join(gaul_l2_df, by = "key_adm2_only") %>%
  select(ADM1_CODE, adm0, adm1, adm2, key_adm2_only)

# ---- Optional synonym/alias patch list (fix a few stubborn names) ----
syn_patch <- tribble(
  ~adm1_name_gbd,                  ~adm1_name_gaul,            ~adm0_hint,
  "Provincia autonoma di Bolzano", "Bolzano-Bozen",            "Italy",
  "Azad Jammu & Kashmir",          "Azad Jammu and Kashmir",   "Pakistan"
  # add lines here if anything else refuses to match
) %>%
  mutate(
    key_gbd  = canon(adm1_name_gbd),
    key_gaul = canon(adm1_name_gaul)
  ) %>%
  left_join(gaul_l1_df %>%
              mutate(key_gaul = canon(adm1_name)) %>%
              select(ADM1_CODE, adm0_name, adm1_name, key_gaul),
            by = "key_gaul") %>%
  filter(!is.na(ADM1_CODE)) %>%
  transmute(adm1_name = adm1_name_gbd,
            adm1_code = ADM1_CODE,
            adm0_name = adm0_name)

# ---- Build GBD slice again (as before) ----
gbd_sub <- gbd_data %>%
  filter(
    measure == "Deaths",
    cause   == "Drowning",
    sex     == "Both",
    age     == "Age-standardized",
    metric  == "Rate"
  ) %>%
  transmute(
    adm0_name    = NA_character_,   # filled by crosswalk when available
    adm1_name    = location,
    year         = as.integer(year),
    rate_per100k = as.numeric(val)
  )

# ---- Crosswalk GBD → GAUL ADM1 code (priority: synonyms → L1 unique → L2 unique) ----
# 1) direct synonyms
cw_syn <- gbd_sub %>%
  distinct(adm1_name) %>%
  left_join(syn_patch, by = "adm1_name") %>%
  filter(!is.na(adm1_code)) %>%
  select(adm1_name, adm1_code, adm0_name)

# 2) GAUL L1 unique by ADM1 name only  (NO column clashes)
cw_l1 <- gbd_sub %>%
  distinct(adm1_name) %>%
  mutate(key_adm1_only = canon(adm1_name)) %>%
  left_join(
    gaul_l1_unique %>%
      select(key_adm1_only, ADM1_CODE, adm0_name),   # <-- only these 3
    by = "key_adm1_only"
  ) %>%
  transmute(
    adm1_name,                                        # from the left (GBD)
    adm1_code = as.character(ADM1_CODE),
    adm0_name                                         # from GAUL
  ) %>%
  filter(!is.na(adm1_code))

# 3) GAUL L2 rescue (match GBD name to ADM2 → parent ADM1)  (NO clashes)
cw_l2 <- gbd_sub %>%
  distinct(adm1_name) %>%
  mutate(key_adm2_only = canon(adm1_name)) %>%
  left_join(
    gaul_l2_unique %>%
      select(key_adm2_only, ADM1_CODE, adm0),         # <-- only these 3
    by = "key_adm2_only"
  ) %>%
  transmute(
    adm1_name,                                        # from the left (GBD)
    adm1_code = as.character(ADM1_CODE),
    adm0_name = adm0                                  # GAUL L2 row’s country
  ) %>%
  filter(!is.na(adm1_code))


# Stack with priority (keep first hit per name)
gbd_matched <- bind_rows(
  cw_syn %>% mutate(source="syn"),
  anti_join(cw_l1, cw_syn, by="adm1_name") %>% mutate(source="l1"),
  anti_join(cw_l2, bind_rows(cw_syn, cw_l1), by="adm1_name") %>% mutate(source="l2")
) %>%
  distinct(adm1_name, .keep_all = TRUE)

message("GBD names matched: ", nrow(gbd_matched), " / ", n_distinct(gbd_sub$adm1_name))

# Who is still unmatched?
gbd_unmatched <- gbd_sub %>%
  distinct(adm1_name) %>%
  anti_join(gbd_matched, by = "adm1_name")

message("Still unmatched: ", nrow(gbd_unmatched))
if (nrow(gbd_unmatched)) print(head(gbd_unmatched$adm1_name, 40))

# All files now present locally
csv_files <- list.files(
  "C:/Users/ryan_/Documents/R/india-surface-water/ee_exports",
  pattern = "^drowning_features_\\d{4}\\.csv$",
  full.names = TRUE
)
stopifnot(length(csv_files) > 0)

# --- Normalizer that understands the new bands ---
normalize_feature_cols <- function(df) {
  # Map EE reducer-suffixed names → canonical
  map_to <- c(
    "area_km2_sum"       = "area_km2",
    "water_any_km2_sum"  = "water_any_km2",
    "water_perm_km2_sum" = "water_perm_km2",
    "shoreline_km_sum"   = "shoreline_km",
    "pop_total_sum"      = "pop_total",
    "t_mean_c_mean"      = "t_mean_c",
    "hot_days_ge30_mean" = "hot_days_ge30",
    "precip_mm_mean"     = "precip_mm",
    "night_lights_mean"  = "night_lights",
    
    # NEW near-water population counts (arrive as *_sum from reduceRegions)
    "pop_near_any_100m_count_sum"  = "pop_near_any_100m_count",
    "pop_near_any_500m_count_sum"  = "pop_near_any_500m_count",
    "pop_near_perm_100m_count_sum" = "pop_near_perm_100m_count",
    "pop_near_perm_500m_count_sum" = "pop_near_perm_500m_count"
  )
  hit <- intersect(names(map_to), names(df))
  if (length(hit)) names(df)[match(hit, names(df))] <- unname(map_to[hit])
  
  # Keep a canonical column order (now includes the new counts + shares)
  canon <- c(
    "adm0_name","adm1_name","adm1_code","year",
    "area_km2","water_any_km2","water_any_share",
    "water_perm_km2","water_perm_share",
    "shoreline_km","shoreline_km_per_km2",
    "pop_total",
    "pop_near_any_100m_count","pop_near_any_500m_count",
    "pop_near_perm_100m_count","pop_near_perm_500m_count",
    "t_mean_c","hot_days_ge30","precip_mm","night_lights",
    # derived shares we’ll fill below
    "pop_near_any_100m_share","pop_near_any_500m_share",
    "pop_near_perm_100m_share","pop_near_perm_500m_share"
  )
  
  # Add any missing columns as NA, then subset/order
  for (c in setdiff(canon, names(df))) df[[c]] <- NA
  df <- df[, canon, drop = FALSE]
  
  # Types
  df <- df %>%
    dplyr::mutate(
      adm1_code = as.character(adm1_code),
      year      = as.integer(year)
    )
  
  # Robust share denominators
  pop_denom <- ifelse(is.finite(df$pop_total) & df$pop_total > 0, df$pop_total, NA_real_)
  
  # Fill the derived shares (clipped to [0,1])
  clip01 <- function(x) pmin(1, pmax(0, x))
  df$pop_near_any_100m_share  <- clip01(df$pop_near_any_100m_count  / pop_denom)
  df$pop_near_any_500m_share  <- clip01(df$pop_near_any_500m_count  / pop_denom)
  df$pop_near_perm_100m_share <- clip01(df$pop_near_perm_100m_count / pop_denom)
  df$pop_near_perm_500m_share <- clip01(df$pop_near_perm_500m_count / pop_denom)
  
  df
}


# --- Read + normalize all CSVs ---
feat_df_raw <- csv_files |>
  purrr::map(~ readr::read_csv(.x, show_col_types = FALSE)) |>
  purrr::map(normalize_feature_cols) |>
  dplyr::bind_rows()

# --- Engineer the NEW near-water shares (and keep the raw counts too) ---
feat_df <- feat_df_raw |>
  dplyr::mutate(
    # robust denominators
    pop_denom = dplyr::if_else(is.finite(pop_total) & pop_total > 0, pop_total, NA_real_),
    
    pop_near_any_100m_share  = pmin(1, pmax(0, pop_near_any_100m_count  / pop_denom)),
    pop_near_any_500m_share  = pmin(1, pmax(0, pop_near_any_500m_count  / pop_denom)),
    pop_near_perm_100m_share = pmin(1, pmax(0, pop_near_perm_100m_count / pop_denom)),
    pop_near_perm_500m_share = pmin(1, pmax(0, pop_near_perm_500m_count / pop_denom))
  ) |>
  dplyr::select(-pop_denom)

# Quick sanity checks
message("Rows: ", nrow(feat_df), "  years: ", dplyr::n_distinct(feat_df$year))
print(colSums(is.na(feat_df[, c(
  "pop_near_any_100m_count","pop_near_any_500m_count",
  "pop_near_perm_100m_count","pop_near_perm_500m_count",
  "pop_near_any_100m_share","pop_near_any_500m_share",
  "pop_near_perm_100m_share","pop_near_perm_500m_share"
)])))

feat_df <- csv_files |>
  purrr::map(~ readr::read_csv(.x, show_col_types = FALSE)) |>
  purrr::map(normalize_feature_cols) |>
  dplyr::bind_rows()

colSums(is.na(feat_df[, c(
  "pop_near_any_100m_count","pop_near_any_500m_count",
  "pop_near_perm_100m_count","pop_near_perm_500m_count",
  "pop_near_any_100m_share","pop_near_any_500m_share",
  "pop_near_perm_100m_share","pop_near_perm_500m_share"
)]))



#############################################################################
## Join to GBD and model
#############################################################################

# Attach ADM1 codes to all GBD rows via the new crosswalk
gbd_join <- gbd_sub %>%
  left_join(gbd_matched %>% select(adm1_name, adm1_code, adm0_name), by = "adm1_name") %>%
  filter(!is.na(adm1_code)) %>%
  mutate(adm1_code = as.character(adm1_code))

# Join to EE features on (adm1_code, year)
dat <- gbd_join %>%
  inner_join(feat_df, by = c("adm1_code","year"))

cat("Joined rows:", nrow(dat), "\n")
cat("# ADM1:", dplyr::n_distinct(dat$adm1_code),
    "  # years:", dplyr::n_distinct(dat$year), "\n")

# Response
dat <- dat %>%
  mutate(y = log(pmax(rate_per100k, 0) + 1e-6))

#########################################################################
## Modelling
########################################################################

library(glmnet)

# Build feature frame (any + permanence ratio + near-water shares)
F2 <- dat %>%
  dplyr::mutate(
    water_perm_ratio = water_perm_share / pmax(water_any_share, 1e-9),
    log_pop          = log(pmax(pop_total, 1))
  ) %>%
  dplyr::transmute(
    water_any_share, water_perm_ratio,
    pop_near_any_100m_share, pop_near_any_500m_share,
    shoreline_km_per_km2, t_mean_c, hot_days_ge30, precip_mm, night_lights, log_pop
  )

# Median-impute numerics (simple & robust)
F2[] <- lapply(F2, function(v){
  v[!is.finite(v)] <- NA_real_
  m <- suppressWarnings(median(v, na.rm = TRUE)); if (!is.finite(m)) m <- 0
  v[is.na(v)] <- m
  v
})

y  <- dat$y
X2 <- as.matrix(F2)

set.seed(42)
cv2 <- cv.glmnet(X2, y, alpha = 0.5, family = "gaussian", standardize = TRUE)
cat("RMSE(log rate) with near-water:", sqrt(min(cv2$cvm)), "\n")
as.matrix(coef(cv2, s = "lambda.min"))


###########################################################################

feat_base <- dat %>%
  dplyr::mutate(
    water_perm_ratio = water_perm_share / pmax(water_any_share, 1e-9),
    log_pop          = log(pmax(pop_total, 1))
  ) %>%
  dplyr::transmute(
    water_any_share, water_perm_ratio,
    pop_near_any_100m_share, pop_near_any_500m_share,
    shoreline_km_per_km2, t_mean_c, hot_days_ge30, precip_mm, night_lights, log_pop,
    country = adm0_name, year = factor(year)
  ) %>%
  {   # median-impute numerics
    df <- .
    df[] <- lapply(df, function(v){
      if (is.numeric(v)) {
        v[!is.finite(v)] <- NA_real_
        m <- suppressWarnings(median(v, na.rm = TRUE)); if (!is.finite(m)) m <- 0
        v[is.na(v)] <- m
      }
      v
    })
    df
  }

X_fe <- model.matrix(
  ~ water_any_share + water_perm_ratio +
    pop_near_any_100m_share + pop_near_any_500m_share +
    shoreline_km_per_km2 + t_mean_c + hot_days_ge30 + precip_mm + night_lights + log_pop +
    country + year - 1,
  data = feat_base
)

y <- dat$y
is_dummy <- grepl("^(country|year)", colnames(X_fe))
pf <- ifelse(is_dummy, 0, 1)

set.seed(1)
gid     <- as.integer(as.factor(feat_base$country))
foldmap <- sample.int(5, length(unique(gid)), replace = TRUE)
foldid  <- foldmap[gid]

set.seed(42)
cv_fe <- cv.glmnet(X_fe, y, alpha = 0.5, family = "gaussian",
                   standardize = TRUE, foldid = foldid, penalty.factor = pf)
cat("Blocked-CV RMSE with FE + near-water:", sqrt(min(cv_fe$cvm)), "\n")

#########################################################################

library(splines)

# ----------------------------------------------------
# 2) Pre-fit spline *specs* (robust) using feat_base
# ----------------------------------------------------
mk_spline_spec <- function(x, df = 3, min_unique = 6) {
  xf <- x[is.finite(x)]
  # too few distinct values? -> linear fallback (no spline)
  if (length(unique(xf)) < min_unique) {
    return(list(type = "linear"))
  }
  basis <- ns(xf, df = df)
  list(
    type = "spline",
    df   = df,
    knots = attr(basis, "knots"),
    Boundary.knots = attr(basis, "Boundary.knots"),
    intercept = isTRUE(attr(basis, "intercept"))
  )
}

apply_spec <- function(x, spec) {
  if (identical(spec$type, "linear")) {
    # return 1-column matrix for a linear term
    return(matrix(x, ncol = 1))
  }
  ns(x,
     df = spec$df,
     knots = spec$knots,
     Boundary.knots = spec$Boundary.knots,
     intercept = spec$intercept)
}

# Build specs from *feat_base* (these columns exist)
S_any   <- mk_spline_spec(feat_base$water_any_share,   df = 3)
S_ratio <- mk_spline_spec(feat_base$water_perm_ratio,  df = 3)
S_t     <- mk_spline_spec(feat_base$t_mean_c,          df = 3)
S_nl    <- mk_spline_spec(feat_base$night_lights,      df = 3)

# -----------------------------------------------
# 3) Build the portable design matrix and fit EN
# -----------------------------------------------
X_portable <- cbind(
  apply_spec(feat_base$water_any_share,   S_any),
  apply_spec(feat_base$water_perm_ratio,  S_ratio),
  apply_spec(feat_base$t_mean_c,          S_t),
  apply_spec(feat_base$night_lights,      S_nl),
  pop_near_any_100m_share = feat_base$pop_near_any_100m_share,
  pop_near_any_500m_share = feat_base$pop_near_any_500m_share,
  precip_mm               = feat_base$precip_mm,
  hot_days_ge30           = feat_base$hot_days_ge30,
  log_pop                 = feat_base$log_pop,
  shoreline_km_per_km2    = feat_base$shoreline_km_per_km2
)

set.seed(42)
cv_port <- cv.glmnet(X_portable, y, alpha = 0.5, family = "gaussian", standardize = TRUE)
cat("Portable RMSE (lambda.min):", sqrt(min(cv_port$cvm)), "\n")

# ---------------------------------------------------------
# 4) PDPs (SAFE): reuse saved specs; linear fallback ok
# ---------------------------------------------------------
num_med <- function(v) median(v[is.finite(v)], na.rm = TRUE)

pdp_curve <- function(xvar, grid = NULL) {
  stopifnot(xvar %in% c("water_any_share","water_perm_ratio","t_mean_c",
                        "night_lights","pop_near_any_100m_share","pop_near_any_500m_share"))
  fb <- feat_base
  
  # default grid
  v <- fb[[xvar]]
  if (is.null(grid)) {
    grid <- seq(quantile(v, 0.05, na.rm = TRUE),
                quantile(v, 0.95, na.rm = TRUE), length.out = 50)
  }
  
  # medians
  med <- lapply(fb, num_med)
  build_row <- function(xval) {
    anyB   <- apply_spec(if (xvar=="water_any_share")   xval else med$water_any_share,   S_any)
    ratioB <- apply_spec(if (xvar=="water_perm_ratio")  xval else med$water_perm_ratio,  S_ratio)
    tB     <- apply_spec(if (xvar=="t_mean_c")          xval else med$t_mean_c,          S_t)
    nlB    <- apply_spec(if (xvar=="night_lights")      xval else med$night_lights,      S_nl)
    
    p100   <- if (xvar=="pop_near_any_100m_share") xval else med$pop_near_any_100m_share
    p500   <- if (xvar=="pop_near_any_500m_share") xval else med$pop_near_any_500m_share
    
    cbind(anyB, ratioB, tB, nlB,
          pop_near_any_100m_share = p100,
          pop_near_any_500m_share = p500,
          precip_mm               = med$precip_mm,
          hot_days_ge30           = med$hot_days_ge30,
          log_pop                 = med$log_pop,
          shoreline_km_per_km2    = med$shoreline_km_per_km2)
  }
  
  Xg <- do.call(rbind, lapply(grid, build_row))
  yhat <- as.numeric(predict(cv_port, newx = Xg, s = "lambda.min"))
  tibble(x = grid, yhat = yhat)
}

# Example PDPs
p_any   <- pdp_curve("water_any_share")
p_ratio <- pdp_curve("water_perm_ratio")
p_p100  <- pdp_curve("pop_near_any_100m_share")
p_p500  <- pdp_curve("pop_near_any_500m_share")

#########################################################################

summary(feat_df$pop_near_any_100m_share)
summary(feat_df$pop_near_any_500m_share)

cor(dat$water_any_share, dat$pop_near_any_100m_share, use="complete.obs")
cor(dat$pop_near_any_100m_share, dat$pop_near_any_500m_share, use="complete.obs")


############################
### UNTESTED#####
####################################

## Low collinearity alternative

library(dplyr); library(glmnet)

dat2 <- gbd_sub %>%
  left_join(gbd_matched %>% select(adm1_name, adm1_code, adm0_name), by="adm1_name") %>%
  filter(!is.na(adm1_code)) %>%
  mutate(adm1_code = as.character(adm1_code)) %>%
  inner_join(feat_df, by = c("adm1_code","year")) %>%
  mutate(
    y = log(pmax(rate_per100k, 0) + 1e-6),
    water_perm_ratio = water_perm_share / pmax(water_any_share, 1e-9),
    log_pop = log(pmax(pop_total, 1))
  )

# Choose a single near-water exposure
nr_cor <- with(dat2, cor(pop_near_any_100m_share, pop_near_any_500m_share, use="complete.obs"))
use_100m <- is.na(nr_cor) || nr_cor > 0.98

feat_keep <- c("water_any_share","water_perm_ratio",
               if (use_100m) "pop_near_any_100m_share" else "pop_near_any_500m_share",
               "shoreline_km_per_km2","t_mean_c","hot_days_ge30","precip_mm","night_lights","log_pop")

F <- dat2 %>% transmute(across(all_of(feat_keep), as.numeric))
# median-impute
F[] <- lapply(F, function(v){ v[!is.finite(v)] <- NA_real_; m <- suppressWarnings(median(v, na.rm=TRUE)); if(!is.finite(m)) m <- 0; v[is.na(v)] <- m; v })
X <- as.matrix(F); y <- dat2$y

set.seed(42)
cv_main <- cv.glmnet(X, y, alpha = 0.8, family = "gaussian", standardize = TRUE)  # L1-heavier to fight collinearity
cat("Random-CV RMSE:", sqrt(min(cv_main$cvm)), "\n")
print(as.matrix(coef(cv_main, s = "lambda.min")))

#########################################################################
## Country blocked CV
#########################################################################

# country-blocked folds
set.seed(1)
cid      <- as.integer(as.factor(dat2$adm0_name))
fold_map <- sample.int(5, length(unique(cid)), replace = TRUE)
foldid   <- fold_map[cid]

set.seed(42)
cv_blk <- cv.glmnet(X, y, alpha = 0.8, family = "gaussian", standardize = TRUE, foldid = foldid)
cat("Country-blocked RMSE:", sqrt(min(cv_blk$cvm)), "\n")

# OOF predictions at lambda.min
# cv.glmnet gives mean cv curve; to get OOF per-row, refit per fold:
get_oof <- function(X, y, foldid, alpha = 0.8) {
  lam <- cv_blk$lambda.min
  yhat <- rep(NA_real_, nrow(X))
  for (k in sort(unique(foldid))) {
    idx_te <- which(foldid == k); idx_tr <- which(foldid != k)
    fit_k <- glmnet(X[idx_tr, , drop=FALSE], y[idx_tr], alpha = alpha, family = "gaussian", standardize = TRUE, lambda = lam)
    yhat[idx_te] <- as.numeric(predict(fit_k, newx = X[idx_te, , drop=FALSE], s = lam))
  }
  yhat
}
yhat_oof <- get_oof(X, y, foldid, alpha = 0.8)

# per-country RMSE, n
by_cty <- tibble(country = dat2$adm0_name, y, yhat = yhat_oof) %>%
  group_by(country) %>%
  summarise(n = n(), rmse = sqrt(mean((y - yhat)^2, na.rm = TRUE)), .groups = "drop") %>%
  arrange(desc(rmse))

cat("Worst 15 countries (OOF RMSE):\n"); print(head(by_cty, 15))
cat("Best 15 countries (OOF RMSE):\n");  print(tail(by_cty, 15))

#########################################################################
## Colliearity diagnostics
#########################################################################

# simple correlations
C <- cor(F, use = "pairwise.complete.obs")
print(round(C, 2))

# crude VIF-like check using lm on standardized features
Fs <- as.data.frame(scale(F))
vif_like <- function(D) {
  sapply(names(D), function(j) {
    mj <- lm(D[[j]] ~ . , data = D[, setdiff(names(D), j), drop=FALSE])
    1 / (1 - summary(mj)$r.squared + 1e-9)
  })
}
print(sort(vif_like(Fs)), digits = 3)

#########################################################################
## Predict
#########################################################################
#########################################################################
## Predict
#########################################################################
#########################################################################
## Predict
#########################################################################

suppressPackageStartupMessages({
  library(dplyr); library(glmnet); library(splines); library(tidyr); library(tibble)
})

## =========================
## 0) Preliminaries
## =========================

# Choose one proximity feature to avoid perfect collinearity
dat <- dat %>%
  mutate(
    water_perm_ratio = water_perm_share / pmax(water_any_share, 1e-9),
    log_pop          = log(pmax(pop_total, 1)),
    prox_100m        = pop_near_any_100m_share   # <- keep 100m only
  )

# Minimal feature set for a robust portable model
portable_vars <- c("water_any_share","water_perm_ratio",
                   "t_mean_c","night_lights","precip_mm","hot_days_ge30",
                   "log_pop","prox_100m")

# Median-impute numerics
median_impute <- function(df){
  df[] <- lapply(df, function(v){
    if (is.numeric(v)) {
      v[!is.finite(v)] <- NA_real_
      m <- suppressWarnings(median(v, na.rm = TRUE)); if(!is.finite(m)) m <- 0
      v[is.na(v)] <- m
    }
    v
  })
  df
}

## =========================
## 1) Train "portable" model
## =========================

feat_base <- dat %>%
  select(adm0_name, adm1_name, adm1_code, year, all_of(portable_vars)) %>%
  median_impute()

# Spline specs (saved so you can project new data safely)
mk_spec <- function(x, df=3, min_unique=6){
  xf <- x[is.finite(x)]
  if (length(unique(xf)) < min_unique) return(list(type="linear"))
  b <- ns(xf, df=df)
  list(type="spline", df=df,
       knots=attr(b,"knots"),
       Boundary.knots=attr(b,"Boundary.knots"),
       intercept=isTRUE(attr(b,"intercept")))
}
apply_spec <- function(x, spec){
  if (identical(spec$type,"linear")) return(matrix(x, ncol=1))
  ns(x, df=spec$df, knots=spec$knots,
     Boundary.knots=spec$Boundary.knots,
     intercept=spec$intercept)
}

S_any   <- mk_spec(feat_base$water_any_share,  df=3)
S_ratio <- mk_spec(feat_base$water_perm_ratio, df=3)
S_t     <- mk_spec(feat_base$t_mean_c,         df=3)
S_nl    <- mk_spec(feat_base$night_lights,     df=3)

X_portable <- cbind(
  apply_spec(feat_base$water_any_share,  S_any),
  apply_spec(feat_base$water_perm_ratio, S_ratio),
  apply_spec(feat_base$t_mean_c,         S_t),
  apply_spec(feat_base$night_lights,     S_nl),
  precip_mm     = feat_base$precip_mm,
  hot_days_ge30 = feat_base$hot_days_ge30,
  log_pop       = feat_base$log_pop,
  prox_100m     = feat_base$prox_100m
)
y <- dat$y

set.seed(42)
cv_port <- cv.glmnet(X_portable, y, alpha=.5, family="gaussian", standardize=TRUE)
sigma_hat <- sqrt(min(cv_port$cvm))  # CV RMSE on log scale

portable_bundle <- list(
  cv=cv_port, sigma=sigma_hat,
  specs=list(S_any=S_any, S_ratio=S_ratio, S_t=S_t, S_nl=S_nl),
  vars=portable_vars
)

############################################################################
## Country blocked CV (who fits poorly)
############################################################################
# Build FE design with country & year dummies (unpenalized)
X_fe <- model.matrix(
  ~ apply_spec(feat_base$water_any_share,  S_any) +
    apply_spec(feat_base$water_perm_ratio, S_ratio) +
    apply_spec(feat_base$t_mean_c,         S_t) +
    apply_spec(feat_base$night_lights,     S_nl) +
    precip_mm + hot_days_ge30 + log_pop + prox_100m +
    factor(adm0_name) + factor(year) - 1
)

is_dummy <- grepl("^factor\\(adm0_name\\)|^factor\\(year\\)", colnames(X_fe))
pf <- ifelse(is_dummy, 0, 1)

# country-blocked folds
set.seed(1)
gid <- as.integer(as.factor(dat$adm0_name))
foldmap <- sample.int(5, length(unique(gid)), replace=TRUE)
foldid  <- foldmap[gid]

set.seed(42)
cv_fe <- cv.glmnet(X_fe, y, alpha=.5, family="gaussian",
                   standardize=TRUE, foldid=foldid, penalty.factor=pf)
rmse_blk <- sqrt(min(cv_fe$cvm))

cat("Blocked-CV RMSE with FE:", rmse_blk, "\n")

# Per-country RMSE using portable model predictions (harder, more honest)
pred_port <- as.numeric(predict(cv_port, newx = X_portable, s="lambda.min"))
resid     <- y - pred_port
by_country <- tibble(country=dat$adm0_name, resid=resid) %>%
  group_by(country) %>%
  summarise(n=n(), rmse=sqrt(mean(resid^2)), .groups="drop") %>%
  arrange(desc(rmse))
print(head(by_country, 20))



############################################################################
## Exosure inedx (over/under performance)
############################################################################
# Build exposure-only linear predictor from the *portable* model
# Keep columns that correspond to water_any_share, water_perm_ratio, prox_100m
keep_cols <- grepl("apply_spec\\(feat_base\\$water_any_share|apply_spec\\(feat_base\\$water_perm_ratio|prox_100m", colnames(X_portable))
beta <- as.numeric(coef(cv_port, s="lambda.min"))  # includes intercept
beta0 <- beta[1]; b <- beta[-1]

expo_lp <- beta0 + drop(X_portable[, keep_cols, drop=FALSE] %*% b[keep_cols])

# Country-level residual vs exposure
country_perf <- tibble(
  country = dat$adm0_name,
  y = y,
  expo_lp = expo_lp
) %>%
  group_by(country) %>%
  summarise(
    mean_obs  = mean(y),
    mean_expo = mean(expo_lp),
    residual  = mean(y - expo_lp),
    .groups="drop"
  ) %>%
  arrange(residual)  # most negative = better-than-expected given exposure
print(country_perf, n=Inf)


############################################################################
## Per country calibration (GBD data)
############################################################################
# Portable predictions on the training data
yhat_port <- pred_port

# Country-specific intercept shift: delta_c = mean(y_obs - yhat) in that country
raw_shift <- tibble(country=dat$adm0_name, err=y - yhat_port) %>%
  group_by(country) %>% summarise(n=n(), delta=mean(err), .groups="drop")

# Shrinkage toward 0 (global): w = n/(n+k)
k <- 50  # tune; larger k -> more shrinkage
raw_shift <- raw_shift %>%
  mutate(weight = n/(n + k),
         delta_shrunk = weight * delta)

country_shift <- raw_shift %>% select(country, delta_shrunk)

# Convenience function for calibration
calibrate_country <- function(country_vec, yhat_vec, shift_tbl){
  adj <- shift_tbl$delta_shrunk[match(country_vec, shift_tbl$country)]
  adj[is.na(adj)] <- 0
  yhat_vec + adj
}

# Example: calibrated preds on training set
yhat_calib <- calibrate_country(dat$adm0_name, yhat_port, country_shift)
cat("Portable RMSE:", sqrt(mean((y - yhat_port)^2)),
    " | Calibrated RMSE:", sqrt(mean((y - yhat_calib)^2)), "\n")



############################################################################
## Predict on new EE CSVs (with proximity + optional calibration)
############################################################################

# Normalizer for new EE CSVs (your earlier helper, extended to add prox_100m)
normalize_feature_cols <- function(df) {
  # rename reducer suffixes if present
  map_to <- c(
    "area_km2_sum"       = "area_km2",
    "water_any_km2_sum"  = "water_any_km2",
    "water_perm_km2_sum" = "water_perm_km2",
    "shoreline_km_sum"   = "shoreline_km",
    "pop_total_sum"      = "pop_total",
    "t_mean_c_mean"      = "t_mean_c",
    "hot_days_ge30_mean" = "hot_days_ge30",
    "precip_mm_mean"     = "precip_mm",
    "night_lights_mean"  = "night_lights"
  )
  hit <- intersect(names(map_to), names(df))
  if (length(hit)) names(df)[match(hit, names(df))] <- unname(map_to[hit])
  
  canon <- c("adm0_name","adm1_name","adm1_code","year",
             "area_km2","water_any_km2","water_any_share",
             "water_perm_km2","water_perm_share",
             "shoreline_km","shoreline_km_per_km2",
             "pop_total","t_mean_c","hot_days_ge30","precip_mm","night_lights",
             # proximity counts (we recompute shares here)
             "pop_near_any_100m_count","pop_near_perm_100m_count"
  )
  for (c in setdiff(canon, names(df))) df[[c]] <- NA
  df$adm1_code <- as.character(df$adm1_code); df$year <- as.integer(df$year)
  
  # recompute proximity share from counts/pop
  df <- df %>%
    mutate(
      pop_denom   = ifelse(is.finite(pop_total) & pop_total > 0, pop_total, NA_real_),
      prox_100m   = pmin(1, pmax(0, pop_near_any_100m_count / pop_denom))
    ) %>%
    select(-pop_denom)
  
  df
}

build_portable_matrix <- function(df, bundle){
  df <- df %>%
    mutate(
      water_perm_ratio = water_perm_share / pmax(water_any_share, 1e-9),
      log_pop          = log(pmax(pop_total, 1))
    )
  df <- median_impute(df)
  
  with(bundle$specs, {
    cbind(
      apply_spec(df$water_any_share,   S_any),
      apply_spec(df$water_perm_ratio,  S_ratio),
      apply_spec(df$t_mean_c,          S_t),
      apply_spec(df$night_lights,      S_nl),
      precip_mm     = df$precip_mm,
      hot_days_ge30 = df$hot_days_ge30,
      log_pop       = df$log_pop,
      prox_100m     = df$prox_100m
    )
  })
}

predict_from_ee <- function(csv_paths, bundle, lambda=c("lambda.min","lambda.1se"),
                            calib_shift_tbl=NULL, country_filter=NULL, region_filter=NULL,
                            ci=0.90){
  lambda <- match.arg(lambda)
  feat_df <- csv_paths %>%
    lapply(\(p) readr::read_csv(p, show_col_types=FALSE)) %>%
    lapply(normalize_feature_cols) %>%
    bind_rows()
  
  if (!is.null(country_filter)) feat_df <- feat_df %>% filter(adm0_name %in% country_filter)
  if (!is.null(region_filter))  feat_df <- feat_df %>% filter(adm1_name %in% region_filter | adm1_code %in% region_filter)
  if (!nrow(feat_df)) return(tibble())
  
  Xnew  <- build_portable_matrix(feat_df, bundle)
  yhat  <- as.numeric(predict(bundle$cv, newx=Xnew, s=lambda))
  
  # optional per-country calibration
  if (!is.null(calib_shift_tbl) && nrow(calib_shift_tbl)) {
    yhat <- calibrate_country(feat_df$adm0_name, yhat, calib_shift_tbl)
  }
  
  z  <- qnorm((1+ci)/2)
  lo <- yhat - z*bundle$sigma
  hi <- yhat + z*bundle$sigma
  inv <- function(x) pmax(exp(x) - 1e-6, 0)
  
  tibble(
    adm0_name = feat_df$adm0_name,
    adm1_name = feat_df$adm1_name,
    adm1_code = feat_df$adm1_code,
    year      = feat_df$year,
    pred_log  = yhat,
    pred_rate_per100k = inv(yhat),
    lo_rate_per100k   = inv(lo),
    hi_rate_per100k   = inv(hi)
  )
}

# Example:
# csvs <- list.files(local_export_dir, "^drowning_features_\\d{4}\\.csv$", full.names=TRUE)
# pred_global   <- predict_from_ee(csvs, portable_bundle, lambda="lambda.min")
# pred_calib    <- predict_from_ee(csvs, portable_bundle, calib_shift_tbl=country_shift)
# top10_kenya <- pred_calib %>% filter(adm0_name=="Kenya") %>% group_by(year) %>%
#                  slice_max(order_by = pred_rate_per100k, n=10) %>% arrange(year, desc(pred_rate_per100k))







































############################## OLD CODE ######################################

##########################################################################
## Predict
##########################################################################
##########################################################################
## Predict
##########################################################################
##########################################################################
## Predict
##########################################################################

## ===========================
## 1) Train portable model
## ===========================
library(dplyr)
library(splines)
library(glmnet)
library(readr)
library(tibble)

# Start from your joined table 'dat'
# Build the deployment-ready feature frame (no FE)
feat_base <- dat %>%
  mutate(
    water_perm_ratio    = water_perm_share / pmax(water_any_share, 1e-9),
    log_pop             = log(pmax(pop_total, 1))
  ) %>%
  transmute(
    adm0_name, adm1_name, adm1_code, year,
    water_any_share, water_perm_ratio,
    t_mean_c, night_lights, precip_mm, hot_days_ge30, log_pop
  )

# Simple median impute for numerics
median_impute <- function(df){
  df[] <- lapply(df, function(v){
    if (is.numeric(v)) {
      v[!is.finite(v)] <- NA_real_
      m <- suppressWarnings(median(v, na.rm=TRUE)); if(!is.finite(m)) m <- 0
      v[is.na(v)] <- m
    }
    v
  })
  df
}
feat_base <- median_impute(feat_base)

# Natural spline bases trained on the full *training* distribution
s_any   <- ns(feat_base$water_any_share,  df = 3)
s_ratio <- ns(feat_base$water_perm_ratio, df = 3)
s_t     <- ns(feat_base$t_mean_c,         df = 3)
s_nl    <- ns(feat_base$night_lights,     df = 3)

# Build portable design matrix
X_portable <- cbind(
  ANY   = s_any,
  RATIO = s_ratio,
  TEMP  = s_t,
  NL    = s_nl,
  precip_mm     = feat_base$precip_mm,
  hot_days_ge30 = feat_base$hot_days_ge30,
  log_pop       = feat_base$log_pop
)

y <- dat$y  # log(rate + 1e-6)

set.seed(42)
cv_port <- cv.glmnet(X_portable, y, alpha=0.5, family="gaussian", standardize=TRUE)
sigma_hat <- sqrt(min(cv_port$cvm))  # CV RMSE on log-scale

# Save a self-contained bundle
model_bundle <- list(
  cv = cv_port,
  sigma = sigma_hat,
  # spline objects + training ranges for sanity checks
  s_any = s_any, s_ratio = s_ratio, s_t = s_t, s_nl = s_nl,
  train_ranges = list(
    water_any_share   = quantile(feat_base$water_any_share,   c(.05,.95), na.rm=TRUE),
    water_perm_ratio  = quantile(feat_base$water_perm_ratio,  c(.05,.95), na.rm=TRUE),
    t_mean_c          = quantile(feat_base$t_mean_c,          c(.05,.95), na.rm=TRUE),
    night_lights      = quantile(feat_base$night_lights,      c(.05,.95), na.rm=TRUE),
    precip_mm         = quantile(feat_base$precip_mm,         c(.05,.95), na.rm=TRUE),
    hot_days_ge30     = quantile(feat_base$hot_days_ge30,     c(.05,.95), na.rm=TRUE),
    log_pop           = quantile(feat_base$log_pop,           c(.05,.95), na.rm=TRUE)
  )
)
# saveRDS(model_bundle, "portable_drown_model.rds")





## ===========================
## 2) Predict on new EE CSV(s)
## ===========================
normalize_feature_cols <- function(df) {
  # map reducer suffixes if present
  map_to <- c(
    "area_km2_sum"       = "area_km2",
    "water_any_km2_sum"  = "water_any_km2",
    "water_perm_km2_sum" = "water_perm_km2",
    "shoreline_km_sum"   = "shoreline_km",
    "pop_total_sum"      = "pop_total",
    "t_mean_c_mean"      = "t_mean_c",
    "hot_days_ge30_mean" = "hot_days_ge30",
    "precip_mm_mean"     = "precip_mm",
    "night_lights_mean"  = "night_lights"
  )
  hit <- intersect(names(map_to), names(df))
  if (length(hit)) names(df)[match(hit, names(df))] <- unname(map_to[hit])
  
  canon <- c("adm0_name","adm1_name","adm1_code","year",
             "area_km2","water_any_km2","water_any_share",
             "water_perm_km2","water_perm_share",
             "shoreline_km","shoreline_km_per_km2",
             "pop_total","t_mean_c","hot_days_ge30","precip_mm","night_lights")
  for (c in setdiff(canon, names(df))) df[[c]] <- NA
  df <- df[, canon, drop = FALSE]
  df$adm1_code <- as.character(df$adm1_code)
  df$year      <- as.integer(df$year)
  df
}

build_portable_matrix <- function(df, bundle){
  df <- df %>%
    mutate(
      water_perm_ratio = water_perm_share / pmax(water_any_share, 1e-9),
      log_pop          = log(pmax(pop_total, 1))
    )
  df <- median_impute(df)
  
  X <- cbind(
    ANY   = predict(bundle$s_any,   df$water_any_share),
    RATIO = predict(bundle$s_ratio, df$water_perm_ratio),
    TEMP  = predict(bundle$s_t,     df$t_mean_c),
    NL    = predict(bundle$s_nl,    df$night_lights),
    precip_mm     = df$precip_mm,
    hot_days_ge30 = df$hot_days_ge30,
    log_pop       = df$log_pop
  )
  X
}

predict_from_ee <- function(csv_paths, bundle, country = NULL, region = NULL,
                            lambda = c("lambda.min","lambda.1se"),
                            ci = 0.95) {
  lambda <- match.arg(lambda)
  # 1) read + normalize
  feat_df <- csv_paths %>%
    lapply(\(p) readr::read_csv(p, show_col_types = FALSE)) %>%
    lapply(normalize_feature_cols) %>%
    bind_rows()
  
  # 2) subset if requested
  if (!is.null(country)) {
    feat_df <- feat_df %>% filter(.data$adm0_name %in% country)
  }
  if (!is.null(region)) {
    # region can be adm1_name or codes
    feat_df <- feat_df %>%
      filter(adm1_name %in% region | adm1_code %in% region)
  }
  if (!nrow(feat_df)) return(tibble())
  
  # 3) design matrix + predict
  Xnew <- build_portable_matrix(feat_df, bundle)
  yhat <- as.numeric(predict(bundle$cv, newx = Xnew, s = lambda))
  # simple normal-theory band on log scale using CV RMSE
  z <- qnorm((1 + ci)/2)
  lo <- yhat - z*bundle$sigma
  hi <- yhat + z*bundle$sigma
  
  # back-transform to rate per 100k (remember training used log(rate + 1e-6))
  inv <- function(x) pmax(exp(x) - 1e-6, 0)
  tibble(
    adm0_name = feat_df$adm0_name,
    adm1_name = feat_df$adm1_name,
    adm1_code = feat_df$adm1_code,
    year      = feat_df$year,
    pred_log  = yhat,
    pred_rate_per100k = inv(yhat),
    lo_rate_per100k   = inv(lo),
    hi_rate_per100k   = inv(hi)
  )
}


# 1) Fit once (done above), then:
# model_bundle <- readRDS("portable_drown_model.rds")

# 2) Predict for a single country (all years), e.g., “Kenya”
csvs <- list.files(local_export_dir, pattern="^drowning_features_\\d{4}\\.csv$", full.names=TRUE)
pred_ke <- predict_from_ee(csvs, model_bundle, country = "Kenya", lambda = "lambda.min", ci = 0.80)

# 3) Predict for specific regions (mix of names or GAUL codes)
pred_some <- predict_from_ee(csvs, model_bundle,
                             country = c("India","Pakistan"),
                             region  = c("Maharashtra","Azad Jammu and Kashmir","1547"),  # example code
                             lambda = "lambda.1se")

# 4) Top-N high-risk regions per country/year
pred_ke %>%
  group_by(year) %>%
  slice_max(order_by = pred_rate_per100k, n = 10) %>%
  arrange(year, desc(pred_rate_per100k))

pdp_curve <- function(bundle, base_df, xvar, grid = NULL){
  stopifnot(xvar %in% c("water_any_share","water_perm_ratio","t_mean_c","night_lights"))
  med <- function(v) median(v[is.finite(v)], na.rm=TRUE)
  
  # medians for linear terms
  p_med  <- med(base_df$precip_mm)
  h_med  <- med(base_df$hot_days_ge30)
  lp_med <- med(base_df$log_pop)
  
  v <- base_df[[xvar]]
  if (is.null(grid)) grid <- seq(quantile(v, .05, na.rm=TRUE), quantile(v, .95, na.rm=TRUE), length.out=40)
  
  build_row <- function(xval){
    anyB   <- predict(bundle$s_any,   if (xvar=="water_any_share")  xval else med(base_df$water_any_share))
    ratioB <- predict(bundle$s_ratio, if (xvar=="water_perm_ratio") xval else med(base_df$water_perm_ratio))
    tB     <- predict(bundle$s_t,     if (xvar=="t_mean_c")         xval else med(base_df$t_mean_c))
    nlB    <- predict(bundle$s_nl,    if (xvar=="night_lights")     xval else med(base_df$night_lights))
    cbind(ANY=anyB, RATIO=ratioB, TEMP=tB, NL=nlB,
          precip_mm=p_med, hot_days_ge30=h_med, log_pop=lp_med)
  }
  Xg <- do.call(rbind, lapply(grid, build_row))
  yhat <- as.numeric(predict(bundle$cv, newx = Xg, s = "lambda.min"))
  tibble(x = grid, yhat = yhat)
}

