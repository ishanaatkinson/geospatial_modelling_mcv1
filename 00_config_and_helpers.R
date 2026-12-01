## =============================================================================
## 00_config_and_helpers.R
##
## Shared config and helper functions for the MCV1 spatiotemporal modelling
## pipeline (scripts 11.0 - 17.0). Source this at the top of every other script:
##
##     source("00_config_and_helpers.R")
##
## Only defines constants, paths and small functions - no models are fitted
## here. Check everything marked "EDIT ME" before running the pipeline.
## =============================================================================

## ---- 0. Packages ------------------------------------------------------------
## Not auto-installed. INLA is not on CRAN: https://www.r-inla.org/download-install
suppressPackageStartupMessages({
  library(terra)      # raster IO, resample, reproject, distance, rasterize
  library(sf)          # vector data (GADM boundaries, ACLED points, DHS clusters)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(purrr)
  library(data.table)
  library(INLA)
  library(ggplot2)
  library(tibble)
})

## ---- 1. Countries and study period -------------------------------------------
## EDIT ME: ISO3 codes must match the g2Covariates_raw folder names
COUNTRIES <- c("AGO", "MLI", "MOZ", "MWI", "NGA", "SEN", "TZA", "ZMB")

COUNTRY_NAMES <- c(
  AGO = "Angola", MLI = "Mali", MOZ = "Mozambique", MWI = "Malawi",
  NGA = "Nigeria", SEN = "Senegal", TZA = "Tanzania", ZMB = "Zambia"
)

## Birth-year cohorts and covariate years outside this range are dropped
STUDY_YEARS <- 2000:2025

## Covariates joined to both the cluster data and the prediction grid share the
## same name, prefixed cl_env_ (otherwise the grid lookups return all-NA)
cl_env_name <- function(short_name) paste0("cl_env_", short_name)

## ---- 2. Folder layout ---------------------------------------------------------
## EDIT ME: set the project root for each machine; all other paths derive from it

# Pick the root folder depending on which computer this is running on
if (.Platform$OS.type == "windows") {
  
  # Windows laptop
  MEASLES_ROOT <- file.path(
    "C:/Users/Ishana/OneDrive - University College London",
    "Documents/YEAR 1/PhD/MEASLES PROJECT"
  )
  
} else {
  
  # UCL Linux cluster
  MEASLES_ROOT <- path.expand("~/MEASLES PROJECT")
  
}

# Code/project folder and data folder both sit under the same root
PROJECT_ROOT <- file.path(
  MEASLES_ROOT,
  "CODE",
  "Paper 1 - Covid modelling"
)

DATA_ROOT <- MEASLES_ROOT

# Stop early if either location is missing
if (!dir.exists(PROJECT_ROOT)) {
  stop("Project folder not found: ", PROJECT_ROOT)
}

if (!dir.exists(DATA_ROOT)) {
  stop("Data root folder not found: ", DATA_ROOT)
}

cat("Running on:", .Platform$OS.type, "\n")
cat("Project directory:", PROJECT_ROOT, "\n")
cat("Data directory:", DATA_ROOT, "\n")


## All input and output locations used by the pipeline
PATHS <- list(
  raw_covariate_data   = file.path(PROJECT_ROOT, "Covariate data"),
  g2c_raw              = file.path(PROJECT_ROOT, "Covariate data", "g2Covariates_raw"),
  gadm                 = file.path(PROJECT_ROOT, "Covariate data", "GADM", "gadm"),
  acled_file           = file.path(PROJECT_ROOT, "Covariate data", "ACLED Data_2026-08-26.xlsx"),
  wealth_dataverse     = file.path(PROJECT_ROOT, "Covariate data", "dataverse_files_wealth"),
  viirs_vnl_raw        = file.path(PROJECT_ROOT, "Covariate data", "VIIRS_VNL"),   # EDIT ME if saved elsewhere
  dhs_final_data       = file.path(DATA_ROOT, "Data", "DHS_final"),
  dhs_extracted        = file.path(PROJECT_ROOT,"DHS data", "extracted_cluster_covariates"), # written by 13.0b, read by 13.0
  # combined mcv1_cluster_outcomes_all_countries.csv, read by 15.0
  dhs_mcv1_clusters    = file.path(PROJECT_ROOT, "DHS data", "mcv1_cluster_outcomes"),
  
  harmonised_grid_root = file.path(PROJECT_ROOT, "Harmonised_1km_grid"),   # output of 12.0 and 14.0
  template_grid_dir    = file.path(PROJECT_ROOT, "Harmonised_1km_grid", "template_grids"),
  covariate_dict_file  = file.path(PROJECT_ROOT, "Harmonised_1km_grid", "covariate_dictionary_v4.rds"),
  
  model_output_root    = file.path(PROJECT_ROOT, "Model_outputs_MCV1"),
  cv_output_root       = file.path(PROJECT_ROOT, "Model_outputs_MCV1", "cross_validation"),
  prediction_root      = file.path(PROJECT_ROOT, "Model_outputs_MCV1", "predictions")
)

## Create the output folders if missing (raw data folders are never touched)
invisible(lapply(
  PATHS[c("harmonised_grid_root", "template_grid_dir", "model_output_root",
          "cv_output_root", "prediction_root")],
  function(d) dir.create(d, recursive = TRUE, showWarnings = FALSE)
))

for (iso in COUNTRIES) {
  dir.create(file.path(PATHS$harmonised_grid_root, iso), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(PATHS$model_output_root, iso),   recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(PATHS$cv_output_root, iso),      recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(PATHS$prediction_root, iso),     recursive = TRUE, showWarnings = FALSE)
}


## Prediction grid resolution (km per cell). Defined once - 12.0, 14.0 and 17.0 all read this
PRED_RES_FACTOR <- 5
RES_TAG <- paste0(PRED_RES_FACTOR, "km")

## Prediction-resolution template: the 1km land template aggregated once here
## (fun = "max") so every script uses an identical grid
get_prediction_template_grid <- function(iso3) {
  template_1km <- get_template_grid(iso3)
  terra::aggregate(template_1km, fact = PRED_RES_FACTOR, fun = "max", na.rm = TRUE)
}


## ---- 3. The covariate dictionary --------------------------------------------
## One row per covariate: a manifest of everything entering the final model.
##
## method_class:
##   "bilinear"         - continuous rasters, smooth interpolation
##   "average"          - fine-resolution rasters averaged up to the template
##   "nearest"          - categorical rasters
##   "distance"         - distance to a feature, computed on the template
##   "rasterize_admin2" - admin-2 attribute painted onto every cell inside it
##   "point_csv"        - point/CSV covariate rasterised or interpolated
##   "dhs_interp"       - built in 13.0/14.0, listed here for completeness
##
## temporal_class:
##   "annual"                       - one real raster per study year
##   "annual_2015_2017_then_static" - real rasters for those years, last year repeated after
##   "static"                       - one layer reused for every year
##   "survey_years_only"            - DHS covariates, handled in 13.0/14.0
covariate_dictionary <- tribble(
  ~short_name,        ~temporal_class,                     ~method_class,        ~source_note,
  "precip",           "annual",                            "bilinear",           "CRU-TS 4.10 pre, ~50km native",
  "wet_days",         "annual",                            "bilinear",           "CRU-TS 4.10 wet, ~50km native",
  "mean_temp",        "annual",                            "bilinear",           "CRU-TS 4.10 tmp, ~50km native",
  "travel_time_city",       "static",                      "bilinear",           "Weiss et al. 2015 accessibility",
  "travel_time_health_mot", "static",                      "bilinear",           "2020 motorised travel time to healthcare",
  "travel_time_health_walk","static",                      "bilinear",           "2020 walking travel time to healthcare",
  "population",       "annual",                            "bilinear",           "WorldPop, native ~1km already",
  "prop_rural_degurba","annual",                           "average",            "REPLACES rural_urban (2026-09-09) - WorldPop 100m constrained pop counts, classified rural/town/city by UN Degree-of-Urbanisation DENSITY thresholds only (no contiguity/population-size conditions), then average-resampled to 1km proportion-rural. Retires the 10m Harvard Dataverse tile approach entirely (that source's multi-UTM-zone CRS mismatch is moot now - this covariate no longer uses it).",
  "conflict_adm2",    "annual",                            "rasterize_admin2",   "ACLED, 2yr fatal-event lookback (UNCHANGED from v2/v3)",
  "built_S_dist",     "annual",                            "bilinear",           "g2Covariates",
  "Built_surface",    "annual",                            "bilinear",           "g2Covariates",
  ## Elevation and esalc_190_dst were removed from G2C_LAYERS in 12.0.
  ## To bring them back, re-add them here AND in 12.0 together.
  "highway_dist_osm", "annual",                            "bilinear",           "g2Covariates",
  "viirs_fvf",        "annual",                            "bilinear",           "g2Covariates nightlights",
  "dist_national_border", "static",                        "distance",           "GADM 4.1 level-0 boundary lines",
  "dist_admin1_border",   "static",                        "distance",           "GADM 4.1 level-1 boundary lines",
  #"wealth_raster",    "static",                            "point_csv",          "Lee 2022 gridded wealth index (NOT the DHS wealth covariate - see 13.0/14.0 for that)",
  "water_access",     "annual_2015_2017_then_static",      "bilinear",           "IHME LMIC WASH",
  "sanitation_access","annual_2015_2017_then_static",      "bilinear",           "IHME LMIC WASH",
  ## Only edu_mean_f is active in EDU_LAYERS (12.0); the others are commented out.
  ## The year range is read from the filename, so check it matches this row.
  "edu_mean_f",       "annual (range from filename)",      "bilinear",           "IHME education, female - ONLY active education layer right now",
  # "edu_zero_f",       "annual (range from filename)",      "bilinear",           "PAUSED - commented out in EDU_LAYERS",
  # "edu_zero_m",       "annual (range from filename)",      "bilinear",           "PAUSED - commented out in EDU_LAYERS",
  # "edu_noprimary_f",  "annual (range from filename)",      "bilinear",           "PAUSED - commented out in EDU_LAYERS",
  # "edu_noprimary_m",  "annual (range from filename)",      "bilinear",           "PAUSED - commented out in EDU_LAYERS",
  # "edu_primary_f",    "annual (range from filename)",      "bilinear",           "PAUSED - commented out in EDU_LAYERS",
  # "edu_primary_m",    "annual (range from filename)",      "bilinear",           "PAUSED - commented out in EDU_LAYERS",
  # "edu_secondary_f",  "annual (range from filename)",      "bilinear",           "PAUSED - commented out in EDU_LAYERS",
  # "edu_secondary_m",  "annual (range from filename)",      "bilinear",           "PAUSED - commented out in EDU_LAYERS",
  # "edu_mean_m",       "annual (range from filename)",      "bilinear",           "PAUSED - commented out in EDU_LAYERS",
  ## --- DHS-derived covariates (built in 13.0 / 14.0) ---
  ## Keep in sync by hand with DHS_COLUMN_MAP (13.0) and DHS_COVARIATE_NAMES (14.0)
  "dhs_sba",              "survey_years_only", "dhs_interp", "skilled birth attendance proportion",
  "dhs_health_card",      "survey_years_only", "dhs_interp", "proportion with health card seen/reported",
  "dhs_not_stunted",      "survey_years_only", "dhs_interp", "1 - stunting proportion (HAZ < -2SD) - still unavailable, no HAZ variable extracted",
  "dhs_anc",              "survey_years_only", "dhs_interp", "USER ADDED: proportion with >=1 ANC visit",
  "dhs_anc_skilled",      "survey_years_only", "dhs_interp", "USER ADDED: proportion ANC from skilled provider",
  "dhs_pnc",              "survey_years_only", "dhs_interp", "USER ADDED: proportion with postnatal care visit",
  "dhs_literacy",         "survey_years_only", "dhs_interp", "USER ADDED: proportion mother literate",
  "dhs_hh_slum",          "survey_years_only", "dhs_interp", "USER ADDED: proportion household slum-dwelling",
  "dhs_urban_slum",       "survey_years_only", "dhs_interp", "USER ADDED: proportion in urban slum area",
  "dhs_facility_delivery","survey_years_only", "dhs_interp", "NEW: proportion delivered at a health facility (government/private)",
  "dhs_child_sex",        "survey_years_only", "dhs_interp", "NEW: proportion male children (check whether this belongs as a covariate at all - see note)",
  "dhs_healthcare_barrier","survey_years_only","dhs_interp", "NEW: proportion reporting NO problem accessing healthcare (higher = better access)",
  "dhs_wealth","survey_years_only","dhs_interp", "NEW: proportion middle/richer/richest (DHS wealth quintile)"
)

## ---- 3b. GADM boundary loader (used by 12.0, 13.0, 14.0, 16.0, 17.0) -------------
## Reads GADM 4.1 boundaries (gadm41_<ISO3>_<level>) and always returns an sf object.
## Tries, in order: packed SpatVector RDS (_pk.rds) -> plain sf/sp RDS -> shapefile
load_gadm <- function(iso3, level) {
  rds_path <- file.path(PATHS$gadm, paste0("gadm41_", iso3, "_", level, "_pk.rds"))
  shp_path <- file.path(PATHS$gadm, paste0("gadm41_", iso3, "_", level, ".shp"))
  
  if (file.exists(rds_path)) {
    obj <- readRDS(rds_path)
    if (inherits(obj, "PackedSpatVector")) obj <- terra::unwrap(obj)
    if (inherits(obj, "SpatVector"))       return(sf::st_as_sf(obj))
    if (inherits(obj, "Spatial"))          return(sf::st_as_sf(obj))   # older sp-class GADM RDS
    if (inherits(obj, "sf"))               return(obj)
    stop("Unrecognised object type in ", rds_path, ": ", paste(class(obj), collapse = "/"),
         " - open it manually (readRDS then class()) and extend load_gadm() to handle it.")
  }
  if (file.exists(shp_path)) return(sf::st_read(shp_path, quiet = TRUE))
  
  stop("No GADM level-", level, " file found for ", iso3, " - looked for:\n  ", rds_path,
       "\n  ", shp_path, "\n  -> check PATHS$gadm and your actual GADM download's naming.")
}

## ---- 4. Template grid ---------------------------------------------------------
## One ~1x1km template raster per country (WGS84, WorldPop geometry), used as the
## alignment target for every covariate and for prediction.
## Cell values: 0 = land inside the country boundary, NA = outside. Keep it this way -
## downstream scripts use crds(template, na.rm = TRUE) to find the real grid cells.
build_template_grid <- function(iso3, worldpop_pop_path, admin0_sf) {
  r <- rast(worldpop_pop_path)
  crs(r) <- "EPSG:4326"
  v <- vect(admin0_sf)
  if (!same.crs(r, v)) v <- project(v, crs(r))
  r <- crop(r, v)
  
  ## "Land" is the GADM admin0 polygon itself, not where WorldPop has a value.
  ## WorldPop leaves NA over reserves/unmodelled areas, which would drop real
  ## territory (e.g. Niassa Reserve). Low-population land is greyed out only for
  ## display in 17.0, following the Local Burden of Disease Vaccine Coverage
  ## Collaborators, Nature 2021 (Fig. 1-2 legends).
  template <- terra::rasterize(v, r, field = 0, background = NA)
  
  out_path <- file.path(PATHS$template_grid_dir, paste0(iso3, "_template_1km.tif"))
  writeRaster(template, out_path, overwrite = TRUE)
  out_path
}

## Load a country's saved 1km template
get_template_grid <- function(iso3) {
  path <- file.path(PATHS$template_grid_dir, paste0(iso3, "_template_1km.tif"))
  if (!file.exists(path)) {
    stop("No template grid for ", iso3, " - run 12.0's Step 1 (build_template_grid()) first.")
  }
  rast(path)
}

## Land-cell centroids (lon/lat matrix) in a fixed order. Any vector of grid values
## must use this order so it can be turned back into a raster.
get_grid_centroids <- function(iso3) {
  template <- get_template_grid(iso3)
  terra::crds(template, na.rm = TRUE)
}

## ---- 5. Resampling helpers (one per method_class) ----------------------------
## Each takes a source raster/vector and a template and returns a SpatRaster with
## the template's geometry. Which one is used for which covariate is decided by
## covariate_dictionary$method_class.

## Continuous raster -> template, bilinear
harmonise_bilinear <- function(src_path, template) {
  src <- rast(src_path)
  if (!same.crs(src, template)) src <- project(src, crs(template))
  resample(src, template, method = "bilinear")
}

## Categorical raster -> template, nearest neighbour
harmonise_nearest <- function(src_path, template) {
  src <- rast(src_path)
  if (!same.crs(src, template)) src <- project(src, crs(template), method = "near")
  resample(src, template, method = "near")
}

## Distance from each template cell to a line layer (e.g. GADM boundaries as lines)
harmonise_distance <- function(boundary_sf, template) {
  boundary_vect <- vect(boundary_sf)
  if (!same.crs(boundary_vect, template)) boundary_vect <- project(boundary_vect, crs(template))
  terra::distance(template, boundary_vect)
}

## Paint an admin-2 attribute onto every cell inside each polygon.
## admin2_sf needs a `value` column for the year being processed.
harmonise_rasterize_admin2 <- function(admin2_sf, template) {
  admin2_vect <- vect(admin2_sf)
  if (!same.crs(admin2_vect, template)) admin2_vect <- project(admin2_vect, crs(template))
  rasterize(admin2_vect, template, field = "value", background = NA)
}

## Point/CSV covariate (e.g. Lee 2022 wealth index) -> template.
## "rasterize" works if points are about as dense as the template; use "idw" if sparser.
harmonise_point_csv <- function(df, template, lon_col = "lon", lat_col = "lat",
                                value_col = "value", method = c("rasterize", "idw"),
                                idw_idp = 2, idw_nmax = 12) {
  method <- match.arg(method)
  pts <- vect(df, geom = c(lon_col, lat_col), crs = "EPSG:4326")
  if (!same.crs(pts, template)) pts <- project(pts, crs(template))
  if (method == "rasterize") {
    return(rasterize(pts, template, field = value_col, fun = "mean", background = NA))
  }
  
  ## IDW: fill every cell from its nearest idw_nmax points, then mask back to the
  ## template so nothing is extrapolated into the sea or neighbouring countries
  if (!requireNamespace("gstat", quietly = TRUE)) {
    stop("method = 'idw' needs the gstat package - install.packages('gstat').")
  }
  pts_df <- as.data.frame(pts, geom = "XY")
  pts_df <- pts_df[!is.na(pts_df[[value_col]]), ]
  if (nrow(pts_df) < idw_nmax) {
    warning("harmonise_point_csv: only ", nrow(pts_df), " points available for IDW ",
            "(idw_nmax = ", idw_nmax, ") - using all of them as neighbours.")
  }
  gs <- gstat::gstat(formula = stats::as.formula(paste(value_col, "~ 1")),
                     locations = ~ x + y, data = pts_df,
                     set = list(idp = idw_idp), nmax = idw_nmax)
  pred <- terra::interpolate(template, gs, debug.level = 0)
  pred <- pred[["var1.pred"]]
  pred <- terra::mask(pred, template)   # drop everything outside this country's land cells
  names(pred) <- value_col
  pred
}

## ---- 6. Nearest-year fallback -------------------------------------------------
## For covariates with only some real years: years before the first real year use
## the first, later years use the nearest real year at or before them.
apply_nearest_year_fallback <- function(real_year_rasters, study_years) {
  ## real_year_rasters: named list, names = year (character), values = SpatRaster
  real_years <- sort(as.integer(names(real_year_rasters)))
  if (length(real_years) == 0) stop("No real years supplied - nothing to fall back from.")
  out <- vector("list", length(study_years))
  names(out) <- as.character(study_years)
  for (yr in study_years) {
    if (as.character(yr) %in% names(real_year_rasters)) {
      out[[as.character(yr)]] <- real_year_rasters[[as.character(yr)]]
    } else if (yr < min(real_years)) {
      out[[as.character(yr)]] <- real_year_rasters[[as.character(min(real_years))]]
    } else {
      ## nearest real year at or before this one
      candidates <- real_years[real_years <= yr]
      nearest <- if (length(candidates) > 0) max(candidates) else min(real_years)
      out[[as.character(yr)]] <- real_year_rasters[[as.character(nearest)]]
    }
  }
  out
}

## ---- 7. Saving SpatRasters to RDS ---------------------------------------------
## SpatRasters hold an external pointer, so they must go through wrap()/unwrap()
## when saved to .rds - plain saveRDS() gives a broken file.
save_spatraster_rds <- function(x, path) {
  if (inherits(x, "SpatRaster")) {
    saveRDS(terra::wrap(x), path)
  } else if (is.list(x)) {
    saveRDS(lapply(x, function(r) if (inherits(r, "SpatRaster")) terra::wrap(r) else r), path)
  } else {
    stop("save_spatraster_rds() expects a SpatRaster or a list containing SpatRasters.")
  }
}

load_spatraster_rds <- function(path) {
  x <- readRDS(path)
  if (inherits(x, "PackedSpatRaster")) return(terra::unwrap(x))
  if (is.list(x)) {
    return(lapply(x, function(r) if (inherits(r, "PackedSpatRaster")) terra::unwrap(r) else r))
  }
  x
}

## ---- 7b. SPDE mesh, calibrated to each country's cluster extent --------------
## Mesh settings from the cluster extent (km, Africa Albers ESRI:102022):
##   extent   = max(diff(range(x)), diff(range(y)))
##   rg       = max(extent / 3, 20 km)
##   max.edge = c(rg / 5, rg)
##   cutoff   = max(rg / 20, 5 km)
##   offset   = c(rg / 2, rg * 1.5)
## The mesh itself is built in lon/lat degrees (1 degree ~ 111 km).
MESH_PROJ_CRS <- "ESRI:102022"
KM_PER_DEG <- 111

## Mesh parameters (km) from a matrix of cluster lon/lat
mesh_params_from_clusters <- function(loc_lonlat) {
  pts <- sf::st_as_sf(data.frame(x = loc_lonlat[, 1], y = loc_lonlat[, 2]),
                      coords = c("x", "y"), crs = 4326)
  cp <- sf::st_coordinates(sf::st_transform(pts, MESH_PROJ_CRS)) / 1000   # km
  extent_km <- max(diff(range(cp[, 1])), diff(range(cp[, 2])))
  rg <- max(extent_km / 3, 20)
  list(extent_km   = extent_km,
       rg_km       = rg,
       max_edge_km = c(rg / 5, rg),
       cutoff_km   = max(rg / 20, 5),
       offset_km   = c(rg / 2, rg * 1.5))
}

## Build the mesh for one country and check it covers the whole country boundary
build_country_mesh <- function(iso3, loc) {
  loc <- unique(loc[stats::complete.cases(loc), , drop = FALSE])
  p <- mesh_params_from_clusters(loc)
  mesh <- INLA::inla.mesh.2d(
    loc      = loc,
    max.edge = p$max_edge_km / KM_PER_DEG,
    cutoff   = p$cutoff_km   / KM_PER_DEG,
    offset   = p$offset_km   / KM_PER_DEG
  )
  attr(mesh, "mesh_params") <- p
  message(sprintf("[mesh/%s] extent = %.0f km, rg = %.0f km -> max.edge = %.0f/%.0f km, cutoff = %.0f km, offset = %.0f/%.0f km; %d vertices from %d cluster locations",
                  iso3, p$extent_km, p$rg_km, p$max_edge_km[1], p$max_edge_km[2],
                  p$cutoff_km, p$offset_km[1], p$offset_km[2], mesh$n, nrow(loc)))
  
  ## The mesh follows the data, not the border - warn if any border points fall outside it
  border_pts <- sf::st_coordinates(sf::st_cast(sf::st_union(load_gadm(iso3, 0)), "MULTIPOINT"))[, 1:2]
  A_chk <- INLA::inla.spde.make.A(mesh, loc = border_pts)
  n_out <- sum(Matrix::rowSums(A_chk) < 0.999)
  if (n_out > 0) {
    warning("[mesh/", iso3, "] ", n_out, " of ", nrow(border_pts),
            " country-boundary points fall OUTSIDE the mesh - increase offset for this country.")
  }
  mesh
}

## Load the cached mesh, or build and cache it if `loc` is given.
## 14.0/15.0 pass loc; 16.0/17.0 call it without and reuse the cached mesh.
get_or_build_mesh <- function(iso3, loc = NULL) {
  mesh_path <- file.path(PATHS$harmonised_grid_root, iso3, "spde_mesh.rds")
  if (file.exists(mesh_path)) return(readRDS(mesh_path))
  if (is.null(loc)) {
    stop("[mesh/", iso3, "] no cached mesh - run 15.0 first (it builds the mesh from the cluster locations).")
  }
  mesh <- build_country_mesh(iso3, loc)
  saveRDS(mesh, mesh_path)
  mesh
}

## PC prior for the Matern SPDE range. r0 is 5% of the cluster spatial extent
## (the larger of the E-W and N-S spans), adapting Utazi et al., who use 5% of the
## N-S extent. Uses the same rg/extent as the mesh, converted km -> degrees.
## prior.range = c(r0, 0.01) and prior.sigma = c(3, 0.01) follow Utazi's code.
R0_METHOD <- "5% of the spatial extent (larger of the E-W and N-S cluster spans), adapting Utazi et al. (5% of the N-S extent)"

build_pc_spde <- function(mesh, iso3, prior_sigma = c(3, 0.01), r0_frac = 0.05) {
  mp <- attr(mesh, "mesh_params")
  if (is.null(mp)) {
    stop("[build_pc_spde/", iso3, "] mesh has no mesh_params attribute - build it via get_or_build_mesh().")
  }
  r0_deg <- r0_frac * mp$extent_km / KM_PER_DEG
  spde <- INLA::inla.spde2.pcmatern(mesh, alpha = 2,
                                    prior.range = c(r0_deg, 0.01),
                                    prior.sigma = prior_sigma)
  attr(spde, "r0_deg") <- r0_deg
  spde
}

## PC prior for the AR(1) temporal correlation: P(rho > 0) = 0.9, as in Utazi
ar1_hyper_pc <- list(theta = list(prior = "pccor1", param = c(0, 0.9)))

## PC prior for the cluster-level iid nugget in 15.0: P(sd > 1) = 0.01, as in Utazi
iid_hyper_pc <- list(theta = list(prior = "pc.prec", param = c(1, 0.01)))

## ---- 8. Small shared utilities ------------------------------------------------

## Width of a 95% interval (used in 15.0/16.0/17.0)
ci95_width <- function(lower, upper) upper - lower

## Logit / inverse-logit (clamped away from 0 and 1 so the logit stays finite)
logit <- function(p) {
  eps <- 1e-6
  p <- pmin(pmax(p, eps), 1 - eps)
  log(p / (1 - p))
}
inv_logit <- function(x) 1 / (1 + exp(-x))



## =============================================================================
## Covariate standardisation (used by 15.0, 15.1, 16.0, 17.0)
##
## The model is fitted on standardised covariates, (x - mean) / sd, using the mean
## and sd of the clusters in that country's fit. The same mean/sd must be applied
## to CV hold-outs and prediction grid cells, so 16.0/17.0 should only go through
## prepare_covariates_for_model().
## =============================================================================

## ---- 9. Covariate standardisation ---------------------------------------------

## Mean and sd of each covariate on the model-fitting data
compute_scale_info <- function(df, cols) {
  si <- data.frame(
    covariate = cols,
    mean = vapply(cols, function(cn) mean(df[[cn]], na.rm = TRUE), numeric(1)),
    sd   = vapply(cols, function(cn) stats::sd(df[[cn]], na.rm = TRUE), numeric(1)),
    row.names = NULL
  )
  bad <- si$covariate[!is.finite(si$sd) | si$sd == 0]
  if (length(bad) > 0) {
    stop("compute_scale_info(): zero or undefined SD for ", paste(bad, collapse = ", "),
         " - a constant covariate can't be standardised (and shouldn't be in the model).")
  }
  si
}

## Standardise the covariate columns in scale_info (clusters, CV folds or grid cells)
apply_scale_info <- function(df, scale_info) {
  missing_cols <- setdiff(scale_info$covariate, names(df))
  if (length(missing_cols) > 0) {
    stop("apply_scale_info(): data is missing covariate columns: ",
         paste(missing_cols, collapse = ", "))
  }
  for (i in seq_len(nrow(scale_info))) {
    cn <- scale_info$covariate[i]
    df[[cn]] <- (df[[cn]] - scale_info$mean[i]) / scale_info$sd[i]
  }
  df
}

## Same, for a single-covariate SpatRaster
apply_scale_info_raster <- function(r, covariate, scale_info) {
  i <- match(covariate, scale_info$covariate)
  if (is.na(i)) stop("apply_scale_info_raster(): '", covariate, "' not in scale_info.")
  (r - scale_info$mean[i]) / scale_info$sd[i]
}

## Load a country's fitted-model metadata; refuses fits made before scaling was added
load_model_metadata <- function(iso3) {
  meta_path <- file.path(PATHS$model_output_root, iso3, "mcv1_model_metadata.rds")
  if (!file.exists(meta_path)) stop("No model metadata for ", iso3, " - run 15.0 first.")
  meta <- readRDS(meta_path)
  if (!isTRUE(meta$covariates_scaled) || is.null(meta$scale_info)) {
    stop(iso3, ": this model was fitted BEFORE covariate standardisation was added - ",
         "rerun 15.0 for this country. Mixing scaled and unscaled fits gives wrong predictions.")
  }
  meta
}

## Main entry point for 16.0 and 17.0: standardise raw cl_env_* columns exactly as
## in the fitted model, then run a sanity check
prepare_covariates_for_model <- function(df, iso3, meta = NULL) {
  if (is.null(meta)) meta <- load_model_metadata(iso3)
  out <- apply_scale_info(df, meta$scale_info)
  check_covariates_look_scaled(out, meta$scale_info$covariate, iso3)
  out
}

## Warn if covariates don't look standardised (e.g. raw units, or scaled twice).
## Grid cells differ from clusters, so the mean/sd are only expected to be roughly 0/1.
check_covariates_look_scaled <- function(df, cols, iso3 = "") {
  for (cn in cols) {
    x <- df[[cn]]
    m <- mean(x, na.rm = TRUE); s <- stats::sd(x, na.rm = TRUE)
    if (!is.finite(m)) next
    if (abs(m) > 3 || (is.finite(s) && (s > 10 || s < 0.1 && s > 0))) {
      warning("[scaling check] ", iso3, "/", cn, ": mean = ", signif(m, 3), ", sd = ", signif(s, 3),
              " - does NOT look standardised (or was scaled twice). Check before trusting output.")
    }
  }
  invisible(TRUE)
}

message("00_config_and_helpers.R loaded: ", length(COUNTRIES), " countries, ",
        length(STUDY_YEARS), " study years (", min(STUDY_YEARS), "-", max(STUDY_YEARS),
        "), ", nrow(covariate_dictionary), " covariates in the dictionary.")