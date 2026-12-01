## =============================================================================
## 12.0_covariate_harmonisation.R
##
## STAGE 1: turn every non-DHS covariate into a stack of annual rasters per
## country that shares the exact geometry of that country's template grid.
## (DHS-derived covariates are handled in 13.0 and 14.0.)
##
## Output, per country ISO3:
##   Harmonised_1km_grid/<ISO3>/<short_name>.tif - multi-band raster, one band
##       per study year, band names = year ("2000", "2001", ...)
##   Harmonised_1km_grid/covariate_dictionary_v4.rds - manifest of whether each
##       covariate x country x year is a real source year or a fallback
##
## Things to check before running:
##   1. g2Covariates rasters must already be downloaded (by script 11.0) - this
##      script only harmonises them, it does not download.
##   2. CRU-TS files only cover 2011-2025, so 2000-2010 uses nearest-year
##      fallback (with a warning) unless the earlier chunk is downloaded.
##   3. The IHME education files are one file per sex, not per year; the loader
##      checks the band count and prints which path it took.
##   4. Some rasters may be global mosaics, so every loader crops and masks to
##      the country boundary (harmless if already cropped).
## =============================================================================

#source("00_config_and_helpers.R")

## ---- Step 1: build (or load) the template grid for every country -------------
## Template geometry only needs any WorldPop year; 2020 exists in both naming schemes
TEMPLATE_REFERENCE_YEAR <- 2020


## Find the global WorldPop 1km mosaic for a given year (the same file is
## cropped to each country). Only searches "WPP Population estimates", not the
## 100m folder, which has per-country files used elsewhere.
find_worldpop_pop_file <- function(iso3, year) {
  candidates <- list.files(
    file.path(PATHS$raw_covariate_data, "WPP Population estimates"),
    pattern = paste0(year, ".*\\.tif$"), full.names = TRUE, ignore.case = TRUE
  )
  if (length(candidates) == 0) {
    stop("No global WorldPop 1km mosaic found for year ", year,
         " under 'WPP Population estimates' - check that folder.")
  }
  if (length(candidates) > 1) {
    warning("[find_worldpop_pop_file/", year, "] ", length(candidates),
            " files matched in 'WPP Population estimates' - using the first: ",
            basename(candidates[1]))
  }
  candidates[1]
}


## Crop a raster to a country boundary, then mask outside it
crop_mask_to_country <- function(r, admin0_sf) {
  v <- vect(admin0_sf)
  if (!same.crs(r, v)) v <- project(v, crs(r))
  r <- crop(r, v)
  mask(r, v)
}

# Build any template grids that don't exist yet
for (iso in COUNTRIES) {
  template_path <- file.path(PATHS$template_grid_dir, paste0(iso, "_template_1km.tif"))
  if (file.exists(template_path)) next
  message("[template] building 1km template grid for ", iso)
  admin0 <- load_gadm(iso, 0)
  pop_file <- find_worldpop_pop_file(iso, TEMPLATE_REFERENCE_YEAR)
  build_template_grid(iso, pop_file, admin0)   # 0 inside the country, NA outside (see 00_config)
}

## ---- Step 2: write a harmonised annual stack ---------------------------------
## year_rasters: named list (name = year) of SpatRasters already on the template.
## Writes one multi-band GeoTIFF and returns manifest rows (real vs fallback).
write_annual_stack <- function(iso3, short_name, year_rasters, availability_note) {
  years <- sort(as.integer(names(year_rasters)))
  stack <- rast(year_rasters[as.character(years)])
  names(stack) <- as.character(years)
  out_path <- file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, ".tif"))
  writeRaster(stack, out_path, overwrite = TRUE)
  message("  wrote ", out_path, " (", length(years), " bands)")
  data.frame(country = iso3, short_name = short_name, year = years,
             status = availability_note[as.character(years)], out_path = out_path)
}

manifest_rows <- list()

## ---- Step 3: CRU-TS climate (precip, wet_days, mean_temp) --------------------
## Monthly ~50km netCDF -> annual mean -> bilinear resample to the template.
process_cru_variable <- function(iso3, short_name, cru_var_code) {
  template <- get_prediction_template_grid(iso3)
  admin0 <- load_gadm(iso3, 0)
  
  nc_files <- list.files(PATHS$raw_covariate_data, pattern = paste0(cru_var_code, "\\.dat\\.nc$"),
                         recursive = TRUE, full.names = TRUE)
  if (length(nc_files) == 0) {
    warning("[", short_name, "/", iso3, "] no CRU-TS .nc files found for variable '",
            cru_var_code, "' - skipping this covariate for this country.")
    return(invisible(NULL))
  }
  
  monthly <- rast(nc_files)   # terra stitches multiple nc files' time dimension
  
  ## The template's CRS can be an unresolved "WGS 84" string, which makes
  ## resample() fail intermittently - copy the resolved CRS from the CRU data instead
  if (is.na(crs(template)) || crs(template) == "") {
    crs(template) <- crs(monthly)
  }
  if (!same.crs(template, monthly)) {
    stop("[", short_name, "/", iso3, "] template and CRU-TS CRS mismatch after correction - ",
         "check get_template_grid() output.")
  }
  
  ## CRU-TS layers are monthly and chronological, so map each layer to its year
  layer_dates <- time(monthly)
  if (is.null(layer_dates) || any(is.na(layer_dates))) {
    stop("[", short_name, "/", iso3, "] could not read time metadata from the .nc files - ",
         "check CRU-TS file integrity before re-running.")
  }
  layer_years <- as.integer(format(layer_dates, "%Y"))
  
  # Monthly -> annual mean, crop to country, resample to the template
  real_year_rasters <- list()
  for (yr in sort(unique(layer_years))) {
    yr_mean_native <- mean(monthly[[layer_years == yr]], na.rm = TRUE)   # monthly -> annual
    yr_cropped <- crop_mask_to_country(yr_mean_native, admin0)
    real_year_rasters[[as.character(yr)]] <- resample(yr_cropped, template, method = "bilinear")
  }
  
  missing_years <- setdiff(STUDY_YEARS, as.integer(names(real_year_rasters)))
  if (length(missing_years) > 0) {
    warning("[", short_name, "/", iso3, "] no real CRU-TS data for years: ",
            paste(missing_years, collapse = ", "),
            " - these will use nearest-year fallback (likely means downloading the ",
            "pre-2011 CRU-TS chunk if 2000-2010 matters for your birth cohorts).")
  }
  
  all_years <- apply_nearest_year_fallback(real_year_rasters, STUDY_YEARS)
  availability <- setNames(
    ifelse(as.character(STUDY_YEARS) %in% names(real_year_rasters), "real", "fallback"),
    as.character(STUDY_YEARS)
  )
  
  manifest_rows[[length(manifest_rows) + 1]] <<-
    write_annual_stack(iso3, short_name, all_years, availability)
}


for (iso in COUNTRIES) {
  process_cru_variable(iso, "precip",    "pre")
  process_cru_variable(iso, "wet_days",  "wet")
  process_cru_variable(iso, "mean_temp", "tmp")
}

## ---- Step 4: Oxford accessibility layers (static) ----------------------------
## Source: Weiss et al. 2015 (accessibility to cities) and 2020 travel time to healthcare.
## One time-invariant layer, repeated for every study year.
process_static_bilinear <- function(iso3, short_name, file_pattern) {
  template <- get_prediction_template_grid(iso3)
  admin0 <- load_gadm(iso3, 0)
  f <- list.files(PATHS$raw_covariate_data, pattern = file_pattern, recursive = TRUE,
                  full.names = TRUE, ignore.case = TRUE)
  f <- f[grepl("\\.(tif|tiff|geotiff)$", f, ignore.case = TRUE)]
  if (length(f) == 0) {
    warning("[", short_name, "/", iso3, "] no source file matching '", file_pattern, "' found - skipping.")
    return(invisible(NULL))
  }
  r <- crop_mask_to_country(rast(f[1]), admin0)
  r <- resample(r, template, method = "bilinear")
  year_rasters <- setNames(replicate(length(STUDY_YEARS), r, simplify = FALSE), as.character(STUDY_YEARS))
  availability <- setNames(rep("static (time-invariant)", length(STUDY_YEARS)), as.character(STUDY_YEARS))
  manifest_rows[[length(manifest_rows) + 1]] <<-
    write_annual_stack(iso3, short_name, year_rasters, availability)
}

for (iso in COUNTRIES) {
  process_static_bilinear(iso, "travel_time_city",        "accessibility_to_cities")
  process_static_bilinear(iso, "travel_time_health_mot",  "motorized_travel_time_to_healthcare")
  process_static_bilinear(iso, "travel_time_health_walk", "walking_only_travel_time_to_healthcare")
}

## ---- Step 5: WorldPop population (annual, ~1km) - currently disabled -----------
# process_population <- function(iso3) {
#   template <- get_prediction_template_grid(iso3)
#   admin0 <- load_gadm(iso3, 0)
#   real_year_rasters <- list()
#   for (yr in STUDY_YEARS) {
#     f <- tryCatch(find_worldpop_pop_file(iso3, yr), error = function(e) NA_character_)
#     if (is.na(f)) next
#     r <- crop_mask_to_country(rast(f), admin0)
#     real_year_rasters[[as.character(yr)]] <- resample(r, template, method = "bilinear")
#   }
#   if (length(real_year_rasters) == 0) {
#     warning("[population/", iso3, "] no WorldPop files found at all - skipping.")
#     return(invisible(NULL))
#   }
#   all_years <- apply_nearest_year_fallback(real_year_rasters, STUDY_YEARS)
#   availability <- setNames(
#     ifelse(as.character(STUDY_YEARS) %in% names(real_year_rasters), "real", "fallback"),
#     as.character(STUDY_YEARS)
#   )
#   manifest_rows[[length(manifest_rows) + 1]] <<-
#     write_annual_stack(iso3, "population", all_years, availability)
# }
#
# invisible(lapply(COUNTRIES, process_population))


## ---- Step 6: Proportion rural (UN Degree of Urbanisation, density-only) -------
## Annual, from WorldPop 100m constrained population counts.
##
## Source: WorldPop Global2 constrained counts, 2015-2030, 3 arc-second (~100m),
## R2025A v1: https://hub.worldpop.org/geodata/listing?id=135
## Filenames look like "ago_pop_2015_CN_100m_R2025A_v1.tif" (CN = constrained
## to UN WPP 2024 totals). Values are counts per cell, so density is computed
## with terra::cellSize() because cell area varies with latitude.
##
## Classification uses the density thresholds of the UN Degree of Urbanisation
## (https://penniur.upenn.edu/publications/un-endorses-a-uniform-measure-for-urbanization):
##   City  (Urban Centre) : >= 1500 people/km2
##   Town  (Urban Cluster): >= 300 and < 1500 people/km2
##   Rural                : < 300 people/km2
##
## Simplification: density only, applied per 100m cell. The official definition
## also needs contiguous patches above a total population size (>= 50,000 for a
## City, >= 5,000 for a Town), which is NOT applied here.

## Gap-fill any NA land cells with a growing focal-mean window, then fall back to
## the layer's land-wide mean. Gives zero missingness over the land mask.
fill_na_gaps_worldpop_style <- function(r, land_mask, max_iter = 40) {
  for (i in seq_len(max_iter)) {
    if (!anyNA(values(r)[land_mask])) break
    w <- min(5 + 2 * i, 21)
    r <- terra::focal(r, w = w, fun = "mean", na.policy = "only", na.rm = TRUE)
  }
  still_na <- land_mask & is.na(values(r)[, 1])
  if (any(still_na)) {
    fallback <- mean(values(r)[land_mask], na.rm = TRUE)
    message("    -> ", sum(still_na), " land cell(s) still NA after gap-filling - filling with the layer's own land-wide mean (", round(fallback, 4), ").")
    values(r)[still_na] <- fallback
  }
  values(r)[!land_mask] <- NA
  r
}


WORLDPOP_100M_DIR <- file.path(PATHS$raw_covariate_data, "100m resolution population estimate WPP")

## Find the WorldPop 100m file for a country and year.
## Naming changed partway through: <iso3>_ppp_<year>_UNadj.tif (2000-2014),
## <iso3>_pop_<year>_CN_100m_R2025A_v1.tif (2015+), so match either.
locate_worldpop_100m_file <- function(iso3, year) {
  iso_lower <- tolower(iso3)
  
  candidates <- list.files(
    WORLDPOP_100M_DIR,
    pattern = paste0("^", iso_lower, "_(ppp|pop)_", year, "_.*\\.tif$"),
    full.names = TRUE,
    ignore.case = TRUE
  )
  
  if (length(candidates) == 0) {
    return(NA_character_)
  }
  if (length(candidates) > 1) {
    warning("[worldpop/", iso3, "/", year, "] multiple files matched (",
            paste(basename(candidates), collapse = ", "),
            ") - using the first one. Check WORLDPOP_100M_DIR for duplicates ",
            "or an unexpectedly broad pattern match.")
  }
  
  candidates[1]
}

## Classify a 100m population-count raster as rural (1) / not rural (0) by density
## (< 300 people/km2 = rural). NA cells stay NA.
classify_rural_from_pop <- function(pop_r) {
  area_km2 <- terra::cellSize(pop_r, unit = "km", mask = TRUE)
  density  <- pop_r / area_km2   # people per km2, varies cell-to-cell with latitude
  
  ## City and Town both count as "not rural" here
  rural <- as.numeric(density < 300)
  rural[is.na(pop_r)] <- NA   # re-apply the true no-data mask
  rural
}

## Build (and cache) the 1km proportion-rural raster for one country-year:
## 100m counts -> crop/mask -> classify -> average-resample to the template
compute_prop_rural_1km <- function(iso3, year, template, admin0) {
  cache_dir <- file.path(PATHS$harmonised_grid_root, "_worldpop_degurba_cache")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  cache_path <- file.path(cache_dir, paste0(iso3, "_", year, "_prop_rural_1km.tif"))
  
  is_land <- !is.na(values(template)[, 1])
  
  ## Only reuse the cache if it is complete over land; otherwise recompute
  if (file.exists(cache_path)) {
    cached <- tryCatch(rast(cache_path), error = function(e) NULL)
    if (!is.null(cached) && !anyNA(values(cached)[is_land])) {
      return(cached)
    }
    message("[prop_rural_degurba/", iso3, "/", year, "] cached file exists but is incomplete ",
            "(stale, pre-gap-fill) - recomputing.")
  }
  
  pop_path <- locate_worldpop_100m_file(iso3, year)
  if (is.na(pop_path)) {
    warning("[prop_rural_degurba/", iso3, "/", year, "] no WorldPop 100m file found - skipping this year.")
    return(NULL)
  }
  
  message("[prop_rural_degurba/", iso3, "/", year, "] classifying at 100m (", Sys.time(), ")...")
  pop_r <- rast(pop_path)
  pop_r <- crop_mask_to_country(pop_r, admin0)
  rural_100m <- classify_rural_from_pop(pop_r)
  
  prop_rural_1km <- resample(rural_100m, template, method = "average")
  
  ## Fill land cells left NA by WorldPop/GADM edge mismatches, so extraction at a
  ## (displaced) DHS cluster point never hits a hole
  prop_rural_1km <- fill_na_gaps_worldpop_style(prop_rural_1km, is_land)
  
  writeRaster(prop_rural_1km, cache_path, overwrite = TRUE)
  message("[prop_rural_degurba/", iso3, "/", year, "] done (", Sys.time(), ").")
  prop_rural_1km
}


# Build the annual proportion-rural stack for one country
process_prop_rural_degurba <- function(iso3) {
  template <- get_prediction_template_grid(iso3)
  admin0 <- load_gadm(iso3, 0)
  
  real_year_rasters <- list()
  for (yr in STUDY_YEARS) {
    r <- tryCatch(
      compute_prop_rural_1km(iso3, yr, template, admin0),
      error = function(e) {
        warning("[prop_rural_degurba/", iso3, "/", yr, "] failed: ", conditionMessage(e))
        NULL
      }
    )
    if (!is.null(r)) real_year_rasters[[as.character(yr)]] <- r
  }
  if (length(real_year_rasters) == 0) {
    warning("[prop_rural_degurba/", iso3, "] no usable years at all - skipping this covariate for this country.")
    return(invisible(NULL))
  }
  all_years <- apply_nearest_year_fallback(real_year_rasters, STUDY_YEARS)
  availability <- setNames(
    ifelse(as.character(STUDY_YEARS) %in% names(real_year_rasters), "real", "fallback"),
    as.character(STUDY_YEARS)
  )
  manifest_rows[[length(manifest_rows) + 1]] <<-
    write_annual_stack(iso3, "prop_rural_degurba", all_years, availability)
}

for (iso in COUNTRIES) {
  tryCatch(process_prop_rural_degurba(iso),
           error = function(e) warning("[prop_rural_degurba/", iso, "] failed: ", conditionMessage(e)))
}



## Optional visual check: plot the City/Town/Rural classes at 100m for one
## country-year to eyeball the thresholds. Run manually on 1-2 countries first.
check_degurba_classification <- function(iso3, year) {
  admin0 <- load_gadm(iso3, 0)
  pop_path <- locate_worldpop_100m_file(iso3, year)
  pop_r <- crop_mask_to_country(rast(pop_path), admin0)
  
  area_km2 <- terra::cellSize(pop_r, unit = "km", mask = TRUE)
  density <- pop_r / area_km2
  
  class_r <- terra::classify(
    density,
    rbind(c(-Inf, 300, 0),      # rural
          c(300, 1500, 2),      # town
          c(1500, Inf, 3)),     # city
    include.lowest = TRUE
  )
  class_r[is.na(pop_r)] <- NA
  terra::plot(class_r, main = paste(iso3, year, "- 0 rural / 2 town / 3 city (density-only)"),
              col = c("grey90", "orange", "red"))
  terra::plot(vect(admin0), add = TRUE, border = "black")
}


# check_degurba_classification("AGO", 2020)



## ---- Step 7: g2Covariates layers (downloaded by script 11.0) - currently disabled
## Harmonises the already-downloaded files onto the template and records real vs fallback years.
# G2C_LAYERS <- c("built_S_dist", "Built_surface",
#                 "highway_dist_osm", "viirs_fvf")
#
# process_g2c_layer <- function(iso3, covariate_folder_name, short_name) {
#   template <- get_prediction_template_grid(iso3)
#   admin0 <- load_gadm(iso3, 0)
#   dir_path <- file.path(PATHS$g2c_raw, covariate_folder_name, iso3)
#   files <- list.files(dir_path, pattern = "\\.(tif|tiff)$", full.names = TRUE, ignore.case = TRUE)
#   if (length(files) == 0) {
#     warning("[", short_name, "/", iso3, "] no downloaded g2Covariates files found in ", dir_path,
#             " - has script 11.0's download loop been run for this covariate/country yet?")
#     return(invisible(NULL))
#   }
#   ## Extract year from filename - EDIT ME if g2c_download()'s naming pattern
#   ## differs from a plain 4-digit year token (check against the before/after
#   ## diff logic already documented for g2c_get_raster_path() in the design notes).
#   file_years <- str_extract(basename(files), "(20[0-4][0-9])")
#   if (any(is.na(file_years))) {
#     warning("[", short_name, "/", iso3, "] could not parse a year from some filenames: ",
#             paste(basename(files)[is.na(file_years)], collapse = ", "))
#   }
#   keep <- !is.na(file_years)
#   files <- files[keep]; file_years <- file_years[keep]
#   real_year_rasters <- list()
#   for (i in seq_along(files)) {
#     r <- crop_mask_to_country(rast(files[i]), admin0)
#     real_year_rasters[[file_years[i]]] <- resample(r, template, method = "bilinear")
#   }
#   all_years <- apply_nearest_year_fallback(real_year_rasters, STUDY_YEARS)
#   availability <- setNames(
#     ifelse(as.character(STUDY_YEARS) %in% names(real_year_rasters), "real", "fallback"),
#     as.character(STUDY_YEARS)
#   )
#   manifest_rows[[length(manifest_rows) + 1]] <<-
#     write_annual_stack(iso3, short_name, all_years, availability)
# }
#
# for (iso in COUNTRIES) {
#   for (layer in G2C_LAYERS) process_g2c_layer(iso, layer, layer)
# }






# ---- Step 8: distance to national / admin-1 border (static, from GADM) ------
## Distance (in metres) from each cell to the national (level 0) or admin-1 (level 1) boundary lines
process_border_distance <- function(iso3, short_name, level) {
  template <- get_prediction_template_grid(iso3)
  cache_path <- file.path(PATHS$harmonised_grid_root, "_border_distance_cache",
                          paste0(iso3, "_", short_name, ".tif"))
  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  
  if (!file.exists(cache_path)) {
    boundary_sf <- load_gadm(iso3, level)
    
    ## The simplify tolerance is in CRS units, so force EPSG:4326 (degrees):
    ## 0.005 degrees ~ 500m. In a metric CRS it would be 5mm.
    if (is.na(sf::st_crs(boundary_sf)) ) {
      stop("[", short_name, "/", iso3, "] boundary_sf has no CRS set - check load_gadm()")
    }
    if (sf::st_crs(boundary_sf) != sf::st_crs(4326)) {
      boundary_sf <- sf::st_transform(boundary_sf, 4326)
    }
    
    boundary_sf <- sf::st_simplify(boundary_sf, dTolerance = 0.005, preserveTopology = TRUE)
    
    ## Drop any polygons that simplification turned into empty geometry
    n_before <- nrow(boundary_sf)
    boundary_sf <- boundary_sf[!sf::st_is_empty(boundary_sf), ]
    n_after <- nrow(boundary_sf)
    if (n_after < n_before) {
      warning("[", short_name, "/", iso3, "] ", n_before - n_after,
              " polygon(s) became empty after simplification and were dropped")
    }
    if (n_after == 0) {
      stop("[", short_name, "/", iso3, "] ALL polygons empty after simplification - ",
           "check boundary_sf validity / CRS before this step")
    }
    
    ## Take the boundary LINES first, then union. Unioning polygons would
    ## dissolve the internal admin-1 edges and leave only the national outline,
    ## making dist_admin1_border a copy of dist_national_border.
    boundary_lines <- boundary_sf %>%
      sf::st_geometry() %>%
      sf::st_boundary() %>%
      sf::st_union() %>%
      sf::st_cast("MULTILINESTRING")
    
    if (sf::st_is_empty(boundary_lines)) {
      stop("[", short_name, "/", iso3, "] boundary_lines is EMPTY after boundary/union/cast - ",
           "this is why the raster was blank. Inspect boundary_sf before this point.")
    }
    
    r <- harmonise_distance(sf::st_sf(geometry = boundary_lines), template)
    
    ## Never cache a blank raster - it would be reloaded on every re-run
    n_valid <- sum(!is.na(terra::values(r)))
    if (n_valid == 0) {
      stop("[", short_name, "/", iso3, "] harmonise_distance() returned an ALL-NA raster - ",
           "check CRS alignment between boundary_lines (", sf::st_crs(boundary_lines)$input,
           ") and template (", terra::crs(template, describe = TRUE)$name, ")")
    }
    rng <- terra::minmax(r)
    message("[", short_name, "/", iso3, "] distance raster range: ",
            round(rng[1], 1), " to ", round(rng[2], 1),
            " | ", n_valid, "/", terra::ncell(r), " non-NA cells")
    
    terra::writeRaster(r, cache_path, overwrite = TRUE)
  } else {
    message("[", short_name, "/", iso3, "] using cached distance raster")
    r <- rast(cache_path)
    
    ## Flag a blank cached raster straight away
    n_valid <- sum(!is.na(terra::values(r)))
    if (n_valid == 0) {
      warning("[", short_name, "/", iso3, "] CACHED raster is ALL-NA - delete ", cache_path,
              " and re-run to rebuild it with the fixed logic")
    }
  }
  
  year_rasters <- setNames(replicate(length(STUDY_YEARS), r, simplify = FALSE), as.character(STUDY_YEARS))
  availability <- setNames(rep("static (time-invariant)", length(STUDY_YEARS)), as.character(STUDY_YEARS))
  manifest_rows[[length(manifest_rows) + 1]] <<-
    write_annual_stack(iso3, short_name, year_rasters, availability)
}

## Delete previously cached border-distance rasters so they rebuild with the fixed logic
cache_dir <- file.path(PATHS$harmonised_grid_root, "_border_distance_cache")
old_caches <- list.files(cache_dir, pattern = "^(.*)_(dist_national_border|dist_admin1_border)\\.tif$",
                         full.names = TRUE)
if (length(old_caches) > 0) {
  message("Deleting ", length(old_caches), " pre-fix cached border-distance rasters so they rebuild cleanly")
  file.remove(old_caches)
}

for (iso in COUNTRIES) {
  process_border_distance(iso, "dist_national_border", 0)
  process_border_distance(iso, "dist_admin1_border", 1)
}

## ---- Step 9: conflict (ACLED -> admin-2, 2-year fatal-event lookback) ---------
## For each study year, an admin-2 area is flagged 1 if it had an ACLED event in
## that year or the year before.
CONFLICT_FATAL_ONLY <- TRUE   # only count events with fatalities > 0 (still an open question - confirm)

process_conflict <- function(iso3) {
  template <- get_prediction_template_grid(iso3)
  admin2 <- load_gadm(iso3, 2)
  acled_raw <- readxl::read_excel(PATHS$acled_file)
  ## EDIT ME: confirm the country column name in your ACLED export
  is_this_country <- toupper(trimws(as.character(acled_raw$country))) ==
    toupper(trimws(COUNTRY_NAMES[[iso3]]))
  
  
  acled_country <- acled_raw[which(is_this_country), ]
  if (CONFLICT_FATAL_ONLY) {
    acled_country <- acled_country[acled_country$fatalities > 0, ]
  }
  acled_country$event_date <- as.Date(acled_country$event_date)
  acled_country$event_year <- as.integer(format(acled_country$event_date, "%Y"))
  acled_sf <- st_as_sf(acled_country, coords = c("longitude", "latitude"), crs = 4326)
  acled_join <- st_join(acled_sf, st_transform(admin2, 4326))
  
  real_year_rasters <- list()
  for (yr in STUDY_YEARS) {
    window_events <- acled_join %>% filter(event_year >= yr - 1, event_year <= yr)
    admin2_flag <- admin2 %>%
      mutate(value = as.integer(admin2$GID_2 %in% unique(window_events$GID_2)))
    real_year_rasters[[as.character(yr)]] <- harmonise_rasterize_admin2(admin2_flag, template)
  }
  availability <- setNames(rep("real (computed every year)", length(STUDY_YEARS)), as.character(STUDY_YEARS))
  manifest_rows[[length(manifest_rows) + 1]] <<-
    write_annual_stack(iso3, "conflict_adm2", real_year_rasters, availability)
}


for (iso in COUNTRIES) {
  tryCatch(process_conflict(iso), error = function(e)
    warning("[conflict_adm2/", iso, "] failed: ", conditionMessage(e),
            " - check ACLED country-name/iso3 field matching and GID_2 column name for your GADM version."))
}


## ---- Step 10: gridded wealth index (Lee et al. 2022) ----------------------
## Unzip a country's wealth-index CSV once into a cache folder and return its path.
## Files are "<Country Name>_estimated_wealth_index.csv.zip" in PATHS$wealth_dataverse.
unzip_wealth_csv <- function(iso3) {
  country_name <- COUNTRY_NAMES[[iso3]]
  zip_path <- file.path(PATHS$wealth_dataverse,
                        paste0(country_name, "_estimated_wealth_index.csv.zip"))
  if (!file.exists(zip_path)) {
    warning("[wealth_raster/", iso3, "] zip not found: ", zip_path)
    return(NA_character_)
  }
  
  cache_dir <- file.path(PATHS$wealth_dataverse, "_unzipped", iso3)
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  
  csv_out <- list.files(cache_dir, pattern = "\\.csv$", full.names = TRUE)
  if (length(csv_out) == 0) {
    utils::unzip(zip_path, exdir = cache_dir)
    csv_out <- list.files(cache_dir, pattern = "\\.csv$", full.names = TRUE)
  }
  if (length(csv_out) == 0) {
    warning("[wealth_raster/", iso3, "] unzip of ", zip_path, " produced no .csv file")
    return(NA_character_)
  }
  csv_out[1]
}

## Build the wealth raster (static): rasterize the points directly, or use IDW if sparse
process_wealth_raster <- function(iso3) {
  template <- get_prediction_template_grid(iso3)
  
  f <- unzip_wealth_csv(iso3)
  if (is.na(f)) return(invisible(NULL))
  
  df <- read_csv(f, show_col_types = FALSE)
  names(df) <- tolower(names(df))
  lon_col <- intersect(names(df), c("lon", "longitude", "longnum", "x"))[1]
  lat_col <- intersect(names(df), c("lat", "latitude", "latnum", "y"))[1]
  val_col <- intersect(names(df), c("wealth_index", "value", "estimated_wealth_index",
                                    "wealth", "estimated_iwi"))[1]
  
  if (any(is.na(c(lon_col, lat_col, val_col)))) {
    warning("[wealth_raster/", iso3, "] could not identify lon/lat/value columns in ", f,
            " - found columns: ", paste(names(df), collapse = ", "))
    return(invisible(NULL))
  }
  
  ## Choose rasterize vs IDW from how much of the land a direct rasterize covers
  r_direct <- harmonise_point_csv(df, template, lon_col = lon_col, lat_col = lat_col,
                                  value_col = val_col, method = "rasterize")
  land_mask <- !is.na(template)
  n_land    <- as.numeric(terra::global(land_mask, "sum", na.rm = TRUE)[1, 1])
  n_covered <- as.numeric(terra::global(!is.na(r_direct) & land_mask, "sum", na.rm = TRUE)[1, 1])
  coverage_frac <- if (n_land > 0) n_covered / n_land else 0
  use_idw <- coverage_frac < 0.5   # under half covered -> interpolate instead
  message("[wealth_raster/", iso3, "] direct rasterize covers ", round(coverage_frac * 100, 1),
          "% of land cells (", n_covered, " / ", n_land, ") - using method = '",
          if (use_idw) "idw" else "rasterize", "'.")
  
  r <- if (use_idw) {
    harmonise_point_csv(df, template, lon_col = lon_col, lat_col = lat_col,
                        value_col = val_col, method = "idw")
  } else {
    r_direct
  }
  
  year_rasters <- setNames(replicate(length(STUDY_YEARS), r, simplify = FALSE), as.character(STUDY_YEARS))
  availability <- setNames(rep("static (time-invariant)", length(STUDY_YEARS)), as.character(STUDY_YEARS))
  manifest_rows[[length(manifest_rows) + 1]] <<-
    write_annual_stack(iso3, "wealth_raster", year_rasters, availability)
}

invisible(lapply(COUNTRIES, process_wealth_raster))



## ---- Step 11: IHME water / sanitation (annual 2015-2017, then static) -------
## Source: IHME LMIC WASH. Years after the last real file repeat that year.
process_ihme_annual_then_static <- function(iso3, short_name, folder_name, file_year_pattern) {
  template <- get_prediction_template_grid(iso3)
  admin0 <- load_gadm(iso3, 0)
  dir_path <- file.path(PATHS$raw_covariate_data, folder_name)
  files <- list.files(dir_path, pattern = "\\.tif$", full.names = TRUE, ignore.case = TRUE)
  file_years <- str_extract(basename(files), file_year_pattern)
  real_year_rasters <- list()
  for (i in seq_along(files)) {
    if (is.na(file_years[i])) next
    r <- crop_mask_to_country(rast(files[i]), admin0)
    real_year_rasters[[file_years[i]]] <- resample(r, template, method = "bilinear")
  }
  if (length(real_year_rasters) == 0) {
    warning("[", short_name, "/", iso3, "] no year-tagged files found in ", dir_path, " - skipping.")
    return(invisible(NULL))
  }
  all_years <- apply_nearest_year_fallback(real_year_rasters, STUDY_YEARS)
  availability <- setNames(
    ifelse(as.character(STUDY_YEARS) %in% names(real_year_rasters), "real", "fallback"),
    as.character(STUDY_YEARS)
  )
  manifest_rows[[length(manifest_rows) + 1]] <<-
    write_annual_stack(iso3, short_name, all_years, availability)
}
for (iso in COUNTRIES) {
  process_ihme_annual_then_static(iso, "water_access",      "access to water",      "(200[0-9]|201[0-7])")
  process_ihme_annual_then_static(iso, "sanitation_access", "access to sanitation", "(200[0-9]|201[0-7])")
}

## ---- Step 12: IHME education layers ------------------------------------------
## Only edu_mean_f is active; the other layers are commented out.
## The loader prints whether the file was single-band (static) or multi-band (annual).
EDU_LAYERS <- list(
  # list(short = "edu_zero_f",       folder = "zero education",        pattern = "ZEROPROP_15_49_FEMALE"),
  # list(short = "edu_zero_m",       folder = "zero education",        pattern = "ZEROPROP_15_49_MALE"),
  # list(short = "edu_noprimary_f",  folder = "no primary education",  pattern = "NOPRIMARYPROP_15_49_FEMALE"),
  # list(short = "edu_noprimary_m",  folder = "no primary education",  pattern = "NOPRIMARYPROP_15_49_MALE"),
  # list(short = "edu_primary_f",    folder = "primary education",     pattern = "PRIMARYPROP_15_49_FEMALE"),
  # list(short = "edu_primary_m",    folder = "primary education",     pattern = "PRIMARYPROP_15_49_MALE"),
  # list(short = "edu_secondary_f",  folder = "secondary education",   pattern = "SECONDARYPROP_1?549_FEMALE"),
  # list(short = "edu_secondary_m",  folder = "secondary education",   pattern = "SECONDARYPROP_1?549_MALE"),
  list(short = "edu_mean_f",       folder = "mean education",        pattern = "MEAN_15_49_FEMALE")
  # list(short = "edu_mean_m",       folder = "mean education",        pattern = "MEAN_15_49_MALE")
)

process_ihme_education <- function(iso3, spec) {
  template <- get_prediction_template_grid(iso3)
  admin0 <- load_gadm(iso3, 0)
  dir_path <- file.path(PATHS$raw_covariate_data, spec$folder)
  files <- list.files(dir_path, pattern = spec$pattern, full.names = TRUE, ignore.case = TRUE)
  files <- files[grepl("\\.tif$", files, ignore.case = TRUE)]
  if (length(files) == 0) {
    warning("[", spec$short, "/", iso3, "] no file matching '", spec$pattern, "' in ", dir_path)
    return(invisible(NULL))
  }
  
  r_full <- rast(files[1])
  
  if (nlyr(r_full) == 1) {
    message("[", spec$short, "/", iso3, "] single band - treating as STATIC.")
    r <- crop_mask_to_country(r_full, admin0)
    r <- resample(r, template, method = "bilinear")
    year_rasters <- setNames(replicate(length(STUDY_YEARS), r, simplify = FALSE), as.character(STUDY_YEARS))
    availability <- setNames(rep("static (SINGLE FILE - verify)", length(STUDY_YEARS)), as.character(STUDY_YEARS))
  } else {
    ## Multi-band: one band per year, spanning the <start>_<end> range in the
    ## filename (e.g. "...EDU_2000_2017_MEAN..." -> bands 1:18 = 2000:2017)
    yr_range <- str_extract(basename(files[1]), "(19|20)\\d{2}_(19|20)\\d{2}")
    if (is.na(yr_range)) {
      stop("[", spec$short, "/", iso3, "] ", nlyr(r_full),
           " bands but no <start>_<end> range found in '", basename(files[1]), "'")
    }
    start_end <- as.integer(strsplit(yr_range, "_")[[1]])
    band_years <- as.character(seq(start_end[1], start_end[2]))
    if (length(band_years) != nlyr(r_full)) {
      stop("[", spec$short, "/", iso3, "] filename implies ", length(band_years),
           " years (", yr_range, ") but raster has ", nlyr(r_full), " bands - mismatch, inspect manually.")
    }
    
    real_year_rasters <- list()
    for (b in seq_len(nlyr(r_full))) {
      rb <- crop_mask_to_country(r_full[[b]], admin0)
      real_year_rasters[[band_years[b]]] <- resample(rb, template, method = "bilinear")
    }
    year_rasters <- apply_nearest_year_fallback(real_year_rasters, STUDY_YEARS)
    availability <- setNames(
      ifelse(as.character(STUDY_YEARS) %in% names(real_year_rasters), "real", "fallback"),
      as.character(STUDY_YEARS)
    )
  }
  
  manifest_rows[[length(manifest_rows) + 1]] <<-
    write_annual_stack(iso3, spec$short, year_rasters, availability)
}

for (iso in COUNTRIES) {
  for (spec in EDU_LAYERS) process_ihme_education(iso, spec)
}



## ---- Step 13: VIIRS VNL v2.1 nighttime lights (annual) - currently disabled ---
## Global annual "average_masked" composites, downloaded manually from
## https://eogdata.mines.edu/products/vnl/#annual_v2 . One global file per year,
## so years are the outer loop. There is no 2012 file (VIIRS started April 2012),
## so 2012 is filled from 2013 by the nearest-year fallback. The year is parsed
## from the filename - edit the regex if your filenames differ.

# ensure_decompressed_tif <- function(path) {
#   if (!grepl("\\.gz$", path, ignore.case = TRUE)) return(path)
#   if (!requireNamespace("R.utils", quietly = TRUE)) {
#     stop("Please run install.packages('R.utils') to auto-decompress the .tif.gz files.")
#   }
#   cache_dir <- file.path(PATHS$viirs_vnl_raw, "_decompressed")
#   dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
#   out_path <- file.path(cache_dir, sub("\\.gz$", "", basename(path), ignore.case = TRUE))
#   if (!file.exists(out_path)) {
#     message("[viirs_ntl] decompressing ", basename(path), " (one-off, cached after this)")
#     R.utils::gunzip(path, destname = out_path, remove = FALSE, overwrite = TRUE)
#   }
#   out_path
# }
#
# process_viirs_ntl_all_countries <- function() {
#   files <- list.files(PATHS$viirs_vnl_raw, pattern = "average_masked.*\\.tif(\\.gz)?$",
#                       full.names = TRUE, ignore.case = TRUE, recursive = TRUE)
#   if (length(files) == 0) {
#     warning("[viirs_ntl] no VNL average_masked files found under ", PATHS$viirs_vnl_raw)
#     return(invisible(NULL))
#   }
#
#   file_years <- str_extract(basename(files), "(20[0-2][0-9])")
#   keep <- !is.na(file_years)
#   if (any(!keep)) {
#     warning("[viirs_ntl] could not parse a year from: ", paste(basename(files)[!keep], collapse = ", "))
#   }
#   files <- files[keep]; file_years <- file_years[keep]
#
#   dup <- duplicated(file_years)
#   if (any(dup)) {
#     warning("[viirs_ntl] multiple files matched for year(s) ", paste(unique(file_years[dup]), collapse = ", "),
#             " - using the first match for each.")
#     files <- files[!dup]; file_years <- file_years[!dup]
#   }
#
#   real_year_rasters <- setNames(vector("list", length(COUNTRIES)), COUNTRIES)
#   for (iso3 in COUNTRIES) real_year_rasters[[iso3]] <- list()
#
#   for (i in seq_along(files)) {
#     yr <- file_years[i]
#     src_path <- ensure_decompressed_tif(files[i])
#     message("[viirs_ntl] opening ", yr, ": ", basename(src_path))
#     r_global <- tryCatch(rast(src_path), error = function(e) {
#       warning("[viirs_ntl/", yr, "] could not open ", src_path, ": ", conditionMessage(e))
#       NULL
#     })
#     if (is.null(r_global)) next
#
#     for (iso3 in COUNTRIES) {
#       template <- get_prediction_template_grid(iso3)
#       admin0 <- load_gadm(iso3, 0)
#       r <- crop_mask_to_country(r_global, admin0)
#       real_year_rasters[[iso3]][[yr]] <- resample(r, template, method = "bilinear")
#     }
#     rm(r_global); gc()
#   }
#
#   for (iso3 in COUNTRIES) {
#     yr_rasters <- real_year_rasters[[iso3]]
#     if (length(yr_rasters) == 0) {
#       warning("[viirs_ntl/", iso3, "] no usable VNL years - skipping.")
#       next
#     }
#     all_years <- apply_nearest_year_fallback(yr_rasters, STUDY_YEARS)
#     availability <- setNames(
#       ifelse(as.character(STUDY_YEARS) %in% names(yr_rasters), "real", "fallback"),
#       as.character(STUDY_YEARS)
#     )
#     manifest_rows[[length(manifest_rows) + 1]] <<-
#       write_annual_stack(iso3, "viirs_ntl", all_years, availability)
#   }
# }
#
# process_viirs_ntl_all_countries()




## ---- Step 14: write the covariate-availability manifest - currently disabled --
# manifest_df <- bind_rows(manifest_rows)
# saveRDS(manifest_df, PATHS$covariate_dict_file)
# write_csv(manifest_df, sub("\\.rds$", ".csv", PATHS$covariate_dict_file))
# message("\n[12.0 done] Harmonisation manifest written to ", PATHS$covariate_dict_file,
#         " (", nrow(manifest_df), " rows). Review the 'status' column for any ",
#         "'fallback' entries you didn't expect, and check the console for warnings ",
#         "above before moving on to 13.0.")


library(terra)

## ---- Quick viewer: plot one covariate band for one country and year ----------
view_covariate_year <- function(iso3, short_name, year) {
  path <- file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, ".tif"))
  if (!file.exists(path)) stop("No file found at: ", path)
  
  r <- rast(path)
  if (!as.character(year) %in% names(r)) {
    stop(short_name, " only has bands for years: ", paste(names(r), collapse = ", "))
  }
  
  band <- r[[as.character(year)]]
  plot(band, main = paste(iso3, short_name, year))
  invisible(band)
}

# example
#view_covariate_year("MOZ", "wealth_raster", 2015)


view_covariate_year("AGO", "dhs_sba_5km", 2015)