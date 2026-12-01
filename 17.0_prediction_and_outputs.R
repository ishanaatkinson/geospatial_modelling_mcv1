## =============================================================================
## 17.0_prediction_and_outputs.R
##
## STAGE 6 (final): posterior predictive MCV1 coverage surfaces on the 5km grid
## for every study year, including years with no survey, saved as PDF maps and
## as RDS objects for later work (district-level aggregation, post-COVID
## inequity analysis).
##
## YEARS WITHOUT SURVEYS: the AR(1)-linked spatial field from 15.0 covers every
## year in STUDY_YEARS. Years with no data borrow from neighbouring years and
## from the covariates, so their credible intervals are wider. These years are
## flagged in the maps and outputs. For long gaps (e.g. MWI 2015-2021) the
## estimate is mostly a smooth path between surveyed years plus covariate
## effects, so it cannot show a sharp change (e.g. a COVID dip) that no survey
## observed.
##
## UNCERTAINTY: joint posterior samples (inla.posterior.sample) of the fixed
## effects and the spatial field at mesh-node resolution, projected onto the
## grid. Use these samples, not marginal SDs, for anything you aggregate later
## (see prediction_assets_<ISO3>.rds).
##
## The cluster-level iid nugget from 15.0 is NOT added to grid predictions: it is
## cluster-specific extra-binomial noise, so the surfaces show the smooth
## underlying coverage.
##
## Notes on the method:
##   - Grid covariates are standardised with the mean/sd saved by 15.0 before
##     being multiplied by the coefficient draws.
##   - inla.posterior.sample() only samples the intercept, covariates and field.
##   - The grid is processed in chunks of cells to limit memory (NGA/TZA).
##   - Cells with NA covariates are left NA; covariate rasters are checked to
##     match the template geometry.
##
## Output per country (under Model_outputs_MCV1/predictions/<ISO3>/):
##   mcv1_mean_5km.tif / mcv1_ci_width_5km.tif / mcv1_lower_5km.tif / mcv1_upper_5km.tif
##       multi-band GeoTIFFs, one band per study year
##   mcv1_field_mean_5km.tif / mcv1_field_sd_5km.tif - spatial field alone (logit scale)
##   mcv1_surfaces_<ISO3>.rds      - the same rasters, wrapped for RDS
##   prediction_assets_<ISO3>.rds  - mesh, draws, scale_info etc. for re-projection
##   mcv1_national_summary_<ISO3>.csv - per-year unweighted grid mean, CI width,
##       and whether that year had survey data
##   mcv1_maps_<ISO3>.pdf          - one page per study year: mean + CI width
## =============================================================================

#source("00_config_and_helpers.R")

N_POSTERIOR_SAMPLES <- 1000   ## EDIT ME - increase for smoother CIs if runtime allows
CHUNK_SIZE <- 100000         # grid cells processed at once; lower if you run out of memory
PRED_RES_FACTOR <- 5          # 1 = 1km (original), 5 = 5x5km
RES_TAG <- paste0(PRED_RES_FACTOR, "km")



## Row quantiles: matrixStats if installed, base R otherwise
row_quantile <- function(m, p) {
  if (requireNamespace("matrixStats", quietly = TRUE)) {
    as.numeric(matrixStats::rowQuantiles(m, probs = p))
  } else {
    apply(m, 1, quantile, probs = p, names = FALSE)
  }
}

## ---- Display-only low-population / barren-land mask -------------------------
## Follows the published convention (Local Burden of Disease Vaccine Coverage
## Collaborators, Nature 2021, Fig. 1-2 legends): a cell is greyed out for
## display if it is "barren or sparsely vegetated" (ESA-CCI land cover) or has
## fewer than 10 people per 1x1km pixel (WorldPop). Cells are NOT removed from
## the prediction grid - every land cell still gets a modelled value.
ESA_CCI_BARREN_CODE <- 200   # EDIT ME to match your ESA-CCI LCCS file's "Bare areas" code if different

build_low_population_display_mask <- function(iso3, year, template_1km, pop_threshold = 10) {
  admin0 <- load_gadm(iso3, 0)
  
  # Low-population criterion (WorldPop)
  pop_path <- tryCatch(find_worldpop_pop_file(iso3, year), error = function(e) NA_character_)
  low_pop_1km <- NULL
  if (!is.na(pop_path)) {
    pop_r <- crop_mask_to_country(rast(pop_path), admin0)
    pop_r <- resample(pop_r, template_1km, method = "bilinear")
    low_pop_1km <- pop_r < pop_threshold
  } else {
    warning("[display_mask/", iso3, "/", year, "] no WorldPop file - population criterion skipped.")
  }
  
  # Barren-land criterion (ESA-CCI land cover)
  barren_1km <- NULL
  esa_files <- list.files(PATHS$raw_covariate_data, pattern = "ESA.*CCI.*LC.*\\.tif$",
                          recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (length(esa_files) > 0) {
    lc_r <- crop_mask_to_country(rast(esa_files[1]), admin0)
    lc_r <- resample(lc_r, template_1km, method = "near")   # categorical - never bilinear
    barren_1km <- lc_r == ESA_CCI_BARREN_CODE
  } else {
    warning("[display_mask/", iso3, "] no ESA-CCI land-cover file found - barren/sparse criterion skipped ",
            "(you don't have this layer yet; mask will be population-threshold only until you add it).")
  }
  
  mask_r <- if (!is.null(low_pop_1km) && !is.null(barren_1km)) (low_pop_1km | barren_1km)
  else if (!is.null(low_pop_1km)) low_pop_1km
  else if (!is.null(barren_1km)) barren_1km
  else { m <- template_1km; values(m) <- 0; m }
  mask_r[is.na(template_1km)] <- NA
  mask_r
}

## Rasterise an admin polygon layer onto the template; returns the raster of
## integer ids plus a lookup from id to the admin unit's identifier
build_admin_lookup <- function(template, admin_sf, id_col_candidates) {
  id_col <- id_col_candidates[id_col_candidates %in% names(admin_sf)][1]
  if (is.na(id_col)) stop("[17.0] none of ", paste(id_col_candidates, collapse = ", "),
                          " found in: ", paste(names(admin_sf), collapse = ", "))
  admin_sf$.int_id <- seq_len(nrow(admin_sf))
  admin_vect <- terra::vect(admin_sf)
  if (!terra::same.crs(admin_vect, template)) admin_vect <- terra::project(admin_vect, terra::crs(template))
  r <- terra::rasterize(admin_vect, template, field = ".int_id", background = NA)
  list(raster = r, id_table = setNames(admin_sf[[id_col]], as.character(admin_sf$.int_id)))
}

## WorldPop population counts on the prediction grid (for population weighting)
build_population_weights <- function(iso3, year, template) {
  admin0 <- load_gadm(iso3, 0)
  pop_path <- tryCatch(find_worldpop_pop_file(iso3, year), error = function(e) NA_character_)
  if (is.na(pop_path)) {
    warning("[pop_weights/", iso3, "/", year, "] no WorldPop file - using equal weights.")
    w <- template; values(w)[!is.na(values(template))] <- 1
    return(w)
  }
  template_1km <- get_template_grid(iso3)
  pop_1km <- crop_mask_to_country(rast(pop_path), admin0)
  pop_1km <- resample(pop_1km, template_1km, method = "bilinear")
  
  ## population is a count, so aggregate by sum, never mean
  pop_5km <- if (PRED_RES_FACTOR > 1) terra::aggregate(pop_1km, fact = PRED_RES_FACTOR, fun = "sum", na.rm = TRUE) else pop_1km
  if (!terra::compareGeom(pop_5km, template, stopOnError = FALSE)) pop_5km <- terra::resample(pop_5km, template, method = "near")
  pop_5km
}


## Matrix of one covariate on the grid: [land cells x study years]
build_grid_covariate_matrix <- function(iso3, short_name, is_land, template) {
  path <- file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, ".tif"))
  if (!file.exists(path)) return(NULL)
  stack <- rast(path)
  
  
  ## Cell i of the covariate must be cell i of the template
  if (!terra::compareGeom(stack, template, stopOnError = FALSE)) {
    stop("[17.0] ", iso3, "/", short_name, ": raster geometry differs from the template grid - ",
         "re-run 12.0 so it is harmonised to the template.")
  }
  available_years <- as.integer(names(stack))
  mat <- matrix(NA_real_, nrow = sum(is_land), ncol = length(STUDY_YEARS),
                dimnames = list(NULL, as.character(STUDY_YEARS)))
  vals <- terra::values(stack)[is_land, , drop = FALSE]
  colnames(vals) <- names(stack)
  for (yr in STUDY_YEARS) {
    use_year <- if (as.character(yr) %in% colnames(vals)) as.character(yr) else
      as.character(available_years[which.min(abs(available_years - yr))])
    mat[, as.character(yr)] <- vals[, use_year]
  }
  mat
}

## ---- Main prediction function: one country ----------------------------------
predict_country <- function(iso3) {
  message("\n==== Prediction: ", iso3, " ====")
  fit_path <- file.path(PATHS$model_output_root, iso3, "mcv1_model_fit.rds")
  if (!file.exists(fit_path)) {
    warning("[17.0] ", iso3, ": no fitted model (run 15.0 first) - skipping.")
    return(invisible(NULL))
  }
  meta <- load_model_metadata(iso3)   # stops if the 15.0 fit predates scaling
  fit  <- readRDS(fit_path)
  final_cols  <- meta$final_covariates
  short_names <- sub("^cl_env_", "", final_cols)
  scale_info  <- meta$scale_info
  years_with_data <- meta$years_with_data
  if (is.null(years_with_data)) years_with_data <- integer(0)
  if (!is.null(meta$study_years) && !identical(as.integer(meta$study_years), as.integer(STUDY_YEARS))) {
    stop("[17.0] ", iso3, ": STUDY_YEARS differs from the one used in 15.0 - refit or restore it.")
  }
  
  mesh <- get_or_build_mesh(iso3)
  spde <- build_pc_spde(mesh, iso3)
  n_group <- length(STUDY_YEARS)
  
  template <- get_prediction_template_grid(iso3)
  
  
  # Land-cell centroids (the mesh is in lon/lat, so convert if the template isn't)
  is_land <- !is.na(terra::values(template)[, 1])
  grid_xy <- terra::xyFromCell(template, which(is_land))
  if (!terra::is.lonlat(template)) {
    grid_xy <- terra::crds(terra::project(terra::vect(grid_xy, crs = terra::crs(template)), "EPSG:4326"))
  }
  
  
  if (nrow(grid_xy) != sum(is_land)) {
    stop("[17.0] ", iso3, ": centroid count doesn't match land-cell count - template problem.")
  }
  
  A_grid <- INLA::inla.spde.make.A(mesh, loc = grid_xy)
  n_grid <- nrow(grid_xy)
  
  ## ---- grid covariate matrices, one per final covariate, [n_grid x n_years] --
  covariate_matrices <- setNames(
    lapply(short_names, function(sn) build_grid_covariate_matrix(iso3, sn, is_land, template)),
    final_cols
  )
  missing_cov <- names(covariate_matrices)[sapply(covariate_matrices, is.null)]
  if (length(missing_cov) > 0) {
    stop("[17.0] ", iso3, ": harmonised grid covariate(s) missing for prediction: ",
         paste(missing_cov, collapse = ", "), " - re-run 12.0 for these before predicting.")
  }
  
  ## ---- standardise grid covariates with 15.0's saved mean/sd -------------------
  for (cn in final_cols) {
    i <- match(cn, scale_info$covariate)
    if (is.na(i)) stop("[17.0] ", iso3, ": no scale_info for ", cn, " - refit 15.0.")
    covariate_matrices[[cn]] <- (covariate_matrices[[cn]] - scale_info$mean[i]) / scale_info$sd[i]
  }
  ## sanity check on a mid-period year: scaled values should be roughly mean 0, sd 1
  mid_year <- as.character(STUDY_YEARS[ceiling(length(STUDY_YEARS) / 2)])
  check_covariates_look_scaled(
    as.data.frame(lapply(covariate_matrices, function(m) m[, mid_year])), final_cols, iso3)
  
  ## ---- posterior samples of intercept, fixed effects and spatial field -------
  message("[17.0] ", iso3, ": drawing ", N_POSTERIOR_SAMPLES, " posterior samples...")
  ## selection = only what is needed (0 = all indices of that component)
  sel <- c(list(intercept = 1, field = 0), setNames(as.list(rep(1, length(final_cols))), final_cols))
  samples <- INLA::inla.posterior.sample(N_POSTERIOR_SAMPLES, fit, selection = sel)
  latent_names <- rownames(samples[[1]]$latent)
  
  intercept_rows <- grep("^intercept:", latent_names)
  field_rows <- grep("^field:", latent_names)
  if (length(field_rows) != spde$n.spde * n_group) {
    stop("[17.0] ", iso3, ": expected ", spde$n.spde * n_group, " field latent rows, found ",
         length(field_rows), " - mesh/n.group mismatch between 15.0 and 17.0. Check STUDY_YEARS ",
         "and the cached mesh haven't changed since fitting.")
  }
  covariate_rows <- setNames(lapply(final_cols, function(cn) {
    r <- which(latent_names == paste0(cn, ":1"))
    if (length(r) != 1) stop("[17.0] ", iso3, ": can't find a unique latent row for ", cn)
    r
  }), final_cols)
  
  intercept_draws <- vapply(samples, function(s) s$latent[intercept_rows, 1], numeric(1))
  ## always a [n_samples x n_final_cols] matrix, even with one covariate
  covariate_draws <- do.call(cbind, lapply(final_cols, function(cn)
    vapply(samples, function(s) s$latent[covariate_rows[[cn]], 1], numeric(1))))
  colnames(covariate_draws) <- final_cols
  field_draws_full <- do.call(cbind, lapply(samples, function(s) s$latent[field_rows, 1]))
  ## field_draws_full: [(n.spde*n.group) x n_samples], group-major (group 1 nodes first)
  rm(samples); gc()
  
  ## ---- save the reusable ingredients for later (e.g. district-level) work ------
  out_dir <- file.path(PATHS$prediction_root, iso3)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  assets_path <- file.path(out_dir, paste0("prediction_assets_", iso3, ".rds"))
  saveRDS(list(
    mesh = mesh, n_group = n_group, study_years = STUDY_YEARS,
    years_with_data = years_with_data,
    final_covariates = final_cols,
    scale_info = scale_info,                    # covariates MUST be scaled with this
    intercept_draws = intercept_draws,          # [n_samples]
    covariate_draws = covariate_draws,          # [n_samples x n_final_cols], per-SD scale
    field_draws_full = field_draws_full,        # [(n.spde*n.group) x n_samples]
    note = paste(
      "To project onto new points/polygons: build A <- INLA::inla.spde.make.A(mesh, loc = <locations>),",
      "take year g's field draws as rows ((g-1)*mesh$n + 1):(g*mesh$n) of field_draws_full,",
      "STANDARDISE the covariate values at those locations with scale_info",
      "((x - mean) / sd) - covariate_draws are per-SD coefficients - then",
      "eta = intercept_draws + X_scaled %*% t(covariate_draws) + A %*% field_g, p = inv_logit(eta).",
      "Aggregate draws (e.g. population-weighted), THEN summarise. Years not in years_with_data",
      "have no survey data behind them."
    )
  ), assets_path)
  message("[17.0] ", iso3, ": prediction assets -> ", assets_path)
  
  ## ---- project to the 5km grid, year by year, in chunks -----------------------
  n_cells_total <- terra::ncell(template)
  land_cell_ids <- which(is_land)
  chunks <- split(seq_len(n_grid), ceiling(seq_len(n_grid) / CHUNK_SIZE))
  beta_t <- t(covariate_draws)                  # [n_final_cols x n_samples]
  
  mean_rasters <- list(); ciw_rasters <- list(); lo_rasters <- list(); hi_rasters <- list()
  national_summary <- list()
  
  for (g in seq_along(STUDY_YEARS)) {
    yr <- STUDY_YEARS[g]; yr_chr <- as.character(yr)
    field_draws_g <- field_draws_full[((g - 1) * spde$n.spde + 1):(g * spde$n.spde), , drop = FALSE]
    
    mean_vec <- lo_vec <- hi_vec <- rep(NA_real_, n_grid)
    for (idx in chunks) {
      X <- do.call(cbind, lapply(final_cols, function(cn) covariate_matrices[[cn]][idx, yr_chr]))
      ok <- stats::complete.cases(X)
      if (!any(ok)) next
      idx_ok <- idx[ok]
      eta <- as.matrix(A_grid[idx_ok, , drop = FALSE] %*% field_draws_g)   # [n_chunk x n_samples]
      eta <- sweep(eta, 2, intercept_draws, "+")
      eta <- eta + X[ok, , drop = FALSE] %*% beta_t
      p <- inv_logit(eta)
      mean_vec[idx_ok] <- rowMeans(p)
      lo_vec[idx_ok]   <- row_quantile(p, 0.025)
      hi_vec[idx_ok]   <- row_quantile(p, 0.975)
      rm(eta, p)
    }
    n_na <- sum(is.na(mean_vec))
    if (n_na > 0) message("  year ", yr, ": ", n_na, " land cells left NA (missing covariate values).")
    
    # Put a vector of land-cell values back onto the full grid as a raster
    to_raster <- function(v) {
      full <- rep(NA_real_, n_cells_total); full[land_cell_ids] <- v
      terra::setValues(template, full)
    }
    mean_rasters[[yr_chr]] <- to_raster(mean_vec)
    ciw_rasters[[yr_chr]]  <- to_raster(hi_vec - lo_vec)
    lo_rasters[[yr_chr]]   <- to_raster(lo_vec)
    hi_rasters[[yr_chr]]   <- to_raster(hi_vec)
    
    has_data <- yr %in% years_with_data
    national_summary[[yr_chr]] <- data.frame(
      year = yr, survey_data_this_year = has_data,
      grid_mean_coverage = mean(mean_vec, na.rm = TRUE),
      grid_mean_ci_width = mean(hi_vec - lo_vec, na.rm = TRUE))
    message("  year ", yr, if (has_data) "" else " [no survey data]",
            ": mean coverage (unweighted grid avg) = ", round(mean(mean_vec, na.rm = TRUE), 3),
            ", mean 95% CI width = ", round(mean(hi_vec - lo_vec, na.rm = TRUE), 3))
  }
  
  # One multi-band raster per quantity (band names = years)
  stack_years <- function(lst) { s <- rast(lst[as.character(STUDY_YEARS)]); names(s) <- as.character(STUDY_YEARS); s }
  mean_stack <- stack_years(mean_rasters)
  ciw_stack  <- stack_years(ciw_rasters)
  lo_stack   <- stack_years(lo_rasters)
  hi_stack   <- stack_years(hi_rasters)
  
  writeRaster(mean_stack, file.path(out_dir, "mcv1_mean_5km.tif"), overwrite = TRUE)
  writeRaster(ciw_stack,  file.path(out_dir, "mcv1_ci_width_5km.tif"), overwrite = TRUE)
  writeRaster(lo_stack,   file.path(out_dir, "mcv1_lower_5km.tif"), overwrite = TRUE)
  writeRaster(hi_stack,   file.path(out_dir, "mcv1_upper_5km.tif"), overwrite = TRUE)
  
  
  ## ---- spatiotemporal field alone on the 5km grid (logit scale) --------------
  ## Posterior mean and SD of the field (no intercept or covariates), one band per
  ## year. Positive = coverage higher than the covariates predict; negative = lower.
  field_mean_list <- list(); field_sd_list <- list()
  for (g in seq_along(STUDY_YEARS)) {
    yr_chr <- as.character(STUDY_YEARS[g])
    field_draws_g <- field_draws_full[((g - 1) * spde$n.spde + 1):(g * spde$n.spde), , drop = FALSE]
    f_mean <- f_sd <- rep(NA_real_, n_grid)
    for (idx in chunks) {
      fld <- as.matrix(A_grid[idx, , drop = FALSE] %*% field_draws_g)   # [n_chunk x n_samples]
      f_mean[idx] <- rowMeans(fld)
      f_sd[idx]   <- if (requireNamespace("matrixStats", quietly = TRUE)) matrixStats::rowSds(fld) else apply(fld, 1, sd)
    }
    full <- rep(NA_real_, n_cells_total)
    full[land_cell_ids] <- f_mean; field_mean_list[[yr_chr]] <- terra::setValues(template, full)
    full[land_cell_ids] <- f_sd;   field_sd_list[[yr_chr]]   <- terra::setValues(template, full)
  }
  field_mean_stack <- rast(field_mean_list); names(field_mean_stack) <- as.character(STUDY_YEARS)
  field_sd_stack   <- rast(field_sd_list);   names(field_sd_stack)   <- as.character(STUDY_YEARS)
  writeRaster(field_mean_stack, file.path(out_dir, "mcv1_field_mean_5km.tif"), overwrite = TRUE)
  writeRaster(field_sd_stack,   file.path(out_dir, "mcv1_field_sd_5km.tif"),   overwrite = TRUE)
  message("[17.0] ", iso3, ": spatial field rasters -> ", out_dir)
  
  
  save_spatraster_rds(list(mean = mean_stack, ci_width = ciw_stack, lower = lo_stack, upper = hi_stack),
                      file.path(out_dir, paste0("mcv1_surfaces_", iso3, ".rds")))
  write_csv(bind_rows(national_summary),
            file.path(out_dir, paste0("mcv1_national_summary_", iso3, ".csv")))
  ## grid_mean_coverage is an unweighted average over 5km cells, NOT a
  ## population-weighted national coverage - weight by under-1 population
  ## (from the draws in prediction_assets) for anything you report.
  
  ## ---- PDF maps, one page per year --------------------------------------------
  pdf_path <- file.path(out_dir, paste0("mcv1_maps_", iso3, ".pdf"))
  grDevices::cairo_pdf(pdf_path, width = 11, height = 6, onefile = TRUE)
  ## cairo_pdf instead of pdf(): the base pdf() device anti-aliases adjacent
  ## raster cells and leaves hairline white gaps even when every cell has a value
  for (yr in STUDY_YEARS) {
    flag <- if (yr %in% years_with_data) "" else "\n(no survey data - model-based only)"
    par(mfrow = c(1, 2), mar = c(2, 2, 4, 4))
    plot(mean_stack[[as.character(yr)]], main = paste0(COUNTRY_NAMES[[iso3]], " MCV1 coverage, ", yr, flag),
         col = hcl.colors(50, "YlGnBu", rev = TRUE), range = c(0, 1))
    plot(ciw_stack[[as.character(yr)]], main = paste0(COUNTRY_NAMES[[iso3]], " 95% CI width, ", yr, flag),
         col = hcl.colors(50, "Reds", rev = TRUE))
  }
  dev.off()
  message("[17.0] ", iso3, ": maps -> ", pdf_path)
  
  rm(fit, field_draws_full, covariate_matrices, A_grid); gc()
  invisible(NULL)
}

## ---- Run prediction (COUNTRIES[3:4] = MOZ and MWI; change the index to run others) ----
for (iso in COUNTRIES[3:4]) {
  tryCatch(predict_country(iso),
           error = function(e) warning("[17.0] ", iso, " FAILED: ", conditionMessage(e)))
}

message("\n[17.0 done] Prediction surfaces, PDFs and reusable posterior-draw assets written under ",
        PATHS$prediction_root, ". For district-level aggregation, use prediction_assets_<ISO3>.rds ",
        "(remember: covariates must be standardised with its scale_info) - see its note field.")