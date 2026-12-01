## =============================================================================
## 14.0_dhs_covariate_interpolation.R
##
## STAGE 3: turn each sparse, survey-years-only DHS covariate (from 13.0) into
## a COMPLETE annual surface for every study year, by fitting a "simplified"
## version of the main spatiotemporal model - same Matern SPDE spatial field
## x AR(1)-linked-by-year structure as the main MCV1 model in 15.0, but with
## NO fixed-effect covariates - the space-time random field alone does the
## interpolating. This is the method described in Utazi et al.'s 2026 Nigeria
## DTP/MCV1 paper for exactly this problem (household wealth, education, SBA,
## health card, stunting, media - here extended to your 6 additional DHS
## covariates using the identical mechanism).
##
## REWRITTEN (this version) to actually match that description. A previous
## version of this script used classical gstat space-time ordinary kriging
## (separable exponential variogram, delta-method uncertainty) - a reasonable
## cheaper substitute, but NOT what the header comment (or the thesis Methods
## text) claims this script does. This version fits a real Binomial INLA-SPDE
## model: logit(p) = intercept + spatiotemporal field, field ~ Matern SPDE x
## AR(1)-grouped-by-year, using the SAME mesh-building, PC-prior and
## standardisation conventions already shared with 15.0/17.0 via
## 00_config_and_helpers.R (get_or_build_mesh(), build_pc_spde(),
## ar1_hyper_pc). Uncertainty comes from real posterior draws
## (inla.posterior.sample()), projected onto the grid exactly like 17.0 does
## for the main model - not a marginal/delta-method approximation.
##
## MESH SHARING WITH 15.0: this script now runs BEFORE 15.0 in the pipeline,
## so it is the one that builds and caches each country's SPDE mesh (from
## every available DHS cluster location for that country, across all
## covariates - not a per-covariate subset), via get_or_build_mesh(iso3, loc).
## 15.0 then calls get_or_build_mesh(iso3) (no loc) and transparently reuses
## the SAME cached mesh - this is deliberate: it keeps the DHS-covariate
## interpolation and the final model on an identical spatial discretisation,
## and is exactly how get_or_build_mesh() was designed to be used (whichever
## script runs first builds it; everything after reuses it). If you would
## rather 15.0's own cluster set define the mesh, delete
## <Harmonised_1km_grid>/<ISO3>/spde_mesh.rds before running 15.0 so it
## rebuilds from its own locations instead.
##
## WHY NO FIXED-EFFECT COVARIATES: this mirrors Utazi's purpose exactly - the
## space-time field alone is what interpolates a DHS covariate between survey
## rounds and across space; adding covariates here would just be modelling
## one covariate using others, which is not the point of this step.
##
## This version still krigeS (now: predicts via the fitted SPDE field)
## DIRECTLY onto TWO target grids instead of one coarse-then-resample pass:
##   1. The exact PREDICTION grid 17.0 uses (get_prediction_template_grid(),
##      5x5km by default) - following standard WorldPop/IHME LBD practice of
##      modelling AT the resolution you will publish/predict at. This is what
##      17.0 now reads directly (dhs_<name>_5km.tif / _5km_sd.tif).
##   2. The native 1km land template, produced by disaggregating (bilinear
##      resample) surface (1) - used ONLY for cluster-level covariate
##      extraction in 15.0 (model fitting needs a covariate value AT each
##      DHS cluster's point location). Written to dhs_<name>.tif / _sd.tif.
## Both surfaces are gap-filled to be WALL-TO-WALL: every land cell gets a
## value, with no cap on the fill that could leave a hole.
##
## Output goes into the SAME folder/naming convention as 12.0
## (Harmonised_1km_grid/<ISO3>/dhs_<short_name>.tif, one band per study year).
##
## STATUS: these DHS-derived covariates are EXPLORATORY per the project's
## methods-vs-code reconciliation note (2026-09-29) - the final model's
## covariate set is the externally-sourced gridded layers from 12.0 only.
## This script's output is used for the exploratory comparison described in
## the thesis Methods, not fed into 15.0's final SELECTED_COVARIATES unless
## you've since decided otherwise - check 15.0's actual covariate list if
## you're unsure which is currently true.
## =============================================================================

#source("00_config_and_helpers.R")


dhs_long <- readRDS(file.path(PATHS$dhs_extracted, "dhs_covariates_standardised.rds"))

## Must match the DHS_COLUMN_MAP tags in 13.0 exactly (this script doesn't
## source 13.0, so the list is repeated here rather than relying on shared state).
DHS_COVARIATE_NAMES <- c( "dhs_sba",
                          #"dhs_health_card",
                          "dhs_anc",
                          #"dhs_anc_skilled",
                          #"dhs_pnc",
                          "dhs_literacy"#,
                          #"dhs_hh_slum",
                          #"dhs_urban_slum",
                          #"dhs_facility_delivery",
                          #"dhs_child_sex",
                          #"dhs_healthcare_barrier"
                          #"dhs_wealth",
                          #"dhs_education"
)

## Posterior draws used for this step's uncertainty. Deliberately fewer than
## 17.0's N_POSTERIOR_SAMPLES (default 1000) - this runs once per covariate
## PER COUNTRY (up to 8 countries x 8 covariates = 64 fits), and these
## surfaces are an exploratory input, not the primary inferential target of
## the thesis. Increase if you want tighter DHS-covariate CIs and can afford
## the runtime.
N_SAMPLES_DHS <- 200   ## EDIT ME

## Set TRUE to ignore existing outputs and re-fit/overwrite everything
## (needed when the prediction grid has changed).
FORCE_RERUN <- TRUE

## NEW (WorldPop/IHME-convention surfaces): guaranteed-complete gap fill -
## every land cell gets a value, with no cap on the fill that could leave a
## hole. An iterative growing-window focal mean does almost all of the work;
## a handful of truly unreachable cells (an isolated sliver with no valid
## neighbour at ANY radius) fall back to that year's country-wide mean,
## logged explicitly so you can see if that fallback ever actually fires.
fill_na_gaps <- function(r, land_mask, max_iter = 40) {
  for (i in seq_len(max_iter)) {
    if (!anyNA(values(r)[land_mask])) break
    w <- min(5 + 2 * i, 21)   # grow the window as cheap small-radius passes stall
    r <- terra::focal(r, w = w, fun = "mean", na.policy = "only", na.rm = TRUE)
  }
  still_na <- land_mask & is.na(values(r)[, 1])
  if (any(still_na)) {
    fallback <- mean(values(r)[land_mask], na.rm = TRUE)
    message("    -> ", sum(still_na), " land cell(s) still NA after gap-filling - ",
            "filling with the country-wide mean (", round(fallback, 4), ").")
    values(r)[still_na] <- fallback
  }
  values(r)[!land_mask] <- NA
  r
}

## =============================================================================
## Fit a Binomial INLA-SPDE model for ONE DHS covariate in ONE country - no
## fixed-effect covariates, just an intercept and a Matern SPDE spatial field
## grouped by year with an AR(1) temporal link (control.group), using the
## SAME shared mesh/SPDE/prior helpers as 15.0 and 17.0. Then projects the
## fitted field (via real posterior draws, not a marginal approximation)
## directly onto the 5km prediction grid and onto the 1km land template.
## =============================================================================
fit_and_interpolate_one_covariate <- function(iso3, covariate_name, mesh, spde) {
  df <- dhs_long %>%
    filter(country == iso3, !is.na(.data[[covariate_name]]), !is.na(LONGNUM), !is.na(LATNUM)) %>%
    filter(birth_year %in% STUDY_YEARS)
  
  if (nrow(df) == 0) {
    warning("[14.0] ", iso3, "/", covariate_name, ": no usable cluster observations - skipping ",
            "(this covariate will be UNAVAILABLE for ", iso3, ").")
    return(invisible(NULL))
  }
  
  n_col <- paste0(covariate_name, "_n")
  if (!n_col %in% names(df) || all(is.na(df[[n_col]]))) {
    warning("[14.0] ", iso3, "/", covariate_name, ": ", n_col, " is missing/entirely NA - skipping ",
            "(this covariate will be UNAVAILABLE for ", iso3, ").")
    return(invisible(NULL))
  }
  n_trials <- round(df[[n_col]])
  prop <- df[[covariate_name]]
  y_success <- round(prop * n_trials)
  bad <- is.na(n_trials) | n_trials <= 0 | is.na(y_success) | y_success > n_trials
  if (any(bad)) {
    message("[14.0] ", iso3, "/", covariate_name, ": dropping ", sum(bad),
            " cluster(s) with a missing/invalid trial count.")
    df <- df[!bad, ]; n_trials <- n_trials[!bad]; y_success <- y_success[!bad]
  }
  if (nrow(df) == 0) {
    warning("[14.0] ", iso3, "/", covariate_name, ": no clusters left with a usable trial count - skipping.")
    return(invisible(NULL))
  }
  
  n_data_years <- n_distinct(df$birth_year)
  message("[14.0] ", iso3, "/", covariate_name, ": ", nrow(df), " cluster-cohort rows across ",
          n_data_years, " birth year(s) (", paste(sort(unique(df$birth_year)), collapse = ", "), "). ",
          "NOTE: the AR(1)-grouped field spans the full ", length(STUDY_YEARS), "-year study period ",
          "regardless of n_data_years - years without data borrow from the fitted field via the ",
          "AR(1) link, exactly as the main model does for non-survey years.")
  
  ## ---- INLA-SPDE, no covariates: logit(p) = intercept + field -----------------
  n_group <- length(STUDY_YEARS)
  year_group <- match(df$birth_year, STUDY_YEARS)
  
  A_est <- INLA::inla.spde.make.A(mesh, loc = cbind(df$LONGNUM, df$LATNUM),
                                  group = year_group, n.group = n_group)
  field_index <- INLA::inla.spde.make.index("field", n.spde = spde$n.spde, n.group = n_group)
  
  stack_est <- INLA::inla.stack(
    data    = list(y = y_success, Ntrials = n_trials),
    A       = list(A_est, 1),
    effects = list(field_index, list(intercept = rep(1, nrow(df)))),
    tag     = "est"
  )
  
  formula <- y ~ 0 + intercept +
    f(field, model = spde, group = field.group,
      control.group = list(model = "ar1", hyper = ar1_hyper_pc))
  
  fit <- tryCatch(
    INLA::inla(
      formula, family = "binomial",
      data = INLA::inla.stack.data(stack_est),
      Ntrials = INLA::inla.stack.data(stack_est)$Ntrials,
      control.predictor = list(A = INLA::inla.stack.A(stack_est), compute = FALSE, link = 1),
      control.compute = list(config = TRUE)
    ),
    error = function(e) { message("[14.0 DEBUG] INLA fit error (", iso3, "/", covariate_name, "): ",
                                  conditionMessage(e)); NULL }
  )
  if (is.null(fit)) {
    warning("[14.0] ", iso3, "/", covariate_name, ": INLA-SPDE fit failed - skipping ",
            "(this covariate will be UNAVAILABLE for ", iso3, ").")
    return(invisible(NULL))
  }
  
  ## ---- posterior draws of intercept + field, same mechanism as 17.0 -----------
  sel <- list(intercept = 1, field = 0)
  samples <- tryCatch(
    INLA::inla.posterior.sample(N_SAMPLES_DHS, fit, selection = sel),
    error = function(e) { message("[14.0 DEBUG] posterior sample error (", iso3, "/", covariate_name, "): ",
                                  conditionMessage(e)); NULL }
  )
  if (is.null(samples)) {
    warning("[14.0] ", iso3, "/", covariate_name, ": could not draw posterior samples - skipping.")
    return(invisible(NULL))
  }
  latent_names <- rownames(samples[[1]]$latent)
  intercept_rows <- grep("^intercept:", latent_names)
  field_rows <- grep("^field:", latent_names)
  if (length(field_rows) != spde$n.spde * n_group) {
    warning("[14.0] ", iso3, "/", covariate_name, ": expected ", spde$n.spde * n_group,
            " field latent rows, found ", length(field_rows), " - mesh/n.group mismatch, skipping.")
    return(invisible(NULL))
  }
  intercept_draws <- vapply(samples, function(s) s$latent[intercept_rows, 1], numeric(1))
  field_draws_full <- do.call(cbind, lapply(samples, function(s) s$latent[field_rows, 1]))
  rm(samples); gc()
  
  ## ---- project onto the 5km prediction grid, one study year at a time --------
  pred_template <- get_prediction_template_grid(iso3)
  n_cells_total <- terra::ncell(pred_template)
  pred_land <- !is.na(terra::values(pred_template)[, 1])
  land_cell_ids <- which(pred_land)
  pred_xy <- terra::xyFromCell(pred_template, land_cell_ids)
  A_grid <- INLA::inla.spde.make.A(mesh, loc = pred_xy)
  
  short_name <- paste0("dhs_", sub("^dhs_", "", covariate_name))
  mean_rasters_5km <- list(); sd_rasters_5km <- list()
  
  for (g in seq_along(STUDY_YEARS)) {
    field_draws_g <- field_draws_full[((g - 1) * spde$n.spde + 1):(g * spde$n.spde), , drop = FALSE]
    eta <- as.matrix(A_grid %*% field_draws_g)
    eta <- sweep(eta, 2, intercept_draws, "+")
    p <- inv_logit(eta)
    
    p_mean <- rowMeans(p)
    p_sd   <- if (requireNamespace("matrixStats", quietly = TRUE)) matrixStats::rowSds(p) else apply(p, 1, sd)
    
    full_mean <- rep(NA_real_, n_cells_total); full_mean[land_cell_ids] <- p_mean
    full_sd   <- rep(NA_real_, n_cells_total); full_sd[land_cell_ids]   <- p_sd
    
    r_mean <- terra::setValues(pred_template, full_mean)
    r_sd   <- terra::setValues(pred_template, full_sd)
    ## guarantees a complete surface even if any grid cell's A-row was all-zero
    ## (a land cell lying outside every mesh triangle - shouldn't happen given
    ## the mesh is built to cover the whole country, but gap-fill is a free,
    ## harmless safety net either way)
    r_mean <- fill_na_gaps(r_mean, pred_land)
    r_sd   <- fill_na_gaps(r_sd,   pred_land)
    
    mean_rasters_5km[[as.character(STUDY_YEARS[g])]] <- r_mean
    sd_rasters_5km[[as.character(STUDY_YEARS[g])]]   <- r_sd
  }
  rm(field_draws_full, A_grid); gc()
  
  mean_stack_5km <- rast(mean_rasters_5km[as.character(STUDY_YEARS)]); names(mean_stack_5km) <- as.character(STUDY_YEARS)
  sd_stack_5km   <- rast(sd_rasters_5km[as.character(STUDY_YEARS)]);   names(sd_stack_5km)   <- as.character(STUDY_YEARS)
  writeRaster(mean_stack_5km, file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, "_5km.tif")), overwrite = TRUE)
  writeRaster(sd_stack_5km,   file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, "_5km_sd.tif")), overwrite = TRUE)
  
  ## ---- disaggregate the COMPLETE 5km surface to 1km for 15.0's cluster-level --
  ## covariate extraction (model fitting needs a value AT each cluster point,
  ## which still lives on the finer land-definition template).
  template_1km <- get_template_grid(iso3)
  is_land_1km <- !is.na(values(template_1km)[, 1])
  mean_stack_1km <- terra::resample(mean_stack_5km, template_1km, method = "bilinear")
  sd_stack_1km   <- terra::resample(sd_stack_5km,   template_1km, method = "bilinear")
  for (i in seq_len(terra::nlyr(mean_stack_1km))) {
    values(mean_stack_1km[[i]])[!is_land_1km] <- NA
    values(sd_stack_1km[[i]])[!is_land_1km] <- NA
    mean_stack_1km[[i]] <- fill_na_gaps(mean_stack_1km[[i]], is_land_1km)
    sd_stack_1km[[i]]   <- fill_na_gaps(sd_stack_1km[[i]],   is_land_1km)
  }
  writeRaster(mean_stack_1km, file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, ".tif")), overwrite = TRUE)
  writeRaster(sd_stack_1km,   file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, "_sd.tif")), overwrite = TRUE)
  
  model_dir <- file.path(PATHS$harmonised_grid_root, iso3, "dhs_interp_models")
  dir.create(model_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(list(fit_summary = summary(fit), mesh_id = iso3, covariate = covariate_name,
               n_data_years = n_data_years, n_posterior_samples = N_SAMPLES_DHS,
               method = "inla_spde_ar1_no_covariates"),
          file.path(model_dir, paste0(short_name, "_fit.rds")))
  
  message("  -> wrote ", short_name, "_5km.tif/_5km_sd.tif (prediction grid) and ",
          short_name, ".tif/_sd.tif (1km, for cluster extraction), ",
          length(STUDY_YEARS), " years, via Binomial INLA-SPDE + AR(1), no covariates")
  
  data.frame(country = iso3, short_name = short_name, n_clusters = nrow(df),
             n_data_years = n_data_years, method = "inla_spde_ar1")
}


## NEW: true completeness check - zero NA over the given land mask across
## every band, not just "no band that's entirely NA".
surface_is_fully_filled <- function(path, land_mask) {
  if (!file.exists(path)) return(FALSE)
  r <- tryCatch(rast(path), error = function(e) NULL)
  if (is.null(r)) return(FALSE)
  if (terra::nlyr(r) != length(STUDY_YEARS)) return(FALSE)
  if (terra::ncell(r) != length(land_mask)) return(FALSE)   # geometry sanity check
  vals <- terra::values(r)[land_mask, , drop = FALSE]
  all(!is.na(vals))
}

## NEW: cheap path for a covariate whose 1km surface is ALREADY fully filled -
## just aggregate it down to the prediction grid instead of re-running the
## (expensive) INLA fit. Same aggregation convention 17.0 uses for external
## covariates (fun = "mean"); safe here because the source has no NA to worry about.
align_filled_surface_to_5km <- function(iso3, short_name) {
  mean_path <- file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, ".tif"))
  sd_path   <- file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, "_sd.tif"))
  
  mean_stack <- rast(mean_path)
  sd_stack   <- if (file.exists(sd_path)) rast(sd_path) else NULL
  
  pred_template <- get_prediction_template_grid(iso3)
  pred_land <- !is.na(values(pred_template)[, 1])
  
  mean_stack_5km <- terra::aggregate(mean_stack, fact = PRED_RES_FACTOR, fun = "mean", na.rm = TRUE)
  for (i in seq_len(terra::nlyr(mean_stack_5km))) {
    values(mean_stack_5km[[i]])[!pred_land] <- NA
  }
  writeRaster(mean_stack_5km, file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, "_5km.tif")), overwrite = TRUE)
  
  if (!is.null(sd_stack)) {
    sd_stack_5km <- terra::aggregate(sd_stack, fact = PRED_RES_FACTOR, fun = "mean", na.rm = TRUE)
    for (i in seq_len(terra::nlyr(sd_stack_5km))) {
      values(sd_stack_5km[[i]])[!pred_land] <- NA
    }
    writeRaster(sd_stack_5km, file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, "_5km_sd.tif")), overwrite = TRUE)
  }
  
  message("  -> aligned already-complete 1km surface to ", short_name, "_5km.tif (no re-fitting needed).")
}

interp_summary <- list()
for (iso in rev(COUNTRIES)) {
  
  template_1km <- get_template_grid(iso)
  is_land_1km <- !is.na(values(template_1km)[, 1])
  pred_template <- get_prediction_template_grid(iso)
  pred_land <- !is.na(values(pred_template)[, 1])
  
  ## ---- build (or load) ONE shared mesh for this country, from every --------
  ## available DHS cluster location (not a per-covariate subset) - this is
  ## the SAME mesh 15.0 will subsequently reuse via get_or_build_mesh(iso)
  ## with no `loc` argument. See header note on mesh sharing.
  country_clusters <- dhs_long %>%
    filter(country == iso, !is.na(LONGNUM), !is.na(LATNUM)) %>%
    distinct(LONGNUM, LATNUM)
  if (nrow(country_clusters) == 0) {
    warning("[14.0] ", iso, ": no DHS cluster locations at all - skipping every covariate for this country.")
    next
  }
  mesh <- get_or_build_mesh(iso, loc = as.matrix(country_clusters[, c("LONGNUM", "LATNUM")]))
  spde <- build_pc_spde(mesh, iso)
  
  for (cov in rev(DHS_COVARIATE_NAMES)) {
    short_name <- paste0("dhs_", sub("^dhs_", "", cov))
    out_mean     <- file.path(PATHS$harmonised_grid_root, iso, paste0(short_name, ".tif"))
    out_sd       <- file.path(PATHS$harmonised_grid_root, iso, paste0(short_name, "_sd.tif"))
    out_mean_5km <- file.path(PATHS$harmonised_grid_root, iso, paste0(short_name, "_5km.tif"))
    out_sd_5km   <- file.path(PATHS$harmonised_grid_root, iso, paste0(short_name, "_5km_sd.tif"))
    
    ## 1. already fully done at 5km - nothing to do
    if (!FORCE_RERUN &&
        surface_is_fully_filled(out_mean_5km, pred_land) &&
        surface_is_fully_filled(out_sd_5km, pred_land)) {
      message("[14.0] ", iso, "/", cov, ": 5km prediction-grid surface already complete - skipping.")
      next
    }
    
    ## 2. 1km surface already fully filled - just align it to 5km (cheap, no re-fitting)
    if (!FORCE_RERUN &&
        surface_is_fully_filled(out_mean, is_land_1km) &&
        surface_is_fully_filled(out_sd, is_land_1km)) {
      message("[14.0] ", iso, "/", cov, ": 1km surface is already fully filled - ",
              "aligning it to the 5km grid instead of re-fitting.")
      align_filled_surface_to_5km(iso, short_name)
      next
    }
    
    ## 3. not complete (or doesn't exist) - run the full INLA-SPDE fit + predict
    res <- tryCatch(
      fit_and_interpolate_one_covariate(iso, cov, mesh, spde),
      error = function(e) {
        warning("[14.0] ", iso, "/", cov, " FAILED: ", conditionMessage(e))
        NULL
      }
    )
    if (!is.null(res)) interp_summary[[length(interp_summary) + 1]] <- res
  }
}

interp_summary_df <- bind_rows(interp_summary)
out_path <- file.path(PATHS$harmonised_grid_root, "dhs_interpolation_summary.csv")
write_csv(interp_summary_df, out_path)



## =============================================================================
## Readiness check: which <country x DHS covariate> combos actually have BOTH
## the final 1km surface (for 15.0 cluster extraction) AND the final 5km
## prediction-grid surface (for 17.0) ready - i.e. fully usable right now.
## =============================================================================
check_final_surfaces_ready <- function() {
  rows <- list()
  for (iso in COUNTRIES) {
    template_1km <- get_template_grid(iso)
    is_land_1km <- !is.na(values(template_1km)[, 1])
    pred_template <- get_prediction_template_grid(iso)
    pred_land <- !is.na(values(pred_template)[, 1])
    
    for (cov in DHS_COVARIATE_NAMES) {
      short_name <- paste0("dhs_", sub("^dhs_", "", cov))
      mean_path  <- file.path(PATHS$harmonised_grid_root, iso, paste0(short_name, ".tif"))
      sd_path    <- file.path(PATHS$harmonised_grid_root, iso, paste0(short_name, "_sd.tif"))
      mean5_path <- file.path(PATHS$harmonised_grid_root, iso, paste0(short_name, "_5km.tif"))
      sd5_path   <- file.path(PATHS$harmonised_grid_root, iso, paste0(short_name, "_5km_sd.tif"))
      
      ready_1km <- surface_is_fully_filled(mean_path, is_land_1km) && surface_is_fully_filled(sd_path, is_land_1km)
      ready_5km <- surface_is_fully_filled(mean5_path, pred_land) && surface_is_fully_filled(sd5_path, pred_land)
      ready <- ready_1km && ready_5km
      
      status <- if (ready) {
        "READY - 1km + 5km (prediction-grid) surfaces both complete"
      } else if (ready_1km && !ready_5km) {
        "PARTIAL - 1km complete, 5km missing/incomplete - will be cheaply aligned on next run"
      } else if (file.exists(mean_path) || file.exists(mean5_path)) {
        "PARTIAL - existing output is not fully filled - will be re-fit on next run"
      } else {
        "NOT ATTEMPTED - no output of any kind found"
      }
      
      rows[[length(rows) + 1]] <- tibble(
        country = iso, covariate = short_name,
        final_surface_ready = ready, ready_1km = ready_1km, ready_5km = ready_5km,
        status = status
      )
    }
  }
  bind_rows(rows)
}

surface_readiness <- check_final_surfaces_ready()
print(surface_readiness, n = Inf)
write_csv(surface_readiness, file.path(PATHS$harmonised_grid_root, "dhs_surface_readiness_check.csv"))

message("\n[14.0 readiness check] ", sum(surface_readiness$final_surface_ready), " / ", nrow(surface_readiness),
        " country x covariate combinations have BOTH final surfaces (1km and 5km) ready to use.",
        "\nSee dhs_surface_readiness_check.csv - the 'status' column explains exactly what's",
        " missing for everything that isn't ready yet.")



message("\n[14.0 done] Interpolation summary written to ", out_path, " (",
        nrow(interp_summary_df), " successful covariate x country fits out of ",
        length(COUNTRIES) * length(DHS_COVARIATE_NAMES), " attempted). Method: Binomial ",
        "INLA-SPDE, Matern spatial field x AR(1)-grouped-by-year, no fixed-effect covariates ",
        "(matches Utazi et al. 2026's DHS-covariate interpolation approach).")


view_covariate_maps <- function(iso3, covariate_name, years = NULL, resolution = c("1km", "5km")) {
  resolution <- match.arg(resolution)
  short_name <- paste0("dhs_", sub("^dhs_", "", covariate_name))
  suffix <- if (resolution == "5km") "_5km" else ""
  mean_path <- file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, suffix, ".tif"))
  sd_path   <- file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, suffix, "_sd.tif"))
  
  if (!file.exists(mean_path)) {
    stop("No surface found for ", iso3, "/", short_name, " (", resolution, ") at ", mean_path,
         " - has 14.0 been run (successfully) for this country/covariate?")
  }
  
  mean_stack <- rast(mean_path)
  sd_stack   <- if (file.exists(sd_path)) rast(sd_path) else NULL
  
  if (!is.null(years)) {
    years <- as.character(years)
    mean_stack <- mean_stack[[years]]
    if (!is.null(sd_stack)) sd_stack <- sd_stack[[years]]
  }
  
  boundary <- load_gadm(iso3, 0)
  
  plot(mean_stack, range = c(0, 1), col = hcl.colors(50, "YlGnBu", rev = TRUE),
       main = paste0(iso3, " / ", short_name, " (", resolution, ") - ", names(mean_stack)))
  plot(sf::st_geometry(boundary), add = TRUE, border = "grey30")
  
  if (!is.null(sd_stack)) {
    plot(sd_stack, col = hcl.colors(50, "Reds", rev = TRUE),
         main = paste0(iso3, " / ", short_name, " SD (", resolution, ") - ", names(sd_stack)))
  }
  
  cluster_df <- dhs_long %>%
    filter(country == iso3, !is.na(.data[[covariate_name]]), !is.na(LONGNUM), !is.na(LATNUM))
  if (nrow(cluster_df) > 0) {
    yr_to_plot <- if (!is.null(years)) years[1] else names(mean_stack)[1]
    pal <- hcl.colors(50, "YlGnBu", rev = TRUE)
    plot(mean_stack[[yr_to_plot]], range = c(0, 1), col = pal,
         main = paste0(iso3, " / ", short_name, " (", resolution, ", ", yr_to_plot, ") with observed cluster points"))
    point_cols <- pal[cut(cluster_df[[covariate_name]], breaks = seq(0, 1, length.out = 51), include.lowest = TRUE)]
    points(cluster_df$LONGNUM, cluster_df$LATNUM, bg = point_cols, pch = 21, cex = 0.7, col = "black")
  }
  
  invisible(list(mean = mean_stack, sd = sd_stack))
}


plot_mean_year <- function(iso3, covariate_name, year, resolution = c("1km", "5km")) {
  resolution <- match.arg(resolution)
  short_name <- paste0("dhs_", sub("^dhs_", "", covariate_name))
  suffix <- if (resolution == "5km") "_5km" else ""
  r <- rast(file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, suffix, ".tif")))
  plot(r[[as.character(year)]], range = c(0, 1), col = hcl.colors(50, "YlGnBu", rev = TRUE),
       main = paste0(iso3, " / ", short_name, " (", resolution, ") - ", year))
}

plot_sd_year <- function(iso3, covariate_name, year, resolution = c("1km", "5km")) {
  resolution <- match.arg(resolution)
  short_name <- paste0("dhs_", sub("^dhs_", "", covariate_name))
  suffix <- if (resolution == "5km") "_5km" else ""
  r <- rast(file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, suffix, "_sd.tif")))
  plot(r[[as.character(year)]], col = hcl.colors(50, "Reds", rev = TRUE),
       main = paste0(iso3, " / ", short_name, " SD (", resolution, ") - ", year))
}