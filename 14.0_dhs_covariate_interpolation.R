## =============================================================================
## 14.0_dhs_covariate_interpolation.R
##
## STAGE 3: turn each sparse, survey-years-only DHS covariate (output of 13.0)
## into a complete annual surface for every study year. Each covariate gets a
## space-time random field (Matern SPDE, AR(1) across years) with no fixed-effect
## covariates, so the field alone does the interpolating. This follows Utazi et
## al.'s Nigeria DTP/MCV1 paper for DHS covariates (wealth, education, SBA,
## health card, ANC, literacy, slum status, etc.).
##
## Reuses the helpers from 00_config_and_helpers.R (get_or_build_mesh(),
## build_pc_spde(), ar1_hyper_pc, inv_logit(), get_template_grid(),
## get_prediction_template_grid()).
##
## MESH SHARING WITH 15.0: this script runs first, so it builds and caches each
## country's SPDE mesh from all DHS cluster locations. 15.0 then reuses that same
## mesh. To let 15.0's clusters define the mesh instead, delete
## <Harmonised_1km_grid>/<ISO3>/spde_mesh.rds before running 15.0.
##
## OUTPUT (in Harmonised_1km_grid/):
##   <ISO3>/dhs_<name>.tif          1km, one band per study year (for 15.0)
##   <ISO3>/dhs_<name>_sd.tif       1km posterior SD
##   <ISO3>/dhs_<name>_5km.tif      prediction-grid resolution (for 17.0)
##   <ISO3>/dhs_<name>_5km_sd.tif   prediction-grid SD
##   <ISO3>/dhs_interp_models/dhs_<name>_fit.rds
##   dhs_interpolation_summary.csv      (updated after every covariate)
##   dhs_surface_readiness_check.csv    (updated after every covariate)
##
## Runtime notes:
##   - options(warn = 1) prints warnings immediately instead of batching them.
##   - int.strategy = "eb" fits at the posterior mode only (much faster than the
##     default grid over hyperparameters), as in 15.0.
##   - ts_message() prints timestamped progress so a slow fit is distinguishable
##     from a hung one; write_and_verify() checks every raster write.
##   - An INLA smoke test runs first and stops early if INLA is not working.
##   - Countries run smallest DHS sample first.
##   - dhs_not_stunted is excluded: 13.0 does not map it, so the column does not
##     exist in dhs_long. Add it back once a HAZ variable is extracted and mapped.
## =============================================================================

#source("00_config_and_helpers.R")

options(warn = 1)   # print warnings immediately

SCRIPT_START_TIME <- Sys.time()

# Timestamped message, flushed straight away
ts_message <- function(...) {
  message(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ...)
  flush.console()
}

## ---- 0. INLA smoke test - stop early if INLA itself is broken ----------------
CHECK_INLA_WORKS <- TRUE   ## EDIT ME: set FALSE to skip (not recommended)

# Fit a tiny toy binomial SPDE model to confirm INLA works on this machine
run_inla_smoke_test <- function() {
  ts_message("Running a quick INLA sanity check (tiny toy mesh + binomial SPDE fit, ",
             "should take well under a minute) before starting the real fits. If this hangs ",
             "or errors, the problem is your local INLA installation/binary, not this script.")
  t0 <- Sys.time()
  ok <- tryCatch({
    set.seed(1)
    pts <- cbind(stats::runif(60, 0, 1), stats::runif(60, 0, 1))
    mesh_t <- INLA::inla.mesh.2d(loc = pts, max.edge = c(0.15, 0.4), cutoff = 0.05)
    spde_t <- INLA::inla.spde2.pcmatern(mesh_t, prior.range = c(0.5, 0.5), prior.sigma = c(1, 0.5))
    A_t    <- INLA::inla.spde.make.A(mesh_t, loc = pts)
    idx_t  <- INLA::inla.spde.make.index("field", n.spde = spde_t$n.spde)
    n_trial <- sample(20:50, 60, replace = TRUE)
    y_t <- stats::rbinom(60, n_trial, 0.4)
    stack_t <- INLA::inla.stack(
      data = list(y = y_t, Ntrials = n_trial), A = list(A_t, 1),
      effects = list(idx_t, list(intercept = rep(1, 60))), tag = "t")
    fit_t <- INLA::inla(
      y ~ 0 + intercept + f(field, model = spde_t), family = "binomial",
      data = INLA::inla.stack.data(stack_t), Ntrials = INLA::inla.stack.data(stack_t)$Ntrials,
      control.predictor = list(A = INLA::inla.stack.A(stack_t)),
      control.inla = list(int.strategy = "eb"))
    !is.null(fit_t$summary.fixed)
  }, error = function(e) { ts_message("SMOKE TEST ERROR: ", conditionMessage(e)); FALSE })
  elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  if (!isTRUE(ok)) {
    stop("[14.0] INLA smoke test FAILED after ", elapsed, "s - INLA is not working on this ",
         "machine. Fix this BEFORE running the real pipeline (reinstall INLA, restart R/RStudio; ",
         "on Windows also check Windows Defender / antivirus isn't blocking inla's binary). ",
         "Nothing else in this script will work until this passes.")
  }
  ts_message("INLA smoke test passed in ", elapsed, "s - INLA is working. Proceeding.")
}
if (CHECK_INLA_WORKS) run_inla_smoke_test()

## ---- 1. Load 13.0's standardised DHS covariate table ------------------------
dhs_path <- file.path(PATHS$dhs_extracted, "dhs_covariates_standardised.rds")
if (!file.exists(dhs_path)) {
  stop("[14.0] ", dhs_path, " not found - run 13.0 first.")
}
dhs_long <- readRDS(dhs_path)
ts_message("Loaded ", nrow(dhs_long), " rows from ", dhs_path)

## ---- 2. Covariates to interpolate -------------------------------------------
## Comment a line out to skip that covariate. Each must be mapped in 13.0.
DHS_COVARIATE_NAMES <- c(
  "dhs_sba",
  #"dhs_health_card",
  "dhs_anc",
  #"dhs_anc_skilled",
  #"dhs_pnc",
  "dhs_literacy",
  "dhs_hh_slum",
  #"dhs_urban_slum",
  #"dhs_facility_delivery",
  #"dhs_child_sex",
  #"dhs_healthcare_barrier",
  "dhs_wealth",
  "dhs_education"
)
missing_in_data <- setdiff(DHS_COVARIATE_NAMES, names(dhs_long))
if (length(missing_in_data) > 0) {
  stop("[14.0] these covariates are listed in DHS_COVARIATE_NAMES but don't exist as columns in ",
       "dhs_long at all: ", paste(missing_in_data, collapse = ", "),
       " - check 13.0's DHS_COLUMN_MAP has an (uncommented) mapping for each one, then re-run 13.0.")
}

## Posterior draws per fit (fewer than 17.0's 1000, since this runs once per
## covariate per country and the surfaces are an input, not the main result)
N_SAMPLES_DHS <- 200   ## EDIT ME - increase for tighter CIs if runtime allows

## TRUE = ignore existing outputs and re-fit everything (needed after the
## prediction grid changes). FALSE skips finished country/covariate combinations.
FORCE_RERUN <- TRUE   ## EDIT ME

## ---- TEST_MODE: quick end-to-end run on one small country and covariate ------
TEST_MODE <- FALSE          ## EDIT ME
TEST_COUNTRIES  <- c("SEN")
TEST_COVARIATES <- c("dhs_wealth")

## ---- HPC array-job support: restrict this run to one country -----------------
## A single country x covariate fit took ~45-50 minutes (AGO/dhs_sba), so a
## serial run can take days. On Myriad, submit as an SGE array job (`#$ -t 1-8`,
## one task per country) so the countries run in parallel. Set ONLY_COUNTRY
## directly for a manual run, or leave NA to use $SGE_TASK_ID
## (task 1 = COUNTRIES[1], task 2 = COUNTRIES[2], etc.).
ONLY_COUNTRY <- NA_character_   ## EDIT ME, e.g. "ZMB" - or leave NA for SGE_TASK_ID / full run

sge_task_id <- Sys.getenv("SGE_TASK_ID", unset = NA)
if (is.na(ONLY_COUNTRY) && !is.na(sge_task_id) && sge_task_id != "undefined") {
  task_idx <- suppressWarnings(as.integer(sge_task_id))
  if (!is.na(task_idx) && task_idx >= 1 && task_idx <= length(COUNTRIES)) {
    ONLY_COUNTRY <- COUNTRIES[task_idx]
    ts_message("SGE_TASK_ID=", sge_task_id, " -> this array task handles country ", ONLY_COUNTRY,
               " only (COUNTRIES[", task_idx, "]).")
  } else {
    ts_message("SGE_TASK_ID=", sge_task_id, " doesn't map to a valid COUNTRIES index (1-",
               length(COUNTRIES), ") - ignoring it and running the full country set.")
  }
}

## ---- 3. Gap filling: guaranteed wall-to-wall surface --------------------------
## A growing-window focal mean fills almost everything; any cell still NA (an
## isolated sliver) gets that year's country-wide mean, and this is logged.
fill_na_gaps <- function(r, land_mask, max_iter = 40) {
  for (i in seq_len(max_iter)) {
    if (!anyNA(terra::values(r)[land_mask])) break
    w <- min(5 + 2 * i, 21)
    r <- terra::focal(r, w = w, fun = "mean", na.policy = "only", na.rm = TRUE)
  }
  still_na <- land_mask & is.na(terra::values(r)[, 1])
  if (any(still_na)) {
    fallback <- mean(terra::values(r)[land_mask], na.rm = TRUE)
    ts_message("    -> ", sum(still_na), " land cell(s) still NA after gap-filling - filling ",
               "with the country-wide mean (", round(fallback, 4), ").")
    terra::values(r)[still_na] <- fallback
  }
  terra::values(r)[!land_mask] <- NA
  r
}

## ---- 4. Verified raster writes ------------------------------------------------
## Write a raster, then check the file exists and report its size
write_and_verify <- function(obj, path) {
  terra::writeRaster(obj, path, overwrite = TRUE)
  if (!file.exists(path)) {
    stop("writeRaster() returned without error but ", path, " does not exist on disk - ",
         "check you have write permission and free disk space at this path.")
  }
  sz_mb <- round(file.info(path)$size / 1024 / 1024, 2)
  ts_message("    wrote ", basename(path), " (", sz_mb, " MB)")
  invisible(path)
}

## =============================================================================
## Fit a binomial INLA-SPDE model for ONE DHS covariate in ONE country:
## intercept + Matern SPDE field grouped by year with an AR(1) link, no
## covariates. Posterior draws are projected onto the 5km prediction grid and the
## 1km land template, as in 17.0.
## =============================================================================
fit_and_interpolate_one_covariate <- function(iso3, covariate_name, mesh, spde) {
  t_fn_start <- Sys.time()
  df <- dhs_long[dhs_long$country == iso3 &
                   !is.na(dhs_long[[covariate_name]]) &
                   !is.na(dhs_long$LONGNUM) & !is.na(dhs_long$LATNUM) &
                   dhs_long$birth_year %in% STUDY_YEARS, ]
  
  if (nrow(df) == 0) {
    ts_message("[14.0] ", iso3, "/", covariate_name, ": no usable cluster observations - ",
               "SKIPPING (this covariate will be UNAVAILABLE for ", iso3, ").")
    return(invisible(NULL))
  }
  
  # Number of trials (n) and successes for the binomial likelihood
  n_col <- paste0(covariate_name, "_n")
  if (!n_col %in% names(df) || all(is.na(df[[n_col]]))) {
    ts_message("[14.0] ", iso3, "/", covariate_name, ": ", n_col, " is missing/entirely NA - ",
               "SKIPPING (this covariate will be UNAVAILABLE for ", iso3, ").")
    return(invisible(NULL))
  }
  n_trials  <- round(df[[n_col]])
  prop      <- df[[covariate_name]]
  y_success <- round(prop * n_trials)
  bad <- is.na(n_trials) | n_trials <= 0 | is.na(y_success) | y_success > n_trials
  if (any(bad)) {
    ts_message("[14.0] ", iso3, "/", covariate_name, ": dropping ", sum(bad),
               " cluster(s) with a missing/invalid trial count.")
    df <- df[!bad, ]; n_trials <- n_trials[!bad]; y_success <- y_success[!bad]
  }
  if (nrow(df) == 0) {
    ts_message("[14.0] ", iso3, "/", covariate_name, ": no clusters left with a usable trial ",
               "count - SKIPPING.")
    return(invisible(NULL))
  }
  
  n_data_years <- length(unique(df$birth_year))
  n_group <- length(STUDY_YEARS)
  field_size <- spde$n.spde * n_group
  ts_message("[14.0] ", iso3, "/", covariate_name, ": ", nrow(df), " cluster-cohort rows across ",
             n_data_years, " birth year(s) (", paste(sort(unique(df$birth_year)), collapse = ", "),
             "). Mesh has ", mesh$n, " nodes x ", n_group, " AR(1) groups = ", field_size,
             " latent field elements. Years without data borrow from neighbouring years via the ",
             "AR(1) link, same as the main model does for non-survey years.")
  
  ## ---- INLA-SPDE, no covariates: logit(p) = intercept + field ---------------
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
  
  ## ngroup must be passed explicitly. Otherwise INLA infers the number of AR(1)
  ## groups from the latest year with data, truncating the field when data stops
  ## before the last study year (which made inla.posterior.sample() return too
  ## few field rows). 15.0 passes ngroup for the same reason.
  formula <- y ~ 0 + intercept +
    f(field, model = spde, group = field.group, ngroup = n_group,
      control.group = list(model = "ar1", hyper = ar1_hyper_pc))
  
  n_groups_in_data <- length(unique(year_group))
  max_group_in_data <- max(year_group)
  if (max_group_in_data < n_group) {
    ts_message("[14.0] ", iso3, "/", covariate_name, ": data only reaches study-year index ",
               max_group_in_data, " of ", n_group, " (", n_groups_in_data,
               " distinct year(s) present) - ngroup is pinned to ", n_group,
               " explicitly so the AR(1) field still covers the full study period.")
  }
  
  ts_message("[14.0] ", iso3, "/", covariate_name, ": starting INLA fit (int.strategy = 'eb')...")
  t_fit_start <- Sys.time()
  fit <- tryCatch(
    INLA::inla(
      formula, family = "binomial",
      data = INLA::inla.stack.data(stack_est),
      Ntrials = INLA::inla.stack.data(stack_est)$Ntrials,
      control.predictor = list(A = INLA::inla.stack.A(stack_est), compute = FALSE, link = 1),
      control.compute = list(config = TRUE),
      ## empirical-Bayes integration: fit once at the mode, much faster than the default
      control.inla = list(int.strategy = "eb")
    ),
    error = function(e) {
      ts_message("[14.0] ", iso3, "/", covariate_name, ": INLA FIT ERROR - ", conditionMessage(e))
      NULL
    }
  )
  fit_elapsed <- round(as.numeric(difftime(Sys.time(), t_fit_start, units = "secs")), 1)
  if (is.null(fit)) {
    ts_message("[14.0] ", iso3, "/", covariate_name, ": INLA-SPDE fit FAILED after ", fit_elapsed,
               "s - SKIPPING (this covariate will be UNAVAILABLE for ", iso3, ").")
    return(invisible(NULL))
  }
  ts_message("[14.0] ", iso3, "/", covariate_name, ": INLA fit finished in ", fit_elapsed, "s ",
             "(mode.status = ", fit$mode$mode.status, ").")
  
  ## ---- posterior draws of intercept + field (same approach as 17.0) ----------
  ts_message("[14.0] ", iso3, "/", covariate_name, ": drawing ", N_SAMPLES_DHS,
             " posterior samples...")
  t_samp_start <- Sys.time()
  sel <- list(intercept = 1, field = 0)
  samples <- tryCatch(
    INLA::inla.posterior.sample(N_SAMPLES_DHS, fit, selection = sel),
    error = function(e) {
      ts_message("[14.0] ", iso3, "/", covariate_name, ": POSTERIOR SAMPLE ERROR - ",
                 conditionMessage(e))
      NULL
    }
  )
  samp_elapsed <- round(as.numeric(difftime(Sys.time(), t_samp_start, units = "secs")), 1)
  if (is.null(samples)) {
    ts_message("[14.0] ", iso3, "/", covariate_name, ": could not draw posterior samples after ",
               samp_elapsed, "s - SKIPPING.")
    return(invisible(NULL))
  }
  ts_message("[14.0] ", iso3, "/", covariate_name, ": posterior sampling finished in ",
             samp_elapsed, "s.")
  
  # Pull the intercept and field draws out of the sample list
  latent_names   <- rownames(samples[[1]]$latent)
  intercept_rows <- grep("^intercept:", latent_names)
  field_rows     <- grep("^field:", latent_names)
  if (length(field_rows) != field_size) {
    ts_message("[14.0] ", iso3, "/", covariate_name, ": expected ", field_size,
               " field latent rows (mesh$n=", mesh$n, " x n_group=", n_group,
               "), found ", length(field_rows), " (= mesh$n x ", length(field_rows) / mesh$n,
               " groups). With ngroup=", n_group, " now pinned explicitly in the formula this ",
               "should not happen from data sparsity any more - if it still does, the cached ",
               "mesh (spde_mesh.rds) was likely built under a DIFFERENT n_group/STUDY_YEARS than ",
               "this run is using. SKIPPING this covariate; consider deleting the cached mesh for ",
               iso3, " and re-running if this recurs.")
    return(invisible(NULL))
  }
  intercept_draws   <- vapply(samples, function(s) s$latent[intercept_rows, 1], numeric(1))
  field_draws_full  <- do.call(cbind, lapply(samples, function(s) s$latent[field_rows, 1]))
  rm(samples); gc()
  
  ## ---- project onto the 5km prediction grid, one study year at a time -------
  pred_template  <- get_prediction_template_grid(iso3)
  n_cells_total  <- terra::ncell(pred_template)
  pred_land      <- !is.na(terra::values(pred_template)[, 1])
  land_cell_ids  <- which(pred_land)
  pred_xy        <- terra::xyFromCell(pred_template, land_cell_ids)
  A_grid         <- INLA::inla.spde.make.A(mesh, loc = pred_xy)
  
  short_name <- paste0("dhs_", sub("^dhs_", "", covariate_name))
  ts_message("[14.0] ", iso3, "/", covariate_name, ": projecting onto the 5km prediction grid (",
             length(land_cell_ids), " land cells x ", length(STUDY_YEARS), " years)...")
  t_proj_start <- Sys.time()
  mean_rasters_5km <- list(); sd_rasters_5km <- list()
  
  for (g in seq_along(STUDY_YEARS)) {
    field_draws_g <- field_draws_full[((g - 1) * spde$n.spde + 1):(g * spde$n.spde), , drop = FALSE]
    eta <- as.matrix(A_grid %*% field_draws_g)
    eta <- sweep(eta, 2, intercept_draws, "+")
    p   <- inv_logit(eta)
    
    p_mean <- rowMeans(p)
    p_sd   <- if (requireNamespace("matrixStats", quietly = TRUE)) matrixStats::rowSds(p) else apply(p, 1, sd)
    
    full_mean <- rep(NA_real_, n_cells_total); full_mean[land_cell_ids] <- p_mean
    full_sd   <- rep(NA_real_, n_cells_total); full_sd[land_cell_ids]   <- p_sd
    
    r_mean <- terra::setValues(pred_template, full_mean)
    r_sd   <- terra::setValues(pred_template, full_sd)
    ## Safety net: fill any land cell left NA (e.g. outside every mesh triangle)
    r_mean <- fill_na_gaps(r_mean, pred_land)
    r_sd   <- fill_na_gaps(r_sd,   pred_land)
    
    mean_rasters_5km[[as.character(STUDY_YEARS[g])]] <- r_mean
    sd_rasters_5km[[as.character(STUDY_YEARS[g])]]   <- r_sd
  }
  proj_elapsed <- round(as.numeric(difftime(Sys.time(), t_proj_start, units = "secs")), 1)
  ts_message("[14.0] ", iso3, "/", covariate_name, ": 5km projection finished in ", proj_elapsed, "s.")
  rm(field_draws_full, A_grid); gc()
  
  # Stack the yearly rasters (one band per study year) and write the 5km surfaces
  mean_stack_5km <- terra::rast(mean_rasters_5km[as.character(STUDY_YEARS)])
  names(mean_stack_5km) <- as.character(STUDY_YEARS)
  sd_stack_5km <- terra::rast(sd_rasters_5km[as.character(STUDY_YEARS)])
  names(sd_stack_5km) <- as.character(STUDY_YEARS)
  
  write_and_verify(mean_stack_5km, file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, "_5km.tif")))
  write_and_verify(sd_stack_5km,   file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, "_5km_sd.tif")))
  
  ## ---- resample the complete 5km surface to 1km ----------------------------
  ## 15.0 needs a value at each cluster point, which lives on the finer 1km template.
  template_1km <- get_template_grid(iso3)
  is_land_1km  <- !is.na(terra::values(template_1km)[, 1])
  mean_stack_1km <- terra::resample(mean_stack_5km, template_1km, method = "bilinear")
  sd_stack_1km   <- terra::resample(sd_stack_5km,   template_1km, method = "bilinear")
  for (i in seq_len(terra::nlyr(mean_stack_1km))) {
    terra::values(mean_stack_1km[[i]])[!is_land_1km] <- NA
    terra::values(sd_stack_1km[[i]])[!is_land_1km]   <- NA
    mean_stack_1km[[i]] <- fill_na_gaps(mean_stack_1km[[i]], is_land_1km)
    sd_stack_1km[[i]]   <- fill_na_gaps(sd_stack_1km[[i]],   is_land_1km)
  }
  write_and_verify(mean_stack_1km, file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, ".tif")))
  write_and_verify(sd_stack_1km,   file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, "_sd.tif")))
  
  # Save a small record of the fit
  model_dir <- file.path(PATHS$harmonised_grid_root, iso3, "dhs_interp_models")
  dir.create(model_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(list(fit_summary = summary(fit), mesh_id = iso3, covariate = covariate_name,
               n_data_years = n_data_years, n_posterior_samples = N_SAMPLES_DHS,
               fit_elapsed_secs = fit_elapsed, method = "inla_spde_ar1_no_covariates"),
          file.path(model_dir, paste0(short_name, "_fit.rds")))
  
  total_elapsed <- round(as.numeric(difftime(Sys.time(), t_fn_start, units = "secs")), 1)
  ts_message("[14.0] ", iso3, "/", covariate_name, ": DONE in ", total_elapsed, "s total ",
             "(fit ", fit_elapsed, "s, sampling ", samp_elapsed, "s, projection ", proj_elapsed, "s). ",
             "Wrote ", short_name, "_5km.tif/_5km_sd.tif (prediction grid) and ",
             short_name, ".tif/_sd.tif (1km, for cluster extraction).")
  
  data.frame(country = iso3, short_name = short_name, n_clusters = nrow(df),
             n_data_years = n_data_years, fit_elapsed_secs = fit_elapsed,
             total_elapsed_secs = total_elapsed, method = "inla_spde_ar1",
             stringsAsFactors = FALSE)
}

## ---- Cheap path for an already-complete 1km surface: aggregate to 5km ----------
## Avoids re-running the expensive INLA fit
align_filled_surface_to_5km <- function(iso3, short_name) {
  mean_path <- file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, ".tif"))
  sd_path   <- file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, "_sd.tif"))
  
  mean_stack <- terra::rast(mean_path)
  sd_stack   <- if (file.exists(sd_path)) terra::rast(sd_path) else NULL
  
  pred_template <- get_prediction_template_grid(iso3)
  pred_land <- !is.na(terra::values(pred_template)[, 1])
  
  mean_stack_5km <- terra::aggregate(mean_stack, fact = PRED_RES_FACTOR, fun = "mean", na.rm = TRUE)
  for (i in seq_len(terra::nlyr(mean_stack_5km))) terra::values(mean_stack_5km[[i]])[!pred_land] <- NA
  write_and_verify(mean_stack_5km, file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, "_5km.tif")))
  
  if (!is.null(sd_stack)) {
    sd_stack_5km <- terra::aggregate(sd_stack, fact = PRED_RES_FACTOR, fun = "mean", na.rm = TRUE)
    for (i in seq_len(terra::nlyr(sd_stack_5km))) terra::values(sd_stack_5km[[i]])[!pred_land] <- NA
    write_and_verify(sd_stack_5km, file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, "_5km_sd.tif")))
  }
  ts_message("  -> aligned already-complete 1km surface to ", short_name, "_5km.tif (no re-fitting needed).")
}

## ---- Completeness check: no NA over the land mask in any band --------------
surface_is_fully_filled <- function(path, land_mask) {
  if (!file.exists(path)) return(FALSE)
  r <- tryCatch(terra::rast(path), error = function(e) NULL)
  if (is.null(r)) return(FALSE)
  if (terra::nlyr(r) != length(STUDY_YEARS)) return(FALSE)
  if (terra::ncell(r) != length(land_mask)) return(FALSE)
  vals <- terra::values(r)[land_mask, , drop = FALSE]
  all(!is.na(vals))
}

## ---- Readiness check: which country x covariate combinations have both the
## final 1km surface (for 15.0) and 5km surface (for 17.0) ready
check_final_surfaces_ready <- function() {
  rows <- list()
  for (iso in COUNTRIES) {
    template_1km <- get_template_grid(iso)
    is_land_1km <- !is.na(terra::values(template_1km)[, 1])
    pred_template <- get_prediction_template_grid(iso)
    pred_land <- !is.na(terra::values(pred_template)[, 1])
    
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
      
      rows[[length(rows) + 1]] <- data.frame(
        country = iso, covariate = short_name,
        final_surface_ready = ready, ready_1km = ready_1km, ready_5km = ready_5km,
        status = status, stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}

# Run the readiness check and save it to CSV
write_readiness_check <- function() {
  surface_readiness <- check_final_surfaces_ready()
  write.csv(surface_readiness, file.path(PATHS$harmonised_grid_root, "dhs_surface_readiness_check.csv"),
            row.names = FALSE)
  invisible(surface_readiness)
}

## =============================================================================
## MAIN LOOP
## =============================================================================
if (TEST_MODE) {
  DHS_COVARIATE_NAMES <- intersect(DHS_COVARIATE_NAMES, TEST_COVARIATES)
  ts_message("TEST_MODE is ON - restricting to countries: ", paste(TEST_COUNTRIES, collapse = ", "),
             " and covariates: ", paste(DHS_COVARIATE_NAMES, collapse = ", "),
             ". Set TEST_MODE <- FALSE at the top of this script for the full run.")
}

## Run the smallest DHS samples first, so fast fits finish before the heavy
## countries (e.g. ZMB, NGA)
rows_per_country <- sapply(COUNTRIES, function(iso) sum(dhs_long$country == iso, na.rm = TRUE))
COUNTRY_RUN_ORDER <- names(sort(rows_per_country))
if (TEST_MODE) COUNTRY_RUN_ORDER <- intersect(COUNTRY_RUN_ORDER, TEST_COUNTRIES)
if (!is.na(ONLY_COUNTRY)) {
  COUNTRY_RUN_ORDER <- intersect(COUNTRY_RUN_ORDER, ONLY_COUNTRY)
  ts_message("ONLY_COUNTRY is set - this run is restricted to: ", ONLY_COUNTRY)
}
ts_message("Country processing order (smallest DHS sample first): ",
           paste(COUNTRY_RUN_ORDER, collapse = ", "))

interp_summary <- list()
summary_csv_path <- file.path(PATHS$harmonised_grid_root, "dhs_interpolation_summary.csv")

# Write the summary CSV of everything finished so far
save_summary_so_far <- function() {
  df <- if (length(interp_summary) > 0) do.call(rbind, interp_summary) else
    data.frame(country = character(0), short_name = character(0), n_clusters = integer(0),
               n_data_years = integer(0), fit_elapsed_secs = numeric(0),
               total_elapsed_secs = numeric(0), method = character(0))
  write.csv(df, summary_csv_path, row.names = FALSE)
  invisible(df)
}

for (iso in COUNTRY_RUN_ORDER) {
  
  template_1km <- get_template_grid(iso)
  is_land_1km  <- !is.na(terra::values(template_1km)[, 1])
  pred_template <- get_prediction_template_grid(iso)
  pred_land <- !is.na(terra::values(pred_template)[, 1])
  
  ## One shared mesh per country, built from every available DHS cluster location
  ## (not a per-covariate subset). 15.0 reuses it via get_or_build_mesh(iso).
  country_rows <- dhs_long$country == iso & !is.na(dhs_long$LONGNUM) & !is.na(dhs_long$LATNUM)
  country_clusters <- unique(dhs_long[country_rows, c("LONGNUM", "LATNUM")])
  if (nrow(country_clusters) == 0) {
    ts_message("[14.0] ", iso, ": no DHS cluster locations at all - SKIPPING every covariate ",
               "for this country.")
    next
  }
  
  mesh <- tryCatch(
    get_or_build_mesh(iso, loc = as.matrix(country_clusters[, c("LONGNUM", "LATNUM")])),
    error = function(e) {
      ts_message("[14.0] ", iso, ": MESH BUILD ERROR - ", conditionMessage(e),
                 " - SKIPPING this country entirely.")
      NULL
    }
  )
  if (is.null(mesh)) next
  spde <- tryCatch(
    build_pc_spde(mesh, iso),
    error = function(e) {
      ts_message("[14.0] ", iso, ": SPDE BUILD ERROR - ", conditionMessage(e),
                 " - SKIPPING this country entirely.")
      NULL
    }
  )
  if (is.null(spde)) next
  ts_message("[14.0] ", iso, ": mesh has ", mesh$n, " nodes (", nrow(country_clusters),
             " distinct DHS cluster locations feeding it).")
  
  for (cov in DHS_COVARIATE_NAMES) {
    short_name   <- paste0("dhs_", sub("^dhs_", "", cov))
    out_mean     <- file.path(PATHS$harmonised_grid_root, iso, paste0(short_name, ".tif"))
    out_sd       <- file.path(PATHS$harmonised_grid_root, iso, paste0(short_name, "_sd.tif"))
    out_mean_5km <- file.path(PATHS$harmonised_grid_root, iso, paste0(short_name, "_5km.tif"))
    out_sd_5km   <- file.path(PATHS$harmonised_grid_root, iso, paste0(short_name, "_5km_sd.tif"))
    
    ## 1. already complete at 5km - nothing to do
    if (!FORCE_RERUN &&
        surface_is_fully_filled(out_mean_5km, pred_land) &&
        surface_is_fully_filled(out_sd_5km, pred_land)) {
      ts_message("[14.0] ", iso, "/", cov, ": 5km prediction-grid surface already complete - skipping.")
      next
    }
    
    ## 2. 1km surface already complete - just align it to 5km (cheap)
    if (!FORCE_RERUN &&
        surface_is_fully_filled(out_mean, is_land_1km) &&
        surface_is_fully_filled(out_sd, is_land_1km)) {
      ts_message("[14.0] ", iso, "/", cov, ": 1km surface already fully filled - aligning to 5km ",
                 "instead of re-fitting.")
      tryCatch(align_filled_surface_to_5km(iso, short_name),
               error = function(e) ts_message("[14.0] ", iso, "/", cov, ": ALIGN ERROR - ",
                                              conditionMessage(e)))
      next
    }
    
    ## 3. missing or incomplete - run the full INLA-SPDE fit and prediction
    res <- tryCatch(
      fit_and_interpolate_one_covariate(iso, cov, mesh, spde),
      error = function(e) {
        ts_message("[14.0] ", iso, "/", cov, " FAILED - ", conditionMessage(e))
        NULL
      }
    )
    if (!is.null(res)) interp_summary[[length(interp_summary) + 1]] <- res
    
    ## Save progress after every covariate, so an interrupted run keeps its record
    save_summary_so_far()
    write_readiness_check()
  }
}

final_summary <- save_summary_so_far()
final_readiness <- write_readiness_check()
print(final_readiness, row.names = FALSE)

total_script_elapsed <- round(as.numeric(difftime(Sys.time(), SCRIPT_START_TIME, units = "mins")), 1)
ts_message("\n[14.0 done] ", nrow(final_summary), " successful covariate x country fit(s) out of ",
           length(COUNTRY_RUN_ORDER) * length(DHS_COVARIATE_NAMES), " attempted, in ",
           total_script_elapsed, " total minutes. ",
           sum(final_readiness$final_surface_ready), " / ", nrow(final_readiness),
           " country x covariate combinations have BOTH final surfaces (1km and 5km) ready.\n",
           "Summary -> ", summary_csv_path, "\n",
           "Readiness (explains exactly what's missing for anything not ready) -> ",
           file.path(PATHS$harmonised_grid_root, "dhs_surface_readiness_check.csv"), "\n",
           "Method: Binomial INLA-SPDE, Matern spatial field x AR(1)-grouped-by-year, no fixed-",
           "effect covariates (matches Utazi et al.'s DHS-covariate interpolation approach).")

## =============================================================================
## Viewer / plotting helpers (call these interactively)
## =============================================================================

## Plot mean maps, SD maps, and the observed cluster points for one covariate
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
  
  mean_stack <- terra::rast(mean_path)
  sd_stack   <- if (file.exists(sd_path)) terra::rast(sd_path) else NULL
  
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
  
  # Overlay the observed cluster values on the first plotted year
  cluster_df <- dhs_long[dhs_long$country == iso3 & !is.na(dhs_long[[covariate_name]]) &
                           !is.na(dhs_long$LONGNUM) & !is.na(dhs_long$LATNUM), ]
  if (nrow(cluster_df) > 0) {
    yr_to_plot <- if (!is.null(years)) years[1] else names(mean_stack)[1]
    pal <- hcl.colors(50, "YlGnBu", rev = TRUE)
    plot(mean_stack[[yr_to_plot]], range = c(0, 1), col = pal,
         main = paste0(iso3, " / ", short_name, " (", resolution, ", ", yr_to_plot,
                       ") with observed cluster points"))
    point_cols <- pal[cut(cluster_df[[covariate_name]], breaks = seq(0, 1, length.out = 51),
                          include.lowest = TRUE)]
    points(cluster_df$LONGNUM, cluster_df$LATNUM, bg = point_cols, pch = 21, cex = 0.7, col = "black")
  }
  
  invisible(list(mean = mean_stack, sd = sd_stack))
}

## Plot the posterior mean surface for one year
plot_mean_year <- function(iso3, covariate_name, year, resolution = c("1km", "5km")) {
  resolution <- match.arg(resolution)
  short_name <- paste0("dhs_", sub("^dhs_", "", covariate_name))
  suffix <- if (resolution == "5km") "_5km" else ""
  r <- terra::rast(file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, suffix, ".tif")))
  plot(r[[as.character(year)]], range = c(0, 1), col = hcl.colors(50, "YlGnBu", rev = TRUE),
       main = paste0(iso3, " / ", short_name, " (", resolution, ") - ", year))
}

## Plot the posterior SD surface for one year
plot_sd_year <- function(iso3, covariate_name, year, resolution = c("1km", "5km")) {
  resolution <- match.arg(resolution)
  short_name <- paste0("dhs_", sub("^dhs_", "", covariate_name))
  suffix <- if (resolution == "5km") "_5km" else ""
  r <- terra::rast(file.path(PATHS$harmonised_grid_root, iso3, paste0(short_name, suffix, "_sd.tif")))
  plot(r[[as.character(year)]], col = hcl.colors(50, "Reds", rev = TRUE),
       main = paste0(iso3, " / ", short_name, " SD (", resolution, ") - ", year))
}