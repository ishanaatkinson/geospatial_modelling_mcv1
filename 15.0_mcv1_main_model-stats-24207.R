## =============================================================================
## 15.0_mcv1_model_comparison.R
##
## STAGE 4 (REVISED): fits FIVE candidate model structures for MCV1 coverage,
## one country at a time, and compares them.
##
##   Model 1 - GLM            : non-spatial, non-temporal binomial GLM with
##                               covariates only. Used to read off each
##                               covariate's crude/adjusted odds ratio.
##   Model 2 - ST_NOCOV       : spatial-temporal model with NO covariates -
##                               intercept + AR(1)-grouped SPDE field +
##                               cluster x birth-year nugget only. Benchmark
##                               for how much the spatial-temporal structure
##                               alone explains, before adding covariates.
##   Model 3 - FULL           : the original 15.0 model - covariates +
##                               AR(1)-grouped SPDE field + nugget, binomial
##                               likelihood. This is unchanged from the
##                               previous version of this script.
##   Model 4 - BETABINOMIAL   : same structure as Model 3, but with a
##                               beta-binomial likelihood (tests overdispersion).
##   Model 5 - ZIB            : same structure as Model 3, but with a
##                               zero-inflated-binomial likelihood (tests a
##                               structural-zero process). Uses INLA's
##                               "zeroinflatedbinomial1" family (a Bernoulli
##                               zero-inflation component mixed with a standard
##                               binomial component) - EDIT ME if you want
##                               "zeroinflatedbinomial0" instead (a different
##                               parameterisation of the zero process).
##
## All five models are fitted for every country and saved. A per-country and
## an all-country model-comparison table are written, with WAIC, DIC, R^2
## (correlation-squared between fitted and observed cluster coverage) and
## AUC (classifying clusters above/below 50% coverage) for every model that
## supports each metric (see the metric-availability note below).
##
## NOTE ON METRIC COMPARABILITY:
##   - AIC (Model 1) and DIC/WAIC (Models 2-5) are NOT on a directly
##     comparable scale - AIC is a frequentist likelihood-based criterion,
##     DIC/WAIC are Bayesian. Comparing Model 1 to Models 2-5 must be done
##     qualitatively (direction/magnitude of improvement), not by treating
##     all four numbers as one ranked list.
##   - DIC and WAIC ARE comparable to each other, within Models 2-5, since
##     all four are fitted in INLA with the same data/structure.
##   - R^2 here is corr(fitted, observed)^2 at the cluster level, computed
##     identically for all five models, so it IS directly comparable across
##     all five.
##   - AUC classifies clusters as above/below 50% observed coverage using
##     each model's fitted probability - also directly comparable across all
##     five models.
##
## Covariates (Models 1, 3, 4, 5) come ONLY from 12.0's externally-sourced
## "map" layers, exactly as in the original 15.0 script. DHS-derived/
## kriging-interpolated covariates from 14.0 remain excluded.
## =============================================================================

#source("00_config_and_helpers.R")   # uncomment for a fresh R session
library(car)      # vif()
library(broom)    # tidy() for GLM odds-ratio table
library(pROC)     # auc()/roc() for AUC across all five models

## ---- 1. EDIT ME: load your existing MCV1 cluster-level outcome data ----------
## (unchanged from the original 15.0 script)
MCV1_COLUMN_MAP <- c(
  cluster_id  = "cluster_id",
  country     = "country",
  LONGNUM     = "LONGNUM",
  LATNUM      = "LATNUM",
  birth_year  = "birth_year",
  n_vacc      = "n_vacc",
  n_total     = "n_total"
)

load_mcv1_outcome_data <- function() {
  files <- list.files(PATHS$dhs_mcv1_clusters, pattern = "\\.csv$", full.names = TRUE, recursive = TRUE)
  if (length(files) == 0) {
    stop("No MCV1 cluster outcome files found under ", PATHS$dhs_mcv1_clusters,
         " - point PATHS$dhs_mcv1_clusters (00_config_and_helpers.R) at your existing ",
         "cluster-level MCV1 dataset before running this script.")
  }
  raw <- bind_rows(lapply(files, read_csv, show_col_types = FALSE))
  names(raw) <- tolower(names(raw))
  map_lower <- setNames(tolower(MCV1_COLUMN_MAP), names(MCV1_COLUMN_MAP))
  out <- tibble(.rows = nrow(raw))
  for (std_name in names(MCV1_COLUMN_MAP)) {
    src <- map_lower[[std_name]]
    if (!src %in% names(raw)) {
      stop("MCV1 outcome data is missing expected column '", src, "' (mapped from '",
           std_name, "') - fix MCV1_COLUMN_MAP at the top of this script.")
    }
    out[[std_name]] <- raw[[src]]
  }
  out$country <- toupper(out$country)
  out
}

## ---- 2. Extract every harmonised covariate at each cluster's location/year --
## (unchanged from the original 15.0 script)
list_available_covariates <- function(iso3) {
  files <- list.files(file.path(PATHS$harmonised_grid_root, iso3), pattern = "\\.tif$", full.names = TRUE)
  files <- files[!grepl("_sd\\.tif$", files)]
  files <- files[!grepl("^dhs_", tools::file_path_sans_ext(basename(files)))]
  setNames(files, tools::file_path_sans_ext(basename(files)))
}

extract_covariates_at_clusters <- function(iso3, cluster_df) {
  covariate_files <- list_available_covariates(iso3)
  if (length(covariate_files) == 0) {
    stop("[15.0] no harmonised covariate rasters found for ", iso3,
         " under ", file.path(PATHS$harmonised_grid_root, iso3), " - run 12.0 first.")
  }
  pts <- vect(cluster_df, geom = c("LONGNUM", "LATNUM"), crs = "EPSG:4326")
  
  for (short_name in names(covariate_files)) {
    stack <- rast(covariate_files[[short_name]])
    available_years <- as.integer(names(stack))
    col_name <- cl_env_name(short_name)
    cluster_df[[col_name]] <- NA_real_
    for (yr in sort(unique(cluster_df$birth_year))) {
      rows <- which(cluster_df$birth_year == yr)
      if (length(rows) == 0) next
      use_year <- if (yr %in% available_years) yr else available_years[which.min(abs(available_years - yr))]
      if (yr != use_year) {
        message("[15.0] ", iso3, "/", short_name, ": birth_year ", yr,
                " not in the harmonised stack (", min(available_years), "-", max(available_years),
                ") - using nearest available year ", use_year, " instead.")
      }
      band <- stack[[as.character(use_year)]]
      cluster_df[[col_name]][rows] <- terra::extract(band, pts[rows], ID = FALSE)[[1]]
    }
  }
  cluster_df
}

## ---- 3. Variable screening: missingness -> bivariate p<0.2 -> GVIF -----------
## (unchanged from the original 15.0 script)
MAX_MISSINGNESS <- 0.2
BIVARIATE_P_THRESHOLD <- 0.2
GVIF_THRESHOLD <- 5

screen_covariates <- function(model_df, candidate_cols) {
  miss_frac <- sapply(candidate_cols, function(cn) mean(is.na(model_df[[cn]])))
  keep <- names(miss_frac)[miss_frac <= MAX_MISSINGNESS]
  dropped_missing <- setdiff(candidate_cols, keep)
  if (length(dropped_missing) > 0) {
    message("[15.0 screening] dropped for missingness (>", MAX_MISSINGNESS * 100, "%): ",
            paste(dropped_missing, collapse = ", "))
  }
  
  emp_logit <- logit((model_df$n_vacc + 0.5) / (model_df$n_total + 1))
  keep_biv <- c()
  for (cn in keep) {
    d <- data.frame(y = emp_logit, x = model_df[[cn]])
    d <- d[complete.cases(d), ]
    if (nrow(d) < 10 || sd(d$x, na.rm = TRUE) == 0) next
    p_val <- tryCatch(summary(lm(y ~ x, data = d))$coefficients["x", "Pr(>|t|)"], error = function(e) NA)
    if (!is.na(p_val) && p_val < BIVARIATE_P_THRESHOLD) keep_biv <- c(keep_biv, cn)
  }
  dropped_biv <- setdiff(keep, keep_biv)
  if (length(dropped_biv) > 0) {
    message("[15.0 screening] dropped for bivariate p >= ", BIVARIATE_P_THRESHOLD, ": ",
            paste(dropped_biv, collapse = ", "))
  }
  
  current <- keep_biv
  repeat {
    if (length(current) < 2) break
    d <- model_df[, c("n_vacc", "n_total", current)]
    d <- d[complete.cases(d), ]
    d$emp_logit <- logit((d$n_vacc + 0.5) / (d$n_total + 1))
    f <- as.formula(paste("emp_logit ~", paste(current, collapse = " + ")))
    fit_lm <- tryCatch(lm(f, data = d), error = function(e) NULL)
    if (is.null(fit_lm)) break
    vifs <- tryCatch(car::vif(fit_lm), error = function(e) NULL)
    if (is.null(vifs)) break
    vif_vals <- if (is.matrix(vifs)) vifs[, "GVIF^(1/(2*Df))"]^2 else vifs
    worst <- names(vif_vals)[which.max(vif_vals)]
    if (max(vif_vals) <= GVIF_THRESHOLD) break
    message("[15.0 screening] dropping '", worst, "' for GVIF = ", round(max(vif_vals), 2))
    current <- setdiff(current, worst)
  }
  current
}

## ---- 4. Shared spatial-temporal objects (mesh, SPDE, AR1 group index, nugget) -
## NEW - factored out of the original single fit_country_model() so every
## spatial-temporal candidate (Models 2, 3, 4, 5) can reuse the same mesh,
## SPDE object, AR(1) group index and cluster x birth-year nugget index.
build_spatial_objects <- function(model_df, iso3) {
  mesh <- get_or_build_mesh(iso3, loc = cbind(model_df$LONGNUM, model_df$LATNUM))
  spde <- build_pc_spde(mesh, iso3)
  n_group <- length(STUDY_YEARS)
  group_idx <- match(model_df$birth_year, STUDY_YEARS)
  if (any(is.na(group_idx))) {
    stop("[15.0] some birth_year values fall outside STUDY_YEARS.")
  }
  A <- INLA::inla.spde.make.A(mesh, loc = cbind(model_df$LONGNUM, model_df$LATNUM),
                              group = group_idx, n.group = n_group)
  field_index <- INLA::inla.spde.make.index("field", n.spde = spde$n.spde, n.group = n_group)
  cluster_iid_idx <- as.integer(factor(paste0(model_df$cluster_id, ".", model_df$birth_year)))
  list(mesh = mesh, spde = spde, n_group = n_group, group_idx = group_idx,
       A = A, field_index = field_index, cluster_iid_idx = cluster_iid_idx)
}

## Shared AR(1)+nugget random-effect terms, reused by Models 2, 3, 4 and 5.
random_effect_terms <- function(spobj) {
  c(paste0("f(field, model = spde, group = field.group, ngroup = ", spobj$n_group,
           ", control.group = list(model = \"ar1\", hyper = ar1_hyper_pc))"),
    "f(cluster_iid, model = \"iid\", hyper = iid_hyper_pc)")
}

## Fitted-value extraction + R^2/AUC, common to all four INLA models.
## `idx_est` is the row index of the "est" tag within the inla.stack.
inla_fit_metrics <- function(fit, idx_est, observed_prop) {
  fitted_p <- fit$summary.fitted.values$mean[idx_est]
  r2 <- tryCatch(cor(fitted_p, observed_prop, use = "complete.obs")^2, error = function(e) NA_real_)
  obs_bin <- as.integer(observed_prop >= 0.5)
  auc <- tryCatch(as.numeric(pROC::auc(pROC::roc(obs_bin, fitted_p, quiet = TRUE))),
                  error = function(e) NA_real_)
  list(fitted = fitted_p,
       dic = fit$dic$dic, waic = fit$waic$waic,
       r2 = r2, auc = auc,
       mode_status = fit$mode$mode.status)
}

## ---- 5a. Model 1: non-spatial, non-temporal binomial GLM (odds ratios) -------
## NEW - answers "how important is each covariate, on its own, ignoring space
## and time." Odds ratios here are NOT adjusted for the spatial field or the
## AR(1) temporal structure, unlike Models 3-5.
fit_model_glm <- function(model_df, model_df_z, final_cols) {
  f <- as.formula(paste("cbind(n_vacc, n_total - n_vacc) ~", paste(final_cols, collapse = " + ")))
  fit <- glm(f, data = model_df_z, family = binomial())
  null_fit <- glm(cbind(n_vacc, n_total - n_vacc) ~ 1, data = model_df_z, family = binomial())
  
  or_table <- broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
    rename(covariate = term, odds_ratio = estimate, ci_low = conf.low, ci_high = conf.high)
  
  pseudo_r2_mcfadden <- 1 - as.numeric(logLik(fit)) / as.numeric(logLik(null_fit))
  fitted_p <- predict(fit, type = "response")
  observed_prop <- model_df$n_vacc / model_df$n_total
  r2 <- cor(fitted_p, observed_prop, use = "complete.obs")^2
  obs_bin <- as.integer(observed_prop >= 0.5)
  auc <- tryCatch(as.numeric(pROC::auc(pROC::roc(obs_bin, fitted_p, quiet = TRUE))),
                  error = function(e) NA_real_)
  
  list(fit = fit, or_table = or_table, fitted = fitted_p,
       aic = AIC(fit), pseudo_r2_mcfadden = pseudo_r2_mcfadden,
       r2 = r2, auc = auc)
}

## ---- 5b. Model 2: spatial-temporal model, NO covariates ----------------------
## NEW - intercept + AR(1)-grouped SPDE field + cluster x birth-year nugget
## only. Benchmark for how much of MCV1 coverage the spatial-temporal
## structure alone explains, before any covariates are added.
fit_model_st_nocov <- function(model_df, spobj) {
  stack_est <- INLA::inla.stack(
    data = list(n_vacc = model_df$n_vacc, n_total = model_df$n_total),
    A = list(spobj$A, 1, 1),
    effects = list(spobj$field_index,
                   intercept = rep(1, nrow(model_df)),
                   list(cluster_iid = spobj$cluster_iid_idx)),
    tag = "est"
  )
  stack_data <- INLA::inla.stack.data(stack_est)
  spde <- spobj$spde   # must be in scope for the f(field, model = spde, ...) term below
  rhs_terms <- random_effect_terms(spobj)
  formula <- as.formula(paste("n_vacc ~ 0 + intercept +", paste(rhs_terms, collapse = " + ")))
  
  fit <- INLA::inla(
    formula, data = stack_data, family = "binomial", Ntrials = stack_data$n_total,
    control.predictor = list(A = INLA::inla.stack.A(stack_est), compute = TRUE, link = 1),
    control.compute = list(config = TRUE, dic = TRUE, waic = TRUE, cpo = TRUE),
    control.fixed = list(mean = 0, prec = 1/1000, mean.intercept = 0, prec.intercept = 1/1000),
    control.inla = list(int.strategy = "eb")
  )
  idx_est <- INLA::inla.stack.index(stack_est, tag = "est")$data
  list(fit = fit, idx_est = idx_est)
}

## ---- 5c. Model 3: FULL model - covariates + spatial field + nugget ----------
## Unchanged from the original 15.0 script, just refactored to return the
## fit + stack index (for shared metric extraction) instead of saving
## directly to disk.
fit_model_full <- function(model_df, model_df_z, spobj, final_cols, family = "binomial") {
  covariate_data <- as.list(model_df_z[, final_cols, drop = FALSE])
  stack_est <- INLA::inla.stack(
    data = list(n_vacc = model_df$n_vacc, n_total = model_df$n_total),
    A = list(spobj$A, 1, 1),
    effects = list(spobj$field_index,
                   intercept = rep(1, nrow(model_df)),
                   c(list(cluster_iid = spobj$cluster_iid_idx), covariate_data)),
    tag = "est"
  )
  stack_data <- INLA::inla.stack.data(stack_est)
  spde <- spobj$spde   # must be in scope for the f(field, model = spde, ...) term below
  rhs_terms <- c(final_cols, random_effect_terms(spobj))
  formula <- as.formula(paste("n_vacc ~ 0 + intercept +", paste(rhs_terms, collapse = " + ")))
  
  fit <- INLA::inla(
    formula, data = stack_data, family = family, Ntrials = stack_data$n_total,
    control.predictor = list(A = INLA::inla.stack.A(stack_est), compute = TRUE, link = 1),
    control.compute = list(config = TRUE, dic = TRUE, waic = TRUE, cpo = TRUE),
    control.fixed = list(mean = 0, prec = 1/1000, mean.intercept = 0, prec.intercept = 1/1000),
    control.inla = list(int.strategy = "eb")
  )
  idx_est <- INLA::inla.stack.index(stack_est, tag = "est")$data
  list(fit = fit, idx_est = idx_est)
}

## ---- 5d. Model 4: beta-binomial (same structure as Model 3) -----------------
## NEW - tests for overdispersion. Same fixed effects, spatial field, mesh,
## AR(1) structure and nugget as Model 3, only the likelihood changes.
fit_model_betabinomial <- function(model_df, model_df_z, spobj, final_cols) {
  fit_model_full(model_df, model_df_z, spobj, final_cols, family = "betabinomial")
}

## ---- 5e. Model 5: zero-inflated binomial (same structure as Model 3) --------
## NEW - tests for a structural-zero process. EDIT ME: "zeroinflatedbinomial1"
## is INLA's mixture parameterisation (probability pi of a structural zero,
## mixed with a standard binomial component) - closest to the ZIB description
## in the methods chapter. Swap to "zeroinflatedbinomial0" if you want the
## alternative parameterisation instead.
fit_model_zib <- function(model_df, model_df_z, spobj, final_cols) {
  fit_model_full(model_df, model_df_z, spobj, final_cols, family = "zeroinflatedbinomial1")
}

## ---- 6. Fit and compare all five models for one country ---------------------
fit_country_model <- function(iso3) {
  message("\n==== ", iso3, " (", COUNTRY_NAMES[[iso3]], ") ====")
  outcome_all <- load_mcv1_outcome_data()
  cluster_df <- outcome_all[outcome_all$country == iso3, ]
  if (nrow(cluster_df) == 0) {
    warning("[15.0] no MCV1 cluster rows for ", iso3, " - skipping.")
    return(invisible(NULL))
  }
  
  n_before_year_filter <- nrow(cluster_df)
  cluster_df <- cluster_df[cluster_df$birth_year %in% STUDY_YEARS, ]
  
  n0 <- nrow(cluster_df)
  cluster_df <- cluster_df[!is.na(cluster_df$n_vacc) & !is.na(cluster_df$n_total) &
                             cluster_df$n_total > 0 & cluster_df$n_vacc <= cluster_df$n_total &
                             !is.na(cluster_df$LONGNUM) &
                             !(cluster_df$LONGNUM == 0 & cluster_df$LATNUM == 0), ]
  if (nrow(cluster_df) < n0)
    message("[15.0] ", iso3, ": dropped ", n0 - nrow(cluster_df),
            " rows with invalid counts or missing GPS (0,0).")
  
  n_dropped_year <- n_before_year_filter - nrow(cluster_df)
  if (n_dropped_year > 0) {
    message("[15.0] ", iso3, ": dropped ", n_dropped_year, " / ", n_before_year_filter,
            " cluster rows with birth_year outside STUDY_YEARS (",
            min(STUDY_YEARS), "-", max(STUDY_YEARS), ").")
  }
  if (nrow(cluster_df) == 0) {
    warning("[15.0] no MCV1 cluster rows for ", iso3, " within STUDY_YEARS - skipping.")
    return(invisible(NULL))
  }
  
  cluster_df <- extract_covariates_at_clusters(iso3, cluster_df)
  
  candidate_cols <- grep("^cl_env_", names(cluster_df), value = TRUE)
  candidate_cols <- candidate_cols[candidate_cols != "cl_env_viirs_fvf"]
  
  final_cols <- screen_covariates(cluster_df, candidate_cols)
  message("[15.0] ", iso3, ": final covariates after screening (", length(final_cols), "): ",
          paste(final_cols, collapse = ", "))
  
  model_df <- cluster_df[complete.cases(cluster_df[, c("n_vacc", "n_total", final_cols)]), ]
  message("[15.0] ", iso3, ": ", nrow(model_df), " / ", nrow(cluster_df),
          " clusters retained after dropping missing covariate rows.")
  
  ## ---- SCALING: standardise covariates on the fitting clusters --------------
  scale_info <- compute_scale_info(model_df, final_cols)
  model_df_z <- apply_scale_info(model_df, scale_info)
  observed_prop <- model_df$n_vacc / model_df$n_total
  
  ## ---- shared spatial-temporal objects (Models 2-5) --------------------------
  spobj <- build_spatial_objects(model_df, iso3)
  
  out_dir <- file.path(PATHS$model_output_root, iso3)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  comparison_rows <- list()
  
  ## ---- Model 1: non-spatial GLM ----------------------------------------------
  message("[15.0] ", iso3, ": fitting Model 1 (non-spatial GLM)...")
  m1 <- tryCatch(fit_model_glm(model_df, model_df_z, final_cols),
                 error = function(e) { warning("[15.0] ", iso3, " Model 1 FAILED: ", conditionMessage(e)); NULL })
  if (!is.null(m1)) {
    saveRDS(m1$fit, file.path(out_dir, "model1_glm_fit.rds"))
    write_csv(m1$or_table, file.path(out_dir, "model1_glm_odds_ratios.csv"))
    comparison_rows$model1_glm <- tibble(
      model = "1_glm_nonspatial", family = "binomial (glm)",
      dic = NA_real_, waic = NA_real_, aic = m1$aic,
      pseudo_r2_mcfadden = m1$pseudo_r2_mcfadden, r2 = m1$r2, auc = m1$auc,
      mode_status = NA_integer_)
  }
  
  ## ---- Model 2: spatial-temporal, no covariates ------------------------------
  message("[15.0] ", iso3, ": fitting Model 2 (spatial-temporal, no covariates)...")
  m2 <- tryCatch(fit_model_st_nocov(model_df, spobj),
                 error = function(e) { warning("[15.0] ", iso3, " Model 2 FAILED: ", conditionMessage(e)); NULL })
  if (!is.null(m2)) {
    saveRDS(m2$fit, file.path(out_dir, "model2_spatiotemporal_nocov_fit.rds"))
    met2 <- inla_fit_metrics(m2$fit, m2$idx_est, observed_prop)
    comparison_rows$model2_st_nocov <- tibble(
      model = "2_spatiotemporal_nocov", family = "binomial",
      dic = met2$dic, waic = met2$waic, aic = NA_real_,
      pseudo_r2_mcfadden = NA_real_, r2 = met2$r2, auc = met2$auc,
      mode_status = met2$mode_status)
  }
  
  ## ---- Model 3: full model (covariates + spatial field + nugget) ------------
  message("[15.0] ", iso3, ": fitting Model 3 (full binomial model)...")
  m3 <- tryCatch(fit_model_full(model_df, model_df_z, spobj, final_cols, family = "binomial"),
                 error = function(e) { warning("[15.0] ", iso3, " Model 3 FAILED: ", conditionMessage(e)); NULL })
  if (!is.null(m3)) {
    saveRDS(m3$fit, file.path(out_dir, "mcv1_model_fit.rds"))   # SAME filename as the original 15.0 output -
    # 15.1/16.0/17.0 keep working unchanged for the full model
    met3 <- inla_fit_metrics(m3$fit, m3$idx_est, observed_prop)
    comparison_rows$model3_full <- tibble(
      model = "3_full_binomial", family = "binomial",
      dic = met3$dic, waic = met3$waic, aic = NA_real_,
      pseudo_r2_mcfadden = NA_real_, r2 = met3$r2, auc = met3$auc,
      mode_status = met3$mode_status)
    
    ## ---- unchanged bookkeeping from the original 15.0 script, for Model 3 ---
    mp <- attr(spobj$mesh, "mesh_params")
    rng_km <- unlist(m3$fit$summary.hyperpar["Range for field", c("mean", "0.025quant", "0.975quant")]) * KM_PER_DEG
    if (!is.null(mp)) {
      message(sprintf("[15.0] %s: range = %.0f km (95%% CrI %.0f-%.0f); inner max.edge = %.0f km (range/edge = %.1f); outer offset = %.0f km",
                      iso3, rng_km[1], rng_km[2], rng_km[3], mp$max_edge_km[1],
                      rng_km[1] / mp$max_edge_km[1], mp$offset_km[2]))
      if (rng_km[1] / mp$max_edge_km[1] < 2)
        warning("[15.0] ", iso3, ": estimated range is < 2x the inner mesh edge - consider a finer-mesh sensitivity analysis.")
    }
    
    saveRDS(list(final_covariates  = final_cols,
                 covariates_scaled = TRUE,
                 scale_info        = scale_info,
                 study_years       = STUDY_YEARS,
                 years_with_data   = sort(unique(model_df$birth_year)),
                 mesh_params = mp,
                 mesh_n      = spobj$mesh$n,
                 r0_deg      = attr(spobj$spde, "r0_deg"),
                 r0_method   = R0_METHOD,
                 n_group           = spobj$n_group,
                 n_clusters_used   = nrow(model_df)),
            file.path(out_dir, "mcv1_model_metadata.rds"))
    write_csv(scale_info, file.path(out_dir, "mcv1_covariate_scaling.csv"))
    write_csv(model_df, file.path(out_dir, "mcv1_model_input_data.csv"))
    
    param_table <- bind_rows(
      m3$fit$summary.fixed %>% as.data.frame() %>% rownames_to_column("parameter"),
      m3$fit$summary.hyperpar %>% as.data.frame() %>% rownames_to_column("parameter")
    ) %>% select(parameter, mean, sd, `0.025quant`, `0.975quant`)
    write_csv(param_table, file.path(out_dir, "mcv1_parameter_estimates.csv"))
  }
  
  ## ---- Model 4: beta-binomial -------------------------------------------------
  message("[15.0] ", iso3, ": fitting Model 4 (beta-binomial)...")
  m4 <- tryCatch(fit_model_betabinomial(model_df, model_df_z, spobj, final_cols),
                 error = function(e) { warning("[15.0] ", iso3, " Model 4 FAILED: ", conditionMessage(e)); NULL })
  if (!is.null(m4)) {
    saveRDS(m4$fit, file.path(out_dir, "model4_betabinomial_fit.rds"))
    met4 <- inla_fit_metrics(m4$fit, m4$idx_est, observed_prop)
    comparison_rows$model4_betabinomial <- tibble(
      model = "4_betabinomial", family = "betabinomial",
      dic = met4$dic, waic = met4$waic, aic = NA_real_,
      pseudo_r2_mcfadden = NA_real_, r2 = met4$r2, auc = met4$auc,
      mode_status = met4$mode_status)
  }
  
  ## ---- Model 5: zero-inflated binomial ----------------------------------------
  message("[15.0] ", iso3, ": fitting Model 5 (zero-inflated binomial)...")
  m5 <- tryCatch(fit_model_zib(model_df, model_df_z, spobj, final_cols),
                 error = function(e) { warning("[15.0] ", iso3, " Model 5 FAILED: ", conditionMessage(e)); NULL })
  if (!is.null(m5)) {
    saveRDS(m5$fit, file.path(out_dir, "model5_zib_fit.rds"))
    met5 <- inla_fit_metrics(m5$fit, m5$idx_est, observed_prop)
    comparison_rows$model5_zib <- tibble(
      model = "5_zero_inflated_binomial", family = "zeroinflatedbinomial1",
      dic = met5$dic, waic = met5$waic, aic = NA_real_,
      pseudo_r2_mcfadden = NA_real_, r2 = met5$r2, auc = met5$auc,
      mode_status = met5$mode_status)
  }
  
  ## ---- save the model-comparison table for this country -----------------------
  comparison_table <- bind_rows(comparison_rows) %>%
    mutate(country = iso3, n_clusters = nrow(model_df), n_covariates = length(final_cols)) %>%
    relocate(country, .before = model)
  write_csv(comparison_table, file.path(out_dir, "mcv1_model_comparison.csv"))
  message("[15.0] ", iso3, ": model comparison table -> ",
          file.path(out_dir, "mcv1_model_comparison.csv"))
  print(comparison_table)
  
  invisible(comparison_table)
}

## ---- 7. Run for every country, and build the all-country comparison table ---
all_comparisons <- list()
for (iso in COUNTRIES[5:8]) {
  res <- tryCatch(fit_country_model(iso),
                  error = function(e) { warning("[15.0] ", iso, " FAILED: ", conditionMessage(e)); NULL })
  if (!is.null(res)) all_comparisons[[iso]] <- res
  gc()
}

all_comparisons_df <- bind_rows(all_comparisons)
write_csv(all_comparisons_df, file.path(PATHS$model_output_root, "mcv1_model_comparison_all_countries.csv"))

message("\n[15.0 done] Five candidate models fitted and compared for every country.",
        "\nPer-country outputs -> ", PATHS$model_output_root, "/<ISO3>/:",
        "\n  model1_glm_fit.rds, model1_glm_odds_ratios.csv",
        "\n  model2_spatiotemporal_nocov_fit.rds",
        "\n  mcv1_model_fit.rds                  (Model 3 - full model; SAME name as before, so",
        "                                          15.1/16.0/17.0 keep working unchanged)",
        "\n  model4_betabinomial_fit.rds",
        "\n  model5_zib_fit.rds",
        "\n  mcv1_model_comparison.csv           (this country's 5-model comparison table)",
        "\nAll-country comparison -> ", file.path(PATHS$model_output_root, "mcv1_model_comparison_all_countries.csv"),
        "\nNext: 15.1 for interpretable odds ratios (Model 3), 16.0 for cross-validation (Model 3).")