## =============================================================================
## 15.0_mcv1_model_comparison.R
##
## STAGE 4: fits five candidate model structures for MCV1 coverage, one country
## at a time, and compares them.
##
##   Model 1 - GLM          : non-spatial, non-temporal binomial GLM, covariates
##                            only (gives covariate odds ratios)
##   Model 2 - ST_NOCOV     : intercept + AR(1)-grouped SPDE field + cluster x
##                            birth-year nugget, no covariates (benchmark)
##   Model 3 - FULL         : covariates + SPDE field + nugget, binomial likelihood
##   Model 4 - BETABINOMIAL : as Model 3, beta-binomial likelihood (overdispersion)
##   Model 5 - ZIB          : as Model 3, zero-inflated binomial likelihood.
##                            Uses INLA "zeroinflatedbinomial1"; EDIT ME to use
##                            "zeroinflatedbinomial0" for the other parameterisation.
##
## For every country all five models are saved, along with a per-country and an
## all-country comparison table (WAIC, DIC, AIC, R^2, AUC).
##
## Comparing the metrics:
##   - AIC (Model 1) is not on the same scale as DIC/WAIC (Models 2-5), so
##     compare Model 1 to the rest qualitatively only.
##   - DIC and WAIC are comparable across Models 2-5.
##   - R^2 = corr(fitted, observed)^2 at cluster level, comparable across all five.
##   - AUC classifies clusters above/below 50% observed coverage, comparable
##     across all five.
##
## Covariates come from the external 12.0 layers and the 14.0 DHS-interpolated
## surfaces listed in SELECTED_COVARIATES.
## =============================================================================

#source("00_config_and_helpers.R")   # uncomment for a fresh R session
library(car)      # vif()
library(broom)    # tidy() for GLM odds-ratio table
library(pROC)     # auc()/roc() for AUC across all five models

## ---- SELECTED COVARIATES: edit this list, not the screening function -------
## One candidate per line; comment a line out to exclude it. The same list is
## used for every country, so each covariate needs acceptable missingness in all
## 8 countries (check covariate_missingness_by_country.csv from 14.5) and
## acceptable collinearity (covariate_pooled_gvif.csv /
## covariate_high_correlation_pairs.csv).
SELECTED_COVARIATES <- c(
  ## -- external "map" covariates (12.0) --
  #"cl_env_precip",
  "cl_env_wet_days",
  "cl_env_mean_temp",
  "cl_env_travel_time_city",
  "cl_env_travel_time_health_mot",
  "cl_env_travel_time_health_walk",
  #"cl_env_population",
  "cl_env_prop_rural_degurba",
  "cl_env_conflict_adm2",
  #"cl_env_built_S_dist",
  #"cl_env_Built_surface",
  #"cl_env_highway_dist_osm",
  #"cl_env_dist_national_border",
  #"cl_env_dist_admin1_border",
  #"cl_env_wealth_raster",
  "cl_env_water_access",
  "cl_env_sanitation_access",
  #"cl_env_edu_mean_f",
  
  ## -- DHS-interpolated covariates (14.0) - check 14.5's missingness output
  ##    before uncommenting any of these --
  "cl_env_dhs_sba",
  # "cl_env_dhs_health_card",
  "cl_env_dhs_anc",
  # "cl_env_dhs_anc_skilled",
  #"cl_env_dhs_pnc",
  "cl_env_dhs_literacy",
  "cl_env_dhs_hh_slum",
  #"cl_env_dhs_urban_slum",
  # "cl_env_dhs_facility_delivery",
  # "cl_env_dhs_child_sex",
  # "cl_env_dhs_healthcare_barrier",
  "cl_env_dhs_wealth",
  "cl_env_dhs_education"
)

## ---- 1. EDIT ME: load the MCV1 cluster-level outcome data --------------------
## Left = standard name, right = column name in the CSVs (case-insensitive)
MCV1_COLUMN_MAP <- c(
  cluster_id  = "cluster_id",
  country     = "country",
  LONGNUM     = "LONGNUM",
  LATNUM      = "LATNUM",
  birth_year  = "birth_year",
  n_vacc      = "n_vacc",
  n_total     = "n_total"
)

# Read all outcome CSVs, rename columns to the standard names and stack them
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
  
  ## survey year parsed from cluster_id ("<ISO>_<Country>_<survey year>_<psu>"), then survey
  ## round numbered within each country: 1 = earliest survey year, 2 = next, ...
  cid <- as.character(out$cluster_id)
  out$survey_year <- suppressWarnings(as.integer(
    ifelse(grepl("_(19|20)[0-9]{2}_[^_]*$", cid), sub(".*_((19|20)[0-9]{2})_[^_]*$", "\\1", cid), NA_character_)))
  out$survey_round <- as.integer(ave(out$survey_year, out$country,
                                     FUN = function(y) match(y, sort(unique(y)))))
  
  out
}

## ---- 2. Extract harmonised covariates at each cluster's location and year ----
# List the harmonised covariate rasters for a country (skipping the _sd files)
list_available_covariates <- function(iso3) {
  files <- list.files(file.path(PATHS$harmonised_grid_root, iso3), pattern = "\\.tif$", full.names = TRUE)
  files <- files[!grepl("_sd\\.tif$", files)]
  #files <- files[!grepl("^dhs_", tools::file_path_sans_ext(basename(files)))]
  setNames(files, tools::file_path_sans_ext(basename(files)))
}

# Add one cl_env_* column per covariate, taken from the raster band for each cluster's birth year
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
      band <- stack[[as.character(use_year)]]
      
      ## Bilinear extraction averages the 4 surrounding cells, so a point on a
      ## coastline/edge pixel still picks up nearby land values instead of NA
      vals <- terra::extract(band, pts[rows], method = "bilinear", ID = FALSE)[[1]]
      
      ## Rare points still NA: average whatever is valid within a 3km buffer
      still_na <- is.na(vals)
      if (any(still_na)) {
        buf <- terra::buffer(pts[rows][still_na], width = 3000)
        vals[still_na] <- terra::extract(band, buf, fun = mean, na.rm = TRUE, ID = FALSE)[[1]]
      }
      
      cluster_df[[col_name]][rows] <- vals
    }
    
    
    
    
  }
  cluster_df
}


## ---- 3. Crude (bivariate) odds ratios and collinearity tables ------------------
## Bivariate binomial GLM, one covariate at a time, on the STANDARDISED covariates
## (the same scale as the multivariable models, so ORs are per 1 SD).
bivariate_glm_table <- function(model_df, model_df_z, cols) {
  rows <- lapply(cols, function(cn) {
    d <- data.frame(n_vacc = model_df_z$n_vacc, n_total = model_df_z$n_total, x = model_df_z[[cn]])
    d <- d[complete.cases(d), ]
    if (nrow(d) < 10 || sd(d$x) == 0) return(NULL)
    fit <- tryCatch(glm(cbind(n_vacc, n_total - n_vacc) ~ x, data = d, family = binomial()),
                    error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    co <- summary(fit)$coefficients["x", ]
    data.frame(covariate = cn, n_clusters = nrow(d),
               beta = unname(co["Estimate"]), se = unname(co["Std. Error"]), p_value = unname(co["Pr(>|z|)"]),
               crude_or = exp(unname(co["Estimate"])),
               ci_low   = exp(unname(co["Estimate"]) - 1.96 * unname(co["Std. Error"])),
               ci_high  = exp(unname(co["Estimate"]) + 1.96 * unname(co["Std. Error"])),
               sd_raw   = sd(model_df[[cn]], na.rm = TRUE))
  })
  dplyr::bind_rows(rows)
}

## Collinearity between the covariates, on the fitting clusters: full correlation
## matrix, every pair ranked by |r|, and a VIF per covariate.
collinearity_tables <- function(model_df_z, cols, r_threshold = 0.7, vif_threshold = 5) {
  X <- as.data.frame(model_df_z[, cols, drop = FALSE])
  X <- X[complete.cases(X), , drop = FALSE]
  cm <- cor(X)
  corr_matrix <- tibble::rownames_to_column(as.data.frame(round(cm, 3)), "covariate")
  ut <- which(upper.tri(cm), arr.ind = TRUE)
  pairs <- data.frame(covariate_1 = rownames(cm)[ut[, 1]], covariate_2 = colnames(cm)[ut[, 2]],
                      r = round(cm[ut], 3))
  pairs <- pairs[order(-abs(pairs$r)), ]
  pairs$above_threshold <- abs(pairs$r) >= r_threshold
  v <- car::vif(lm(y ~ ., data = data.frame(y = seq_len(nrow(X)), X)))   # VIF depends on the predictors only
  vif_tab <- data.frame(covariate = names(v), vif = round(as.numeric(v), 2),
                        tolerance = round(1 / as.numeric(v), 3),
                        above_threshold = as.numeric(v) > vif_threshold)
  vif_tab <- vif_tab[order(-vif_tab$vif), ]
  list(correlation = corr_matrix, pairs = pairs, vif = vif_tab)
}



## ---- 4. Shared spatial-temporal objects (mesh, SPDE, AR1 group index, nugget) -
## Built once per country and reused by Models 2-5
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

## AR(1) spatial field and iid nugget terms, shared by Models 2-5
random_effect_terms <- function(spobj) {
  c(paste0("f(field, model = spde, group = field.group, ngroup = ", spobj$n_group,
           ", control.group = list(model = \"ar1\", hyper = ar1_hyper_pc))"),
    "f(cluster_iid, model = \"iid\", hyper = iid_hyper_pc)")
}

## Fitted values, R^2, AUC, DIC and WAIC for an INLA model.
## idx_est = row index of the "est" tag in the inla.stack.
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
## Odds ratios here are NOT adjusted for the spatial field or AR(1) structure
fit_model_glm <- function(model_df, model_df_z, final_cols) {
  f <- as.formula(paste("cbind(n_vacc, n_total - n_vacc) ~", paste(final_cols, collapse = " + ")))
  fit <- glm(f, data = model_df_z, family = binomial())
  null_fit <- glm(cbind(n_vacc, n_total - n_vacc) ~ 1, data = model_df_z, family = binomial())
  
  ## Wald intervals, exp(b +/- 1.96*SE), matching the methods text
  ## (broom's default would be profile-likelihood)
  or_table <- broom::tidy(fit) %>%
    transmute(covariate = term,
              odds_ratio = exp(estimate),
              ci_low  = exp(estimate - 1.96 * std.error),
              ci_high = exp(estimate + 1.96 * std.error),
              p.value)
  
  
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

## ---- 5a2. Model 1b: Model 3 + survey-round random effect ----------------------
## Binomial, standardised covariates (OR per 1 SD), AR(1) spatio-temporal SPDE field and the
## cluster x birth-year nugget (exactly as Model 3), plus an iid survey-round random effect.
fit_model_glm_survey <- function(model_df, model_df_z, spobj, final_cols) {
  if (!"survey_round" %in% names(model_df) || anyNA(model_df$survey_round))
    stop("survey_round is missing/NA for some clusters - check the cluster_id format")
  survey_idx <- as.integer(factor(model_df$survey_round))
  use_re <- length(unique(survey_idx)) >= 2
  if (!use_re) message("[15.0] only one survey round - survey-round random effect omitted (model = Model 3)")
  covariate_data <- as.list(model_df_z[, final_cols, drop = FALSE])
  stack_est <- INLA::inla.stack(
    data = list(n_vacc = model_df$n_vacc, n_total = model_df$n_total),
    A = list(spobj$A, 1, 1),
    effects = list(spobj$field_index,
                   intercept = rep(1, nrow(model_df)),
                   c(list(cluster_iid = spobj$cluster_iid_idx),
                     if (use_re) list(survey_round_id = survey_idx), covariate_data)),
    tag = "est"
  )
  stack_data <- INLA::inla.stack.data(stack_est)
  spde <- spobj$spde    # must be in scope for the field term
  rhs_terms <- c(final_cols, random_effect_terms(spobj),
                 if (use_re) "f(survey_round_id, model = \"iid\", hyper = iid_hyper_pc)")
  formula <- as.formula(paste("n_vacc ~ 0 + intercept +", paste(rhs_terms, collapse = " + ")))
  fit <- INLA::inla(
    formula, data = stack_data, family = "binomial", Ntrials = stack_data$n_total,
    control.predictor = list(A = INLA::inla.stack.A(stack_est), compute = TRUE, link = 1),
    control.compute = list(config = TRUE, dic = TRUE, waic = TRUE, cpo = TRUE),
    control.fixed = list(mean = 0, prec = 1/1000, mean.intercept = 0, prec.intercept = 1/1000),
    control.inla = list(int.strategy = "eb")
  )
  idx_est <- INLA::inla.stack.index(stack_est, tag = "est")$data
  fx <- fit$summary.fixed[final_cols, , drop = FALSE]
  or_table <- data.frame(covariate = rownames(fx), odds_ratio = exp(fx$mean),
                         ci_low = exp(fx$`0.025quant`), ci_high = exp(fx$`0.975quant`))   # 95% credible interval
  list(fit = fit, idx_est = idx_est, or_table = or_table)
}
## ---- 5b. Model 2: spatial-temporal model, no covariates -------------------------
## Benchmark for how much the spatial-temporal structure explains on its own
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

## ---- 5c. Model 3: full model - covariates + spatial field + nugget ------------
## Also used by Models 4 and 5 with a different likelihood (family)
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
## Tests for overdispersion; only the likelihood changes
fit_model_betabinomial <- function(model_df, model_df_z, spobj, final_cols) {
  fit_model_full(model_df, model_df_z, spobj, final_cols, family = "betabinomial")
}

## ---- 5e. Model 5: zero-inflated binomial (same structure as Model 3) --------
## Tests for a structural-zero process. EDIT ME: "zeroinflatedbinomial1" mixes a
## structural-zero probability with a binomial; use "zeroinflatedbinomial0" for the
## alternative parameterisation.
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
  
  # Keep birth years inside the study period, then drop invalid counts or missing GPS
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
  
  # Use the same covariate list for every country
  final_cols <- SELECTED_COVARIATES
  missing_here <- setdiff(final_cols, names(cluster_df))
  if (length(missing_here) > 0) {
    stop("[15.0] ", iso3, ": SELECTED_COVARIATES includes columns not available for this ",
         "country at all: ", paste(missing_here, collapse = ", "),
         " - check 12.0/14.0 actually produced these rasters for ", iso3, ".")
  }
  pct_missing_here <- sapply(final_cols, function(cn) mean(is.na(cluster_df[[cn]])) * 100)
  message("[15.0] ", iso3, ": using the SAME ", length(final_cols), " covariates as every other ",
          "country. Missingness here: ",
          paste(sprintf("%s=%.1f%%", names(pct_missing_here), pct_missing_here), collapse = ", "))
  
  out_dir <- file.path(PATHS$model_output_root, iso3)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  
  model_df <- cluster_df[complete.cases(cluster_df[, final_cols]), ]
  

  
  
  n_dropped <- nrow(cluster_df) - nrow(model_df)
  if (n_dropped > 0) {
    message("[15.0] ", iso3, ": dropping ", n_dropped, " / ", nrow(cluster_df),
            " cluster row(s) still missing a covariate after bilinear+buffer extraction ",
            "(likely sitting on/near open water) - retaining ", nrow(model_df), ".")
  }
  
  
  ## ---- Standardise covariates using the mean/sd of the fitting clusters --------
  ## scale_info is saved in mcv1_model_metadata.rds and re-applied to CV hold-outs
  ## (16.0) and the prediction grid (17.0) via prepare_covariates_for_model().
  ## model_df itself stays on the original scale.
  scale_info <- compute_scale_info(model_df, final_cols)
  model_df_z <- apply_scale_info(model_df, scale_info)   # scaled copy, used for fitting
  observed_prop <- model_df$n_vacc / model_df$n_total
  
  ## sanity check: each column should have mean ~0 and sd ~1
  print(round(sapply(model_df_z[, final_cols], function(x) c(mean = mean(x), sd = sd(x))), 3))
  
  ## ---- crude ORs (standardised) and collinearity tables --------------------------
  tryCatch({
    write_csv(bivariate_glm_table(model_df, model_df_z, final_cols), file.path(out_dir, "mcv1_bivariate_glm.csv"))
    coll <- collinearity_tables(model_df_z, final_cols)
    write_csv(coll$correlation, file.path(out_dir, "mcv1_covariate_correlation_matrix.csv"))
    write_csv(coll$pairs,       file.path(out_dir, "mcv1_covariate_correlation_pairs.csv"))
    write_csv(coll$vif,         file.path(out_dir, "mcv1_covariate_vif.csv"))
    print(coll$vif)
  }, error = function(e) warning("[15.0] ", iso3, " crude/collinearity tables FAILED: ", conditionMessage(e)))
  
  
  message("[15.0] ", iso3, ": survey rounds (round=year): ",
          paste(sprintf("%s=%s", sort(unique(model_df$survey_round)),
                        tapply(model_df$survey_year, model_df$survey_round, function(y) y[1])[as.character(sort(unique(model_df$survey_round)))]),
                collapse = ", "))
  
  
  
  
  
  ## ---- shared spatial-temporal objects (Models 2-5) --------------------------
  spobj <- build_spatial_objects(model_df, iso3)
  
  
  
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
  
  ## ---- Model 3b: Model 3 + survey-round random effect --------------------------
  message("[15.0] ", iso3, ": fitting Model 3b (covariates + spatial field + AR(1) + survey round)...")
  m3b <- tryCatch(fit_model_glm_survey(model_df, model_df_z, spobj, final_cols),
                  error = function(e) { warning("[15.0] ", iso3, " Model 3b FAILED: ", conditionMessage(e)); NULL })
  if (!is.null(m3b)) {
    saveRDS(m3b$fit, file.path(out_dir, "model3b_full_survey_re_fit.rds"))
    write_csv(m3b$or_table, file.path(out_dir, "model3b_full_survey_re_odds_ratios.csv"))
    met3b <- inla_fit_metrics(m3b$fit, m3b$idx_est, observed_prop)
    comparison_rows$model3b_survey <- tibble(
      model = "3b_full_survey_re", family = "binomial",
      dic = met3b$dic, waic = met3b$waic, aic = NA_real_,
      pseudo_r2_mcfadden = NA_real_, r2 = met3b$r2, auc = met3b$auc,
      mode_status = met3b$mode_status)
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
    ## Saved as mcv1_model_fit.rds, the name 15.1/16.0/17.0 read
    saveRDS(m3$fit, file.path(out_dir, "mcv1_model_fit.rds"))
    met3 <- inla_fit_metrics(m3$fit, m3$idx_est, observed_prop)
    comparison_rows$model3_full <- tibble(
      model = "3_full_binomial", family = "binomial",
      dic = met3$dic, waic = met3$waic, aic = NA_real_,
      pseudo_r2_mcfadden = NA_real_, r2 = met3$r2, auc = met3$auc,
      mode_status = met3$mode_status)
    
    ## ---- Model 3 bookkeeping: estimated range vs mesh size, metadata, tables ---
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
  
    
    ## Model 3 odds ratios (per 1 SD, 95% credible interval): adjusted for the other
    ## covariates, the spatial field and the AR(1) temporal structure
    fx3 <- m3$fit$summary.fixed[final_cols, , drop = FALSE]
    write_csv(data.frame(covariate = rownames(fx3),
                         odds_ratio = exp(fx3$mean),
                         ci_low     = exp(fx3$`0.025quant`),
                         ci_high    = exp(fx3$`0.975quant`)),
              file.path(out_dir, "model3_full_binomial_odds_ratios.csv"))
    
    
    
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

## ---- 7. Run every country and build the all-country comparison table ----------
## Set the RUN_ISO3 environment variable (comma-separated) to run a subset
all_comparisons <- list()
run_isos <- strsplit(Sys.getenv("RUN_ISO3", paste(rev(COUNTRIES), collapse = ",")), ",")[[1]]
for (iso in run_isos) {
  res <- tryCatch(fit_country_model(iso),
                  error = function(e) { warning("[15.0] ", iso, " FAILED: ", conditionMessage(e)); NULL })
  if (!is.null(res)) all_comparisons[[iso]] <- res
  gc()
}

all_comparisons_df <- bind_rows(all_comparisons)
write_csv(all_comparisons_df, file.path(PATHS$model_output_root, "mcv1_model_comparison_all_countries.csv"))

message("\n[15.0 done] Five candidate models fitted and compared for every country.",
        "\nPer-country outputs -> ", PATHS$model_output_root, "/<ISO3>/:",
        "\n  model1_glm_fit.rds",
        "\n  model1_glm_odds_ratios.csv, model3_full_binomial_odds_ratios.csv, model3b_full_survey_re_odds_ratios.csv",
        "\n  mcv1_bivariate_glm.csv, mcv1_covariate_correlation_*.csv, mcv1_covariate_vif.csv",
        "\n  model2_spatiotemporal_nocov_fit.rds",
        "\n  mcv1_model_fit.rds                  (Model 3 - full model; SAME name as before, so",
        "                                          15.1/16.0/17.0 keep working unchanged)",
        "\n  model4_betabinomial_fit.rds",
        "\n  model5_zib_fit.rds",
        "\n  mcv1_model_comparison.csv           (this country's 5-model comparison table)",
        "\nAll-country comparison -> ", file.path(PATHS$model_output_root, "mcv1_model_comparison_all_countries.csv"),
        "\nNext: 15.1 for interpretable odds ratios (Model 3), 16.0 for cross-validation (Model 3).")