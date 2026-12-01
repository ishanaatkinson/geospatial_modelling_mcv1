## =============================================================================
## 15.1_mcv1_interpretable_coefficients.R
##
## Turns 15.0's standardised coefficients (log-odds per 1 SD of each
## covariate) back into interpretable quantities:
##
##   OR_unit   = exp(beta_std * step / sd)  - odds ratio per a meaningful step
##                                            in the covariate's REAL units
##   OR_perSD  = exp(beta_std)              - odds ratio per 1 SD, for comparing
##                                            covariates with each other
##   beta_raw  = beta_std / sd              - log-odds per 1 raw unit (supplement)
##   baseline  = inv_logit(intercept)       - MCV1 coverage at average covariate
##                                            values (spatial field & nugget = 0)
##
## Each of these is a monotone transform of a single parameter, so its
## posterior is obtained exactly from INLA's marginal (inla.tmarginal) - no
## sampling needed.
##
## Output per country: Model_outputs_MCV1/<ISO3>/mcv1_odds_ratios.csv
## Plus a combined all-country table: Model_outputs_MCV1/mcv1_odds_ratios_all_countries.csv
## =============================================================================

#source("00_config_and_helpers.R")

## ---- EDIT ME: a meaningful step for each covariate, in its RAW units ---------
## CHECK the real units before trusting the labels - run
##   summary(read_csv(".../MWI/mcv1_model_input_data.csv")[, meta$final_covariates])
## e.g. if sanitation runs 0-1 rather than 0-100, set step = 0.1.
## Covariates not listed here fall back to "per 1 SD".
OR_UNITS <- list(
  cl_env_conflict_adm2           = list(step = 1,     label = "conflict vs none"),
  cl_env_dist_admin1_border      = list(step = 10000, label = "per 10 km"),          # metres
  cl_env_dist_national_border    = list(step = 10000, label = "per 10 km"),          # metres
  cl_env_edu_mean_f              = list(step = 1,     label = "per 1 extra year of schooling"),
  cl_env_mean_temp               = list(step = 1,     label = "per 1 degC"),
  cl_env_population              = list(step = 1000,  label = "per 1,000 people per cell"),
  cl_env_precip                  = list(step = 10,    label = "per 10 mm"),
  cl_env_prop_rural_degurba      = list(step = 0.1,   label = "per 10 pp more rural"),   # 0-1 scale
  cl_env_sanitation_access       = list(step = 10,    label = "per 10 pp"),              # 0-100 scale
  cl_env_water_access            = list(step = 10,    label = "per 10 pp"),              # 0-100 scale
  cl_env_travel_time_health_mot  = list(step = 10,    label = "per 10 min"),
  cl_env_travel_time_health_walk = list(step = 30,    label = "per 30 min"),
  cl_env_travel_time_city        = list(step = 30,    label = "per 30 min"),
  cl_env_viirs_ntl               = list(step = 1,     label = "per 1 radiance unit"),
  cl_env_wealth_raster           = list(step = 10,    label = "per 10 index units"),
  cl_env_wet_days                = list(step = 1,     label = "per 1 extra wet day"),
  cl_env_built_S_dist            = list(step = 1000,  label = "per 1 km"),
  cl_env_highway_dist_osm        = list(step = 1000,  label = "per 1 km"),
  cl_env_Built_surface           = list(step = 0.1,   label = "per 0.1 units")
)

## posterior mean + 95% CrI of f(theta), from theta's INLA marginal
marg_summary <- function(marg, f) {
  tm <- INLA::inla.tmarginal(f, marg)
  z  <- INLA::inla.zmarginal(tm, silent = TRUE)
  c(mean = z$mean, lo = z$quant0.025, hi = z$quant0.975)
}

interpretable_params <- function(iso3) {
  out_dir <- file.path(PATHS$model_output_root, iso3)
  fit  <- readRDS(file.path(out_dir, "mcv1_model_fit.rds"))
  meta <- load_model_metadata(iso3)   # stops if this fit predates scaling
  si   <- meta$scale_info
  
  rows <- lapply(seq_len(nrow(si)), function(i) {
    cn   <- si$covariate[i]
    sd_i <- si$sd[i]
    marg <- fit$marginals.fixed[[cn]]
    u    <- OR_UNITS[[cn]]
    if (is.null(u)) u <- list(step = sd_i, label = "per 1 SD (no unit set)")
    k <- u$step / sd_i
    
    or_u  <- marg_summary(marg, function(b) exp(b * k))
    or_sd <- marg_summary(marg, function(b) exp(b))
    b_raw <- fit$summary.fixed[cn, c("mean", "0.025quant", "0.975quant")] / sd_i
    q     <- fit$summary.fixed[cn, c("0.025quant", "0.975quant")]
    
    data.frame(
      country       = iso3,
      covariate     = sub("^cl_env_", "", cn),
      unit          = u$label,
      OR_unit       = or_u[["mean"]],  OR_unit_lo  = or_u[["lo"]],  OR_unit_hi  = or_u[["hi"]],
      OR_perSD      = or_sd[["mean"]], OR_perSD_lo = or_sd[["lo"]], OR_perSD_hi = or_sd[["hi"]],
      beta_raw      = b_raw[[1]], beta_raw_lo = b_raw[[2]], beta_raw_hi = b_raw[[3]],
      covariate_mean = si$mean[i], covariate_sd = sd_i,
      CrI_excludes_1 = (q[[1]] > 0) | (q[[2]] < 0),
      row.names = NULL
    )
  })
  out <- bind_rows(rows)
  
  base <- marg_summary(fit$marginals.fixed[["intercept"]], inv_logit)
  out <- bind_rows(
    data.frame(country = iso3, covariate = "BASELINE coverage (%)",
               unit = "at average covariate values",
               OR_unit = 100 * base[["mean"]], OR_unit_lo = 100 * base[["lo"]], OR_unit_hi = 100 * base[["hi"]]),
    out
  )
  
  write_csv(out, file.path(out_dir, "mcv1_odds_ratios.csv"))
  message("[15.1] ", iso3, ": baseline coverage ", round(100 * base[["mean"]], 1), "% (",
          round(100 * base[["lo"]], 1), "-", round(100 * base[["hi"]], 1), ") -> ",
          file.path(out_dir, "mcv1_odds_ratios.csv"))
  out
}

all_tabs <- list()
for (iso in COUNTRIES[4]) {
  res <- tryCatch(interpretable_params(iso),
                  error = function(e) { warning("[15.1] ", iso, ": ", conditionMessage(e)); NULL })
  if (!is.null(res)) all_tabs[[iso]] <- res
}
if (length(all_tabs) > 0) {
  combined <- bind_rows(all_tabs)
  write_csv(combined, file.path(PATHS$model_output_root, "mcv1_odds_ratios_all_countries.csv"))
  print(combined %>% select(country, covariate, unit, OR_unit, OR_unit_lo, OR_unit_hi, CrI_excludes_1),
        n = Inf, digits = 3)
}