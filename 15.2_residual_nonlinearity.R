## =============================================================================
## 15.2_residual_nonlinearity.R
##
## STAGE 4b: checks whether each covariate in the final MCV1 model enters
## LINEARLY on the logit scale, using raw and partial residuals.
##
## For every country and every final (post-screening) covariate this computes:
##   RAW residual      e_it      = empirical logit(y_it / n_it) - eta_hat_it
##   PARTIAL residual  e_it + beta_k * x_k,it        ("component + residual")
## where eta_hat is the fitted linear predictor WITHOUT the cluster x birth-year
## nugget:
##   RESIDUAL_SOURCE = "inla_full" -> intercept + covariates + spatiotemporal
##                                    field from 15.0 Model 3 (mcv1_model_fit.rds)
##   RESIDUAL_SOURCE = "glm"       -> intercept + covariates from 15.0 Model 1
##                                    (model1_glm_fit.rds)
## The nugget is excluded on purpose: it has one level per cluster-year row, so
## it would absorb almost all of the residual and make every plot look flat.
##
## HOW TO READ THE TWO FIGURES PER COUNTRY
##   raw_residuals_*     residuals vs each covariate. Points should scatter
##                       around 0 with a FLAT smooth. A curved smooth means the
##                       straight-line term is mis-specified for that covariate.
##   partial_residuals_* the dashed line is the fitted linear effect
##                       (beta_k * x_k); the solid line is a GAM smooth through
##                       the partial residuals. If the smooth tracks the dashed
##                       line, a linear term is adequate. Systematic bending away
##                       from it suggests a spline, log transform or categories.
## Binned means (weighted, by covariate decile) are overlaid because single
## cluster-year empirical logits are very noisy when n_it is small.
##
## FORMAL CHECK (nonlinearity_tests_*.csv): partial residuals are fitted with a
## weighted linear model and a weighted GAM smooth (mgcv, ML). edf ~ 1 means
## linear; p_nonlinear is an approximate F-test of smooth vs linear. With
## thousands of cluster-years even trivial curvature can be "significant", so
## judge on edf AND the plots, not on p alone.
##
## Output per country -> Model_outputs_MCV1/<ISO3>/residual_diagnostics/
##   residuals_<source>_<ISO3>.csv           one row per cluster-year x covariate
##   nonlinearity_tests_<source>_<ISO3>.csv  edf / p per covariate (raw + partial)
##   raw_residuals_<source>_<ISO3>.png/.pdf
##   partial_residuals_<source>_<ISO3>.png/.pdf
## All countries -> Model_outputs_MCV1/nonlinearity_tests_<source>_all_countries.csv
## =============================================================================

#source("00_config_and_helpers.R")   # uncomment for a fresh R session
library(dplyr)
library(readr)
library(ggplot2)
library(mgcv)

## ---- settings (EDIT ME) ------------------------------------------------------
RESIDUAL_SOURCE       <- "inla_full"  # "inla_full" (Model 3, recommended) or "glm" (Model 1)
N_BINS                <- 10           # covariate quantile bins for the binned-mean overlay
GAM_K                 <- 5            # max basis dimension for the GAM smooth
MIN_UNIQUE_FOR_SMOOTH <- 6            # fewer unique values => treated as discrete (no smooth/test)
Y_ZOOM_QUANTILES      <- c(0.01, 0.99) # y-axis zoom only (no data are dropped from fits)
SMOOTH_X_RANGE        <- c(0.025, 0.975) # covariate quantiles over which the smooth is drawn

## plot colours (reference categorical palette; neutral grey for raw points)
PLOT_COLS <- c("Cluster-year residual" = "#a8a7a2",
               "Binned mean (decile)"  = "#0b0b0b",
               "GAM smooth"            = "#2a78d6",
               "Fitted linear term"    = "#eb6834")

## ---- small helpers -------------------------------------------------------------
empirical_logit <- function(y, n) log((y + 0.5) / (n - y + 0.5))
pretty_cov <- function(cn) gsub("_", " ", sub("^cl_env_", "", cn))
res_dir <- function(iso3) file.path(PATHS$model_output_root, iso3, "residual_diagnostics")

## Projector matrix linking each cluster-year row to the spatiotemporal field
## (identical construction to 15.0 / 16.0).
build_obs_A <- function(mesh, model_df) {
  group_idx <- match(model_df$birth_year, STUDY_YEARS)
  if (any(is.na(group_idx))) stop("birth_year outside STUDY_YEARS - refit 15.0 or restore STUDY_YEARS.")
  INLA::inla.spde.make.A(mesh, loc = cbind(model_df$LONGNUM, model_df$LATNUM),
                         group = group_idx, n.group = length(STUDY_YEARS))
}

## ---- 1. fitted linear predictor (no nugget) and coefficients ---------------------
## Returns eta_hat (one per row of model_df), beta / CI per final covariate.
get_fitted_components <- function(iso3, model_df, model_df_z, final_cols, source) {
  X <- as.matrix(model_df_z[, final_cols, drop = FALSE])
  
  if (source == "glm") {
    fit_path <- file.path(PATHS$model_output_root, iso3, "model1_glm_fit.rds")
    if (!file.exists(fit_path)) stop("no model1_glm_fit.rds - re-run 15.0 (Model 1).")
    fit <- readRDS(fit_path)
    eta_hat <- as.numeric(predict(fit, newdata = model_df_z, type = "link"))
    ci <- suppressMessages(confint.default(fit))
    return(list(eta_hat = eta_hat,
                beta    = coef(fit)[final_cols],
                beta_lo = ci[final_cols, 1],
                beta_hi = ci[final_cols, 2]))
  }
  
  if (source != "inla_full") stop("RESIDUAL_SOURCE must be 'inla_full' or 'glm'.")
  fit_path <- file.path(PATHS$model_output_root, iso3, "mcv1_model_fit.rds")
  if (!file.exists(fit_path)) stop("no mcv1_model_fit.rds - re-run 15.0 (Model 3).")
  fit <- readRDS(fit_path)
  
  sf <- fit$summary.fixed
  missing_fe <- setdiff(c("intercept", final_cols), rownames(sf))
  if (length(missing_fe) > 0) stop("fixed effect(s) not in the fit: ", paste(missing_fe, collapse = ", "))
  beta0 <- sf["intercept", "mean"]
  beta  <- setNames(sf[final_cols, "mean"], final_cols)
  
  ## spatiotemporal field (posterior mean at mesh nodes, group-major) -> rows
  mesh <- get_or_build_mesh(iso3)            # the cached mesh 15.0 fitted on
  field_mean <- fit$summary.random$field$mean
  if (length(field_mean) != mesh$n * length(STUDY_YEARS)) {
    stop("field length (", length(field_mean), ") != mesh nodes x years (",
         mesh$n * length(STUDY_YEARS), ") - mesh or STUDY_YEARS changed since fitting.")
  }
  A <- build_obs_A(mesh, model_df)
  field_obs <- as.numeric(A %*% field_mean)
  
  eta_hat <- as.numeric(beta0 + X %*% beta + field_obs)
  
  ## sanity check: the model's own linear predictor (which INCLUDES the nugget)
  ## should differ from eta_hat only by the nugget, i.e. be strongly correlated.
  n <- nrow(model_df)
  eta_total <- fit$summary.linear.predictor$mean[seq_len(n)]
  r_check <- suppressWarnings(cor(eta_total, eta_hat))
  message(sprintf("[15.2] %s: cor(INLA linear predictor, intercept+covariates+field) = %.3f; implied nugget SD = %.2f",
                  iso3, r_check, sd(eta_total - eta_hat)))
  if (is.na(r_check) || r_check < 0.5) {
    warning("[15.2] ", iso3, ": weak agreement with the INLA linear predictor - check that ",
            "mcv1_model_input_data.csv rows are in the order used for fitting.")
  }
  
  list(eta_hat = eta_hat,
       beta    = beta,
       beta_lo = setNames(sf[final_cols, "0.025quant"], final_cols),
       beta_hi = setNames(sf[final_cols, "0.975quant"], final_cols))
}

## ---- 2. linear-vs-smooth check + curves for plotting, one covariate --------------
binned_means <- function(x, y, w, n_bins = N_BINS) {
  ux <- sort(unique(x))
  bin <- if (length(ux) <= n_bins) {
    match(x, ux)
  } else {
    br <- unique(quantile(x, probs = seq(0, 1, length.out = n_bins + 1), na.rm = TRUE))
    cut(x, br, include.lowest = TRUE, labels = FALSE)
  }
  data.frame(x = x, y = y, w = w, bin = bin) %>%
    group_by(bin) %>%
    summarise(x = weighted.mean(x, w), y = weighted.mean(y, w), n = n(), .groups = "drop")
}

smooth_and_test <- function(d, yvar) {
  x <- d$x_raw; y <- d[[yvar]]; w <- d$weight
  n_unique <- length(unique(x))
  ## draw the smooth only over the data-dense range: GAM tails with few points
  ## swing wildly and are not evidence of non-linearity
  x_grid <- seq(quantile(x, SMOOTH_X_RANGE[1]), quantile(x, SMOOTH_X_RANGE[2]), length.out = 100)
  
  if (n_unique < MIN_UNIQUE_FOR_SMOOTH) {
    ## discrete covariate (e.g. binary conflict): linearity is not testable;
    ## draw the weighted mean at each level instead of a smooth
    lv <- binned_means(x, y, w, n_bins = n_unique)
    return(list(curve = data.frame(x = lv$x, y = lv$y),
                stats = data.frame(n_unique = n_unique, edf = NA_real_, p_nonlinear = NA_real_,
                                   note = "discrete - linearity not applicable")))
  }
  
  k <- min(GAM_K, n_unique - 1)
  dd <- data.frame(x = x, y = y, w = w)
  g1 <- tryCatch(mgcv::gam(y ~ s(x, k = k), weights = w, data = dd, method = "ML"),
                 error = function(e) NULL)
  g0 <- tryCatch(mgcv::gam(y ~ x, weights = w, data = dd, method = "ML"),
                 error = function(e) NULL)
  if (is.null(g1) || is.null(g0)) {
    return(list(curve = data.frame(x = numeric(0), y = numeric(0)),
                stats = data.frame(n_unique = n_unique, edf = NA_real_, p_nonlinear = NA_real_,
                                   note = "GAM failed")))
  }
  edf <- summary(g1)$s.table[1, "edf"]
  ## the smooth-vs-linear F-test is only meaningful once the smooth has shrunk
  ## to something other than a straight line (edf noticeably > 1)
  p_nl <- if (edf > 1.05) {
    tryCatch(anova(g0, g1, test = "F")[2, "Pr(>F)"], error = function(e) NA_real_)
  } else 1
  list(curve = data.frame(x = x_grid, y = as.numeric(predict(g1, newdata = data.frame(x = x_grid)))),
       stats = data.frame(n_unique = n_unique, edf = edf, p_nonlinear = p_nl,
                          note = ifelse(edf < 1.5, "approximately linear", "possible non-linearity")))
}

## ---- 3. facet-wrapped figure (raw or partial) --------------------------------------
residual_figure <- function(long_df, curves, bins, lines_df, type, iso3) {
  yvar <- if (type == "raw") "resid_raw_logit" else "resid_partial"
  ylim <- quantile(long_df[[yvar]], Y_ZOOM_QUANTILES, na.rm = TRUE)
  ylim <- range(c(ylim, bins$y, curves$y, if (!is.null(lines_df)) lines_df$y), na.rm = TRUE)
  n_cov <- length(unique(long_df$facet))
  ncol <- ceiling(sqrt(n_cov))
  
  p <- ggplot(long_df, aes(x = x_raw, y = .data[[yvar]])) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3, linetype = "dotted") +
    geom_point(aes(colour = "Cluster-year residual"), alpha = 0.25, size = 0.6, stroke = 0) +
    geom_point(data = bins, aes(x = x, y = y, colour = "Binned mean (decile)"), size = 1.8) +
    geom_line(data = curves, aes(x = x, y = y, colour = "GAM smooth"), linewidth = 0.8)
  
  keys <- c("Cluster-year residual", "Binned mean (decile)", "GAM smooth")
  override <- list(linetype = c("blank", "blank", "solid"), shape = c(16, 16, NA),
                   alpha = c(0.6, 1, 1), size = c(1.5, 1.8, NA))
  if (type == "partial") {
    p <- p + geom_line(data = lines_df, aes(x = x, y = y, colour = "Fitted linear term"),
                       linetype = "dashed", linewidth = 0.7)
    keys <- c(keys, "Fitted linear term")
    override <- list(linetype = c("blank", "blank", "solid", "dashed"), shape = c(16, 16, NA, NA),
                     alpha = c(0.6, 1, 1, 1), size = c(1.5, 1.8, NA, NA))
  }
  
  ttl <- if (type == "raw") "Raw residuals vs covariate" else "Partial residuals vs covariate"
  sub <- if (type == "raw") {
    "Empirical logit minus fitted linear predictor (excluding nugget). A flat smooth around 0 indicates an adequate linear term."
  } else {
    "Raw residual + fitted covariate term. Smooth departing from the dashed linear term indicates non-linearity."
  }
  
  p +
    facet_wrap(~ facet, scales = "free_x", ncol = ncol) +
    coord_cartesian(ylim = ylim) +
    scale_colour_manual(values = PLOT_COLS[keys], breaks = keys, name = NULL) +
    guides(colour = guide_legend(override.aes = override, nrow = 1)) +
    labs(title = paste0(COUNTRY_NAMES[[iso3]], ": ", ttl, " (", RESIDUAL_SOURCE, ")"),
         subtitle = sub,
         x = "Covariate value (original units)",
         y = if (type == "raw") "Raw residual (logit scale)" else "Partial residual (logit scale)") +
    theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
          strip.text = element_text(hjust = 0, face = "bold", size = 8.5),
          legend.position = "top",
          legend.justification = "left",
          plot.title.position = "plot",
          plot.subtitle = element_text(colour = "#52514e", size = 8.5))
}

save_figure <- function(p, path_stem, n_cov) {
  ncol <- ceiling(sqrt(n_cov)); nrow <- ceiling(n_cov / ncol)
  w <- max(7, 3.2 * ncol); h <- 1.6 + 2.7 * nrow
  ggsave(paste0(path_stem, ".png"), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(paste0(path_stem, ".pdf"), p, width = w, height = h)
}

## ---- 4. one country ------------------------------------------------------------------
run_residuals_for_country <- function(iso3, source = RESIDUAL_SOURCE) {
  message("\n==== Residual diagnostics: ", iso3, " (", source, ") ====")
  data_path <- file.path(PATHS$model_output_root, iso3, "mcv1_model_input_data.csv")
  if (!file.exists(data_path)) {
    warning("[15.2] ", iso3, ": no mcv1_model_input_data.csv (run 15.0 first) - skipping.")
    return(invisible(NULL))
  }
  meta <- load_model_metadata(iso3)
  if (!is.null(meta$study_years) && !identical(as.integer(meta$study_years), as.integer(STUDY_YEARS))) {
    stop("STUDY_YEARS differs from the one used in 15.0 - refit or restore it.")
  }
  final_cols <- meta$final_covariates
  if (length(final_cols) == 0) {
    warning("[15.2] ", iso3, ": no covariates in the final model - nothing to check.")
    return(invisible(NULL))
  }
  model_df   <- read_csv(data_path, show_col_types = FALSE)       # RAW covariates, fitting row order
  model_df_z <- prepare_covariates_for_model(model_df, iso3, meta) # scaled with 15.0's mean/sd
  scale_info <- meta$scale_info
  
  comp <- get_fitted_components(iso3, model_df, model_df_z, final_cols, source)
  
  obs_prop  <- model_df$n_vacc / model_df$n_total
  emp_logit <- empirical_logit(model_df$n_vacc, model_df$n_total)
  p_hat     <- pmin(pmax(plogis(comp$eta_hat), 0.01), 0.99)
  weight    <- model_df$n_total * p_hat * (1 - p_hat)    # binomial working weights
  resid_raw <- emp_logit - comp$eta_hat
  
  ## long table: one row per cluster-year x covariate
  long_df <- bind_rows(lapply(final_cols, function(cn) {
    tibble(country = iso3, cluster_id = model_df$cluster_id, birth_year = model_df$birth_year,
           n_vacc = model_df$n_vacc, n_total = model_df$n_total,
           covariate = cn, x_raw = model_df[[cn]], x_scaled = model_df_z[[cn]],
           beta = unname(comp$beta[cn]),
           linear_component = unname(comp$beta[cn]) * model_df_z[[cn]],
           obs_prop = obs_prop, emp_logit = emp_logit,
           eta_hat = comp$eta_hat, fitted_prop = plogis(comp$eta_hat),
           resid_raw_logit = resid_raw,
           resid_raw_prop  = obs_prop - plogis(comp$eta_hat),
           resid_partial   = resid_raw + unname(comp$beta[cn]) * model_df_z[[cn]],
           weight = weight)
  })) %>% filter(!is.na(x_raw))
  
  ## smooths, binned means, tests and fitted-line coordinates per covariate
  tests <- list(); curves <- list(); bins <- list(); lines <- list()
  for (cn in final_cols) {
    d <- long_df[long_df$covariate == cn, ]
    for (type in c("raw", "partial")) {
      yvar <- if (type == "raw") "resid_raw_logit" else "resid_partial"
      st <- smooth_and_test(d, yvar)
      tests[[paste(cn, type)]]  <- cbind(country = iso3, covariate = cn, residual_type = type, st$stats)
      curves[[paste(cn, type)]] <- cbind(covariate = cn, residual_type = type, st$curve)
      bins[[paste(cn, type)]]   <- cbind(covariate = cn, residual_type = type,
                                         binned_means(d$x_raw, d[[yvar]], d$weight))
    }
    ## fitted linear term drawn in ORIGINAL units: beta * (x - mean) / sd,
    ## using the same mean/sd 15.0 used to scale the covariate
    i <- match(cn, scale_info$covariate)
    if (is.na(i)) stop("no scale_info for ", cn, " - refit 15.0.")
    xs <- range(d$x_raw)
    lines[[cn]] <- data.frame(covariate = cn, x = xs,
                              y = unname(comp$beta[cn]) * (xs - scale_info$mean[i]) / scale_info$sd[i])
  }
  tests  <- bind_rows(tests)
  curves <- bind_rows(curves)
  bins   <- bind_rows(bins)
  lines  <- bind_rows(lines)
  
  ## facet labels: covariate | OR (95% CI) | edf of the smooth
  or_lab <- sprintf("OR %.2f (%.2f-%.2f)", exp(comp$beta), exp(comp$beta_lo), exp(comp$beta_hi))
  names(or_lab) <- final_cols
  make_facet <- function(cn, type) {
    s <- tests[tests$covariate == cn & tests$residual_type == type, ]
    edf_txt <- if (is.na(s$edf)) "discrete" else sprintf("edf %.1f", s$edf)
    paste0(pretty_cov(cn), "\n", or_lab[[cn]], " | ", edf_txt)
  }
  add_facet <- function(df, type) {
    lab <- setNames(vapply(final_cols, make_facet, character(1), type = type), final_cols)
    df$facet <- factor(lab[df$covariate], levels = unname(lab))
    df
  }
  
  out_dir <- res_dir(iso3)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write_csv(long_df, file.path(out_dir, paste0("residuals_", source, "_", iso3, ".csv")))
  write_csv(tests,   file.path(out_dir, paste0("nonlinearity_tests_", source, "_", iso3, ".csv")))
  
  for (type in c("raw", "partial")) {
    p <- residual_figure(
      long_df   = add_facet(long_df, type),
      curves    = add_facet(curves[curves$residual_type == type, ], type),
      bins      = add_facet(bins[bins$residual_type == type, ], type),
      lines_df  = if (type == "partial") add_facet(lines, type) else NULL,
      type = type, iso3 = iso3)
    save_figure(p, file.path(out_dir, paste0(type, "_residuals_", source, "_", iso3)),
                n_cov = length(final_cols))
  }
  
  flagged <- tests %>% filter(residual_type == "partial", !is.na(edf), edf >= 1.5)
  message("[15.2] ", iso3, ": ", length(final_cols), " covariates checked; ",
          nrow(flagged), " with possible non-linearity (partial-residual edf >= 1.5)",
          if (nrow(flagged) > 0) paste0(": ", paste(pretty_cov(flagged$covariate), collapse = ", ")) else "")
  message("[15.2] ", iso3, ": outputs -> ", out_dir)
  invisible(tests)
}

## ---- 5. run for every country ------------------------------------------------------
all_tests <- list()
for (iso in COUNTRIES) {
  res <- tryCatch(run_residuals_for_country(iso),
                  error = function(e) { warning("[15.2] ", iso, " FAILED: ", conditionMessage(e)); NULL })
  if (!is.null(res)) all_tests[[iso]] <- res
  gc()
}
all_tests_df <- bind_rows(all_tests)
write_csv(all_tests_df, file.path(PATHS$model_output_root,
                                  paste0("nonlinearity_tests_", RESIDUAL_SOURCE, "_all_countries.csv")))
message("\n[15.2 done] Raw and partial residual figures + non-linearity tables written under ",
        PATHS$model_output_root, "/<ISO3>/residual_diagnostics/")