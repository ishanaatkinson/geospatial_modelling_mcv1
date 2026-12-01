## =============================================================================
## 16.0_cross_validation.R
##
## STAGE 5: out-of-sample cross-validation of each country's MCV1 model from
## 15.0, using three fold designs:
##
##   "random"   - clusters shuffled into N_FOLDS groups (all birth cohorts of a
##                cluster held out together). How well does the model
##                interpolate between surveyed locations? (Utazi-style.)
##   "spatial"  - k-means blocks on cluster coordinates, so each fold is a
##                contiguous region. How well does it predict areas with no
##                nearby data?
##   "temporal" - leave one birth year out. How well does it predict a year with
##                no survey? (Most relevant to the 2015-2021 gap.)
##
## METHOD: for each fold, the held-out rows' n_vacc is set to NA so they add
## nothing to the likelihood. Everything else (covariates scaled with 15.0's
## saved mean/sd, mesh, AR1, priors) matches 15.0, and INLA returns a posterior
## predictive distribution for the held-out rows.
##
## Metrics: bias, RMSE, correlation, 95% CrI-of-p coverage, and 95% posterior-
## predictive coverage (adds binomial sampling noise - compare this one with 0.95).
## Admin-1 aggregation is weighted by n_total.
##
## Output per country and CV type:
##   Model_outputs_MCV1/cross_validation/<ISO3>/<cv_type>/
##     cv_cluster_level_predictions.csv   - every held-out row with its prediction
##     cv_cluster_level_metrics.csv       - overall metrics
##     cv_fold_level_metrics.csv          - metrics per fold (per year for "temporal")
##     cv_admin1_level_predictions.csv / cv_admin1_level_metrics.csv
##     cv_fold_assignment.csv             - which cluster/row went in which fold
##     cv_diagnostic_plots.pdf
## Cross-country summaries (one row per country x type):
##   Model_outputs_MCV1/cross_validation/cv_summary_all_countries.csv
##   Model_outputs_MCV1/cross_validation/cv_summary_admin1_all_countries.csv
##
## RESUMABLE: a country x CV type whose cv_cluster_level_metrics.csv exists is
## skipped and its saved results reused. Delete that folder or set
## FORCE_RERUN <- TRUE to redo it.
## =============================================================================

#source("00_config_and_helpers.R")

CV_TYPES    <- c("random", "spatial", "temporal")   # EDIT ME - drop any you don't want to run
N_FOLDS     <- 10      # folds for "random" and "spatial" ("temporal" = one fold per birth year with data)
N_PP_DRAWS  <- 1000    # draws per held-out row for the posterior-predictive interval
FOLD_SEED   <- 42      # fixed for reproducibility
FORCE_RERUN <- T   # TRUE = redo country x CV type even if results already exist

## ---- Fold assignment for each CV type -------------------------------------------
## Returns an integer fold id for each row of model_df
assign_folds <- function(model_df, cv_type, n_folds = N_FOLDS, seed = FOLD_SEED) {
  set.seed(seed)
  uc <- model_df %>% distinct(cluster_id, .keep_all = TRUE)
  
  # Random: shuffle clusters into folds
  if (cv_type == "random") {
    cluster_fold <- setNames(sample(rep(seq_len(n_folds), length.out = nrow(uc))), uc$cluster_id)
    return(unname(cluster_fold[as.character(model_df$cluster_id)]))
  }
  
  # Spatial: k-means blocks on cluster coordinates
  if (cv_type == "spatial") {
    k <- min(n_folds, nrow(unique(uc[, c("LONGNUM", "LATNUM")])))
    km <- kmeans(cbind(uc$LONGNUM, uc$LATNUM), centers = k, nstart = 25, iter.max = 100)
    cluster_fold <- setNames(km$cluster, uc$cluster_id)
    return(unname(cluster_fold[as.character(model_df$cluster_id)]))
  }
  
  # Temporal: one fold per birth year
  if (cv_type == "temporal") {
    yrs <- sort(unique(model_df$birth_year))
    if (length(yrs) < 2) stop("temporal CV needs at least 2 birth years with data.")
    return(match(model_df$birth_year, yrs))
  }
  
  stop("Unknown cv_type '", cv_type, "' - use 'random', 'spatial' or 'temporal'.")
}

## ---- Metrics helper ----------------------------------------------------------------
## Summary metrics for a table with observed, predicted, in_ci and in_pp columns
cluster_metric_summary <- function(df) {
  df %>% summarise(
    n_rows         = sum(!is.na(predicted)),
    bias           = mean(predicted - observed, na.rm = TRUE),
    rmse           = sqrt(mean((predicted - observed)^2, na.rm = TRUE)),
    mae            = mean(abs(predicted - observed), na.rm = TRUE),
    correlation    = if (sum(!is.na(predicted)) > 2) cor(predicted, observed, use = "complete.obs") else NA_real_,
    coverage_95    = mean(in_ci, na.rm = TRUE),    # interval for true p (expected < 0.95)
    coverage_95_pp = mean(in_pp, na.rm = TRUE)     # posterior-predictive - compare with 0.95
  )
}

## ---- One country x one CV type -------------------------------------------------------
run_cv_for_country <- function(iso3, cv_type) {
  out_dir <- file.path(PATHS$cv_output_root, iso3, cv_type)
  metrics_path <- file.path(out_dir, "cv_cluster_level_metrics.csv")
  admin1_metrics_path <- file.path(out_dir, "cv_admin1_level_metrics.csv")
  
  # Reuse saved results if they exist
  if (!FORCE_RERUN && file.exists(metrics_path) && file.exists(admin1_metrics_path)) {
    message("[16.0] ", iso3, "/", cv_type, ": results already exist - reusing (set FORCE_RERUN <- TRUE to redo).")
    return(list(cluster_metrics = read_csv(metrics_path, show_col_types = FALSE),
                admin1_metrics  = read_csv(admin1_metrics_path, show_col_types = FALSE)))
  }
  
  message("\n==== CV: ", iso3, " / ", cv_type, " ====")
  data_path <- file.path(PATHS$model_output_root, iso3, "mcv1_model_input_data.csv")
  if (!file.exists(data_path)) {
    warning("[16.0] ", iso3, ": no fitted model found (run 15.0 first) - skipping.")
    return(invisible(NULL))
  }
  meta <- load_model_metadata(iso3)                          # stops if the fit predates scaling
  model_df <- read_csv(data_path, show_col_types = FALSE)    # RAW covariates
  final_cols <- meta$final_covariates
  model_df_z <- prepare_covariates_for_model(model_df, iso3, meta)   # scaled with 15.0's mean/sd
  
  mesh <- get_or_build_mesh(iso3)        # the cached mesh 15.0 fitted on
  spde <- build_pc_spde(mesh, iso3)
  n_group <- length(STUDY_YEARS)
  group_idx <- match(model_df$birth_year, STUDY_YEARS)
  if (any(is.na(group_idx))) stop("[16.0] ", iso3, ": birth_year outside STUDY_YEARS.")
  
  cluster_iid_idx <- as.integer(factor(paste0(model_df$cluster_id, ".", model_df$birth_year)))
  
  ## ---- folds -------------------------------------------------------------------
  fold_id <- assign_folds(model_df, cv_type)
  n_folds_used <- max(fold_id)
  fold_label <- if (cv_type == "temporal") {
    as.character(sort(unique(model_df$birth_year)))[seq_len(n_folds_used)]
  } else paste0("fold_", seq_len(n_folds_used))
  message("[16.0] ", iso3, "/", cv_type, ": ", n_folds_used, " folds; rows per fold: ",
          paste(tabulate(fold_id, n_folds_used), collapse = ", "))
  
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  write_csv(tibble(cluster_id = model_df$cluster_id, birth_year = model_df$birth_year,
                   LONGNUM = model_df$LONGNUM, LATNUM = model_df$LATNUM,
                   fold = fold_id, fold_label = fold_label[fold_id]),
            file.path(out_dir, "cv_fold_assignment.csv"))
  
  ## ---- model pieces shared by all folds ------------------------------------------
  A_full <- INLA::inla.spde.make.A(mesh, loc = cbind(model_df$LONGNUM, model_df$LATNUM),
                                   group = group_idx, n.group = n_group)
  field_index <- INLA::inla.spde.make.index("field", n.spde = spde$n.spde, n.group = n_group)
  covariate_data <- as.list(model_df_z[, final_cols, drop = FALSE])
  
  rhs_terms <- c(final_cols,
                 paste0("f(field, model = spde, group = field.group, ngroup = ", n_group,
                        ", control.group = list(model = \"ar1\", hyper = ar1_hyper_pc))"),
                 "f(cluster_iid, model = \"iid\", hyper = iid_hyper_pc)")
  formula <- as.formula(paste("n_vacc ~ 0 + intercept +", paste(rhs_terms, collapse = " + ")))
  
  pred_mean <- pred_lo <- pred_hi <- pp_lo <- pp_hi <- rep(NA_real_, nrow(model_df))
  fold_status <- rep(NA_integer_, n_folds_used)
  
  # ---- fit each fold with its held-out rows set to NA, then read off predictions
  for (k in seq_len(n_folds_used)) {
    held_rows <- which(fold_id == k)
    if (length(held_rows) == 0) next
    message("  fold ", k, "/", n_folds_used, " (", fold_label[k], ", ", length(held_rows), " rows held out)...")
    y_fold <- model_df$n_vacc
    y_fold[held_rows] <- NA
    
    stack_k <- INLA::inla.stack(
      data = list(n_vacc = y_fold, n_total = model_df$n_total),
      A = list(A_full, 1, 1),
      effects = list(field_index,
                     intercept = rep(1, nrow(model_df)),
                     c(list(cluster_iid = cluster_iid_idx), covariate_data)),
      tag = "cv"
    )
    stack_data_k <- INLA::inla.stack.data(stack_k)
    
    fit_k <- tryCatch(INLA::inla(
      formula, data = stack_data_k, family = "binomial",
      Ntrials = stack_data_k$n_total,
      control.predictor = list(A = INLA::inla.stack.A(stack_k), compute = TRUE, link = 1),
      control.compute = list(config = FALSE, return.marginals.predictor = TRUE),
      control.fixed = list(mean = 0, prec = 1/1000, mean.intercept = 0, prec.intercept = 1/1000),
      control.inla = list(int.strategy = "eb")
    ), error = function(e) { warning("[16.0] ", iso3, "/", cv_type, " fold ", k, " failed: ", conditionMessage(e)); NULL })
    if (is.null(fit_k)) next
    fold_status[k] <- fit_k$mode$mode.status
    if (fit_k$mode$mode.status != 0) {
      warning("[16.0] ", iso3, "/", cv_type, " fold ", k, ": mode.status = ", fit_k$mode$mode.status,
              " - check this fold's convergence.")
    }
    
    idx_in_stack <- INLA::inla.stack.index(stack_k, tag = "cv")$data[held_rows]
    pred_mean[held_rows] <- fit_k$summary.fitted.values$mean[idx_in_stack]
    pred_lo[held_rows]   <- fit_k$summary.fitted.values$`0.025quant`[idx_in_stack]
    pred_hi[held_rows]   <- fit_k$summary.fitted.values$`0.975quant`[idx_in_stack]
    
    ## posterior-predictive interval for the observed proportion
    for (j in seq_along(held_rows)) {
      r <- held_rows[j]
      p_draws <- INLA::inla.rmarginal(N_PP_DRAWS, fit_k$marginals.fitted.values[[idx_in_stack[j]]])
      p_draws <- pmin(pmax(p_draws, 0), 1)
      y_draws <- rbinom(N_PP_DRAWS, size = model_df$n_total[r], prob = p_draws) / model_df$n_total[r]
      pp_lo[r] <- unname(quantile(y_draws, 0.025))
      pp_hi[r] <- unname(quantile(y_draws, 0.975))
    }
    rm(fit_k, stack_k, stack_data_k); gc()
  }
  
  ## ---- cluster-level results --------------------------------------------------------
  cluster_cv <- model_df %>%
    mutate(cv_type = cv_type, fold = fold_id, fold_label = fold_label[fold_id],
           observed = n_vacc / n_total, predicted = pred_mean,
           ci_lo = pred_lo, ci_hi = pred_hi, pp_lo = pp_lo, pp_hi = pp_hi,
           in_ci = observed >= ci_lo & observed <= ci_hi,
           in_pp = observed >= pp_lo & observed <= pp_hi)
  
  cluster_metrics <- cluster_metric_summary(cluster_cv) %>%
    mutate(country = iso3, cv_type = cv_type, n_folds = n_folds_used,
           n_folds_failed = sum(is.na(fold_status)),
           n_folds_nonconverged = sum(fold_status != 0, na.rm = TRUE), .before = 1)
  
  fold_metrics <- cluster_cv %>%
    group_by(fold, fold_label) %>%
    cluster_metric_summary() %>%
    ungroup() %>%
    mutate(mode_status = fold_status[fold], .after = fold_label)
  
  message("[16.0] ", iso3, "/", cv_type, " cluster-level: bias = ", round(cluster_metrics$bias, 4),
          ", RMSE = ", round(cluster_metrics$rmse, 4),
          ", r = ", round(cluster_metrics$correlation, 3),
          ", 95% PP coverage = ", round(cluster_metrics$coverage_95_pp, 3), " (target ~0.95)",
          ", 95% CrI-of-p coverage = ", round(cluster_metrics$coverage_95, 3))
  
  write_csv(cluster_cv,      file.path(out_dir, "cv_cluster_level_predictions.csv"))
  write_csv(fold_metrics,    file.path(out_dir, "cv_fold_level_metrics.csv"))
  
  ## ---- admin-1 aggregation (n_total-weighted) ----------------------------------------
  admin1 <- load_gadm(iso3, 1)
  pts <- st_as_sf(cluster_cv %>% filter(!is.na(predicted)),
                  coords = c("LONGNUM", "LATNUM"), crs = 4326, remove = FALSE)
  joined <- st_join(pts, st_transform(admin1, 4326)[, "GID_1"])
  
  admin1_cv <- joined %>%
    st_drop_geometry() %>%
    filter(!is.na(GID_1)) %>%
    group_by(GID_1, birth_year) %>%
    summarise(observed   = sum(n_vacc) / sum(n_total),
              predicted  = sum(predicted * n_total) / sum(n_total),
              n_clusters = n(),
              n_children = sum(n_total), .groups = "drop") %>%
    mutate(cv_type = cv_type, .before = 1)
  
  admin1_metrics <- admin1_cv %>%
    summarise(
      n_admin1_year = n(),
      bias = mean(predicted - observed, na.rm = TRUE),
      rmse = sqrt(mean((predicted - observed)^2, na.rm = TRUE)),
      mae  = mean(abs(predicted - observed), na.rm = TRUE),
      correlation = if (n() > 2) cor(predicted, observed, use = "complete.obs") else NA_real_
    ) %>%
    mutate(country = iso3, cv_type = cv_type, .before = 1)
  
  write_csv(admin1_cv,      file.path(out_dir, "cv_admin1_level_predictions.csv"))
  write_csv(admin1_metrics, admin1_metrics_path)
  ## written last, so an interrupted run is never mistaken for a finished one
  write_csv(cluster_metrics, metrics_path)
  
  message("[16.0] ", iso3, "/", cv_type, " admin1-level: bias = ", round(admin1_metrics$bias, 4),
          ", RMSE = ", round(admin1_metrics$rmse, 4), ", r = ", round(admin1_metrics$correlation, 3))
  
  ## ---- diagnostic plots (PDF) --------------------------------------------------------
  type_title <- c(random = "random (cluster) CV", spatial = "spatial-block CV",
                  temporal = "leave-one-year-out CV")[[cv_type]]
  pdf_path <- file.path(out_dir, "cv_diagnostic_plots.pdf")
  pdf(pdf_path, width = 9, height = 7)
  
  # Cluster-level observed vs predicted
  p1 <- ggplot(cluster_cv %>% filter(!is.na(predicted)), aes(x = observed, y = predicted)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    geom_point(alpha = 0.4) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(title = paste0(COUNTRY_NAMES[[iso3]], ": cluster-level observed vs predicted (", type_title, ")"),
         subtitle = paste0("r = ", round(cluster_metrics$correlation, 3),
                           ", RMSE = ", round(cluster_metrics$rmse, 3),
                           ", 95% PP coverage = ", round(cluster_metrics$coverage_95_pp, 3)),
         x = "Observed cluster proportion", y = "Out-of-fold predicted proportion") +
    theme_minimal()
  print(p1)
  
  # Admin-1 observed vs predicted, by birth year
  p2 <- ggplot(admin1_cv, aes(x = observed, y = predicted)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    geom_point(aes(size = n_children), alpha = 0.5) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    facet_wrap(~ birth_year) +
    labs(title = paste0(COUNTRY_NAMES[[iso3]], ": admin-1 observed vs predicted by birth year (", type_title, ")"),
         subtitle = paste0("r = ", round(admin1_metrics$correlation, 3), ", RMSE = ", round(admin1_metrics$rmse, 3)),
         x = "Direct admin-1 estimate (sum vaccinated / sum children)",
         y = "Modelled admin-1 estimate (n-weighted out-of-fold prediction)") +
    theme_minimal()
  print(p2)
  
  # Map of the folds (what was held out together)
  p3 <- ggplot(cluster_cv %>% distinct(cluster_id, .keep_all = TRUE),
               aes(x = LONGNUM, y = LATNUM, colour = factor(fold_label))) +
    geom_sf(data = st_transform(admin1, 4326), inherit.aes = FALSE, fill = NA, colour = "grey70") +
    geom_point(size = 0.8) +
    labs(title = paste0(COUNTRY_NAMES[[iso3]], ": fold assignment (", type_title, ")"),
         subtitle = if (cv_type == "temporal") "Colour = first birth year of each cluster; each fold hides one year" else NULL,
         colour = "Fold", x = NULL, y = NULL) +
    theme_minimal()
  print(p3)
  
  # RMSE by fold (by year for temporal), labelled with 95% PP coverage
  p4 <- ggplot(fold_metrics, aes(x = factor(fold_label), y = rmse)) +
    geom_col(fill = "#1D7874") +
    geom_text(aes(label = sprintf("%.2f", coverage_95_pp)), vjust = -0.4, size = 3) +
    labs(title = paste0(COUNTRY_NAMES[[iso3]], ": RMSE by fold (label = 95% PP coverage)"),
         x = if (cv_type == "temporal") "Held-out birth year" else "Fold", y = "RMSE") +
    theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(p4)
  
  dev.off()
  message("[16.0] ", iso3, "/", cv_type, ": outputs -> ", out_dir)
  
  invisible(list(cluster_metrics = cluster_metrics, admin1_metrics = admin1_metrics))
}

## ---- Run every country x CV type ---------------------------------------------------------
all_cluster <- list()
all_admin1  <- list()
for (iso in rev(COUNTRIES)) {
  for (cv_type in CV_TYPES) {
    res <- tryCatch(run_cv_for_country(iso, cv_type),
                    error = function(e) { warning("[16.0] ", iso, "/", cv_type, " FAILED: ", conditionMessage(e)); NULL })
    if (!is.null(res)) {
      all_cluster[[paste(iso, cv_type)]] <- res$cluster_metrics
      all_admin1[[paste(iso, cv_type)]]  <- res$admin1_metrics
    }
  }
}

# Cross-country summaries
summary_df     <- bind_rows(all_cluster)
summary_admin1 <- bind_rows(all_admin1)
write_csv(summary_df,     file.path(PATHS$cv_output_root, "cv_summary_all_countries.csv"))
write_csv(summary_admin1, file.path(PATHS$cv_output_root, "cv_summary_admin1_all_countries.csv"))

if (nrow(summary_df) > 0) {
  print(summary_df %>% select(country, cv_type, n_rows, bias, rmse, correlation, coverage_95_pp),
        n = Inf, digits = 3)
}
message("\n[16.0 done] Cross-country CV summaries (all CV types) -> ", PATHS$cv_output_root,
        "\nExpect random CV to look best, spatial-block worse, leave-one-year-out most relevant to the ",
        "no-survey years. Judge calibration on coverage_95_pp (target ~0.95).")