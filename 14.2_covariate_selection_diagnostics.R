## =============================================================================
## 14.5_covariate_selection_diagnostics.R  (rev 2)
##
## REV 2: 14.0's final merged dhs_<name>.tif / dhs_<name>_sd.tif never actually
## get written right now (it errors out during cleanup before/while reaching
## that step - see the tmp_dir bug in 14.0). All that exists on disk per DHS
## covariate is the per-year COARSE raster written DURING the interpolation
## loop:
##   Harmonised_1km_grid/<ISO3>/dhs_interp_yearly/<short_name>/<short_name>_<year>_mean_coarse.tif
## This version reads THOSE directly for DHS covariates - fine for point-
## extraction at cluster locations (needs only the nearest coarse cell, not
## a resampled 1km grid). External "map" covariates (12.0) are unaffected
## and still read from Harmonised_1km_grid/<ISO3>/<short_name>.tif as before.
##
## IMPORTANT: this lets you diagnose missingness/collinearity NOW, but the
## coarse rasters are NOT what 15.0 will use for real model fitting - 15.0's
## extract_covariates_at_clusters() only ever looks for the merged
## dhs_<name>.tif, which doesn't exist yet. Fix the tmp_dir bug in 14.0 and
## re-run it to actually produce those before running 15.0 with any DHS
## covariate selected - otherwise 15.0 will find nothing and error/skip.
## =============================================================================

#source("00_config_and_helpers.R")
library(car)
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)

## ---- 1. Load MCV1 cluster outcome data for every country --------------------
MCV1_COLUMN_MAP <- c(
  cluster_id  = "cluster_id", country = "country", LONGNUM = "LONGNUM",
  LATNUM = "LATNUM", birth_year = "birth_year", n_vacc = "n_vacc", n_total = "n_total"
)

load_mcv1_outcome_data <- function() {
  files <- list.files(PATHS$dhs_mcv1_clusters, pattern = "\\.csv$", full.names = TRUE, recursive = TRUE)
  if (length(files) == 0) stop("No MCV1 cluster outcome files found under ", PATHS$dhs_mcv1_clusters)
  raw <- bind_rows(lapply(files, read_csv, show_col_types = FALSE))
  names(raw) <- tolower(names(raw))
  map_lower <- setNames(tolower(MCV1_COLUMN_MAP), names(MCV1_COLUMN_MAP))
  out <- tibble(.rows = nrow(raw))
  for (std_name in names(MCV1_COLUMN_MAP)) {
    src <- map_lower[[std_name]]
    if (!src %in% names(raw)) stop("MCV1 outcome data missing column '", src, "'")
    out[[std_name]] <- raw[[src]]
  }
  out$country <- toupper(out$country)
  out
}

## ---- 2a. External "map" covariates (12.0) - unchanged -----------------------
list_external_covariates <- function(iso3) {
  files <- list.files(file.path(PATHS$harmonised_grid_root, iso3), pattern = "\\.tif$", full.names = TRUE)
  files <- files[!grepl("_sd\\.tif$", files)]
  files <- files[!grepl("^dhs_", tools::file_path_sans_ext(basename(files)))]
  setNames(files, tools::file_path_sans_ext(basename(files)))
}

extract_external_covariates_at_clusters <- function(iso3, cluster_df) {
  covariate_files <- list_external_covariates(iso3)
  if (length(covariate_files) == 0) return(cluster_df)
  pts <- terra::vect(cluster_df, geom = c("LONGNUM", "LATNUM"), crs = "EPSG:4326")
  for (short_name in names(covariate_files)) {
    stack <- terra::rast(covariate_files[[short_name]])
    available_years <- as.integer(names(stack))
    col_name <- cl_env_name(short_name)
    cluster_df[[col_name]] <- NA_real_
    for (yr in sort(unique(cluster_df$birth_year))) {
      rows <- which(cluster_df$birth_year == yr)
      if (length(rows) == 0) next
      use_year <- if (yr %in% available_years) yr else available_years[which.min(abs(available_years - yr))]
      band <- stack[[as.character(use_year)]]
      cluster_df[[col_name]][rows] <- terra::extract(band, pts[rows], ID = FALSE)[[1]]
    }
  }
  cluster_df
}

## ---- 2b. DHS-interpolated covariates - read the COARSE per-year files -------
list_dhs_interp_covariates <- function(iso3) {
  base_dir <- file.path(PATHS$harmonised_grid_root, iso3, "dhs_interp_yearly")
  if (!dir.exists(base_dir)) return(character(0))
  list.dirs(base_dir, full.names = FALSE, recursive = FALSE)
}

dhs_interp_year_files <- function(iso3, short_name) {
  dir_path <- file.path(PATHS$harmonised_grid_root, iso3, "dhs_interp_yearly", short_name)
  if (!dir.exists(dir_path)) return(character(0))
  pattern <- paste0("^", short_name, "_([0-9]{4})_mean_coarse\\.tif$")
  files <- list.files(dir_path, pattern = pattern, full.names = TRUE)
  if (length(files) == 0) return(character(0))
  years <- sub(pattern, "\\1", basename(files))
  setNames(files, years)
}

extract_dhs_covariates_at_clusters <- function(iso3, cluster_df) {
  short_names <- list_dhs_interp_covariates(iso3)
  if (length(short_names) == 0) {
    warning("[14.5] ", iso3, ": no dhs_interp_yearly/ folder at all - no DHS-interpolated covariates for this country.")
    return(cluster_df)
  }
  pts <- terra::vect(cluster_df, geom = c("LONGNUM", "LATNUM"), crs = "EPSG:4326")
  for (short_name in short_names) {
    year_files <- dhs_interp_year_files(iso3, short_name)
    col_name <- cl_env_name(short_name)
    cluster_df[[col_name]] <- NA_real_
    if (length(year_files) == 0) {
      warning("[14.5] ", iso3, "/", short_name, ": folder exists but has no *_mean_coarse.tif files - leaving NA for every row.")
      next
    }
    available_years <- as.integer(names(year_files))
    message("[14.5] ", iso3, "/", short_name, ": found ", length(year_files),
            " coarse year-file(s) (", paste(sort(available_years), collapse = ", "), ")")
    for (yr in sort(unique(cluster_df$birth_year))) {
      rows <- which(cluster_df$birth_year == yr)
      if (length(rows) == 0) next
      use_year <- if (as.character(yr) %in% names(year_files)) yr else available_years[which.min(abs(available_years - yr))]
      r <- terra::rast(year_files[[as.character(use_year)]])
      cluster_df[[col_name]][rows] <- terra::extract(r, pts[rows], ID = FALSE)[[1]]
    }
  }
  cluster_df
}

extract_all_covariates_at_clusters <- function(iso3, cluster_df) {
  cluster_df <- extract_external_covariates_at_clusters(iso3, cluster_df)
  cluster_df <- extract_dhs_covariates_at_clusters(iso3, cluster_df)
  cluster_df
}

## ---- 3. Build the pooled, all-country cluster x covariate table -------------
message("[14.5] Loading MCV1 outcome data for every country...")
outcome_all <- load_mcv1_outcome_data()

pooled_list <- list()
for (iso in COUNTRIES) {
  cluster_df <- outcome_all[outcome_all$country == iso, ]
  cluster_df <- cluster_df[cluster_df$birth_year %in% STUDY_YEARS, ]
  cluster_df <- cluster_df[!is.na(cluster_df$n_vacc) & !is.na(cluster_df$n_total) &
                             cluster_df$n_total > 0 & cluster_df$n_vacc <= cluster_df$n_total &
                             !is.na(cluster_df$LONGNUM) &
                             !(cluster_df$LONGNUM == 0 & cluster_df$LATNUM == 0), ]
  if (nrow(cluster_df) == 0) {
    warning("[14.5] ", iso, ": no usable cluster rows - skipping.")
    next
  }
  message("[14.5] ", iso, ": extracting covariates at ", nrow(cluster_df), " cluster-cohort rows...")
  cluster_df <- extract_all_covariates_at_clusters(iso, cluster_df)
  pooled_list[[iso]] <- cluster_df
}

pooled_df <- bind_rows(pooled_list)
candidate_cols <- grep("^cl_env_", names(pooled_df), value = TRUE)
message("[14.5] ", length(candidate_cols), " candidate covariates found across all countries: ",
        paste(candidate_cols, collapse = ", "))

## ---- 4. Missingness per covariate, per country ------------------------------
missingness_by_country <- pooled_df %>%
  group_by(country) %>%
  summarise(across(all_of(candidate_cols), ~ mean(is.na(.x)) * 100), .groups = "drop")

missingness_wide <- missingness_by_country %>%
  pivot_longer(-country, names_to = "covariate", values_to = "pct_missing") %>%
  pivot_wider(names_from = country, values_from = pct_missing)

missingness_wide <- missingness_wide %>%
  rowwise() %>%
  mutate(
    overall_pct_missing = mean(is.na(pooled_df[[covariate]])) * 100,
    worst_country_pct_missing = max(c_across(all_of(COUNTRIES)), na.rm = TRUE),
    worst_country = COUNTRIES[which.max(c_across(all_of(COUNTRIES)))]
  ) %>%
  ungroup() %>%
  arrange(desc(worst_country_pct_missing))

print(missingness_wide, n = Inf)
write_csv(missingness_wide, file.path(PATHS$model_output_root, "covariate_missingness_by_country.csv"))

## ---- 5. Pooled pairwise correlation matrix (collinearity, quick check) ------
cor_mat <- suppressWarnings(cor(pooled_df[, candidate_cols], use = "pairwise.complete.obs"))
write_csv(as.data.frame(cor_mat) %>% mutate(covariate = rownames(cor_mat)) %>% relocate(covariate),
          file.path(PATHS$model_output_root, "covariate_correlation_matrix.csv"))

high_cor_idx <- which(abs(cor_mat) > 0.7 & abs(cor_mat) < 1, arr.ind = TRUE)
high_cor_df <- tibble(
  covariate_1 = rownames(cor_mat)[high_cor_idx[, 1]],
  covariate_2 = colnames(cor_mat)[high_cor_idx[, 2]],
  correlation = cor_mat[high_cor_idx]
) %>% filter(covariate_1 < covariate_2) %>% arrange(desc(abs(correlation)))
message("[14.5] covariate pairs with |r| > 0.7 (pooled, pairwise-complete):")
print(high_cor_df, n = Inf)
write_csv(high_cor_df, file.path(PATHS$model_output_root, "covariate_high_correlation_pairs.csv"))

cor_long <- as.data.frame(cor_mat) %>%
  mutate(covariate_1 = rownames(cor_mat)) %>%
  pivot_longer(-covariate_1, names_to = "covariate_2", values_to = "correlation")

p_cor <- ggplot(cor_long, aes(covariate_1, covariate_2, fill = correlation)) +
  geom_tile() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1)) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7), axis.text.y = element_text(size = 7)) +
  labs(title = "Pooled covariate correlation matrix (all countries, all available data)", x = NULL, y = NULL)
ggsave(file.path(PATHS$model_output_root, "covariate_correlation_heatmap.png"), p_cor, width = 12, height = 11, dpi = 150)

## ---- 6. Pooled GVIF across candidate covariates with usable missingness ------
## Fitting all candidates jointly needs every one non-missing in the SAME row -
## several DHS covariates are ~100% missing in most countries (Section 4), so
## that intersection is empty, which is why lm.fit errored with "0 (non-NA)
## cases". Pre-filter to covariates that are at least plausible for a shared,
## all-country model before attempting a joint fit.
GVIF_MAX_WORST_COUNTRY_MISSING <- 15   # % - EDIT ME

gvif_candidate_cols <- missingness_wide %>%
  filter(worst_country_pct_missing <= GVIF_MAX_WORST_COUNTRY_MISSING) %>%
  pull(covariate)

excluded_from_gvif <- setdiff(candidate_cols, gvif_candidate_cols)
if (length(excluded_from_gvif) > 0) {
  message("[14.5] excluded from the joint GVIF check (worst-country missingness > ",
          GVIF_MAX_WORST_COUNTRY_MISSING, "%) - judge these on missingness alone, not GVIF: ",
          paste(excluded_from_gvif, collapse = ", "))
}

emp_logit <- logit((pooled_df$n_vacc + 0.5) / (pooled_df$n_total + 1))
gvif_data <- pooled_df[, gvif_candidate_cols]
gvif_data$emp_logit <- emp_logit
gvif_data <- gvif_data[complete.cases(gvif_data), ]
message("[14.5] GVIF check uses ", nrow(gvif_data), " / ", nrow(pooled_df),
        " rows with all ", length(gvif_candidate_cols), " low-missingness candidates non-missing simultaneously.")

if (nrow(gvif_data) < length(gvif_candidate_cols) + 10) {
  warning("[14.5] too few complete rows (", nrow(gvif_data), ") relative to the number of candidates (",
          length(gvif_candidate_cols), ") for a reliable joint GVIF - lower ",
          "GVIF_MAX_WORST_COUNTRY_MISSING or check covariate_missingness_by_country.csv for which ",
          "covariate is still forcing this down.")
}

f_full <- as.formula(paste("emp_logit ~", paste(gvif_candidate_cols, collapse = " + ")))
fit_full <- tryCatch(lm(f_full, data = gvif_data), error = function(e) {
  message("[14.5] joint GVIF fit failed even after the missingness pre-filter: ", conditionMessage(e))
  NULL
})

if (!is.null(fit_full)) {
  vifs <- car::vif(fit_full)
  vif_vals <- if (is.matrix(vifs)) vifs[, "GVIF^(1/(2*Df))"]^2 else vifs
  gvif_table <- tibble(covariate = names(vif_vals), gvif = vif_vals) %>% arrange(desc(gvif))
  print(gvif_table, n = Inf)
  write_csv(gvif_table, file.path(PATHS$model_output_root, "covariate_pooled_gvif.csv"))
} else {
  gvif_table <- tibble(covariate = character(0), gvif = numeric(0))
}



message("\n[14.5 done] Written to ", PATHS$model_output_root, ":",
        "\n  covariate_missingness_by_country.csv / covariate_correlation_* / covariate_pooled_gvif.csv",
        "\nREMINDER: DHS covariate values above came from the COARSE interim rasters, not a finished",
        "\n14.0 run. Fix the tmp_dir bug in 14.0 and re-run it before selecting any DHS covariate for 15.0.")