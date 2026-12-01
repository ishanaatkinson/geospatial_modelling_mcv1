## =============================================================================
## 18.0_covariate_availability_audit.R
##
## DIAGNOSTIC ONLY - does not fit any models, does not write any covariate
## data. For every country x covariate x year, reports:
##   - "is_real_year"      : does this covariate's harmonised stack actually
##                           have a band for this year, or would 15.0 fall
##                           back to the nearest available year for it?
##   - "prop_grid_available": fraction of grid cells in the raster that are
##                           non-NA for that year's band (gaps/holes in the
##                           covariate surface itself, e.g. wealth_raster's
##                           sparse point-based rasterisation).
##   - "prop_cluster_available": fraction of this country's actual MCV1
##                           survey clusters (birth_year filtered to
##                           STUDY_YEARS, same set 15.0 models) that land on
##                           a non-NA cell for that year's band. This is the
##                           number that actually drives 15.0's missingness
##                           screening step.
##
## Also reproduces 15.0's exact missingness calculation per country x
## covariate (matching birth_year to nearest available year, extracting at
## clusters, computing the NA fraction) so you can see precisely which
## covariates screen_covariates() would drop and why - this is the sheet to
## check for "why is wealth being dropped for missingness".
##
## Output: one Excel workbook with:
##   1. by_year_detail          - full grain: country x covariate x year
##   2. grid_availability_wide  - prop_grid_available, years as columns
##   3. cluster_availability_wide - prop_cluster_available, years as columns
##   4. overall_model_missingness - the exact number screen_covariates() sees,
##                                  per country x covariate, with a
##                                  would_be_dropped flag
## =============================================================================

#source("00_config_and_helpers.R")   # PATHS, COUNTRIES, STUDY_YEARS
library(terra)
library(dplyr)
library(tidyr)

if (!requireNamespace("openxlsx", quietly = TRUE)) {
  stop("Please run install.packages('openxlsx') once, then re-run this script.")
}
library(openxlsx)

## ---- Minimal, self-contained copies of the two 15.0 helpers we need ----------
## (copied rather than sourcing 15.0_mcv1_main_model.R, since that script's
## bottom section fits every country's model on source() - we don't want that
## running just to audit covariate availability)

MCV1_COLUMN_MAP <- c(
  cluster_id  = "cluster_id",
  country     = "country",
  LONGNUM         = "LONGNUM",
  LATNUM         = "LATNUM",
  birth_year  = "birth_year",
  n_vacc      = "n_vacc",
  n_total     = "n_total"
)

load_mcv1_outcome_data <- function() {
  files <- list.files(PATHS$dhs_mcv1_clusters, pattern = "\\.csv$", full.names = TRUE, recursive = TRUE)
  if (length(files) == 0) {
    stop("No MCV1 cluster outcome files found under ", PATHS$dhs_mcv1_clusters)
  }
  raw <- bind_rows(lapply(files, readr::read_csv, show_col_types = FALSE))
  names(raw) <- tolower(names(raw))
  map_lower <- setNames(tolower(MCV1_COLUMN_MAP), names(MCV1_COLUMN_MAP))
  out <- tibble::tibble(.rows = nrow(raw))
  for (std_name in names(MCV1_COLUMN_MAP)) {
    src <- map_lower[[std_name]]
    out[[std_name]] <- raw[[src]]
  }
  out$country <- toupper(out$country)
  out
}

list_available_covariates <- function(iso3) {
  files <- list.files(file.path(PATHS$harmonised_grid_root, iso3), pattern = "\\.tif$", full.names = TRUE)
  files <- files[!grepl("_sd\\.tif$", files)]
  setNames(files, tools::file_path_sans_ext(basename(files)))
}

MAX_MISSINGNESS <- 0.2   # must match 15.0

## ---- Part 1: country x covariate x year availability -------------------------

outcome_all <- load_mcv1_outcome_data()

by_year_rows <- list()
overall_rows <- list()

for (iso3 in COUNTRIES) {
  
  message("== ", iso3, " ==")
  
  cluster_df <- outcome_all[outcome_all$country == iso3, ]
  cluster_df <- cluster_df[cluster_df$birth_year %in% STUDY_YEARS, ]
  if (nrow(cluster_df) == 0) {
    warning(iso3, ": no in-range MCV1 clusters - skipping.")
    next
  }
  pts <- vect(cluster_df, geom = c("LONGNUM", "LATNUM"), crs = "EPSG:4326")
  
  covariate_files <- list_available_covariates(iso3)
  if (length(covariate_files) == 0) {
    warning(iso3, ": no harmonised covariate rasters found - skipping.")
    next
  }
  
  for (short_name in names(covariate_files)) {
    
    stack <- tryCatch(rast(covariate_files[[short_name]]), error = function(e) NULL)
    if (is.null(stack)) {
      warning(iso3, "/", short_name, ": could not open raster - skipping.")
      next
    }
    available_years <- as.integer(names(stack))
    
    ## --- per-year grid + cluster availability -------------------------------
    for (yr in STUDY_YEARS) {
      use_year <- if (yr %in% available_years) yr else available_years[which.min(abs(available_years - yr))]
      band <- stack[[as.character(use_year)]]
      
      n_cells_total  <- terra::ncell(band)
      n_cells_nonNA  <- as.numeric(terra::global(band, fun = "notNA")[1, 1])
      
      vals_at_clusters <- terra::extract(band, pts, ID = FALSE)[[1]]
      n_clust_total <- length(vals_at_clusters)
      n_clust_nonNA <- sum(!is.na(vals_at_clusters))
      
      by_year_rows[[length(by_year_rows) + 1]] <- tibble::tibble(
        country               = iso3,
        covariate             = short_name,
        year                  = yr,
        is_real_year          = yr %in% available_years,
        year_used             = use_year,
        n_grid_cells          = n_cells_total,
        n_grid_nonNA          = n_cells_nonNA,
        prop_grid_available   = n_cells_nonNA / n_cells_total,
        n_clusters            = n_clust_total,
        n_clusters_nonNA      = n_clust_nonNA,
        prop_cluster_available = n_clust_nonNA / n_clust_total
      )
    }
    
    ## --- overall missingness exactly as screen_covariates() sees it ---------
    ## (nearest-available-year matched per birth_year, one value per cluster row)
    vals <- rep(NA_real_, nrow(cluster_df))
    for (yr in sort(unique(cluster_df$birth_year))) {
      rows <- which(cluster_df$birth_year == yr)
      use_year <- if (yr %in% available_years) yr else available_years[which.min(abs(available_years - yr))]
      band <- stack[[as.character(use_year)]]
      vals[rows] <- terra::extract(band, pts[rows], ID = FALSE)[[1]]
    }
    prop_missing <- mean(is.na(vals))
    
    overall_rows[[length(overall_rows) + 1]] <- tibble::tibble(
      country          = iso3,
      covariate         = short_name,
      n_clusters        = length(vals),
      n_clusters_nonNA  = sum(!is.na(vals)),
      prop_missing      = prop_missing,
      would_be_dropped  = prop_missing > MAX_MISSINGNESS
    )
  }
}

by_year_detail <- bind_rows(by_year_rows)
overall_model_missingness <- bind_rows(overall_rows) %>% arrange(desc(prop_missing))

## ---- Part 2: wide summaries for at-a-glance viewing ---------------------------

grid_wide <- by_year_detail %>%
  select(country, covariate, year, prop_grid_available) %>%
  mutate(prop_grid_available = round(prop_grid_available, 3)) %>%
  pivot_wider(names_from = year, values_from = prop_grid_available) %>%
  arrange(country, covariate)

cluster_wide <- by_year_detail %>%
  select(country, covariate, year, prop_cluster_available) %>%
  mutate(prop_cluster_available = round(prop_cluster_available, 3)) %>%
  pivot_wider(names_from = year, values_from = prop_cluster_available) %>%
  arrange(country, covariate)

## ---- Console summary: which covariates look worst, on average ----------------

console_summary <- by_year_detail %>%
  group_by(covariate) %>%
  summarise(
    mean_prop_grid_available    = round(mean(prop_grid_available), 3),
    mean_prop_cluster_available = round(mean(prop_cluster_available), 3),
    n_countries                 = n_distinct(country),
    .groups = "drop"
  ) %>%
  arrange(mean_prop_cluster_available)

cat("\n==== Covariate availability summary (worst first) ====\n")
print(as.data.frame(console_summary), row.names = FALSE)

cat("\n==== Would be dropped for missingness (>", MAX_MISSINGNESS * 100, "%) ====\n", sep = "")
print(as.data.frame(overall_model_missingness %>% filter(would_be_dropped)), row.names = FALSE)

## ---- Write Excel workbook -----------------------------------------------------

out_path <- file.path(PATHS$model_output_root, "covariate_availability_audit.xlsx")

wb <- createWorkbook()
addWorksheet(wb, "by_year_detail")
writeData(wb, "by_year_detail", by_year_detail)
addWorksheet(wb, "grid_availability_wide")
writeData(wb, "grid_availability_wide", grid_wide)
addWorksheet(wb, "cluster_availability_wide")
writeData(wb, "cluster_availability_wide", cluster_wide)
addWorksheet(wb, "overall_model_missingness")
writeData(wb, "overall_model_missingness", overall_model_missingness)
addWorksheet(wb, "summary_by_covariate")
writeData(wb, "summary_by_covariate", console_summary)

saveWorkbook(wb, out_path, overwrite = TRUE)
message("\nSaved: ", out_path)