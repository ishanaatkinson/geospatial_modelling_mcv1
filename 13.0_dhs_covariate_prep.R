## =============================================================================
## 13.0_dhs_covariate_prep.R
##
## STAGE 2: standardise the already-extracted DHS cluster-level covariate CSVs
## into one long-format table, ready for the interpolation step in 14.0.
##
## Covariates (Utazi et al. Nigeria set plus additions):
##   dhs_wealth, dhs_education, dhs_sba, dhs_health_card, dhs_not_stunted,
##   dhs_media, dhs_anc, dhs_anc_skilled, dhs_pnc, dhs_literacy,
##   dhs_hh_slum, dhs_urban_slum (plus facility delivery, child sex and
##   healthcare barrier, see DHS_COLUMN_MAP)
##
## The CSVs are already extracted, so this only maps their column names onto a
## standard schema. Fill in DHS_COLUMN_MAP to match your files.
## Survey years are detected per country from the files (see detect_survey_files()).
## =============================================================================

#source("00_config_and_helpers.R", local=T)

## ---- 1. EDIT ME: column-name mapping ------------------------------------------
## Left = standard name used downstream, right = column name in your CSVs
## (case-insensitive). If a survey lacks a covariate, leave it NA in the CSV
## rather than removing the mapping, or the whole covariate is dropped for that file.
DHS_COLUMN_MAP <- c(
  cluster_id     = "cluster_id",
  LONGNUM            = "LONGNUM",
  LATNUM            = "LATNUM",
  birth_year     = "birth_year",         # the real temporal key
  interview_year = "survey_year",        # provenance only, not used for filtering/joining
  
  dhs_sba          = "sba_prop",           dhs_sba_n         = "sba_n",
  dhs_health_card  = "health_card_prop",   dhs_health_card_n = "health_card_n",
  # dhs_not_stunted  = "not_stunted_prop", dhs_not_stunted_n = "not_stunted_n",
  
  dhs_anc          = "anc_prop",                  dhs_anc_n          = "anc_n",
  dhs_anc_skilled  = "anc_skilled_provider_prop", dhs_anc_skilled_n  = "anc_skilled_provider_n",
  dhs_pnc          = "pnc_prop",                  dhs_pnc_n          = "pnc_n",
  dhs_literacy     = "literacy_prop",             dhs_literacy_n     = "literacy_n",
  dhs_hh_slum      = "hh_slum_prop",              dhs_hh_slum_n      = "hh_slum_n",
  dhs_urban_slum   = "urban_slum_prop",           dhs_urban_slum_n   = "urban_slum_n",
  
  dhs_facility_delivery   = "facility_delivery_prop",  dhs_facility_delivery_n  = "facility_delivery_n",
  dhs_child_sex           = "child_sex_prop",          dhs_child_sex_n          = "child_sex_n",
  dhs_healthcare_barrier  = "healthcare_barrier_prop", dhs_healthcare_barrier_n = "healthcare_barrier_n",
  dhs_wealth     = "wealth_prop",    dhs_wealth_n     = "wealth_n",
  dhs_education  = "education_prop", dhs_education_n = "education_n"
  
)

## Proportion columns only: "_n" columns are sample sizes and must not be rescaled
DHS_COVARIATE_NAMES <- setdiff(names(DHS_COLUMN_MAP),
                               c("cluster_id", "lon", "lat", "birth_year", "interview_year"))

DHS_COVARIATE_NAMES <- DHS_COVARIATE_NAMES[!grepl("_n$", DHS_COVARIATE_NAMES)]



## ---- 2. Detect survey files per country ----------------------------------------
## Looks for PATHS$dhs_extracted/<ISO3>/*.csv - one file per survey round, or one
## combined file per country with a birth_year column.
detect_survey_files <- function(iso3) {
  dir_path <- file.path(PATHS$dhs_extracted, iso3)
  if (!dir.exists(dir_path)) {
    warning("[13.0] no DHS-extract folder for ", iso3, " at ", dir_path)
    return(character(0))
  }
  list.files(dir_path, pattern = "\\.csv$", full.names = TRUE)
}

## Read one CSV and rename its columns to the standard schema using DHS_COLUMN_MAP
read_and_standardise_one_file <- function(path, iso3) {
  df_raw <- read_csv(path, show_col_types = FALSE)
  names(df_raw) <- tolower(trimws(names(df_raw)))
  map_lower <- setNames(tolower(DHS_COLUMN_MAP), names(DHS_COLUMN_MAP))
  
  missing_cols <- map_lower[!map_lower %in% names(df_raw)]
  if (length(missing_cols) > 0) {
    message("[13.0] ", basename(path), " (", iso3, "): missing mapped columns -> ",
            paste0(names(missing_cols), " (expected '", missing_cols, "')", collapse = ", "),
            " - these will be NA for this file. Fix DHS_COLUMN_MAP if this is unexpected.")
  }
  
  out <- tibble(.rows = nrow(df_raw))
  for (std_name in names(DHS_COLUMN_MAP)) {
    src_col <- map_lower[[std_name]]
    out[[std_name]] <- if (src_col %in% names(df_raw)) df_raw[[src_col]] else NA
  }
  out$country <- iso3
  out$source_file <- basename(path)
  
  ## If there is no birth_year column, fall back to a 4-digit year in the filename.
  ## Last resort: it gives a single year and defeats the multi-cohort extraction.
  if (all(is.na(out$birth_year))) {
    yr_from_name <- str_extract(basename(path), "(19|20)[0-9]{2}")
    if (!is.na(yr_from_name)) {
      warning("[13.0] ", basename(path), ": no birth_year column - falling back to a SINGLE year ",
              "parsed from the filename (", yr_from_name, "). Check 13.0b actually wrote a ",
              "birth_year column into this CSV.")
      out$birth_year <- as.integer(yr_from_name)
    } else {
      warning("[13.0] ", basename(path), ": could not determine birth_year from column or filename - dropping this file.")
      return(NULL)
    }
  }
  out$birth_year <- as.integer(out$birth_year)
  if ("interview_year" %in% names(out)) out$interview_year <- as.integer(out$interview_year)
  out
}

## ---- 3. Proportion scale check -----------------------------------------------
## Some extracts are 0-1 proportions, others 0-100 percentages. Convert to 0-1 so
## the logit transform in 14.0 doesn't break.
standardise_proportion_scale <- function(df) {
  for (v in DHS_COVARIATE_NAMES[!DHS_COVARIATE_NAMES %in% c("LONGNUM", "LATNUM")]) {
    vals <- df[[v]]
    if (all(is.na(vals))) next
    max_val <- max(vals, na.rm = TRUE)
    if (max_val > 1.0001 && max_val <= 100) {
      message("[13.0] '", v, "' looks like a 0-100 percentage (max = ", round(max_val, 1),
              ") - dividing by 100 to standardise to a 0-1 proportion.")
      df[[v]] <- df[[v]] / 100
    } else if (max_val > 100) {
      warning("[13.0] '", v, "' has values above 100 (max = ", round(max_val, 1),
              ") - this doesn't look like a proportion at all, check DHS_COLUMN_MAP maps ",
              "to the right source column.")
    }
  }
  df
}

## ---- 4. Run for every country --------------------------------------------------
all_files <- list()
for (iso in COUNTRIES) {
  files <- detect_survey_files(iso)
  if (length(files) == 0) next
  message("[13.0] ", iso, ": found ", length(files), " DHS-extract file(s): ",
          paste(basename(files), collapse = ", "))
  all_files[[iso]] <- files
}


# Read every file and stack into one table
dhs_long <- bind_rows(lapply(unlist(all_files, use.names = FALSE), function(f) {
  iso3 <- names(all_files)[map_lgl(all_files, ~ f %in% .x)]
  read_and_standardise_one_file(f, iso3)
}))




dhs_long <- standardise_proportion_scale(dhs_long)

## ---- 5. Coordinate check against GADM admin-0 boundaries ----------------------
## Catches swapped lon/lat or a wrong CRS before it corrupts the spatial model in 14.0
check_coords_in_country <- function(df) {
  bad_rows <- list()
  for (iso in unique(df$country)) {
    admin0 <- load_gadm(iso, 0)
    sub <- df[df$country == iso & !is.na(df$LONGNUM) & !is.na(df$LATNUM), ]
    if (nrow(sub) == 0) next
    pts <- st_as_sf(sub, coords = c("LONGNUM", "LATNUM"), crs = 4326)
    inside <- lengths(st_intersects(pts, st_transform(admin0, 4326))) > 0
    if (any(!inside)) {
      message("[13.0] ", iso, ": ", sum(!inside), " / ", nrow(sub),
              " cluster points fall OUTSIDE the country boundary - check for swapped lon/lat ",
              "or a coordinate-system mismatch before trusting this data in 14.0.")
    }
  }
}
check_coords_in_country(dhs_long)

## ---- 6. Report birth years and survey rounds found per country ---------------
birth_year_summary <- dhs_long %>%
  distinct(country, birth_year) %>%
  arrange(country, birth_year) %>%
  group_by(country) %>%
  summarise(birth_years = paste(birth_year, collapse = ", "), n_birth_years = n(), .groups = "drop")
print(birth_year_summary)
if ("interview_year" %in% names(dhs_long)) {
  interview_round_summary <- dhs_long %>%
    distinct(country, interview_year) %>%
    arrange(country, interview_year) %>%
    group_by(country) %>%
    summarise(dhs_rounds = paste(interview_year, collapse = ", "), n_rounds = n(), .groups = "drop")
  print(interview_round_summary)
}

## ---- 7. Save standardised output ----------------------------------------------
out_path_rds <- file.path(PATHS$dhs_extracted, "dhs_covariates_standardised.rds")
out_path_csv <- file.path(PATHS$dhs_extracted, "dhs_covariates_standardised.csv")
saveRDS(dhs_long, out_path_rds)
write_csv(dhs_long, out_path_csv)
message("\n[13.0 done] Standardised DHS covariate table written to:\n  ", out_path_rds,
        "\n  (", nrow(dhs_long), " cluster-survey rows across ", n_distinct(dhs_long$country),
        " countries). Check the messages/warnings above - especially any 'missing mapped ",
        "columns' or 'outside the country boundary' notices - before running 14.0.")