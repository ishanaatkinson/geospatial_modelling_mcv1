# ================================================================
# 11.0_model_data_preparation.R   (originally 8_preparing_model_data_spatiotemporal.R)
#
# Prepares the DHS data for the 1x1km Bayesian geostatistical MCV1 pipeline
# (scripts 12.0-15.0):
#   1. Builds the individual-level MCV1 dataset (children aged 12-59 months).
#   2. Aggregates to cluster level: MCV1 counts (y / n_children) plus the DHS
#      covariates that have no external gridded equivalent.
#
# survey_year comes from DHS v007 and is part of cluster_id / hh_id, because PSU
# numbers restart every survey round and would otherwise collide.
#
# Wealth, education, urban/rural, conflict and the "gc_" geospatial covariates
# are NOT taken from DHS here - they come from external gridded sources in 12.0.
#
# Output: cluster_data.xlsx (cluster_id / CountryName / LATNUM / LONGNUM /
# stratum_id / survey_year / birth_year / age_band / y / n_children / coverage
# + one *_prop and *_n column per covariate), picked up by 13.0b.
# ================================================================

library(dplyr)


# ================================================================
# 0. LOAD DATA
# ================================================================

# Pick the main MEASLES PROJECT directory for the machine in use
if (.Platform$OS.type == "windows") {
  
  # Windows laptop
  base_path <- file.path(
    "C:/Users/Ishana/OneDrive - University College London",
    "Documents/YEAR 1/PhD/MEASLES PROJECT"
  )
  
} else {
  
  # UCL Linux cluster
  base_path <- path.expand("~/MEASLES PROJECT")
  
}

# Load the final DHS dataset (list of surveys)
final_DHS_data <- readRDS(
  file.path(PROJECT_ROOT, "DHS data", "final_DHS_data.rds")
)

# Check that the dataset loaded
cat("DHS data loaded successfully from:", base_path, "\n")



output_folder <- file.path(base_path, "Output/Tables")
if (!dir.exists(output_folder)) dir.create(output_folder, recursive = TRUE)


# ================================================================
# 1. DEFINE VARIABLES NEEDED
# ================================================================
#
# Variable coding (used by the aggregation formulas in section 3):
#   skilled_birth_attendance   [B] 0=No(ref), 1=Yes
#   postnatal_care_newborn     [B] 0=No(ref), 1=Yes
#   media_exposure             [B] 0=No(ref), 1=Yes (any weekly)
#   hh_slum_dwelling           [B] 0=Non-slum(ref), 1=Slum
#   child_health_card          [B] 0=No(ref), 1=Yes
#   urban_slum                 [B] 0=Not slum(ref), 1=Slum
#   anc_visits_number          [F] 0=None(ref), 1=1-3, 2=4+          -> >=1 visit = levels 1,2
#   anc_provider                [F] 1=Skilled, 2=TBA, 3=Relative, 4=None(ref)  -> skilled = level 1
#   respondent_literacy         [F] 0=Cannot read(ref), 1=Parts, 2=Whole, 3=No card, 4=Blind -> literate = levels 1,2
#   place_of_delivery           [F] 1=Home(ref), 2=Government, 3=Private       -> facility = levels 2,3
#   healthcare_barriers         [B] 0=Had problem(ref), 1=No problem          -> higher = BETTER access
# ────────────────────────────────────────────────────────────────

dhs_source_vars <- c(
  "skilled_birth_attendance", "postnatal_care_newborn",
  "hh_slum_dwelling", "child_health_card", "urban_slum",
  "anc_visits_number", "anc_provider", "respondent_literacy",
  "place_of_delivery", "healthcare_barriers", "child_sex", "wealth_index_quintile", "respondent_edu_level"
)

cat("DHS covariates to be extracted (no external/gridded equivalent):\n")
cat(paste(" -", dhs_source_vars), sep = "\n")


# ================================================================
# 2. PREPARE INDIVIDUAL-LEVEL ANALYSIS DATASET
# ================================================================

cat("\n--- Preparing individual-level data ---\n")


## Keep only the columns used below, per survey, before binding. Country-specific
## raw variables are typed inconsistently across surveys and break bind_rows().
needed_cols <- c(
  "CountryName", "region", "urban_rural", "cluster_psu",
  "LATNUM", "LONGNUM", "v005", "v007", "SurveyYear", "v023",
  "v002", "hhid",
  "child_age_months", "child_vacc_measles",
  dhs_source_vars
)

## Raw passthrough columns are typed inconsistently across surveys, so force them
## to character before binding. LATNUM/LONGNUM stay numeric for the "!= 0" check.
raw_passthrough_cols <- c("CountryName", "v005", "v007", "SurveyYear",
                          "v023", "v002", "hhid")

# Subset each survey to the needed columns and stack them into one table
all_surveys <- purrr::map(final_DHS_data, function(df) {
  if (!is.data.frame(df)) return(NULL)
  sub <- df[, intersect(needed_cols, names(df)), drop = FALSE]
  for (col in intersect(raw_passthrough_cols, names(sub))) {
    sub[[col]] <- as.character(sub[[col]])
  }
  sub
}) %>%
  bind_rows(.id = "survey_idx")

data.table::fwrite(all_surveys, paste0(base_path, "/CODE/Paper 1 - Covid modelling/DHS data/all_surveys.csv"))



eligible <- data.table::fread(paste0(base_path, "/CODE/Paper 1 - Covid modelling/DHS data/all_surveys.csv"))


# Keep children aged 12-59 months with a measles record, valid GPS and a sampling weight
eligible <- eligible %>% filter(
  !is.na(child_age_months),
  child_age_months >= 12, child_age_months <= 59,   # DHS records vaccination up to 59 months, not just 12-23
  !is.na(child_vacc_measles),
  !is.na(cluster_psu),
  !is.na(LATNUM), LATNUM != 0,
  !is.na(LONGNUM), LONGNUM != 0,
  !is.na(v005)                      # drop children with no weight
  
) %>%
  mutate(
    mcv1 = as.integer(child_vacc_measles %in% c(1, 2, 3)),
    weight = v005 / 1e6,              # DHS sampling weight
    
    ## Survey year from DHS v007 (year of interview); 2-digit years are converted to 4-digit
    survey_year = {
      yr_v007 <- as.numeric(v007)
      yr_v007 <- ifelse(yr_v007 < 100, yr_v007 + 1900, yr_v007)
      if ("SurveyYear" %in% names(.)) {
        ifelse(!is.na(SurveyYear), as.numeric(SurveyYear), yr_v007)
      } else {
        yr_v007
      }
    },
    
    ## age_band: 1=12-23mo, 2=24-35, 3=36-47, 4=48-59 at interview.
    ## birth_year follows Utazi et al.'s SI table (e.g. 2003 survey, age_band 1 -> 2002)
    age_band   = floor(child_age_months / 12),
    birth_year = survey_year - age_band,
    
    stratum_id = ifelse("v023" %in% names(.) & !is.na(v023),
                        as.character(v023),
                        paste(CountryName, region, urban_rural, sep = "_")),
    
    hh_id = paste(CountryName, survey_year, cluster_psu,
                  ifelse("v002" %in% names(.), v002,
                         ifelse("hhid" %in% names(.), hhid, row_number())),
                  sep = "_"),
    
    ## cluster_id includes survey_year so PSU numbers don't collide across rounds
    cluster_id = paste(CountryName, survey_year, cluster_psu, sep = "_")
  )

## Check survey years per country before continuing
print(eligible %>% group_by(CountryName) %>%
        summarise(years = paste(sort(unique(survey_year)), collapse = ", "), .groups = "drop"))

writexl::write_xlsx(eligible, paste0(base_path, "/CODE/Paper 1 - Covid modelling/DHS data/model_data_v2.xlsx"))



#eligible <- vroom::vroom(paste0(base_path, "/CODE/Paper 1 - Covid modelling/DHS data/model_data_v2.xlsx"))



# Quick summary of the eligible sample
cat("Eligible children:", nrow(eligible), "\n")
cat("Countries:", n_distinct(eligible$CountryName), "\n")
cat("Clusters:", n_distinct(eligible$cluster_id), "\n")
cat("MCV1 coverage:", round(mean(eligible$mcv1) * 100, 1), "%\n")

missing_source_vars <- setdiff(dhs_source_vars, names(eligible))
if (length(missing_source_vars) > 0) {
  warning("These expected DHS source columns are NOT in final_DHS_data at all: ",
          paste(missing_source_vars, collapse = ", "),
          " - the corresponding cluster-level covariate(s) will be all-NA below.")
}


# ================================================================
# 3. AGGREGATE TO CLUSTER LEVEL
#    One row per cluster x birth year x age band, with the final
#    covariate proportions (formulas from the coding table above).
# ================================================================

cat("\n══════════════════════════════════════════════════════════\n")
cat("  AGGREGATING TO CLUSTER LEVEL (spatiotemporal DHS covariates)\n")
cat("══════════════════════════════════════════════════════════\n\n")

# Return a column as numeric, or all-NA if the survey data lacks it
get_var <- function(df, name) if (name %in% names(df)) as.numeric(df[[name]]) else rep(NA_real_, nrow(df))

prop_in <- function(x, set) { ok <- !is.na(x); if (!any(ok)) NA_real_ else mean(x[ok] %in% set) }


cluster_data <- eligible %>%
  mutate(
    .sba              = get_var(., "skilled_birth_attendance"),
    .pnc              = get_var(., "postnatal_care_newborn"),
    #.media            = get_var(., "media_exposure"),
    .hh_slum          = get_var(., "hh_slum_dwelling"),
    .health_card      = get_var(., "child_health_card"),
    .urban_slum       = get_var(., "urban_slum"),
    .anc_visits       = get_var(., "anc_visits_number"),
    .anc_provider     = get_var(., "anc_provider"),
    .literacy         = get_var(., "respondent_literacy"),
    .delivery         = get_var(., "place_of_delivery"),
    .barriers         = get_var(., "healthcare_barriers"),
    .child_sex         = get_var(., "child_sex"),
    .wealth_rich       = as.numeric(get_var(., "wealth_index_quintile") >= 1), # 1 = middle, 2 = richer/richest
    .edu_over_primary  = as.numeric(get_var(., "respondent_edu_level") > 1),
    
    
    
    
  ) %>%
  group_by(cluster_id, CountryName, LATNUM, LONGNUM, stratum_id, survey_year, birth_year, age_band) %>%
  summarise(
    y          = sum(mcv1, na.rm = TRUE),
    n_children = n(),
    n_eff        = sum(weight, na.rm = TRUE),
    coverage   = y / n_children,   # the model uses this unweighted coverage
    
    weighted_coverage     = weighted.mean(mcv1, weight, na.rm = TRUE),
    
    
    # TODO: decide why MCV1 uses weighted coverage but the covariates below are unweighted
    
    
    # Covariate proportions (*_prop) and the number of non-missing responses (*_n)
    sba_prop                  = mean(.sba == 1, na.rm = TRUE),
    sba_n                      = sum(!is.na(.sba)),
    pnc_prop                  = mean(.pnc == 1, na.rm = TRUE),
    pnc_n                      = sum(!is.na(.pnc)),
    #media_prop                = mean(.media == 1, na.rm = TRUE),
    hh_slum_prop              = mean(.hh_slum == 1, na.rm = TRUE),
    hh_slum_n                  = sum(!is.na(.hh_slum)),
    health_card_prop          = mean(.health_card == 1, na.rm = TRUE),
    health_card_n              = sum(!is.na(.health_card)),
    urban_slum_prop           = mean(.urban_slum == 1, na.rm = TRUE),
    urban_slum_n               = sum(!is.na(.urban_slum)),
    anc_prop               = prop_in(.anc_visits, c(1, 2)),
    anc_n                      = sum(!is.na(.anc_visits)),
    anc_skilled_provider_prop = mean(.anc_provider == 1, na.rm = TRUE),
    anc_skilled_provider_n     = sum(!is.na(.anc_provider)),
    literacy_prop          = prop_in(.literacy,   c(1, 2)),
    literacy_n                  = sum(!is.na(.literacy)),
    facility_delivery_prop = prop_in(.delivery,   c(2, 3)),    facility_delivery_n         = sum(!is.na(.delivery)),
    healthcare_barrier_prop    = mean(.barriers == 1, na.rm = TRUE),   # 1 = "no problem" = GOOD access
    healthcare_barrier_n        = sum(!is.na(.barriers)),
    child_sex_prop    = mean(.child_sex == 1, na.rm = TRUE),
    child_sex_n        = sum(!is.na(.child_sex)),
    wealth_prop        = mean(.wealth_rich == 1, na.rm = TRUE),
    wealth_n            = sum(!is.na(.wealth_rich)),
    education_prop     = mean(.edu_over_primary == 1, na.rm = TRUE),
    education_n         = sum(!is.na(.edu_over_primary)),
    
    .groups = "drop"
  )





writexl::write_xlsx(cluster_data, paste0(base_path, "/CODE/Paper 1 - Covid modelling/DHS data/cluster_data.xlsx"))

# Identifier / outcome columns; everything else is a covariate column
id_cols <- c("cluster_id", "CountryName", "LATNUM", "LONGNUM",
             "stratum_id", "survey_year", "birth_year", "age_band",
             "y", "n_children", "coverage")


dhs_covariate_cols <- setdiff(names(cluster_data), id_cols)

cat("\nDHS covariate columns in cluster_data:", length(dhs_covariate_cols), "\n")
cat(paste(" -", dhs_covariate_cols), sep = "\n")
cat("\nTotal clusters:", nrow(cluster_data), "\n")
cat("Countries:", n_distinct(cluster_data$CountryName), "\n")

## Missingness per covariate - review before handing off to 13.0b
print(
  cluster_data %>%
    summarise(across(all_of(dhs_covariate_cols), ~ mean(is.na(.x)))) %>%
    tidyr::pivot_longer(everything(), names_to = "covariate", values_to = "pct_missing") %>%
    arrange(desc(pct_missing))
)

cat("\n[done] cluster_data.xlsx written to Data/DHS_final/ - ", nrow(cluster_data),
    " clusters x ", length(dhs_covariate_cols), " DHS covariates + outcome (y/n_children).\n",
    "Next: update 13.0b_export_existing_cluster_data.R to drop the wealth_prop/education_prop\n",
    "lines (columns no longer produced here) and pass the rest straight through - column names\n",
    "already match what that script's dhs_covariates tibble expects.\n", sep = "")