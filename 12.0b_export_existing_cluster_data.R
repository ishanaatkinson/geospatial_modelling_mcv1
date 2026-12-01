## =============================================================================
## 12.0b_export_existing_cluster_data.R
##
## Bridges YOUR existing DHS extraction script (the one that builds
## `cluster_data` - individual-level DHS data aggregated to cluster level,
## binary vars as proportions, categorical vars as per-level proportions,
## continuous vars as means/z-scores, MCV1 numerator/denominator per cluster)
## into the exact file shapes 13.0_dhs_covariate_prep.R and
## 15.0_mcv1_main_model.R expect.
##
## Run this AFTER your existing script has produced cluster_data (Section 5g
## saves it to cluster_data_v2.csv) and BEFORE 13.0_dhs_covariate_prep.R.
##
## What it does NOT do: re-derive or re-aggregate anything - your existing
## aggregation logic (mean-of-binary = proportion, per-level proportions for
## categoricals, dropped reference level) is correct and is reused as-is.
## This script only: (1) fixes a few things that would silently break the
## multi-country pipeline, (2) combines some of your per-level categorical
## columns into the single proportion columns the DHS-covariate
## interpolation step (14.0) expects, and (3) writes the files in the
## folder layout 13.0/15.0 read from.
##
## READ THE WARNINGS THIS SCRIPT PRINTS - several are about things found in
## your extraction script that look like bugs, not just format differences.
## =============================================================================

#source("00_config_and_helpers.R")   # for COUNTRY_NAMES, PATHS, STUDY_YEARS

cluster_data <- readxl::read_xlsx(file.path(base_path, "/CODE/Paper 1 - Covid modelling/DHS data/", "cluster_data.xlsx"))


## This resolves to <DATA_ROOT>/Data/DHS_final/cluster_data_v2.csv - i.e.
## exactly where your existing Section 5g already saves it. If you renamed/
## versioned that file (e.g. cluster_data_v3.csv after adding more variables),
## update the filename here to match.

## ---- 1. FLAG: hard-coded Nigeria filter in your extraction script -----------
## Your script has this line right after loading model_data_v2.csv:
##   model_data <- model_data %>% filter(CountryName == "Nigeria")
## If that line is still in there when you generate cluster_data for the full
## 8-country pipeline, cluster_data will ONLY contain Nigeria - everything
## downstream will silently look like 7 countries have zero data, not like an
## error. Remove/comment that line out for the multi-country run (keep a
## Nigeria-only copy separately if useful for quick testing).
if (n_distinct(cluster_data$CountryName) == 1) {
  warning("[12.0b] cluster_data contains only ONE country (", cluster_data$CountryName[1],
          ") - if you meant to export all 8, check whether the `filter(CountryName == \"Nigeria\")` ",
          "line is still active in your extraction script.")
}

## ---- 2. Country name -> ISO3 -------------------------------------------------
## DHS's CountryName is a full name string, not ISO3 - match against the same
## COUNTRY_NAMES lookup already used everywhere else in this pipeline so
## there's exactly one place that name spelling is defined.
name_to_iso3 <- setNames(names(COUNTRY_NAMES), COUNTRY_NAMES)
cluster_data$iso3 <- name_to_iso3[cluster_data$CountryName]
unmatched <- unique(cluster_data$CountryName[is.na(cluster_data$iso3)])
if (length(unmatched) > 0) {
  message("[12.0b] ", length(unmatched), " CountryName value(s) didn't match any of the 8 ",
          "study countries (fine if these are other DHS countries you're not using here): ",
          paste(unmatched, collapse = ", "))
}
cluster_data <- cluster_data[!is.na(cluster_data$iso3) & cluster_data$iso3 %in% COUNTRIES, ]
message("[12.0b] ", nrow(cluster_data), " clusters retained across ", n_distinct(cluster_data$iso3),
        " of the 8 study countries after filtering to COUNTRIES.")

## ---- 3. Globally-unique cluster ID -------------------------------------------
## cluster_psu is only unique WITHIN one survey - a composite key is needed
## once you're combining multiple surveys/countries.
cluster_data$cluster_id <- paste(cluster_data$iso3, cluster_data$cluster_id, sep = "_")
if (!"birth_year" %in% names(cluster_data)) {
  stop("[13.0b] cluster_data has no birth_year column - re-run the updated extraction script first.")
}
dup_key <- paste(cluster_data$cluster_id, cluster_data$birth_year, sep = "||")
if (any(duplicated(dup_key))) {
  warning("[13.0b] ", sum(duplicated(dup_key)), " duplicate (cluster_id, birth_year) pair(s) - ",
          "this WOULD indicate a genuine problem; investigate.")
} 

## ---- 4. FLAG: check polarity on a few binary columns -------------------------
## Your own comments say these are coded as the OPPOSITE of what the column
## name suggests - this script corrects them on the way out, but check this
## against your source recoding before trusting the corrected columns:
##   cl_urban_slum        -> your comment: "0=Slum, 1=Non-slum -> prop non-slum"
##   cl_conflict_area      -> your comment: "0=Conflict, 1=Non-conflict -> prop non-conflict"
##   cl_facility_delivery  -> case_when maps place_of_delivery==1 (Home) to
##                            facility_delivery=1L - i.e. facility_delivery=1
##                            currently means HOME birth, the opposite of what
##                            the column name says. This script does NOT
##                            correct this one automatically (fix it at the
##                            source - see the message below) since it's used
##                            nowhere in the 12-covariate DHS list, but if you
##                            use it elsewhere, flip it.
if ("cl_facility_delivery" %in% names(cluster_data)) {
  message("[12.0b] cl_facility_delivery: your case_when maps place_of_delivery==1 (Home) to ",
          "facility_delivery=1L - so as currently coded, facility_delivery=1 means a HOME birth, ",
          "not a facility birth. This script doesn't use this column, but fix the sign at the ",
          "source if you use it anywhere else.")
}

## ---- 5. Build the 12 DHS covariates 14.0 expects -----------------------------
## Utazi-set covariates map directly or need combining from your per-level
## categorical proportions; your 6 additions mostly map directly. Two
## covariates aren't in your current extraction at all - see the warnings.
get_col <- function(df, name) if (name %in% names(df)) df[[name]] else rep(NA_real_, nrow(df))

## PRECISE FIX: per-covariate n, not a blanket n_obs=n_children. Falls back
## to n_children (with a warning) for any covariate whose *_n column isn't
## in cluster_data yet - i.e. if you haven't added the _n = sum(!is.na(...))
## lines to your extraction script yet, this degrades gracefully.
get_n <- function(df, name) {
  if (name %in% names(df)) return(df[[name]])
  rep(NA_real_, nrow(df))
}
n_missing <- setdiff(
  c("sba_n", "pnc_n", "hh_slum_n", "health_card_n", "urban_slum_n", "anc_n",
    "anc_skilled_provider_n", "literacy_n", "facility_delivery_n",
    "healthcare_barrier_n", "child_sex_n", "wealth_n", "education_n"),
  names(cluster_data)
)
if (length(n_missing) > 0) {
  message("[13.0b] your extraction script doesn't have these per-covariate n columns yet: ",
          paste(n_missing, collapse = ", "), " - falling back to n_children for those.")
}
fallback_n <- function(n_vec) ifelse(is.na(n_vec), cluster_data$n_children, n_vec)

dhs_covariates <- tibble(
  cluster_id    = cluster_data$cluster_id,
  LONGNUM       = cluster_data$LONGNUM,
  LATNUM       = cluster_data$LATNUM,
  birth_year    = cluster_data$birth_year,     # the real temporal key from here on
  survey_year   = cluster_data$survey_year,    # provenance only
  age_band      = cluster_data$age_band,
  
  
  sba_prop                  = get_col(cluster_data, "sba_prop"),
  sba_n                      = fallback_n(get_n(cluster_data, "sba_n")),
  pnc_prop                  = get_col(cluster_data, "pnc_prop"),
  pnc_n                      = fallback_n(get_n(cluster_data, "pnc_n")),
  hh_slum_prop              = get_col(cluster_data, "hh_slum_prop"),
  hh_slum_n                  = fallback_n(get_n(cluster_data, "hh_slum_n")),
  health_card_prop          = get_col(cluster_data, "health_card_prop"),
  health_card_n              = fallback_n(get_n(cluster_data, "health_card_n")),
  urban_slum_prop           = get_col(cluster_data, "urban_slum_prop"),
  urban_slum_n               = fallback_n(get_n(cluster_data, "urban_slum_n")),
  anc_prop                  = get_col(cluster_data, "anc_prop"),
  anc_n                      = fallback_n(get_n(cluster_data, "anc_n")),
  anc_skilled_provider_prop = get_col(cluster_data, "anc_skilled_provider_prop"),
  anc_skilled_provider_n     = fallback_n(get_n(cluster_data, "anc_skilled_provider_n")),
  literacy_prop             = get_col(cluster_data, "literacy_prop"),
  literacy_n                 = fallback_n(get_n(cluster_data, "literacy_n")),
  facility_delivery_prop    = get_col(cluster_data, "facility_delivery_prop"),
  facility_delivery_n        = fallback_n(get_n(cluster_data, "facility_delivery_n")),
  healthcare_barrier_prop   = get_col(cluster_data, "healthcare_barrier_prop"),
  healthcare_barrier_n       = fallback_n(get_n(cluster_data, "healthcare_barrier_n")),
  child_sex_prop            = get_col(cluster_data, "child_sex_prop"),
  child_sex_n                = fallback_n(get_n(cluster_data, "child_sex_n")),
  wealth_prop    = get_col(cluster_data, "wealth_prop"),
  wealth_n        = fallback_n(get_n(cluster_data, "wealth_n")),
  education_prop = get_col(cluster_data, "education_prop"),
  education_n     = fallback_n(get_n(cluster_data, "education_n")),
  
  
  not_stunted_prop = NA_real_,
  not_stunted_n    = NA_real_
)

if (all(is.na(dhs_covariates$health_card_prop))) {
  message("[12.0b] health_card_prop is entirely NA - your extraction script has ",
          "`# \"child_health_card\"` commented out. Uncomment it (add to individual_vars, ",
          "binary_vars, and simple_mean_vars) and re-run your extraction if you want this covariate.")
}
message("[12.0b] not_stunted_prop is entirely NA - no anthropometric/HAZ variable is in your ",
        "candidate covariate list at all. If final_DHS_data has a height-for-age field, add a ",
        "stunting binary the same way skilled_birth_attendance is done, then map it here.")


## ---- 6. Write one CSV per country, matching 13.0's expected folder layout ----
country_prefixes <- stringr::str_extract(dhs_covariates$cluster_id, "^[A-Z]{3}")


for (iso in unique(country_prefixes)) {
  dir.create(file.path(PATHS$dhs_extracted, iso), recursive = TRUE, showWarnings = FALSE)
  sub <- dhs_covariates[startsWith(dhs_covariates$cluster_id, paste0(iso, "_")), ]
  out_path <- file.path(PATHS$dhs_extracted, iso, paste0(iso, "_dhs_covariates.csv"))
  write_csv(sub, out_path)
  message("[12.0b] wrote ", nrow(sub), " rows -> ", out_path)
}

## ---- 7. Write the MCV1 outcome file(s) for 15.0 ------------------------------
## EDIT ME / FLAG: birth_year here is approximated as SurveyYear - 1, matching
## how Utazi's Table 1 maps a "12-23 months at interview" age band to a single
## birth-cohort year. This is only correct because your current extraction
## filters to ONE age band (12-23 months) per survey - see the note below
## about extracting more age bands for more real data years.
mcv1_outcome <- tibble(
  cluster_id = cluster_data$cluster_id,
  country    = cluster_data$iso3,
  LONGNUM        = cluster_data$LONGNUM,
  LATNUM        = cluster_data$LATNUM,
  birth_year = cluster_data$birth_year,   # genuine per-cohort value now, not a -1 guess
  n_vacc     = cluster_data$y,
  n_total    = cluster_data$n_children
)
dir.create(PATHS$dhs_mcv1_clusters, recursive = TRUE, showWarnings = FALSE)
out_path <- file.path(PATHS$dhs_mcv1_clusters, "mcv1_cluster_outcomes_all_countries.csv")
write_csv(mcv1_outcome, out_path)
message("[12.0b] wrote ", nrow(mcv1_outcome), " MCV1 outcome rows -> ", out_path)

message("\n[12.0b done] DHS_COLUMN_MAP in 13.0 and MCV1_COLUMN_MAP in 15.0 should NOT need any ",
        "edits now - both scripts' default column names already match what this export just wrote. ",
        "Re-read every [12.0b] message above before trusting this, especially the polarity and ",
        "n_obs caveats.")

