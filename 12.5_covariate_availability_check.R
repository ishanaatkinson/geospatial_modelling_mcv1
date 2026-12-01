## =============================================================================
## 12.5_covariate_availability_check.R
##
## Checks, for every harmonised covariate x every country x every study year,
## whether that covariate actually has REAL data for that year (a genuine band
## in the harmonised raster stack) or would silently fall back to the nearest
## available year - exactly what 15.0's extract_covariates_at_clusters() does
## under the hood without reporting it anywhere.
##
## Run this AFTER 12.0 (and 14.0, if you want the DHS-interpolated covariates
## included) and BEFORE 15.0's covariate screening, to see which covariates are:
##   - "dynamic (full coverage)"      - a real band for every study year
##   - "partial (fallback for some)"  - real data for some years, fallback for
##                                      the rest
##   - "static (fallback every year)" - 1-2 real bands total, reused via
##                                      fallback for every study year
## and to catch any covariate that's completely missing for a given country
## (present for others, absent here) - easy to miss otherwise since 15.0 just
## silently proceeds without it.
##
## COVARIATE SCOPE (wider than 15.0's own candidate list, deliberately):
## this script checks every *.tif under Harmonised_1km_grid/<ISO3>/, excluding
## only *_sd.tif (uncertainty companions, not separate covariates). That
## INCLUDES the DHS-interpolated covariates from 14.0 (dhs_*.tif - e.g.
## dhs_urban_slum, dhs_wealth) alongside the externally-sourced "map" layers.
## 15.0 itself currently only screens the externally-sourced ones (DHS-derived
## covariates are deliberately excluded there per its own header comment) - so
## this script's covariate set is intentionally BROADER than 15.0's, specifically
## so you can see whether a DHS-interpolated covariate now has enough real
## temporal coverage to be worth adding into 15.0's candidate list. Every row
## below is tagged with `source` ("external_map" vs "dhs_interpolated") so the
## two groups stay distinguishable in every output.
##
## Outputs (under PATHS$model_output_root/Covariate_Availability/):
##   covariate_availability_long.csv            - country x covariate x year, long
##   covariate_availability_summary.csv         - country x covariate: temporal_type, % years real
##   covariate_availability_presence_matrix.csv - country x covariate: present at all (TRUE/FALSE)
##   covariate_availability.xlsx                - README + Summary + Presence_Matrix + one tab per country
##   covariate_availability_heatmap_<ISO3>.png  - covariate x year tile plot (faceted by source), one per country
## =============================================================================

#source("00_config_and_helpers.R")   # uncomment for a fresh R session
library(dplyr)
library(tidyr)
library(readr)
library(terra)
library(ggplot2)
library(openxlsx)

## ---- 1. File listing - broader than 15.0's list_available_covariates(): ------
## keeps dhs_*.tif (DHS-interpolated covariates from 14.0) that 15.0 itself
## excludes, so this script can report on them too. Still excludes *_sd.tif
## (uncertainty companions, not separate covariates).
list_available_covariates <- function(iso3) {
  files <- list.files(file.path(PATHS$harmonised_grid_root, iso3), pattern = "\\.tif$", full.names = TRUE)
  files <- files[!grepl("_sd\\.tif$", files)]
  setNames(files, tools::file_path_sans_ext(basename(files)))
}

## short_name -> "external_map" (12.0) or "dhs_interpolated" (14.0)
covariate_source <- function(short_name) {
  ifelse(grepl("^dhs_", short_name), "dhs_interpolated", "external_map")
}

## ---- 2. For one country: for every covariate stack, record which STUDY_YEARS
## have a REAL band vs. which would need the nearest-year fallback -------------
check_country_availability <- function(iso3) {
  covariate_files <- list_available_covariates(iso3)
  if (length(covariate_files) == 0) {
    warning("[12.5] ", iso3, ": no harmonised covariate files found under ",
            file.path(PATHS$harmonised_grid_root, iso3), " - has 12.0 been run for this country?")
    return(NULL)
  }
  
  rows <- list()
  for (short_name in names(covariate_files)) {
    stack <- tryCatch(terra::rast(covariate_files[[short_name]]), error = function(e) NULL)
    if (is.null(stack)) {
      warning("[12.5] ", iso3, "/", short_name, ": could not open raster - skipping.")
      next
    }
    available_years <- suppressWarnings(as.integer(names(stack)))
    if (all(is.na(available_years))) {
      warning("[12.5] ", iso3, "/", short_name, ": band names are not parseable as years (",
              paste(names(stack), collapse = ", "), ") - treating as a single static band at ",
              STUDY_YEARS[1], ".")
      available_years <- STUDY_YEARS[1]
    }
    
    for (yr in STUDY_YEARS) {
      is_real <- yr %in% available_years
      nearest_used <- if (is_real) yr else available_years[which.min(abs(available_years - yr))]
      rows[[length(rows) + 1]] <- tibble(
        country           = iso3,
        covariate         = short_name,
        source            = covariate_source(short_name),
        year              = yr,
        real_band_exists  = is_real,
        nearest_year_used = nearest_used,
        n_bands_in_file    = length(available_years)
      )
    }
  }
  bind_rows(rows)
}

## ---- 3. Run for every country -------------------------------------------------
all_rows <- list()
for (iso in COUNTRIES) {
  message("[12.5] checking covariate availability for ", iso, " (", COUNTRY_NAMES[[iso]], ")...")
  res <- tryCatch(check_country_availability(iso),
                  error = function(e) { warning("[12.5] ", iso, " FAILED: ", conditionMessage(e)); NULL })
  if (!is.null(res)) all_rows[[iso]] <- res
}
long_df <- bind_rows(all_rows)

if (nrow(long_df) == 0) {
  stop("[12.5] no covariate availability data produced for any country - check ",
       "PATHS$harmonised_grid_root and confirm 12.0 has actually been run.")
}

## ---- 4. Classify each country x covariate's temporal coverage ----------------
summary_df <- long_df %>%
  group_by(country, covariate, source) %>%
  summarise(
    n_years_total   = n(),
    n_years_real    = sum(real_band_exists),
    pct_years_real  = round(100 * n_years_real / n_years_total, 1),
    n_bands_in_file = first(n_bands_in_file),
    temporal_type = case_when(
      n_years_real == n_years_total ~ "dynamic (full coverage)",
      n_bands_in_file <= 2          ~ "static (fallback every year)",
      TRUE                          ~ "partial (fallback for some years)"
    ),
    .groups = "drop"
  ) %>%
  relocate(source, .after = covariate) %>%
  arrange(country, source, covariate)

n_external_covs <- length(unique(summary_df$covariate[summary_df$source == "external_map"]))
n_dhs_covs      <- length(unique(summary_df$covariate[summary_df$source == "dhs_interpolated"]))
message("[12.5] covariates found: ", n_external_covs, " external_map, ", n_dhs_covs,
        " dhs_interpolated (each counted once, across all countries).")

## ---- 5. Full country x covariate presence matrix (present at all, y/n) -------
## catches a covariate that's entirely MISSING for one country but present for
## others - 15.0 would just silently proceed without it, with no warning.
all_covariates <- sort(unique(long_df$covariate))
presence_matrix <- expand_grid(country = COUNTRIES, covariate = all_covariates) %>%
  left_join(summary_df %>% dplyr::select(country, covariate) %>% mutate(present = TRUE),
            by = c("country", "covariate")) %>%
  mutate(present = ifelse(is.na(present), FALSE, present))

missing_rows <- presence_matrix %>% filter(!present)
if (nrow(missing_rows) > 0) {
  summary_missing <- missing_rows %>%
    group_by(covariate) %>%
    summarise(missing_in = paste(country, collapse = ", "), .groups = "drop")
  message("[12.5] covariates completely missing for at least one country:")
  for (i in seq_len(nrow(summary_missing))) {
    message("  ", summary_missing$covariate[i], " - missing in: ", summary_missing$missing_in[i])
  }
} else {
  message("[12.5] every covariate found for at least one country is present for ALL countries.")
}

## ---- 6. Save CSVs --------------------------------------------------------
out_dir <- file.path(PATHS$model_output_root, "Covariate_Availability")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

write_csv(long_df,         file.path(out_dir, "covariate_availability_long.csv"))
write_csv(summary_df,      file.path(out_dir, "covariate_availability_summary.csv"))
write_csv(presence_matrix, file.path(out_dir, "covariate_availability_presence_matrix.csv"))

## ---- 6a. Excel workbook: README + Summary + Presence_Matrix + one tab/country -
wb <- createWorkbook()

addWorksheet(wb, "README")
writeData(wb, "README", tibble(
  Tab = c("README", "Summary", "Presence_Matrix", COUNTRIES),
  Contents = c(
    "This sheet.",
    "One row per country x covariate: how many study years have a REAL band vs. fallback, a temporal_type classification (dynamic / partial / static), and a source column (external_map = 12.0 harmonised layer; dhs_interpolated = 14.0 DHS-covariate interpolation).",
    "One row per country x covariate across every covariate seen anywhere: TRUE/FALSE for whether that covariate exists for that country at all (before even checking per-year coverage).",
    paste0(COUNTRY_NAMES[COUNTRIES], " (", COUNTRIES,
           "): covariate x year availability (sorted by source, then covariate) - TRUE means a real harmonised band exists for that year; FALSE means 15.0-style nearest-year fallback would be needed instead. Note 15.0 itself currently only screens the external_map rows - the dhs_interpolated rows are here so you can judge whether to bring any of them into 15.0's candidate list.")
  )
))

addWorksheet(wb, "Summary")
writeData(wb, "Summary", summary_df)

addWorksheet(wb, "Presence_Matrix")
presence_wide <- presence_matrix %>%
  pivot_wider(names_from = country, values_from = present)
writeData(wb, "Presence_Matrix", presence_wide)

for (iso in COUNTRIES) {
  df_c <- long_df %>%
    filter(country == iso) %>%
    dplyr::select(covariate, source, year, real_band_exists) %>%
    arrange(source, covariate) %>%
    pivot_wider(names_from = year, values_from = real_band_exists, names_sort = TRUE)
  if (nrow(df_c) == 0) next
  addWorksheet(wb, iso)
  writeData(wb, iso, df_c)
}

saveWorkbook(wb, file.path(out_dir, "covariate_availability.xlsx"), overwrite = TRUE)

## ---- 6b. Heatmap PNG per country: covariate x year tile plot -----------------
for (iso in COUNTRIES) {
  df_c <- long_df %>% filter(country == iso)
  if (nrow(df_c) == 0) next
  
  p <- ggplot(df_c, aes(x = factor(year), y = covariate, fill = real_band_exists)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    facet_grid(source ~ ., scales = "free_y", space = "free_y",
               labeller = as_labeller(c(external_map = "External map layers (12.0)",
                                        dhs_interpolated = "DHS-interpolated (14.0)"))) +
    scale_fill_manual(values = c(`TRUE` = "#2C7FB8", `FALSE` = "#F0F0F0"),
                      labels = c(`TRUE` = "Real data", `FALSE` = "Fallback (nearest year)"),
                      name = NULL) +
    labs(title = paste0(COUNTRY_NAMES[[iso]], " - covariate availability by year"),
         x = "Study year", y = NULL) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
          strip.text = element_text(face = "bold", size = 9),
          legend.position = "bottom")
  
  ggsave(file.path(out_dir, paste0("covariate_availability_heatmap_", iso, ".png")),
         p, width = 10, height = max(4, 0.35 * dplyr::n_distinct(df_c$covariate) + 1.5), dpi = 200)
}

message("\n[12.5 done] Covariate availability checked for ", length(unique(long_df$country)),
        " countries, ", length(all_covariates), " covariates, ", length(STUDY_YEARS), " study years.",
        "\nOutputs -> ", out_dir, ":",
        "\n  covariate_availability_long.csv             (country x covariate x year, long)",
        "\n  covariate_availability_summary.csv          (country x covariate: temporal_type, % years real)",
        "\n  covariate_availability_presence_matrix.csv  (country x covariate: present at all, TRUE/FALSE)",
        "\n  covariate_availability.xlsx                 (README + Summary + Presence_Matrix + one tab per country)",
        "\n  covariate_availability_heatmap_<ISO3>.png   (one heatmap per country)",
        "\nUse the Summary tab's temporal_type / pct_years_real, and the Presence_Matrix tab, to decide",
        "which covariates to keep, treat as effectively static, or drop before 15.0's screening step.")

