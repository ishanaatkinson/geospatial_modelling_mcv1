## =============================================================================
## 14.6_dhs_surface_completeness_check.R
##
## For every country x DHS-interpolated covariate x study year x resolution
## (1km cluster-extraction surface, 5km prediction-grid surface), checks
## whether EVERY land cell actually has a non-NA value - not just "no band
## that's entirely NA", which can miss a surface that's mostly filled but has
## scattered holes.
##
## CORRECTNESS NOTE: the land mask is NEVER assumed to line up row-for-row
## with a separately-built raster (even one nominally built "the same way") -
## it is always resample()d (nearest-neighbour) onto the EXACT geometry of
## the raster being checked first. Two rasters built by slightly different
## aggregate()/resample() calls can end up a half-cell out of alignment even
## when ncell() matches, which silently corrupts a naive index-based mask
## check - this is what made the quick check in 14.0 falsely report some
## surfaces as "fully filled".
##
## Run this any time you want ground truth on whether 14.0's DHS surfaces
## (1km and/or 5km) are really complete, before trusting 14.0's own
## skip-logic or 17.0's predictions.
##
## Outputs (under PATHS$harmonised_grid_root/Dhs_Surface_Completeness/):
##   dhs_surface_completeness_long.csv     - country x covariate x resolution x year
##   dhs_surface_completeness_summary.csv  - country x covariate x resolution: fully_filled, total NA land cells
##   dhs_surface_completeness_heatmap_<ISO3>.png - covariate x year tile plot, faceted by resolution
## =============================================================================

#source("00_config_and_helpers.R")
library(dplyr)
library(tidyr)
library(readr)
library(terra)
library(ggplot2)

DHS_COVARIATE_NAMES <- c("dhs_sba", "dhs_anc", #"dhs_pnc", 
                         "dhs_literacy", "dhs_hh_slum",
                         "dhs_urban_slum", "dhs_child_sex", "dhs_wealth", "dhs_education")

## ---- robust land mask: ALWAYS aligned to the raster actually being checked --
aligned_land_mask <- function(r, iso3) {
  template <- get_template_grid(iso3)
  if (!terra::compareGeom(r, template, stopOnError = FALSE)) {
    template <- terra::resample(template, r, method = "near")
  }
  !is.na(terra::values(template)[, 1])
}

## ---- per country x covariate x resolution: NA counts, band by band ----------
check_one_surface <- function(iso3, short_name, path, resolution) {
  if (!file.exists(path)) return(NULL)
  r <- tryCatch(rast(path), error = function(e) NULL)
  if (is.null(r)) {
    warning("[14.6] ", iso3, "/", short_name, " (", resolution, "): could not open ", path)
    return(NULL)
  }
  land_mask <- aligned_land_mask(r, iso3)
  n_land <- sum(land_mask)
  
  available_years <- suppressWarnings(as.integer(names(r)))
  rows <- list()
  for (i in seq_len(terra::nlyr(r))) {
    yr <- available_years[i]
    vals_land <- terra::values(r[[i]])[land_mask]
    n_na <- sum(is.na(vals_land))
    rows[[length(rows) + 1]] <- tibble(
      country = iso3, covariate = short_name, resolution = resolution,
      year = yr, n_land_cells = n_land, n_na_land_cells = n_na,
      pct_na_land_cells = round(100 * n_na / n_land, 3),
      fully_filled_this_year = n_na == 0
    )
  }
  bind_rows(rows)
}

## ---- run for every country x covariate x both resolutions -------------------
all_rows <- list()
for (iso in COUNTRIES) {
  message("[14.6] checking DHS surface completeness for ", iso, " (", COUNTRY_NAMES[[iso]], ")...")
  for (cov in DHS_COVARIATE_NAMES) {
    short_name <- paste0("dhs_", sub("^dhs_", "", cov))
    path_1km <- file.path(PATHS$harmonised_grid_root, iso, paste0(short_name, ".tif"))
    path_5km <- file.path(PATHS$harmonised_grid_root, iso, paste0(short_name, "_5km.tif"))
    
    res_1km <- tryCatch(check_one_surface(iso, short_name, path_1km, "1km"),
                        error = function(e) { warning("[14.6] ", iso, "/", short_name, " (1km) FAILED: ", conditionMessage(e)); NULL })
    res_5km <- tryCatch(check_one_surface(iso, short_name, path_5km, "5km"),
                        error = function(e) { warning("[14.6] ", iso, "/", short_name, " (5km) FAILED: ", conditionMessage(e)); NULL })
    
    if (!is.null(res_1km)) all_rows[[length(all_rows) + 1]] <- res_1km
    if (!is.null(res_5km)) all_rows[[length(all_rows) + 1]] <- res_5km
  }
}
long_df <- bind_rows(all_rows)

if (nrow(long_df) == 0) {
  stop("[14.6] no DHS surfaces found anywhere under ", PATHS$harmonised_grid_root,
       " - has 14.0 been run?")
}

## ---- summarise to one row per country x covariate x resolution --------------
summary_df <- long_df %>%
  group_by(country, covariate, resolution) %>%
  summarise(
    n_years_checked      = n(),
    n_years_fully_filled  = sum(fully_filled_this_year),
    total_na_land_cells   = sum(n_na_land_cells),
    max_pct_na_in_a_year  = max(pct_na_land_cells),
    fully_filled          = all(fully_filled_this_year),
    .groups = "drop"
  ) %>%
  arrange(country, covariate, resolution)

n_not_filled <- sum(!summary_df$fully_filled)
if (n_not_filled > 0) {
  message("\n[14.6] ", n_not_filled, " country x covariate x resolution combination(s) are NOT fully filled:")
  print(summary_df %>% filter(!fully_filled) %>%
          select(country, covariate, resolution, total_na_land_cells, max_pct_na_in_a_year), n = Inf)
} else {
  message("\n[14.6] every country x covariate x resolution combination is fully filled - zero NA land cells anywhere.")
}

## ---- save CSVs ----------------------------------------------------------
out_dir <- file.path(PATHS$harmonised_grid_root, "Dhs_Surface_Completeness")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write_csv(long_df,    file.path(out_dir, "dhs_surface_completeness_long.csv"))
write_csv(summary_df, file.path(out_dir, "dhs_surface_completeness_summary.csv"))

## ---- heatmap per country: covariate x year, faceted by resolution -----------
for (iso in COUNTRIES) {
  df_c <- long_df %>% filter(country == iso)
  if (nrow(df_c) == 0) next
  
  p <- ggplot(df_c, aes(x = factor(year), y = covariate, fill = pct_na_land_cells)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    facet_grid(resolution ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient(low = "white", high = "firebrick", name = "% NA\nland cells") +
    labs(title = paste0(COUNTRY_NAMES[[iso]], " - DHS surface completeness by year"),
         x = "Study year", y = NULL) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
          strip.text = element_text(face = "bold", size = 9))
  
  ggsave(file.path(out_dir, paste0("dhs_surface_completeness_heatmap_", iso, ".png")),
         p, width = 10, height = max(4, 0.35 * dplyr::n_distinct(df_c$covariate) + 1.5), dpi = 200)
}

message("\n[14.6 done] Outputs -> ", out_dir, ":",
        "\n  dhs_surface_completeness_long.csv     (country x covariate x resolution x year, with NA counts)",
        "\n  dhs_surface_completeness_summary.csv  (country x covariate x resolution: fully_filled flag)",
        "\n  dhs_surface_completeness_heatmap_<ISO3>.png (visual: darker = more NA)",
        "\nUse the summary tab's fully_filled column as ground truth before trusting 14.0's own skip-logic.")