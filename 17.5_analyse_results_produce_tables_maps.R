library(terra)

pred_dir <- "C:/Users/Ishana/OneDrive - University College London/Documents/YEAR 1/PhD/MEASLES PROJECT/CODE/Paper 1 - Covid modelling/Model_outputs_MCV1_from_myriad/predictions/predictions_maps"

## Plot one country, one year. `what` picks the surface:
##   "mean" (coverage), "lower"/"upper" (95% bounds), "ci_width", "field_mean", "field_sd"
view_map <- function(iso, year, what = "mean", boundary = TRUE) {
  f <- file.path(pred_dir, iso, paste0("mcv1_", what, "_5km.tif"))
  if (!file.exists(f)) stop("No file: ", f)
  r <- rast(f)
  lyr <- if (as.character(year) %in% names(r)) as.character(year) else year - 2000 + 1   # fall back to band position
  
  if (what %in% c("mean", "lower", "upper")) {          # coverage, 0-1
    plot(r[[lyr]], range = c(0, 1), col = hcl.colors(50, "YlGnBu", rev = TRUE),
         main = paste0(iso, " MCV1 ", what, ", ", year))
  } else if (what == "field_mean") {                    # logit scale, centred on 0
    m <- max(abs(values(r[[lyr]])), na.rm = TRUE)
    plot(r[[lyr]], range = c(-m, m), col = hcl.colors(50, "RdBu"),
         main = paste0(iso, " spatial field (logit), ", year))
  } else {                                              # ci_width / field_sd
    plot(r[[lyr]], col = hcl.colors(50, "Reds", rev = TRUE),
         main = paste0(iso, " ", what, ", ", year))
  }
  if (boundary && exists("load_gadm")) {
    plot(sf::st_geometry(load_gadm(iso, 0)), add = TRUE, border = "grey30")
  }
  invisible(r[[lyr]])
}

## Examples
view_map("MOZ", 2021)                       # mean MCV1 coverage, Nigeria, 2021
#view_map("NGA", 2021, "ci_width")           # uncertainty for the same map
#view_map("ZMB", 2015, "lower")              # lower 95% bound

## Mean map and CI width side by side
view_both <- function(iso, year) {
  op <- par(mfrow = c(1, 2)); on.exit(par(op))
  view_map(iso, year, "mean"); view_map(iso, year, "ci_width")
}
view_both("MWI", 2019)

## A few years of one country in one panel
view_years <- function(iso, years = c(2000, 2010, 2019, 2021, 2025)) {
  r <- rast(file.path(pred_dir, iso, "mcv1_mean_5km.tif"))
  plot(r[[as.character(years)]], range = c(0, 1), col = hcl.colors(50, "YlGnBu", rev = TRUE))
}
view_years("MWI")



library(dplyr); library(tidyr); library(purrr); library(readr); library(stringr)

base <- "C:/Users/Ishana/OneDrive - University College London/Documents/YEAR 1/PhD/MEASLES PROJECT/CODE/Paper 1 - Covid modelling/Model_outputs_MCV1_from_myriad"
countries <- c("AGO","MLI","MOZ","MWI","NGA","SEN","TZA","ZMB")
out_dir <- file.path(base, "summary_tables"); dir.create(out_dir, showWarnings = FALSE)

## optional: set the order/labels of models here (NULL = order found in the files)
model_order <- NULL #c("glm","spatiotemporal_only","full")

find_files <- function(iso, pattern)
  list.files(file.path(base, iso), pattern = pattern, recursive = TRUE,
             full.names = TRUE, ignore.case = TRUE)

## ---------- writer: two header rows (top = model, sub = metric/country), CSV + XLSX ----------
## ---------- writer: two header rows (top = model, sub = metric/country), Excel only ----------
if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")

write_two_level <- function(tab, stem, rowlab) {
  tab <- mutate(tab, across(everything(), as.character))
  nm   <- names(tab)[-1]
  top  <- sub("\\|.*", "", nm);  sub_ <- sub(".*\\|", "", nm)
  m <- rbind(c("", top), c(rowlab, sub_), as.matrix(tab))
  
  wb <- openxlsx::createWorkbook(); openxlsx::addWorksheet(wb, "table")
  openxlsx::writeData(wb, "table", m, colNames = FALSE)
  
  # merge the model header across its sub-columns
  r <- rle(top); end <- cumsum(r$lengths) + 1; start <- end - r$lengths + 1
  for (i in seq_along(end)) if (end[i] > start[i])
    openxlsx::mergeCells(wb, "table", cols = start[i]:end[i], rows = 1)
  
  openxlsx::addStyle(wb, "table",
                     openxlsx::createStyle(textDecoration = "bold", halign = "center", border = "bottom"),
                     rows = 1:2, cols = 1:ncol(m), gridExpand = TRUE)
  openxlsx::setColWidths(wb, "table", cols = 1:ncol(m), widths = "auto")
  openxlsx::freezePane(wb, "table", firstActiveRow = 3, firstActiveCol = 2)
  openxlsx::saveWorkbook(wb, paste0(stem, ".xlsx"), overwrite = TRUE)
  message("Wrote ", stem, ".xlsx")
}

pick <- function(d, cands) { x <- intersect(cands, names(d)); if (length(x)) x[1] else NA_character_ }

## =====================================================================================
## TABLE 1: model fit - one row per country; columns = model x fit measure
## =====================================================================================
fit_all <- map_dfr(countries, function(iso) {
  f <- find_files(iso, "comparison.*\\.csv$")
  if (!length(f)) { message("No model-comparison file for ", iso); return(NULL) }
  message(iso, ": ", basename(f[1]))
  d <- read_csv(f[1], show_col_types = FALSE); names(d) <- tolower(names(d))
  mc <- pick(d, c("model","model_name","model_label","model_type","name"))
  if (is.na(mc)) stop(iso, ": no model column in ", basename(f[1]), "; columns are: ", paste(names(d), collapse = ", "))
  d |> rename(model = all_of(mc)) |> mutate(country = iso, .before = 1)
})

fit_measures <- fit_all |> select(where(is.numeric)) |> names()
# drop non-fit numeric columns if present (edit as needed)
fit_measures <- setdiff(fit_measures, c("n","n_obs","n_clusters","n_rows","model_no","model_id"))
message("Fit measures used: ", paste(fit_measures, collapse = ", "))

mods <- if (is.null(model_order)) unique(fit_all$model) else model_order
fit_wide <- fit_all |>
  select(country, model, all_of(fit_measures)) |>
  mutate(across(all_of(fit_measures), ~ round(.x, 3))) |>
  pivot_longer(all_of(fit_measures), names_to = "measure", values_to = "val") |>
  mutate(col = paste(model, measure, sep = "|"), val = as.character(val)) |>
  select(country, col, val) |>
  pivot_wider(names_from = col, values_from = val)
col_order <- as.vector(t(outer(mods, fit_measures, paste, sep = "|")))
fit_wide <- fit_wide |> select(country, any_of(col_order)) |> arrange(country)
write_two_level(fit_wide, file.path(out_dir, "Table1_model_fit"), "Country")

## =====================================================================================
## TABLE 2: odds ratios - rows = covariates; columns = model (OR result) x country
## =====================================================================================
cov_labels <- c(
  ## -- external / gridded covariates (12.0) --
  wet_days                = "Number of wet days",
  mean_temp               = "Mean temperature (\u00B0C)",
  travel_time_city        = "Travel time to nearest city (minutes)",
  travel_time_health_walk = "Travel time to nearest health facility, on foot (minutes)",
  travel_time_health_mot  = "Travel time to nearest health facility, by motor vehicle (minutes)",
  prop_rural_degurba      = "Rural-urban classification (proportion rural, degree of urbanisation)",
  conflict_adm2           = "Conflict events (ACLED, admin-2)",
  dist_national_border    = "Distance to national border (km)",
  dist_admin1_border      = "Distance to admin-1 border (km)",
  water_access            = "Access to improved water (%)",
  sanitation_access       = "Access to improved sanitation (%)",
  
  ## -- DHS cluster proportions, interpolated to a surface (14.0) --
  dhs_sba                 = "Skilled birth attendance (% of births attended by a skilled provider)",
  dhs_anc                 = "Antenatal care (% of mothers with at least 1 ANC visit)",
  dhs_literacy            = "Maternal literacy (% able to read part or all of a sentence)",
  dhs_hh_slum             = "Slum dwelling (% of households in a slum)",
  dhs_urban_slum          = "Urban slum residence (% living in an urban slum)",
  dhs_wealth              = "Household wealth (% in the middle, richer or richest quintiles)",
  dhs_education           = "Maternal education (% educated above primary level)"
)
## optional: friendlier model names for the column headers (names = what is in the files)
model_labels <- NULL     # e.g. c(bivariate_glm = "Bivariate GLM", glm = "Multivariable GLM")

or_pat <- "(odds|_or[_.]|fixed|coef|bivariate|glm|spatio|full).*\\.csv$"

or_files <- map(countries, ~ find_files(.x, or_pat)) |> set_names(countries) |>
  map(~ .x[!str_detect(basename(.x), "(?i)comparison|^cv_|predict|summary|fold|metrics|nonlinear|test|resid|diagnos|moran|variogram|correl|vif")])

message("\nOR/coefficient files found:")
iwalk(or_files, ~ message("  ", .y, ": ", if (length(.x)) paste(basename(.x), collapse = " | ") else "NONE"))

read_or <- function(f, iso) {
  d <- read_csv(f, show_col_types = FALSE); names(d) <- tolower(names(d))
  tc <- pick(d, c("covariate","term","variable","parameter","predictor","name","rowname","x1","...1"))
  if (is.na(tc)) tc <- names(d)[1]
  mc <- pick(d, c("model","model_name","model_label","model_type"))
  d$model <- if (!is.na(mc)) d[[mc]] else
    str_replace_all(tools::file_path_sans_ext(basename(f)), "(?i)odds_?ratios?_?|_or$|^or_|^mcv1_|_?[A-Z]{3}$", "")
  d$covariate <- d[[tc]]
  oc <- pick(d, c("or","crude_or","odds_ratio","odds.ratio","exp_mean","exp_est","exp(coef)"))
  if (!is.na(oc)) {
    lo <- pick(d, c("or_lower","lower","lo","ci_lower","ci_low","or_lo","lower_ci","x0.025quant","0.025quant","or_l"))
    hi <- pick(d, c("or_upper","upper","hi","ci_upper","ci_high","or_hi","upper_ci","x0.975quant","0.975quant","or_u"))
    if (is.na(lo) | is.na(hi)) stop(basename(f), ": cannot find CI columns; columns are: ", paste(names(d), collapse = ", "))
    out <- tibble(model = d$model, covariate = d$covariate, OR = d[[oc]], lo = d[[lo]], hi = d[[hi]])
  } else {   # raw INLA fixed effects on the log scale -> exponentiate
    m <- pick(d, c("mean","estimate","coef","beta"))
    lo <- pick(d, c("0.025quant","x0.025quant","lower","ci_lower"))
    hi <- pick(d, c("0.975quant","x0.975quant","upper","ci_upper"))
    if (any(is.na(c(m, lo, hi)))) stop(basename(f), ": no OR or mean/quantile columns; columns are: ", paste(names(d), collapse = ", "))
    out <- tibble(model = d$model, covariate = d$covariate, OR = exp(d[[m]]), lo = exp(d[[lo]]), hi = exp(d[[hi]]))
  }
  mutate(out, country = iso)
}

or_all <- imap_dfr(or_files, function(fs, iso) map_dfr(fs, read_or, iso = iso)) |>
  mutate(covariate = str_remove(covariate, "^cl_env_")) |>
  filter(covariate %in% names(cov_labels)) |>
  mutate(covariate = factor(unname(cov_labels[covariate]), levels = unname(cov_labels)),
         model = if (is.null(model_labels)) model else recode(model, !!!model_labels),
         cell = sprintf("%.2f (%.2f\u2013%.2f)%s", OR, lo, hi, ifelse(lo > 1 | hi < 1, "*", "")))

print(table(or_all$model, or_all$country))   # check: each model should have 13 rows per country

omods <- if (is.null(model_order)) {
  m <- unique(or_all$model); c(m[str_detect(m, "(?i)bivariate")], m[!str_detect(m, "(?i)bivariate")])
} else model_order
or_wide <- or_all |>
  mutate(col = paste(model, country, sep = "|")) |>
  select(covariate, col, cell) |>
  distinct(covariate, col, .keep_all = TRUE) |>
  pivot_wider(names_from = col, values_from = cell, values_fill = "\u2013") |>
  arrange(covariate) |> mutate(covariate = as.character(covariate))
col_order <- as.vector(t(outer(omods, countries, paste, sep = "|")))
or_wide <- or_wide |> select(covariate, any_of(col_order))
write_two_level(or_wide, file.path(out_dir, "Table2_odds_ratios"), "Covariate")

message("\nDone. Tables are in: ", out_dir)



library(dplyr); library(tidyr); library(purrr); library(readr); library(stringr)

base <- "C:/Users/Ishana/OneDrive - University College London/Documents/YEAR 1/PhD/MEASLES PROJECT/CODE/Paper 1 - Covid modelling/Model_outputs_MCV1_from_myriad"
countries <- c("AGO","MLI","MOZ","MWI","NGA","SEN","TZA","ZMB")
cv_types  <- c("random","spatial","temporal")
cv_labels <- c(random   = "Random (cluster) CV",
               spatial  = "Spatial-block CV",
               temporal = "Temporal (leave-one-year-out) CV")
cv_dir  <- file.path(base, "cross_validation")
out_dir <- file.path(base, "summary_tables"); dir.create(out_dir, showWarnings = FALSE)
if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")

## ---------- writer: two header rows (top = CV type, sub = metric), Excel only ----------
write_two_level <- function(tab, stem, rowlab) {
  tab <- mutate(tab, across(everything(), ~ replace_na(as.character(.x), "\u2013")))
  nm   <- names(tab)[-1]
  top  <- sub("\\|.*", "", nm);  sub_ <- sub(".*\\|", "", nm)
  m <- rbind(c("", top), c(rowlab, sub_), as.matrix(tab))
  wb <- openxlsx::createWorkbook(); openxlsx::addWorksheet(wb, "table")
  openxlsx::writeData(wb, "table", m, colNames = FALSE)
  r <- rle(top); end <- cumsum(r$lengths) + 1; start <- end - r$lengths + 1
  for (i in seq_along(end)) if (end[i] > start[i])
    openxlsx::mergeCells(wb, "table", cols = start[i]:end[i], rows = 1)
  openxlsx::addStyle(wb, "table",
                     openxlsx::createStyle(textDecoration = "bold", halign = "center", border = "bottom"),
                     rows = 1:2, cols = 1:ncol(m), gridExpand = TRUE)
  openxlsx::setColWidths(wb, "table", cols = 1:ncol(m), widths = "auto")
  openxlsx::freezePane(wb, "table", firstActiveRow = 3, firstActiveCol = 2)
  openxlsx::saveWorkbook(wb, paste0(stem, ".xlsx"), overwrite = TRUE)
  message("Wrote ", stem, ".xlsx")
}

## ---------- read one metrics file for every country x CV type ----------
read_cv <- function(file_name) {
  expand_grid(country = countries, cv_type = cv_types) |>
    pmap_dfr(function(country, cv_type) {
      f <- file.path(cv_dir, country, cv_type, file_name)
      if (!file.exists(f)) { message("  missing: ", country, "/", cv_type, "/", file_name); return(NULL) }
      d <- read_csv(f, show_col_types = FALSE); names(d) <- tolower(names(d))
      d <- d |> mutate(across(any_of(c("fold", "fold_label", "fold_id", "fold_no")), as.character))
      mutate(d, country = country, cv_type = cv_type, .before = 1)
    })
}

## ---------- wide table: country rows x (CV type | metric) columns ----------
make_cv_table <- function(df, stem, measures) {
  message("Measures in ", basename(stem), ": ", paste(measures, collapse = ", "))
  wide <- df |>
    select(country, cv_type, all_of(measures)) |>
    mutate(across(where(is.numeric), ~ round(.x, 3))) |>
    pivot_longer(all_of(measures), names_to = "measure", values_to = "val",
                 values_transform = as.character) |>
    mutate(col = paste(cv_labels[cv_type], measure, sep = "|")) |>
    select(country, col, val) |>
    pivot_wider(names_from = col, values_from = val)
  col_order <- as.vector(t(outer(cv_labels[cv_types], measures, paste, sep = "|")))
  wide <- wide |> select(country, any_of(col_order)) |>
    mutate(country = factor(country, levels = countries)) |> arrange(country) |>
    mutate(country = as.character(country))
  write_two_level(wide, stem, "Country")
  invisible(wide)
}

## =====================================================================================
## TABLE 3: cluster-level CV metrics (bias, RMSE, correlation, coverage ...)
## =====================================================================================
message("\nCluster-level metrics:")
cl <- read_cv("cv_cluster_level_metrics.csv")
cl_measures <- cl |> select(where(is.numeric)) |> names() |> setdiff(c("fold","fold_id","fold_no"))
make_cv_table(cl, file.path(out_dir, "Table3_cv_cluster_level"), cl_measures)

## =====================================================================================
## TABLE 4: admin-1-level CV metrics
## =====================================================================================
message("\nAdmin-1-level metrics:")
a1 <- read_cv("cv_admin1_level_metrics.csv")
a1_measures <- a1 |> select(where(is.numeric)) |> names() |> setdiff(c("fold","fold_id","fold_no"))
make_cv_table(a1, file.path(out_dir, "Table4_cv_admin1_level"), a1_measures)

## =====================================================================================
## TABLE 5: variability across folds - mean (min-max) of each fold-level metric
## =====================================================================================
message("\nFold-level metrics:")
fo <- read_cv("cv_fold_level_metrics.csv")
fo_measures <- fo |> select(where(is.numeric)) |> names() |> setdiff(c("fold","fold_id","fold_no"))
fo_sum <- fo |>
  group_by(country, cv_type) |>
  summarise(n_folds = n(),
            across(all_of(fo_measures),
                   ~ sprintf("%.3f (%.3f\u2013%.3f)", mean(.x, na.rm = TRUE), min(.x, na.rm = TRUE), max(.x, na.rm = TRUE))),
            .groups = "drop")
make_cv_table(fo_sum, file.path(out_dir, "Table5_cv_fold_variability"), c("n_folds", fo_measures))

message("\nDone. CV tables are in: ", out_dir)


## =====================================================================================
## COVERAGE MAPS: 2000, 2005, 2010, 2015, 2020, 2025 side by side, one figure per country
## =====================================================================================
for (p in c("ggplot2", "ggpubr", "sf", "scales")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(ggplot2); library(ggpubr); library(terra)

map_years <- c(2000, 2005, 2010, 2015, 2020, 2025)
country_names <- c(AGO = "Angola", MLI = "Mali", MOZ = "Mozambique", MWI = "Malawi",
                   NGA = "Nigeria", SEN = "Senegal", TZA = "Tanzania", ZMB = "Zambia")
map_dir <- file.path(out_dir, "coverage_maps"); dir.create(map_dir, showWarnings = FALSE)

coverage_panel <- function(r, year, bnd = NULL) {
  lyr <- if (as.character(year) %in% names(r)) as.character(year) else year - 2000 + 1
  df <- as.data.frame(r[[lyr]], xy = TRUE, na.rm = TRUE)
  names(df)[3] <- "coverage"
  p <- ggplot(df, aes(x, y, fill = coverage)) +
    geom_raster() +
    scale_fill_gradientn(colours = hcl.colors(50, "YlGnBu", rev = TRUE), limits = c(0, 1),
                         labels = scales::percent, name = "MCV1 coverage") +
    labs(title = year) +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
          legend.key.width = unit(2, "cm"))
  if (!is.null(bnd)) p <- p + geom_sf(data = bnd, inherit.aes = FALSE, fill = NA,
                                      colour = "grey30", linewidth = 0.2)
  p + coord_sf(expand = FALSE)
}

for (iso in countries) {
  f <- file.path(pred_dir, iso, "mcv1_mean_5km.tif")
  if (!file.exists(f)) { message("No mean map for ", iso, " - skipped"); next }
  r <- rast(f)
  bnd <- if (exists("load_gadm")) tryCatch(sf::st_geometry(load_gadm(iso, 0)), error = function(e) NULL) else NULL
  
  panels <- lapply(map_years, function(y) coverage_panel(r, y, bnd))
  fig <- ggpubr::ggarrange(plotlist = panels, nrow = 1, ncol = length(map_years),
                           common.legend = TRUE, legend = "bottom")
  fig <- ggpubr::annotate_figure(
    fig, top = ggpubr::text_grob(paste0(country_names[[iso]], ": estimated MCV1 coverage"),
                                 face = "bold", size = 18))
  
  out_file <- file.path(map_dir, paste0(iso, "_mcv1_coverage_", paste(map_years, collapse = "_"), ".png"))
  ggsave(out_file, fig, width = 26, height = 6.5, dpi = 300, bg = "white")
  message("Saved ", out_file)
}
message("\nCoverage maps are in: ", map_dir)
