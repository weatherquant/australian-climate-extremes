# ============================================================
# 08_measurement_era_diagnostics.R
#
# Distinguish historical random measurement uncertainty from systematic
# observing-system discontinuities in paired raw and homogenised ACORN-SAT
# temperature records.
#
# Core distinction:
#   - zero-mean random reading error should mainly increase short-term
#     variability and should diminish through temporal/network averaging;
#   - persistent site, instrument, screen, environment and observing-
#     practice discontinuities create steps that do not average away and
#     can bias long-term trends.
#
# This script examines:
#   1. annual residual variability by broad observing era;
#   2. annual first-difference variability by era;
#   3. daily raw-value decimal heaping at whole and half degrees;
#   4. adjustment magnitude and prevalence by era;
#   5. whether early-period variability predicts station trend correction;
#   6. whether documented source-transition artefacts predict station trend
#      correction more strongly than historical residual variability.
#
# Era labels are descriptive calendar groupings, not exact instrument
# metadata. They must not be interpreted as assigning a specific instrument
# to every station-date.
# ============================================================


# ============================================================
# Configuration
# ============================================================

paired_daily_file <- file.path(
  "data-derived",
  "temperature_homogenisation",
  "temperature_raw_homogenised_paired_daily_v2.3.parquet"
)

paired_annual_file <- file.path(
  "data-derived",
  "temperature_homogenisation",
  "temperature_raw_homogenised_paired_annual_v2.3.parquet"
)

station_trends_file <- file.path(
  "data-derived",
  "temperature_homogenisation",
  "temperature_paired_station_trends.parquet"
)

transition_station_summary_file <- file.path(
  "data-derived",
  "temperature_homogenisation",
  "temperature_source_transition_station_summary_v2.3.parquet"
)

output_dir <- file.path("data-derived", "temperature_homogenisation")

table_output_dir <- file.path("tables", "temperature_homogenisation")

era_definitions <- data.table::data.table(
  era_id = c(
    "1910_1949",
    "1950_1969",
    "1970_1989",
    "1990_1999",
    "2000_2021"
  ),
  era_label = c(
    "Early manual-observation era",
    "Post-1950 manual-observation era",
    "Late manual and early automation era",
    "Mixed manual/AWS transition era",
    "Modern automated-observation era"
  ),
  era_start = c(1910L, 1950L, 1970L, 1990L, 2000L),
  era_end = c(1949L, 1969L, 1989L, 1999L, 2021L)
)

minimum_annual_values_per_station_era <- 8L
minimum_daily_values_per_station_era <- 365L
primary_trend_period_id <- "1910_2021"
confidence_level <- 0.95
heaping_tolerance <- 1e-8


# ============================================================
# Packages and inputs
# ============================================================

required_packages <- c("data.table", "arrow")

missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0L) {
  stop(
    "Required packages are not installed: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

library(data.table)
library(arrow)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_output_dir,
           recursive = TRUE,
           showWarnings = FALSE)

required_files <- c(
  paired_daily_file,
  paired_annual_file,
  station_trends_file,
  transition_station_summary_file
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0L) {
  stop("Missing required input files:\n",
       paste(missing_files, collapse = "\n"),
       call. = FALSE)
}


# ============================================================
# Helpers
# ============================================================

assign_era <- function(year) {
  result <- rep(NA_character_, length(year))
  
  for (i in seq_len(nrow(era_definitions))) {
    result[year >= era_definitions$era_start[i] &
             year <= era_definitions$era_end[i]] <- era_definitions$era_id[i]
  }
  
  result
}

safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L)
    return(NA_real_)
  as.numeric(stats::sd(x))
}

safe_mad <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L)
    return(NA_real_)
  as.numeric(stats::mad(x, constant = 1.4826))
}

safe_max_abs <- function(x) {
  x <- x[is.finite(x)]
  
  if (length(x) == 0L) {
    return(NA_real_)
  }
  
  as.numeric(max(abs(x)))
}

safe_cor <- function(x, y, method = "pearson") {
  valid <- is.finite(x) & is.finite(y)
  if (sum(valid) < 5L)
    return(NA_real_)
  as.numeric(stats::cor(x[valid], y[valid], method = method))
}

residualise_linear <- function(year, value) {
  valid <- is.finite(year) & is.finite(value)
  result <- rep(NA_real_, length(value))
  
  if (sum(valid) < 3L || length(unique(year[valid])) < 2L) {
    return(result)
  }
  
  fit <- stats::lm(value[valid] ~ year[valid])
  result[valid] <- stats::residuals(fit)
  result
}

fraction_near_increment <- function(x, increment, tolerance = 1e-8) {
  x <- x[is.finite(x)]
  if (length(x) == 0L)
    return(NA_real_)
  distance <- abs(x / increment - round(x / increment))
  as.numeric(mean(distance <= tolerance))
}

last_decimal_digit <- function(x) {
  # Temperatures are nominally recorded in tenths of a degree.
  as.integer(abs(round(x * 10))) %% 10L
}


# ============================================================
# Read data
# ============================================================

annual <- as.data.table(read_parquet(paired_annual_file))
station_trends <- as.data.table(read_parquet(station_trends_file))
transition_station_summary <- as.data.table(read_parquet(transition_station_summary_file))

required_annual_columns <- c(
  "acorn_station_number",
  "station_name",
  "year",
  "tmax_annual_raw",
  "tmax_annual_hom",
  "tmin_annual_raw",
  "tmin_annual_hom",
  "tmean_annual_raw",
  "tmean_annual_hom"
)

missing_annual_columns <- setdiff(required_annual_columns, names(annual))

if (length(missing_annual_columns) > 0L) {
  stop(
    "Paired annual product is missing: ",
    paste(missing_annual_columns, collapse = ", "),
    call. = FALSE
  )
}

annual[, acorn_station_number := as.character(acorn_station_number)]
station_trends[, acorn_station_number := as.character(acorn_station_number)]
transition_station_summary[, acorn_station_number := as.character(acorn_station_number)]


# ============================================================
# Annual long-form data and within-era residual variability
# ============================================================

annual_long <- rbindlist(list(annual[, .(
  acorn_station_number,
  station_name,
  year,
  element = "tmax",
  raw_value = tmax_annual_raw,
  hom_value = tmax_annual_hom
)], annual[, .(
  acorn_station_number,
  station_name,
  year,
  element = "tmin",
  raw_value = tmin_annual_raw,
  hom_value = tmin_annual_hom
)], annual[, .(
  acorn_station_number,
  station_name,
  year,
  element = "tmean",
  raw_value = tmean_annual_raw,
  hom_value = tmean_annual_hom
)]), use.names = TRUE)

annual_long[, era_id := assign_era(year)]
annual_long[, adjustment_value := hom_value - raw_value]

annual_long[, `:=`(
  raw_residual = residualise_linear(year, raw_value),
  hom_residual = residualise_linear(year, hom_value),
  adjustment_residual = residualise_linear(year, adjustment_value)
), by = .(acorn_station_number, element, era_id)]

setorder(annual_long, acorn_station_number, element, year)

annual_long[, `:=`(
  raw_first_difference = raw_value - shift(raw_value),
  hom_first_difference = hom_value - shift(hom_value),
  adjustment_first_difference = adjustment_value - shift(adjustment_value),
  previous_year = shift(year),
  previous_era_id = shift(era_id)
), by = .(acorn_station_number, element)]

annual_long[previous_year != year - 1L |
              previous_era_id != era_id, `:=`(
                raw_first_difference = NA_real_,
                hom_first_difference = NA_real_,
                adjustment_first_difference = NA_real_
              )]

station_era_variability <- annual_long[!is.na(era_id), .(
  valid_raw_years = as.integer(sum(is.finite(raw_value))),
  valid_hom_years = as.integer(sum(is.finite(hom_value))),
  valid_paired_years = as.integer(sum(
    is.finite(raw_value) & is.finite(hom_value)
  )),
  raw_residual_sd_c = safe_sd(raw_residual),
  hom_residual_sd_c = safe_sd(hom_residual),
  raw_residual_mad_c = safe_mad(raw_residual),
  hom_residual_mad_c = safe_mad(hom_residual),
  raw_first_difference_sd_c = safe_sd(raw_first_difference),
  hom_first_difference_sd_c = safe_sd(hom_first_difference),
  raw_first_difference_mad_c = safe_mad(raw_first_difference),
  hom_first_difference_mad_c = safe_mad(hom_first_difference),
  adjustment_mean_c = as.numeric(mean(adjustment_value, na.rm = TRUE)),
  adjustment_sd_c = safe_sd(adjustment_value),
  adjustment_mad_c = safe_mad(adjustment_value),
  mean_absolute_adjustment_c = as.numeric(mean(abs(adjustment_value), na.rm = TRUE)),
  maximum_absolute_adjustment_c =
    safe_max_abs(adjustment_value)
), by = .(acorn_station_number, station_name, element, era_id)]

station_era_variability[, era_eligible :=
                          valid_paired_years >= minimum_annual_values_per_station_era]

station_era_variability[, `:=`(
  residual_sd_difference_c = raw_residual_sd_c - hom_residual_sd_c,
  first_difference_sd_difference_c =
    raw_first_difference_sd_c - hom_first_difference_sd_c
)]

station_era_variability <- era_definitions[station_era_variability, on = "era_id"]


# ============================================================
# Era-level annual variability summaries
# ============================================================

era_variability_summary <- station_era_variability[era_eligible == TRUE, .(
  stations = as.integer(.N),
  median_raw_residual_sd_c = median(raw_residual_sd_c, na.rm = TRUE),
  median_hom_residual_sd_c = median(hom_residual_sd_c, na.rm = TRUE),
  median_residual_sd_difference_c = median(residual_sd_difference_c, na.rm = TRUE),
  median_raw_first_difference_sd_c = median(raw_first_difference_sd_c, na.rm = TRUE),
  median_hom_first_difference_sd_c = median(hom_first_difference_sd_c, na.rm = TRUE),
  median_first_difference_sd_difference_c =
    median(first_difference_sd_difference_c, na.rm = TRUE),
  median_mean_absolute_adjustment_c =
    median(mean_absolute_adjustment_c, na.rm = TRUE),
  median_adjustment_sd_c = median(adjustment_sd_c, na.rm = TRUE),
  q90_mean_absolute_adjustment_c =
    as.numeric(quantile(mean_absolute_adjustment_c, 0.90, na.rm = TRUE))
), by = .(era_id, era_label, era_start, era_end, element)]

setorder(era_variability_summary, era_start, element)


# ============================================================
# Daily decimal-resolution and heaping diagnostics
#
# Read only the columns needed from the large paired daily product.
# ============================================================

daily <- as.data.table(read_parquet(
  paired_daily_file,
  col_select = c(
    "acorn_station_number",
    "date",
    "tmax_raw",
    "tmin_raw",
    "tmax_hom",
    "tmin_hom",
    "matched_tmax",
    "matched_tmin"
  )
))

daily[, acorn_station_number := as.character(acorn_station_number)]
daily[, year := as.integer(format(as.Date(date), "%Y"))]
daily[, era_id := assign_era(year)]

daily_long <- rbindlist(list(daily[matched_tmax == TRUE, .(
  acorn_station_number,
  year,
  era_id,
  element = "tmax",
  raw_value = tmax_raw,
  hom_value = tmax_hom
)], daily[matched_tmin == TRUE, .(
  acorn_station_number,
  year,
  era_id,
  element = "tmin",
  raw_value = tmin_raw,
  hom_value = tmin_hom
)]), use.names = TRUE)

station_era_heaping <- daily_long[!is.na(era_id) &
                                    is.finite(raw_value) &
                                    is.finite(hom_value), .(
                                      matched_days = as.integer(.N),
                                      raw_whole_degree_fraction =
                                        fraction_near_increment(raw_value, 1, heaping_tolerance),
                                      raw_half_degree_fraction =
                                        fraction_near_increment(raw_value, 0.5, heaping_tolerance),
                                      hom_whole_degree_fraction =
                                        fraction_near_increment(hom_value, 1, heaping_tolerance),
                                      hom_half_degree_fraction =
                                        fraction_near_increment(hom_value, 0.5, heaping_tolerance),
                                      raw_terminal_digit_zero_fraction =
                                        mean(last_decimal_digit(raw_value) == 0L),
                                      raw_terminal_digit_five_fraction =
                                        mean(last_decimal_digit(raw_value) == 5L),
                                      raw_terminal_digit_zero_or_five_fraction =
                                        mean(last_decimal_digit(raw_value) %in% c(0L, 5L)),
                                      raw_unique_tenth_values = as.integer(uniqueN(round(raw_value, 1))),
                                      hom_unique_tenth_values = as.integer(uniqueN(round(hom_value, 1)))
                                    ), by = .(acorn_station_number, element, era_id)]

station_era_heaping[, era_eligible :=
                      matched_days >= minimum_daily_values_per_station_era]

station_era_heaping <- era_definitions[station_era_heaping, on = "era_id"]

heaping_era_summary <- station_era_heaping[era_eligible == TRUE, .(
  stations = as.integer(.N),
  median_matched_days = as.numeric(median(matched_days)),
  median_raw_whole_degree_fraction =
    median(raw_whole_degree_fraction),
  median_raw_half_degree_fraction =
    median(raw_half_degree_fraction),
  median_raw_terminal_zero_or_five_fraction =
    median(raw_terminal_digit_zero_or_five_fraction),
  q10_raw_terminal_zero_or_five_fraction =
    as.numeric(quantile(
      raw_terminal_digit_zero_or_five_fraction, 0.10
    )),
  q90_raw_terminal_zero_or_five_fraction =
    as.numeric(quantile(
      raw_terminal_digit_zero_or_five_fraction, 0.90
    )),
  median_hom_whole_degree_fraction =
    median(hom_whole_degree_fraction),
  median_hom_half_degree_fraction =
    median(hom_half_degree_fraction)
), by = .(era_id, era_label, era_start, era_end, element)]

setorder(heaping_era_summary, era_start, element)

rm(daily, daily_long)
invisible(gc(full = TRUE))


# ============================================================
# Does historical variability explain station trend correction?
# ============================================================

primary_trends <- station_trends[period_id == primary_trend_period_id &
                                   eligible == TRUE, .(
                                     acorn_station_number,
                                     station_name,
                                     element,
                                     raw_trend_c_per_decade,
                                     hom_trend_c_per_decade,
                                     trend_difference_c_per_decade
                                   )]

# Early-era variability is taken from the earliest eligible era available
# for each station/element, while also retaining explicit 1910-1949 values.
earliest_variability <- station_era_variability[era_eligible == TRUE][order(acorn_station_number, element, era_start)][, .SD[1L], by = .(acorn_station_number, element)][, .(
  acorn_station_number,
  element,
  earliest_era_id = era_id,
  earliest_era_start = era_start,
  earliest_raw_residual_sd_c = raw_residual_sd_c,
  earliest_raw_first_difference_sd_c = raw_first_difference_sd_c,
  earliest_mean_absolute_adjustment_c = mean_absolute_adjustment_c
)]

pre1950_variability <- station_era_variability[era_id == "1910_1949" &
                                                 era_eligible == TRUE, .(
                                                   acorn_station_number,
                                                   element,
                                                   pre1950_raw_residual_sd_c = raw_residual_sd_c,
                                                   pre1950_raw_first_difference_sd_c = raw_first_difference_sd_c,
                                                   pre1950_mean_absolute_adjustment_c = mean_absolute_adjustment_c
                                                 )]

trend_diagnostics <- earliest_variability[primary_trends, on = .(acorn_station_number, element)]

trend_diagnostics <- pre1950_variability[trend_diagnostics, on = .(acorn_station_number, element)]

transition_predictors <- transition_station_summary[, .(
  acorn_station_number,
  element,
  source_transitions,
  median_absolute_splice_artifact_c,
  largest_absolute_splice_artifact_c,
  sum_signed_splice_artifacts_c
)]

trend_diagnostics <- transition_predictors[trend_diagnostics, on = .(acorn_station_number, element)]

# Missing transition summaries imply no eligible transition estimate, not a
# zero artefact. Keep them missing for correlation analyses.

predictor_relationships <- trend_diagnostics[, .(
  stations = as.integer(sum(
    is.finite(trend_difference_c_per_decade)
  )),
  
  correlation_earliest_residual_sd_with_signed_trend_effect = safe_cor(earliest_raw_residual_sd_c, trend_difference_c_per_decade),
  
  correlation_earliest_residual_sd_with_absolute_trend_effect = safe_cor(
    earliest_raw_residual_sd_c,
    abs(trend_difference_c_per_decade)
  ),
  
  correlation_pre1950_residual_sd_with_signed_trend_effect = safe_cor(pre1950_raw_residual_sd_c, trend_difference_c_per_decade),
  
  correlation_pre1950_residual_sd_with_absolute_trend_effect = safe_cor(
    pre1950_raw_residual_sd_c,
    abs(trend_difference_c_per_decade)
  ),
  
  correlation_signed_splice_sum_with_trend_effect = safe_cor(
    sum_signed_splice_artifacts_c,
    trend_difference_c_per_decade
  ),
  
  correlation_largest_splice_with_absolute_trend_effect = safe_cor(
    largest_absolute_splice_artifact_c,
    abs(trend_difference_c_per_decade)
  ),
  
  correlation_median_splice_with_absolute_trend_effect = safe_cor(
    median_absolute_splice_artifact_c,
    abs(trend_difference_c_per_decade)
  )
), by = element]


# ============================================================
# Simple comparative models: random variability versus discontinuities
# ============================================================

model_results <- list()
model_index <- 0L
model_objects <- list()

for (selected_element in c("tmax", "tmin", "tmean")) {
  dat <- trend_diagnostics[element == selected_element &
                             is.finite(trend_difference_c_per_decade)]
  
  # Model A asks whether earliest-era residual variability predicts the
  # absolute homogenisation effect.
  dat_a <- dat[is.finite(earliest_raw_residual_sd_c)]
  
  if (nrow(dat_a) >= 10L) {
    fit_a <- lm(abs(trend_difference_c_per_decade) ~ earliest_raw_residual_sd_c,
                data = dat_a)
    
    model_index <- model_index + 1L
    model_results[[model_index]] <- data.table(
      element = selected_element,
      model_id = "early_variability_only",
      observations = nrow(dat_a),
      r_squared = summary(fit_a)$r.squared,
      adjusted_r_squared = summary(fit_a)$adj.r.squared,
      predictor = "earliest_raw_residual_sd_c",
      coefficient = coef(fit_a)[["earliest_raw_residual_sd_c"]],
      standard_error = summary(fit_a)$coefficients["earliest_raw_residual_sd_c", "Std. Error"],
      p_value = summary(fit_a)$coefficients["earliest_raw_residual_sd_c", "Pr(>|t|)"]
    )
    
    model_objects[[paste(selected_element, "early_variability", sep = "__")]] <- fit_a
  }
  
  # Model B asks whether transition artefacts predict the absolute effect.
  dat_b <- dat[is.finite(largest_absolute_splice_artifact_c)]
  
  if (nrow(dat_b) >= 10L) {
    fit_b <- lm(
      abs(trend_difference_c_per_decade) ~ largest_absolute_splice_artifact_c,
      data = dat_b
    )
    
    model_index <- model_index + 1L
    model_results[[model_index]] <- data.table(
      element = selected_element,
      model_id = "transition_artefact_only",
      observations = nrow(dat_b),
      r_squared = summary(fit_b)$r.squared,
      adjusted_r_squared = summary(fit_b)$adj.r.squared,
      predictor = "largest_absolute_splice_artifact_c",
      coefficient = coef(fit_b)[["largest_absolute_splice_artifact_c"]],
      standard_error = summary(fit_b)$coefficients["largest_absolute_splice_artifact_c", "Std. Error"],
      p_value = summary(fit_b)$coefficients["largest_absolute_splice_artifact_c", "Pr(>|t|)"]
    )
    
    model_objects[[paste(selected_element, "transition_artefact", sep = "__")]] <- fit_b
  }
  
  # Model C compares both predictors on the same station subset.
  dat_c <- dat[is.finite(earliest_raw_residual_sd_c) &
                 is.finite(largest_absolute_splice_artifact_c)]
  
  if (nrow(dat_c) >= 15L) {
    fit_c <- lm(
      abs(trend_difference_c_per_decade) ~
        earliest_raw_residual_sd_c +
        largest_absolute_splice_artifact_c,
      data = dat_c
    )
    
    fit_c_summary <- summary(fit_c)
    
    for (predictor_name in c("earliest_raw_residual_sd_c",
                             "largest_absolute_splice_artifact_c")) {
      model_index <- model_index + 1L
      model_results[[model_index]] <- data.table(
        element = selected_element,
        model_id = "variability_plus_transition",
        observations = nrow(dat_c),
        r_squared = fit_c_summary$r.squared,
        adjusted_r_squared = fit_c_summary$adj.r.squared,
        predictor = predictor_name,
        coefficient = coef(fit_c)[[predictor_name]],
        standard_error = fit_c_summary$coefficients[predictor_name, "Std. Error"],
        p_value = fit_c_summary$coefficients[predictor_name, "Pr(>|t|)"]
      )
    }
    
    model_objects[[paste(selected_element, "combined", sep = "__")]] <- fit_c
  }
}

model_summary <- rbindlist(model_results, use.names = TRUE, fill = TRUE)

setorder(model_summary, element, model_id, predictor)


# ============================================================
# Save outputs
# ============================================================

write_parquet(
  station_era_variability,
  file.path(
    output_dir,
    "temperature_measurement_era_station_variability_v2.3.parquet"
  ),
  compression = "zstd"
)

write_parquet(
  station_era_heaping,
  file.path(
    output_dir,
    "temperature_measurement_era_station_heaping_v2.3.parquet"
  ),
  compression = "zstd"
)

write_parquet(
  trend_diagnostics,
  file.path(
    output_dir,
    "temperature_measurement_era_trend_diagnostics_v2.3.parquet"
  ),
  compression = "zstd"
)

fwrite(
  era_variability_summary,
  file.path(
    table_output_dir,
    "temperature_measurement_era_variability_summary_v2.3.csv"
  )
)

fwrite(
  heaping_era_summary,
  file.path(
    table_output_dir,
    "temperature_measurement_era_heaping_summary_v2.3.csv"
  )
)

fwrite(
  predictor_relationships,
  file.path(
    table_output_dir,
    "temperature_measurement_era_predictor_relationships_v2.3.csv"
  )
)

fwrite(
  model_summary,
  file.path(
    table_output_dir,
    "temperature_measurement_era_model_summary_v2.3.csv"
  )
)

saveRDS(
  list(
    models = model_objects,
    configuration = list(
      eras = era_definitions,
      minimum_annual_values_per_station_era =
        minimum_annual_values_per_station_era,
      minimum_daily_values_per_station_era =
        minimum_daily_values_per_station_era,
      primary_trend_period_id = primary_trend_period_id,
      interpretation = paste(
        "Era labels are descriptive calendar groupings, not exact",
        "station-level instrument metadata."
      )
    )
  ),
  file.path(
    output_dir,
    "temperature_measurement_era_diagnostics_v2.3.rds"
  ),
  compress = "xz"
)


# ============================================================
# Console summary
# ============================================================

message("\n========================================")
message("TEMPERATURE MEASUREMENT-ERA DIAGNOSTICS COMPLETE")
message("========================================\n")

message("Era variability summary:")
print(era_variability_summary)

message("\nDaily decimal-heaping summary:")
print(heaping_era_summary)

message("\nPredictor relationships with 1910-2021 station trend effects:")
print(predictor_relationships)

message("\nComparative model summary:")
print(model_summary)
