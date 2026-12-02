# ============================================================
# 02_validate_and_standardise_indices.R
#
# Validate, standardise and prepare climate indices for the Australian
# extreme-rainfall teleconnection analysis.
#
# Inputs created by 01_acquire_climate_indices.R:
#   data-derived/rainfall_teleconnections/
#     climate_indices_monthly_source_native.parquet
#     mjo_rmm_daily_source_native.parquet
#
# Outputs:
#   - source-native and common-baseline monthly indices
#   - prespecified monthly lags 0-3
#   - daily MJO exposure variables and antecedent summaries
#   - monthly MJO summaries without averaging phase numbers
#   - coverage, missing-run, correlation and redundancy audits
#   - frozen historical and modern model-window definitions
#
# Scientific rules frozen here:
#   1. Primary rainfall inference ends in 2022.
#   2. Standardisation baseline is 1981-2010.
#   3. Niño 3.4 is the primary ENSO index; SOI is an alternative ENSO
#      representation, not an automatic simultaneous covariate.
#   4. Monthly lags are defined prospectively: lag1 is the index value
#      one calendar month before the rainfall month.
#   5. MJO phase is circular and is never averaged numerically.
#   6. SAM and MJO define a modern analysis beginning in 1979.
# ============================================================


# ============================================================
# Configuration
# ============================================================

monthly_input_file <- file.path(
  "data-derived",
  "rainfall_teleconnections",
  "climate_indices_monthly_source_native.parquet"
)

mjo_input_file <- file.path(
  "data-derived",
  "rainfall_teleconnections",
  "mjo_rmm_daily_source_native.parquet"
)

output_dir <- file.path("data-derived", "rainfall_teleconnections")

table_output_dir <- file.path("tables", "rainfall_teleconnections")

figure_output_dir <- file.path("figures", "rainfall_teleconnections")

analysis_start_year <- 1950L
analysis_end_year <- 2022L
modern_start_year <- 1979L

standardisation_start_year <- 1981L
standardisation_end_year <- 2010L
minimum_standardisation_months <- 300L

monthly_lags <- 0:3
mjo_antecedent_windows_days <- c(7L, 14L, 30L)

mjo_active_threshold <- 1
mjo_maximum_acceptable_gap_days <- 60L

season_levels <- c("DJF", "MAM", "JJA", "SON")


# ============================================================
# Packages and directories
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
dir.create(figure_output_dir,
           recursive = TRUE,
           showWarnings = FALSE)

required_files <- c(monthly_input_file, mjo_input_file)
missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0L) {
  stop("Missing required input files:\n",
       paste(missing_files, collapse = "\n"),
       call. = FALSE)
}


# ============================================================
# Helpers
# ============================================================

assign_season <- function(month) {
  factor(
    data.table::fcase(
      month %in% c(12L, 1L, 2L),
      "DJF",
      month %in% 3:5,
      "MAM",
      month %in% 6:8,
      "JJA",
      month %in% 9:11,
      "SON",
      default = NA_character_
    ),
    levels = season_levels
  )
}

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L)
    return(NA_real_)
  as.numeric(mean(x))
}

safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L)
    return(NA_real_)
  as.numeric(stats::sd(x))
}

safe_cor <- function(x, y, method = "pearson") {
  valid <- is.finite(x) & is.finite(y)
  if (sum(valid) < 3L)
    return(NA_real_)
  as.numeric(stats::cor(x[valid], y[valid], method = method))
}

circular_mean_phase <- function(phase, weight = NULL) {
  valid <- phase %in% 1:8
  phase <- phase[valid]
  
  if (length(phase) == 0L)
    return(NA_integer_)
  
  if (is.null(weight)) {
    weight <- rep(1, length(phase))
  } else {
    weight <- weight[valid]
  }
  
  valid_weight <- is.finite(weight) & weight > 0
  phase <- phase[valid_weight]
  weight <- weight[valid_weight]
  
  if (length(phase) == 0L)
    return(NA_integer_)
  
  angle <- 2 * pi * (phase - 1) / 8
  mean_angle <- atan2(sum(weight * sin(angle)), sum(weight * cos(angle)))
  
  if (mean_angle < 0)
    mean_angle <- mean_angle + 2 * pi
  
  as.integer((round(mean_angle / (2 * pi / 8)) %% 8) + 1L)
}

find_missing_runs <- function(observed_dates, full_start, full_end) {
  full_dates <- seq(full_start, full_end, by = "day")
  missing_dates <- full_dates[!full_dates %in% observed_dates]
  
  if (length(missing_dates) == 0L) {
    return(
      data.table(
        run_id = integer(),
        first_missing_date = as.Date(character()),
        last_missing_date = as.Date(character()),
        missing_days = integer()
      )
    )
  }
  
  run_break <- c(TRUE, diff(missing_dates) > 1)
  run_id <- cumsum(run_break)
  
  data.table(date = missing_dates, run_id = run_id)[, .(
    first_missing_date = min(date),
    last_missing_date = max(date),
    missing_days = as.integer(.N)
  ), by = run_id]
}


# ============================================================
# Read and validate source-native products
# ============================================================

monthly <- as.data.table(read_parquet(monthly_input_file))
mjo <- as.data.table(read_parquet(mjo_input_file))

required_monthly_columns <- c("index_id",
                              "index_name",
                              "source_organisation",
                              "units",
                              "date",
                              "value")

required_mjo_columns <- c("date", "rmm1", "rmm2", "phase", "amplitude", "active")

missing_monthly_columns <- setdiff(required_monthly_columns, names(monthly))
missing_mjo_columns <- setdiff(required_mjo_columns, names(mjo))

if (length(missing_monthly_columns) > 0L) {
  stop(
    "Monthly source-native product is missing: ",
    paste(missing_monthly_columns, collapse = ", "),
    call. = FALSE
  )
}

if (length(missing_mjo_columns) > 0L) {
  stop(
    "MJO source-native product is missing: ",
    paste(missing_mjo_columns, collapse = ", "),
    call. = FALSE
  )
}

monthly[, date := as.Date(date)]
mjo[, date := as.Date(date)]

if (anyDuplicated(monthly[, .(index_id, date)]) > 0L) {
  stop("Duplicated monthly index-date records found.", call. = FALSE)
}

if (anyDuplicated(mjo$date) > 0L) {
  stop("Duplicated MJO dates found.", call. = FALSE)
}

if (!all(unique(monthly$index_id) %in% c("nino34", "soi", "dmi", "sam_aao"))) {
  stop("Unexpected monthly index identifier found.", call. = FALSE)
}


# ============================================================
# Restrict the primary inference archive to the frozen rainfall period
# ============================================================

monthly[, `:=`(year = as.integer(format(date, "%Y")), month = as.integer(format(date, "%m")))]

monthly[, season := assign_season(month)]
monthly[, season_year := year + as.integer(month == 12L)]

monthly_analysis <- monthly[year >= analysis_start_year &
                              year <= analysis_end_year]

mjo[, `:=`(
  year = as.integer(format(date, "%Y")),
  month = as.integer(format(date, "%m")),
  day = as.integer(format(date, "%d"))
)]

mjo[, season := assign_season(month)]
mjo[, season_year := year + as.integer(month == 12L)]

mjo_analysis <- mjo[year >= modern_start_year &
                      year <= analysis_end_year]


# ============================================================
# Common-baseline standardisation
# ============================================================

standardisation_stats <- monthly[year >= standardisation_start_year &
                                   year <= standardisation_end_year &
                                   is.finite(value), .(
                                     baseline_months = as.integer(.N),
                                     baseline_mean = safe_mean(value),
                                     baseline_sd = safe_sd(value),
                                     baseline_first_date = min(date),
                                     baseline_last_date = max(date)
                                   ), by = .(index_id, index_name, units)]

invalid_standardisation <- standardisation_stats[baseline_months < minimum_standardisation_months |
                                                   !is.finite(baseline_mean) |
                                                   !is.finite(baseline_sd) |
                                                   baseline_sd <= 0]

if (nrow(invalid_standardisation) > 0L) {
  fwrite(
    invalid_standardisation,
    file.path(
      table_output_dir,
      "climate_index_invalid_standardisation.csv"
    )
  )
  
  stop("One or more indices fail standardisation requirements.",
       call. = FALSE)
}

monthly_analysis <- standardisation_stats[monthly_analysis, on = c("index_id", "index_name", "units")]

monthly_analysis[, standardised_value :=
                   (value - baseline_mean) / baseline_sd]

monthly_analysis[, primary_enso_index := index_id == "nino34"]
monthly_analysis[, alternative_enso_index := index_id == "soi"]


# ============================================================
# Complete monthly calendar and prespecified lags
# ============================================================

analysis_months <- seq(as.Date(sprintf("%04d-01-01", analysis_start_year)), as.Date(sprintf("%04d-12-01", analysis_end_year)), by = "month")

monthly_calendar <- CJ(index_id = sort(unique(monthly_analysis$index_id)),
                       date = analysis_months,
                       unique = TRUE)

monthly_complete <- monthly_analysis[monthly_calendar, on = .(index_id, date)]

monthly_complete[, `:=`(
  year = as.integer(format(date, "%Y")),
  month = as.integer(format(date, "%m")),
  season = assign_season(as.integer(format(date, "%m"))),
  season_year = as.integer(format(date, "%Y")) +
    as.integer(as.integer(format(date, "%m")) == 12L)
)]

setorder(monthly_complete, index_id, date)

for (lag_value in monthly_lags) {
  native_name <- paste0("native_lag", lag_value)
  standardised_name <- paste0("z_lag", lag_value)
  
  monthly_complete[, (native_name) := shift(value, n = lag_value, type = "lag"), by = index_id]
  
  monthly_complete[, (standardised_name) := shift(standardised_value, n = lag_value, type = "lag"), by = index_id]
}

monthly_wide <- dcast(
  monthly_complete,
  date + year + month + season + season_year ~ index_id,
  value.var = c(
    paste0("native_lag", monthly_lags),
    paste0("z_lag", monthly_lags)
  )
)


# ============================================================
# Frozen model-window definitions
# ============================================================

model_windows <- data.table(
  model_window_id = c(
    "historical_enso_iod",
    "historical_soi_iod_sensitivity",
    "modern_enso_iod_sam",
    "modern_enso_iod_sam_mjo"
  ),
  start_date = as.Date(c(
    sprintf("%04d-01-01", analysis_start_year),
    sprintf("%04d-01-01", analysis_start_year),
    sprintf("%04d-01-01", modern_start_year),
    sprintf("%04d-01-01", modern_start_year)
  )),
  end_date = as.Date(sprintf("%04d-12-31", analysis_end_year)),
  temporal_resolution = c(
    "monthly_or_episode",
    "monthly_or_episode",
    "monthly_or_episode",
    "daily_or_episode"
  ),
  covariates = c(
    "nino34 + dmi",
    "soi + dmi",
    "nino34 + dmi + sam_aao",
    "nino34 + dmi + sam_aao + rmm1 + rmm2 + amplitude"
  ),
  purpose = c(
    "Primary long-period teleconnection model",
    "Alternative atmospheric ENSO sensitivity",
    "Primary post-1979 multivariate model",
    "Event-scale post-1979 model including MJO"
  )
)


# ============================================================
# Monthly coverage and standardisation audit
# ============================================================

monthly_metadata <- unique(monthly[, .(index_id, index_name, source_organisation, units)])


monthly_coverage <- monthly_complete[, .(
  expected_months =
    as.integer(.N),
  
  observed_native_months =
    as.integer(sum(is.finite(value))),
  
  observed_standardised_months =
    as.integer(sum(is.finite(standardised_value))),
  
  missing_months =
    as.integer(sum(!is.finite(value))),
  
  first_observed_date =
    if (any(is.finite(value))) {
      min(date[is.finite(value)])
    } else {
      as.Date(NA)
    },
  
  last_observed_date =
    if (any(is.finite(value))) {
      max(date[is.finite(value)])
    } else {
      as.Date(NA)
    },
  
  baseline_mean =
    unique(baseline_mean[is.finite(baseline_mean)])[1L],
  
  baseline_sd =
    unique(baseline_sd[is.finite(baseline_sd)])[1L],
  
  baseline_months =
    unique(baseline_months[is.finite(baseline_months)])[1L]
), by =
  index_id]


monthly_coverage <- monthly_metadata[monthly_coverage, on =
                                       "index_id"]


data.table::setorder(monthly_coverage, index_id)


# ============================================================
# Cross-index redundancy and seasonal correlation
# ============================================================

z0_wide <- dcast(monthly_complete, date + season ~ index_id, value.var = "standardised_value")

index_ids <- sort(unique(monthly_complete$index_id))
index_pairs <- t(combn(index_ids, 2L))

correlation_list <- list()
correlation_index <- 0L

for (season_name in c("ALL", season_levels)) {
  dat <- if (season_name == "ALL") {
    copy(z0_wide)
  } else {
    z0_wide[season == season_name]
  }
  
  for (pair_row in seq_len(nrow(index_pairs))) {
    index_1 <- index_pairs[pair_row, 1L]
    index_2 <- index_pairs[pair_row, 2L]
    
    valid <- is.finite(dat[[index_1]]) & is.finite(dat[[index_2]])
    
    correlation_index <- correlation_index + 1L
    correlation_list[[correlation_index]] <- data.table(
      season = season_name,
      index_1 = index_1,
      index_2 = index_2,
      paired_months = as.integer(sum(valid)),
      pearson_correlation = safe_cor(dat[[index_1]], dat[[index_2]], method = "pearson"),
      spearman_correlation = safe_cor(dat[[index_1]], dat[[index_2]], method = "spearman")
    )
  }
}

cross_index_correlations <- rbindlist(correlation_list)
setorder(cross_index_correlations, season, index_1, index_2)


# ============================================================
# Monthly lag autocorrelation audit
# ============================================================

lag_autocorrelation <- rbindlist(lapply(index_ids, function(selected_index) {
  dat <- monthly_complete[index_id == selected_index]
  
  rbindlist(lapply(1:3, function(lag_value) {
    data.table(
      index_id = selected_index,
      lag_months = as.integer(lag_value),
      paired_months = sum(is.finite(dat$standardised_value) &
                            is.finite(
                              shift(dat$standardised_value, lag_value)
                            )),
      autocorrelation = safe_cor(
        dat$standardised_value,
        shift(dat$standardised_value, lag_value)
      )
    )
  }))
}))


# ============================================================
# MJO complete calendar, missing runs and antecedent summaries
# ============================================================

mjo_calendar <- data.table(date = seq(as.Date(
  sprintf("%04d-01-01", modern_start_year)
), as.Date(
  sprintf("%04d-12-31", analysis_end_year)
), by = "day"))

mjo_complete <- mjo_analysis[mjo_calendar, on = "date"]

mjo_complete[, `:=`(
  year = as.integer(format(date, "%Y")),
  month = as.integer(format(date, "%m")),
  day = as.integer(format(date, "%d")),
  season = assign_season(as.integer(format(date, "%m"))),
  season_year = as.integer(format(date, "%Y")) +
    as.integer(as.integer(format(date, "%m")) == 12L),
  observed = is.finite(rmm1) & is.finite(rmm2) &
    is.finite(amplitude) & phase %in% 1:8,
  active = data.table::fifelse(is.finite(amplitude), amplitude >= mjo_active_threshold, NA)
)]

setorder(mjo_complete, date)

# Circular phase representation. These components can be modelled without
# imposing an artificial linear ordering on phase numbers 1-8.
mjo_complete[, `:=`(
  phase_sin = data.table::fifelse(phase %in% 1:8, sin(2 * pi * (phase - 1) / 8), NA_real_),
  phase_cos = data.table::fifelse(phase %in% 1:8, cos(2 * pi * (phase - 1) / 8), NA_real_)
)]

for (window_days in mjo_antecedent_windows_days) {
  suffix <- paste0("previous_", window_days, "d")
  
  # shift by one day so these summaries use only days before the rainfall
  # or episode date. The contemporaneous daily state remains available
  # separately in rmm1/rmm2/phase/amplitude.
  mjo_complete[, (paste0("mean_rmm1_", suffix)) :=
                 frollmean(
                   shift(rmm1, 1L),
                   n = window_days,
                   align = "right",
                   na.rm = TRUE,
                   fill = NA_real_
                 )]
  
  mjo_complete[, (paste0("mean_rmm2_", suffix)) :=
                 frollmean(
                   shift(rmm2, 1L),
                   n = window_days,
                   align = "right",
                   na.rm = TRUE,
                   fill = NA_real_
                 )]
  
  mjo_complete[, (paste0("mean_amplitude_", suffix)) :=
                 frollmean(
                   shift(amplitude, 1L),
                   n = window_days,
                   align = "right",
                   na.rm = TRUE,
                   fill = NA_real_
                 )]
  
  mjo_complete[, (paste0("active_fraction_", suffix)) :=
                 frollmean(
                   as.numeric(shift(active, 1L)),
                   n = window_days,
                   align = "right",
                   na.rm = TRUE,
                   fill = NA_real_
                 )]
  
  mjo_complete[, (paste0("observed_days_", suffix)) :=
                 frollsum(
                   as.integer(shift(observed, 1L)),
                   n = window_days,
                   align = "right",
                   na.rm = TRUE,
                   fill = NA_real_
                 )]
}

mjo_missing_runs <- find_missing_runs(
  observed_dates = mjo_analysis$date,
  full_start = min(mjo_calendar$date),
  full_end = max(mjo_calendar$date)
)

if (nrow(mjo_missing_runs) > 0L &&
    max(mjo_missing_runs$missing_days) > mjo_maximum_acceptable_gap_days) {
  warning(
    "At least one MJO missing-data run exceeds ",
    mjo_maximum_acceptable_gap_days,
    " days. Inspect mjo_missing_runs_v1.csv before event linkage."
  )
}

mjo_coverage <- mjo_complete[, .(
  expected_days = as.integer(.N),
  observed_days = as.integer(sum(observed)),
  missing_days = as.integer(sum(!observed)),
  observed_fraction = mean(observed),
  active_fraction_observed = mean(active, na.rm = TRUE),
  first_observed_date = min(date[observed]),
  last_observed_date = max(date[observed]),
  longest_missing_run_days = if (nrow(mjo_missing_runs) > 0L) {
    max(mjo_missing_runs$missing_days)
  } else {
    0L
  }
)]

mjo_phase_distribution <- mjo_complete[observed == TRUE, .(
  days = as.integer(.N),
  active_days = as.integer(sum(active)),
  active_fraction = mean(active),
  median_amplitude = median(amplitude),
  mean_amplitude = mean(amplitude)
), by = .(season, phase)]

setorder(mjo_phase_distribution, season, phase)

# Monthly MJO summaries. Phase is represented by counts/fractions and a
# circular dominant phase; phase numbers are never averaged arithmetically.
mjo_monthly <- mjo_complete[, {
  valid <- observed == TRUE
  active_valid <- valid & active == TRUE
  
  phase_counts <- tabulate(phase[active_valid], nbins = 8L)
  
  list(
    observed_days = as.integer(sum(valid)),
    active_days = as.integer(sum(active_valid)),
    observed_fraction = mean(valid),
    active_fraction = if (sum(valid) > 0L)
      mean(active[valid])
    else
      NA_real_,
    mean_rmm1 = safe_mean(rmm1[valid]),
    mean_rmm2 = safe_mean(rmm2[valid]),
    mean_amplitude = safe_mean(amplitude[valid]),
    dominant_active_phase = circular_mean_phase(phase[active_valid], amplitude[active_valid]),
    phase_1_active_fraction = if (sum(active_valid) > 0L)
      phase_counts[1L] / sum(active_valid)
    else
      NA_real_,
    phase_2_active_fraction = if (sum(active_valid) > 0L)
      phase_counts[2L] / sum(active_valid)
    else
      NA_real_,
    phase_3_active_fraction = if (sum(active_valid) > 0L)
      phase_counts[3L] / sum(active_valid)
    else
      NA_real_,
    phase_4_active_fraction = if (sum(active_valid) > 0L)
      phase_counts[4L] / sum(active_valid)
    else
      NA_real_,
    phase_5_active_fraction = if (sum(active_valid) > 0L)
      phase_counts[5L] / sum(active_valid)
    else
      NA_real_,
    phase_6_active_fraction = if (sum(active_valid) > 0L)
      phase_counts[6L] / sum(active_valid)
    else
      NA_real_,
    phase_7_active_fraction = if (sum(active_valid) > 0L)
      phase_counts[7L] / sum(active_valid)
    else
      NA_real_,
    phase_8_active_fraction = if (sum(active_valid) > 0L)
      phase_counts[8L] / sum(active_valid)
    else
      NA_real_
  )
}, by = .(year, month, season, season_year)]

mjo_monthly[, date := as.Date(sprintf("%04d-%02d-01", year, month))]
setcolorder(mjo_monthly, c("date", setdiff(names(mjo_monthly), "date")))
setorder(mjo_monthly, date)


# ============================================================
# Seasonal index distributions
# ============================================================

seasonal_index_summary <- monthly_complete[is.finite(standardised_value), .(
  months = as.integer(.N),
  mean_z = mean(standardised_value),
  sd_z = stats::sd(standardised_value),
  q10_z = quantile(standardised_value, 0.10, names = FALSE),
  median_z = median(standardised_value),
  q90_z = quantile(standardised_value, 0.90, names = FALSE)
), by = .(index_id, season)]


# ============================================================
# Save validated products and audits
# ============================================================

write_parquet(
  monthly_complete,
  file.path(output_dir, "climate_indices_monthly_validated_v1.parquet"),
  compression = "zstd"
)

write_parquet(
  monthly_wide,
  file.path(
    output_dir,
    "climate_indices_monthly_lagged_wide_v1.parquet"
  ),
  compression = "zstd"
)

write_parquet(
  mjo_complete,
  file.path(output_dir, "mjo_rmm_daily_validated_v1.parquet"),
  compression = "zstd"
)

write_parquet(
  mjo_monthly,
  file.path(output_dir, "mjo_rmm_monthly_summary_v1.parquet"),
  compression = "zstd"
)

fwrite(
  standardisation_stats,
  file.path(
    table_output_dir,
    "climate_index_standardisation_audit_v1.csv"
  )
)

fwrite(
  monthly_coverage,
  file.path(table_output_dir, "climate_index_analysis_coverage_v1.csv")
)

fwrite(model_windows,
       file.path(table_output_dir, "climate_index_model_windows_v1.csv"))

fwrite(
  cross_index_correlations,
  file.path(table_output_dir, "climate_index_cross_correlations_v1.csv")
)

fwrite(
  lag_autocorrelation,
  file.path(
    table_output_dir,
    "climate_index_lag_autocorrelation_v1.csv"
  )
)

fwrite(
  seasonal_index_summary,
  file.path(
    table_output_dir,
    "climate_index_seasonal_distribution_v1.csv"
  )
)

fwrite(mjo_coverage,
       file.path(table_output_dir, "mjo_analysis_coverage_v1.csv"))

fwrite(mjo_missing_runs,
       file.path(table_output_dir, "mjo_missing_runs_v1.csv"))

fwrite(
  mjo_phase_distribution,
  file.path(table_output_dir, "mjo_phase_distribution_v1.csv")
)

fwrite(mjo_monthly,
       file.path(table_output_dir, "mjo_monthly_summary_v1.csv"))

saveRDS(
  list(
    configuration = list(
      analysis_start_year = analysis_start_year,
      analysis_end_year = analysis_end_year,
      modern_start_year = modern_start_year,
      standardisation_start_year = standardisation_start_year,
      standardisation_end_year = standardisation_end_year,
      monthly_lags = monthly_lags,
      mjo_antecedent_windows_days = mjo_antecedent_windows_days,
      mjo_active_threshold = mjo_active_threshold,
      primary_enso_index = "nino34",
      alternative_enso_index = "soi"
    ),
    model_windows = model_windows,
    standardisation = standardisation_stats,
    monthly_coverage = monthly_coverage,
    cross_index_correlations = cross_index_correlations,
    lag_autocorrelation = lag_autocorrelation,
    mjo_coverage = mjo_coverage,
    mjo_missing_runs = mjo_missing_runs
  ),
  file.path(output_dir, "climate_index_validation_provenance_v1.rds"),
  compress = "xz"
)


# ============================================================
# Console summary
# ============================================================

message("\n========================================")
message("TELECONNECTION INDICES VALIDATED AND STANDARDISED")
message("========================================\n")

message("Standardisation audit:")
print(standardisation_stats)

message("\nPrimary analysis coverage:")
print(monthly_coverage)

message("\nFrozen model windows:")
print(model_windows)

message("\nCross-index correlations:")
print(cross_index_correlations)

message("\nLag autocorrelation:")
print(lag_autocorrelation)

message("\nMJO coverage:")
print(mjo_coverage)

message("\nLongest MJO missing runs:")
if (nrow(mjo_missing_runs) == 0L) {
  message("No missing MJO runs occur within 1979-2022.")
  
} else {
  print(mjo_missing_runs[order(-missing_days)][seq_len(min(20L, .N))])
}

message("\nMJO phase distribution by season:")
print(mjo_phase_distribution)
