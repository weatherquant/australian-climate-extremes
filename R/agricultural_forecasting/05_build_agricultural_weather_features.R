# ============================================================
# 05_build_agricultural_weather_features.R
# As-of-date Australian wheat weather features for ABARES vintages
#
# Run from repository root after scripts 01-04.
# Does not download weather data or fabricate observations.
# Requires the explicit spatial daily-weather and crop-weight inputs
# described below. Fails with a useful input-contract message if absent.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
})

# ------------------------------------------------------------
# Input contract (CSV or Parquet, one row per cell and date)
# ------------------------------------------------------------
# data-raw/agricultural_forecasting/weather/daily_weather_cells.parquet
# Required columns:
#   date          ISO date
#   cell_id       stable grid/station-cell identifier
#   rain_mm       daily precipitation, mm (>=0)
#   tmax_c        daily maximum temperature, degrees C
#   tmin_c        daily minimum temperature, degrees C
# Optional: source_dataset, source_version
# Missing weather values must be NA, not zero.
#
# data-raw/agricultural_forecasting/weather/wheat_cell_weights.csv
# Required columns:
#   state_code    NSW, QLD, SA, VIC, WA (TAS optional)
#   cell_id       matching daily-weather cell_id
#   wheat_weight  nonnegative crop-area/exposure weight
# Optional: weight_reference_year, crop_mask_source
# Weights represent wheat-growing exposure, NOT state land area.
# Weight set is fixed across vintages unless vintage-specific weights
# and their information-availability dates are explicitly supplied.
#
# This script never uses observations after the ABARES issue date.
# Weather observations must have an independent availability audit;
# observation date <= issue date alone does NOT establish real-time
# availability. Set an explicit conservative publication lag below.

weather_path <- file.path('data-raw', 'agricultural_forecasting',
                          'weather', 'daily_weather_cells.parquet')
weights_path <- file.path('data-raw', 'agricultural_forecasting',
                          'weather', 'wheat_cell_weights.csv')
forecast_path <- file.path('data-derived', 'agricultural_forecasting',
                           'abares_crop_forecast_vintages_v1.parquet')
output_dir <- file.path('tables', 'agricultural_forecasting')
derived_dir <- file.path('data-derived', 'agricultural_forecasting')
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)

# Explicit design choices, revise only after inspecting provenance.
weather_publication_lag_days <- 7L  # conservative assumption, not verified
minimum_cell_coverage <- 0.80      # weighted valid-cell fraction per day
minimum_period_day_coverage <- 0.85 # valid weighted days in each window
baseline_start_year <- 1990L
baseline_end_year <- 2019L          # fixed pre-first-vintage climatology
minimum_baseline_years <- 15L
heat_threshold_c <- 35
frost_threshold_c <- 0
heavy_rain_threshold_mm <- 25
max_dry_spell_rain_mm <- 1
states <- c('NSW', 'QLD', 'SA', 'VIC', 'WA')

if (!file.exists(forecast_path)) stop('Run 02 first: ', forecast_path)
missing_inputs <- c(weather_path, weights_path)[
  !file.exists(c(weather_path, weights_path))]
if (length(missing_inputs)) {
  stop(paste0(
    'Weather features not built: required real-data inputs are missing:\n  ',
    paste(missing_inputs, collapse = '\n  '),
    '\nProvide daily grid observations and wheat-area cell weights ',
    'in the documented schema. No synthetic values will be substituted.'
  ), call. = FALSE)
}

read_input <- function(path) {
  if (grepl('\\.parquet$', path, ignore.case = TRUE))
    return(as.data.table(arrow::read_parquet(path)))
  fread(path)
}
assert_cols <- function(x, cols, label) {
  absent <- setdiff(cols, names(x))
  if (length(absent)) stop(label, ' missing columns: ',
                           paste(absent, collapse = ', '), call. = FALSE)
}
weighted_mean_valid <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}
max_run <- function(flags) {
  flags[is.na(flags)] <- FALSE
  if (!length(flags)) return(NA_integer_)
  runs <- rle(flags)
  if (!any(runs$values)) return(0L)
  as.integer(max(runs$lengths[runs$values]))
}

# ------------------------------------------------------------
# Load and validate, without modifying source data
# ------------------------------------------------------------
f <- as.data.table(arrow::read_parquet(forecast_path))
assert_cols(f, c('report_number','publication_date','forecast_stage',
                 'state_code','commodity','crop_year','crop_year_start'), 'forecast')
f[, publication_date := as.Date(publication_date)]
f <- unique(f[commodity == 'wheat' & state_code %in% states,
              .(report_number, publication_date, forecast_stage, state_code,
                crop_year, crop_year_start)])
if (anyDuplicated(f, by = c('report_number','state_code','crop_year')))
  stop('Duplicated wheat forecast vintage keys')

w <- read_input(weather_path)
weights <- read_input(weights_path)
assert_cols(w, c('date','cell_id','rain_mm','tmax_c','tmin_c'), 'weather')
assert_cols(weights, c('state_code','cell_id','wheat_weight'), 'weights')
w[, `:=`(date = as.Date(date), cell_id = as.character(cell_id))]
weights[, `:=`(state_code = as.character(state_code),
               cell_id = as.character(cell_id),
               wheat_weight = as.numeric(wheat_weight))]
if (anyNA(w$date) || anyNA(w$cell_id) || anyNA(weights$cell_id))
  stop('Missing date/cell identifier in weather inputs')
if (anyDuplicated(w, by = c('date','cell_id')))
  stop('Weather input must be unique by date and cell_id')
if (anyDuplicated(weights, by = c('state_code','cell_id')))
  stop('Weights must be unique by state_code and cell_id')
if (any(!is.finite(weights$wheat_weight)) || any(weights$wheat_weight < 0))
  stop('Invalid wheat weights')
if (any(w$rain_mm < 0, na.rm = TRUE) ||
    any(w$tmax_c < w$tmin_c, na.rm = TRUE))
  stop('Invalid daily weather values')
weights <- weights[state_code %in% states & wheat_weight > 0]
if (!all(states %in% weights$state_code))
  stop('Missing positive wheat weights for at least one target state')
weights[, wheat_weight := wheat_weight / sum(wheat_weight), by = state_code]
if (!all(weights$cell_id %in% unique(w$cell_id)))
  stop('Some wheat-weight cells are absent from weather input')

# Expand cell weights to observed daily records only. Build a complete
# daily state calendar so missing weather days are not silently omitted.
joined <- merge(w, weights, by = 'cell_id', allow.cartesian = TRUE)
joined[, `:=`(valid_rain = is.finite(rain_mm),
              valid_temp = is.finite(tmax_c) & is.finite(tmin_c))]
state_daily <- joined[, .(
  rain_coverage = sum(wheat_weight[valid_rain]),
  temp_coverage = sum(wheat_weight[valid_temp]),
  rain_mm = weighted_mean_valid(rain_mm, wheat_weight),
  tmax_c = weighted_mean_valid(tmax_c, wheat_weight),
  tmin_c = weighted_mean_valid(tmin_c, wheat_weight),
  hot_fraction = sum(wheat_weight[valid_temp & tmax_c >= heat_threshold_c]),
  frost_fraction = sum(wheat_weight[valid_temp & tmin_c <= frost_threshold_c]),
  heavy_rain_fraction = sum(wheat_weight[valid_rain & rain_mm >= heavy_rain_threshold_mm])
), by = .(state_code, date)]
state_daily[rain_coverage < minimum_cell_coverage,
            c('rain_mm','heavy_rain_fraction') := .(NA_real_, NA_real_)]
state_daily[temp_coverage < minimum_cell_coverage,
            c('tmax_c','tmin_c','hot_fraction','frost_fraction') :=
              .(NA_real_, NA_real_, NA_real_, NA_real_)]
calendar <- CJ(state_code = states,
               date = seq(min(w$date), max(w$date), by = 'day'))
state_daily <- merge(calendar, state_daily, by = c('state_code','date'), all.x = TRUE)
setorder(state_daily, state_code, date)

# ------------------------------------------------------------
# Fixed pre-2020 daily climatology (descriptive reference only).
# Day-of-year uses month-day, excluding Feb 29 from the baseline.
# No 2020+ weather enters this baseline.
# ------------------------------------------------------------
state_daily[, `:=`(year = as.integer(format(date, '%Y')),
                   month_day = format(date, '%m-%d'))]
base <- state_daily[year >= baseline_start_year &
                      year <= baseline_end_year & month_day != '02-29']
base <- base[, .(
  baseline_rain_mm = if (sum(is.finite(rain_mm)) >= minimum_baseline_years)
    mean(rain_mm, na.rm = TRUE) else NA_real_,
  baseline_tmax_c = if (sum(is.finite(tmax_c)) >= minimum_baseline_years)
    mean(tmax_c, na.rm = TRUE) else NA_real_,
  baseline_tmin_c = if (sum(is.finite(tmin_c)) >= minimum_baseline_years)
    mean(tmin_c, na.rm = TRUE) else NA_real_,
  baseline_years_rain = sum(is.finite(rain_mm)),
  baseline_years_temp = sum(is.finite(tmax_c) & is.finite(tmin_c))
), by = .(state_code, month_day)]
state_daily <- merge(state_daily, base, by = c('state_code','month_day'), all.x = TRUE)
# Feb 29 uses Feb 28 baseline only, explicitly flagged.
state_daily[month_day == '02-29', c('baseline_rain_mm','baseline_tmax_c',
                                    'baseline_tmin_c') := {
                                      b <- base[state_code == .BY$state_code & month_day == '02-28']
                                      if (nrow(b) != 1L) list(NA_real_, NA_real_, NA_real_)
                                      else list(b$baseline_rain_mm, b$baseline_tmax_c, b$baseline_tmin_c)
                                    }, by = state_code]

# ------------------------------------------------------------
# Window features as of vintage date. No post-issue observations.
# Window start dates are crop-year based, not inferred from outcomes.
# Windows are descriptive, not claimed to be phenological stages.
# ------------------------------------------------------------
windows <- c('pre_sowing_jan_mar', 'autumn_apr_may',
             'winter_jun_aug', 'spring_sep_nov', 'calendar_ytd')
window_bounds <- function(crop_start, name) {
  switch(name,
         pre_sowing_jan_mar = as.Date(c(sprintf('%04d-01-01', crop_start),
                                        sprintf('%04d-03-31', crop_start))),
         autumn_apr_may = as.Date(c(sprintf('%04d-04-01', crop_start),
                                    sprintf('%04d-05-31', crop_start))),
         winter_jun_aug = as.Date(c(sprintf('%04d-06-01', crop_start),
                                    sprintf('%04d-08-31', crop_start))),
         spring_sep_nov = as.Date(c(sprintf('%04d-09-01', crop_start),
                                    sprintf('%04d-11-30', crop_start))),
         calendar_ytd = as.Date(c(sprintf('%04d-01-01', crop_start),
                                  sprintf('%04d-12-31', crop_start))))
}

build_window <- function(issue, state, crop_start, name) {
  bounds <- window_bounds(crop_start, name)
  available_through <- min(
    issue - weather_publication_lag_days,
    max(state_daily$date)
  )
  end <- min(bounds[2], available_through)
  scheduled_days <- as.integer(bounds[2] - bounds[1]) + 1L
  observed_days_possible <- max(0L, as.integer(end - bounds[1]) + 1L)
  result <- data.table(window = name, window_start = bounds[1],
                       window_scheduled_end = bounds[2], available_through = available_through,
                       observed_through = if (observed_days_possible > 0L) end else as.Date(NA),
                       scheduled_days = scheduled_days,
                       days_elapsed_as_of_issue = observed_days_possible,
                       window_complete_as_of_issue = end >= bounds[2])
  if (observed_days_possible == 0L) {
    return(cbind(result, data.table(rain_valid_days = 0L, temp_valid_days = 0L,
                                    rain_day_coverage = NA_real_, temp_day_coverage = NA_real_,
                                    rain_total_mm = NA_real_, rain_anomaly_mm = NA_real_,
                                    tmax_mean_c = NA_real_, tmax_anomaly_c = NA_real_,
                                    tmin_mean_c = NA_real_, hot_exposure_days = NA_real_,
                                    frost_exposure_days = NA_real_, heavy_rain_exposure_days = NA_real_,
                                    max_consecutive_dry_days = NA_integer_)))
  }
  d <- state_daily[state_code == state & date >= bounds[1] & date <= end]
  # Calendar must cover every possible date. Otherwise abort rather
  # than silently treating missing dates as zero rain.
  if (nrow(d) != observed_days_possible)
    stop('Daily calendar does not cover ', state, ' ', name, ' as of ', issue)
  nr <- sum(is.finite(d$rain_mm))
  nt <- sum(is.finite(d$tmax_c) & is.finite(d$tmin_c))
  rain_ok <- nr / observed_days_possible >= minimum_period_day_coverage
  temp_ok <- nt / observed_days_possible >= minimum_period_day_coverage
  # Missing rainfall breaks a dry spell; never infer dry days from NA.
  dry <- is.finite(d$rain_mm) & d$rain_mm < max_dry_spell_rain_mm
  rain_base_ok <- all(is.finite(d$baseline_rain_mm[is.finite(d$rain_mm)]))
  temp_base_ok <- all(is.finite(d$baseline_tmax_c[is.finite(d$tmax_c)]))
  cbind(result, data.table(
    rain_valid_days = nr, temp_valid_days = nt,
    rain_day_coverage = nr / observed_days_possible,
    temp_day_coverage = nt / observed_days_possible,
    rain_total_mm = if (rain_ok) sum(d$rain_mm, na.rm = TRUE) else NA_real_,
    rain_anomaly_mm = if (rain_ok && rain_base_ok)
      sum(d$rain_mm[is.finite(d$rain_mm)] -
            d$baseline_rain_mm[is.finite(d$rain_mm)]) else NA_real_,
    tmax_mean_c = if (temp_ok) mean(d$tmax_c, na.rm = TRUE) else NA_real_,
    tmax_anomaly_c = if (temp_ok && temp_base_ok)
      mean(d$tmax_c[is.finite(d$tmax_c)] -
             d$baseline_tmax_c[is.finite(d$tmax_c)]) else NA_real_,
    tmin_mean_c = if (temp_ok) mean(d$tmin_c, na.rm = TRUE) else NA_real_,
    hot_exposure_days = if (temp_ok) sum(d$hot_fraction, na.rm = TRUE) else NA_real_,
    frost_exposure_days = if (temp_ok) sum(d$frost_fraction, na.rm = TRUE) else NA_real_,
    heavy_rain_exposure_days = if (rain_ok)
      sum(d$heavy_rain_fraction, na.rm = TRUE) else NA_real_,
    max_consecutive_dry_days = if (rain_ok) max_run(dry) else NA_integer_
  ))
}

rows <- vector('list', nrow(f) * length(windows))
k <- 0L
for (i in seq_len(nrow(f))) {
  for (name in windows) {
    k <- k + 1L
    x <- build_window(f$publication_date[i], f$state_code[i],
                      f$crop_year_start[i], name)
    rows[[k]] <- cbind(f[i], x)
  }
}
features_long <- rbindlist(rows, use.names = TRUE, fill = TRUE)

# Critical as-of audit, including the conservative availability lag.
if (any(features_long$observed_through >
        features_long$publication_date - weather_publication_lag_days,
        na.rm = TRUE)) stop('FUTURE LEAKAGE: observed_through exceeds cutoff')
if (any(features_long$rain_day_coverage > 1 | features_long$temp_day_coverage > 1,
        na.rm = TRUE)) stop('Invalid period coverage')
if (anyDuplicated(features_long,
                  by = c('report_number','state_code','crop_year','window')))
  stop('Duplicated feature keys')

# Wide features for model-ready joins. Retain long audit as primary.
measure_cols <- c('rain_total_mm','rain_anomaly_mm','tmax_mean_c',
                  'tmax_anomaly_c','tmin_mean_c','hot_exposure_days','frost_exposure_days',
                  'heavy_rain_exposure_days','max_consecutive_dry_days',
                  'rain_day_coverage','temp_day_coverage','window_complete_as_of_issue')
features_wide <- dcast(features_long,
                       report_number + publication_date + forecast_stage + state_code + crop_year +
                         crop_year_start ~ window,
                       value.var = measure_cols)

fwrite(features_long, file.path(output_dir, 'wheat_weather_features_long_v1.csv'))
fwrite(features_wide, file.path(output_dir, 'wheat_weather_features_wide_v1.csv'))
arrow::write_parquet(features_long, file.path(derived_dir,
                                              'wheat_weather_features_long_v1.parquet'))
arrow::write_parquet(features_wide, file.path(derived_dir,
                                              'wheat_weather_features_wide_v1.parquet'))

coverage <- features_long[, .(
  vintages = .N,
  rain_feature_available = sum(is.finite(rain_total_mm)),
  temp_feature_available = sum(is.finite(tmax_mean_c)),
  complete_windows = sum(window_complete_as_of_issue)
), by = .(state_code, forecast_stage, window)]
fwrite(coverage, file.path(output_dir, 'wheat_weather_feature_coverage_v1.csv'))

saveRDS(list(
  version = 'v1', weather_path = weather_path, weights_path = weights_path,
  weather_publication_lag_days = weather_publication_lag_days,
  baseline_start_year = baseline_start_year,
  baseline_end_year = baseline_end_year,
  minimum_baseline_years = minimum_baseline_years,
  minimum_cell_coverage = minimum_cell_coverage,
  minimum_period_day_coverage = minimum_period_day_coverage,
  thresholds = list(heat_threshold_c = heat_threshold_c,
                    frost_threshold_c = frost_threshold_c,
                    heavy_rain_threshold_mm = heavy_rain_threshold_mm,
                    max_dry_spell_rain_mm = max_dry_spell_rain_mm),
  warnings = c('Weather publication lag is an assumption pending source audit.',
               'Crop weights must be validated as historical issue-date available.',
               'These are calendar windows, not crop-stage-specific phenology.',
               'No future realised weather is used as a predictor.'),
  coverage = coverage
), file.path(derived_dir, 'wheat_weather_feature_provenance_v1.rds'), compress = 'xz')

cat('\nWHEAT WEATHER FEATURE BUILD COMPLETE\n')
cat('Forecast vintages:', nrow(f), ' Window rows:', nrow(features_long), '\n')
print(coverage)
