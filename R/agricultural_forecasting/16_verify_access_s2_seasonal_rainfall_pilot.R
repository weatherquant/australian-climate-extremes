# ============================================================
# 16_verify_access_s2_seasonal_rainfall_pilot.R
# One-case ACCESS-S2 hindcast verification against NASA POWER
# Run from repository root after script 15.
# Packages: data.table, arrow, scoringRules
# No synthetic observations or hindsight climatological baseline.
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(scoringRules)
})
weather_path <- file.path('data-raw',
                          'agricultural_forecasting',
                          'weather',
                          'daily_weather_cells.parquet')
ensemble_path <- file.path(
  'tables',
  'agricultural_forecasting',
  'access_s2_201503_wa_seasonal_27member_v1.csv'
)
out_dir <- file.path('tables', 'agricultural_forecasting')
for (p in c(weather_path, ensemble_path))
  if (!file.exists(p))
    stop('Missing input: ', p)

cell <- 'WA_g0007_0017'
start_date <- as.Date('2015-04-01')
end_date <- as.Date('2015-06-30')
reference_date <- as.Date('2015-03-01')
baseline_years <- 1990:2014

# Read only the relevant weather columns, then subset this cell.
w <- as.data.table(arrow::read_parquet(weather_path, col_select = c('cell_id', 'date', 'rain_mm')))
w[, date := as.Date(date)]
w <- w[cell_id == cell]
if (anyDuplicated(w, by = 'date'))
  stop('Duplicate weather dates')
if (any(w$rain_mm < 0, na.rm = TRUE))
  stop('Negative rainfall in NASA POWER archive')

get_total <- function(year) {
  first <- as.Date(sprintf('%04d-04-01', year))
  last <- as.Date(sprintf('%04d-06-30', year))
  d <- w[date >= first & date <= last]
  expected <- seq(first, last, by = 'day')
  if (nrow(d) != length(expected) ||
      !isTRUE(all(sort(as.Date(d$date)) == as.Date(expected))) ||
      anyNA(d$rain_mm)) {
    stop("Incomplete observed April-June rainfall for ", year)
  }
  sum(d$rain_mm)
}
observed_mm <- get_total(2015L)
climatology <- data.table(year = baseline_years,
                          seasonal_rain_mm = vapply(baseline_years, get_total, numeric(1)))
if (nrow(climatology) != 25L || anyNA(climatology$seasonal_rain_mm))
  stop('Incomplete pre-2015 climatology')

ens <- fread(ensemble_path)
required <- c('reference_date',
              'cell_id',
              'initialisation',
              'member',
              'seasonal_rain_mm')
if (!all(required %in% names(ens)))
  stop('Ensemble missing columns: ', paste(setdiff(required, names(ens)), collapse =
                                             ', '))
ens[, `:=`(
  reference_date = as.Date(reference_date),
  initialisation = as.Date(initialisation)
)]
if (nrow(ens) != 27L ||
    anyDuplicated(ens, by = c('initialisation', 'member')) ||
    uniqueN(ens$cell_id) != 1L || ens$cell_id[1L] != cell ||
    any(ens$reference_date != reference_date) ||
    any(!is.finite(ens$seasonal_rain_mm)) ||
    any(ens$seasonal_rain_mm < 0))
  stop('Invalid 27-member forecast ensemble')
if (any(ens$initialisation > reference_date))
  stop('Forecast initialisation after reference date')

# Proper empirical-ensemble CRPS, lower is better.
# The same observed value is used for both forecasts.
crps_access <- as.numeric(scoringRules::crps_sample(y = observed_mm, dat =
                                                      ens$seasonal_rain_mm))
crps_clim <- as.numeric(scoringRules::crps_sample(y = observed_mm, dat =
                                                    climatology$seasonal_rain_mm))
if (!is.finite(crps_access) ||
    !is.finite(crps_clim) || crps_clim <= 0)
  stop('Invalid CRPS calculation')

# Pre-issue climatological thresholds. These are empirical probabilities
# from 27 members; no fitted density/log score from one case.
median_threshold <- median(climatology$seasonal_rain_mm)
lower_quintile_threshold <- as.numeric(quantile(
  climatology$seasonal_rain_mm,
  probs = 0.2,
  names = FALSE
))
result <- data.table(
  cell_id = cell,
  reference_date = reference_date,
  target_start = start_date,
  target_end = end_date,
  observed_days = 91L,
  observed_rain_mm = observed_mm,
  n_members = nrow(ens),
  ensemble_mean_mm = mean(ens$seasonal_rain_mm),
  ensemble_median_mm = median(ens$seasonal_rain_mm),
  ensemble_sd_mm = sd(ens$seasonal_rain_mm),
  climatology_first_year = min(baseline_years),
  climatology_last_year = max(baseline_years),
  climatology_n = nrow(climatology),
  climatology_mean_mm = mean(climatology$seasonal_rain_mm),
  climatology_median_mm = median_threshold,
  climatology_lower_quintile_mm = lower_quintile_threshold,
  forecast_prob_below_median = mean(ens$seasonal_rain_mm <
                                      median_threshold),
  forecast_prob_below_quintile = mean(ens$seasonal_rain_mm <
                                        lower_quintile_threshold),
  observed_below_median = observed_mm < median_threshold,
  observed_below_quintile = observed_mm < lower_quintile_threshold,
  crps_access_mm = crps_access,
  crps_climatology_mm = crps_clim,
  crps_skill_fraction = 1 - crps_access / crps_clim
)

fwrite(result,
       file.path(out_dir, 'access_s2_201503_wa_one_case_verification_v1.csv'))
fwrite(
  climatology,
  file.path(out_dir, 'access_s2_201503_wa_preissue_climatology_v1.csv')
)
cat('\nACCESS-S2 ONE-CASE VERIFICATION COMPLETE\n')
print(result[, .(
  observed_rain_mm,
  ensemble_mean_mm,
  climatology_mean_mm,
  crps_access_mm,
  crps_climatology_mm,
  crps_skill_fraction,
  forecast_prob_below_median,
  forecast_prob_below_quintile
)])
cat('CAUTION: one retrospective hindcast case cannot establish reliability, skill,\n')
cat('or historical agricultural decision value. NASA POWER is retrospective.\n')
