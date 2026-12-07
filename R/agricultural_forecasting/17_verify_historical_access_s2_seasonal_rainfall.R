# ============================================================
# 17_verify_historical_access_s2_seasonal_rainfall.R
# Retrospective ACCESS-S2 calibrated March ensemble, April-June rainfall
# Prequential verification at one WA wheat cell, against NASA POWER.
# Run from repository root after 14-16. R packages: data.table, arrow,
# ncdf4, scoringRules, digest. Never substitutes missing forecasts.
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(ncdf4)
  library(scoringRules)
  library(digest)
})

# Explicit experimental scope; initial pilot is ONE year. After it passes,
# set pilot_only <- FALSE for the complete eligible history.
pilot_only <- FALSE
pilot_year <- 2015L
candidate_years <- 1991:2018
minimum_baseline_years <- 20L
baseline_start_year <- 1990L
cell_id <- 'WA_g0007_0017'
target_lat <- -30.75
target_lon <- 117.1875
members <- sprintf('e%02d', 1:3)
max_attempts <- 3L
request_pause_seconds <- 0.2

root <- file.path('data-raw', 'agricultural_forecasting')
weather_path <- file.path(root, 'weather', 'daily_weather_cells.parquet')
inventory_path <- file.path(
  'tables',
  'agricultural_forecasting',
  'access_s2_monthly_pr_dataset_inventory_v1.csv'
)
out_dir <- file.path('tables', 'agricultural_forecasting')
cache_dir <- file.path(root, 'access_s2_point_cache')
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
for (p in c(weather_path, inventory_path))
  if (!file.exists(p))
    stop('Missing input: ', p)
base_url <- 'https://thredds.nci.org.au/thredds/dodsC/'

inventory <- fread(inventory_path)
stopifnot(all(c('name', 'path') %in% names(inventory)))
if (anyDuplicated(inventory, by = 'path'))
  stop('Duplicate inventory paths')

# Precompute observed seasonal totals, including all dates and missingness.
w <- as.data.table(arrow::read_parquet(weather_path, col_select = c('cell_id', 'date', 'rain_mm')))
target_cell_id <- cell_id
w <- w[cell_id == target_cell_id]
w[, date := as.Date(date)]
if (anyDuplicated(w, by = 'date'))
  stop('Duplicate observed cell/day')
get_observed <- function(year) {
  start <- as.Date(sprintf('%04d-04-01', year))
  end <- as.Date(sprintf('%04d-06-30', year))
  d <- w[date >= start & date <= end]
  expected <- seq(start, end, by = 'day')
  if (nrow(d) != length(expected) ||
      !isTRUE(all(sort(as.Date(d$date)) == expected)) ||
      anyNA(d$rain_mm) || any(d$rain_mm < 0))
    stop('Incomplete observed April-June rainfall in ', year)
  sum(d$rain_mm)
}
obs_years <- baseline_start_year:max(candidate_years)
obs <- data.table(year = obs_years,
                  observed_mm = vapply(obs_years, get_observed, numeric(1)))

month_start <- function(d)
  as.Date(format(d, '%Y-%m-01'))
month_days <- function(d)
  as.integer(seq(d, by = 'month', length.out = 2L)[2L] - d)

# For a March 1 forecast, the seasonal lagged ensemble is the 1st of
# March and eight preceding calendar days, each with e01-e03.
forecast_manifest <- function(year) {
  reference <- as.Date(sprintf('%04d-03-01', year))
  # ACCESS-S2 March seasonal hindcast initialisation calendar.
  # February 29 is excluded, including in leap years.
  dates <- c(as.Date(sprintf("%04d-02-%02d", year, 21:28)), as.Date(sprintf("%04d-03-01", year)))
  x <- CJ(initialisation = dates, member = members)
  x[, `:=`(
    year = year,
    reference_date = reference,
    filename = sprintf(
      'maq5_pr_%s_%s.nc',
      format(initialisation, '%Y%m%d'),
      member
    )
  )]
  x <- merge(x, inventory[, .(filename = name, path)], by = 'filename', all.x =
               TRUE)
  if (nrow(x) != 27L || anyNA(x$path) ||
      anyDuplicated(x, by = c('initialisation', 'member')) ||
      any(!grepl('/hindcast/calibrated/atmos/pr/monthly/', x$path, fixed =
                 TRUE)) ||
      any(!endsWith(x$path, paste0('/', x$member, '/', x$filename))))
    stop('Incomplete 27-member calibrated inventory for ', year)
  setorder(x, initialisation, member)
  x
}

# A cached point record is revalidated on read. No whole-grid downloads.
extract_member <- function(x) {
  target_months <- as.Date(sprintf('%04d-%02d-01', x$year, c(4, 5, 6)))
  path <- file.path(cache_dir,
                    sprintf(
                      'pr_%s_%s_%s.csv',
                      format(x$initialisation, '%Y%m%d'),
                      x$member,
                      cell_id
                    ))
  if (file.exists(path)) {
    d <- fread(path)
    d[, valid_month := as.Date(valid_month)]
  } else {
    url <- paste0(base_url, x$path)
    d <- NULL
    last_error <- ''
    for (attempt in seq_len(max_attempts)) {
      d <- tryCatch({
        nc <- ncdf4::nc_open(url)
        on.exit(ncdf4::nc_close(nc), add = TRUE)
        dims <- vapply(nc$var$pr$dim, function(z)
          z$name, character(1))
        if (!identical(dims, c('lon', 'lat', 'time')))
          stop('Unexpected dimensions')
        units <- ncdf4::ncatt_get(nc, 'pr', 'units')
        if (!isTRUE(units$hasatt) || units$value != 'mm day-1')
          stop('Unexpected precipitation units')
        time_units <- nc$dim$time$units
        origin <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$',
                      '\\1',
                      time_units)
        if (!grepl('^days since ', time_units) ||
            is.na(as.Date(origin)))
          stop('Unsupported time origin')
        times <- as.Date(origin) + as.numeric(nc$dim$time$vals)
        idx <- match(target_months, month_start(times))
        if (anyNA(idx) || anyDuplicated(month_start(times)))
          stop('Missing/duplicate forecast-valid months')
        lon <- nc$dim$lon$vals
        lat <- nc$dim$lat$vals
        ilon <- which.min(abs(lon - target_lon))
        ilat <- which.min(abs(lat - target_lat))
        if (abs(lon[ilon] - target_lon) > 0.051 ||
            abs(lat[ilat] - target_lat) > 0.051)
          stop('Grid location mismatch')
        rates <- vapply(idx, function(ti)
          as.numeric(ncdf4::ncvar_get(
            nc,
            'pr',
            start =
              c(ilon, ilat, ti),
            count = c(1L, 1L, 1L)
          )), numeric(1))
        if (any(!is.finite(rates)) ||
            any(rates < 0) || any(rates >= 1e19))
          stop('Invalid forecast rainfall')
        data.table(
          valid_month = target_months,
          rate_mm_day = rates,
          monthly_mm = rates * vapply(target_months, month_days, integer(1)),
          grid_lat = lat[ilat],
          grid_lon = lon[ilon]
        )
      }, error = function(e) {
        last_error <<- conditionMessage(e)
        NULL
      })
      if (!is.null(d))
        break
      if (attempt < max_attempts)
        Sys.sleep(3 * attempt)
    }
    if (is.null(d))
      stop('Failed ', x$filename, ': ', last_error)
    tmp <- paste0(path, '.part')
    fwrite(d, tmp)
    if (!file.rename(tmp, path))
      stop('Cannot promote point cache')
    Sys.sleep(request_pause_seconds)
  }
  if (
    nrow(d) != 3L ||
    !isTRUE(all(
      sort(as.Date(d$valid_month)) == as.Date(target_months)
    )) ||
    any(!is.finite(d$monthly_mm)) ||
    any(d$monthly_mm < 0)
  ) {
    stop("Invalid cached/remote point record: ", path)
  }
  d[, `:=`(
    year = x$year,
    reference_date = x$reference_date,
    initialisation = x$initialisation,
    member = x$member,
    source_path = x$path,
    cache_file = path,
    cache_sha256 = digest::digest(
      file = path,
      algo = 'sha256',
      serialize = FALSE
    )
  )]
  d
}

# Strictly pre-issue reference; 20 prior seasons available starting 2010.
years <- candidate_years[candidate_years - baseline_start_year >= minimum_baseline_years]
if (pilot_only) {
  if (!pilot_year %in% years)
    stop('Pilot year ineligible for baseline')
  years <- pilot_year
  message('PILOT ONLY: ', pilot_year, ' (27 point extractions)')
}
all_members <- list()
all_scores <- list()
k <- 0L
for (year in years) {
  manifest <- forecast_manifest(year)
  monthly <- rbindlist(lapply(seq_len(nrow(manifest)), function(i) {
    k <<- k + 1L
    message('ACCESS-S2 [',
            k,
            '/',
            length(years) * 27L,
            '] ',
            manifest$filename[i])
    extract_member(manifest[i])
  }))
  if (nrow(monthly) != 81L || anyDuplicated(monthly, by = c('initialisation', 'member', 'valid_month')))
    stop('Incomplete monthly ensemble ', year)
  seasonal <- monthly[, .(forecast_mm = sum(monthly_mm)), by = .(year, reference_date, initialisation, member)]
  if (nrow(seasonal) != 27L)
    stop('Incomplete seasonal ensemble ', year)
  seasonal[, cell_id := cell_id]
  all_members[[length(all_members) + 1L]] <- seasonal
  # Avoid data.table name shadowing: the explicit base-year selection below
  # uses an ordinary vector to make the temporal rule unambiguous.
  baseline <- obs$observed_mm[obs$year < year &
                                obs$year >= baseline_start_year]
  if (length(baseline) < minimum_baseline_years)
    stop('Insufficient pre-issue baseline')
  y <- obs$observed_mm[match(year, obs$year)]
  a <- as.numeric(scoringRules::crps_sample(y = y, dat = seasonal$forecast_mm))
  b <- as.numeric(scoringRules::crps_sample(y = y, dat = baseline))
  if (!is.finite(a) || !is.finite(b) || b <= 0)
    stop('Invalid CRPS')
  q20 <- as.numeric(quantile(baseline, 0.2, names = FALSE))
  med <- median(baseline)
  all_scores[[length(all_scores) + 1L]] <- data.table(
    year = year,
    reference_date = as.Date(sprintf('%04d-03-01', year)),
    cell_id = cell_id,
    n_members = nrow(seasonal),
    n_climatology = length(baseline),
    observed_mm = y,
    ensemble_mean_mm = mean(seasonal$forecast_mm),
    climatology_mean_mm = mean(baseline),
    crps_access_mm = a,
    crps_climatology_mm = b,
    crps_skill_case = 1 - a / b,
    lower_quintile_threshold_mm = q20,
    forecast_prob_lower_quintile = mean(seasonal$forecast_mm < q20),
    observed_lower_quintile = as.integer(y < q20),
    forecast_prob_below_median = mean(seasonal$forecast_mm < med),
    observed_below_median = as.integer(y < med)
  )
}
ensemble <- rbindlist(all_members)
scores <- rbindlist(all_scores)
# Aggregate CRPS skill is based on means of proper scores, NOT the mean
# of individual case skill ratios.
summary <- scores[, .(
  n_years = .N,
  mean_crps_access = mean(crps_access_mm),
  mean_crps_climatology = mean(crps_climatology_mm),
  aggregate_crps_skill = 1 - mean(crps_access_mm) / mean(crps_climatology_mm),
  lower_quintile_brier = mean((
    forecast_prob_lower_quintile - observed_lower_quintile
  )^2),
  lower_quintile_climatology_brier = mean((0.2 - observed_lower_quintile)^2)
)]
# PIT/reliability require many forecast cases; save inputs, but do not
# interpret those diagnostics from a one-year pilot.
suffix <- if (pilot_only) {
  "pilot_v1"
} else {
  "multiyear_v1"
}
fwrite(ensemble, file.path(
  out_dir,
  paste0('access_s2_march_wa_ensemble_', suffix, '.csv')
))
fwrite(scores, file.path(out_dir, paste0(
  'access_s2_march_wa_scores_', suffix, '.csv'
)))
fwrite(summary, file.path(
  out_dir,
  paste0('access_s2_march_wa_summary_', suffix, '.csv')
))
cat('\nACCESS-S2 HISTORICAL VERIFICATION COMPLETE\n')
print(summary)
cat('Retrospective hindcasts only; no historical farmer-facing skill claim.\n')
