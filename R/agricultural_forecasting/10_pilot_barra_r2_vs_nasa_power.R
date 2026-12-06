# ============================================================
# 10_pilot_barra_r2_vs_nasa_power.R
# Three-location BARRA-R2 / NASA POWER daily comparison
# Run from repository root. R packages: data.table, arrow, curl, xml2, digest
# Pilot: June 2022. No national acquisition, no simulated observations.
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(curl)
  library(xml2)
  library(digest)
})

# NCI documentation: https://opus.nci.org.au/spaces/NDP/pages/264241166/BOM+BARRA2+ob53
# Variable metadata: https://opus.nci.org.au/spaces/NDP/pages/338002591/BARRA2+Parameter+Descriptions
# Catalog entries, rather than guessed filenames, are used for downloads.
month <- '202206'
start_date <- as.Date('2022-06-01')
end_date <- as.Date('2022-06-30')
cell_ids <- c('WA_g0007_0017', 'SA_g0041_0011', 'NSW_g0055_0010')
raw_dir <- file.path('data-raw',
                     'agricultural_forecasting',
                     'weather',
                     'barra_r2_pilot_raw')
out_dir <- file.path('tables', 'agricultural_forecasting')
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
geo_path <- file.path(out_dir, 'independent_wheat_geography_provenance_v1.csv')
nasa_path <- file.path('data-raw',
                       'agricultural_forecasting',
                       'weather',
                       'daily_weather_cells.parquet')
if (!file.exists(geo_path) || !file.exists(nasa_path))
  stop('Missing wheat geography provenance or NASA POWER Parquet input')
geo <- fread(geo_path)
required_geo <- c('cell_id', 'longitude', 'latitude')
if (!all(required_geo %in% names(geo)))
  stop(
    'Geography file missing ',
    paste(setdiff(required_geo, names(geo)), collapse = ', '),
    '. Inspect names(fread(geo_path)) and use the coordinate-bearing provenance file.'
  )
geo <- unique(geo[cell_id %in% cell_ids, ..required_geo])
if (nrow(geo) != 3L || anyDuplicated(geo$cell_id) ||
    any(!is.finite(geo$longitude) | !is.finite(geo$latitude)))
  stop('Pilot cells have missing or duplicate coordinates')
geo[, pilot_order := match(cell_id, cell_ids)]
setorder(geo, pilot_order)
geo[, pilot_order := NULL]

# The NCI archive is organised by variable and month. Confirm each
# requested daily file in the live THREDDS XML catalog before retrieval.
base <- 'https://thredds.nci.org.au/thredds'
folder <- 'ob53/output/reanalysis/AUS-11/BOM/ERA5/historical/hres/BARRA-R2/v1/day'
vars <- data.table(
  variable = c('pr', 'tasmax', 'tasmin'),
  output = c('barra_rain_mm', 'barra_tmax_c', 'barra_tmin_c')
)
fetch_text <- function(url) {
  h <- curl::new_handle(
    timeout = 90,
    connecttimeout = 20,
    failonerror = TRUE
  )
  rawToChar(curl::curl_fetch_memory(url, handle = h)$content)
}
# Do not silently replace missing files with a different version or period.
resolve_dataset <- function(variable, ym) {
  catalog <- sprintf('%s/catalog/%s/%s/latest/catalog.xml',
                     base,
                     folder,
                     variable)
  doc <- xml2::read_xml(fetch_text(catalog))
  nodes <- xml2::xml_find_all(doc, "//*[local-name()='dataset'][@urlPath]")
  paths <- xml2::xml_attr(nodes, 'urlPath')
  # Strictly require the exact requested month, frequency and variable.
  suffix <- paste0('_day_', ym, '-', ym, '.nc')
  found <- paths[grepl(paste0('^', variable, '_'), basename(paths)) &
                   endsWith(paths, suffix)]
  if (length(found) != 1L)
    stop(
      'Cannot resolve unique BARRA-R2 file for ',
      variable,
      ' ',
      ym,
      ' (found ',
      length(found),
      '). Catalog: ',
      catalog
    )
  list(
    path = found,
    url = paste0(base, '/ncss/grid/', found),
    catalog = catalog
  )
}

# NCSS grid-as-point CSV response. All files cached and checksummed.
# Units and temporal metadata are explicitly checked before comparison.
get_point <- function(cell, variable, ym) {
  ds <- resolve_dataset(variable, ym)
  query <- paste0(
    '?var=',
    variable,
    '&latitude=',
    sprintf('%.6f', cell$latitude),
    '&longitude=',
    sprintf('%.6f', cell$longitude),
    '&time_start=',
    format(start_date, '%Y-%m-%d'),
    'T00%3A00%3A00Z',
    '&time_end=',
    format(end_date, '%Y-%m-%d'),
    'T23%3A59%3A59Z',
    '&accept=csv'
  )
  url <- paste0(ds$url, query)
  path <- file.path(raw_dir, sprintf('%s_%s_%s.csv', cell$cell_id, variable, ym))
  if (!file.exists(path)) {
    tmp <- paste0(path, '.part')
    if (file.exists(tmp))
      unlink(tmp)
    h <- curl::new_handle(
      timeout = 180,
      connecttimeout = 30,
      failonerror = TRUE
    )
    curl::curl_download(url, tmp, handle = h, quiet = TRUE)
    if (file.info(tmp)$size < 40)
      stop('Suspiciously short response: ', url)
    if (!file.rename(tmp, path))
      stop('Could not promote ', tmp)
    Sys.sleep(1)
  }
  d <- tryCatch(
    fread(path),
    error = function(e)
      stop('Invalid NCSS CSV: ', path, ' ', conditionMessage(e))
  )
  # NCSS point CSV commonly has time and a variable column, with a
  # station identifier and coordinate fields. Inspect rather than guess.
  time_name <- grep("^time", names(d), ignore.case = TRUE, value = TRUE)
  if (length(time_name) != 1L)
    stop('No unique time column in ',
         path,
         ': ',
         paste(names(d), collapse = ', '))
  value_name <- names(d)[grepl(paste0('^', variable, '($|\\[|\\.)'), names(d))]
  if (length(value_name) != 1L)
    stop('No unique ',
         variable,
         ' value column in ',
         path,
         ': ',
         paste(names(d), collapse = ', '))
  raw_times <- as.character(d[[time_name]])
  dates <- as.Date(substr(raw_times, 1L, 10L))
  if (anyNA(dates))
    stop('Invalid date in ', path)
  value <- suppressWarnings(as.numeric(d[[value_name]]))
  if (anyNA(value))
    stop('Missing/non-numeric BARRA values in ', path)
  # BARRA2 parameter descriptions: pr is kg m-2 s-1 (mm/s),
  # tasmax/tasmin are Kelvin. Daily pr is a mean rate: multiply by 86400.
  converted <- switch(
    variable,
    pr = value * 86400,
    tasmax = value - 273.15,
    tasmin = value - 273.15
  )
  if (any(!is.finite(converted)))
    stop('Nonfinite BARRA values in ', path)
  if (variable == 'pr' &&
      any(converted < -1e-6))
    stop('Negative BARRA rain')
  if (variable != 'pr' && any(converted < -80 | converted > 70))
    stop('Implausible BARRA temperature; check units: ', path)
  result <- data.table(cell_id = cell$cell_id,
                       date = dates,
                       value = converted)
  if (anyDuplicated(result, by = c('cell_id', 'date')))
    stop('Unexpected multiple BARRA time steps per date: ', path)
  expected <- seq(start_date, end_date, by = 'day')
  if (nrow(result) != length(expected) ||
      !isTRUE(all(as.Date(result$date[order(result$date)]) ==
                  as.Date(expected)))) {
    stop('Incomplete daily coverage in ', path)
  }
  list(
    data = result,
    audit = data.table(
      cell_id = cell$cell_id,
      variable = variable,
      raw_file = path,
      sha256 = digest::digest(
        file = path,
        algo = 'sha256',
        serialize = FALSE
      ),
      dataset_path = ds$path,
      request_url = url,
      rows = nrow(result),
      first_date = min(dates),
      last_date = max(dates)
    )
  )
}

records <- list()
audits <- list()
k <- 0L
for (i in seq_len(nrow(geo)))
  for (j in seq_len(nrow(vars))) {
    k <- k + 1L
    message('BARRA-R2 pilot [', k, '/9] ', geo$cell_id[i], ' ', vars$variable[j])
    r <- get_point(geo[i], vars$variable[j], month)
    setnames(r$data, 'value', vars$output[j])
    records[[k]] <- r$data
    audits[[k]] <- r$audit
  }
# Combine locations within each meteorological variable first.

rain <- rbindlist(records[c(1, 4, 7)])
tmax <- rbindlist(records[c(2, 5, 8)])
tmin <- rbindlist(records[c(3, 6, 9)])

# Then join the three meteorological variables.

barra <- merge(rain, tmax, by = c("cell_id", "date"), all = TRUE)

barra <- merge(barra, tmin, by = c("cell_id", "date"), all = TRUE)

# Validate the completed dataset.

if (nrow(barra) != 90L ||
    anyNA(barra) ||
    anyDuplicated(barra, by = c("cell_id", "date"))) {
  stop("Incomplete merged BARRA pilot")
}
if (any(barra$barra_tmax_c < barra$barra_tmin_c))
  stop('BARRA Tmax below Tmin; inspect daily definitions')
nasa <- as.data.table(arrow::read_parquet(
  nasa_path,
  col_select = c('cell_id', 'date', 'rain_mm', 'tmax_c', 'tmin_c')
))
nasa[, date := as.Date(date)]
nasa <- nasa[cell_id %in% cell_ids &
               date >= start_date & date <= end_date]
comparison <- merge(barra, nasa, by = c('cell_id', 'date'), all = FALSE)
if (nrow(comparison) != nrow(barra))
  stop('Missing matching NASA dates')
comparison[, `:=`(
  rain_difference_mm = barra_rain_mm - rain_mm,
  tmax_difference_c = barra_tmax_c - tmax_c,
  tmin_difference_c = barra_tmin_c - tmin_c
)]
summary <- comparison[, .(
  days = .N,
  barra_rain_total_mm = sum(barra_rain_mm),
  nasa_rain_total_mm = sum(rain_mm),
  rain_bias_mm_per_day = mean(rain_difference_mm),
  rain_mae_mm_per_day = mean(abs(rain_difference_mm)),
  tmax_bias_c = mean(tmax_difference_c),
  tmax_mae_c = mean(abs(tmax_difference_c)),
  tmin_bias_c = mean(tmin_difference_c),
  tmin_mae_c = mean(abs(tmin_difference_c))
), by = cell_id]
fwrite(comparison,
       file.path(out_dir, 'barra_r2_nasa_inland_daily_pilot_v1.csv'))

fwrite(summary,
       file.path(out_dir, 'barra_r2_nasa_inland_summary_v1.csv'))

fwrite(
  rbindlist(audits),
  file.path(out_dir, 'barra_r2_inland_acquisition_audit_v1.csv')
)
cat('\nBARRA-R2 THREE-LOCATION PILOT COMPLETE\n')
print(summary)
cat('CAUTION: BARRA daily data are UTC-based; NASA POWER uses local solar time.\n')
cat('Daily differences are exploratory until time-boundary conventions are harmonised.\n')
