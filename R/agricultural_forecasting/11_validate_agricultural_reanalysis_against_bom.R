# ============================================================
# 11_validate_agricultural_reanalysis_against_bom.R
# Strict (Y) and expanded (Y/N) station comparisons, June 2022.
# Run from repository root after scripts 10 and 12.
# Requires data.table. Never modifies original observations.
# ============================================================
suppressPackageStartupMessages(library(data.table))
root <- file.path('data-raw', 'agricultural_forecasting', 'weather')
table_dir <- file.path('tables', 'agricultural_forecasting')
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
metadata_file <- file.path(root, 'bom_station_validation_metadata_v1.csv')
obs_file <- file.path(root, 'bom_station_validation_daily_v1.csv')
mapping_file <- file.path(root, 'bom_station_cell_mapping_v1.csv')
barra_files <- file.path(
  table_dir,
  c(
    'barra_r2_nasa_three_cell_daily_pilot_v1.csv',
    'barra_r2_nasa_inland_daily_pilot_v1.csv'
  )
)
paths <- c(metadata_file, obs_file, mapping_file, barra_files)
if (any(!file.exists(paths)))
  stop('Missing input(s): ', paste(paths[!file.exists(paths)], collapse =
                                     ', '))
read_ids <- function(path) {
  d <- data.table::fread(path, colClasses = list(character = "station_id"))
  
  if (!"station_id" %in% names(d)) {
    stop("Missing station_id in ", path)
  }
  
  # Restore canonical six-digit BOM station identifiers.
  # Handles both 008297 and 8297.
  
  ids <- trimws(as.character(d$station_id))
  
  if (anyNA(ids) || any(!grepl("^[0-9]{1,6}$", ids))) {
    stop("Invalid BOM station identifiers in ", path)
  }
  
  d[, station_id := sprintf("%06d", as.integer(ids))]
  
  return(d)
}
meta <- read_ids(metadata_file)
obs <- read_ids(obs_file)
map <- read_ids(mapping_file)
require_cols <- function(x, cols, label) {
  missing <- setdiff(cols, names(x))
  if (length(missing))
    stop(label, ' missing: ', paste(missing, collapse = ', '))
}
require_cols(
  meta,
  c(
    'station_id',
    'station_name',
    'latitude',
    'longitude',
    'source_url'
  ),
  'metadata'
)
require_cols(map,
             c('station_id', 'cell_id', 'approved', 'match_note'),
             'mapping')
variables <- c('rain', 'tmax', 'tmin')
require_cols(obs, c('station_id', 'date', unlist(lapply(variables, function(v)
  c(
    paste0(v, '_raw_value'),
    paste0(v, '_quality'),
    paste0(v, '_accumulation_days')
  )))), 'observations')
for (x in list(meta, obs, map)) {
  if (anyNA(x$station_id) || any(!grepl('^[0-9]{6}$', x$station_id)))
    stop('Station identifiers must retain six digits, including leading zeroes')
}
if (anyDuplicated(meta, by = 'station_id') ||
    anyDuplicated(obs, by = c('station_id', 'date')) ||
    anyDuplicated(map, by = c('station_id', 'cell_id')))
  stop('Duplicate input keys')
if (anyNA(meta$latitude) ||
    anyNA(meta$longitude))
  stop('Missing station coordinates')
if (any(!map$station_id %in% meta$station_id))
  stop('Unknown mapped station')
if (anyNA(map$approved))
  stop('Missing mapping approval')
# Explicit approval is required. Do not silently approve regional matches.
map <- map[approved == TRUE]
if (!nrow(map))
  stop('No approved station-cell mappings. Review and approve mapping CSV first.')
if (anyNA(map$match_note) || any(!nzchar(trimws(map$match_note))))
  stop('Approved mapping requires a documented match_note')
obs[, date := as.Date(date)]
if (anyNA(obs$date))
  stop('Invalid observation dates')

# Merge coastal and inland pilot products; source units are already
# normalized in script 10. Do not infer meteorological observation windows.
barra <- rbindlist(lapply(barra_files, fread),
                   use.names = TRUE,
                   fill = TRUE)
require_cols(
  barra,
  c(
    'cell_id',
    'date',
    'barra_rain_mm',
    'barra_tmax_c',
    'barra_tmin_c',
    'rain_mm',
    'tmax_c',
    'tmin_c'
  ),
  'reanalysis pilot'
)
barra[, date := as.Date(date)]
if (anyDuplicated(barra, by = c('cell_id', 'date')))
  stop('Duplicate reanalysis cell/day')

# Record geodesic station-to-requested-cell separation (km). These are
# regional, not collocated, validations. Station coordinates are supplied
# by the BOM metadata; requested cell coordinates from script 10 provenance.
geo_file <- file.path(table_dir, 'independent_wheat_geography_provenance_v1.csv')
if (!file.exists(geo_file))
  stop('Missing coordinate provenance: ', geo_file)
geo <- fread(geo_file)
require_cols(geo, c('cell_id', 'latitude', 'longitude'), 'wheat geography')
geo <- unique(geo[, .(cell_id, cell_latitude = latitude, cell_longitude =
                        longitude)])
if (anyDuplicated(geo, by = 'cell_id'))
  stop('Nonunique grid cell coordinates')
map <- merge(map, meta[, .(
  station_id,
  station_name,
  station_latitude = latitude,
  station_longitude = longitude
)], by = 'station_id', all.x = TRUE)
map <- merge(map, geo, by = 'cell_id', all.x = TRUE)
if (anyNA(map$cell_latitude) ||
    anyNA(map$cell_longitude))
  stop('Unknown mapped cell coordinates')
rad <- pi / 180
haversine <- function(lat1, lon1, lat2, lon2) {
  a <- sin((lat2 - lat1) * rad / 2)^2 + cos(lat1 * rad) * cos(lat2 * rad) *
    sin((lon2 - lon1) * rad / 2)^2
  6371 * 2 * atan2(sqrt(pmax(0, a)), sqrt(pmax(0, 1 - a)))
}
map[, distance_km := haversine(station_latitude,
                               station_longitude,
                               cell_latitude,
                               cell_longitude)]
# This threshold is a diagnostic flag, not a filter.
map[, distance_over_25km := distance_km > 25]
matched <- merge(barra, map, by = 'cell_id', allow.cartesian = TRUE)
matched <- merge(
  matched,
  obs,
  by = c('station_id', 'date'),
  all = FALSE,
  suffixes = c('_nasa', '_bom'),
  allow.cartesian = TRUE
)
if (!nrow(matched))
  stop('No matched station dates')

results <- list()
k <- 0L
for (v in variables) {
  qcol <- paste0(v, '_quality')
  rawcol <- paste0(v, '_raw_value')
  accumcol <- paste0(v, '_accumulation_days')
  nasa_col <- if (v == 'rain')
    'rain_mm_nasa'
  else
    paste0(v, '_c_nasa')
  barra_col <- if (v == 'rain')
    'barra_rain_mm'
  else
    paste0('barra_', v, '_c')
  # Merge suffixes depend on whether a column name overlaps the BOM input.
  if (!nasa_col %in% names(matched)) {
    fallback <- if (v == 'rain')
      'rain_mm'
    else
      paste0(v, '_c')
    if (fallback %in% names(matched))
      nasa_col <- fallback
  }
  require_cols(matched,
               c(qcol, rawcol, accumcol, nasa_col, barra_col),
               'joined data')
  for (sample in c('strict', 'expanded')) {
    good <- is.finite(matched[[rawcol]]) & !is.na(matched[[accumcol]]) &
      matched[[accumcol]] == 1L &
      !is.na(matched[[qcol]]) &
      (if (sample == 'strict')
        matched[[qcol]] == 'Y'
       else
         matched[[qcol]] %in% c('Y', 'N'))
    for (product in c('NASA_POWER', 'BARRA_R2')) {
      col <- if (product == 'NASA_POWER')
        nasa_col
      else
        barra_col
      x <- matched[good & is.finite(get(col)), .(
        station_id,
        station_name,
        cell_id,
        date,
        distance_km,
        distance_over_25km,
        match_note,
        quality = get(qcol),
        station_value = get(rawcol),
        product_value = get(col)
      )]
      x[, `:=`(variable = v,
               sample = sample,
               product = product)]
      k <- k + 1L
      results[[k]] <- x
    }
  }
}
long <- rbindlist(results, use.names = TRUE, fill = TRUE)
if (!nrow(long))
  stop('No accepted station observations')
long[, `:=`(
  error = product_value - station_value,
  absolute_error = abs(product_value - station_value)
)]
metrics <- long[, .(
  n = .N,
  bias = mean(error),
  mae = mean(absolute_error),
  rmse = sqrt(mean(error^2)),
  first_date = min(date),
  last_date = max(date)
), by = .(
  station_id,
  station_name,
  cell_id,
  distance_km,
  distance_over_25km,
  sample,
  variable,
  product
)]
# Full-calendar-month rainfall comparisons only, with 30 accepted days
# for June 2022 and no multi-day accumulated measurements.
monthly <- long[variable == 'rain', .(
  n = .N,
  station_total_mm = sum(station_value),
  product_total_mm = sum(product_value)
), by = .(station_id, cell_id, sample, product, month = format(date, '%Y-%m'))]
monthly <- monthly[month == '2022-06' & n == 30L]
monthly[, error_mm := product_total_mm - station_total_mm]

fwrite(
  long,
  file.path(
    table_dir,
    'bom_reanalysis_matched_daily_strict_expanded_v1.csv'
  )
)
fwrite(metrics,
       file.path(table_dir, 'bom_reanalysis_skill_strict_expanded_v1.csv'))
fwrite(
  monthly,
  file.path(
    table_dir,
    'bom_reanalysis_monthly_rain_strict_expanded_v1.csv'
  )
)
fwrite(map,
       file.path(
         table_dir,
         'bom_reanalysis_approved_mapping_distances_v1.csv'
       ))
cat('\nBOM STRICT / EXPANDED VALIDATION COMPLETE\n')
print(metrics[order(station_id, sample, variable, product)])
cat(
  '\nCAVEATS: station-to-cell separation, station siting/elevation and\n',
  'BOM observation periods versus BARRA UTC and NASA local-solar-day\n',
  'definitions remain unharmonised. Expanded N observations are NOT\n',
  'equivalent to quality-controlled Y observations.\n',
  sep = ''
)
