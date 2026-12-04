# ============================================================
# 05a_acquire_agricultural_weather_inputs.R
# Independent NASA POWER daily meteorology acquisition
# for agricultural forecasting. Run from repository root.
#
# Weather source: NASA POWER daily point API (AG community).
# Outputs satisfy the input contract of script 05.
# No ABARES production data is used to construct weather values.
#
# IMPORTANT: NASA POWER is a retrospective analysis product;
# this is an independent-weather explanatory/hindcast dataset,
# NOT an archived real-time weather vintage. POWER may revise
# its historical fields. Do not claim strict real-time replication.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
  library(curl)
  library(arrow)
  library(digest)
})

root <- file.path('data-raw', 'agricultural_forecasting', 'weather')
raw_dir <- file.path(root, 'nasa_power_raw')
table_dir <- file.path('tables', 'agricultural_forecasting')
dir.create(root, recursive = TRUE, showWarnings = FALSE)
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# Independent crop geography is intentionally an explicit input.
# DO NOT substitute state centroids, equal weights or ABARES
# production-derived weights without a documented research decision.
locations_file <- file.path(root, 'independent_wheat_locations.csv')
weights_file <- file.path(root, 'wheat_cell_weights.csv')
weather_file <- file.path(root, 'daily_weather_cells.parquet')
manifest_file <- file.path(table_dir, 'nasa_power_weather_acquisition_manifest_v1.csv')

start_date <- as.Date('1990-01-01')
end_date <- Sys.Date() - 14L
request_pause_seconds <- 1.0
max_attempts <- 3L
overwrite_raw <- FALSE
# A small run first: set TRUE only after validating the pilot.
pilot_only <- FALSE
pilot_cells <- 3L

# NASA POWER daily point API, source documentation:
# https://power.larc.nasa.gov/docs/services/api/temporal/daily/
# Units: PRECTOTCORR mm/day, T2M_MAX and T2M_MIN degrees C.
# NASA describes approximate 0.5 x 0.625 degree meteorology
# resolution; points closer than source resolution can be redundant.
api_base <- 'https://power.larc.nasa.gov/api/temporal/daily/point'
parameters <- 'PRECTOTCORR,T2M_MAX,T2M_MIN'

if (!file.exists(locations_file)) {
  template <- data.table(
    state_code = character(),
    cell_id = character(),
    latitude = numeric(),
    longitude = numeric(),
    wheat_weight = numeric(),
    geography_source = character(),
    geography_reference_year = integer(),
    source_available_date = character()
  )
  fwrite(template, locations_file)
  stop(
    paste0(
      'Created an EMPTY input template at ',
      locations_file,
      '\nPopulate with independently sourced wheat-growing locations and ',
      'documented nonnegative weights. No sample coordinates or weights ',
      'were invented. Re-run when populated.'
    ),
    call. = FALSE
  )
}

locations <- fread(locations_file)
required <- c(
  'state_code',
  'cell_id',
  'latitude',
  'longitude',
  'wheat_weight',
  'geography_source',
  'geography_reference_year',
  'source_available_date'
)
missing <- setdiff(required, names(locations))
if (length(missing))
  stop('Locations file missing: ', paste(missing, collapse = ', '))
if (!nrow(locations))
  stop('Locations file has zero rows. Populate it before downloading.')
locations[, `:=`(
  state_code = toupper(trimws(state_code)),
  cell_id = as.character(cell_id),
  source_available_date = as.Date(source_available_date)
)]
if (anyNA(locations[, ..required]))
  stop('Missing location, weight or provenance fields.')
if (any(!locations$state_code %in% c('NSW', 'QLD', 'SA', 'VIC', 'WA')))
  stop('Unexpected state code')
if (any(
  locations$latitude < -45 | locations$latitude > -9 |
  locations$longitude < 112 | locations$longitude > 155
))
  stop('Coordinates outside broad Australian land bounds')
if (any(locations$wheat_weight <= 0 |
        !is.finite(locations$wheat_weight)))
  stop('Weights must be positive and finite')
if (anyDuplicated(locations, by = 'cell_id'))
  stop('cell_id must be globally unique')
if (anyNA(locations$source_available_date))
  stop('Source availability dates required')
if (any(locations$source_available_date > Sys.Date()))
  stop('Geography source availability cannot be in the future')

# A location source published after 2020 cannot establish real-time
# geographic availability for 2020. Preserve this flag for audit.
locations[, geography_available_for_first_vintage :=
            source_available_date <= as.Date('2020-02-01')]
locations[, wheat_weight := wheat_weight / sum(wheat_weight), by = state_code]

# POWER data is obtained in annual chunks, allowing resumable raw files.
# A 1990-2019 baseline is required by script 05.
years <- seq(as.integer(format(start_date, '%Y')), as.integer(format(end_date, '%Y')))
if (pilot_only) {
  locations <- locations[seq_len(min(pilot_cells, .N))]
  years <- head(years, 1L)
  message(
    'PILOT MODE: first ',
    nrow(locations),
    ' cells, year ',
    years[1],
    '. Full script 05 inputs will NOT be written.'
  )
}

fetch_one <- function(cell, first, last) {
  if (first > last)
    return(NULL)
  
  first <- as.Date(first)
  last  <- as.Date(last)
  
  period_id <- paste0(format(first, "%Y%m%d"), "_", format(last, "%Y%m%d"))
  
  filename <- file.path(raw_dir, sprintf("%s_%s.json", cell$cell_id, period_id))
  
  query <- paste0(
    "?parameters=",
    parameters,
    "&community=AG",
    "&longitude=",
    sprintf("%.5f", cell$longitude),
    "&latitude=",
    sprintf("%.5f", cell$latitude),
    "&start=",
    format(first, "%Y%m%d"),
    "&end=",
    format(last, "%Y%m%d"),
    "&format=JSON&time-standard=LST"
  )
  
  url <- paste0(api_base, query)
  
  if (!file.exists(filename) || overwrite_raw) {
    success <- FALSE
    last_error <- ""
    
    for (attempt in seq_len(max_attempts)) {
      tmp <- paste0(filename, ".part")
      
      if (file.exists(tmp))
        unlink(tmp)
      
      result <- tryCatch({
        handle <- curl::new_handle(
          timeout = 600,
          connecttimeout = 30,
          followlocation = TRUE,
          failonerror = TRUE
        )
        
        curl::curl_download(url, tmp, handle = handle, quiet = TRUE)
        
        obj <- jsonlite::fromJSON(tmp, simplifyVector = FALSE)
        
        if (is.null(obj$properties$parameter)) {
          stop("Missing POWER parameter payload")
        }
        
        if (file.exists(filename))
          unlink(filename)
        
        if (!file.rename(tmp, filename)) {
          stop("Cannot promote raw JSON")
        }
        
        TRUE
        
      }, error = function(e) {
        last_error <<- conditionMessage(e)
        FALSE
      })
      
      if (isTRUE(result)) {
        success <- TRUE
        break
      }
      
      Sys.sleep(attempt * 3)
    }
    
    if (!success) {
      stop("POWER request failed for ",
           cell$cell_id,
           " ",
           period_id,
           ": ",
           last_error)
    }
    
    Sys.sleep(request_pause_seconds)
  }
  
  obj <- jsonlite::fromJSON(filename, simplifyVector = FALSE)
  
  payload <- obj$properties$parameter
  
  required_power <- c("PRECTOTCORR", "T2M_MAX", "T2M_MIN")
  
  if (!all(required_power %in% names(payload))) {
    stop("POWER response missing required parameters")
  }
  
  days <- sort(unique(unlist(lapply(payload, names), use.names = FALSE)))
  
  d <- data.table(date = as.Date(days, "%Y%m%d"),
                  cell_id = cell$cell_id)
  
  if (anyNA(d$date)) {
    stop("Invalid dates from POWER API")
  }
  
  for (p in required_power) {
    vals <- vapply(days, function(day) {
      v <- payload[[p]][[day]]
      
      if (is.null(v))
        return(NA_real_)
      
      as.numeric(v)
      
    }, numeric(1))
    
    vals[vals <= -900] <- NA_real_
    
    d[, (p) := vals]
  }
  
  setnames(d, required_power, c("rain_mm", "tmax_c", "tmin_c"))
  
  if (any(d$rain_mm < 0, na.rm = TRUE) ||
      any(d$tmax_c < d$tmin_c, na.rm = TRUE)) {
    stop("Invalid POWER meteorological values")
  }
  
  expected_dates <- seq(first, last, by = "day")
  
  if (nrow(d) != length(expected_dates) ||
      !isTRUE(all(as.Date(d$date) == expected_dates))) {
    stop("Incomplete POWER date coverage for ",
         cell$cell_id,
         " ",
         period_id)
  }
  
  list(
    data = d,
    
    audit = data.table(
      cell_id = cell$cell_id,
      state_code = cell$state_code,
      period_id = period_id,
      period_start = first,
      period_end = last,
      request_url = url,
      raw_file = filename,
      sha256 = digest::digest(
        file = filename,
        algo = "sha256",
        serialize = FALSE
      ),
      rows = nrow(d),
      first_date = min(d$date),
      last_date = max(d$date),
      missing_rain = sum(is.na(d$rain_mm)),
      missing_tmax = sum(is.na(d$tmax_c)),
      missing_tmin = sum(is.na(d$tmin_c)),
      retrieval_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)
    )
  )
}


# ------------------------------------------------------------
# Construct five-year acquisition periods
# ------------------------------------------------------------

batch_years <- 50L

first_year <- as.integer(format(start_date, "%Y"))
last_year  <- as.integer(format(end_date, "%Y"))

batch_starts <- seq(first_year, last_year, by = batch_years)

periods <- data.table(first = as.Date(sprintf("%04d-01-01", batch_starts)), last = as.Date(sprintf(
  "%04d-12-31", batch_starts + batch_years - 1L
)))

periods[, `:=`(first = pmax(first, start_date),
               last = pmin(last, end_date))]

periods <- periods[first <= last]

# Pilot: first three cells, first five-year period.
# Existing pilot location selection remains unchanged.

if (pilot_only) {
  periods <- head(periods, 1L)
  
  message("PILOT MODE: ",
          nrow(locations),
          " cells, ",
          periods$first[1],
          " to ",
          periods$last[1])
}

# ------------------------------------------------------------
# Acquire NASA POWER observations
# ------------------------------------------------------------

records <- list()
audits  <- list()

k <- 0L

total_requests <- nrow(locations) * nrow(periods)

for (i in seq_len(nrow(locations))) {
  cell <- locations[i]
  
  for (j in seq_len(nrow(periods))) {
    k <- k + 1L
    
    first <- periods$first[j]
    last  <- periods$last[j]
    
    message("NASA POWER [",
            k,
            "/",
            total_requests,
            "] ",
            cell$cell_id,
            " ",
            first,
            " to ",
            last)
    
    result <- fetch_one(cell, first, last)
    
    if (!is.null(result)) {
      records[[length(records) + 1L]] <- result$data
      
      audits[[length(audits) + 1L]] <- result$audit
    }
  }
}

# ------------------------------------------------------------
# Assemble and validate
# ------------------------------------------------------------

weather <- rbindlist(records, use.names = TRUE)

audit <- rbindlist(audits, use.names = TRUE, fill = TRUE)

if (anyDuplicated(weather, by = c("cell_id", "date"))) {
  stop("Duplicate weather cell/day")
}

# Validate complete daily coverage for every requested cell.

expected_start <- if (pilot_only) {
  min(periods$first)
} else {
  start_date
}

expected_end <- if (pilot_only) {
  max(periods$last)
} else {
  end_date
}

expected_days <- length(seq(expected_start, expected_end, by = "day"))

coverage <- weather[, .(
  days = .N,
  first_date = min(date),
  last_date = max(date),
  missing_rain = sum(is.na(rain_mm)),
  missing_tmax = sum(is.na(tmax_c)),
  missing_tmin = sum(is.na(tmin_c))
), by = cell_id]

if (nrow(coverage) != nrow(locations) ||
    any(coverage$days != expected_days) ||
    any(coverage$first_date != expected_start) ||
    any(coverage$last_date != expected_end)) {
  stop("Incomplete weather coverage for one or more cells")
}

# ------------------------------------------------------------
# Save acquisition audit
# ------------------------------------------------------------

if (pilot_only) {
  pilot_manifest_file <- file.path(table_dir, "nasa_power_weather_pilot_manifest_v1.csv")
  
  fwrite(audit, pilot_manifest_file)
  
} else {
  fwrite(audit, manifest_file)
}

# ------------------------------------------------------------
# Save outputs
# ------------------------------------------------------------

if (pilot_only) {
  fwrite(weather,
         file.path(table_dir, "nasa_power_weather_pilot_v1.csv"))
  
  message("Five-year pilot validated. ",
          "Inspect results before full acquisition.")
  
} else {
  arrow::write_parquet(weather, weather_file, compression = "zstd")
  
  fwrite(locations[, .(state_code, cell_id, wheat_weight)], weights_file)
  
  fwrite(
    locations,
    file.path(
      table_dir,
      "independent_wheat_geography_provenance_v1.csv"
    )
  )
  
  message("Wrote ", weather_file, " and ", weights_file)
}

message(
  "Independent meteorology acquired; ",
  "geography source and retrospective ",
  "availability remain separately auditable."
)