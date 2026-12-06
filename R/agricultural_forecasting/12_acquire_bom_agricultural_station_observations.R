# 12_acquire_bom_agricultural_station_observations.R
# Auditable BOM CDO daily CSV ingestion, June 2022 station validation pilot.
# Run from repository root. Dependencies: data.table, digest.
# Obtain official CDO daily rainfall and max/min temperature CSVs first.
# Never infer a quality code, invent observations, or silently approve mapping.
suppressPackageStartupMessages({
  library(data.table)
  library(digest)
})
root <- file.path('data-raw', 'agricultural_forecasting', 'weather')
inbox <- file.path(root, 'bom_cdo_downloads')
out <- root
dir.create(inbox, recursive = TRUE, showWarnings = FALSE)
# Files are manually downloaded via https://www.bom.gov.au/climate/data/
# Rename copies of the original CSVs to the exact filenames below.
# Preserve original BOM CSV headers and quality fields. Never edit originals.
stations <- data.table(
  station_id = c('008297', '021131', '073151', '008251'),
  station_name = c('DALWALLINU', 'CLARE HIGH SCHOOL', 'TEMORA AIRPORT', 'KALBARRI'),
  latitude = c(-30.28, -33.82, -34.43, -27.71),
  longitude = c(116.67, 138.59, 147.51, 114.17),
  source_url = paste0(
    'https://www.bom.gov.au/climate/averages/tables/cw_',
    c('008297', '021131', '073151', '008251'),
    '.shtml'
  ),
  cell_id = c(
    'WA_g0007_0017',
    'SA_g0041_0011',
    'NSW_g0055_0010',
    'WA_g0002_0022'
  )
)
variables <- c('rain', 'tmax', 'tmin')
manifest <- CJ(station_id = stations$station_id, variable = variables)
manifest[, file := file.path(inbox, paste0('BOM_', station_id, '_', variable, '_2022.csv'))]
manifest[, exists := file.exists(file)]
# Produce an actionable download inventory without pretending to download
# expiring CDO CSV links. CDO links are generated for selected stations.
fwrite(manifest,
       file.path(inbox, 'bom_cdo_expected_downloads_v1.csv'))
if (!all(manifest$exists)) {
  message('BOM CDO INPUTS REQUIRED. Download the 12 station-variable CSVs for 2022.')
  print(manifest[exists == FALSE, .(station_id, variable, file)])
  stop('Original BOM files missing. No observations or approvals fabricated.',
       call. = FALSE)
}
# CDO CSVs often include comment lines and different header labels.
# Parse after identifying a header containing Year, Month, Day and the
# named observation column. Do not silently accept an unknown schema.
read_cdo <- function(path, variable, station_id) {
  # ----------------------------------------------------------
  # BOM product definitions
  # ----------------------------------------------------------
  
  product_spec <- list(
    rain = list(
      code = "IDCJAC0009",
      value = "Rainfall amount (millimetres)",
      accumulation =
        "Period over which rainfall was measured (days)",
      output = "rain_mm"
    ),
    
    tmax = list(
      code = "IDCJAC0010",
      value = "Maximum temperature (Degree C)",
      accumulation =
        "Days of accumulation of maximum temperature",
      output = "tmax_c"
    ),
    
    tmin = list(
      code = "IDCJAC0011",
      value = "Minimum temperature (Degree C)",
      accumulation =
        "Days of accumulation of minimum temperature",
      output = "tmin_c"
    )
  )
  
  spec <- product_spec[[variable]]
  
  if (is.null(spec)) {
    stop("Unknown BOM variable: ", variable)
  }
  
  # ----------------------------------------------------------
  # Read original BOM CSV
  # ----------------------------------------------------------
  
  d <- data.table::fread(path,
                         colClasses = list(
                           character = c(
                             "Product code",
                             "Bureau of Meteorology station number",
                             "Quality"
                           )
                         ),
                         showProgress = FALSE)
  
  names(d) <- trimws(names(d))
  
  required <- c(
    "Product code",
    "Bureau of Meteorology station number",
    "Year",
    "Month",
    "Day",
    spec$value,
    spec$accumulation,
    "Quality"
  )
  
  missing <- setdiff(required, names(d))
  
  if (length(missing)) {
    stop("BOM CSV missing columns: ",
         paste(missing, collapse = ", "),
         "\nFile: ",
         path)
  }
  
  # ----------------------------------------------------------
  # Validate product and station identity
  # ----------------------------------------------------------
  
  if (!all(d[["Product code"]] == spec$code)) {
    stop("Unexpected BOM product code: ", path)
  }
  
  station_values <- sprintf("%06d", as.integer(d[["Bureau of Meteorology station number"]]))
  
  if (anyNA(station_values) ||
      !all(station_values == station_id)) {
    stop("BOM station identifier mismatch: ", path)
  }
  
  # ----------------------------------------------------------
  # Construct dates
  # ----------------------------------------------------------
  
  dates <- as.Date(sprintf("%04d-%02d-%02d", d$Year, d$Month, d$Day))
  
  if (anyNA(dates)) {
    stop("Invalid BOM dates: ", path)
  }
  
  if (any(as.integer(format(dates, "%Y")) != 2022L)) {
    stop("Unexpected BOM observation year: ", path)
  }
  
  # ----------------------------------------------------------
  # Extract original observations and quality metadata
  # ----------------------------------------------------------
  
  values <- suppressWarnings(as.numeric(d[[spec$value]]))
  
  accumulation_days <- suppressWarnings(as.integer(d[[spec$accumulation]]))
  
  quality <- trimws(as.character(d[["Quality"]]))
  
  quality[is.na(quality) | quality == ""] <- NA_character_
  
  # Preserve original observations before filtering.
  
  result <- data.table::data.table(
    station_id = station_id,
    date = dates,
    raw_value = values,
    accumulation_days = accumulation_days,
    quality = quality
  )
  
  # ----------------------------------------------------------
  # Restrict to June 2022
  # ----------------------------------------------------------
  
  result <- result[date >= as.Date("2022-06-01") &
                     date <= as.Date("2022-06-30")]
  
  data.table::setorder(result, date)
  
  expected_dates <- seq(as.Date("2022-06-01"), as.Date("2022-06-30"), by = "day")
  
  if (nrow(result) != length(expected_dates) ||
      !isTRUE(all(as.Date(result$date) == expected_dates))) {
    stop("Incomplete June 2022 BOM date coverage: ", path)
  }
  
  if (anyDuplicated(result, by = c("station_id", "date"))) {
    stop("Duplicate BOM station/day: ", path)
  }
  
  # ----------------------------------------------------------
  # Daily observation eligibility
  # ----------------------------------------------------------
  
  # A daily value must represent exactly one observation day.
  # Missing or multi-day accumulation periods are excluded.
  
  result[, daily_eligible :=
           !is.na(accumulation_days) &
           accumulation_days == 1L &
           is.finite(raw_value)]
  
  # Preserve original Y/N quality flags.
  # Y is retained as the strict quality-controlled category.
  # N remains available for a separately labelled sensitivity
  # analysis, not silently reclassified as Y.
  
  result[, strict_eligible :=
           daily_eligible &
           !is.na(quality) &
           quality == "Y"]
  
  # ----------------------------------------------------------
  # Validate physical values
  # ----------------------------------------------------------
  
  if (variable == "rain" &&
      any(result$raw_value < 0, na.rm = TRUE)) {
    stop("Negative BOM rainfall: ", path)
  }
  
  if (variable %in% c("tmax", "tmin") &&
      any(result$raw_value < -30 |
          result$raw_value > 60, na.rm = TRUE)) {
    stop("Implausible BOM temperature: ", path)
  }
  
  # ----------------------------------------------------------
  # Produce strict daily observations
  # ----------------------------------------------------------
  
  result[, value := data.table::fifelse(strict_eligible, raw_value, NA_real_)]
  
  # Preserve the original flags and accumulation information.
  
  output <- result[, .(
    station_id,
    date,
    value,
    quality,
    accumulation_days,
    raw_value,
    daily_eligible,
    strict_eligible
  )]
  
  data.table::setnames(
    output,
    c(
      "value",
      "quality",
      "accumulation_days",
      "raw_value",
      "daily_eligible",
      "strict_eligible"
    ),
    c(
      spec$output,
      paste0(variable, "_quality"),
      paste0(variable, "_accumulation_days"),
      paste0(variable, "_raw_value"),
      paste0(variable, "_daily_eligible"),
      paste0(variable, "_strict_eligible")
    )
  )
  
  # ----------------------------------------------------------
  # Report validation
  # ----------------------------------------------------------
  
  message(
    "BOM ",
    station_id,
    " ",
    variable,
    ": ",
    nrow(output),
    " days; ",
    sum(output[[paste0(variable, "_daily_eligible")]]),
    " single-day observations; ",
    sum(output[[paste0(variable, "_strict_eligible")]]),
    " strict-quality observations."
  )
  
  return(output)
}
records <- vector('list', nrow(manifest))
audit <- vector('list', nrow(manifest))
for (i in seq_len(nrow(manifest))) {
  m <- manifest[i]
  records[[i]] <- read_cdo(m$file, m$variable, m$station_id)
  audit[[i]] <- data.table(
    station_id = m$station_id,
    variable = m$variable,
    source_file = m$file,
    sha256 = digest(
      file = m$file,
      algo = 'sha256',
      serialize = FALSE
    ),
    rows = nrow(records[[i]]),
    accepted = sum(records[[i]][[paste0(m$variable, "_strict_eligible")]])
  )
}
# Stack stations within each variable, then merge variables by station/date.
variable_tables <- lapply(variables, function(v) {
  indices <- which(manifest$variable == v)
  rbindlist(records[indices], use.names = TRUE)
})
obs <- Reduce(function(a, b)
  merge(a, b, by = c('station_id', 'date'), all = TRUE), variable_tables)
if (nrow(obs) != 120L ||
    anyDuplicated(obs, by = c('station_id', 'date')))
  stop('Invalid assembled station-date coverage')
# Explicitly UNAPPROVED mappings, to be reviewed before script 11.
mapping <- stations[, .(station_id,
                        cell_id,
                        approved = FALSE,
                        match_note = 'PENDING: inspect station/grid distance, elevation, land fraction and observation period')]
metadata <- stations[, .(station_id, station_name, latitude, longitude, source_url)]
fwrite(metadata,
       file.path(out, 'bom_station_validation_metadata_v1.csv'))
fwrite(obs, file.path(out, 'bom_station_validation_daily_v1.csv'))
fwrite(mapping, file.path(out, 'bom_station_cell_mapping_v1.csv'))
fwrite(rbindlist(audit),
       file.path(out, 'bom_station_acquisition_audit_v1.csv'))
cat('BOM STATION INGESTION COMPLETE: ',
    nrow(obs),
    ' station-days\n',
    sep = '')
cat('Mappings remain UNAPPROVED. Review before running script 11.\n')
print(rbindlist(audit))
