# ============================================================
# 06_audit_agcd_historical_coverage.R
#
# Bureau of Meteorology Seasonal Forecast Verification
#
# AGCD historical coverage and spatial compatibility audit
#
# Jason West
#
# PURPOSE
# -------
# 1. Verify AGCD annual NetCDF coverage for 1981-2018.
# 2. Identify missing and duplicate annual files.
# 3. Inspect representative historical NetCDF files.
# 4. Verify daily time-coordinate completeness.
# 5. Compare AGCD and ACCESS-S2 coordinate arrays.
# 6. Establish a common national verification grid.
# 7. Preserve dataset provenance and audit outputs.
#
# IMPORTANT
# ---------
# Metadata only.
# No full gridded rainfall arrays are downloaded.
# No changes to the agricultural forecasting project.
#
# Run from the australian-climate-extremes repository root.
# ============================================================


# ------------------------------------------------------------
# 0. Packages
# ------------------------------------------------------------

required_packages <- c(
  "data.table",
  "ncdf4",
  "digest"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0L) {
  
  stop(
    "Install missing packages: ",
    paste(missing_packages, collapse = ", ")
  )
  
}

suppressPackageStartupMessages({
  
  library(data.table)
  library(ncdf4)
  library(digest)
  
})


# ------------------------------------------------------------
# 1. Configuration
# ------------------------------------------------------------

project_name <- "bom_seasonal_forecast_verification"

output_dir <- file.path(
  "tables",
  project_name
)

metadata_dir <- file.path(
  "metadata",
  project_name
)

for (directory in c(
  output_dir,
  metadata_dir
)) {
  
  dir.create(
    directory,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
}

historical_start <- 1981L
historical_end <- 2018L

historical_years <- historical_start:historical_end

# Inspect a small number of representative years.
#
# These include:
# - Beginning of verification period
# - Leap years
# - Middle of the period
# - End of verification period

inspection_years <- c(
  1981L,
  1990L,
  2000L,
  2012L,
  2018L
)

# Grid-coordinate comparison tolerance.
#
# Small floating-point differences are expected.

coordinate_tolerance <- 1e-4

base_url <- "https://thredds.nci.org.au"

# AGCD annual NetCDF inventory from script 05.

inventory_path <- file.path(
  output_dir,
  "bom_agcd_netcdf_inventory_v1.csv"
)

# Known ACCESS-S2 representative forecast file.
#
# This was successfully opened during our earlier
# agricultural forecast verification work.

access_dataset_path <- paste0(
  "ux62/access-s2/hindcast/calibrated/",
  "atmos/pr/monthly/e01/",
  "maq5_pr_20150301_e01.nc"
)

access_dap_url <- paste0(
  base_url,
  "/thredds/dodsC/",
  access_dataset_path
)


# ------------------------------------------------------------
# 2. Read AGCD inventory
# ------------------------------------------------------------

if (!file.exists(inventory_path)) {
  
  stop(
    "AGCD inventory not found. Run script 05 first: ",
    inventory_path
  )
  
}

inventory <- fread(
  inventory_path
)

required_columns <- c(
  "filename",
  "dataset_path"
)

if (!all(required_columns %in% names(inventory))) {
  
  stop(
    "AGCD inventory is missing required columns."
  )
  
}

cat(
  "\nAGCD inventory entries:",
  nrow(inventory),
  "\n"
)


# ------------------------------------------------------------
# 3. Parse annual filenames
# ------------------------------------------------------------

# Expected example:
#
# agcd_v1_precip_calib_r005_daily_2000.nc

filename_pattern <- paste0(
  "^agcd_v1_precip_calib_r005_daily_",
  "([0-9]{4})\\.nc$"
)

inventory[
  ,
  filename_valid := grepl(
    filename_pattern,
    filename
  )
]

inventory[
  ,
  year_text := fifelse(
    filename_valid,
    sub(
      filename_pattern,
      "\\1",
      filename
    ),
    NA_character_
  )
]

inventory[
  ,
  year := as.integer(year_text)
]

invalid_files <- inventory[
  filename_valid == FALSE |
    is.na(year)
]

if (nrow(invalid_files) > 0L) {
  
  warning(
    nrow(invalid_files),
    " inventory entries do not match the expected ",
    "AGCD annual filename convention."
  )
  
  fwrite(
    invalid_files,
    file.path(
      output_dir,
      "bom_agcd_invalid_inventory_entries_v1.csv"
    )
  )
  
}


# ------------------------------------------------------------
# 4. Restrict to historical verification period
# ------------------------------------------------------------

historical_inventory <- inventory[
  filename_valid == TRUE &
    year >= historical_start &
    year <= historical_end
]

if (nrow(historical_inventory) == 0L) {
  
  stop(
    "No AGCD annual files found for 1981-2018."
  )
  
}


# ------------------------------------------------------------
# 5. Check duplicate years
# ------------------------------------------------------------

duplicate_years <- historical_inventory[
  ,
  .N,
  by = year
][
  N > 1L
]

if (nrow(duplicate_years) > 0L) {
  
  fwrite(
    duplicate_years,
    file.path(
      output_dir,
      "bom_agcd_duplicate_years_v1.csv"
    )
  )
  
  stop(
    "Duplicate AGCD annual files detected. ",
    "Resolve these before continuing."
  )
  
}


# ------------------------------------------------------------
# 6. Historical coverage matrix
# ------------------------------------------------------------

coverage <- data.table(
  year = historical_years
)

coverage <- merge(
  coverage,
  historical_inventory[
    ,
    .(
      year,
      filename,
      dataset_path
    )
  ],
  by = "year",
  all.x = TRUE
)

coverage[
  ,
  available := !is.na(dataset_path)
]

missing_years <- coverage[
  available == FALSE
]

fwrite(
  coverage,
  file.path(
    output_dir,
    "bom_agcd_annual_coverage_1981_2018_v1.csv"
  )
)

cat("\nHistorical coverage:\n")

print(
  coverage[
    ,
    .(
      expected_years = .N,
      available_years = sum(available),
      missing_years = sum(!available)
    )
  ]
)

if (nrow(missing_years) > 0L) {
  
  print(missing_years)
  
  stop(
    "Historical AGCD coverage is incomplete."
  )
  
}


# ------------------------------------------------------------
# 7. Construct OPeNDAP URLs
# ------------------------------------------------------------

historical_inventory[
  ,
  dap_url := paste0(
    base_url,
    "/thredds/dodsC/",
    dataset_path
  )
]


# ------------------------------------------------------------
# 8. Calendar utilities
# ------------------------------------------------------------

is_leap_year <- function(year) {
  
  (
    year %% 4L == 0L &
      year %% 100L != 0L
  ) |
    year %% 400L == 0L
  
}

expected_days <- function(year) {
  
  if (is_leap_year(year)) {
    366L
  } else {
    365L
  }
  
}


# ------------------------------------------------------------
# 9. Inspect one remote NetCDF file
# ------------------------------------------------------------

inspect_agcd_file <- function(year) {
  
  target_year <- as.integer(year)
  
  selected <- historical_inventory[
    year == target_year
  ]
  
  if (nrow(selected) != 1L) {
    
    stop(
      "Expected exactly one AGCD file for ",
      year
    )
    
  }
  
  message(
    "Inspecting AGCD metadata for ",
    year
  )
  
  nc <- ncdf4::nc_open(
    selected$dap_url
  )
  
  on.exit(
    try(
      ncdf4::nc_close(nc),
      silent = TRUE
    ),
    add = TRUE
  )
  
  # ----------------------------------------------------------
  # Dimension checks
  # ----------------------------------------------------------
  
  required_dimensions <- c(
    "time",
    "lat",
    "lon"
  )
  
  if (!all(
    required_dimensions %in% names(nc$dim)
  )) {
    
    stop(
      "Missing required dimensions for ",
      year
    )
    
  }
  
  time_dimension <- nc$dim$time
  
  lat_dimension <- nc$dim$lat
  
  lon_dimension <- nc$dim$lon
  
  # ----------------------------------------------------------
  # Time coordinates
  # ----------------------------------------------------------
  
  time_values <- as.numeric(
    time_dimension$vals
  )
  
  time_units <- time_dimension$units
  
  calendar_attribute <- ncdf4::ncatt_get(
    nc,
    "time",
    "calendar"
  )
  
  calendar <- if (
    isTRUE(calendar_attribute$hasatt)
  ) {
    as.character(calendar_attribute$value)
  } else {
    "not specified"
  }
  
  # This conversion is appropriate only for supported
  # day-based Gregorian-style time coordinates.
  
  if (!grepl(
    "^days since ",
    time_units
  )) {
    
    stop(
      "Unsupported time units for ",
      year,
      ": ",
      time_units
    )
    
  }
  
  if (
    !calendar %in% c(
      "standard",
      "gregorian",
      "proleptic_gregorian",
      "not specified"
    )
  ) {
    
    stop(
      "Unsupported calendar for ",
      year,
      ": ",
      calendar
    )
    
  }
  
  origin_text <- sub(
    "^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$",
    "\\1",
    time_units
  )
  
  origin_date <- as.Date(
    origin_text
  )
  
  if (is.na(origin_date)) {
    
    stop(
      "Could not parse time origin for ",
      year
    )
    
  }
  
  # Preserve the fractional day.
  #
  # The calendar date is obtained by flooring the
  # day offset, not rounding it.
  
  time_dates <- origin_date +
    floor(time_values)
  
  expected_dates <- seq(
    as.Date(sprintf("%04d-01-01", year)),
    as.Date(sprintf("%04d-12-31", year)),
    by = "day"
  )
  
  dates_complete <- (
    length(time_dates) == length(expected_dates) &&
      !anyDuplicated(time_dates) &&
      isTRUE(all(
        as.Date(time_dates) == expected_dates
      ))
  )
  
  # ----------------------------------------------------------
  # Rainfall variable
  # ----------------------------------------------------------
  
  if (!"precip" %in% names(nc$var)) {
    
    stop(
      "Precipitation variable absent for ",
      year
    )
    
  }
  
  precipitation <- nc$var$precip
  
  precipitation_units <- precipitation$units
  
  precipitation_dimensions <- vapply(
    precipitation$dim,
    function(d) d$name,
    character(1)
  )
  
  # ----------------------------------------------------------
  # Coordinate arrays
  # ----------------------------------------------------------
  
  latitude <- as.numeric(
    lat_dimension$vals
  )
  
  longitude <- as.numeric(
    lon_dimension$vals
  )
  
  # ----------------------------------------------------------
  # Global attributes
  # ----------------------------------------------------------
  
  version_attribute <- ncdf4::ncatt_get(
    nc,
    0,
    "agcd_version"
  )
  
  version <- if (
    isTRUE(version_attribute$hasatt)
  ) {
    as.character(version_attribute$value)
  } else {
    NA_character_
  }
  
  licence_attribute <- ncdf4::ncatt_get(
    nc,
    0,
    "licence"
  )
  
  licence <- if (
    isTRUE(licence_attribute$hasatt)
  ) {
    as.character(licence_attribute$value)
  } else {
    NA_character_
  }
  
  # ----------------------------------------------------------
  # Return metadata
  # ----------------------------------------------------------
  
  summary <- data.table(
    year = year,
    filename = selected$filename,
    dataset_path = selected$dataset_path,
    time_steps = length(time_values),
    expected_time_steps = expected_days(year),
    first_date = min(time_dates),
    last_date = max(time_dates),
    dates_complete = dates_complete,
    calendar = calendar,
    time_units = time_units,
    rainfall_units = precipitation_units,
    rainfall_dimensions = paste(
      precipitation_dimensions,
      collapse = ","
    ),
    longitude_count = length(longitude),
    latitude_count = length(latitude),
    longitude_min = min(longitude),
    longitude_max = max(longitude),
    latitude_min = min(latitude),
    latitude_max = max(latitude),
    agcd_version = version,
    licence = licence
  )
  
  list(
    summary = summary,
    latitude = latitude,
    longitude = longitude
  )
  
}


# ------------------------------------------------------------
# 10. Inspect representative years
# ------------------------------------------------------------

inspection_results <- list()

for (year in inspection_years) {
  
  result <- tryCatch(
    inspect_agcd_file(year),
    error = function(e) e
  )
  
  if (inherits(result, "error")) {
    
    stop(
      "AGCD inspection failed for ",
      year,
      ": ",
      conditionMessage(result)
    )
    
  }
  
  inspection_results[[as.character(year)]] <- result
  
}

inspection_summary <- rbindlist(
  lapply(
    inspection_results,
    function(x) x$summary
  ),
  fill = TRUE
)

fwrite(
  inspection_summary,
  file.path(
    output_dir,
    "bom_agcd_representative_year_checks_v1.csv"
  )
)


# ------------------------------------------------------------
# 11. Verify historical time completeness
# ------------------------------------------------------------

if (!all(
  inspection_summary$dates_complete
)) {
  
  stop(
    "At least one representative AGCD year ",
    "has incomplete daily time coordinates."
  )
  
}

if (!all(
  inspection_summary$time_steps ==
  inspection_summary$expected_time_steps
)) {
  
  stop(
    "Unexpected number of daily time steps."
  )
  
}


# ------------------------------------------------------------
# 12. Compare AGCD grids across years
# ------------------------------------------------------------

reference_year <- as.character(
  inspection_years[1L]
)

reference_lat <- inspection_results[[reference_year]]$latitude

reference_lon <- inspection_results[[reference_year]]$longitude

grid_consistency <- rbindlist(
  lapply(
    names(inspection_results),
    function(year_text) {
      
      current <- inspection_results[[year_text]]
      
      lat <- current$latitude
      lon <- current$longitude
      
      latitude_match <- (
        length(lat) == length(reference_lat) &&
          max(
            abs(lat - reference_lat)
          ) <= coordinate_tolerance
      )
      
      longitude_match <- (
        length(lon) == length(reference_lon) &&
          max(
            abs(lon - reference_lon)
          ) <= coordinate_tolerance
      )
      
      data.table(
        year = as.integer(year_text),
        latitude_match = latitude_match,
        longitude_match = longitude_match
      )
      
    }
  )
)

if (!all(
  grid_consistency$latitude_match &
  grid_consistency$longitude_match
)) {
  
  stop(
    "AGCD coordinate grids differ between ",
    "representative historical years."
  )
  
}


# ------------------------------------------------------------
# 13. Open representative ACCESS-S2 forecast
# ------------------------------------------------------------

message(
  "Inspecting ACCESS-S2 reference grid"
)

access_nc <- ncdf4::nc_open(
  access_dap_url
)

# Extract coordinates before closing.

access_lat <- as.numeric(
  access_nc$dim$lat$vals
)

access_lon <- as.numeric(
  access_nc$dim$lon$vals
)

ncdf4::nc_close(
  access_nc
)


# ------------------------------------------------------------
# 14. Exact coordinate-array comparison
# ------------------------------------------------------------

latitude_count_match <- (
  length(reference_lat) ==
    length(access_lat)
)

longitude_count_match <- (
  length(reference_lon) ==
    length(access_lon)
)

latitude_max_difference <- if (
  latitude_count_match
) {
  
  max(
    abs(reference_lat - access_lat)
  )
  
} else {
  
  NA_real_
  
}

longitude_max_difference <- if (
  longitude_count_match
) {
  
  max(
    abs(reference_lon - access_lon)
  )
  
} else {
  
  NA_real_
  
}

latitude_match <- (
  latitude_count_match &&
    latitude_max_difference <= coordinate_tolerance
)

longitude_match <- (
  longitude_count_match &&
    longitude_max_difference <= coordinate_tolerance
)

grid_comparison <- data.table(
  comparison = c(
    "latitude",
    "longitude"
  ),
  
  agcd_count = c(
    length(reference_lat),
    length(reference_lon)
  ),
  
  access_count = c(
    length(access_lat),
    length(access_lon)
  ),
  
  maximum_absolute_difference = c(
    latitude_max_difference,
    longitude_max_difference
  ),
  
  tolerance = coordinate_tolerance,
  
  compatible = c(
    latitude_match,
    longitude_match
  )
)

fwrite(
  grid_comparison,
  file.path(
    output_dir,
    "bom_agcd_access_coordinate_comparison_v1.csv"
  )
)


# ------------------------------------------------------------
# 15. Establish common verification grid
# ------------------------------------------------------------

# Only declare direct compatibility if both complete
# coordinate arrays agree within the specified tolerance.

direct_grid_compatibility <- all(
  grid_comparison$compatible
)

grid_contract <- data.table(
  agcd_reference_year = as.integer(reference_year),
  longitude_count = length(reference_lon),
  latitude_count = length(reference_lat),
  longitude_min = min(reference_lon),
  longitude_max = max(reference_lon),
  latitude_min = min(reference_lat),
  latitude_max = max(reference_lat),
  longitude_spacing = median(diff(reference_lon)),
  latitude_spacing = median(diff(reference_lat)),
  coordinate_tolerance = coordinate_tolerance,
  access_s2_grid_compatible = direct_grid_compatibility
)

fwrite(
  grid_contract,
  file.path(
    metadata_dir,
    "bom_national_verification_grid_contract_v1.csv"
  )
)

if (!direct_grid_compatibility) {
  
  warning(
    "AGCD and ACCESS-S2 coordinate arrays are ",
    "not directly compatible. ",
    "A spatial alignment procedure will be required."
  )
  
}


# ------------------------------------------------------------
# 16. Save coordinate arrays
# ------------------------------------------------------------

# Coordinates are metadata, not rainfall observations.
#
# Preserve these to support reproducible grid checks.

longitude_table <- data.table(
  longitude_index = seq_along(reference_lon),
  longitude = reference_lon
)

latitude_table <- data.table(
  latitude_index = seq_along(reference_lat),
  latitude = reference_lat
)

fwrite(
  longitude_table,
  file.path(
    metadata_dir,
    "bom_agcd_longitude_coordinates_v1.csv"
  )
)

fwrite(
  latitude_table,
  file.path(
    metadata_dir,
    "bom_agcd_latitude_coordinates_v1.csv"
  )
)


# ------------------------------------------------------------
# 17. Save provenance
# ------------------------------------------------------------

provenance <- data.table(
  dataset = "AGCD calibrated daily precipitation",
  version = inspection_summary$agcd_version[1L],
  reference_year = as.integer(reference_year),
  historical_start = historical_start,
  historical_end = historical_end,
  annual_files_present = sum(coverage$available),
  annual_files_expected = length(historical_years),
  representative_years_checked = paste(
    inspection_years,
    collapse = ","
  ),
  access_s2_grid_compatible = direct_grid_compatibility,
  audit_date = as.character(Sys.Date())
)

fwrite(
  provenance,
  file.path(
    metadata_dir,
    "bom_agcd_historical_coverage_provenance_v1.csv"
  )
)


# ------------------------------------------------------------
# 18. Final console summary
# ------------------------------------------------------------

cat(
  "\n",
  "====================================================\n",
  "BOM AGCD HISTORICAL COVERAGE AUDIT COMPLETE\n",
  "====================================================\n",
  sep = ""
)

cat(
  "Historical years expected:",
  length(historical_years),
  "\n"
)

cat(
  "Historical annual files present:",
  sum(coverage$available),
  "\n"
)

cat(
  "Missing years:",
  sum(!coverage$available),
  "\n"
)

cat("\nRepresentative year checks:\n")

print(
  inspection_summary[
    ,
    .(
      year,
      time_steps,
      expected_time_steps,
      first_date,
      last_date,
      dates_complete,
      rainfall_units
    )
  ]
)

cat("\nAGCD grid consistency:\n")

print(grid_consistency)

cat("\nACCESS-S2 coordinate comparison:\n")

print(grid_comparison)

cat("\nNational verification grid contract:\n")

print(grid_contract)

cat(
  "\n",
  "IMPORTANT:\n",
  "Historical file availability and representative time\n",
  "coordinates have been audited.\n",
  "\n",
  "This does not establish complete rainfall values,\n",
  "observational independence or calibration validity.\n",
  "\n",
  "No full gridded rainfall arrays were downloaded.\n",
  sep = ""
)