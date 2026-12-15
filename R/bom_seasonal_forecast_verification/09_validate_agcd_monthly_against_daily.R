# ============================================================
# 09_validate_agcd_monthly_against_daily.R
#
# Bureau of Meteorology Seasonal Forecast Verification
#
# Validate direct AGCD monthly rainfall against the
# independently aggregated AGCD daily rainfall pilot.
#
# Jason West
#
# PURPOSE
# -------
# 1. Compare January 2000 rainfall totals.
# 2. Verify identical spatial coordinates.
# 3. Compare missing-value masks.
# 4. Quantify absolute and relative differences.
# 5. Establish numerical agreement.
# 6. Determine whether direct monthly acquisition is suitable.
#
# MEMORY MANAGEMENT
# -----------------
# Read small spatial tiles.
# Never load complete national rainfall grids.
# Do not retain tile arrays after processing.
#
# IMPORTANT
# ---------
# No bulk acquisition.
# No changes to the agricultural project.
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

pilot_year <- 2000L
pilot_month <- 1L

target_month <- as.Date("2000-01-01")

# Small spatial tiles.

tile_lon <- 64L
tile_lat <- 64L

# Numerical agreement criteria.
#
# These are exploratory validation tolerances,
# not claims about observational accuracy.

absolute_tolerance_mm <- 0.01

relative_tolerance <- 0.001

coordinate_tolerance <- 1e-4

# Preserve a small diagnostic sample.

maximum_sample_rows <- 1000L

# Existing daily aggregation output from script 07.

daily_file <- file.path(
  "data-raw",
  project_name,
  "agcd_monthly_pilot",
  "agcd_r005_monthly_200001_pilot.nc"
)

# Direct monthly AGCD product.

monthly_url <- paste0(
  "https://thredds.nci.org.au/thredds/dodsC/",
  "zv2/agcd/v1/precip/total/r005/01month/",
  "agcd_v1_precip_total_r005_monthly_2000.nc"
)

if (!file.exists(daily_file)) {
  stop(
    "Daily aggregation pilot not found: ",
    daily_file
  )
}


# ------------------------------------------------------------
# 2. Helper functions
# ------------------------------------------------------------

month_start <- function(date) {
  as.Date(
    format(date, "%Y-%m-01")
  )
}


# Convert supported NetCDF time coordinates into dates.

get_time_dates <- function(nc) {
  
  if (!"time" %in% names(nc$dim)) {
    stop("NetCDF has no time dimension")
  }
  
  time_dimension <- nc$dim$time
  
  units <- time_dimension$units
  
  if (!grepl("^days since ", units)) {
    stop(
      "Unsupported time units: ",
      units
    )
  }
  
  origin_text <- sub(
    "^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$",
    "\\1",
    units
  )
  
  origin <- as.Date(origin_text)
  
  if (is.na(origin)) {
    stop("Could not parse NetCDF time origin")
  }
  
  calendar_attribute <- ncatt_get(
    nc,
    "time",
    "calendar"
  )
  
  if (isTRUE(calendar_attribute$hasatt)) {
    
    calendar <- as.character(
      calendar_attribute$value
    )
    
    if (!calendar %in% c(
      "standard",
      "gregorian",
      "proleptic_gregorian"
    )) {
      stop(
        "Unsupported calendar: ",
        calendar
      )
    }
  }
  
  origin + floor(
    as.numeric(time_dimension$vals)
  )
}


# Read a single spatial tile.
#
# The variable must have dimensions:
# lon, lat, time.

read_tile <- function(
    nc,
    variable,
    lon_start,
    lat_start,
    lon_count,
    lat_count,
    time_index
) {
  
  values <- ncvar_get(
    nc,
    variable,
    start = c(
      lon_start,
      lat_start,
      time_index
    ),
    count = c(
      lon_count,
      lat_count,
      1L
    ),
    collapse_degen = FALSE
  )
  
  array(
    values,
    dim = c(
      lon_count,
      lat_count
    )
  )
}


# ------------------------------------------------------------
# 3. Main validation function
# ------------------------------------------------------------

validate_monthly_product <- function() {
  
  start_time <- Sys.time()
  
  # Open connections inside the function.
  #
  # on.exit() closes each connection exactly once.
  
  daily_nc <- nc_open(daily_file)
  
  on.exit(
    try(
      nc_close(daily_nc),
      silent = TRUE
    ),
    add = TRUE
  )
  
  monthly_nc <- nc_open(monthly_url)
  
  on.exit(
    try(
      nc_close(monthly_nc),
      silent = TRUE
    ),
    add = TRUE
  )
  
  
  # ----------------------------------------------------------
  # 4. Validate variables and dimensions
  # ----------------------------------------------------------
  
  if (!"precip_total" %in% names(daily_nc$var)) {
    stop(
      "Daily pilot missing precip_total"
    )
  }
  
  if (!"precip" %in% names(monthly_nc$var)) {
    stop(
      "Monthly AGCD file missing precip"
    )
  }
  
  daily_dimensions <- vapply(
    daily_nc$var$precip_total$dim,
    function(d) d$name,
    character(1)
  )
  
  monthly_dimensions <- vapply(
    monthly_nc$var$precip$dim,
    function(d) d$name,
    character(1)
  )
  
  expected_dimensions <- c(
    "lon",
    "lat",
    "time"
  )
  
  if (
    !identical(
      daily_dimensions,
      expected_dimensions
    ) ||
    !identical(
      monthly_dimensions,
      expected_dimensions
    )
  ) {
    stop(
      "Unexpected NetCDF dimension order"
    )
  }
  
  
  # ----------------------------------------------------------
  # 5. Validate units
  # ----------------------------------------------------------
  
  daily_units <- ncatt_get(
    daily_nc,
    "precip_total",
    "units"
  )
  
  monthly_units <- ncatt_get(
    monthly_nc,
    "precip",
    "units"
  )
  
  if (
    !isTRUE(daily_units$hasatt) ||
    !isTRUE(monthly_units$hasatt) ||
    daily_units$value != "mm" ||
    monthly_units$value != "mm"
  ) {
    stop(
      "Unexpected rainfall units"
    )
  }
  
  
  # ----------------------------------------------------------
  # 6. Compare coordinate arrays
  # ----------------------------------------------------------
  
  daily_lon <- as.numeric(
    daily_nc$dim$lon$vals
  )
  
  daily_lat <- as.numeric(
    daily_nc$dim$lat$vals
  )
  
  monthly_lon <- as.numeric(
    monthly_nc$dim$lon$vals
  )
  
  monthly_lat <- as.numeric(
    monthly_nc$dim$lat$vals
  )
  
  if (
    length(daily_lon) != length(monthly_lon) ||
    length(daily_lat) != length(monthly_lat)
  ) {
    stop(
      "AGCD grid dimensions differ"
    )
  }
  
  longitude_difference <- max(
    abs(daily_lon - monthly_lon)
  )
  
  latitude_difference <- max(
    abs(daily_lat - monthly_lat)
  )
  
  if (
    longitude_difference > coordinate_tolerance ||
    latitude_difference > coordinate_tolerance
  ) {
    stop(
      "AGCD coordinate arrays do not match"
    )
  }
  
  nx <- length(daily_lon)
  ny <- length(daily_lat)
  
  total_cells <- as.double(nx) * ny
  
  
  # ----------------------------------------------------------
  # 7. Identify January 2000
  # ----------------------------------------------------------
  
  monthly_dates <- get_time_dates(
    monthly_nc
  )
  
  monthly_months <- month_start(
    monthly_dates
  )
  
  if (anyDuplicated(monthly_months)) {
    stop(
      "Duplicate monthly time coordinates"
    )
  }
  
  time_index <- match(
    target_month,
    monthly_months
  )
  
  if (is.na(time_index)) {
    stop(
      "January 2000 not found in monthly AGCD file"
    )
  }
  
  if (daily_nc$dim$time$len != 1L) {
    stop(
      "Daily pilot output should contain one month"
    )
  }
  
  
  # ----------------------------------------------------------
  # 8. Initialise comparison statistics
  # ----------------------------------------------------------
  
  ntiles <- 0L
  
  n_both_valid <- 0
  
  n_both_missing <- 0
  
  n_daily_only <- 0
  
  n_monthly_only <- 0
  
  n_matching <- 0
  
  n_outside_tolerance <- 0
  
  sum_absolute_difference <- 0
  
  sum_squared_difference <- 0
  
  maximum_absolute_difference <- 0
  
  sum_daily_rainfall <- 0
  
  sum_monthly_rainfall <- 0
  
  sample_records <- list()
  
  sample_count <- 0L
  
  
  # ----------------------------------------------------------
  # 9. Tile-by-tile comparison
  # ----------------------------------------------------------
  
  for (
    lat_start in seq.int(
      1L,
      ny,
      by = tile_lat
    )
  ) {
    
    lat_count <- min(
      tile_lat,
      ny - lat_start + 1L
    )
    
    for (
      lon_start in seq.int(
        1L,
        nx,
        by = tile_lon
      )
    ) {
      
      lon_count <- min(
        tile_lon,
        nx - lon_start + 1L
      )
      
      # Read only one tile from each dataset.
      
      daily_values <- read_tile(
        daily_nc,
        "precip_total",
        lon_start,
        lat_start,
        lon_count,
        lat_count,
        1L
      )
      
      monthly_values <- read_tile(
        monthly_nc,
        "precip",
        lon_start,
        lat_start,
        lon_count,
        lat_count,
        time_index
      )
      
      # ncdf4 normally converts declared fill values
      # to NA. The magnitude checks provide an
      # additional safeguard.
      
      daily_valid <- (
        is.finite(daily_values) &
          daily_values >= 0 &
          daily_values < 1e19
      )
      
      monthly_valid <- (
        is.finite(monthly_values) &
          monthly_values >= 0 &
          monthly_values < 1e19
      )
      
      both_valid <- (
        daily_valid & monthly_valid
      )
      
      both_missing <- (
        !daily_valid & !monthly_valid
      )
      
      daily_only <- (
        daily_valid & !monthly_valid
      )
      
      monthly_only <- (
        !daily_valid & monthly_valid
      )
      
      n_both_valid <- n_both_valid +
        sum(both_valid)
      
      n_both_missing <- n_both_missing +
        sum(both_missing)
      
      n_daily_only <- n_daily_only +
        sum(daily_only)
      
      n_monthly_only <- n_monthly_only +
        sum(monthly_only)
      
      
      # --------------------------------------------------------
      # 10. Numerical differences
      # --------------------------------------------------------
      
      if (any(both_valid)) {
        
        daily_selected <- daily_values[
          both_valid
        ]
        
        monthly_selected <- monthly_values[
          both_valid
        ]
        
        difference <- (
          monthly_selected -
            daily_selected
        )
        
        absolute_difference <- abs(
          difference
        )
        
        relative_difference <- (
          absolute_difference /
            pmax(
              abs(daily_selected),
              1
            )
        )
        
        matching <- (
          absolute_difference <=
            absolute_tolerance_mm
        ) | (
          relative_difference <=
            relative_tolerance
        )
        
        n_matching <- n_matching +
          sum(matching)
        
        n_outside_tolerance <-
          n_outside_tolerance +
          sum(!matching)
        
        sum_absolute_difference <-
          sum_absolute_difference +
          sum(absolute_difference)
        
        sum_squared_difference <-
          sum_squared_difference +
          sum(difference^2)
        
        maximum_absolute_difference <- max(
          maximum_absolute_difference,
          max(absolute_difference)
        )
        
        sum_daily_rainfall <-
          sum_daily_rainfall +
          sum(daily_selected)
        
        sum_monthly_rainfall <-
          sum_monthly_rainfall +
          sum(monthly_selected)
        
        
        # ------------------------------------------------------
        # 11. Preserve a small diagnostic sample
        # ------------------------------------------------------
        
        if (
          sample_count < maximum_sample_rows
        ) {
          
          available_slots <- (
            maximum_sample_rows -
              sample_count
          )
          
          selected_indices <- which(
            both_valid,
            arr.ind = TRUE
          )
          
          keep <- seq_len(
            min(
              nrow(selected_indices),
              available_slots
            )
          )
          
          selected_indices <- selected_indices[
            keep,
            ,
            drop = FALSE
          ]
          
          if (nrow(selected_indices) > 0L) {
            
            global_lon_index <- (
              lon_start +
                selected_indices[, 1L] -
                1L
            )
            
            global_lat_index <- (
              lat_start +
                selected_indices[, 2L] -
                1L
            )
            
            daily_sample <- daily_values[
              cbind(
                selected_indices[, 1L],
                selected_indices[, 2L]
              )
            ]
            
            monthly_sample <- monthly_values[
              cbind(
                selected_indices[, 1L],
                selected_indices[, 2L]
              )
            ]
            
            sample_records[[length(sample_records) + 1L]] <- data.table(
              longitude = daily_lon[
                global_lon_index
              ],
              latitude = daily_lat[
                global_lat_index
              ],
              daily_aggregated_mm =
                as.numeric(daily_sample),
              direct_monthly_mm =
                as.numeric(monthly_sample),
              difference_mm =
                as.numeric(
                  monthly_sample -
                    daily_sample
                )
            )
            
            sample_count <- (
              sample_count +
                nrow(selected_indices)
            )
          }
        }
      }
      
      
      # --------------------------------------------------------
      # 12. Release tile memory
      # --------------------------------------------------------
      
      rm(
        daily_values,
        monthly_values,
        daily_valid,
        monthly_valid,
        both_valid,
        both_missing,
        daily_only,
        monthly_only
      )
      
      ntiles <- ntiles + 1L
      
      if (ntiles %% 20L == 0L) {
        message(
          "Completed comparison tiles: ",
          ntiles
        )
      }
    }
  }
  
  
  # ----------------------------------------------------------
  # 13. Calculate summary statistics
  # ----------------------------------------------------------
  
  if (n_both_valid == 0L) {
    stop(
      "No valid grid cells available for comparison"
    )
  }
  
  mean_absolute_difference <- (
    sum_absolute_difference /
      n_both_valid
  )
  
  root_mean_squared_difference <- sqrt(
    sum_squared_difference /
      n_both_valid
  )
  
  matching_fraction <- (
    n_matching /
      n_both_valid
  )
  
  mask_agreement_fraction <- (
    (n_both_valid + n_both_missing) /
      total_cells
  )
  
  elapsed_seconds <- as.numeric(
    difftime(
      Sys.time(),
      start_time,
      units = "secs"
    )
  )
  
  
  # ----------------------------------------------------------
  # 14. Validation decision
  # ----------------------------------------------------------
  
  mask_consistent <- (
    n_daily_only == 0L &&
      n_monthly_only == 0L
  )
  
  numerical_agreement <- (
    n_outside_tolerance == 0L
  )
  
  validation_passed <- (
    mask_consistent &&
      numerical_agreement
  )
  
  
  # ----------------------------------------------------------
  # 15. Return results
  # ----------------------------------------------------------
  
  summary <- data.table(
    month = format(
      target_month,
      "%Y-%m"
    ),
    
    grid_cells = total_cells,
    
    tiles = ntiles,
    
    both_valid = n_both_valid,
    
    both_missing = n_both_missing,
    
    daily_only = n_daily_only,
    
    monthly_only = n_monthly_only,
    
    matching_cells = n_matching,
    
    outside_tolerance = n_outside_tolerance,
    
    matching_fraction = matching_fraction,
    
    mask_agreement_fraction =
      mask_agreement_fraction,
    
    mean_absolute_difference_mm =
      mean_absolute_difference,
    
    rmse_difference_mm =
      root_mean_squared_difference,
    
    maximum_absolute_difference_mm =
      maximum_absolute_difference,
    
    mean_daily_aggregated_mm =
      sum_daily_rainfall / n_both_valid,
    
    mean_direct_monthly_mm =
      sum_monthly_rainfall / n_both_valid,
    
    mask_consistent = mask_consistent,
    
    numerical_agreement =
      numerical_agreement,
    
    validation_passed =
      validation_passed,
    
    elapsed_seconds =
      elapsed_seconds
  )
  
  samples <- if (length(sample_records)) {
    
    rbindlist(
      sample_records,
      fill = TRUE
    )
    
  } else {
    
    data.table()
  }
  
  list(
    summary = summary,
    samples = samples
  )
}


# ------------------------------------------------------------
# 16. Execute validation
# ------------------------------------------------------------

start_time <- Sys.time()

message(
  "Validating January 2000 AGCD monthly rainfall"
)

result <- validate_monthly_product()


# ------------------------------------------------------------
# 17. Save outputs
# ------------------------------------------------------------

summary_path <- file.path(
  output_dir,
  "bom_agcd_monthly_daily_validation_v1.csv"
)

sample_path <- file.path(
  output_dir,
  "bom_agcd_monthly_daily_diagnostic_sample_v1.csv"
)

fwrite(
  result$summary,
  summary_path
)

if (nrow(result$samples) > 0L) {
  
  fwrite(
    result$samples,
    sample_path
  )
}


# ------------------------------------------------------------
# 18. Save provenance
# ------------------------------------------------------------

provenance <- data.table(
  validation_month = "2000-01",
  
  daily_aggregation_file =
    daily_file,
  
  daily_aggregation_sha256 =
    digest::digest(
      file = daily_file,
      algo = "sha256",
      serialize = FALSE
    ),
  
  monthly_source_url =
    monthly_url,
  
  absolute_tolerance_mm =
    absolute_tolerance_mm,
  
  relative_tolerance =
    relative_tolerance,
  
  coordinate_tolerance =
    coordinate_tolerance,
  
  validation_date =
    as.character(Sys.Date()),
  
  validation_passed =
    result$summary$validation_passed
)

fwrite(
  provenance,
  file.path(
    metadata_dir,
    "bom_agcd_monthly_daily_validation_provenance_v1.csv"
  )
)


# ------------------------------------------------------------
# 19. Console summary
# ------------------------------------------------------------

cat(
  "\n",
  "====================================================\n",
  "BOM AGCD MONTHLY VALIDATION COMPLETE\n",
  "====================================================\n",
  sep = ""
)

print(
  result$summary[
    ,
    .(
      month,
      grid_cells,
      tiles,
      both_valid,
      both_missing,
      matching_fraction,
      mean_absolute_difference_mm,
      rmse_difference_mm,
      maximum_absolute_difference_mm,
      validation_passed,
      elapsed_seconds
    )
  ]
)

if (isTRUE(
  result$summary$validation_passed
)) {
  
  cat(
    "\n",
    "RESULT: Direct monthly AGCD rainfall agrees ",
    "with the daily aggregation within the ",
    "prespecified tolerances.\n",
    sep = ""
  )
  
} else {
  
  cat(
    "\n",
    "RESULT: Monthly and daily aggregation ",
    "do not fully agree within the ",
    "prespecified tolerances.\n",
    "\n",
    "Do not approve bulk monthly acquisition ",
    "until discrepancies are investigated.\n",
    sep = ""
  )
}

cat(
  "\n",
  "IMPORTANT:\n",
  "Only January 2000 has been validated.\n",
  "No full historical acquisition was performed.\n",
  "ACCESS-S2 calibration independence remains unresolved.\n",
  sep = ""
)