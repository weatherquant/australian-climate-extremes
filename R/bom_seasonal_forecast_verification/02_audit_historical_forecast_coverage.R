# ============================================================
# 02_audit_historical_forecast_coverage.R
#
# Bureau of Meteorology seasonal forecast verification
#
# Historical ACCESS-S2 forecast coverage audit
#
# Jason West
#
# PURPOSE
# -------
# 1. Inspect actual ACCESS-S2 NetCDF file inventories.
# 2. Determine historical coverage during 1981-2018.
# 3. Compare raw and calibrated hindcast availability.
# 4. Examine rainfall, Tmax and Tmin products.
# 5. Identify ensemble-member availability.
# 6. Examine initialisation calendars and missing dates.
# 7. Produce year/month coverage matrices.
# 8. Identify candidate seasonal ensemble configurations.
#
# IMPORTANT
# ---------
# Metadata only.
# No gridded forecast data downloads.
# No changes to the agricultural forecasting project.
#
# Run from the australian-climate-extremes repository root.
# ============================================================


# ------------------------------------------------------------
# 0. Packages
# ------------------------------------------------------------

required_packages <- c(
  "data.table",
  "xml2",
  "curl",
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
  library(xml2)
  library(curl)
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

cache_dir <- file.path(
  "data-raw",
  project_name,
  "catalog_cache"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  metadata_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  cache_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

base_url <- "https://thredds.nci.org.au"

catalog_root <- paste0(
  base_url,
  "/thredds/catalog/ux62/access-s2"
)

historical_start <- 1981L
historical_end <- 2018L

# Keep acquisition bounded.
#
# Three variables:
# pr, tasmax, tasmin
#
# Two products:
# raw_model, calibrated
#
# Three ensemble directories:
# e01, e02, e03
#
# Maximum requests = 18.

variables <- c(
  "pr",
  "tasmax",
  "tasmin"
)

products <- c(
  "raw_model",
  "calibrated"
)

members <- c(
  "e01",
  "e02",
  "e03"
)

temporal_resolution <- "monthly"

max_requests <- 18L

request_timeout_seconds <- 90L

request_pause_seconds <- 0.5

overwrite_cache <- FALSE


# ------------------------------------------------------------
# 2. Construct catalogue targets
# ------------------------------------------------------------

catalog_targets <- CJ(
  product = products,
  variable = variables,
  member = members
)

catalog_targets[
  ,
  relative_path := sprintf(
    "hindcast/%s/atmos/%s/%s/%s/catalog.xml",
    product,
    variable,
    temporal_resolution,
    member
  )
]

catalog_targets[
  ,
  catalog_url := paste0(
    catalog_root,
    "/",
    relative_path
  )
]

setorder(
  catalog_targets,
  product,
  variable,
  member
)

cat(
  "\nCatalogue targets:",
  nrow(catalog_targets),
  "\n"
)

stopifnot(
  nrow(catalog_targets) <= max_requests
)


# ------------------------------------------------------------
# 3. Catalogue retrieval
# ------------------------------------------------------------

fetch_catalog <- function(url) {
  
  cache_name <- paste0(
    digest::digest(
      url,
      algo = "sha256"
    ),
    ".xml"
  )
  
  cache_path <- file.path(
    cache_dir,
    cache_name
  )
  
  if (
    !file.exists(cache_path) ||
    overwrite_cache
  ) {
    
    temporary_path <- paste0(
      cache_path,
      ".part"
    )
    
    if (file.exists(temporary_path)) {
      unlink(temporary_path)
    }
    
    handle <- curl::new_handle(
      timeout = request_timeout_seconds,
      connecttimeout = 20,
      failonerror = TRUE,
      followlocation = TRUE,
      useragent = "BOM ACCESS-S2 historical coverage audit"
    )
    
    curl::curl_download(
      url,
      temporary_path,
      handle = handle,
      quiet = TRUE
    )
    
    # Validate XML before promoting to cache.
    
    xml2::read_xml(
      temporary_path
    )
    
    if (!file.rename(
      temporary_path,
      cache_path
    )) {
      
      stop(
        "Could not save catalogue cache: ",
        cache_path
      )
      
    }
    
    Sys.sleep(request_pause_seconds)
    
  }
  
  document <- xml2::read_xml(
    cache_path
  )
  
  checksum <- digest::digest(
    file = cache_path,
    algo = "sha256",
    serialize = FALSE
  )
  
  list(
    document = document,
    cache_path = cache_path,
    sha256 = checksum
  )
  
}


# ------------------------------------------------------------
# 4. Extract dataset entries
# ------------------------------------------------------------

extract_datasets <- function(
    document,
    catalog_url
) {
  
  nodes <- xml2::xml_find_all(
    document,
    "//*[local-name()='dataset'][@urlPath]"
  )
  
  if (length(nodes) == 0L) {
    
    return(data.table())
    
  }
  
  data.table(
    catalog_url = catalog_url,
    
    filename = xml2::xml_attr(
      nodes,
      "name"
    ),
    
    dataset_path = xml2::xml_attr(
      nodes,
      "urlPath"
    ),
    
    dataset_id = xml2::xml_attr(
      nodes,
      "ID"
    )
  )
  
}


# ------------------------------------------------------------
# 5. Retrieve the 18 catalogues
# ------------------------------------------------------------

audit_records <- list()

dataset_records <- list()

for (i in seq_len(nrow(catalog_targets))) {
  
  target <- catalog_targets[i]
  
  message(
    "[",
    i,
    "/",
    nrow(catalog_targets),
    "] ",
    target$product,
    " / ",
    target$variable,
    " / ",
    target$member
  )
  
  result <- tryCatch(
    fetch_catalog(
      target$catalog_url
    ),
    error = function(e) e
  )
  
  if (inherits(result, "error")) {
    
    audit_records[[length(audit_records) + 1L]] <-
      data.table(
        product = target$product,
        variable = target$variable,
        member = target$member,
        catalog_url = target$catalog_url,
        status = "error",
        detail = conditionMessage(result),
        cache_path = NA_character_,
        sha256 = NA_character_
      )
    
    next
    
  }
  
  audit_records[[length(audit_records) + 1L]] <-
    data.table(
      product = target$product,
      variable = target$variable,
      member = target$member,
      catalog_url = target$catalog_url,
      status = "ok",
      detail = "",
      cache_path = result$cache_path,
      sha256 = result$sha256
    )
  
  datasets <- extract_datasets(
    result$document,
    target$catalog_url
  )
  
  if (nrow(datasets) > 0L) {
    
    datasets[
      ,
      `:=`(
        product = target$product,
        variable = target$variable,
        member_directory = target$member
      )
    ]
    
    dataset_records[[length(dataset_records) + 1L]] <- datasets
    
  }
  
}


# ------------------------------------------------------------
# 6. Combine results
# ------------------------------------------------------------

audit <- rbindlist(
  audit_records,
  fill = TRUE
)

inventory <- if (length(dataset_records) > 0L) {
  
  rbindlist(
    dataset_records,
    fill = TRUE
  )
  
} else {
  
  data.table()
  
}

cat(
  "\nCatalogues inspected:",
  nrow(audit),
  "\n"
)

cat(
  "Successful:",
  sum(audit$status == "ok"),
  "\n"
)

cat(
  "Failed:",
  sum(audit$status != "ok"),
  "\n"
)

cat(
  "Dataset entries:",
  nrow(inventory),
  "\n"
)


# ------------------------------------------------------------
# 7. Save the request audit
# ------------------------------------------------------------

fwrite(
  audit,
  file.path(
    output_dir,
    "bom_access_s2_historical_catalog_audit_v1.csv"
  )
)

# Do not silently interpret missing catalogues
# as missing forecast data.

if (any(audit$status != "ok")) {
  
  warning(
    "Some catalogues could not be inspected. ",
    "Coverage results will be incomplete."
  )
  
}


# ------------------------------------------------------------
# 8. Validate and parse filenames
# ------------------------------------------------------------

if (nrow(inventory) == 0L) {
  
  stop(
    "No individual dataset entries were found. ",
    "Inspect catalogue URLs before continuing."
  )
  
}

# Expected example:
#
# maq5_pr_20150301_e01.nc
#
# We parse the date and member explicitly.

inventory[
  ,
  filename_valid := grepl(
    "^.+_[0-9]{8}_e[0-9]{2}\\.nc$",
    filename
  )
]

inventory[
  ,
  date_text := fifelse(
    filename_valid,
    sub(
      "^.+_([0-9]{8})_e[0-9]{2}\\.nc$",
      "\\1",
      filename
    ),
    NA_character_
  )
]

inventory[
  ,
  initialisation_date := as.Date(
    date_text,
    format = "%Y%m%d"
  )
]

inventory[
  ,
  member_filename := fifelse(
    filename_valid,
    sub(
      "^.+_(e[0-9]{2})\\.nc$",
      "\\1",
      filename
    ),
    NA_character_
  )
]

inventory[
  ,
  year := as.integer(
    format(
      initialisation_date,
      "%Y"
    )
  )
]

inventory[
  ,
  month := as.integer(
    format(
      initialisation_date,
      "%m"
    )
  )
]

inventory[
  ,
  day := as.integer(
    format(
      initialisation_date,
      "%d"
    )
  )
]

# Confirm that filename member agrees
# with the catalogue directory.

inventory[
  ,
  member_consistent :=
    !is.na(member_filename) &
    member_filename == member_directory
]

invalid_filenames <- inventory[
  !filename_valid |
    is.na(initialisation_date) |
    !member_consistent
]

if (nrow(invalid_filenames) > 0L) {
  
  fwrite(
    invalid_filenames,
    file.path(
      output_dir,
      "bom_access_s2_invalid_filenames_v1.csv"
    )
  )
  
  warning(
    nrow(invalid_filenames),
    " dataset entries require filename inspection."
  )
  
}


# ------------------------------------------------------------
# 9. Restrict historical analysis period
# ------------------------------------------------------------

historical_inventory <- inventory[
  filename_valid == TRUE &
    member_consistent == TRUE &
    !is.na(initialisation_date) &
    year >= historical_start &
    year <= historical_end
]

if (nrow(historical_inventory) == 0L) {
  
  stop(
    "No valid historical forecast files found ",
    "for 1981-2018."
  )
  
}

# Check duplicate dataset keys.

duplicate_keys <- historical_inventory[
  ,
  .N,
  by = .(
    product,
    variable,
    initialisation_date,
    member_filename
  )
][N > 1L]

if (nrow(duplicate_keys) > 0L) {
  
  stop(
    "Duplicate forecast keys detected. ",
    "Inspect the inventory before continuing."
  )
  
}


# ------------------------------------------------------------
# 10. Historical product coverage
# ------------------------------------------------------------

product_coverage <- historical_inventory[
  ,
  .(
    first_initialisation = min(initialisation_date),
    last_initialisation = max(initialisation_date),
    files = .N,
    years = uniqueN(year),
    months = uniqueN(month),
    members = uniqueN(member_filename)
  ),
  by = .(
    product,
    variable
  )
]

setorder(
  product_coverage,
  product,
  variable
)


# ------------------------------------------------------------
# 11. Annual coverage
# ------------------------------------------------------------

annual_coverage <- historical_inventory[
  ,
  .(
    files = .N,
    initialisation_dates = uniqueN(initialisation_date),
    members = uniqueN(member_filename)
  ),
  by = .(
    product,
    variable,
    year
  )
]

# Construct complete expected year/product/variable grid.
#
# Missing catalogue entries are reported as missing
# from the inventory, not necessarily absent from NCI.

annual_grid <- CJ(
  product = products,
  variable = variables,
  year = historical_start:historical_end
)

annual_coverage <- merge(
  annual_grid,
  annual_coverage,
  by = c(
    "product",
    "variable",
    "year"
  ),
  all.x = TRUE
)

annual_coverage[
  ,
  `:=`(
    files = fifelse(
      is.na(files),
      0L,
      files
    ),
    
    initialisation_dates = fifelse(
      is.na(initialisation_dates),
      0L,
      initialisation_dates
    ),
    
    members = fifelse(
      is.na(members),
      0L,
      members
    )
  )
]

setorder(
  annual_coverage,
  product,
  variable,
  year
)


# ------------------------------------------------------------
# 12. Monthly coverage
# ------------------------------------------------------------

monthly_coverage <- historical_inventory[
  ,
  .(
    files = .N,
    initialisation_dates = uniqueN(initialisation_date),
    members = uniqueN(member_filename)
  ),
  by = .(
    product,
    variable,
    year,
    month
  )
]

monthly_grid <- CJ(
  product = products,
  variable = variables,
  year = historical_start:historical_end,
  month = 1:12
)

monthly_coverage <- merge(
  monthly_grid,
  monthly_coverage,
  by = c(
    "product",
    "variable",
    "year",
    "month"
  ),
  all.x = TRUE
)

monthly_coverage[
  ,
  `:=`(
    files = fifelse(
      is.na(files),
      0L,
      files
    ),
    
    initialisation_dates = fifelse(
      is.na(initialisation_dates),
      0L,
      initialisation_dates
    ),
    
    members = fifelse(
      is.na(members),
      0L,
      members
    )
  )
]

setorder(
  monthly_coverage,
  product,
  variable,
  year,
  month
)


# ------------------------------------------------------------
# 13. Initialisation calendar
# ------------------------------------------------------------

# Identify which day-of-month values are represented.
#
# This is descriptive.
#
# The full seasonal ensemble must ultimately be
# reconstructed using the official ACCESS-S2
# initialisation calendar.

initialisation_calendar <- historical_inventory[
  ,
  .(
    files = .N,
    years_present = uniqueN(year)
  ),
  by = .(
    product,
    variable,
    month,
    day,
    member_filename
  )
]

setorder(
  initialisation_calendar,
  product,
  variable,
  month,
  day,
  member_filename
)


# ------------------------------------------------------------
# 14. Leap-year diagnostics
# ------------------------------------------------------------

# Our earlier agricultural pilot found that the
# March 2012 seasonal ensemble excluded 29 February.
#
# Check this explicitly across the archive.

leap_years <- c(
  1984L,
  1988L,
  1992L,
  1996L,
  2000L,
  2004L,
  2008L,
  2012L,
  2016L
)

leap_diagnostics <- historical_inventory[
  year %in% leap_years &
    month == 2 &
    day >= 20,
  .(
    files = .N,
    members = uniqueN(member_filename)
  ),
  by = .(
    product,
    variable,
    year,
    day
  )
]

setorder(
  leap_diagnostics,
  product,
  variable,
  year,
  day
)

# Specifically record 29 February.

feb29_inventory <- historical_inventory[
  month == 2 &
    day == 29
]


# ------------------------------------------------------------
# 15. Candidate seasonal ensemble coverage
# ------------------------------------------------------------

# We previously reconstructed March seasonal hindcasts
# using:
#
# February 21-28 plus March 1
# Three members per initialisation
#
# This gives 27 members.
#
# Here we audit that candidate configuration.
#
# It must not be generalised to other months without
# checking the official initialisation calendar.

march_ensemble_audit <- rbindlist(
  lapply(
    historical_start:historical_end,
    function(y) {
      
      reference_date <- as.Date(
        sprintf(
          "%04d-03-01",
          y
        )
      )
      
      initialisation_dates <- c(
        as.Date(
          sprintf(
            "%04d-02-%02d",
            y,
            21:28
          )
        ),
        reference_date
      )
      
      expected <- CJ(
        product = products,
        variable = variables,
        initialisation_date = initialisation_dates,
        member_filename = members
      )
      
      expected[
        ,
        year := y
      ]
      
      expected
    }
  )
)

available_keys <- unique(
  historical_inventory[
    ,
    .(
      product,
      variable,
      initialisation_date,
      member_filename
    )
  ]
)

march_ensemble_audit <- merge(
  march_ensemble_audit,
  available_keys[
    ,
    available := TRUE
  ],
  by = c(
    "product",
    "variable",
    "initialisation_date",
    "member_filename"
  ),
  all.x = TRUE
)

march_ensemble_audit[
  ,
  available := !is.na(available)
]

march_summary <- march_ensemble_audit[
  ,
  .(
    expected_members = .N,
    available_members = sum(available),
    missing_members = sum(!available),
    complete_27_member_ensemble = all(available)
  ),
  by = .(
    product,
    variable,
    year
  )
]

setorder(
  march_summary,
  product,
  variable,
  year
)

# Preserve missing combinations for inspection.

missing_march_members <- march_ensemble_audit[
  available == FALSE
]


# ------------------------------------------------------------
# 16. Raw versus calibrated comparison
# ------------------------------------------------------------

raw_keys <- unique(
  historical_inventory[
    product == "raw_model",
    .(
      variable,
      initialisation_date,
      member_filename
    )
  ]
)

calibrated_keys <- unique(
  historical_inventory[
    product == "calibrated",
    .(
      variable,
      initialisation_date,
      member_filename
    )
  ]
)

raw_keys[
  ,
  raw_available := TRUE
]

calibrated_keys[
  ,
  calibrated_available := TRUE
]

raw_calibrated_comparison <- merge(
  raw_keys,
  calibrated_keys,
  by = c(
    "variable",
    "initialisation_date",
    "member_filename"
  ),
  all = TRUE
)

raw_calibrated_comparison[
  ,
  `:=`(
    raw_available = !is.na(raw_available),
    calibrated_available = !is.na(calibrated_available)
  )
]

raw_calibrated_summary <- raw_calibrated_comparison[
  ,
  .(
    both_available = sum(
      raw_available & calibrated_available
    ),
    
    raw_only = sum(
      raw_available & !calibrated_available
    ),
    
    calibrated_only = sum(
      !raw_available & calibrated_available
    )
  ),
  by = variable
]


# ------------------------------------------------------------
# 17. Save outputs
# ------------------------------------------------------------

fwrite(
  inventory,
  file.path(
    output_dir,
    "bom_access_s2_complete_dataset_inventory_v1.csv"
  )
)

fwrite(
  historical_inventory,
  file.path(
    output_dir,
    "bom_access_s2_historical_inventory_1981_2018_v1.csv"
  )
)

fwrite(
  product_coverage,
  file.path(
    output_dir,
    "bom_access_s2_product_coverage_v1.csv"
  )
)

fwrite(
  annual_coverage,
  file.path(
    output_dir,
    "bom_access_s2_annual_coverage_v1.csv"
  )
)

fwrite(
  monthly_coverage,
  file.path(
    output_dir,
    "bom_access_s2_monthly_coverage_v1.csv"
  )
)

fwrite(
  initialisation_calendar,
  file.path(
    output_dir,
    "bom_access_s2_initialisation_calendar_v1.csv"
  )
)

fwrite(
  leap_diagnostics,
  file.path(
    output_dir,
    "bom_access_s2_leap_year_diagnostics_v1.csv"
  )
)

if (nrow(feb29_inventory) > 0L) {
  
  fwrite(
    feb29_inventory,
    file.path(
      output_dir,
      "bom_access_s2_feb29_inventory_v1.csv"
    )
  )
  
}

fwrite(
  march_summary,
  file.path(
    output_dir,
    "bom_access_s2_march_ensemble_coverage_v1.csv"
  )
)

if (nrow(missing_march_members) > 0L) {
  
  fwrite(
    missing_march_members,
    file.path(
      output_dir,
      "bom_access_s2_missing_march_members_v1.csv"
    )
  )
  
}

fwrite(
  raw_calibrated_summary,
  file.path(
    output_dir,
    "bom_access_s2_raw_calibrated_comparison_v1.csv"
  )
)


# ------------------------------------------------------------
# 18. Summary
# ------------------------------------------------------------

cat(
  "\n",
  "====================================================\n",
  "BOM ACCESS-S2 HISTORICAL COVERAGE AUDIT COMPLETE\n",
  "====================================================\n",
  sep = ""
)

cat(
  "Catalogues attempted:",
  nrow(audit),
  "\n"
)

cat(
  "Successful:",
  sum(audit$status == "ok"),
  "\n"
)

cat(
  "Failed:",
  sum(audit$status != "ok"),
  "\n"
)

cat(
  "Total dataset entries:",
  nrow(inventory),
  "\n"
)

cat(
  "Historical entries (1981-2018):",
  nrow(historical_inventory),
  "\n"
)

cat("\nProduct coverage:\n")

print(product_coverage)

cat("\nRaw versus calibrated availability:\n")

print(raw_calibrated_summary)

cat("\nMarch seasonal ensemble coverage:\n")

print(
  march_summary[
    ,
    .(
      product,
      variable,
      years = .N,
      complete_years = sum(
        complete_27_member_ensemble
      ),
      incomplete_years = sum(
        !complete_27_member_ensemble
      )
    ),
    by = .(
      product,
      variable
    )
  ][
    ,
    !c("product", "variable"),
    with = FALSE
  ]
)

cat("\nLeap-year observations:\n")

cat(
  "29 February forecast files:",
  nrow(feb29_inventory),
  "\n"
)

cat(
  "\n",
  "IMPORTANT:\n",
  "These results describe files listed in the inspected\n",
  "catalogues. They do not establish forecast calibration\n",
  "independence, operational availability or forecast skill.\n",
  "\n",
  "No gridded forecast data were downloaded.\n",
  sep = ""
)