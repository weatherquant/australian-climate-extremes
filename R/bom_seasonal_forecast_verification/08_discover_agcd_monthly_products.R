# ============================================================
# 08_discover_agcd_monthly_products.R
#
# Bureau of Meteorology Seasonal Forecast Verification
#
# AGCD direct monthly precipitation product discovery
#
# Jason West
#
# PURPOSE
# -------
# 1. Inspect AGCD precipitation catalogue branches.
# 2. Identify possible direct monthly rainfall products.
# 3. Preserve catalogue XML and provenance.
# 4. Inspect one representative monthly NetCDF file.
# 5. Establish variable, grid and time metadata.
# 6. Compare acquisition strategies.
# 7. Avoid unnecessary daily rainfall acquisition.
#
# IMPORTANT
# ---------
# Metadata only.
# No full gridded rainfall arrays downloaded.
# No changes to the agricultural project.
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
  "digest",
  "ncdf4"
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
  library(ncdf4)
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
  "agcd_monthly_catalog_cache"
)

for (directory in c(
  output_dir,
  metadata_dir,
  cache_dir
)) {
  dir.create(
    directory,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

base_url <- "https://thredds.nci.org.au"

catalog_root <- paste0(
  base_url,
  "/thredds/catalog/zv2/agcd/v1/precip"
)

start_catalogues <- c(
  paste0(catalog_root, "/catalog.xml"),
  paste0(catalog_root, "/calib/catalog.xml")
)

# Bounded discovery.

max_catalog_requests <- 24L
max_catalog_depth <- 6L

request_timeout_seconds <- 90L
request_pause_seconds <- 0.5

overwrite_cache <- FALSE

preferred_year <- 2000L

# Monthly product indicators.
#
# These are search patterns, not assumptions about
# the actual AGCD directory structure.

monthly_patterns <- c(
  "monthly",
  "month",
  "01month",
  "1month",
  "1mon",
  "1mth"
)


# ------------------------------------------------------------
# 2. URL resolution
# ------------------------------------------------------------

resolve_catalog_url <- function(parent_url, href) {
  
  if (grepl("^https?://", href)) {
    return(href)
  }
  
  if (startsWith(href, "/")) {
    return(paste0(base_url, href))
  }
  
  parent_directory <- sub(
    "[^/]+$",
    "",
    parent_url
  )
  
  combined <- paste0(
    parent_directory,
    href
  )
  
  relative <- sub(
    "^https?://[^/]+/",
    "",
    combined
  )
  
  components <- strsplit(
    relative,
    "/",
    fixed = TRUE
  )[[1]]
  
  stack <- character()
  
  for (component in components) {
    
    if (component %in% c("", ".")) {
      next
    }
    
    if (component == "..") {
      
      if (length(stack) > 0L) {
        stack <- head(stack, -1L)
      }
      
    } else {
      
      stack <- c(stack, component)
    }
  }
  
  paste0(
    base_url,
    "/",
    paste(stack, collapse = "/")
  )
}


# ------------------------------------------------------------
# 3. Retrieve catalogue XML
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
      useragent = "AGCD monthly product metadata audit"
    )
    
    curl::curl_download(
      url,
      temporary_path,
      handle = handle,
      quiet = TRUE
    )
    
    # Validate before caching.
    
    xml2::read_xml(temporary_path)
    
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
  
  list(
    document = xml2::read_xml(cache_path),
    
    cache_path = cache_path,
    
    sha256 = digest::digest(
      file = cache_path,
      algo = "sha256",
      serialize = FALSE
    )
  )
}


# ------------------------------------------------------------
# 4. Extract catalogue references
# ------------------------------------------------------------

extract_references <- function(document, parent_url) {
  
  nodes <- xml2::xml_find_all(
    document,
    "//*[local-name()='catalogRef']"
  )
  
  if (length(nodes) == 0L) {
    return(data.table())
  }
  
  hrefs <- vapply(
    nodes,
    function(node) {
      
      attributes <- xml2::xml_attrs(node)
      
      index <- which(
        grepl(
          "(^|:)href$",
          names(attributes)
        )
      )
      
      if (length(index) != 1L) {
        return(NA_character_)
      }
      
      unname(attributes[index])
      
    },
    character(1)
  )
  
  names <- xml2::xml_attr(nodes, "name")
  
  valid <- !is.na(hrefs) & nzchar(hrefs)
  
  if (!any(valid)) {
    return(data.table())
  }
  
  data.table(
    parent_url = parent_url,
    reference_name = names[valid],
    href = hrefs[valid],
    
    catalog_url = vapply(
      hrefs[valid],
      function(href) {
        resolve_catalog_url(
          parent_url,
          href
        )
      },
      character(1)
    )
  )
}


# ------------------------------------------------------------
# 5. Extract dataset entries
# ------------------------------------------------------------

extract_datasets <- function(document, catalog_url) {
  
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
# 6. Traverse catalogue hierarchy
# ------------------------------------------------------------

queue <- data.table(
  catalog_url = start_catalogues,
  depth = 0L
)

visited <- character()

audit_records <- list()
reference_records <- list()
dataset_records <- list()

while (
  nrow(queue) > 0L &&
  length(visited) < max_catalog_requests
) {
  
  current <- queue[1L]
  
  queue <- queue[-1L]
  
  if (
    current$catalog_url %in% visited ||
    current$depth > max_catalog_depth
  ) {
    next
  }
  
  visited <- c(
    visited,
    current$catalog_url
  )
  
  message(
    "AGCD catalogue [",
    length(visited),
    "/",
    max_catalog_requests,
    "] ",
    current$catalog_url
  )
  
  result <- tryCatch(
    fetch_catalog(current$catalog_url),
    error = function(e) e
  )
  
  if (inherits(result, "error")) {
    
    audit_records[[length(audit_records) + 1L]] <-
      data.table(
        catalog_url = current$catalog_url,
        depth = current$depth,
        status = "error",
        detail = conditionMessage(result),
        cache_path = NA_character_,
        sha256 = NA_character_
      )
    
    next
  }
  
  audit_records[[length(audit_records) + 1L]] <-
    data.table(
      catalog_url = current$catalog_url,
      depth = current$depth,
      status = "ok",
      detail = "",
      cache_path = result$cache_path,
      sha256 = result$sha256
    )
  
  references <- extract_references(
    result$document,
    current$catalog_url
  )
  
  if (nrow(references) > 0L) {
    
    reference_records[[length(reference_records) + 1L]] <- references
    
    new_queue <- data.table(
      catalog_url = references$catalog_url,
      depth = current$depth + 1L
    )
    
    queue <- unique(
      rbindlist(
        list(queue, new_queue)
      ),
      by = "catalog_url"
    )
  }
  
  datasets <- extract_datasets(
    result$document,
    current$catalog_url
  )
  
  if (nrow(datasets) > 0L) {
    
    dataset_records[[length(dataset_records) + 1L]] <- datasets
  }
}


# ------------------------------------------------------------
# 7. Combine results
# ------------------------------------------------------------

audit <- rbindlist(
  audit_records,
  fill = TRUE
)

references <- if (length(reference_records)) {
  
  unique(
    rbindlist(reference_records, fill = TRUE),
    by = "catalog_url"
  )
  
} else {
  
  data.table()
}

datasets <- if (length(dataset_records)) {
  
  unique(
    rbindlist(dataset_records, fill = TRUE),
    by = "dataset_path"
  )
  
} else {
  
  data.table()
}


# ------------------------------------------------------------
# 8. Identify monthly catalogue branches
# ------------------------------------------------------------

monthly_pattern <- paste(
  monthly_patterns,
  collapse = "|"
)

monthly_references <- if (nrow(references) > 0L) {
  
  references[
    grepl(
      monthly_pattern,
      paste(
        reference_name,
        href,
        catalog_url
      ),
      ignore.case = TRUE
    )
  ]
  
} else {
  
  data.table()
}


# ------------------------------------------------------------
# 9. Identify monthly NetCDF candidates
# ------------------------------------------------------------

monthly_datasets <- if (nrow(datasets) > 0L) {
  
  datasets[
    grepl(
      "\\.nc$",
      dataset_path,
      ignore.case = TRUE
    ) &
      grepl(
        monthly_pattern,
        paste(
          filename,
          dataset_path
        ),
        ignore.case = TRUE
      )
  ]
  
} else {
  
  data.table()
}

# Exclude obvious daily products.
#
# Do not classify an annual daily file as monthly merely
# because its metadata mentions monthly calibration.

if (nrow(monthly_datasets) > 0L) {
  
  monthly_datasets <- monthly_datasets[
    !grepl(
      "daily|01day",
      paste(filename, dataset_path),
      ignore.case = TRUE
    )
  ]
}


# ------------------------------------------------------------
# 10. Save catalogue inventory
# ------------------------------------------------------------

fwrite(
  audit,
  file.path(
    output_dir,
    "bom_agcd_monthly_catalog_audit_v1.csv"
  )
)

if (nrow(references) > 0L) {
  
  fwrite(
    references,
    file.path(
      output_dir,
      "bom_agcd_monthly_catalog_references_v1.csv"
    )
  )
}

if (nrow(datasets) > 0L) {
  
  fwrite(
    datasets,
    file.path(
      output_dir,
      "bom_agcd_all_discovered_datasets_v1.csv"
    )
  )
}

if (nrow(monthly_references) > 0L) {
  
  fwrite(
    monthly_references,
    file.path(
      output_dir,
      "bom_agcd_monthly_catalog_candidates_v1.csv"
    )
  )
}

if (nrow(monthly_datasets) > 0L) {
  
  fwrite(
    monthly_datasets,
    file.path(
      output_dir,
      "bom_agcd_monthly_netcdf_candidates_v1.csv"
    )
  )
}


# ------------------------------------------------------------
# 11. Inspect one monthly NetCDF candidate
# ------------------------------------------------------------

inspection <- data.table()

selected <- data.table()

if (nrow(monthly_datasets) > 0L) {
  
  candidates <- monthly_datasets[
    grepl(
      as.character(preferred_year),
      filename,
      fixed = TRUE
    )
  ]
  
  if (nrow(candidates) == 0L) {
    candidates <- monthly_datasets
  }
  
  selected <- candidates[1L]
  
  dap_url <- paste0(
    base_url,
    "/thredds/dodsC/",
    selected$dataset_path
  )
  
  message(
    "Inspecting monthly NetCDF candidate: ",
    selected$filename
  )
  
  inspect_monthly_file <- function(url) {
    
    nc <- ncdf4::nc_open(url)
    
    on.exit(
      try(
        ncdf4::nc_close(nc),
        silent = TRUE
      ),
      add = TRUE
    )
    
    variables <- names(nc$var)
    
    if (length(variables) == 0L) {
      stop("No NetCDF variables found")
    }
    
    variable_table <- rbindlist(
      lapply(
        variables,
        function(variable_name) {
          
          variable <- nc$var[[variable_name]]
          
          data.table(
            variable = variable_name,
            long_name = variable$longname,
            units = variable$units,
            precision = variable$prec,
            
            dimensions = paste(
              vapply(
                variable$dim,
                function(d) d$name,
                character(1)
              ),
              collapse = ","
            ),
            
            dimension_lengths = paste(
              variable$varsize,
              collapse = ","
            ),
            
            missing_value = variable$missval
          )
        }
      ),
      fill = TRUE
    )
    
    dimension_table <- rbindlist(
      lapply(
        nc$dim,
        function(d) {
          
          values <- d$vals
          
          data.table(
            dimension = d$name,
            length = d$len,
            units = d$units,
            
            first = if (length(values)) {
              values[1L]
            } else {
              NA_real_
            },
            
            last = if (length(values)) {
              tail(values, 1L)
            } else {
              NA_real_
            }
          )
        }
      ),
      fill = TRUE
    )
    
    list(
      variables = variable_table,
      dimensions = dimension_table
    )
  }
  
  result <- tryCatch(
    inspect_monthly_file(dap_url),
    error = function(e) e
  )
  
  if (inherits(result, "error")) {
    
    warning(
      "Monthly candidate could not be opened: ",
      conditionMessage(result)
    )
    
  } else {
    
    inspection <- result$variables
    
    fwrite(
      result$variables,
      file.path(
        output_dir,
        "bom_agcd_monthly_variable_inspection_v1.csv"
      )
    )
    
    fwrite(
      result$dimensions,
      file.path(
        output_dir,
        "bom_agcd_monthly_dimension_inspection_v1.csv"
      )
    )
    
    selected_record <- data.table(
      filename = selected$filename,
      dataset_path = selected$dataset_path,
      dap_url = dap_url,
      inspection_date = as.character(Sys.Date())
    )
    
    fwrite(
      selected_record,
      file.path(
        metadata_dir,
        "bom_agcd_monthly_selected_file_v1.csv"
      )
    )
  }
}


# ------------------------------------------------------------
# 12. Compare acquisition strategies
# ------------------------------------------------------------

# These estimates use our measured January 2000
# daily-to-monthly extraction pilot.
#
# They are planning estimates, not measurements of
# direct monthly acquisition performance.

historical_years <- 38L
months_per_year <- 12L

historical_months <- historical_years * months_per_year

daily_pilot_seconds <- 62.32461

daily_pilot_bytes <- 1308827

daily_pilot_requests <- 154L

acquisition_comparison <- data.table(
  
  strategy = c(
    "Aggregate AGCD daily grids",
    "Use direct AGCD monthly product"
  ),
  
  historical_months = historical_months,
  
  estimated_requests = c(
    historical_months * daily_pilot_requests,
    NA_integer_
  ),
  
  estimated_elapsed_hours = c(
    historical_months * daily_pilot_seconds / 3600,
    NA_real_
  ),
  
  estimated_output_gb = c(
    historical_months * daily_pilot_bytes / 1e9,
    NA_real_
  ),
  
  evidence_status = c(
    "Extrapolated from January 2000 pilot",
    "Requires monthly product availability and pilot"
  )
)

fwrite(
  acquisition_comparison,
  file.path(
    output_dir,
    "bom_agcd_acquisition_strategy_comparison_v1.csv"
  )
)


# ------------------------------------------------------------
# 13. Acquisition decision
# ------------------------------------------------------------

# The existence of a monthly-looking filename is not enough
# to approve the product.
#
# We must establish rainfall units, aggregation semantics,
# temporal coverage and agreement with the daily pilot.

if (nrow(monthly_datasets) == 0L) {
  
  decision <- paste(
    "No direct monthly NetCDF product identified",
    "within the bounded catalogue search.",
    "Continue investigating the catalogue structure",
    "before choosing the daily aggregation route."
  )
  
} else if (nrow(inspection) == 0L) {
  
  decision <- paste(
    "Monthly NetCDF candidates identified,",
    "but representative metadata inspection failed.",
    "Do not begin bulk acquisition."
  )
  
} else {
  
  decision <- paste(
    "Monthly NetCDF candidate opened successfully.",
    "Verify units, monthly time semantics, historical",
    "coverage and agreement with the January 2000",
    "daily aggregation before approving acquisition."
  )
}

decision_table <- data.table(
  audit_date = as.character(Sys.Date()),
  
  catalogues_attempted = nrow(audit),
  
  catalogues_successful = sum(
    audit$status == "ok"
  ),
  
  monthly_catalogue_candidates = nrow(
    monthly_references
  ),
  
  monthly_netcdf_candidates = nrow(
    monthly_datasets
  ),
  
  metadata_inspection_successful = (
    nrow(inspection) > 0L
  ),
  
  decision = decision
)

fwrite(
  decision_table,
  file.path(
    metadata_dir,
    "bom_agcd_monthly_acquisition_decision_v1.csv"
  )
)


# ------------------------------------------------------------
# 14. Final summary
# ------------------------------------------------------------

cat(
  "\n",
  "====================================================\n",
  "BOM AGCD MONTHLY PRODUCT DISCOVERY COMPLETE\n",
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
  "Dataset entries:",
  nrow(datasets),
  "\n"
)

cat(
  "Monthly catalogue candidates:",
  nrow(monthly_references),
  "\n"
)

cat(
  "Monthly NetCDF candidates:",
  nrow(monthly_datasets),
  "\n"
)

if (nrow(monthly_datasets) > 0L) {
  
  cat("\nMonthly candidates:\n")
  
  print(
    head(
      monthly_datasets[
        ,
        .(filename, dataset_path)
      ],
      15L
    )
  )
}

if (nrow(inspection) > 0L) {
  
  cat("\nRepresentative monthly variables:\n")
  
  print(inspection)
}

cat("\nAcquisition comparison:\n")

print(acquisition_comparison)

cat("\nDecision:\n")

cat(decision, "\n")

cat(
  "\n",
  "IMPORTANT:\n",
  "No full gridded rainfall arrays were downloaded.\n",
  "No historical acquisition has been authorised.\n",
  "ACCESS-S2 calibration independence remains unresolved.\n",
  sep = ""
)