# ============================================================
# 05_inspect_agcd_rainfall_data_contract.R
#
# Bureau of Meteorology Seasonal Forecast Verification
#
# AGCD precipitation data-contract inspection
#
# Jason West
#
# PURPOSE
# -------
# 1. Discover actual AGCD precipitation NetCDF files.
# 2. Inspect one representative historical file.
# 3. Identify variables, dimensions and coordinates.
# 4. Examine precipitation units and time conventions.
# 5. Inspect missing-value and global attributes.
# 6. Compare AGCD and ACCESS-S2 spatial grids.
# 7. Preserve metadata and provenance.
#
# IMPORTANT
# ---------
# Metadata only.
# No complete gridded arrays are downloaded.
# No modifications to the agricultural forecasting project.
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
  "agcd_catalog_cache"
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

start_catalog <- paste0(
  base_url,
  "/thredds/catalog/",
  "zv2/agcd/v1/precip/calib/catalog.xml"
)

# Keep discovery bounded.

max_catalog_requests <- 12L
max_catalog_depth <- 5L

request_timeout_seconds <- 90L
request_pause_seconds <- 0.5

overwrite_cache <- FALSE

# Prefer a historical file around 2000.

preferred_year <- 2000L


# ------------------------------------------------------------
# 2. Resolve catalogue URLs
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
  
  combined <- paste0(parent_directory, href)
  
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
# 3. Retrieve and cache catalogue XML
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
      followlocation = TRUE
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
      stop("Could not save catalogue cache")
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
  
  hrefs <- unique(
    hrefs[
      !is.na(hrefs) &
        nzchar(hrefs)
    ]
  )
  
  if (length(hrefs) == 0L) {
    return(data.table())
  }
  
  data.table(
    parent_url = parent_url,
    href = hrefs,
    catalog_url = vapply(
      hrefs,
      function(href) {
        resolve_catalog_url(parent_url, href)
      },
      character(1)
    )
  )
}


# ------------------------------------------------------------
# 5. Extract NetCDF dataset entries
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
    filename = xml2::xml_attr(nodes, "name"),
    dataset_path = xml2::xml_attr(nodes, "urlPath"),
    dataset_id = xml2::xml_attr(nodes, "ID")
  )
}


# ------------------------------------------------------------
# 6. Traverse AGCD catalogues
# ------------------------------------------------------------

queue <- data.table(
  catalog_url = start_catalog,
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
# 7. Combine catalogue results
# ------------------------------------------------------------

audit <- rbindlist(
  audit_records,
  fill = TRUE
)

references <- if (length(reference_records)) {
  rbindlist(reference_records, fill = TRUE)
} else {
  data.table()
}

datasets <- if (length(dataset_records)) {
  rbindlist(dataset_records, fill = TRUE)
} else {
  data.table()
}

if (nrow(datasets) > 0L) {
  
  datasets <- unique(
    datasets,
    by = "dataset_path"
  )
  
  datasets <- datasets[
    grepl(
      "\\.nc$",
      dataset_path,
      ignore.case = TRUE
    )
  ]
}


# ------------------------------------------------------------
# 8. Save catalogue audit
# ------------------------------------------------------------

fwrite(
  audit,
  file.path(
    output_dir,
    "bom_agcd_catalog_audit_v1.csv"
  )
)

if (nrow(references) > 0L) {
  
  fwrite(
    references,
    file.path(
      output_dir,
      "bom_agcd_catalog_references_v1.csv"
    )
  )
}

if (nrow(datasets) > 0L) {
  
  fwrite(
    datasets,
    file.path(
      output_dir,
      "bom_agcd_netcdf_inventory_v1.csv"
    )
  )
}

cat(
  "\nAGCD NetCDF entries identified:",
  nrow(datasets),
  "\n"
)


# ------------------------------------------------------------
# 9. Select representative file
# ------------------------------------------------------------

if (nrow(datasets) == 0L) {
  
  stop(
    "No NetCDF files found in the bounded catalogue search. ",
    "Inspect the saved catalogue references before proceeding."
  )
}

# Prefer a file explicitly containing the year 2000.
#
# Do not assume the filename convention.

candidates <- datasets[
  grepl(
    as.character(preferred_year),
    filename,
    fixed = TRUE
  )
]

if (nrow(candidates) == 0L) {
  
  message(
    "No filename explicitly contains ",
    preferred_year,
    ". Selecting the first listed NetCDF file."
  )
  
  candidates <- datasets
}

selected <- candidates[1L]

dap_url <- paste0(
  base_url,
  "/thredds/dodsC/",
  selected$dataset_path
)

cat("\nSelected AGCD file:\n")

print(
  selected[
    ,
    .(filename, dataset_path)
  ]
)

cat("\nOPeNDAP URL:\n")

cat(dap_url, "\n")


# ------------------------------------------------------------
# 10. Open remote NetCDF
# ------------------------------------------------------------

# nc_open retrieves metadata.
# It does not download the complete gridded variable.

nc <- tryCatch(
  ncdf4::nc_open(dap_url),
  error = function(e) e
)

if (inherits(nc, "error")) {
  
  stop(
    "Could not open representative AGCD NetCDF: ",
    conditionMessage(nc)
  )
}

# Ensure the connection closes even if inspection fails.

inspect_netcdf <- function(nc) {
  
  on.exit(
    try(
      ncdf4::nc_close(nc),
      silent = TRUE
    ),
    add = TRUE
  )
  
  # ----------------------------------------------------------
  # 11. Variable inventory
  # ----------------------------------------------------------
  
  variable_names <- names(nc$var)
  
  variable_inventory <- rbindlist(
    lapply(
      variable_names,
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
  
  # ----------------------------------------------------------
  # 12. Dimension inventory
  # ----------------------------------------------------------
  
  dimension_inventory <- rbindlist(
    lapply(
      nc$dim,
      function(d) {
        
        data.table(
          dimension = d$name,
          length = d$len,
          units = d$units,
          unlimited = d$unlim,
          minimum = if (length(d$vals)) {
            min(d$vals, na.rm = TRUE)
          } else {
            NA_real_
          },
          maximum = if (length(d$vals)) {
            max(d$vals, na.rm = TRUE)
          } else {
            NA_real_
          }
        )
      }
    ),
    fill = TRUE
  )
  
  # ----------------------------------------------------------
  # 13. Global attributes
  # ----------------------------------------------------------
  
  global_attribute_names <- names(
    ncdf4::ncatt_get(nc, 0)
  )
  
  global_attributes <- rbindlist(
    lapply(
      global_attribute_names,
      function(attribute_name) {
        
        attribute <- ncdf4::ncatt_get(
          nc,
          0,
          attribute_name
        )
        
        data.table(
          attribute = attribute_name,
          value = paste(
            attribute$value,
            collapse = "; "
          )
        )
      }
    ),
    fill = TRUE
  )
  
  # ----------------------------------------------------------
  # 14. Coordinate inspection
  # ----------------------------------------------------------
  
  coordinate_summary <- rbindlist(
    lapply(
      nc$dim,
      function(d) {
        
        values <- d$vals
        
        data.table(
          coordinate = d$name,
          n = length(values),
          first = if (length(values)) {
            values[1]
          } else {
            NA_real_
          },
          last = if (length(values)) {
            tail(values, 1)
          } else {
            NA_real_
          },
          minimum = if (length(values)) {
            min(values, na.rm = TRUE)
          } else {
            NA_real_
          },
          maximum = if (length(values)) {
            max(values, na.rm = TRUE)
          } else {
            NA_real_
          },
          median_spacing = if (length(values) > 1L) {
            median(diff(values), na.rm = TRUE)
          } else {
            NA_real_
          }
        )
      }
    ),
    fill = TRUE
  )
  
  list(
    variables = variable_inventory,
    dimensions = dimension_inventory,
    global_attributes = global_attributes,
    coordinates = coordinate_summary
  )
}

inspection <- inspect_netcdf(nc)


# ------------------------------------------------------------
# 15. ACCESS-S2 reference grid
# ------------------------------------------------------------

# These values were established from our earlier
# ACCESS-S2 monthly precipitation NetCDF inspection.
#
# They are reference metadata, not a new remote query.

access_grid <- data.table(
  dataset = "ACCESS-S2 calibrated monthly precipitation",
  longitude_min = 112.00,
  longitude_max = 156.25,
  latitude_min = -44.50,
  latitude_max = -10.00,
  longitude_spacing = 0.05,
  latitude_spacing = 0.05,
  longitude_count = 886L,
  latitude_count = 691L
)

# AGCD grid properties remain to be interpreted from
# the actual dimension inventory.

grid_comparison <- copy(
  inspection$coordinates
)

grid_comparison[
  ,
  access_reference_spacing := fifelse(
    grepl(
      "lon|lat",
      coordinate,
      ignore.case = TRUE
    ),
    0.05,
    NA_real_
  )
]

grid_comparison[
  ,
  spacing_difference := abs(
    median_spacing - access_reference_spacing
  )
]


# ------------------------------------------------------------
# 16. Data-contract requirements
# ------------------------------------------------------------

contract_requirements <- data.table(
  
  requirement = c(
    "Precipitation variable identified",
    "Rainfall units established",
    "Temporal aggregation established",
    "Time coordinates established",
    "Time bounds established",
    "Spatial grid established",
    "Missing-value convention established",
    "Dataset release established",
    "Historical coverage established",
    "Observational uncertainty documented",
    "Data redistribution conditions established",
    "Calibration overlap established"
  ),
  
  status = "REQUIRES_REVIEW",
  
  interpretation = c(
    "Inspect variable inventory",
    "Inspect units and variable attributes",
    "Confirm accumulation versus rate",
    "Inspect time dimension and calendar",
    "Check time bounds and monthly conventions",
    "Compare coordinate summary with ACCESS-S2",
    "Inspect fill values and valid-data mask",
    "Review global attributes and NCI metadata",
    "Audit actual files for 1981-2018",
    "Review Bureau gridded-analysis methodology",
    "Review product-specific access conditions",
    "Identify observations used for ACCESS-S2 calibration"
  )
)


# ------------------------------------------------------------
# 17. Save data-contract outputs
# ------------------------------------------------------------

fwrite(
  inspection$variables,
  file.path(
    output_dir,
    "bom_agcd_variable_inventory_v1.csv"
  )
)

fwrite(
  inspection$dimensions,
  file.path(
    output_dir,
    "bom_agcd_dimension_inventory_v1.csv"
  )
)

fwrite(
  inspection$global_attributes,
  file.path(
    metadata_dir,
    "bom_agcd_global_attributes_v1.csv"
  )
)

fwrite(
  inspection$coordinates,
  file.path(
    output_dir,
    "bom_agcd_coordinate_summary_v1.csv"
  )
)

fwrite(
  access_grid,
  file.path(
    metadata_dir,
    "bom_access_s2_reference_grid_v1.csv"
  )
)

fwrite(
  grid_comparison,
  file.path(
    output_dir,
    "bom_agcd_access_grid_comparison_v1.csv"
  )
)

fwrite(
  contract_requirements,
  file.path(
    metadata_dir,
    "bom_agcd_data_contract_requirements_v1.csv"
  )
)

selected_file_record <- data.table(
  filename = selected$filename,
  dataset_path = selected$dataset_path,
  dap_url = dap_url,
  inspection_date = as.character(Sys.Date())
)

fwrite(
  selected_file_record,
  file.path(
    metadata_dir,
    "bom_agcd_selected_file_provenance_v1.csv"
  )
)


# ------------------------------------------------------------
# 18. Console summary
# ------------------------------------------------------------

cat(
  "\n",
  "====================================================\n",
  "BOM AGCD RAINFALL DATA CONTRACT INSPECTION COMPLETE\n",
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
  "NetCDF files identified:",
  nrow(datasets),
  "\n"
)

cat("\nSelected file:\n")

print(
  selected[
    ,
    .(filename, dataset_path)
  ]
)

cat("\nVariables:\n")

print(inspection$variables)

cat("\nDimensions:\n")

print(inspection$dimensions)

cat("\nCoordinates:\n")

print(inspection$coordinates)

cat("\nGlobal attributes:\n")

print(inspection$global_attributes)

cat(
  "\n",
  "IMPORTANT:\n",
  "This inspection establishes metadata for one file only.\n",
  "It does not establish complete historical coverage,\n",
  "observational independence or forecast skill.\n",
  "\n",
  "No full gridded rainfall arrays were downloaded.\n",
  sep = ""
)