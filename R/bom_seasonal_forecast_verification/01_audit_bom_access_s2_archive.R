# ============================================================
# 01_audit_bom_access_s2_archive.R
#
# Bureau of Meteorology seasonal forecast verification
#
# Historical ACCESS-S2 archive discovery and metadata audit
#
# Jason West
#
# PURPOSE
# -------
# 1. Inspect the ACCESS-S2 archive at NCI.
# 2. Identify historical hindcast availability.
# 3. Identify rainfall and temperature forecast products.
# 4. Inspect calibrated and raw forecast collections.
# 5. Record ensemble and initialisation metadata.
# 6. Identify possible ENSO, IOD and SAM input variables.
# 7. Document unresolved calibration and cross-validation issues.
#
# IMPORTANT
# ---------
# Metadata only.
# No gridded forecast data are downloaded.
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
    "Install missing packages first: ",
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

# NCI THREDDS server

base_url <- "https://thredds.nci.org.au"

catalog_root <- paste0(
  base_url,
  "/thredds/catalog/ux62/access-s2"
)

# Keep the first audit small.

max_catalog_requests <- 24L

request_pause_seconds <- 0.5

request_timeout_seconds <- 60L

overwrite_cache <- FALSE


# ------------------------------------------------------------
# 2. Target collections
# ------------------------------------------------------------

# These paths were identified during our earlier ACCESS-S2
# archive investigation.

catalog_targets <- data.table(
  collection = c(
    "raw_atmosphere",
    "calibrated_atmosphere",
    "raw_rainfall",
    "calibrated_rainfall",
    "calibrated_rainfall_monthly",
    "raw_tmax",
    "raw_tmin",
    "calibrated_tmax",
    "calibrated_tmin"
  ),
  
  relative_path = c(
    "hindcast/raw_model/atmos/catalog.xml",
    "hindcast/calibrated/atmos/catalog.xml",
    "hindcast/raw_model/atmos/pr/catalog.xml",
    "hindcast/calibrated/atmos/pr/catalog.xml",
    "hindcast/calibrated/atmos/pr/monthly/catalog.xml",
    "hindcast/raw_model/atmos/tasmax/catalog.xml",
    "hindcast/raw_model/atmos/tasmin/catalog.xml",
    "hindcast/calibrated/atmos/tasmax/catalog.xml",
    "hindcast/calibrated/atmos/tasmin/catalog.xml"
  )
)

catalog_targets[
  ,
  catalog_url := paste0(
    catalog_root,
    "/",
    relative_path
  )
]


# ------------------------------------------------------------
# 3. URL resolution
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
  
  # Resolve relative path components.
  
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
      
      stack <- c(
        stack,
        component
      )
      
    }
  }
  
  paste0(
    base_url,
    "/",
    paste(stack, collapse = "/")
  )
}


# ------------------------------------------------------------
# 4. Retrieve catalogue XML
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
      useragent = "ACCESS-S2 research metadata audit"
    )
    
    curl::curl_download(
      url,
      temporary_path,
      handle = handle,
      quiet = TRUE
    )
    
    # Validate XML before saving.
    
    xml2::read_xml(temporary_path)
    
    if (!file.rename(
      temporary_path,
      cache_path
    )) {
      stop("Could not save catalogue cache")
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
# 5. Extract catalogue references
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
    child_url = vapply(
      hrefs,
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
# 6. Extract dataset entries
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
    
    dataset_name = xml2::xml_attr(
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
# 7. Inspect selected catalogues
# ------------------------------------------------------------

audit_records <- list()

reference_records <- list()

dataset_records <- list()

request_count <- 0L

for (i in seq_len(nrow(catalog_targets))) {
  
  if (request_count >= max_catalog_requests) {
    break
  }
  
  target <- catalog_targets[i]
  
  request_count <- request_count + 1L
  
  message(
    "[",
    request_count,
    "/",
    max_catalog_requests,
    "] ",
    target$collection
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
        collection = target$collection,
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
      collection = target$collection,
      catalog_url = target$catalog_url,
      status = "ok",
      detail = "",
      cache_path = result$cache_path,
      sha256 = result$sha256
    )
  
  references <- extract_references(
    result$document,
    target$catalog_url
  )
  
  if (nrow(references) > 0L) {
    
    references[
      ,
      collection := target$collection
    ]
    
    reference_records[[length(reference_records) + 1L]] <- references
  }
  
  datasets <- extract_datasets(
    result$document,
    target$catalog_url
  )
  
  if (nrow(datasets) > 0L) {
    
    datasets[
      ,
      collection := target$collection
    ]
    
    dataset_records[[length(dataset_records) + 1L]] <- datasets
  }
}


# ------------------------------------------------------------
# 8. Combine results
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


# ------------------------------------------------------------
# 9. Identify relevant variables
# ------------------------------------------------------------

# This is a research variable inventory, not proof that
# corresponding ACCESS-S2 products are available.

variable_inventory <- data.table(
  variable = c(
    "pr",
    "tasmax",
    "tasmin",
    "psl",
    "uas",
    "vas",
    "rsds",
    "evap",
    "mrsos"
  ),
  
  description = c(
    "Precipitation",
    "Maximum near-surface temperature",
    "Minimum near-surface temperature",
    "Mean sea-level pressure",
    "Eastward near-surface wind",
    "Northward near-surface wind",
    "Surface shortwave radiation",
    "Evaporation",
    "Surface soil moisture"
  ),
  
  research_role = c(
    "Primary rainfall verification",
    "Temperature verification",
    "Temperature verification",
    "Circulation and SAM diagnostics",
    "Circulation diagnostics",
    "Circulation diagnostics",
    "Radiation and agricultural applications",
    "Water-balance applications",
    "Land-surface predictability"
  )
)

# Record which variables appear in the catalogues
# inspected during this bounded audit.

if (nrow(references) > 0L) {
  
  reference_paths <- paste(
    references$href,
    collapse = " "
  )
  
} else {
  
  reference_paths <- ""
  
}

variable_inventory[
  ,
  catalog_reference_found := vapply(
    variable,
    function(v) {
      
      grepl(
        paste0(
          "(^|[/[:space:]])",
          v,
          "/catalog.xml"
        ),
        reference_paths
      )
      
    },
    logical(1)
  )
]


# ------------------------------------------------------------
# 10. Historical coverage
# ------------------------------------------------------------

# Parse dates only where filenames explicitly contain YYYYMMDD.
# This does not establish complete temporal coverage.

if (nrow(datasets) > 0L) {
  
  datasets[
    ,
    date_text := sub(
      ".*_([0-9]{8})_e[0-9]{2}\\.nc$",
      "\\1",
      dataset_name
    )
  ]
  
  datasets[
    ,
    initialisation_date := as.Date(
      ifelse(
        grepl("^[0-9]{8}$", date_text),
        date_text,
        NA_character_
      ),
      format = "%Y%m%d"
    )
  ]
  
  datasets[
    ,
    member := fifelse(
      grepl("_e[0-9]{2}\\.nc$", dataset_name),
      sub(
        ".*_(e[0-9]{2})\\.nc$",
        "\\1",
        dataset_name
      ),
      NA_character_
    )
  ]
  
  coverage <- datasets[
    !is.na(initialisation_date),
    .(
      first_initialisation = min(initialisation_date),
      last_initialisation = max(initialisation_date),
      listed_files = .N,
      listed_members = uniqueN(member)
    ),
    by = collection
  ]
  
} else {
  
  coverage <- data.table()
  
}


# ------------------------------------------------------------
# 11. Calibration and cross-validation audit
# ------------------------------------------------------------

# Do not infer calibration independence from the existence
# of a calibrated hindcast directory.

calibration_audit <- data.table(
  question = c(
    "Is the calibration method documented?",
    "Were verifying years excluded from calibration?",
    "Was leave-one-year-out cross-validation used?",
    "Were calibration parameters estimated using future years?",
    "Are raw and calibrated hindcasts comparable?",
    "Were forecast products available operationally?",
    "Are model versions documented?",
    "Are historical forecast issue dates preserved?"
  ),
  
  status = rep(
    "Not yet verified",
    8
  ),
  
  evidence_required = c(
    "Official ACCESS-S2 calibration methodology",
    "Cross-validation design",
    "Calibration training and exclusion records",
    "Historical training-window documentation",
    "Variable and ensemble metadata",
    "Archived operational forecast vintages",
    "Model version and production metadata",
    "Issue-date and availability metadata"
  )
)


# ------------------------------------------------------------
# 12. Climate-driver audit
# ------------------------------------------------------------

climate_driver_audit <- data.table(
  driver = c(
    "ENSO",
    "IOD",
    "SAM"
  ),
  
  candidate_predictors = c(
    "Nino 3.4 sea-surface temperature anomaly",
    "Western minus eastern equatorial Indian Ocean SST anomaly",
    "Southern annular circulation or pressure index"
  ),
  
  forecast_data_status = c(
    "Not yet verified",
    "Not yet verified",
    "Not yet verified"
  ),
  
  verification_requirements = c(
    "Observed index, forecast SST, lead and calibration",
    "Observed DMI, forecast SST, lead and calibration",
    "Observed SAM index, forecast circulation fields and lead"
  )
)


# ------------------------------------------------------------
# 13. Save audit outputs
# ------------------------------------------------------------

fwrite(
  audit,
  file.path(
    output_dir,
    "bom_access_s2_catalog_audit_v1.csv"
  )
)

if (nrow(references) > 0L) {
  
  fwrite(
    references,
    file.path(
      output_dir,
      "bom_access_s2_catalog_references_v1.csv"
    )
  )
}

if (nrow(datasets) > 0L) {
  
  fwrite(
    datasets,
    file.path(
      output_dir,
      "bom_access_s2_dataset_inventory_v1.csv"
    )
  )
}

if (nrow(coverage) > 0L) {
  
  fwrite(
    coverage,
    file.path(
      output_dir,
      "bom_access_s2_listed_coverage_v1.csv"
    )
  )
}

fwrite(
  variable_inventory,
  file.path(
    output_dir,
    "bom_access_s2_variable_audit_v1.csv"
  )
)

fwrite(
  calibration_audit,
  file.path(
    metadata_dir,
    "bom_access_s2_calibration_questions_v1.csv"
  )
)

fwrite(
  climate_driver_audit,
  file.path(
    metadata_dir,
    "bom_access_s2_climate_driver_questions_v1.csv"
  )
)


# ------------------------------------------------------------
# 14. Summary
# ------------------------------------------------------------

cat(
  "\n",
  "====================================================\n",
  "BOM ACCESS-S2 ARCHIVE AUDIT COMPLETE\n",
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
  "Dataset entries identified:",
  nrow(datasets),
  "\n"
)

cat("\nHistorical coverage identified:\n")

if (nrow(coverage) > 0L) {
  
  print(coverage)
  
} else {
  
  cat(
    "No dated forecast files were found at the inspected levels.\n"
  )
}

cat("\nCandidate variables:\n")

print(variable_inventory)

cat("\nCalibration audit:\n")

print(calibration_audit)

cat(
  "\n",
  "IMPORTANT:\n",
  "Catalogue discovery does not establish forecast skill,\n",
  "calibration independence or operational availability.\n",
  "\n",
  "No gridded forecast data were downloaded.\n",
  sep = ""
)