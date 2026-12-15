# ============================================================
# 04_audit_observational_references.R
#
# Bureau of Meteorology Seasonal Forecast Verification
#
# Audit of observational rainfall reference datasets
#
# Jason West
#
# PURPOSE
# -------
# 1. Identify suitable Australian rainfall reference datasets.
# 2. Inspect available AGCD catalogue metadata.
# 3. Record historical coverage and spatial characteristics.
# 4. Identify observational uncertainty and provenance issues.
# 5. Establish requirements for national forecast verification.
# 6. Recommend primary and secondary observational references.
#
# IMPORTANT
# ---------
# Metadata only.
# No gridded observations downloaded.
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
  "observation_catalog_cache"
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

historical_start <- 1981L
historical_end <- 2018L

request_timeout_seconds <- 60L
request_pause_seconds <- 0.5

overwrite_cache <- FALSE

# Limit the initial inspection to two catalogues.
max_catalog_requests <- 2L


# ------------------------------------------------------------
# 2. Candidate observational datasets
# ------------------------------------------------------------

# These are candidates, not yet approved verification products.
#
# Published historical coverage is recorded separately from
# verified coverage of a particular data release.

observation_candidates <- data.table(
  
  dataset = c(
    "AGCD monthly rainfall",
    "AWAP daily rainfall",
    "Bureau station rainfall",
    "NASA POWER rainfall"
  ),
  
  proposed_role = c(
    "Primary national reference",
    "Secondary gridded sensitivity",
    "Station-based validation",
    "Independent-product sensitivity"
  ),
  
  published_coverage = c(
    "1900 onwards",
    "1900 onwards",
    "Varies by station",
    "1990 onwards in existing project archive"
  ),
  
  temporal_resolution = c(
    "Monthly",
    "Daily",
    "Daily",
    "Daily"
  ),
  
  spatial_description = c(
    "Australian gridded climate analysis",
    "Australian gridded rainfall analysis",
    "Individual observing stations",
    "Gridded meteorological product"
  ),
  
  exact_release_verified = FALSE,
  
  source_url = c(
    "https://www.bom.gov.au/climate/maps/rainfall/",
    "https://www.bom.gov.au/climate/austmaps/metadata-daily-rainfall.shtml",
    "https://www.bom.gov.au/climate/data/",
    "https://power.larc.nasa.gov/"
  )
  
)


# ------------------------------------------------------------
# 3. NCI observational catalogue targets
# ------------------------------------------------------------

# These URLs are candidate catalogue endpoints.
#
# A successful catalogue response does not establish
# the availability of a particular monthly rainfall file.

catalog_targets <- data.table(
  
  collection = c(
    "AGCD_precipitation_calibrated",
    "AGCD_v1_root"
  ),
  
  catalog_url = c(
    paste0(
      "https://thredds.nci.org.au/thredds/catalog/",
      "zv2/agcd/v1/precip/calib/catalog.xml"
    ),
    
    paste0(
      "https://thredds.nci.org.au/thredds/catalog/",
      "zv2/agcd/v1/catalog.xml"
    )
  )
  
)

stopifnot(
  nrow(catalog_targets) <= max_catalog_requests
)


# ------------------------------------------------------------
# 4. Retrieve and cache catalogue XML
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
      connecttimeout = 15,
      failonerror = TRUE,
      followlocation = TRUE,
      useragent = "BOM seasonal forecast observation audit"
    )
    
    curl::curl_download(
      url,
      temporary_path,
      handle = handle,
      quiet = TRUE
    )
    
    # Validate XML before saving.
    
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
# 5. Extract catalogue references
# ------------------------------------------------------------

extract_catalog_references <- function(
    document,
    catalog_url
) {
  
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
  
  data.table(
    catalog_url = catalog_url,
    entry_type = "catalog_reference",
    entry_name = xml2::xml_attr(nodes, "name"),
    entry_path = hrefs
  )
  
}


# ------------------------------------------------------------
# 6. Extract dataset entries
# ------------------------------------------------------------

extract_dataset_entries <- function(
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
    entry_type = "dataset",
    entry_name = xml2::xml_attr(nodes, "name"),
    entry_path = xml2::xml_attr(nodes, "urlPath")
  )
  
}


# ------------------------------------------------------------
# 7. Inspect candidate catalogues
# ------------------------------------------------------------

audit_records <- list()
entry_records <- list()

for (i in seq_len(nrow(catalog_targets))) {
  
  target <- catalog_targets[i]
  
  message(
    "Observation catalogue [",
    i,
    "/",
    nrow(catalog_targets),
    "] ",
    target$collection
  )
  
  result <- tryCatch(
    fetch_catalog(target$catalog_url),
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
  
  references <- extract_catalog_references(
    result$document,
    target$catalog_url
  )
  
  datasets <- extract_dataset_entries(
    result$document,
    target$catalog_url
  )
  
  entries <- rbindlist(
    list(references, datasets),
    fill = TRUE
  )
  
  if (nrow(entries) > 0L) {
    
    entries[
      ,
      collection := target$collection
    ]
    
    entry_records[[length(entry_records) + 1L]] <-
      entries
    
  }
  
}


# ------------------------------------------------------------
# 8. Combine catalogue results
# ------------------------------------------------------------

catalog_audit <- rbindlist(
  audit_records,
  fill = TRUE
)

catalog_entries <- if (length(entry_records) > 0L) {
  
  rbindlist(
    entry_records,
    fill = TRUE
  )
  
} else {
  
  data.table()
  
}


# ------------------------------------------------------------
# 9. Observational reference requirements
# ------------------------------------------------------------

# These are the questions that must be resolved before
# the reference dataset can be used in final verification.

reference_requirements <- data.table(
  
  criterion = c(
    "Historical coverage",
    "Rainfall units",
    "Temporal aggregation",
    "Spatial resolution",
    "Coordinate reference system",
    "Land and missing-data mask",
    "Dataset version",
    "Historical revisions",
    "Interpolation uncertainty",
    "Data access and redistribution",
    "Calibration-data independence",
    "Temperature reference availability"
  ),
  
  required_evidence = c(
    "Actual file coverage throughout 1981-2018",
    "NetCDF variable units and conversion requirements",
    "Monthly accumulation and time-bound conventions",
    "Grid dimensions and coordinate spacing",
    "Latitude, longitude and projection metadata",
    "Valid-cell definitions and missing-value attributes",
    "Release identifier, DOI and checksums",
    "Documentation of historical reprocessing",
    "Station density and gridded-analysis uncertainty",
    "Official licence and redistribution conditions",
    "ACCESS-S2 calibration input observations",
    "Versioned Tmax and Tmin observational products"
  ),
  
  status = "UNVERIFIED"
  
)


# ------------------------------------------------------------
# 10. Scientific assessment
# ------------------------------------------------------------

# These are recommendations for investigation, not
# findings of relative observational accuracy.

reference_assessment <- data.table(
  
  role = c(
    "Primary rainfall reference",
    "Secondary gridded reference",
    "Station-based sensitivity",
    "Independent-product sensitivity"
  ),
  
  candidate = c(
    "AGCD monthly rainfall",
    "AWAP daily rainfall",
    "Bureau station rainfall",
    "NASA POWER rainfall"
  ),
  
  recommendation = c(
    paste(
      "Prioritise a versioned AGCD monthly product",
      "if historical coverage, units and access conditions",
      "are established."
    ),
    
    paste(
      "Use a documented daily-to-monthly aggregation",
      "for sensitivity testing."
    ),
    
    paste(
      "Assess station-level agreement where network",
      "coverage and quality permit."
    ),
    
    paste(
      "Use as a secondary comparison over the",
      "period supported by the existing archive."
    )
  ),
  
  selection_status = "PROVISIONAL"
  
)


# ------------------------------------------------------------
# 11. Verification design safeguards
# ------------------------------------------------------------

verification_gates <- data.table(
  
  gate = c(
    "observation_coverage",
    "observation_units",
    "observation_grid",
    "observation_version",
    "observation_licensing",
    "forecast_calibration_overlap",
    "national_spatial_mask"
  ),
  
  status = "UNRESOLVED",
  
  permitted_action = c(
    "Catalogue inspection only",
    "Metadata inspection only",
    "Coordinate comparison only",
    "Provenance audit only",
    "Review terms before redistribution",
    "Do not claim strict calibration independence",
    "Do not produce final national skill maps"
  )
  
)


# ------------------------------------------------------------
# 12. Save results
# ------------------------------------------------------------

fwrite(
  observation_candidates,
  file.path(
    metadata_dir,
    "bom_observational_reference_candidates_v1.csv"
  )
)

fwrite(
  catalog_audit,
  file.path(
    output_dir,
    "bom_observation_catalog_audit_v1.csv"
  )
)

if (nrow(catalog_entries) > 0L) {
  
  fwrite(
    catalog_entries,
    file.path(
      output_dir,
      "bom_observation_catalog_entries_v1.csv"
    )
  )
  
}

fwrite(
  reference_requirements,
  file.path(
    metadata_dir,
    "bom_observational_reference_requirements_v1.csv"
  )
)

fwrite(
  reference_assessment,
  file.path(
    metadata_dir,
    "bom_observational_reference_assessment_v1.csv"
  )
)

fwrite(
  verification_gates,
  file.path(
    metadata_dir,
    "bom_observational_verification_gates_v1.csv"
  )
)


# ------------------------------------------------------------
# 13. Summary
# ------------------------------------------------------------

cat(
  "\n",
  "====================================================\n",
  "BOM OBSERVATIONAL REFERENCE AUDIT COMPLETE\n",
  "====================================================\n",
  sep = ""
)

cat(
  "Catalogues attempted:",
  nrow(catalog_audit),
  "\n"
)

cat(
  "Successful:",
  sum(catalog_audit$status == "ok"),
  "\n"
)

cat(
  "Failed:",
  sum(catalog_audit$status != "ok"),
  "\n"
)

cat(
  "Catalogue entries identified:",
  nrow(catalog_entries),
  "\n"
)

cat("\nCatalogue status:\n")

print(
  catalog_audit[
    ,
    .(
      collection,
      status,
      detail
    )
  ]
)

cat("\nObservational reference candidates:\n")

print(
  observation_candidates[
    ,
    .(
      dataset,
      proposed_role,
      published_coverage
    )
  ]
)

cat("\nUnresolved verification requirements:\n")

print(reference_requirements)

cat(
  "\n",
  "IMPORTANT:\n",
  "No gridded observations were downloaded.\n",
  "No final verification reference has been selected.\n",
  "Calibration independence remains unresolved.\n",
  "\n",
  sep = ""
)