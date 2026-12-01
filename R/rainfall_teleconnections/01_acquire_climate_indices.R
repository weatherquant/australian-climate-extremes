# ============================================================
# 01_acquire_climate_indices.R
#
# Acquire and faithfully ingest the core climate indices required for
# the Australian extreme-rainfall teleconnection analysis.
#
# Primary indices:
#   - Niño 3.4 SST anomaly: Pacific ENSO state
#   - Southern Oscillation Index: atmospheric ENSO state
#   - Dipole Mode Index: Indian Ocean Dipole state
#   - Antarctic Oscillation index: operational SAM proxy
#   - RMM1/RMM2, MJO phase and amplitude: daily MJO state
#
# Design principles:
#   1. Preserve every downloaded source file unchanged.
#   2. Store source URLs, access times, checksums and data coverage.
#   3. Keep source-native values in the acquisition product.
#   4. Defer common-baseline standardisation, lags, phase categories and
#      rainfall linkage to 02_validate_and_standardise_indices.R.
#   5. Never silently replace an existing raw file unless overwrite = TRUE.
#
# The script deliberately acquires both oceanic and atmospheric ENSO
# indices. These are related covariates and should not automatically be
# entered together in one regression without collinearity diagnostics.
# ============================================================


# ============================================================
# Configuration
# ============================================================

raw_output_dir <- file.path("data-raw", "rainfall_teleconnections", "climate_indices")

derived_output_dir <- file.path("data-derived", "rainfall_teleconnections")

table_output_dir <- file.path("tables", "rainfall_teleconnections")

overwrite <- FALSE
minimum_download_bytes <- 100L

index_sources <- data.table::data.table(
  index_id = c("nino34", "soi", "dmi", "sam_aao", "mjo_rmm"),
  
  index_name = c(
    "Niño 3.4 SST anomaly",
    "Southern Oscillation Index",
    "Dipole Mode Index",
    "Antarctic Oscillation index",
    "Real-time Multivariate MJO index"
  ),
  
  temporal_resolution = c("monthly", "monthly", "monthly", "monthly", "daily"),
  
  source_organisation = c(
    "NOAA Physical Sciences Laboratory",
    "NOAA Physical Sciences Laboratory / Climatic Research Unit",
    "NOAA Physical Sciences Laboratory",
    "NOAA Climate Prediction Center",
    "Australian Bureau of Meteorology"
  ),
  
  source_url = c(
    paste0(
      "https://psl.noaa.gov/data/timeseries/month/data/",
      "nino34.long.anom.csv"
    ),
    
    paste0(
      "https://psl.noaa.gov/data/timeseries/month/data/",
      "soi.long.csv"
    ),
    
    paste0(
      "https://psl.noaa.gov/data/timeseries/month/data/",
      "dmi.had.long.csv"
    ),
    
    paste0(
      "https://www.cpc.ncep.noaa.gov/products/precip/CWlink/",
      "daily_ao_index/aao/monthly.aao.index.b79.current.ascii"
    ),
    
    paste0(
      "http://www.bom.gov.au/clim_data/IDCKGEM000/",
      "rmm.74toRealtime.txt"
    )
  ),
  
  source_filename = c(
    "nino34_psl_hadisst_monthly.csv",
    "soi_psl_cru_monthly.csv",
    "dmi_psl_hadisst_monthly.csv",
    "sam_cpc_aao_monthly.txt",
    "mjo_bom_rmm_daily.txt"
  ),
  
  units = c(
    "degrees_C",
    "standardised_index",
    "degrees_C",
    "standardised_index",
    "index_components"
  ),
  
  source_note = c(
    paste(
      "Area-mean SST anomaly over 5N-5S, 170W-120W;",
      "HadISST1.1; PSL 1981-2010 climatology."
    ),
    
    paste(
      "Normalised Tahiti-Darwin pressure difference;",
      "CRU series distributed by NOAA PSL."
    ),
    
    paste(
      "West-minus-east equatorial Indian Ocean SST anomaly gradient;",
      "HadISST1.1."
    ),
    
    paste(
      "NOAA CPC Antarctic Oscillation index used as an operational",
      "Southern Annular Mode proxy; available from 1979."
    ),
    
    paste(
      "Daily Wheeler-Hendon RMM1, RMM2, phase and amplitude;",
      "Bureau of Meteorology distribution."
    )
  )
)


# ============================================================
# Packages and directories
# ============================================================

required_packages <- c("data.table", "arrow", "digest")

missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0L) {
  stop(
    "Required packages are not installed: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

library(data.table)
library(arrow)

dir.create(raw_output_dir,
           recursive = TRUE,
           showWarnings = FALSE)
dir.create(derived_output_dir,
           recursive = TRUE,
           showWarnings = FALSE)
dir.create(table_output_dir,
           recursive = TRUE,
           showWarnings = FALSE)


# ============================================================
# Helpers
# ============================================================

download_file_checked <- function(url, destination, overwrite = FALSE) {
  if (file.exists(destination) &&
      !overwrite) {
    existing_size <-
      file.info(destination)$size
    
    if (is.finite(existing_size) &&
        existing_size >=
        minimum_download_bytes) {
      message("Using existing raw file: ", destination)
      
      return(
        list(
          download_status =
            "existing",
          
          http_status =
            NA_integer_,
          
          bytes =
            as.numeric(existing_size),
          
          download_method =
            "existing"
        )
      )
    }
  }
  
  
  temporary_destination <-
    paste0(destination, ".part")
  
  
  if (file.exists(temporary_destination)) {
    file.remove(temporary_destination)
  }
  
  
  message("Downloading: ", url)
  
  
  # ----------------------------------------------------------
  # Attempt 1: base R/libcurl
  # ----------------------------------------------------------
  
  base_result <- tryCatch({
    status <- utils::download.file(
      url =
        url,
      
      destfile =
        temporary_destination,
      
      mode =
        "wb",
      
      quiet =
        FALSE,
      
      method =
        "libcurl"
    )
    
    
    list(success =
           identical(status, 0L), error =
           NULL)
    
  }, error = function(e) {
    list(success =
           FALSE, error =
           conditionMessage(e))
  })
  
  
  download_method <-
    "R_libcurl"
  
  
  # ----------------------------------------------------------
  # Attempt 2: Windows curl.exe
  #
  # This uses the system TLS stack independently of R's
  # libcurl configuration. Redirects are followed explicitly.
  # Certificate verification remains enabled.
  # ----------------------------------------------------------
  
  if (!isTRUE(base_result$success)) {
    message("R/libcurl failed; trying system curl.exe...")
    
    
    if (file.exists(temporary_destination)) {
      file.remove(temporary_destination)
    }
    
    
    curl_executable <-
      Sys.which("curl")
    
    
    if (!nzchar(curl_executable)) {
      stop(
        "R/libcurl download failed and system curl.exe was not found.\n",
        "R error: ",
        base_result$error,
        call. = FALSE
      )
    }
    
    
    curl_status <- system2(
      command =
        curl_executable,
      
      args = c(
        "--fail",
        "--location",
        "--retry",
        "3",
        "--retry-delay",
        "2",
        "--connect-timeout",
        "30",
        "--max-time",
        "180",
        "--output",
        shQuote(
          normalizePath(
            temporary_destination,
            winslash = "/",
            mustWork = FALSE
          )
        ),
        shQuote(url)
      ),
      
      stdout =
        TRUE,
      
      stderr =
        TRUE
    )
    
    
    curl_exit_status <-
      attr(curl_status, "status")
    
    
    if (is.null(curl_exit_status)) {
      curl_exit_status <-
        0L
    }
    
    
    if (curl_exit_status !=
        0L) {
      stop(
        paste0(
          "Download failed using both R/libcurl and system curl.exe.\n\n",
          "URL: ",
          url,
          "\n\nR/libcurl error:\n",
          base_result$error,
          "\n\ncurl.exe output:\n",
          paste(curl_status, collapse = "\n")
        ),
        call. = FALSE
      )
    }
    
    
    download_method <-
      "system_curl"
  }
  
  
  downloaded_size <-
    file.info(temporary_destination)$size
  
  
  if (!is.finite(downloaded_size) ||
      downloaded_size <
      minimum_download_bytes) {
    stop(
      "Downloaded file is unexpectedly small for ",
      url,
      ": ",
      downloaded_size,
      " bytes.",
      call. = FALSE
    )
  }
  
  
  if (file.exists(destination)) {
    file.remove(destination)
  }
  
  
  if (!file.rename(temporary_destination, destination)) {
    stop("Could not promote temporary download to: ",
         destination,
         call. = FALSE)
  }
  
  
  list(
    download_status =
      "downloaded",
    
    http_status =
      NA_integer_,
    
    bytes =
      as.numeric(downloaded_size),
    
    download_method =
      download_method
  )
}

normalise_names <- function(x) {
  x <- tolower(trimws(x))
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

safe_numeric <- function(x) {
  suppressWarnings(as.numeric(x))
}

parse_monthly_psl_csv <- function(file, index_id) {
  x <- fread(file, na.strings = c("", "NA", "NaN", "-99.99", "-999"))
  setnames(x, normalise_names(names(x)))
  
  if (ncol(x) < 2L) {
    stop("Unexpected PSL CSV structure for: ", file, call. = FALSE)
  }
  
  # PSL monthly CSVs normally contain a date/time column and one value
  # column. Detect rather than hard-code to tolerate modest header changes.
  date_candidates <- intersect(c("date", "time", "datetime", "month", "year_month"),
                               names(x))
  
  value_candidates <- setdiff(names(x), date_candidates)
  
  if (length(date_candidates) == 0L) {
    # Fall back to the first column as the date representation.
    date_column <- names(x)[1L]
  } else {
    date_column <- date_candidates[1L]
  }
  
  numeric_share <- vapply(x[, ..value_candidates], function(z)
    mean(is.finite(safe_numeric(z))), numeric(1))
  
  if (!any(numeric_share > 0.5)) {
    stop("Could not identify numeric PSL value column for: ",
         file,
         call. = FALSE)
  }
  
  value_column <- names(numeric_share)[which.max(numeric_share)]
  
  date_raw <- as.character(x[[date_column]])
  
  parsed_date <- suppressWarnings(as.Date(date_raw))
  
  unresolved <- is.na(parsed_date)
  
  if (any(unresolved)) {
    # Common representations include YYYY-MM, YYYYMM and decimal years.
    compact <- gsub("[^0-9]", "", date_raw[unresolved])
    compact_date <- rep(as.Date(NA), length(compact))
    
    six_digit <- nchar(compact) == 6L
    compact_date[six_digit] <- as.Date(paste0(substr(compact[six_digit], 1, 4), "-", substr(compact[six_digit], 5, 6), "-01"))
    
    parsed_date[unresolved] <- compact_date
  }
  
  if (all(is.na(parsed_date))) {
    stop("Could not parse PSL monthly dates for: ", file, call. = FALSE)
  }
  
  result <- data.table(index_id =
                         index_id,
                       
                       date =
                         as.Date(format(parsed_date, "%Y-%m-01")),
                       
                       value =
                         safe_numeric(x[[value_column]]))
  
  
  # NOAA/PSL products can use large negative numeric sentinels
  # for unavailable observations. No physical or standardised index
  # used here can legitimately be below -90.
  
  result[value <= -90, value := NA_real_]
  
  
  result[is.finite(value) &
           !is.na(date)]
}

parse_sam_cpc_ascii <- function(file) {
  x <- fread(
    file,
    header = FALSE,
    fill = TRUE,
    strip.white = TRUE,
    na.strings = c("", "NA", "-99.9", "-99.99", "-999")
  )
  
  # The CPC ASCII product is expected to contain year, month and index.
  if (ncol(x) < 3L) {
    stop("Unexpected CPC SAM/AAO structure: ", file, call. = FALSE)
  }
  
  year <- safe_numeric(x[[1L]])
  month <- safe_numeric(x[[2L]])
  value <- safe_numeric(x[[3L]])
  
  valid <-
    is.finite(year) &
    is.finite(month) &
    month >= 1 &
    month <= 12 &
    is.finite(value)
  
  data.table(index_id = "sam_aao",
             date = as.Date(sprintf("%04d-%02d-01", year[valid], month[valid])),
             value = value[valid])
}

parse_mjo_rmm <- function(file) {
  raw_lines <- readLines(file, warn = FALSE)
  
  # Retain lines beginning with a four-digit year. This safely removes
  # explanatory headers and comments in the Bureau product.
  data_lines <- raw_lines[grepl("^\\s*[12][0-9]{3}\\s+", raw_lines)]
  
  if (length(data_lines) == 0L) {
    stop("No daily RMM records found in: ", file, call. = FALSE)
  }
  
  x <- fread(
    text = paste(data_lines, collapse = "\n"),
    header = FALSE,
    fill = TRUE,
    strip.white = TRUE
  )
  
  if (ncol(x) < 7L) {
    stop("Unexpected Bureau RMM structure: ", file, call. = FALSE)
  }
  
  setnames(x,
           names(x)[1:7],
           c("year", "month", "day", "rmm1", "rmm2", "phase", "amplitude"))
  
  x[, `:=`(
    year = as.integer(year),
    month = as.integer(month),
    day = as.integer(day),
    rmm1 = safe_numeric(rmm1),
    rmm2 = safe_numeric(rmm2),
    phase = as.integer(phase),
    amplitude = safe_numeric(amplitude)
  )]
  
  x[, date := as.Date(sprintf("%04d-%02d-%02d", year, month, day))]
  
  x <- x[!is.na(date) &
           is.finite(rmm1) &
           is.finite(rmm2) &
           is.finite(amplitude) &
           phase >= 1L &
           phase <= 8L]
  
  x[, .(date, rmm1, rmm2, phase, amplitude, active = amplitude >= 1)]
}

# ============================================================
# Download source files and capture provenance
# ============================================================

provenance_list <- vector("list", nrow(index_sources))

for (i in seq_len(nrow(index_sources))) {
  source <- index_sources[i]
  destination <- file.path(raw_output_dir, source$source_filename)
  
  result <- download_file_checked(
    url = source$source_url,
    destination = destination,
    overwrite = overwrite
  )
  
  provenance_list[[i]] <- data.table(
    index_id = source$index_id,
    index_name = source$index_name,
    temporal_resolution = source$temporal_resolution,
    source_organisation = source$source_organisation,
    source_url = source$source_url,
    source_filename = source$source_filename,
    local_file = normalizePath(destination, winslash = "/", mustWork = TRUE),
    access_time_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
    download_status = result$download_status,
    download_method = result$download_method,
    http_status = result$http_status,
    bytes = result$bytes,
    sha256 = digest::digest(destination, algo = "sha256", file = TRUE),
    units = source$units,
    source_note = source$source_note
  )
}

source_provenance <- rbindlist(provenance_list, use.names = TRUE)


# ============================================================
# Parse faithful source-native series
# ============================================================

nino34 <- parse_monthly_psl_csv(file.path(raw_output_dir, "nino34_psl_hadisst_monthly.csv"),
                                "nino34")

soi <- parse_monthly_psl_csv(file.path(raw_output_dir, "soi_psl_cru_monthly.csv"), "soi")

dmi <- parse_monthly_psl_csv(file.path(raw_output_dir, "dmi_psl_hadisst_monthly.csv"),
                             "dmi")

sam_aao <- parse_sam_cpc_ascii(file.path(raw_output_dir, "sam_cpc_aao_monthly.txt"))

monthly_indices <- rbindlist(list(nino34, soi, dmi, sam_aao), use.names = TRUE)

monthly_indices <- index_sources[temporal_resolution == "monthly", .(index_id, index_name, source_organisation, units)][monthly_indices, on = "index_id"]

setorder(monthly_indices, index_id, date)

mjo_daily <- parse_mjo_rmm(file.path(raw_output_dir, "mjo_bom_rmm_daily.txt"))


# ============================================================
# Validation gates
# ============================================================

monthly_duplicates <- monthly_indices[, .N, by = .(index_id, date)][N > 1L]

if (nrow(monthly_duplicates) > 0L) {
  fwrite(
    monthly_duplicates,
    file.path(table_output_dir, "climate_index_monthly_duplicates.csv")
  )
  
  stop("Monthly climate indices contain duplicated index-month rows.",
       call. = FALSE)
}

mjo_duplicates <- mjo_daily[, .N, by = date][N > 1L]

if (nrow(mjo_duplicates) > 0L) {
  fwrite(mjo_duplicates,
         file.path(table_output_dir, "mjo_daily_duplicates.csv"))
  
  stop("MJO source contains duplicated dates.", call. = FALSE)
}

expected_months <- monthly_indices[, .(
  expected_months = as.integer(
    12L * (as.integer(format(max(
      date
    ), "%Y")) - as.integer(format(min(
      date
    ), "%Y"))) +
      as.integer(format(max(date), "%m")) -
      as.integer(format(min(date), "%m")) +
      1L
  ),
  observed_months = as.integer(.N),
  first_date = min(date),
  last_date = max(date),
  missing_values = as.integer(sum(!is.finite(value)))
), by = .(index_id, index_name, source_organisation, units)]

expected_months[, missing_months := expected_months - observed_months]

mjo_validation <- data.table(
  index_id = "mjo_rmm",
  first_date = min(mjo_daily$date),
  last_date = max(mjo_daily$date),
  observed_days = nrow(mjo_daily),
  expected_days = as.integer(max(mjo_daily$date) - min(mjo_daily$date) + 1L),
  missing_days = as.integer(max(mjo_daily$date) - min(mjo_daily$date) + 1L - nrow(mjo_daily)),
  invalid_phase_rows = sum(!mjo_daily$phase %in% 1:8),
  invalid_amplitude_rows = sum(!is.finite(mjo_daily$amplitude) |
                                 mjo_daily$amplitude < 0),
  active_day_fraction = mean(mjo_daily$active)
)

if (any(expected_months$observed_months == 0L)) {
  stop("One or more monthly climate indices contain no valid records.",
       call. = FALSE)
}

if (nrow(mjo_daily) == 0L) {
  stop("The MJO product contains no valid daily records.", call. = FALSE)
}


# ============================================================
# Save acquisition products
# ============================================================

write_parquet(
  monthly_indices,
  file.path(
    derived_output_dir,
    "climate_indices_monthly_source_native.parquet"
  ),
  compression = "zstd"
)

write_parquet(
  mjo_daily,
  file.path(derived_output_dir, "mjo_rmm_daily_source_native.parquet"),
  compression = "zstd"
)

fwrite(
  monthly_indices,
  file.path(
    table_output_dir,
    "climate_indices_monthly_source_native.csv"
  )
)

fwrite(
  source_provenance,
  file.path(table_output_dir, "climate_index_source_provenance.csv")
)

fwrite(
  expected_months,
  file.path(
    table_output_dir,
    "climate_index_monthly_coverage_audit.csv"
  )
)

fwrite(mjo_validation,
       file.path(table_output_dir, "mjo_daily_coverage_audit.csv"))

saveRDS(
  list(
    acquisition_time_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
    overwrite = overwrite,
    sources = source_provenance,
    monthly_coverage = expected_months,
    mjo_coverage = mjo_validation
  ),
  file.path(
    derived_output_dir,
    "climate_index_acquisition_provenance.rds"
  ),
  compress = "xz"
)


# ============================================================
# Console summary
# ============================================================

message("\n========================================")
message("RAINFALL TELECONNECTION INDICES ACQUIRED")
message("========================================\n")

message("Source provenance:")
print(source_provenance[, .(index_id, source_organisation, download_status, bytes, sha256)])

message("\nMonthly coverage audit:")
print(expected_months)

message("\nMJO daily coverage audit:")
print(mjo_validation)

message("\nNext step:")
message(
  "Run 02_validate_and_standardise_indices.R to align common analysis ",
  "periods, standardise values, derive lags, summarise daily MJO state ",
  "and quantify cross-index redundancy before rainfall linkage."
)
