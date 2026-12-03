# ============================================================
# 01_acquire_abares_forecast_vintages.R
#
# Discover, download and preserve publicly available ABARES
# Australian Crop Report forecast vintages.
#
# Scientific role:
#   * build an immutable report/workbook manifest;
#   * discover current and historical report pages from official
#     Department of Agriculture, Fisheries and Forestry pages;
#   * preserve all public report PDFs and underpinning Excel workbooks;
#   * record publication dates, report numbers, URLs, access times,
#     byte sizes and SHA-256 checksums;
#   * inventory workbook schemas without yet interpreting crop values;
#   * retain every vintage so later forecast verification is free of
#     hindsight leakage.
#
# This script DOES NOT:
#   * overwrite an existing raw file unless overwrite_raw = TRUE;
#   * treat revised values as replacements for earlier forecasts;
#   * parse area, yield or production into the analytical ledger yet;
#   * assume that all historical reports have underpinning workbooks;
#   * infer missing URLs from report numbers.
# ============================================================

# ============================================================
# Configuration
# ============================================================

current_series_url <- paste0(
  "https://www.agriculture.gov.au/abares/research-topics/",
  "agricultural-outlook/australian-crop-report"
)

previous_reports_url <- paste0(
  "https://www.agriculture.gov.au/abares/research-topics/",
  "agricultural-outlook/previous-reports"
)

analysis_access_date <- Sys.Date()
overwrite_raw <- FALSE
minimum_download_bytes <- 1024L
request_pause_seconds <- 0.35
request_timeout_seconds <- 180L
maximum_report_pages <- 300L

raw_root <- file.path("data-raw",
                      "agricultural_forecasting",
                      "abares_crop_reports")

raw_report_dir <- file.path(raw_root, "reports")
raw_crop_workbook_dir <- file.path(raw_root, "crop_workbooks")
raw_state_workbook_dir <- file.path(raw_root, "state_workbooks")
raw_other_workbook_dir <- file.path(raw_root, "other_workbooks")
raw_html_dir <- file.path(raw_root, "html_snapshots")

output_dir <- file.path("data-derived", "agricultural_forecasting")

table_output_dir <- file.path("tables", "agricultural_forecasting")

manifest_file <- file.path(table_output_dir,
                           "abares_crop_report_asset_manifest_v1.csv")

report_manifest_file <- file.path(table_output_dir, "abares_crop_report_manifest_v1.csv")

workbook_inventory_file <- file.path(table_output_dir,
                                     "abares_crop_report_workbook_inventory_v1.csv")

discovery_log_file <- file.path(table_output_dir, "abares_crop_report_discovery_log_v1.csv")

provenance_file <- file.path(output_dir,
                             "abares_crop_report_acquisition_provenance_v1.rds")

legacy_probe_audit_file <- file.path(table_output_dir,
                                     "abares_crop_report_legacy_attachment_audit_v1.csv")

# Verified official report pages and workbook endpoints.
# These are seed evidence only. Discovery always searches the
# official series/archive pages and does not stop at these releases.

verified_seed_assets <- data.table::data.table(
  
  report_number = c(
    220L, 220L,
    219L, 219L,
    218L, 218L,
    217L, 217L,
    215L, 215L
  ),
  
  publication_date = as.Date(
    c(
      "2026-12-01",
      "2026-12-01",
      "2026-09-01",
      "2026-09-01",
      "2026-06-02",
      "2026-06-02",
      "2026-03-03",
      "2026-03-03",
      "2025-09-01",
      "2025-09-01"
    )
  ),
  
  report_page_url = c(
    rep(
      paste0(
        current_series_url,
        "/december-2026"
      ),
      2L
    ),
    
    rep(
      paste0(
        current_series_url,
        "/september-2026"
      ),
      2L
    ),
    
    rep(
      paste0(
        current_series_url,
        "/june-2026"
      ),
      2L
    ),
    
    rep(
      paste0(
        current_series_url,
        "/march-2026"
      ),
      2L
    ),
    
    rep(
      "https://www.agriculture.gov.au/abares/research-topics/agricultural-outlook/australian-crop-report/september-2025",
      2L
    )
  ),
  
  asset_type = rep(
    c(
      "crop_data_workbook",
      "state_data_workbook"
    ),
    5L
  ),
  
  asset_label = c(
    "Crop Data Underpinning: December 2026 No. 220",
    "State Data Underpinning: December 2026 No. 220",
    
    "Crop Data Underpinning: September 2026 No. 219",
    "State Data Underpinning: September 2026 No. 219",
    
    "Crop Data Underpinning: June 2026 No. 218",
    "State Data Underpinning: June 2026 No. 218",
    
    "Crop Data Underpinning: March 2026 No. 217",
    "State Data Underpinning: March 2026 No. 217",
    
    "Crop Data Underpinning: September 2025 No. 215",
    "State Data Underpinning: September 2025 No. 215"
  ),
  
  asset_url = c(
    "https://daff.ent.sirsidynix.net.au/client/en_AU/search/asset/1038803/2/.xlsx",
    "https://daff.ent.sirsidynix.net.au/client/en_AU/search/asset/1038803/3/.xlsx",
    
    "https://daff.ent.sirsidynix.net.au/client/en_AU/search/asset/1038523/2/__AustCropRrt20260901_v1.0.0.xlsx",
    "https://daff.ent.sirsidynix.net.au/client/en_AU/search/asset/1038523/3/__AustCropRrt20260901_v1.0.0.xlsx",
    
    "https://daff.ent.sirsidynix.net.au/client/en_AU/search/asset/1038201/2/02_AustCropRrt20260602_CropData_v1.0.0.xlsx",
    "https://daff.ent.sirsidynix.net.au/client/en_AU/search/asset/1038201/3/03_AustCropRrt20260602_StateCropData_v1.0.0.xlsx",
    
    "https://daff.ent.sirsidynix.net.au/client/en_AU/search/asset/1038001/2/02_AustCropRrt20260303_CropData_v1.0.0.xlsx",
    "https://daff.ent.sirsidynix.net.au/client/en_AU/search/asset/1038001/3/03_AustCropRrt20260303_StateCropData_v1.0.0.xlsx",
    
    "https://daff.ent.sirsidynix.net.au/client/en_AU/search/asset/1037263/2/_v1.0.0.xlsx",
    "https://daff.ent.sirsidynix.net.au/client/en_AU/search/asset/1037263/3/_v1.0.0.xlsx"
  ),
  
  discovery_source = "verified_seed"
)
# ============================================================
# Packages and directories
# ============================================================

required_packages <- c("data.table", "rvest", "xml2", "curl", "digest", "readxl")

missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0L) {
  stop(
    "Required packages are not installed: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

library(data.table)

for (directory in c(
  raw_report_dir,
  raw_crop_workbook_dir,
  raw_state_workbook_dir,
  raw_other_workbook_dir,
  raw_html_dir,
  output_dir,
  table_output_dir
)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

# ============================================================
# Helpers
# ============================================================

normalise_space <- function(x) {
  x <- gsub("[\\r\\n\\t]+", " ", x)
  x <- gsub("[[:space:]]+", " ", x)
  trimws(x)
}

safe_integer <- function(x) {
  suppressWarnings(as.integer(x))
}

safe_date <- function(x) {
  suppressWarnings(as.Date(x))
}

slugify <- function(x) {
  x <- iconv(x, from = "", to = "ASCII//TRANSLIT", sub = "")
  x <- tolower(x)
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  substr(x, 1L, 100L)
}

absolute_url <- function(href, base_url) {
  if (is.na(href) || !nzchar(href))
    return(NA_character_)
  xml2::url_absolute(href, base_url)
}

sha256_file <- function(path) {
  if (!file.exists(path))
    return(NA_character_)
  digest::digest(file = path,
                 algo = "sha256",
                 serialize = FALSE)
}

extension_from_url <- function(url, asset_type = NA_character_) {
  clean <- sub("[?#].*$", "", url)
  ext <- tolower(tools::file_ext(clean))
  if (ext %in% c("xlsx", "xls", "pdf", "doc", "docx"))
    return(ext)
  if (!is.na(asset_type) &&
      grepl("workbook", asset_type))
    return("xlsx")
  if (!is.na(asset_type) &&
      asset_type == "report_pdf")
    return("pdf")
  "bin"
}

classify_asset <- function(label, url) {
  # Scraped HTML can legitimately produce character(0), NA or
  # empty strings. Normalise both inputs to scalar character
  # values before attempting classification.
  
  label <- if (length(label) == 0L ||
               all(is.na(label))) {
    ""
  } else {
    as.character(label[[1L]])
  }
  
  url <- if (length(url) == 0L ||
             all(is.na(url))) {
    ""
  } else {
    as.character(url[[1L]])
  }
  
  if (is.na(label)) {
    label <- ""
  }
  
  if (is.na(url)) {
    url <- ""
  }
  
  text <- tolower(paste(label, url))
  
  # State workbook must be tested before the generic crop
  # workbook because state workbook filenames often also
  # contain the word "crop".
  
  if (grepl("state.*data|statecrop|state[._ -]*crop|state.*underpin",
            text) &&
      grepl("xlsx|xls|excel", text)) {
    return("state_data_workbook")
  }
  
  if (grepl("crop.*data|cropdata|crop[._ -]*data|crop.*underpin|underpinning",
            text) &&
      grepl("xlsx|xls|excel", text)) {
    return("crop_data_workbook")
  }
  
  if (grepl("xlsx|xls|excel", text)) {
    return("other_workbook")
  }
  
  if (grepl("\\.pdf|pdf", text)) {
    return("report_pdf")
  }
  
  if (grepl("\\.docx?|word", text)) {
    return("report_word")
  }
  
  "other_asset"
}

# ============================================================
# Downloaded-file signature detection
#
# Historical SirsiDynix asset URLs frequently do not contain
# filename extensions. Detect the downloaded content from its
# binary signature rather than assuming an asset slot is an
# Excel workbook or PDF.
# ============================================================

detect_downloaded_file_type <- function(path) {
  if (!file.exists(path) ||
      is.na(file.info(path)$size) ||
      file.info(path)$size <= 0) {
    return("missing")
  }
  
  
  connection <- file(path, open = "rb")
  
  on.exit(close(connection), add = TRUE)
  
  
  signature <- readBin(connection, what = "raw", n = 8L)
  
  
  signature_hex <- paste(sprintf("%02x", as.integer(signature)), collapse = "")
  
  
  # ZIP-based Office formats such as XLSX and DOCX begin PK.
  if (startsWith(signature_hex, "504b0304")) {
    return("zip_office")
  }
  
  
  # PDF begins %PDF.
  if (startsWith(signature_hex, "25504446")) {
    return("pdf")
  }
  
  
  # Legacy XLS files use the Microsoft Compound File signature.
  if (startsWith(signature_hex, "d0cf11e0a1b11ae1")) {
    return("xls")
  }
  
  
  "other"
}

validate_excel_workbook <- function(path) {
  detected_type <- detect_downloaded_file_type(path)
  
  
  if (!detected_type %in%
      c("zip_office", "xls")) {
    return(FALSE)
  }
  
  
  sheets <- tryCatch(
    readxl::excel_sheets(path),
    error = function(e) {
      character(0)
    }
  )
  
  
  length(sheets) > 0L
}

classify_historical_workbook <- function(path) {
  if (!validate_excel_workbook(path)) {
    return(NA_character_)
  }
  
  
  sheets <- tryCatch(
    readxl::excel_sheets(path),
    error = function(e) {
      character(0)
    }
  )
  
  
  if (length(sheets) == 0L) {
    return(NA_character_)
  }
  
  
  sheet_text <- tolower(paste(sheets, collapse = " "))
  
  
  state_patterns <- c(
    "new south wales",
    "queensland",
    "south australia",
    "tasmania",
    "victoria",
    "western australia",
    "northern territory",
    "australian capital territory"
  )
  
  
  if (any(vapply(
    state_patterns,
    grepl,
    logical(1),
    x = sheet_text,
    fixed = TRUE
  ))) {
    return("state_data_workbook")
  }
  
  
  crop_patterns <- c("wheat",
                     "barley",
                     "canola",
                     "winter crop",
                     "summer crop",
                     "crop data")
  
  
  if (any(vapply(
    crop_patterns,
    grepl,
    logical(1),
    x = sheet_text,
    fixed = TRUE
  ))) {
    return("crop_data_workbook")
  }
  
  
  "other_workbook"
}

extract_report_number <- function(text) {
  match <- regmatches(
    text,
    regexpr(
      "(?i)(?:no\\.?|report)[[:space:]]*#?[[:space:]]*([0-9]{2,3})",
      text,
      perl = TRUE
    )
  )
  if (!length(match) || !nzchar(match))
    return(NA_integer_)
  safe_integer(gsub("[^0-9]", "", match))
}

is_legacy_crop_report_pdf <- function(link_text, href) {
  link_text <- if (length(link_text) == 0L ||
                   all(is.na(link_text))) {
    ""
  } else {
    as.character(link_text[[1L]])
  }
  
  
  href <- if (length(href) == 0L ||
              all(is.na(href))) {
    ""
  } else {
    as.character(href[[1L]])
  }
  
  
  if (is.na(link_text)) {
    link_text <- ""
  }
  
  
  if (is.na(href)) {
    href <- ""
  }
  
  
  grepl("Australian Crop Report", link_text, ignore.case = TRUE) &&
    grepl(
      "daff\\.ent\\.sirsidynix\\.net\\.au/.*/search/asset/[0-9]+/0",
      href,
      ignore.case = TRUE
    )
}

extract_asset_record_stem <- function(url) {
  url <- if (length(url) == 0L ||
             all(is.na(url))) {
    ""
  } else {
    as.character(url[[1L]])
  }
  
  
  if (is.na(url) ||
      !nzchar(url)) {
    return(NA_character_)
  }
  
  
  matched <- regmatches(url, regexpr(
    paste0(
      "https://",
      "daff\\.ent\\.sirsidynix\\.net\\.au/",
      "client/en_AU/search/asset/[0-9]+"
    ),
    url,
    perl = TRUE
  ))
  
  
  if (length(matched) == 0L ||
      !nzchar(matched)) {
    return(NA_character_)
  }
  
  
  as.character(matched[[1L]])
}

make_asset_slot_url <- function(asset_record_stem, slot) {
  asset_record_stem <- if (length(asset_record_stem) == 0L ||
                           all(is.na(asset_record_stem))) {
    NA_character_
  } else {
    as.character(asset_record_stem[[1L]])
  }
  
  
  slot <- if (length(slot) == 0L ||
              all(is.na(slot))) {
    NA_integer_
  } else {
    as.integer(slot[[1L]])
  }
  
  
  if (is.na(asset_record_stem) ||
      !nzchar(asset_record_stem) ||
      is.na(slot)) {
    return(NA_character_)
  }
  
  
  paste0(sub("/+$", "", asset_record_stem), "/", slot)
}

extract_month_year <- function(text) {
  months <- paste(month.name, collapse = "|")
  match <- regmatches(text, regexpr(
    paste0("(?i)(", months, ")[[:space:]-]+(19|20)[0-9]{2}"),
    text,
    perl = TRUE
  ))
  if (!length(match) || !nzchar(match))
    return(NA_character_)
  normalise_space(match)
}

month_year_to_date <- function(x) {
  if (is.na(x) || !nzchar(x))
    return(as.Date(NA))
  parsed <- as.Date(paste0("01 ", x), format = "%d %B %Y")
  if (is.na(parsed))
    parsed <- as.Date(paste0("01 ", x), format = "%d %b %Y")
  parsed
}

extract_report_number <- function(text) {
  text <- if (length(text) == 0L ||
              is.na(text)) {
    ""
  } else {
    as.character(text[[1L]])
  }
  
  
  matched <- regmatches(text,
                        regexpr("(?i)No\\.?[[:space:]]*[0-9]{3}", text, perl = TRUE))
  
  
  if (length(matched) == 0L ||
      !nzchar(matched)) {
    return(NA_integer_)
  }
  
  
  as.integer(gsub("[^0-9]", "", matched))
}


is_legacy_crop_report_pdf <- function(link_text, href) {
  link_text <- if (length(link_text) == 0L ||
                   is.na(link_text)) {
    ""
  } else {
    as.character(link_text[[1L]])
  }
  
  
  href <- if (length(href) == 0L ||
              is.na(href)) {
    ""
  } else {
    as.character(href[[1L]])
  }
  
  
  grepl("Australian Crop Report", link_text, ignore.case = TRUE) &&
    grepl(
      "daff\\.ent\\.sirsidynix\\.net\\.au/.*/search/asset/[0-9]+/0",
      href,
      ignore.case = TRUE
    )
}


extract_asset_record_stem <- function(url) {
  url <- if (length(url) == 0L ||
             is.na(url)) {
    ""
  } else {
    as.character(url[[1L]])
  }
  
  
  matched <- regmatches(
    url,
    regexpr(
      "https://daff\\.ent\\.sirsidynix\\.net\\.au/client/en_AU/search/asset/[0-9]+",
      url,
      perl = TRUE
    )
  )
  
  
  if (length(matched) == 0L ||
      !nzchar(matched)) {
    return(NA_character_)
  }
  
  
  matched
}

make_asset_slot_url <- function(asset_record_stem, slot) {
  if (is.na(asset_record_stem) ||
      !nzchar(asset_record_stem)) {
    return(NA_character_)
  }
  
  
  paste0(asset_record_stem, "/", as.integer(slot))
}

publication_stage <- function(publication_date) {
  if (is.na(publication_date))
    return(NA_character_)
  month <- as.integer(format(publication_date, "%m"))
  data.table::fcase(
    month %in% c(2L, 3L),
    "first_quarter_update",
    month == 6L,
    "winter_first_forecast",
    month == 9L,
    "summer_first_forecast_winter_update",
    month == 12L,
    "year_end_update",
    default = paste0("month_", sprintf("%02d", month))
  )
}

fetch_html <- function(url, snapshot_name = NULL) {
  handle <- curl::new_handle(timeout = request_timeout_seconds,
                             connecttimeout = 30L,
                             useragent = "weatherquant-australian-climate-extremes/1.0 ABARES research acquisition")
  response <- tryCatch(
    curl::curl_fetch_memory(url, handle = handle),
    error = function(e)
      e
  )
  if (inherits(response, "error")) {
    return(
      list(
        success = FALSE,
        status = NA_integer_,
        content = NULL,
        error = conditionMessage(response)
      )
    )
  }
  text <- rawToChar(response$content)
  if (!is.null(snapshot_name)) {
    writeLines(text, file.path(raw_html_dir, snapshot_name), useBytes = TRUE)
  }
  list(
    success = response$status_code >= 200L &&
      response$status_code < 400L,
    status = response$status_code,
    content = text,
    error = NA_character_
  )
}

extract_links <- function(html_text, base_url) {
  document <- xml2::read_html(html_text)
  nodes <- rvest::html_elements(document, "a[href]")
  if (!length(nodes))
    return(data.table::data.table())
  data.table::data.table(
    link_text = normalise_space(rvest::html_text2(nodes)),
    href = vapply(
      rvest::html_attr(nodes, "href"),
      absolute_url,
      character(1),
      base_url = base_url
    )
  )[!is.na(href) & nzchar(href)][, .SD[1L], by = .(link_text, href)]
}

is_crop_report_reference <- function(text, url) {
  combined <- tolower(paste(text, url))
  grepl("australian.crop.report|austcroprrt|crop-report",
        combined)
}

is_report_page_url <- function(url) {
  grepl(
    "agriculture\\.gov\\.au/.*/australian-crop-report/(january|february|march|april|may|june|july|august|september|october|november|december)-[0-9]{4}",
    tolower(url)
  )
}

is_historical_archive_url <- function(text, url) {
  combined <- tolower(paste(text, url))
  grepl("historical publications|publications archive|search/asset",
        combined)
}

asset_target_directory <- function(asset_type) {
  data.table::fcase(
    asset_type == "report_pdf",
    raw_report_dir,
    asset_type == "crop_data_workbook",
    raw_crop_workbook_dir,
    asset_type == "state_data_workbook",
    raw_state_workbook_dir,
    asset_type == "other_workbook",
    raw_other_workbook_dir,
    default = raw_root
  )
}

asset_filename <- function(report_number,
                           publication_date,
                           asset_type,
                           asset_label,
                           asset_url) {
  report_part <- if (!is.na(report_number))
    sprintf("report_%03d", report_number)
  else
    "report_unknown"
  date_part <- if (!is.na(publication_date))
    format(publication_date, "%Y%m%d")
  else
    "date_unknown"
  ext <- extension_from_url(asset_url, asset_type)
  paste0(
    date_part,
    "_",
    report_part,
    "_",
    slugify(asset_type),
    "_",
    substr(slugify(asset_label), 1L, 50L),
    ".",
    ext
  )
}

download_asset <- function(url, destination, overwrite = FALSE) {
  if (file.exists(destination) && !overwrite) {
    size <- file.info(destination)$size
    if (is.finite(size) && size >= minimum_download_bytes) {
      return(
        list(
          status = "existing",
          bytes = as.numeric(size),
          http_status = NA_integer_,
          error = NA_character_
        )
      )
    }
  }
  
  temporary <- paste0(destination, ".part")
  if (file.exists(temporary))
    file.remove(temporary)
  dir.create(dirname(destination),
             recursive = TRUE,
             showWarnings = FALSE)
  
  handle <- curl::new_handle(
    followlocation = TRUE,
    failonerror = TRUE,
    timeout = request_timeout_seconds,
    connecttimeout = 30L,
    useragent = "weatherquant-australian-climate-extremes/1.0 ABARES research acquisition"
  )
  
  result <- tryCatch({
    response <- curl::curl_fetch_disk(url, temporary, handle = handle)
    list(
      success = TRUE,
      status = response$status_code,
      error = NA_character_
    )
  }, error = function(e) {
    list(success = FALSE,
         status = NA_integer_,
         error = conditionMessage(e))
  })
  
  if (!isTRUE(result$success)) {
    if (file.exists(temporary))
      file.remove(temporary)
    return(
      list(
        status = "failed",
        bytes = NA_real_,
        http_status = result$status,
        error = result$error
      )
    )
  }
  
  bytes <- file.info(temporary)$size
  if (!is.finite(bytes) || bytes < minimum_download_bytes) {
    if (file.exists(temporary))
      file.remove(temporary)
    return(
      list(
        status = "failed_small_file",
        bytes = as.numeric(bytes),
        http_status = result$status,
        error = paste0(
          "Downloaded file smaller than ",
          minimum_download_bytes,
          " bytes"
        )
      )
    )
  }
  
  if (file.exists(destination))
    file.remove(destination)
  if (!file.rename(temporary, destination)) {
    return(
      list(
        status = "failed_promote",
        bytes = as.numeric(bytes),
        http_status = result$status,
        error = "Could not promote temporary download"
      )
    )
  }
  
  list(
    status = "downloaded",
    bytes = as.numeric(bytes),
    http_status = result$status,
    error = NA_character_
  )
}

inventory_workbook <- function(path,
                               report_number,
                               publication_date,
                               asset_type,
                               asset_url) {
  if (!file.exists(path) ||
      !tolower(tools::file_ext(path)) %in% c("xlsx", "xls")) {
    return(data.table::data.table())
  }
  sheets <- tryCatch(
    readxl::excel_sheets(path),
    error = function(e)
      character()
  )
  if (!length(sheets)) {
    return(
      data.table::data.table(
        report_number = report_number,
        publication_date = publication_date,
        asset_type = asset_type,
        asset_url = asset_url,
        local_file = path,
        sheet_name = NA_character_,
        sheet_index = NA_integer_,
        rows_sampled = NA_integer_,
        columns_sampled = NA_integer_,
        column_names = NA_character_,
        inventory_status = "unreadable"
      )
    )
  }
  data.table::rbindlist(lapply(seq_along(sheets), function(i) {
    sheet <- sheets[[i]]
    sample <- tryCatch(
      readxl::read_excel(
        path,
        sheet = sheet,
        n_max = 25L,
        .name_repair = "unique_quiet"
      ),
      error = function(e)
        NULL
    )
    if (is.null(sample)) {
      return(
        data.table::data.table(
          report_number = report_number,
          publication_date = publication_date,
          asset_type = asset_type,
          asset_url = asset_url,
          local_file = path,
          sheet_name = sheet,
          sheet_index = as.integer(i),
          rows_sampled = NA_integer_,
          columns_sampled = NA_integer_,
          column_names = NA_character_,
          inventory_status = "sheet_unreadable"
        )
      )
    }
    data.table::data.table(
      report_number = report_number,
      publication_date = publication_date,
      asset_type = asset_type,
      asset_url = asset_url,
      local_file = path,
      sheet_name = sheet,
      sheet_index = as.integer(i),
      rows_sampled = as.integer(nrow(sample)),
      columns_sampled = as.integer(ncol(sample)),
      column_names = paste(names(sample), collapse = " | "),
      inventory_status = "ok"
    )
  }),
  use.names = TRUE,
  fill = TRUE)
}

# ============================================================
# Discover official report pages and linked archive assets
# ============================================================

discovery_log <- list()
discovery_index <- 0L

fetch_and_log <- function(url, snapshot_prefix) {
  discovery_index <<- discovery_index + 1L
  snapshot <- paste0(sprintf("%04d", discovery_index),
                     "_",
                     slugify(snapshot_prefix),
                     ".html")
  result <- fetch_html(url, snapshot)
  discovery_log[[discovery_index]] <<- data.table::data.table(
    discovery_order = discovery_index,
    url = url,
    snapshot_file = if (isTRUE(result$success))
      file.path(raw_html_dir, snapshot)
    else
      NA_character_,
    http_status = result$status,
    success = isTRUE(result$success),
    error = result$error,
    access_timestamp_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)
  )
  result
}

series_result <- fetch_and_log(current_series_url, "current_series")
previous_result <- fetch_and_log(previous_reports_url, "previous_reports")

if (!isTRUE(series_result$success) &&
    !isTRUE(previous_result$success)) {
  stop("Neither official ABARES discovery page could be retrieved.",
       call. = FALSE)
}

seed_links <- data.table::rbindlist(
  list(
    if (isTRUE(series_result$success))
      extract_links(series_result$content, current_series_url)
    else
      NULL,
    if (isTRUE(previous_result$success))
      extract_links(previous_result$content, previous_reports_url)
    else
      NULL
  ),
  use.names = TRUE,
  fill = TRUE
)

report_pages <- unique(seed_links[is_report_page_url(href), .(
  report_page_url = href,
  report_link_text = link_text,
  discovery_source = "official_index_page"
)])

# Some older reports are exposed directly as PDF/archive links rather than
# modern digital report pages. Preserve these as discoverable assets.
# ============================================================
# Historical Australian Crop Report assets
#
# Extract reports 193-216 directly from the official previous-
# reports HTML. This deliberately bypasses extract_links(),
# which is intended for modern-page discovery and was dropping
# the historical SirsiDynix asset links.
# ============================================================

if (!isTRUE(previous_result$success)) {
  
  stop(
    "The ABARES previous-reports page could not be retrieved.",
    call. = FALSE
  )
}


previous_archive_snapshot <- file.path(
  raw_html_dir,
  "0002_previous_reports.html"
)


if (!file.exists(previous_archive_snapshot)) {
  
  stop(
    "Expected ABARES previous-reports HTML snapshot not found: ",
    previous_archive_snapshot,
    call. = FALSE
  )
}


previous_document <- xml2::read_html(
  previous_archive_snapshot
)


previous_nodes <- rvest::html_elements(
  previous_document,
  "a"
)


previous_report_links <- data.table::data.table(
  
  link_text =
    rvest::html_text2(
      previous_nodes
    ),
  
  href =
    rvest::html_attr(
      previous_nodes,
      "href"
    )
)


previous_report_links[
  ,
  link_text :=
    trimws(
      gsub(
        "[[:space:]]+",
        " ",
        link_text
      )
    )
]


previous_report_links <- previous_report_links[
  !is.na(href) &
    nzchar(href)
]


previous_report_links[
  ,
  href :=
    xml2::url_absolute(
      href,
      previous_reports_url
    )
]

historical_link_count <- previous_report_links[
  grepl(
    "Australian Crop Report",
    link_text,
    ignore.case = TRUE
  ) &
    grepl(
      "search/asset/[0-9]+/0",
      href,
      ignore.case = TRUE
    ),
  .N
]


message(
  "Historical Crop Report links visible in saved archive: ",
  historical_link_count
)


if (historical_link_count < 24L) {
  
  stop(
    "Saved ABARES archive snapshot contains only ",
    historical_link_count,
    " historical Crop Report links; expected at least 24.",
    call. = FALSE
  )
}

archive_direct_assets <- previous_report_links[
  grepl(
    "Australian Crop Report",
    link_text,
    ignore.case = TRUE
  ) &
    grepl(
      "daff\\.ent\\.sirsidynix\\.net\\.au/client/en_AU/search/asset/[0-9]+/0",
      href,
      ignore.case = TRUE
    )
]


# Parse the known archive label format directly:
# "Australian Crop Report: December 2025 No. 216 PDF"

parse_archive_publication_date <- function(x) {
  
  matched <- regmatches(
    x,
    regexpr(
      paste0(
        "(?i)(",
        paste(month.name, collapse = "|"),
        ")[[:space:]]+(19|20)[0-9]{2}"
      ),
      x,
      perl = TRUE
    )
  )
  
  
  if (length(matched) == 0L || !nzchar(matched)) {
    
    return(
      as.Date(NA)
    )
  }
  
  
  as.Date(
    paste0(
      "01 ",
      matched
    ),
    format = "%d %B %Y"
  )
}


archive_direct_assets[
  ,
  report_number :=
    as.integer(
      sub(
        ".*No\\.?[[:space:]]*([0-9]{3}).*",
        "\\1",
        link_text,
        perl = TRUE
      )
    )
]


archive_direct_assets[
  ,
  publication_date :=
    as.Date(
      vapply(
        link_text,
        function(x) {
          
          as.character(
            parse_archive_publication_date(x)
          )
        },
        character(1)
      )
    )
]


# Reports 217-219 are visible on the archive page as well.
# Keep 193-216 here because 217-220 are handled by the
# verified modern workbook endpoints.

archive_direct_assets <- archive_direct_assets[
  !is.na(report_number) &
    report_number >= 193L &
    report_number <= 216L &
    !is.na(publication_date)
]


archive_direct_assets[
  ,
  `:=`(
    report_page_url =
      previous_reports_url,
    
    asset_type =
      "report_pdf",
    
    asset_label =
      link_text,
    
    asset_url =
      href,
    
    discovery_source =
      "previous_reports_direct_link"
  )
]


archive_direct_assets <- unique(
  archive_direct_assets[
    ,
    .(
      report_number,
      publication_date,
      report_page_url,
      asset_type,
      asset_label,
      asset_url,
      discovery_source
    )
  ],
  by = "report_number"
)


data.table::setorder(
  archive_direct_assets,
  report_number
)


message(
  "Historical ABARES Crop Reports recovered: ",
  nrow(archive_direct_assets),
  " (",
  paste(
    range(archive_direct_assets$report_number),
    collapse = "-"
  ),
  ")"
)


if (nrow(archive_direct_assets) != 24L) {
  
  stop(
    "Expected reports 193-216, but recovered ",
    nrow(archive_direct_assets),
    ". Parsed report numbers: ",
    paste(
      archive_direct_assets$report_number,
      collapse = ", "
    ),
    call. = FALSE
  )
}

# Include verified modern pages even if the series page markup changes.
verified_pages <- unique(verified_seed_assets[, .(
  report_page_url,
  report_link_text = paste(
    "Australian Crop Report",
    format(publication_date, "%B %Y"),
    paste0("No. ", report_number)
  ),
  discovery_source = "verified_seed"
)])

report_pages <- unique(data.table::rbindlist(
  list(report_pages, verified_pages),
  use.names = TRUE,
  fill = TRUE
), by = "report_page_url")

if (nrow(report_pages) > maximum_report_pages) {
  warning(
    "Report-page discovery exceeded maximum_report_pages; truncating for safety.",
    call. = FALSE
  )
  report_pages <- report_pages[seq_len(maximum_report_pages)]
}

# ============================================================
# Probe historical ABARES asset attachments
#
# The previous-reports page exposes reports 193-216 as direct
# SirsiDynix asset slot 0 links. Additional slots can contain
# crop or state workbooks, but their URLs often have no filename
# extension. Probe slots 1-5, identify downloaded content from
# its binary signature, and retain only validated Excel files.
# ============================================================

legacy_probe_dir <- file.path(raw_root, "legacy_attachment_probes")

dir.create(legacy_probe_dir,
           recursive = TRUE,
           showWarnings = FALSE)


legacy_reports <- data.table::copy(archive_direct_assets[!is.na(report_number) &
                                                           report_number >= 193L &
                                                           report_number <= 216L &
                                                           !is.na(publication_date)])


legacy_reports[, asset_record_stem :=
                 vapply(asset_url, extract_asset_record_stem, character(1))]


legacy_reports <- legacy_reports[!is.na(asset_record_stem) &
                                   nzchar(asset_record_stem)]


legacy_reports <- unique(legacy_reports,
                         by = c("report_number", "publication_date", "asset_record_stem"))


legacy_attachment_candidates <- legacy_reports[, .(attachment_slot = 1:5), by = .(report_number,
                                                                                  publication_date,
                                                                                  report_page_url,
                                                                                  asset_record_stem)]


legacy_attachment_candidates[, asset_url :=
                               mapply(make_asset_slot_url,
                                      asset_record_stem,
                                      attachment_slot,
                                      USE.NAMES = FALSE)]


legacy_attachment_candidates[, probe_file :=
                               file.path(
                                 legacy_probe_dir,
                                 sprintf(
                                   "report_%03d_%s_slot_%d.bin",
                                   report_number,
                                   format(publication_date, "%Y%m%d"),
                                   attachment_slot
                                 )
                               )]


legacy_probe_results <- vector("list", nrow(legacy_attachment_candidates))

legacy_discovered_workbooks <- list()

if (nrow(legacy_attachment_candidates) != 120L) {
  
  stop(
    "Expected 120 historical attachment probes but created ",
    nrow(legacy_attachment_candidates),
    ".",
    call. = FALSE
  )
}


legacy_probe_results <- vector(
  "list",
  nrow(legacy_attachment_candidates)
)


legacy_discovered_workbooks <- list()


for (i in seq_len(nrow(legacy_attachment_candidates))) {
  
  candidate <- legacy_attachment_candidates[i]
  
  
  message(
    "Probing historical attachment [",
    i,
    "/",
    nrow(legacy_attachment_candidates),
    "]: report ",
    candidate$report_number,
    ", slot ",
    candidate$attachment_slot
  )
  
  
  result <- download_asset(
    candidate$asset_url,
    candidate$probe_file,
    overwrite = overwrite_raw
  )
  
  
  available <- result$status %in%
    c(
      "downloaded",
      "existing"
    )
  
  
  detected_file_type <- if (available) {
    
    detect_downloaded_file_type(
      candidate$probe_file
    )
    
  } else {
    
    "unavailable"
  }
  
  
  validated_excel <- if (available) {
    
    validate_excel_workbook(
      candidate$probe_file
    )
    
  } else {
    
    FALSE
  }
  
  
  classified_asset_type <- if (validated_excel) {
    
    classify_historical_workbook(
      candidate$probe_file
    )
    
  } else {
    
    NA_character_
  }
  
  
  final_file <- NA_character_
  promoted_to_manifest <- FALSE
  
  
  if (
    validated_excel &&
    !is.na(classified_asset_type)
  ) {
    
    asset_label <- paste(
      "Historical",
      gsub(
        "_",
        " ",
        classified_asset_type
      ),
      paste0(
        "Report ",
        candidate$report_number
      ),
      paste0(
        "slot ",
        candidate$attachment_slot
      )
    )
    
    
    final_file <- file.path(
      asset_target_directory(
        classified_asset_type
      ),
      asset_filename(
        report_number =
          candidate$report_number,
        publication_date =
          candidate$publication_date,
        asset_type =
          classified_asset_type,
        asset_label =
          asset_label,
        asset_url =
          candidate$asset_url
      )
    )
    
    
    if (identical(detected_file_type, "xls")) {
      
      final_file <- sub(
        "\\.xlsx$",
        ".xls",
        final_file,
        ignore.case = TRUE
      )
    }
    
    
    if (!file.exists(final_file)) {
      
      copied <- file.copy(
        candidate$probe_file,
        final_file,
        overwrite = FALSE
      )
      
      
      if (!isTRUE(copied)) {
        
        stop(
          "Could not promote validated historical workbook to: ",
          final_file,
          call. = FALSE
        )
      }
    }
    
    
    legacy_discovered_workbooks[[
      length(legacy_discovered_workbooks) + 1L
    ]] <- data.table::data.table(
      
      report_number =
        candidate$report_number,
      
      publication_date =
        candidate$publication_date,
      
      report_page_url =
        candidate$report_page_url,
      
      asset_type =
        classified_asset_type,
      
      asset_label =
        asset_label,
      
      asset_url =
        candidate$asset_url,
      
      discovery_source =
        "legacy_asset_slot_probe",
      
      attachment_slot =
        candidate$attachment_slot,
      
      detected_file_type =
        detected_file_type,
      
      local_file =
        final_file
    )
    
    
    promoted_to_manifest <- TRUE
  }
  
  
  legacy_probe_results[[i]] <- data.table::data.table(
    
    report_number =
      candidate$report_number,
    
    publication_date =
      candidate$publication_date,
    
    asset_record_stem =
      candidate$asset_record_stem,
    
    attachment_slot =
      candidate$attachment_slot,
    
    asset_url =
      candidate$asset_url,
    
    probe_file =
      candidate$probe_file,
    
    download_status =
      result$status,
    
    http_status =
      result$http_status,
    
    bytes =
      result$bytes,
    
    detected_file_type =
      detected_file_type,
    
    validated_excel =
      validated_excel,
    
    classified_asset_type =
      classified_asset_type,
    
    promoted_to_manifest =
      promoted_to_manifest,
    
    final_file =
      final_file,
    
    sha256 =
      if (
        available &&
        file.exists(candidate$probe_file)
      ) {
        sha256_file(candidate$probe_file)
      } else {
        NA_character_
      },
    
    error =
      result$error
  )
  
  
  Sys.sleep(
    request_pause_seconds
  )
}

if (nrow(legacy_attachment_candidates) != 120L) {
  
  stop(
    "Expected 120 historical attachment probes but created ",
    nrow(legacy_attachment_candidates),
    ".",
    call. = FALSE
  )
}

if (nrow(legacy_attachment_candidates) > 0L) {
  for (i in seq_len(nrow(legacy_attachment_candidates))) {
    candidate <- legacy_attachment_candidates[i]
    
    
    message(
      "Probing historical attachment [",
      i,
      "/",
      nrow(legacy_attachment_candidates),
      "]: report ",
      candidate$report_number,
      ", slot ",
      candidate$attachment_slot
    )
    
    
    result <- download_asset(candidate$asset_url, candidate$probe_file, overwrite = overwrite_raw)
    
    
    detected_file_type <- if (result$status %in% c("downloaded", "existing")) {
      detect_downloaded_file_type(candidate$probe_file)
    } else {
      "unavailable"
    }
    
    
    validated_excel <- if (result$status %in% c("downloaded", "existing")) {
      validate_excel_workbook(candidate$probe_file)
    } else {
      FALSE
    }
    
    
    classified_asset_type <- if (validated_excel) {
      classify_historical_workbook(candidate$probe_file)
    } else {
      NA_character_
    }
    
    
    final_file <- NA_character_
    promoted_to_manifest <- FALSE
    
    
    if (validated_excel &&
        !is.na(classified_asset_type)) {
      asset_label <- paste(
        "Historical",
        gsub("_", " ", classified_asset_type),
        paste0("Report ", candidate$report_number),
        paste0("slot ", candidate$attachment_slot)
      )
      
      
      final_file <- file.path(
        asset_target_directory(classified_asset_type),
        asset_filename(
          report_number =
            candidate$report_number,
          publication_date =
            candidate$publication_date,
          asset_type =
            classified_asset_type,
          asset_label =
            asset_label,
          asset_url =
            candidate$asset_url
        )
      )
      
      
      if (identical(detected_file_type, "xls")) {
        final_file <- sub("\\.xlsx$", ".xls", final_file, ignore.case = TRUE)
      }
      
      
      if (!file.exists(final_file)) {
        copied <- file.copy(candidate$probe_file, final_file, overwrite = FALSE)
        
        
        if (!isTRUE(copied)) {
          stop("Could not promote validated historical workbook to: ",
               final_file,
               call. = FALSE)
        }
      }
      
      
      legacy_discovered_workbooks[[length(legacy_discovered_workbooks) + 1L]] <- data.table::data.table(
        report_number =
          candidate$report_number,
        
        publication_date =
          candidate$publication_date,
        
        report_page_url =
          candidate$report_page_url,
        
        asset_type =
          classified_asset_type,
        
        asset_label =
          asset_label,
        
        asset_url =
          candidate$asset_url,
        
        discovery_source =
          "legacy_asset_slot_probe",
        
        attachment_slot =
          candidate$attachment_slot,
        
        detected_file_type =
          detected_file_type,
        
        local_file =
          final_file
      )
      
      
      promoted_to_manifest <- TRUE
    }
    
    
    legacy_probe_results[[i]] <- data.table::data.table(
      report_number =
        candidate$report_number,
      
      publication_date =
        candidate$publication_date,
      
      asset_record_stem =
        candidate$asset_record_stem,
      
      attachment_slot =
        candidate$attachment_slot,
      
      asset_url =
        candidate$asset_url,
      
      probe_file =
        candidate$probe_file,
      
      download_status =
        result$status,
      
      http_status =
        result$http_status,
      
      bytes =
        result$bytes,
      
      detected_file_type =
        detected_file_type,
      
      validated_excel =
        validated_excel,
      
      classified_asset_type =
        classified_asset_type,
      
      promoted_to_manifest =
        promoted_to_manifest,
      
      final_file =
        final_file,
      
      sha256 =
        if (result$status %in% c("downloaded", "existing") &&
            file.exists(candidate$probe_file)) {
          sha256_file(candidate$probe_file)
        } else {
          NA_character_
        },
      
      error =
        result$error
    )
    
    
    Sys.sleep(request_pause_seconds)
  }
}


legacy_attachment_audit <- if (length(legacy_probe_results) > 0L) {
  data.table::rbindlist(legacy_probe_results,
                        use.names = TRUE,
                        fill = TRUE)
  
} else {
  data.table::data.table(
    report_number = integer(),
    publication_date = as.Date(character()),
    asset_record_stem = character(),
    attachment_slot = integer(),
    asset_url = character(),
    probe_file = character(),
    download_status = character(),
    http_status = integer(),
    bytes = numeric(),
    detected_file_type = character(),
    validated_excel = logical(),
    classified_asset_type = character(),
    promoted_to_manifest = logical(),
    final_file = character(),
    sha256 = character(),
    error = character()
  )
}

legacy_discovered_workbooks <- data.table::rbindlist(legacy_discovered_workbooks,
                                                     use.names = TRUE,
                                                     fill = TRUE)

report_assets <- list()
report_rows <- list()

for (i in seq_len(nrow(report_pages))) {
  page <- report_pages[i]
  Sys.sleep(request_pause_seconds)
  result <- fetch_and_log(page$report_page_url, paste0("report_page_", i))
  if (!isTRUE(result$success))
    next
  
  document <- xml2::read_html(result$content)
  title <- normalise_space(paste(rvest::html_text2(rvest::html_elements(document, "h1")), collapse = " "))
  if (!nzchar(title))
    title <- page$report_link_text
  body_text <- normalise_space(rvest::html_text2(rvest::html_element(document, "body")))
  
  report_number <- extract_report_number(paste(title, body_text))
  month_year <- extract_month_year(paste(title, body_text))
  publication_date <- month_year_to_date(month_year)
  links <- extract_links(result$content, page$report_page_url)
  
  assets <- links[grepl(
    "xlsx|xls|excel|pdf|docx|word|search/asset",
    paste(link_text, href),
    ignore.case = TRUE
  )]
  
  if (nrow(assets)) {
    assets[, `:=`(
      report_number = report_number,
      publication_date = publication_date,
      report_page_url = page$report_page_url,
      asset_type = mapply(classify_asset, link_text, href, USE.NAMES = FALSE),
      asset_label = link_text,
      asset_url = href,
      discovery_source = page$discovery_source
    )]
    report_assets[[length(report_assets) + 1L]] <- assets[, .(
      report_number,
      publication_date,
      report_page_url,
      asset_type,
      asset_label,
      asset_url,
      discovery_source
    )]
  }
  
  report_rows[[length(report_rows) + 1L]] <- data.table::data.table(
    report_number = report_number,
    publication_date = publication_date,
    publication_month = if (!is.na(publication_date))
      as.integer(format(publication_date, "%m"))
    else
      NA_integer_,
    publication_year = if (!is.na(publication_date))
      as.integer(format(publication_date, "%Y"))
    else
      NA_integer_,
    forecast_stage = publication_stage(publication_date),
    report_title = title,
    report_page_url = page$report_page_url,
    discovery_source = page$discovery_source,
    digital_page_retrieved = TRUE
  )
}

assets <- unique(
  data.table::rbindlist(
    c(
      report_assets,
      list(
        archive_direct_assets,
        verified_seed_assets,
        legacy_discovered_workbooks
      )
    ),
    use.names = TRUE,
    fill = TRUE
  ),
  by = c("asset_url", "asset_type")
)

reports <- unique(
  data.table::rbindlist(c(report_rows, list(assets[, .(
    report_number,
    publication_date,
    publication_month = ifelse(!is.na(publication_date), as.integer(format(
      publication_date, "%m"
    )), NA_integer_),
    publication_year = ifelse(!is.na(publication_date), as.integer(format(
      publication_date, "%Y"
    )), NA_integer_),
    forecast_stage = vapply(publication_date, publication_stage, character(1)),
    report_title = asset_label,
    report_page_url,
    discovery_source,
    digital_page_retrieved = FALSE
  )])), use.names = TRUE, fill = TRUE),
  by = c("report_number", "publication_date", "report_page_url")
)

# Prefer the most complete page-derived title/metadata when duplicates exist.
data.table::setorder(reports,
                     report_number,
                     publication_date,
                     -digital_page_retrieved)
reports <- reports[, .SD[1L], by = .(report_number, publication_date, report_page_url)]

# ============================================================
# Download and checksum every discovered relevant asset
# ============================================================

if (nrow(assets) == 0L) {
  stop("No report assets were discovered from the official ABARES pages.",
       call. = FALSE)
}

assets[, `:=`(
  publication_month = ifelse(!is.na(publication_date), as.integer(format(
    publication_date, "%m"
  )), NA_integer_),
  publication_year = ifelse(!is.na(publication_date), as.integer(format(
    publication_date, "%Y"
  )), NA_integer_),
  forecast_stage = vapply(publication_date, publication_stage, character(1))
)]

if (!"local_file" %in% names(assets)) {
  assets[, local_file :=
           NA_character_]
}


assets[is.na(local_file) |
         !nzchar(local_file), local_file :=
         vapply(.I, function(i) {
           directory <- asset_target_directory(asset_type[i])
           
           
           file.path(
             directory,
             asset_filename(
               report_number[i],
               publication_date[i],
               asset_type[i],
               asset_label[i],
               asset_url[i]
             )
           )
         }, character(1))]

acquisition_results <- vector("list", nrow(assets))

for (i in seq_len(nrow(assets))) {
  message("Acquiring [", i, "/", nrow(assets), "]: ", assets$asset_label[i])
  result <- download_asset(assets$asset_url[i], assets$local_file[i], overwrite = overwrite_raw)
  acquisition_results[[i]] <- data.table::data.table(
    asset_url = assets$asset_url[i],
    local_file = assets$local_file[i],
    download_status = result$status,
    http_status = result$http_status,
    bytes = result$bytes,
    sha256 = if (result$status %in% c("downloaded", "existing"))
      sha256_file(assets$local_file[i])
    else
      NA_character_,
    download_timestamp_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
    error = result$error
  )
  Sys.sleep(request_pause_seconds)
}

acquisition_results <- data.table::rbindlist(acquisition_results, use.names = TRUE, fill = TRUE)
assets <- acquisition_results[assets, on = c("asset_url", "local_file")]

# ============================================================
# Inventory workbook structure without interpreting values
# ============================================================

workbook_assets <- assets[asset_type %in% c("crop_data_workbook",
                                            "state_data_workbook",
                                            "other_workbook") &
                            download_status %in% c("downloaded", "existing")]

workbook_inventory <- data.table::rbindlist(lapply(seq_len(nrow(workbook_assets)), function(i) {
  inventory_workbook(
    path = workbook_assets$local_file[i],
    report_number = workbook_assets$report_number[i],
    publication_date = workbook_assets$publication_date[i],
    asset_type = workbook_assets$asset_type[i],
    asset_url = workbook_assets$asset_url[i]
  )
}),
use.names = TRUE,
fill = TRUE)

# ============================================================
# Validation and preserved outputs
# ============================================================

if (anyDuplicated(assets$asset_url) > 0L) {
  stop("Asset manifest contains duplicated URLs after deduplication.",
       call. = FALSE)
}

assets[, asset_available := download_status %in% c("downloaded", "existing")]
assets[, checksum_available := !is.na(sha256) & nzchar(sha256)]

report_summary <- assets[, .(
  assets_discovered = .N,
  assets_available = sum(asset_available),
  report_pdfs = sum(asset_type == "report_pdf"),
  crop_workbooks = sum(asset_type == "crop_data_workbook"),
  state_workbooks = sum(asset_type == "state_data_workbook"),
  other_workbooks = sum(asset_type == "other_workbook"),
  failed_assets = sum(!asset_available)
), by = .(report_number,
          publication_date,
          forecast_stage,
          report_page_url)]

data.table::setorder(reports, -publication_date, -report_number)
data.table::setorder(assets, -publication_date, -report_number, asset_type)
data.table::setorder(report_summary, -publication_date, -report_number)

data.table::fwrite(reports, report_manifest_file)
data.table::fwrite(assets, manifest_file)
data.table::fwrite(workbook_inventory, workbook_inventory_file)
discovery_log_table <- data.table::rbindlist(discovery_log, use.names = TRUE, fill = TRUE)
data.table::fwrite(discovery_log_table, discovery_log_file)
data.table::fwrite(legacy_attachment_audit, legacy_probe_audit_file)

discovered_workbook_count <- assets[asset_type %in% c("crop_data_workbook",
                                                      "state_data_workbook",
                                                      "other_workbook"), .N]

saveRDS(
  list(
    acquisition_version = "v1",
    access_date = analysis_access_date,
    current_series_url = current_series_url,
    previous_reports_url = previous_reports_url,
    configuration = list(
      overwrite_raw = overwrite_raw,
      minimum_download_bytes = minimum_download_bytes,
      request_pause_seconds = request_pause_seconds,
      request_timeout_seconds = request_timeout_seconds,
      maximum_report_pages = maximum_report_pages
    ),
    verified_seed_assets = verified_seed_assets,
    report_manifest = reports,
    asset_manifest = assets,
    workbook_inventory = workbook_inventory,
    discovery_log = discovery_log_table,
    legacy_attachment_audit = legacy_attachment_audit,
    report_summary = report_summary,
    scientific_rule = paste(
      "Every publication vintage is preserved independently.",
      "Later estimates never overwrite earlier ABARES forecasts."
    )
  ),
  provenance_file,
  compress = "xz"
)

message("\n========================================")
message("ABARES CROP REPORT VINTAGES ACQUIRED")
message("========================================\n")

message("Discovery pages:")
print(data.table::rbindlist(discovery_log)[, .(url, http_status, success, snapshot_file)])

message("\nReport-level summary:")
print(report_summary)

message("\nAcquisition totals:")
print(assets[, .(
  reports_with_assets = uniqueN(paste(
    report_number, publication_date, report_page_url
  )),
  assets_discovered = .N,
  assets_available = sum(asset_available),
  workbooks_discovered = discovered_workbook_count,
  workbooks_available = sum(
    asset_available &
      asset_type %in% c(
        "crop_data_workbook",
        "state_data_workbook",
        "other_workbook"
      )
  ),
  failed_assets = sum(!asset_available)
)])

message("\nWorkbook inventory:")
if (nrow(workbook_inventory)) {
  print(workbook_inventory[, .(
    report_number,
    publication_date,
    asset_type,
    sheet_name,
    rows_sampled,
    columns_sampled,
    inventory_status
  )])
} else {
  message("No readable public workbooks were discovered in this run.")
}

message("\nOutputs written to:")
message("  ", report_manifest_file)
message("  ", manifest_file)
message("  ", workbook_inventory_file)
message("  ", discovery_log_file)
message(" ", legacy_probe_audit_file)
message("  ", provenance_file)

message("\nNext step:")
message(
  "Inspect the workbook inventory, then build 02_parse_abares_forecast_vintages.R ",
  "to map commodity, state, crop year, area, yield and production while preserving ",
  "the publication-vintage dimension."
)
