# ============================================================
# 02_parse_abares_forecast_vintages.R
#
# Parse ABARES Australian Crop Report state workbooks into an
# immutable publication-vintage ledger.
#
# Scientific role:
#   * identify state workbooks from workbook structure rather
#     than relying solely on acquisition-time labels;
#   * preserve every publication vintage independently;
#   * retain area and production values for all visible crop years;
#   * derive yield as production_kt / area_thousand_ha;
#   * create a benchmark ledger containing only values marked "f";
#   * retain source workbook, sheet, row and column provenance.
#
# Initial commodity scope:
#   wheat, barley and canola
#
# Geographic scope:
#   Australia, NSW, QLD, SA, TAS, VIC and WA
#
# No forecast values are revised or overwritten.
# ============================================================

# ============================================================
# Configuration
# ============================================================

asset_manifest_file <- file.path(
  "tables",
  "agricultural_forecasting",
  "abares_crop_report_asset_manifest_v1.csv"
)

report_manifest_file <- file.path(
  "tables",
  "agricultural_forecasting",
  "abares_crop_report_manifest_v1.csv"
)

output_dir <- file.path(
  "data-derived",
  "agricultural_forecasting"
)

table_output_dir <- file.path(
  "tables",
  "agricultural_forecasting"
)

snapshot_output_file <- file.path(
  output_dir,
  "abares_crop_state_vintage_snapshots_v1.parquet"
)

forecast_output_file <- file.path(
  output_dir,
  "abares_crop_forecast_vintages_v1.parquet"
)

wide_output_file <- file.path(
  output_dir,
  "abares_crop_forecast_vintages_wide_v1.parquet"
)

provenance_output_file <- file.path(
  output_dir,
  "abares_crop_forecast_vintage_parser_v1.rds"
)

validation_output_file <- file.path(
  table_output_dir,
  "abares_crop_forecast_parser_validation_v1.csv"
)

workbook_role_output_file <- file.path(
  table_output_dir,
  "abares_crop_workbook_role_audit_v1.csv"
)

sheet_audit_output_file <- file.path(
  table_output_dir,
  "abares_crop_state_sheet_audit_v1.csv"
)

snapshot_csv_output_file <- file.path(
  table_output_dir,
  "abares_crop_state_vintage_snapshots_v1.csv"
)

forecast_csv_output_file <- file.path(
  table_output_dir,
  "abares_crop_forecast_vintages_v1.csv"
)

forecast_wide_csv_output_file <- file.path(
  table_output_dir,
  "abares_crop_forecast_vintages_wide_v1.csv"
)

target_commodities <- c(
  "wheat",
  "barley",
  "canola"
)

state_sheet_aliases <- list(
  AUS = c("australia"),
  NSW = c("new south wales", "newsouthwales"),
  QLD = c("queensland"),
  SA = c("south australia", "southaustralia"),
  TAS = c("tasmania"),
  VIC = c("victoria"),
  WA = c("western australia", "westernaustralia")
)

required_state_codes <- c(
  "AUS",
  "NSW",
  "QLD",
  "SA",
  "TAS",
  "VIC",
  "WA"
)

# ABARES state sheets store area in thousand hectares and
# production in kilotonnes. Their ratio is tonnes per hectare.
area_unit <- "'000 ha"
production_unit <- "kt"
yield_unit <- "t/ha"

# Numerical tolerance for checking production ~= area * yield.
identity_tolerance <- 1e-8

# ============================================================
# Packages and directories
# ============================================================

required_packages <- c(
  "data.table",
  "readxl",
  "arrow"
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
    "Required packages are not installed: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

library(data.table)

if (!file.exists(asset_manifest_file)) {
  stop(
    "ABARES asset manifest not found: ",
    asset_manifest_file,
    call. = FALSE
  )
}

if (!file.exists(report_manifest_file)) {
  stop(
    "ABARES report manifest not found: ",
    report_manifest_file,
    call. = FALSE
  )
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_output_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# Helpers
# ============================================================

normalise_text <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("[\u2013\u2014]", "-", x, perl = TRUE)
  x <- gsub("[[:space:]]+", " ", x)
  trimws(x)
}

normalise_sheet_key <- function(x) {
  x <- tolower(normalise_text(x))
  gsub("[^a-z]", "", x)
}

sheet_to_state_code <- function(sheet_name) {
  key <- normalise_sheet_key(sheet_name)
  
  for (state_code in names(state_sheet_aliases)) {
    aliases <- gsub(
      "[^a-z]",
      "",
      tolower(state_sheet_aliases[[state_code]])
    )
    
    if (key %in% aliases) {
      return(state_code)
    }
  }
  
  NA_character_
}

state_code_to_name <- function(state_code) {
  data.table::fcase(
    state_code == "AUS", "Australia",
    state_code == "NSW", "New South Wales",
    state_code == "QLD", "Queensland",
    state_code == "SA", "South Australia",
    state_code == "TAS", "Tasmania",
    state_code == "VIC", "Victoria",
    state_code == "WA", "Western Australia",
    default = NA_character_
  )
}

safe_numeric <- function(x) {
  x <- normalise_text(x)
  x[x %in% c("", "-", "--", "na", "n/a", "..", "...")] <- NA_character_
  x <- gsub(",", "", x, fixed = TRUE)
  suppressWarnings(as.numeric(x))
}

parse_crop_year_label <- function(x) {
  raw <- normalise_text(x)
  raw <- gsub("[\u2013\u2014]", "-", raw, perl = TRUE)
  raw <- gsub("[[:space:]]+", " ", raw)
  
  matched <- regmatches(
    raw,
    regexpr(
      "(19|20)[0-9]{2}-[0-9]{2}",
      raw,
      perl = TRUE
    )
  )
  
  if (length(matched) == 0L || !nzchar(matched)) {
    return(list(
      crop_year = NA_character_,
      crop_year_start = NA_integer_,
      crop_year_end = NA_integer_,
      status_code = NA_character_,
      is_forecast = FALSE,
      is_estimate = FALSE
    ))
  }
  
  start_year <- as.integer(substr(matched, 1L, 4L))
  end_two <- as.integer(substr(matched, 6L, 7L))
  century <- (start_year %/% 100L) * 100L
  end_year <- century + end_two
  
  if (end_year < start_year) {
    end_year <- end_year + 100L
  }
  
  suffix <- trimws(sub(
    paste0("^.*", gsub("-", "[-]", matched), "[[:space:]]*"),
    "",
    tolower(raw),
    perl = TRUE
  ))
  
  status_code <- if (grepl("(^|[[:space:]])f($|[[:space:]])", paste(" ", suffix, " "))) {
    "f"
  } else if (grepl("(^|[[:space:]])s($|[[:space:]])", paste(" ", suffix, " "))) {
    "s"
  } else {
    NA_character_
  }
  
  list(
    crop_year = sprintf("%04d-%02d", start_year, end_year %% 100L),
    crop_year_start = start_year,
    crop_year_end = end_year,
    status_code = status_code,
    is_forecast = identical(status_code, "f"),
    is_estimate = identical(status_code, "s")
  )
}

identify_state_sheets <- function(path) {
  sheets <- readxl::excel_sheets(path)
  
  result <- data.table::data.table(
    source_sheet = sheets,
    state_code = vapply(
      sheets,
      sheet_to_state_code,
      character(1)
    )
  )
  
  result[!is.na(state_code)]
}

is_state_workbook <- function(path) {
  sheets <- tryCatch(
    identify_state_sheets(path),
    error = function(e) data.table::data.table()
  )
  
  if (nrow(sheets) == 0L) {
    return(FALSE)
  }
  
  all(required_state_codes %in% sheets$state_code)
}

read_sheet_raw <- function(path, sheet) {
  raw <- readxl::read_excel(
    path,
    sheet = sheet,
    col_names = FALSE,
    .name_repair = "minimal"
  )
  
  raw <- data.table::as.data.table(raw)
  data.table::setnames(raw, paste0("V", seq_len(ncol(raw))))
  
  raw[, source_row := .I]
  data.table::setcolorder(raw, c("source_row", setdiff(names(raw), "source_row")))
  raw
}

find_crop_year_row <- function(raw) {
  value_columns <- setdiff(names(raw), "source_row")
  
  scores <- vapply(
    raw[, ..value_columns],
    function(x) sum(
      grepl(
        "(19|20)[0-9]{2}[\u2013\u2014-][0-9]{2}",
        normalise_text(x),
        perl = TRUE
      ),
      na.rm = TRUE
    ),
    integer(1)
  )
  
  # The score above is column-wise. Calculate row-wise instead.
  row_scores <- vapply(
    seq_len(nrow(raw)),
    function(i) {
      sum(
        grepl(
          "(19|20)[0-9]{2}[\u2013\u2014-][0-9]{2}",
          normalise_text(unlist(raw[i, ..value_columns], use.names = FALSE)),
          perl = TRUE
        )
      )
    },
    integer(1)
  )
  
  if (length(row_scores) == 0L || max(row_scores) < 2L) {
    return(NA_integer_)
  }
  
  which.max(row_scores)
}

identify_measure_rows <- function(raw) {
  
  if (!all(c("V1", "V2") %in% names(raw))) {
    
    return(
      data.table::data.table()
    )
  }
  
  
  labels <- normalise_text(
    raw$V1
  )
  
  
  units <- normalise_text(
    raw$V2
  )
  
  
  label_lower <- tolower(
    labels
  )
  
  
  # Identify only the explicit target-commodity heading rows.
  
  commodity_rows <- data.table::data.table(
    
    commodity_row =
      raw$source_row,
    
    commodity =
      label_lower
    
  )[
    commodity %in%
      target_commodities
  ]
  
  
  if (nrow(commodity_rows) == 0L) {
    
    return(
      data.table::data.table()
    )
  }
  
  
  # In the ABARES state workbooks, each target commodity has
  # exactly two measure rows immediately beneath its heading:
  #
  # commodity heading
  # area
  # production
  
  expected_measure_rows <- data.table::rbindlist(
    list(
      
      commodity_rows[
        ,
        .(
          commodity,
          measure =
            "area",
          source_row =
            commodity_row +
            1L
        )
      ],
      
      commodity_rows[
        ,
        .(
          commodity,
          measure =
            "production",
          source_row =
            commodity_row +
            2L
        )
      ]
    ),
    use.names =
      TRUE,
    fill =
      TRUE
  )
  
  
  data.table::setorder(
    expected_measure_rows,
    source_row
  )
  
  
  # Attach the labels and units found at those exact rows.
  
  result <- data.table::data.table(
    
    source_row =
      raw$source_row,
    
    observed_label =
      label_lower,
    
    source_unit =
      units
    
  )[
    expected_measure_rows,
    on =
      "source_row",
    nomatch =
      0L
  ]
  
  
  # Validate the structural assumption instead of silently
  # accepting a shifted or malformed workbook layout.
  
  invalid_rows <- result[
    (
      measure ==
        "area" &
        observed_label !=
        "area"
    ) |
      (
        measure ==
          "production" &
          observed_label !=
          "production"
      )
  ]
  
  
  if (nrow(invalid_rows) > 0L) {
    
    stop(
      "Expected Area and Production rows were not found ",
      "immediately beneath one or more target commodity headings. ",
      "Problem rows: ",
      paste(
        paste0(
          invalid_rows$commodity,
          "/",
          invalid_rows$measure,
          " at row ",
          invalid_rows$source_row,
          " [observed label: ",
          invalid_rows$observed_label,
          "]"
        ),
        collapse =
          "; "
      ),
      call. = FALSE
    )
  }
  
  
  result[
    ,
    .(
      source_row =
        as.integer(
          source_row
        ),
      
      commodity =
        as.character(
          commodity
        ),
      
      measure =
        as.character(
          measure
        ),
      
      source_unit =
        as.character(
          source_unit
        )
    )
  ]
}

parse_state_sheet <- function(
    path,
    sheet,
    report_number,
    publication_date,
    forecast_stage,
    asset_url) {
  
  raw <- read_sheet_raw(path, sheet)
  state_code <- sheet_to_state_code(sheet)
  state_name <- state_code_to_name(state_code)
  crop_year_row <- find_crop_year_row(raw)
  
  if (is.na(crop_year_row)) {
    return(list(
      data = data.table::data.table(),
      audit = data.table::data.table(
        report_number = report_number,
        publication_date = publication_date,
        forecast_stage = forecast_stage,
        state_code = state_code,
        state_name = state_name,
        source_sheet = sheet,
        source_workbook = path,
        asset_url = asset_url,
        crop_year_row = NA_integer_,
        valid_year_columns = 0L,
        parsed_rows = 0L,
        audit_status = "crop_year_row_not_found"
      )
    ))
  }
  
  value_columns <- grep("^V[0-9]+$", names(raw), value = TRUE)
  value_columns <- setdiff(value_columns, c("V1", "V2"))
  
  crop_year_cells <- normalise_text(
    unlist(raw[crop_year_row, ..value_columns], use.names = FALSE)
  )
  
  year_metadata <- lapply(crop_year_cells, parse_crop_year_label)
  
  year_table <- data.table::rbindlist(
    lapply(
      seq_along(year_metadata),
      function(i) {
        item <- year_metadata[[i]]
        data.table::data.table(
          source_column = value_columns[i],
          source_column_number = as.integer(sub("^V", "", value_columns[i])),
          crop_year_label_raw = crop_year_cells[i],
          crop_year = item$crop_year,
          crop_year_start = item$crop_year_start,
          crop_year_end = item$crop_year_end,
          status_code = item$status_code,
          is_forecast = item$is_forecast,
          is_estimate = item$is_estimate
        )
      }
    ),
    use.names = TRUE,
    fill = TRUE
  )
  
  year_table <- year_table[!is.na(crop_year)]
  measures <- identify_measure_rows(raw)
  
  expected_measure_pairs <- data.table::CJ(
    commodity =
      target_commodities,
    
    measure =
      c(
        "area",
        "production"
      ),
    
    unique =
      TRUE
  )
  
  
  observed_measure_pairs <- unique(
    measures[
      ,
      .(
        commodity,
        measure
      )
    ]
  )
  
  
  missing_measure_pairs <- expected_measure_pairs[
    !observed_measure_pairs,
    on =
      c(
        "commodity",
        "measure"
      )
  ]
  
  
  duplicated_measure_pairs <- measures[
    ,
    .N,
    by = .(
      commodity,
      measure
    )
  ][
    N !=
      1L
  ]
  
  
  if (
    nrow(
      missing_measure_pairs
    ) >
    0L ||
    nrow(
      duplicated_measure_pairs
    ) >
    0L
  ) {
    
    stop(
      "Target commodity-measure structure is incomplete or duplicated in ",
      "report ",
      report_number,
      ", sheet ",
      sheet,
      ".",
      call. = FALSE
    )
  }
  
  if (nrow(year_table) == 0L || nrow(measures) == 0L) {
    return(list(
      data = data.table::data.table(),
      audit = data.table::data.table(
        report_number = report_number,
        publication_date = publication_date,
        forecast_stage = forecast_stage,
        state_code = state_code,
        state_name = state_name,
        source_sheet = sheet,
        source_workbook = path,
        asset_url = asset_url,
        crop_year_row = crop_year_row,
        valid_year_columns = nrow(year_table),
        parsed_rows = 0L,
        audit_status = "no_parseable_measure_rows"
      )
    ))
  }
  
  parsed_parts <- vector("list", nrow(measures))
  
  for (i in seq_len(nrow(measures))) {
    row_number <- measures$source_row[i]
    row_values <- normalise_text(
      unlist(raw[row_number, year_table$source_column, with = FALSE], use.names = FALSE)
    )
    
    parsed_parts[[i]] <- data.table::copy(year_table)[
      , `:=`(
        report_number = as.integer(report_number),
        publication_date = as.Date(publication_date),
        forecast_stage = as.character(forecast_stage),
        state_code = state_code,
        state_name = state_name,
        commodity = measures$commodity[i],
        measure = measures$measure[i],
        source_unit = measures$source_unit[i],
        value = safe_numeric(row_values),
        source_workbook = path,
        source_sheet = sheet,
        source_row = as.integer(row_number),
        asset_url = asset_url
      )
    ]
  }
  
  parsed <- data.table::rbindlist(parsed_parts, use.names = TRUE, fill = TRUE)
  
  parsed <- parsed[!is.na(value)]
  
  parsed[, canonical_unit := data.table::fcase(
    measure == "area", area_unit,
    measure == "production", production_unit,
    default = source_unit
  )]
  
  parsed[, unit_matches_expected := data.table::fcase(
    measure == "area", grepl("000.*ha|ha", source_unit, ignore.case = TRUE),
    measure == "production", grepl("kt|ton", source_unit, ignore.case = TRUE),
    default = FALSE
  )]
  
  list(
    data = parsed,
    audit = data.table::data.table(
      report_number = report_number,
      publication_date = publication_date,
      forecast_stage = forecast_stage,
      state_code = state_code,
      state_name = state_name,
      source_sheet = sheet,
      source_workbook = path,
      asset_url = asset_url,
      crop_year_row = crop_year_row,
      valid_year_columns = nrow(year_table),
      parsed_rows = nrow(parsed),
      audit_status = if (nrow(parsed) > 0L) "ok" else "no_numeric_values"
    )
  )
}

# ============================================================
# Read acquisition manifests
# ============================================================

assets <- data.table::fread(asset_manifest_file)
reports <- data.table::fread(report_manifest_file)

assets[, publication_date := as.Date(publication_date)]
reports[, publication_date := as.Date(publication_date)]

required_asset_columns <- c(
  "report_number",
  "publication_date",
  "asset_url",
  "local_file",
  "download_status"
)

missing_asset_columns <- setdiff(required_asset_columns, names(assets))

if (length(missing_asset_columns) > 0L) {
  stop(
    "Asset manifest is missing required columns: ",
    paste(missing_asset_columns, collapse = ", "),
    call. = FALSE
  )
}

required_report_columns <- c(
  "report_number",
  "publication_date",
  "forecast_stage"
)

missing_report_columns <- setdiff(required_report_columns, names(reports))

if (length(missing_report_columns) > 0L) {
  stop(
    "Report manifest is missing required columns: ",
    paste(missing_report_columns, collapse = ", "),
    call. = FALSE
  )
}

available_assets <- assets[
  download_status %in% c("downloaded", "existing") &
    !is.na(local_file) &
    nzchar(local_file) &
    file.exists(local_file)
]

if (nrow(available_assets) == 0L) {
  stop("No acquired ABARES assets are available for parsing.", call. = FALSE)
}

# ============================================================
# Identify state workbooks structurally
# ============================================================

workbook_candidates <- available_assets[
  grepl("workbook", asset_type, ignore.case = TRUE) |
    grepl("\\.xlsx$|\\.xls$", local_file, ignore.case = TRUE)
]

workbook_role_audit <- data.table::rbindlist(
  lapply(
    seq_len(nrow(workbook_candidates)),
    function(i) {
      item <- workbook_candidates[i]
      
      sheets <- tryCatch(
        readxl::excel_sheets(item$local_file),
        error = function(e) character(0)
      )
      
      state_sheet_table <- if (length(sheets) > 0L) {
        data.table::data.table(
          sheet_name = sheets,
          state_code = vapply(sheets, sheet_to_state_code, character(1))
        )
      } else {
        data.table::data.table()
      }
      
      detected_state_codes <- if (nrow(state_sheet_table) > 0L) {
        sort(unique(na.omit(state_sheet_table$state_code)))
      } else {
        character(0)
      }
      
      data.table::data.table(
        report_number = item$report_number,
        publication_date = item$publication_date,
        acquisition_asset_type = item$asset_type,
        asset_url = item$asset_url,
        local_file = item$local_file,
        sheets = length(sheets),
        sheet_names = paste(sheets, collapse = " | "),
        detected_state_codes = paste(detected_state_codes, collapse = " | "),
        detected_state_count = length(detected_state_codes),
        is_state_workbook = all(required_state_codes %in% detected_state_codes),
        role_status = if (length(sheets) == 0L) "unreadable" else "ok"
      )
    }
  ),
  use.names = TRUE,
  fill = TRUE
)

state_workbooks <- workbook_role_audit[
  is_state_workbook == TRUE,
  .(
    report_number,
    publication_date,
    asset_url,
    local_file
  )
]

state_workbooks <- reports[
  state_workbooks,
  on = c("report_number", "publication_date")
]

if (nrow(state_workbooks) == 0L) {
  stop("No ABARES state workbooks were identified structurally.", call. = FALSE)
}

# ============================================================
# Resolve multiple structurally valid state workbooks
#
# Prefer an asset explicitly classified by acquisition as the
# verified state_data_workbook. Historical slot probes remain
# preserved for provenance but must not supersede a verified
# official state workbook.
# ============================================================

state_workbooks[
  ,
  verified_state_workbook :=
    asset_url %in%
    assets[
      asset_type ==
        "state_data_workbook",
      asset_url
    ]
]


state_workbooks[
  ,
  verified_seed_state_workbook :=
    asset_url %in%
    assets[
      asset_type ==
        "state_data_workbook" &
        grepl(
          "1037263/3",
          asset_url,
          fixed = TRUE
        ),
      asset_url
    ]
]


data.table::setorder(
  state_workbooks,
  report_number,
  -verified_seed_state_workbook,
  -verified_state_workbook,
  asset_url
)


state_workbook_duplicates <- state_workbooks[
  ,
  .N,
  by = report_number
][
  N > 1L
]


if (nrow(state_workbook_duplicates) > 0L) {
  
  message(
    "\nMultiple structurally valid state workbooks detected for: ",
    paste(
      state_workbook_duplicates$report_number,
      collapse = ", "
    ),
    ". Preferred verified state workbook retained."
  )
}


state_workbooks <- state_workbooks[
  ,
  .SD[1L],
  by = report_number
]


if (anyDuplicated(state_workbooks$report_number) > 0L) {
  
  stop(
    "State-workbook resolution still contains duplicated report numbers.",
    call. = FALSE
  )
}

# ============================================================
# Parse all state sheets
# ============================================================

parsed_results <- list()
sheet_audits <- list()
result_index <- 0L

for (i in seq_len(nrow(state_workbooks))) {
  workbook <- state_workbooks[i]
  
  state_sheets <- identify_state_sheets(workbook$local_file)
  state_sheets <- state_sheets[state_code %in% required_state_codes]
  
  message(
    "Parsing ABARES state workbook [",
    i,
    "/",
    nrow(state_workbooks),
    "]: report ",
    workbook$report_number
  )
  
  for (j in seq_len(nrow(state_sheets))) {
    result <- parse_state_sheet(
      path = workbook$local_file,
      sheet = state_sheets$source_sheet[j],
      report_number = workbook$report_number,
      publication_date = workbook$publication_date,
      forecast_stage = workbook$forecast_stage,
      asset_url = workbook$asset_url
    )
    
    sheet_audits[[length(sheet_audits) + 1L]] <- result$audit
    
    if (nrow(result$data) > 0L) {
      result_index <- result_index + 1L
      parsed_results[[result_index]] <- result$data
    }
  }
}

state_measure_ledger <- data.table::rbindlist(
  parsed_results,
  use.names = TRUE,
  fill = TRUE
)

sheet_audit <- data.table::rbindlist(
  sheet_audits,
  use.names = TRUE,
  fill = TRUE
)

if (nrow(state_measure_ledger) == 0L) {
  stop("No state crop measures were parsed.", call. = FALSE)
}

# ============================================================
# Reshape area and production, then derive yield
# ============================================================

key_columns <- c(
  "report_number",
  "publication_date",
  "forecast_stage",
  "state_code",
  "state_name",
  "commodity",
  "crop_year_label_raw",
  "crop_year",
  "crop_year_start",
  "crop_year_end",
  "status_code",
  "is_forecast",
  "is_estimate",
  "source_workbook",
  "source_sheet",
  "source_column",
  "source_column_number",
  "asset_url"
)

if (anyDuplicated(
  state_measure_ledger[
    , do.call(paste, c(.SD, sep = "||")),
    .SDcols = c(key_columns, "measure")
  ]
) > 0L) {
  stop(
    "Parsed ledger contains duplicated report/state/crop/year/measure records.",
    call. = FALSE
  )
}

wide <- data.table::dcast(
  state_measure_ledger,
  formula = as.formula(
    paste(
      paste(key_columns, collapse = " + "),
      "~ measure"
    )
  ),
  value.var = "value"
)

if (!"area" %in% names(wide)) {
  wide[, area := NA_real_]
}

if (!"production" %in% names(wide)) {
  wide[, production := NA_real_]
}

wide[, `:=`(
  area_thousand_ha = as.numeric(area),
  production_kt = as.numeric(production)
)]

wide[, yield_t_per_ha := data.table::fifelse(
  is.finite(area_thousand_ha) &
    area_thousand_ha > 0 &
    is.finite(production_kt),
  production_kt / area_thousand_ha,
  NA_real_
)]

wide[, reconstructed_production_kt :=
       area_thousand_ha * yield_t_per_ha]

wide[, production_identity_error_kt :=
       production_kt - reconstructed_production_kt]

wide[, production_identity_pass :=
       is.na(production_identity_error_kt) |
       abs(production_identity_error_kt) <= identity_tolerance]

wide[, c("area", "production") := NULL]

# Preserve every f-labelled crop year in the full vintage
# snapshot, but select the latest f-labelled crop year as the
# primary contemporaneous forecast for each report/state/crop.

forecast_candidates <- wide[
  is_forecast == TRUE &
    commodity %in% target_commodities
]


if (nrow(forecast_candidates) == 0L) {
  
  stop(
    "No forecast-marked ABARES crop-year records were parsed.",
    call. = FALSE
  )
}


# Audit cases where ABARES marked more than one crop year as f.

multiple_forecast_year_audit <- forecast_candidates[
  ,
  .(
    forecast_years =
      data.table::uniqueN(
        crop_year
      ),
    
    forecast_crop_years =
      paste(
        sort(
          unique(
            crop_year
          )
        ),
        collapse = " | "
      ),
    
    selected_crop_year_start =
      max(
        crop_year_start,
        na.rm = TRUE
      )
  ),
  by = .(
    report_number,
    publication_date,
    forecast_stage,
    state_code,
    state_name,
    commodity
  )
][
  forecast_years > 1L
]


if (nrow(multiple_forecast_year_audit) > 0L) {
  
  message(
    "\nMultiple forecast-labelled crop years detected; ",
    "the latest crop year is used as the primary benchmark."
  )
  
  print(
    multiple_forecast_year_audit
  )
}


# Identify the latest f-labelled crop year for every
# report/state/commodity.

forecast_target_years <- forecast_candidates[
  ,
  .(
    target_crop_year_start =
      max(
        crop_year_start,
        na.rm = TRUE
      )
  ),
  by = .(
    report_number,
    publication_date,
    forecast_stage,
    state_code,
    state_name,
    commodity
  )
]


# Construct the primary ABARES benchmark ledger.

forecast_ledger <- forecast_candidates[
  forecast_target_years,
  on = .(
    report_number,
    publication_date,
    forecast_stage,
    state_code,
    state_name,
    commodity,
    crop_year_start =
      target_crop_year_start
  ),
  nomatch = 0L
]


# After resolving the target crop year, every report/state/crop
# combination must have exactly one benchmark record.

forecast_duplicates <- forecast_ledger[
  ,
  .N,
  by = .(
    report_number,
    state_code,
    commodity
  )
][
  N != 1L
]


if (nrow(forecast_duplicates) > 0L) {
  
  print(
    forecast_duplicates
  )
  
  stop(
    "Primary ABARES forecast selection did not resolve to exactly ",
    "one crop year per report/state/commodity.",
    call. = FALSE
  )
}


# Flag the selected benchmark year in the full long snapshot.
# Older f-labelled years remain preserved for provenance.

primary_forecast_keys <- unique(
  forecast_ledger[
    ,
    .(
      report_number,
      publication_date,
      state_code,
      commodity,
      crop_year_start
    )
  ]
)


state_measure_ledger[
  ,
  is_primary_forecast_target :=
    FALSE
]


state_measure_ledger[
  primary_forecast_keys,
  on = .(
    report_number,
    publication_date,
    state_code,
    commodity,
    crop_year_start
  ),
  is_primary_forecast_target :=
    TRUE
]

# The long snapshot ledger preserves the two source measures.
state_measure_ledger[, is_historical_unmarked :=
                       is.na(status_code)]

# ============================================================
# Validation
# ============================================================

expected_report_numbers <- sort(unique(state_workbooks$report_number))
parsed_report_numbers <- sort(unique(wide$report_number))
forecast_report_numbers <- sort(unique(forecast_ledger$report_number))

missing_parsed_reports <- setdiff(expected_report_numbers, parsed_report_numbers)
missing_forecast_reports <- setdiff(expected_report_numbers, forecast_report_numbers)

if (length(missing_parsed_reports) > 0L) {
  stop(
    "No parsed output was produced for report(s): ",
    paste(missing_parsed_reports, collapse = ", "),
    call. = FALSE
  )
}

if (length(missing_forecast_reports) > 0L) {
  stop(
    "No forecast-marked records were produced for report(s): ",
    paste(missing_forecast_reports, collapse = ", "),
    call. = FALSE
  )
}

if (any(!wide$production_identity_pass, na.rm = TRUE)) {
  stop(
    "Derived yield failed the production = area × yield identity check.",
    call. = FALSE
  )
}

if (any(wide$area_thousand_ha < 0, na.rm = TRUE) ||
    any(wide$production_kt < 0, na.rm = TRUE) ||
    any(wide$yield_t_per_ha < 0, na.rm = TRUE)) {
  stop("Negative crop area, production or yield values were parsed.", call. = FALSE)
}

validation <- data.table::data.table(
  metric = c(
    "Asset manifest input",
    "Report manifest input",
    "Available workbook candidates",
    "State workbooks identified",
    "First report parsed",
    "Last report parsed",
    "Reports parsed",
    "State sheets parsed",
    "Snapshot measure rows",
    "Snapshot wide rows",
    "Forecast benchmark rows",
    "Forecast reports",
    "Forecast states",
    "Forecast commodities",
    "Forecast crop years",
    "Missing parsed reports",
    "Missing forecast reports",
    "Duplicate forecast groups",
    "Production identity failures",
    "Unit-label mismatches"
  ),
  value = c(
    asset_manifest_file,
    report_manifest_file,
    as.character(nrow(workbook_candidates)),
    as.character(nrow(state_workbooks)),
    as.character(min(wide$report_number)),
    as.character(max(wide$report_number)),
    as.character(data.table::uniqueN(wide$report_number)),
    as.character(sum(sheet_audit$audit_status == "ok")),
    as.character(nrow(state_measure_ledger)),
    as.character(nrow(wide)),
    as.character(nrow(forecast_ledger)),
    as.character(data.table::uniqueN(forecast_ledger$report_number)),
    as.character(data.table::uniqueN(forecast_ledger$state_code)),
    as.character(data.table::uniqueN(forecast_ledger$commodity)),
    as.character(data.table::uniqueN(forecast_ledger$crop_year)),
    as.character(length(missing_parsed_reports)),
    as.character(length(missing_forecast_reports)),
    as.character(nrow(forecast_duplicates)),
    as.character(sum(!wide$production_identity_pass, na.rm = TRUE)),
    as.character(sum(!state_measure_ledger$unit_matches_expected, na.rm = TRUE))
  )
)

forecast_stage_summary <- forecast_ledger[
  , .(
    reports = uniqueN(report_number),
    rows = .N,
    first_publication = min(publication_date),
    last_publication = max(publication_date),
    crop_years = paste(sort(unique(crop_year)), collapse = " | ")
  ),
  by = forecast_stage
][order(first_publication)]

forecast_coverage <- forecast_ledger[
  , .(
    forecasts = .N,
    area_available = sum(is.finite(area_thousand_ha)),
    production_available = sum(is.finite(production_kt)),
    yield_available = sum(is.finite(yield_t_per_ha))
  ),
  by = .(
    state_code,
    commodity,
    forecast_stage
  )
][order(state_code, commodity, forecast_stage)]

# ============================================================
# Save products
# ============================================================

arrow::write_parquet(
  state_measure_ledger,
  snapshot_output_file,
  compression = "zstd"
)

arrow::write_parquet(
  forecast_ledger,
  forecast_output_file,
  compression = "zstd"
)

arrow::write_parquet(
  wide,
  wide_output_file,
  compression = "zstd"
)

data.table::fwrite(
  state_measure_ledger,
  snapshot_csv_output_file
)

data.table::fwrite(
  forecast_ledger,
  forecast_csv_output_file
)

data.table::fwrite(
  wide,
  forecast_wide_csv_output_file
)

data.table::fwrite(
  validation,
  validation_output_file
)

data.table::fwrite(
  workbook_role_audit,
  workbook_role_output_file
)

data.table::fwrite(
  sheet_audit,
  sheet_audit_output_file
)

data.table::fwrite(
  forecast_stage_summary,
  file.path(
    table_output_dir,
    "abares_crop_forecast_stage_summary_v1.csv"
  )
)

data.table::fwrite(
  forecast_coverage,
  file.path(
    table_output_dir,
    "abares_crop_forecast_coverage_v1.csv"
  )
)

saveRDS(
  list(
    parser_version = "v1",
    configuration = list(
      target_commodities = target_commodities,
      state_sheet_aliases = state_sheet_aliases,
      required_state_codes = required_state_codes,
      area_unit = area_unit,
      production_unit = production_unit,
      yield_unit = yield_unit,
      identity_tolerance = identity_tolerance
    ),
    validation = validation,
    workbook_role_audit = workbook_role_audit,
    sheet_audit = sheet_audit,
    forecast_stage_summary = forecast_stage_summary,
    forecast_coverage = forecast_coverage,
    scientific_rule = paste(
      "Each ABARES publication vintage is preserved independently.",
      "Only crop-year columns explicitly marked f form the primary forecast benchmark.",
      "Yield is derived as production_kt divided by area_thousand_ha."
    )
  ),
  provenance_output_file,
  compress = "xz"
)

# ============================================================
# Console summary
# ============================================================

message("\n========================================")
message("ABARES CROP FORECAST VINTAGES PARSED")
message("========================================\n")

message("Parser validation:")
print(validation)

message("\nForecast-stage summary:")
print(forecast_stage_summary)

message("\nForecast coverage:")
print(forecast_coverage)

message("\nExample forecast records:")
print(
  forecast_ledger[
    order(report_number, state_code, commodity)
  ][
    1:min(30L, .N),
    .(
      report_number,
      publication_date,
      forecast_stage,
      state_code,
      commodity,
      crop_year,
      area_thousand_ha,
      production_kt,
      yield_t_per_ha
    )
  ]
)

message("\nOutputs written to:")
message(" ", snapshot_output_file)
message(" ", forecast_output_file)
message(" ", wide_output_file)
message(" ", validation_output_file)
message(" ", workbook_role_output_file)
message(" ", sheet_audit_output_file)
message(" ", provenance_output_file)

message(
  "\nNext step: build realised-outcome and forecast-scoring tables without ",
  "allowing later ABARES revisions to leak into earlier forecast vintages."
)
