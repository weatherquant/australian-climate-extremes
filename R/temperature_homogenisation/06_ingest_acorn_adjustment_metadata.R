# ============================================================
# 06_ingest_acorn_adjustment_metadata.R
#
# Faithfully ingest the official ACORN-SAT v2.3 adjustment workbook
# from the published raw-data and supporting-information bundle.
#
# This is an ingestion and validation step only. It preserves both:
#   - implemented adjustments (sheet: Adjustments)
#   - candidate breakpoints found non-significant (sheet: Non-sig)
#
# Scientific linking to independently estimated source-transition
# splice artefacts is deferred to the next analysis script.
# ============================================================


# ============================================================
# Configuration
# ============================================================

acorn_zip <- paste0(
  "C:/Users/jwest.INTERNAL/OneDrive - Bureau of Meteorology/",
  "Documents/Data/AWS/Raw/ACORN/raw/",
  "v2.3-raw-data-info-bundle.zip"
)

adjustment_member <- paste0(
  "v2.3-raw-data-info-bundle/",
  "ACORN-SAT-v2.3-adjustments-summary.xlsx"
)

output_dir <- file.path(
  "data-derived",
  "temperature_homogenisation"
)

table_output_dir <- file.path(
  "tables",
  "temperature_homogenisation"
)

metadata_output_file <- file.path(
  output_dir,
  "acorn_official_adjustment_metadata_v2.3.parquet"
)

validation_output_file <- file.path(
  table_output_dir,
  "acorn_official_adjustment_metadata_validation_v2.3.csv"
)

cause_summary_output_file <- file.path(
  table_output_dir,
  "acorn_official_adjustment_cause_summary_v2.3.csv"
)

reference_station_output_file <- file.path(
  output_dir,
  "acorn_official_adjustment_reference_stations_v2.3.parquet"
)

source_version <- "2.3"
excel_date_origin <- as.Date("1899-12-30")


# ============================================================
# Packages and input checks
# ============================================================

required_packages <- c(
  "data.table",
  "arrow",
  "readxl"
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
library(arrow)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_output_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(acorn_zip)) {
  stop(
    "ACORN v2.3 source bundle not found: ",
    acorn_zip,
    call. = FALSE
  )
}

zip_inventory <- as.data.table(
  unzip(
    acorn_zip,
    list = TRUE
  )
)

if (!adjustment_member %in% zip_inventory$Name) {
  stop(
    "Official adjustment workbook not found in ACORN bundle: ",
    adjustment_member,
    call. = FALSE
  )
}


# ============================================================
# Helpers
# ============================================================

normalise_blank <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "N/A", "NaN")] <- NA_character_
  x
}

format_station_number <- function(x) {
  x <- normalise_blank(x)
  numeric_x <- suppressWarnings(as.integer(as.numeric(x)))
  result <- rep(NA_character_, length(x))
  valid <- is.finite(numeric_x)
  result[valid] <- sprintf("%06d", numeric_x[valid])
  result
}

parse_excel_date <- function(x) {
  if (inherits(x, "Date")) {
    return(as.Date(x))
  }
  
  if (inherits(x, "POSIXt")) {
    return(as.Date(x))
  }
  
  numeric_x <- suppressWarnings(as.numeric(x))
  result <- rep(as.Date(NA), length(x))
  numeric_valid <- is.finite(numeric_x)
  result[numeric_valid] <- excel_date_origin + numeric_x[numeric_valid]
  
  character_x <- normalise_blank(x)
  character_valid <- !numeric_valid & !is.na(character_x)
  
  if (any(character_valid)) {
    parsed <- suppressWarnings(as.Date(character_x[character_valid]))
    result[character_valid] <- parsed
  }
  
  as.Date(result, origin = "1970-01-01")
}

standardise_element <- function(x) {
  x <- tolower(normalise_blank(x))
  data.table::fcase(
    x %in% c("max", "tmax", "maximum"), "tmax",
    x %in% c("min", "tmin", "minimum"), "tmin",
    default = NA_character_
  )
}

standardise_yes_no <- function(x) {
  x <- tolower(normalise_blank(x))
  data.table::fcase(
    x %in% c("yes", "y", "true", "1"), TRUE,
    x %in% c("no", "n", "false", "0"), FALSE,
    default = NA
  )
}

classify_cause <- function(x) {
  z <- tolower(normalise_blank(x))
  
  data.table::fcase(
    is.na(z), "unknown_or_not_recorded",
    grepl("move|relocat", z), "move_or_relocation",
    grepl("merge", z), "merge_or_composite_change",
    grepl("screen", z), "screen_change",
    grepl("instrument|aws|therm", z), "instrument_change",
    grepl("site|vegetation|environment", z), "site_environment_change",
    grepl("statistical", z), "statistical_only",
    default = "other_documented"
  )
}

read_adjustment_sheet <- function(sheet_name, breakpoint_status) {
  # Workbook row 3 contains the real headers. Row 4 is blank.
  raw <- readxl::read_excel(
    path = adjustment_xlsx,
    sheet = sheet_name,
    skip = 2,
    col_names = TRUE,
    .name_repair = "minimal"
  )
  
  dt <- as.data.table(raw)
  
  # Standardise the known 20/22-column layouts by position. The official
  # workbook contains up to 10 reference-station columns and Comments.
  if (ncol(dt) < 20L) {
    stop(
      "Unexpected column count in sheet ",
      sheet_name,
      ": ",
      ncol(dt),
      call. = FALSE
    )
  }
  
  if (sheet_name == "Adjustments") {
    expected_names <- c(
      "station_number_raw",
      "element_raw",
      "date_raw",
      "cause_raw",
      "adjustment_size_c",
      "seasonal_if_applicable",
      "cumulative_impact",
      "monthly_method_raw",
      "spike_raw",
      "reference_period_1",
      "reference_period_2",
      paste0("reference_station_", 1:10),
      "comments"
    )
  } else {
    expected_names <- c(
      "station_number_raw",
      "element_raw",
      "date_raw",
      "cause_raw",
      "adjustment_size_c",
      "monthly_method_raw",
      "spike_raw",
      "reference_period_1",
      "reference_period_2",
      paste0("reference_station_", 1:10),
      "comments"
    )
  }
  
  # Preserve only the published tabular columns. Any wholly blank trailing
  # columns are irrelevant to the official record.
  if (ncol(dt) < length(expected_names)) {
    stop(
      "Sheet ", sheet_name,
      " has fewer columns than expected: ",
      ncol(dt), " < ", length(expected_names),
      call. = FALSE
    )
  }
  
  dt <- dt[, seq_len(length(expected_names)), with = FALSE]
  setnames(dt, expected_names)
  
  # Remove the blank row beneath the headers and any other blank rows.
  dt <- dt[
    !is.na(normalise_blank(station_number_raw)) |
      !is.na(normalise_blank(element_raw)) |
      !is.na(normalise_blank(date_raw))
  ]
  
  dt[, `:=`(
    acorn_station_number = format_station_number(station_number_raw),
    element = standardise_element(element_raw),
    breakpoint_date = parse_excel_date(date_raw),
    cause_original = normalise_blank(cause_raw),
    cause_category = classify_cause(cause_raw),
    adjustment_size_c = suppressWarnings(as.numeric(adjustment_size_c)),
    monthly_method = standardise_yes_no(monthly_method_raw),
    spike = standardise_yes_no(spike_raw),
    breakpoint_status = breakpoint_status,
    source_sheet = sheet_name,
    source_version = source_version,
    source_member = adjustment_member
  )]
  
  if (!"seasonal_if_applicable" %in% names(dt)) {
    dt[, seasonal_if_applicable := NA_character_]
  }
  
  if (!"cumulative_impact" %in% names(dt)) {
    dt[, cumulative_impact := NA_character_]
  }
  
  for (column_name in c(
    "seasonal_if_applicable",
    "cumulative_impact",
    "reference_period_1",
    "reference_period_2",
    "comments"
  )) {
    set(
      dt,
      j = column_name,
      value = normalise_blank(dt[[column_name]])
    )
  }
  
  for (reference_column in paste0("reference_station_", 1:10)) {
    set(
      dt,
      j = reference_column,
      value = format_station_number(dt[[reference_column]])
    )
  }
  
  # A station/element/date can legitimately contain more than one
  # published record. Preserve every workbook row and assign a stable
  # within-breakpoint sequence number.
  
  dt[
    ,
    adjustment_record_number :=
      seq_len(.N),
    by = .(
      acorn_station_number,
      element,
      breakpoint_date,
      breakpoint_status
    )
  ]
  
  
  dt[
    ,
    adjustment_id :=
      sprintf(
        "%s_%s_%s_%s_%02d",
        acorn_station_number,
        element,
        format(
          breakpoint_date,
          "%Y%m%d"
        ),
        ifelse(
          breakpoint_status ==
            "implemented",
          "A",
          "NS"
        ),
        adjustment_record_number
      )
  ]
  
  setcolorder(
    dt,
    c(
      "adjustment_id",
      "adjustment_record_number",
      "acorn_station_number",
      "element",
      "breakpoint_date",
      "breakpoint_status",
      "cause_original",
      "cause_category",
      "adjustment_size_c",
      "seasonal_if_applicable",
      "cumulative_impact",
      "monthly_method",
      "spike",
      "reference_period_1",
      "reference_period_2",
      paste0("reference_station_", 1:10),
      "comments",
      "source_sheet",
      "source_version",
      "source_member",
      "station_number_raw",
      "element_raw",
      "date_raw",
      "cause_raw",
      "monthly_method_raw",
      "spike_raw"
    )
  )
  
  dt
}


# ============================================================
# Extract and read the official workbook
# ============================================================

extraction_dir <- file.path(
  tempdir(),
  "acorn_v2_3_adjustment_metadata"
)

dir.create(extraction_dir, recursive = TRUE, showWarnings = FALSE)

unzip(
  zipfile = acorn_zip,
  files = adjustment_member,
  exdir = extraction_dir,
  junkpaths = TRUE,
  overwrite = TRUE
)

adjustment_xlsx <- file.path(
  extraction_dir,
  basename(adjustment_member)
)

if (!file.exists(adjustment_xlsx)) {
  stop(
    "Failed to extract official ACORN adjustment workbook.",
    call. = FALSE
  )
}

sheets <- readxl::excel_sheets(adjustment_xlsx)

required_sheets <- c("Adjustments", "Non-sig")
missing_sheets <- setdiff(required_sheets, sheets)

if (length(missing_sheets) > 0L) {
  stop(
    "Official adjustment workbook is missing sheets: ",
    paste(missing_sheets, collapse = ", "),
    call. = FALSE
  )
}

implemented <- read_adjustment_sheet(
  "Adjustments",
  "implemented"
)

non_significant <- read_adjustment_sheet(
  "Non-sig",
  "non_significant"
)

adjustment_metadata <- rbindlist(
  list(
    implemented,
    non_significant
  ),
  use.names = TRUE,
  fill = TRUE
)

setorder(
  adjustment_metadata,
  acorn_station_number,
  element,
  breakpoint_date,
  breakpoint_status
)


# ============================================================
# Validation
# ============================================================

invalid_core_rows <- adjustment_metadata[
  is.na(acorn_station_number) |
    is.na(element) |
    is.na(breakpoint_date)
]

if (nrow(invalid_core_rows) > 0L) {
  fwrite(
    invalid_core_rows,
    file.path(
      table_output_dir,
      "acorn_official_adjustment_invalid_core_rows_v2.3.csv"
    )
  )
  
  stop(
    nrow(invalid_core_rows),
    " official adjustment rows have invalid station, element or date fields.",
    call. = FALSE
  )
}

if (anyDuplicated(adjustment_metadata$adjustment_id) > 0L) {
  duplicate_ids <- adjustment_metadata[
    , .N,
    by = adjustment_id
  ][N > 1L]
  
  fwrite(
    duplicate_ids,
    file.path(
      table_output_dir,
      "acorn_official_adjustment_duplicate_ids_v2.3.csv"
    )
  )
  
  stop(
    "Duplicate official adjustment identifiers found.",
    call. = FALSE
  )
}

invalid_implemented_sizes <- adjustment_metadata[
  breakpoint_status == "implemented" &
    !is.finite(adjustment_size_c)
]

if (nrow(invalid_implemented_sizes) > 0L) {
  fwrite(
    invalid_implemented_sizes,
    file.path(
      table_output_dir,
      "acorn_official_adjustment_missing_sizes_v2.3.csv"
    )
  )
  
  stop(
    nrow(invalid_implemented_sizes),
    " implemented adjustments lack a numeric adjustment size.",
    call. = FALSE
  )
}

reference_columns <- paste0("reference_station_", 1:10)

reference_station_long <- melt(
  adjustment_metadata,
  id.vars = c(
    "adjustment_id",
    "acorn_station_number",
    "element",
    "breakpoint_date",
    "breakpoint_status"
  ),
  measure.vars = reference_columns,
  variable.name = "reference_rank_raw",
  value.name = "reference_station_number",
  variable.factor = FALSE,
  na.rm = TRUE
)

reference_station_long[, reference_rank := as.integer(
  sub("reference_station_", "", reference_rank_raw)
)]

reference_station_long[, reference_rank_raw := NULL]

setorder(reference_station_long, adjustment_id, reference_rank)

implemented_count <- adjustment_metadata[
  breakpoint_status == "implemented",
  .N
]

non_significant_count <- adjustment_metadata[
  breakpoint_status == "non_significant",
  .N
]

validation_summary <- data.table(
  metric = c(
    "Official workbook source",
    "Source version",
    "Workbook sheets",
    "Implemented adjustments",
    "Non-significant breakpoints",
    "Total breakpoint records",
    "Unique ACORN locations",
    "Tmax records",
    "Tmin records",
    "Earliest breakpoint",
    "Latest breakpoint",
    "Implemented records with documented cause",
    "Implemented records with reference stations",
    "Maximum absolute implemented size C"
  ),
  value = c(
    adjustment_member,
    source_version,
    paste(sheets, collapse = "; "),
    as.character(implemented_count),
    as.character(non_significant_count),
    as.character(nrow(adjustment_metadata)),
    as.character(uniqueN(adjustment_metadata$acorn_station_number)),
    as.character(adjustment_metadata[element == "tmax", .N]),
    as.character(adjustment_metadata[element == "tmin", .N]),
    as.character(min(adjustment_metadata$breakpoint_date)),
    as.character(max(adjustment_metadata$breakpoint_date)),
    as.character(adjustment_metadata[
      breakpoint_status == "implemented" & !is.na(cause_original),
      .N
    ]),
    as.character(uniqueN(reference_station_long[
      breakpoint_status == "implemented",
      adjustment_id
    ])),
    format(
      adjustment_metadata[
        breakpoint_status == "implemented",
        max(abs(adjustment_size_c), na.rm = TRUE)
      ],
      digits = 15
    )
  )
)

cause_summary <- adjustment_metadata[
  , .(
    records = as.integer(.N),
    documented_cause_records = as.integer(sum(!is.na(cause_original))),
    median_size_c = as.numeric(median(adjustment_size_c, na.rm = TRUE)),
    median_absolute_size_c = as.numeric(median(abs(adjustment_size_c), na.rm = TRUE)),
    negative_adjustments = as.integer(sum(adjustment_size_c < 0, na.rm = TRUE)),
    positive_adjustments = as.integer(sum(adjustment_size_c > 0, na.rm = TRUE)),
    zero_adjustments = as.integer(sum(adjustment_size_c == 0, na.rm = TRUE))
  ),
  by = .(
    breakpoint_status,
    element,
    cause_category
  )
]

setorder(cause_summary, breakpoint_status, element, -records)


# ============================================================
# Save faithful derived products
# ============================================================

write_parquet(
  adjustment_metadata,
  metadata_output_file,
  compression = "zstd"
)

write_parquet(
  reference_station_long,
  reference_station_output_file,
  compression = "zstd"
)

fwrite(
  adjustment_metadata,
  file.path(
    table_output_dir,
    "acorn_official_adjustment_metadata_v2.3.csv"
  )
)

fwrite(
  reference_station_long,
  file.path(
    table_output_dir,
    "acorn_official_adjustment_reference_stations_v2.3.csv"
  )
)

fwrite(
  validation_summary,
  validation_output_file
)

fwrite(
  cause_summary,
  cause_summary_output_file
)

saveRDS(
  list(
    source_zip = acorn_zip,
    source_member = adjustment_member,
    source_version = source_version,
    workbook_sheets = sheets,
    implemented_adjustments = implemented_count,
    non_significant_breakpoints = non_significant_count,
    total_records = nrow(adjustment_metadata)
  ),
  file.path(
    output_dir,
    "acorn_official_adjustment_metadata_provenance_v2.3.rds"
  ),
  compress = "xz"
)


# ============================================================
# Console summary
# ============================================================

message("\n========================================")
message("OFFICIAL ACORN ADJUSTMENT METADATA INGESTED")
message("========================================\n")

message("Validation summary:")
print(validation_summary)

message("\nCause summary:")
print(cause_summary)

message("\nImplemented adjustment preview:")
print(
  adjustment_metadata[
    breakpoint_status == "implemented",
    .(
      adjustment_id,
      acorn_station_number,
      element,
      breakpoint_date,
      cause_original,
      cause_category,
      adjustment_size_c,
      monthly_method,
      spike,
      reference_period_1,
      reference_period_2,
      comments
    )
  ][1:30]
)
