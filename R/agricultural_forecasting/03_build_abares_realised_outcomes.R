# ============================================================
# 03_build_abares_realised_outcomes.R
# ABARES vintage-preserving realised-outcome and scoring panel
# Run from repository root; requires scripts 01 and 02 outputs.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
})

# ------------------------------------------------------------
# Configuration: freeze these rules before comparing models.
# ------------------------------------------------------------
input_dir <- file.path("data-derived", "agricultural_forecasting")
output_dir <- input_dir
table_dir <- file.path("tables", "agricultural_forecasting")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

snapshot_file <- file.path(input_dir, "abares_crop_state_vintage_snapshots_v1.parquet")
forecast_file <- file.path(input_dir, "abares_crop_forecast_vintages_v1.parquet")

# Crop year YYYY-YY is taken to end on 30 June of YYYY+1.
# At least 12 months must have elapsed after that date for a
# candidate outcome to be eligible for the maturity assessment.
minimum_months_after_crop_year_end <- 12L
# Require four successive quarter-to-quarter comparisons (five
# distinct non-forecast publications) with <=1% relative changes
# in BOTH area and production. Small absolute floors prevent
# meaningless percentage swings for near-zero crops.
required_stable_transitions <- 4L
relative_revision_tolerance <- 0.01
area_floor_thousand_ha <- 1.0
production_floor_kt <- 1.0
# Do not score provisional outcomes as if they were final.
score_mature_only <- TRUE
# 'AUS' is an aggregate, not an independent state observation.
score_aggregate_australia_separately <- TRUE

stopifnot(file.exists(snapshot_file), file.exists(forecast_file))

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------
required <- function(x, fields, label) {
  missing <- setdiff(fields, names(x))
  if (length(missing))
    stop(label, " missing: ", paste(missing, collapse = ", "), call. = FALSE)
}

parse_start_year <- function(x) {
  out <- suppressWarnings(as.integer(substr(as.character(x), 1L, 4L)))
  if (anyNA(out))
    stop("Unparseable crop_year in vintage ledger.", call. = FALSE)
  out
}

months_since <- function(date, origin) {
  # Calendar-month difference, not a rounded day-count approximation.
  as.integer(format(date, "%Y")) * 12L + as.integer(format(date, "%m")) -
    (as.integer(format(origin, "%Y")) * 12L + as.integer(format(origin, "%m")))
}

safe_ratio <- function(numerator, denominator) {
  fifelse(is.finite(denominator) &
            denominator != 0,
          numerator / denominator,
          NA_real_)
}

save_table <- function(x, stem) {
  fwrite(x, file.path(table_dir, paste0(stem, ".csv")))
  arrow::write_parquet(x, file.path(output_dir, paste0(stem, ".parquet")))
}

# ------------------------------------------------------------
# Read and validate frozen vintage products.
# ------------------------------------------------------------
snapshot <- as.data.table(arrow::read_parquet(snapshot_file))
forecast <- as.data.table(arrow::read_parquet(forecast_file))

# The primary benchmark must contain only contemporaneous
# forecasts, not historical values repeated in later reports.

if (!"is_forecast" %in% names(forecast)) {
  stop("Forecast input does not contain is_forecast.", call. = FALSE)
}


if (any(forecast$is_forecast != TRUE, na.rm = TRUE)) {
  stop("Forecast input contains non-forecast historical values.",
       call. = FALSE)
}


if (nrow(forecast) > 1000L) {
  stop(
    "Forecast ledger unexpectedly exceeds 1000 rows. ",
    "Check that the contemporaneous forecast file was loaded.",
    call. = FALSE
  )
}

required(
  snapshot,
  c(
    "report_number",
    "publication_date",
    "state_code",
    "commodity",
    "crop_year",
    "measure",
    "value",
    "is_forecast"
  ),
  "snapshot"
)
required(
  forecast,
  c(
    "report_number",
    "publication_date",
    "forecast_stage",
    "state_code",
    "commodity",
    "crop_year",
    "area_thousand_ha",
    "production_kt",
    "yield_t_per_ha"
  ),
  "forecast"
)

snapshot[, publication_date := as.Date(publication_date)]
forecast[, publication_date := as.Date(publication_date)]
if (!"status_code" %in% names(snapshot))
  snapshot[, status_code := NA_character_]
if (!"forecast_stage" %in% names(snapshot))
  snapshot[, forecast_stage := NA_character_]
if (!"source_workbook" %in% names(snapshot))
  snapshot[, source_workbook := NA_character_]
if (!"source_sheet" %in% names(snapshot))
  snapshot[, source_sheet := NA_character_]
if (!"asset_url" %in% names(snapshot))
  snapshot[, asset_url := NA_character_]

# Restrict to the three benchmark commodities; retain AUS for audit.
target_crops <- c("wheat", "barley", "canola")
snapshot <- snapshot[commodity %in% target_crops &
                       measure %in% c("area", "production")]
forecast <- forecast[commodity %in% target_crops]

key_long <- c(
  "report_number",
  "publication_date",
  "state_code",
  "commodity",
  "crop_year",
  "measure"
)
if (anyDuplicated(snapshot, by = key_long))
  stop("Snapshot contains duplicate vintage measure keys.", call. = FALSE)
key_wide <- c("report_number",
              "publication_date",
              "state_code",
              "commodity",
              "crop_year")
if (anyDuplicated(forecast, by = key_wide))
  stop("Forecast ledger contains duplicate keys.", call. = FALSE)

# ------------------------------------------------------------
# Reconstruct EVERY historical snapshot, not just the latest.
# Do not use any f-labelled cell as a realised outcome.
# ------------------------------------------------------------
revision_long <- copy(snapshot)[is_forecast == FALSE &
                                  (is.na(status_code) |
                                     tolower(trimws(status_code)) != "f")]
revision_long[, value := as.numeric(value)]
revision_long <- revision_long[is.finite(value)]

# Use an explicit join rather than assuming source units can be
# inferred from values. Script 02 validated these source units.
if ("unit_matches_expected" %in% names(revision_long) &&
    any(revision_long$unit_matches_expected %in% FALSE, na.rm = TRUE)) {
  stop("Snapshot has unexpected area/production units.", call. = FALSE)
}

revision_wide <- dcast(
  revision_long,
  report_number + publication_date + forecast_stage + state_code + commodity + crop_year ~ measure,
  value.var = "value"
)
required(revision_wide,
         c("area", "production"),
         "historical revision pivot")
setnames(revision_wide,
         c("area", "production"),
         c("area_thousand_ha", "production_kt"))
revision_wide <- revision_wide[is.finite(area_thousand_ha) &
                                 is.finite(production_kt)]
revision_wide[, yield_t_per_ha := safe_ratio(production_kt, area_thousand_ha)]
revision_wide[, crop_year_start := parse_start_year(crop_year)]
revision_wide[, crop_year_end_date := as.Date(sprintf("%04d-06-30", crop_year_start + 1L))]
revision_wide[, months_after_crop_year_end := months_since(publication_date, crop_year_end_date)]
revision_wide[, after_crop_year_end := publication_date > crop_year_end_date]

# Preserve source provenance for both component measures.
provenance <- revision_long[, .(
  report_number,
  publication_date,
  state_code,
  commodity,
  crop_year,
  measure,
  status_code,
  source_workbook,
  source_sheet,
  asset_url
)]
provenance <- dcast(
  provenance,
  report_number + publication_date + state_code + commodity + crop_year ~ measure,
  value.var = c("status_code", "source_workbook", "source_sheet", "asset_url")
)
revision_wide <- merge(
  revision_wide,
  provenance,
  by = c(
    "report_number",
    "publication_date",
    "state_code",
    "commodity",
    "crop_year"
  ),
  all.x = TRUE,
  sort = FALSE
)

setorder(
  revision_wide,
  state_code,
  commodity,
  crop_year_start,
  publication_date,
  report_number
)
group <- c("state_code", "commodity", "crop_year")
revision_wide[, `:=`(
  previous_area_thousand_ha = shift(area_thousand_ha),
  previous_production_kt = shift(production_kt),
  previous_report_number = shift(report_number),
  previous_publication_date = shift(publication_date)
), by = group]
revision_wide[, `:=`(
  area_revision_thousand_ha = area_thousand_ha - previous_area_thousand_ha,
  production_revision_kt = production_kt - previous_production_kt
)]
revision_wide[, `:=`(
  area_revision_fraction = abs(area_revision_thousand_ha) /
    pmax(abs(previous_area_thousand_ha), area_floor_thousand_ha),
  production_revision_fraction = abs(production_revision_kt) /
    pmax(abs(previous_production_kt), production_floor_kt)
)]
revision_wide[, stable_transition :=
                !is.na(previous_publication_date) &
                is.finite(area_revision_fraction) &
                is.finite(production_revision_fraction) &
                area_revision_fraction <= relative_revision_tolerance &
                production_revision_fraction <= relative_revision_tolerance]

# A stable run must be consecutive and end at the selected latest
# eligible publication. No interpolation across missing vintages.
revision_wide[, stable_run_ending_here := {
  run <- integer(.N)
  for (j in seq_len(.N)) {
    run[j] <- if (isTRUE(stable_transition[j])) {
      if (j == 1L)
        1L
      else
        run[j - 1L] + 1L
    } else
      0L
  }
  run
}, by = group]

# ------------------------------------------------------------
# One outcome per state/commodity/year, with explicit maturity.
# Use latest NON-FORECAST snapshot at least 12 months after
# crop-year end. A later report is an ex-post reference and must
# NEVER be used as a model predictor at an earlier issue date.
# ------------------------------------------------------------
eligible <- revision_wide[months_after_crop_year_end >= minimum_months_after_crop_year_end]
setorder(eligible,
         state_code,
         commodity,
         crop_year_start,
         publication_date,
         report_number)
outcomes <- eligible[, .SD[.N], by = group]
outcomes[, `:=`(
  outcome_mature = stable_run_ending_here >= required_stable_transitions,
  outcome_status = fifelse(
    stable_run_ending_here >= required_stable_transitions,
    "mature_stable",
    "provisional_insufficient_stability"
  ),
  outcome_source_report = report_number,
  outcome_source_publication_date = publication_date,
  outcome_source_status_area = status_code_area,
  outcome_source_status_production = status_code_production
)]

# Groups lacking even one sufficiently late non-f observation
# remain explicitly unavailable, not silently treated as zero.
all_groups <- unique(revision_wide[, .(state_code, commodity, crop_year, crop_year_start)])
covered <- unique(outcomes[, .(state_code, commodity, crop_year)])
missing_outcome_groups <- all_groups[!covered, on = .(state_code, commodity, crop_year)]

# Distinguish the latest observed estimate from a confirmed
# stable reference. A stability rule is a research convention,
# not proof that ABARES figures are final or unrevisable.
outcome_cols <- c(
  "state_code",
  "commodity",
  "crop_year",
  "crop_year_start",
  "area_thousand_ha",
  "production_kt",
  "yield_t_per_ha",
  "outcome_mature",
  "outcome_status",
  "outcome_source_report",
  "outcome_source_publication_date",
  "outcome_source_status_area",
  "outcome_source_status_production",
  "months_after_crop_year_end",
  "stable_run_ending_here",
  "source_workbook_area",
  "source_workbook_production",
  "source_sheet_area",
  "source_sheet_production",
  "asset_url_area",
  "asset_url_production"
)
realised <- outcomes[, ..outcome_cols]
setnames(
  realised,
  c("area_thousand_ha", "production_kt", "yield_t_per_ha"),
  c(
    "realised_area_thousand_ha",
    "realised_production_kt",
    "realised_yield_t_per_ha"
  )
)
if (anyDuplicated(realised, by = group))
  stop("Outcome selection is not unique.", call. = FALSE)

# ------------------------------------------------------------
# Forecast versus ex-post outcome, no target leakage.
# All forecast vintages are retained; scoring is explicitly
# restricted to mature reference outcomes by default.
# ------------------------------------------------------------
scoring <- merge(
  copy(forecast),
  realised,
  by = c("state_code", "commodity", "crop_year"),
  all.x = TRUE,
  sort = FALSE
)
if (nrow(scoring) != nrow(forecast))
  stop("Forecast/outcome join multiplied rows.", call. = FALSE)
scoring[, `:=`(
  forecast_area_thousand_ha = area_thousand_ha,
  forecast_production_kt = production_kt,
  forecast_yield_t_per_ha = yield_t_per_ha
)]
scoring[, `:=`(
  area_error_thousand_ha = forecast_area_thousand_ha - realised_area_thousand_ha,
  production_error_kt = forecast_production_kt - realised_production_kt,
  yield_error_t_per_ha = forecast_yield_t_per_ha - realised_yield_t_per_ha
)]
scoring[, `:=`(
  production_absolute_error_kt = abs(production_error_kt),
  production_percentage_error = 100 * safe_ratio(production_error_kt, realised_production_kt),
  production_absolute_percentage_error = 100 * abs(safe_ratio(
    production_error_kt, realised_production_kt
  )),
  area_absolute_error_thousand_ha = abs(area_error_thousand_ha),
  yield_absolute_error_t_per_ha = abs(yield_error_t_per_ha)
)]
scoring[, crop_year_end_date := as.Date(sprintf("%04d-06-30", parse_start_year(crop_year) + 1L))]
scoring[, months_from_publication_to_crop_year_end := -months_since(publication_date, crop_year_end_date)]
scoring[, `:=`(
  outcome_available = !is.na(realised_production_kt),
  eligible_for_scoring = !is.na(realised_production_kt) &
    (!score_mature_only | (!is.na(outcome_mature) & outcome_mature))
)]
# Only a score after an outcome has been established; forecast
# records themselves are never rewritten by later revisions.
setorder(scoring, commodity, state_code, crop_year, publication_date)
scoring[, previous_vintage_production_kt := shift(forecast_production_kt), by = .(state_code, commodity, crop_year)]
scoring[, revision_from_previous_vintage_kt :=
          forecast_production_kt - previous_vintage_production_kt]

# WAPE is computed as sum(abs(error))/sum(abs(realised)) over
# scored records, never the average of per-record APE.
score_summary <- scoring[eligible_for_scoring == TRUE, .(
  forecasts = .N,
  seasons = uniqueN(crop_year),
  production_mae_kt = mean(production_absolute_error_kt),
  production_bias_kt = mean(production_error_kt),
  production_wape_pct = 100 * sum(production_absolute_error_kt) /
    sum(abs(realised_production_kt)),
  yield_mae_t_per_ha = mean(yield_absolute_error_t_per_ha),
  area_mae_thousand_ha = mean(area_absolute_error_thousand_ha)
), by = .(state_code, commodity, forecast_stage)]
setorder(score_summary, commodity, state_code, forecast_stage)

maturity_audit <- revision_wide[, .(
  nonforecast_vintages = .N,
  eligible_vintages = sum(
    months_after_crop_year_end >= minimum_months_after_crop_year_end
  ),
  latest_publication = max(publication_date),
  latest_stable_run = stable_run_ending_here[.N],
  max_abs_area_revision_fraction = if (all(is.na(area_revision_fraction)))
    NA_real_
  else
    max(area_revision_fraction, na.rm = TRUE),
  max_abs_production_revision_fraction = if (all(is.na(production_revision_fraction)))
    NA_real_
  else
    max(production_revision_fraction, na.rm = TRUE)
), by = group]
maturity_audit <- merge(maturity_audit, realised[, .(
  state_code,
  commodity,
  crop_year,
  outcome_mature,
  outcome_status,
  outcome_source_report,
  months_after_crop_year_end
)], by = group, all.x = TRUE)
maturity_audit[is.na(outcome_status), outcome_status := "no_eligible_nonforecast_outcome"]

validation <- data.table(
  metric = c(
    "Snapshot input",
    "Forecast input",
    "Snapshot historical measure rows",
    "Revision-history rows",
    "Candidate outcome groups",
    "Mature outcome groups",
    "Unresolved outcome groups",
    "Forecast rows",
    "Forecast rows with outcomes",
    "Forecast rows eligible for scoring",
    "Score groups",
    "Duplicate outcomes",
    "Minimum months after crop-year end",
    "Stable transitions required",
    "Relative revision tolerance",
    "Primary interpretation"
  ),
  value = c(
    snapshot_file,
    forecast_file,
    as.character(nrow(revision_long)),
    as.character(nrow(revision_wide)),
    as.character(nrow(realised)),
    as.character(sum(realised$outcome_mature)),
    as.character(nrow(missing_outcome_groups)),
    as.character(nrow(forecast)),
    as.character(sum(scoring$outcome_available)),
    as.character(sum(scoring$eligible_for_scoring)),
    as.character(nrow(score_summary)),
    as.character(anyDuplicated(realised, by = group)),
    as.character(minimum_months_after_crop_year_end),
    as.character(required_stable_transitions),
    as.character(relative_revision_tolerance),
    "ABARES ex-post non-forecast reference, not independent ground truth"
  )
)

# ------------------------------------------------------------
# Save versioned products and rule provenance.
# ------------------------------------------------------------
save_table(revision_wide, "abares_crop_outcome_revision_history_v1")
save_table(realised, "abares_crop_realised_outcomes_v1")
save_table(scoring, "abares_crop_forecast_scoring_panel_v1")
save_table(maturity_audit, "abares_crop_outcome_maturity_audit_v1")
save_table(score_summary,
           "abares_crop_forecast_stage_score_summary_v1")
fwrite(
  missing_outcome_groups,
  file.path(table_dir, "abares_crop_missing_outcomes_v1.csv")
)
fwrite(validation,
       file.path(table_dir, "abares_crop_outcome_validation_v1.csv"))
saveRDS(
  list(
    version = "v1",
    generated_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
    configuration = list(
      minimum_months_after_crop_year_end = minimum_months_after_crop_year_end,
      required_stable_transitions = required_stable_transitions,
      relative_revision_tolerance = relative_revision_tolerance,
      area_floor_thousand_ha = area_floor_thousand_ha,
      production_floor_kt = production_floor_kt,
      score_mature_only = score_mature_only
    ),
    validation = validation,
    maturity_audit = maturity_audit,
    missing_outcome_groups = missing_outcome_groups
  ),
  file.path(
    output_dir,
    "abares_crop_realised_outcomes_provenance_v1.rds"
  ),
  compress = "xz"
)

cat("\n========================================\n")
cat("ABARES REALISED OUTCOME AUDIT COMPLETE\n")
cat("========================================\n\n")
print(validation)
cat("\nOutcome maturity by crop year:\n")
print(realised[, .(candidate_outcomes = .N,
                   mature = sum(outcome_mature)), by = crop_year][order(crop_year)])
cat("\nMature-only ABARES forecast-stage score summary:\n")
print(score_summary)
cat(
  "\nIMPORTANT: These are later ABARES estimates, not independently verified harvest outcomes.\n"
)
cat("Provisional outcomes are retained but excluded from primary scores.\n")
