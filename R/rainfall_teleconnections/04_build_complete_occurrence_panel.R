# ============================================================
# 04_build_complete_occurrence_panel.R
#
# Build a complete zero-inclusive monthly occurrence panel for the
# Australian spatial extreme-rainfall episode catalogue.
#
# Scientific role:
#   - consume the validated episode-level linkage produced by script 03;
#   - preserve the frozen P97.5 / 200-km episode definition;
#   - represent every calendar month from January 1950 to December 2022;
#   - retain months with zero episodes for occurrence and frequency models;
#   - aggregate event characteristics only for months containing episodes;
#   - attach validated monthly ENSO, IOD, SOI, SAM and MJO covariates;
#   - define separate eligibility flags for occurrence and conditional
#     severity analyses.
#
# Analysis unit:
#   One national calendar month. The frozen rainfall product contains
#   nationally connected spatial episodes, not mutually exclusive regions.
#
# Primary period: 1950-2022
# Modern multivariate period: 1979-2022
#
# No rainfall episodes are reconstructed.
# No missing climate-index values are imputed.
# Zero-event months are retained explicitly.
# Conditional event-severity fields remain NA in zero-event months.
# ============================================================


# ============================================================
# Configuration
# ============================================================

analysis_start_month <- as.Date("1950-01-01")
analysis_end_month <- as.Date("2022-12-01")
modern_start_month <- as.Date("1979-01-01")

minimum_monthly_rainfall_exposure_fraction <- 0.90


episode_input_file <- file.path(
  "data-derived",
  "rainfall_teleconnections",
  "rainfall_episodes_with_teleconnections_v1.parquet"
)


monthly_index_file <- file.path(
  "data-derived",
  "rainfall_teleconnections",
  "climate_indices_monthly_lagged_wide_v1.parquet"
)


mjo_monthly_file <- file.path("data-derived",
                              "rainfall_teleconnections",
                              "mjo_rmm_monthly_summary_v1.parquet")


# Optional validated rainfall-exposure products. The first existing file is
# used only if it contains a unique monthly date and a usable exposure field.
# If none is available, the panel records the explicit assumption that every
# month in the frozen 1950-2022 baseline has adequate rainfall exposure.

rainfall_exposure_candidates <- c(
  file.path(
    "data-derived",
    "rainfall",
    "spatial_extremes",
    "rainfall_spatial_episode_annual_exposure_1950_2025.parquet"
  ),
  file.path(
    "data-derived",
    "rainfall",
    "spatial_extremes",
    "rainfall_monthly_exposure_1950_2025.parquet"
  ),
  file.path(
    "data-derived",
    "rainfall",
    "rainfall_monthly_coverage.parquet"
  )
)


output_dir <- file.path("data-derived", "rainfall_teleconnections")


table_output_dir <- file.path("tables", "rainfall_teleconnections")


panel_output_file <- file.path(output_dir, "rainfall_monthly_occurrence_panel_v1.parquet")


provenance_output_file <- file.path(output_dir,
                                    "rainfall_monthly_occurrence_panel_provenance_v1.rds")


# ============================================================
# Packages and directories
# ============================================================

required_packages <- c("data.table", "arrow")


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


dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


dir.create(table_output_dir,
           recursive = TRUE,
           showWarnings = FALSE)


for (required_file in c(episode_input_file, monthly_index_file, mjo_monthly_file)) {
  if (!file.exists(required_file)) {
    stop("Required input file not found: ", required_file, call. = FALSE)
  }
}


# ============================================================
# Helpers
# ============================================================

resolve_column <- function(candidates, available, label, required = TRUE) {
  found <- candidates[candidates %in% available]
  
  
  if (length(found) == 0L) {
    if (!required) {
      return(NA_character_)
    }
    
    
    stop(
      "Could not identify ",
      label,
      ". Available columns: ",
      paste(available, collapse = ", "),
      call. = FALSE
    )
  }
  
  
  found[[1L]]
}


safe_mean <- function(x) {
  x <- x[is.finite(x)]
  
  
  if (length(x) == 0L) {
    return(NA_real_)
  }
  
  
  as.numeric(mean(x))
}


safe_max <- function(x) {
  x <- x[is.finite(x)]
  
  
  if (length(x) == 0L) {
    return(NA_real_)
  }
  
  
  as.numeric(max(x))
}


safe_sum <- function(x) {
  x <- x[is.finite(x)]
  
  
  if (length(x) == 0L) {
    return(NA_real_)
  }
  
  
  as.numeric(sum(x))
}


assign_season <- function(month) {
  factor(
    data.table::fcase(
      month %in% c(12L, 1L, 2L),
      "DJF",
      month %in% 3L:5L,
      "MAM",
      month %in% 6L:8L,
      "JJA",
      month %in% 9L:11L,
      "SON",
      default = NA_character_
    ),
    levels = c("DJF", "MAM", "JJA", "SON")
  )
}


complete_columns <- function(data, columns) {
  missing_columns <- setdiff(columns, names(data))
  
  
  if (length(missing_columns) > 0L) {
    stop(
      "Required eligibility columns are missing: ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }
  
  
  Reduce(`&`, lapply(columns, function(column_name) {
    is.finite(data[[column_name]])
  }))
}


# ============================================================
# Read validated inputs
# ============================================================

episodes <- data.table::as.data.table(arrow::read_parquet(episode_input_file))


monthly_indices <- data.table::as.data.table(arrow::read_parquet(monthly_index_file))


mjo_monthly <- data.table::as.data.table(arrow::read_parquet(mjo_monthly_file))


if (nrow(episodes) == 0L) {
  stop("Validated episode-level teleconnection product contains no rows.",
       call. = FALSE)
}


# ============================================================
# Validate the episode-level input from script 03
# ============================================================

required_episode_columns <- c(
  "episode_id",
  "episode_start_date",
  "episode_start_month",
  "episode_season",
  "modern_period",
  "response_duration_days",
  "response_unique_stations",
  "response_maximum_simultaneous_stations",
  "response_maximum_area_km2",
  "response_maximum_rainfall_mm",
  "response_maximum_threshold_ratio",
  "all_days_primary_coverage",
  "primary_analysis_period"
)


missing_episode_columns <- setdiff(required_episode_columns, names(episodes))


if (length(missing_episode_columns) > 0L) {
  stop(
    "Episode linkage product is missing required columns: ",
    paste(missing_episode_columns, collapse = ", "),
    call. = FALSE
  )
}


episodes[, `:=`(
  episode_id = as.character(episode_id),
  episode_start_date = as.Date(episode_start_date),
  episode_start_month = as.Date(episode_start_month)
)]


if (anyDuplicated(episodes$episode_id) > 0L) {
  stop("Episode linkage product contains duplicated episode identifiers.",
       call. = FALSE)
}


if (anyNA(episodes$episode_start_date) ||
    anyNA(episodes$episode_start_month)) {
  stop("Episode linkage product contains missing episode dates.",
       call. = FALSE)
}


if (!all(
  episodes$episode_start_date >= analysis_start_month &
  episodes$episode_start_date <=
  as.Date("2022-12-31")
)) {
  stop("Episode linkage product contains rows outside 1950-2022.",
       call. = FALSE)
}


# The script-03 product retains the frozen coverage indicators. The primary
# monthly panel uses the frozen primary-analysis episodes only. This should
# retain every linked episode in the current v1.0 catalogue, but the explicit
# filter guards against future source products containing sensitivity-only
# events.

primary_episodes <- episodes[primary_analysis_period %in% TRUE &
                               all_days_primary_coverage %in% TRUE]


if (nrow(primary_episodes) == 0L) {
  stop("No episodes satisfy the frozen primary rainfall-coverage definition.",
       call. = FALSE)
}


# ============================================================
# Aggregate episodes by onset month
#
# Occurrence and frequency responses are defined for all months.
# Event-characteristic responses are conditional on at least one episode.
# ============================================================

monthly_episode_summary <- primary_episodes[, .(
  episode_count =
    as.integer(.N),
  
  any_episode =
    TRUE,
  
  total_episode_duration_days =
    as.numeric(sum(response_duration_days)),
  
  mean_episode_duration_days =
    safe_mean(response_duration_days),
  
  maximum_episode_duration_days =
    safe_max(response_duration_days),
  
  mean_unique_stations =
    safe_mean(response_unique_stations),
  
  maximum_unique_stations =
    safe_max(response_unique_stations),
  
  mean_maximum_simultaneous_stations =
    safe_mean(response_maximum_simultaneous_stations),
  
  maximum_simultaneous_stations =
    safe_max(response_maximum_simultaneous_stations),
  
  mean_episode_area_km2 =
    safe_mean(response_maximum_area_km2),
  
  maximum_episode_area_km2 =
    safe_max(response_maximum_area_km2),
  
  summed_episode_area_km2 =
    safe_sum(response_maximum_area_km2),
  
  mean_maximum_rainfall_mm =
    safe_mean(response_maximum_rainfall_mm),
  
  maximum_rainfall_mm =
    safe_max(response_maximum_rainfall_mm),
  
  mean_maximum_threshold_ratio =
    safe_mean(response_maximum_threshold_ratio),
  
  maximum_threshold_ratio =
    safe_max(response_maximum_threshold_ratio)
), by = .(month_date = episode_start_month)]


data.table::setorder(monthly_episode_summary, month_date)


# ============================================================
# Build the complete zero-inclusive monthly calendar
# ============================================================

monthly_panel <- data.table::data.table(month_date = seq(analysis_start_month, analysis_end_month, by = "month"))


monthly_panel[, `:=`(year =
                       as.integer(format(month_date, "%Y")), month =
                       as.integer(format(month_date, "%m")))]


monthly_panel[, season :=
                assign_season(month)]


monthly_panel[, season_year :=
                year +
                as.integer(month == 12L)]


monthly_panel[, linear_time_years :=
                as.numeric(month_date -
                             analysis_start_month) /
                365.2425]


monthly_panel[, modern_period :=
                month_date >=
                modern_start_month]


monthly_panel <- monthly_episode_summary[monthly_panel, on = "month_date"]


# Genuine zero-event months receive zero occurrence/frequency quantities.
# Conditional event characteristics remain NA.

monthly_panel[is.na(episode_count), `:=`(
  episode_count = 0L,
  any_episode = FALSE,
  total_episode_duration_days = 0
)]


monthly_panel[, any_episode :=
                as.logical(any_episode)]


# ============================================================
# Attach validated monthly teleconnection covariates
# ============================================================

monthly_date_column <- resolve_column(c("date", "month_date"),
                                      names(monthly_indices),
                                      "monthly climate-index date")


monthly_indices[, month_date :=
                  as.Date(get(monthly_date_column))]


if (anyDuplicated(monthly_indices$month_date) > 0L) {
  stop("Monthly teleconnection table contains duplicated dates.",
       call. = FALSE)
}


monthly_index_join_columns <- setdiff(
  names(monthly_indices),
  c(monthly_date_column, "year", "month", "season", "season_year")
)


monthly_indices_for_join <- monthly_indices[, c(list(month_date = month_date), .SD), .SDcols = monthly_index_join_columns]


# Remove a duplicated month_date if it was included in .SD under a nonstandard
# source name.

monthly_indices_for_join <- monthly_indices_for_join[, !duplicated(names(monthly_indices_for_join)), with = FALSE]


monthly_panel <- monthly_indices_for_join[monthly_panel, on = "month_date"]


# ============================================================
# Attach validated monthly MJO summaries
# ============================================================

mjo_monthly_date_column <- resolve_column(c("month_date", "date"), names(mjo_monthly), "monthly MJO date")


mjo_monthly[, month_date :=
              as.Date(get(mjo_monthly_date_column))]


if (anyDuplicated(mjo_monthly$month_date) > 0L) {
  stop("Monthly MJO summary contains duplicated dates.", call. = FALSE)
}


mjo_join_columns <- setdiff(
  names(mjo_monthly),
  c(
    mjo_monthly_date_column,
    "year",
    "month",
    "season",
    "season_year"
  )
)


mjo_for_join <- mjo_monthly[, c(list(month_date = month_date), .SD), .SDcols = mjo_join_columns]


mjo_for_join <- mjo_for_join[, !duplicated(names(mjo_for_join)), with = FALSE]


monthly_panel <- mjo_for_join[monthly_panel, on = "month_date"]


# ============================================================
# Optional monthly rainfall-exposure integration
# ============================================================

rainfall_exposure_file <- rainfall_exposure_candidates[file.exists(rainfall_exposure_candidates)][1L]


rainfall_exposure_assumed <- TRUE


monthly_panel[, `:=`(
  rainfall_exposure_fraction = 1,
  rainfall_exposure_adequate = TRUE,
  rainfall_exposure_assumed = TRUE
)]


# Only integrate an exposure file when it is genuinely monthly. Annual
# products are deliberately not coerced into monthly exposure values.

if (length(rainfall_exposure_file) == 1L &&
    !is.na(rainfall_exposure_file) &&
    file.exists(rainfall_exposure_file)) {
  exposure_candidate <- data.table::as.data.table(arrow::read_parquet(rainfall_exposure_file))
  
  
  exposure_date_column <- resolve_column(
    c("month_date", "date"),
    names(exposure_candidate),
    "monthly rainfall exposure date",
    required = FALSE
  )
  
  
  exposure_fraction_column <- resolve_column(
    c(
      "rainfall_exposure_fraction",
      "exposure_fraction",
      "coverage_fraction",
      "monthly_coverage_fraction"
    ),
    names(exposure_candidate),
    "monthly rainfall exposure fraction",
    required = FALSE
  )
  
  
  if (!is.na(exposure_date_column) &&
      !is.na(exposure_fraction_column)) {
    exposure_monthly <- exposure_candidate[, .(month_date =
                                                 as.Date(get(exposure_date_column)),
                                               
                                               rainfall_exposure_fraction =
                                                 as.numeric(get(exposure_fraction_column)))]
    
    
    if (anyDuplicated(exposure_monthly$month_date) > 0L) {
      stop("Validated rainfall-exposure product contains duplicated months.",
           call. = FALSE)
    }
    
    
    monthly_panel[, c(
      "rainfall_exposure_fraction",
      "rainfall_exposure_adequate",
      "rainfall_exposure_assumed"
    ) := NULL]
    
    
    monthly_panel <- exposure_monthly[monthly_panel, on = "month_date"]
    
    
    monthly_panel[, `:=`(
      rainfall_exposure_adequate =
        is.finite(rainfall_exposure_fraction) &
        rainfall_exposure_fraction >=
        minimum_monthly_rainfall_exposure_fraction,
      
      rainfall_exposure_assumed =
        FALSE
    )]
    
    
    rainfall_exposure_assumed <- FALSE
    
  } else {
    warning(
      "The available rainfall-exposure product is not monthly or lacks a ",
      "usable exposure fraction. Monthly rainfall exposure is therefore ",
      "recorded as assumed complete for this checkpoint.",
      call. = FALSE
    )
  }
  
} else {
  warning(
    "No validated monthly rainfall-exposure product was found. The panel ",
    "retains an explicit rainfall_exposure_assumed = TRUE flag and assumes ",
    "adequate rainfall exposure within the frozen 1950-2022 baseline.",
    call. = FALSE
  )
}


# ============================================================
# Prespecified climate-state categories for descriptive auditing
#
# Regression models should use continuous standardised indices.
# ============================================================

monthly_panel[, enso_phase :=
                data.table::fcase(
                  z_lag0_nino34 <= -1,
                  "La_Nina_like",
                  z_lag0_nino34 >= 1,
                  "El_Nino_like",
                  is.finite(z_lag0_nino34),
                  "Neutral",
                  default = NA_character_
                )]


monthly_panel[, iod_phase :=
                data.table::fcase(
                  z_lag0_dmi <= -1,
                  "Negative_IOD_like",
                  z_lag0_dmi >= 1,
                  "Positive_IOD_like",
                  is.finite(z_lag0_dmi),
                  "Neutral",
                  default = NA_character_
                )]


monthly_panel[, sam_phase :=
                data.table::fcase(
                  z_lag0_sam_aao <= -1,
                  "Negative_SAM_like",
                  z_lag0_sam_aao >= 1,
                  "Positive_SAM_like",
                  is.finite(z_lag0_sam_aao),
                  "Neutral",
                  default = NA_character_
                )]


# ============================================================
# Prespecified model eligibility
# ============================================================

historical_primary_columns <- c("z_lag0_nino34", "z_lag0_dmi")


historical_soi_columns <- c("z_lag0_soi", "z_lag0_dmi")


modern_columns <- c("z_lag0_nino34", "z_lag0_dmi", "z_lag0_sam_aao")


monthly_mjo_columns <- intersect(
  c(
    "mean_rmm1",
    "mean_rmm2",
    "mean_amplitude",
    "active_day_fraction"
  ),
  names(monthly_panel)
)


if (length(monthly_mjo_columns) < 3L) {
  stop(
    "Monthly MJO summary does not contain the expected continuous fields. ",
    "Available columns: ",
    paste(names(monthly_panel), collapse = ", "),
    call. = FALSE
  )
}


monthly_panel[, occurrence_eligible_historical_enso_iod :=
                rainfall_exposure_adequate &
                complete_columns(.SD, historical_primary_columns), .SDcols = historical_primary_columns]


monthly_panel[, occurrence_eligible_historical_soi_iod :=
                rainfall_exposure_adequate &
                complete_columns(.SD, historical_soi_columns), .SDcols = historical_soi_columns]


monthly_panel[, occurrence_eligible_modern_enso_iod_sam :=
                modern_period &
                rainfall_exposure_adequate &
                complete_columns(.SD, modern_columns), .SDcols = modern_columns]


monthly_panel[, occurrence_eligible_modern_enso_iod_sam_mjo :=
                modern_period &
                rainfall_exposure_adequate &
                complete_columns(.SD, c(modern_columns, monthly_mjo_columns)), .SDcols = c(modern_columns, monthly_mjo_columns)]


# Conditional severity analyses require at least one episode in addition to
# the corresponding occurrence-model eligibility.

monthly_panel[, severity_eligible_historical_enso_iod :=
                occurrence_eligible_historical_enso_iod &
                episode_count > 0L]


monthly_panel[, severity_eligible_historical_soi_iod :=
                occurrence_eligible_historical_soi_iod &
                episode_count > 0L]


monthly_panel[, severity_eligible_modern_enso_iod_sam :=
                occurrence_eligible_modern_enso_iod_sam &
                episode_count > 0L]


monthly_panel[, severity_eligible_modern_enso_iod_sam_mjo :=
                occurrence_eligible_modern_enso_iod_sam_mjo &
                episode_count > 0L]


# ============================================================
# Validation gates
# ============================================================

expected_months <- as.integer(length(seq(
  analysis_start_month, analysis_end_month, by = "month"
)))


if (expected_months != 876L) {
  stop("Internal calendar expectation is not 876 months.", call. = FALSE)
}


if (nrow(monthly_panel) != expected_months) {
  stop("Monthly occurrence panel does not contain exactly 876 rows.",
       call. = FALSE)
}


if (data.table::uniqueN(monthly_panel$month_date) != expected_months) {
  stop("Monthly occurrence panel does not contain 876 unique months.",
       call. = FALSE)
}


if (min(monthly_panel$month_date) != analysis_start_month ||
    max(monthly_panel$month_date) != analysis_end_month) {
  stop("Monthly occurrence panel has incorrect date endpoints.",
       call. = FALSE)
}


if (any(monthly_panel$episode_count < 0L)) {
  stop("Monthly occurrence panel contains a negative episode count.",
       call. = FALSE)
}


if (any(monthly_panel$any_episode !=
        (monthly_panel$episode_count > 0L))) {
  stop("Monthly any_episode indicator is inconsistent with episode_count.",
       call. = FALSE)
}


if (sum(monthly_panel$episode_count) !=
    nrow(primary_episodes)) {
  stop(
    "Monthly episode counts do not reconstruct the primary episode table: ",
    sum(monthly_panel$episode_count),
    " versus ",
    nrow(primary_episodes),
    ".",
    call. = FALSE
  )
}


if (any(monthly_panel$episode_count == 0L &
        monthly_panel$total_episode_duration_days != 0)) {
  stop("A zero-event month has non-zero total episode duration.",
       call. = FALSE)
}


conditional_response_columns <- c(
  "mean_episode_duration_days",
  "maximum_episode_duration_days",
  "mean_unique_stations",
  "maximum_unique_stations",
  "mean_maximum_simultaneous_stations",
  "maximum_simultaneous_stations",
  "mean_episode_area_km2",
  "maximum_episode_area_km2",
  "summed_episode_area_km2",
  "mean_maximum_rainfall_mm",
  "maximum_rainfall_mm",
  "mean_maximum_threshold_ratio",
  "maximum_threshold_ratio"
)


for (column_name in conditional_response_columns) {
  if (any(monthly_panel$episode_count == 0L &
          !is.na(monthly_panel[[column_name]]))) {
    stop(
      "Zero-event months contain a non-missing conditional response: ",
      column_name,
      call. = FALSE
    )
  }
}


data.table::setorder(monthly_panel, month_date)


# ============================================================
# Audit summaries
# ============================================================

panel_validation <- data.table::data.table(
  metric = c(
    "Episode linkage input",
    "Source linked episodes",
    "Primary episodes retained",
    "Panel rows",
    "Unique months",
    "First month",
    "Last month",
    "Months with episodes",
    "Zero-event months",
    "Total reconstructed episodes",
    "Maximum monthly episode count",
    "Mean monthly episode count",
    "Rainfall exposure assumed",
    "Primary occurrence unit"
  ),
  
  value = c(
    episode_input_file,
    as.character(nrow(episodes)),
    as.character(nrow(primary_episodes)),
    as.character(nrow(monthly_panel)),
    as.character(data.table::uniqueN(monthly_panel$month_date)),
    as.character(min(monthly_panel$month_date)),
    as.character(max(monthly_panel$month_date)),
    as.character(sum(monthly_panel$episode_count > 0L)),
    as.character(sum(monthly_panel$episode_count == 0L)),
    as.character(sum(monthly_panel$episode_count)),
    as.character(max(monthly_panel$episode_count)),
    as.character(mean(monthly_panel$episode_count)),
    as.character(rainfall_exposure_assumed),
    "National calendar month"
  )
)


model_window_audit <- data.table::rbindlist(
  list(
    monthly_panel[, .(
      model_window = "historical_enso_iod",
      months = .N,
      occurrence_eligible_months =
        sum(occurrence_eligible_historical_enso_iod),
      severity_eligible_months =
        sum(severity_eligible_historical_enso_iod),
      episodes_in_eligible_months =
        sum(episode_count[occurrence_eligible_historical_enso_iod])
    )],
    
    monthly_panel[, .(
      model_window = "historical_soi_iod_sensitivity",
      months = .N,
      occurrence_eligible_months =
        sum(occurrence_eligible_historical_soi_iod),
      severity_eligible_months =
        sum(severity_eligible_historical_soi_iod),
      episodes_in_eligible_months =
        sum(episode_count[occurrence_eligible_historical_soi_iod])
    )],
    
    monthly_panel[modern_period %in% TRUE, .(
      model_window = "modern_enso_iod_sam",
      months = .N,
      occurrence_eligible_months =
        sum(occurrence_eligible_modern_enso_iod_sam),
      severity_eligible_months =
        sum(severity_eligible_modern_enso_iod_sam),
      episodes_in_eligible_months =
        sum(episode_count[occurrence_eligible_modern_enso_iod_sam])
    )],
    
    monthly_panel[modern_period %in% TRUE, .(
      model_window = "modern_enso_iod_sam_mjo",
      months = .N,
      occurrence_eligible_months =
        sum(occurrence_eligible_modern_enso_iod_sam_mjo),
      severity_eligible_months =
        sum(severity_eligible_modern_enso_iod_sam_mjo),
      episodes_in_eligible_months =
        sum(episode_count[occurrence_eligible_modern_enso_iod_sam_mjo])
    )]
  ),
  use.names = TRUE,
  fill = TRUE
)


seasonal_occurrence_audit <- monthly_panel[, .(
  months =
    as.integer(.N),
  
  months_with_episodes =
    as.integer(sum(any_episode)),
  
  zero_event_months =
    as.integer(sum(!any_episode)),
  
  total_episodes =
    as.integer(sum(episode_count)),
  
  mean_monthly_episode_count =
    as.numeric(mean(episode_count)),
  
  median_monthly_episode_count =
    as.numeric(median(episode_count)),
  
  maximum_monthly_episode_count =
    as.integer(max(episode_count))
), by = season]


data.table::setorder(seasonal_occurrence_audit, season)


phase_exposure_audit <- monthly_panel[occurrence_eligible_historical_enso_iod %in% TRUE, .(
  months =
    as.integer(.N),
  
  months_with_episodes =
    as.integer(sum(any_episode)),
  
  total_episodes =
    as.integer(sum(episode_count)),
  
  mean_monthly_episode_count =
    as.numeric(mean(episode_count)),
  
  mean_maximum_area_km2_conditional =
    safe_mean(maximum_episode_area_km2),
  
  mean_maximum_rainfall_mm_conditional =
    safe_mean(maximum_rainfall_mm),
  
  mean_maximum_threshold_ratio_conditional =
    safe_mean(maximum_threshold_ratio)
), by = .(season, enso_phase, iod_phase)]


response_availability <- data.table::data.table(
  response = c(
    "any_episode",
    "episode_count",
    "total_episode_duration_days",
    conditional_response_columns
  ),
  
  response_type = c(
    "binary_occurrence",
    "count_frequency",
    "monthly_burden",
    rep(
      "conditional_on_event",
      length(conditional_response_columns)
    )
  ),
  
  available_months = c(
    nrow(monthly_panel),
    nrow(monthly_panel),
    nrow(monthly_panel),
    vapply(conditional_response_columns, function(column_name) {
      sum(is.finite(monthly_panel[[column_name]]))
    }, integer(1))
  ),
  
  missing_months = c(
    0L,
    0L,
    0L,
    vapply(conditional_response_columns, function(column_name) {
      sum(!is.finite(monthly_panel[[column_name]]))
    }, integer(1))
  )
)


# ============================================================
# Save validated products
# ============================================================

arrow::write_parquet(monthly_panel, panel_output_file, compression = "zstd")


data.table::fwrite(
  monthly_panel,
  file.path(
    table_output_dir,
    "rainfall_monthly_occurrence_panel_v1.csv"
  )
)


data.table::fwrite(
  panel_validation,
  file.path(
    table_output_dir,
    "rainfall_occurrence_panel_validation_v1.csv"
  )
)


data.table::fwrite(
  model_window_audit,
  file.path(
    table_output_dir,
    "rainfall_occurrence_panel_model_window_audit_v1.csv"
  )
)


data.table::fwrite(
  seasonal_occurrence_audit,
  file.path(
    table_output_dir,
    "rainfall_occurrence_panel_seasonal_audit_v1.csv"
  )
)


data.table::fwrite(
  phase_exposure_audit,
  file.path(
    table_output_dir,
    "rainfall_occurrence_panel_phase_exposure_v1.csv"
  )
)


data.table::fwrite(
  response_availability,
  file.path(
    table_output_dir,
    "rainfall_occurrence_panel_response_availability_v1.csv"
  )
)


saveRDS(
  list(
    episode_input_file =
      episode_input_file,
    
    monthly_index_file =
      monthly_index_file,
    
    mjo_monthly_file =
      mjo_monthly_file,
    
    rainfall_exposure_file =
      if (exists("rainfall_exposure_file") &&
          length(rainfall_exposure_file) == 1L &&
          !is.na(rainfall_exposure_file)) {
        rainfall_exposure_file
      } else {
        NA_character_
      },
    
    configuration =
      list(
        analysis_start_month =
          analysis_start_month,
        
        analysis_end_month =
          analysis_end_month,
        
        modern_start_month =
          modern_start_month,
        
        minimum_monthly_rainfall_exposure_fraction =
          minimum_monthly_rainfall_exposure_fraction,
        
        primary_episode_definition =
          "P97.5 threshold with 200-km spatial connectivity",
        
        occurrence_unit =
          "National calendar month",
        
        episode_month_assignment =
          "Episode start month",
        
        zero_event_policy =
          "Occurrence counts set to zero; conditional severity remains NA"
      ),
    
    validation =
      panel_validation,
    
    model_window_audit =
      model_window_audit,
    
    seasonal_occurrence_audit =
      seasonal_occurrence_audit,
    
    phase_exposure_audit =
      phase_exposure_audit,
    
    response_availability =
      response_availability
  ),
  provenance_output_file,
  compress = "xz"
)


# ============================================================
# Console summary
# ============================================================

message("\n========================================")
message("COMPLETE RAINFALL OCCURRENCE PANEL BUILT")
message("========================================\n")

message("Panel validation:")
print(panel_validation)

message("\nModel-window audit:")
print(model_window_audit)

message("\nSeasonal occurrence audit:")
print(seasonal_occurrence_audit)

message("\nResponse availability:")
print(response_availability)

message("\nDescriptive ENSO-IOD monthly exposure:")
print(phase_exposure_audit)


if (rainfall_exposure_assumed) {
  message(
    "\nIMPORTANT: Monthly rainfall exposure was assumed adequate because no ",
    "usable validated monthly exposure product was available. This assumption ",
    "is recorded explicitly and must be resolved or justified before final ",
    "publication-level occurrence modelling."
  )
}
