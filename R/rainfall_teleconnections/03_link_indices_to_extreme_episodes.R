# ============================================================
# 03_link_indices_to_extreme_episodes.R
#
# Link the frozen Australian extreme-rainfall episode catalogue to
# validated teleconnection indices without reconstructing episodes or
# fitting statistical models.
#
# Scientific role:
#   - preserve the validated rainfall episode definitions;
#   - attach monthly ENSO, IOD, SOI and SAM state at episode onset;
#   - attach exact-date and antecedent MJO state;
#   - audit temporal coverage and climate-state exposure;
#   - create the validated episode-level input consumed by
#     04_build_complete_occurrence_panel.R and later severity models.
#
# Primary period: 1950-2022
# Modern multivariate period: 1979-2022
#
# No climate-index values are imputed.
# No rainfall-event definitions are changed.
# ============================================================


# ============================================================
# Configuration
# ============================================================

analysis_start_date <- as.Date("1950-01-01")
analysis_end_date <- as.Date("2022-12-31")
modern_start_date <- as.Date("1979-01-01")

minimum_mjo_antecedent_fraction <- 0.80
mjo_antecedent_windows_days <- c(7L, 14L, 30L)

monthly_index_file <- file.path(
  "data-derived",
  "rainfall_teleconnections",
  "climate_indices_monthly_lagged_wide_v1.parquet"
)

mjo_daily_file <- file.path("data-derived",
                            "rainfall_teleconnections",
                            "mjo_rmm_daily_validated_v1.parquet")

# ============================================================
# Frozen rainfall episode product
#
# This is the validated episode-level product from the rainfall
# extremes v1.0 baseline:
#
#   threshold: 97.5th percentile
#   spatial connection distance: 200 km
#   source coverage: 1950-2025
#
# The teleconnection analysis will retain only episodes beginning
# during 1950-2022 for primary inference.
# ============================================================

episode_input_file <- file.path(
  "data-derived",
  "rainfall",
  "spatial_extremes",
  "rainfall_spatial_extreme_episodes_p975_200km_1950_2025.parquet"
)


if (!file.exists(episode_input_file)) {
  stop("Frozen rainfall episode product not found: ",
       episode_input_file,
       call. = FALSE)
}


output_dir <- file.path("data-derived", "rainfall_teleconnections")

table_output_dir <- file.path("tables", "rainfall_teleconnections")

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

for (required_file in c(monthly_index_file, mjo_daily_file)) {
  if (!file.exists(required_file)) {
    stop("Required teleconnection input not found: ",
         required_file,
         call. = FALSE)
  }
}


# ============================================================
# Helpers
# ============================================================

resolve_column <- function(candidates, available, label, required = TRUE) {
  found <- candidates[candidates %in% available]
  
  if (length(found) == 0L) {
    if (!required)
      return(NA_character_)
    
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

assign_season <- function(month) {
  factor(
    data.table::fcase(
      month %in% c(12L, 1L, 2L),
      "DJF",
      month %in% 3:5,
      "MAM",
      month %in% 6:8,
      "JJA",
      month %in% 9:11,
      "SON",
      default = NA_character_
    ),
    levels = c("DJF", "MAM", "JJA", "SON")
  )
}

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L)
    return(NA_real_)
  as.numeric(mean(x))
}

safe_fraction_true <- function(x) {
  valid <- !is.na(x)
  if (!any(valid))
    return(NA_real_)
  as.numeric(mean(x[valid]))
}

safe_mode_integer <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L)
    return(NA_integer_)
  counts <- table(as.integer(x))
  as.integer(names(counts)[which.max(counts)])
}

normalise_episode_identifier <- function(x) {
  as.character(x)
}

# ============================================================
# Read frozen products
# ============================================================

message("Reading frozen rainfall episode product: ", episode_input_file)


episodes_raw <- data.table::as.data.table(arrow::read_parquet(episode_input_file))


monthly_indices <- data.table::as.data.table(arrow::read_parquet(monthly_index_file))


mjo_daily <- data.table::as.data.table(arrow::read_parquet(mjo_daily_file))


if (nrow(episodes_raw) == 0L) {
  stop("Frozen rainfall episode product contains no rows.", call. = FALSE)
}


# ============================================================
# Resolve and preserve the episode schema
# ============================================================

# ============================================================
# Validate the frozen rainfall episode schema
# ============================================================

required_episode_columns <- c(
  "episode_id",
  "start_date",
  "end_date",
  "duration_days",
  "active_days",
  "daily_cluster_count",
  "unique_stations_affected",
  "maximum_simultaneous_stations",
  "median_daily_cluster_stations",
  "maximum_cluster_area_km2",
  "peak_count_area_km2",
  "maximum_rainfall_mm",
  "maximum_threshold_ratio",
  "first_centroid_latitude",
  "first_centroid_longitude",
  "last_centroid_latitude",
  "last_centroid_longitude",
  "states_ever_affected",
  "all_days_primary_coverage",
  "all_days_strict_coverage",
  "primary_analysis_period",
  "sensitivity_analysis_period",
  "spatial_climate_period"
)


missing_episode_columns <- setdiff(required_episode_columns, names(episodes_raw))


if (length(missing_episode_columns) > 0L) {
  stop(
    "Frozen rainfall episode product is missing required columns: ",
    paste(missing_episode_columns, collapse = ", "),
    call. = FALSE
  )
}


if (nrow(episodes_raw) !=
    data.table::uniqueN(episodes_raw$episode_id)) {
  stop("Frozen rainfall episode product is not one row per episode.",
       call. = FALSE)
}


# ============================================================
# Preserve the validated rainfall episode definitions
# ============================================================

episodes <- data.table::copy(episodes_raw)


episodes[, `:=`(
  episode_id =
    as.character(episode_id),
  
  episode_start_date =
    as.Date(start_date),
  
  episode_end_date =
    as.Date(end_date)
)]


if (any(is.na(episodes$episode_start_date)) ||
    any(is.na(episodes$episode_end_date))) {
  stop("One or more frozen rainfall episodes have missing start or end dates.",
       call. = FALSE)
}


if (any(episodes$episode_end_date <
        episodes$episode_start_date)) {
  stop("One or more rainfall episodes end before they begin.", call. = FALSE)
}


# Verify the stored duration rather than redefining it.

episodes[, reconstructed_duration_days :=
           as.integer(episode_end_date -
                        episode_start_date) +
           1L]

if (anyNA(episodes$duration_days) ||
    anyNA(episodes$reconstructed_duration_days)) {
  stop("One or more rainfall episodes have missing duration information.",
       call. = FALSE)
}

if (any(episodes$duration_days !=
        episodes$reconstructed_duration_days,
        na.rm = TRUE)) {
  stop("Stored rainfall episode duration does not agree with start/end dates.",
       call. = FALSE)
}

# Primary teleconnection inference follows the frozen rainfall baseline
# through 2022. Later episodes remain in the original source product
# but are not silently incorporated into the primary teleconnection study.

episodes <- episodes[episode_start_date >=
                       as.Date("1950-01-01") &
                       episode_start_date <=
                       as.Date("2022-12-31")]


if (nrow(episodes) == 0L) {
  stop("No rainfall episodes remain in the prespecified 1950-2022 period.",
       call. = FALSE)
}


episodes[, `:=`(
  episode_year =
    as.integer(format(episode_start_date, "%Y")),
  
  episode_month =
    as.integer(format(episode_start_date, "%m")),
  
  episode_start_month =
    as.Date(format(episode_start_date, "%Y-%m-01")),
  
  episode_month_date =
    as.Date(format(episode_start_date, "%Y-%m-01")),
  
  episode_season_year =
    as.integer(format(episode_start_date, "%Y")) +
    as.integer(as.integer(format(
      episode_start_date, "%m"
    )) ==
      12L),
  
  modern_period =
    episode_start_date >=
    modern_start_date
)]


episodes[, episode_season :=
           data.table::fcase(
             episode_month %in%
               c(12L, 1L, 2L),
             "DJF",
             
             episode_month %in%
               3L:5L,
             "MAM",
             
             episode_month %in%
               6L:8L,
             "JJA",
             
             episode_month %in%
               9L:11L,
             "SON",
             
             default =
               NA_character_
           )]


# Canonical response aliases used only to make later teleconnection
# modelling code explicit. Original rainfall variables are retained.

episodes[, `:=`(
  response_duration_days =
    as.numeric(duration_days),
  
  response_unique_stations =
    as.numeric(unique_stations_affected),
  
  response_maximum_simultaneous_stations =
    as.numeric(maximum_simultaneous_stations),
  
  response_maximum_area_km2 =
    as.numeric(maximum_cluster_area_km2),
  
  response_maximum_rainfall_mm =
    as.numeric(maximum_rainfall_mm),
  
  response_maximum_threshold_ratio =
    as.numeric(maximum_threshold_ratio)
)]

# ============================================================
# Validate monthly and daily climate-index products
# ============================================================

monthly_date_col <- resolve_column(c("date", "month_date"),
                                   names(monthly_indices),
                                   "monthly climate-index date")

mjo_date_col <- resolve_column(c("date", "observation_date"),
                               names(mjo_daily),
                               "daily MJO date")

monthly_indices[, date := as.Date(get(monthly_date_col))]
mjo_daily[, date := as.Date(get(mjo_date_col))]

if (anyDuplicated(monthly_indices$date) > 0L) {
  stop("Monthly teleconnection table contains duplicated dates.",
       call. = FALSE)
}

if (anyDuplicated(mjo_daily$date) > 0L) {
  stop("Daily MJO table contains duplicated dates.", call. = FALSE)
}

required_monthly_columns <- c(
  paste0("z_lag", 0:3, "_nino34"),
  paste0("z_lag", 0:3, "_dmi"),
  paste0("z_lag", 0:3, "_soi"),
  paste0("z_lag", 0:3, "_sam_aao")
)

missing_monthly_columns <- setdiff(required_monthly_columns, names(monthly_indices))

if (length(missing_monthly_columns) > 0L) {
  stop(
    "Monthly teleconnection table is missing: ",
    paste(missing_monthly_columns, collapse = ", "),
    call. = FALSE
  )
}

required_mjo_columns <- c("rmm1", "rmm2", "phase", "amplitude", "active")

missing_mjo_columns <- setdiff(required_mjo_columns, names(mjo_daily))

if (length(missing_mjo_columns) > 0L) {
  stop("Daily MJO table is missing: ",
       paste(missing_mjo_columns, collapse = ", "),
       call. = FALSE)
}

if (!"phase_sin" %in% names(mjo_daily)) {
  mjo_daily[, phase_sin := sin(2 * pi * (phase - 1) / 8)]
}

if (!"phase_cos" %in% names(mjo_daily)) {
  mjo_daily[, phase_cos := cos(2 * pi * (phase - 1) / 8)]
}


# ============================================================
# Join monthly teleconnection state at episode onset
# ============================================================

monthly_join_columns <- setdiff(names(monthly_indices),
                                c("year", "month", "season", "season_year"))

monthly_for_join <- monthly_indices[, ..monthly_join_columns]

setnames(monthly_for_join, "date", "episode_start_month")

linked <- monthly_for_join[episodes, on = "episode_start_month"]

# Restore canonical name if data.table placed the join date first.
linked[, episode_start_month := as.Date(episode_start_month)]


# ============================================================
# Join exact-date MJO state
# ============================================================

mjo_onset <- mjo_daily[, .(
  episode_start_date =
    date,
  
  mjo_onset_rmm1 =
    as.numeric(rmm1),
  
  mjo_onset_rmm2 =
    as.numeric(rmm2),
  
  mjo_onset_phase =
    as.integer(phase),
  
  mjo_onset_amplitude =
    as.numeric(amplitude),
  
  mjo_onset_active =
    as.logical(active),
  
  mjo_onset_phase_sin =
    as.numeric(phase_sin),
  
  mjo_onset_phase_cos =
    as.numeric(phase_cos)
)]


linked <- mjo_onset[linked, on =
                      "episode_start_date"]


# ============================================================
# Antecedent MJO summaries
#
# Windows end on the day before episode onset. No event-day or post-onset
# information enters these summaries.
# ============================================================

data.table::setkey(mjo_daily, date)


antecedent_results <- vector("list", length =
                               nrow(linked) *
                               length(mjo_antecedent_windows_days))


result_index <- 0L


for (episode_row in
     seq_len(nrow(linked))) {
  event_start <-
    linked$episode_start_date[episode_row]
  
  
  for (window_days in
       mjo_antecedent_windows_days) {
    result_index <-
      result_index +
      1L
    
    
    window_end <-
      event_start -
      1L
    
    
    window_start <-
      event_start -
      window_days
    
    
    x <- mjo_daily[date >= window_start &
                     date <= window_end]
    
    
    observed_days <- sum(
      is.finite(x$rmm1) &
        is.finite(x$rmm2) &
        is.finite(x$amplitude) &
        !is.na(x$active)
    )
    
    
    antecedent_results[[result_index]] <- data.table::data.table(
      episode_id =
        linked$episode_id[episode_row],
      
      window_days =
        as.integer(window_days),
      
      antecedent_first_date =
        window_start,
      
      antecedent_last_date =
        window_end,
      
      expected_days =
        as.integer(window_days),
      
      observed_days =
        as.integer(observed_days),
      
      coverage_fraction =
        as.numeric(observed_days /
                     window_days),
      
      mean_rmm1 =
        safe_mean(x$rmm1),
      
      mean_rmm2 =
        safe_mean(x$rmm2),
      
      mean_amplitude =
        safe_mean(x$amplitude),
      
      active_fraction =
        safe_fraction_true(x$active),
      
      dominant_phase =
        safe_mode_integer(x$phase[x$active %in%
                                    TRUE]),
      
      adequate_coverage =
        observed_days /
        window_days >=
        minimum_mjo_antecedent_fraction
    )
  }
}


antecedent_long <- data.table::rbindlist(antecedent_results, use.names =
                                           TRUE, fill =
                                           TRUE)


antecedent_wide <- data.table::dcast(
  antecedent_long,
  episode_id ~ window_days,
  value.var = c(
    "observed_days",
    "coverage_fraction",
    "mean_rmm1",
    "mean_rmm2",
    "mean_amplitude",
    "active_fraction",
    "dominant_phase",
    "adequate_coverage"
  ),
  sep =
    "_days_"
)


data.table::setnames(
  antecedent_wide,
  old =
    names(antecedent_wide),
  new =
    gsub("_days_", "_", names(antecedent_wide), fixed =
           TRUE)
)


antecedent_value_columns <- setdiff(names(antecedent_wide), "episode_id")


data.table::setnames(
  antecedent_wide,
  antecedent_value_columns,
  paste0("mjo_antecedent_", antecedent_value_columns)
)


linked <- antecedent_wide[linked, on =
                            "episode_id"]


# ============================================================
# Prespecified model-window eligibility
# ============================================================

complete_columns <- function(data, columns) {
  Reduce(`&`, lapply(columns, function(z)
    is.finite(data[[z]])))
}

historical_primary_columns <- c("z_lag0_nino34", "z_lag0_dmi")
historical_soi_columns <- c("z_lag0_soi", "z_lag0_dmi")
modern_columns <- c("z_lag0_nino34", "z_lag0_dmi", "z_lag0_sam_aao")

linked[, eligible_historical_enso_iod :=
         complete_columns(.SD, historical_primary_columns), .SDcols = historical_primary_columns]

linked[, eligible_historical_soi_iod :=
         complete_columns(.SD, historical_soi_columns), .SDcols = historical_soi_columns]

linked[, eligible_modern_enso_iod_sam :=
         modern_period &
         complete_columns(.SD, modern_columns), .SDcols = modern_columns]

linked[, eligible_modern_enso_iod_sam_mjo_onset :=
         modern_period &
         complete_columns(.SD,
                          c(
                            modern_columns,
                            "mjo_onset_rmm1",
                            "mjo_onset_rmm2",
                            "mjo_onset_amplitude"
                          )), .SDcols = c(modern_columns,
                                          "mjo_onset_rmm1",
                                          "mjo_onset_rmm2",
                                          "mjo_onset_amplitude")]

for (window_days in mjo_antecedent_windows_days) {
  coverage_column <- paste0("mjo_antecedent_adequate_coverage_", window_days)
  
  eligibility_column <- paste0("eligible_modern_enso_iod_sam_mjo_antecedent_",
                               window_days,
                               "d")
  
  linked[, (eligibility_column) :=
           modern_period &
           eligible_modern_enso_iod_sam &
           get(coverage_column) %in% TRUE]
}


# ============================================================
# Descriptive climate-state categories
#
# These are for exposure summaries only. Regression models should use
# continuous standardised indices.
# ============================================================

linked[, enso_phase := data.table::fcase(
  z_lag0_nino34 <= -1,
  "La_Nina_like",
  z_lag0_nino34 >= 1,
  "El_Nino_like",
  is.finite(z_lag0_nino34),
  "Neutral",
  default = NA_character_
)]

linked[, iod_phase := data.table::fcase(
  z_lag0_dmi <= -1,
  "Negative_IOD_like",
  z_lag0_dmi >= 1,
  "Positive_IOD_like",
  is.finite(z_lag0_dmi),
  "Neutral",
  default = NA_character_
)]

linked[, sam_phase := data.table::fcase(
  z_lag0_sam_aao <= -1,
  "Negative_SAM_like",
  z_lag0_sam_aao >= 1,
  "Positive_SAM_like",
  is.finite(z_lag0_sam_aao),
  "Neutral",
  default = NA_character_
)]

linked[, mjo_onset_state := data.table::fcase(
  !is.finite(mjo_onset_amplitude),
  NA_character_,
  mjo_onset_active %in% FALSE,
  "Inactive",
  mjo_onset_active %in% TRUE,
  paste0("Active_phase_", mjo_onset_phase),
  default = NA_character_
)]


# ============================================================
# Validation gates
# ============================================================

if (nrow(linked) != nrow(episodes)) {
  stop(
    "Episode linkage changed the row count: ",
    nrow(episodes),
    " input episodes versus ",
    nrow(linked),
    " linked rows.",
    call. = FALSE
  )
}


if (anyDuplicated(linked$episode_id) >
    0L) {
  stop("Linked episode product contains duplicated episode identifiers.",
       call. = FALSE)
}


if (!all(
  linked$episode_start_date >=
  analysis_start_date &
  linked$episode_start_date <=
  analysis_end_date
)) {
  stop("Linked episodes fall outside the frozen 1950-2022 period.",
       call. = FALSE)
}


if (any(
  linked$eligible_modern_enso_iod_sam_mjo_onset &
  !linked$eligible_modern_enso_iod_sam,
  na.rm = TRUE
)) {
  stop("MJO-onset eligibility is inconsistent with modern monthly eligibility.",
       call. = FALSE)
}


# ============================================================
# Audit summaries
# ============================================================

linkage_validation <- data.table::data.table(
  metric = c(
    "Frozen rainfall episode file",
    "Source episode rows",
    "Episodes retained for 1950-2022",
    "Linked episode rows",
    "Unique episode identifiers",
    "Episode analysis unit",
    "First episode start",
    "Last episode start",
    "Episodes 1979-2022",
    "Primary ENSO index",
    "Alternative ENSO index",
    "MJO antecedent coverage threshold"
  ),
  
  value = c(
    episode_input_file,
    as.character(nrow(episodes_raw)),
    as.character(nrow(episodes)),
    as.character(nrow(linked)),
    as.character(data.table::uniqueN(linked$episode_id)),
    "National spatial episode defined at P97.5 and 200-km connectivity",
    as.character(min(linked$episode_start_date)),
    as.character(max(linked$episode_start_date)),
    as.character(sum(linked$modern_period)),
    "nino34",
    "soi",
    as.character(minimum_mjo_antecedent_fraction)
  )
)


coverage_audit <- linked[, .(
  episodes =
    as.integer(.N),
  
  historical_enso_iod_complete =
    as.integer(sum(eligible_historical_enso_iod)),
  
  historical_soi_iod_complete =
    as.integer(sum(eligible_historical_soi_iod)),
  
  modern_enso_iod_sam_complete =
    as.integer(sum(eligible_modern_enso_iod_sam)),
  
  modern_mjo_onset_complete =
    as.integer(sum(eligible_modern_enso_iod_sam_mjo_onset)),
  
  modern_mjo_antecedent_7d_complete =
    as.integer(sum(
      eligible_modern_enso_iod_sam_mjo_antecedent_7d
    )),
  
  modern_mjo_antecedent_14d_complete =
    as.integer(sum(
      eligible_modern_enso_iod_sam_mjo_antecedent_14d
    )),
  
  modern_mjo_antecedent_30d_complete =
    as.integer(sum(
      eligible_modern_enso_iod_sam_mjo_antecedent_30d
    ))
), by =
  episode_season]


phase_exposure_audit <- linked[eligible_historical_enso_iod ==
                                 TRUE, .(
                                   episodes =
                                     as.integer(.N),
                                   
                                   mean_duration_days =
                                     safe_mean(response_duration_days),
                                   
                                   mean_unique_stations =
                                     safe_mean(response_unique_stations),
                                   
                                   mean_maximum_simultaneous_stations =
                                     safe_mean(response_maximum_simultaneous_stations),
                                   
                                   mean_maximum_area_km2 =
                                     safe_mean(response_maximum_area_km2),
                                   
                                   mean_maximum_rainfall_mm =
                                     safe_mean(response_maximum_rainfall_mm),
                                   
                                   mean_maximum_threshold_ratio =
                                     safe_mean(response_maximum_threshold_ratio)
                                 ), by = .(episode_season, enso_phase, iod_phase)]


mjo_phase_exposure_audit <- linked[eligible_modern_enso_iod_sam_mjo_onset ==
                                     TRUE, .(
                                       episodes =
                                         as.integer(.N),
                                       
                                       mean_duration_days =
                                         safe_mean(response_duration_days),
                                       
                                       mean_unique_stations =
                                         safe_mean(response_unique_stations),
                                       
                                       mean_maximum_area_km2 =
                                         safe_mean(response_maximum_area_km2),
                                       
                                       mean_maximum_rainfall_mm =
                                         safe_mean(response_maximum_rainfall_mm),
                                       
                                       mean_maximum_threshold_ratio =
                                         safe_mean(response_maximum_threshold_ratio)
                                     ), by = .(episode_season, mjo_onset_state)]


response_availability <- data.table::data.table(
  response = c(
    "duration_days",
    "unique_stations_affected",
    "maximum_simultaneous_stations",
    "maximum_cluster_area_km2",
    "maximum_rainfall_mm",
    "maximum_threshold_ratio"
  ),
  
  source_column = c(
    "duration_days",
    "unique_stations_affected",
    "maximum_simultaneous_stations",
    "maximum_cluster_area_km2",
    "maximum_rainfall_mm",
    "maximum_threshold_ratio"
  ),
  
  canonical_column = c(
    "response_duration_days",
    "response_unique_stations",
    "response_maximum_simultaneous_stations",
    "response_maximum_area_km2",
    "response_maximum_rainfall_mm",
    "response_maximum_threshold_ratio"
  ),
  
  available_values = c(
    sum(is.finite(linked$response_duration_days)),
    sum(is.finite(linked$response_unique_stations)),
    sum(is.finite(
      linked$response_maximum_simultaneous_stations
    )),
    sum(is.finite(linked$response_maximum_area_km2)),
    sum(is.finite(linked$response_maximum_rainfall_mm)),
    sum(is.finite(
      linked$response_maximum_threshold_ratio
    ))
  ),
  
  missing_values = c(
    sum(!is.finite(linked$response_duration_days)),
    sum(!is.finite(linked$response_unique_stations)),
    sum(!is.finite(
      linked$response_maximum_simultaneous_stations
    )),
    sum(!is.finite(linked$response_maximum_area_km2)),
    sum(!is.finite(linked$response_maximum_rainfall_mm)),
    sum(!is.finite(
      linked$response_maximum_threshold_ratio
    ))
  )
)


antecedent_coverage_audit <- antecedent_long[, .(
  episodes =
    as.integer(.N),
  
  complete_windows =
    as.integer(sum(adequate_coverage)),
  
  median_observed_days =
    as.numeric(median(observed_days)),
  
  minimum_observed_days =
    as.integer(min(observed_days)),
  
  median_coverage_fraction =
    as.numeric(median(coverage_fraction)),
  
  minimum_coverage_fraction =
    as.numeric(min(coverage_fraction))
), by =
  window_days]


# ============================================================
# Save validated products
# ============================================================

write_parquet(
  linked,
  file.path(
    output_dir,
    "rainfall_episodes_with_teleconnections_v1.parquet"
  ),
  compression = "zstd"
)

write_parquet(
  antecedent_long,
  file.path(
    output_dir,
    "rainfall_episode_mjo_antecedent_windows_v1.parquet"
  ),
  compression = "zstd"
)

fwrite(
  linkage_validation,
  file.path(
    table_output_dir,
    "rainfall_episode_teleconnection_linkage_validation_v1.csv"
  )
)

fwrite(
  coverage_audit,
  file.path(
    table_output_dir,
    "rainfall_episode_teleconnection_coverage_audit_v1.csv"
  )
)

fwrite(
  phase_exposure_audit,
  file.path(
    table_output_dir,
    "rainfall_episode_enso_iod_exposure_audit_v1.csv"
  )
)

fwrite(
  mjo_phase_exposure_audit,
  file.path(
    table_output_dir,
    "rainfall_episode_mjo_phase_exposure_audit_v1.csv"
  )
)

fwrite(
  antecedent_coverage_audit,
  file.path(
    table_output_dir,
    "rainfall_episode_mjo_antecedent_coverage_audit_v1.csv"
  )
)

fwrite(
  response_availability,
  file.path(
    table_output_dir,
    "rainfall_episode_response_availability_v1.csv"
  )
)

saveRDS(
  list(
    episode_input_file =
      episode_input_file,
    
    monthly_index_file =
      monthly_index_file,
    
    mjo_daily_file =
      mjo_daily_file,
    
    rainfall_episode_definition =
      list(
        threshold_percentile =
          97.5,
        
        spatial_connection_distance_km =
          200,
        
        source_period =
          "1950-2025",
        
        primary_teleconnection_period =
          "1950-2022",
        
        episode_assignment =
          "Episode teleconnection exposure defined at episode start date"
      ),
    
    configuration =
      list(
        analysis_start_date =
          analysis_start_date,
        
        analysis_end_date =
          analysis_end_date,
        
        modern_start_date =
          modern_start_date,
        
        primary_enso_index =
          "nino34",
        
        alternative_enso_index =
          "soi",
        
        monthly_lags =
          0:3,
        
        mjo_antecedent_windows_days =
          mjo_antecedent_windows_days,
        
        minimum_mjo_antecedent_fraction =
          minimum_mjo_antecedent_fraction
      ),
    
    frozen_episode_schema =
      list(
        episode_id =
          "episode_id",
        
        start_date =
          "start_date",
        
        end_date =
          "end_date",
        
        duration_days =
          "duration_days",
        
        active_days =
          "active_days",
        
        daily_cluster_count =
          "daily_cluster_count",
        
        unique_stations_affected =
          "unique_stations_affected",
        
        maximum_simultaneous_stations =
          "maximum_simultaneous_stations",
        
        median_daily_cluster_stations =
          "median_daily_cluster_stations",
        
        maximum_cluster_area_km2 =
          "maximum_cluster_area_km2",
        
        peak_count_area_km2 =
          "peak_count_area_km2",
        
        maximum_rainfall_mm =
          "maximum_rainfall_mm",
        
        maximum_threshold_ratio =
          "maximum_threshold_ratio",
        
        first_centroid_latitude =
          "first_centroid_latitude",
        
        first_centroid_longitude =
          "first_centroid_longitude",
        
        last_centroid_latitude =
          "last_centroid_latitude",
        
        last_centroid_longitude =
          "last_centroid_longitude",
        
        states_ever_affected =
          "states_ever_affected",
        
        station_numbers_ever =
          "station_numbers_ever",
        
        all_days_primary_coverage =
          "all_days_primary_coverage",
        
        all_days_strict_coverage =
          "all_days_strict_coverage",
        
        primary_analysis_period =
          "primary_analysis_period",
        
        sensitivity_analysis_period =
          "sensitivity_analysis_period",
        
        spatial_climate_period =
          "spatial_climate_period"
      ),
    
    canonical_teleconnection_responses =
      list(
        duration_days =
          "response_duration_days",
        
        unique_stations_affected =
          "response_unique_stations",
        
        maximum_simultaneous_stations =
          "response_maximum_simultaneous_stations",
        
        maximum_area_km2 =
          "response_maximum_area_km2",
        
        maximum_rainfall_mm =
          "response_maximum_rainfall_mm",
        
        maximum_threshold_ratio =
          "response_maximum_threshold_ratio"
      ),
    
    validation =
      linkage_validation,
    
    coverage_audit =
      coverage_audit,
    
    antecedent_coverage_audit =
      antecedent_coverage_audit,
    
    response_availability =
      response_availability
  ),
  
  file.path(
    output_dir,
    "rainfall_episode_teleconnection_linkage_provenance_v1.rds"
  ),
  
  compress =
    "xz"
)

# ============================================================
# Console summary
# ============================================================

message("\n========================================")
message("RAINFALL EPISODES LINKED TO TELECONNECTIONS")
message("========================================\n")

message("Linkage validation:")
print(linkage_validation)

message("\nResponse availability:")
print(response_availability)

message("\nCoverage by episode-start season:")
print(coverage_audit)

message("\nMJO antecedent-window coverage:")
print(antecedent_coverage_audit)

message("\nDescriptive ENSO-IOD episode exposure:")
print(phase_exposure_audit)

message("\nDescriptive MJO-onset episode exposure:")
print(mjo_phase_exposure_audit)
