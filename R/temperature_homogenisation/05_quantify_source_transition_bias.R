# ============================================================
# 05_quantify_source_transition_bias.R
#
# Quantify the bias introduced when successive source-station
# records are concatenated without homogenisation.
#
# For each documented ACORN source-station transition, compare the
# local pre/post change in the raw composite with the corresponding
# pre/post change in the homogenised series.
#
# The primary transition estimand is:
#
#   raw_splice_artifact_c =
#     (raw_post - raw_pre) - (hom_post - hom_pre)
#
# Positive values mean that naive stitching introduces an artificial
# warming step. Negative values mean that naive stitching introduces
# an artificial cooling step.
#
# Equivalently:
#
#   homogenisation_correction_c = -raw_splice_artifact_c
#
# The script does not assume that every homogenisation adjustment was
# caused by a site transition. It quantifies transition-associated
# changes only; the full raw-versus-homogenised trend effect remains the
# total homogenisation effect.
# ============================================================


# ============================================================
# Configuration
# ============================================================

paired_annual_file <- file.path(
  "data-derived",
  "temperature_homogenisation",
  "temperature_raw_homogenised_paired_annual_v2.3.parquet"
)

primary_sites_file <- file.path(
  "data-derived",
  "acorn",
  "acorn_primary_sites_v2.3.parquet"
)

station_trends_file <- file.path(
  "data-derived",
  "temperature_homogenisation",
  "temperature_paired_station_trends.parquet"
)

output_dir <- file.path(
  "data-derived",
  "temperature_homogenisation"
)

table_output_dir <- file.path(
  "tables",
  "temperature_homogenisation"
)

window_years <- 5L
minimum_valid_years_each_side <- 4L
negligible_step_threshold_c <- 0.10
primary_trend_period_id <- "1910_2021"


# ============================================================
# Packages and inputs
# ============================================================

required_packages <- c(
  "data.table",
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
library(arrow)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_output_dir, recursive = TRUE, showWarnings = FALSE)

required_files <- c(
  paired_annual_file,
  primary_sites_file,
  station_trends_file
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0L) {
  stop(
    "Missing required input files:\n",
    paste(missing_files, collapse = "\n"),
    call. = FALSE
  )
}


# ============================================================
# Read and validate inputs
# ============================================================

annual <- as.data.table(
  read_parquet(paired_annual_file)
)

primary_sites <- as.data.table(
  read_parquet(primary_sites_file)
)

station_trends <- as.data.table(
  read_parquet(station_trends_file)
)

required_annual_columns <- c(
  "acorn_station_number",
  "station_name",
  "year",
  "tmax_annual_raw",
  "tmax_annual_hom",
  "tmin_annual_raw",
  "tmin_annual_hom",
  "tmean_annual_raw",
  "tmean_annual_hom"
)

required_primary_columns <- c(
  "acorn_station_number",
  "primary_site_order",
  "source_station_number",
  "start_date",
  "end_date"
)

required_trend_columns <- c(
  "acorn_station_number",
  "station_name",
  "element",
  "period_id",
  "eligible",
  "raw_trend_c_per_decade",
  "hom_trend_c_per_decade",
  "trend_difference_c_per_decade"
)

for (check in list(
  list(data = annual, required = required_annual_columns, label = "paired annual file"),
  list(data = primary_sites, required = required_primary_columns, label = "primary-sites file"),
  list(data = station_trends, required = required_trend_columns, label = "station-trends file")
)) {
  missing_columns <- setdiff(check$required, names(check$data))
  
  if (length(missing_columns) > 0L) {
    stop(
      check$label,
      " is missing required columns: ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }
}

annual[, acorn_station_number := as.character(acorn_station_number)]
primary_sites[, acorn_station_number := as.character(acorn_station_number)]
primary_sites[, source_station_number := as.character(source_station_number)]
station_trends[, acorn_station_number := as.character(acorn_station_number)]

if (anyDuplicated(annual[, .(acorn_station_number, year)]) > 0L) {
  stop(
    "Paired annual input contains duplicated ACORN station-year rows.",
    call. = FALSE
  )
}

if (anyDuplicated(primary_sites[, .(acorn_station_number, primary_site_order)]) > 0L) {
  stop(
    "Primary-sites input contains duplicated ACORN/order rows.",
    call. = FALSE
  )
}


# ============================================================
# Canonical station names
# ============================================================

station_names <- annual[
  !is.na(station_name) & nzchar(station_name),
  .N,
  by = .(acorn_station_number, station_name)
][
  order(acorn_station_number, -N, station_name)
][
  , .SD[1L],
  by = acorn_station_number
][
  , .(acorn_station_number, station_name)
]


# ============================================================
# Construct source-station transition inventory
#
# A transition occurs at the start of every primary-site segment after
# the first segment for an ACORN location.
# ============================================================

setorder(
  primary_sites,
  acorn_station_number,
  primary_site_order
)

primary_sites[
  ,
  `:=`(
    previous_source_station_number = shift(source_station_number),
    previous_primary_site_order = shift(primary_site_order),
    previous_start_date = shift(start_date),
    previous_end_date = shift(end_date)
  ),
  by = acorn_station_number
]

transition_inventory <- primary_sites[
  primary_site_order > min(primary_site_order),
  .(
    acorn_station_number,
    previous_primary_site_order,
    new_primary_site_order = primary_site_order,
    old_source_station_number = previous_source_station_number,
    new_source_station_number = source_station_number,
    old_source_start_date = previous_start_date,
    old_source_end_date = previous_end_date,
    transition_date = start_date,
    new_source_end_date = end_date
  ),
  by = acorn_station_number
]

transition_inventory <- station_names[
  transition_inventory,
  on = "acorn_station_number"
]

transition_inventory[
  ,
  `:=`(
    transition_year = as.integer(format(transition_date, "%Y")),
    pre_start_year = as.integer(format(transition_date, "%Y")) - window_years,
    pre_end_year = as.integer(format(transition_date, "%Y")) - 1L,
    post_start_year = as.integer(format(transition_date, "%Y")) + 1L,
    post_end_year = as.integer(format(transition_date, "%Y")) + window_years
  )
]

transition_inventory[
  ,
  transition_id := sprintf(
    "%s_T%02d_%s",
    acorn_station_number,
    new_primary_site_order,
    format(transition_date, "%Y%m%d")
  )
]

setcolorder(
  transition_inventory,
  c(
    "transition_id",
    "acorn_station_number",
    "station_name",
    "transition_date",
    "transition_year",
    "old_source_station_number",
    "new_source_station_number",
    "previous_primary_site_order",
    "new_primary_site_order",
    "old_source_start_date",
    "old_source_end_date",
    "new_source_end_date",
    "pre_start_year",
    "pre_end_year",
    "post_start_year",
    "post_end_year"
  )
)

expected_transitions <- nrow(primary_sites) - uniqueN(primary_sites$acorn_station_number)

if (nrow(transition_inventory) != expected_transitions) {
  stop(
    "Transition inventory count is inconsistent. Expected ",
    expected_transitions,
    " but found ",
    nrow(transition_inventory),
    ".",
    call. = FALSE
  )
}


# ============================================================
# Convert paired annual temperatures to long form
# ============================================================

annual_long <- rbindlist(
  list(
    annual[, .(
      acorn_station_number,
      station_name,
      year,
      element = "tmax",
      raw_value = tmax_annual_raw,
      hom_value = tmax_annual_hom
    )],
    
    annual[, .(
      acorn_station_number,
      station_name,
      year,
      element = "tmin",
      raw_value = tmin_annual_raw,
      hom_value = tmin_annual_hom
    )],
    
    annual[, .(
      acorn_station_number,
      station_name,
      year,
      element = "tmean",
      raw_value = tmean_annual_raw,
      hom_value = tmean_annual_hom
    )]
  ),
  use.names = TRUE
)

annual_long[
  ,
  adjustment_value := hom_value - raw_value
]


# ============================================================
# Quantify local pre/post transition effects
#
# The transition year is excluded because mid-year transitions can mix
# old and new source sites within one annual mean.
# ============================================================

transition_effect_list <- vector(
  "list",
  nrow(transition_inventory) * 3L
)

result_index <- 0L

for (transition_row in seq_len(nrow(transition_inventory))) {
  transition <- transition_inventory[transition_row]
  
  for (selected_element in c("tmax", "tmin", "tmean")) {
    result_index <- result_index + 1L
    
    dat <- annual_long[
      acorn_station_number == transition$acorn_station_number &
        element == selected_element &
        year >= transition$pre_start_year &
        year <= transition$post_end_year &
        year != transition$transition_year
    ]
    
    pre <- dat[
      year >= transition$pre_start_year &
        year <= transition$pre_end_year &
        is.finite(raw_value) &
        is.finite(hom_value)
    ]
    
    post <- dat[
      year >= transition$post_start_year &
        year <= transition$post_end_year &
        is.finite(raw_value) &
        is.finite(hom_value)
    ]
    
    pre_years <- nrow(pre)
    post_years <- nrow(post)
    
    eligible_transition <-
      pre_years >= minimum_valid_years_each_side &
      post_years >= minimum_valid_years_each_side
    
    raw_pre_mean <- if (pre_years > 0L) mean(pre$raw_value) else NA_real_
    raw_post_mean <- if (post_years > 0L) mean(post$raw_value) else NA_real_
    hom_pre_mean <- if (pre_years > 0L) mean(pre$hom_value) else NA_real_
    hom_post_mean <- if (post_years > 0L) mean(post$hom_value) else NA_real_
    adjustment_pre_mean <- if (pre_years > 0L) mean(pre$adjustment_value) else NA_real_
    adjustment_post_mean <- if (post_years > 0L) mean(post$adjustment_value) else NA_real_
    
    raw_local_step <- raw_post_mean - raw_pre_mean
    hom_local_step <- hom_post_mean - hom_pre_mean
    
    raw_splice_artifact <- raw_local_step - hom_local_step
    homogenisation_correction <- adjustment_post_mean - adjustment_pre_mean
    
    identity_error <- raw_splice_artifact + homogenisation_correction
    
    transition_effect_list[[result_index]] <- data.table(
      transition_id = transition$transition_id,
      acorn_station_number = transition$acorn_station_number,
      station_name = transition$station_name,
      element = selected_element,
      transition_date = transition$transition_date,
      transition_year = transition$transition_year,
      old_source_station_number = transition$old_source_station_number,
      new_source_station_number = transition$new_source_station_number,
      pre_start_year = transition$pre_start_year,
      pre_end_year = transition$pre_end_year,
      post_start_year = transition$post_start_year,
      post_end_year = transition$post_end_year,
      pre_valid_years = as.integer(pre_years),
      post_valid_years = as.integer(post_years),
      eligible_transition = eligible_transition,
      raw_pre_mean_c = raw_pre_mean,
      raw_post_mean_c = raw_post_mean,
      hom_pre_mean_c = hom_pre_mean,
      hom_post_mean_c = hom_post_mean,
      adjustment_pre_mean_c = adjustment_pre_mean,
      adjustment_post_mean_c = adjustment_post_mean,
      raw_local_step_c = raw_local_step,
      hom_local_step_c = hom_local_step,
      raw_splice_artifact_c = raw_splice_artifact,
      homogenisation_correction_c = homogenisation_correction,
      correction_identity_error_c = identity_error
    )
  }
}

transition_effects <- rbindlist(
  transition_effect_list,
  use.names = TRUE,
  fill = TRUE
)

setorder(
  transition_effects,
  transition_date,
  acorn_station_number,
  element
)

maximum_identity_error <- transition_effects[
  eligible_transition == TRUE,
  max(abs(correction_identity_error_c), na.rm = TRUE)
]

if (!is.finite(maximum_identity_error) || maximum_identity_error > 1e-10) {
  stop(
    "Transition correction identity failed. Maximum error = ",
    maximum_identity_error,
    call. = FALSE
  )
}

transition_effects[
  ,
  splice_effect_direction := fcase(
    !eligible_transition,
    "insufficient_window_data",
    
    raw_splice_artifact_c > negligible_step_threshold_c,
    "raw_stitch_artificially_warmer",
    
    raw_splice_artifact_c < -negligible_step_threshold_c,
    "raw_stitch_artificially_cooler",
    
    default = "small_splice_effect"
  )
]


# ============================================================
# Join primary-period station trend effects
# ============================================================

primary_station_trends <- station_trends[
  period_id == primary_trend_period_id &
    eligible == TRUE,
  .(
    acorn_station_number,
    element,
    raw_trend_c_per_decade,
    hom_trend_c_per_decade,
    trend_difference_c_per_decade
  )
]

transition_effects <- primary_station_trends[
  transition_effects,
  on = .(acorn_station_number, element)
]


# ============================================================
# Summaries
# ============================================================

transition_distribution_summary <- transition_effects[
  eligible_transition == TRUE,
  .(
    eligible_transitions = as.integer(.N),
    median_raw_splice_artifact_c = median(raw_splice_artifact_c),
    median_absolute_raw_splice_artifact_c = median(abs(raw_splice_artifact_c)),
    q10_raw_splice_artifact_c = as.numeric(quantile(raw_splice_artifact_c, 0.10)),
    q25_raw_splice_artifact_c = as.numeric(quantile(raw_splice_artifact_c, 0.25)),
    q75_raw_splice_artifact_c = as.numeric(quantile(raw_splice_artifact_c, 0.75)),
    q90_raw_splice_artifact_c = as.numeric(quantile(raw_splice_artifact_c, 0.90)),
    maximum_absolute_raw_splice_artifact_c = max(abs(raw_splice_artifact_c)),
    artificially_warmer_transitions = sum(raw_splice_artifact_c > negligible_step_threshold_c),
    artificially_cooler_transitions = sum(raw_splice_artifact_c < -negligible_step_threshold_c),
    small_effect_transitions = sum(abs(raw_splice_artifact_c) <= negligible_step_threshold_c),
    proportion_artificially_warmer = mean(raw_splice_artifact_c > negligible_step_threshold_c),
    proportion_artificially_cooler = mean(raw_splice_artifact_c < -negligible_step_threshold_c)
  ),
  by = element
]

station_transition_summary <- transition_effects[
  eligible_transition == TRUE,
  .(
    source_transitions = as.integer(.N),
    median_splice_artifact_c = median(raw_splice_artifact_c),
    median_absolute_splice_artifact_c = median(abs(raw_splice_artifact_c)),
    largest_absolute_splice_artifact_c = max(abs(raw_splice_artifact_c)),
    sum_signed_splice_artifacts_c = sum(raw_splice_artifact_c),
    artificially_warmer_transitions = sum(raw_splice_artifact_c > negligible_step_threshold_c),
    artificially_cooler_transitions = sum(raw_splice_artifact_c < -negligible_step_threshold_c),
    raw_trend_c_per_decade = unique(raw_trend_c_per_decade)[1L],
    hom_trend_c_per_decade = unique(hom_trend_c_per_decade)[1L],
    trend_difference_c_per_decade = unique(trend_difference_c_per_decade)[1L]
  ),
  by = .(
    acorn_station_number,
    station_name,
    element
  )
]

station_transition_relationship <- station_transition_summary[
  is.finite(trend_difference_c_per_decade),
  .(
    stations = as.integer(.N),
    correlation_signed_sum_vs_trend_difference = cor(
      sum_signed_splice_artifacts_c,
      trend_difference_c_per_decade,
      use = "complete.obs"
    ),
    correlation_largest_absolute_step_vs_absolute_trend_effect = cor(
      largest_absolute_splice_artifact_c,
      abs(trend_difference_c_per_decade),
      use = "complete.obs"
    )
  ),
  by = element
]

transition_eligibility_summary <- transition_effects[
  ,
  .(
    transitions = as.integer(.N),
    eligible_transitions = as.integer(sum(eligible_transition)),
    insufficient_transitions = as.integer(sum(!eligible_transition)),
    median_pre_valid_years = median(pre_valid_years),
    median_post_valid_years = median(post_valid_years)
  ),
  by = element
]

largest_transition_effects <- transition_effects[
  eligible_transition == TRUE
][
  order(element, -abs(raw_splice_artifact_c))
][
  ,
  head(.SD, 20L),
  by = element
]

transition_year_summary <- transition_effects[
  eligible_transition == TRUE,
  .(
    transitions = as.integer(.N),
    median_splice_artifact_c = median(raw_splice_artifact_c),
    median_absolute_splice_artifact_c = median(abs(raw_splice_artifact_c))
  ),
  by = .(
    element,
    transition_decade = (transition_year %/% 10L) * 10L
  )
]

setorder(transition_distribution_summary, element)
setorder(station_transition_summary, element, acorn_station_number)
setorder(station_transition_relationship, element)
setorder(transition_eligibility_summary, element)
setorder(transition_year_summary, element, transition_decade)


# ============================================================
# Save validated products
# ============================================================

write_parquet(
  transition_effects,
  file.path(
    output_dir,
    "temperature_source_transition_effects_v2.3.parquet"
  ),
  compression = "zstd"
)

write_parquet(
  station_transition_summary,
  file.path(
    output_dir,
    "temperature_source_transition_station_summary_v2.3.parquet"
  ),
  compression = "zstd"
)

fwrite(
  transition_inventory,
  file.path(
    table_output_dir,
    "temperature_source_transition_inventory_v2.3.csv"
  )
)

fwrite(
  transition_effects,
  file.path(
    table_output_dir,
    "temperature_source_transition_effects_v2.3.csv"
  )
)

fwrite(
  transition_distribution_summary,
  file.path(
    table_output_dir,
    "temperature_source_transition_distribution_summary_v2.3.csv"
  )
)

fwrite(
  station_transition_summary,
  file.path(
    table_output_dir,
    "temperature_source_transition_station_summary_v2.3.csv"
  )
)

fwrite(
  station_transition_relationship,
  file.path(
    table_output_dir,
    "temperature_source_transition_relationship_v2.3.csv"
  )
)

fwrite(
  transition_eligibility_summary,
  file.path(
    table_output_dir,
    "temperature_source_transition_eligibility_v2.3.csv"
  )
)

fwrite(
  largest_transition_effects,
  file.path(
    table_output_dir,
    "temperature_source_transition_largest_effects_v2.3.csv"
  )
)

fwrite(
  transition_year_summary,
  file.path(
    table_output_dir,
    "temperature_source_transition_decade_summary_v2.3.csv"
  )
)

saveRDS(
  list(
    configuration = list(
      window_years = window_years,
      minimum_valid_years_each_side = minimum_valid_years_each_side,
      negligible_step_threshold_c = negligible_step_threshold_c,
      primary_trend_period_id = primary_trend_period_id
    ),
    maximum_correction_identity_error_c = maximum_identity_error,
    transition_count = nrow(transition_inventory)
  ),
  file.path(
    output_dir,
    "temperature_source_transition_analysis_v2.3.rds"
  ),
  compress = "xz"
)


# ============================================================
# Console summary
# ============================================================

message("\n========================================")
message("SOURCE-STATION TRANSITION BIAS COMPLETE")
message("========================================\n")

message("Transition inventory:")
print(
  transition_inventory[
    ,
    .(
      transitions = .N,
      locations_with_transitions = uniqueN(acorn_station_number),
      first_transition = min(transition_date),
      last_transition = max(transition_date)
    )
  ]
)

message("\nEligibility summary:")
print(transition_eligibility_summary)

message("\nTransition-effect distribution:")
print(transition_distribution_summary)

message("\nRelationship to 1910-2021 station trend effects:")
print(station_transition_relationship)

message("\nLargest 20 eligible splice effects per element:")
print(
  largest_transition_effects[
    ,
    .(
      element,
      transition_id,
      station_name,
      transition_date,
      old_source_station_number,
      new_source_station_number,
      raw_local_step_c,
      hom_local_step_c,
      raw_splice_artifact_c,
      homogenisation_correction_c,
      trend_difference_c_per_decade
    )
  ]
)

message("\nMaximum correction identity error:")
print(maximum_identity_error)
