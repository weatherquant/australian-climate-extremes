# ============================================================
# 07_link_adjustments_to_station_history.R
#
# Link independently derived ACORN source-station transitions and
# five-year raw splice artefacts to the official ACORN-SAT v2.3
# breakpoint and adjustment metadata.
#
# Key principles:
#   1. Source transitions and splice artefacts were derived independently
#      in 05_quantify_source_transition_bias.R.
#   2. Official adjustment metadata was faithfully ingested in
#      06_ingest_acorn_adjustment_metadata.R.
#   3. Exact-date linkage is primary. Wider windows are descriptive.
#   4. Implemented and non-significant breakpoints remain distinct.
#   5. Multiple official records at one station/element/date are retained.
#   6. Spike corrections are not treated as the primary sustained
#      transition adjustment when a non-spike record is available.
#
# Sign convention:
#   raw_splice_artifact_c = raw local step - homogenised local step
#
# Official adjustment_size_c is compared directly with
# raw_splice_artifact_c. In ACORN metadata, the published adjustment size
# describes the correction applied to the earlier segment, so the same
# sign is expected for a sustained transition-associated correction.
# ============================================================


# ============================================================
# Configuration
# ============================================================

transition_effects_file <- file.path(
  "data-derived",
  "temperature_homogenisation",
  "temperature_source_transition_effects_v2.3.parquet"
)

official_adjustments_file <- file.path(
  "data-derived",
  "temperature_homogenisation",
  "acorn_official_adjustment_metadata_v2.3.parquet"
)

output_dir <- file.path("data-derived", "temperature_homogenisation")

table_output_dir <- file.path("tables", "temperature_homogenisation")

matching_windows_days <- c(
  exact = 0L,
  days_31 = 31L,
  days_183 = 183L,
  days_365 = 365L
)

primary_match_window_days <- 0L
maximum_link_window_days <- 365L
negligible_size_threshold_c <- 0.10
minimum_pairs_for_correlation <- 5L


# ============================================================
# Packages and input checks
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

required_files <- c(transition_effects_file, official_adjustments_file)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0L) {
  stop("Missing required input files:\n",
       paste(missing_files, collapse = "\n"),
       call. = FALSE)
}


# ============================================================
# Read and validate inputs
# ============================================================

transition_effects <- as.data.table(read_parquet(transition_effects_file))

official_adjustments <- as.data.table(read_parquet(official_adjustments_file))

required_transition_columns <- c(
  "transition_id",
  "acorn_station_number",
  "station_name",
  "element",
  "transition_date",
  "old_source_station_number",
  "new_source_station_number",
  "eligible_transition",
  "raw_splice_artifact_c",
  "homogenisation_correction_c",
  "trend_difference_c_per_decade"
)

required_adjustment_columns <- c(
  "adjustment_id",
  "adjustment_record_number",
  "acorn_station_number",
  "element",
  "breakpoint_date",
  "breakpoint_status",
  "cause_original",
  "cause_category",
  "adjustment_size_c",
  "monthly_method",
  "spike",
  "reference_period_1",
  "reference_period_2",
  "comments"
)

missing_transition_columns <- setdiff(required_transition_columns, names(transition_effects))

missing_adjustment_columns <- setdiff(required_adjustment_columns, names(official_adjustments))

if (length(missing_transition_columns) > 0L) {
  stop(
    "Transition effects are missing required columns: ",
    paste(missing_transition_columns, collapse = ", "),
    call. = FALSE
  )
}

if (length(missing_adjustment_columns) > 0L) {
  stop(
    "Official adjustments are missing required columns: ",
    paste(missing_adjustment_columns, collapse = ", "),
    call. = FALSE
  )
}

transition_effects[, acorn_station_number := as.character(acorn_station_number)]
transition_effects[, element := as.character(element)]
transition_effects[, transition_date := as.Date(transition_date)]

official_adjustments[, acorn_station_number := as.character(acorn_station_number)]
official_adjustments[, element := as.character(element)]
official_adjustments[, breakpoint_date := as.Date(breakpoint_date)]

if (anyDuplicated(transition_effects[, .(transition_id, element)]) > 0L) {
  stop("Transition effects contain duplicated transition/element rows.",
       call. = FALSE)
}

if (anyDuplicated(official_adjustments$adjustment_id) > 0L) {
  stop("Official adjustment identifiers are not unique.", call. = FALSE)
}

# Official metadata exists for Tmax and Tmin only.
transition_analysis <- transition_effects[element %in% c("tmax", "tmin")]

if (nrow(transition_analysis) != 190L) {
  warning(
    "Expected 190 transition-element rows (95 transitions x 2 elements), found ",
    nrow(transition_analysis),
    "."
  )
}


# ============================================================
# Build every candidate link within +/-365 days
# ============================================================

transition_core <- transition_analysis[, .(
  transition_id,
  acorn_station_number,
  station_name,
  element,
  transition_date,
  old_source_station_number,
  new_source_station_number,
  eligible_transition,
  raw_splice_artifact_c,
  homogenisation_correction_c,
  trend_difference_c_per_decade
)]

candidate_links <- official_adjustments[transition_core, on = .(acorn_station_number, element), allow.cartesian = TRUE, nomatch = 0L]

candidate_links[, date_difference_days :=
                  as.integer(breakpoint_date - transition_date)]

candidate_links[, absolute_date_difference_days :=
                  abs(date_difference_days)]

candidate_links <- candidate_links[absolute_date_difference_days <= maximum_link_window_days]

candidate_links[, `:=`(
  exact_date_match =
    absolute_date_difference_days == 0L,
  
  within_31_days =
    absolute_date_difference_days <= 31L,
  
  within_183_days =
    absolute_date_difference_days <= 183L,
  
  within_365_days =
    absolute_date_difference_days <= 365L,
  
  implemented =
    breakpoint_status == "implemented",
  
  non_significant =
    breakpoint_status == "non_significant",
  
  non_spike_record =
    is.na(spike) |
    spike == FALSE,
  
  transition_related_cause =
    cause_category %in% c("move_or_relocation", "merge_or_composite_change"),
  
  overlap_or_parallel_evidence =
    cause_category == "merge_or_composite_change" |
    grepl("overlap|parallel", comments, ignore.case = TRUE)
)]

candidate_links[is.na(overlap_or_parallel_evidence), overlap_or_parallel_evidence := FALSE]

# Comparison diagnostics. These are meaningful only for implemented,
# eligible records with finite values.
candidate_links[, `:=`(
  expected_sign_agreement =
    is.finite(adjustment_size_c) &
    is.finite(raw_splice_artifact_c) &
    sign(adjustment_size_c) == sign(raw_splice_artifact_c),
  
  size_difference_c =
    adjustment_size_c - raw_splice_artifact_c,
  
  absolute_size_difference_c =
    abs(adjustment_size_c - raw_splice_artifact_c),
  
  size_ratio =
    data.table::fifelse(
      is.finite(raw_splice_artifact_c) &
        abs(raw_splice_artifact_c) > 1e-8,
      adjustment_size_c / raw_splice_artifact_c,
      NA_real_
    )
)]

setorder(
  candidate_links,
  transition_id,
  element,
  absolute_date_difference_days,-implemented,-non_spike_record,
  adjustment_record_number
)

# ============================================================
# Select one deterministic primary official record per transition
#
# Selection priority:
#   1. smallest absolute date difference;
#   2. implemented before non-significant at the same distance;
#   3. non-spike before spike at the same date/status;
#   4. documented move/merge before other causes;
#   5. published within-breakpoint record number.
#
# All candidate records remain in candidate_links. The selected record
# is only a compact summary for transition-level reporting.
# ============================================================

# ============================================================
# Rank candidate official records within each transition/element
#
# Priority:
#   1. closest breakpoint date
#   2. implemented before non-significant
#   3. sustained before spike
#   4. move/merge before another cause
#   5. lowest official within-breakpoint record number
# ============================================================

data.table::setorder(
  candidate_links,
  transition_id,
  element,
  absolute_date_difference_days,-implemented,-non_spike_record,-transition_related_cause,
  adjustment_record_number
)


candidate_links[, selection_rank :=
                  seq_len(.N), by = .(transition_id, element)]

selected_links <- candidate_links[selection_rank == 1L]

if (anyDuplicated(selected_links[, .(transition_id, element)]) > 0L) {
  stop(
    "Primary adjustment selection did not produce unique transition-element rows.",
    call. = FALSE
  )
}


# ============================================================
# Transition-level linkage table, including unmatched transitions
# ============================================================

selected_fields <- selected_links[, .(
  transition_id,
  element,
  selected_adjustment_id = adjustment_id,
  selected_breakpoint_date = breakpoint_date,
  selected_date_difference_days = date_difference_days,
  selected_absolute_date_difference_days = absolute_date_difference_days,
  selected_breakpoint_status = breakpoint_status,
  selected_cause_original = cause_original,
  selected_cause_category = cause_category,
  selected_adjustment_size_c = adjustment_size_c,
  selected_monthly_method = monthly_method,
  selected_spike = spike,
  selected_reference_period_1 = reference_period_1,
  selected_reference_period_2 = reference_period_2,
  selected_comments = comments,
  selected_transition_related_cause = transition_related_cause,
  selected_overlap_or_parallel_evidence = overlap_or_parallel_evidence,
  selected_expected_sign_agreement = expected_sign_agreement,
  selected_size_difference_c = size_difference_c,
  selected_absolute_size_difference_c = absolute_size_difference_c,
  selected_size_ratio = size_ratio
)]

transition_linkage <- selected_fields[transition_analysis, on = .(transition_id, element)]

# Counts of all official records around each transition.
link_counts <- candidate_links[, .(
  official_records_within_365_days = as.integer(.N),
  implemented_within_365_days = as.integer(sum(implemented)),
  non_significant_within_365_days = as.integer(sum(non_significant)),
  exact_official_records = as.integer(sum(exact_date_match)),
  exact_implemented_records = as.integer(sum(exact_date_match &
                                               implemented)),
  exact_non_significant_records = as.integer(sum(exact_date_match &
                                                   non_significant)),
  implemented_within_31_days = as.integer(sum(within_31_days &
                                                implemented)),
  implemented_within_183_days = as.integer(sum(within_183_days &
                                                 implemented)),
  implemented_within_365_days_check = as.integer(sum(within_365_days &
                                                       implemented)),
  move_or_merge_records_within_365_days = as.integer(sum(transition_related_cause))
), by = .(transition_id, element)]

transition_linkage <- link_counts[transition_linkage, on = .(transition_id, element)]

count_columns <- c(
  "official_records_within_365_days",
  "implemented_within_365_days",
  "non_significant_within_365_days",
  "exact_official_records",
  "exact_implemented_records",
  "exact_non_significant_records",
  "implemented_within_31_days",
  "implemented_within_183_days",
  "implemented_within_365_days_check",
  "move_or_merge_records_within_365_days"
)

for (column_name in count_columns) {
  set(
    transition_linkage,
    i = which(is.na(transition_linkage[[column_name]])),
    j = column_name,
    value = 0L
  )
}

transition_linkage[, match_class :=
                     fcase(
                       exact_implemented_records > 0L,
                       "exact_implemented",
                       
                       exact_non_significant_records > 0L,
                       "exact_non_significant",
                       
                       implemented_within_31_days > 0L,
                       "implemented_within_31_days",
                       
                       implemented_within_183_days > 0L,
                       "implemented_within_183_days",
                       
                       implemented_within_365_days > 0L,
                       "implemented_within_365_days",
                       
                       non_significant_within_365_days > 0L,
                       "non_significant_within_365_days",
                       
                       default = "no_official_breakpoint_within_365_days"
                     )]

transition_linkage[, primary_exact_match :=
                     match_class %in% c("exact_implemented", "exact_non_significant")]

transition_linkage[, selected_record_is_implemented :=
                     selected_breakpoint_status == "implemented"]

setorder(transition_linkage,
         transition_date,
         acorn_station_number,
         element)


# ============================================================
# Matching rates by window and status
# ============================================================

window_summary_list <- vector("list", length(matching_windows_days) * 2L)

summary_index <- 0L

for (window_name in names(matching_windows_days)) {
  window_days <- matching_windows_days[[window_name]]
  
  for (status_name in c("implemented", "non_significant")) {
    summary_index <- summary_index + 1L
    
    matched_keys <- unique(candidate_links[absolute_date_difference_days <= window_days &
                                             breakpoint_status == status_name, .(transition_id, element)])
    
    window_summary_list[[summary_index]] <- transition_analysis[, .(
      transition_elements = as.integer(.N),
      eligible_transition_elements = as.integer(sum(eligible_transition)),
      matched_transition_elements = as.integer(sum(
        paste(transition_id, element) %in%
          paste(matched_keys$transition_id, matched_keys$element)
      )),
      matched_eligible_transition_elements = as.integer(sum(
        eligible_transition &
          paste(transition_id, element) %in%
          paste(matched_keys$transition_id, matched_keys$element)
      ))
    ), by = element][, `:=`(
      breakpoint_status = status_name,
      window_name = window_name,
      window_days = as.integer(window_days),
      match_fraction =
        matched_transition_elements / transition_elements,
      eligible_match_fraction =
        matched_eligible_transition_elements /
        eligible_transition_elements
    )]
  }
}

window_match_summary <- rbindlist(window_summary_list, use.names = TRUE, fill = TRUE)

setcolorder(
  window_match_summary,
  c(
    "window_name",
    "window_days",
    "breakpoint_status",
    "element",
    "transition_elements",
    "eligible_transition_elements",
    "matched_transition_elements",
    "matched_eligible_transition_elements",
    "match_fraction",
    "eligible_match_fraction"
  )
)

setorder(window_match_summary, window_days, breakpoint_status, element)


# ============================================================
# Exact-date implemented linkage diagnostics
# ============================================================

exact_implemented_all <- candidate_links[exact_date_match == TRUE &
                                           implemented == TRUE &
                                           eligible_transition == TRUE &
                                           is.finite(raw_splice_artifact_c) &
                                           is.finite(adjustment_size_c)]

# Primary magnitude comparison excludes explicitly flagged spike records.
exact_implemented_sustained <- exact_implemented_all[non_spike_record == TRUE]

# When multiple sustained records remain at one transition/date, retain
# every record in the all-links output but use the lowest published record
# number for compact pair-level summaries.
setorder(exact_implemented_sustained,
         transition_id,
         element,
         adjustment_record_number)

exact_implemented_primary <- exact_implemented_sustained[, .SD[1L], by = .(transition_id, element)]

safe_correlation <- function(x, y) {
  valid <- is.finite(x) & is.finite(y)
  
  if (sum(valid) < minimum_pairs_for_correlation) {
    return(NA_real_)
  }
  
  as.numeric(cor(x[valid], y[valid]))
}

exact_link_summary <- exact_implemented_primary[, .(
  linked_pairs = as.integer(.N),
  sign_agreement_pairs = as.integer(sum(expected_sign_agreement)),
  sign_agreement_fraction = as.numeric(mean(expected_sign_agreement)),
  median_raw_splice_artifact_c = as.numeric(median(raw_splice_artifact_c)),
  median_official_adjustment_size_c = as.numeric(median(adjustment_size_c)),
  median_absolute_raw_splice_artifact_c = as.numeric(median(abs(
    raw_splice_artifact_c
  ))),
  median_absolute_official_adjustment_size_c = as.numeric(median(abs(adjustment_size_c))),
  median_absolute_size_difference_c = as.numeric(median(absolute_size_difference_c)),
  pearson_correlation = safe_correlation(raw_splice_artifact_c, adjustment_size_c),
  spearman_correlation = if (.N >= minimum_pairs_for_correlation) {
    as.numeric(
      cor(
        raw_splice_artifact_c,
        adjustment_size_c,
        method = "spearman",
        use = "complete.obs"
      )
    )
  } else {
    NA_real_
  }
), by = element]

exact_link_cause_summary <- exact_implemented_primary[, .(
  linked_pairs = as.integer(.N),
  sign_agreement_fraction = as.numeric(mean(expected_sign_agreement)),
  median_raw_splice_artifact_c = as.numeric(median(raw_splice_artifact_c)),
  median_official_adjustment_size_c = as.numeric(median(adjustment_size_c)),
  median_absolute_raw_splice_artifact_c = as.numeric(median(abs(
    raw_splice_artifact_c
  ))),
  median_absolute_official_adjustment_size_c = as.numeric(median(abs(adjustment_size_c))),
  median_absolute_size_difference_c = as.numeric(median(absolute_size_difference_c)),
  overlap_or_parallel_records = as.integer(sum(overlap_or_parallel_evidence))
), by = .(element, cause_category)]

setorder(exact_link_summary, element)
setorder(exact_link_cause_summary, element, -linked_pairs)


# ============================================================
# Implemented versus non-significant comparison at source transitions
# ============================================================

transition_status_summary <- transition_linkage[eligible_transition == TRUE, .(
  transition_elements = as.integer(.N),
  median_absolute_splice_artifact_c = as.numeric(median(abs(
    raw_splice_artifact_c
  ))),
  q25_absolute_splice_artifact_c = as.numeric(quantile(abs(
    raw_splice_artifact_c
  ), 0.25)),
  q75_absolute_splice_artifact_c = as.numeric(quantile(abs(
    raw_splice_artifact_c
  ), 0.75)),
  median_trend_difference_c_per_decade = as.numeric(median(trend_difference_c_per_decade, na.rm = TRUE))
), by = .(element, match_class)]

setorder(transition_status_summary, element, match_class)

# Exact-date control: compare independent splice artefact magnitude among
# transitions with implemented, non-significant, or no exact breakpoint.
transition_linkage[, exact_status_group :=
                     fcase(
                       exact_implemented_records > 0L,
                       "implemented_exact",
                       
                       exact_non_significant_records > 0L,
                       "non_significant_exact",
                       
                       default = "no_exact_breakpoint"
                     )]

exact_status_control <- transition_linkage[eligible_transition == TRUE, .(
  transition_elements = as.integer(.N),
  median_splice_artifact_c = as.numeric(median(raw_splice_artifact_c)),
  median_absolute_splice_artifact_c = as.numeric(median(abs(
    raw_splice_artifact_c
  ))),
  q10_absolute_splice_artifact_c = as.numeric(quantile(abs(
    raw_splice_artifact_c
  ), 0.10)),
  q90_absolute_splice_artifact_c = as.numeric(quantile(abs(
    raw_splice_artifact_c
  ), 0.90)),
  material_splice_fraction = as.numeric(mean(
    abs(raw_splice_artifact_c) > negligible_size_threshold_c
  ))
), by = .(element, exact_status_group)]

setorder(exact_status_control, element, exact_status_group)


# ============================================================
# Parallel/overlap and merge diagnostics
# ============================================================

parallel_overlap_summary <- exact_implemented_primary[, .(
  linked_pairs = as.integer(.N),
  median_absolute_splice_artifact_c = as.numeric(median(abs(
    raw_splice_artifact_c
  ))),
  median_absolute_official_adjustment_size_c = as.numeric(median(abs(adjustment_size_c))),
  sign_agreement_fraction = as.numeric(mean(expected_sign_agreement))
), by = .(element, overlap_or_parallel_evidence)]

setorder(parallel_overlap_summary,
         element,-overlap_or_parallel_evidence)


# ============================================================
# Save outputs
# ============================================================

write_parquet(
  candidate_links,
  file.path(
    output_dir,
    "temperature_transition_adjustment_candidate_links_v2.3.parquet"
  ),
  compression = "zstd"
)

write_parquet(
  transition_linkage,
  file.path(
    output_dir,
    "temperature_transition_adjustment_linkage_v2.3.parquet"
  ),
  compression = "zstd"
)

write_parquet(
  exact_implemented_primary,
  file.path(
    output_dir,
    "temperature_transition_exact_implemented_links_v2.3.parquet"
  ),
  compression = "zstd"
)

fwrite(
  transition_linkage,
  file.path(
    table_output_dir,
    "temperature_transition_adjustment_linkage_v2.3.csv"
  )
)

fwrite(
  window_match_summary,
  file.path(
    table_output_dir,
    "temperature_transition_adjustment_window_summary_v2.3.csv"
  )
)

fwrite(
  exact_implemented_primary,
  file.path(
    table_output_dir,
    "temperature_transition_exact_implemented_links_v2.3.csv"
  )
)

fwrite(
  exact_link_summary,
  file.path(
    table_output_dir,
    "temperature_transition_exact_link_summary_v2.3.csv"
  )
)

fwrite(
  exact_link_cause_summary,
  file.path(
    table_output_dir,
    "temperature_transition_exact_link_cause_summary_v2.3.csv"
  )
)

fwrite(
  transition_status_summary,
  file.path(
    table_output_dir,
    "temperature_transition_match_class_summary_v2.3.csv"
  )
)

fwrite(
  exact_status_control,
  file.path(
    table_output_dir,
    "temperature_transition_exact_status_control_v2.3.csv"
  )
)

fwrite(
  parallel_overlap_summary,
  file.path(
    table_output_dir,
    "temperature_transition_parallel_overlap_summary_v2.3.csv"
  )
)

saveRDS(
  list(
    configuration = list(
      matching_windows_days = matching_windows_days,
      primary_match_window_days = primary_match_window_days,
      maximum_link_window_days = maximum_link_window_days,
      negligible_size_threshold_c = negligible_size_threshold_c,
      primary_comparison = paste(
        "exact-date implemented, eligible, non-spike official record",
        "versus independently derived raw splice artefact"
      )
    ),
    counts = list(
      transition_element_rows = nrow(transition_analysis),
      candidate_links = nrow(candidate_links),
      exact_implemented_all_records = nrow(exact_implemented_all),
      exact_implemented_primary_pairs = nrow(exact_implemented_primary)
    )
  ),
  file.path(
    output_dir,
    "temperature_transition_adjustment_linkage_analysis_v2.3.rds"
  ),
  compress = "xz"
)


# ============================================================
# Console summary
# ============================================================

message("\n========================================")
message("ACORN ADJUSTMENTS LINKED TO STATION HISTORY")
message("========================================\n")

message("Window match summary:")
print(window_match_summary)

message("\nExact-date implemented linkage summary:")
print(exact_link_summary)

message("\nExact-date linkage by official cause:")
print(exact_link_cause_summary)

message("\nImplemented versus non-significant exact-date control:")
print(exact_status_control)

message("\nParallel/overlap evidence summary:")
print(parallel_overlap_summary)

message("\nSelected transition linkage preview:")
print(transition_linkage[, .(
  transition_id,
  station_name,
  element,
  transition_date,
  old_source_station_number,
  new_source_station_number,
  eligible_transition,
  raw_splice_artifact_c,
  match_class,
  selected_breakpoint_date,
  selected_breakpoint_status,
  selected_cause_original,
  selected_adjustment_size_c,
  selected_expected_sign_agreement,
  selected_overlap_or_parallel_evidence
)][order(element, -abs(raw_splice_artifact_c))][1:min(40L, .N)])
