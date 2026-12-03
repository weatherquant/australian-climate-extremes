# 04_validate_abares_forecast_benchmark.R
# Compare ex-post outcome definitions and audit ABARES forecast skill.
# Run from repository root after scripts 01-03.

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
})

root <- file.path('data-derived', 'agricultural_forecasting')
out <- file.path('tables', 'agricultural_forecasting')
dir.create(out, recursive = TRUE, showWarnings = FALSE)

read_dt <- function(stem) {
  path <- file.path(root, paste0(stem, '.parquet'))
  if (!file.exists(path))
    stop('Missing input: ', path)
  as.data.table(arrow::read_parquet(path))
}

forecast <- read_dt('abares_crop_forecast_vintages_v1')
revision <- read_dt('abares_crop_outcome_revision_history_v1')
maturity <- read_dt('abares_crop_outcome_maturity_audit_v1')
forecast[, publication_date := as.Date(publication_date)]
revision[, publication_date := as.Date(publication_date)]

key <- c('state_code', 'commodity', 'crop_year')
if (anyDuplicated(forecast, by = c('report_number', key)))
  stop('Duplicate forecasts')
if (anyDuplicated(revision, by = c('report_number', key)))
  stop('Duplicate revision records')

# Outcome variants, all excluding forecast-labelled values as enforced by 03.
setorder(revision,
         state_code,
         commodity,
         crop_year,
         publication_date,
         report_number)
latest <- revision[, .SD[.N], by = key]
latest[, definition := 'latest_nonforecast']

# First non-forecast estimate published at least 12 calendar months after
# crop-year end. This is a fixed eligibility horizon, not necessarily a
# publication exactly 12 months after the crop year.
fixed <- revision[months_after_crop_year_end >= 12L][, .SD[1L], by = key]
fixed[, definition := 'first_at_least_12_months']

stable <- revision[months_after_crop_year_end >= 12L &
                     stable_run_ending_here >= 4L]
stable <- stable[, .SD[.N], by = key]
stable[, definition := 'latest_stable_4_transitions']

refs <- rbindlist(list(latest, fixed, stable),
                  use.names = TRUE,
                  fill = TRUE)
refs <- refs[, .(
  state_code,
  commodity,
  crop_year,
  definition,
  reference_area_thousand_ha = area_thousand_ha,
  reference_production_kt = production_kt,
  reference_yield_t_per_ha = yield_t_per_ha,
  reference_report_number = report_number,
  reference_publication_date = publication_date,
  months_after_crop_year_end
)]
stopifnot(!anyDuplicated(refs, by = c(key, 'definition')))

panel <- merge(
  forecast,
  refs,
  by = key,
  allow.cartesian = TRUE,
  all.x = FALSE
)
if (!nrow(panel))
  stop('No forecasts joined to outcome definitions')
panel[, production_error_kt := production_kt - reference_production_kt]
panel[, area_error_thousand_ha := area_thousand_ha - reference_area_thousand_ha]
panel[, yield_error_t_per_ha := yield_t_per_ha - reference_yield_t_per_ha]
panel[, production_absolute_error_kt := abs(production_error_kt)]
panel[, production_ape_pct := fifelse(
  reference_production_kt > 0,
  100 * abs(production_error_kt) / reference_production_kt,
  NA_real_
)]
panel[, `:=`(
  forecast_publication_date = publication_date,
  reference_is_later = reference_publication_date > publication_date
)]
# Avoid evaluating a vintage against an outcome that was already available
# at the time of forecast. This matters particularly for recent updates.
panel[, score_eligible := reference_is_later &
        is.finite(production_error_kt) &
        is.finite(reference_production_kt) &
        reference_production_kt > 0]

# First report-by-stage summary; AUS must not be pooled with states.
score <- panel[score_eligible == TRUE, .(
  n_forecasts = .N,
  n_seasons = uniqueN(crop_year),
  production_mae_kt = mean(production_absolute_error_kt),
  production_bias_kt = mean(production_error_kt),
  production_wape_pct = 100 * sum(production_absolute_error_kt) /
    sum(reference_production_kt),
  yield_mae_t_per_ha = mean(abs(yield_error_t_per_ha), na.rm = TRUE),
  area_mae_thousand_ha = mean(abs(area_error_thousand_ha), na.rm = TRUE)
), by = .(definition, state_code, commodity, forecast_stage)]

# Balanced comparisons: require all three reference definitions for the
# same forecast key before comparing the resulting scores.
# ============================================================
# Balanced outcome-definition comparison
#
# Retain only forecast records that are eligible under all
# three realised-outcome definitions.
# ============================================================

eligible_panel <- panel[score_eligible == TRUE]


comparable <- eligible_panel[, .(definitions =
                                   data.table::uniqueN(definition)), by = .(report_number, state_code, commodity, crop_year)][definitions == 3L]


balanced <- eligible_panel[comparable, on = .(report_number, state_code, commodity, crop_year), nomatch = 0L]
balanced_audit <- balanced[, .(definitions =
                                 data.table::uniqueN(definition)), by = .(report_number, state_code, commodity, crop_year)]


stopifnot(all(balanced_audit$definitions == 3L))
comparable <- comparable[definitions == 3L]
balanced <- panel[comparable, on = .(report_number, state_code, commodity, crop_year), nomatch = 0L]
balanced_score <- balanced[score_eligible == TRUE, .(
  n_forecasts = .N,
  n_seasons = uniqueN(crop_year),
  production_mae_kt = mean(production_absolute_error_kt),
  production_wape_pct = 100 * sum(production_absolute_error_kt) / sum(reference_production_kt)
), by = .(definition, state_code, commodity, forecast_stage)]

# Vintage-to-vintage revisions: distinguish consecutive reports from gaps.
setorder(forecast, state_code, commodity, crop_year, publication_date)
forecast[, `:=`(
  previous_report_number = shift(report_number),
  previous_publication_date = shift(publication_date),
  previous_production_kt = shift(production_kt)
), by = key]
forecast[, months_between_forecasts :=
           (as.integer(format(publication_date, '%Y')) -
              as.integer(format(previous_publication_date, '%Y'))) * 12L +
           as.integer(format(publication_date, '%m')) -
           as.integer(format(previous_publication_date, '%m'))]
forecast[, production_revision_kt := production_kt - previous_production_kt]
forecast[, consecutive_report_revision :=
           !is.na(previous_report_number) &
           report_number == previous_report_number + 1L]

# Identify major misses without interpreting them causally.
large_misses <- panel[score_eligible == TRUE &
                        definition == 'latest_stable_4_transitions']
setorder(large_misses, -production_absolute_error_kt)
large_misses <- large_misses[seq_len(min(50L, .N)), .(
  report_number,
  publication_date,
  forecast_stage,
  state_code,
  commodity,
  crop_year,
  production_kt,
  reference_production_kt,
  production_error_kt,
  production_absolute_error_kt,
  production_ape_pct,
  reference_report_number,
  reference_publication_date
)]

# A simple exact accounting decomposition, not causal attribution:
# P_f - P_r = (A_f-A_r)*Y_r + A_f*(Y_f-Y_r).
panel[, area_component_kt :=
        (area_thousand_ha - reference_area_thousand_ha) * reference_yield_t_per_ha]
panel[, yield_component_kt :=
        area_thousand_ha * (yield_t_per_ha - reference_yield_t_per_ha)]
panel[, decomposition_residual_kt :=
        production_error_kt - area_component_kt - yield_component_kt]
if (any(abs(panel$decomposition_residual_kt) > 1e-5, na.rm = TRUE)) {
  stop('Production-error accounting identity failed')
}

# Prevent misleading presentation of tiny unbalanced samples as skill.
score[, interpretation := fifelse(
  n_seasons < 5L,
  'exploratory_fewer_than_5_seasons',
  'descriptive_not_independent_validation'
)]
balanced_score[, interpretation := fifelse(
  n_seasons < 5L,
  'exploratory_fewer_than_5_seasons',
  'descriptive_not_independent_validation'
)]

fwrite(refs,
       file.path(out, 'abares_outcome_definition_comparison_v1.csv'))
fwrite(panel,
       file.path(out, 'abares_benchmark_validation_panel_v1.csv'))
fwrite(score,
       file.path(out, 'abares_benchmark_scores_by_outcome_v1.csv'))
fwrite(balanced_score,
       file.path(out, 'abares_benchmark_balanced_scores_v1.csv'))
fwrite(forecast,
       file.path(out, 'abares_forecast_revision_gaps_v1.csv'))
fwrite(large_misses,
       file.path(out, 'abares_benchmark_largest_misses_v1.csv'))

cat('\nABARES BENCHMARK VALIDATION COMPLETE\n')
cat('Forecasts:',
    nrow(forecast),
    ' Outcome reference records:',
    nrow(refs),
    '\n')
cat('Balanced comparison forecast keys:', nrow(comparable), '\n')
cat('National wheat balanced scores:\n')
print(balanced_score[state_code == 'AUS' & commodity == 'wheat'])
cat('\nDo not claim predictive superiority from this historical ABARES-only scorecard.\n')
