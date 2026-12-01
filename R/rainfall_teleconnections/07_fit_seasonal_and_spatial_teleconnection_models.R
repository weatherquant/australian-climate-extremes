# ============================================================
# 07_fit_seasonal_and_spatial_teleconnection_models.R
#
# Quantify seasonal and spatial heterogeneity in associations between
# Australian spatial extreme-rainfall episodes and teleconnection indices.
#
# Scientific role:
#   1. estimate season-specific ENSO and IOD effects on monthly episode counts;
#   2. estimate season-specific ENSO and IOD effects on episode severity;
#   3. construct a non-exclusive state/territory monthly episode panel;
#   4. estimate state-specific episode-count associations without forcing
#      multi-state episodes into one artificial region;
#   5. preserve the frozen P97.5 / 200-km episode definition.
#
# Primary period: 1950-2022
# Primary ENSO representation: standardised Nino 3.4
# IOD representation: standardised DMI
#
# This script does not reconstruct rainfall episodes, impute climate indices,
# or treat descriptive phase categories as primary model predictors.
# ============================================================


# ============================================================
# Configuration
# ============================================================

occurrence_panel_file <- file.path(
  "data-derived",
  "rainfall_teleconnections",
  "rainfall_monthly_occurrence_panel_v1.parquet"
)

episode_file <- file.path(
  "data-derived",
  "rainfall_teleconnections",
  "rainfall_episodes_with_teleconnections_v1.parquet"
)

output_dir <- file.path("data-derived", "rainfall_teleconnections")

table_output_dir <- file.path("tables", "rainfall_teleconnections")

analysis_start_date <- as.Date("1950-01-01")
analysis_end_date <- as.Date("2022-12-31")
confidence_level <- 0.95
minimum_state_episodes <- 100L
maximum_residual_lag_months <- 24L

season_levels <- c("DJF", "MAM", "JJA", "SON")

response_specs <- data.table::data.table(
  response_id = c(
    "duration_days",
    "unique_stations",
    "maximum_simultaneous_stations",
    "maximum_area_km2",
    "maximum_rainfall_mm",
    "maximum_threshold_ratio"
  ),
  response_column = c(
    "response_duration_days",
    "response_unique_stations",
    "response_maximum_simultaneous_stations",
    "response_maximum_area_km2",
    "response_maximum_rainfall_mm",
    "response_maximum_threshold_ratio"
  ),
  family_id = c(
    "gamma_log",
    "negative_binomial",
    "negative_binomial",
    "gamma_log",
    "gamma_log",
    "gamma_log"
  ),
  response_label = c(
    "Episode duration (days)",
    "Unique stations affected",
    "Maximum simultaneous stations",
    "Maximum episode area (km2)",
    "Maximum rainfall (mm)",
    "Maximum local-threshold ratio"
  )
)


# ============================================================
# Packages and directories
# ============================================================

required_packages <- c("data.table", "arrow", "MASS", "sandwich")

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

for (required_file in c(occurrence_panel_file, episode_file)) {
  if (!file.exists(required_file)) {
    stop("Required input not found: ", required_file, call. = FALSE)
  }
}


# ============================================================
# Helpers
# ============================================================

fit_nb <- function(data, formula) {
  MASS::glm.nb(
    formula = formula,
    data = data,
    link = log,
    control = stats::glm.control(maxit = 100L, epsilon = 1e-8)
  )
}

fit_severity <- function(data, formula, family_id) {
  if (family_id == "negative_binomial") {
    return(fit_nb(data, formula))
  }
  
  if (family_id == "gamma_log") {
    return(
      stats::glm(
        formula = formula,
        data = data,
        family = stats::Gamma(link = "log"),
        control = stats::glm.control(maxit = 100L, epsilon = 1e-8)
      )
    )
  }
  
  stop("Unknown family: ", family_id, call. = FALSE)
}

model_converged <- function(model) {
  isTRUE(model$converged) && all(is.finite(stats::coef(model)))
}

robust_covariance <- function(model, cluster) {
  sandwich::vcovCL(model, cluster = cluster, type = "HC1")
}

extract_index_effects <- function(model,
                                  covariance,
                                  model_id,
                                  analysis_type,
                                  stratum_id,
                                  response_id,
                                  family_id) {
  beta <- stats::coef(model)
  se <- sqrt(diag(covariance))
  critical <- stats::qnorm(1 - (1 - confidence_level) / 2)
  
  result <- data.table::data.table(
    term = names(beta),
    estimate = as.numeric(beta),
    robust_standard_error = as.numeric(se),
    p_value = as.numeric(2 * stats::pnorm(abs(beta / se), lower.tail = FALSE)),
    conf_low = as.numeric(beta - critical * se),
    conf_high = as.numeric(beta + critical * se)
  )
  
  result <- result[term %in% c("z_lag0_nino34", "z_lag0_dmi")]
  
  result[, `:=`(
    model_id = model_id,
    analysis_type = analysis_type,
    stratum_id = stratum_id,
    response_id = response_id,
    family_id = family_id,
    index_id = data.table::fcase(
      term == "z_lag0_nino34",
      "nino34",
      term == "z_lag0_dmi",
      "dmi",
      default = NA_character_
    ),
    multiplicative_effect = exp(estimate),
    multiplicative_conf_low = exp(conf_low),
    multiplicative_conf_high = exp(conf_high),
    percent_change_per_sd = 100 * (exp(estimate) - 1),
    percent_change_conf_low = 100 * (exp(conf_low) - 1),
    percent_change_conf_high = 100 * (exp(conf_high) - 1)
  )]
  
  result[]
}

monthly_residual_acf <- function(model,
                                 data,
                                 model_id,
                                 analysis_type,
                                 stratum_id,
                                 response_id) {
  residual_data <- data.table::data.table(month_date = data$month_date,
                                          residual = as.numeric(stats::residuals(model, type = "pearson")))
  
  residual_data <- residual_data[, .(mean_residual = mean(residual)), by = month_date]
  
  calendar <- data.table::data.table(month_date = seq(
    min(residual_data$month_date),
    max(residual_data$month_date),
    by = "month"
  ))
  
  residual_data <- residual_data[calendar, on = "month_date"]
  x <- residual_data$mean_residual
  
  data.table::rbindlist(lapply(seq_len(maximum_residual_lag_months), function(selected_lag) {
    shifted <- data.table::shift(x, selected_lag)
    valid <- is.finite(x) & is.finite(shifted)
    
    data.table::data.table(
      model_id = model_id,
      analysis_type = analysis_type,
      stratum_id = stratum_id,
      response_id = response_id,
      lag_months = as.integer(selected_lag),
      paired_months = as.integer(sum(valid)),
      residual_autocorrelation = if (sum(valid) >= 3L) {
        stats::cor(x[valid], shifted[valid])
      } else {
        NA_real_
      }
    )
  }))
}

parse_states <- function(episode_id, states_string) {
  states <- trimws(unlist(strsplit(states_string, ";", fixed = TRUE)))
  states <- unique(states[nzchar(states) & !is.na(states)])
  
  if (length(states) == 0L) {
    return(NULL)
  }
  
  data.table::data.table(episode_id = episode_id, state_id = states)
}


# ============================================================
# Read and validate inputs
# ============================================================

monthly_panel <- data.table::as.data.table(arrow::read_parquet(occurrence_panel_file))

episodes <- data.table::as.data.table(arrow::read_parquet(episode_file))

required_monthly <- c(
  "month_date",
  "year",
  "month",
  "season",
  "episode_count",
  "z_lag0_nino34",
  "z_lag0_dmi"
)

required_episode <- c(
  "episode_id",
  "episode_start_date",
  "episode_start_month",
  "episode_year",
  "episode_month",
  "episode_season",
  "states_ever_affected",
  "z_lag0_nino34",
  "z_lag0_dmi",
  response_specs$response_column
)

missing_monthly <- setdiff(required_monthly, names(monthly_panel))
missing_episode <- setdiff(required_episode, names(episodes))

if (length(missing_monthly) > 0L) {
  stop(
    "Occurrence panel is missing required columns: ",
    paste(missing_monthly, collapse = ", "),
    call. = FALSE
  )
}

if (length(missing_episode) > 0L) {
  stop(
    "Episode product is missing required columns: ",
    paste(missing_episode, collapse = ", "),
    call. = FALSE
  )
}

monthly_panel[, `:=`(
  month_date = as.Date(month_date),
  year = as.integer(year),
  month = as.integer(month),
  season = factor(as.character(season), levels = season_levels),
  month_factor = factor(month, levels = 1:12)
)]

monthly_panel <- monthly_panel[month_date >= analysis_start_date &
                                 month_date <= as.Date("2022-12-01")]

monthly_panel[, time_centered := year - mean(year)]

episodes[, `:=`(
  episode_start_date = as.Date(episode_start_date),
  episode_start_month = as.Date(episode_start_month),
  episode_year = as.integer(episode_year),
  episode_month = as.integer(episode_month),
  episode_season = factor(as.character(episode_season), levels = season_levels)
)]

episodes <- episodes[episode_start_date >= analysis_start_date &
                       episode_start_date <= analysis_end_date]

episodes[, time_centered := episode_year - mean(episode_year)]

if (nrow(monthly_panel) != 876L ||
    uniqueN(monthly_panel$month_date) != 876L) {
  stop("Expected exactly 876 unique monthly occurrence rows.", call. = FALSE)
}

if (nrow(episodes) != 5630L ||
    uniqueN(episodes$episode_id) != 5630L) {
  stop("Expected exactly 5,630 unique primary rainfall episodes.",
       call. = FALSE)
}


# ============================================================
# Seasonal occurrence models
# ============================================================

seasonal_occurrence_models <- list()
seasonal_occurrence_effects <- list()
seasonal_occurrence_diagnostics <- list()
seasonal_occurrence_acf <- list()

for (selected_season in season_levels) {
  model_data <- monthly_panel[season == selected_season &
                                is.finite(z_lag0_nino34) &
                                is.finite(z_lag0_dmi)]
  
  model_data[, season_month_factor := droplevels(month_factor)]
  
  model <- fit_nb(
    model_data,
    episode_count ~
      season_month_factor +
      time_centered +
      z_lag0_nino34 +
      z_lag0_dmi
  )
  
  if (!model_converged(model)) {
    stop("Seasonal occurrence model failed: ",
         selected_season,
         call. = FALSE)
  }
  
  covariance <- robust_covariance(model, cluster = model_data$year)
  model_id <- paste0("O_season_", selected_season)
  
  seasonal_occurrence_models[[model_id]] <- model
  
  seasonal_occurrence_effects[[selected_season]] <- extract_index_effects(
    model,
    covariance,
    model_id,
    "seasonal_occurrence",
    selected_season,
    "episode_count",
    "negative_binomial"
  )
  
  pearson <- stats::residuals(model, type = "pearson")
  
  seasonal_occurrence_diagnostics[[selected_season]] <- data.table::data.table(
    model_id = model_id,
    season = selected_season,
    months = nrow(model_data),
    total_episodes = sum(model_data$episode_count),
    theta = as.numeric(model$theta),
    pearson_dispersion = sum(pearson^2) / stats::df.residual(model),
    log_likelihood = as.numeric(stats::logLik(model)),
    aic = stats::AIC(model),
    bic = stats::BIC(model),
    converged = model_converged(model)
  )
  
  acf_data <- data.table::copy(model_data)
  acf_data[, month_date := month_date]
  
  seasonal_occurrence_acf[[selected_season]] <- monthly_residual_acf(
    model,
    acf_data,
    model_id,
    "seasonal_occurrence",
    selected_season,
    "episode_count"
  )
}

seasonal_occurrence_effects <- rbindlist(seasonal_occurrence_effects)
seasonal_occurrence_diagnostics <- rbindlist(seasonal_occurrence_diagnostics)
seasonal_occurrence_acf <- rbindlist(seasonal_occurrence_acf)


# ============================================================
# Seasonal conditional-severity models
# ============================================================

seasonal_severity_models <- list()
seasonal_severity_effects <- list()
seasonal_severity_diagnostics <- list()
seasonal_severity_acf <- list()

result_index <- 0L

for (response_row in seq_len(nrow(response_specs))) {
  response_id <- response_specs$response_id[response_row]
  response_column <- response_specs$response_column[response_row]
  family_id <- response_specs$family_id[response_row]
  
  for (selected_season in season_levels) {
    model_data <- data.table::copy(episodes[episode_season == selected_season &
                                              is.finite(get(response_column)) &
                                              is.finite(z_lag0_nino34) &
                                              is.finite(z_lag0_dmi)])
    
    model_data[, `:=`(
      model_response = as.numeric(get(response_column)),
      season_month_factor = factor(episode_month, levels = sort(unique(episode_month)))
    )]
    
    model_data <- model_data[model_response > 0]
    
    model <- fit_severity(
      model_data,
      model_response ~
        season_month_factor +
        time_centered +
        z_lag0_nino34 +
        z_lag0_dmi,
      family_id
    )
    
    if (!model_converged(model)) {
      stop("Seasonal severity model failed: ",
           response_id,
           " / ",
           selected_season,
           call. = FALSE)
    }
    
    covariance <- robust_covariance(model, cluster = model_data$episode_start_month)
    
    model_id <- paste0("S_season_", selected_season, "__", response_id)
    model_key <- paste(response_id, selected_season, sep = "__")
    seasonal_severity_models[[model_key]] <- model
    
    result_index <- result_index + 1L
    
    seasonal_severity_effects[[result_index]] <- extract_index_effects(
      model,
      covariance,
      model_id,
      "seasonal_severity",
      selected_season,
      response_id,
      family_id
    )
    
    pearson <- stats::residuals(model, type = "pearson")
    
    seasonal_severity_diagnostics[[result_index]] <- data.table::data.table(
      model_id = model_id,
      response_id = response_id,
      family_id = family_id,
      season = selected_season,
      episodes = nrow(model_data),
      theta = if (family_id == "negative_binomial") {
        as.numeric(model$theta)
      } else {
        NA_real_
      },
      dispersion = if (family_id == "gamma_log") {
        as.numeric(summary(model)$dispersion)
      } else {
        sum(pearson^2) / stats::df.residual(model)
      },
      aic = stats::AIC(model),
      bic = stats::BIC(model),
      converged = model_converged(model)
    )
    
    acf_data <- data.table::copy(model_data)
    acf_data[, month_date := episode_start_month]
    
    seasonal_severity_acf[[result_index]] <- monthly_residual_acf(model,
                                                                  acf_data,
                                                                  model_id,
                                                                  "seasonal_severity",
                                                                  selected_season,
                                                                  response_id)
  }
}

seasonal_severity_effects <- rbindlist(seasonal_severity_effects)
seasonal_severity_diagnostics <- rbindlist(seasonal_severity_diagnostics)
seasonal_severity_acf <- rbindlist(seasonal_severity_acf)


# ============================================================
# Build non-exclusive state/territory episode membership
# ============================================================

state_membership <- rbindlist(lapply(seq_len(nrow(episodes)), function(i) {
  parse_states(episodes$episode_id[i], episodes$states_ever_affected[i])
}),
use.names = TRUE,
fill = TRUE)

if (nrow(state_membership) == 0L) {
  stop("No valid state/territory memberships were parsed.", call. = FALSE)
}

if (anyDuplicated(state_membership[, .(episode_id, state_id)]) > 0L) {
  stop("Duplicated episode-state memberships were created.", call. = FALSE)
}

state_episodes <- episodes[state_membership, on = "episode_id", nomatch = 0L]

state_inventory <- state_episodes[, .(
  episodes = uniqueN(episode_id),
  first_episode = min(episode_start_date),
  last_episode = max(episode_start_date)
), by = state_id][order(state_id)]

eligible_states <- state_inventory[episodes >= minimum_state_episodes, state_id]

if (length(eligible_states) == 0L) {
  stop("No state meets the minimum episode threshold.", call. = FALSE)
}


# ============================================================
# State/territory monthly occurrence panel
# ============================================================

state_month_counts <- state_episodes[state_id %in% eligible_states, .(episode_count = uniqueN(episode_id)), by = .(state_id, month_date = episode_start_month)]

state_calendar <- data.table::CJ(
  state_id = eligible_states,
  month_date = seq(as.Date("1950-01-01"), as.Date("2022-12-01"), by = "month"),
  unique = TRUE
)

state_month_panel <- state_month_counts[state_calendar, on = .(state_id, month_date)]

state_month_panel[is.na(episode_count), episode_count := 0L]

monthly_covariates <- monthly_panel[, .(month_date, year, month, season, z_lag0_nino34, z_lag0_dmi)]

state_month_panel <- monthly_covariates[state_month_panel, on = "month_date"]

state_month_panel[, `:=`(month_factor = factor(month, levels = 1:12),
                         time_centered = year - mean(year))]

expected_state_rows <- length(eligible_states) * 876L

if (nrow(state_month_panel) != expected_state_rows) {
  stop("State monthly panel row identity failed.", call. = FALSE)
}

if (sum(state_month_panel$episode_count) !=
    nrow(state_episodes[state_id %in% eligible_states])) {
  stop("State membership counts do not reconstruct episode-state rows.",
       call. = FALSE)
}


# ============================================================
# State/territory occurrence models
# ============================================================

state_models <- list()
state_effects <- list()
state_diagnostics <- list()
state_acf <- list()

for (selected_state in eligible_states) {
  model_data <- state_month_panel[state_id == selected_state &
                                    is.finite(z_lag0_nino34) &
                                    is.finite(z_lag0_dmi)]
  
  model <- fit_nb(model_data,
                  episode_count ~
                    month_factor +
                    time_centered +
                    z_lag0_nino34 +
                    z_lag0_dmi)
  
  if (!model_converged(model)) {
    stop("State occurrence model failed: ", selected_state, call. = FALSE)
  }
  
  covariance <- robust_covariance(model, cluster = model_data$year)
  model_id <- paste0("O_state_", selected_state)
  state_models[[selected_state]] <- model
  
  state_effects[[selected_state]] <- extract_index_effects(
    model,
    covariance,
    model_id,
    "state_occurrence",
    selected_state,
    "episode_count",
    "negative_binomial"
  )
  
  pearson <- stats::residuals(model, type = "pearson")
  
  state_diagnostics[[selected_state]] <- data.table::data.table(
    model_id = model_id,
    state_id = selected_state,
    months = nrow(model_data),
    episodes = sum(model_data$episode_count),
    zero_months = sum(model_data$episode_count == 0L),
    theta = as.numeric(model$theta),
    pearson_dispersion = sum(pearson^2) / stats::df.residual(model),
    aic = stats::AIC(model),
    bic = stats::BIC(model),
    converged = model_converged(model)
  )
  
  state_acf[[selected_state]] <- monthly_residual_acf(model,
                                                      model_data,
                                                      model_id,
                                                      "state_occurrence",
                                                      selected_state,
                                                      "episode_count")
}

state_effects <- rbindlist(state_effects)
state_diagnostics <- rbindlist(state_diagnostics)
state_acf <- rbindlist(state_acf)


# ============================================================
# Combined validation summaries
# ============================================================

all_effects <- rbindlist(
  list(
    seasonal_occurrence_effects,
    seasonal_severity_effects,
    state_effects
  ),
  use.names = TRUE,
  fill = TRUE
)

all_residual_acf <- rbindlist(
  list(seasonal_occurrence_acf, seasonal_severity_acf, state_acf),
  use.names = TRUE,
  fill = TRUE
)

maximum_absolute_residual_acf <- all_residual_acf[is.finite(residual_autocorrelation), max(abs(residual_autocorrelation))]

analysis_validation <- data.table::data.table(
  metric = c(
    "Occurrence panel input",
    "Episode linkage input",
    "Monthly rows",
    "Episode rows",
    "Seasonal occurrence models",
    "Seasonal severity models",
    "Eligible states/territories",
    "State occurrence models",
    "Minimum state episodes",
    "Maximum absolute residual ACF",
    "Spatial membership rule"
  ),
  value = c(
    occurrence_panel_file,
    episode_file,
    as.character(nrow(monthly_panel)),
    as.character(nrow(episodes)),
    as.character(length(seasonal_occurrence_models)),
    as.character(length(seasonal_severity_models)),
    paste(eligible_states, collapse = ";"),
    as.character(length(state_models)),
    as.character(minimum_state_episodes),
    as.character(maximum_absolute_residual_acf),
    "Non-exclusive states_ever_affected membership"
  )
)


# ============================================================
# Save products
# ============================================================

arrow::write_parquet(
  all_effects,
  file.path(
    output_dir,
    "rainfall_teleconnection_seasonal_spatial_effects_v1.parquet"
  ),
  compression = "zstd"
)

arrow::write_parquet(
  state_month_panel,
  file.path(
    output_dir,
    "rainfall_state_monthly_occurrence_panel_v1.parquet"
  ),
  compression = "zstd"
)

arrow::write_parquet(
  all_residual_acf,
  file.path(
    output_dir,
    "rainfall_teleconnection_seasonal_spatial_residual_acf_v1.parquet"
  ),
  compression = "zstd"
)

saveRDS(
  list(
    seasonal_occurrence_models = seasonal_occurrence_models,
    seasonal_severity_models = seasonal_severity_models,
    state_occurrence_models = state_models,
    response_specs = response_specs,
    configuration = list(
      analysis_start_date = analysis_start_date,
      analysis_end_date = analysis_end_date,
      confidence_level = confidence_level,
      minimum_state_episodes = minimum_state_episodes,
      seasonal_controls = "within-season calendar-month factor plus linear time",
      spatial_membership = "non-exclusive states_ever_affected"
    ),
    analysis_validation = analysis_validation
  ),
  file.path(
    output_dir,
    "rainfall_teleconnection_seasonal_spatial_models_v1.rds"
  ),
  compress = "xz"
)

fwrite(
  analysis_validation,
  file.path(
    table_output_dir,
    "rainfall_teleconnection_seasonal_spatial_validation_v1.csv"
  )
)

fwrite(
  seasonal_occurrence_effects,
  file.path(
    table_output_dir,
    "rainfall_teleconnection_seasonal_occurrence_effects_v1.csv"
  )
)

fwrite(
  seasonal_occurrence_diagnostics,
  file.path(
    table_output_dir,
    "rainfall_teleconnection_seasonal_occurrence_diagnostics_v1.csv"
  )
)

fwrite(
  seasonal_severity_effects,
  file.path(
    table_output_dir,
    "rainfall_teleconnection_seasonal_severity_effects_v1.csv"
  )
)

fwrite(
  seasonal_severity_diagnostics,
  file.path(
    table_output_dir,
    "rainfall_teleconnection_seasonal_severity_diagnostics_v1.csv"
  )
)

fwrite(
  state_inventory,
  file.path(
    table_output_dir,
    "rainfall_teleconnection_state_episode_inventory_v1.csv"
  )
)

fwrite(
  state_effects,
  file.path(
    table_output_dir,
    "rainfall_teleconnection_state_occurrence_effects_v1.csv"
  )
)

fwrite(
  state_diagnostics,
  file.path(
    table_output_dir,
    "rainfall_teleconnection_state_occurrence_diagnostics_v1.csv"
  )
)

fwrite(
  all_residual_acf,
  file.path(
    table_output_dir,
    "rainfall_teleconnection_seasonal_spatial_residual_acf_v1.csv"
  )
)


# ============================================================
# Console summary
# ============================================================

message("\n========================================")
message("SEASONAL AND SPATIAL TELECONNECTION MODELS COMPLETE")
message("========================================\n")

message("Analysis validation:")
print(analysis_validation)

message("\nSeason-specific occurrence effects:")
print(seasonal_occurrence_effects[, .(
  season = stratum_id,
  index_id,
  multiplicative_effect,
  multiplicative_conf_low,
  multiplicative_conf_high,
  percent_change_per_sd,
  p_value
)])

message("\nSeason-specific conditional-severity effects:")
print(seasonal_severity_effects[, .(
  season = stratum_id,
  response_id,
  index_id,
  multiplicative_effect,
  multiplicative_conf_low,
  multiplicative_conf_high,
  percent_change_per_sd,
  p_value
)])

message("\nState/territory episode inventory:")
print(state_inventory)

message("\nState/territory occurrence effects:")
print(state_effects[, .(
  state_id = stratum_id,
  index_id,
  multiplicative_effect,
  multiplicative_conf_low,
  multiplicative_conf_high,
  percent_change_per_sd,
  p_value
)])

message("\nLargest residual autocorrelations:")
print(all_residual_acf[is.finite(residual_autocorrelation)][order(-abs(residual_autocorrelation))][1:min(20L, .N), .(
  analysis_type,
  stratum_id,
  response_id,
  lag_months,
  paired_months,
  residual_autocorrelation
)])
