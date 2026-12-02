# ============================================================
# 09_fit_mjo_episode_onset_models.R
#
# Fit daily Madden-Julian Oscillation (MJO) models for the onset
# and conditional severity of validated Australian spatial
# extreme-rainfall episodes.
#
# Scientific role:
#   - construct a complete daily onset panel for 1979-2022;
#   - distinguish daily episode-onset frequency from severity
#     conditional on an episode starting;
#   - estimate continuous RMM1/RMM2 associations while controlling
#     for ENSO, IOD, SAM, seasonality and long-term change;
#   - evaluate active/inactive and phase-specific MJO sensitivity;
#   - evaluate seven-day antecedent MJO state;
#   - use contiguous five-year validation blocks.
#
# Primary period: 1979-2022
#
# No rainfall episodes are reconstructed.
# No climate-index values are imputed.
# Results remain conditional on the validated rainfall catalogue.
# ============================================================


# ============================================================
# Configuration
# ============================================================

episode_input_file <- file.path(
  "data-derived",
  "rainfall_teleconnections",
  "rainfall_episodes_with_teleconnections_v1.parquet"
)

mjo_daily_file <- file.path("data-derived",
                            "rainfall_teleconnections",
                            "mjo_rmm_daily_validated_v1.parquet")

monthly_panel_file <- file.path(
  "data-derived",
  "rainfall_teleconnections",
  "rainfall_monthly_occurrence_panel_v1.parquet"
)

output_dir <- file.path("data-derived", "rainfall_teleconnections")

table_output_dir <- file.path("tables", "rainfall_teleconnections")

analysis_start_date <- as.Date("1979-01-01")
analysis_end_date <- as.Date("2022-12-31")
confidence_level <- 0.95
validation_block_years <- 5L
maximum_residual_lag_days <- 30L
minimum_antecedent_fraction <- 0.80
primary_nb_initial_theta <- 1.0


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

for (required_file in c(episode_input_file, mjo_daily_file, monthly_panel_file)) {
  if (!file.exists(required_file)) {
    stop("Required input not found: ", required_file, call. = FALSE)
  }
}


# ============================================================
# Helpers
# ============================================================

fit_nb <- function(formula, data, init_theta = NULL) {
  if (is.null(init_theta)) {
    return(
      MASS::glm.nb(
        formula = formula,
        data = data,
        link = "log",
        control = stats::glm.control(maxit = 200L, epsilon = 1e-8)
      )
    )
  }
  
  MASS::glm.nb(
    formula = formula,
    data = data,
    link = "log",
    init.theta = init_theta,
    control = stats::glm.control(maxit = 200L, epsilon = 1e-8)
  )
}

fit_logistic <- function(formula, data) {
  stats::glm(
    formula = formula,
    data = data,
    family = stats::binomial(link = "logit"),
    control = stats::glm.control(maxit = 200L, epsilon = 1e-8)
  )
}

fit_severity_model <- function(formula, data, family_id) {
  if (family_id == "negative_binomial") {
    return(fit_nb(formula, data))
  }
  
  if (family_id == "gamma_log") {
    return(
      stats::glm(
        formula = formula,
        data = data,
        family = stats::Gamma(link = "log"),
        control = stats::glm.control(maxit = 200L, epsilon = 1e-8)
      )
    )
  }
  
  stop("Unknown severity family: ", family_id, call. = FALSE)
}

model_converged <- function(model) {
  isTRUE(model$converged) &&
    all(is.finite(stats::coef(model)))
}

robust_covariance <- function(model, cluster) {
  sandwich::vcovCL(model, cluster = cluster, type = "HC1")
}

extract_terms <- function(model,
                          covariance,
                          model_id,
                          analysis_type,
                          response_id,
                          family_id,
                          sample_id) {
  beta <- stats::coef(model)
  se <- sqrt(diag(covariance))
  critical <- stats::qnorm(1 - (1 - confidence_level) / 2)
  
  result <- data.table::data.table(
    term = names(beta),
    estimate = as.numeric(beta),
    robust_standard_error = as.numeric(se),
    z_value = as.numeric(beta / se),
    p_value = as.numeric(2 * stats::pnorm(abs(beta / se), lower.tail = FALSE)),
    conf_low = as.numeric(beta - critical * se),
    conf_high = as.numeric(beta + critical * se)
  )
  
  result[, `:=`(
    model_id = model_id,
    analysis_type = analysis_type,
    response_id = response_id,
    family_id = family_id,
    sample_id = sample_id,
    multiplicative_effect = exp(estimate),
    multiplicative_conf_low = exp(conf_low),
    multiplicative_conf_high = exp(conf_high),
    percent_change = 100 * (exp(estimate) - 1),
    percent_change_conf_low = 100 * (exp(conf_low) - 1),
    percent_change_conf_high = 100 * (exp(conf_high) - 1)
  )]
  
  result[]
}

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L)
    return(NA_real_)
  as.numeric(mean(x))
}

safe_fraction <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L)
    return(NA_real_)
  as.numeric(mean(x))
}

calculate_daily_residual_acf <- function(model, dates, model_id, response_id) {
  residual_data <- data.table::data.table(date = as.Date(dates),
                                          residual = as.numeric(stats::residuals(model, type = "pearson")))
  
  data.table::setorder(residual_data, date)
  
  data.table::rbindlist(lapply(seq_len(maximum_residual_lag_days), function(selected_lag) {
    shifted <- data.table::shift(residual_data$residual, selected_lag)
    
    valid <- is.finite(residual_data$residual) &
      is.finite(shifted)
    
    data.table::data.table(
      model_id = model_id,
      response_id = response_id,
      lag_days = as.integer(selected_lag),
      paired_days = as.integer(sum(valid)),
      residual_autocorrelation = if (sum(valid) >= 3L) {
        stats::cor(residual_data$residual[valid], shifted[valid])
      } else {
        NA_real_
      }
    )
  }))
}

log_score <- function(observed, predicted, model, family_id) {
  predicted <- pmax(predicted, .Machine$double.eps)
  
  if (family_id == "negative_binomial") {
    return(stats::dnbinom(
      observed,
      mu = predicted,
      size = model$theta,
      log = TRUE
    ))
  }
  
  if (family_id == "binomial") {
    predicted <- pmin(pmax(predicted, 1e-9), 1 - 1e-9)
    return(stats::dbinom(
      observed,
      size = 1,
      prob = predicted,
      log = TRUE
    ))
  }
  
  if (family_id == "gamma_log") {
    dispersion <- summary(model)$dispersion
    return(
      stats::dgamma(
        observed,
        shape = 1 / dispersion,
        scale = predicted * dispersion,
        log = TRUE
      )
    )
  }
  
  rep(NA_real_, length(observed))
}


# ============================================================
# Read and validate inputs
# ============================================================

episodes <- data.table::as.data.table(arrow::read_parquet(episode_input_file))

mjo_daily <- data.table::as.data.table(arrow::read_parquet(mjo_daily_file))

monthly_panel <- data.table::as.data.table(arrow::read_parquet(monthly_panel_file))

required_episode_columns <- c(
  "episode_id",
  "episode_start_date",
  "episode_start_month",
  "response_duration_days",
  "response_unique_stations",
  "response_maximum_simultaneous_stations",
  "response_maximum_area_km2",
  "response_maximum_rainfall_mm",
  "response_maximum_threshold_ratio"
)

required_mjo_columns <- c("date", "rmm1", "rmm2", "phase", "amplitude", "active")

required_monthly_columns <- c("month_date", "z_lag0_nino34", "z_lag0_dmi", "z_lag0_sam_aao")

for (check in list(
  list(
    data = episodes,
    columns = required_episode_columns,
    label = "episode"
  ),
  list(
    data = mjo_daily,
    columns = required_mjo_columns,
    label = "MJO"
  ),
  list(
    data = monthly_panel,
    columns = required_monthly_columns,
    label = "monthly"
  )
)) {
  missing <- setdiff(check$columns, names(check$data))
  if (length(missing) > 0L) {
    stop(check$label,
         " input is missing: ",
         paste(missing, collapse = ", "),
         call. = FALSE)
  }
}

if (anyDuplicated(episodes$episode_id) > 0L) {
  stop("Episode identifiers are duplicated.", call. = FALSE)
}

mjo_daily[, date := as.Date(date)]
monthly_panel[, month_date := as.Date(month_date)]
episodes[, `:=`(
  episode_start_date = as.Date(episode_start_date),
  episode_start_month = as.Date(episode_start_month)
)]

if (anyDuplicated(mjo_daily$date) > 0L) {
  stop("Daily MJO dates are duplicated.", call. = FALSE)
}

if (anyDuplicated(monthly_panel$month_date) > 0L) {
  stop("Monthly covariate dates are duplicated.", call. = FALSE)
}

mjo_daily <- mjo_daily[date >= analysis_start_date &
                         date <= analysis_end_date]

episodes <- episodes[episode_start_date >= analysis_start_date &
                       episode_start_date <= analysis_end_date]

monthly_panel <- monthly_panel[month_date >= as.Date(format(analysis_start_date, "%Y-%m-01")) &
                                 month_date <= as.Date(format(analysis_end_date, "%Y-%m-01"))]

expected_daily_dates <- data.table::data.table(date = seq(analysis_start_date, analysis_end_date, by = "day"))

if (nrow(mjo_daily) != nrow(expected_daily_dates) ||
    !identical(mjo_daily$date, expected_daily_dates$date)) {
  mjo_daily <- mjo_daily[expected_daily_dates, on = "date"]
}

if (any(!is.finite(mjo_daily$rmm1)) ||
    any(!is.finite(mjo_daily$rmm2)) ||
    any(!is.finite(mjo_daily$amplitude)) ||
    anyNA(mjo_daily$active)) {
  stop("MJO coverage is incomplete within 1979-2022.", call. = FALSE)
}


# ============================================================
# Build complete daily onset panel
# ============================================================

daily_episode_summary <- episodes[, .(
  episode_start_count = as.integer(.N),
  any_episode_start = TRUE,
  mean_duration_days = safe_mean(response_duration_days),
  maximum_duration_days = max(response_duration_days),
  mean_unique_stations = safe_mean(response_unique_stations),
  maximum_unique_stations = max(response_unique_stations),
  mean_area_km2 = safe_mean(response_maximum_area_km2),
  maximum_area_km2 = max(response_maximum_area_km2),
  mean_rainfall_mm = safe_mean(response_maximum_rainfall_mm),
  maximum_rainfall_mm = max(response_maximum_rainfall_mm),
  mean_threshold_ratio = safe_mean(response_maximum_threshold_ratio),
  maximum_threshold_ratio = max(response_maximum_threshold_ratio)
), by = .(date = episode_start_date)]

# ============================================================
# Build the complete daily occurrence panel
#
# IMPORTANT:
# Keep every MJO calendar day and attach episode-onset counts.
# In data.table x[i], rows of i are retained, so the complete
# MJO calendar must be the i table.
# ============================================================

daily_panel <- daily_episode_summary[
  mjo_daily,
  on = "date"
]


daily_panel[
  is.na(
    episode_start_count
  ),
  `:=`(
    episode_start_count =
      0L,
    
    any_episode_start =
      FALSE
  )
]


daily_panel[
  ,
  episode_start_count :=
    as.integer(
      episode_start_count
    )
]


daily_panel[
  ,
  any_episode_start :=
    as.logical(
      episode_start_count >
        0L
    )
]

if (
  nrow(
    daily_panel
  ) !=
  16071L
) {
  
  stop(
    "Complete daily panel should contain 16,071 dates but contains ",
    nrow(
      daily_panel
    ),
    ".",
    call. = FALSE
  )
}


if (
  data.table::uniqueN(
    daily_panel$date
  ) !=
  16071L
) {
  
  stop(
    "Complete daily panel does not contain 16,071 unique dates.",
    call. = FALSE
  )
}


if (
  sum(
    daily_panel$episode_start_count
  ) !=
  nrow(
    episodes
  )
) {
  
  stop(
    "Daily onset counts do not reconstruct the modern episode catalogue: ",
    sum(
      daily_panel$episode_start_count
    ),
    " daily onsets versus ",
    nrow(
      episodes
    ),
    " episodes.",
    call. = FALSE
  )
}

cat(
  "\nExpected daily-calendar rows:",
  length(
    seq(
      as.Date("1979-01-01"),
      as.Date("2022-12-31"),
      by = "day"
    )
  ),
  "\n"
)

cat(
  "daily_panel rows:",
  nrow(daily_panel),
  "\n"
)

cat(
  "unique daily_panel dates:",
  data.table::uniqueN(daily_panel$date),
  "\n"
)

cat(
  "duplicated dates:",
  sum(duplicated(daily_panel$date)),
  "\n"
)

cat(
  "missing dates:",
  sum(is.na(daily_panel$date)),
  "\n"
)

daily_panel[
  ,
  .N,
  by = date
][
  N != 1L
][
  order(-N)
][
  1:min(.N, 30L)
]

daily_panel[
  ,
  `:=`(
    month_date =
      as.Date(
        format(
          date,
          "%Y-%m-01"
        )
      ),
    
    year =
      as.integer(
        format(
          date,
          "%Y"
        )
      ),
    
    month =
      as.integer(
        format(
          date,
          "%m"
        )
      ),
    
    day_of_year =
      as.integer(
        format(
          date,
          "%j"
        )
      ),
    
    time_centered =
      as.numeric(
        date -
          mean(
            date
          )
      )
  )
]

daily_panel[
  ,
  `:=`(
    annual_sin1 =
      sin(
        2 *
          pi *
          day_of_year /
          365.25
      ),
    
    annual_cos1 =
      cos(
        2 *
          pi *
          day_of_year /
          365.25
      ),
    
    annual_sin2 =
      sin(
        4 *
          pi *
          day_of_year /
          365.25
      ),
    
    annual_cos2 =
      cos(
        4 *
          pi *
          day_of_year /
          365.25
      )
  )
]

daily_panel[
  ,
  `:=`(
    active =
      as.logical(
        active
      ),
    
    phase =
      as.integer(
        phase
      )
  )
]


daily_panel[
  ,
  mjo_state :=
    factor(
      data.table::fcase(
        active %in% FALSE,
        "Inactive",
        
        active %in% TRUE,
        paste0(
          "Active_phase_",
          phase
        ),
        
        default =
          NA_character_
      ),
      
      levels =
        c(
          "Inactive",
          paste0(
            "Active_phase_",
            1:8
          )
        )
    )
]

if (
  anyNA(
    daily_panel$day_of_year
  ) ||
  any(
    !is.finite(
      daily_panel$annual_sin1
    )
  ) ||
  any(
    !is.finite(
      daily_panel$annual_cos1
    )
  ) ||
  any(
    !is.finite(
      daily_panel$annual_sin2
    )
  ) ||
  any(
    !is.finite(
      daily_panel$annual_cos2
    )
  )
) {
  
  stop(
    "Daily calendar or seasonal Fourier variables were not constructed correctly.",
    call. = FALSE
  )
}

monthly_covariates <- monthly_panel[, .(month_date, z_lag0_nino34, z_lag0_dmi, z_lag0_sam_aao)]

daily_panel <- monthly_covariates[daily_panel, on = "month_date"]

if (anyDuplicated(daily_panel$date) > 0L ||
    nrow(daily_panel) != nrow(expected_daily_dates)) {
  stop("Daily panel is not one row per expected date.", call. = FALSE)
}

if (sum(daily_panel$episode_start_count) != nrow(episodes)) {
  stop("Daily onset counts do not reconstruct the modern episode total.",
       call. = FALSE)
}


# ============================================================
# Seven-day antecedent MJO summaries
#
# Each value uses the seven complete days ending the day before
# the candidate onset date.
# ============================================================

data.table::setorder(daily_panel, date)

for (variable in c("rmm1", "rmm2", "amplitude")) {
  source_values <- daily_panel[[variable]]
  rolling_values <- data.table::frollmean(
    data.table::shift(source_values, 1L),
    n = 7L,
    align = "right",
    na.rm = FALSE
  )
  daily_panel[, (paste0("antecedent_7d_mean_", variable)) := rolling_values]
}

daily_panel[, antecedent_7d_active_fraction :=
              data.table::frollmean(
                data.table::shift(as.numeric(active), 1L),
                n = 7L,
                align = "right",
                na.rm = FALSE
              )]

daily_panel[, antecedent_7d_complete :=
              is.finite(antecedent_7d_mean_rmm1) &
              is.finite(antecedent_7d_mean_rmm2) &
              is.finite(antecedent_7d_mean_amplitude) &
              is.finite(antecedent_7d_active_fraction)]


# ============================================================
# Model-ready daily sample
# ============================================================

daily_model_data <- daily_panel[is.finite(z_lag0_nino34) &
                                  is.finite(z_lag0_dmi) &
                                  is.finite(z_lag0_sam_aao) &
                                  is.finite(rmm1) &
                                  is.finite(rmm2) &
                                  is.finite(amplitude) &
                                  !is.na(active)]

background_terms <- paste(
  "annual_sin1 + annual_cos1 + annual_sin2 + annual_cos2 +",
  "time_centered + z_lag0_nino34 + z_lag0_dmi + z_lag0_sam_aao"
)

onset_model_definitions <- data.table::data.table(
  model_id = c(
    "D0_background",
    "D1_rmm_coordinates",
    "D2_active_indicator",
    "D3_phase_state",
    "D4_antecedent_7d_rmm"
  ),
  analysis_type = c(
    "daily_onset_count",
    "daily_onset_count",
    "daily_onset_count",
    "daily_onset_count",
    "daily_onset_count"
  ),
  predictors = c(
    background_terms,
    paste(background_terms, "+ rmm1 + rmm2"),
    paste(background_terms, "+ active"),
    paste(background_terms, "+ mjo_state"),
    paste(
      background_terms,
      "+ antecedent_7d_mean_rmm1 + antecedent_7d_mean_rmm2"
    )
  ),
  requires_antecedent = c(FALSE, FALSE, FALSE, FALSE, TRUE)
)


# ============================================================
# Fit daily onset-count models
# ============================================================

onset_models <- list()
onset_model_summaries <- list()
onset_coefficient_results <- list()
onset_residual_acf_results <- list()

for (model_row in seq_len(nrow(onset_model_definitions))) {
  definition <- onset_model_definitions[model_row]
  model_data <- data.table::copy(daily_model_data)
  
  if (definition$requires_antecedent) {
    model_data <- model_data[antecedent_7d_complete == TRUE]
  }
  
  formula <- stats::as.formula(paste("episode_start_count ~", definition$predictors))
  
  model <- fit_nb(formula, model_data, init_theta = primary_nb_initial_theta)
  
  if (!model_converged(model) || !is.finite(model$theta)) {
    stop("Daily onset model did not converge: ",
         definition$model_id,
         call. = FALSE)
  }
  
  covariance <- robust_covariance(model, cluster = model_data$month_date)
  
  onset_models[[definition$model_id]] <- model
  
  onset_model_summaries[[definition$model_id]] <- data.table::data.table(
    model_id = definition$model_id,
    observations = as.integer(nrow(model_data)),
    onset_days = as.integer(sum(model_data$any_episode_start)),
    total_episode_starts = as.integer(sum(model_data$episode_start_count)),
    theta = as.numeric(model$theta),
    log_likelihood = as.numeric(stats::logLik(model)),
    aic = stats::AIC(model),
    bic = stats::BIC(model),
    pearson_dispersion = as.numeric(sum(
      stats::residuals(model, type = "pearson")^2
    ) /
      stats::df.residual(model)),
    converged = model_converged(model)
  )
  
  onset_coefficient_results[[definition$model_id]] <- extract_terms(
    model,
    covariance,
    model_id = definition$model_id,
    analysis_type = "daily_onset_count",
    response_id = "episode_start_count",
    family_id = "negative_binomial",
    sample_id = if (definition$requires_antecedent) {
      "1979_2022_complete_antecedent"
    } else {
      "1979_2022_complete_daily"
    }
  )
  
  onset_residual_acf_results[[definition$model_id]] <-
    calculate_daily_residual_acf(model,
                                 model_data$date,
                                 model_id = definition$model_id,
                                 response_id = "episode_start_count")
}

onset_model_comparison <- data.table::rbindlist(onset_model_summaries, use.names = TRUE, fill = TRUE)

onset_coefficients <- data.table::rbindlist(onset_coefficient_results,
                                            use.names = TRUE,
                                            fill = TRUE)

onset_residual_acf <- data.table::rbindlist(onset_residual_acf_results,
                                            use.names = TRUE,
                                            fill = TRUE)

primary_mjo_onset_effects <- onset_coefficients[model_id == "D1_rmm_coordinates" &
                                                  term %in% c("rmm1", "rmm2")]

active_onset_effect <- onset_coefficients[model_id == "D2_active_indicator" &
                                            term == "activeTRUE"]

phase_onset_effects <- onset_coefficients[model_id == "D3_phase_state" &
                                            grepl("^mjo_stateActive_phase_", term)][, phase := as.integer(sub("mjo_stateActive_phase_", "", term))]

antecedent_onset_effects <- onset_coefficients[model_id == "D4_antecedent_7d_rmm" &
                                                 term %in% c("antecedent_7d_mean_rmm1", "antecedent_7d_mean_rmm2")]


# ============================================================
# Binary onset sensitivity
# ============================================================

binary_formula <- stats::as.formula(paste("any_episode_start ~", background_terms, "+ rmm1 + rmm2"))

binary_model <- fit_logistic(binary_formula, daily_model_data)

if (!model_converged(binary_model)) {
  stop("Binary onset sensitivity model did not converge.", call. = FALSE)
}

binary_covariance <- robust_covariance(binary_model, cluster = daily_model_data$month_date)

binary_onset_effects <- extract_terms(
  binary_model,
  binary_covariance,
  model_id = "B1_any_onset_rmm_coordinates",
  analysis_type = "daily_binary_onset_sensitivity",
  response_id = "any_episode_start",
  family_id = "binomial",
  sample_id = "1979_2022_complete_daily"
)[term %in% c("rmm1", "rmm2")]


# ============================================================
# Conditional severity models with continuous MJO coordinates
# ============================================================

severity_specs <- data.table::data.table(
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
  )
)

severity_data <- episodes[is.finite(mjo_onset_rmm1) &
                            is.finite(mjo_onset_rmm2) &
                            is.finite(z_lag0_nino34) &
                            is.finite(z_lag0_dmi) &
                            is.finite(z_lag0_sam_aao)]

severity_data[, `:=`(
  episode_year = as.integer(format(episode_start_date, "%Y")),
  episode_month = as.integer(format(episode_start_date, "%m")),
  month_factor = factor(as.integer(format(
    episode_start_date, "%m"
  )), levels = 1:12),
  time_centered =
    as.integer(format(episode_start_date, "%Y")) -
    mean(as.integer(format(
      episode_start_date, "%Y"
    )))
)]

severity_models <- list()
severity_coefficients_list <- list()
severity_model_summaries <- list()
severity_index <- 0L

for (response_row in seq_len(nrow(severity_specs))) {
  response_id <- severity_specs$response_id[response_row]
  response_column <- severity_specs$response_column[response_row]
  family_id <- severity_specs$family_id[response_row]
  
  model_data <- data.table::copy(severity_data)[is.finite(get(response_column))]
  model_data[, model_response := as.numeric(get(response_column))]
  model_data <- model_data[model_response > 0]
  
  formula <- stats::as.formula(
    model_response ~
      month_factor +
      time_centered +
      z_lag0_nino34 +
      z_lag0_dmi +
      z_lag0_sam_aao +
      mjo_onset_rmm1 +
      mjo_onset_rmm2
  )
  
  model <- fit_severity_model(formula, model_data, family_id)
  
  if (!model_converged(model)) {
    stop("MJO severity model did not converge: ", response_id, call. = FALSE)
  }
  
  covariance <- robust_covariance(model, cluster = model_data$episode_start_date)
  
  severity_models[[response_id]] <- model
  severity_index <- severity_index + 1L
  
  severity_coefficients_list[[severity_index]] <- extract_terms(
    model,
    covariance,
    model_id = "V1_mjo_rmm_coordinates",
    analysis_type = "conditional_episode_severity",
    response_id = response_id,
    family_id = family_id,
    sample_id = "1979_2022_episode_onsets"
  )
  
  severity_model_summaries[[severity_index]] <- data.table::data.table(
    response_id = response_id,
    family_id = family_id,
    observations = as.integer(nrow(model_data)),
    response_mean = mean(model_data$model_response),
    theta = if (family_id == "negative_binomial") {
      as.numeric(model$theta)
    } else {
      NA_real_
    },
    dispersion = if (family_id == "gamma_log") {
      as.numeric(summary(model)$dispersion)
    } else {
      as.numeric(sum(stats::residuals(model, type = "pearson")^2) /
                   stats::df.residual(model))
    },
    aic = stats::AIC(model),
    converged = model_converged(model)
  )
}

severity_coefficients <- data.table::rbindlist(severity_coefficients_list,
                                               use.names = TRUE,
                                               fill = TRUE)

severity_model_comparison <- data.table::rbindlist(severity_model_summaries,
                                                   use.names = TRUE,
                                                   fill = TRUE)

mjo_severity_effects <- severity_coefficients[term %in% c("mjo_onset_rmm1", "mjo_onset_rmm2")]

mjo_severity_effects[, p_value_fdr_global :=
                       stats::p.adjust(p_value, method = "BH")]

mjo_severity_effects[, p_value_fdr_within_response :=
                       stats::p.adjust(p_value, method = "BH"), by = response_id]


# ============================================================
# Descriptive onset rates by MJO state and season
# ============================================================

mjo_state_exposure <- daily_panel[, .(
  days = as.integer(.N),
  onset_days = as.integer(sum(any_episode_start)),
  episode_starts = as.integer(sum(episode_start_count)),
  onset_day_fraction = mean(any_episode_start),
  episode_starts_per_100_days = 100 * mean(episode_start_count)
), by = .(
  season = data.table::fcase(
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
  mjo_state
)]


# ============================================================
# Contiguous five-year blocked validation of primary daily model
# ============================================================

validation_data <- data.table::copy(daily_model_data)
validation_formula <- stats::as.formula(paste("episode_start_count ~", background_terms, "+ rmm1 + rmm2"))

block_start_years <- seq(min(validation_data$year), max(validation_data$year), by = validation_block_years)

blocked_validation_results <- list()
validation_index <- 0L

for (block_start in block_start_years) {
  block_end <- min(block_start + validation_block_years - 1L,
                   max(validation_data$year))
  
  test_data <- validation_data[year >= block_start &
                                 year <= block_end]
  
  train_data <- validation_data[year < block_start |
                                  year > block_end]
  
  if (nrow(test_data) == 0L || nrow(train_data) == 0L)
    next
  
  model <- fit_nb(validation_formula, train_data, init_theta = primary_nb_initial_theta)
  
  prediction <- as.numeric(stats::predict(model, newdata = test_data, type = "response"))
  
  scores <- log_score(test_data$episode_start_count,
                      prediction,
                      model,
                      "negative_binomial")
  
  validation_index <- validation_index + 1L
  blocked_validation_results[[validation_index]] <- data.table::data.table(
    block_start_year = as.integer(block_start),
    block_end_year = as.integer(block_end),
    test_days = as.integer(nrow(test_data)),
    observed_episode_starts = as.integer(sum(test_data$episode_start_count)),
    predicted_episode_starts = sum(prediction),
    observed_to_predicted_ratio =
      sum(test_data$episode_start_count) / sum(prediction),
    mean_log_score = mean(scores[is.finite(scores)]),
    rmse = sqrt(mean((test_data$episode_start_count - prediction)^2
    )),
    mae = mean(abs(
      test_data$episode_start_count - prediction
    )),
    converged = model_converged(model)
  )
}

blocked_validation <- data.table::rbindlist(blocked_validation_results,
                                            use.names = TRUE,
                                            fill = TRUE)

blocked_validation_summary <- blocked_validation[, .(
  blocks = as.integer(.N),
  test_days = as.integer(sum(test_days)),
  observed_episode_starts = as.integer(sum(observed_episode_starts)),
  predicted_episode_starts = sum(predicted_episode_starts),
  observed_to_predicted_ratio =
    sum(observed_episode_starts) / sum(predicted_episode_starts),
  mean_block_log_score = weighted.mean(mean_log_score, test_days),
  mean_block_rmse = weighted.mean(rmse, test_days),
  mean_block_mae = weighted.mean(mae, test_days),
  all_models_converged = all(converged)
)]


# ============================================================
# Validation summary
# ============================================================

primary_model <- onset_models[["D1_rmm_coordinates"]]
primary_acf <- onset_residual_acf[model_id == "D1_rmm_coordinates" &
                                    is.finite(residual_autocorrelation)]

analysis_validation <- data.table::data.table(
  metric = c(
    "Episode linkage input",
    "Daily MJO input",
    "Monthly background-state input",
    "Daily rows",
    "First date",
    "Last date",
    "Modern episode starts",
    "Days with episode onsets",
    "Maximum episode starts on one day",
    "Primary onset model",
    "Primary negative-binomial theta",
    "Maximum absolute primary residual ACF",
    "Conditional severity responses",
    "Blocked validation blocks",
    "Rainfall exposure interpretation"
  ),
  value = c(
    episode_input_file,
    mjo_daily_file,
    monthly_panel_file,
    as.character(nrow(daily_panel)),
    as.character(min(daily_panel$date)),
    as.character(max(daily_panel$date)),
    as.character(nrow(episodes)),
    as.character(sum(daily_panel$any_episode_start)),
    as.character(max(daily_panel$episode_start_count)),
    "D1_rmm_coordinates",
    as.character(primary_model$theta),
    as.character(max(
      abs(primary_acf$residual_autocorrelation)
    )),
    as.character(nrow(severity_specs)),
    as.character(nrow(blocked_validation)),
    "Catalogue-conditional; daily rainfall-network exposure assumed adequate"
  )
)


# ============================================================
# Save products
# ============================================================

arrow::write_parquet(
  daily_panel,
  file.path(output_dir, "rainfall_daily_episode_onset_panel_v1.parquet"),
  compression = "zstd"
)

arrow::write_parquet(
  onset_model_comparison,
  file.path(
    output_dir,
    "rainfall_mjo_onset_model_comparison_v1.parquet"
  ),
  compression = "zstd"
)

arrow::write_parquet(
  onset_coefficients,
  file.path(output_dir, "rainfall_mjo_onset_coefficients_v1.parquet"),
  compression = "zstd"
)

arrow::write_parquet(
  severity_coefficients,
  file.path(output_dir, "rainfall_mjo_severity_coefficients_v1.parquet"),
  compression = "zstd"
)

arrow::write_parquet(
  blocked_validation,
  file.path(
    output_dir,
    "rainfall_mjo_onset_blocked_validation_v1.parquet"
  ),
  compression = "zstd"
)

saveRDS(
  list(
    onset_models = onset_models,
    binary_model = binary_model,
    severity_models = severity_models,
    onset_model_definitions = onset_model_definitions,
    severity_specs = severity_specs,
    configuration = list(
      analysis_start_date = analysis_start_date,
      analysis_end_date = analysis_end_date,
      confidence_level = confidence_level,
      validation_block_years = validation_block_years,
      primary_model = "D1_rmm_coordinates",
      daily_seasonality = "Two annual Fourier harmonics",
      cluster_robust_unit = "calendar month",
      exposure_interpretation = "Catalogue-conditional"
    ),
    analysis_validation = analysis_validation
  ),
  file.path(output_dir, "rainfall_mjo_episode_models_v1.rds"),
  compress = "xz"
)

write_tables <- list(
  rainfall_mjo_analysis_validation_v1 = analysis_validation,
  rainfall_mjo_onset_model_comparison_v1 = onset_model_comparison,
  rainfall_mjo_onset_coefficients_v1 = onset_coefficients,
  rainfall_mjo_primary_onset_effects_v1 = primary_mjo_onset_effects,
  rainfall_mjo_active_onset_effect_v1 = active_onset_effect,
  rainfall_mjo_phase_onset_effects_v1 = phase_onset_effects,
  rainfall_mjo_antecedent_onset_effects_v1 = antecedent_onset_effects,
  rainfall_mjo_binary_onset_effects_v1 = binary_onset_effects,
  rainfall_mjo_severity_model_comparison_v1 = severity_model_comparison,
  rainfall_mjo_severity_effects_v1 = mjo_severity_effects,
  rainfall_mjo_state_exposure_v1 = mjo_state_exposure,
  rainfall_mjo_onset_residual_acf_v1 = onset_residual_acf,
  rainfall_mjo_onset_blocked_validation_v1 = blocked_validation,
  rainfall_mjo_onset_blocked_validation_summary_v1 = blocked_validation_summary
)

for (table_name in names(write_tables)) {
  data.table::fwrite(write_tables[[table_name]], file.path(table_output_dir, paste0(table_name, ".csv")))
}


# ============================================================
# Console summary
# ============================================================

message("\n========================================")
message("MJO EPISODE-ONSET MODELS COMPLETE")
message("========================================\n")

message("Analysis validation:")
print(analysis_validation)

message("\nDaily onset-model comparison:")
print(onset_model_comparison)

message("\nPrimary continuous RMM onset effects:")
print(primary_mjo_onset_effects[, .(
  term,
  multiplicative_effect,
  multiplicative_conf_low,
  multiplicative_conf_high,
  percent_change,
  p_value
)])

message("\nActive-versus-inactive onset effect:")
print(active_onset_effect[, .(
  term,
  multiplicative_effect,
  multiplicative_conf_low,
  multiplicative_conf_high,
  percent_change,
  p_value
)])

message("\nPhase-specific onset effects relative to inactive MJO:")
print(phase_onset_effects[, .(
  phase,
  multiplicative_effect,
  multiplicative_conf_low,
  multiplicative_conf_high,
  percent_change,
  p_value
)])

message("\nSeven-day antecedent RMM onset effects:")
print(antecedent_onset_effects[, .(
  term,
  multiplicative_effect,
  multiplicative_conf_low,
  multiplicative_conf_high,
  percent_change,
  p_value
)])

message("\nConditional-severity MJO effects:")
print(mjo_severity_effects[, .(
  response_id,
  term,
  multiplicative_effect,
  multiplicative_conf_low,
  multiplicative_conf_high,
  percent_change,
  p_value,
  p_value_fdr_global
)])

message("\nBlocked temporal validation summary:")
print(blocked_validation_summary)

message("\nPrimary onset-model residual autocorrelation:")
print(onset_residual_acf[model_id == "D1_rmm_coordinates" &
                           lag_days %in% c(1L, 2L, 3L, 7L, 14L, 30L)])

message(
  "\nIMPORTANT: Daily onset results remain conditional on the validated ",
  "rainfall episode catalogue because daily rainfall-network exposure is ",
  "currently assumed adequate."
)
