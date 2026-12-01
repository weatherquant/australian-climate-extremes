# ============================================================
# 05_fit_episode_occurrence_models.R
#
# Fit prespecified monthly rainfall-episode occurrence models using
# the complete 1950-2022 national monthly panel produced by script 04.
#
# Primary response:
#   monthly count of validated P97.5 / 200-km spatial rainfall episodes
#
# Primary model:
#   negative-binomial count regression
#   episode_count ~ calendar month + linear time + Nino3.4 + DMI
#
# Sensitivities:
#   - Poisson dispersion diagnostic
#   - ENSO-only and IOD-only models
#   - SOI in place of Nino3.4
#   - post-1979 addition of SAM/AAO
#   - separate lag-0, lag-1, lag-2 and lag-3 models
#   - blocked five-year temporal validation of the primary model
#
# Monthly lags are fitted in separate models and are never entered
# simultaneously because the climate indices are strongly persistent.
#
# No rainfall-event definitions are changed.
# No missing climate-index values are imputed.
# ============================================================


# ============================================================
# Configuration
# ============================================================

panel_input_file <- file.path(
  "data-derived",
  "rainfall_teleconnections",
  "rainfall_monthly_occurrence_panel_v1.parquet"
)

output_dir <- file.path("data-derived", "rainfall_teleconnections")

table_output_dir <- file.path("tables", "rainfall_teleconnections")

analysis_start_date <- as.Date("1950-01-01")
analysis_end_date <- as.Date("2022-12-01")
modern_start_date <- as.Date("1979-01-01")

primary_family <- "negative_binomial"
primary_model_id <- "M3_nino34_dmi_lag0"

monthly_lags <- 0:3
prediction_index_values <- c(-1, 0, 1)

# Five-year contiguous validation blocks. The last block can be shorter.
validation_block_years <- 5L

# Residual autocorrelation is summarised through 24 monthly lags.
maximum_residual_acf_lag <- 24L

# Numerical tolerance for count reconstruction.
count_tolerance <- 1e-10


# ============================================================
# Packages and directories
# ============================================================

required_packages <- c("data.table", "arrow", "MASS")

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

if (!file.exists(panel_input_file)) {
  stop("Monthly rainfall occurrence panel not found: ",
       panel_input_file,
       call. = FALSE)
}


# ============================================================
# Helpers
# ============================================================

resolve_column <- function(candidates, available, label) {
  found <- candidates[candidates %in% available]
  
  if (length(found) == 0L) {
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

safe_max_abs <- function(x) {
  x <- x[is.finite(x)]
  
  if (length(x) == 0L) {
    return(NA_real_)
  }
  
  as.numeric(max(abs(x)))
}

complete_rows <- function(data, columns) {
  if (length(columns) == 0L) {
    return(rep(TRUE, nrow(data)))
  }
  
  Reduce(`&`, lapply(columns, function(column_name) {
    !is.na(data[[column_name]]) &
      is.finite(as.numeric(data[[column_name]]))
  }))
}

fit_poisson <- function(formula, data) {
  stats::glm(
    formula = formula,
    family = stats::poisson(link = "log"),
    data = data
  )
}

fit_negative_binomial <- function(formula, data) {
  suppressWarnings(MASS::glm.nb(
    formula = formula,
    data = data,
    link = log,
    control = stats::glm.control(maxit = 100L)
  ))
}

negative_binomial_log_score <- function(observed, expected, theta) {
  valid <- is.finite(observed) &
    is.finite(expected) &
    expected > 0 &
    is.finite(theta) &
    theta > 0
  
  if (!any(valid)) {
    return(NA_real_)
  }
  
  as.numeric(mean(
    stats::dnbinom(
      x = observed[valid],
      mu = expected[valid],
      size = theta,
      log = TRUE
    )
  ))
}

poisson_log_score <- function(observed, expected) {
  valid <- is.finite(observed) & is.finite(expected) & expected > 0
  
  if (!any(valid)) {
    return(NA_real_)
  }
  
  as.numeric(mean(stats::dpois(
    x = observed[valid],
    lambda = expected[valid],
    log = TRUE
  )))
}

extract_coefficients <- function(model, model_id, family_name, lag_months) {
  coefficient_matrix <- summary(model)$coefficients
  
  result <- data.table::as.data.table(coefficient_matrix, keep.rownames = "term")
  
  # glm and glm.nb use the same first four coefficient columns.
  data.table::setnames(
    result,
    old = names(result)[2:5],
    new = c("estimate", "standard_error", "statistic", "p_value")
  )
  
  result[, `:=`(
    model_id = model_id,
    family = family_name,
    lag_months = as.integer(lag_months),
    incidence_rate_ratio = exp(estimate),
    irr_conf_low = exp(estimate - stats::qnorm(0.975) * standard_error),
    irr_conf_high = exp(estimate + stats::qnorm(0.975) * standard_error)
  )]
  
  data.table::setcolorder(
    result,
    c(
      "model_id",
      "family",
      "lag_months",
      "term",
      "estimate",
      "standard_error",
      "statistic",
      "p_value",
      "incidence_rate_ratio",
      "irr_conf_low",
      "irr_conf_high"
    )
  )
  
  result
}

model_diagnostics <- function(model,
                              model_id,
                              family_name,
                              lag_months,
                              data,
                              poisson_model = NULL) {
  pearson_residuals <- stats::residuals(model, type = "pearson")
  deviance_residuals <- stats::residuals(model, type = "deviance")
  
  residual_df <- stats::df.residual(model)
  
  pearson_dispersion <- if (residual_df > 0L) {
    sum(pearson_residuals^2, na.rm = TRUE) / residual_df
  } else {
    NA_real_
  }
  
  poisson_dispersion <- NA_real_
  
  if (!is.null(poisson_model)) {
    poisson_residuals <- stats::residuals(poisson_model, type = "pearson")
    
    poisson_df <- stats::df.residual(poisson_model)
    
    if (poisson_df > 0L) {
      poisson_dispersion <-
        sum(poisson_residuals^2, na.rm = TRUE) /
        poisson_df
    }
  }
  
  predicted <- stats::predict(model, newdata = data, type = "response")
  
  log_score <- if (family_name == "negative_binomial") {
    negative_binomial_log_score(
      observed = data$episode_count,
      expected = predicted,
      theta = model$theta
    )
  } else {
    poisson_log_score(observed = data$episode_count, expected = predicted)
  }
  
  data.table::data.table(
    model_id = model_id,
    family = family_name,
    lag_months = as.integer(lag_months),
    observations = as.integer(nrow(data)),
    total_episodes = as.integer(sum(data$episode_count)),
    residual_df = as.integer(residual_df),
    log_likelihood = as.numeric(stats::logLik(model)),
    aic = as.numeric(stats::AIC(model)),
    bic = as.numeric(stats::BIC(model)),
    theta = if (family_name == "negative_binomial") {
      as.numeric(model$theta)
    } else {
      NA_real_
    },
    pearson_dispersion = as.numeric(pearson_dispersion),
    poisson_dispersion = as.numeric(poisson_dispersion),
    mean_log_score = as.numeric(log_score),
    mean_observed_count = as.numeric(mean(data$episode_count)),
    mean_fitted_count = as.numeric(mean(predicted)),
    rmse = as.numeric(sqrt(mean((data$episode_count - predicted)^2
    ))),
    maximum_absolute_deviance_residual = safe_max_abs(deviance_residuals),
    converged = isTRUE(model$converged)
  )
}

residual_acf_table <- function(model, model_id, family_name, lag_months) {
  residuals <- stats::residuals(model, type = "pearson")
  
  acf_result <- stats::acf(
    residuals,
    lag.max = maximum_residual_acf_lag,
    plot = FALSE,
    na.action = stats::na.pass
  )
  
  data.table::data.table(
    model_id = model_id,
    family = family_name,
    predictor_lag_months = as.integer(lag_months),
    residual_lag_months = as.integer(round(as.numeric(acf_result$lag))),
    residual_autocorrelation = as.numeric(acf_result$acf)
  )
}

fit_model_pair <- function(model_id, formula, data, lag_months = 0L) {
  poisson_model <- fit_poisson(formula, data)
  negative_binomial_model <- fit_negative_binomial(formula, data)
  
  list(
    poisson = poisson_model,
    negative_binomial = negative_binomial_model,
    coefficients = rbindlist(
      list(
        extract_coefficients(poisson_model, model_id, "poisson", lag_months),
        extract_coefficients(
          negative_binomial_model,
          model_id,
          "negative_binomial",
          lag_months
        )
      ),
      use.names = TRUE,
      fill = TRUE
    ),
    diagnostics = rbindlist(
      list(
        model_diagnostics(poisson_model, model_id, "poisson", lag_months, data),
        model_diagnostics(
          negative_binomial_model,
          model_id,
          "negative_binomial",
          lag_months,
          data,
          poisson_model = poisson_model
        )
      ),
      use.names = TRUE,
      fill = TRUE
    ),
    residual_acf = rbindlist(
      list(
        residual_acf_table(poisson_model, model_id, "poisson", lag_months),
        residual_acf_table(
          negative_binomial_model,
          model_id,
          "negative_binomial",
          lag_months
        )
      ),
      use.names = TRUE,
      fill = TRUE
    )
  )
}


# ============================================================
# Read and validate occurrence panel
# ============================================================

panel <- data.table::as.data.table(arrow::read_parquet(panel_input_file))

if (nrow(panel) == 0L) {
  stop("Monthly occurrence panel contains no rows.", call. = FALSE)
}

month_date_column <- resolve_column(c("month_date", "date", "episode_start_month"),
                                    names(panel),
                                    "monthly panel date")

panel[, month_date := as.Date(get(month_date_column))]

required_panel_columns <- c(
  "episode_count",
  "any_episode",
  "z_lag0_nino34",
  "z_lag0_dmi",
  "z_lag0_soi",
  "z_lag0_sam_aao"
)

missing_panel_columns <- setdiff(required_panel_columns, names(panel))

if (length(missing_panel_columns) > 0L) {
  stop(
    "Monthly occurrence panel is missing required columns: ",
    paste(missing_panel_columns, collapse = ", "),
    call. = FALSE
  )
}

if (nrow(panel) != 876L) {
  stop("Expected 876 monthly rows for 1950-2022 but found ",
       nrow(panel),
       ".",
       call. = FALSE)
}

if (data.table::uniqueN(panel$month_date) != 876L) {
  stop("Monthly occurrence panel contains duplicated dates.", call. = FALSE)
}

if (min(panel$month_date) != analysis_start_date ||
    max(panel$month_date) != analysis_end_date) {
  stop("Monthly occurrence panel does not span January 1950 to December 2022.",
       call. = FALSE)
}

if (any(!is.finite(panel$episode_count)) ||
    any(panel$episode_count < 0) ||
    any(panel$episode_count != round(panel$episode_count))) {
  stop("Monthly episode counts are invalid.", call. = FALSE)
}

if (abs(sum(panel$episode_count) - 5630) > count_tolerance) {
  stop("Monthly episode counts do not reconstruct 5,630 episodes.",
       call. = FALSE)
}

panel[, `:=`(
  year = as.integer(format(month_date, "%Y")),
  month_number = as.integer(format(month_date, "%m")),
  month_factor = factor(as.integer(format(month_date, "%m")), levels = 1:12, labels = month.abb),
  time_years = as.numeric((as.integer(
    format(month_date, "%Y")
  ) - 1950L) +
    (as.integer(
      format(month_date, "%m")
    ) - 1L) / 12),
  modern_period = month_date >= modern_start_date
)]

data.table::setorder(panel, month_date)

# Validate all planned lag columns before fitting any model.
required_lag_columns <- unlist(lapply(c("nino34", "dmi", "soi", "sam_aao"), function(index_id) {
  paste0("z_lag", monthly_lags, "_", index_id)
}), use.names = FALSE)

missing_lag_columns <- setdiff(required_lag_columns, names(panel))

if (length(missing_lag_columns) > 0L) {
  stop(
    "Monthly occurrence panel is missing planned lag columns: ",
    paste(missing_lag_columns, collapse = ", "),
    call. = FALSE
  )
}


# ============================================================
# Prespecified lag-0 model set
# ============================================================

model_definitions <- data.table::data.table(
  model_id = c(
    "M0_baseline",
    "M1_nino34",
    "M2_dmi",
    "M3_nino34_dmi_lag0",
    "M4_soi_dmi_lag0",
    "M5_nino34_dmi_sam_lag0"
  ),
  period = c(
    "1950-2022",
    "1950-2022",
    "1950-2022",
    "1950-2022",
    "1950-2022",
    "1979-2022"
  ),
  start_date = as.Date(
    c(
      "1950-01-01",
      "1950-01-01",
      "1950-01-01",
      "1950-01-01",
      "1950-01-01",
      "1979-01-01"
    )
  ),
  formula_text = c(
    "episode_count ~ month_factor + time_years",
    "episode_count ~ month_factor + time_years + z_lag0_nino34",
    "episode_count ~ month_factor + time_years + z_lag0_dmi",
    "episode_count ~ month_factor + time_years + z_lag0_nino34 + z_lag0_dmi",
    "episode_count ~ month_factor + time_years + z_lag0_soi + z_lag0_dmi",
    "episode_count ~ month_factor + time_years + z_lag0_nino34 + z_lag0_dmi + z_lag0_sam_aao"
  ),
  climate_columns = list(
    character(),
    "z_lag0_nino34",
    "z_lag0_dmi",
    c("z_lag0_nino34", "z_lag0_dmi"),
    c("z_lag0_soi", "z_lag0_dmi"),
    c("z_lag0_nino34", "z_lag0_dmi", "z_lag0_sam_aao")
  )
)

model_objects <- list()
coefficient_results <- list()
diagnostic_results <- list()
residual_acf_results <- list()
model_index <- 0L

for (definition_row in seq_len(nrow(model_definitions))) {
  definition <- model_definitions[definition_row]
  
  model_data <- panel[month_date >= definition$start_date &
                        month_date <= analysis_end_date]
  
  climate_columns <- definition$climate_columns[[1L]]
  
  if (length(climate_columns) > 0L) {
    model_data <- model_data[complete_rows(model_data, climate_columns)]
  }
  
  model_formula <- stats::as.formula(definition$formula_text)
  
  fitted_pair <- fit_model_pair(
    model_id = definition$model_id,
    formula = model_formula,
    data = model_data,
    lag_months = 0L
  )
  
  model_objects[[definition$model_id]] <- fitted_pair
  
  model_index <- model_index + 1L
  coefficient_results[[model_index]] <- fitted_pair$coefficients
  diagnostic_results[[model_index]] <- fitted_pair$diagnostics
  residual_acf_results[[model_index]] <- fitted_pair$residual_acf
}


# ============================================================
# Separate lag sensitivities for primary Nino3.4 + DMI model
# ============================================================

lag_model_objects <- list()
lag_coefficient_results <- list()
lag_diagnostic_results <- list()
lag_residual_acf_results <- list()

for (lag_months in monthly_lags) {
  nino_column <- paste0("z_lag", lag_months, "_nino34")
  dmi_column <- paste0("z_lag", lag_months, "_dmi")
  
  model_id <- paste0("M3_nino34_dmi_lag", lag_months)
  
  model_data <- panel[complete_rows(panel, c(nino_column, dmi_column))]
  
  model_formula <- stats::as.formula(paste0(
    "episode_count ~ month_factor + time_years + ",
    nino_column,
    " + ",
    dmi_column
  ))
  
  fitted_pair <- fit_model_pair(
    model_id = model_id,
    formula = model_formula,
    data = model_data,
    lag_months = lag_months
  )
  
  lag_model_objects[[model_id]] <- fitted_pair
  lag_coefficient_results[[length(lag_coefficient_results) + 1L]] <-
    fitted_pair$coefficients
  lag_diagnostic_results[[length(lag_diagnostic_results) + 1L]] <-
    fitted_pair$diagnostics
  lag_residual_acf_results[[length(lag_residual_acf_results) + 1L]] <-
    fitted_pair$residual_acf
}


# ============================================================
# Combine model outputs
# ============================================================

model_coefficients <- data.table::rbindlist(
  c(coefficient_results, lag_coefficient_results),
  use.names = TRUE,
  fill = TRUE
)

# Lag-0 M3 occurs in both the prespecified model set and lag sensitivity.
model_coefficients <- unique(model_coefficients,
                             by = c("model_id", "family", "lag_months", "term"))

model_diagnostic_table <- data.table::rbindlist(
  c(diagnostic_results, lag_diagnostic_results),
  use.names = TRUE,
  fill = TRUE
)

model_diagnostic_table <- unique(model_diagnostic_table,
                                 by = c("model_id", "family", "lag_months"))

residual_acf <- data.table::rbindlist(
  c(residual_acf_results, lag_residual_acf_results),
  use.names = TRUE,
  fill = TRUE
)

residual_acf <- unique(
  residual_acf,
  by = c(
    "model_id",
    "family",
    "predictor_lag_months",
    "residual_lag_months"
  )
)


# ============================================================
# Incidence-rate-ratio results for climate predictors
# ============================================================

climate_terms <- grep("^z_lag[0-3]_(nino34|dmi|soi|sam_aao)$",
                      model_coefficients$term,
                      value = TRUE)

climate_effects <- model_coefficients[family == primary_family &
                                        term %in% climate_terms]

climate_effects[, index_id := data.table::fcase(
  grepl("nino34$", term),
  "nino34",
  grepl("dmi$", term),
  "dmi",
  grepl("soi$", term),
  "soi",
  grepl("sam_aao$", term),
  "sam_aao",
  default = NA_character_
)]

climate_effects[, percent_change_per_sd :=
                  100 * (incidence_rate_ratio - 1)]

climate_effects[, `:=`(
  percent_change_conf_low = 100 * (irr_conf_low - 1),
  percent_change_conf_high = 100 * (irr_conf_high - 1)
)]


# ============================================================
# Expected counts at -1, 0 and +1 SD
#
# Predictions use the primary joint model and average over all observed
# calendar months and time points. This is marginal standardisation,
# not prediction for one arbitrary reference month.
# ============================================================

primary_model <- model_objects[[primary_model_id]]$negative_binomial

primary_data <- panel[complete_rows(panel, c("z_lag0_nino34", "z_lag0_dmi"))]

prediction_scenarios <- data.table::CJ(nino34_z = prediction_index_values, dmi_z = prediction_index_values)

prediction_results <- vector("list", nrow(prediction_scenarios))

for (scenario_row in seq_len(nrow(prediction_scenarios))) {
  scenario <- prediction_scenarios[scenario_row]
  
  new_data <- data.table::copy(primary_data)
  
  new_data[, `:=`(z_lag0_nino34 = scenario$nino34_z,
                  z_lag0_dmi = scenario$dmi_z)]
  
  link_prediction <- stats::predict(primary_model,
                                    newdata = new_data,
                                    type = "link",
                                    se.fit = TRUE)
  
  mean_count <- mean(exp(link_prediction$fit))
  
  # Delta-style marginal interval obtained by averaging predictions
  # from lower and upper link-scale fitted values.
  lower_count <- mean(exp(
    link_prediction$fit -
      stats::qnorm(0.975) * link_prediction$se.fit
  ))
  
  upper_count <- mean(exp(
    link_prediction$fit +
      stats::qnorm(0.975) * link_prediction$se.fit
  ))
  
  prediction_results[[scenario_row]] <- data.table::data.table(
    model_id = primary_model_id,
    nino34_standard_deviation = scenario$nino34_z,
    dmi_standard_deviation = scenario$dmi_z,
    expected_monthly_episode_count = as.numeric(mean_count),
    conf_low = as.numeric(lower_count),
    conf_high = as.numeric(upper_count)
  )
}

primary_predictions <- data.table::rbindlist(prediction_results, use.names = TRUE, fill = TRUE)


# ============================================================
# Coefficient-stability comparison
# ============================================================

coefficient_stability <- climate_effects[model_id %in% c(
  "M1_nino34",
  "M2_dmi",
  "M3_nino34_dmi_lag0",
  "M4_soi_dmi_lag0",
  "M5_nino34_dmi_sam_lag0"
) &
  lag_months == 0L, .(
    model_id,
    index_id,
    estimate,
    standard_error,
    p_value,
    incidence_rate_ratio,
    irr_conf_low,
    irr_conf_high,
    percent_change_per_sd,
    percent_change_conf_low,
    percent_change_conf_high
  )]


# ============================================================
# Contiguous five-year blocked validation of primary model
#
# Each block is held out once. This assesses temporal transportability;
# it is not random row-wise cross-validation.
# ============================================================

validation_data <- data.table::copy(primary_data)

first_validation_year <- min(validation_data$year)
last_validation_year <- max(validation_data$year)

validation_data[, validation_block :=
                  floor((year - first_validation_year) / validation_block_years) + 1L]

block_table <- validation_data[, .(
  first_year = min(year),
  last_year = max(year),
  months = .N,
  episodes = sum(episode_count)
), by = validation_block]

blocked_validation_results <- vector("list", nrow(block_table))

primary_formula <- stats::as.formula("episode_count ~ month_factor + time_years + z_lag0_nino34 + z_lag0_dmi")

for (block_row in seq_len(nrow(block_table))) {
  held_out_block <- block_table$validation_block[block_row]
  
  training_data <- validation_data[validation_block != held_out_block]
  
  testing_data <- validation_data[validation_block == held_out_block]
  
  fitted_model <- fit_negative_binomial(primary_formula, training_data)
  
  predicted <- stats::predict(fitted_model, newdata = testing_data, type = "response")
  
  blocked_validation_results[[block_row]] <- data.table::data.table(
    model_id = primary_model_id,
    validation_block = held_out_block,
    first_year = min(testing_data$year),
    last_year = max(testing_data$year),
    test_months = nrow(testing_data),
    observed_episodes = sum(testing_data$episode_count),
    predicted_episodes = sum(predicted),
    mean_log_score = negative_binomial_log_score(
      observed = testing_data$episode_count,
      expected = predicted,
      theta = fitted_model$theta
    ),
    rmse = sqrt(mean(
      (testing_data$episode_count - predicted)^2
    )),
    mean_error = mean(predicted - testing_data$episode_count),
    theta = fitted_model$theta,
    converged = isTRUE(fitted_model$converged)
  )
}

blocked_validation <- data.table::rbindlist(blocked_validation_results,
                                            use.names = TRUE,
                                            fill = TRUE)

blocked_validation_summary <- blocked_validation[, .(
  blocks = .N,
  test_months = sum(test_months),
  observed_episodes = sum(observed_episodes),
  predicted_episodes = sum(predicted_episodes),
  observed_to_predicted_ratio =
    sum(observed_episodes) / sum(predicted_episodes),
  mean_block_log_score = mean(mean_log_score),
  mean_block_rmse = mean(rmse),
  mean_absolute_block_error = mean(abs(mean_error)),
  all_models_converged = all(converged)
)]


# ============================================================
# Validation gates
# ============================================================

negative_binomial_diagnostics <- model_diagnostic_table[family == "negative_binomial"]

if (any(!negative_binomial_diagnostics$converged)) {
  stop("One or more negative-binomial occurrence models did not converge.",
       call. = FALSE)
}

if (!primary_model_id %in%
    negative_binomial_diagnostics$model_id) {
  stop("Primary negative-binomial model was not fitted.", call. = FALSE)
}

if (nrow(primary_predictions) != 9L) {
  stop("Expected nine standardised Nino3.4-DMI prediction scenarios.",
       call. = FALSE)
}

if (nrow(blocked_validation) !=
    data.table::uniqueN(validation_data$validation_block)) {
  stop("Blocked validation did not return one result per temporal block.",
       call. = FALSE)
}

if (any(!blocked_validation$converged)) {
  stop("One or more blocked-validation models did not converge.",
       call. = FALSE)
}


# ============================================================
# Compact audit summaries
# ============================================================

model_comparison <- model_diagnostic_table[family == "negative_binomial", .(
  model_id,
  lag_months,
  observations,
  total_episodes,
  theta,
  poisson_dispersion,
  pearson_dispersion,
  log_likelihood,
  aic,
  bic,
  mean_log_score,
  rmse,
  converged
)]

primary_effects <- climate_effects[model_id == primary_model_id &
                                     lag_months == 0L, .(
                                       index_id,
                                       estimate,
                                       standard_error,
                                       p_value,
                                       incidence_rate_ratio,
                                       irr_conf_low,
                                       irr_conf_high,
                                       percent_change_per_sd,
                                       percent_change_conf_low,
                                       percent_change_conf_high
                                     )]

lag_effect_summary <- climate_effects[grepl("^M3_nino34_dmi_lag[0-3]$", model_id), .(
  model_id,
  lag_months,
  index_id,
  incidence_rate_ratio,
  irr_conf_low,
  irr_conf_high,
  percent_change_per_sd,
  p_value
)]

analysis_validation <- data.table::data.table(
  metric = c(
    "Occurrence panel input",
    "Panel rows",
    "Unique months",
    "First month",
    "Last month",
    "Total episodes",
    "Primary family",
    "Primary model",
    "Primary model observations",
    "Primary Poisson dispersion",
    "Primary negative-binomial theta",
    "Blocked validation blocks",
    "Blocked validation months",
    "Rainfall exposure assumption inherited"
  ),
  value = c(
    panel_input_file,
    as.character(nrow(panel)),
    as.character(data.table::uniqueN(panel$month_date)),
    as.character(min(panel$month_date)),
    as.character(max(panel$month_date)),
    as.character(sum(panel$episode_count)),
    primary_family,
    primary_model_id,
    as.character(nrow(primary_data)),
    as.character(model_diagnostic_table[model_id == primary_model_id &
                                          family == "negative_binomial", poisson_dispersion]),
    as.character(primary_model$theta),
    as.character(nrow(blocked_validation)),
    as.character(sum(blocked_validation$test_months)),
    if ("rainfall_exposure_assumed" %in% names(panel)) {
      as.character(any(panel$rainfall_exposure_assumed))
    } else {
      "not_recorded"
    }
  )
)


# ============================================================
# Save validated products
# ============================================================

arrow::write_parquet(
  model_coefficients,
  file.path(
    output_dir,
    "rainfall_episode_occurrence_model_coefficients_v1.parquet"
  ),
  compression = "zstd"
)

arrow::write_parquet(
  primary_predictions,
  file.path(
    output_dir,
    "rainfall_episode_occurrence_primary_predictions_v1.parquet"
  ),
  compression = "zstd"
)

arrow::write_parquet(
  blocked_validation,
  file.path(
    output_dir,
    "rainfall_episode_occurrence_blocked_validation_v1.parquet"
  ),
  compression = "zstd"
)

arrow::write_parquet(
  residual_acf,
  file.path(
    output_dir,
    "rainfall_episode_occurrence_residual_acf_v1.parquet"
  ),
  compression = "zstd"
)

write_rds_objects <- list(
  panel_input_file = panel_input_file,
  configuration = list(
    analysis_start_date = analysis_start_date,
    analysis_end_date = analysis_end_date,
    modern_start_date = modern_start_date,
    primary_family = primary_family,
    primary_model_id = primary_model_id,
    monthly_lags = monthly_lags,
    validation_block_years = validation_block_years,
    maximum_residual_acf_lag = maximum_residual_acf_lag,
    rainfall_exposure_note =
      "Monthly exposure is inherited from script 04 and remains assumed complete unless replaced by a validated monthly exposure product."
  ),
  model_definitions = model_definitions,
  primary_models = model_objects,
  lag_models = lag_model_objects,
  validation_blocks = block_table,
  blocked_validation_summary = blocked_validation_summary,
  analysis_validation = analysis_validation
)

saveRDS(
  write_rds_objects,
  file.path(output_dir, "rainfall_episode_occurrence_models_v1.rds"),
  compress = "xz"
)

fwrite(
  analysis_validation,
  file.path(
    table_output_dir,
    "rainfall_episode_occurrence_analysis_validation_v1.csv"
  )
)

fwrite(
  model_comparison,
  file.path(
    table_output_dir,
    "rainfall_episode_occurrence_model_comparison_v1.csv"
  )
)

fwrite(
  climate_effects,
  file.path(
    table_output_dir,
    "rainfall_episode_occurrence_climate_effects_v1.csv"
  )
)

fwrite(
  primary_effects,
  file.path(
    table_output_dir,
    "rainfall_episode_occurrence_primary_effects_v1.csv"
  )
)

fwrite(
  primary_predictions,
  file.path(
    table_output_dir,
    "rainfall_episode_occurrence_primary_predictions_v1.csv"
  )
)

fwrite(
  coefficient_stability,
  file.path(
    table_output_dir,
    "rainfall_episode_occurrence_coefficient_stability_v1.csv"
  )
)

fwrite(
  lag_effect_summary,
  file.path(
    table_output_dir,
    "rainfall_episode_occurrence_lag_sensitivity_v1.csv"
  )
)

fwrite(
  blocked_validation,
  file.path(
    table_output_dir,
    "rainfall_episode_occurrence_blocked_validation_v1.csv"
  )
)

fwrite(
  blocked_validation_summary,
  file.path(
    table_output_dir,
    "rainfall_episode_occurrence_blocked_validation_summary_v1.csv"
  )
)

fwrite(
  residual_acf,
  file.path(
    table_output_dir,
    "rainfall_episode_occurrence_residual_acf_v1.csv"
  )
)


# ============================================================
# Console summary
# ============================================================

message("\n========================================")
message("RAINFALL EPISODE OCCURRENCE MODELS COMPLETE")
message("========================================\n")

message("Analysis validation:")
print(analysis_validation)

message("\nNegative-binomial model comparison:")
print(model_comparison)

message("\nPrimary lag-0 Nino3.4 + DMI effects:")
print(primary_effects)

message("\nSeparate lag sensitivity:")
print(lag_effect_summary)

message("\nMarginal expected monthly counts at -1, 0 and +1 SD:")
print(primary_predictions)

message("\nBlocked temporal validation summary:")
print(blocked_validation_summary)

message(
  "\nIMPORTANT: Monthly rainfall exposure remains assumed adequate unless a validated monthly exposure product is supplied."
)
