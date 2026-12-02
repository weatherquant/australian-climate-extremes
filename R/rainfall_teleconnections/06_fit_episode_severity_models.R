# ============================================================
# 06_fit_episode_severity_models.R
#
# Fit conditional severity models for validated Australian spatial
# extreme-rainfall episodes linked to teleconnection indices.
#
# Scientific role:
#   - separate episode severity from monthly episode frequency;
#   - estimate ENSO, IOD, SOI and SAM associations conditional on an
#     episode having occurred;
#   - retain the same prespecified climate-index architecture used in
#     the occurrence models;
#   - evaluate lag sensitivity without fitting correlated lags jointly;
#   - use contiguous five-year validation blocks.
#
# Primary period: 1950-2022
# Modern multivariate period: 1979-2022
#
# No rainfall episodes are reconstructed.
# No teleconnection values are imputed.
# ============================================================


# ============================================================
# Configuration
# ============================================================

episode_input_file <- file.path(
  "data-derived",
  "rainfall_teleconnections",
  "rainfall_episodes_with_teleconnections_v1.parquet"
)

output_dir <- file.path("data-derived", "rainfall_teleconnections")

table_output_dir <- file.path("tables", "rainfall_teleconnections")

analysis_start_date <- as.Date("1950-01-01")
analysis_end_date <- as.Date("2022-12-31")
modern_start_date <- as.Date("1979-01-01")
confidence_level <- 0.95
validation_block_years <- 5L
maximum_residual_lag_months <- 24L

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

if (!file.exists(episode_input_file)) {
  stop("Validated episode teleconnection product not found: ",
       episode_input_file,
       call. = FALSE)
}


# ============================================================
# Helpers
# ============================================================

fit_severity_model <- function(data, formula, family_id) {
  if (family_id == "negative_binomial") {
    return(
      MASS::glm.nb(
        formula = formula,
        data = data,
        link = log,
        control = stats::glm.control(maxit = 100L, epsilon = 1e-8)
      )
    )
  }
  
  if (family_id == "gamma_log") {
    return(
      stats::glm(
        formula = formula,
        data = data,
        family = stats::Gamma(link = "log"),
        control = stats::glm.control(maxit = 100)
      )
    )
  }
  
  stop("Unknown severity-model family: ", family_id, call. = FALSE)
}

model_converged <- function(model) {
  isTRUE(model$converged) && all(is.finite(stats::coef(model)))
}

cluster_robust_covariance <- function(model, cluster) {
  sandwich::vcovCL(model, cluster = cluster, type = "HC1")
}

extract_effects <- function(model,
                            covariance,
                            model_id,
                            response_id,
                            family_id,
                            lag_months,
                            period_id) {
  beta <- stats::coef(model)
  se <- sqrt(diag(covariance))
  z_value <- beta / se
  alpha <- 1 - confidence_level
  critical <- stats::qnorm(1 - alpha / 2)
  
  result <- data.table::data.table(
    term = names(beta),
    estimate = as.numeric(beta),
    robust_standard_error = as.numeric(se),
    z_value = as.numeric(z_value),
    p_value = as.numeric(2 * stats::pnorm(abs(z_value), lower.tail = FALSE)),
    conf_low = as.numeric(beta - critical * se),
    conf_high = as.numeric(beta + critical * se)
  )
  
  result[, `:=`(
    model_id = model_id,
    response_id = response_id,
    family_id = family_id,
    lag_months = as.integer(lag_months),
    period_id = period_id,
    multiplicative_effect = exp(estimate),
    multiplicative_conf_low = exp(conf_low),
    multiplicative_conf_high = exp(conf_high),
    percent_change_per_unit = 100 * (exp(estimate) - 1),
    percent_change_conf_low = 100 * (exp(conf_low) - 1),
    percent_change_conf_high = 100 * (exp(conf_high) - 1)
  )]
  
  result[]
}

model_fit_summary <- function(model,
                              model_id,
                              response_id,
                              family_id,
                              lag_months,
                              period_id,
                              data) {
  pearson_residuals <- stats::residuals(model, type = "pearson")
  residual_df <- stats::df.residual(model)
  
  data.table::data.table(
    model_id = model_id,
    response_id = response_id,
    family_id = family_id,
    lag_months = as.integer(lag_months),
    period_id = period_id,
    observations = as.integer(nrow(data)),
    first_date = min(data$episode_start_date),
    last_date = max(data$episode_start_date),
    response_mean = mean(data$model_response),
    response_median = median(data$model_response),
    theta = if (family_id == "negative_binomial") {
      as.numeric(model$theta)
    } else {
      NA_real_
    },
    dispersion = if (family_id == "gamma_log") {
      as.numeric(summary(model)$dispersion)
    } else {
      as.numeric(sum(pearson_residuals^2) / residual_df)
    },
    log_likelihood = as.numeric(stats::logLik(model)),
    aic = stats::AIC(model),
    bic = stats::BIC(model),
    converged = model_converged(model)
  )
}

calculate_monthly_residual_acf <- function(model,
                                           data,
                                           model_id,
                                           response_id,
                                           family_id) {
  residual_data <- data.table::data.table(
    month_date = data$episode_start_month,
    residual = as.numeric(stats::residuals(model, type = "pearson"))
  )
  
  monthly_residuals <- residual_data[, .(mean_residual = mean(residual)), by = month_date]
  
  complete_months <- data.table::data.table(month_date = seq(
    min(monthly_residuals$month_date),
    max(monthly_residuals$month_date),
    by = "month"
  ))
  
  monthly_residuals <- monthly_residuals[complete_months, on = "month_date"]
  
  # Months without episodes have no conditional-severity residual.
  # Linear interpolation is not used. ACF is calculated on available
  # consecutive monthly pairs by lag.
  results <- lapply(1:maximum_residual_lag_months, function(selected_lag) {
    x <- monthly_residuals$mean_residual
    valid <- seq_along(x) > selected_lag &
      is.finite(x) &
      is.finite(data.table::shift(x, selected_lag))
    
    shifted <- data.table::shift(x, selected_lag)
    
    data.table::data.table(
      model_id = model_id,
      response_id = response_id,
      family_id = family_id,
      lag_months = as.integer(selected_lag),
      paired_months = as.integer(sum(valid)),
      residual_autocorrelation = if (sum(valid) >= 3L) {
        stats::cor(x[valid], shifted[valid])
      } else {
        NA_real_
      }
    )
  })
  
  data.table::rbindlist(results)
}

prediction_grid <- function(data) {
  data.table::CJ(
    episode_month = 1:12,
    nino34_sd = c(-1, 0, 1),
    dmi_sd = c(-1, 0, 1)
  )[, `:=`(
    month_factor = factor(episode_month, levels = 1:12),
    time_centered = 0,
    z_lag0_nino34 = nino34_sd,
    z_lag0_dmi = dmi_sd
  )]
}

marginal_predictions <- function(model,
                                 covariance,
                                 response_id,
                                 family_id,
                                 model_id) {
  grid <- prediction_grid(NULL)
  design <- stats::model.matrix(stats::delete.response(stats::terms(model)), data = grid)
  
  beta <- stats::coef(model)
  linear_predictor <- as.numeric(design %*% beta)
  linear_variance <- rowSums((design %*% covariance) * design)
  critical <- stats::qnorm(1 - (1 - confidence_level) / 2)
  
  grid[, `:=`(
    expected_response = exp(linear_predictor),
    conf_low = exp(linear_predictor - critical * sqrt(linear_variance)),
    conf_high = exp(linear_predictor + critical * sqrt(linear_variance))
  )]
  
  grid[, .(
    expected_response = mean(expected_response),
    conf_low = mean(conf_low),
    conf_high = mean(conf_high)
  ), by = .(nino34_sd, dmi_sd)][, `:=`(response_id = response_id,
                                       family_id = family_id,
                                       model_id = model_id)][]
}

log_score <- function(observed, predicted, model, family_id) {
  predicted <- pmax(predicted, .Machine$double.eps)
  
  if (family_id == "negative_binomial") {
    return(stats::dnbinom(
      x = observed,
      mu = predicted,
      size = model$theta,
      log = TRUE
    ))
  }
  
  if (family_id == "gamma_log") {
    dispersion <- summary(model)$dispersion
    shape <- 1 / dispersion
    scale <- predicted * dispersion
    
    return(stats::dgamma(
      x = observed,
      shape = shape,
      scale = scale,
      log = TRUE
    ))
  }
  
  rep(NA_real_, length(observed))
}


# ============================================================
# Read and validate episode product
# ============================================================

episodes <- data.table::as.data.table(arrow::read_parquet(episode_input_file))

required_columns <- c(
  "episode_id",
  "episode_start_date",
  "episode_start_month",
  "episode_year",
  "episode_month",
  "modern_period",
  "z_lag0_nino34",
  "z_lag0_dmi",
  "z_lag0_soi",
  "z_lag0_sam_aao",
  "response_duration_days",
  "response_unique_stations",
  "response_maximum_simultaneous_stations",
  "response_maximum_area_km2",
  "response_maximum_rainfall_mm",
  "response_maximum_threshold_ratio"
)

required_columns <- c(required_columns, unlist(lapply(1:3, function(selected_lag) {
  paste0("z_lag", selected_lag, "_", c("nino34", "dmi"))
})))

missing_columns <- setdiff(required_columns, names(episodes))

if (length(missing_columns) > 0L) {
  stop(
    "Episode teleconnection product is missing required columns: ",
    paste(missing_columns, collapse = ", "),
    call. = FALSE
  )
}

if (anyDuplicated(episodes$episode_id) > 0L) {
  stop("Episode identifiers are duplicated.", call. = FALSE)
}

episodes[, `:=`(
  episode_start_date = as.Date(episode_start_date),
  episode_start_month = as.Date(episode_start_month),
  episode_month = as.integer(episode_month),
  episode_year = as.integer(episode_year),
  month_factor = factor(episode_month, levels = 1:12),
  time_centered = episode_year - mean(episode_year)
)]

episodes <- episodes[episode_start_date >= analysis_start_date &
                       episode_start_date <= analysis_end_date]

if (nrow(episodes) == 0L) {
  stop("No episodes remain in 1950-2022.", call. = FALSE)
}

duration_audit <- episodes[, .(
  episodes =
    as.integer(.N),
  
  minimum_duration_days =
    as.numeric(min(response_duration_days)),
  
  median_duration_days =
    as.numeric(median(response_duration_days)),
  
  mean_duration_days =
    as.numeric(mean(response_duration_days)),
  
  maximum_duration_days =
    as.numeric(max(response_duration_days)),
  
  one_day_episodes =
    as.integer(sum(response_duration_days ==
                     1)),
  
  proportion_one_day =
    as.numeric(mean(response_duration_days ==
                      1))
)]


if (any(!is.finite(episodes$response_duration_days)) ||
    any(episodes$response_duration_days <=
        0)) {
  stop("Episode duration contains missing, non-finite or non-positive values.",
       call. = FALSE)
}

# ============================================================
# Model definitions
# ============================================================

model_definitions <- data.table::data.table(
  model_id = c(
    "S0_baseline",
    "S1_nino34",
    "S2_dmi",
    "S3_nino34_dmi_lag0",
    "S4_soi_dmi_lag0",
    "S5_nino34_dmi_sam_lag0"
  ),
  period_id = c(
    "historical",
    "historical",
    "historical",
    "historical",
    "historical_soi_sensitivity",
    "modern"
  ),
  lag_months = 0L,
  predictors = c(
    "month_factor + time_centered",
    "month_factor + time_centered + z_lag0_nino34",
    "month_factor + time_centered + z_lag0_dmi",
    "month_factor + time_centered + z_lag0_nino34 + z_lag0_dmi",
    "month_factor + time_centered + z_lag0_soi + z_lag0_dmi",
    "month_factor + time_centered + z_lag0_nino34 + z_lag0_dmi + z_lag0_sam_aao"
  )
)

lag_definitions <- data.table::data.table(
  model_id = paste0("S3_nino34_dmi_lag", 1:3),
  period_id = "historical",
  lag_months = 1:3,
  predictors = paste0(
    "month_factor + time_centered + z_lag",
    1:3,
    "_nino34 + z_lag",
    1:3,
    "_dmi"
  )
)

model_definitions <- data.table::rbindlist(list(model_definitions, lag_definitions), use.names = TRUE)


# ============================================================
# Fit prespecified severity models
# ============================================================

model_objects <- list()
model_summaries <- list()
coefficient_results <- list()
residual_acf_results <- list()
prediction_results <- list()
result_index <- 0L

for (response_row in seq_len(nrow(response_specs))) {
  response_id <- response_specs$response_id[response_row]
  response_column <- response_specs$response_column[response_row]
  family_id <- response_specs$family_id[response_row]
  
  for (model_row in seq_len(nrow(model_definitions))) {
    definition <- model_definitions[model_row]
    
    model_data <- data.table::copy(episodes)
    
    if (definition$period_id == "modern") {
      model_data <- model_data[episode_start_date >= modern_start_date]
    }
    
    predictor_terms <- all.vars(stats::as.formula(paste("~", definition$predictors)))
    
    required_model_columns <- c(response_column, predictor_terms)
    
    complete <- Reduce(`&`, lapply(model_data[, ..required_model_columns], function(x) {
      if (is.factor(x)) {
        !is.na(x)
      } else {
        is.finite(x)
      }
    }))
    
    model_data <- model_data[complete]
    model_data[, model_response := as.numeric(get(response_column))]
    
    if (family_id == "negative_binomial") {
      model_data <- model_data[model_response >= 1]
    } else {
      model_data <- model_data[model_response > 0]
    }
    
    formula <- stats::as.formula(paste("model_response ~", definition$predictors))
    
    model <- fit_severity_model(data = model_data,
                                formula = formula,
                                family_id = family_id)
    
    if (!model_converged(model)) {
      stop(
        "Severity model did not converge: ",
        definition$model_id,
        " / ",
        response_id,
        call. = FALSE
      )
    }
    
    covariance <- cluster_robust_covariance(model, cluster = model_data$episode_start_month)
    
    model_key <- paste(response_id, definition$model_id, sep = "__")
    model_objects[[model_key]] <- model
    
    result_index <- result_index + 1L
    
    model_summaries[[result_index]] <- model_fit_summary(
      model = model,
      model_id = definition$model_id,
      response_id = response_id,
      family_id = family_id,
      lag_months = definition$lag_months,
      period_id = definition$period_id,
      data = model_data
    )
    
    coefficient_results[[result_index]] <- extract_effects(
      model = model,
      covariance = covariance,
      model_id = definition$model_id,
      response_id = response_id,
      family_id = family_id,
      lag_months = definition$lag_months,
      period_id = definition$period_id
    )
    
    residual_acf_results[[result_index]] <- calculate_monthly_residual_acf(
      model = model,
      data = model_data,
      model_id = definition$model_id,
      response_id = response_id,
      family_id = family_id
    )
    
    if (definition$model_id == "S3_nino34_dmi_lag0") {
      prediction_results[[response_id]] <- marginal_predictions(
        model = model,
        covariance = covariance,
        response_id = response_id,
        family_id = family_id,
        model_id = definition$model_id
      )
    }
  }
}

model_comparison <- data.table::rbindlist(model_summaries)
severity_coefficients <- data.table::rbindlist(coefficient_results)
residual_acf_table <- data.table::rbindlist(residual_acf_results)
primary_predictions <- data.table::rbindlist(prediction_results)


# ============================================================
# Primary and lag-effect summaries
# ============================================================

primary_terms <- c("z_lag0_nino34", "z_lag0_dmi")

primary_effects <- severity_coefficients[model_id == "S3_nino34_dmi_lag0" &
                                           term %in% primary_terms][, index_id := data.table::fcase(grepl("nino34", term),
                                                                                                    "nino34",
                                                                                                    grepl("dmi", term),
                                                                                                    "dmi",
                                                                                                    default = NA_character_)][]

lag_effect_summary <- severity_coefficients[grepl("^S3_nino34_dmi_lag[0-3]$", model_id) &
                                              grepl("nino34|dmi", term)][, index_id := data.table::fcase(grepl("nino34", term),
                                                                                                         "nino34",
                                                                                                         grepl("dmi", term),
                                                                                                         "dmi",
                                                                                                         default = NA_character_)][]


# ============================================================
# Five-year blocked validation of primary S3 models
# ============================================================

years <- sort(unique(episodes$episode_year))
block_start_years <- seq(min(years), max(years), by = validation_block_years)

validation_results <- list()
validation_index <- 0L

for (response_row in seq_len(nrow(response_specs))) {
  response_id <- response_specs$response_id[response_row]
  response_column <- response_specs$response_column[response_row]
  family_id <- response_specs$family_id[response_row]
  
  validation_data <- data.table::copy(episodes)[is.finite(get(response_column)) &
                                                  is.finite(z_lag0_nino34) &
                                                  is.finite(z_lag0_dmi)]
  
  validation_data[, model_response := as.numeric(get(response_column))]
  
  if (family_id == "negative_binomial") {
    validation_data <- validation_data[model_response >= 1]
  } else {
    validation_data <- validation_data[model_response > 0]
  }
  
  for (block_start in block_start_years) {
    block_end <- min(block_start + validation_block_years - 1L, max(years))
    
    test_data <- validation_data[episode_year >= block_start &
                                   episode_year <= block_end]
    
    train_data <- validation_data[episode_year < block_start |
                                    episode_year > block_end]
    
    if (nrow(test_data) == 0L || nrow(train_data) == 0L) {
      next
    }
    
    validation_model <- fit_severity_model(
      data = train_data,
      formula = model_response ~
        month_factor +
        time_centered +
        z_lag0_nino34 +
        z_lag0_dmi,
      family_id = family_id
    )
    
    prediction <- as.numeric(stats::predict(validation_model, newdata = test_data, type = "response"))
    
    scores <- log_score(
      observed = test_data$model_response,
      predicted = prediction,
      model = validation_model,
      family_id = family_id
    )
    
    validation_index <- validation_index + 1L
    
    validation_results[[validation_index]] <- data.table::data.table(
      response_id = response_id,
      family_id = family_id,
      block_start_year = as.integer(block_start),
      block_end_year = as.integer(block_end),
      test_episodes = as.integer(nrow(test_data)),
      observed_mean = mean(test_data$model_response),
      predicted_mean = mean(prediction),
      observed_to_predicted_ratio = mean(test_data$model_response) / mean(prediction),
      mean_log_score = mean(scores[is.finite(scores)]),
      rmse = sqrt(mean((test_data$model_response - prediction)^2
      )),
      mae = mean(abs(
        test_data$model_response - prediction
      )),
      converged = model_converged(validation_model)
    )
  }
}

blocked_validation <- data.table::rbindlist(validation_results)

blocked_validation_summary <- blocked_validation[, .(
  blocks = as.integer(.N),
  test_episodes = as.integer(sum(test_episodes)),
  observed_mean = weighted.mean(observed_mean, test_episodes),
  predicted_mean = weighted.mean(predicted_mean, test_episodes),
  observed_to_predicted_ratio =
    weighted.mean(observed_mean, test_episodes) /
    weighted.mean(predicted_mean, test_episodes),
  mean_block_log_score = weighted.mean(mean_log_score, test_episodes),
  mean_block_rmse = weighted.mean(rmse, test_episodes),
  mean_block_mae = weighted.mean(mae, test_episodes),
  all_models_converged = all(converged)
), by = .(response_id, family_id)]


# ============================================================
# Validation summary
# ============================================================

primary_model_rows <- model_comparison[model_id == "S3_nino34_dmi_lag0"]

maximum_primary_residual_acf <- residual_acf_table[model_id == "S3_nino34_dmi_lag0" &
                                                     is.finite(residual_autocorrelation), max(abs(residual_autocorrelation))]

analysis_validation <- data.table::data.table(
  metric = c(
    "Episode linkage input",
    "Episode rows",
    "Unique episodes",
    "First episode start",
    "Last episode start",
    "Responses modelled",
    "Primary model",
    "Primary response families",
    "Cluster-robust unit",
    "Validation block width years",
    "Maximum absolute primary monthly residual ACF"
  ),
  value = c(
    episode_input_file,
    as.character(nrow(episodes)),
    as.character(data.table::uniqueN(episodes$episode_id)),
    as.character(min(episodes$episode_start_date)),
    as.character(max(episodes$episode_start_date)),
    as.character(nrow(response_specs)),
    "S3_nino34_dmi_lag0",
    "Gamma-log duration and positive continuous responses; negative binomial station-count responses",
    "Episode start month",
    as.character(validation_block_years),
    as.character(maximum_primary_residual_acf)
  )
)


# ============================================================
# Save products
# ============================================================

arrow::write_parquet(
  model_comparison,
  file.path(
    output_dir,
    "rainfall_episode_severity_model_comparison_v1.parquet"
  ),
  compression = "zstd"
)

arrow::write_parquet(
  severity_coefficients,
  file.path(
    output_dir,
    "rainfall_episode_severity_coefficients_v1.parquet"
  ),
  compression = "zstd"
)

arrow::write_parquet(
  primary_predictions,
  file.path(
    output_dir,
    "rainfall_episode_severity_predictions_v1.parquet"
  ),
  compression = "zstd"
)

arrow::write_parquet(
  blocked_validation,
  file.path(
    output_dir,
    "rainfall_episode_severity_blocked_validation_v1.parquet"
  ),
  compression = "zstd"
)

saveRDS(
  list(
    models = model_objects,
    response_specs = response_specs,
    model_definitions = model_definitions,
    configuration = list(
      analysis_start_date = analysis_start_date,
      analysis_end_date = analysis_end_date,
      modern_start_date = modern_start_date,
      confidence_level = confidence_level,
      validation_block_years = validation_block_years,
      clustered_standard_errors = "episode_start_month",
      primary_model = "S3_nino34_dmi_lag0"
    ),
    analysis_validation = analysis_validation
  ),
  file.path(output_dir, "rainfall_episode_severity_models_v1.rds"),
  compress = "xz"
)

fwrite(
  analysis_validation,
  file.path(
    table_output_dir,
    "rainfall_episode_severity_analysis_validation_v1.csv"
  )
)

fwrite(
  model_comparison,
  file.path(
    table_output_dir,
    "rainfall_episode_severity_model_comparison_v1.csv"
  )
)

fwrite(
  severity_coefficients,
  file.path(
    table_output_dir,
    "rainfall_episode_severity_coefficients_v1.csv"
  )
)

fwrite(
  primary_effects,
  file.path(
    table_output_dir,
    "rainfall_episode_severity_primary_effects_v1.csv"
  )
)

fwrite(
  lag_effect_summary,
  file.path(
    table_output_dir,
    "rainfall_episode_severity_lag_effects_v1.csv"
  )
)

fwrite(
  primary_predictions,
  file.path(
    table_output_dir,
    "rainfall_episode_severity_predictions_v1.csv"
  )
)

fwrite(
  residual_acf_table,
  file.path(
    table_output_dir,
    "rainfall_episode_severity_residual_acf_v1.csv"
  )
)

fwrite(
  blocked_validation,
  file.path(
    table_output_dir,
    "rainfall_episode_severity_blocked_validation_v1.csv"
  )
)

fwrite(
  blocked_validation_summary,
  file.path(
    table_output_dir,
    "rainfall_episode_severity_blocked_validation_summary_v1.csv"
  )
)


# ============================================================
# Console summary
# ============================================================

message("\n========================================")
message("RAINFALL EPISODE SEVERITY MODELS COMPLETE")
message("========================================\n")

message("Analysis validation:")
print(analysis_validation)

message("\nEpisode-duration audit:")

print(duration_audit)

message("\nPrimary lag-0 Nino3.4 + DMI effects:")
print(primary_effects[, .(
  response_id,
  family_id,
  index_id,
  multiplicative_effect,
  multiplicative_conf_low,
  multiplicative_conf_high,
  percent_change_per_unit,
  p_value
)])

message("\nSeparate lag sensitivity:")
print(lag_effect_summary[, .(
  response_id,
  lag_months,
  index_id,
  multiplicative_effect,
  multiplicative_conf_low,
  multiplicative_conf_high,
  percent_change_per_unit,
  p_value
)])

message("\nMarginal severity predictions at -1, 0 and +1 SD:")
print(primary_predictions)

message("\nBlocked temporal validation summary:")
print(blocked_validation_summary)

message("\nPrimary-model residual autocorrelation:")
print(residual_acf_table[model_id == "S3_nino34_dmi_lag0" &
                           lag_months %in% c(1L, 2L, 3L, 6L, 12L), .(response_id,
                                                                     lag_months,
                                                                     paired_months,
                                                                     residual_autocorrelation)])
