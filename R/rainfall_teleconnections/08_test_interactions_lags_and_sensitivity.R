# ============================================================
# 08_test_interactions_lags_and_sensitivity.R
#
# Formal sensitivity analysis for rainfall teleconnection models.
#
# Scientific role:
#   - formally test seasonal heterogeneity using a single complete
#     monthly interaction model;
#   - compare Nino 3.4 and SOI on identical historical samples;
#   - compare modern models with and without SAM on identical months;
#   - control false-discovery rate across seasonal severity effects;
#   - test whether teleconnections affect the probability that an
#     episode persists for more than one day;
#   - retain an explicit catalogue-conditional interpretation while
#     monthly rainfall exposure remains assumed adequate.
#
# Primary period: 1950-2022
# Modern period: 1979-2022
#
# No rainfall episodes are reconstructed.
# No climate-index values are imputed.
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

seasonal_spatial_effects_file <- file.path(
  "data-derived",
  "rainfall_teleconnections",
  "rainfall_teleconnection_seasonal_spatial_effects_v1.parquet"
)

output_dir <- file.path("data-derived", "rainfall_teleconnections")

table_output_dir <- file.path("tables", "rainfall_teleconnections")

analysis_start_date <- as.Date("1950-01-01")
analysis_end_date <- as.Date("2022-12-31")
modern_start_date <- as.Date("1979-01-01")
confidence_level <- 0.95
maximum_residual_lag_months <- 24L
fdr_method <- "BH"
fdr_alpha <- 0.05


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

required_files <- c(occurrence_panel_file,
                    episode_file,
                    seasonal_spatial_effects_file)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0L) {
  stop("Required input files are missing:\n",
       paste(missing_files, collapse = "\n"),
       call. = FALSE)
}


# ============================================================
# Helpers
# ============================================================

model_converged <- function(model) {
  isTRUE(model$converged) &&
    all(is.finite(stats::coef(model)))
}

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
    control = stats::glm.control(maxit = 100L, epsilon = 1e-8)
  )
}

robust_covariance <- function(model, cluster = NULL) {
  if (is.null(cluster)) {
    return(sandwich::vcovHC(model, type = "HC1"))
  }
  
  sandwich::vcovCL(model, cluster = cluster, type = "HC1")
}

extract_terms <- function(model,
                          covariance,
                          model_id,
                          analysis_type,
                          period_id,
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
    period_id = period_id,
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

wald_test_terms <- function(model,
                            covariance,
                            terms,
                            test_id,
                            model_id) {
  coefficient_names <- names(stats::coef(model))
  selected <- intersect(terms, coefficient_names)
  
  if (length(selected) == 0L) {
    return(
      data.table::data.table(
        test_id = test_id,
        model_id = model_id,
        tested_terms = NA_character_,
        degrees_of_freedom = 0L,
        chi_square = NA_real_,
        p_value = NA_real_
      )
    )
  }
  
  beta <- stats::coef(model)[selected]
  sub_cov <- covariance[selected, selected, drop = FALSE]
  
  inverse_cov <- tryCatch(
    solve(sub_cov),
    error = function(e)
      MASS::ginv(sub_cov)
  )
  
  statistic <- as.numeric(t(beta) %*% inverse_cov %*% beta)
  
  data.table::data.table(
    test_id = test_id,
    model_id = model_id,
    tested_terms = paste(selected, collapse = ";"),
    degrees_of_freedom = as.integer(length(selected)),
    chi_square = statistic,
    p_value = stats::pchisq(statistic, df = length(selected), lower.tail = FALSE)
  )
}

calculate_residual_acf <- function(model, dates, model_id) {
  residual_data <- data.table::data.table(month_date = as.Date(dates),
                                          residual = as.numeric(stats::residuals(model, type = "pearson")))
  
  data.table::setorder(residual_data, month_date)
  x <- residual_data$residual
  
  data.table::rbindlist(lapply(seq_len(maximum_residual_lag_months), function(selected_lag) {
    shifted <- data.table::shift(x, selected_lag)
    valid <- is.finite(x) & is.finite(shifted)
    
    data.table::data.table(
      model_id = model_id,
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

season_effects_from_interaction <- function(model,
                                            covariance,
                                            index_variable,
                                            index_label,
                                            model_id) {
  seasons <- c("DJF", "MAM", "JJA", "SON")
  beta <- stats::coef(model)
  coefficient_names <- names(beta)
  critical <- stats::qnorm(1 - (1 - confidence_level) / 2)
  
  result <- lapply(seasons, function(selected_season) {
    contrast <- rep(0, length(beta))
    names(contrast) <- coefficient_names
    
    contrast[index_variable] <- 1
    
    if (selected_season != "DJF") {
      candidate_names <- c(
        paste0("season", selected_season, ":", index_variable),
        paste0(index_variable, ":season", selected_season)
      )
      
      interaction_term <- candidate_names[candidate_names %in% coefficient_names][1L]
      
      if (!is.na(interaction_term)) {
        contrast[interaction_term] <- 1
      }
    }
    
    estimate <- sum(contrast * beta)
    variance <- as.numeric(t(contrast) %*% covariance %*% contrast)
    se <- sqrt(variance)
    
    data.table::data.table(
      model_id = model_id,
      season = selected_season,
      index_id = index_label,
      estimate = estimate,
      robust_standard_error = se,
      p_value = 2 * stats::pnorm(abs(estimate / se), lower.tail = FALSE),
      multiplicative_effect = exp(estimate),
      multiplicative_conf_low = exp(estimate - critical * se),
      multiplicative_conf_high = exp(estimate + critical * se),
      percent_change_per_sd = 100 * (exp(estimate) - 1)
    )
  })
  
  data.table::rbindlist(result)
}


# ============================================================
# Read and validate inputs
# ============================================================

monthly_panel <- data.table::as.data.table(arrow::read_parquet(occurrence_panel_file))

episodes <- data.table::as.data.table(arrow::read_parquet(episode_file))

seasonal_spatial_effects <- data.table::as.data.table(arrow::read_parquet(seasonal_spatial_effects_file))

required_monthly_columns <- c(
  "month_date",
  "episode_count",
  "month",
  "season",
  "year",
  "z_lag0_nino34",
  "z_lag0_dmi",
  "z_lag0_soi",
  "z_lag0_sam_aao",
  "rainfall_exposure_assumed"
)

missing_monthly_columns <- setdiff(required_monthly_columns, names(monthly_panel))

if (length(missing_monthly_columns) > 0L) {
  stop(
    "Occurrence panel is missing required columns: ",
    paste(missing_monthly_columns, collapse = ", "),
    call. = FALSE
  )
}

required_episode_columns <- c(
  "episode_id",
  "episode_start_date",
  "episode_start_month",
  "episode_year",
  "episode_month",
  "response_duration_days",
  "z_lag0_nino34",
  "z_lag0_dmi"
)

missing_episode_columns <- setdiff(required_episode_columns, names(episodes))

if (length(missing_episode_columns) > 0L) {
  stop(
    "Episode linkage product is missing required columns: ",
    paste(missing_episode_columns, collapse = ", "),
    call. = FALSE
  )
}

monthly_panel[, `:=`(
  month_date = as.Date(month_date),
  year = as.integer(year),
  month = as.integer(month),
  month_factor = factor(month, levels = 1:12),
  season = factor(season, levels = c("DJF", "MAM", "JJA", "SON"))
)]

monthly_panel <- monthly_panel[month_date >= analysis_start_date &
                                 month_date <= analysis_end_date]

monthly_panel[, time_centered := year - mean(year)]

episodes[, `:=`(
  episode_start_date = as.Date(episode_start_date),
  episode_start_month = as.Date(episode_start_month),
  episode_year = as.integer(episode_year),
  episode_month = as.integer(episode_month),
  month_factor = factor(episode_month, levels = 1:12),
  time_centered = episode_year - mean(episode_year),
  multi_day = as.integer(response_duration_days > 1)
)]

episodes <- episodes[episode_start_date >= analysis_start_date &
                       episode_start_date <= analysis_end_date]

if (nrow(monthly_panel) != 876L) {
  stop(
    "Expected exactly 876 monthly rows for 1950-2022; found ",
    nrow(monthly_panel),
    ".",
    call. = FALSE
  )
}

if (anyDuplicated(monthly_panel$month_date) > 0L) {
  stop("Occurrence panel contains duplicated months.", call. = FALSE)
}

if (anyDuplicated(episodes$episode_id) > 0L) {
  stop("Episode linkage product contains duplicated episode IDs.",
       call. = FALSE)
}


# ============================================================
# Full-series seasonal interaction occurrence model
# ============================================================

interaction_data <- monthly_panel[is.finite(episode_count) &
                                    is.finite(z_lag0_nino34) &
                                    is.finite(z_lag0_dmi) &
                                    !is.na(season)]


interaction_data[, season :=
                   factor(as.character(season), levels = c("DJF", "MAM", "JJA", "SON"))]


if (anyNA(interaction_data$season)) {
  stop("Seasonal interaction data contain missing season values.",
       call. = FALSE)
}


# Calendar month already represents the seasonal mean structure.
# We therefore estimate season-specific teleconnection slopes
# directly, without adding a redundant season main effect.

interaction_formula <- stats::as.formula(
  episode_count ~
    month_factor +
    time_centered +
    z_lag0_nino34:season +
    z_lag0_dmi:season
)


interaction_design <- stats::model.matrix(interaction_formula, data = interaction_data)


interaction_design_rank <-
  qr(interaction_design)$rank


interaction_design_columns <-
  ncol(interaction_design)


if (interaction_design_rank !=
    interaction_design_columns) {
  stop(
    "Seasonal interaction design matrix is rank deficient: rank ",
    interaction_design_rank,
    " of ",
    interaction_design_columns,
    " columns.",
    call. = FALSE
  )
}


# Initialise theta close to the stable national M3 estimate
# obtained in script 05.

interaction_model <- fit_nb(formula =
                              interaction_formula,
                            
                            data =
                              interaction_data,
                            
                            init_theta =
                              7.8)


if (!model_converged(interaction_model) ||
    !is.finite(interaction_model$theta)) {
  stop(
    "Seasonal interaction occurrence model did not converge cleanly. ",
    "Estimated theta = ",
    interaction_model$theta,
    "; design rank = ",
    interaction_design_rank,
    "/",
    interaction_design_columns,
    ".",
    call. = FALSE
  )
}


interaction_covariance <- robust_covariance(interaction_model)


interaction_coefficients <- extract_terms(
  interaction_model,
  interaction_covariance,
  
  model_id =
    "I1_nino34_dmi_by_season",
  
  analysis_type =
    "seasonal_interaction_occurrence",
  
  period_id =
    "1950_2022",
  
  sample_id =
    "complete_876_months"
)

# ============================================================
# Direct season-specific ENSO and IOD effects
#
# The model parameterises one slope directly for each season:
#
#   z_lag0_nino34:seasonDJF
#   z_lag0_nino34:seasonMAM
#   z_lag0_nino34:seasonJJA
#   z_lag0_nino34:seasonSON
#
# and equivalently for DMI.
# ============================================================

interaction_beta <- stats::coef(interaction_model)


interaction_se <- sqrt(diag(interaction_covariance))


interaction_critical <- stats::qnorm(1 -
                                       (1 - confidence_level) /
                                       2)


seasonal_effect_rows <- list()

seasonal_effect_index <- 0L


for (selected_index in
     c("nino34", "dmi")) {
  for (selected_season in
       c("DJF", "MAM", "JJA", "SON")) {
    candidate_term_names <- c(
      paste0("z_lag0_", selected_index, ":season", selected_season),
      paste0("season", selected_season, ":z_lag0_", selected_index)
    )
    
    
    term_name <- candidate_term_names[candidate_term_names %in%
                                        names(interaction_beta)][1L]
    
    
    if (length(term_name) == 0L ||
        is.na(term_name)) {
      stop(
        "Expected seasonal coefficient not found for ",
        selected_index,
        " / ",
        selected_season,
        call. = FALSE
      )
    }
    
    beta <- as.numeric(interaction_beta[term_name])
    
    
    se <- as.numeric(interaction_se[term_name])
    
    
    conf_low <-
      beta -
      interaction_critical *
      se
    
    
    conf_high <-
      beta +
      interaction_critical *
      se
    
    
    seasonal_effect_index <-
      seasonal_effect_index +
      1L
    
    
    seasonal_effect_rows[[seasonal_effect_index]] <- data.table::data.table(
      model_id =
        "I1_nino34_dmi_by_season",
      
      analysis_type =
        "seasonal_interaction_occurrence",
      
      period_id =
        "1950_2022",
      
      sample_id =
        "complete_876_months",
      
      season =
        selected_season,
      
      index_id =
        selected_index,
      
      term =
        term_name,
      
      estimate =
        beta,
      
      robust_standard_error =
        se,
      
      z_value =
        beta /
        se,
      
      p_value =
        2 *
        stats::pnorm(abs(beta /
                           se), lower.tail =
                       FALSE),
      
      conf_low =
        conf_low,
      
      conf_high =
        conf_high,
      
      multiplicative_effect =
        exp(beta),
      
      multiplicative_conf_low =
        exp(conf_low),
      
      multiplicative_conf_high =
        exp(conf_high),
      
      percent_change_per_sd =
        100 *
        (exp(beta) -
           1),
      
      percent_change_conf_low =
        100 *
        (exp(conf_low) -
           1),
      
      percent_change_conf_high =
        100 *
        (exp(conf_high) -
           1)
    )
  }
}


seasonal_interaction_effects <-
  data.table::rbindlist(seasonal_effect_rows, use.names =
                          TRUE, fill =
                          TRUE)


data.table::setorder(seasonal_interaction_effects, season, index_id)


# ============================================================
# Formal tests of seasonal heterogeneity
#
# H0:
#   DJF slope = MAM slope = JJA slope = SON slope
#
# This is a 3-df Wald test for each teleconnection index.
# ============================================================

wald_equal_seasonal_slopes <- function(model, covariance, index_id) {
  beta <- stats::coef(model)
  
  
  coefficient_names <- names(beta)
  
  
  season_names <- c("DJF", "MAM", "JJA", "SON")
  
  
  seasonal_terms <- vapply(season_names, function(selected_season) {
    candidate_term_names <- c(
      paste0("z_lag0_", index_id, ":season", selected_season),
      paste0("season", selected_season, ":z_lag0_", index_id)
    )
    
    
    matched_term <- candidate_term_names[candidate_term_names %in%
                                           coefficient_names]
    
    
    if (length(matched_term) == 0L) {
      stop(
        "Required seasonal coefficient is missing for ",
        index_id,
        " / ",
        selected_season,
        call. = FALSE
      )
    }
    
    
    matched_term[[1L]]
  }, character(1))
  
  
  if (!all(seasonal_terms %in%
           coefficient_names)) {
    stop("Required seasonal coefficients are missing for ",
         index_id,
         ".",
         call. = FALSE)
  }
  
  
  restriction_matrix <- matrix(
    0,
    nrow =
      3L,
    ncol =
      length(beta),
    dimnames =
      list(
        c("MAM_minus_DJF", "JJA_minus_DJF", "SON_minus_DJF"),
        coefficient_names
      )
  )
  
  
  # MAM - DJF
  
  restriction_matrix[1L, seasonal_terms[2L]] <- 1
  
  restriction_matrix[1L, seasonal_terms[1L]] <- -1
  
  
  # JJA - DJF
  
  restriction_matrix[2L, seasonal_terms[3L]] <- 1
  
  restriction_matrix[2L, seasonal_terms[1L]] <- -1
  
  
  # SON - DJF
  
  restriction_matrix[3L, seasonal_terms[4L]] <- 1
  
  restriction_matrix[3L, seasonal_terms[1L]] <- -1
  
  
  restrictions <-
    restriction_matrix %*%
    beta
  
  
  restriction_covariance <-
    restriction_matrix %*%
    covariance %*%
    t(restriction_matrix)
  
  
  statistic <- as.numeric(t(restrictions) %*%
                            solve(restriction_covariance, restrictions))
  
  
  degrees_of_freedom <-
    nrow(restriction_matrix)
  
  
  data.table::data.table(
    model_id =
      "I1_nino34_dmi_by_season",
    
    index_id =
      index_id,
    
    null_hypothesis =
      paste("Equal", index_id, "slopes in DJF, MAM, JJA and SON"),
    
    wald_chisq =
      statistic,
    
    degrees_of_freedom =
      as.integer(degrees_of_freedom),
    
    p_value =
      stats::pchisq(statistic, df =
                      degrees_of_freedom, lower.tail =
                      FALSE)
  )
}


seasonal_heterogeneity_tests <-
  data.table::rbindlist(
    list(
      wald_equal_seasonal_slopes(
        model =
          interaction_model,
        covariance =
          interaction_covariance,
        index_id =
          "nino34"
      ),
      
      wald_equal_seasonal_slopes(
        model =
          interaction_model,
        covariance =
          interaction_covariance,
        index_id =
          "dmi"
      )
    ),
    use.names =
      TRUE,
    fill =
      TRUE
  )

interaction_residual_acf <- calculate_residual_acf(interaction_model, interaction_data$month_date, model_id = "I1_nino34_dmi_by_season")

# ============================================================
# Matched-sample Nino 3.4 versus SOI sensitivity
# ============================================================

matched_historical <- monthly_panel[is.finite(episode_count) &
                                      is.finite(z_lag0_nino34) &
                                      is.finite(z_lag0_soi) &
                                      is.finite(z_lag0_dmi)]

nino_matched_model <- fit_nb(
  episode_count ~
    month_factor +
    time_centered +
    z_lag0_nino34 +
    z_lag0_dmi,
  matched_historical
)

soi_matched_model <- fit_nb(
  episode_count ~
    month_factor +
    time_centered +
    z_lag0_soi +
    z_lag0_dmi,
  matched_historical
)

matched_nino_cov <- robust_covariance(nino_matched_model)
matched_soi_cov <- robust_covariance(soi_matched_model)

matched_enso_effects <- data.table::rbindlist(list(
  extract_terms(
    nino_matched_model,
    matched_nino_cov,
    model_id = "E1_nino34_dmi_matched",
    analysis_type = "matched_enso_sensitivity",
    period_id = "1950_2022",
    sample_id = "matched_872_months"
  ),
  extract_terms(
    soi_matched_model,
    matched_soi_cov,
    model_id = "E2_soi_dmi_matched",
    analysis_type = "matched_enso_sensitivity",
    period_id = "1950_2022",
    sample_id = "matched_872_months"
  )
))[term %in% c("z_lag0_nino34", "z_lag0_soi", "z_lag0_dmi")]

matched_enso_model_comparison <- data.table::data.table(
  model_id = c("E1_nino34_dmi_matched", "E2_soi_dmi_matched"),
  observations = nrow(matched_historical),
  total_episodes = sum(matched_historical$episode_count),
  theta = c(nino_matched_model$theta, soi_matched_model$theta),
  log_likelihood = c(as.numeric(stats::logLik(nino_matched_model)), as.numeric(stats::logLik(soi_matched_model))),
  aic = c(
    stats::AIC(nino_matched_model),
    stats::AIC(soi_matched_model)
  ),
  bic = c(
    stats::BIC(nino_matched_model),
    stats::BIC(soi_matched_model)
  ),
  converged = c(
    model_converged(nino_matched_model),
    model_converged(soi_matched_model)
  )
)


# ============================================================
# Matched modern-period SAM sensitivity
# ============================================================

modern_data <- monthly_panel[month_date >= modern_start_date &
                               is.finite(episode_count) &
                               is.finite(z_lag0_nino34) &
                               is.finite(z_lag0_dmi) &
                               is.finite(z_lag0_sam_aao)]

modern_without_sam <- fit_nb(episode_count ~
                               month_factor +
                               time_centered +
                               z_lag0_nino34 +
                               z_lag0_dmi,
                             modern_data)

modern_with_sam <- fit_nb(
  episode_count ~
    month_factor +
    time_centered +
    z_lag0_nino34 +
    z_lag0_dmi +
    z_lag0_sam_aao,
  modern_data
)

modern_without_sam_cov <- robust_covariance(modern_without_sam)
modern_with_sam_cov <- robust_covariance(modern_with_sam)

sam_sensitivity_effects <- data.table::rbindlist(list(
  extract_terms(
    modern_without_sam,
    modern_without_sam_cov,
    model_id = "A1_modern_without_sam",
    analysis_type = "matched_sam_sensitivity",
    period_id = "1979_2022",
    sample_id = "matched_528_months"
  ),
  extract_terms(
    modern_with_sam,
    modern_with_sam_cov,
    model_id = "A2_modern_with_sam",
    analysis_type = "matched_sam_sensitivity",
    period_id = "1979_2022",
    sample_id = "matched_528_months"
  )
))[term %in% c("z_lag0_nino34", "z_lag0_dmi", "z_lag0_sam_aao")]

sam_model_comparison <- data.table::data.table(
  model_id = c("A1_modern_without_sam", "A2_modern_with_sam"),
  observations = nrow(modern_data),
  total_episodes = sum(modern_data$episode_count),
  theta = c(modern_without_sam$theta, modern_with_sam$theta),
  log_likelihood = c(as.numeric(stats::logLik(modern_without_sam)), as.numeric(stats::logLik(modern_with_sam))),
  aic = c(stats::AIC(modern_without_sam), stats::AIC(modern_with_sam)),
  bic = c(stats::BIC(modern_without_sam), stats::BIC(modern_with_sam)),
  converged = c(
    model_converged(modern_without_sam),
    model_converged(modern_with_sam)
  )
)

# ============================================================
# Likelihood-ratio test for adding SAM
#
# Both models use the identical 1979-2022 monthly sample.
# Calculate the nested-model LRT directly rather than relying
# on the structure returned by anova.negbin().
# ============================================================

sam_loglik_without <- stats::logLik(modern_without_sam)


sam_loglik_with <- stats::logLik(modern_with_sam)


sam_lrt_statistic <- 2 * (as.numeric(sam_loglik_with) -
                            as.numeric(sam_loglik_without))


sam_lrt_df <- attr(sam_loglik_with, "df") -
  attr(sam_loglik_without, "df")


if (!is.finite(sam_lrt_statistic) ||
    !is.finite(sam_lrt_df) ||
    sam_lrt_df <= 0) {
  stop("Could not construct the nested SAM likelihood-ratio test.",
       call. = FALSE)
}


sam_lrt <- data.table::data.table(
  comparison =
    "modern_with_sam_vs_without_sam",
  
  degrees_of_freedom =
    as.integer(sam_lrt_df),
  
  likelihood_ratio =
    as.numeric(sam_lrt_statistic),
  
  p_value =
    stats::pchisq(sam_lrt_statistic, df =
                    sam_lrt_df, lower.tail =
                    FALSE)
)


# ============================================================
# False-discovery-rate audit for seasonal severity effects
# ============================================================

seasonal_severity_effects <- seasonal_spatial_effects[analysis_type == "seasonal_severity" &
                                                        index_id %in% c("nino34", "dmi")]

if (nrow(seasonal_severity_effects) == 0L) {
  stop("No seasonal severity effects were found in the 07 output.",
       call. = FALSE)
}

seasonal_severity_fdr <- data.table::copy(seasonal_severity_effects)

seasonal_severity_fdr[, p_value_fdr_global := stats::p.adjust(p_value, method = fdr_method)]

seasonal_severity_fdr[, p_value_fdr_within_response := stats::p.adjust(p_value, method = fdr_method), by = response_id]

seasonal_severity_fdr[, `:=`(
  significant_raw_0_05 = p_value < 0.05,
  significant_fdr_global_0_05 = p_value_fdr_global < fdr_alpha,
  significant_fdr_within_response_0_05 =
    p_value_fdr_within_response < fdr_alpha
)]

fdr_summary <- seasonal_severity_fdr[, .(
  tests = .N,
  raw_p_below_0_05 = sum(significant_raw_0_05),
  fdr_global_below_0_05 = sum(significant_fdr_global_0_05),
  fdr_within_response_below_0_05 =
    sum(significant_fdr_within_response_0_05)
), by = response_id]


# ============================================================
# Multi-day episode sensitivity
# ============================================================

multiday_data <- episodes[is.finite(multi_day) &
                            is.finite(z_lag0_nino34) &
                            is.finite(z_lag0_dmi)]

multiday_model <- fit_logistic(multi_day ~
                                 month_factor +
                                 time_centered +
                                 z_lag0_nino34 +
                                 z_lag0_dmi,
                               multiday_data)

if (!model_converged(multiday_model)) {
  stop("Multi-day episode sensitivity model did not converge.", call. = FALSE)
}

multiday_covariance <- robust_covariance(multiday_model, cluster = multiday_data$episode_start_month)

multiday_effects <- extract_terms(
  multiday_model,
  multiday_covariance,
  model_id = "D1_multiday_logistic",
  analysis_type = "multiday_sensitivity",
  period_id = "1950_2022",
  sample_id = "all_episodes"
)[term %in% c("z_lag0_nino34", "z_lag0_dmi")][, index_id := data.table::fcase(grepl("nino34", term),
                                                                              "nino34",
                                                                              grepl("dmi", term),
                                                                              "dmi",
                                                                              default = NA_character_)][]

multiday_audit <- multiday_data[, .(
  episodes = .N,
  one_day_episodes = sum(multi_day == 0L),
  multi_day_episodes = sum(multi_day == 1L),
  multi_day_fraction = mean(multi_day == 1L)
)]


# ============================================================
# Validation summary
# ============================================================

maximum_full_series_residual_acf <- interaction_residual_acf[is.finite(residual_autocorrelation), max(abs(residual_autocorrelation))]

analysis_validation <- data.table::data.table(
  metric = c(
    "Occurrence panel input",
    "Episode linkage input",
    "Seasonal-spatial effects input",
    "Complete monthly rows",
    "Seasonal interaction model observations",
    "Matched ENSO sensitivity months",
    "Matched modern SAM months",
    "Multi-day episode observations",
    "Seasonal severity tests",
    "FDR method",
    "Maximum absolute full-series residual ACF",
    "Rainfall exposure assumed",
    "Primary interpretation"
  ),
  value = c(
    occurrence_panel_file,
    episode_file,
    seasonal_spatial_effects_file,
    as.character(nrow(monthly_panel)),
    as.character(nrow(interaction_data)),
    as.character(nrow(matched_historical)),
    as.character(nrow(modern_data)),
    as.character(nrow(multiday_data)),
    as.character(nrow(seasonal_severity_fdr)),
    fdr_method,
    as.character(maximum_full_series_residual_acf),
    as.character(any(
      monthly_panel$rainfall_exposure_assumed
    )),
    paste(
      "Catalogue-conditional inference:",
      "monthly rainfall exposure remains assumed adequate"
    )
  )
)


# ============================================================
# Save products
# ============================================================

all_effects <- data.table::rbindlist(
  list(
    seasonal_interaction_effects,
    matched_enso_effects,
    sam_sensitivity_effects,
    multiday_effects
  ),
  use.names = TRUE,
  fill = TRUE
)

arrow::write_parquet(
  all_effects,
  file.path(
    output_dir,
    "rainfall_teleconnection_sensitivity_effects_v1.parquet"
  ),
  compression = "zstd"
)

arrow::write_parquet(
  seasonal_severity_fdr,
  file.path(
    output_dir,
    "rainfall_teleconnection_seasonal_severity_fdr_v1.parquet"
  ),
  compression = "zstd"
)

arrow::write_parquet(
  interaction_residual_acf,
  file.path(
    output_dir,
    "rainfall_teleconnection_interaction_residual_acf_v1.parquet"
  ),
  compression = "zstd"
)

saveRDS(
  list(
    models = list(
      seasonal_interaction = interaction_model,
      matched_nino34 = nino_matched_model,
      matched_soi = soi_matched_model,
      modern_without_sam = modern_without_sam,
      modern_with_sam = modern_with_sam,
      multiday = multiday_model
    ),
    configuration = list(
      analysis_start_date = analysis_start_date,
      analysis_end_date = analysis_end_date,
      modern_start_date = modern_start_date,
      confidence_level = confidence_level,
      fdr_method = fdr_method,
      fdr_alpha = fdr_alpha,
      rainfall_exposure_interpretation =
        "Catalogue-conditional; monthly exposure assumed adequate"
    ),
    validation = analysis_validation
  ),
  file.path(
    output_dir,
    "rainfall_teleconnection_sensitivity_models_v1.rds"
  ),
  compress = "xz"
)

output_tables <- list(
  rainfall_teleconnection_sensitivity_validation_v1.csv =
    analysis_validation,
  rainfall_teleconnection_seasonal_interaction_effects_v1.csv =
    seasonal_interaction_effects,
  rainfall_teleconnection_seasonal_heterogeneity_tests_v1.csv =
    seasonal_heterogeneity_tests,
  rainfall_teleconnection_interaction_residual_acf_v1.csv =
    interaction_residual_acf,
  rainfall_teleconnection_matched_enso_effects_v1.csv =
    matched_enso_effects,
  rainfall_teleconnection_matched_enso_model_comparison_v1.csv =
    matched_enso_model_comparison,
  rainfall_teleconnection_sam_sensitivity_effects_v1.csv =
    sam_sensitivity_effects,
  rainfall_teleconnection_sam_model_comparison_v1.csv =
    sam_model_comparison,
  rainfall_teleconnection_sam_likelihood_ratio_v1.csv =
    sam_lrt,
  rainfall_teleconnection_seasonal_severity_fdr_v1.csv =
    seasonal_severity_fdr,
  rainfall_teleconnection_fdr_summary_v1.csv =
    fdr_summary,
  rainfall_teleconnection_multiday_effects_v1.csv =
    multiday_effects,
  rainfall_teleconnection_multiday_audit_v1.csv =
    multiday_audit
)

for (file_name in names(output_tables)) {
  data.table::fwrite(output_tables[[file_name]], file.path(table_output_dir, file_name))
}


# ============================================================
# Console summary
# ============================================================

message("\n========================================")
message("RAINFALL TELECONNECTION SENSITIVITY ANALYSIS COMPLETE")
message("========================================\n")

message("Analysis validation:")
print(analysis_validation)

message("\nFormal seasonal heterogeneity tests:")
print(seasonal_heterogeneity_tests)

message("\nSeason effects from the full monthly interaction model:")
print(seasonal_interaction_effects[, .(
  season,
  index_id,
  multiplicative_effect,
  multiplicative_conf_low,
  multiplicative_conf_high,
  percent_change_per_sd,
  p_value
)])

message("\nMatched Nino 3.4 versus SOI sensitivity:")
print(matched_enso_effects[, .(
  model_id,
  term,
  multiplicative_effect,
  multiplicative_conf_low,
  multiplicative_conf_high,
  percent_change,
  p_value
)])

message("\nMatched modern-period SAM sensitivity:")
print(sam_sensitivity_effects[, .(
  model_id,
  term,
  multiplicative_effect,
  multiplicative_conf_low,
  multiplicative_conf_high,
  percent_change,
  p_value
)])
print(sam_lrt)

message("\nSeasonal-severity false-discovery-rate summary:")
print(fdr_summary)

message("\nMulti-day episode sensitivity:")
print(multiday_audit)
print(multiday_effects[, .(
  index_id,
  multiplicative_effect,
  multiplicative_conf_low,
  multiplicative_conf_high,
  percent_change,
  p_value
)])

message("\nFull-series interaction-model residual autocorrelation:")
print(interaction_residual_acf[lag_months %in% c(1L, 2L, 3L, 6L, 12L), .(lag_months, paired_months, residual_autocorrelation)])

if (any(monthly_panel$rainfall_exposure_assumed)) {
  message(
    "\nIMPORTANT: Results remain conditional on the validated rainfall ",
    "episode catalogue because monthly rainfall-network exposure is ",
    "currently recorded as assumed adequate."
  )
}
