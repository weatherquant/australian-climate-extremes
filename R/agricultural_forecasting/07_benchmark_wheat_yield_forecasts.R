# ============================================================
# 07_benchmark_wheat_yield_forecasts.R
# Retrospective rolling-origin June wheat yield forecast benchmark
# Run from repository root after 06.
# Requires data.table and arrow. Does not download or alter inputs.
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
})

root <- file.path('data-derived', 'agricultural_forecasting')
table_dir <- file.path('tables', 'agricultural_forecasting')
dir.create(table_dir, recursive=TRUE, showWarnings=FALSE)
training_path <- file.path(root, 'wheat_historical_yield_weather_training_v1.parquet')
evaluation_path <- file.path(root, 'wheat_forecast_weather_evaluation_v1.parquet')
for (path in c(training_path, evaluation_path)) {
  if (!file.exists(path)) stop('Missing input: ', path)
}

train <- as.data.table(read_parquet(training_path))
eval <- as.data.table(read_parquet(evaluation_path))
stage <- 'winter_first_forecast'
states <- c('NSW','QLD','SA','VIC','WA')
# Training crop year must precede evaluation crop year by at least two.
# This is a conservative crop-year proxy, NOT verification of the
# original historical publication date of a revised outcome.
training_gap_years <- 2L
minimum_training_years <- 15L
rain_col <- 'rain_total_mm_pre_sowing_jan_mar'
tmax_col <- 'tmax_mean_c_pre_sowing_jan_mar'

required_train <- c('state_code','crop_year_start','forecast_stage',
                    'realised_yield_t_per_ha',rain_col,tmax_col)
required_eval <- c('report_number','publication_date','forecast_stage',
                   'state_code','crop_year','crop_year_start','forecast_area_thousand_ha',
                   'abares_forecast_yield','abares_forecast_production_kt',
                   'realised_yield_t_per_ha','realised_production_kt',rain_col,tmax_col)
for (pair in list(list(x=train,cols=required_train,label='training'),
                  list(x=eval,cols=required_eval,label='evaluation'))) {
  absent <- setdiff(pair$cols,names(pair$x))
  if (length(absent)) stop(pair$label,' missing: ',paste(absent,collapse=', '))
}
train <- train[forecast_stage == stage & state_code %in% states]
eval <- eval[forecast_stage == stage & state_code %in% states &
               is.finite(realised_yield_t_per_ha) & is.finite(realised_production_kt) &
               is.finite(forecast_area_thousand_ha) & forecast_area_thousand_ha > 0 &
               is.finite(abares_forecast_production_kt)]
if (!nrow(eval)) stop('No evaluable June forecasts with mature outcomes')
if (anyDuplicated(train,by=c('state_code','crop_year_start')))
  stop('Duplicated historical training state-year')
if (anyDuplicated(eval,by=c('report_number','state_code','crop_year')))
  stop('Duplicated evaluation vintage')
if (any(!is.finite(eval[[rain_col]]) | !is.finite(eval[[tmax_col]])))
  stop('Missing June evaluation weather predictor')

# Avoid in-sample prediction and future harvests; train pooled weather
# model with state fixed effects and two predictors. No tuning on the
# 2020+ evaluation years. State means provide a robust reference.
results <- vector('list',nrow(eval))
audit <- vector('list',nrow(eval))
for (i in seq_len(nrow(eval))) {
  e <- eval[i]
  cutoff_year <- as.integer(e$crop_year_start) - training_gap_years
  history <- train[crop_year_start <= cutoff_year &
                     is.finite(realised_yield_t_per_ha) &
                     is.finite(get(rain_col)) & is.finite(get(tmax_col))]
  if (nrow(history) == 0L) stop('No historical training rows')
  if (any(history$crop_year_start >= e$crop_year_start))
    stop('Future crop year entered training')
  state_history <- history[state_code == e$state_code]
  if (uniqueN(state_history$crop_year_start) < minimum_training_years)
    stop('Insufficient historical seasons for ',e$state_code,' ',e$crop_year)
  if (!all(states %in% history$state_code))
    stop('Missing states in historical training pool')
  # Explicit factor levels prevent predict() errors in rolling fits.
  history[, state_factor := factor(state_code,levels=states)]
  e[, state_factor := factor(state_code,levels=states)]
  model <- lm(
    realised_yield_t_per_ha ~ state_factor +
      rain_total_mm_pre_sowing_jan_mar + tmax_mean_c_pre_sowing_jan_mar,
    data=history
  )
  if (anyNA(coef(model))) stop('Rank-deficient weather model at ',e$crop_year)
  weather_yield <- as.numeric(predict(model,newdata=e))
  mean_yield <- mean(state_history$realised_yield_t_per_ha)
  # Yield forecasts must be positive; floor is predeclared, not tuned.
  weather_yield <- max(0.01,weather_yield)
  mean_yield <- max(0.01,mean_yield)
  results[[i]] <- data.table(
    report_number=e$report_number,
    publication_date=as.Date(e$publication_date),
    state_code=e$state_code,
    crop_year=e$crop_year,
    crop_year_start=e$crop_year_start,
    forecast_stage=stage,
    realised_yield_t_per_ha=e$realised_yield_t_per_ha,
    realised_production_kt=e$realised_production_kt,
    abares_forecast_yield=e$abares_forecast_yield,
    abares_forecast_production_kt=e$abares_forecast_production_kt,
    abares_forecast_area_thousand_ha=e$forecast_area_thousand_ha,
    state_mean_yield=mean_yield,
    weather_model_yield=weather_yield,
    state_mean_production_kt=e$forecast_area_thousand_ha*mean_yield,
    weather_model_production_kt=e$forecast_area_thousand_ha*weather_yield,
    presowing_rain_mm=e[[rain_col]],
    presowing_tmax_c=e[[tmax_col]])
  audit[[i]] <- data.table(report_number=e$report_number,
                           state_code=e$state_code,crop_year=e$crop_year,
                           training_max_crop_year=max(history$crop_year_start),
                           training_min_crop_year=min(history$crop_year_start),
                           training_rows=nrow(history),
                           training_state_rows=nrow(state_history),
                           weather_model_r_squared=summary(model)$r.squared)
}
predictions <- rbindlist(results)
fit_audit <- rbindlist(audit)
models <- c(abares='abares_forecast_production_kt',
            state_mean='state_mean_production_kt',
            weather='weather_model_production_kt')
long <- rbindlist(lapply(names(models),function(name) {
  d <- predictions[,.(report_number,publication_date,state_code,crop_year,
                      crop_year_start,realised_production_kt)]
  d[,`:=`(model=name,forecast_production_kt=predictions[[models[[name]]]])]
  d[,`:=`(error_kt=forecast_production_kt-realised_production_kt,
          absolute_error_kt=abs(forecast_production_kt-realised_production_kt),
          ape_percent=100*abs(forecast_production_kt-realised_production_kt)/
            fifelse(realised_production_kt>0,realised_production_kt,NA_real_))]
  d
}),use.names=TRUE)
metrics <- long[,.(n=.N,bias_kt=mean(error_kt),mae_kt=mean(absolute_error_kt),
                   rmse_kt=sqrt(mean(error_kt^2)),mape_percent=mean(ape_percent,na.rm=TRUE)),
                by=model][match(names(models),model)]
by_state <- long[,.(n=.N,mae_kt=mean(absolute_error_kt),
                    rmse_kt=sqrt(mean(error_kt^2)),mape_percent=mean(ape_percent,na.rm=TRUE)),
                 by=.(state_code,model)][order(state_code,match(model,names(models)))]
by_year <- long[,.(n=.N,mae_kt=mean(absolute_error_kt),
                   rmse_kt=sqrt(mean(error_kt^2))),by=.(crop_year,model)]
# Matched, paired improvements relative to ABARES at each state-year.
paired <- dcast(long,state_code+crop_year+report_number~model,
                value.var='absolute_error_kt')
paired[,`:=`(weather_improvement_kt=abares-weather,
             mean_improvement_kt=abares-state_mean)]

arrow::write_parquet(predictions,file.path(root,'wheat_june_rolling_forecast_predictions_v1.parquet'),compression='zstd')
fwrite(metrics,file.path(table_dir,'wheat_june_rolling_forecast_metrics_v1.csv'))
fwrite(by_state,file.path(table_dir,'wheat_june_rolling_forecast_by_state_v1.csv'))
fwrite(by_year,file.path(table_dir,'wheat_june_rolling_forecast_by_year_v1.csv'))
fwrite(paired,file.path(table_dir,'wheat_june_rolling_forecast_paired_v1.csv'))
fwrite(fit_audit,file.path(table_dir,'wheat_june_rolling_training_audit_v1.csv'))
saveRDS(list(version='v1',stage=stage,training_gap_years=training_gap_years,
             minimum_training_years=minimum_training_years,
             model_formula='yield ~ state fixed effects + Jan-Mar rainfall + Jan-Mar Tmax',
             caution=c('Retrospective outcomes may contain revisions unavailable at historical issue dates.',
                       'Weather is retrospective NASA POWER, not archived operational vintage.',
                       'Wheat geography is fixed retrospective spatial exposure.',
                       'State mean and weather production forecasts use contemporaneous ABARES area.',
                       'Only 2020-2024 mature forecast cases are evaluated; state-years are dependent.',
                       'Two-year crop-year training gap is a proxy, not a verified outcome vintage.')),
        file.path(root,'wheat_june_rolling_forecast_provenance_v1.rds'))
cat('\nJUNE ROLLING-ORIGIN BENCHMARK COMPLETE\n')
cat('Matched forecast records:',nrow(predictions),'\n')
print(metrics)
cat('\nPaired mean absolute-error improvement over ABARES (kt):\n')
print(paired[,.(weather=mean(weather_improvement_kt),state_mean=mean(mean_improvement_kt))])
