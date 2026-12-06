# ============================================================
# 09_benchmark_september_wheat_yield.R
# Exploratory rolling-origin September wheat yield benchmark
# Uses historical analogues and actual as-of ABARES weather features.
# Run from repository root after 06 and 07.
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
})

root <- file.path('data-derived','agricultural_forecasting')
table_dir <- file.path('tables','agricultural_forecasting')
dir.create(table_dir, recursive=TRUE, showWarnings=FALSE)
training_file <- file.path(root,'wheat_historical_yield_weather_training_v1.parquet')
evaluation_file <- file.path(root,'wheat_forecast_weather_evaluation_v1.parquet')
evaluation_long_file <- file.path(root,'wheat_weather_features_long_v1.parquet')
for (p in c(training_file,evaluation_file,evaluation_long_file)) if (!file.exists(p)) stop('Missing input: ',p)

stage <- 'summer_first_forecast_winter_update'
states <- c('NSW','QLD','SA','VIC','WA')
training_gap_years <- 2L
minimum_state_years <- 15L
# Use pre-sowing and completed autumn windows, plus a date-aligned
# January-to-issue YTD mean daily rainfall and Tmax. Avoid treating
# a partial winter total as comparable with a complete winter total.
# The YTD rainfall RATE is computed from the actual number of elapsed days.
# In the historical training data the analogue September issue is Sep 1;
# in evaluation the actual publication date is used. Elapsed days are
# used to normalize YTD rainfall, not as a regression predictor: they
# are constant across historical September 1 analogues.
# No post-publication observations enter the features.
base_cols <- c('rain_total_mm_pre_sowing_jan_mar',
               'rain_total_mm_autumn_apr_may',
               'tmax_mean_c_autumn_apr_may',
               'rain_total_mm_calendar_ytd',
               'tmax_mean_c_calendar_ytd',
               'days_elapsed_calendar_ytd')

train <- as.data.table(read_parquet(training_file))
eval <- as.data.table(read_parquet(evaluation_file))
# The wide file from script 05 omits days_elapsed; recover it from
# the authoritative long as-of-date audit, without estimating dates.
long_audit <- as.data.table(read_parquet(evaluation_long_file))
long_audit <- long_audit[window == 'calendar_ytd',
                         .(report_number, publication_date=as.Date(publication_date),
                           state_code, crop_year, days_elapsed_calendar_ytd=days_elapsed_as_of_issue)]
join_keys <- c('report_number','publication_date','state_code','crop_year')
eval[, publication_date := as.Date(publication_date)]
if (anyDuplicated(long_audit, by=join_keys)) stop('Duplicate YTD audit keys')
n_before <- nrow(eval)
eval <- merge(eval,long_audit,by=join_keys,all.x=TRUE,sort=FALSE)
if (nrow(eval) != n_before) stop('YTD audit join changed evaluation rows')
needed_train <- c('state_code','crop_year_start','forecast_stage','realised_yield_t_per_ha',base_cols)
needed_eval <- c('report_number','publication_date','state_code','crop_year','crop_year_start',
                 'forecast_stage','forecast_area_thousand_ha','abares_forecast_production_kt',
                 'realised_production_kt','realised_yield_t_per_ha',base_cols)
for (p in list(list(x=train,need=needed_train,label='training'),
               list(x=eval,need=needed_eval,label='evaluation'))) {
  absent <- setdiff(p$need,names(p$x))
  if (length(absent)) stop(p$label,' missing: ',paste(absent,collapse=', '))
}
train <- train[forecast_stage==stage & state_code %in% states]
eval <- eval[forecast_stage==stage & state_code %in% states &
               is.finite(realised_production_kt) & is.finite(realised_yield_t_per_ha) &
               is.finite(forecast_area_thousand_ha) & forecast_area_thousand_ha>0 &
               is.finite(abares_forecast_production_kt)]
if (!nrow(eval)) stop('No mature September forecasts available')
if (anyDuplicated(train,by=c('state_code','crop_year_start')))
  stop('Duplicate historical state-year')
if (anyDuplicated(eval,by=c('report_number','state_code','crop_year')))
  stop('Duplicate evaluation forecast')

# Derived YTD rainfall RATE (mm/day), rather than unadjusted partial total.
# Only complete Jan-Mar and Apr-May windows are used as totals.
prepare <- function(x) {
  x <- copy(x)
  x[, ytd_rain_rate := rain_total_mm_calendar_ytd/days_elapsed_calendar_ytd]
  x[, trend_year := as.numeric(crop_year_start)-1990]
  x[, state_factor := factor(state_code,levels=states)]
  x
}
train <- prepare(train)
eval <- prepare(eval)
feature_cols <- c('rain_total_mm_pre_sowing_jan_mar',
                  'rain_total_mm_autumn_apr_may','tmax_mean_c_autumn_apr_may',
                  'ytd_rain_rate','tmax_mean_c_calendar_ytd')
if (any(!complete.cases(eval[,..feature_cols])))
  stop('Evaluation September weather features incomplete')

# Predeclared models. The richer weather model is exploratory and should
# not be selected post hoc on this small, previously inspected sample.
formula_trend <- realised_yield_t_per_ha ~ state_factor*trend_year
formula_weather <- realised_yield_t_per_ha ~ state_factor*trend_year +
  rain_total_mm_pre_sowing_jan_mar + rain_total_mm_autumn_apr_may +
  tmax_mean_c_autumn_apr_may + ytd_rain_rate +
  tmax_mean_c_calendar_ytd

pred <- vector('list',nrow(eval))
audit <- vector('list',nrow(eval))
for (i in seq_len(nrow(eval))) {
  e <- eval[i]
  h <- train[crop_year_start <= e$crop_year_start-training_gap_years &
               is.finite(realised_yield_t_per_ha)]
  h <- h[complete.cases(h[,..feature_cols])]
  state_counts <- h[,.(n_years=uniqueN(crop_year_start)),by=state_code]
  if (!setequal(state_counts$state_code,states) ||
      any(state_counts$n_years < minimum_state_years))
    stop('Insufficient training years for ',e$crop_year)
  if (any(h$crop_year_start>=e$crop_year_start)) stop('Future crop year leakage')
  trend_fit <- lm(formula_trend,data=h)
  weather_fit <- lm(formula_weather,data=h)
  if (anyNA(coef(trend_fit)) || anyNA(coef(weather_fit)))
    stop('Rank-deficient model for ',e$state_code,' ',e$crop_year)
  trend_y <- max(0.01,as.numeric(predict(trend_fit,newdata=e)))
  weather_y <- max(0.01,as.numeric(predict(weather_fit,newdata=e)))
  pred[[i]] <- data.table(report_number=e$report_number,
                          publication_date=as.Date(e$publication_date),state_code=e$state_code,
                          crop_year=e$crop_year,crop_year_start=e$crop_year_start,
                          realised_production_kt=e$realised_production_kt,
                          realised_yield_t_per_ha=e$realised_yield_t_per_ha,
                          abares_forecast_production_kt=e$abares_forecast_production_kt,
                          abares_area_thousand_ha=e$forecast_area_thousand_ha,
                          state_trend_yield=trend_y,trend_weather_yield=weather_y,
                          state_trend_production_kt=e$forecast_area_thousand_ha*trend_y,
                          trend_weather_production_kt=e$forecast_area_thousand_ha*weather_y)
  audit[[i]] <- data.table(report_number=e$report_number,
                           state_code=e$state_code,crop_year=e$crop_year,
                           training_min_year=min(h$crop_year_start),
                           training_max_year=max(h$crop_year_start),training_n=nrow(h),
                           state_training_n=h[state_code==e$state_code,.N],
                           trend_r_squared=summary(trend_fit)$r.squared,
                           weather_r_squared=summary(weather_fit)$r.squared)
}
pred <- rbindlist(pred)
audit <- rbindlist(audit)
models <- c(abares='abares_forecast_production_kt',
            state_trend='state_trend_production_kt',
            trend_weather='trend_weather_production_kt')
long <- rbindlist(lapply(names(models),function(m) {
  d <- pred[,.(report_number,state_code,crop_year,realised_production_kt)]
  d[,`:=`(model=m,forecast_kt=pred[[models[[m]]]])]
  d[,`:=`(error_kt=forecast_kt-realised_production_kt,
          absolute_error_kt=abs(forecast_kt-realised_production_kt),
          ape_percent=100*abs(forecast_kt-realised_production_kt)/
            fifelse(realised_production_kt>0,realised_production_kt,NA_real_))]
  d
}),use.names=TRUE)
metrics <- long[,.(n=.N,bias_kt=mean(error_kt),mae_kt=mean(absolute_error_kt),
                   rmse_kt=sqrt(mean(error_kt^2)),mape_percent=mean(ape_percent,na.rm=TRUE)),by=model]
metrics[, model_order := match(model, names(models))]
setorder(metrics, model_order)
metrics[, model_order := NULL]
by_state <- long[,.(n=.N,mae_kt=mean(absolute_error_kt),
                    rmse_kt=sqrt(mean(error_kt^2)),mape_percent=mean(ape_percent,na.rm=TRUE)),
                 by=.(state_code,model)]
by_year <- long[,.(n=.N,mae_kt=mean(absolute_error_kt),
                   rmse_kt=sqrt(mean(error_kt^2))),by=.(crop_year,model)]
paired <- dcast(long,report_number+state_code+crop_year~model,
                value.var='absolute_error_kt')
paired[,`:=`(trend_improvement_kt=abares-state_trend,
             trend_weather_improvement_kt=abares-trend_weather)]

arrow::write_parquet(pred,file.path(root,'wheat_september_rolling_predictions_v1.parquet'),compression='zstd')
fwrite(metrics,file.path(table_dir,'wheat_september_rolling_metrics_v1.csv'))
fwrite(by_state,file.path(table_dir,'wheat_september_rolling_by_state_v1.csv'))
fwrite(by_year,file.path(table_dir,'wheat_september_rolling_by_year_v1.csv'))
fwrite(paired,file.path(table_dir,'wheat_september_rolling_paired_v1.csv'))
fwrite(audit,file.path(table_dir,'wheat_september_rolling_training_audit_v1.csv'))
saveRDS(list(version='v1',training_file=training_file,evaluation_file=evaluation_file,
             stage=stage,training_gap_years=training_gap_years,
             minimum_state_years=minimum_state_years,
             trend_formula=deparse(formula_trend),weather_formula=deparse(formula_weather),
             caveats=c('Historical training uses standard September 1 analogues; evaluation uses actual ABARES issue dates.',
                       'YTD weather rates and day count partly address but do not remove analogue-versus-actual issue-date differences.',
                       'Training outcomes are retrospectively revised; a two-year gap is not a true vintage reconstruction.',
                       'NASA POWER and fixed wheat geography are retrospective.',
                       'Small previously inspected evaluation sample: exploratory, not a confirmatory skill claim.')),
        file.path(root,'wheat_september_rolling_provenance_v1.rds'))
cat('\nSEPTEMBER ROLLING-ORIGIN BENCHMARK COMPLETE\n')
cat('Matched forecasts:',nrow(pred),'\n')
print(metrics)
cat('\nMean paired MAE improvement over ABARES (kt; positive is better):\n')
print(paired[,.(state_trend=mean(trend_improvement_kt),
                trend_weather=mean(trend_weather_improvement_kt))])
