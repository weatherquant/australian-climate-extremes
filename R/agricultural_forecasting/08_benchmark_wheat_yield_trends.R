# ============================================================
# 08_benchmark_wheat_yield_trends.R
# Frozen June ABARES comparison: state trends and trends + weather
# Run from repository root after scripts 06 and 07.
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
})

root <- file.path('data-derived', 'agricultural_forecasting')
table_dir <- file.path('tables', 'agricultural_forecasting')
dir.create(table_dir, recursive=TRUE, showWarnings=FALSE)
training_file <- file.path(root, 'wheat_historical_yield_weather_training_v1.parquet')
previous_file <- file.path(root, 'wheat_june_rolling_forecast_predictions_v1.parquet')
for (p in c(training_file, previous_file)) if (!file.exists(p)) stop('Missing input: ',p)

training <- as.data.table(arrow::read_parquet(training_file))
previous <- as.data.table(arrow::read_parquet(previous_file))
state_levels <- c('NSW','QLD','SA','VIC','WA')
minimum_state_years <- 15L
training_gap_years <- 2L
rain_col <- 'rain_total_mm_pre_sowing_jan_mar'
tmax_col <- 'tmax_mean_c_pre_sowing_jan_mar'
required_training <- c('state_code','crop_year_start','forecast_stage',
                       'realised_yield_t_per_ha',rain_col,tmax_col)
required_previous <- c('report_number','publication_date','state_code',
                       'crop_year','crop_year_start','realised_production_kt',
                       'abares_forecast_production_kt','abares_forecast_area_thousand_ha',
                       'state_mean_production_kt','weather_model_production_kt',
                       'presowing_rain_mm','presowing_tmax_c')
for (p in list(list(x=training,need=required_training,name='training'),
               list(x=previous,need=required_previous,name='previous'))) {
  missing <- setdiff(p$need,names(p$x))
  if (length(missing)) stop(p$name,' missing columns: ',paste(missing,collapse=', '))
}
training <- training[forecast_stage=='winter_first_forecast' &
                       state_code %in% state_levels & is.finite(realised_yield_t_per_ha) &
                       is.finite(get(rain_col)) & is.finite(get(tmax_col))]
if (anyDuplicated(training,by=c('state_code','crop_year_start')))
  stop('Duplicate historical state-year rows')
if (anyDuplicated(previous,by=c('report_number','state_code','crop_year')))
  stop('Duplicate frozen benchmark keys')
if (!nrow(previous)) stop('Empty frozen benchmark')
if (any(!is.finite(previous$abares_forecast_area_thousand_ha) |
        previous$abares_forecast_area_thousand_ha<=0)) stop('Invalid forecast area')

# Predictor values are taken from the original June benchmark, unchanged.
# Two-year training gap is identical to script 07. State-specific linear
# slopes are predeclared; there is no model selection on evaluation years.
fits <- vector('list',nrow(previous))
audits <- vector('list',nrow(previous))
for (i in seq_len(nrow(previous))) {
  e <- previous[i]
  h <- copy(training[crop_year_start <= e$crop_year_start-training_gap_years])
  if (any(h$crop_year_start >= e$crop_year_start)) stop('Future training year')
  if (!all(state_levels %in% h$state_code)) stop('Incomplete historical states')
  state_n <- h[,.(years=uniqueN(crop_year_start)),by=state_code]
  if (any(state_n$years < minimum_state_years)) stop('Insufficient training years')
  h[,`:=`(state_factor=factor(state_code,levels=state_levels),
          trend_year=crop_year_start-1990)]
  new <- data.frame(state_factor=factor(e$state_code,levels=state_levels),
                    trend_year=as.numeric(e$crop_year_start-1990),
                    rain_total_mm_pre_sowing_jan_mar=as.numeric(e$presowing_rain_mm),
                    tmax_mean_c_pre_sowing_jan_mar=as.numeric(e$presowing_tmax_c))
  if (any(!is.finite(unlist(new[,c('trend_year',rain_col,tmax_col)]))))
    stop('Invalid June evaluation predictor')
  m_trend <- lm(realised_yield_t_per_ha ~ state_factor*trend_year,data=h)
  m_weather <- lm(realised_yield_t_per_ha ~ state_factor*trend_year +
                    rain_total_mm_pre_sowing_jan_mar + tmax_mean_c_pre_sowing_jan_mar,data=h)
  if (anyNA(coef(m_trend)) || anyNA(coef(m_weather)))
    stop('Rank-deficient trend fit at ',e$crop_year,' ',e$state_code)
  y_trend <- max(0.01,as.numeric(predict(m_trend,newdata=new)))
  y_weather <- max(0.01,as.numeric(predict(m_weather,newdata=new)))
  fits[[i]] <- data.table(report_number=e$report_number,
                          publication_date=as.Date(e$publication_date),state_code=e$state_code,
                          crop_year=e$crop_year,crop_year_start=e$crop_year_start,
                          trend_yield_t_per_ha=y_trend,trend_weather_yield_t_per_ha=y_weather,
                          trend_production_kt=e$abares_forecast_area_thousand_ha*y_trend,
                          trend_weather_production_kt=e$abares_forecast_area_thousand_ha*y_weather)
  audits[[i]] <- data.table(report_number=e$report_number,state_code=e$state_code,
                            crop_year=e$crop_year,training_min_year=min(h$crop_year_start),
                            training_max_year=max(h$crop_year_start),training_n=nrow(h),
                            state_training_n=h[state_code==e$state_code,.N],
                            trend_r_squared=summary(m_trend)$r.squared,
                            trend_weather_r_squared=summary(m_weather)$r.squared)
}
fits <- rbindlist(fits)
audit <- rbindlist(audits)
key <- c('report_number','publication_date','state_code','crop_year','crop_year_start')
if (anyDuplicated(fits,by=key)) stop('Duplicate predictions')
combined <- merge(previous,fits,by=key,all.x=TRUE,sort=FALSE)
if (nrow(combined)!=nrow(previous) || anyNA(combined$trend_production_kt))
  stop('Frozen evaluation sample was altered')

models <- c(abares='abares_forecast_production_kt',
            state_mean='state_mean_production_kt',
            weather='weather_model_production_kt',
            state_trend='trend_production_kt',
            trend_weather='trend_weather_production_kt')
long <- rbindlist(lapply(names(models),function(name) {
  d <- combined[,.(report_number,publication_date,state_code,crop_year,
                   crop_year_start,realised_production_kt)]
  d[,`:=`(model=name,forecast_production_kt=combined[[models[[name]]]])]
  d[,`:=`(error_kt=forecast_production_kt-realised_production_kt,
          absolute_error_kt=abs(forecast_production_kt-realised_production_kt),
          ape_percent=100*abs(forecast_production_kt-realised_production_kt)/
            fifelse(realised_production_kt>0,realised_production_kt,NA_real_))]
  d
}),use.names=TRUE)
metrics <- long[,.(n=.N,bias_kt=mean(error_kt),mae_kt=mean(absolute_error_kt),
                   rmse_kt=sqrt(mean(error_kt^2)),mape_percent=mean(ape_percent,na.rm=TRUE)),by=model]
metrics[,model:=factor(model,levels=names(models))]
setorder(metrics,model)
metrics[,model:=as.character(model)]
by_state <- long[,.(n=.N,mae_kt=mean(absolute_error_kt),
                    rmse_kt=sqrt(mean(error_kt^2)),mape_percent=mean(ape_percent,na.rm=TRUE)),
                 by=.(state_code,model)][order(state_code,model)]
by_year <- long[,.(n=.N,mae_kt=mean(absolute_error_kt),
                   rmse_kt=sqrt(mean(error_kt^2))),by=.(crop_year,model)][order(crop_year,model)]
paired <- dcast(long,report_number+state_code+crop_year~model,
                value.var='absolute_error_kt')
paired[,`:=`(trend_improvement_kt=abares-state_trend,
             trend_weather_improvement_kt=abares-trend_weather)]

arrow::write_parquet(combined,file.path(root,'wheat_june_trend_benchmark_predictions_v1.parquet'),compression='zstd')
fwrite(metrics,file.path(table_dir,'wheat_june_trend_benchmark_metrics_v1.csv'))
fwrite(by_state,file.path(table_dir,'wheat_june_trend_benchmark_by_state_v1.csv'))
fwrite(by_year,file.path(table_dir,'wheat_june_trend_benchmark_by_year_v1.csv'))
fwrite(paired,file.path(table_dir,'wheat_june_trend_benchmark_paired_v1.csv'))
fwrite(audit,file.path(table_dir,'wheat_june_trend_benchmark_training_audit_v1.csv'))
saveRDS(list(version='v1',evaluation_source=previous_file,training_source=training_file,
             training_gap_years=training_gap_years,minimum_state_years=minimum_state_years,
             formulas=c('yield ~ state * (crop_year_start-1990)',
                        'yield ~ state * (crop_year_start-1990) + Jan-Mar rainfall + Jan-Mar Tmax'),
             caveats=c('Retrospective realised yields may include later revisions.',
                       'NASA POWER is retrospective rather than archived real-time weather.',
                       'Fixed wheat-area geography is retrospective.',
                       'The two-year training gap is a proxy for historical outcome availability.',
                       'Model specification is a controlled follow-up to a previously inspected benchmark; treat results as exploratory.',
                       'Repeated state observations within crop years are not independent.')),
        file.path(root,'wheat_june_trend_benchmark_provenance_v1.rds'))
cat('\nTREND-ADJUSTED JUNE BENCHMARK COMPLETE\n')
cat('Matched forecasts:',nrow(combined),'\n')
print(metrics)
cat('\nMean paired MAE improvement over ABARES (kt; positive is better):\n')
print(paired[,.(state_trend=mean(trend_improvement_kt),
                trend_weather=mean(trend_weather_improvement_kt))])
