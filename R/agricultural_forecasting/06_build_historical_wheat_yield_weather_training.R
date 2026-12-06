# ============================================================
# 06_build_historical_wheat_yield_weather_training.R
# Historical state wheat yields and forecast-date weather features
# Run from repository root after 03, 05a and 05.
# Requires: data.table, arrow
# ============================================================
suppressPackageStartupMessages({library(data.table); library(arrow)})

root <- file.path('data-raw', 'agricultural_forecasting', 'weather')
derived <- file.path('data-derived', 'agricultural_forecasting')
tables <- file.path('tables', 'agricultural_forecasting')
dir.create(derived, recursive=TRUE, showWarnings=FALSE)
dir.create(tables, recursive=TRUE, showWarnings=FALSE)
weather_file <- file.path(root, 'daily_weather_cells.parquet')
weights_file <- file.path(root, 'wheat_cell_weights.csv')
outcome_file <- file.path(derived, 'abares_crop_realised_outcomes_v1.parquet')
forecast_file <- file.path(derived, 'abares_crop_forecast_vintages_v1.parquet')
feature_file <- file.path(derived, 'wheat_weather_features_wide_v1.parquet')
for (p in c(weather_file, weights_file, outcome_file, forecast_file, feature_file))
  if (!file.exists(p)) stop('Missing required input: ', p)

states <- c('NSW','QLD','SA','VIC','WA')
lag_days <- 7L
min_cell_coverage <- 0.80
min_day_coverage <- 0.85
hot_threshold <- 35
frost_threshold <- 0
# No hindsight climatological anomalies are used in this dataset.
# Stage dates are standardized historical analogues, not archived ABARES issue dates.
stages <- c('winter_first_forecast', 'summer_first_forecast_winter_update',
            'year_end_update', 'first_quarter_update')

out <- as.data.table(read_parquet(outcome_file))
out <- out[commodity == 'wheat' & state_code %in% states &
             outcome_mature == TRUE & is.finite(realised_yield_t_per_ha),
           .(state_code, crop_year, crop_year_start=as.integer(crop_year_start),
             realised_yield_t_per_ha, realised_area_thousand_ha,
             realised_production_kt, outcome_mature, outcome_status,
             outcome_source_publication_date)]
if (anyDuplicated(out, by=c('state_code','crop_year_start')))
  stop('Nonunique realised wheat outcome keys')
if (any(out$realised_yield_t_per_ha <= 0)) stop('Nonpositive realised yield')
out[, outcome_source_publication_date := as.Date(outcome_source_publication_date)]

weights <- fread(weights_file)[state_code %in% states & wheat_weight > 0,
                               .(state_code, cell_id, wheat_weight)]
if (anyDuplicated(weights, by=c('state_code','cell_id')))
  stop('Duplicate wheat weights')
if (!setequal(unique(weights$state_code), states)) stop('Missing state weights')
weights[, wheat_weight := wheat_weight / sum(wheat_weight), by=state_code]
w <- as.data.table(read_parquet(weather_file))
stopifnot(all(c('date','cell_id','rain_mm','tmax_c','tmin_c') %in% names(w)))
w[, date := as.Date(date)]
if (anyDuplicated(w, by=c('cell_id','date'))) stop('Duplicate weather cell/day')
if (!all(weights$cell_id %in% w$cell_id)) stop('Missing weighted weather cells')
joined <- merge(w[, .(date,cell_id,rain_mm,tmax_c,tmin_c)], weights,
                by='cell_id', allow.cartesian=TRUE)
rm(w); gc(verbose=FALSE)
joined[, `:=`(rain_valid=is.finite(rain_mm),
              temp_valid=is.finite(tmax_c) & is.finite(tmin_c))]
# Valid-cell means renormalize weights; exposure fractions use total state area.
daily <- joined[, .(
  rain_coverage=sum(wheat_weight[rain_valid]),
  temp_coverage=sum(wheat_weight[temp_valid]),
  rain_mm=if (any(rain_valid)) sum(rain_mm[rain_valid]*wheat_weight[rain_valid]) /
    sum(wheat_weight[rain_valid]) else NA_real_,
  tmax_c=if (any(temp_valid)) sum(tmax_c[temp_valid]*wheat_weight[temp_valid]) /
    sum(wheat_weight[temp_valid]) else NA_real_,
  tmin_c=if (any(temp_valid)) sum(tmin_c[temp_valid]*wheat_weight[temp_valid]) /
    sum(wheat_weight[temp_valid]) else NA_real_,
  hot_fraction=sum(wheat_weight[temp_valid & tmax_c >= hot_threshold]),
  frost_fraction=sum(wheat_weight[temp_valid & tmin_c <= frost_threshold])
), by=.(state_code,date)]
rm(joined); gc(verbose=FALSE)
daily[rain_coverage < min_cell_coverage, rain_mm := NA_real_]
daily[temp_coverage < min_cell_coverage,
      `:=`(tmax_c=NA_real_,tmin_c=NA_real_,hot_fraction=NA_real_,frost_fraction=NA_real_)]
calendar <- CJ(state_code=states, date=seq(min(daily$date),max(daily$date),by='day'))
daily <- merge(calendar,daily,by=c('state_code','date'),all.x=TRUE)
setkey(daily,state_code,date)

# Five calendar windows; values only include days on/before issue minus lag.
windows <- data.table(window=c('pre_sowing_jan_mar','autumn_apr_may',
                               'winter_jun_aug','spring_sep_nov','calendar_ytd'),
                      start_month=c(1L,4L,6L,9L,1L),
                      start_day=c(1L,1L,1L,1L,1L),
                      end_month=c(3L,5L,8L,11L,12L),
                      end_day=c(31L,31L,31L,30L,31L))
window_stats <- function(state, crop_start, issue, win) {
  first <- as.Date(sprintf('%04d-%02d-%02d',crop_start,win$start_month,win$start_day))
  scheduled_end <- as.Date(sprintf('%04d-%02d-%02d',crop_start,win$end_month,win$end_day))
  cutoff <- min(as.Date(issue)-lag_days, max(daily$date))
  last <- min(scheduled_end,cutoff)
  n_expected <- max(0L,as.integer(last-first)+1L)
  x <- if (n_expected > 0L) daily[.(state), on='state_code'][date >= first & date <= last] else daily[0]
  if (nrow(x) != n_expected) stop('Incomplete state calendar: ',state,' ',crop_start,' ',win$window)
  nr <- sum(is.finite(x$rain_mm)); nt <- sum(is.finite(x$tmax_c) & is.finite(x$tmin_c))
  rok <- n_expected > 0L && nr/n_expected >= min_day_coverage
  tok <- n_expected > 0L && nt/n_expected >= min_day_coverage
  data.table(window=win$window, window_start=first, window_scheduled_end=scheduled_end,
             observed_through=if(n_expected) last else as.Date(NA),
             days_elapsed=n_expected, window_complete=last >= scheduled_end,
             rain_day_coverage=if(n_expected) nr/n_expected else NA_real_,
             temp_day_coverage=if(n_expected) nt/n_expected else NA_real_,
             rain_total_mm=if(rok) sum(x$rain_mm,na.rm=TRUE) else NA_real_,
             tmax_mean_c=if(tok) mean(x$tmax_c,na.rm=TRUE) else NA_real_,
             tmin_mean_c=if(tok) mean(x$tmin_c,na.rm=TRUE) else NA_real_,
             hot_exposure_days=if(tok) sum(x$hot_fraction,na.rm=TRUE) else NA_real_,
             frost_exposure_days=if(tok) sum(x$frost_fraction,na.rm=TRUE) else NA_real_)
}

# Historical analogue issue dates for each crop year.
# March is in the following calendar year; this is a post-harvest update.
issue_date <- function(year,stage) switch(stage,
                                          winter_first_forecast=as.Date(sprintf('%04d-06-01',year)),
                                          summer_first_forecast_winter_update=as.Date(sprintf('%04d-09-01',year)),
                                          year_end_update=as.Date(sprintf('%04d-12-01',year)),
                                          first_quarter_update=as.Date(sprintf('%04d-03-01',year+1L)))

# Build only years for which both a mature outcome and relevant weather exist.
out <- out[crop_year_start >= as.integer(format(min(daily$date),'%Y'))]
rows <- vector('list',nrow(out)*length(stages)*nrow(windows))
k <- 0L
for (i in seq_len(nrow(out))) for (stage in stages) {
  issue <- issue_date(out$crop_year_start[i],stage)
  if (issue > max(daily$date)) next
  for (j in seq_len(nrow(windows))) {
    k <- k+1L
    rows[[k]] <- cbind(out[i], data.table(forecast_stage=stage,
                                          analogue_issue_date=issue),
                       window_stats(out$state_code[i],out$crop_year_start[i],issue,windows[j]))
  }
}
historical_long <- rbindlist(rows[seq_len(k)],use.names=TRUE,fill=TRUE)
if (any(historical_long$observed_through > historical_long$analogue_issue_date-lag_days,
        na.rm=TRUE)) stop('Historical feature date leakage')
if (anyDuplicated(historical_long,by=c('state_code','crop_year_start','forecast_stage','window')))
  stop('Duplicate historical feature keys')

value_cols <- c('rain_total_mm','tmax_mean_c','tmin_mean_c','hot_exposure_days',
                'frost_exposure_days','rain_day_coverage','temp_day_coverage',
                'window_complete','days_elapsed')
historical_wide <- dcast(historical_long,
                         state_code+crop_year+crop_year_start+realised_yield_t_per_ha+
                           realised_area_thousand_ha+realised_production_kt+outcome_source_publication_date+
                           forecast_stage+analogue_issue_date ~ window, value.var=value_cols)
# Model training rule: at each evaluation vintage, use only historical crop
# years whose harvest had ended and whose outcomes were available then.
# Latest retrospective outcome values can contain later revisions: this
# table is a RESEARCH training pool, not a certified real-time vintage.
historical_wide[, harvest_end_proxy := as.Date(sprintf('%04d-12-31',crop_year_start))]

# The evaluation ledger is deliberately kept separate. 05 features already
# enforce the actual ABARES issue dates, not the standardized analogues.
f <- as.data.table(read_parquet(forecast_file))
actual <- as.data.table(read_parquet(feature_file))
forecast_keys <- unique(f[commodity=='wheat' & state_code %in% states & is_forecast==TRUE,
                          .(report_number,publication_date=as.Date(publication_date),forecast_stage,
                            state_code,crop_year,crop_year_start,forecast_area_thousand_ha=area_thousand_ha,
                            abares_forecast_yield=yield_t_per_ha,abares_forecast_production_kt=production_kt)])
if (anyDuplicated(forecast_keys,by=c('report_number','state_code','crop_year')))
  stop('Duplicate ABARES forecast keys')
key_cols <- c('report_number','publication_date','forecast_stage','state_code',
              'crop_year','crop_year_start')
if (!all(key_cols %in% names(actual))) stop('Missing forecast feature keys')
if (anyDuplicated(actual,by=key_cols)) stop('Duplicate actual as-of features')
evaluation <- merge(forecast_keys,actual,by=key_cols,all.x=TRUE)
if (nrow(evaluation)!=nrow(forecast_keys)) stop('Forecast feature join expanded rows')
# Only attach mature outcomes for verification; never use them as predictors.
verification <- merge(evaluation,
                      out[,.(state_code,crop_year,realised_yield_t_per_ha,realised_production_kt,
                             outcome_source_publication_date)],by=c('state_code','crop_year'),all.x=TRUE)
if (nrow(verification)!=nrow(evaluation)) stop('Outcome join expanded rows')

arrow::write_parquet(historical_long,file.path(derived,'wheat_historical_stage_weather_long_v1.parquet'),compression='zstd')
arrow::write_parquet(historical_wide,file.path(derived,'wheat_historical_yield_weather_training_v1.parquet'),compression='zstd')
arrow::write_parquet(verification,file.path(derived,'wheat_forecast_weather_evaluation_v1.parquet'),compression='zstd')
audit <- historical_wide[,.(n=.N,first_crop_year=min(crop_year_start),
                            last_crop_year=max(crop_year_start)),by=.(state_code,forecast_stage)]
fwrite(audit,file.path(tables,'wheat_historical_weather_training_audit_v1.csv'))
saveRDS(list(version='v1', weather_lag_days=lag_days,
             source_weather=weather_file,source_weights=weights_file,source_outcomes=outcome_file,
             historical_issue_dates='June 1, September 1, December 1, following March 1',
             warning=c('Historical stage dates are analogues, not archived ABARES publication dates.',
                       'Historical realised outcomes are retrospectively revised; reconstruct vintage-available targets before strict hindcasting.',
                       'Fixed wheat geography is retrospective.',
                       'Training must exclude current/future crop years and use only outcome vintages available at the evaluation issue date.',
                       'Weather source is retrospective NASA POWER, not a frozen operational weather vintage.',
                       'No 1990-2019 climatological anomalies are used in historical training.')),
        file.path(derived,'wheat_historical_yield_weather_training_provenance_v1.rds'))
cat('Historical training rows:',nrow(historical_wide),'\n')
cat('Actual ABARES evaluation rows:',nrow(evaluation),'\n')
print(audit)
