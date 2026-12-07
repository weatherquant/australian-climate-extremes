# ============================================================
# 21_compare_access_s2_predictive_log_scores.R
# Limited predictive log-score sensitivity analysis, 2010-2018
# ACCESS-S2 calibrated March hindcasts, April-June wheat rainfall.
# No acquisition, no recalibration, no fitted Bayesian posterior.
# Requires: data.table, arrow, ggplot2
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(ggplot2)
})

root <- file.path('data-raw', 'agricultural_forecasting')
tables <- file.path('tables', 'agricultural_forecasting')
figures <- file.path('analysis', 'agriculture_reanalysis', 'figures')
dir.create(figures, recursive=TRUE, showWarnings=FALSE)
scores_path <- file.path(tables, 'access_s2_regional_scores_multiyear_v2.csv')
ensemble_path <- file.path(tables, 'access_s2_regional_ensemble_multiyear_v2.csv')
weather_path <- file.path(root, 'weather', 'daily_weather_cells.parquet')
mask_dir <- file.path(root, 'access_s2_regional_cache_v2_fixed_mask')
for (f in c(scores_path, ensemble_path, weather_path))
  if (!file.exists(f)) stop('Missing input: ', f)

states <- c('NSW','QLD','SA','VIC','WA')
years <- 2010:2018
reference_first_year <- 1990L
# Prespecified Gaussian KDE bandwidth multipliers; same rule for both
# distributions, fitted to the forecast/reference samples only.
bandwidth_multipliers <- c(0.75, 1, 1.5, 2)
# Positive support via reflection about zero, avoiding Gaussian density
# leakage into negative rainfall. Density = f(y)+f(-y) for y >= 0.
# A common minimum bandwidth prevents numerical degeneracy for tied draws.
minimum_bandwidth_mm <- 1

scores <- fread(scores_path)
ens <- fread(ensemble_path)
required_scores <- c('state_code','year','observed_mm','n_members',
                     'n_climatology','crps_access_mm','crps_climatology_mm')
required_ens <- c('state_code','year','initialisation','member','forecast_mm')
if (length(setdiff(required_scores,names(scores))) ||
    length(setdiff(required_ens,names(ens)))) stop('Unexpected script 19 v2 schema')
if (nrow(scores)!=45L || anyDuplicated(scores,by=c('state_code','year')) ||
    !setequal(scores$state_code,states) ||
    !identical(sort(unique(scores$year)),years) ||
    any(scores[, .N,by=state_code]$N!=9L))
  stop('Expected balanced 5-state x 9-year scores')
if (anyDuplicated(ens,by=c('state_code','year','initialisation','member')) ||
    nrow(ens)!=1215L || any(!is.finite(ens$forecast_mm)) ||
    any(ens$forecast_mm<0) || any(ens[, .N,by=.(state_code,year)]$N!=27L))
  stop('Expected complete 27-member regional ensembles')
if (any(!is.finite(scores$observed_mm)) || any(scores$observed_mm<0))
  stop('Invalid verifying rainfall')

# Load the EXACT masks from script 19 v2, not original state weights.
masks <- rbindlist(lapply(states,function(s) {
  f <- file.path(mask_dir,paste0('mask_',s,'.csv'))
  if(!file.exists(f)) stop('Missing frozen spatial mask: ',f)
  d <- fread(f)
  needed <- c('cell_id','eligible','analysis_weight','original_weight')
  if(length(setdiff(needed,names(d)))) stop('Invalid frozen mask: ',f)
  if(anyDuplicated(d,by='cell_id') || anyNA(d$eligible) ||
     anyNA(d$analysis_weight) || any(d$analysis_weight<0) ||
     abs(sum(d$analysis_weight)-1)>1e-8 ||
     any(d$analysis_weight[!d$eligible]!=0)) stop('Invalid weights: ',f)
  d <- d[eligible==TRUE,.(cell_id,analysis_weight)]
  d[,state_code:=s]
  d
}),fill=TRUE)

# Historical climatology for each state and year is rebuilt from the
# original NASA POWER daily archive, using the same fixed spatial mask.
# This reproduces script 19's pre-issue empirical reference without
# requiring access to any verification-year observations for calibration.
w <- as.data.table(arrow::read_parquet(weather_path,
                                       col_select=c('cell_id','date','rain_mm')))
w[,date:=as.Date(date)]
if(anyDuplicated(w,by=c('cell_id','date'))) stop('Duplicate NASA POWER cell/day')
w <- merge(w,masks,by='cell_id',allow.cartesian=TRUE)
w <- w[date>=as.Date('1990-04-01') & date<=as.Date('2018-06-30')]
w[,`:=`(year=as.integer(format(date,'%Y')),
        month=as.integer(format(date,'%m')))]
w <- w[month %in% 4:6]
cell_year <- w[,.(n_days=.N,missing=sum(!is.finite(rain_mm)),
                  rainfall_mm=sum(rain_mm,na.rm=TRUE)),
               by=.(state_code,cell_id,analysis_weight,year)]
cell_year[,expected_days:=as.integer(as.Date(sprintf('%04d-07-01',year))-
                                       as.Date(sprintf('%04d-04-01',year)))]
if(any(cell_year$n_days!=cell_year$expected_days) || any(cell_year$missing>0))
  stop('Incomplete observed cell-year data')
climate <- cell_year[,.(rainfall_mm=sum(rainfall_mm*analysis_weight),
                        weight_sum=sum(analysis_weight)),by=.(state_code,year)]
if(any(abs(climate$weight_sum-1)>1e-8)) stop('Climatology mask incomplete')
rm(w,cell_year); gc(verbose=FALSE)

# Verify the rebuilt observed outcome equals the script 19 value.
check <- merge(scores[,.(state_code,year,observed_mm)],
               climate[,.(state_code,year,rainfall_mm)],
               by=c('state_code','year'))
if(nrow(check)!=45L || any(abs(check$observed_mm-check$rainfall_mm)>1e-5))
  stop('Reconstructed fixed-mask observations disagree with script 19')

# Reflection KDE evaluated analytically, avoiding arbitrary density grid
# interpolation and avoiding the boundary bias at zero rainfall.
log_density <- function(y, sample, multiplier) {
  if(!is.finite(y) || y<0 || any(!is.finite(sample)) ||
     any(sample<0) || length(sample)<2L) stop('Invalid density inputs')
  h <- max(minimum_bandwidth_mm, stats::bw.nrd0(sample)*multiplier)
  # Log-sum-exp protects against underflow in extreme dry/wet cases.
  z <- c(stats::dnorm((y-sample)/h,log=TRUE),
         stats::dnorm((y+sample)/h,log=TRUE)) - log(h)
  m <- max(z)
  if(!is.finite(m)) stop('Nonfinite density log terms')
  m + log(sum(exp(z-m))) - log(length(sample))
}

results <- vector('list',nrow(scores)*length(bandwidth_multipliers))
k <- 0L
for(i in seq_len(nrow(scores))) {
  s <- scores[i]
  fc <- ens[state_code==s$state_code & year==s$year,forecast_mm]
  ref <- climate[state_code==s$state_code & year>=reference_first_year &
                   year<s$year,rainfall_mm]
  if(length(fc)!=27L || length(ref)!=s$n_climatology || length(ref)<20L)
    stop('Unexpected ensemble or pre-issue climatology for ',s$state_code,' ',s$year)
  for(mult in bandwidth_multipliers) {
    k <- k+1L
    log_access <- log_density(s$observed_mm,fc,mult)
    log_clim <- log_density(s$observed_mm,ref,mult)
    results[[k]] <- data.table(state_code=s$state_code,year=s$year,
                               bandwidth_multiplier=mult,observed_mm=s$observed_mm,
                               n_members=length(fc),n_climatology=length(ref),
                               log_density_access=log_access,log_density_climatology=log_clim,
                               log_density_gain=log_access-log_clim)
  }
}
case <- rbindlist(results)
setorder(case,bandwidth_multiplier,state_code,year)
case[,cumulative_log_gain:=cumsum(log_density_gain),
     by=.(bandwidth_multiplier,state_code)]
by_state <- case[,.(n_years=.N,mean_log_gain=mean(log_density_gain),
                    sum_log_gain=sum(log_density_gain),years_favour_access=sum(log_density_gain>0)),
                 by=.(bandwidth_multiplier,state_code)]
# Equal-state descriptive aggregation, no independence assumption.
aggregate <- case[,.(n_state_years=.N,mean_log_gain=mean(log_density_gain),
                     sum_log_gain=sum(log_density_gain)),by=bandwidth_multiplier]

# Whole-year leave-one-out, preserving cross-state dependence.
loo <- rbindlist(lapply(bandwidth_multipliers,function(mult) {
  rbindlist(lapply(years,function(omit) {
    d <- case[bandwidth_multiplier==mult & year!=omit]
    data.table(bandwidth_multiplier=mult,omitted_year=omit,
               mean_log_gain=mean(d$log_density_gain),
               sum_log_gain=sum(d$log_density_gain))
  }))
}))

fwrite(case,file.path(tables,'access_s2_regional_log_score_cases_v1.csv'))
fwrite(by_state,file.path(tables,'access_s2_regional_log_score_by_state_v1.csv'))
fwrite(aggregate,file.path(tables,'access_s2_regional_log_score_sensitivity_v1.csv'))
fwrite(loo,file.path(tables,'access_s2_regional_log_score_leave_one_year_out_v1.csv'))

p1 <- ggplot(by_state,aes(x=state_code,y=mean_log_gain,
                          colour=factor(bandwidth_multiplier),
                          group=bandwidth_multiplier)) +
  geom_hline(yintercept=0,linetype='dashed',colour='grey50') +
  geom_point(size=2.3,position=position_dodge(width=0.45)) +
  labs(x='Wheat-producing state',y='Mean log predictive density gain',
       colour='Bandwidth multiplier',
       title='ACCESS-S2 versus climatology: log-score sensitivity') +
  theme_bw(base_size=11)
p2 <- ggplot(case[bandwidth_multiplier==1],
             aes(x=year,y=cumulative_log_gain,colour=state_code)) +
  geom_hline(yintercept=0,linetype='dashed',colour='grey50') +
  geom_line(linewidth=0.8) + geom_point(size=1.5) +
  labs(x='Forecast year',y='Cumulative log-density gain',colour='State',
       title='Accumulated predictive log-score differences',
       subtitle='Not Bayes factors; retrospective hindcast calibration unverified') +
  theme_bw(base_size=11)
for(i in 1:2) {
  ggsave(file.path(figures,sprintf('access_s2_regional_log_score_figure_%d.png',i)),
         plot=get(paste0('p',i)),width=180,height=125,units='mm',dpi=300,bg='white')
}
cat('\nLIMITED LOG-SCORE SENSITIVITY ANALYSIS COMPLETE\n')
print(by_state)
cat('\nEqual-state descriptive sensitivity:\n')
print(aggregate)
cat('\nCAUTIONS: KDE bandwidth and positive-support reflection are prespecified\n')
cat('sensitivity choices, not posterior predictive densities. The cumulative\n')
cat('differences are NOT Bayes factors. Hindcast calibration independence is\n')
cat('unverified; nine years cannot establish reliability or decision value.\n')
