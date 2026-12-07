# ============================================================
# 20_analyse_regional_access_s2_skill.R
# Final limited-scope uncertainty and robustness analysis
# ACCESS-S2 calibrated March hindcasts / April-June wheat-weighted rainfall
# Input: script 19 v2 fixed-mask state-year verification, 2010-2018
# Run from repository root. Packages: data.table, ggplot2
# No remote calls, no new forecasts, no model selection.
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

input <- file.path('tables','agricultural_forecasting',
                   'access_s2_regional_scores_multiyear_v2.csv')
out_dir <- file.path('tables','agricultural_forecasting')
fig_dir <- file.path('analysis','agriculture_reanalysis','figures')
if(!file.exists(input)) stop('Missing script 19 fixed-mask results: ',input)
dir.create(fig_dir,recursive=TRUE,showWarnings=FALSE)

states <- c('NSW','QLD','SA','VIC','WA')
years <- 2010:2018
B <- 20000L
seed <- 20261207L
alpha <- 0.05

x <- fread(input)
required <- c('state_code','year','n_members','n_climatology',
              'observed_mm','ensemble_mean_mm','climatology_mean_mm',
              'crps_access_mm','crps_climatology_mm',
              'forecast_prob_lower_quintile','observed_lower_quintile',
              'retained_original_wheat_weight')
missing <- setdiff(required,names(x))
if(length(missing)) stop('Missing columns: ',paste(missing,collapse=', '))
if(anyDuplicated(x,by=c('state_code','year')) || nrow(x)!=45L ||
   !setequal(unique(x$state_code),states) ||
   !identical(sort(unique(x$year)),years) ||
   any(x[, .N,by=state_code]$N!=length(years)))
  stop('Expected balanced 5-state x 9-year panel')
setorder(x,state_code,year)
if(any(x$n_members!=27L) || any(x$n_climatology<20L))
  stop('Incomplete ensemble or pre-issue reference')
num_cols <- c('observed_mm','ensemble_mean_mm','climatology_mean_mm',
              'crps_access_mm','crps_climatology_mm','forecast_prob_lower_quintile',
              'retained_original_wheat_weight')
if(any(!is.finite(as.matrix(x[,..num_cols]))) ||
   any(x$crps_climatology_mm<=0) || any(x$crps_access_mm<0) ||
   any(x$forecast_prob_lower_quintile<0 | x$forecast_prob_lower_quintile>1) ||
   any(!x$observed_lower_quintile %in% c(0L,1L)) ||
   any(x$retained_original_wheat_weight<0.9 | x$retained_original_wheat_weight>1))
  stop('Invalid scores, probabilities, events or coverage')
if(any(x[,uniqueN(retained_original_wheat_weight),by=state_code]$V1!=1L))
  stop('Mask coverage differs within a state')

x[,`:=`(crps_improvement_mm=crps_climatology_mm-crps_access_mm,
        brier_access=(forecast_prob_lower_quintile-observed_lower_quintile)^2,
        brier_climatology=(0.2-observed_lower_quintile)^2)]
x[,brier_improvement:=brier_climatology-brier_access]

skill <- function(model,reference) {
  if(!length(model) || any(!is.finite(model)) || any(!is.finite(reference)) ||
     mean(reference)<=0) return(NA_real_)
  1-mean(model)/mean(reference)
}
metrics <- function(d) {
  data.table(n_cases=nrow(d),
             mean_crps_access=mean(d$crps_access_mm),
             mean_crps_climatology=mean(d$crps_climatology_mm),
             crps_skill=skill(d$crps_access_mm,d$crps_climatology_mm),
             mean_crps_improvement_mm=mean(d$crps_improvement_mm),
             brier_access=mean(d$brier_access),
             brier_climatology=mean(d$brier_climatology),
             brier_skill=skill(d$brier_access,d$brier_climatology),
             mean_brier_improvement=mean(d$brier_improvement),
             n_dry_events=sum(d$observed_lower_quintile),
             n_crps_favour_access=sum(d$crps_improvement_mm>0),
             n_crps_favour_climatology=sum(d$crps_improvement_mm<0))
}

state_summary <- x[,metrics(.SD),by=state_code]
# Equal-state national summary is explicitly descriptive, NOT weighted by
# national wheat production and NOT a pooled independent-case estimate.
national <- metrics(x)
national[,scope:='equal-state descriptive aggregate']

# Cluster bootstrap: resample whole crop years, preserving the five-state
# cross-sectional dependence. Each replicate has 9 year clusters.
set.seed(seed)
boot_years <- matrix(sample(years,length(years)*B,replace=TRUE),
                     nrow=length(years),ncol=B)
boot_state <- matrix(NA_real_,nrow=B,ncol=length(states),
                     dimnames=list(NULL,states))
boot_brier <- boot_state
boot_national <- numeric(B)
boot_national_brier <- numeric(B)
for(b in seq_len(B)) {
  idx <- match(boot_years[,b],years)
  # Preserve duplicate sampled years: select rows for each draw separately.
  pieces <- lapply(idx,function(j) x[year==years[j]])
  d <- rbindlist(pieces)
  boot_national[b] <- skill(d$crps_access_mm,d$crps_climatology_mm)
  boot_national_brier[b] <- skill(d$brier_access,d$brier_climatology)
  for(s in seq_along(states)) {
    z <- d[state_code==states[s]]
    boot_state[b,s] <- skill(z$crps_access_mm,z$crps_climatology_mm)
    boot_brier[b,s] <- skill(z$brier_access,z$brier_climatology)
  }
}
ci <- function(v) as.numeric(quantile(v,c(alpha/2,1-alpha/2),na.rm=TRUE,names=FALSE))
state_summary[,`:=`(crps_ci_low=NA_real_,crps_ci_high=NA_real_,
                    brier_ci_low=NA_real_,brier_ci_high=NA_real_)]
for(s in seq_along(states)) {
  k <- which(state_summary$state_code==states[s])
  z <- ci(boot_state[,s]); q <- ci(boot_brier[,s])
  state_summary[k,`:=`(crps_ci_low=z[1],crps_ci_high=z[2],
                       brier_ci_low=q[1],brier_ci_high=q[2])]
}
nci <- ci(boot_national); bci <- ci(boot_national_brier)
national[,`:=`(crps_ci_low=nci[1],crps_ci_high=nci[2],
               brier_ci_low=bci[1],brier_ci_high=bci[2],
               bootstrap_replicates=B,bootstrap_seed=seed)]

# Leave-one-year-out sensitivity. Omit the same year across all states.
# Leave-one-year-out without duplicated grouping columns or implicit recycling.
loo <- rbindlist(lapply(years,function(y) {
  d <- x[year!=y]
  a <- metrics(d)
  a[,`:=`(scope='equal-state aggregate',state_code='ALL',omitted_year=y)]
  by_state <- rbindlist(lapply(states,function(s) {
    z <- metrics(d[state_code==s])
    z[,`:=`(scope='state',state_code=s,omitted_year=y)]
    z
  }))
  rbindlist(list(a,by_state),fill=TRUE)
}))

# Annual evidence, preserving the paired and clustered structure.
annual <- copy(x)
annual[,national_mean_improvement_mm:=mean(crps_improvement_mm),by=year]
annual[,national_mean_brier_improvement:=mean(brier_improvement),by=year]

# Honest interpretation labels: percentile intervals are descriptive with
# only nine years; zero-crossing is NOT a formal significance test.
state_summary[,interpretation:=fifelse(crps_ci_low>0,
                                       'Positive point estimate; bootstrap interval above zero (exploratory)',
                                       fifelse(crps_ci_high<0,
                                               'Negative point estimate; bootstrap interval below zero (exploratory)',
                                               'CRPS skill not established'))]
national[,interpretation:=if(nci[1]>0) 'Positive exploratory interval' else
  if(nci[2]<0) 'Negative exploratory interval' else 'CRPS skill not established']

fwrite(annual,file.path(out_dir,'access_s2_regional_annual_diagnostics_v1.csv'))
fwrite(state_summary,file.path(out_dir,'access_s2_regional_uncertainty_by_state_v1.csv'))
fwrite(national,file.path(out_dir,'access_s2_regional_uncertainty_equal_state_v1.csv'))
fwrite(loo,file.path(out_dir,'access_s2_regional_leave_one_year_out_v1.csv'))

# Publication-oriented figures with explicit uncertainty and zero reference.
p1 <- ggplot(state_summary,aes(x=reorder(state_code,crps_skill),y=crps_skill)) +
  geom_hline(yintercept=0,linetype='dashed',colour='grey45') +
  geom_pointrange(aes(ymin=crps_ci_low,ymax=crps_ci_high),colour='#245A7A') +
  coord_flip() +
  labs(x=NULL,y='CRPS skill versus rolling climatology',
       title='Regional ACCESS-S2 rainfall hindcast skill',
       subtitle='2010-2018; percentile year-cluster bootstrap intervals') +
  theme_bw(base_size=11)
p2 <- ggplot(annual,aes(x=year,y=crps_improvement_mm,colour=state_code,group=state_code)) +
  geom_hline(yintercept=0,linetype='dashed',colour='grey50') +
  geom_line(linewidth=0.7) + geom_point(size=1.8) +
  labs(x='Forecast year',y='Paired CRPS improvement (mm; positive favours ACCESS-S2)',
       title='Annual regional forecast performance',colour='State') +
  theme_bw(base_size=11)
p3 <- ggplot(loo[scope=='equal-state aggregate'],
             aes(x=factor(omitted_year),y=crps_skill)) +
  geom_hline(yintercept=0,linetype='dashed',colour='grey50') +
  geom_point(size=2.6,colour='#245A7A') + coord_flip() +
  labs(x='Omitted year (all states)',y='Equal-state aggregate CRPS skill',
       title='National descriptive skill: leave-one-year-out sensitivity') +
  theme_bw(base_size=11)
p4 <- ggplot(state_summary,aes(x=reorder(state_code,brier_skill),y=brier_skill)) +
  geom_hline(yintercept=0,linetype='dashed',colour='grey45') +
  geom_pointrange(aes(ymin=brier_ci_low,ymax=brier_ci_high),colour='#A15B28') +
  coord_flip() +
  labs(x=NULL,y='Lower-quintile Brier skill',
       title='Dry-season probability verification',
       subtitle='Very few events; intervals are descriptive') +
  theme_bw(base_size=11)
for(i in 1:4) {
  ggsave(file.path(fig_dir,sprintf('access_s2_regional_final_figure_%d.png',i)),
         plot=get(paste0('p',i)),width=180,height=125,units='mm',dpi=300,bg='white')
}

cat('\nFINAL REGIONAL UNCERTAINTY ANALYSIS COMPLETE\n')
print(state_summary[,.(state_code,n_cases,crps_skill,crps_ci_low,crps_ci_high,
                       brier_skill,brier_ci_low,brier_ci_high,n_dry_events,
                       n_crps_favour_access,interpretation)])
cat('\nEqual-state descriptive aggregate:\n')
print(national[,.(n_cases,crps_skill,crps_ci_low,crps_ci_high,
                  brier_skill,brier_ci_low,brier_ci_high,interpretation)])
cat('\nCAUTIONS: Nine forecast years; years are resampled as clusters, but\n')
cat('percentile intervals are exploratory. State results are spatially dependent.\n')
cat('Calibrated hindcast cross-validation remains unverified. These are not\n')
cat('historically issued farmer outlooks; agricultural decision value was not tested.\n')
