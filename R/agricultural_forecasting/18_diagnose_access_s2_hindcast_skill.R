# ============================================================
# 18_diagnose_access_s2_hindcast_skill.R
# Annual paired uncertainty and robustness for ACCESS-S2 hindcast skill
# Run from repository root after script 17 (pilot_only <- FALSE).
# Packages: data.table, ggplot2. No new acquisition or model fitting.
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

input_dir <- file.path('tables', 'agricultural_forecasting')
output_dir <- input_dir
figure_dir <- file.path('analysis', 'agriculture_reanalysis', 'figures')
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

scores_file <- file.path(input_dir, 'access_s2_march_wa_scores_multiyear_v1.csv')
ensemble_file <- file.path(input_dir, 'access_s2_march_wa_ensemble_multiyear_v1.csv')
if (!file.exists(scores_file) || !file.exists(ensemble_file)) {
  stop('Run script 17 with pilot_only <- FALSE first; missing multiyear input')
}

seed <- 20261207L
bootstrap_replicates <- 20000L
confidence_level <- 0.95
expected_years <- 2010:2018
expected_members <- 27L

scores <- fread(scores_file)
ensemble <- fread(ensemble_file)
needed <- c('year', 'n_members', 'n_climatology', 'observed_mm',
            'ensemble_mean_mm', 'climatology_mean_mm', 'crps_access_mm',
            'crps_climatology_mm', 'forecast_prob_lower_quintile',
            'observed_lower_quintile', 'forecast_prob_below_median',
            'observed_below_median')
missing <- setdiff(needed, names(scores))
if (length(missing)) stop('Score file missing columns: ', paste(missing, collapse=', '))
if (anyDuplicated(scores, by='year') || !identical(sort(scores$year), expected_years))
  stop('Expected exactly one verification record for each year 2010-2018')
if (any(scores$n_members != expected_members) ||
    any(scores$n_climatology < 20L)) stop('Incomplete ensemble or climatology')
if (any(!is.finite(as.matrix(scores[, .(observed_mm, ensemble_mean_mm,
                                        climatology_mean_mm, crps_access_mm, crps_climatology_mm)]))) ||
    any(scores$crps_climatology_mm <= 0) || any(scores$crps_access_mm < 0))
  stop('Invalid CRPS or rainfall data')
if (any(!is.finite(scores$forecast_prob_lower_quintile)) ||
    any(!is.finite(scores$forecast_prob_below_median)) ||
    any(scores$forecast_prob_lower_quintile < 0 | scores$forecast_prob_lower_quintile > 1) ||
    any(scores$forecast_prob_below_median < 0 | scores$forecast_prob_below_median > 1) ||
    !all(scores$observed_lower_quintile %in% 0:1) ||
    !all(scores$observed_below_median %in% 0:1)) stop('Invalid probability or event')
if (!all(c('year','initialisation','member','forecast_mm') %in% names(ensemble)))
  stop('Ensemble file lacks required fields')
if (anyDuplicated(ensemble, by=c('year','initialisation','member')) ||
    any(!is.finite(ensemble$forecast_mm)) ||
    any(ensemble$forecast_mm < 0) ||
    !identical(sort(unique(ensemble$year)), expected_years) ||
    any(ensemble[, .N, by=year]$N != expected_members))
  stop('Incomplete or invalid saved ensembles')
setorder(scores, year)

# Paired differences: positive CRPS improvement favours ACCESS-S2.
scores[, `:=`(
  crps_improvement_mm = crps_climatology_mm - crps_access_mm,
  brier_access_lower = (forecast_prob_lower_quintile - observed_lower_quintile)^2,
  brier_clim_lower = (0.2 - observed_lower_quintile)^2,
  brier_access_median = (forecast_prob_below_median - observed_below_median)^2,
  brier_clim_median = (0.5 - observed_below_median)^2
)]
scores[, `:=`(
  brier_improvement_lower = brier_clim_lower - brier_access_lower,
  brier_improvement_median = brier_clim_median - brier_access_median,
  cumulative_crps_improvement_mm = cumsum(crps_improvement_mm)
)]

skill_ratio <- function(a, b) {
  if (!length(a) || any(!is.finite(a)) || any(!is.finite(b)) || mean(b) <= 0)
    return(NA_real_)
  1 - mean(a)/mean(b)
}

n <- nrow(scores)
set.seed(seed)
indices <- matrix(sample.int(n, n*bootstrap_replicates, replace=TRUE),
                  nrow=n, ncol=bootstrap_replicates)
boot <- data.table(replicate=seq_len(bootstrap_replicates),
                   mean_crps_improvement_mm=NA_real_, crps_skill=NA_real_,
                   mean_lower_brier_improvement=NA_real_, lower_brier_skill=NA_real_)
for (b in seq_len(bootstrap_replicates)) {
  d <- scores[indices[,b]]
  boot$mean_crps_improvement_mm[b] <- mean(d$crps_improvement_mm)
  boot$crps_skill[b] <- skill_ratio(d$crps_access_mm,d$crps_climatology_mm)
  boot$mean_lower_brier_improvement[b] <- mean(d$brier_improvement_lower)
  boot$lower_brier_skill[b] <- skill_ratio(d$brier_access_lower,d$brier_clim_lower)
}
alpha <- (1-confidence_level)/2
interval <- function(x) as.numeric(quantile(x,c(alpha,1-alpha),na.rm=TRUE,names=FALSE))
crps_ci <- interval(boot$crps_skill)
crps_diff_ci <- interval(boot$mean_crps_improvement_mm)
brier_ci <- interval(boot$lower_brier_skill)
brier_diff_ci <- interval(boot$mean_lower_brier_improvement)

summary <- data.table(
  n_years=n, first_year=min(scores$year), last_year=max(scores$year),
  mean_crps_access_mm=mean(scores$crps_access_mm),
  mean_crps_climatology_mm=mean(scores$crps_climatology_mm),
  mean_crps_improvement_mm=mean(scores$crps_improvement_mm),
  crps_skill=skill_ratio(scores$crps_access_mm,scores$crps_climatology_mm),
  crps_skill_ci_low=crps_ci[1], crps_skill_ci_high=crps_ci[2],
  mean_crps_improvement_ci_low=crps_diff_ci[1],
  mean_crps_improvement_ci_high=crps_diff_ci[2],
  years_crps_favour_access=sum(scores$crps_improvement_mm>0),
  years_crps_favour_climatology=sum(scores$crps_improvement_mm<0),
  mean_brier_access_lower=mean(scores$brier_access_lower),
  mean_brier_climatology_lower=mean(scores$brier_clim_lower),
  lower_brier_skill=skill_ratio(scores$brier_access_lower,scores$brier_clim_lower),
  lower_brier_skill_ci_low=brier_ci[1], lower_brier_skill_ci_high=brier_ci[2],
  lower_brier_improvement_ci_low=brier_diff_ci[1],
  lower_brier_improvement_ci_high=brier_diff_ci[2],
  lower_quintile_events=sum(scores$observed_lower_quintile),
  median_brier_skill=skill_ratio(scores$brier_access_median,scores$brier_clim_median),
  bootstrap_replicates=bootstrap_replicates, bootstrap_seed=seed
)

# Leave-one-year-out sensitivity. Each omission uses the ORIGINAL
# pre-issue climatology and issued hindcast scores, not recalibrated scores.
loo <- rbindlist(lapply(scores$year,function(y) {
  d <- scores[year!=y]
  data.table(omitted_year=y, remaining_years=nrow(d),
             crps_skill=skill_ratio(d$crps_access_mm,d$crps_climatology_mm),
             mean_crps_improvement_mm=mean(d$crps_improvement_mm),
             lower_brier_skill=skill_ratio(d$brier_access_lower,d$brier_clim_lower),
             lower_quintile_events=sum(d$observed_lower_quintile))
}))

# Threshold reliability inputs: retain individual cases, not a misleading
# nine-case histogram. Full reliability/PIT assessment requires more origins.
reliability <- scores[, .(year, observed_mm, forecast_prob_lower_quintile,
                          observed_lower_quintile, forecast_prob_below_median, observed_below_median)]

fwrite(scores,file.path(output_dir,'access_s2_march_wa_annual_diagnostics_v1.csv'))
fwrite(summary,file.path(output_dir,'access_s2_march_wa_robustness_summary_v1.csv'))
fwrite(loo,file.path(output_dir,'access_s2_march_wa_leave_one_year_out_v1.csv'))
fwrite(reliability,file.path(output_dir,'access_s2_march_wa_event_reliability_inputs_v1.csv'))
fwrite(boot,file.path(output_dir,'access_s2_march_wa_annual_bootstrap_v1.csv'))

p1 <- ggplot(scores,aes(x=year,y=crps_improvement_mm)) +
  geom_hline(yintercept=0,linetype='dashed',colour='grey50') +
  geom_col(fill='#27618A',width=0.7) +
  labs(x='Forecast reference year',y='CRPS improvement (mm; positive favours ACCESS-S2)',
       title='Annual paired probabilistic rainfall forecast performance') +
  theme_bw(base_size=11)
p2 <- ggplot(scores,aes(x=year,y=cumulative_crps_improvement_mm)) +
  geom_hline(yintercept=0,linetype='dashed',colour='grey50') +
  geom_line(colour='#27618A',linewidth=0.8) +
  geom_point(colour='#27618A',size=2) +
  labs(x='Forecast reference year',y='Cumulative paired CRPS improvement (mm)',
       title='Accumulation of predictive score advantage') +
  theme_bw(base_size=11)
p3 <- ggplot(loo,aes(x=factor(omitted_year),y=crps_skill)) +
  geom_hline(yintercept=0,linetype='dashed',colour='grey50') +
  geom_point(size=2.5,colour='#27618A') +
  coord_flip() +
  labs(x='Omitted forecast year',y='CRPS skill after omission',
       title='Leave-one-year-out sensitivity') +
  theme_bw(base_size=11)
for (i in 1:3) {
  p <- get(paste0('p',i))
  ggsave(file.path(figure_dir,paste0('access_s2_skill_diagnostic_',i,'.png')),
         plot=p,width=180,height=120,units='mm',dpi=300,bg='white')
}

cat('\nACCESS-S2 HINDCAST ROBUSTNESS ANALYSIS COMPLETE\n')
print(summary)
cat('\nLeave-one-year-out skill:\n')
print(loo)
cat('\nCautions: nine annual cases; percentile bootstrap is descriptive,\n')
cat('not a formal test under serial dependence. Hindcast calibration may\n')
cat('include future verification years. These are NOT operational forecasts.\n')
cat('Cumulative CRPS differences are NOT log Bayes factors.\n')
