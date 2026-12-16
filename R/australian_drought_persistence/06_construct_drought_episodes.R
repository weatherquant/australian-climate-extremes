# 06_construct_drought_episodes.R
# AGCD v2 1900-2018: dry-season episodes, transitions and recovery.
# Read-only input; no downloads or model fitting. Requires data.table.
# Run from australian-climate-extremes project root.
suppressPackageStartupMessages(library(data.table))
root <- 'australian_drought_persistence'
tab <- file.path('tables', root)
input <- file.path(tab, '05_agcd_v2_regional_monthly_1900_2018.csv')
if (!file.exists(input)) stop('Missing script 05 dataset: ', input)
d <- fread(input)
regions <- c('Southwest_WA', 'Southeast_Australia', 'Eastern_Australia')
if (!all(c('region','year','month','rainfall_mm','valid_area_fraction') %in% names(d)))
  stop('Unexpected input schema')
if (nrow(d) != 3L*119L*12L || anyDuplicated(d, by=c('region','year','month')) ||
    !setequal(d$region, regions) || any(!is.finite(d$rainfall_mm)) ||
    any(d$rainfall_mm < 0) || any(d$valid_area_fraction < .99))
  stop('Incomplete/invalid regional monthly data')
setorder(d, region, year, month)
for (r in regions) {
  z <- d[d[['region']] == r]
  if (!identical(as.integer(z$year), rep(1900:2018, each=12L)) ||
      !identical(as.integer(z$month), rep(1:12, times=119L)))
    stop('Calendar gaps for ',r)
}
# DJF is labelled by Jan/Feb year; DJF 1900 is incomplete and excluded.
d[, season := fifelse(month %in% c(12L,1L,2L), 'DJF',
                      fifelse(month %in% 3:5, 'MAM',
                              fifelse(month %in% 6:8, 'JJA', 'SON')))]
d[, season_year := year + as.integer(month==12L)]
seasonal <- d[, .(rainfall_mm=sum(rainfall_mm), n_months=.N,
                  min_valid_area=min(valid_area_fraction)),
              by=.(region, season_year, season)]
seasonal <- seasonal[n_months==3L & season_year>=1900L & season_year<=2018L]
season_order <- c('DJF','MAM','JJA','SON')
seasonal[, quarter := match(season, season_order)]
seasonal[, sequence_id := season_year*4L + quarter]
setorder(seasonal, region, sequence_id)
for (r in regions) {
  z <- seasonal[seasonal[['region']] == r]
  if (nrow(z)!=475L || any(diff(z$sequence_id)!=1L) ||
      z$season[1]!='MAM' || z$season_year[1]!=1900L ||
      z$season[nrow(z)]!='SON' || z$season_year[nrow(z)]!=2018L)
    stop('Nonconsecutive complete seasons for ',r)
}
fwrite(seasonal[,.(region,season_year,season,sequence_id,rainfall_mm,min_valid_area)],
       file.path(tab,'06_regional_seasonal_rainfall_1900_2018.csv'))
# Fixed full-record seasonal thresholds are exploratory descriptive benchmarks.
# These do not make the drought process stationary, nor distinguish drought
# persistence from shifts in mean. Use 10%, 20%, 30% sensitivity.
probs <- c(.10,.20,.30)
thresholds <- rbindlist(lapply(probs, function(q) {
  z <- seasonal[,.(threshold_mm=as.numeric(quantile(rainfall_mm, q, type=7))),
                by=.(region,season)]
  z[, percentile:=as.integer(round(100*q))]
  z
}))
fwrite(thresholds,file.path(tab,'06_fixed_seasonal_thresholds.csv'))

panel <- merge(seasonal, thresholds, by=c('region','season'), allow.cartesian=TRUE)
panel[, dry := rainfall_mm < threshold_mm] # equality is not classified dry
setorder(panel, region, percentile, sequence_id)
panel[, `:=`(previous_dry=shift(dry), previous_sequence=shift(sequence_id)),
      by=.(region,percentile)]
panel[, new_episode := dry & (is.na(previous_dry) | !previous_dry)]
panel[, episode_counter := cumsum(new_episode), by=.(region,percentile)]
panel[, episode_id := fifelse(dry,
                              sprintf('%s_p%02d_%03d',region,percentile,episode_counter),NA_character_)]
panel[, transition := fifelse(is.na(previous_dry),'START',
                              fifelse(previous_dry & dry,'dry_to_dry',
                                      fifelse(previous_dry & !dry,'dry_to_wet',
                                              fifelse(!previous_dry & dry,'wet_to_dry','wet_to_wet'))))]

# Episodes touching the first/last observed season are censored. For an
# episode starting at first season, actual onset is unknown (left censor).
episodes <- panel[dry==TRUE, .(
  duration_seasons=.N,
  first_sequence=min(sequence_id),last_sequence=max(sequence_id),
  onset_year=season_year[1],onset_season=season[1],
  last_year=season_year[.N],last_season=season[.N],
  cumulative_seasonal_deficit_mm=sum(pmax(0,threshold_mm-rainfall_mm)),
  mean_deficit_mm=mean(pmax(0,threshold_mm-rainfall_mm))),
  by=.(region,percentile,episode_id)]
limits <- panel[,.(first_sequence=min(sequence_id),last_sequence=max(sequence_id)),
                by=.(region,percentile)]
setnames(limits,c('first_sequence','last_sequence'),c('panel_first','panel_last'))
episodes <- merge(episodes,limits,by=c('region','percentile'))
episodes[,`:=`(left_censored=first_sequence==panel_first,
               right_censored=last_sequence==panel_last,
               observed_recovery=last_sequence<panel_last)]
episodes[,c('panel_first','panel_last'):=NULL]
setorder(episodes,region,percentile,first_sequence)
fwrite(episodes,file.path(tab,'06_dry_season_episodes.csv'))

# At-risk dry seasons with an observed successor. Rightmost season is
# excluded because its recovery status is unknown.
transitions <- panel[!is.na(previous_dry),
                     .(n_transitions=.N, dry_to_dry=sum(previous_dry & dry),
                       dry_to_wet=sum(previous_dry & !dry),
                       wet_to_dry=sum(!previous_dry & dry),
                       wet_to_wet=sum(!previous_dry & !dry)),by=.(region,percentile)]
transitions[,`:=`(
  recovery_probability= dry_to_wet/(dry_to_wet+dry_to_dry),
  persistence_probability=dry_to_dry/(dry_to_wet+dry_to_dry),
  onset_probability=wet_to_dry/(wet_to_dry+wet_to_wet))]
fwrite(transitions,file.path(tab,'06_transition_probabilities.csv'))

# Early/late descriptive comparison. The boundary is fixed in advance,
# 1900-1959 versus 1960-2018; these are NOT independent inference tests.
panel[,period:=fifelse(season_year<=1959L,'1900-1959','1960-2018')]
period_summary <- panel[,.(n_seasons=.N,dry_seasons=sum(dry),
                           dry_fraction=mean(dry)),by=.(region,percentile,period)]
# Transitions assigned to the destination season's period.
period_transitions <- panel[!is.na(previous_dry),
                            .(at_risk_dry=sum(previous_dry),recoveries=sum(previous_dry & !dry),
                              persistent=sum(previous_dry & dry),onsets=sum(!previous_dry & dry)),
                            by=.(region,percentile,period)]
period_transitions[,recovery_probability:=fifelse(at_risk_dry>0,
                                                  recoveries/at_risk_dry,NA_real_)]
fwrite(period_summary,file.path(tab,'06_early_late_dry_frequency.csv'))
fwrite(period_transitions,file.path(tab,'06_early_late_transitions.csv'))

# Annual totals, kept separate from quarterly episode definitions.
annual <- d[,.(annual_rainfall_mm=sum(rainfall_mm),n_months=.N),by=.(region,year)]
if(any(annual$n_months!=12L))stop('Incomplete annual totals')
fwrite(annual,file.path(tab,'06_regional_annual_rainfall_1900_2018.csv'))

# Compact summary for console and later model development.
summary <- episodes[
  ,
  .(
    episodes = .N,
    
    complete_episodes = sum(
      !left_censored & !right_censored
    ),
    
    right_censored = sum(right_censored),
    
    longest_observed_run = as.numeric(
      max(duration_seasons)
    ),
    
    median_observed_run = as.numeric(
      median(duration_seasons)
    )
  ),
  by = .(region, percentile)
]
summary <- merge(summary,transitions[,.(region,percentile,recovery_probability,
                                        persistence_probability,onset_probability)],
                 by=c('region','percentile'))
fwrite(summary,file.path(tab,'06_drought_episode_summary.csv'))
cat('\nDROUGHT EPISODE CONSTRUCTION COMPLETE\n')
cat('Complete seasonal region records:',nrow(seasonal),' (475 per region)\n')
cat('Thresholds: 10th, 20th, 30th percentiles of full-record seasonal rainfall\n')
print(summary)
cat('\nIMPORTANT: dry-season runs are not necessarily hydrological droughts.\n')
cat('Endpoint censoring is recorded; early/late comparisons are descriptive.\n')
cat('Next: assess threshold/period sensitivity, observing-system homogeneity,\n')
cat('then model persistence conditional on mean rainfall and climate drivers.\n')
