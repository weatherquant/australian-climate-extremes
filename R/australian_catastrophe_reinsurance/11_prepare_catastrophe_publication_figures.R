# 11_prepare_catastrophe_publication_figures.R
# Publication figure suite for Australian ICA catastrophe clustering paper.
# Run from australian-climate-extremes project root in RStudio.
# Requires data.table and ggplot2. No model fitting or downloads.
# Generates 15 descriptive/inferential figures from scripts 03-10 outputs.
# All event-level inputs remain local. No event-level data exported.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
root <- 'australian_catastrophe_reinsurance'
tab <- file.path('tables',root);fig <- file.path('figures',root)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
get_data <- function(name) {
  path <- file.path(tab,name)
  if(!file.exists(path)) stop('Missing prerequisite: ',path)
  fread(path)
}
annual <- get_data('03_ica_annual_weather_candidate_counts.csv')
decade <- get_data('03_ica_decadal_completeness.csv')
perils <- get_data('03_ica_peril_candidate_summary.csv')
season <- get_data('05_peril_specific_monthly_seasonality.csv')
gaps <- get_data('05_peril_season_adjusted_gap_null.csv')
pairs <- get_data('06_noncyclone_pair_screen_summary.csv')
recovery <- get_data('07_recovery_window_summary.csv')
geo <- get_data('08_geocoding_coverage.csv')
coverage <- get_data('08_loss_coverage_by_peril_era.csv')
normalisation <- get_data('09_ica_normalisation_factor_by_decade.csv')
metrics <- get_data('09_scenario_aggregate_risk_metrics.csv')
paired <- get_data('10_paired_mean_uncertainty.csv')
influence <- get_data('10_simulation_influence.csv')
attachments <- get_data('10_attachment_sensitivity.csv')

# Do not allow plots to silently hide missing scientific inputs.
stopifnot(nrow(annual)>0L,nrow(gaps)>0L,nrow(paired)==12L)
style <- theme_bw(base_size=11)+theme(plot.title=element_text(face='bold'),
                                      plot.subtitle=element_text(colour='grey30'))
save <- function(name,p,w=11,h=6) {
  ggsave(file.path(fig,paste0('11_',name,'.png')),plot=p,width=w,height=h,dpi=300,bg='white')
}
# 1. Historical catalogue frequency.
save('annual_event_counts',ggplot(annual,aes(event_year,event_count))+
       geom_col(fill='#28638a')+labs(title='Recorded weather-event candidates by year',
                                     subtitle='ICA catalogue, not a complete meteorological event census',
                                     x='Start year',y='Recorded events')+style)
# 2. Loss reporting completeness.
save('loss_completeness_decade',ggplot(decade,aes(decade,loss_coverage))+
       geom_col(fill='#aa7545',width=8)+scale_y_continuous(limits=c(0,1))+
       labs(title='Availability of normalised insured losses',
            subtitle='Fraction of weather candidates with a reported monetary value',
            x='Decade',y='Reported-loss fraction')+style)
# 3. Peril composition.
save('peril_mix',ggplot(perils,aes(reorder(peril_candidate,events),events))+
       geom_col(fill='#347d82')+coord_flip()+labs(title='Provisional weather-peril mix',
                                                  subtitle='ICA Type/event-name keyword screen; not an independently validated peril catalogue',
                                                  x=NULL,y='Candidate event records')+style)
# 4. Peril-specific monthly occurrence.
save('peril_seasonality',ggplot(season,aes(month,observed))+
       geom_line(colour='#245c84',linewidth=.7)+geom_point(colour='#245c84')+
       facet_wrap(~peril,scales='free_y')+scale_x_continuous(breaks=1:12)+
       labs(title='Peril-specific seasonality',
            subtitle='A necessary baseline adjustment, not a novel finding',
            x='Calendar month',y='Recorded event starts')+style,12,8)
# 5. Null comparisons for four time windows.
save('clustering_windows',ggplot(gaps,aes(window_days,observed))+
       geom_errorbar(aes(ymin=lower95,ymax=upper95),width=1.5,colour='#bd7b3c')+
       geom_point(colour='#1c557d',size=2)+geom_point(aes(y=expected),shape=4,size=3,
                                                      colour='#bd7b3c')+facet_wrap(~population,scales='free_y')+
       scale_x_continuous(breaks=c(3,7,14,30))+
       labs(title='Short-gap counts versus peril-specific independent arrivals',
            subtitle='Dots: observed; crosses: simulated mean; bars: 95% null interval',
            x='Maximum adjacent gap (days)',y='Short gaps')+style,12,8)
# 6. Excess gaps non-cyclone only.
save('noncyclone_excess_gaps',ggplot(gaps[population=='non_cyclone'],
                                     aes(window_days,observed-expected))+
       geom_hline(yintercept=0,linetype='dashed')+
       geom_col(fill='#aa7545',width=2.5)+scale_x_continuous(breaks=c(3,7,14,30))+
       labs(title='Excess recorded non-cyclone short gaps',
            subtitle='Observed minus season-and-trend-adjusted simulated expectation',
            x='Gap threshold (days)',y='Excess adjacent gaps')+style)
# 7. Spatial matching limitations.
save('spatial_pair_screen',ggplot(pairs,aes(screen,pairs))+
       geom_col(fill='#4b819c')+coord_flip()+
       labs(title='Seven-day non-cyclone pair location screens',
            subtitle='Unknown location is not evidence of no geographic overlap',
            x=NULL,y='Pairs')+style)
# 8. Recovery window geographic recurrence.
save('recovery_window',ggplot(recovery,aes(window_days,postcode_or_town))+
       geom_line(colour='#28638a',linewidth=.8)+geom_point(size=2)+
       scale_x_continuous(breaks=c(30,90,180,365))+
       labs(title='Postcode/town matched recurrence candidates',
            subtitle='Assumed recovery windows; matches are not confirmed overlapping damage',
            x='Window (days)',y='Matched event pairs')+style)
# 9. Geocoding coverage.
geo_long <- data.table(category=c('With ICA postcode','Without ICA postcode'),
                       count=c(geo$with_postcode[1],geo$no_postcode[1]))
save('postcode_coverage',ggplot(geo_long,aes(category,count,fill=category))+
       geom_col()+labs(title='Geographical information is the binding limitation',
                       subtitle='Postcode-to-locality links are not distinct catastrophe locations',
                       x=NULL,y='ICA event records')+style+theme(legend.position='none'))
# 10. Monetary reporting by era/peril.
save('peril_loss_coverage',ggplot(coverage,aes(era,completeness,fill=peril))+
       geom_col(position='dodge')+scale_y_continuous(limits=c(0,1))+
       labs(title='Reported-loss completeness differs by peril and era',
            subtitle='Missing losses remain unknown, never zero',
            x='Reporting era',y='Fraction with reported loss')+style,12,7)
# 11. Original-to-normalised ratio, no unsupported attribution.
save('normalisation_factor',ggplot(normalisation,aes(decade,median_factor))+
       geom_line(colour='#245c84')+geom_point(size=2,colour='#245c84')+
       geom_errorbar(aes(ymin=p10,ymax=p90),width=2,colour='#aa7545')+
       labs(title='ICA original-to-normalised loss ratios',
            subtitle='Median and 10th–90th percentiles; components of adjustment unverified',
            x='Event decade',y='Normalised / original reported loss')+style)
# 12. Exact zero-amplification invariance.
save('timing_invariance',ggplot(metrics[alpha==0],
                                aes(tau_days,expected_layer_payment,colour=timing))+
       geom_line(linewidth=.8)+geom_point(size=2)+
       scale_x_continuous(breaks=c(30,90,180,365))+
       labs(title='Annual aggregate layer is invariant to timing alone',
            subtitle='Identical annual counts and severities; no recovery amplification',
            x='Assumed recovery constant (irrelevant at alpha=0)',
            y='Expected layer payment',colour='Timing')+style)
# 13. Paired recovery effects with conditional Monte Carlo intervals.
save('recovery_scenario_uncertainty',ggplot(paired[alpha>0],
                                            aes(tau_days,mean_delta_layer,colour=factor(alpha),group=factor(alpha)))+
       geom_hline(yintercept=0,linetype='dashed')+
       geom_errorbar(aes(ymin=boot_lower95_layer,ymax=boot_upper95_layer),width=8)+
       geom_line(linewidth=.8)+geom_point(size=2)+
       scale_x_continuous(breaks=c(30,90,180,365))+
       labs(title='Hypothetical recovery amplification and expected layer payment',
            subtitle='Bootstrap intervals quantify simulation precision, not empirical recovery uncertainty',
            x='Assumed recovery time constant (days)',y='Observed minus randomised timing payment',
            colour='Amplification')+style)
# 14. Attachment sensitivity.
save('attachment_sensitivity',ggplot(attachments,
                                     aes(attachment_quantile,expected_payment,colour=timing))+
       geom_line(linewidth=.8)+geom_point(size=2)+
       scale_x_continuous(breaks=c(.8,.9,.95))+
       labs(title='Sensitivity to illustrative aggregate-layer attachment',
            subtitle='90-day recovery scenario, alpha=0.25; not a market reinsurance quote',
            x='Attachment quantile',y='Expected layer payment',colour='Timing')+style)
# 15. Influence of rare simulated years.
save('extreme_year_influence',ggplot(influence[alpha>0],
                                     aes(tau_days,mean_all,colour=factor(alpha)))+
       geom_hline(yintercept=0,linetype='dashed')+
       geom_line(linewidth=.8)+geom_point(size=2)+
       geom_line(aes(y=mean_excluding_largest_abs_1pct),linetype='dashed')+
       scale_x_continuous(breaks=c(30,90,180,365))+
       labs(title='Sensitivity of mean layer effects to rare simulated years',
            subtitle='Solid: all draws; dashed: excluding largest 1% of absolute paired differences',
            x='Recovery constant (days)',y='Mean timing-related layer difference',
            colour='Amplification',linetype=NULL)+style)
cat('\nPUBLICATION FIGURE SUITE COMPLETE: 15 PNGs\n')
cat('Directory:',fig,'\n')
cat('All figures derived from existing script 03-10 outputs; no model refits.\n')
cat('Review figures and source licence before public distribution.\n')
