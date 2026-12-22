# 05_investigate_calibration_failures_and_extremes.R
# Exploratory diagnostic of ACCESS-S2 postprocessing failures, 2010-2018.
# Run from australian-climate-extremes.Rproj root.
# No downloads; reads scripts 03/04 outputs, writes only to this research stream.
# Requires data.table and ggplot2. Nine independent years: no tail claims.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
tab <- file.path('tables','australian_ensemble_dispersion')
fig <- file.path('figures','australian_ensemble_dispersion')
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
getfile <- function(n) {p<-file.path(tab,n);if(!file.exists(p))stop('Run scripts 03 and 04 first. Missing: ',p);fread(p)}
a <- getfile('03_verified_case_dispersion.csv')
s <- getfile('04_crossvalidated_case_scores.csv')
w <- getfile('04_paired_crps_differences.csv')
needed <- c('region','year','observed_mm','mean_mm','sd_mm','error_mm')
if(length(setdiff(needed,names(a))))stop('Unexpected script 03 schema')
if(anyDuplicated(a,by=c('region','year'))||anyDuplicated(s,by=c('region','year','method')))
  stop('Duplicate case or score')
if(!setequal(unique(s$method),c('raw','bias_only','spread_only','bias_and_spread')))
  stop('Unexpected methods')
# Join case diagnostics and score changes; no new fitting.
d <- merge(w,a[,.(region,year,observed_mm,mean_mm,sd_mm,error_mm,
                  squared_error_mm2,variance_mm2)],by=c('region','year'))
if(nrow(d)!=54L)stop('Expected 54 cases')
d[,`:=`(absolute_error=abs(error_mm),
        observed_rank_within_region=frank(observed_mm,ties.method='average'),
        relative_observed_rank=(frank(observed_mm,ties.method='average')-.5)/.N),by=region]
d[,rainfall_group:=fifelse(relative_observed_rank<=1/3,'Drier third',
                           fifelse(relative_observed_rank>=2/3,'Wetter third','Middle third'))]
methods <- c('bias_only','spread_only','bias_and_spread')
long <- melt(d,id.vars=c('region','year','observed_mm','mean_mm','sd_mm','error_mm',
                         'absolute_error','rainfall_group','relative_observed_rank'),
             measure.vars=paste0('delta_',methods),variable.name='method',value.name='delta_crps')
long[,method:=sub('^delta_','',method)]
fwrite(long,file.path(tab,'05_case_contributions_by_regime.csv'))
regime <- long[,.(cases=.N,mean_delta_crps=mean(delta_crps),
                  median_delta_crps=median(delta_crps),improved=sum(delta_crps<0),
                  worsened=sum(delta_crps>0)),by=.(region,rainfall_group,method)]
fwrite(regime,file.path(tab,'05_regime_sensitivity.csv'))
# Annual contributions pooled over states, preserving year as sampling unit.
annual <- long[region!='WA_cell',.(mean_delta_crps=mean(delta_crps),
                                   min_delta=min(delta_crps),max_delta=max(delta_crps)),by=.(year,method)]
fwrite(annual,file.path(tab,'05_annual_pooled_contributions.csv'))
# Leave-one-year-out INFLUENCE, not recalibration: quantify dependence of
# mean CRPS differences on a single year's previously held-out predictions.
influence <- rbindlist(lapply(c('WA_cell','Five-region pooled'),function(panel){
  z<-if(panel=='WA_cell')long[region=='WA_cell'] else long[region!='WA_cell']
  rbindlist(lapply(sort(unique(z$year)),function(y){
    z[year!=y,.(mean_delta_crps=mean(delta_crps),remaining_cases=.N),by=method][,
                                                                                `:=`(excluded_year=y,panel=panel)]
  }))
}))
fwrite(influence,file.path(tab,'05_leave_one_year_out_influence.csv'))
# Extreme-event sample size: merely count cases in top observed third.
# Top third is NOT a rare extreme and cannot establish tail reliability.
count <- d[,.(years=.N,wet_third=sum(rainfall_group=='Wetter third'),
              dry_third=sum(rainfall_group=='Drier third'),
              largest_observed_mm=max(observed_mm),
              largest_absolute_error_mm=max(absolute_error)),by=region]
fwrite(count,file.path(tab,'05_extreme_data_adequacy.csv'))

sty<-theme_bw(base_size=11)+theme(plot.title=element_text(face='bold'))
save<-function(n,p,w=11,h=7)ggsave(file.path(fig,paste0('05_',n,'.png')),
                                   p,width=w,height=h,dpi=300,bg='white')
save('annual_crps_contributions',ggplot(annual,aes(year,mean_delta_crps,colour=method))+
       geom_hline(yintercept=0,linetype='dashed')+geom_line()+geom_point()+
       labs(title='Which years drive postprocessing success or failure?',
            subtitle='Five-region mean per year; negative values favour correction',
            x='Held-out year',y='Adjusted minus raw CRPS (mm)')+sty)
save('rainfall_regime_sensitivity',ggplot(regime,aes(rainfall_group,mean_delta_crps,fill=method))+
       geom_hline(yintercept=0,linetype='dashed')+geom_col(position='dodge')+
       facet_wrap(~region)+labs(title='Calibration outcomes across observed rainfall thirds',
                                subtitle='Descriptive, selected by observed outcomes; not a prospective regime model',
                                x='Observed rainfall rank within region',y='Mean CRPS difference (mm)')+sty,13,8)
save('bias_spread_error',ggplot(d,aes(sd_mm,error_mm,colour=region))+
       geom_hline(yintercept=0,linetype='dashed')+geom_point(size=2.5)+
       labs(title='Forecast error and ensemble spread are different problems',
            subtitle='Negative error means wet-biased ensemble mean',
            x='Ensemble member standard deviation (mm)',
            y='Observation minus ensemble mean (mm)')+sty)
save('single_year_influence',ggplot(influence,aes(excluded_year,mean_delta_crps,colour=method))+
       geom_hline(yintercept=0,linetype='dashed')+geom_line()+geom_point()+
       facet_wrap(~panel,scales='free_y')+
       labs(title='Sensitivity to removing one verification year',
            subtitle='Diagnostic of existing out-of-year scores; not a refit',
            x='Excluded year',y='Mean CRPS difference excluding year (mm)')+sty)
cat('\nCALIBRATION FAILURE AND RAINFALL REGIME AUDIT COMPLETE\n')
cat('Matched cases:',nrow(d),'\n')
cat('\nAnnual five-region contributions:\n');print(annual)
cat('\nData adequacy for extremes:\n');print(count)
cat('\nWARNING: 9 years per region; rainfall thirds are not rare extremes.\n')
cat('No claim of distributional calibration, extreme-tail improvement, or\n')
cat('novel predictive skill can be inferred from these diagnostics alone.\n')
