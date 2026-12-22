# 03_diagnose_raw_ensemble_dispersion.R
# ACCESS-S2 March reference forecasts, 2010-2018. Diagnostic only.
# Run from the australian-climate-extremes.Rproj root.
# No downloads or source modifications. Packages: data.table, ggplot2.
# WA grid cell and five regional aggregates are separate analysis panels.
# Nine years are the independent temporal units; do not treat 54 cases as
# independent observations. Rank histograms are necessarily sparse.

suppressPackageStartupMessages({library(data.table);library(ggplot2)})
indir <- file.path('tables','agricultural_forecasting')
outdir <- file.path('tables','australian_ensemble_dispersion')
figdir <- file.path('figures','australian_ensemble_dispersion')
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
dir.create(figdir,recursive=TRUE,showWarnings=FALSE)

read_required <- function(n) {
  p <- file.path(indir,n)
  if(!file.exists(p))stop('Missing: ',p)
  fread(p)
}
wa <- read_required('access_s2_march_wa_ensemble_multiyear_v1.csv')
reg <- read_required('access_s2_regional_ensemble_multiyear_v2.csv')
wo <- read_required('access_s2_march_wa_annual_diagnostics_v1.csv')
ro <- read_required('access_s2_regional_annual_diagnostics_v1.csv')

# Explicit keys; do not conflate member label with initialization/member.
wa[,`:=`(region='WA_cell',reference_date=as.IDate(reference_date))]
reg[,`:=`(region=as.character(state_code),reference_date=as.IDate(reference_date))]
wo[,`:=`(region='WA_cell',reference_date=as.IDate(reference_date))]
ro[,`:=`(region=as.character(state_code),reference_date=as.IDate(reference_date))]
ensemble <- rbindlist(list(wa[,.(region,year,reference_date,initialisation,member,forecast_mm)],
                           reg[,.(region,year,reference_date,initialisation,member,forecast_mm)]))
obs <- rbindlist(list(wo[,.(region,year,reference_date,observed_mm,
                            ensemble_mean_saved=ensemble_mean_mm,n_members_saved=n_members)],
                      ro[,.(region,year,reference_date,observed_mm,
                            ensemble_mean_saved=ensemble_mean_mm,n_members_saved=n_members)]))
keys <- c('region','year','reference_date')
if(anyDuplicated(obs,by=keys))stop('Duplicate verifying observations by case key')
if(any(!is.finite(ensemble$forecast_mm)) || any(!is.finite(obs$observed_mm)))
  stop('Nonfinite forecast/observation values')
ensemble[,member_key:=paste(initialisation,member,sep='|')]
if(anyDuplicated(ensemble,by=c(keys,'member_key')))
  stop('Duplicate ensemble member trajectories within a case')
case <- ensemble[,.(n_members=.N,mean_mm=mean(forecast_mm),
                    sd_mm=sd(forecast_mm),variance_mm2=var(forecast_mm),
                    q10=unname(quantile(forecast_mm,.1,type=8)),
                    q25=unname(quantile(forecast_mm,.25,type=8)),
                    q75=unname(quantile(forecast_mm,.75,type=8)),
                    q90=unname(quantile(forecast_mm,.9,type=8)),
                    minimum=min(forecast_mm),maximum=max(forecast_mm)),by=keys]
if(any(case$n_members!=27L))stop('Not all cases contain 27 members')
joined <- merge(case,obs,by=keys,all.x=TRUE,sort=TRUE)
if(anyNA(joined$observed_mm))stop('Missing observation after join')
joined[,mean_difference_mm:=mean_mm-ensemble_mean_saved]
if(any(abs(joined$mean_difference_mm)>1e-4))
  stop('Ensemble means do not match saved diagnostics; check target period')
if(any(joined$n_members!=joined$n_members_saved))stop('Member-count mismatch')
joined[,`:=`(error_mm=observed_mm-mean_mm,
             squared_error_mm2=(observed_mm-mean_mm)^2,
             within_50=observed_mm>=q25 & observed_mm<=q75,
             within_80=observed_mm>=q10 & observed_mm<=q90,
             below_min=observed_mm<minimum,above_max=observed_mm>maximum)]
# Ranks 1..28, randomized for exact ties. Same seed on every run.
set.seed(3022026)
rankdata <- merge(ensemble,obs[,c(keys,'observed_mm'),with=FALSE],by=keys)
ranks <- rankdata[,{
  y <- observed_mm[1]
  less <- sum(forecast_mm<y)
  equal <- sum(forecast_mm==y)
  .(rank=less+sample.int(equal+1L,1L),ties=equal)
},by=keys]
joined <- merge(joined,ranks,by=keys)
fwrite(joined,file.path(outdir,'03_verified_case_dispersion.csv'))

# The finite-ensemble adjustment is a diagnostic for exchangeable members;
# lagged members may not be exchangeable or independent.
ssr <- function(z) {
  rmse <- sqrt(mean(z$squared_error_mm2))
  corrected_spread <- sqrt(mean((z$n_members+1)/z$n_members*z$variance_mm2))
  data.table(cases=nrow(z),rmse_mm=rmse,corrected_spread_mm=corrected_spread,
             spread_skill_ratio=if(rmse>0)corrected_spread/rmse else NA_real_,
             mean_error_mm=mean(z$error_mm),coverage50=mean(z$within_50),
             coverage80=mean(z$within_80),below_min=sum(z$below_min),
             above_max=sum(z$above_max))
}
by_region <- joined[,ssr(.SD),by=region]
pooled_regional <- ssr(joined[region!='WA_cell'])
pooled_regional[,region:='Five-region pooled (dependent)']
summary <- rbindlist(list(by_region,pooled_regional),fill=TRUE)
fwrite(summary,file.path(outdir,'03_dispersion_summary.csv'))

# Year-block bootstrap: resample whole years, preserving regional dependence.
# These intervals describe sampling sensitivity, not model/structural errors.
set.seed(3032026)
B <- 2000L
boot <- rbindlist(lapply(c('WA_cell','Five-region pooled'),function(g) {
  z <- if(g=='WA_cell')joined[region=='WA_cell'] else joined[region!='WA_cell']
  years <- sort(unique(z$year))
  vals <- replicate(B,{
    yy <- sample(years,length(years),replace=TRUE)
    zz <- rbindlist(lapply(yy,function(y)z[year==y]))
    ssr(zz)$spread_skill_ratio
  })
  data.table(panel=g,estimate=ssr(z)$spread_skill_ratio,
             lower95=unname(quantile(vals,.025,na.rm=TRUE)),
             upper95=unname(quantile(vals,.975,na.rm=TRUE)),years=length(years))
}))
fwrite(boot,file.path(outdir,'03_year_block_ssr_uncertainty.csv'))

plot_style <- theme_bw(base_size=11)+theme(plot.title=element_text(face='bold'))
savefig <- function(n,p,w=10,h=6)ggsave(file.path(figdir,paste0('03_',n,'.png')),
                                        plot=p,width=w,height=h,dpi=300,bg='white')
savefig('spread_vs_absolute_error',ggplot(joined,aes(sd_mm,abs(error_mm),colour=region))+
          geom_point(size=2.5)+geom_abline(slope=1,intercept=0,linetype='dashed')+
          labs(title='Ensemble spread versus absolute error',
               subtitle='Descriptive only: lagged ensemble members and nine verification years',
               x='Member standard deviation (mm)',y='Absolute ensemble-mean error (mm)')+plot_style)
savefig('rank_histogram',ggplot(joined,aes(rank))+
          geom_bar(fill='#28638a')+facet_wrap(~region,ncol=3)+
          scale_x_continuous(breaks=c(1,7,14,21,28))+
          labs(title='Observation ranks among 27 ensemble members',
               subtitle='Only nine years per region; histograms cannot establish calibration',
               x='Randomised rank (1 to 28)',y='Cases')+plot_style,12,7)
coverage <- melt(joined[,.(region,year,within_50,within_80)],
                 id.vars=c('region','year'),measure.vars=c('within_50','within_80'),
                 variable.name='interval',value.name='covered')
cover <- coverage[,.(observed_coverage=mean(covered)),by=.(region,interval)]
cover[,nominal:=ifelse(interval=='within_50',.5,.8)]
fwrite(cover,file.path(outdir,'03_interval_coverage.csv'))
savefig('interval_coverage',ggplot(cover,aes(nominal,observed_coverage,colour=region))+
          geom_abline(slope=1,intercept=0,linetype='dashed')+
          geom_point(size=3)+scale_x_continuous(breaks=c(.5,.8))+
          scale_y_continuous(limits=c(0,1))+
          labs(title='Nominal versus empirical interval coverage',
               subtitle='Quantile intervals from 27 members; sample is very small',
               x='Nominal central interval fraction',y='Observed fraction inside interval')+plot_style)
savefig('yearly_errors',ggplot(joined,aes(year,error_mm,colour=region))+
          geom_hline(yintercept=0,linetype='dashed')+geom_line()+geom_point()+
          labs(title='Ensemble-mean errors by year and region',
               subtitle='Shared climate years create dependence across regions',
               x='Year',y='Observation minus ensemble mean (mm)')+plot_style)

cat('\nRAW ENSEMBLE DISPERSION DIAGNOSTICS COMPLETE\n')
cat('Matched forecast cases:',nrow(joined),'\n')
cat('Maximum saved-mean discrepancy (mm):',max(abs(joined$mean_difference_mm)),'\n')
print(summary)
cat('\nYear-block spread-skill sensitivity:\n');print(boot)
cat('\nIMPORTANT: 9 years per region, correlated regional cases,\n')
cat('and time-lagged ensemble members. No calibration claim is warranted.\n')
cat('Outputs:',outdir,'and',figdir,'\n')
