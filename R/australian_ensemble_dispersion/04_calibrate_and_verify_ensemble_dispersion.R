# 04_calibrate_and_verify_ensemble_dispersion.R
# ACCESS-S2 2010-2018: honest, leave-one-year-out postprocessing comparison.
# Run from australian-climate-extremes.Rproj root. No new data/downloads.
# Requires data.table and ggplot2. Only writes to the new research stream.
# This small sample cannot validate rare-event tails or prove operational skill.

suppressPackageStartupMessages({library(data.table);library(ggplot2)})
indir <- file.path('tables','agricultural_forecasting')
out <- file.path('tables','australian_ensemble_dispersion')
fig <- file.path('figures','australian_ensemble_dispersion')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
readfile <- function(n) {p<-file.path(indir,n);if(!file.exists(p))stop('Missing ',p);fread(p)}
wa <- readfile('access_s2_march_wa_ensemble_multiyear_v1.csv')
rg <- readfile('access_s2_regional_ensemble_multiyear_v2.csv')
wo <- readfile('access_s2_march_wa_annual_diagnostics_v1.csv')
ro <- readfile('access_s2_regional_annual_diagnostics_v1.csv')
wa[,region:='WA_cell'];rg[,region:=as.character(state_code)]
wo[,region:='WA_cell'];ro[,region:=as.character(state_code)]
fc <- rbindlist(list(wa[,.(region,year,reference_date,initialisation,member,forecast_mm)],
                     rg[,.(region,year,reference_date,initialisation,member,forecast_mm)]))
ob <- rbindlist(list(wo[,.(region,year,reference_date,observed_mm,
                           saved_mean=ensemble_mean_mm,saved_n=n_members,clim_crps=crps_climatology_mm)],
                     ro[,.(region,year,reference_date,observed_mm,
                           saved_mean=ensemble_mean_mm,saved_n=n_members,clim_crps=crps_climatology_mm)]))
keys <- c('region','year','reference_date')
fc[,reference_date:=as.IDate(reference_date)]
ob[,reference_date:=as.IDate(reference_date)]
fc[,member_key:=paste(initialisation,member,sep='|')]
if(anyDuplicated(fc,by=c(keys,'member_key'))||anyDuplicated(ob,by=keys))
  stop('Duplicate forecast members or observation cases')
if(any(!is.finite(fc$forecast_mm))||any(!is.finite(ob$observed_mm)))stop('Nonfinite data')
if(any(fc$forecast_mm<0)||any(ob$observed_mm<0))stop('Negative rainfall')
case <- fc[,.(members=list(forecast_mm),n=.N,mean_fc=mean(forecast_mm),
              spread=sd(forecast_mm)),by=keys]
if(any(case$n!=27L))stop('Incomplete 27-member case')
case <- merge(case,ob,by=keys,all.x=TRUE)
if(anyNA(case$observed_mm)||any(case$saved_n!=27L)||
   any(abs(case$mean_fc-case$saved_mean)>1e-4))stop('Observation alignment failure')
if(!identical(sort(unique(case$year)),2010:2018))stop('Unexpected years')

# Ensemble CRPS is computed from member draws, not a Gaussian approximation.
crps_ensemble <- function(x,y) {
  mean(abs(x-y))-sum(abs(outer(x,x,'-')))/(2*length(x)^2)
}
# Shrinkage: bias and scale parameters estimated on training years only.
# Each region is calibrated separately. With 8 training years, avoid EMOS
# slope/shape fitting and do not optimize on the held-out observation.
# Bias adjustment uses a conservative 50% shrinkage of mean training error.
# Scale adjustment uses 50% shrinkage of estimated spread/RMSE ratio toward 1.
# This is a prespecified pedagogical comparison, not an optimal model.
fit_par <- function(z) {
  err <- z$observed_mm-z$mean_fc
  b <- .5*mean(err)
  rmse <- sqrt(mean(err^2))
  raw_spread <- sqrt(mean((z$n+1)/z$n*z$spread^2))
  target_scale <- if(raw_spread>0)rmse/raw_spread else 1
  scale <- .5+.5*target_scale
  scale <- max(.5,min(2,scale))
  list(bias=b,scale=scale,train_cases=nrow(z))
}
records <- vector('list',nrow(case)*4L);k<-0L
for(i in seq_len(nrow(case))) {
  z <- case[i]
  train <- case[region==z$region & year!=z$year]
  if(nrow(train)!=8L)stop('Expected 8 independent training years per region')
  pars <- fit_par(train)
  raw <- z$members[[1]]
  methods <- list(raw=raw,
                  bias_only=raw+pars$bias,
                  spread_only=z$mean_fc+(raw-z$mean_fc)*pars$scale,
                  bias_and_spread=z$mean_fc+pars$bias+(raw-z$mean_fc)*pars$scale)
  for(m in names(methods)) {
    v <- methods[[m]]
    # Nonnegative precipitation projection is applied consistently after
    # postprocessing; this can itself affect the mean and distribution.
    v <- pmax(v,0)
    k<-k+1L
    records[[k]] <- data.table(region=z$region,year=z$year,
                               method=m,crps=crps_ensemble(v,z$observed_mm),
                               observed_mm=z$observed_mm,ensemble_mean=mean(v),
                               ensemble_sd=sd(v),train_bias=pars$bias,train_scale=pars$scale,
                               cover50=as.integer(z$observed_mm>=quantile(v,.25,type=8) &&
                                                    z$observed_mm<=quantile(v,.75,type=8)),
                               cover80=as.integer(z$observed_mm>=quantile(v,.10,type=8) &&
                                                    z$observed_mm<=quantile(v,.90,type=8)),
                               climatology_crps=z$clim_crps)
  }
}
res <- rbindlist(records[seq_len(k)])
if(any(!is.finite(res$crps)))stop('Invalid CRPS')
fwrite(res,file.path(out,'04_crossvalidated_case_scores.csv'))

# Paired scores: negative delta means method improved over raw.
wide <- dcast(res,region+year~method,value.var='crps')
for(m in c('bias_only','spread_only','bias_and_spread'))
  wide[,paste0('delta_',m):=get(m)-raw]
fwrite(wide,file.path(out,'04_paired_crps_differences.csv'))
summary <- res[,.(cases=.N,mean_crps=mean(crps),
                  mean_climatology_crps=mean(climatology_crps),
                  mean_error=mean(observed_mm-ensemble_mean),
                  mean_spread=mean(ensemble_sd),coverage50=mean(cover50),
                  coverage80=mean(cover80)),by=.(region,method)]
fwrite(summary,file.path(out,'04_method_comparison_by_region.csv'))

# Aggregate by year before uncertainty estimation, preserving five-region
# dependence. WA_cell is not included in the five-region pooled estimate.
set.seed(4042026)
B<-3000L
unc <- rbindlist(lapply(c('Five-region pooled','WA_cell'),function(panel) {
  z <- if(panel=='WA_cell')wide[region=='WA_cell'] else wide[region!='WA_cell']
  z <- z[,lapply(.SD,mean),by=year,.SDcols=paste0('delta_',c('bias_only','spread_only','bias_and_spread'))]
  rbindlist(lapply(setdiff(names(z),'year'),function(col) {
    x <- z[[col]]
    draws <- replicate(B,mean(sample(x,length(x),replace=TRUE)))
    data.table(panel=panel,method=sub('^delta_','',col),years=length(x),
               mean_delta_crps=mean(x),lower95=unname(quantile(draws,.025)),
               upper95=unname(quantile(draws,.975)),
               years_improved=sum(x<0),years_worsened=sum(x>0))
  }))
}))
fwrite(unc,file.path(out,'04_year_block_uncertainty.csv'))

# Honest baseline check: compare raw and adjusted CRPS with saved
# climatology scores, but note climatology construction may use different
# training windows and is not independently re-estimated here.
bench <- res[,.(mean_crps=mean(crps),mean_climatology_crps=mean(climatology_crps),
                difference_vs_saved_climatology=mean(crps-climatology_crps)),
             by=.(method,panel=ifelse(region=='WA_cell','WA_cell','Five-region pooled'))]
fwrite(bench,file.path(out,'04_climatology_comparison_caveated.csv'))

sty <- theme_bw(base_size=11)+theme(plot.title=element_text(face='bold'))
savefig <- function(n,p)ggsave(file.path(fig,paste0('04_',n,'.png')),
                               p,width=11,height=7,dpi=300,bg='white')
savefig('crps_by_region',ggplot(summary,aes(method,mean_crps,fill=method))+
          geom_col()+facet_wrap(~region,scales='free_y')+
          labs(title='Out-of-year ensemble calibration: CRPS by region',
               subtitle='Eight training years per held-out year; lower is better',
               x=NULL,y='Mean CRPS (mm)')+sty+theme(legend.position='none',
                                                    axis.text.x=element_text(angle=35,hjust=1)))
savefig('paired_crps_uncertainty',ggplot(unc,aes(method,mean_delta_crps,colour=method))+
          geom_hline(yintercept=0,linetype='dashed')+
          geom_errorbar(aes(ymin=lower95,ymax=upper95),width=.12)+geom_point(size=3)+
          facet_wrap(~panel)+labs(title='Change in CRPS versus raw ensemble',
                                  subtitle='Year-block bootstrap; negative favours adjustment; only nine years',
                                  x=NULL,y='Adjusted minus raw mean CRPS (mm)')+sty+theme(legend.position='none'))
savefig('coverage_comparison',ggplot(summary,aes(method,coverage80,fill=method))+
          geom_col()+geom_hline(yintercept=.8,linetype='dashed')+
          facet_wrap(~region)+scale_y_continuous(limits=c(0,1))+
          labs(title='Empirical coverage of central 80% intervals',
               subtitle='Dashed: nominal 80%; each region has just nine verifying years',
               x=NULL,y='Observed coverage')+sty+theme(legend.position='none',
                                                       axis.text.x=element_text(angle=35,hjust=1)))
cat('\nCROSS-VALIDATED ENSEMBLE CALIBRATION COMPLETE\n')
cat('Cases:',nrow(case),' Years:',uniqueN(case$year),'\n')
cat('\nPaired CRPS differences (negative = improvement):\n');print(unc)
cat('\nAgainst saved climatology (not refitted):\n');print(bench)
cat('\nIMPORTANT: 8 training years per region. These are exploratory\n')
cat('shrinkage adjustments, not validated operational postprocessing.\n')
cat('No claim of improved tail calibration or forecast value is justified.\n')
