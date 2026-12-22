# 07_validate_distributional_comparisons.R
# ACCESS-S2 March-target seasonal/subseasonal hindcast case study, 2010-2018.
# NOT short-range weather, flood or streamflow verification.
# Run from australian-climate-extremes.Rproj root. No downloads or source edits.
# Requires data.table, ggplot2. All outputs under australian_ensemble_dispersion.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
input <- file.path('tables','agricultural_forecasting')
out <- file.path('tables','australian_ensemble_dispersion')
fig <- file.path('figures','australian_ensemble_dispersion')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
read_in <- function(n) {p<-file.path(input,n);if(!file.exists(p))stop('Missing: ',p);fread(p)}
wa<-read_in('access_s2_march_wa_ensemble_multiyear_v1.csv')
rg<-read_in('access_s2_regional_ensemble_multiyear_v2.csv')
wo<-read_in('access_s2_march_wa_annual_diagnostics_v1.csv')
ro<-read_in('access_s2_regional_annual_diagnostics_v1.csv')
wa[,region:='WA_cell'];rg[,region:=state_code]
wo[,region:='WA_cell'];ro[,region:=state_code]
f<-rbindlist(list(wa[,.(region,year,reference_date,initialisation,member,forecast_mm)],
                  rg[,.(region,year,reference_date,initialisation,member,forecast_mm)]))
o<-rbindlist(list(wo[,.(region,year,reference_date,observed_mm,saved_mean=ensemble_mean_mm,
                        saved_crps=crps_access_mm,clim_crps=crps_climatology_mm)],
                  ro[,.(region,year,reference_date,observed_mm,saved_mean=ensemble_mean_mm,
                        saved_crps=crps_access_mm,clim_crps=crps_climatology_mm)]))
keys<-c('region','year','reference_date')
f[,reference_date:=as.IDate(reference_date)]
o[,reference_date:=as.IDate(reference_date)]
f[,member_key:=paste(initialisation,member,sep='|')]
if(anyDuplicated(f,by=c(keys,'member_key'))||anyDuplicated(o,by=keys))stop('Duplicate case keys')
if(any(!is.finite(f$forecast_mm))||any(!is.finite(o$observed_mm)))stop('Invalid values')
cases<-f[,.(values=list(forecast_mm),n=.N,mu=mean(forecast_mm),spread=sd(forecast_mm)),by=keys]
cases<-merge(cases,o,by=keys,all.x=TRUE)
if(nrow(cases)!=54L||any(cases$n!=27L)||anyNA(cases$observed_mm)||
   any(abs(cases$mu-cases$saved_mean)>1e-4))stop('Forecast/observation mismatch')

# Independent raw CRPS formula, compared against previously saved CRPS.
crps_emp <- function(x,y)mean(abs(x-y))-sum(abs(outer(x,x,'-')))/(2*length(x)^2)
cases[,raw_crps:=mapply(crps_emp,values,observed_mm)]
cases[,saved_crps_difference:=raw_crps-saved_crps]
check<-cases[,.(max_abs_difference=max(abs(saved_crps_difference)),
                mean_difference=mean(saved_crps_difference)),by=region]
fwrite(check,file.path(out,'07_raw_crps_integrity.csv'))
cat('Maximum raw CRPS discrepancy:',max(abs(cases$saved_crps_difference)),'\n')
if(max(abs(cases$saved_crps_difference))>1e-4)
  stop('Raw CRPS differs from saved results: inspect definitions before proceeding')

# Reproduce script 06 simplified distributions independently and compare
# their CRPS with saved results. This is a numerical audit, not an EMOS refit.
u<-(seq_len(5000)-.5)/5000
score_q<-function(q,y){d<-y-q;mean(2*d*(u-as.numeric(d<0)))}
fit<-function(z){e<-z$observed_mm-z$mu
list(bias=.5*mean(e),v=max(1,.5*mean(e^2)+.5*mean(z$spread^2)))}
score_rows<-list();n<-0L
for(i in seq_len(nrow(cases))){
  z<-cases[i]
  for(scope in c('regional','pooled')){
    if(scope=='pooled' && z$region=='WA_cell')next
    train<-if(scope=='regional')cases[region==z$region & year!=z$year] else
      cases[region!='WA_cell' & year!=z$year]
    if(nrow(train)!=(if(scope=='regional')8L else 40L))stop('Wrong fold size')
    p<-fit(train); m<-max(.01,z$mu+p$bias);v<-max(1,.5*p$v+.5*z$spread^2)
    qg<-qgamma(u,shape=max(.05,m^2/v),scale=v/m)
    qc<-pmax(0,qnorm(u,mean=m,sd=sqrt(v)))
    for(method in c('gamma','censored_normal')){
      q<-if(method=='gamma')qg else qc
      n<-n+1L
      score_rows[[n]]<-data.table(region=z$region,year=z$year,scope=scope,
                                  method=method,recomputed_crps=score_q(q,z$observed_mm),
                                  pit=if(method=='gamma')pgamma(z$observed_mm,shape=max(.05,m^2/v),scale=v/m)
                                  else pnorm(z$observed_mm,mean=m,sd=sqrt(v)),
                                  # A randomized PIT is needed for the censored-normal atom at zero.
                                  atom_at_zero=if(method=='censored_normal')pnorm(0,mean=m,sd=sqrt(v)) else 0)
    }
  }
}
recomputed<-rbindlist(score_rows)
saved_path<-file.path(out,'06_distributional_case_scores.csv')
if(!file.exists(saved_path))stop('Run script 06 first')
saved<-fread(saved_path)
audit<-merge(recomputed,saved[,.(region,year,scope,method,saved_crps=crps)],
             by=c('region','year','scope','method'),all=TRUE)
if(anyNA(audit$saved_crps)||anyNA(audit$recomputed_crps))stop('Script 06 rows do not align')
audit[,difference:=recomputed_crps-saved_crps]
fwrite(audit,file.path(out,'07_distributional_numerical_audit.csv'))
if(max(abs(audit$difference))>1e-6)stop('Distributional CRPS numerical disagreement')

# Paired gamma vs censored-normal, by whole year, not region-case.
paired<-dcast(saved,region+year+scope~method,value.var='crps')
paired[,gamma_minus_censored:=gamma-censored_normal]
annual<-paired[,.(gamma_minus_censored=mean(gamma_minus_censored)),
               by=.(year,scope,panel=ifelse(region=='WA_cell','WA_cell','Five-region pooled'))]
set.seed(7072026)
comparison<-annual[,{
  x<-gamma_minus_censored
  boot<-replicate(3000,mean(sample(x,length(x),replace=TRUE)))
  .(years=.N,mean_gamma_minus_censored=mean(x),
    lower95=unname(quantile(boot,.025)),upper95=unname(quantile(boot,.975)),
    years_gamma_better=sum(x<0))
},by=.(scope,panel)]
fwrite(comparison,file.path(out,'07_gamma_vs_censored_paired.csv'))

# Forward-only sensitivity. No future observations in calibration.
# Minimum 3 past years; evaluation years 2013-2018 only.
forward<-list();k<-0L
for(i in seq_len(nrow(cases))){
  z<-cases[i]
  if(z$year<2013L)next
  for(scope in c('regional','pooled')){
    if(scope=='pooled' && z$region=='WA_cell')next
    train<-if(scope=='regional')cases[region==z$region & year<z$year] else
      cases[region!='WA_cell' & year<z$year]
    if(uniqueN(train$year)<3L)next
    p<-fit(train);m<-max(.01,z$mu+p$bias);v<-max(1,.5*p$v+.5*z$spread^2)
    qg<-qgamma(u,shape=max(.05,m^2/v),scale=v/m)
    qc<-pmax(0,qnorm(u,mean=m,sd=sqrt(v)))
    for(method in c('gamma','censored_normal')){
      q<-if(method=='gamma')qg else qc
      k<-k+1L
      forward[[k]]<-data.table(region=z$region,year=z$year,scope=scope,
                               method=method,train_years=uniqueN(train$year),
                               crps=score_q(q,z$observed_mm),raw_crps=z$raw_crps,
                               climatology_saved=z$clim_crps)
    }
  }
}
forward<-rbindlist(forward)
forward[,delta_raw:=crps-raw_crps]
fwrite(forward,file.path(out,'07_forward_only_case_scores.csv'))
forward_summary<-forward[,.(cases=.N,years=uniqueN(year),mean_delta_raw=mean(delta_raw),
                            mean_crps=mean(crps),mean_raw_crps=mean(raw_crps),
                            mean_saved_climatology=mean(climatology_saved)),
                         by=.(scope,method,panel=ifelse(region=='WA_cell','WA_cell','Five-region pooled'))]
fwrite(forward_summary,file.path(out,'07_forward_only_summary.csv'))

# Benchmark provenance gate: saved climatology not independently reconstructed.
provenance<-data.table(check=c('Forecast accumulation window',
                               'Saved climatology training chronology','Independent operational forecast availability',
                               'Rare-tail sample adequacy'),status='NOT VERIFIED',
                       consequence=c('Do not generalise to other forecast horizons',
                                     'Saved climatology comparisons remain descriptive',
                                     'LOYO hindcast tests are not operational verification',
                                     'No claims about extreme-rainfall tail reliability'))
fwrite(provenance,file.path(out,'07_publication_gates.csv'))

sty<-theme_bw(base_size=11)+theme(plot.title=element_text(face='bold'))
p<-ggplot(forward_summary,aes(interaction(scope,method),mean_delta_raw,fill=method))+
  geom_hline(yintercept=0,linetype='dashed')+geom_col()+facet_wrap(~panel,scales='free_y')+
  labs(title='Forward-only distributional performance, 2013-2018',
       subtitle='Only prior years used for calibration; negative values favour distributional forecast',
       x='Scope and distribution',y='Mean CRPS minus raw ensemble (mm)')+sty+
  theme(axis.text.x=element_text(angle=30,hjust=1))
ggsave(file.path(fig,'07_forward_only_crps.png'),p,width=11,height=7,dpi=300)
p<-ggplot(comparison,aes(interaction(scope,panel),mean_gamma_minus_censored))+
  geom_hline(yintercept=0,linetype='dashed')+
  geom_errorbar(aes(ymin=lower95,ymax=upper95),width=.15)+geom_point(size=3)+
  labs(title='Gamma versus censored Gaussian: paired CRPS',
       subtitle='Negative favours gamma; 9-year block-bootstrap sensitivity',
       x=NULL,y='Gamma minus censored-normal CRPS (mm)')+sty+
  theme(axis.text.x=element_text(angle=25,hjust=1))
ggsave(file.path(fig,'07_gamma_vs_censored.png'),p,width=11,height=6,dpi=300)
cat('\nDISTRIBUTIONAL VALIDATION COMPLETE\n')
cat('Maximum numerical discrepancy:',max(abs(audit$difference)),'\n')
cat('\nGamma vs censored Gaussian:\n');print(comparison)
cat('\nForward-only evaluation:\n');print(forward_summary)
cat('\nPUBLICATION GATES remain unverified; see 07_publication_gates.csv\n')
cat('This is ACCESS-S2 March-target long-range hindcast analysis, NOT short-term forecasts.\n')
