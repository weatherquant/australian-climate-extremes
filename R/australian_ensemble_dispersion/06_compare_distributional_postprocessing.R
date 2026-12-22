# 06_compare_distributional_postprocessing.R
# ACCESS-S2 rainfall: parsimonious distributional postprocessing, LOYO.
# Existing australian-climate-extremes.Rproj; no downloads or new packages.
# Requires data.table, ggplot2. Only writes to ensemble_dispersion folders.
# All parameters are estimated from training years; held-out year is never fit.
# 2010-2018 is too short for rare-tail claims or operational deployment.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
indir <- file.path('tables','agricultural_forecasting')
out <- file.path('tables','australian_ensemble_dispersion')
fig <- file.path('figures','australian_ensemble_dispersion')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
readreq <- function(n){p<-file.path(indir,n);if(!file.exists(p))stop('Missing: ',p);fread(p)}
wa<-readreq('access_s2_march_wa_ensemble_multiyear_v1.csv')
rg<-readreq('access_s2_regional_ensemble_multiyear_v2.csv')
wo<-readreq('access_s2_march_wa_annual_diagnostics_v1.csv')
ro<-readreq('access_s2_regional_annual_diagnostics_v1.csv')
wa[,region:='WA_cell'];rg[,region:=as.character(state_code)]
wo[,region:='WA_cell'];ro[,region:=as.character(state_code)]
fc<-rbindlist(list(wa[,.(region,year,reference_date,initialisation,member,forecast_mm)],
                   rg[,.(region,year,reference_date,initialisation,member,forecast_mm)]))
ob<-rbindlist(list(wo[,.(region,year,reference_date,observed_mm,
                         saved_mean=ensemble_mean_mm,saved_n=n_members,clim_crps=crps_climatology_mm)],
                   ro[,.(region,year,reference_date,observed_mm,
                         saved_mean=ensemble_mean_mm,saved_n=n_members,clim_crps=crps_climatology_mm)]))
keys<-c('region','year','reference_date')
fc[,reference_date:=as.IDate(reference_date)]
ob[,reference_date:=as.IDate(reference_date)]
fc[,member_key:=paste(initialisation,member,sep='|')]
if(anyDuplicated(fc,by=c(keys,'member_key'))||anyDuplicated(ob,by=keys))stop('Duplicate keys')
if(any(!is.finite(fc$forecast_mm))||any(!is.finite(ob$observed_mm))||
   any(fc$forecast_mm<0)||any(ob$observed_mm<0))stop('Invalid rainfall')
cases<-fc[,.(values=list(forecast_mm),n=.N,mu=mean(forecast_mm),
             spread=sd(forecast_mm)),by=keys]
cases<-merge(cases,ob,by=keys,all.x=TRUE)
if(nrow(cases)!=54L||any(cases$n!=27L)||anyNA(cases$observed_mm)||
   any(abs(cases$mu-cases$saved_mean)>1e-4))stop('Case alignment failure')

# Low-dimensional predictive families: fitted training residual location
# and variance; ensemble spread enters only through a fixed shrinkage mix.
# These are gamma/censored-normal analogues, NOT full fitted EMOS.
# Separate regional and pooled calibration. Pooled excludes WA_cell.
# For each fold, 8 training years (40 cases pooled or 8 regional).
# Fixed shrinkage regularisation avoids choosing complexity after seeing scores.
fit <- function(z){
  err<-z$observed_mm-z$mu
  bias<-0.5*mean(err)
  rmse2<-mean(err^2)
  spread2<-mean(z$spread^2)
  # 50:50 regularised blend between empirical error scale and ensemble spread.
  v<-max(1,0.5*rmse2+0.5*spread2)
  list(bias=bias,variance=v)
}
# Deterministic numerical integration for CRPS using quantile grid:
# CRPS(F,y) = 2 integral_0^1 rho_u(y-Q(u)) du.
# Midpoint integration over 5000 quantiles; no random Monte Carlo noise.
ugrid<-(seq_len(5000)-.5)/5000
crps_q<-function(q,y){
  diff<-y-q
  mean(2*diff*(ugrid-as.numeric(diff<0)))
}
crps_emp<-function(x,y)mean(abs(x-y))-mean(abs(outer(x,x,'-')))/2
# Censored normal X=max(0,Z), Z Gaussian.
q_cens<-function(mu,sd)pmax(0,qnorm(ugrid,mean=mu,sd=sd))
# Gamma with mean mu and variance v.
q_gamma<-function(mu,v){shape<-max(.05,mu^2/v);scale<-v/mu;
qgamma(ugrid,shape=shape,scale=scale)}

scores<-vector('list',54L*5L);k<-0L
for(i in seq_len(nrow(cases))){
  z<-cases[i]
  for(scope in c('regional','pooled')){
    train<-if(scope=='regional')cases[region==z$region & year!=z$year] else
      cases[region!='WA_cell' & year!=z$year]
    if(scope=='pooled' && z$region=='WA_cell')next
    if(nrow(train)!=(if(scope=='regional')8L else 40L))stop('Training fold size wrong')
    pars<-fit(train)
    m<-max(.01,z$mu+pars$bias)
    # Predictive scale combines trained residual variance and case-specific
    # spread. Variance floor prevents degenerate fits.
    v<-max(1,.5*pars$variance+.5*z$spread^2)
    models<-list(gamma=q_gamma(m,v),censored_normal=q_cens(m,sqrt(v)))
    for(model in names(models)){
      q<-models[[model]]
      k<-k+1L
      scores[[k]]<-data.table(region=z$region,year=z$year,scope=scope,
                              method=model,crps=crps_q(q,z$observed_mm),
                              cover80=as.integer(z$observed_mm>=quantile(q,.1,type=1) &&
                                                   z$observed_mm<=quantile(q,.9,type=1)),
                              predictive_mean=mean(q),predictive_sd=sd(q),
                              observed_mm=z$observed_mm,climatology_crps=z$clim_crps)
    }
  }
}
result<-rbindlist(scores[seq_len(k)])
raw<-cases[,.(raw_crps=crps_emp(values[[1]],observed_mm[1]),
              climatology_crps=clim_crps[1]),by=.(region,year)]
result<-merge(result,raw[,.(region,year,raw_crps)],by=c('region','year'))
result[,delta_crps:=crps-raw_crps]
if(any(!is.finite(result$crps)))stop('Nonfinite distributional scores')
fwrite(result,file.path(out,'06_distributional_case_scores.csv'))
summary<-result[,.(cases=.N,mean_crps=mean(crps),mean_raw_crps=mean(raw_crps),
                   mean_delta_crps=mean(delta_crps),coverage80=mean(cover80)),
                by=.(scope,method,panel=ifelse(region=='WA_cell','WA_cell','Five-region pooled'))]
fwrite(summary,file.path(out,'06_distributional_summary.csv'))

# Paired uncertainty: one resampled unit is a whole year, not a region.
set.seed(6062026)
B<-3000L
annual<-result[,.(delta_crps=mean(delta_crps)),
               by=.(year,scope,method,panel=ifelse(region=='WA_cell','WA_cell','Five-region pooled'))]
unc<-annual[,{
  x<-delta_crps
  boot<-replicate(B,mean(sample(x,length(x),replace=TRUE)))
  .(years=.N,mean_delta_crps=mean(x),
    lower95=unname(quantile(boot,.025)),upper95=unname(quantile(boot,.975)),
    years_improved=sum(x<0),years_worsened=sum(x>0))
},by=.(scope,method,panel)]
fwrite(unc,file.path(out,'06_distributional_year_block_uncertainty.csv'))

# Compare with prior method on identical held-out cases; no selection.
oldpath<-file.path(out,'04_crossvalidated_case_scores.csv')
if(file.exists(oldpath)){
  old<-fread(oldpath)
  oldsummary<-old[,.(mean_crps=mean(crps)),by=.(method,
                                                panel=ifelse(region=='WA_cell','WA_cell','Five-region pooled'))]
  fwrite(oldsummary,file.path(out,'06_previous_method_reference.csv'))
}
sty<-theme_bw(base_size=11)+theme(plot.title=element_text(face='bold'))
p<-ggplot(summary,aes(interaction(scope,method,sep=': '),mean_delta_crps,fill=method))+
  geom_hline(yintercept=0,linetype='dashed')+geom_col()+facet_wrap(~panel,scales='free_y')+
  labs(title='Distributional postprocessing versus raw ACCESS-S2',
       subtitle='Leave-one-year-out; negative CRPS difference is better',
       x='Training scope and predictive family',y='Mean CRPS difference (mm)')+sty+
  theme(axis.text.x=element_text(angle=35,hjust=1))
ggsave(file.path(fig,'06_distributional_crps_comparison.png'),p,width=12,height=7,dpi=300)
p<-ggplot(unc,aes(interaction(scope,method,sep=': '),mean_delta_crps,colour=method))+
  geom_hline(yintercept=0,linetype='dashed')+
  geom_errorbar(aes(ymin=lower95,ymax=upper95),width=.12)+geom_point(size=3)+
  facet_wrap(~panel,scales='free_y')+
  labs(title='Uncertainty in distributional CRPS differences',
       subtitle='Year-block bootstrap; only nine years; no extreme-tail inference',
       x=NULL,y='Mean adjusted minus raw CRPS (mm)')+sty+
  theme(axis.text.x=element_text(angle=35,hjust=1))
ggsave(file.path(fig,'06_distributional_uncertainty.png'),p,width=12,height=7,dpi=300)
cat('\nDISTRIBUTIONAL POSTPROCESSING COMPARISON COMPLETE\n')
cat('Cases:',nrow(cases),'Years:',uniqueN(cases$year),'\n')
print(summary)
cat('\nYear-block uncertainty:\n');print(unc)
cat('\nWARNING: simplified regularised distributional analogues, not full EMOS.\n')
cat('No claim of operational benefit, tail skill, or universal calibration.\n')
