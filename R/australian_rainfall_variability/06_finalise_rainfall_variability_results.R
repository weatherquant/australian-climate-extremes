# 06_finalise_rainfall_variability_results.R
# Read-only publication diagnostics and figures. No refitting or downloads.
# Run from australian-climate-extremes project root.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
root <- 'australian_rainfall_variability'
tab <- file.path('tables',root);fig <- file.path('figures',root)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
read_required <- function(name) {p<-file.path(tab,name);if(!file.exists(p))stop('Missing: ',p);fread(p)}
series <- read_required('02_regional_seasonal_rainfall_1981_2018.csv')
post <- read_required('04_all_posterior_changes.csv')
rob <- read_required('05D_validated_posterior_changes.csv')
gates <- read_required('05D_validation_gates.csv')
if(nrow(gates)!=24L || !all(gates$passed))stop('05D validation incomplete')
if(anyDuplicated(series,by=c('region','season','season_year')))stop('Duplicate seasonal data')
if(any(!is.finite(series$rainfall_mm)))stop('Nonfinite rainfall')
if(anyDuplicated(post,by=c('region','season','model','metric')))stop('Duplicate posterior summaries')

# 1. All 16 time series: small multiples; descriptive raw data, no fitted line.
p <- ggplot(series,aes(season_year,rainfall_mm))+
  geom_line(colour='#32658a',linewidth=.45)+geom_point(size=.7,colour='#32658a')+
  facet_grid(region~season,scales='free_y')+
  labs(title='Australian regional seasonal rainfall, 1981–2018',
       subtitle='Fixed exploratory regions; DJF begins in 1982; no trend assumed',
       x='Season year',y='Regional seasonal rainfall (mm)')+theme_bw(base_size=10)
ggsave(file.path(fig,'06_regional_seasonal_series.png'),p,width=13,height=10,dpi=300)

# 2. Posterior forest plots from the validated original Gamma M3 series.
m3 <- post[model=='M3' & metric %in% c('mean_pct','cv_pct','sd_pct')]
if(nrow(m3)!=48L)stop('Expected 16 x 3 Gamma M3 posterior summaries')
m3[,series:=paste(region,season,sep=' / ')]
m3[,metric:=factor(metric,levels=c('mean_pct','cv_pct','sd_pct'),
                   labels=c('Mean rainfall','Coefficient of variation','Absolute standard deviation'))]
p <- ggplot(m3,aes(median,reorder(series,median)))+
  geom_vline(xintercept=0,linetype='dashed',colour='grey50')+
  geom_errorbarh(aes(xmin=lower95,xmax=upper95),height=.15,colour='#315f82')+
  geom_point(colour='#123f64',size=1.8)+facet_wrap(~metric,ncol=1,scales='free_x')+
  labs(title='Bayesian Gamma M3: change over the observational record',
       subtitle='Posterior median and 95% credible interval; exploratory regions overlap',
       x='Percentage change (%)',y=NULL)+theme_bw(base_size=10)
ggsave(file.path(fig,'06_gamma_m3_posterior_forest.png'),p,width=11,height=13,dpi=300)

# 3. Heatmap of CV change; deliberately retain uncertainty in annotations.
cv <- copy(post[model=='M3' & metric=='cv_pct'])
cv[,classification:=fifelse(lower95>0,'Increase supported',
                            fifelse(upper95<0,'Decrease supported','Unresolved'))]
p <- ggplot(cv,aes(season,region,fill=median))+
  geom_tile(colour='white',linewidth=1)+
  geom_text(aes(label=sprintf('%+.0f%%\n%s',median,
                              ifelse(classification=='Unresolved','uncertain','supported'))),size=3)+
  scale_fill_gradient2(low='#2166ac',mid='white',high='#b2182b',midpoint=0,
                       name='Median CV change (%)')+
  labs(title='Relative rainfall variability: changes remain uncertain',
       subtitle='Gamma M3; every 95% credible interval includes zero',x=NULL,y=NULL)+
  theme_minimal(base_size=11)
ggsave(file.path(fig,'06_cv_change_heatmap.png'),p,width=9,height=6,dpi=300)

# 4. Focused robustness figure: 4 series, Gamma/lognormal, three prior widths.
r <- rob[metric %in% c('mean_pct','cv_pct')]
r[,series:=paste(region,season,sep=' / ')]
r[,spec:=paste(likelihood,prior,sep=' / ')]
p <- ggplot(r,aes(median,spec,colour=likelihood))+
  geom_vline(xintercept=0,linetype='dashed',colour='grey60')+
  geom_errorbarh(aes(xmin=lower95,xmax=upper95),height=.18)+geom_point(size=1.5)+
  facet_grid(series~metric,scales='free_x')+
  labs(title='Sensitivity to likelihood and trend priors',
       subtitle='Corrected 05D fits only; posterior median and 95% credible interval',
       x='Percentage change (%)',y=NULL)+theme_bw(base_size=9)
ggsave(file.path(fig,'06_distribution_prior_sensitivity.png'),p,width=14,height=11,dpi=300)

# 5. Descriptive lag-1 autocorrelation and leave-one-year-out OLS slope
# diagnostics: NOT substitutes for Bayesian refitting or independent validation.
diagnostics <- series[,{
  z <- rainfall_mm;tt <- season_year
  fit <- lm(log(z)~tt)
  res <- residuals(fit)
  loo <- vapply(seq_along(z),function(i)coef(lm(log(z[-i])~tt[-i]))[2],numeric(1))
  .(n_years=.N,lag1_lograin=cor(log(z[-.N]),log(z[-1L])),
    lag1_residual=cor(res[-.N],res[-1L]),
    ols_log_slope=coef(fit)[2],loo_slope_min=min(loo),loo_slope_max=max(loo),
    loo_sign_stable=(min(loo)>0 || max(loo)<0))
},by=.(region,season)]
fwrite(diagnostics,file.path(tab,'06_temporal_and_influence_diagnostics.csv'))

# 6. Publication-oriented summary and gate; do not turn non-rejection into stability.
summary <- dcast(m3,region+season~metric,value.var=c('median','lower95','upper95'))
fwrite(summary,file.path(tab,'06_publication_posterior_summary.csv'))
cat('\nPUBLICATION FIGURES AND DIAGNOSTICS COMPLETE\n')
cat('Figures: 4 PNG files in ',fig,'\n',sep='')
cat('All 16 M3 CV intervals include zero: ',all(cv$lower95<=0 & cv$upper95>=0),'\n')
cat('Residual lag-1 correlation ranges: ',paste(round(range(diagnostics$lag1_residual),2),collapse=' to '),'\n')
cat('LOO OLS sign-stable series: ',sum(diagnostics$loo_sign_stable),' of ',nrow(diagnostics),'\n')
cat('These are diagnostics, not causal or trend significance tests.\n')
