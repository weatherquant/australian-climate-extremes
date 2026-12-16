# 07_analyse_drought_persistence_changes.R
# Historical AGCD v2 dry-season persistence, 1900-2018.
# Read-only inputs from script 06. No downloads or Bayesian claims.
# Fits binomial transition GLMs for 3 regions x 3 thresholds.
# Uses identical 1920-2018 cases for models A/B/C so comparisons are fair.
# Requires: data.table, ggplot2. Run from repository root.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})

root <- 'australian_drought_persistence'
tab <- file.path('tables',root)
fig <- file.path('figures',root)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
season_file <- file.path(tab,'06_regional_seasonal_rainfall_1900_2018.csv')
threshold_file <- file.path(tab,'06_fixed_seasonal_thresholds.csv')
if(!file.exists(season_file) || !file.exists(threshold_file))
  stop('Run script 06 first')

seasonal <- fread(season_file)
thresholds <- fread(threshold_file)
required <- c('region','season','season_year','sequence_id','rainfall_mm')
if(length(setdiff(required,names(seasonal))))stop('Unexpected seasonal schema')
if(anyDuplicated(seasonal,by=c('region','sequence_id')) ||
   any(!is.finite(seasonal$rainfall_mm)))stop('Invalid seasonal series')
if(anyDuplicated(thresholds,by=c('region','season','percentile')))stop('Duplicate thresholds')
setorder(seasonal,region,sequence_id)

# Prior 20 observations of the SAME season: a strictly pre-observation
# baseline. This measures a slow rainfall-level shift, not the current event.
# For a given year, no current/future rainfall enters the predictor.
seasonal[,prior20_mean_mm:=frollmean(shift(rainfall_mm),n=20L,
                                     align='right',fill=NA_real_),
         by=.(region,season)]
# For each season the first 20 years have no complete prior window.
# Retain the same eligible years across models and thresholds.
panel <- merge(seasonal,thresholds,by=c('region','season'),allow.cartesian=TRUE)
panel[,dry:=as.integer(rainfall_mm<threshold_mm)]
setorder(panel,region,percentile,sequence_id)
panel[,`:=`(previous_dry=shift(dry),
            previous_sequence=shift(sequence_id)),by=.(region,percentile)]
panel <- panel[!is.na(previous_dry) & !is.na(prior20_mean_mm)]
if(any(panel$sequence_id-panel$previous_sequence!=1L))stop('Nonconsecutive transition')
panel[,`:=`(season=factor(season,levels=c('DJF','MAM','JJA','SON')),
            time_scaled=(season_year-1920)/98,
            prior20_ratio=log(prior20_mean_mm/threshold_mm))]
if(any(!is.finite(panel$prior20_ratio)))stop('Invalid pre-observation rainfall baseline')
fwrite(panel,file.path(tab,'07_transition_model_panel.csv'))

# A: stationary first-order Markov dependence with season effects.
# B: changing dry frequency and a time-varying persistence contrast.
# C: B + prior-only rainfall baseline. Note that mean changes can also
# affect the definition of a dry season; this is adjustment, not causality.
forms <- list(
  A=dry~previous_dry+season,
  B=dry~previous_dry+season+time_scaled+previous_dry:time_scaled,
  C=dry~previous_dry+season+time_scaled+previous_dry:time_scaled+prior20_ratio
)

fits <- list();comparisons <- list();coefficients <- list();predictions <- list()
for(region_name in sort(unique(panel$region))) {
  for(q in sort(unique(panel$percentile))) {
    z <- panel[panel[['region']]==region_name & panel[['percentile']]==q]
    setorder(z,sequence_id)
    if(nrow(z)<300L || anyNA(z$dry) || anyNA(z$previous_dry))
      stop('Insufficient transition cases: ',region_name,' p',q)
    key <- sprintf('%s_p%02d',region_name,q)
    local_fits <- lapply(forms,function(f)glm(f,data=z,family=binomial()))
    for(model in names(local_fits)) {
      fit <- local_fits[[model]]
      if(!fit$converged || any(!is.finite(coef(fit))))
        stop('GLM failed or separation suspected: ',key,' ',model)
      fits[[paste(key,model,sep='_')]] <- fit
      sm <- summary(fit)$coefficients
      coefficients[[paste(key,model,sep='_')]] <- data.table(
        region=region_name,percentile=q,model=model,term=rownames(sm),
        estimate_logodds=sm[,1],standard_error=sm[,2],
        z_statistic=sm[,3],p_value_naive=sm[,4])
      comparisons[[paste(key,model,sep='_')]] <- data.table(
        region=region_name,percentile=q,model=model,n_transitions=nrow(z),
        n_dry_previous=sum(z$previous_dry),AIC=AIC(fit),BIC=BIC(fit),
        log_likelihood=as.numeric(logLik(fit)))
      # Standardised conditional predictions, averaging over the four seasons
      # and holding the prior baseline at the regional median for model C.
      nd <- CJ(season=factor(c('DJF','MAM','JJA','SON'),
                             levels=c('DJF','MAM','JJA','SON')),
               previous_dry=0:1,time_scaled=c(0,1))
      nd[,prior20_ratio:=median(z$prior20_ratio)]
      nd[,probability:=as.numeric(predict(fit,newdata=nd,type='response'))]
      pred <- nd[,.(probability=mean(probability)),by=.(previous_dry,time_scaled)]
      pred[,`:=`(region=region_name,percentile=q,model=model,
                 year=ifelse(time_scaled==0,1920L,2018L))]
      predictions[[paste(key,model,sep='_')]] <- pred
    }
  }
}
coefs <- rbindlist(coefficients)
compare <- rbindlist(comparisons)
pred <- rbindlist(predictions)
setorder(compare,region,percentile,model)
fwrite(coefs,file.path(tab,'07_transition_glm_coefficients.csv'))
fwrite(compare,file.path(tab,'07_transition_glm_model_comparison.csv'))
fwrite(pred,file.path(tab,'07_transition_glm_endpoint_probabilities.csv'))

# B's interaction describes change in dry-vs-wet conditional odds ratio.
# It is NOT directly a change in P(dry|previous dry), which also depends
# on the main time effect. Report both predicted probabilities.
interaction <- coefs[model %in% c('B','C') & term=='previous_dry:time_scaled',
                     .(region,percentile,model,interaction_log_odds=estimate_logodds,
                       naive_lower95=estimate_logodds-1.96*standard_error,
                       naive_upper95=estimate_logodds+1.96*standard_error,
                       naive_p=p_value_naive)]
fwrite(interaction,file.path(tab,'07_persistence_interaction_summary.csv'))

# Sensitivity plots; labels make explicit that standard GLM errors assume
# conditionally independent transitions, an assumption to be investigated.
p20 <- pred[percentile==20L & model %in% c('B','C')]
p20[,previous_state:=factor(previous_dry,levels=0:1,
                            labels=c('Previous season not dry','Previous season dry'))]
p <- ggplot(p20,aes(year,probability,colour=previous_state,group=previous_state))+
  geom_line(linewidth=.7)+geom_point(size=2)+
  facet_grid(region~model)+scale_x_continuous(breaks=c(1920,2018))+
  scale_y_continuous(limits=c(0,1))+
  labs(title='Modelled dry-season transition probabilities',
       subtitle='20th-percentile threshold; seasonal averaging; descriptive GLM endpoints',
       x='Year',y='P(current season dry)',colour='Prior state')+
  theme_bw(base_size=10)
ggsave(file.path(fig,'07_transition_endpoint_probabilities.png'),p,
       width=11,height=8,dpi=300)

# Preserve model objects for diagnostics; compact relative to source data.
saveRDS(fits,file.path(tab,'07_transition_glm_fits.rds'))
cat('\nDROUGHT PERSISTENCE TRANSITION ANALYSIS COMPLETE\n')
cat('Regional-threshold panels:',uniqueN(paste(compare$region,compare$percentile)),'\n')
cat('Models fitted:',nrow(compare),'\n')
cat('\nInteraction estimates (naive GLM intervals, NOT dependence-robust):\n')
print(interaction)
cat('\nAIC comparisons (lower is better; exploratory):\n')
print(dcast(compare,region+percentile~model,value.var='AIC'))
cat('\nIMPORTANT: No evidence of a trend is claimed from naive p-values alone.\n')
cat('Next: year-block uncertainty, alternative thresholds, mean-change sensitivity,\n')
cat('and station/network homogeneity checks before scientific conclusions.\n')
