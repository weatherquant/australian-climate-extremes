# 10_validate_reinsurance_scenario_uncertainty.R
# Final uncertainty and influence audit for ICA recovery-amplification scenarios.
# Run from australian-climate-extremes project root in RStudio.
# Packages: data.table, ggplot2. No downloads or ICA event-level exports.
# Uses paired simulations from script 09. Scenario results are NOT premiums.
# Cyclone seasonality is an established physical fact, NOT a novel finding.

suppressPackageStartupMessages({library(data.table);library(ggplot2)})
root <- 'australian_catastrophe_reinsurance'
tab <- file.path('tables',root);fig <- file.path('figures',root)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
required_file <- function(x) {
  p <- file.path(tab,x)
  if(!file.exists(p))stop('Missing prerequisite: ',p)
  p
}
sim <- fread(required_file('09_scenario_simulation_draws.csv'))
assumptions <- fread(required_file('09_model_assumptions_and_limitations.csv'))
source <- fread(required_file('02_ica_event_records_LOCAL_RESTRICTED.csv'),
                na.strings=c('','NA'))
required <- c('replicate','tau_days','alpha','timing','annual_loss',
              'layer_payment','base_loss','n_events')
if(length(setdiff(required,names(sim))))stop('Unexpected script 09 simulation schema')
if(anyDuplicated(sim,by=c('replicate','tau_days','alpha','timing')))
  stop('Duplicate paired simulation records')
if(!setequal(sim$timing,c('observed_timing','random_within_month')))
  stop('Unexpected timing scenarios')
if(any(!is.finite(sim$annual_loss))||any(!is.finite(sim$layer_payment)))
  stop('Nonfinite simulated loss')

# Paired differences: proper MC standard error for the MEAN (not percentiles
# of annual differences). Paired bootstrap over 3000 simulated years is
# conditional MC uncertainty, not parameter or historical-sampling uncertainty.
wide <- dcast(sim,replicate+tau_days+alpha~timing,
              value.var=c('annual_loss','layer_payment','base_loss','n_events'))
wide[,`:=`(delta_loss=annual_loss_observed_timing-annual_loss_random_within_month,
           delta_layer=layer_payment_observed_timing-layer_payment_random_within_month)]
if(any(wide$base_loss_observed_timing!=wide$base_loss_random_within_month)||
   any(wide$n_events_observed_timing!=wide$n_events_random_within_month))
  stop('Paired scenarios do not preserve counts and base losses')
if(any(abs(wide[alpha==0]$delta_loss)>1e-6)||
   any(abs(wide[alpha==0]$delta_layer)>1e-6))
  stop('Timing invariance at zero amplification failed')

B_boot <- 2000L
set.seed(10102026)
mean_ci <- function(x) {
  n <- length(x)
  boot <- replicate(B_boot,mean(x[sample.int(n,n,replace=TRUE)]))
  c(mean=mean(x),mc_se=sd(x)/sqrt(n),
    lower95=unname(quantile(boot,.025)),upper95=unname(quantile(boot,.975)))
}
paired_results <- wide[,{
  a <- mean_ci(delta_loss);b <- mean_ci(delta_layer)
  .(n=.N,mean_delta_loss=a['mean'],mc_se_loss=a['mc_se'],
    boot_lower95_loss=a['lower95'],boot_upper95_loss=a['upper95'],
    mean_delta_layer=b['mean'],mc_se_layer=b['mc_se'],
    boot_lower95_layer=b['lower95'],boot_upper95_layer=b['upper95'])
},by=.(tau_days,alpha)]
fwrite(paired_results,file.path(tab,'10_paired_mean_uncertainty.csv'))

# Influence diagnostics for simulated annual differences. Report whether
# the largest 1% of |paired difference| dominates the estimated mean.
influence <- wide[,{
  n <- .N
  cutoff <- unname(quantile(abs(delta_layer),.99))
  keep <- abs(delta_layer)<cutoff
  .(n=n,mean_all=mean(delta_layer),
    mean_excluding_largest_abs_1pct=if(any(keep))mean(delta_layer[keep])else NA_real_,
    largest_abs_delta=max(abs(delta_layer)),
    positive_fraction=mean(delta_layer>0))
},by=.(tau_days,alpha)]
fwrite(influence,file.path(tab,'10_simulation_influence.csv'))

# Empirical sensitivity to calibration periods, WITHOUT making new losses
# up. This describes observed positive-loss availability and concentration.
source[,start_date:=as.Date(start_date)]
source[,year:=as.integer(format(start_date,'%Y'))]
source <- source[!is.na(start_date)&year>=1968L&year<=2025L&
                   weather_review_class=='WEATHER_CANDIDATE']
source[,peril:=fcase(grepl('cyclon',type,ignore.case=TRUE),'Cyclone',
                     grepl('flood',type,ignore.case=TRUE),'Flood',
                     grepl('bushfire',type,ignore.case=TRUE),'Bushfire',
                     grepl('hail',type,ignore.case=TRUE),'Hail',
                     grepl('storm',type,ignore.case=TRUE),'Storm',default='Other')]
source[,loss_known:=is.finite(normalised_loss_2022_numeric)&
         normalised_loss_2022_numeric>=0]
source[,positive:=loss_known&normalised_loss_2022_numeric>0]
periods <- list('1990-2025'=1990:2025,'2000-2025'=2000:2025,
                '2010-2025'=2010:2025)
period_sensitivity <- rbindlist(lapply(names(periods),function(nm) {
  z <- source[peril!='Cyclone'&year %in% periods[[nm]]]
  v <- z$normalised_loss_2022_numeric[z$positive]
  data.table(period=nm,events=nrow(z),known=sum(z$loss_known),
             positive=sum(z$positive),completeness=mean(z$loss_known),
             mean_positive_loss=if(length(v))mean(v)else NA_real_,
             median_positive_loss=if(length(v))median(v)else NA_real_,
             largest_loss_share=if(length(v)&&sum(v)>0)max(v)/sum(v)else NA_real_)
}))
fwrite(period_sensitivity,file.path(tab,'10_calibration_period_sensitivity.csv'))

# Attachment sensitivity can be computed from saved simulations without
# rerunning scenarios. Attachment quantiles of BASE annual losses, with
# limits held at a fixed share of the attachment for transparent comparison.
base_annual <- unique(sim[alpha==0 & timing=='observed_timing',
                          .(replicate,base_loss)])
attachments <- unname(quantile(base_annual$base_loss,c(.8,.9,.95)))
layer_sensitivity <- rbindlist(lapply(seq_along(attachments),function(j) {
  A <- attachments[j];L <- A*.75
  z <- copy(sim[tau_days==90 & alpha==.25])
  z[,payment:=pmin(pmax(annual_loss-A,0),L)]
  z[,.(expected_payment=mean(payment),attachment_probability=mean(annual_loss>A)),
    by=timing][,`:=`(attachment_quantile=c(.8,.9,.95)[j],attachment=A,limit=L)]
}))
fwrite(layer_sensitivity,file.path(tab,'10_attachment_sensitivity.csv'))

# Figures use statistical quantities with clear distinctions between MC
# precision and empirical/model uncertainty.
p <- ggplot(paired_results[alpha>0],
            aes(tau_days,mean_delta_layer,colour=factor(alpha),group=factor(alpha)))+
  geom_hline(yintercept=0,linetype='dashed',colour='grey50')+
  geom_errorbar(aes(ymin=boot_lower95_layer,ymax=boot_upper95_layer),width=8)+
  geom_line(linewidth=.8)+geom_point(size=2)+
  scale_x_continuous(breaks=sort(unique(paired_results$tau_days)))+
  labs(title='Paired timing effect on an illustrative aggregate layer',
       subtitle='95% resampling intervals for simulation means; NOT empirical parameter uncertainty',
       x='Assumed recovery time constant (days)',y='Change in expected layer payment',
       colour='Hypothetical alpha')+theme_bw(base_size=11)
ggsave(file.path(fig,'10_paired_layer_mean_uncertainty.png'),p,width=11,height=7,dpi=300)
p <- ggplot(period_sensitivity,aes(period,completeness))+
  geom_col(fill='#427b9b')+scale_y_continuous(limits=c(0,1))+
  labs(title='Reported-loss completeness across calibration periods',
       subtitle='Non-cyclone ICA weather candidates; missing losses are not zero',
       x='Calibration period',y='Fraction with reported normalised loss')+
  theme_bw(base_size=11)
ggsave(file.path(fig,'10_calibration_loss_completeness.png'),p,width=9,height=6,dpi=300)

cat('\nREINSURANCE SCENARIO UNCERTAINTY VALIDATION COMPLETE\n')
cat('Paired simulation years:',uniqueN(wide$replicate),
    '; bootstrap resamples per comparison:',B_boot,'\n')
cat('\nProper uncertainty for mean paired differences:\n')
print(paired_results)
cat('\nInfluence of extreme simulated years:\n');print(influence)
cat('\nCalibration period sensitivity:\n');print(period_sensitivity)
cat('\nAttachment sensitivity (tau=90, alpha=.25):\n');print(layer_sensitivity)
cat('\nCAVEAT: MC confidence intervals quantify simulation precision only.\n')
cat('They do not resolve ICA missingness, changing exposure, reporting regimes,\n')
cat('source normalisation, model choice or unknown recovery amplification.\n')
cat('Cyclone seasonality is a baseline physical constraint, not a novel finding.\n')
