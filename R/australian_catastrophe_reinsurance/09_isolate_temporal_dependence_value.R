# 09_isolate_temporal_dependence_value.R
# Australian catastrophe timing, recovery scenarios, and aggregate layers.
# Run in RStudio from australian-climate-extremes project root.
# Requires data.table and ggplot2. No downloads, no additional R packages.
# Event-level ICA records are LOCAL_RESTRICTED. Do not commit raw/event files.
# Assumption: each Undeclared ICA row is a distinct candidate event.
# All monetary values use the ICA's reported 2022-normalised loss field.
# This is NOT an independently verified exposure/wealth/price normalisation.
# No observed recovery amplification or actual insurer contract is inferred.

suppressPackageStartupMessages({library(data.table);library(ggplot2)})
root <- 'australian_catastrophe_reinsurance'
tab <- file.path('tables',root);fig <- file.path('figures',root)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
input <- file.path(tab,'02_ica_event_records_LOCAL_RESTRICTED.csv')
if(!file.exists(input)) stop('Run script 02 first')
d <- fread(input,na.strings=c('','NA'))
required <- c('source_excel_row','start_date','weather_review_class','type',
              'normalised_loss_2022_numeric','original_loss_numeric')
if(length(setdiff(required,names(d))))stop('Missing fields: ',paste(setdiff(required,names(d)),collapse=', '))
d[,start_date:=as.Date(start_date)]
d[,year:=as.integer(format(start_date,'%Y'))]
d <- d[!is.na(start_date) & year>=1968L & year<=2025L &
         weather_review_class=='WEATHER_CANDIDATE']
d[,record_id:=sprintf('ICA_ROW_%04d',as.integer(source_excel_row))]
if(anyDuplicated(d,by='record_id'))stop('Duplicate record IDs')
d[,peril:=fcase(grepl('cyclon',type,ignore.case=TRUE),'Cyclone',
                grepl('flood',type,ignore.case=TRUE),'Flood',
                grepl('bushfire',type,ignore.case=TRUE),'Bushfire',
                grepl('hail',type,ignore.case=TRUE),'Hail',
                grepl('storm',type,ignore.case=TRUE),'Storm',default='Other')]
d[,loss_known:=is.finite(normalised_loss_2022_numeric) &
    normalised_loss_2022_numeric>=0]
d[,loss_positive:=loss_known & normalised_loss_2022_numeric>0]

# Explicit limitations: available positive-loss records are a selected
# sample. Missing loss != zero loss, and cannot identify zero-damage events.
coverage <- d[,.(events=.N,known=sum(loss_known),positive=sum(loss_positive),
                 completeness=mean(loss_known)),
              by=.(period=cut(year,c(1967,1989,2009,2025),
                              labels=c('1968-1989','1990-2009','2010-2025')),peril)]
fwrite(coverage,file.path(tab,'09_ica_loss_completeness.csv'))

# Historical original/normalised ratios are a diagnostic only. ICA
# normalisation may incorporate inflation, changes in housing stock and
# exposure; we do NOT reverse-engineer or independently claim any component.
ratio <- d[loss_positive & is.finite(original_loss_numeric) &
             original_loss_numeric>0,
           .(record_id,year,peril,
             normalisation_factor=normalised_loss_2022_numeric/original_loss_numeric)]
ratio_summary <- ratio[,.(n=.N,median_factor=median(normalisation_factor),
                          p10=unname(quantile(normalisation_factor,.1)),
                          p90=unname(quantile(normalisation_factor,.9))),
                       by=.(decade=(year%/%10L)*10L)]
fwrite(ratio_summary,file.path(tab,'09_ica_normalisation_factor_by_decade.csv'))

# Financial scenario: positive reported NON-CYCLONE losses, 1990-2025.
# Resample whole historical years of observed positive-loss events, keeping
# their event count and severity values fixed within each paired scenario.
# No missing-loss imputation and no attempt at full-industry loss totals.
base <- copy(d[peril!='Cyclone' & loss_positive & year>=1990L & year<=2025L])
if(nrow(base)<30L)stop('Insufficient complete positive-loss observations')
base[,month:=as.integer(format(start_date,'%m'))]
# Each sampled year contributes the same set of positive reported severities
# to BOTH timing models. The independent model randomises days conditional
# on observed month, preserving monthly/seasonal frequency exactly.
# The observed model retains original within-year start dates.
annual_groups <- split(base,by='year',keep.by=TRUE)
if(length(annual_groups)!=36L) {
  # Years with no positive reported events must be included as empty groups.
  annual_groups <- setNames(lapply(1990:2025,function(y)base[year==y]),as.character(1990:2025))
}
if(length(annual_groups)!=36L)stop('Annual group construction failed')

B <- 3000L
set.seed(9092026)
tau_values <- c(30,90,180,365)
alpha_values <- c(0,.1,.25) # Explicit hypothetical damage-amplification factors.
# Amplification is a NATIONAL temporal scenario; it does not claim that
# successive events struck the same properties. Interpret as an upper-bound
# stress illustration, not a calibrated recovery effect.

# A timing-sensitive multiplier for the jth event based on the most recent
# previous event in the same simulated year. Uses 0 gap for same-day starts.
# No multiplier on the first event. The annual loss itself is invariant to
# permutations of dates when alpha=0.
adjusted_annual <- function(dates,losses,tau,alpha) {
  if(!length(losses))return(0)
  o <- order(dates,seq_along(dates));dates <- dates[o];losses <- losses[o]
  gap <- c(Inf,as.numeric(diff(dates)))
  sum(losses*(1+alpha*exp(-gap/tau)))
}
random_dates_same_month <- function(z) {
  if(!nrow(z))return(as.Date(character()))
  starts <- as.Date(sprintf('2001-%02d-01',z$month))
  # Non-leap synthetic calendar; only relative within-year dates matter.
  nexts <- as.Date(ifelse(z$month==12L,'2002-01-01',
                          sprintf('2001-%02d-01',z$month+1L)))
  starts+floor(runif(nrow(z))*as.integer(nexts-starts))
}
observed_dates_synthetic <- function(z) {
  if(!nrow(z))return(as.Date(character()))
  # Preserve observed day and month; map leap day to Feb 28 in 2001.
  mmdd <- format(z$start_date,'%m-%d')
  mmdd[mmdd=='02-29'] <- '02-28'
  as.Date(paste0('2001-',mmdd))
}

# A fixed layer in 2022-normalised dollars, chosen from pilot annual sums
# without using either scenario's amplified losses. This is a hypothetical
# layer, not a market quote. We use the 90th and 99th empirical quantiles of
# historical annual positive-reported non-cyclone sums.
annual_obs <- rbindlist(lapply(1990:2025,function(y)
  data.table(year=y,reported_positive_loss=sum(base[year==y]$normalised_loss_2022_numeric))))
attachment <- unname(quantile(annual_obs$reported_positive_loss,.90))
limit <- unname(quantile(annual_obs$reported_positive_loss,.99))-attachment
if(!is.finite(attachment)||!is.finite(limit)||limit<=0)
  stop('Invalid illustrative layer')
layer <- function(s)pmin(pmax(s-attachment,0),limit)

records <- vector('list',B*length(tau_values)*length(alpha_values)*2L)
k <- 0L
for(b in seq_len(B)) {
  z <- copy(annual_groups[[sample.int(length(annual_groups),1L)]])
  losses <- z$normalised_loss_2022_numeric
  dates_obs <- observed_dates_synthetic(z)
  dates_ind <- random_dates_same_month(z)
  # Exact paired invariance check before amplification.
  tol <- 1e-10 * max(1,sum(losses))
  if(abs(sum(losses)-adjusted_annual(dates_obs,losses,90,0))>tol ||
     abs(sum(losses)-adjusted_annual(dates_ind,losses,90,0))>tol)
    stop('Annual loss invariance check failed')
  for(tau in tau_values)for(alpha in alpha_values) {
    for(mode in c('observed_timing','random_within_month')) {
      dates <- if(mode=='observed_timing')dates_obs else dates_ind
      value <- adjusted_annual(dates,losses,tau,alpha)
      k <- k+1L
      records[[k]] <- data.table(replicate=b,tau_days=tau,alpha=alpha,
                                 timing=mode,annual_loss=value,layer_payment=layer(value),
                                 base_loss=sum(losses),n_events=length(losses))
    }
  }
}
sim <- rbindlist(records[seq_len(k)])
if(anyNA(sim$annual_loss)||any(sim$annual_loss<0))stop('Bad simulated losses')

metrics <- sim[,{
  q <- unname(quantile(annual_loss,.99))
  .(mean_annual_loss=mean(annual_loss),
    var99=q,expected_shortfall99=mean(annual_loss[annual_loss>=q]),
    attachment_probability=mean(annual_loss>attachment),
    expected_layer_payment=mean(layer_payment))
},by=.(tau_days,alpha,timing)]
# Paired Monte Carlo differences isolate TIMING under a fixed selected
# annual event set and severity values, conditional on hypothetical alpha.
wide <- dcast(sim,replicate+tau_days+alpha~timing,
              value.var=c('annual_loss','layer_payment'))
wide[,`:=`(delta_loss=annual_loss_observed_timing-annual_loss_random_within_month,
           delta_layer=layer_payment_observed_timing-layer_payment_random_within_month)]
paired <- wide[,.(mean_delta_loss=mean(delta_loss),
                  lower95_MC_delta_loss=unname(quantile(delta_loss,.025)),
                  upper95_MC_delta_loss=unname(quantile(delta_loss,.975)),
                  mean_delta_layer=mean(delta_layer),
                  lower95_MC_delta_layer=unname(quantile(delta_layer,.025)),
                  upper95_MC_delta_layer=unname(quantile(delta_layer,.975))),by=.(tau_days,alpha)]
# These percentiles describe per-simulation paired differences, not a
# confidence interval for the Monte Carlo mean or empirical uncertainty.
if(any(abs(paired[alpha==0]$mean_delta_loss)>1e-6) ||
   any(abs(paired[alpha==0]$mean_delta_layer)>1e-6))
  stop('Zero-amplification invariance failed')

fwrite(metrics,file.path(tab,'09_scenario_aggregate_risk_metrics.csv'))
fwrite(paired,file.path(tab,'09_paired_timing_scenario_differences.csv'))
fwrite(sim,file.path(tab,'09_scenario_simulation_draws.csv'))
assumptions <- data.table(item=c('Loss basis','Source normalisation',
                                 'Missing loss','Study population','Count/severity matching','Timing null',
                                 'Recovery amplification','Spatial exposure','Layer'),
                          statement=c('ICA reported normalised loss, stated 2022 basis',
                                      'ICA methodology not independently verified; do not infer separate inflation/exposure components',
                                      'Unknown, not zero; records with missing losses excluded from financial scenario',
                                      'Positive reported non-cyclone losses, 1990-2025',
                                      'Identical resampled annual event set and severity values in both timing scenarios',
                                      'Random day within observed calendar month, conditional on month/event count',
                                      'Hypothetical alpha = 0, 0.10, 0.25 and tau = 30, 90, 180, 365 days',
                                      'No validated damage footprint or recovery duration; no spatial amplification inferred',
                                      'Illustrative fixed attachment and limit based on empirical annual selected-loss sums'))
fwrite(assumptions,file.path(tab,'09_model_assumptions_and_limitations.csv'))

p <- ggplot(paired[alpha>0],aes(tau_days,mean_delta_layer,colour=factor(alpha),group=factor(alpha)))+
  geom_hline(yintercept=0,linetype='dashed',colour='grey50')+
  geom_line(linewidth=.8)+geom_point(size=2)+
  scale_x_continuous(breaks=tau_values)+
  labs(title='Illustrative value of observed event timing under recovery scenarios',
       subtitle='Paired annual counts/severities; hypothetical amplification, not calibrated insured damage',
       x='Assumed recovery time constant (days)',y='Change in expected aggregate-layer payment',
       colour='Amplification alpha')+theme_bw(base_size=11)
ggsave(file.path(fig,'09_timing_recovery_layer_sensitivity.png'),p,width=11,height=7,dpi=300)
p <- ggplot(metrics[alpha==0],aes(tau_days,expected_layer_payment,colour=timing))+
  geom_line(linewidth=.8)+geom_point(size=2)+
  scale_x_continuous(breaks=tau_values)+
  labs(title='Timing invariance of an annual aggregate layer',
       subtitle='With identical annual event losses and no damage amplification, timing does not alter payment',
       x='Recovery time constant (irrelevant when alpha=0)',
       y='Expected aggregate-layer payment',colour='Timing')+theme_bw(base_size=11)
ggsave(file.path(fig,'09_aggregate_layer_invariance.png'),p,width=11,height=7,dpi=300)

cat('\nPAIRED TEMPORAL-DEPENDENCE SCENARIOS COMPLETE\n')
cat('Selected observed positive-loss events:',nrow(base),'\n')
cat('Simulation years:',B,'; ICA monetary basis: reported 2022-normalised\n')
cat('Illustrative attachment:',format(attachment,scientific=FALSE),
    'limit:',format(limit,scientific=FALSE),'\n')
cat('\nPaired timing differences:\n');print(paired)
cat('\nSTOP: No claim that ICA normalisation fully adjusts for changing\n')
cat('property exposure, construction costs, insurance penetration or wealth.\n')
cat('No spatial recovery amplification was measured. No reinsurance premium estimated.\n')
