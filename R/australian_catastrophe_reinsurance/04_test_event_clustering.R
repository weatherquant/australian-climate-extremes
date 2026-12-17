# 04_test_event_clustering.R
# Season-adjusted clustering of ICA weather-event candidates.
# Run from australian-climate-extremes repository root in RStudio.
# Requires data.table, ggplot2. No downloads or event-level public exports.
# IMPORTANT: Undeclared rows are treated as distinct candidate events.
# CAT/SE and Undeclared are not assumed to share a stable reporting regime.
# The ICA workbook is an administrative catalogue, not a complete weather census.

suppressPackageStartupMessages({library(data.table);library(ggplot2)})
root <- 'australian_catastrophe_reinsurance'
tab <- file.path('tables',root);fig <- file.path('figures',root)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
input <- file.path(tab,'03_ica_weather_events_LOCAL_RESTRICTED.csv')
if(!file.exists(input))stop('Run script 03 first: ',input)
d <- fread(input)
need <- c('record_id','start_date','declaration_class_v3','peril_candidate')
if(length(setdiff(need,names(d))))stop('Missing fields: ',paste(setdiff(need,names(d)),collapse=', '))
d[,start_date:=as.Date(start_date)]
if(anyNA(d$start_date)||anyDuplicated(d,by='record_id'))stop('Invalid dates or duplicate row IDs')

# Pre-specified analysis windows. 2026 is partial; exclude it. The 1967
# starting year is also potentially partial and excluded from main analysis.
start_year <- 1968L;end_year <- 2025L
B <- 1000L;seed <- 4042026L
set.seed(seed)
d <- d[as.integer(format(start_date,'%Y')) %between% c(start_year,end_year)]
d[,`:=`(year=as.integer(format(start_date,'%Y')),
        month=as.integer(format(start_date,'%m')))]
# Four populations: all, cyclone, non-cyclone, and declared CAT/SE.
populations <- list(
  all_weather=d,
  cyclone=d[peril_candidate=='Cyclone'],
  non_cyclone=d[peril_candidate!='Cyclone'],
  declared_CAT_SE=d[declaration_class_v3 %in% c('CAT','SE')]
)
if(any(vapply(populations,nrow,integer(1))<30L))stop('Insufficient observations in a population')

# A full monthly calendar, including zero-event months.
calendar <- CJ(year=start_year:end_year,month=1:12)
calendar[,date:=as.Date(sprintf('%04d-%02d-01',year,month))]
calendar[,days:=as.integer(as.Date(ifelse(month==12L,
                                          sprintf('%04d-01-01',year+1L),sprintf('%04d-%02d-01',year,month+1L)))-date)]
calendar[,time_scaled:=(year-start_year)/(end_year-start_year)]
if(any(!calendar$days %in% 28:31))stop('Invalid calendar month lengths')

# Two Poisson benchmarks: homogeneous and seasonally varying, plus a
# season-and-time model to reduce spurious clustering from secular changes.
# Offset(log(days)) models exposure in calendar days.
model_forms <- list(
  homogeneous=count~1+offset(log(days)),
  seasonal=count~factor(month)+offset(log(days)),
  seasonal_time=count~factor(month)+time_scaled+offset(log(days))
)

# Short-gap statistic counts adjacent event starts <=7 days, including
# simultaneous starts. It is sensitive to catalogue dating conventions.
short_gaps <- function(dates) {
  if(length(dates)<2L)return(0L)
  sum(as.integer(diff(sort(dates)))<=7L)
}
# Simulate event dates conditional on modelled monthly expected counts.
# Poisson monthly counts are independent under the null, with event days
# uniform within each month. This preserves monthly exposure and seasonality.
simulate_null <- function(lambda,calendar) {
  n <- rpois(length(lambda),lambda)
  idx <- rep(seq_along(n),n)
  if(!length(idx))return(as.Date(character()))
  offsets <- floor(runif(length(idx))*calendar$days[idx])
  calendar$date[idx]+offsets
}

results <- list();counts_all <- list();null_draws <- list();models <- list()
for(pop_name in names(populations)) {
  z <- copy(populations[[pop_name]])
  monthly <- z[,.(count=.N),by=.(year,month)]
  monthly <- merge(calendar,monthly,by=c('year','month'),all.x=TRUE,sort=TRUE)
  monthly[is.na(count),count:=0L]
  monthly[,population:=pop_name]
  counts_all[[pop_name]] <- monthly
  fits <- lapply(model_forms,function(f)glm(f,data=monthly,family=poisson()))
  if(any(!vapply(fits,function(f)f$converged,logical(1))))stop('Poisson GLM failed: ',pop_name)
  models[[pop_name]] <- fits
  observed_gaps <- short_gaps(z$start_date)
  observed_var_mean <- var(monthly$count)/mean(monthly$count)
  for(model_name in names(fits)) {
    fit <- fits[[model_name]]
    lambda <- as.numeric(fitted(fit))
    simulated <- replicate(B,short_gaps(simulate_null(lambda,monthly)))
    # Monte Carlo upper-tail p for excess short gaps; +1 correction.
    p_upper <- (1+sum(simulated>=observed_gaps))/(B+1)
    key <- paste(pop_name,model_name,sep='_')
    results[[key]] <- data.table(population=pop_name,model=model_name,
                                 events=nrow(z),n_months=nrow(monthly),observed_short_gaps=observed_gaps,
                                 expected_short_gaps=mean(simulated),
                                 null_lower95=unname(quantile(simulated,.025)),
                                 null_upper95=unname(quantile(simulated,.975)),
                                 p_upper=p_upper,AIC=AIC(fit),
                                 monthly_var_mean_ratio=observed_var_mean,
                                 pearson_dispersion=sum(residuals(fit,type='pearson')^2)/df.residual(fit))
    null_draws[[key]] <- data.table(population=pop_name,model=model_name,
                                    replicate=seq_len(B),short_gaps=simulated)
  }
  message('Completed ',pop_name,': ',nrow(z),' events')
}
summary <- rbindlist(results)
counts <- rbindlist(counts_all)
null <- rbindlist(null_draws)
fwrite(summary,file.path(tab,'04_clustering_model_comparison.csv'))
fwrite(counts,file.path(tab,'04_monthly_event_counts.csv'))
fwrite(null,file.path(tab,'04_short_gap_null_simulations.csv'))
saveRDS(models,file.path(tab,'04_poisson_reference_fits.rds'))

# Descriptive figures. They do not establish causality or climate trends.
p <- ggplot(counts,aes(month,count,group=year))+
  geom_boxplot(aes(group=factor(month)),fill='#91b5cd',outlier.alpha=.25)+
  facet_wrap(~population,scales='free_y')+
  scale_x_continuous(breaks=1:12)+
  labs(title='Seasonality of ICA weather-event candidate counts',
       subtitle='Monthly counts across 1968–2025; administrative catalogue',
       x='Calendar month',y='Event starts per month')+theme_bw(base_size=10)
ggsave(file.path(fig,'04_event_seasonality.png'),p,width=12,height=7,dpi=300)

p <- ggplot(summary,aes(model,observed_short_gaps))+
  geom_point(size=2,colour='#143f60')+
  geom_errorbar(aes(ymin=null_lower95,ymax=null_upper95),width=.12,colour='#b45309')+
  geom_point(aes(y=expected_short_gaps),shape=4,size=3,colour='#b45309')+
  facet_wrap(~population,scales='free_y')+
  labs(title='Observed short gaps versus independent-arrival benchmarks',
       subtitle='Points: observed <=7-day gaps; crosses: simulated mean; bars: null 95% range',
       x='Poisson reference',y='Adjacent event gaps <=7 days')+
  theme_bw(base_size=10)+theme(axis.text.x=element_text(angle=25,hjust=1))
ggsave(file.path(fig,'04_short_gap_simulation.png'),p,width=12,height=8,dpi=300)

p <- ggplot(summary,aes(model,pearson_dispersion,fill=population))+
  geom_col()+geom_hline(yintercept=1,linetype='dashed')+
  facet_wrap(~population)+
  labs(title='Residual monthly count dispersion',
       subtitle='Pearson dispersion >1 can reflect heterogeneity, dependence or reporting changes',
       x='Reference model',y='Pearson dispersion')+theme_bw(base_size=10)+
  theme(legend.position='none',axis.text.x=element_text(angle=25,hjust=1))
ggsave(file.path(fig,'04_residual_dispersion.png'),p,width=12,height=7,dpi=300)

cat('\nSEASON-ADJUSTED EVENT CLUSTERING COMPLETE\n')
cat('Analysis years:',start_year,'to',end_year,'; simulations per model:',B,'\n')
print(summary)
cat('\nIMPORTANT: Null simulations assume independent Poisson monthly arrivals\n')
cat('with uniform event-start dates within months. This is a reference model,\n')
cat('not proof of physical self-excitation or independent meteorological events.\n')
cat('Undeclared rows treated as distinct; reporting and peril coding remain unverified.\n')
