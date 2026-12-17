# 05_investigate_noncyclone_clusters.R
# ICA weather-event timing: peril-specific seasonality and short-gap clusters.
# Run from australian-climate-extremes project root in RStudio.
# Requires data.table and ggplot2. No downloads or MCMC.
# ICA event-level outputs remain LOCAL_RESTRICTED pending rights review.
# Assumption: each 'Undeclared' row is a distinct candidate event.
# CAUTION: event starts, not all physical hazard onsets; administrative
# declarations, date precision, and catalogue completeness may vary by era.

suppressPackageStartupMessages({library(data.table);library(ggplot2)})
root <- 'australian_catastrophe_reinsurance'
tab <- file.path('tables',root)
fig <- file.path('figures',root)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
input <- file.path(tab,'03_ica_weather_events_LOCAL_RESTRICTED.csv')
if(!file.exists(input))stop('Run script 03 first: ',input)
d <- fread(input)
required <- c('record_id','start_date','peril_candidate','state',
              'declaration_class_v3')
if(length(setdiff(required,names(d))))stop('Missing input columns')
d[,start_date:=as.Date(start_date)]
if(anyNA(d$start_date)||anyDuplicated(d,by='record_id'))
  stop('Invalid start dates or duplicate record IDs')
# Same complete-year comparison window as script 04.
start_year <- 1968L;end_year <- 2025L
B <- 1000L;seed <- 5052026L
set.seed(seed)
d[,`:=`(year=as.integer(format(start_date,'%Y')),
        month=as.integer(format(start_date,'%m')))]
d <- d[year>=start_year & year<=end_year]
# Keep the exact provisional peril categories from script 03, but use the
# original Type field in a future validation. No silent peril reassignment.
allowed_perils <- c(
  'Cyclone',
  'Flood',
  'Bushfire',
  'Hail',
  'Storm/wind',
  'Other/ambiguous'
)

# Verify classifications before filtering.
if (any(!d$peril_candidate %in% allowed_perils)) {
  stop("Unexpected peril classification")
}

# Fit only categories containing observations.
perils <- allowed_perils[
  allowed_perils %in% unique(d$peril_candidate)
]

d[, peril := factor(peril_candidate, levels = perils)]

message(
  "Perils with observations: ",
  paste(perils, collapse = ", ")
)

d[,peril:=factor(peril_candidate,levels=perils)]
if(anyNA(d$peril))stop('Unknown provisional peril category')

# Complete monthly exposure calendar. Different hazards have different
# monthly climatologies: cyclone wet season, southern fire season, hail,
# flood and severe storm seasons. These are ESTIMATED from event dates;
# SST is a physical driver but is NOT used as an unobserved covariate.
cal <- CJ(year=start_year:end_year,month=1:12)
cal[,date:=as.Date(sprintf('%04d-%02d-01',year,month))]
cal[,next_date:=as.Date(ifelse(month==12L,
                               sprintf('%04d-01-01',year+1L),sprintf('%04d-%02d-01',year,month+1L)))]
cal[,days:=as.integer(next_date-date)]
cal[,time_scaled:=(year-start_year)/(end_year-start_year)]
if(any(!cal$days %in% 28:31))stop('Invalid calendar')

# Fit separate peril-specific monthly Poisson rates with a calendar-month
# factor and time trend. This is a reference model, not an attribution to SST.
# Sparse peril categories are retained but flagged as low-power.
peril_models <- list();peril_counts <- list();peril_rates <- list()
for(p in perils) {
  z <- d[peril==p]
  m <- merge(cal,z[,.(count=.N),by=.(year,month)],by=c('year','month'),all.x=TRUE)
  m[is.na(count),count:=0L]
  m[,peril:=p]
  if(nrow(z)<20L) {
    message('Sparse peril ',p,': ',nrow(z),' events; using month-only reference')
    f <- count~factor(month)+offset(log(days))
  } else f <- count~factor(month)+time_scaled+offset(log(days))
  fit <- suppressWarnings(glm(f,data=m,family=poisson()))
  if(!fit$converged || any(!is.finite(coef(fit))))stop('GLM failed for ',p)
  m[,expected:=as.numeric(predict(fit,type='response'))]
  peril_models[[p]] <- fit
  peril_counts[[p]] <- m
  peril_rates[[p]] <- m[,.(observed=sum(count),expected=sum(expected)),by=.(peril,month)]
}
counts <- rbindlist(peril_counts)
rates <- rbindlist(peril_rates)
fwrite(rates,file.path(tab,'05_peril_specific_monthly_seasonality.csv'))
fwrite(counts,file.path(tab,'05_peril_monthly_reference_rates.csv'))

# All adjacent pairs in chronological order, and short gaps at 3,7,14,30 d.
# Cross-peril pairs are NOT necessarily compound physical events.
setorder(d,start_date,record_id)
pairs <- copy(d)
pairs[,`:=`(previous_record_id=shift(record_id),
            previous_date=shift(start_date),previous_peril=shift(as.character(peril)),
            previous_state=shift(state),previous_class=shift(declaration_class_v3))]
pairs <- pairs[!is.na(previous_date)]
pairs[,gap_days:=as.integer(start_date-previous_date)]
if(any(pairs$gap_days<0))stop('Negative chronological gaps')
pairs[,pair_type:=fifelse(as.character(peril)==previous_peril,'same_peril','cross_peril')]
# State overlap is a coarse text-token indicator, not event-footprint overlap.
state_tokens <- function(s) {
  if(is.na(s)||!nzchar(s))return(character())
  s <- toupper(gsub('[^A-Z,;/& ]',' ',s))
  x <- unlist(strsplit(s,'[,;/& ]+'))
  intersect(x,c('QLD','NSW','VIC','WA','SA','NT','TAS','ACT'))
}
pairs[,state_overlap:=mapply(function(a,b) {
  x <- state_tokens(a);y <- state_tokens(b)
  if(!length(x)||!length(y))NA else length(intersect(x,y))>0L
},state,previous_state)]
windows <- c(3L,7L,14L,30L)
pair_summary <- rbindlist(
  lapply(windows, function(w) {
    
    z <- pairs[gap_days <= w]
    
    data.table(
      window_days = w,
      n_pairs = nrow(z),
      
      same_peril = sum(
        z$pair_type == "same_peril"
      ),
      
      cross_peril = sum(
        z$pair_type == "cross_peril"
      ),
      
      same_state_tokens = sum(
        z$state_overlap,
        na.rm = TRUE
      ),
      
      unknown_state_overlap = sum(
        is.na(z$state_overlap)
      )
    )
  })
)
fwrite(pair_summary,file.path(tab,'05_short_gap_pair_summary.csv'))
fwrite(pairs[gap_days<=30L,.(record_id,previous_record_id,start_date,
                             previous_date,gap_days,peril,previous_peril,pair_type,state_overlap,
                             declaration_class_v3,previous_class)],
       file.path(tab,'05_short_gap_pairs_LOCAL_RESTRICTED.csv'))

# Null: independent Poisson processes for each peril with its own monthly
# seasonal pattern and trend. Combine simulated peril dates and count gaps.
sim_one <- function(selected_perils) {
  dates <- unlist(lapply(selected_perils,function(p) {
    m <- peril_counts[[p]]
    n <- rpois(nrow(m),m$expected)
    idx <- rep(seq_len(nrow(m)),n)
    if(!length(idx))return(numeric())
    as.numeric(m$date[idx]+floor(runif(length(idx))*m$days[idx]))
  }),use.names=FALSE)
  as.Date(dates,origin='1970-01-01')
}
gap_count <- function(x,w) {
  if(length(x)<2L)return(0L)
  sum(as.integer(diff(sort(x)))<=w)
}
# The primary inference is NON-CYCLONE clustering; all-weather and cyclone
# comparisons are explicit sensitivity analyses.
selected_sets <- list(non_cyclone=setdiff(perils,'Cyclone'),
                      cyclone='Cyclone',all_weather=perils)
null_results <- list();null_draws <- list()
for(pop in names(selected_sets)) {
  selected <- selected_sets[[pop]]
  observed_dates <- d[as.character(peril) %in% selected]$start_date
  obs <- vapply(windows,function(w)gap_count(observed_dates,w),integer(1))
  sims <- matrix(NA_integer_,nrow=B,ncol=length(windows))
  for(i in seq_len(B)) {
    dates <- sim_one(selected)
    sims[i,] <- vapply(windows,function(w)gap_count(dates,w),integer(1))
  }
  for(j in seq_along(windows)) {
    v <- sims[,j];w <- windows[j]
    key <- paste(pop,w,sep='_')
    null_results[[key]] <- data.table(population=pop,window_days=w,
                                      observed=obs[j],expected=mean(v),
                                      lower95=unname(quantile(v,.025)),upper95=unname(quantile(v,.975)),
                                      p_upper=(1+sum(v>=obs[j]))/(B+1))
    null_draws[[key]] <- data.table(population=pop,window_days=w,
                                    replicate=seq_len(B),short_gaps=v)
  }
}
null_summary <- rbindlist(null_results)
fwrite(null_summary,file.path(tab,'05_peril_season_adjusted_gap_null.csv'))
fwrite(rbindlist(null_draws),file.path(tab,'05_gap_null_simulations.csv'))

# Era sensitivity: no claim of stable ICA declarations. This is descriptive.
era_breaks <- c(1968L,1990L,2010L,2026L)
era_labels <- c('1968-1989','1990-2009','2010-2025')
d[,era:=cut(year,breaks=era_breaks,right=FALSE,labels=era_labels)]
pairs[,era:=cut(year,breaks=era_breaks,right=FALSE,labels=era_labels)]
era_summary <- d[,.(events=.N),by=.(era,peril)]
era_pairs <- pairs[gap_days<=7L,.(short_gaps=.N),by=era]
era_summary <- merge(era_summary,era_pairs,by='era',all.x=TRUE)
fwrite(era_summary,file.path(tab,'05_era_peril_event_counts.csv'))

# Publication figures: descriptive and model-null comparisons.
p <- ggplot(rates,aes(month,observed,colour=peril,group=peril))+
  geom_line(linewidth=.7)+geom_point(size=1.5)+
  facet_wrap(~peril,scales='free_y')+scale_x_continuous(breaks=1:12)+
  labs(title='Peril-specific seasonality of ICA weather-event candidates',
       subtitle='Counts across 1968–2025; cyclone, fire, flood, hail and storm seasons differ',
       x='Calendar month',y='Recorded event starts')+
  theme_bw(base_size=10)+theme(legend.position='none')
ggsave(file.path(fig,'05_peril_specific_seasonality.png'),p,width=12,height=8,dpi=300)
p <- ggplot(null_summary,aes(window_days,observed))+
  geom_errorbar(aes(ymin=lower95,ymax=upper95),width=1.1,colour='#bd6b27')+
  geom_point(size=2.5,colour='#174a70')+
  geom_point(aes(y=expected),shape=4,size=3,colour='#bd6b27')+
  scale_x_continuous(breaks=windows)+facet_wrap(~population,scales='free_y')+
  labs(title='Short-gap counts versus peril-specific seasonal null',
       subtitle='Observed dots, independent-arrival simulated means (crosses), 95% null ranges',
       x='Maximum adjacent event gap (days)',y='Number of short gaps')+theme_bw(base_size=11)
ggsave(file.path(fig,'05_multiscale_clustering_null.png'),p,width=10,height=6,dpi=300)
p <- ggplot(era_summary,aes(era,events,fill=peril))+
  geom_col()+labs(title='Recorded event mix across reporting eras',
                  subtitle='Descriptive only; eras differ in length and declaration practices',
                  x='Historical period',y='Recorded event rows',fill='Provisional peril')+
  theme_bw(base_size=11)
ggsave(file.path(fig,'05_reporting_era_mix.png'),p,width=10,height=6,dpi=300)

cat('\nPERIL-SPECIFIC CLUSTERING AUDIT COMPLETE\n')
cat('Candidate events:',nrow(d),' simulations:',B,'\n')
cat('\nPeril-specific monthly counts:\n');print(rates)
cat('\nShort-gap pairs:\n');print(pair_summary)
cat('\nSeasonal null by window:\n');print(null_summary)
cat('\nEra summary:\n');print(era_summary)
cat('\nLIMITATIONS: The null assumes independent Poisson arrivals conditional on\n')
cat('each peril\'s calendar-month pattern and linear trend, not measured SST.\n')
cat('Cross-peril proximity is not proof of a compound meteorological event.\n')
cat('ICA event definitions, state footprints and loss coverage remain unverified.\n')
