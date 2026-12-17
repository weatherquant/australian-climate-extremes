# 06_analyse_compound_event_loss_exposure.R
# ICA candidate-event temporal clusters and observed insured-loss coverage.
# Run from australian-climate-extremes project root in RStudio.
# Packages: data.table, ggplot2. No downloads, no model refitting.
# Event-level outputs LOCAL_RESTRICTED; do not commit/publish without ICA permission.
# Assumption: each Undeclared workbook row is an independent candidate event.
# NOTE: 'temporally proximate' != physically compound or causally related.

suppressPackageStartupMessages({library(data.table);library(ggplot2)})
root <- 'australian_catastrophe_reinsurance'
tab <- file.path('tables',root);fig <- file.path('figures',root)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
input <- file.path(tab,'03_ica_weather_events_LOCAL_RESTRICTED.csv')
if(!file.exists(input)) stop('Run script 03 first: ',input)
d <- fread(input,na.strings=c('','NA'))
needed <- c('record_id','start_date','state','peril_candidate',
            'declaration_class_v3','normalised_loss_2022_numeric')
if(length(setdiff(needed,names(d))))stop('Missing fields: ',paste(setdiff(needed,names(d)),collapse=', '))
d[,start_date:=as.Date(start_date)]
if(anyNA(d$start_date)||anyDuplicated(d,by='record_id'))stop('Invalid dates or IDs')
d[,year:=as.integer(format(start_date,'%Y'))]
d <- d[year>=1968L & year<=2025L]
if(!nrow(d))stop('Empty 1968-2025 sample')
d[,loss_known:=is.finite(normalised_loss_2022_numeric) & normalised_loss_2022_numeric>=0]
d[,loss_positive:=loss_known & normalised_loss_2022_numeric>0]
d[,non_cyclone:=peril_candidate!='Cyclone']

# Parse state codes from arbitrary ICA strings, retaining UNKNOWN rather
# than incorrectly treating the absence of an exact abbreviation as no overlap.
state_codes <- c('QLD','NSW','VIC','TAS','SA','WA','NT','ACT')
state_names <- c('QUEENSLAND'='QLD','NEW SOUTH WALES'='NSW',
                 'VICTORIA'='VIC','TASMANIA'='TAS','SOUTH AUSTRALIA'='SA',
                 'WESTERN AUSTRALIA'='WA','NORTHERN TERRITORY'='NT',
                 'AUSTRALIAN CAPITAL TERRITORY'='ACT')
parse_states <- function(s) {
  if(is.na(s)||!nzchar(trimws(s)))return(character())
  s <- toupper(s)
  for(nm in names(state_names))s <- gsub(nm,paste0(' ',state_names[[nm]],' '),s,fixed=TRUE)
  tokens <- unlist(strsplit(gsub('[^A-Z]+',' ',s),' +'))
  unique(intersect(tokens,state_codes))
}
d[,state_codes:=lapply(state,parse_states)]
d[,state_known:=lengths(state_codes)>0L]

# All unordered pairs within a fixed 7-day window, not just adjacent pairs.
# Pair table is restricted, and can contain more than one pair per event.
make_pairs <- function(z,window=7L) {
  setorder(z,start_date,record_id)
  n <- nrow(z);res <- vector('list',n);k <- 0L
  for(i in seq_len(n-1L)) {
    j <- i+1L
    while(j<=n && as.integer(z$start_date[j]-z$start_date[i])<=window) {
      k <- k+1L
      a <- z$state_codes[[i]];b <- z$state_codes[[j]]
      overlap <- if(!length(a)||!length(b))NA else length(intersect(a,b))>0L
      res[[k]] <- data.table(record_id_1=z$record_id[i],record_id_2=z$record_id[j],
                             date_1=z$start_date[i],date_2=z$start_date[j],
                             gap_days=as.integer(z$start_date[j]-z$start_date[i]),
                             peril_1=z$peril_candidate[i],peril_2=z$peril_candidate[j],
                             same_peril=z$peril_candidate[i]==z$peril_candidate[j],
                             state_overlap=overlap,
                             loss_known_1=z$loss_known[i],loss_known_2=z$loss_known[j],
                             loss_1=if(z$loss_known[i])z$normalised_loss_2022_numeric[i] else NA_real_,
                             loss_2=if(z$loss_known[j])z$normalised_loss_2022_numeric[j] else NA_real_)
      j <- j+1L
    }
  }
  if(k==0L)return(data.table())
  rbindlist(res[seq_len(k)])
}
all_pairs <- make_pairs(copy(d),7L)
non <- copy(d[non_cyclone==TRUE])
non_pairs <- make_pairs(non,7L)
if(!nrow(non_pairs))stop('No non-cyclone short-gap pairs')

# Distinguish temporal proximity, geographic overlap, and compound-hazard
# candidates. Geographic overlap is only at state level; same state does NOT
# prove the same weather system or affected insured portfolio.
non_pairs[,screen:=fifelse(is.na(state_overlap),'LOCATION_UNKNOWN',
                           fifelse(!state_overlap,'TEMPORAL_ONLY_DIFFERENT_STATES',
                                   fifelse(same_peril,'SAME_PERIL_SAME_STATE',
                                           'CROSS_PERIL_SAME_STATE_CANDIDATE')))]
# For audit only: a same-state, cross-peril pair is a candidate for subsequent
# physical validation, not a confirmed compound event.

# Build disjoint 7-day temporal clusters from consecutive event starts.
# A chain can span >7 days overall, so also record total span.
setorder(non,start_date,record_id)
non[,gap_previous:=as.integer(start_date-shift(start_date))]
non[,cluster_index:=cumsum(is.na(gap_previous)|gap_previous>7L)]
non[,cluster_id:=sprintf('NC_CLUSTER_%04d',cluster_index)]
clusters <- non[,.(events=.N,first_date=min(start_date),last_date=max(start_date),
                   distinct_perils=uniqueN(peril_candidate),
                   n_with_loss=sum(loss_known),n_missing_loss=sum(!loss_known),
                   known_loss_sum=if(any(loss_known))sum(normalised_loss_2022_numeric[loss_known]) else NA_real_,
                   all_losses_known=all(loss_known),
                   any_state_known=any(state_known),
                   state_union=paste(sort(unique(unlist(state_codes))),collapse=',')),by=cluster_id]
clusters[,`:=`(span_days=as.integer(last_date-first_date),
               multi_event=events>=2L)]
# Known loss sums are partial when n_missing_loss>0, not complete cluster losses.

pair_summary <- non_pairs[,.(pairs=.N,same_peril=sum(same_peril),
                             cross_peril=sum(!same_peril),same_state=sum(state_overlap,na.rm=TRUE),
                             different_state=sum(!state_overlap,na.rm=TRUE),
                             unknown_state=sum(is.na(state_overlap)),
                             both_losses_known=sum(loss_known_1&loss_known_2)),by=screen]
cluster_summary <- clusters[,.(clusters=.N,multi_event=sum(multi_event),
                               complete_loss_clusters=sum(multi_event&all_losses_known),
                               partial_loss_clusters=sum(multi_event&!all_losses_known),
                               max_events=max(events),max_span_days=max(span_days))]

# Reporting-era diagnostics, correctly calculate pairs within each era.
period <- function(y)fifelse(y<1990L,'1968-1989',
                             fifelse(y<2010L,'1990-2009','2010-2025'))
non[,era:=period(year)]
era_summary <- non[,.(events=.N,with_loss=sum(loss_known)),by=era]
era_pairs <- rbindlist(lapply(unique(non$era),function(e) {
  z <- non[era==e];p <- make_pairs(copy(z),7L)
  data.table(era=e,short_pairs=nrow(p),
             cross_peril_pairs=if(nrow(p))sum(!p$same_peril) else 0L,
             known_location_pairs=if(nrow(p))sum(!is.na(p$state_overlap)) else 0L)
}))
era_summary <- merge(era_summary,era_pairs,by='era')

# Compare reported loss completeness for clustered vs isolated events;
# do NOT compare incomplete aggregate losses as if fully observed.
non[,clustered:=.N>=2L,by=cluster_id]
loss_coverage <- non[,.(events=.N,known_losses=sum(loss_known),
                        positive_reported_losses=sum(loss_positive),
                        completeness=mean(loss_known)),by=.(era,clustered)]

fwrite(non_pairs,file.path(tab,'06_noncyclone_pairs_7d_LOCAL_RESTRICTED.csv'))
fwrite(non[,.(record_id,start_date,peril_candidate,state,cluster_id,clustered,
              loss_known,normalised_loss_2022_numeric)],
       file.path(tab,'06_noncyclone_cluster_members_LOCAL_RESTRICTED.csv'))
fwrite(clusters,file.path(tab,'06_noncyclone_clusters_LOCAL_RESTRICTED.csv'))
fwrite(pair_summary,file.path(tab,'06_noncyclone_pair_screen_summary.csv'))
fwrite(cluster_summary,file.path(tab,'06_noncyclone_cluster_summary.csv'))
fwrite(era_summary,file.path(tab,'06_noncyclone_era_summary.csv'))
fwrite(loss_coverage,file.path(tab,'06_noncyclone_loss_completeness.csv'))

p <- ggplot(non_pairs,aes(gap_days,fill=screen))+
  geom_bar(position='stack')+scale_x_continuous(breaks=0:7)+
  labs(title='Non-cyclone event pairs within seven days',
       subtitle='State overlap is a coarse screen, not proof of a compound hazard',
       x='Separation between event starts (days)',y='Pairs',fill='Screen')+
  theme_bw(base_size=10)
ggsave(file.path(fig,'06_noncyclone_pair_screen.png'),p,width=11,height=6,dpi=300)
p <- ggplot(loss_coverage,aes(era,completeness,fill=clustered))+
  geom_col(position='dodge')+scale_y_continuous(limits=c(0,1))+
  labs(title='Reported-loss completeness: clustered versus isolated events',
       subtitle='Missing normalised loss is unknown, not zero; eras differ in reporting',
       x='Reporting era',y='Fraction with reported loss',fill='In 7-day cluster')+
  theme_bw(base_size=10)
ggsave(file.path(fig,'06_loss_completeness_by_cluster.png'),p,width=10,height=6,dpi=300)

cat('\nCOMPOUND-EVENT SCREEN AND LOSS-COVERAGE AUDIT COMPLETE\n')
cat('Non-cyclone candidate events:',nrow(non),'\n')
cat('All-peril seven-day pairs:',nrow(all_pairs),'\n')
cat('Non-cyclone seven-day pairs:',nrow(non_pairs),'\n')
cat('\nPair screens:\n');print(pair_summary)
cat('\nDisjoint temporal clusters:\n');print(cluster_summary)
cat('\nReporting eras:\n');print(era_summary)
cat('\nLoss completeness:\n');print(loss_coverage)
cat('\nDEFINITION: temporal cluster = chain of events with adjacent starts <=7 days.\n')
cat('Compound-hazard candidate = cross-peril pair <=7 days with shared state token.\n')
cat('Neither is confirmed physically compound without event-footprint validation.\n')
cat('No missing loss was imputed; no reinsurance layer was priced.\n')
