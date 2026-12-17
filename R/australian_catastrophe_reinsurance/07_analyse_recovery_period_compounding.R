# 07_analyse_recovery_period_compounding.R
# Recovery-period recurrence of ICA weather-event candidates, 1968-2025.
# Run from australian-climate-extremes repository root in RStudio.
# Packages: data.table, ggplot2. No downloads or model refitting.
# Event-level outputs are LOCAL_RESTRICTED pending ICA reuse approval.
# Assumption: each Undeclared row is an independent candidate event.
# NOT a causal compound-hazard classification or insurer portfolio valuation.

suppressPackageStartupMessages({library(data.table);library(ggplot2)})
root <- 'australian_catastrophe_reinsurance'
tab <- file.path('tables',root);fig <- file.path('figures',root)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
input <- file.path(tab,'02_ica_event_records_LOCAL_RESTRICTED.csv')
if(!file.exists(input))stop('Run script 02 first: ',input)
d <- fread(input,na.strings=c('','NA'))
need <- c('source_excel_row','cat_name','event_name','start_date','state',
          'town','postcode','type','weather_review_class',
          'normalised_loss_2022_numeric')
if(length(setdiff(need,names(d))))stop('Missing ICA fields: ',paste(setdiff(need,names(d)),collapse=', '))
d[,start_date:=as.Date(start_date)]
d[,year:=as.integer(format(start_date,'%Y'))]
d <- d[!is.na(start_date)&year>=1968L&year<=2025L&
         weather_review_class=='WEATHER_CANDIDATE']
d[,record_id:=sprintf('ICA_ROW_%04d',as.integer(source_excel_row))]
if(anyDuplicated(d,by='record_id'))stop('Duplicate source row IDs')
d[,peril:=fcase(grepl('cyclon',type,ignore.case=TRUE),'Cyclone',
                grepl('flood',type,ignore.case=TRUE),'Flood',
                grepl('bushfire',type,ignore.case=TRUE),'Bushfire',
                grepl('hail',type,ignore.case=TRUE),'Hail',
                grepl('storm',type,ignore.case=TRUE),'Storm',default='Other')]
d[,loss_known:=is.finite(normalised_loss_2022_numeric)&normalised_loss_2022_numeric>=0]

# Spatial matching hierarchy. Postcodes are strong screens, town strings
# moderate screens, state codes weak screens. None is a validated footprint.
states <- c('QLD','NSW','VIC','TAS','SA','WA','NT','ACT')
fullnames <- c('QUEENSLAND'='QLD','NEW SOUTH WALES'='NSW','VICTORIA'='VIC',
               'TASMANIA'='TAS','SOUTH AUSTRALIA'='SA','WESTERN AUSTRALIA'='WA',
               'NORTHERN TERRITORY'='NT','AUSTRALIAN CAPITAL TERRITORY'='ACT')
parse_states <- function(s) {
  if(is.na(s)||!nzchar(trimws(s)))return(character())
  s <- toupper(s)
  for(nm in names(fullnames))s <- gsub(nm,paste0(' ',fullnames[[nm]],' '),s,fixed=TRUE)
  unique(intersect(strsplit(trimws(gsub('[^A-Z]+',' ',s)),' +')[[1]],states))
}
parse_postcodes <- function(s) {
  if(is.na(s)||!nzchar(trimws(s)))return(character())
  m <- regmatches(s,gregexpr('(?<![0-9])[0-9]{4}(?![0-9])',s,perl=TRUE))[[1]]
  unique(m[nzchar(m)])
}
normalize_town <- function(s) {
  if(is.na(s)||!nzchar(trimws(s)))return(character())
  z <- toupper(trimws(gsub('[^A-Za-z ]',' ',s)))
  z <- gsub(' +',' ',z)
  if(nchar(z)<4L || z %in% c('QUEENSLAND','VICTORIA','NEW SOUTH WALES',
                             'WESTERN AUSTRALIA','SOUTH AUSTRALIA','NORTHERN TERRITORY','AUSTRALIA'))
    return(character())
  z
}
d[,`:=`(state_set=lapply(state,parse_states),
        postcode_set=lapply(postcode,parse_postcodes),
        town_key=lapply(town,normalize_town))]

# Pair every event with subsequent events within 365 days. Count each pair
# once. Same-day entries are retained but flagged; they may be one system.
setorder(d,start_date,record_id)
max_window <- 365L
pairs <- vector('list',1000L);k <- 0L
for(i in seq_len(nrow(d)-1L)) {
  j <- i+1L
  while(j<=nrow(d)) {
    gap <- as.integer(d$start_date[j]-d$start_date[i])
    if(gap>max_window)break
    match_any <- function(a,b)length(a)>0L&&length(b)>0L&&length(intersect(a,b))>0L
    pc <- match_any(d$postcode_set[[i]],d$postcode_set[[j]])
    tc <- match_any(d$town_key[[i]],d$town_key[[j]])
    sc <- match_any(d$state_set[[i]],d$state_set[[j]])
    spatial <- if(pc)'POSTCODE_MATCH' else if(tc)'TOWN_MATCH' else
      if(sc)'STATE_ONLY' else if(length(d$state_set[[i]])&&length(d$state_set[[j]]))
        'KNOWN_DIFFERENT_STATES' else 'LOCATION_UNKNOWN'
    k <- k+1L
    if(k>length(pairs))length(pairs) <- length(pairs)*2L
    pairs[[k]] <- data.table(id1=d$record_id[i],id2=d$record_id[j],
                             date1=d$start_date[i],date2=d$start_date[j],gap_days=gap,
                             peril1=d$peril[i],peril2=d$peril[j],same_peril=d$peril[i]==d$peril[j],
                             spatial_screen=spatial,
                             loss_known1=d$loss_known[i],loss_known2=d$loss_known[j],
                             loss1=if(d$loss_known[i])d$normalised_loss_2022_numeric[i] else NA_real_,
                             loss2=if(d$loss_known[j])d$normalised_loss_2022_numeric[j] else NA_real_)
    j <- j+1L
  }
}
if(k==0L)stop('No candidate event pairs')
p <- rbindlist(pairs[seq_len(k)])
p[,`:=`(strong_location=spatial_screen %in% c('POSTCODE_MATCH','TOWN_MATCH'),
        broad_location=spatial_screen=='STATE_ONLY',
        cross_peril=!same_peril)]
# Recovery scenarios, not measured restoration periods.
windows <- c(30L,90L,180L,365L)
taus <- c(30,90,180,365)
summary <- rbindlist(lapply(windows,function(w) {
  z <- p[gap_days>0L & gap_days<=w]
  data.table(window_days=w,pairs=nrow(z),
             postcode_or_town=sum(z$strong_location),state_only=sum(z$broad_location),
             cross_peril_strong=sum(z$strong_location&z$cross_peril),
             location_unknown=sum(z$spatial_screen=='LOCATION_UNKNOWN'),
             both_losses_known=sum(z$loss_known1&z$loss_known2))
}))
weighted <- rbindlist(lapply(taus,function(tau) {
  z <- p[gap_days>0L]
  z[,weight:=exp(-gap_days/tau)]
  data.table(tau_days=tau,
             strong_location_weighted=sum(z$weight[z$strong_location]),
             state_only_weighted=sum(z$weight[z$broad_location]),
             cross_peril_strong_weighted=sum(z$weight[z$strong_location&z$cross_peril]))
}))

# Only complete observed-loss pairs can be financially described. The pair
# sum is NOT a portfolio aggregate: an event can appear in many pairs.
p[,both_losses_known:=loss_known1&loss_known2]
p[,pair_known_loss_sum:=fifelse(both_losses_known,loss1+loss2,NA_real_)]
coverage <- p[gap_days>0L & gap_days<=90L,
              .(pairs=.N,both_known=sum(both_losses_known),
                completeness=mean(both_losses_known)),by=spatial_screen]

# Era comparisons for candidate recurrence, not causal or exposure-adjusted.
p[,era:=fifelse(as.integer(format(date2,'%Y'))<1990L,'1968-1989',
                fifelse(as.integer(format(date2,'%Y'))<2010L,'1990-2009','2010-2025'))]
era <- p[gap_days>0L & gap_days<=90L,
         .(pairs=.N,strong_location=sum(strong_location),
           state_only=sum(broad_location),cross_peril_strong=sum(strong_location&cross_peril)),by=era]

fwrite(summary,file.path(tab,'07_recovery_window_summary.csv'))
fwrite(weighted,file.path(tab,'07_exponential_recovery_sensitivity.csv'))
fwrite(coverage,file.path(tab,'07_recovery_pair_loss_completeness.csv'))
fwrite(era,file.path(tab,'07_recovery_era_summary.csv'))
fwrite(p,file.path(tab,'07_recovery_pairs_LOCAL_RESTRICTED.csv'))

# Publication figures: these are screens, not observed recovery trajectories.
g <- ggplot(summary,aes(window_days,postcode_or_town))+
  geom_line(colour='#245c85',linewidth=.8)+geom_point(size=2)+
  scale_x_continuous(breaks=windows)+
  labs(title='Geographically recurrent ICA event-pair candidates',
       subtitle='Postcode/town matches; recovery windows are assumptions, not measured recovery',
       x='Maximum separation (days)',y='Candidate pairs')+theme_bw(base_size=11)
ggsave(file.path(fig,'07_recovery_window_recurrence.png'),g,width=10,height=6,dpi=300)
g <- ggplot(weighted,aes(tau_days,strong_location_weighted))+
  geom_line(colour='#8b4a2f',linewidth=.8)+geom_point(size=2)+
  scale_x_continuous(breaks=taus)+
  labs(title='Exponential recovery-weighted recurrence sensitivity',
       subtitle='Weight exp(-days/tau); counts depend on geography completeness',
       x='Assumed recovery time constant tau (days)',y='Weighted candidate-pair total')+
  theme_bw(base_size=11)
ggsave(file.path(fig,'07_recovery_weight_sensitivity.png'),g,width=10,height=6,dpi=300)

cat('\nRECOVERY-PERIOD COMPOUNDING SCREEN COMPLETE\n')
cat('Weather candidate events:',nrow(d),' candidate pairs within 365 days:',nrow(p),'\n')
cat('\nRecovery windows:\n');print(summary)
cat('\nExponential sensitivity:\n');print(weighted)
cat('\nLoss completeness at 90 days:\n');print(coverage)
cat('\nEra sensitivity:\n');print(era)
cat('\nWARNING: postcode/town matching is a candidate screen, not validated footprint overlap.\n')
cat('Unknown geography remains unknown. A shared state is too broad to confirm recurrence.\n')
cat('No observed recovery duration or damage amplification parameter is estimated.\n')
cat('No null-model excess recurrence or reinsurance valuation is claimed.\n')
