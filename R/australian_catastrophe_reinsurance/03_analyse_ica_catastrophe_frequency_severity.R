# 03_analyse_ica_catastrophe_frequency_severity.R
# Exploratory ICA declared/undeclared event counts and loss completeness.
# Run from australian-climate-extremes project root in RStudio.
# Packages: data.table, ggplot2. No downloads, no original workbook changes.
# Event-level outputs remain LOCAL RESTRICTED pending ICA rights review.
# ASSUMPTION: Each 'Undeclared' workbook row is a distinct event.
# This is an exploratory counting rule, NOT a verified event-identity fact.
# Sensitivity to duplicate event descriptions must be assessed before publication.

suppressPackageStartupMessages({library(data.table);library(ggplot2)})
project <- 'australian_catastrophe_reinsurance'
tab <- file.path('tables',project)
fig <- file.path('figures',project)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
input <- file.path(tab,'02_ica_event_records_LOCAL_RESTRICTED.csv')
if(!file.exists(input)) stop('Run script 02 first: ',input)
d <- fread(input,na.strings=c('','NA'))
required <- c('source_excel_row','cat_name','event_name','start_date','finish_date',
              'state','type','weather_review_class','normalised_loss_2022_numeric',
              'original_loss_numeric','declaration_class')
if(length(setdiff(required,names(d))))stop('Missing required fields: ',
                                           paste(setdiff(required,names(d)),collapse=', '))
if(anyDuplicated(d,by='source_excel_row'))stop('Duplicate source row numbers')

# Remove clearly non-event workbook headings, but retain all Undeclared rows.
d[,cat_name:=trimws(cat_name)]
d[,record_id:=sprintf('ICA_ROW_%04d',as.integer(source_excel_row))]
d[,declaration_class_v3:=fifelse(grepl('^CAT',cat_name,ignore.case=TRUE),'CAT',
                                 fifelse(grepl('^SE',cat_name,ignore.case=TRUE),'SE',
                                         fifelse(tolower(cat_name)=='undeclared','UNDECLARED','OTHER')))]
metadata_rows <- d[declaration_class_v3=='OTHER' &
                     (grepl('historical catastrophe list|october 2026',cat_name,ignore.case=TRUE) |
                        (is.na(event_name)&is.na(start_date)))]
events <- d[!record_id %in% metadata_rows$record_id]
if(anyDuplicated(events,by='record_id'))stop('Record IDs are not unique')

# A declared event can span multiple states; it is counted once nationally.
# No event-level loss is allocated to multiple states.
# Weather candidates are provisional; retain ambiguity explicitly.
events[,start_date:=as.Date(start_date)]
events[,finish_date:=as.Date(finish_date)]
events[,event_year:=as.integer(format(start_date,'%Y'))]
events[,event_month:=as.integer(format(start_date,'%m'))]
events[,`:=`(has_date=!is.na(start_date),
             valid_date=!is.na(start_date)&(is.na(finish_date)|finish_date>=start_date),
             has_normalised_loss=is.finite(normalised_loss_2022_numeric)&
               normalised_loss_2022_numeric>=0,
             has_original_loss=is.finite(original_loss_numeric)&original_loss_numeric>=0)]
events[,date_eligible:=valid_date & event_year>=1900L & event_year<=2026L]
events[,weather_candidate:=weather_review_class=='WEATHER_CANDIDATE']
# Undeclared rows are each separate candidate events; CAT/SE rows also each
# retain a row ID, but repeated codes are flagged for later reconciliation.
events[,id_repeated:=declaration_class_v3 %in% c('CAT','SE') &
         (duplicated(cat_name)|duplicated(cat_name,fromLast=TRUE))]

# Full frequency population includes only dated WEATHER CANDIDATES. No
# automatic inclusion of manual-review or non-weather records.
frequency <- events[date_eligible & weather_candidate]
if(!nrow(frequency))stop('No dated weather candidates; inspect script 02 classification')
min_year <- min(frequency$event_year);max_year <- max(frequency$event_year)
# Full calendar years may not be consistently observed or declared; annual
# zeros below mean 'no workbook events', not necessarily no catastrophes.
annual <- frequency[,.(event_count=.N,with_normalised_loss=sum(has_normalised_loss),
                       sum_observed_normalised_loss=if(any(has_normalised_loss))
                         sum(normalised_loss_2022_numeric[has_normalised_loss]) else NA_real_),by=event_year]
annual <- merge(data.table(event_year=min_year:max_year),annual,
                by='event_year',all.x=TRUE)
annual[is.na(event_count),`:=`(event_count=0L,with_normalised_loss=0L)]
annual[,`:=`(decade=(event_year%/%10L)*10L,
             loss_coverage=ifelse(event_count>0,with_normalised_loss/event_count,NA_real_))]
fwrite(annual,file.path(tab,'03_ica_annual_weather_candidate_counts.csv'))

by_decade <- frequency[,.(records=.N,
                          loss_available=sum(has_normalised_loss),
                          loss_coverage=mean(has_normalised_loss),
                          undeclared_rows=sum(declaration_class_v3=='UNDECLARED'),
                          cat_rows=sum(declaration_class_v3=='CAT'),
                          se_rows=sum(declaration_class_v3=='SE')),
                       by=.(decade=(event_year%/%10L)*10L)]
setorder(by_decade,decade)
fwrite(by_decade,file.path(tab,'03_ica_decadal_completeness.csv'))

by_class <- events[,.(records=.N,dated=sum(date_eligible),
                      weather_candidates=sum(weather_candidate),
                      normalised_loss_available=sum(has_normalised_loss)),
                   by=.(declaration_class_v3,weather_review_class)]
fwrite(by_class,file.path(tab,'03_ica_classification_summary.csv'))

# Coarse peril assignment from event name/type; no manual review yet.
# This is an exploratory keyword map and must not be presented as validated.
peril_text <- tolower(paste(frequency$event_name,frequency$type))
frequency[,peril_candidate:=fcase(
  grepl('cyclon',peril_text),'Cyclone',
  grepl('bushfire|wildfire|fire',peril_text),'Bushfire',
  grepl('flood|inundat',peril_text),'Flood',
  grepl('hail',peril_text),'Hail',
  grepl('storm|wind|tornado|thunder',peril_text),'Storm/wind',
  default='Other/ambiguous')]
peril_summary <- frequency[,.(events=.N,loss_available=sum(has_normalised_loss),
                              loss_coverage=mean(has_normalised_loss),
                              observed_loss_sum=if(any(has_normalised_loss))
                                sum(normalised_loss_2022_numeric[has_normalised_loss]) else NA_real_),
                           by=peril_candidate]
fwrite(peril_summary,file.path(tab,'03_ica_peril_candidate_summary.csv'))

# Inter-event gaps are not independent because events may overlap in time.
setorder(frequency,start_date,record_id)
frequency[,gap_days:=as.numeric(start_date-shift(start_date))]
interval_summary <- frequency[!is.na(gap_days),.(n_gaps=.N,
                                                 median_gap_days=median(gap_days),mean_gap_days=mean(gap_days),
                                                 zero_day_gaps=sum(gap_days==0),gaps_le_7_days=sum(gap_days<=7))]
fwrite(interval_summary,file.path(tab,'03_ica_inter_event_gap_summary.csv'))

# Local-only review of event rows. Not for public Git repositories.
restricted <- frequency[,.(record_id,source_excel_row,cat_name,event_name,
                           start_date,finish_date,state,type,declaration_class_v3,peril_candidate,
                           normalised_loss_2022_numeric,has_normalised_loss,gap_days)]
fwrite(restricted,file.path(tab,'03_ica_weather_events_LOCAL_RESTRICTED.csv'))

# Descriptive figures, not tests of nonstationarity or dependence.
p <- ggplot(annual,aes(event_year,event_count))+
  geom_col(fill='#346d95')+
  labs(title='ICA weather-event candidates by start year',
       subtitle='Undeclared rows counted independently; reporting regime may vary over time',
       x='Event start year',y='Workbook event rows')+theme_bw(base_size=11)
ggsave(file.path(fig,'03_annual_weather_candidate_counts.png'),p,
       width=11,height=6,dpi=300)
p <- ggplot(by_decade,aes(decade,loss_coverage))+
  geom_col(fill='#a56a3a',width=8)+scale_y_continuous(limits=c(0,1))+
  labs(title='Completeness of ICA normalised insured losses by decade',
       subtitle='Among dated weather candidates; missing losses are not zero',
       x='Decade starting',y='Fraction with normalised loss')+theme_bw(base_size=11)
ggsave(file.path(fig,'03_loss_completeness_by_decade.png'),p,
       width=10,height=6,dpi=300)
p <- ggplot(peril_summary,aes(reorder(peril_candidate,events),events))+
  geom_col(fill='#4f8298')+coord_flip()+
  labs(title='Provisional weather-peril classification',
       subtitle='Keyword-based classification; manual validation required',
       x=NULL,y='Candidate event rows')+theme_bw(base_size=11)
ggsave(file.path(fig,'03_provisional_peril_counts.png'),p,
       width=10,height=6,dpi=300)

cat('\nICA EXPLORATORY FREQUENCY AND SEVERITY AUDIT COMPLETE\n')
cat('Rows in source-derived dataset:',nrow(d),'\n')
cat('Metadata rows excluded:',nrow(metadata_rows),'\n')
cat('Undeclared rows retained:',sum(events$declaration_class_v3=='UNDECLARED'),'\n')
cat('Dated weather candidates:',nrow(frequency),'\n')
cat('Candidate years:',min_year,'to',max_year,'\n')
cat('\nDeclaration/weather classification:\n');print(by_class)
cat('\nDecadal normalised-loss completeness:\n');print(by_decade)
cat('\nCandidate peril summary:\n');print(peril_summary)
cat('\nInter-event intervals:\n');print(interval_summary)
cat('\nASSUMPTION: each Undeclared row counted as an independent event.\n')
cat('No weather-classification validation, exposure adjustment or portfolio loss allocation.\n')
cat('No missing loss treated as zero; observed-loss sums are incomplete, not aggregate insured losses.\n')
cat('Do not interpret event-count trends as climate trends without declaration-regime sensitivity.\n')
