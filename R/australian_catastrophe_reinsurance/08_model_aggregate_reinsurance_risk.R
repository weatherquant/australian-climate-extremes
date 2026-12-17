# 08_model_aggregate_reinsurance_risk.R
# ICA event loss limitations, postcode geocoding, and illustrative aggregate risk.
# Run from australian-climate-extremes project root in RStudio.
# Packages: data.table, ggplot2. No internet calls; no model refitting.
# Input event records and geocoding are LOCAL RESTRICTED pending reuse review.
# ASSUMPTION: each 'Undeclared' workbook row is an independent event.
# THIS IS A SCENARIO STUDY, NOT A REINSURANCE PRICE OR AN EXPOSURE MODEL.

suppressPackageStartupMessages({library(data.table);library(ggplot2)})
root <- 'australian_catastrophe_reinsurance'
tab <- file.path('tables',root)
raw <- file.path('data-raw',root)
fig <- file.path('figures',root)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
source_file <- file.path(tab,'02_ica_event_records_LOCAL_RESTRICTED.csv')
if(!file.exists(source_file))stop('Run script 02 first')
d <- fread(source_file,na.strings=c('','NA'))
need <- c('source_excel_row','start_date','weather_review_class','type',
          'normalised_loss_2022_numeric','postcode','state','town')
if(length(setdiff(need,names(d))))stop('Missing source fields')
d[,start_date:=as.Date(start_date)]
d[,year:=as.integer(format(start_date,'%Y'))]
d <- d[!is.na(start_date)&year>=1968L&year<=2025L&
         weather_review_class=='WEATHER_CANDIDATE']
d[,record_id:=sprintf('ICA_ROW_%04d',as.integer(source_excel_row))]
if(anyDuplicated(d,by='record_id'))stop('Duplicate record IDs')
d[,peril:=fcase(grepl('cyclon',type,ignore.case=TRUE),'Cyclone',
                grepl('flood',type,ignore.case=TRUE),'Flood',
                grepl('bushfire',type,ignore.case=TRUE),'Bushfire',
                grepl('hail',type,ignore.case=TRUE),'Hail',
                grepl('storm',type,ignore.case=TRUE),'Storm',default='Other')]
d[,loss_known:=is.finite(normalised_loss_2022_numeric)&
    normalised_loss_2022_numeric>=0]
d[,loss_positive:=loss_known&normalised_loss_2022_numeric>0]

# Optional geocoding. Download the CSV yourself from Matthew Proctor's page
# and save under data-raw/australian_catastrophe_reinsurance/.
# The data describe modern postcode LOCALITY points, not ICA damage footprints.
postcode_file <- file.path(raw,'australian_postcodes.csv')
extract_postcodes <- function(s) {
  if(is.na(s)||!nzchar(trimws(s)))return(character())
  unique(regmatches(s,gregexpr('(?<![0-9])[0-9]{4}(?![0-9])',s,perl=TRUE))[[1]])
}
d[,postcode_list:=lapply(as.character(postcode),extract_postcodes)]
d[,postcode_count:=lengths(postcode_list)]
geo_summary <- data.table(events=nrow(d),with_postcode=sum(d$postcode_count>0),
                          no_postcode=sum(d$postcode_count==0),
                          multi_postcode=sum(d$postcode_count>1))
if(file.exists(postcode_file)) {
  pc <- fread(postcode_file,colClasses=list(character='postcode'))
  setnames(pc,tolower(names(pc)))
  if(!all(c('postcode','lat','long') %in% names(pc)))
    stop('Postcode CSV must have postcode, lat and long columns')
  pc[,postcode:=sprintf('%04d',as.integer(postcode))]
  pc[,`:=`(lat=as.numeric(lat),long=as.numeric(long))]
  pc <- pc[is.finite(lat)&is.finite(long)&lat>=-45&lat<=-9&
             long>=110&long<=155]
  # One postcode can have several localities; never choose a coordinate
  # arbitrarily. Aggregate range and number of distinct coordinate points.
  pc_summary <- pc[,.(n_localities=.N,lat_min=min(lat),lat_max=max(lat),
                      lon_min=min(long),lon_max=max(long),
                      lat_centre=mean(lat),lon_centre=mean(long)),by=postcode]
  postcode_links <- rbindlist(lapply(seq_len(nrow(d)),function(i) {
    codes <- d$postcode_list[[i]]
    if(!length(codes)) return(NULL)
    data.table(record_id=d$record_id[i],postcode=codes)
  }))
  if(is.null(postcode_links))postcode_links <- data.table(record_id=character(),postcode=character())
  postcode_links <- merge(postcode_links,pc_summary,by='postcode',all.x=TRUE)
  postcode_links[,geocode_usable:=is.finite(lat_centre)]
  # Coordinate centres are for exploratory mapping/distance screening only.
  fwrite(postcode_links,file.path(tab,'08_postcode_links_LOCAL_RESTRICTED.csv'))
  geo_summary[,`:=`(postcode_links=nrow(postcode_links),
                    geocoded_links=sum(postcode_links$geocode_usable),
                    postcode_source='Matthew Proctor, user-downloaded; modern locality points')]
} else {
  geo_summary[,`:=`(postcode_links=NA_integer_,geocoded_links=NA_integer_,
                    postcode_source='NOT PROVIDED: optional CSV absent')]
}
fwrite(geo_summary,file.path(tab,'08_geocoding_coverage.csv'))

# Observed insured-loss completeness by peril and era. A missing financial
# value is UNKNOWN, never a zero-loss event. The available sample is selected.
d[,era:=fifelse(year<1990L,'1968-1989',
                fifelse(year<2010L,'1990-2009','2010-2025'))]
coverage <- d[,.(events=.N,known=sum(loss_known),positive=sum(loss_positive),
                 completeness=mean(loss_known)),by=.(era,peril)]
fwrite(coverage,file.path(tab,'08_loss_coverage_by_peril_era.csv'))

# An observed-only lower-bound sum, NOT total industry insured losses.
observed_annual <- d[,.(candidate_events=.N,reported_events=sum(loss_known),
                        observed_loss_sum=sum(normalised_loss_2022_numeric[loss_known])),by=year]
fwrite(observed_annual,file.path(tab,'08_observed_reported_loss_sums.csv'))

# Illustration uses ONLY the complete-reported-loss non-cyclone subset.
# It avoids equating a missing cyclone loss to zero. Results represent a
# selected recorded-loss distribution, not a whole-industry portfolio.
calibration <- d[peril!='Cyclone'&loss_positive&year>=1990L&year<=2025L]
if(nrow(calibration)<30L)stop('Insufficient positive-loss calibration data')
severity <- calibration$normalised_loss_2022_numeric
if(any(!is.finite(severity))||any(severity<=0))stop('Bad severities')
# Simulated annual event counts: independent monthly Poisson rates by month
# versus resampling whole observed annual month-count vectors. Both use the
# SAME empirical positive severity draws. The latter preserves annual count
# heterogeneity but is NOT a fitted self-exciting or recovery-damage model.
# Different count marginals may remain: do not attribute differences solely
# to dependence. No portfolio exposures or economic premiums are calibrated.
counts <- d[peril!='Cyclone'&year>=1990L&year<=2025L,
            .(n=.N),by=.(year,month=as.integer(format(start_date,'%m')))]
calendar <- CJ(year=1990:2025,month=1:12)
counts <- merge(calendar,counts,by=c('year','month'),all.x=TRUE)
counts[is.na(n),n:=0L]
rate <- counts[,.(lambda=mean(n)),by=month]
setorder(rate,month)
wide <- dcast(counts,year~month,value.var='n')
count_matrix <- as.matrix(wide[,-1,with=FALSE])
stopifnot(ncol(count_matrix)==12L,nrow(count_matrix)==36L)

set.seed(8082026)
B <- 5000L
simulate_one <- function(mode) {
  n <- if(mode=='independent_monthly_poisson')
    rpois(12L,rate$lambda) else count_matrix[sample.int(nrow(count_matrix),1L),]
  k <- sum(n)
  if(k==0L)return(0)
  sum(sample(severity,k,replace=TRUE))
}
independent <- replicate(B,simulate_one('independent_monthly_poisson'))
annual_block <- replicate(B,simulate_one('annual_block_resampling'))
# Layer attachment and limit are scenario definitions, based on the pooled
# simulated annual losses. Both scenarios use exactly the same monetary basis.
pooled <- c(independent,annual_block)
attachment <- unname(quantile(pooled,.90))
limit <- unname(quantile(pooled,.99))-attachment
if(!is.finite(limit)||limit<=0)stop('Invalid illustrative layer')
layer <- function(s)pmin(pmax(s-attachment,0),limit)
metrics <- function(s,model) {
  q <- unname(quantile(s,.99))
  data.table(model=model,simulations=length(s),mean_annual_loss=mean(s),
             var99=q,expected_shortfall99=mean(s[s>=q]),
             attachment_probability=mean(s>attachment),
             expected_layer_payout=mean(layer(s)),
             attachment=attachment,limit=limit)
}
results <- rbindlist(list(metrics(independent,'independent_monthly_poisson'),
                          metrics(annual_block,'annual_block_resampling')))
fwrite(results,file.path(tab,'08_illustrative_aggregate_risk_metrics.csv'))
# No event-level or source data in public-facing simulation draws.
sim <- data.table(model=rep(c('independent_monthly_poisson',
                              'annual_block_resampling'),each=B),annual_loss=c(independent,annual_block))
fwrite(sim,file.path(tab,'08_illustrative_aggregate_simulations.csv'))

p <- ggplot(sim,aes(annual_loss,colour=model))+
  stat_ecdf(geom='step',linewidth=.7)+
  labs(title='Illustrative aggregate reported-loss scenarios',
       subtitle='Positive reported non-cyclone severities; NOT actual portfolio loss or premium',
       x='Annual simulated aggregate loss (2022-normalised units)',y='Cumulative probability',
       colour='Count scenario')+theme_bw(base_size=10)
ggsave(file.path(fig,'08_illustrative_aggregate_loss_cdf.png'),p,
       width=11,height=7,dpi=300)
p <- ggplot(results,aes(model,expected_layer_payout,fill=model))+
  geom_col()+
  labs(title='Illustrative expected aggregate-layer payout',
       subtitle='Same attachment and limit in both scenarios; not a market reinsurance price',
       x=NULL,y='Expected layer payout (2022-normalised units)')+
  theme_bw(base_size=10)+theme(legend.position='none',
                               axis.text.x=element_text(angle=15,hjust=1))
ggsave(file.path(fig,'08_illustrative_layer_payout.png'),p,
       width=10,height=6,dpi=300)

cat('\nICA GEOCODING AND ILLUSTRATIVE AGGREGATE RISK COMPLETE\n')
cat('Candidate weather records:',nrow(d),'\n')
cat('\nGeocoding coverage:\n');print(geo_summary)
cat('\nReported-loss completeness by era/peril:\n');print(coverage)
cat('\nIllustrative aggregate risk (NOT reinsurance premium):\n');print(results)
cat('\nLIMITATIONS: missing losses are unknown; observed positive-loss sample\n')
cat('is selected; annual-block resampling does not isolate event clustering;\n')
cat('postcode coordinates are locality proxies, not insured damage footprints.\n')
cat('No recovery amplification or actual insurer exposure was estimated.\n')
