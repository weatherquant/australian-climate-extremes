# ============================================================
# 20_analyse_access_s2_climate_regime_dependence.R
# REPLACEMENT: validated LOCAL HadISST Nino3.4, HadISST DMI, CPC AAO
# Raw ACCESS-S2 March hindcasts, April-June rainfall, 1996-2018.
# Descriptive regime analysis, NOT driver forecast verification.
# No network access, no new downloads, no spatial independence claims.
# Run from australian-climate-extremes repository root.
# Requires: data.table, ggplot2, digest
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(digest)
})

project <- 'bom_seasonal_forecast_verification'
index_dir <- file.path('data-raw', project, 'climate_indices')
table_dir <- file.path('tables', project)
meta_dir <- file.path('metadata', project)
figure_dir <- file.path('figures', project)
for (d in c(table_dir, meta_dir, figure_dir))
  dir.create(d, recursive=TRUE, showWarnings=FALSE)

files <- c(
  ENSO=file.path(index_dir, 'nino34_hadisst.csv'),
  IOD=file.path(index_dir, 'dmi_had_monthly.txt'),
  SAM=file.path(index_dir, 'aao_cpc_monthly.txt')
)
if(any(!file.exists(files))) stop('Missing local index file(s): ',
                                  paste(names(files)[!file.exists(files)],collapse=', '))

verification_years <- 1996:2018
min_group_n <- 5L
n_boot <- 4000L
seed <- 20261210L
enso_threshold <- 0.5   # Exploratory monthly Jan-Feb anomaly categories
DMI_threshold <- 0.4    # Exploratory, not official IOD event classification
set.seed(seed)

# ---------- Parse only the verified local file formats ----------
read_hadisst <- function(path) {
  z <- fread(path, check.names=FALSE)
  if(ncol(z)!=2L || names(z)[1]!='Date' ||
     !grepl('NINA34',names(z)[2],fixed=TRUE))
    stop('Unexpected HadISST Nino3.4 CSV header: ',paste(names(z),collapse=' | '))
  setnames(z,c('date','value'))
  z[,date:=as.Date(date)]
  z[,value:=as.numeric(value)]
  z[value<=-99,value:=NA_real_]
  if(anyNA(z$date)) stop('Unparseable ENSO dates')
  z[,`:=`(year=as.integer(format(date,'%Y')),
          month=as.integer(format(date,'%m')))]
  z[,.(year,month,value)]
}

read_dmi <- function(path) {
  lines <- trimws(readLines(path,warn=FALSE))
  rows <- lapply(lines,function(line) {
    tok <- strsplit(line,'[[:space:]]+')[[1]]
    if(length(tok)!=13L) return(NULL)
    v <- suppressWarnings(as.numeric(tok))
    if(anyNA(v) || v[1]<1800 || v[1]>2100) return(NULL)
    data.table(year=as.integer(v[1]),month=1:12,value=v[-1])
  })
  z <- rbindlist(rows)
  if(!nrow(z)) stop('No DMI data parsed')
  z[abs(value)>100,value:=NA_real_]
  z
}

read_aao <- function(path) {
  lines <- trimws(readLines(path,warn=FALSE))
  rows <- lapply(lines,function(line) {
    tok <- strsplit(line,'[[:space:]]+')[[1]]
    if(length(tok)<3L) return(NULL)
    v <- suppressWarnings(as.numeric(tok[1:3]))
    if(anyNA(v) || v[1]<1979 || v[1]>2100 || v[2]<1 || v[2]>12)
      return(NULL)
    data.table(year=as.integer(v[1]),month=as.integer(v[2]),value=v[3])
  })
  z <- rbindlist(rows)
  if(!nrow(z)) stop('No CPC AAO data parsed')
  z[abs(value)>100,value:=NA_real_]
  z
}

enso <- read_hadisst(files['ENSO'])
iod <- read_dmi(files['IOD'])
sam <- read_aao(files['SAM'])

validate <- function(z,label) {
  if(anyDuplicated(z,by=c('year','month'))) stop('Duplicate ',label,' year/month')
  x <- z[year %in% verification_years & month %in% 1:6]
  if(nrow(x)!=length(verification_years)*6L ||
     uniqueN(x$year)!=length(verification_years) ||
     any(x[, .N,by=year]$N!=6L) || any(!is.finite(x$value)))
    stop('Incomplete or invalid ',label,' Jan-Jun 1996-2018 coverage')
  setorder(z,year,month)
  message(label,': 138 Jan-Jun records, 23 years, no missing values')
  invisible(TRUE)
}
validate(enso,'ENSO HadISST')
validate(iod,'IOD HadISST DMI')
validate(sam,'SAM proxy CPC AAO')

provenance <- data.table(
  driver=names(files),file=unname(files),
  sha256=vapply(files,function(f)digest(file=f,algo='sha256',serialize=FALSE),character(1)),
  index_definition=c('HadISST Nino3.4 monthly SST anomaly; baseline to confirm from source metadata',
                     'HadISST Indian Ocean Dipole Mode Index (west minus east SST anomaly)',
                     'CPC Antarctic Oscillation index; EOF-based SAM proxy'),
  checked_on=as.character(Sys.Date())
)
fwrite(provenance,file.path(meta_dir,'bom_regime_index_provenance_v2.csv'))

# Jan-Feb mean is a retrospective description of the pre-March climate
# state. It is not proof that these final/revised index values were available
# on the actual March issue date. Apr-Jun describes realised conditions.
annual_index <- function(z,prefix) {
  before <- z[year %in% verification_years & month %in% 1:2,
              .(janfeb=mean(value)),by=year]
  after <- z[year %in% verification_years & month %in% 4:6,
             .(aprjun=mean(value)),by=year]
  out <- merge(before,after,by='year')
  setnames(out,c('janfeb','aprjun'),paste0(prefix,c('_janfeb','_aprjun')))
  out
}
regimes <- Reduce(function(a,b)merge(a,b,by='year'),
                  list(annual_index(enso,'enso'),annual_index(iod,'iod'),annual_index(sam,'sam')))
if(nrow(regimes)!=23L) stop('Expected 23 annual regime rows')
regimes[,`:=`(
  enso_phase=fifelse(enso_janfeb>=enso_threshold,'Positive Nino3.4',
                     fifelse(enso_janfeb<=-enso_threshold,'Negative Nino3.4','Near-neutral Nino3.4')),
  iod_phase=fifelse(iod_janfeb>=DMI_threshold,'Positive DMI',
                    fifelse(iod_janfeb<=-DMI_threshold,'Negative DMI','Near-neutral DMI'))
)]
fwrite(regimes,file.path(table_dir,'bom_access_s2_regime_indices_1996_2018_v2.csv'))

score_file <- file.path(table_dir,'bom_access_s2_raw_annual_crps_1996_2018_v1.csv')
if(!file.exists(score_file)) stop('Missing script 18 annual CRPS summary: ',score_file)
scores <- fread(score_file)
needed <- c('year','mean_raw_crps_mm','mean_climatology_crps_mm')
if(length(setdiff(needed,names(scores)))) stop('Unexpected annual score columns')
if(anyDuplicated(scores,by='year') || !setequal(scores$year,verification_years))
  stop('Scores must contain each 1996-2018 year exactly once')
joined <- merge(scores,regimes,by='year')
joined[,`:=`(crps_improvement_mm=mean_climatology_crps_mm-mean_raw_crps_mm,
             annual_crpss=1-mean_raw_crps_mm/mean_climatology_crps_mm)]
fwrite(joined,file.path(table_dir,'bom_access_s2_regime_annual_panel_v2.csv'))

# Bootstrap entire annual observations, not individual spatial cells.
# Groups below five years get NO uncertainty interval or inference label.
boot_ratio <- function(z) {
  if(nrow(z)<min_group_n) return(c(NA_real_,NA_real_))
  draws <- replicate(n_boot,{
    ii <- sample.int(nrow(z),nrow(z),replace=TRUE)
    1-mean(z$mean_raw_crps_mm[ii])/mean(z$mean_climatology_crps_mm[ii])
  })
  as.numeric(quantile(draws,c(.025,.975),names=FALSE))
}
regime_summary <- rbindlist(lapply(c('enso_phase','iod_phase'),function(field) {
  rbindlist(lapply(unique(joined[[field]]),function(level) {
    z <- joined[get(field)==level]
    ci <- boot_ratio(z)
    data.table(driver=field,regime=level,n_years=nrow(z),
               mean_raw_crps_mm=mean(z$mean_raw_crps_mm),
               mean_climatology_crps_mm=mean(z$mean_climatology_crps_mm),
               crpss=1-mean(z$mean_raw_crps_mm)/mean(z$mean_climatology_crps_mm),
               lower_95=ci[1],upper_95=ci[2],
               exploratory_interval_available=nrow(z)>=min_group_n)
  }))
}))
fwrite(regime_summary,file.path(table_dir,'bom_access_s2_regime_summary_v2.csv'))

# Continuous associations are descriptive rank correlations with 23 years.
association <- rbindlist(lapply(c('enso','iod','sam'),function(driver) {
  rbindlist(lapply(c('janfeb','aprjun'),function(window) {
    name <- paste0(driver,'_',window)
    data.table(driver=driver,window=window,n_years=nrow(joined),
               spearman_rho=cor(joined[[name]],joined$crps_improvement_mm,method='spearman'))
  }))
}))
fwrite(association,file.path(table_dir,'bom_access_s2_regime_associations_v2.csv'))

for(driver in c('enso','iod','sam')) {
  col <- paste0(driver,'_janfeb')
  p <- ggplot(joined,aes(x=.data[[col]],y=crps_improvement_mm))+
    geom_hline(yintercept=0,linetype='dashed',colour='grey50')+
    geom_point(colour='#2166ac',size=2.5)+
    geom_text(aes(label=year),vjust=-.6,size=2.7,check_overlap=TRUE)+
    labs(title=paste('March ACCESS-S2 rainfall performance and',toupper(driver)),
         subtitle='Observed Jan-Feb index; 23 annual cases. Exploratory, not causal.',
         x=paste(toupper(driver),'Jan-Feb observed index'),
         y='Climatology minus ACCESS-S2 CRPS (mm); negative favours climatology')+
    theme_minimal(base_size=11)
  ggsave(file.path(figure_dir,paste0('bom_access_s2_',driver,'_regime_exploratory_v2.png')),
         p,width=9,height=6,dpi=250)
}

cat('\nVALIDATED-INPUT CLIMATE REGIME ANALYSIS COMPLETE\n')
cat('Annual cases:',nrow(joined),'\n')
cat('\nRegime summaries:\n');print(regime_summary)
cat('\nContinuous associations:\n');print(association)
cat('\nCAUTIONS:\n')
cat('* ENSO and IOD phase thresholds are exploratory Jan-Feb anomaly bins, not official event definitions.\n')
cat('* SAM uses the CPC AAO proxy; no phase thresholds are imposed.\n')
cat('* Final historical index values may have been revised after forecast issuance.\n')
cat('* Apr-Jun indices are realised conditions, not March forecast information.\n')
cat('* No ACCESS-S2 ENSO/IOD/SAM driver forecasts have been evaluated.\n')
cat('* Twenty-three years are insufficient for confident multi-driver interaction claims.\n')
