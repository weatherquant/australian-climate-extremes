# ============================================================
# 29_verify_multiseason_access_s2_crps.R
# Raw ACCESS-S2 multiseason retrospective verification, 1996-2018.
# Prequential AGCD climatology: 1981 through year before verification.
# November origin verifies Dec-Feb; last usable origin year 2017.
# Native 432x324 grid, Australian land fraction >= 0.80.
# Read-only source NetCDFs, resumable per-season observation and score CSV.
# Run from australian-climate-extremes repository root.
# Requires: data.table, ncdf4
# ============================================================
suppressPackageStartupMessages({library(data.table);library(ncdf4)})

pilot_only <- FALSE       # First run: 1996, all four seasons
pilot_year <- 1996L
land_threshold <- 0.80
min_valid_land_weight <- 0.99
origin_months <- c(2L,5L,8L,11L)
start_year <- 1981L
verification_years <- 1996:2018
min_training_years <- 15L
project <- 'bom_seasonal_forecast_verification'
tab <- file.path('tables',project)
raw <- file.path('data-raw',project)
cache <- file.path(tab,'multiseason_crps_cache')
dir.create(cache,recursive=TRUE,showWarnings=FALSE)
map_file <- file.path(tab,'bom_agcd_to_raw_access_s2_mapping_v1.csv')
coverage_file <- file.path(tab,'bom_raw_access_s2_land_coverage_v1.csv')
manifest_file <- file.path(tab,'bom_access_s2_multiseason_candidate_manifest_v1.csv')
for(p in c(map_file,coverage_file,manifest_file)) if(!file.exists(p)) stop('Missing prerequisite: ',p)

add_months <- function(date,n) {
  y <- as.integer(format(date,'%Y'));m <- as.integer(format(date,'%m'))
  k <- 12L*y+m-1L+n
  as.Date(sprintf('%04d-%02d-01',k%/%12L,k%%12L+1L))
}

coverage <- fread(coverage_file)
coverage <- coverage[is.finite(land_fraction)&land_fraction>=land_threshold,
                     .(native_lon_index,native_lat_index,native_lon,native_lat,land_fraction)]
setorder(coverage,native_lon_index,native_lat_index)
coverage[,cell_id:=.I]
if(!nrow(coverage) || anyDuplicated(coverage,by=c('native_lon_index','native_lat_index')))
  stop('Invalid verification grid')
map <- fread(map_file)
needed <- c('native_lon_index','native_lat_index','agcd_lon_index','agcd_lat_index','normalized_land_weight')
if(length(setdiff(needed,names(map)))) stop('Unexpected mapping schema')
map <- merge(map,coverage[,.(native_lon_index,native_lat_index,cell_id)],
             by=c('native_lon_index','native_lat_index'),sort=FALSE)
setorder(map,cell_id)
if(!nrow(map) || any(!is.finite(map$normalized_land_weight))) stop('Bad mapping')
weights <- map[,.(total=sum(normalized_land_weight)),by=cell_id]
if(nrow(weights)!=nrow(coverage) || any(abs(weights$total-1)>1e-7))
  stop('Mapping weights must sum to one per cell')
map[,fine_id:=agcd_lon_index+(agcd_lat_index-1L)*886L]

manifest <- fread(manifest_file)
required <- c('origin_year','origin_month','forecast_origin','initialisation_date','member_filename','listed')
if(length(setdiff(required,names(manifest)))) stop('Unexpected manifest schema')
manifest[,`:=`(forecast_origin=as.Date(forecast_origin),initialisation_date=as.Date(initialisation_date))]
if(any(!manifest$listed)) stop('Missing listed members')

# Aggregate one AGCD calendar month, read only one 886x691 field (~2.5MB).
# Observation cache is indexed by actual valid month, including Jan/Feb
# of the following calendar year for November-origin seasons.
obs_month <- function(date) {
  key <- format(date,'%Y%m')
  f <- file.path(cache,paste0('agcd_native_month_',key,'_land80.csv'))
  if(file.exists(f)) {
    z <- fread(f)
  } else {
    y <- as.integer(format(date,'%Y'));m <- as.integer(format(date,'%m'))
    path <- file.path(raw,'agcd_monthly_1981_2018',sprintf('agcd_r005_monthly_%04d.nc',y))
    if(!file.exists(path)) stop('Missing AGCD year: ',y)
    nc <- nc_open(path)
    z <- tryCatch({
      if(!'precip' %in% names(nc$var) ||
         !identical(as.integer(nc$var$precip$varsize),c(886L,691L,12L)))
        stop('Invalid AGCD schema: ',path)
      x <- as.vector(ncvar_get(nc,'precip',start=c(1L,1L,m),
                               count=c(886L,691L,1L),collapse_degen=FALSE))
      val <- x[map$fine_id]
      good <- is.finite(val)&val>=0&val<1e19
      work <- data.table(cell_id=map$cell_id,
                         numerator=ifelse(good,map$normalized_land_weight*val,0),
                         denominator=ifelse(good,map$normalized_land_weight,0))
      a <- work[,.(num=sum(numerator),den=sum(denominator)),by=cell_id]
      setorder(a,cell_id)
      if(nrow(a)!=nrow(coverage) || any(a$den<min_valid_land_weight))
        stop('Incomplete observational land coverage: ',key)
      data.table(cell_id=a$cell_id,rainfall_mm=a$num/a$den)
    },finally=nc_close(nc))
    fwrite(z,paste0(f,'.part'))
    if(!file.rename(paste0(f,'.part'),f)) stop('Could not finalise observation cache')
  }
  setorder(z,cell_id)
  if(nrow(z)!=nrow(coverage) || !identical(z$cell_id,coverage$cell_id) ||
     any(!is.finite(z$rainfall_mm))) stop('Invalid observation cache: ',key)
  z$rainfall_mm
}

obs_season <- function(year,origin_month) {
  start <- as.Date(sprintf('%04d-%02d-01',year,origin_month))
  target <- add_months(start,1:3)
  if(max(target)>as.Date('2018-12-01')) stop('Season beyond local AGCD coverage')
  Reduce('+',lapply(target,obs_month))
}

# Empirical CRPS: E|X-y| - 0.5 E|X-X'|, efficient sorted-sample formula.
crps <- function(x,y) {
  n <- length(x)
  if(n<2L || any(!is.finite(x)) || !is.finite(y)) return(NA_real_)
  z <- sort(x)
  mean(abs(z-y))-sum((2*seq_len(n)-n-1)*z)/n^2
}

forecast_matrix <- function(year,origin_month) {
  origin <- as.Date(sprintf('%04d-%02d-01',year,origin_month))
  # Explicit column/argument comparison avoids data.table shadowing.
  target_year <- as.integer(year)
  target_month <- as.integer(origin_month)
  
  mm <- manifest[
    manifest$origin_year == target_year &
      manifest$origin_month == target_month
  ]
  setorder(mm,initialisation_date,member_filename)
  if(nrow(mm)!=27L || anyDuplicated(mm,by=c('initialisation_date','member_filename')) ||
     !setequal(mm$initialisation_date,origin-8:0))
    stop('Incomplete 27-member ensemble: ',year,'/',origin_month)
  ids <- coverage$native_lon_index+(coverage$native_lat_index-1L)*432L
  out <- matrix(NA_real_,nrow=nrow(coverage),ncol=27L)
  for(k in seq_len(27L)) {
    key <- sprintf('%04d%02d_%s_%s',year,origin_month,
                   format(mm$initialisation_date[k],'%Y%m%d'),mm$member_filename[k])
    path <- file.path(raw,'access_s2_multiseason_1981_2018',
                      paste0('raw_pr_native_',key,'_three_months.nc'))
    if(!file.exists(path)) stop('Missing forecast member: ',key)
    nc <- nc_open(path)
    v <- tryCatch({
      if(!'rainfall_mm' %in% names(nc$var) ||
         !identical(as.integer(nc$var$rainfall_mm$varsize),c(432L,324L,3L)))
        stop('Unexpected forecast schema: ',key)
      z <- ncvar_get(nc,'rainfall_mm',start=c(1L,1L,1L),
                     count=c(432L,324L,3L),collapse_degen=FALSE)
      as.vector(z[,,1])[ids]+as.vector(z[,,2])[ids]+as.vector(z[,,3])[ids]
    },finally=nc_close(nc))
    if(any(!is.finite(v)|v<0)) stop('Invalid Australian member values: ',key)
    out[,k] <- v
  }
  out
}

# Expanding prequential reference; never includes verifying or future year.
score_case <- function(year,om) {
  target <- add_months(as.Date(sprintf('%04d-%02d-01',year,om)),1:3)
  if(max(target)>as.Date('2018-12-01')) return(NULL)
  train <- start_year:(year-1L)
  if(length(train)<min_training_years) stop('Insufficient training years')
  reference <- vapply(train,function(y)obs_season(y,om),numeric(nrow(coverage)))
  if(is.null(dim(reference))) reference <- matrix(reference,ncol=1L)
  observed <- obs_season(year,om)
  forecast <- forecast_matrix(year,om)
  raw_crps <- vapply(seq_along(observed),function(i)crps(forecast[i,],observed[i]),numeric(1))
  clim_crps <- vapply(seq_along(observed),function(i)crps(reference[i,],observed[i]),numeric(1))
  if(any(!is.finite(raw_crps)|!is.finite(clim_crps))) stop('Nonfinite CRPS')
  ans <- copy(coverage)
  ans[,`:=`(year=year,origin_month=om,n_training_years=length(train),
            observed_mm=observed,forecast_mean_mm=rowMeans(forecast),
            climatology_mean_mm=rowMeans(reference),
            crps_raw_mm=raw_crps,crps_climatology_mm=clim_crps,
            crps_difference_mm=clim_crps-raw_crps)]
  ans
}

scope_years <- if(pilot_only) pilot_year else verification_years
for(y in scope_years) for(om in origin_months) {
  if(y==2018L && om==11L) next
  f <- file.path(cache,sprintf('crps_%04d_origin%02d_land80_v1.csv',y,om))
  if(file.exists(f)) {message('Reusing ',y,' origin ',om);next}
  message('Scoring ',y,' origin ',om)
  ans <- score_case(y,om)
  if(is.null(ans)) next
  fwrite(ans,paste0(f,'.part'))
  if(!file.rename(paste0(f,'.part'),f)) stop('Could not finalise score cache: ',f)
  message('Completed ',y,' origin ',om)
}

# In full mode require every eligible case before producing final summaries.
expected <- CJ(year=verification_years,origin_month=origin_months)
expected <- expected[!(year==2018L & origin_month==11L)]
expected[,path:=file.path(cache,sprintf('crps_%04d_origin%02d_land80_v1.csv',year,origin_month))]
if(!pilot_only && any(!file.exists(expected$path))) stop('Incomplete annual-season scoring panel')
selected <- if(pilot_only) expected[year==pilot_year] else expected
scores <- rbindlist(lapply(selected$path,fread))
if(anyDuplicated(scores,by=c('year','origin_month','cell_id'))) stop('Duplicate scores')
season <- scores[,.(n_years=uniqueN(year),n_cases=.N,
                    mean_raw_crps_mm=mean(crps_raw_mm),
                    mean_climatology_crps_mm=mean(crps_climatology_mm),
                    crpss=1-mean(crps_raw_mm)/mean(crps_climatology_mm)),by=origin_month]
setorder(season,origin_month)
annual <- scores[,.(n_cells=.N,mean_raw_crps_mm=mean(crps_raw_mm),
                    mean_climatology_crps_mm=mean(crps_climatology_mm),
                    crpss=1-mean(crps_raw_mm)/mean(crps_climatology_mm)),by=.(year,origin_month)]
spatial <- scores[,.(n_years=.N,mean_raw_crps_mm=mean(crps_raw_mm),
                     mean_climatology_crps_mm=mean(crps_climatology_mm),
                     crpss=if(mean(crps_climatology_mm)>0)
                       1-mean(crps_raw_mm)/mean(crps_climatology_mm) else NA_real_),
                  by=.(origin_month,cell_id,native_lon,native_lat,land_fraction)]
label <- if(pilot_only) 'pilot1996' else '1996_2018'
fwrite(season,file.path(tab,paste0('bom_access_s2_multiseason_crps_summary_',label,'.csv')))
fwrite(annual,file.path(tab,paste0('bom_access_s2_multiseason_annual_crps_',label,'.csv')))
fwrite(spatial,file.path(tab,paste0('bom_access_s2_multiseason_spatial_crps_',label,'.csv')))
cat('\nMULTISEASON RAW ACCESS-S2 CRPS SCORING COMPLETE\n')
cat('Pilot mode:',pilot_only,'\n')
print(season)
cat('CAUTION: retrospective RAW hindcasts, not issued operational forecasts.\n')
cat('Single-year pilot is not a skill assessment. Uncertainty and driver interactions follow.\n')
