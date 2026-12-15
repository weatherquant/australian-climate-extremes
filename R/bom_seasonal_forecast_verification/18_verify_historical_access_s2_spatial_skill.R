# ============================================================
# 18_verify_historical_access_s2_spatial_skill.R
# BoM ACCESS-S2 RAW March hindcasts: 1996-2018 Apr-Jun CRPS
# Prequential climatology: 1981 through the preceding year (min 15).
# Observations: AGCD r005 monthly, area-weighted to native grid.
# Reuses script 14 mapping. No acquisition or forecast interpolation.
# Resumable annual score and observation caches; bounded RAM.
# Run from australian-climate-extremes repository root.
# Packages: data.table, ncdf4
# ============================================================
suppressPackageStartupMessages({library(data.table); library(ncdf4)})

project <- 'bom_seasonal_forecast_verification'
tables <- file.path('tables',project)
raw <- file.path('data-raw',project)
cache_dir <- file.path(tables,'historical_verification_cache')
dir.create(cache_dir,recursive=TRUE,showWarnings=FALSE)
map_path <- file.path(tables,'bom_agcd_to_raw_access_s2_mapping_v1.csv')
coverage_path <- file.path(tables,'bom_raw_access_s2_land_coverage_v1.csv')
for(p in c(map_path,coverage_path)) if(!file.exists(p)) stop('Missing script 14 output: ',p)

baseline_start <- 1981L
verification_years <- 1996:2018
minimum_training_years <- 15L
land_threshold <- 0.80
minimum_observed_weight <- 0.99
months <- 4:6
# First run only 1996, to validate pipeline. Then set FALSE.
pilot_only <- FALSE
pilot_year <- 1996L
# Reuse caches only if input/configuration unchanged. Delete an affected
# cache deliberately if you change land threshold or mapping.
cache_tag <- 'land80_valid99_v1'

coverage <- fread(coverage_path)
needed_cov <- c('native_lon_index','native_lat_index','native_lon','native_lat','land_fraction')
if(length(setdiff(needed_cov,names(coverage)))) stop('Unexpected coverage schema')
coverage <- coverage[is.finite(land_fraction)&land_fraction>=land_threshold,
                     ..needed_cov]
setorder(coverage,native_lon_index,native_lat_index)
if(!nrow(coverage) || anyDuplicated(coverage,by=c('native_lon_index','native_lat_index')))
  stop('Invalid verification cells')
coverage[,cell_id:=.I]
map <- fread(map_path)
needed_map <- c('native_lon_index','native_lat_index','agcd_lon_index',
                'agcd_lat_index','normalized_land_weight')
if(length(setdiff(needed_map,names(map)))) stop('Unexpected mapping schema')
map <- merge(map,coverage[,.(native_lon_index,native_lat_index,cell_id)],
             by=c('native_lon_index','native_lat_index'),sort=FALSE)
if(!nrow(map)) stop('No mapping weights')
if(any(map$agcd_lon_index<1|map$agcd_lon_index>886|
       map$agcd_lat_index<1|map$agcd_lat_index>691)) stop('Bad AGCD indices')
map[,fine_id:=agcd_lon_index+(agcd_lat_index-1L)*886L]
setorder(map,cell_id)
ws <- map[,.(weight_sum=sum(normalized_land_weight)),by=cell_id]
if(nrow(ws)!=nrow(coverage) || any(abs(ws$weight_sum-1)>1e-7))
  stop('Mapping weight sums not equal to one')
# Fast sparse weighted aggregation: one monthly AGCD grid at a time.
# For a source grid z, sum(w*z)/sum(w) for valid cells.
aggregate_obs <- function(year) {
  path <- file.path(raw,'agcd_monthly_1981_2018',sprintf('agcd_r005_monthly_%04d.nc',year))
  if(!file.exists(path)) stop('Missing AGCD: ',path)
  nc <- nc_open(path)
  on.exit(try(nc_close(nc),silent=TRUE),add=TRUE)
  if(!'precip' %in% names(nc$var) ||
     !identical(as.integer(nc$var$precip$varsize),c(886L,691L,12L)))
    stop('AGCD dimensions differ: ',year)
  seasonal <- numeric(nrow(coverage))
  for(m in months) {
    z <- as.vector(ncvar_get(nc,'precip',start=c(1L,1L,m),
                             count=c(886L,691L,1L),collapse_degen=FALSE))
    x <- z[map$fine_id]
    good <- is.finite(x)&x>=0&x<1e19
    dt <- data.table(cell_id=map$cell_id,
                     numerator=ifelse(good,map$normalized_land_weight*x,0),
                     valid_weight=ifelse(good,map$normalized_land_weight,0))
    a <- dt[,.(numerator=sum(numerator),valid_weight=sum(valid_weight)),by=cell_id]
    setorder(a,cell_id)
    if(nrow(a)!=nrow(coverage) || any(a$valid_weight<minimum_observed_weight))
      stop('Insufficient AGCD land-weight coverage in ',year,' month ',m)
    seasonal <- seasonal+a$numerator/a$valid_weight
    rm(z,x,good,dt,a)
  }
  data.table(cell_id=coverage$cell_id,year=year,observed_mm=seasonal)
}

obs_cache <- function(y) file.path(cache_dir,sprintf('agcd_aprjun_%04d_%s.csv',y,cache_tag))
get_obs <- function(y) {
  path <- obs_cache(y)
  if(file.exists(path)) {
    z <- fread(path)
  } else {
    message('Aggregating AGCD ',y)
    z <- aggregate_obs(y)
    fwrite(z,path)
  }
  setorder(z,cell_id)
  if(nrow(z)!=nrow(coverage) || !identical(z$cell_id,coverage$cell_id) ||
     any(!is.finite(z$observed_mm))) stop('Bad observational cache: ',y)
  z$observed_mm
}

# Empirical CRPS in O(n log n), including self-pairs with zero difference.
crps <- function(x,y) {
  n <- length(x)
  if(n<2L || any(!is.finite(x)) || !is.finite(y)) return(NA_real_)
  xs <- sort(x)
  mean(abs(xs-y))-sum((2*seq_len(n)-n-1)*xs)/n^2
}

forecast_dir <- file.path(raw,'access_s2_raw_march_1981_2018')
get_forecast <- function(y) {
  starts <- c(as.Date(sprintf('%04d-02-%02d',y,21:28)),as.Date(sprintf('%04d-03-01',y)))
  keys <- CJ(initialisation_date=starts,member=sprintf('e%02d',1:3))
  setorder(keys,initialisation_date,member)
  if(nrow(keys)!=27L) stop('Bad ensemble design')
  ids <- coverage$native_lon_index+(coverage$native_lat_index-1L)*432L
  mat <- matrix(NA_real_,nrow=nrow(coverage),ncol=27L)
  for(k in 1:27) {
    key <- sprintf('%s_%s',format(keys$initialisation_date[k],'%Y%m%d'),keys$member[k])
    path <- file.path(forecast_dir,paste0('raw_pr_native_',key,'_aprjun.nc'))
    if(!file.exists(path)) stop('Missing member: ',path)
    nc <- nc_open(path)
    v <- tryCatch({
      if(!'rainfall_mm' %in% names(nc$var) ||
         !identical(as.integer(nc$var$rainfall_mm$varsize),c(432L,324L,3L)))
        stop('Unexpected forecast schema: ',key)
      # One 432x324x3 native cube (~1.7 MB) per member.
      cube <- ncvar_get(nc,'rainfall_mm',start=c(1L,1L,1L),
                        count=c(432L,324L,3L),collapse_degen=FALSE)
      as.vector(cube[,,1])[ids]+as.vector(cube[,,2])[ids]+as.vector(cube[,,3])[ids]
    },finally=nc_close(nc))
    if(length(v)!=nrow(coverage) || any(!is.finite(v)) || any(v<0))
      stop('Invalid Australian rainfall member: ',key)
    mat[,k] <- v
  }
  mat
}

# A climatological sample for verifying year y contains 1981...(y-1).
# This is a strictly expanding prequential benchmark; 1996 is first scored.
years <- if(pilot_only) pilot_year else verification_years
if(any(!years %in% verification_years)) stop('Invalid verification years')
for(y in years) {
  out_file <- file.path(cache_dir,sprintf('crps_%04d_%s.csv',y,cache_tag))
  if(file.exists(out_file)) {message('Reusing scored year ',y);next}
  train_years <- baseline_start:(y-1L)
  if(length(train_years)<minimum_training_years) stop('Insufficient climatology: ',y)
  message('Scoring ',y,' with ',length(train_years),' prior years')
  # Matrix: 1438 cells x at most 37 historical years, ~0.5 MB.
  ref <- vapply(train_years,get_obs,numeric(nrow(coverage)))
  if(is.null(dim(ref))) ref <- matrix(ref,ncol=1L)
  observed <- get_obs(y)
  forecast <- get_forecast(y)
  raw_crps <- vapply(seq_along(observed),function(i)crps(forecast[i,],observed[i]),numeric(1))
  clim_crps <- vapply(seq_along(observed),function(i)crps(ref[i,],observed[i]),numeric(1))
  if(any(!is.finite(raw_crps)|!is.finite(clim_crps))) stop('Nonfinite scores: ',y)
  result <- coverage[,.(cell_id,native_lon_index,native_lat_index,native_lon,native_lat,land_fraction)]
  result[,`:=`(year=y,n_training_years=length(train_years),
               observed_mm=observed,forecast_mean_mm=rowMeans(forecast),
               climatology_mean_mm=rowMeans(ref),crps_raw_mm=raw_crps,
               crps_climatology_mm=clim_crps,crps_difference_mm=clim_crps-raw_crps)]
  fwrite(result,paste0(out_file,'.part'))
  if(!file.rename(paste0(out_file,'.part'),out_file)) stop('Could not finalise ',out_file)
  message('Completed year ',y)
  rm(ref,observed,forecast,raw_crps,clim_crps,result)
  gc(verbose=FALSE)
}

# In full mode, require every year before publishing aggregate scores.
expected_files <- file.path(cache_dir,sprintf('crps_%04d_%s.csv',verification_years,cache_tag))
if(!pilot_only && !all(file.exists(expected_files))) stop('Incomplete annual score archive')
selected_files <- if(pilot_only) file.path(cache_dir,sprintf('crps_%04d_%s.csv',pilot_year,cache_tag)) else expected_files
all_scores <- rbindlist(lapply(selected_files,fread))
if(anyDuplicated(all_scores,by=c('year','cell_id'))) stop('Duplicate year-cell scores')
summary <- all_scores[,.(n_years=.N,
                         mean_raw_crps_mm=mean(crps_raw_mm),
                         mean_climatology_crps_mm=mean(crps_climatology_mm),
                         crpss=if(mean(crps_climatology_mm)>0)
                           1-mean(crps_raw_mm)/mean(crps_climatology_mm) else NA_real_),by=cell_id]
summary <- merge(coverage,summary,by='cell_id')
label <- if(pilot_only) 'pilot_1996' else '1996_2018'
fwrite(summary,file.path(tables,paste0('bom_access_s2_raw_spatial_crps_',label,'_v1.csv')))
year_summary <- all_scores[,.(n_cells=.N,mean_raw_crps_mm=mean(crps_raw_mm),
                              mean_climatology_crps_mm=mean(crps_climatology_mm),
                              ratio_of_mean_scores=1-mean(crps_raw_mm)/mean(crps_climatology_mm)),by=year]
fwrite(year_summary,file.path(tables,paste0('bom_access_s2_raw_annual_crps_',label,'_v1.csv')))
cat('\nHISTORICAL SPATIAL CRPS SCORING COMPLETE\n')
cat('Pilot mode:',pilot_only,'; years scored:',uniqueN(all_scores$year),'\n')
print(year_summary)
cat('Mean across scored year-cell cases:\n')
print(all_scores[,.(raw=mean(crps_raw_mm),climatology=mean(crps_climatology_mm),
                    ratio_of_mean_scores=1-mean(crps_raw_mm)/mean(crps_climatology_mm))])
cat('WARNING: These are retrospective RAW hindcasts, not historical issued outlooks.\n')
cat('Spatial uncertainty and regime conditioning require subsequent analysis.\n')
