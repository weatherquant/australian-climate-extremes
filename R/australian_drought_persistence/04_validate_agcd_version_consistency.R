# 04_validate_agcd_version_consistency.R
# Compare AGCD v2 monthly regional rainfall with existing 1981-2018 series.
# Bounded OPeNDAP requests, per-year cache, no source files overwritten.
# Run from australian-climate-extremes project root.
# Packages: data.table, curl
suppressPackageStartupMessages({library(data.table);library(curl)})

project <- 'australian_drought_persistence'
out <- file.path('tables',project)
cache <- file.path(out,'agcd_v2_overlap_cache')
dir.create(cache,recursive=TRUE,showWarnings=FALSE)
mask_path <- 'tables/australian_rainfall_variability/02_fixed_regional_grid_masks.csv'
old_path <- 'tables/australian_rainfall_variability/02_regional_monthly_rainfall_1981_2018.csv'
stopifnot(file.exists(mask_path),file.exists(old_path))
mask <- fread(mask_path)
old <- fread(old_path)
regions <- c('Southwest_WA','Southeast_Australia','Eastern_Australia')
years <- 1981:1990
max_attempts <- 2L
connect_timeout <- 8L
request_timeout <- 90L
base <- 'https://thredds.nci.org.au/thredds/dodsC/zv2/agcd/v2/precip/total/r005/01month/'

# OPeNDAP ASCII rows use [time][lat], then lon values. Indices are 0-based.
parse_ascii <- function(txt,ny,nx) {
  lines <- trimws(strsplit(txt,'\n',fixed=TRUE)[[1]])
  rows <- grep('^\\[[0-9]+\\]\\[[0-9]+\\],',lines,value=TRUE)
  if(length(rows)!=12L*ny) stop('Unexpected row count: ',length(rows),' expected ',12L*ny)
  cube <- array(NA_real_,c(nx,ny,12L))
  seen <- matrix(FALSE,ny,12L)
  for(line in rows) {
    tag <- sub('^\\[([0-9]+)\\]\\[([0-9]+)\\],.*$','\\1,\\2',line)
    ij <- as.integer(strsplit(tag,',',fixed=TRUE)[[1]])
    if(length(ij)!=2L || anyNA(ij) || ij[1]<0L || ij[1]>11L ||
       ij[2]<0L || ij[2]>=ny || seen[ij[2]+1L,ij[1]+1L]) stop('Bad/duplicate row index')
    vals <- suppressWarnings(as.numeric(trimws(strsplit(sub('^[^,]*,','',line),',',fixed=TRUE)[[1]])))
    if(length(vals)!=nx || anyNA(vals)) stop('Bad data row')
    cube[,ij[2]+1L,ij[1]+1L] <- vals
    seen[ij[2]+1L,ij[1]+1L] <- TRUE
  }
  if(!all(seen)) stop('Missing data rows')
  cube
}

fetch_region <- function(year,region_name) {
  selected <- which(mask[['region']]==region_name)
  if(!length(selected)) stop('Missing region mask: ',region_name)
  m <- copy(mask[selected])
  setorder(m,lat_index,lon_index)
  lon0 <- min(m$lon_index);lon1 <- max(m$lon_index)
  lat0 <- min(m$lat_index);lat1 <- max(m$lat_index)
  nx <- as.integer(lon1-lon0+1L);ny <- as.integer(lat1-lat0+1L)
  if(nx<1L || ny<1L || nx*ny>200000L) stop('Unexpected extent ',region_name,' ',nx,'x',ny)
  constraint <- sprintf('precip[0:1:11][%d:1:%d][%d:1:%d]',lat0-1L,lat1-1L,lon0-1L,lon1-1L)
  url <- paste0(base,sprintf('agcd_v2_precip_total_r005_monthly_%04d.nc.ascii?',year),constraint)
  error <- ''
  for(attempt in seq_len(max_attempts)) {
    ans <- tryCatch({
      h <- curl::new_handle(connecttimeout=connect_timeout,timeout=request_timeout,
                            followlocation=TRUE,useragent='agcd-version-overlap/1.0')
      response <- curl::curl_fetch_memory(url,handle=h)
      if(response$status_code!=200L) stop('HTTP ',response$status_code)
      cube <- parse_ascii(rawToChar(response$content),ny,nx)
      ix <- m$lon_index-lon0+1L;iy <- m$lat_index-lat0+1L
      w <- m$area_weight
      if(any(!is.finite(w)) || abs(sum(w)-1)>1e-6) stop('Invalid weights')
      rbindlist(lapply(1:12,function(month) {
        values <- cube[cbind(ix,iy,rep(month,length(ix)))]
        good <- is.finite(values) & values>=0 & values<1e19
        coverage <- sum(w[good])
        data.table(region=region_name,year=year,month=month,
                   rainfall_v2_mm=if(coverage>=.99)sum(values[good]*w[good])/coverage else NA_real_,
                   coverage_v2=coverage)
      }))
    },error=function(e){error <<- conditionMessage(e);NULL})
    if(!is.null(ans)) return(ans)
    message('  Retry ',region_name,' ',year,' attempt ',attempt,': ',error)
    if(attempt<max_attempts) Sys.sleep(3)
  }
  stop('Failed ',region_name,' ',year,': ',error)
}

# Validate a cached year against all three regions and all twelve months.
valid_cache <- function(z,year) {
  !is.null(z) && nrow(z)==36L &&
    !anyDuplicated(z,by=c('region','year','month')) &&
    all(z$year==year) && setequal(z$region,regions) &&
    all(is.finite(z$rainfall_v2_mm)) && all(z$coverage_v2>=.99) &&
    all(z$month %in% 1:12) &&
    all(z[, .N,by=region]$N==12L)
}
for(year in years) {
  path <- file.path(cache,sprintf('overlap_%04d.csv',year))
  if(file.exists(path)) {
    z <- tryCatch(fread(path),error=function(e)NULL)
    if(!valid_cache(z,year)) stop('Invalid cache; inspect: ',path)
    message('Cached ',year)
    next
  }
  message('Comparing year ',year,' (',year-min(years)+1L,'/',length(years),')')
  z <- rbindlist(lapply(regions,function(region_name)fetch_region(year,region_name)))
  if(!valid_cache(z,year)) stop('Overlap year failed validation: ',year)
  tmp <- paste0(path,'.part');fwrite(z,tmp)
  if(!file.rename(tmp,path)) stop('Cannot save cache: ',path)
}
v2 <- rbindlist(lapply(years,function(year)fread(file.path(cache,sprintf('overlap_%04d.csv',year)))))
old <- old[old$region %in% regions & old$year %in% years,
           .(region,year,month,rainfall_existing_mm=rainfall_mm,
             coverage_existing=valid_area_fraction)]
if(nrow(old)!=length(years)*12L*length(regions) ||
   anyDuplicated(old,by=c('region','year','month'))) stop('Existing overlap incomplete')
paired <- merge(v2,old,by=c('region','year','month'),all=TRUE)
if(nrow(paired)!=nrow(v2) || anyNA(paired$rainfall_existing_mm) ||
   anyNA(paired$rainfall_v2_mm)) stop('Paired overlap incomplete')
paired[,`:=`(difference_mm=rainfall_v2_mm-rainfall_existing_mm,
             absolute_difference_mm=abs(rainfall_v2_mm-rainfall_existing_mm))]
fwrite(paired,file.path(out,'04_agcd_overlap_monthly_paired_1981_1990.csv'))

metrics <- function(z) {
  a <- z$rainfall_v2_mm;b <- z$rainfall_existing_mm
  data.table(n=length(a),mean_difference_mm=mean(a-b),
             mae_mm=mean(abs(a-b)),rmse_mm=sqrt(mean((a-b)^2)),
             correlation=if(sd(a)>0 && sd(b)>0)cor(a,b) else NA_real_,
             mean_existing_mm=mean(b),mean_v2_mm=mean(a),
             mean_relative_difference_pct=if(mean(b)>0)100*mean(a-b)/mean(b) else NA_real_)
}
regional <- paired[,metrics(.SD),by=region]
monthly <- paired[,metrics(.SD),by=.(region,month)]
paired[,season:=fifelse(month %in% c(12L,1L,2L),'DJF',
                        fifelse(month %in% 3:5,'MAM',fifelse(month %in% 6:8,'JJA','SON')))]
seasonal <- paired[,metrics(.SD),by=.(region,season)]
fwrite(regional,file.path(out,'04_agcd_overlap_regional_metrics.csv'))
fwrite(monthly,file.path(out,'04_agcd_overlap_calendar_month_metrics.csv'))
fwrite(seasonal,file.path(out,'04_agcd_overlap_season_metrics.csv'))

# Fixed monthly thresholds from the EXISTING 1981-2018 series for
# VERSION-DISAGREEMENT diagnostics only. Not drought-trend inference.
old_all <- fread('tables/australian_rainfall_variability/02_regional_monthly_rainfall_1981_2018.csv')
thresholds <- old_all[old_all$region %in% regions,
                      .(threshold_mm=as.numeric(quantile(rainfall_mm,.20,na.rm=TRUE))),by=.(region,month)]
classified <- merge(paired,thresholds,by=c('region','month'),all.x=TRUE)
classified[,`:=`(dry_existing=rainfall_existing_mm<threshold_mm,
                 dry_v2=rainfall_v2_mm<threshold_mm)]
classified[,disagreement:=dry_existing!=dry_v2]
classification <- classified[,.(n=.N,disagreements=sum(disagreement),
                                disagreement_rate=mean(disagreement),dry_existing=sum(dry_existing),
                                dry_v2=sum(dry_v2)),by=region]
fwrite(classified,file.path(out,'04_agcd_overlap_dry_month_classification.csv'))
fwrite(classification,file.path(out,'04_agcd_overlap_classification_summary.csv'))

cat('\nAGCD VERSION OVERLAP CHECK COMPLETE\n')
cat('Overlap: 1981-1990; paired regional months:',nrow(paired),'\n')
print(regional)
cat('\nDry-month classification disagreement (fixed existing-data 20th percentile):\n')
print(classification)
cat('\nNo automatic splice approval. A small mean bias does not guarantee drought-episode consistency.\n')
cat('Review season/month differences and thresholds before any 1900-2018 trend analysis.\n')
