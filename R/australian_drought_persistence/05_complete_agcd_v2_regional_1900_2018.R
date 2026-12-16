# 05_complete_agcd_v2_regional_1900_2018.R
# Resume AGCD v2 regional monthly rainfall acquisition, 1900-2018.
# Reuse 1900-1980 historical caches and 1981-1990 overlap caches.
# Download only missing years (normally 1991-2018), with bounded retries.
# Requires data.table, curl. Run from australian-climate-extremes root.
# No NetCDF downloads; no modification of prior datasets.
suppressPackageStartupMessages({library(data.table);library(curl)})

project <- 'australian_drought_persistence'
out <- file.path('tables',project)
historical_dir <- file.path(out,'year_cache')
overlap_dir <- file.path(out,'agcd_v2_overlap_cache')
new_dir <- file.path(out,'agcd_v2_1991_2018_cache')
dir.create(new_dir,recursive=TRUE,showWarnings=FALSE)
mask_file <- 'tables/australian_rainfall_variability/02_fixed_regional_grid_masks.csv'
if(!file.exists(mask_file)) stop('Missing fixed regional masks from rainfall variability script 02')
mask <- fread(mask_file)
regions <- c('Southwest_WA','Southeast_Australia','Eastern_Australia')
years <- 1900:2018
max_attempts <- 2L
connect_timeout <- 8L
request_timeout <- 90L
retry_delay <- 3
base <- 'https://thredds.nci.org.au/thredds/dodsC/zv2/agcd/v2/precip/total/r005/01month/'

# Validate each source-year cache before reuse. Do not silently overwrite.
valid_year <- function(z,year) {
  if(is.null(z) || nrow(z)!=36L || !all(c('region','year','month') %in% names(z)))return(FALSE)
  if(!all(z$year==year) || !setequal(z$region,regions) ||
     anyDuplicated(z,by=c('region','year','month')))return(FALSE)
  if(!all(z$month %in% 1:12) || any(z[, .N,by=region]$N!=12L))return(FALSE)
  rain_col <- if('rainfall_mm' %in% names(z)) 'rainfall_mm' else
    if('rainfall_v2_mm' %in% names(z)) 'rainfall_v2_mm' else NA_character_
  cover_col <- if('valid_area_fraction' %in% names(z)) 'valid_area_fraction' else
    if('coverage_v2' %in% names(z)) 'coverage_v2' else NA_character_
  if(is.na(rain_col)||is.na(cover_col))return(FALSE)
  all(is.finite(z[[rain_col]])) && all(z[[rain_col]]>=0) &&
    all(is.finite(z[[cover_col]])) && all(z[[cover_col]]>=.99)
}
normalize_year <- function(z,year,origin) {
  if(!valid_year(z,year))stop('Invalid cached AGCD v2 year ',year,' from ',origin)
  rain <- if('rainfall_v2_mm' %in% names(z))z$rainfall_v2_mm else z$rainfall_mm
  coverage <- if('coverage_v2' %in% names(z))z$coverage_v2 else z$valid_area_fraction
  a <- data.table(region=z$region,year=as.integer(z$year),month=as.integer(z$month),
                  rainfall_mm=as.numeric(rain),valid_area_fraction=as.numeric(coverage),
                  source='AGCD_v2',cache_origin=origin)
  setorder(a,region,year,month)
  a
}

parse_ascii <- function(txt,ny,nx) {
  lines <- trimws(strsplit(txt,'\n',fixed=TRUE)[[1]])
  rows <- grep('^\\[[0-9]+\\]\\[[0-9]+\\],',lines,value=TRUE)
  if(length(rows)!=12L*ny)stop('OPeNDAP row count mismatch: ',length(rows),' expected ',12L*ny)
  cube <- array(NA_real_,c(nx,ny,12L))
  seen <- matrix(FALSE,ny,12L)
  for(line in rows) {
    tag <- sub('^\\[([0-9]+)\\]\\[([0-9]+)\\],.*$','\\1,\\2',line)
    ij <- as.integer(strsplit(tag,',',fixed=TRUE)[[1]])
    if(length(ij)!=2L || anyNA(ij) || ij[1]<0L || ij[1]>11L ||
       ij[2]<0L || ij[2]>=ny || seen[ij[2]+1L,ij[1]+1L])stop('Invalid/duplicate DAP row')
    vals <- suppressWarnings(as.numeric(trimws(strsplit(sub('^[^,]*,','',line),',',fixed=TRUE)[[1]])))
    if(length(vals)!=nx || anyNA(vals))stop('Invalid DAP values')
    cube[,ij[2]+1L,ij[1]+1L] <- vals
    seen[ij[2]+1L,ij[1]+1L] <- TRUE
  }
  if(!all(seen))stop('Missing DAP rows')
  cube
}
fetch_region <- function(year,region_name) {
  selected <- which(mask[['region']]==region_name)
  if(!length(selected))stop('No cells for region ',region_name)
  m <- copy(mask[selected]);setorder(m,lat_index,lon_index)
  lon0 <- min(m$lon_index);lon1 <- max(m$lon_index)
  lat0 <- min(m$lat_index);lat1 <- max(m$lat_index)
  nx <- as.integer(lon1-lon0+1L);ny <- as.integer(lat1-lat0+1L)
  if(nx<1L || ny<1L || nx*ny>200000L)stop('Unexpected subset extent: ',region_name)
  constraint <- sprintf('precip[0:1:11][%d:1:%d][%d:1:%d]',lat0-1L,lat1-1L,lon0-1L,lon1-1L)
  url <- paste0(base,sprintf('agcd_v2_precip_total_r005_monthly_%04d.nc.ascii?',year),constraint)
  last_error <- ''
  for(attempt in seq_len(max_attempts)) {
    ans <- tryCatch({
      h <- curl::new_handle(connecttimeout=connect_timeout,timeout=request_timeout,
                            followlocation=TRUE,useragent='agcd-v2-completion/1.0')
      response <- curl::curl_fetch_memory(url,handle=h)
      if(response$status_code!=200L)stop('HTTP ',response$status_code)
      cube <- parse_ascii(rawToChar(response$content),ny,nx)
      ix <- m$lon_index-lon0+1L;iy <- m$lat_index-lat0+1L
      weights <- m$area_weight
      if(any(!is.finite(weights)) || abs(sum(weights)-1)>1e-6)stop('Invalid area weights')
      rbindlist(lapply(1:12,function(month) {
        z <- cube[cbind(ix,iy,rep(month,length(ix)))]
        good <- is.finite(z)&z>=0&z<1e19
        coverage <- sum(weights[good])
        data.table(region=region_name,year=year,month=month,
                   rainfall_mm=if(coverage>=.99)sum(z[good]*weights[good])/coverage else NA_real_,
                   valid_area_fraction=coverage)
      }))
    },error=function(e){last_error <<- conditionMessage(e);NULL})
    if(!is.null(ans))return(ans)
    message('  ',region_name,' ',year,' attempt ',attempt,': ',last_error)
    if(attempt<max_attempts)Sys.sleep(retry_delay)
  }
  stop('Failed ',region_name,' ',year,': ',last_error)
}

# Check all existing source caches first; only missing post-1990 years downloaded.
get_path <- function(y) {
  if(y<=1980L)file.path(historical_dir,sprintf('agcd_v2_regional_%04d.csv',y))
  else if(y<=1990L)file.path(overlap_dir,sprintf('overlap_%04d.csv',y))
  else file.path(new_dir,sprintf('agcd_v2_regional_%04d.csv',y))
}
for(y in years) {
  path <- get_path(y)
  if(file.exists(path)) {
    z <- tryCatch(fread(path),error=function(e)NULL)
    if(!valid_year(z,y))stop('Existing cache invalid, will not overwrite: ',path)
    if(y%%10L==0L || y==2018L)message('Validated cached ',y)
    next
  }
  if(y<=1990L)stop('Required historical/overlap cache missing: ',path)
  message('Acquiring AGCD v2 ',y,' (',y-1990L,'/28 new years)')
  z <- rbindlist(lapply(regions,function(region_name)fetch_region(y,region_name)))
  if(!valid_year(z,y))stop('New annual extraction failed quality gate: ',y)
  tmp <- paste0(path,'.part');fwrite(z,tmp)
  if(!file.rename(tmp,path))stop('Cannot finalise ',path)
  message('Completed ',y)
}

# Assemble one strictly consistent AGCD v2 panel.
all <- rbindlist(lapply(years,function(y) {
  path <- get_path(y)
  normalize_year(fread(path),y,if(y<=1980L)'1900_1980_cache' else
    if(y<=1990L)'1981_1990_overlap_cache' else '1991_2018_cache')
}))
setorder(all,region,year,month)
expected <- length(regions)*length(years)*12L
if(nrow(all)!=expected || anyDuplicated(all,by=c('region','year','month')) ||
   any(!is.finite(all$rainfall_mm)) || any(all$valid_area_fraction<.99))
  stop('Final AGCD v2 panel failed validation')
output <- file.path(out,'05_agcd_v2_regional_monthly_1900_2018.csv')
tmp <- paste0(output,'.part');fwrite(all,tmp)
if(!file.rename(tmp,output))stop('Cannot finalise combined output')
summary <- all[,.(months=.N,first_year=min(year),last_year=max(year),
                  min_coverage=min(valid_area_fraction),mean_monthly_mm=mean(rainfall_mm)),by=region]
fwrite(summary,file.path(out,'05_agcd_v2_completeness_summary.csv'))
cat('\nCONSISTENT AGCD V2 REGIONAL ARCHIVE COMPLETE\n')
cat('Total monthly records:',nrow(all),' expected:',expected,'\n')
print(summary)
cat('Output: ',output,'\n',sep='')
cat('One AGCD version, but historical observing-network homogeneity remains unverified.\n')
