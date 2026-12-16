# 03_acquire_historical_regional_agcd_1900_2018.R
# One-run, resumable acquisition of historical regional AGCD v2 rainfall.
# Uses OPeNDAP ASCII subsets with curl hard timeouts, 1900-1980 only;
# reuses existing 1981-2018 regional series. No full-grid downloads.
# Requires data.table and curl. Run from australian-climate-extremes root.
# Source is AGCD v2, while existing 1981-2018 may be a different version:
# cross-version splice is NOT suitable for trend inference until checked.
suppressPackageStartupMessages({library(data.table);library(curl)})

project <- 'australian_drought_persistence'
out <- file.path('tables',project)
cache <- file.path(out,'year_cache')
dir.create(cache,recursive=TRUE,showWarnings=FALSE)
mask_file <- 'tables/australian_rainfall_variability/02_fixed_regional_grid_masks.csv'
existing_file <- 'tables/australian_rainfall_variability/02_regional_monthly_rainfall_1981_2018.csv'
if(!file.exists(mask_file) || !file.exists(existing_file))
  stop('Missing script 02 masks or 1981-2018 regional series')
mask <- fread(mask_file)
existing <- fread(existing_file)
regions <- c('Southwest_WA','Southeast_Australia','Eastern_Australia')
if(!all(regions %in% mask$region) || !all(regions %in% existing$region))
  stop('Missing expected regions')
# Complete pre-1981 historical period; leave the existing later series intact.
years <- 1900:1980
max_attempts <- 2L
connect_timeout <- 8L
request_timeout <- 90L
retry_delay <- 3
base <- 'https://thredds.nci.org.au/thredds/dodsC/zv2/agcd/v2/precip/total/r005/01month/'

# OPeNDAP ASCII returns one line per time-latitude row, containing lon values.
# Verify all row coordinates and counts before accepting any result.
parse_ascii <- function(txt,ny,nx) {
  lines <- strsplit(txt,'\n',fixed=TRUE)[[1]]
  lines <- trimws(lines)
  rows <- grep('^\\[[0-9]+\\]\\[[0-9]+\\],',lines,value=TRUE)
  if(length(rows)!=12L*ny)
    stop('Unexpected OPeNDAP row count: ',length(rows),' instead of ',12L*ny)
  values <- array(NA_real_,dim=c(nx,ny,12L))
  seen <- matrix(FALSE,nrow=ny,ncol=12L)
  for(line in rows) {
    tag <- sub('^\\[([0-9]+)\\]\\[([0-9]+)\\],.*$','\\1,\\2',line)
    ij <- as.integer(strsplit(tag,',',fixed=TRUE)[[1]])
    if(length(ij)!=2L || anyNA(ij) || ij[1]<0L || ij[1]>11L ||
       ij[2]<0L || ij[2]>=ny || seen[ij[2]+1L,ij[1]+1L])
      stop('Unexpected or duplicate row index')
    z <- strsplit(sub('^[^,]*,','',line),',',fixed=TRUE)[[1]]
    z <- suppressWarnings(as.numeric(trimws(z)))
    if(length(z)!=nx || anyNA(z)) stop('Unexpected rainfall row length or value')
    values[,ij[2]+1L,ij[1]+1L] <- z
    seen[ij[2]+1L,ij[1]+1L] <- TRUE
  }
  if(!all(seen)) stop('Missing OPeNDAP rows')
  values
}

fetch_region <- function(year, region) {
  
  # Select region using ordinary R vector indexing
  selected_rows <- which(
    mask[["region"]] == get("region", envir = environment())
  )
  
  m <- data.table::copy(mask[selected_rows, ])
  
  if (nrow(m) == 0L) {
    stop("No grid cells found for region: ", region)
  }
  
  message(
    "Selected ", region, ": ",
    nrow(m), " land cells"
  )
  setorder(m,lat_index,lon_index)
  lon0 <- min(m$lon_index);lon1 <- max(m$lon_index)
  lat0 <- min(m$lat_index);lat1 <- max(m$lat_index)
  nx <- lon1-lon0+1L;ny <- lat1-lat0+1L
  if(nx<1L || ny<1L || nx*ny>200000L) stop('Unexpected subset extent: ',region)
  # DAP indices are zero-based and order is [time][lat][lon].
  constraint <- sprintf('precip[0:1:11][%d:1:%d][%d:1:%d]',
                        lat0-1L,lat1-1L,lon0-1L,lon1-1L)
  url <- paste0(base,sprintf('agcd_v2_precip_total_r005_monthly_%04d.nc.ascii?',year),constraint)
  last_error <- ''
  for(attempt in seq_len(max_attempts)) {
    result <- tryCatch({
      h <- curl::new_handle(connecttimeout=connect_timeout,timeout=request_timeout,
                            followlocation=TRUE,useragent='regional-drought-study/1.0')
      response <- curl::curl_fetch_memory(url,handle=h)
      if(response$status_code!=200L) stop('HTTP ',response$status_code)
      cube <- parse_ascii(rawToChar(response$content),ny,nx)
      ix <- m$lon_index-lon0+1L
      iy <- m$lat_index-lat0+1L
      weights <- m$area_weight
      if(any(!is.finite(weights)) || abs(sum(weights)-1)>1e-6)
        stop('Invalid fixed regional weights')
      rbindlist(lapply(1:12,function(month) {
        z <- cube[cbind(ix,iy,rep(month,length(ix)))]
        good <- is.finite(z) & z>=0 & z<1e19
        coverage <- sum(weights[good])
        data.table(region=region,year=year,month=month,
                   rainfall_mm=if(coverage>=.99)sum(z[good]*weights[good])/coverage else NA_real_,
                   valid_area_fraction=coverage,source='AGCD_v2')
      }))
    },error=function(e) {last_error <<- conditionMessage(e);NULL})
    if(!is.null(result)) return(result)
    message('  ',region,' ',year,' attempt ',attempt,' failed: ',last_error)
    if(attempt<max_attempts) Sys.sleep(retry_delay)
  }
  stop('Failed ',region,' ',year,': ',last_error)
}

# One atomic CSV per year. Successful years are not downloaded again.
for(year in years) {
  target <- file.path(cache,sprintf('agcd_v2_regional_%04d.csv',year))
  if(file.exists(target)) {
    z <- tryCatch(fread(target),error=function(e)NULL)
    if(!is.null(z) && nrow(z)==36L &&
       !anyDuplicated(z,by=c('region','year','month')) &&
       all(z$year==year) && all(is.finite(z$rainfall_mm)) &&
       setequal(z$region,regions) && all(z$valid_area_fraction>=.99)) {
      message('Cached ',year)
      next
    }
    stop('Existing annual cache invalid; inspect without overwriting: ',target)
  }
  message('Acquiring ',year,' (',year-1899L,'/81)')
  z <- rbindlist(lapply(regions,function(region)fetch_region(year,region)))
  if(nrow(z)!=36L || any(!is.finite(z$rainfall_mm)) ||
     any(z$valid_area_fraction<.99)) stop('Year ',year,' failed quality gate')
  tmp <- paste0(target,'.part')
  fwrite(z,tmp)
  if(!file.rename(tmp,target)) stop('Cannot finalise ',target)
  message('Completed ',year)
}

historical <- rbindlist(lapply(years,function(y)
  fread(file.path(cache,sprintf('agcd_v2_regional_%04d.csv',y)))))
old <- existing[existing$region %in% regions,
                .(region,year,month,rainfall_mm,valid_area_fraction)]
old[,source:='existing_AGCD_1981_2018_version_to_verify']
combined <- rbindlist(list(historical,old),fill=TRUE)
setorder(combined,region,year,month)
if(nrow(combined)!=length(regions)*119L*12L ||
   anyDuplicated(combined,by=c('region','year','month')) ||
   any(!is.finite(combined$rainfall_mm))) stop('Combined monthly panel failed')
fwrite(historical,file.path(out,'03_historical_agcd_v2_1900_1980.csv'))
fwrite(combined,file.path(out,'03_combined_regional_1900_2018_PROVISIONAL.csv'))
cat('\nHISTORICAL REGIONAL ACQUISITION COMPLETE\n')
cat('Historical monthly records:',nrow(historical),'\n')
cat('Combined monthly records:',nrow(combined),'\n')
cat('CRITICAL: 1981 splice joins potentially different AGCD versions.\n')
cat('Do not infer drought trends until version overlap and homogeneity are tested.\n')
