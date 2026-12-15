# ============================================================
# 28B_resume_historical_archive_validation.R
# Fast, bounded, resumable ACCESS-S2 archive validation.
# Reuses script 28's 2,743+ successful per-member .rds caches.
# No network, no SHA256 on new files (can be added after QC), no downloads.
# One local NetCDF member at a time, one 432x324x3 cube (~1.7 MB).
# Run from australian-climate-extremes repository root.
# Requires: data.table, ncdf4
# ============================================================
suppressPackageStartupMessages({library(data.table);library(ncdf4)})

batch_size <- 200L            # bounded run, repeat until complete
land_threshold <- 0.80
extreme_warning_mm <- 5000
coordinate_tolerance <- 1e-6
project <- 'bom_seasonal_forecast_verification'
tab <- file.path('tables',project)
archive <- file.path('data-raw',project,'access_s2_multiseason_1981_2018')
cache_dir <- file.path(tab,'historical_multiseason_validation_cache')
manifest_file <- file.path(tab,'bom_access_s2_multiseason_candidate_manifest_v1.csv')
coverage_file <- file.path(tab,'bom_raw_access_s2_land_coverage_v1.csv')
for(p in c(manifest_file,coverage_file)) if(!file.exists(p)) stop('Missing prerequisite: ',p)
if(!dir.exists(cache_dir)) stop('Existing script 28 validation cache missing')

add_months <- function(date,n) {
  y <- as.integer(format(date,'%Y'));m <- as.integer(format(date,'%m'))
  k <- y*12L+m-1L+n
  as.Date(sprintf('%04d-%02d-01',k%/%12L,k%%12L+1L))
}

manifest <- fread(manifest_file)
required <- c('origin_year','origin_month','forecast_origin','initialisation_date',
              'member_filename','listed')
if(length(setdiff(required,names(manifest)))) stop('Unexpected manifest columns')
manifest[,`:=`(forecast_origin=as.Date(forecast_origin),
               initialisation_date=as.Date(initialisation_date))]
manifest[,member_key:=sprintf('%04d%02d_%s_%s',origin_year,origin_month,
                              format(initialisation_date,'%Y%m%d'),member_filename)]
if(nrow(manifest)!=4104L || any(!manifest$listed) || anyDuplicated(manifest,by='member_key'))
  stop('Expected 4104 unique listed members')
setorder(manifest,origin_year,origin_month,initialisation_date,member_filename)
manifest[,file:=file.path(archive,paste0('raw_pr_native_',member_key,'_three_months.nc'))]
manifest[,cache:=file.path(cache_dir,paste0(member_key,'.rds'))]
if(any(!file.exists(manifest$file))) stop('One or more final NetCDF files are missing')

coverage <- fread(coverage_file)
land <- coverage[is.finite(land_fraction)&land_fraction>=land_threshold]
if(!nrow(land)) stop('No Australian land cells')
land_id <- land$native_lon_index+(land$native_lat_index-1L)*432L
if(any(land_id<1L|land_id>432L*324L)) stop('Invalid land index')

# Cache validity requires an 'ok' result and unchanged source size/mtime.
# Never mistake a failed or unreadable cache for a passed file.
cache_ok <- function(i) {
  p <- manifest$cache[i]
  if(!file.exists(p)) return(FALSE)
  z <- tryCatch(readRDS(p),error=function(e)NULL)
  if(is.null(z) || !identical(as.character(z$status[1]),'ok')) return(FALSE)
  info <- file.info(manifest$file[i])
  isTRUE(as.numeric(z$bytes[1])==as.numeric(info$size)) &&
    isTRUE(as.numeric(z$mtime[1])==as.numeric(info$mtime))
}
message('Checking existing validation cache (no NetCDF reads)...')
ok <- vapply(seq_len(nrow(manifest)),cache_ok,logical(1))
queue <- which(!ok)
message('Previously validated: ',sum(ok),' / 4104; outstanding: ',length(queue))
if(!length(queue)) {
  cat('ALL 4104 VALIDATION CACHES ARE CURRENT AND PASSED.\n')
} else {
  queue <- head(queue,batch_size)
  message('Checking this batch: ',length(queue),' members')
  ref <- nc_open(manifest$file[1])
  ref_lon <- as.numeric(ref$dim$lon$vals)
  ref_lat <- as.numeric(ref$dim$lat$vals)
  nc_close(ref)
  if(length(ref_lon)!=432L||length(ref_lat)!=324L) stop('Unexpected reference grid')
  
  inspect <- function(i) {
    row <- manifest[i]
    info <- file.info(row$file)
    nc <- nc_open(row$file)
    on.exit(try(nc_close(nc),silent=TRUE),add=TRUE)
    v <- nc$var$rainfall_mm
    if(is.null(v) || !identical(vapply(v$dim,function(d)d$name,character(1)),
                                c('lon','lat','time')) ||
       !identical(as.integer(v$varsize),c(432L,324L,3L)) || v$units!='mm')
      stop('Unexpected variable schema')
    if(max(abs(nc$dim$lon$vals-ref_lon))>coordinate_tolerance ||
       max(abs(nc$dim$lat$vals-ref_lat))>coordinate_tolerance)
      stop('Coordinate mismatch')
    units <- nc$dim$time$units
    origin <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$','\\1',units)
    if(!grepl('^days since ',units)||is.na(as.Date(origin))) stop('Bad time units')
    months <- as.Date(format(as.Date(origin)+floor(nc$dim$time$vals),'%Y-%m-01'))
    if(!identical(months,add_months(row$forecast_origin,1:3))) stop('Wrong valid months')
    attrs <- list(forecast_origin=as.character(row$forecast_origin),
                  initialisation_date=as.character(row$initialisation_date),
                  ensemble_member=row$member_filename)
    for(name in names(attrs)) {
      a <- ncatt_get(nc,0,name)
      if(!isTRUE(a$hasatt)||as.character(a$value)!=attrs[[name]])
        stop('Provenance mismatch: ',name)
    }
    # One native cube only; all values and all Australian cells checked.
    z <- ncvar_get(nc,'rainfall_mm',start=c(1L,1L,1L),
                   count=c(432L,324L,3L),collapse_degen=FALSE)
    if(!identical(dim(z),c(432L,324L,3L))) stop('Unexpected cube shape')
    good <- is.finite(z)&z>=0&z<1e19
    missing_global <- sum(!is.finite(z)|z>=1e19)
    negative_global <- sum(is.finite(z)&z<0)
    missing_australian <- sum(!good[land_id])+
      sum(!good[land_id+432L*324L])+
      sum(!good[land_id+2L*432L*324L])
    extreme_global <- sum(good & z>extreme_warning_mm)
    data.table(member_key=row$member_key,origin_year=row$origin_year,
               origin_month=row$origin_month,status='ok',
               missing_global=missing_global,negative_global=negative_global,
               missing_australian=missing_australian,extreme_global=extreme_global,
               maximum_monthly_mm=if(any(good))max(z[good]) else NA_real_,
               bytes=as.numeric(info$size),mtime=as.numeric(info$mtime),
               sha256=NA_character_, # prior script 28 hashes are preserved in old caches
               validation_method='28B local full-cube, no SHA256')
  }
  
  for(k in seq_along(queue)) {
    i <- queue[k]
    message('[',k,'/',length(queue),'] ',manifest$member_key[i])
    ans <- tryCatch(inspect(i),error=function(e)
      data.table(member_key=manifest$member_key[i],status='failed',
                 detail=conditionMessage(e),bytes=as.numeric(file.info(manifest$file[i])$size),
                 mtime=as.numeric(file.info(manifest$file[i])$mtime)))
    temp <- paste0(manifest$cache[i],'.part')
    saveRDS(ans,temp)
    if(!file.rename(temp,manifest$cache[i])) stop('Unable to save cache: ',temp)
    if(ans$status!='ok') message('VALIDATION FAILED: ',ans$detail)
  }
  message('Batch complete. Re-run script 28B for the next ',batch_size,' outstanding members.')
}

# Final summary reads small cache files only, not the 6.3 GB archive.
cache_files <- manifest$cache
exists <- file.exists(cache_files)
passed <- 0L;failed <- 0L
for(p in cache_files[exists]) {
  x <- tryCatch(readRDS(p),error=function(e)NULL)
  if(is.null(x) || x$status[1]!='ok') failed <- failed+1L else passed <- passed+1L
}
cat('\nRESUMABLE MULTISEASON VALIDATION STATUS\n')
cat('Passed cache records:',passed,'\n')
cat('Failed/unreadable cache records:',failed,'\n')
cat('No cache record:',sum(!exists),'\n')
cat('Expected files: 4104\n')
cat('No data acquisition or forecast scoring performed.\n')
