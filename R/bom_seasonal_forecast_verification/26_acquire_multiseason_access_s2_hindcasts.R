# ============================================================
# 26_acquire_multiseason_access_s2_hindcasts.R
# Raw ACCESS-S2 multiseason rainfall, native grid, resumable acquisition.
# First stage: four full 27-member ensembles for origin year 2000.
# Later stage: 1981-2018 (explicit switch; no automatic bulk acquisition).
# Run from australian-climate-extremes repository root.
# Requires data.table, ncdf4, digest
# ============================================================
suppressPackageStartupMessages({library(data.table);library(ncdf4);library(digest)})

pilot_only <- FALSE                # TRUE = year 2000 only
pilot_year <- 2000L
first_member_only <- FALSE       # 27 members for each origin in pilot year
origin_months <- c(2L,5L,8L,11L)
all_years <- 1981:2018
# November 2018 forecast targets extend to February 2019. Extraction is
# possible but final verification needs additional observations.
tile_lon <- 64L
tile_lat <- 64L
max_tile_values <- 200000L
max_attempts <- 3L
retry_seconds <- 5
pause_between_members <- 0.2

project <- 'bom_seasonal_forecast_verification'
tab_dir <- file.path('tables',project)
out_dir <- file.path('data-raw',project,'access_s2_multiseason_1981_2018')
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
dir.create(tab_dir,recursive=TRUE,showWarnings=FALSE)
manifest_file <- file.path(tab_dir,'bom_access_s2_multiseason_candidate_manifest_v1.csv')
gates_file <- file.path(tab_dir,'bom_access_s2_multiseason_pilot_gates_v1.csv')
for(p in c(manifest_file,gates_file)) if(!file.exists(p)) stop('Missing prerequisite: ',p)
gates <- fread(gates_file)
if(!all(gates$passed)) stop('Script 24 gates have not all passed')
manifest <- fread(manifest_file)
required <- c('origin_year','origin_month','forecast_origin','initialisation_date',
              'member_filename','dataset_path','listed')
if(length(setdiff(required,names(manifest)))) stop('Unexpected manifest columns')
manifest[,`:=`(forecast_origin=as.Date(forecast_origin),
               initialisation_date=as.Date(initialisation_date))]
if(anyDuplicated(manifest,by=c('origin_year','origin_month','initialisation_date','member_filename')))
  stop('Duplicate member keys in manifest')

years <- if(pilot_only) pilot_year else all_years
selected <- manifest[origin_year %in% years & origin_month %in% origin_months]
setorder(selected,origin_year,origin_month,initialisation_date,member_filename)
if(any(!selected$listed) || anyNA(selected$dataset_path))
  stop('Missing listed archive member in selected scope')
for(y in years) for(om in origin_months) {
  z <- selected[origin_year==y & origin_month==om]
  origin <- as.Date(sprintf('%04d-%02d-01',y,om))
  if(nrow(z)!=27L || !setequal(z$initialisation_date,origin-8:0) ||
     any(z[, .N,by=initialisation_date]$N!=3L))
    stop('Incomplete candidate 27-member ensemble: ',y,' month ',om)
}
if(first_member_only)
  selected <- selected[initialisation_date==forecast_origin & member_filename=='e01']

add_months <- function(date,n) {
  y <- as.integer(format(date,'%Y'));m <- as.integer(format(date,'%m'))
  k <- y*12L+m-1L+n
  as.Date(sprintf('%04d-%02d-01',k%/%12L,k%%12L+1L))
}
days_in_month <- function(date) as.integer(add_months(date,1L)-date)

# Do not rely on R netCDF warning text to determine valid units.
# An OPeNDAP parser error can yield a missing unit string; fail and retry.
extract_member_once <- function(row,final,partial) {
  url <- paste0('https://thredds.nci.org.au/thredds/dodsC/',row$dataset_path)
  src <- nc_open(url)
  on.exit(try(nc_close(src),silent=TRUE),add=TRUE)
  if(!'pr' %in% names(src$var)) stop('Missing pr variable')
  v <- src$var$pr
  if(!identical(vapply(v$dim,function(d)d$name,character(1)),c('lon','lat','time')))
    stop('Unexpected pr dimension order')
  units <- as.character(v$units)
  if(length(units)!=1L || is.na(units)) stop('Missing precipitation units')
  factor <- if(units=='kg m-2 s-1') 86400 else
    if(units %in% c('mm/day','mm day-1')) 1 else stop('Unsupported units: ',units)
  lon <- as.numeric(src$dim$lon$vals);lat <- as.numeric(src$dim$lat$vals)
  if(length(lon)!=432L || length(lat)!=324L ||
     any(!is.finite(lon)) || any(!is.finite(lat)) ||
     any(diff(lon)<=0) || any(diff(lat)<=0)) stop('Unexpected native grid')
  targets <- add_months(row$forecast_origin,1:3)
  time_units <- src$dim$time$units
  origin_text <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$','\\1',time_units)
  if(!grepl('^days since ',time_units) || is.na(as.Date(origin_text)))
    stop('Unsupported time units: ',time_units)
  cal <- ncatt_get(src,'time','calendar')
  if(isTRUE(cal$hasatt) && !cal$value %in% c('standard','gregorian','proleptic_gregorian'))
    stop('Unsupported time calendar')
  dates <- as.Date(origin_text)+floor(as.numeric(src$dim$time$vals))
  months <- as.Date(format(dates,'%Y-%m-01'))
  if(anyDuplicated(months)) stop('Duplicate forecast-valid months')
  indices <- match(targets,months)
  if(anyNA(indices)) stop('Required target month absent')
  
  xd <- ncdim_def('lon','degrees_east',lon)
  yd <- ncdim_def('lat','degrees_north',lat)
  td <- ncdim_def('time','days since 1981-01-01 00:00:00',
                  as.numeric(targets-as.Date('1981-01-01')))
  rv <- ncvar_def('rainfall_mm','mm',list(xd,yd,td),
                  missval=1e20,prec='float',compression=2)
  out <- nc_create(partial,list(rv),force_v4=TRUE)
  output_open <- TRUE
  on.exit({if(output_open) try(nc_close(out),silent=TRUE)},add=TRUE)
  ncatt_put(out,0,'source_url',url)
  ncatt_put(out,0,'source_units',units)
  ncatt_put(out,0,'forecast_origin',as.character(row$forecast_origin))
  ncatt_put(out,0,'initialisation_date',as.character(row$initialisation_date))
  ncatt_put(out,0,'ensemble_member',row$member_filename)
  ncatt_put(out,0,'native_grid','432 x 324 global raw ACCESS-S2; no regridding')
  ncatt_put(out,0,'conversion',paste0('Multiply by ',factor,
                                      ' to mm/day, then by actual calendar days in each forecast-valid month'))
  tiles <- 0L; missing <- 0L
  for(j0 in seq.int(1L,length(lat),by=tile_lat)) {
    nj <- min(tile_lat,length(lat)-j0+1L)
    for(i0 in seq.int(1L,length(lon),by=tile_lon)) {
      ni <- min(tile_lon,length(lon)-i0+1L)
      if(ni*nj*3L>max_tile_values) stop('Tile exceeds memory bound')
      cube <- array(NA_real_,c(ni,nj,3L))
      for(k in 1:3) {
        z <- ncvar_get(src,'pr',start=c(i0,j0,indices[k]),
                       count=c(ni,nj,1L),collapse_degen=FALSE)
        z <- array(z,c(ni,nj))
        good <- is.finite(z)&z>=0&z<1e19
        missing <- missing+sum(!good)
        z[!good] <- NA_real_
        cube[,,k] <- z*factor*days_in_month(targets[k])
      }
      ncvar_put(out,'rainfall_mm',cube,start=c(i0,j0,1L),count=c(ni,nj,3L))
      rm(cube,z,good)
      tiles <- tiles+1L
    }
  }
  nc_sync(out)
  nc_close(out);output_open <- FALSE
  if(!file.rename(partial,final)) stop('Could not finalise output file')
  list(tiles=tiles,missing_values=missing,source_url=url)
}

# Each member is retried independently. A failed partial file is moved
# aside rather than silently reused. A failure does not stop later members.
acquire_one <- function(row) {
  key <- sprintf('%04d%02d_%s',row$origin_year,row$origin_month,
                 paste0(format(row$initialisation_date,'%Y%m%d'),'_',row$member_filename))
  final <- file.path(out_dir,paste0('raw_pr_native_',key,'_three_months.nc'))
  partial <- paste0(final,'.part.nc')
  url <- paste0('https://thredds.nci.org.au/thredds/dodsC/',row$dataset_path)
  common <- data.table(origin_year=row$origin_year,origin_month=row$origin_month,
                       member_key=key,source_url=url,output_file=final)
  if(file.exists(final)) {
    ok <- tryCatch({
      nc <- nc_open(final)
      on.exit(nc_close(nc))
      'rainfall_mm' %in% names(nc$var) &&
        identical(as.integer(nc$var$rainfall_mm$varsize),c(432L,324L,3L))
    },error=function(e) FALSE)
    if(!ok) stop('Existing completed output failed validation: ',final)
    return(cbind(common,data.table(status='reused',attempts=0L,
                                   bytes=as.numeric(file.info(final)$size),
                                   sha256=digest(file=final,algo='sha256',serialize=FALSE),
                                   tiles=NA_integer_,missing_values=NA_real_,elapsed_seconds=0,
                                   error_detail='')))
  }
  if(file.exists(partial)) {
    return(cbind(common,data.table(status='blocked_partial',attempts=0L,
                                   bytes=NA_real_,sha256=NA_character_,tiles=NA_integer_,
                                   missing_values=NA_real_,elapsed_seconds=0,
                                   error_detail=paste('Pre-existing partial file:',partial))))
  }
  t0 <- Sys.time();last_error <- ''
  for(attempt in seq_len(max_attempts)) {
    result <- tryCatch(extract_member_once(row,final,partial),error=function(e) {
      last_error <<- conditionMessage(e);NULL
    })
    if(!is.null(result)) {
      return(cbind(common,data.table(status='acquired',attempts=attempt,
                                     bytes=as.numeric(file.info(final)$size),
                                     sha256=digest(file=final,algo='sha256',serialize=FALSE),
                                     tiles=result$tiles,missing_values=result$missing_values,
                                     elapsed_seconds=as.numeric(difftime(Sys.time(),t0,units='secs')),
                                     error_detail='')))
    }
    if(file.exists(partial)) {
      failed <- paste0(partial,'.failed_attempt_',attempt)
      if(!file.rename(partial,failed)) {
        last_error <- paste(last_error,'Could not quarantine partial file')
        break
      }
    }
    if(attempt<max_attempts) Sys.sleep(retry_seconds*attempt)
  }
  cbind(common,data.table(status='failed',attempts=max_attempts,
                          bytes=NA_real_,sha256=NA_character_,tiles=NA_integer_,
                          missing_values=NA_real_,
                          elapsed_seconds=as.numeric(difftime(Sys.time(),t0,units='secs')),
                          error_detail=last_error))
}

audit_file <- file.path(tab_dir,'bom_access_s2_multiseason_acquisition_audit_v1.csv')
fail_file <- file.path(tab_dir,'bom_access_s2_multiseason_acquisition_failures_v1.csv')
results <- list()
for(i in seq_len(nrow(selected))) {
  row <- selected[i]
  message('Multiseason acquisition [',i,'/',nrow(selected),'] ',
          row$origin_year,' origin ',row$origin_month,' ',
          as.character(row$initialisation_date),' ',row$member_filename)
  result <- acquire_one(row)
  results[[length(results)+1L]] <- result
  audit <- if(file.exists(audit_file)) fread(audit_file) else data.table()
  audit <- rbindlist(list(audit,result),fill=TRUE)
  audit <- unique(audit,by='member_key',fromLast=TRUE)
  setorder(audit,origin_year,origin_month,member_key)
  fwrite(audit,audit_file)
  failures <- audit[status %in% c('failed','blocked_partial')]
  fwrite(failures,fail_file)
  Sys.sleep(pause_between_members)
}
run <- rbindlist(results)
cat('\nMULTISEASON ACCESS-S2 ACQUISITION RUN COMPLETE\n')
cat('Pilot only:',pilot_only,'; years:',paste(years,collapse=','),'\n')
print(run[,.(members=.N,acquired=sum(status=='acquired'),
             reused=sum(status=='reused'),failed=sum(status=='failed'),
             blocked=sum(status=='blocked_partial'),missing_values=sum(missing_values,na.rm=TRUE)),
          by=origin_month])
cat('Audit:',audit_file,'\n')
cat('Failure audit:',fail_file,'\n')
cat('No forecast skill or climate-driver interaction claims made.\n')
