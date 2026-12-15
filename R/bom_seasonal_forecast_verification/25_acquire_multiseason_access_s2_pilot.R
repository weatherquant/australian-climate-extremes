# ============================================================
# 25_acquire_multiseason_access_s2_pilot.R
# BoM ACCESS-S2 raw rainfall: four-member, four-origin 2000 pilot
# Native 432 x 324 global grid; three forecast-valid months each.
# Disk-backed, bounded-memory, resumable; no regridding or scoring.
# Run from australian-climate-extremes repository root.
# Packages: data.table, ncdf4, digest
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(ncdf4); library(digest)
})

pilot_year <- 2000L
origin_months <- c(2L,5L,8L,11L)
tile_lon <- 64L; tile_lat <- 64L
max_tile_values <- 200000L
max_open_attempts <- 3L
retry_seconds <- 5L

project <- 'bom_seasonal_forecast_verification'
tab_dir <- file.path('tables',project)
out_dir <- file.path('data-raw',project,'access_s2_multiseason_pilot')
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
manifest_file <- file.path(tab_dir,'bom_access_s2_multiseason_candidate_manifest_v1.csv')
gates_file <- file.path(tab_dir,'bom_access_s2_multiseason_pilot_gates_v1.csv')
for(p in c(manifest_file,gates_file)) if(!file.exists(p)) stop('Missing prerequisite: ',p)
gates <- fread(gates_file)
if(any(!gates$passed)) stop('Script 24 validation gates not all passed')
m <- fread(manifest_file)
required <- c('origin_year','origin_month','forecast_origin',
              'initialisation_date','member_filename','dataset_path','listed')
if(length(setdiff(required,names(m)))) stop('Unexpected manifest schema')
m[,`:=`(forecast_origin=as.Date(forecast_origin),
        initialisation_date=as.Date(initialisation_date))]
selected <- m[origin_year==pilot_year & origin_month %in% origin_months &
                initialisation_date==forecast_origin & member_filename=='e01']
setorder(selected,origin_month)
if(nrow(selected)!=4L || any(!selected$listed) || anyNA(selected$dataset_path))
  stop('Expected four listed e01 forecast-origin members')

add_months <- function(date,n) {
  y <- as.integer(format(date,'%Y'))
  mon <- as.integer(format(date,'%m'))
  k <- y*12L+mon-1L+n
  as.Date(sprintf('%04d-%02d-01',k%/%12L,k%%12L+1L))
}
days_in_month <- function(d) as.integer(add_months(d,1L)-d)

open_with_retry <- function(url) {
  last <- ''
  for(attempt in seq_len(max_open_attempts)) {
    nc <- tryCatch(nc_open(url),error=function(e) {last <<- conditionMessage(e);NULL})
    if(!is.null(nc)) return(nc)
    if(attempt<max_open_attempts) Sys.sleep(retry_seconds*attempt)
  }
  stop('OPeNDAP open failed after retries: ',last)
}

extract_one <- function(item) {
  origin <- item$forecast_origin
  targets <- add_months(origin,1:3)
  key <- sprintf('%04d%02d01_e01',pilot_year,item$origin_month)
  final <- file.path(out_dir,paste0('raw_pr_native_',key,'_three_months.nc'))
  partial <- paste0(final,'.part.nc')
  url <- paste0('https://thredds.nci.org.au/thredds/dodsC/',item$dataset_path)
  if(file.exists(partial)) stop('Partial file exists; inspect before rerun: ',partial)
  if(file.exists(final)) {
    nc <- nc_open(final)
    ok <- tryCatch({
      'rainfall_mm' %in% names(nc$var) &&
        identical(as.integer(nc$var$rainfall_mm$varsize),c(432L,324L,3L))
    },finally=nc_close(nc))
    if(!ok) stop('Cached file failed validation: ',final)
    return(data.table(origin_month=item$origin_month,member_key=key,status='reused',
                      source_url=url,output_file=final,bytes=as.numeric(file.info(final)$size),
                      sha256=digest(file=final,algo='sha256',serialize=FALSE),
                      tiles=NA_integer_,missing_values=NA_real_,elapsed_seconds=0))
  }
  t0 <- Sys.time()
  src <- open_with_retry(url)
  on.exit(try(nc_close(src),silent=TRUE),add=TRUE)
  if(!'pr' %in% names(src$var)) stop('Missing pr variable: ',key)
  v <- src$var$pr
  if(!identical(vapply(v$dim,function(d)d$name,character(1)),c('lon','lat','time')))
    stop('Unexpected dimension order: ',key)
  multiplier <- if(v$units=='kg m-2 s-1') 86400 else
    if(v$units %in% c('mm/day','mm day-1')) 1 else stop('Unsupported units: ',v$units)
  lon <- as.numeric(src$dim$lon$vals); lat <- as.numeric(src$dim$lat$vals)
  if(length(lon)!=432L || length(lat)!=324L ||
     any(diff(lon)<=0) || any(diff(lat)<=0)) stop('Unexpected native grid')
  tu <- src$dim$time$units
  time_origin <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$','\\1',tu)
  if(!grepl('^days since ',tu) || is.na(as.Date(time_origin)))
    stop('Unsupported time units: ',tu)
  cal <- ncatt_get(src,'time','calendar')
  if(isTRUE(cal$hasatt) && !cal$value %in% c('standard','gregorian','proleptic_gregorian'))
    stop('Unsupported calendar: ',cal$value)
  valid_dates <- as.Date(time_origin)+floor(as.numeric(src$dim$time$vals))
  valid_months <- as.Date(format(valid_dates,'%Y-%m-01'))
  if(anyDuplicated(valid_months)) stop('Duplicate valid-month coordinates')
  ti <- match(targets,valid_months)
  if(anyNA(ti)) stop('Missing forecast-valid months: ',paste(targets[is.na(ti)],collapse=','))
  xd <- ncdim_def('lon','degrees_east',lon)
  yd <- ncdim_def('lat','degrees_north',lat)
  td <- ncdim_def('time','days since 2000-01-01 00:00:00',
                  as.numeric(targets-as.Date('2000-01-01')))
  rv <- ncvar_def('rainfall_mm','mm',list(xd,yd,td),missval=1e20,
                  prec='float',compression=2)
  out <- nc_create(partial,list(rv),force_v4=TRUE)
  output_open <- TRUE
  on.exit({if(output_open) try(nc_close(out),silent=TRUE)},add=TRUE)
  ncatt_put(out,0,'source_url',url)
  ncatt_put(out,0,'source_units',v$units)
  ncatt_put(out,0,'forecast_origin',as.character(origin))
  ncatt_put(out,0,'member','e01')
  ncatt_put(out,0,'native_grid','432 x 324 global raw ACCESS-S2; no interpolation')
  ncatt_put(out,0,'conversion',paste0('Multiply by ',multiplier,
                                      ' to mm/day, then by calendar days per forecast-valid month'))
  nx <- length(lon);ny <- length(lat)
  tiles <- 0L; missing <- 0
  for(j0 in seq.int(1L,ny,by=tile_lat)) {
    nj <- min(tile_lat,ny-j0+1L)
    for(i0 in seq.int(1L,nx,by=tile_lon)) {
      ni <- min(tile_lon,nx-i0+1L)
      if(ni*nj*3L>max_tile_values) stop('Tile exceeds memory bound')
      cube <- array(NA_real_,c(ni,nj,3L))
      for(k in 1:3) {
        z <- ncvar_get(src,'pr',start=c(i0,j0,ti[k]),
                       count=c(ni,nj,1L),collapse_degen=FALSE)
        z <- array(z,c(ni,nj))
        good <- is.finite(z)&z>=0&z<1e19
        missing <- missing+sum(!good)
        z[!good] <- NA_real_
        cube[,,k] <- z*multiplier*days_in_month(targets[k])
      }
      ncvar_put(out,'rainfall_mm',cube,start=c(i0,j0,1L),count=c(ni,nj,3L))
      rm(cube,z,good)
      tiles <- tiles+1L
      if(tiles%%10L==0L) message('Origin ',item$origin_month,': tiles ',tiles)
    }
  }
  nc_sync(out)
  nc_close(out);output_open <- FALSE
  if(!file.rename(partial,final)) stop('Could not finalise: ',partial)
  data.table(origin_month=item$origin_month,member_key=key,status='acquired',
             source_url=url,output_file=final,bytes=as.numeric(file.info(final)$size),
             sha256=digest(file=final,algo='sha256',serialize=FALSE),
             tiles=tiles,missing_values=missing,
             elapsed_seconds=as.numeric(difftime(Sys.time(),t0,units='secs')))
}

audit_file <- file.path(tab_dir,'bom_access_s2_multiseason_four_member_pilot_audit_v1.csv')
records <- list()
for(i in seq_len(nrow(selected))) {
  message('Multiseason pilot [',i,'/4] origin month ',selected$origin_month[i])
  result <- extract_one(selected[i])
  records[[length(records)+1L]] <- result
  audit <- rbindlist(records)
  if(file.exists(audit_file)) {
    old <- fread(audit_file)
    audit <- unique(rbindlist(list(old,audit),fill=TRUE),by='member_key',fromLast=TRUE)
  }
  setorder(audit,origin_month)
  fwrite(audit,audit_file)
}
cat('\nFOUR-MEMBER MULTISEASON ACCESS-S2 PILOT COMPLETE\n')
print(rbindlist(records)[,.(origin_month,member_key,status,bytes,tiles,missing_values,elapsed_seconds)])
cat('No forecast skill, interaction effect or operational performance inferred.\n')
