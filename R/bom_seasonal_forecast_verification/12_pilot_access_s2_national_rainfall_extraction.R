# ============================================================
# 12_pilot_access_s2_national_rainfall_extraction.R
# Bureau ACCESS-S2 RAW March 2000 hindcast: April-June monthly totals
# Native global grid, one ensemble member at a time, disk-backed NetCDF.
# Run from australian-climate-extremes repository root.
# Requires: data.table, ncdf4, digest
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(ncdf4)
  library(digest)
})

pilot_year <- 2000L
first_member_only <- FALSE  # Set FALSE after validating first member
reference_date <- as.Date(sprintf('%04d-03-01', pilot_year))
target_months <- as.Date(sprintf('%04d-%02d-01', pilot_year, c(4, 5, 6)))
tile_lon <- 64L
tile_lat <- 64L
max_tile_elements <- 200000L
pause_seconds <- 0.15

project <- 'bom_seasonal_forecast_verification'
table_dir <- file.path('tables', project)
out_dir <- file.path('data-raw', project, 'access_s2_raw_march2000_pilot')
dir.create(table_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

inventory_file <- file.path(table_dir, 'bom_access_s2_historical_inventory_1981_2018_v1.csv')
if(!file.exists(inventory_file)) stop('Missing script 02 inventory: ', inventory_file)
inv <- fread(inventory_file)
required <- c('product','variable','initialisation_date','member_filename','dataset_path')
if(length(setdiff(required, names(inv)))) stop('Unexpected inventory columns')
inv[, initialisation_date := as.Date(initialisation_date)]

# March lagged seasonal hindcast: 21-28 February plus 1 March, three
# members per start date. February 29 is NOT included.
starts <- c(as.Date(sprintf('%04d-02-%02d', pilot_year, 21:28)), reference_date)
expected <- CJ(initialisation_date=starts, member_filename=sprintf('e%02d',1:3))
manifest <- merge(expected,
                  inv[product=='raw_model' & variable=='pr',
                      .(initialisation_date,member_filename,dataset_path)],
                  by=c('initialisation_date','member_filename'),all.x=TRUE,sort=FALSE)
setorder(manifest, initialisation_date, member_filename)
if(nrow(manifest)!=27L || anyNA(manifest$dataset_path) ||
   anyDuplicated(manifest,by=c('initialisation_date','member_filename')))
  stop('Incomplete 27-member raw March hindcast manifest')
if(any(!grepl('ux62/access-s2/hindcast/raw_model/atmos/pr/monthly/',
              manifest$dataset_path,fixed=TRUE)))
  stop('Unexpected product path in raw manifest')
manifest[, source_url := paste0('https://thredds.nci.org.au/thredds/dodsC/',dataset_path)]
fwrite(manifest,file.path(table_dir,'bom_access_s2_raw_march2000_manifest_v1.csv'))
if(first_member_only) manifest <- manifest[1L]

month_days <- function(d) as.integer(seq(d,by='month',length.out=2L)[2L]-d)

valid_month_indices <- function(nc) {
  if(!'time' %in% names(nc$dim)) stop('Missing time dimension')
  units <- nc$dim$time$units
  origin <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$', '\\1', units)
  if(!grepl('^days since ',units) || is.na(as.Date(origin)))
    stop('Unsupported time units: ',units)
  calendar <- ncatt_get(nc,'time','calendar')
  if(isTRUE(calendar$hasatt) &&
     !calendar$value %in% c('standard','gregorian','proleptic_gregorian'))
    stop('Unsupported calendar: ',calendar$value)
  dates <- as.Date(origin)+floor(as.numeric(nc$dim$time$vals))
  months <- as.Date(format(dates,'%Y-%m-01'))
  if(anyDuplicated(months)) stop('Duplicate valid-month coordinates')
  idx <- match(target_months,months)
  if(anyNA(idx)) stop('April-June valid months absent from forecast')
  idx
}

extract_member <- function(item) {
  key <- sprintf('%s_%s',format(item$initialisation_date,'%Y%m%d'),item$member_filename)
  final <- file.path(out_dir,paste0('raw_pr_native_',key,'_aprjun.nc'))
  partial <- paste0(final,'.part.nc')
  if(file.exists(partial)) stop('Partial output exists; inspect before rerunning: ',partial)
  if(file.exists(final)) {
    existing <- nc_open(final)
    on.exit(try(nc_close(existing),silent=TRUE),add=TRUE)
    if(!'rainfall_mm' %in% names(existing$var) ||
       length(existing$var$rainfall_mm$varsize)!=3L ||
       existing$var$rainfall_mm$varsize[3L]!=3L)
      stop('Existing cached file failed structural validation: ',final)
    return(data.table(member_key=key,status='reused',source_url=item$source_url,
                      output_file=final,bytes=as.numeric(file.info(final)$size),
                      sha256=digest(file=final,algo='sha256',serialize=FALSE),
                      tiles=NA_integer_,missing_values=NA_real_,elapsed_seconds=0))
  }
  t0 <- Sys.time()
  src <- nc_open(item$source_url)
  on.exit(try(nc_close(src),silent=TRUE),add=TRUE)
  if(!'pr' %in% names(src$var)) stop('Missing pr variable: ',key)
  v <- src$var$pr
  if(!identical(vapply(v$dim,function(d)d$name,character(1)),c('lon','lat','time')))
    stop('Unexpected raw pr dimension order')
  # Raw ACCESS-S2 precipitation flux is kg m-2 s-1, whereas calibrated
  # precipitation may be mm/day. Conversion is explicit, never guessed.
  if(v$units=='kg m-2 s-1') {
    to_mm_per_day <- 86400
  } else if(v$units %in% c('mm day-1','mm/day')) {
    to_mm_per_day <- 1
  } else {
    stop('Unsupported precipitation units: ',v$units)
  }
  lon <- as.numeric(src$dim$lon$vals)
  lat <- as.numeric(src$dim$lat$vals)
  if(length(lon)<2L || length(lat)<2L ||
     any(!is.finite(lon)) || any(!is.finite(lat)) ||
     any(diff(lon)<=0) || any(diff(lat)<=0))
    stop('Invalid native model coordinates')
  ti <- valid_month_indices(src)
  nx <- length(lon); ny <- length(lat)
  message('Native grid: ',nx,' x ',ny,'; pr units: ',v$units)
  xdim <- ncdim_def('lon','degrees_east',lon)
  ydim <- ncdim_def('lat','degrees_north',lat)
  tdim <- ncdim_def('time','days since 2000-01-01 00:00:00',
                    as.numeric(target_months-as.Date('2000-01-01')))
  pv <- ncvar_def('rainfall_mm','mm',list(xdim,ydim,tdim),
                  missval=1e20,prec='float',compression=2)
  output <- nc_create(partial,list(pv),force_v4=TRUE)
  output_open <- TRUE
  on.exit({if(output_open) try(nc_close(output),silent=TRUE)},add=TRUE)
  ncatt_put(output,0,'source_url',item$source_url)
  ncatt_put(output,0,'source_units',v$units)
  ncatt_put(output,0,'initialisation_date',as.character(item$initialisation_date))
  ncatt_put(output,0,'ensemble_member',item$member_filename)
  ncatt_put(output,0,'native_grid','Raw global ACCESS-S2 model grid; no regridding')
  ncatt_put(output,0,'conversion',paste0('Multiply flux by ',to_mm_per_day,
                                         ' to obtain mm/day, then by calendar days in each month'))
  ncatt_put(output,0,'status','Retrospective raw hindcast, not operationally issued outlook')
  tiles <- 0L; missing_values <- 0
  for(j0 in seq.int(1L,ny,by=tile_lat)) {
    nj <- min(tile_lat,ny-j0+1L)
    for(i0 in seq.int(1L,nx,by=tile_lon)) {
      ni <- min(tile_lon,nx-i0+1L)
      if(ni*nj*3L>max_tile_elements) stop('Tile exceeds memory bound')
      cube <- array(NA_real_,dim=c(ni,nj,3L))
      for(m in 1:3) {
        z <- ncvar_get(src,'pr',start=c(i0,j0,ti[m]),
                       count=c(ni,nj,1L),collapse_degen=FALSE)
        grid <- array(z,dim=c(ni,nj))
        good <- is.finite(grid)&grid>=0&grid<1e19
        missing_values <- missing_values+sum(!good)
        grid[!good] <- NA_real_
        cube[,,m] <- grid*to_mm_per_day*month_days(target_months[m])
      }
      ncvar_put(output,'rainfall_mm',cube,start=c(i0,j0,1L),count=c(ni,nj,3L))
      rm(cube,grid,z,good)
      tiles <- tiles+1L
      if(tiles%%10L==0L) message('Member ',key,': tiles ',tiles)
    }
  }
  nc_sync(output)
  nc_close(output); output_open <- FALSE
  if(!file.rename(partial,final)) stop('Failed to promote output: ',partial)
  Sys.sleep(pause_seconds)
  data.table(member_key=key,status='acquired',source_url=item$source_url,
             output_file=final,bytes=as.numeric(file.info(final)$size),
             sha256=digest(file=final,algo='sha256',serialize=FALSE),
             tiles=tiles,missing_values=missing_values,
             elapsed_seconds=as.numeric(difftime(Sys.time(),t0,units='secs')))
}

audit_file <- file.path(table_dir,'bom_access_s2_raw_march2000_pilot_audit_v1.csv')
records <- list()
for(i in seq_len(nrow(manifest))) {
  message('ACCESS-S2 raw pilot [',i,'/',nrow(manifest),'] ',
          as.character(manifest$initialisation_date[i]),' ',manifest$member_filename[i])
  result <- extract_member(manifest[i])
  records[[length(records)+1L]] <- result
  audit <- rbindlist(records)
  if(file.exists(audit_file)) {
    old <- fread(audit_file)
    audit <- unique(rbindlist(list(old,audit),fill=TRUE),by='member_key',fromLast=TRUE)
  }
  setorder(audit,member_key)
  fwrite(audit,audit_file)
}
cat('\nACCESS-S2 RAW NATIVE-GRID PILOT COMPLETE\n')
print(rbindlist(records)[,.(member_key,status,bytes,tiles,missing_values,elapsed_seconds)])
cat('First-member-only mode: ',first_member_only,'\n',sep='')
cat('No spatial interpolation, no forecast skill calculation.\n')
