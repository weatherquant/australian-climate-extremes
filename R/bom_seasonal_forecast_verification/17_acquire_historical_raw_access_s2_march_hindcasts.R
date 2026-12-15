# ============================================================
# 17_acquire_historical_raw_access_s2_march_hindcasts.R
# Historical March raw ACCESS-S2 hindcast acquisition, 1981-2018
# One year/member at a time, native global grid, Apr-Jun totals.
# First run: ONE YEAR (2001). Then validate before full archive.
# Run from australian-climate-extremes repository root.
# Packages: data.table, ncdf4, digest
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(ncdf4); library(digest)
})

pilot_only <- FALSE
pilot_year <- 2001L
first_member_only <- FALSE
all_years <- 1981:2018
# Keep 2000 out of the new archive until the existing pilot is validated
# against this generic acquisition output. Full mode includes 2000.
tile_lon <- 64L; tile_lat <- 64L
max_tile_elements <- 200000L

project <- 'bom_seasonal_forecast_verification'
tab_dir <- file.path('tables',project)
out_dir <- file.path('data-raw',project,'access_s2_raw_march_1981_2018')
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
dir.create(tab_dir,recursive=TRUE,showWarnings=FALSE)
inv_file <- file.path(tab_dir,'bom_access_s2_historical_inventory_1981_2018_v1.csv')
if(!file.exists(inv_file)) stop('Missing script 02 inventory')
inv <- fread(inv_file)
needed <- c('product','variable','initialisation_date','member_filename','dataset_path')
if(length(setdiff(needed,names(inv)))) stop('Unexpected inventory schema')
inv[,initialisation_date:=as.Date(initialisation_date)]
inv <- inv[product=='raw_model' & variable=='pr']
if(anyDuplicated(inv,by=c('initialisation_date','member_filename')))
  stop('Duplicate raw forecast keys')

days_in_month <- function(d) as.integer(seq(d,by='month',length.out=2L)[2L]-d)
get_valid_indices <- function(nc,targets) {
  units <- nc$dim$time$units
  origin <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$','\\1',units)
  if(!grepl('^days since ',units) || is.na(as.Date(origin)))
    stop('Unsupported time units: ',units)
  cal <- ncatt_get(nc,'time','calendar')
  if(isTRUE(cal$hasatt) && !cal$value %in% c('standard','gregorian','proleptic_gregorian'))
    stop('Unsupported calendar: ',cal$value)
  months <- as.Date(format(as.Date(origin)+floor(nc$dim$time$vals),'%Y-%m-01'))
  if(anyDuplicated(months)) stop('Duplicate valid months')
  idx <- match(targets,months)
  if(anyNA(idx)) stop('Missing April-June valid months')
  idx
}

manifest_year <- function(y) {
  starts <- c(as.Date(sprintf('%04d-02-%02d',y,21:28)),as.Date(sprintf('%04d-03-01',y)))
  e <- CJ(initialisation_date=starts,member_filename=sprintf('e%02d',1:3))
  m <- merge(e,inv[,.(initialisation_date,member_filename,dataset_path)],
             by=c('initialisation_date','member_filename'),all.x=TRUE,sort=FALSE)
  setorder(m,initialisation_date,member_filename)
  if(nrow(m)!=27L || anyNA(m$dataset_path)) stop('Incomplete March manifest for ',y)
  m[,`:=`(year=y,member_key=paste0(format(initialisation_date,'%Y%m%d'),'_',member_filename),
          source_url=paste0('https://thredds.nci.org.au/thredds/dodsC/',dataset_path))]
  m
}

extract_one <- function(row,y) {
  key <- row$member_key
  target <- as.Date(sprintf('%04d-%02d-01',y,4:6))
  final <- file.path(out_dir,sprintf('raw_pr_native_%s_aprjun.nc',key))
  partial <- paste0(final,'.part.nc')
  if(file.exists(partial)) stop('Partial output exists: ',partial)
  if(file.exists(final)) {
    n <- nc_open(final)
    valid <- tryCatch('rainfall_mm' %in% names(n$var) &&
                        identical(as.integer(n$var$rainfall_mm$varsize),c(432L,324L,3L)),
                      finally=nc_close(n))
    if(!valid) stop('Existing file failed structural check: ',final)
    return(data.table(year=y,member_key=key,status='reused',
                      source_url=row$source_url,output_file=final,bytes=file.info(final)$size,
                      sha256=digest(file=final,algo='sha256',serialize=FALSE),
                      tiles=NA_integer_,missing_values=NA_real_,elapsed_seconds=0))
  }
  t0 <- Sys.time()
  src <- nc_open(row$source_url)
  on.exit(try(nc_close(src),silent=TRUE),add=TRUE)
  if(!'pr' %in% names(src$var)) stop('Missing pr')
  v <- src$var$pr
  if(!identical(vapply(v$dim,function(d)d$name,character(1)),c('lon','lat','time')))
    stop('Unexpected dimension order')
  factor <- if(v$units=='kg m-2 s-1') 86400 else
    if(v$units %in% c('mm/day','mm day-1')) 1 else stop('Unsupported units: ',v$units)
  lon <- src$dim$lon$vals; lat <- src$dim$lat$vals
  if(length(lon)!=432L || length(lat)!=324L || any(diff(lon)<=0) || any(diff(lat)<=0))
    stop('Unexpected native grid')
  ti <- get_valid_indices(src,target)
  xd <- ncdim_def('lon','degrees_east',lon)
  yd <- ncdim_def('lat','degrees_north',lat)
  td <- ncdim_def('time','days since 1981-01-01',
                  as.numeric(target-as.Date('1981-01-01')))
  vv <- ncvar_def('rainfall_mm','mm',list(xd,yd,td),missval=1e20,prec='float',compression=2)
  out <- nc_create(partial,list(vv),force_v4=TRUE)
  open_output <- TRUE
  on.exit({if(open_output)try(nc_close(out),silent=TRUE)},add=TRUE)
  ncatt_put(out,0,'source_url',row$source_url)
  ncatt_put(out,0,'initialisation_date',as.character(row$initialisation_date))
  ncatt_put(out,0,'member',row$member_filename)
  ncatt_put(out,0,'source_units',v$units)
  ncatt_put(out,0,'conversion','Flux to mm/day, then multiplied by actual month days')
  ncatt_put(out,0,'grid','Native global raw ACCESS-S2; no regridding')
  ntiles <- 0L; missing <- 0
  for(j0 in seq.int(1L,length(lat),by=tile_lat)) {
    nj <- min(tile_lat,length(lat)-j0+1L)
    for(i0 in seq.int(1L,length(lon),by=tile_lon)) {
      ni <- min(tile_lon,length(lon)-i0+1L)
      if(ni*nj*3L>max_tile_elements) stop('Tile too large')
      cube <- array(NA_real_,c(ni,nj,3L))
      for(m in 1:3) {
        z <- ncvar_get(src,'pr',start=c(i0,j0,ti[m]),count=c(ni,nj,1L),
                       collapse_degen=FALSE)
        z <- array(z,c(ni,nj))
        good <- is.finite(z)&z>=0&z<1e19
        missing <- missing+sum(!good)
        z[!good] <- NA_real_
        cube[,,m] <- z*factor*days_in_month(target[m])
      }
      ncvar_put(out,'rainfall_mm',cube,start=c(i0,j0,1L),count=c(ni,nj,3L))
      rm(cube,z,good)
      ntiles <- ntiles+1L
    }
  }
  nc_sync(out);nc_close(out);open_output <- FALSE
  if(!file.rename(partial,final)) stop('Cannot promote output')
  data.table(year=y,member_key=key,status='acquired',source_url=row$source_url,
             output_file=final,bytes=file.info(final)$size,
             sha256=digest(file=final,algo='sha256',serialize=FALSE),
             tiles=ntiles,missing_values=missing,
             elapsed_seconds=as.numeric(difftime(Sys.time(),t0,units='secs')))
}

audit_file <- file.path(tab_dir,'bom_access_s2_raw_march_historical_acquisition_audit_v1.csv')
years <- if(pilot_only) pilot_year else all_years
for(y in years) {
  manifest <- manifest_year(y)
  if(first_member_only) manifest <- manifest[1L]
  message('Year ',y,': ',nrow(manifest),' member(s)')
  for(k in seq_len(nrow(manifest))) {
    row <- manifest[k]
    message('  ',row$member_key,' [',k,'/',nrow(manifest),']')
    r <- extract_one(row,y)
    if(file.exists(audit_file)) {
      old <- fread(audit_file)
      audit <- rbindlist(list(old,r),fill=TRUE)
      audit <- unique(audit,by='member_key',fromLast=TRUE)
    } else audit <- r
    setorder(audit,year,member_key)
    fwrite(audit,audit_file)
  }
}
cat('\nHISTORICAL RAW ACCESS-S2 ACQUISITION COMPLETE\n')
cat('Pilot only:',pilot_only,' First member only:',first_member_only,'\n')
cat('Audit:',audit_file,'\n')
cat('No spatial verification or skill inference performed.\n')
