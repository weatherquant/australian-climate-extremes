# ============================================================
# 11_acquire_agcd_monthly_rainfall_1981_2018.R
# BoM seasonal forecast verification: direct AGCD monthly totals
# Disk-backed, one-year-at-a-time, tiled OPeNDAP acquisition.
# Run from australian-climate-extremes repository root.
# Packages: data.table, ncdf4, digest
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(ncdf4); library(digest)
})

# FIRST RUN: a single-year pilot. Change to FALSE only after validation.
pilot_only <- FALSE
pilot_year <- 2000L
all_years <- 1981:2018
# ~0.2 million float values per tile per 12-month cube, <1 MB input.
tile_lon <- 64L
tile_lat <- 64L
max_tile_values <- 200000L
max_attempts <- 2L
retry_seconds <- 10L
pause_seconds <- 0.1
coordinate_tolerance <- 1e-4

project <- 'bom_seasonal_forecast_verification'
table_dir <- file.path('tables',project)
meta_dir <- file.path('metadata',project)
out_dir <- file.path('data-raw',project,'agcd_monthly_1981_2018')
for(p in c(table_dir,meta_dir,out_dir)) dir.create(p,recursive=TRUE,showWarnings=FALSE)

inventory_file <- file.path(table_dir,'bom_agcd_monthly_netcdf_candidates_v1.csv')
lon_file <- file.path(meta_dir,'bom_agcd_longitude_coordinates_v1.csv')
lat_file <- file.path(meta_dir,'bom_agcd_latitude_coordinates_v1.csv')
contract_file <- file.path(meta_dir,'bom_national_verification_grid_contract_v1.csv')
for(f in c(inventory_file,lon_file,lat_file,contract_file))
  if(!file.exists(f)) stop('Missing prerequisite: ',f)

inv <- fread(inventory_file)
if(!all(c('filename','dataset_path') %in% names(inv))) stop('Unexpected inventory schema')
pattern <- '^agcd_v1_precip_total_r005_monthly_([0-9]{4})\\.nc$'
inv <- inv[grepl(pattern,filename)]
inv[,year:=as.integer(sub(pattern,'\\1',filename))]
if(anyDuplicated(inv,by='year')) stop('Duplicate annual monthly products')
if(!setequal(inv$year[inv$year %in% all_years],all_years))
  stop('Incomplete monthly inventory for 1981-2018')

lon_ref <- fread(lon_file)$longitude
lat_ref <- fread(lat_file)$latitude
contract <- fread(contract_file)
if(nrow(contract)!=1L || !isTRUE(contract$access_s2_grid_compatible[1]))
  stop('Script 06 grid compatibility not established')
if(length(lon_ref)!=886L || length(lat_ref)!=691L) stop('Unexpected reference grid')

years <- if(pilot_only) pilot_year else all_years
if(!all(years %in% all_years)) stop('Invalid requested year')

# Explicit Gregorian month check: file time values may represent mid-month.
get_month_indices <- function(nc,year) {
  tdim <- nc$dim$time
  units <- tdim$units
  origin <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$','\\1',units)
  if(!grepl('^days since ',units) || is.na(as.Date(origin)))
    stop('Unsupported time units: ',units)
  cal <- ncatt_get(nc,'time','calendar')
  if(isTRUE(cal$hasatt) && !cal$value %in%
     c('standard','gregorian','proleptic_gregorian'))
    stop('Unsupported calendar')
  dates <- as.Date(origin)+floor(as.numeric(tdim$vals))
  months <- as.Date(format(dates,'%Y-%m-01'))
  target <- as.Date(sprintf('%04d-%02d-01',year,1:12))
  if(anyDuplicated(months)) stop('Duplicate month coordinates')
  idx <- match(target,months)
  if(anyNA(idx)) stop('Missing target month coordinates')
  if(!'time_bnds' %in% names(nc$var)) stop('Missing time bounds')
  for(m in seq_along(idx)) {
    b <- as.numeric(ncvar_get(nc,'time_bnds',start=c(1L,idx[m]),count=c(2L,1L)))
    bd <- as.Date(origin)+floor(b)
    end <- seq(target[m],by='month',length.out=2L)[2L]-1L
    if(!identical(as.character(bd),as.character(c(target[m],end))))
      stop('Unexpected time bounds for ',target[m])
  }
  idx
}

acquire_year <- function(year) {
  target_name <- sprintf('agcd_r005_monthly_%04d.nc',year)
  final <- file.path(out_dir,target_name)
  part <- paste0(final,'.part.nc')
  target_year <- as.integer(year)
  
  source_record <- inv[
    year == target_year
  ]
  
  if (nrow(source_record) != 1L) {
    stop(
      "Expected exactly one AGCD monthly file for ",
      target_year,
      "; found ",
      nrow(source_record)
    )
  }
  url <- paste0(
    "https://thredds.nci.org.au/thredds/dodsC/",
    source_record$dataset_path
  )
  if(file.exists(part)) stop('Incomplete .part.nc exists; inspect/remove manually: ',part)
  if(file.exists(final)) {
    # Completed files are never silently overwritten. Check structural
    # integrity and checksum; audit still records reuse.
    f <- nc_open(final)
    on.exit(try(nc_close(f),silent=TRUE),add=TRUE)
    if(!'precip' %in% names(f$var) ||
       !identical(as.integer(f$var$precip$varsize),c(886L,691L,12L)))
      stop('Existing output has unexpected dimensions: ',final)
    return(data.table(year=year,status='reused',source_url=url,
                      output_file=final,bytes=as.numeric(file.info(final)$size),
                      sha256=digest(file=final,algo='sha256',serialize=FALSE),
                      tiles=NA_integer_,valid_cells=NA_real_,missing_cells=NA_real_,elapsed_seconds=0))
  }
  t0 <- Sys.time()
  last_error <- ''
  for(attempt in seq_len(max_attempts)) {
    result <- tryCatch(local({
      src <- nc_open(url)
      on.exit(try(nc_close(src),silent=TRUE),add=TRUE)
      if(!'precip' %in% names(src$var)) stop('No precip variable')
      v <- src$var$precip
      if(!identical(vapply(v$dim,function(d)d$name,character(1)),c('lon','lat','time')) ||
         v$units!='mm') stop('Unexpected variable schema/units')
      lon <- as.numeric(src$dim$lon$vals)
      lat <- as.numeric(src$dim$lat$vals)
      if(length(lon)!=length(lon_ref) || length(lat)!=length(lat_ref) ||
         max(abs(lon-lon_ref))>coordinate_tolerance ||
         max(abs(lat-lat_ref))>coordinate_tolerance)
        stop('Coordinate mismatch')
      ti <- get_month_indices(src,year)
      xdim <- ncdim_def('lon','degrees_east',lon)
      ydim <- ncdim_def('lat','degrees_north',lat)
      # CF-compatible day-based time coordinate at each month midpoint.
      midpoints <- as.Date(sprintf('%04d-%02d-15',year,1:12))
      tdim <- ncdim_def('time','days since 1850-01-01 00:00:00',
                        as.numeric(midpoints-as.Date('1850-01-01')))
      pv <- ncvar_def('precip','mm',list(xdim,ydim,tdim),
                      missval=1e20,prec='float',compression=2)
      out <- nc_create(part,list(pv),force_v4=TRUE)
      output_open <- TRUE
      on.exit({if(output_open)try(nc_close(out),silent=TRUE)},add=TRUE)
      ncatt_put(out,0,'source_url',url)
      ncatt_put(out,0,'source_product','AGCD v1 precip total r005 01month')
      ncatt_put(out,0,'year',as.integer(year))
      ncatt_put(out,0,'verification_status','Provisional observational reference; calibration overlap unresolved')
      nx <- length(lon);ny <- length(lat)
      tiles <- 0L;valid <- 0;missing <- 0
      for(j0 in seq.int(1L,ny,by=tile_lat)) {
        nj <- min(tile_lat,ny-j0+1L)
        for(i0 in seq.int(1L,nx,by=tile_lon)) {
          ni <- min(tile_lon,nx-i0+1L)
          if(ni*nj*12L>max_tile_values) stop('Tile too large')
          # One spatial tile and 12 months, never a national cube.
          # Indices are checked but may be nonconsecutive: read one month
          # at a time into a bounded tile array.
          cube <- array(NA_real_,dim=c(ni,nj,12L))
          for(m in 1:12) {
            z <- ncvar_get(src,'precip',start=c(i0,j0,ti[m]),
                           count=c(ni,nj,1L),collapse_degen=FALSE)
            cube[,,m] <- array(z,c(ni,nj))
          }
          good <- is.finite(cube)&cube>=0&cube<1e19
          valid <- valid+sum(good)
          missing <- missing+sum(!good)
          cube[!good] <- NA_real_
          ncvar_put(out,'precip',cube,start=c(i0,j0,1L),count=c(ni,nj,12L))
          rm(cube,good)
          tiles <- tiles+1L
          if(tiles%%20L==0L) message('Year ',year,': tiles ',tiles)
        }
      }
      nc_sync(out)
      nc_close(out);output_open <- FALSE
      if(!file.rename(part,final)) stop('Cannot promote completed output')
      data.table(year=year,status='acquired',source_url=url,output_file=final,
                 bytes=as.numeric(file.info(final)$size),
                 sha256=digest(file=final,algo='sha256',serialize=FALSE),
                 tiles=tiles,valid_cells=valid,missing_cells=missing,
                 elapsed_seconds=as.numeric(difftime(Sys.time(),t0,units='secs')))
    }),error=function(e) {last_error <<- conditionMessage(e);NULL})
    if(!is.null(result)) return(result)
    # Do not retry with a partial file; it must not be mistaken for complete.
    if(file.exists(part)) stop('Acquisition failed; partial output retained: ',part,
                               ' | ',last_error)
    if(attempt<max_attempts) Sys.sleep(retry_seconds)
  }
  stop('Failed ',year,': ',last_error)
}

# Write an incremental audit after each successful year. The script can
# resume using completed outputs; no duplicate acquisition is required.
audit_file <- file.path(table_dir,'bom_agcd_monthly_acquisition_audit_v1.csv')
records <- list()
for(y in years) {
  message('AGCD monthly acquisition: ',y)
  r <- acquire_year(y)
  records[[length(records)+1L]] <- r
  combined <- rbindlist(records,fill=TRUE)
  if(file.exists(audit_file)) {
    old <- fread(audit_file)
    combined <- unique(rbindlist(list(old,combined),fill=TRUE),by='year',fromLast=TRUE)
  }
  setorder(combined,year)
  fwrite(combined,audit_file)
}
cat('\nAGCD MONTHLY ACQUISITION COMPLETE\n')
print(rbindlist(records)[,.(year,status,bytes,tiles,valid_cells,missing_cells,elapsed_seconds)])
cat('Pilot mode: ',pilot_only,'\n',sep='')
cat('No ACCESS-S2 forecasts downloaded; no forecast skill calculated.\n')
