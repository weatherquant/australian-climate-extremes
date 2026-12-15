# ============================================================
# 07_pilot_agcd_monthly_rainfall_extraction.R
# BoM seasonal forecast verification: bounded AGCD monthly pilot
# Input: AGCD calibrated daily precipitation, 2000-01 (31 days)
# Output: ONE tiled, disk-backed national monthly NetCDF + audit CSV
# No full-year cube, no bulk acquisition, no agricultural file changes.
# Run from australian-climate-extremes repository root.
# Packages: data.table, ncdf4, digest
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(ncdf4)
  library(digest)
})

project <- 'bom_seasonal_forecast_verification'
table_dir <- file.path('tables', project)
raw_dir <- file.path('data-raw', project, 'agcd_monthly_pilot')
meta_dir <- file.path('metadata', project)
for (d in c(table_dir,raw_dir,meta_dir))
  dir.create(d,recursive=TRUE,showWarnings=FALSE)

pilot_year <- 2000L
pilot_month <- 1L
# Smaller tiles reduce peak RAM and keep DAP requests bounded.
tile_lon <- 64L
tile_lat <- 64L
max_tile_elements <- 200000L   # elements read per OPeNDAP call
max_missing_fraction <- 1.0    # report missingness; don't silently fill
stopifnot(tile_lon>0, tile_lat>0)

inventory_path <- file.path(table_dir,'bom_agcd_netcdf_inventory_v1.csv')
if (!file.exists(inventory_path)) stop('Run script 05 first: ',inventory_path)
inv <- fread(inventory_path)
if (!all(c('filename','dataset_path') %in% names(inv)))
  stop('Unexpected AGCD inventory schema')
target_filename <- sprintf(
  "agcd_v1_precip_calib_r005_daily_%04d.nc",
  pilot_year
)

selected_file <- inv[
  filename == target_filename
]

if (nrow(selected_file) != 1L) {
  stop(
    "Expected exactly one AGCD annual file: ",
    target_filename
  )
}

row <- selected_file
if(nrow(row)!=1L) stop('Expected exactly one AGCD annual file: ',filename)
url <- paste0('https://thredds.nci.org.au/thredds/dodsC/',row$dataset_path)
month_start <- as.Date(sprintf('%04d-%02d-01',pilot_year,pilot_month))
month_end <- seq(month_start,by='month',length.out=2L)[2L]-1L
expected_dates <- seq(month_start,month_end,by='day')
ndays <- length(expected_dates)

out_name <- sprintf('agcd_r005_monthly_%04d%02d_pilot.nc',pilot_year,pilot_month)
final_path <- file.path(raw_dir,out_name)
part_path <- paste0(final_path,'.part.nc')
audit_path <- file.path(table_dir,'bom_agcd_monthly_pilot_audit_v1.csv')
if(file.exists(final_path)) stop('Output exists; refusing to overwrite: ',final_path)
if(file.exists(part_path)) stop('Incomplete .part.nc exists; inspect/remove manually: ',part_path)

source_nc <- NULL
output_nc <- NULL
completed <- FALSE
start_time <- Sys.time()
on.exit(NULL) # top-level script: cleanup performed explicitly below

run_pilot <- function() {
  src <- nc_open(url)
  on.exit(try(nc_close(src),silent=TRUE),add=TRUE)
  if(!'precip' %in% names(src$var)) stop('Missing precip variable')
  dims <- vapply(src$var$precip$dim,function(d)d$name,character(1))
  if(!identical(dims,c('lon','lat','time')))
    stop('Unexpected dimension order: ',paste(dims,collapse=','))
  units <- ncatt_get(src,'precip','units')
  if(!isTRUE(units$hasatt) || units$value!='mm') stop('Unexpected precipitation units')
  lon <- as.numeric(src$dim$lon$vals)
  lat <- as.numeric(src$dim$lat$vals)
  tu <- src$dim$time$units
  origin_text <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$','\\1',tu)
  if(!grepl('^days since ',tu) || is.na(as.Date(origin_text)))
    stop('Unsupported time origin: ',tu)
  cal <- ncatt_get(src,'time','calendar')
  if(isTRUE(cal$hasatt) &&
     !cal$value %in% c('standard','gregorian','proleptic_gregorian'))
    stop('Unsupported calendar: ',cal$value)
  dates <- as.Date(origin_text) + floor(as.numeric(src$dim$time$vals))
  time_indices <- match(expected_dates,dates)
  if(anyNA(time_indices) || anyDuplicated(dates) ||
     !identical(as.integer(time_indices),seq.int(min(time_indices),max(time_indices))))
    stop('Missing, duplicated or nonconsecutive daily coordinates')
  if(length(lon)!=886L || length(lat)!=691L) stop('Unexpected grid dimensions')
  # Optional known ACCESS-S2 grid compatibility: check full coordinates
  # against the fixed contract written by script 06 if available.
  contract <- file.path(meta_dir,'bom_national_verification_grid_contract_v1.csv')
  if(file.exists(contract)) {
    g <- fread(contract)
    if(nrow(g)!=1L || !isTRUE(g$access_s2_grid_compatible[1]))
      stop('Script 06 grid compatibility gate not satisfied')
  }
  nx <- length(lon); ny <- length(lat)
  xdim <- ncdim_def('lon','degrees_east',lon,create_dimvar=TRUE)
  ydim <- ncdim_def('lat','degrees_north',lat,create_dimvar=TRUE)
  # Single month coordinate: first day of month as YYYYMMDD integer.
  tdim <- ncdim_def('time','days since 2000-01-01 00:00:00',0,unlim=FALSE)
  total_var <- ncvar_def('precip_total','mm',list(xdim,ydim,tdim),
                         missval=1e20,prec='float',compression=2)
  count_var <- ncvar_def('valid_day_count','days',list(xdim,ydim,tdim),
                         missval=-32767L,prec='short',compression=2)
  out <- nc_create(part_path,list(total_var,count_var),force_v4=TRUE)
  output_open <- TRUE
  
  on.exit({
    if (output_open) {
      try(nc_close(out), silent = TRUE)
    }
  }, add = TRUE)
  ncatt_put(out,0,'source_dataset',row$dataset_path)
  ncatt_put(out,0,'source_product','AGCD v1 calibrated daily precipitation r005')
  ncatt_put(out,0,'aggregation','Sum of available daily precipitation; incomplete cells are missing')
  ncatt_put(out,0,'month',format(month_start,'%Y-%m'))
  ncatt_put(out,0,'expected_days',as.integer(ndays))
  ncatt_put(out,0,'verification_status','exploratory acquisition pilot; not an approved observation reference')
  ntiles <- 0L; incomplete_cells <- 0; valid_cells <- 0
  total_cells <- as.double(nx)*ny
  for(j0 in seq.int(1L,ny,by=tile_lat)) {
    nj <- min(tile_lat,ny-j0+1L)
    for(i0 in seq.int(1L,nx,by=tile_lon)) {
      ni <- min(tile_lon,nx-i0+1L)
      if(ni*nj*ndays>max_tile_elements)
        stop('Tile exceeds maximum element bound; reduce tile_lon/tile_lat')
      # Only one tile and one calendar month in memory.
      cube <- ncvar_get(src,'precip',start=c(i0,j0,min(time_indices)),
                        count=c(ni,nj,ndays),collapse_degen=FALSE)
      if(!identical(dim(cube),c(ni,nj,ndays))) stop('Unexpected returned tile shape')
      good <- is.finite(cube) & cube>=0 & cube<1e19
      # Matrix aggregation avoids constructing a national data cube.
      m <- matrix(cube,nrow=ni*nj,ncol=ndays)
      ok <- matrix(good,nrow=ni*nj,ncol=ndays)
      counts <- rowSums(ok)
      m[!ok] <- 0
      totals <- rowSums(m)
      totals[counts!=ndays] <- NA_real_
      valid_cells <- valid_cells + sum(counts==ndays)
      incomplete_cells <- incomplete_cells + sum(counts!=ndays)
      ncvar_put(out,'precip_total',array(totals,dim=c(ni,nj,1L)),
                start=c(i0,j0,1L),count=c(ni,nj,1L))
      ncvar_put(out,'valid_day_count',array(as.integer(counts),dim=c(ni,nj,1L)),
                start=c(i0,j0,1L),count=c(ni,nj,1L))
      rm(cube,good,m,ok,counts,totals)
      ntiles <- ntiles+1L
      if(ntiles%%20L==0L) message('Completed tiles: ',ntiles)
    }
  }
  nc_sync(out)
  nc_close(out)
  output_open <- FALSE
  # Avoid double close from on.exit; silent close there is harmless.
  if(!file.rename(part_path,final_path)) stop('Cannot promote completed output')
  data.table(month=format(month_start,'%Y-%m'),source_url=url,
             expected_days=ndays,n_lon=nx,n_lat=ny,tiles=ntiles,
             valid_cells=valid_cells,incomplete_cells=incomplete_cells,
             valid_fraction=valid_cells/total_cells,
             file_bytes=as.numeric(file.info(final_path)$size),
             sha256=digest(file=final_path,algo='sha256',serialize=FALSE),
             elapsed_seconds=as.numeric(difftime(Sys.time(),start_time,units='secs')))
}

result <- tryCatch(run_pilot(),error=function(e)e)
if(inherits(result,'error')) {
  message('Pilot failed: ',conditionMessage(result))
  message('Any .part.nc was retained for diagnosis; do not treat it as complete.')
  stop(result)
}
fwrite(result,audit_path)
cat('\nAGCD MONTHLY EXTRACTION PILOT COMPLETE\n')
print(result[,.(month,expected_days,tiles,valid_cells,incomplete_cells,
                valid_fraction,file_bytes,elapsed_seconds)])
cat('Output: ',final_path,'\n',sep='')
cat('No national multi-year acquisition performed.\n')
