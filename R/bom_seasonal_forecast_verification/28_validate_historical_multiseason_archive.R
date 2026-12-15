# ============================================================
# 28_validate_historical_multiseason_archive.R
# ACCESS-S2 raw monthly rainfall: full 1981-2018 four-season archive.
# Read-only, sequential, bounded-memory validation of 4,104 NetCDF files.
# Resume by keeping a per-file validation cache; recheck changed files.
# No download, no regridding, no scoring, no changes to existing NetCDF.
# Run from australian-climate-extremes repository root.
# Packages: data.table, ncdf4, digest
# ============================================================
suppressPackageStartupMessages({library(data.table);library(ncdf4);library(digest)})

project <- 'bom_seasonal_forecast_verification'
tab <- file.path('tables',project)
meta <- file.path('metadata',project)
archive <- file.path('data-raw',project,'access_s2_multiseason_1981_2018')
cache_dir <- file.path(tab,'historical_multiseason_validation_cache')
for(p in c(tab,meta,cache_dir)) dir.create(p,recursive=TRUE,showWarnings=FALSE)
manifest_file <- file.path(tab,'bom_access_s2_multiseason_candidate_manifest_v1.csv')
coverage_file <- file.path(tab,'bom_raw_access_s2_land_coverage_v1.csv')
if(!file.exists(manifest_file)||!file.exists(coverage_file)) stop('Missing script 23 or 14 output')

# SETTINGS: Start with 8 files. After success set max_files <- Inf.
max_files <- Inf
land_fraction_threshold <- 0.80
extreme_warning_mm <- 5000
coordinate_tolerance <- 1e-6
# Check all Australian verification cells and all 3 months, but read only
# small spatial tiles. Full global missing-value count is also recorded.
tile_lon <- 64L;tile_lat <- 64L

add_months <- function(date,n) {
  y <- as.integer(format(date,'%Y'));m <- as.integer(format(date,'%m'))
  k <- y*12L+m-1L+n
  as.Date(sprintf('%04d-%02d-01',k%/%12L,k%%12L+1L))
}
read_months <- function(nc) {
  tu <- nc$dim$time$units
  origin <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$','\\1',tu)
  if(!grepl('^days since ',tu)||is.na(as.Date(origin))) stop('Unsupported time units')
  dates <- as.Date(origin)+floor(as.numeric(nc$dim$time$vals))
  as.Date(format(dates,'%Y-%m-01'))
}

m <- fread(manifest_file)
needed <- c('origin_year','origin_month','forecast_origin','initialisation_date',
            'member_filename','dataset_path','listed')
if(length(setdiff(needed,names(m)))) stop('Unexpected manifest schema')
m[,`:=`(forecast_origin=as.Date(forecast_origin),
        initialisation_date=as.Date(initialisation_date))]
if(nrow(m)!=4104L || any(!m$listed) || anyNA(m$dataset_path))
  stop('Manifest must contain 4104 listed entries')
m[,member_key:=sprintf('%04d%02d_%s_%s',origin_year,origin_month,
                       format(initialisation_date,'%Y%m%d'),member_filename)]
if(anyDuplicated(m,by='member_key')) stop('Duplicate manifest member key')
setorder(m,origin_year,origin_month,initialisation_date,member_filename)
m[,file:=file.path(archive,paste0('raw_pr_native_',member_key,'_three_months.nc'))]
if(any(!file.exists(m$file))) {
  print(m[!file.exists(file),.(member_key,file)])
  stop('Missing expected NetCDF files')
}

coverage <- fread(coverage_file)
required_cov <- c('native_lon_index','native_lat_index','land_fraction')
if(length(setdiff(required_cov,names(coverage)))) stop('Unexpected land coverage schema')
land <- coverage[is.finite(land_fraction)&land_fraction>=land_fraction_threshold]
if(!nrow(land)) stop('No Australian verification cells')
if(any(land$native_lon_index<1L|land$native_lon_index>432L|
       land$native_lat_index<1L|land$native_lat_index>324L))
  stop('Invalid native indices')
# Spatial indices of selected cells in the native global array.
land_ids <- land$native_lon_index+(land$native_lat_index-1L)*432L
land_mask <- matrix(FALSE,nrow=432L,ncol=324L)
land_mask[land_ids] <- TRUE

# Reference grid: use first file, then compare every complete coordinate array.
ref_nc <- nc_open(m$file[1])
ref_lon <- as.numeric(ref_nc$dim$lon$vals)
ref_lat <- as.numeric(ref_nc$dim$lat$vals)
nc_close(ref_nc)
if(length(ref_lon)!=432L || length(ref_lat)!=324L) stop('Unexpected reference grid')

inspect <- function(row) {
  t0 <- Sys.time()
  path <- row$file
  info <- file.info(path)
  if(is.na(info$size) || info$size<=0) stop('Empty file')
  nc <- nc_open(path)
  on.exit(try(nc_close(nc),silent=TRUE),add=TRUE)
  if(!'rainfall_mm' %in% names(nc$var)) stop('Missing rainfall_mm')
  v <- nc$var$rainfall_mm
  if(!identical(vapply(v$dim,function(z)z$name,character(1)),c('lon','lat','time')) ||
     !identical(as.integer(v$varsize),c(432L,324L,3L)) || v$units!='mm')
    stop('Unexpected variable schema/units')
  lon <- as.numeric(nc$dim$lon$vals);lat <- as.numeric(nc$dim$lat$vals)
  if(max(abs(lon-ref_lon))>coordinate_tolerance ||
     max(abs(lat-ref_lat))>coordinate_tolerance) stop('Native coordinate mismatch')
  targets <- add_months(row$forecast_origin,1:3)
  if(!identical(read_months(nc),targets)) stop('Incorrect forecast-valid months')
  origin <- ncatt_get(nc,0,'forecast_origin')
  init <- ncatt_get(nc,0,'initialisation_date')
  mem <- ncatt_get(nc,0,'ensemble_member')
  if(!isTRUE(origin$hasatt)||as.character(origin$value)!=as.character(row$forecast_origin)||
     !isTRUE(init$hasatt)||as.character(init$value)!=as.character(row$initialisation_date)||
     !isTRUE(mem$hasatt)||as.character(mem$value)!=row$member_filename)
    stop('Provenance attributes do not match manifest')
  missing_global <- 0L;negative_global <- 0L;missing_australian <- 0L
  extreme_global <- 0L;max_rain <- -Inf
  for(j0 in seq.int(1L,324L,by=tile_lat)) {
    nj <- min(tile_lat,324L-j0+1L)
    for(i0 in seq.int(1L,432L,by=tile_lon)) {
      ni <- min(tile_lon,432L-i0+1L)
      z <- ncvar_get(nc,'rainfall_mm',start=c(i0,j0,1L),
                     count=c(ni,nj,3L),collapse_degen=FALSE)
      if(!identical(dim(z),c(ni,nj,3L))) stop('Unexpected tile dimensions')
      mask <- land_mask[i0:(i0+ni-1L),j0:(j0+nj-1L),drop=FALSE]
      for(k in 1:3) {
        a <- z[,,k]
        good <- is.finite(a)&a>=0&a<1e19
        missing_global <- missing_global+sum(!is.finite(a)|a>=1e19)
        negative_global <- negative_global+sum(is.finite(a)&a<0)
        missing_australian <- missing_australian+sum(!good & mask)
        extreme_global <- extreme_global+sum(good&a>extreme_warning_mm)
        if(any(good)) max_rain <- max(max_rain,max(a[good]))
      }
    }
  }
  data.table(member_key=row$member_key,origin_year=row$origin_year,
             origin_month=row$origin_month,status='ok',
             missing_global=missing_global,negative_global=negative_global,
             missing_australian=missing_australian,
             extreme_global=extreme_global,maximum_monthly_mm=max_rain,
             bytes=as.numeric(info$size),mtime=as.numeric(info$mtime),
             sha256=digest(file=path,algo='sha256',serialize=FALSE),
             elapsed_seconds=as.numeric(difftime(Sys.time(),t0,units='secs')))
}

# Each completed check is cached by member key and source file size/mtime.
# A failed inspection is also recorded but never mistaken for success.
inspect_cached <- function(row) {
  cache_file <- file.path(cache_dir,paste0(row$member_key,'.rds'))
  info <- file.info(row$file)
  if(file.exists(cache_file)) {
    old <- tryCatch(readRDS(cache_file),error=function(e)NULL)
    if(!is.null(old) && identical(old$bytes,as.numeric(info$size)) &&
       identical(old$mtime,as.numeric(info$mtime)) && old$status=='ok')
      return(old)
  }
  ans <- tryCatch(inspect(row),error=function(e)
    data.table(member_key=row$member_key,origin_year=row$origin_year,
               origin_month=row$origin_month,status='failed',detail=conditionMessage(e),
               bytes=as.numeric(info$size),mtime=as.numeric(info$mtime)))
  saveRDS(ans,paste0(cache_file,'.part'))
  if(!file.rename(paste0(cache_file,'.part'),cache_file)) stop('Cache write failure')
  ans
}

scope <- if(is.finite(max_files)) head(m,as.integer(max_files)) else m
message('Validating ',nrow(scope),' of ',nrow(m),' files')
results <- vector('list',nrow(scope))
for(i in seq_len(nrow(scope))) {
  results[[i]] <- inspect_cached(scope[i])
  if(i%%25L==0L || i==nrow(scope))
    message('Validated or checked: ',i,'/',nrow(scope))
}
run <- rbindlist(results,fill=TRUE)
summary <- run[,.(members=.N,passed=sum(status=='ok'),failed=sum(status!='ok'),
                  missing_australian=sum(missing_australian,na.rm=TRUE),
                  missing_global=sum(missing_global,na.rm=TRUE),
                  negative_global=sum(negative_global,na.rm=TRUE),
                  extreme_global=sum(extreme_global,na.rm=TRUE)),by=.(origin_month)]
fwrite(run,file.path(tab,'bom_access_s2_multiseason_archive_validation_checked_v1.csv'))
fwrite(summary,file.path(tab,'bom_access_s2_multiseason_archive_validation_summary_v1.csv'))
fwrite(run[status!='ok'],file.path(tab,'bom_access_s2_multiseason_archive_validation_failures_v1.csv'))
cat('\nMULTISEASON HISTORICAL ARCHIVE VALIDATION RUN COMPLETE\n')
cat('Files checked:',nrow(run),'of 4104\n')
print(summary)
if (
  nrow(run) == 4104L &&
  all(run$status == "ok") &&
  all(run$missing_australian == 0L)
) {
  
  cat(
    "FULL ARCHIVE PASSED: 4104 files; ",
    "no invalid Australian verification values.\n"
  )
  
} else {
  
  cat(
    "NOT YET FULLY VALIDATED: ",
    "inspect failures or extend max_files to Inf.\n"
  )
  
}