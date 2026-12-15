# ============================================================
# 24_validate_multiseason_access_s2_pilot.R
# ACCESS-S2 raw monthly rainfall: four forecast origins, one year.
# METADATA-ONLY OPeNDAP inspection; no gridded values downloaded.
# Validates 27-member candidate calendars from script 23, and checks
# one representative e01 forecast per origin including DJF rollover.
# Run from australian-climate-extremes repository root.
# Packages: data.table, ncdf4, digest
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(ncdf4)
  library(digest)
})

pilot_year <- 2000L
origin_months <- c(2L,5L,8L,11L)
max_attempts <- 2L
retry_seconds <- 5
project <- 'bom_seasonal_forecast_verification'
tab_dir <- file.path('tables',project)
meta_dir <- file.path('metadata',project)
dir.create(tab_dir,recursive=TRUE,showWarnings=FALSE)
dir.create(meta_dir,recursive=TRUE,showWarnings=FALSE)
manifest_path <- file.path(tab_dir,'bom_access_s2_multiseason_candidate_manifest_v1.csv')
if(!file.exists(manifest_path)) stop('Run script 23 first: ',manifest_path)
m <- fread(manifest_path)
required <- c('origin_year','origin_month','forecast_origin',
              'initialisation_date','member_filename','dataset_path','listed')
if(length(setdiff(required,names(m))))
  stop('Unexpected script 23 manifest schema')
m[,`:=`(forecast_origin=as.Date(forecast_origin),
        initialisation_date=as.Date(initialisation_date))]

add_months <- function(date,n) {
  y <- as.integer(format(date,'%Y'))
  mon <- as.integer(format(date,'%m'))
  k <- y*12L+mon-1L+n
  as.Date(sprintf('%04d-%02d-01',k%/%12L,k%%12L+1L))
}

# Do not silently accept an unexpected ensemble calendar.
coverage <- m[origin_year==pilot_year & origin_month %in% origin_months]
for(om in origin_months) {
  z <- coverage[origin_month==om]
  origin <- as.Date(sprintf('%04d-%02d-01',pilot_year,om))
  expected_dates <- origin - 8:0
  if(nrow(z)!=27L || any(!z$listed) ||
     !setequal(z$initialisation_date,expected_dates) ||
     any(z[, .N,by=initialisation_date]$N!=3L) ||
     !setequal(z$member_filename,sprintf('e%02d',1:3)))
    stop('Candidate ensemble inventory incomplete for origin month ',om)
}

# Open one representative member for each origin, using the EXACT
# dataset path from the archive inventory, not a guessed filename.
selected <- coverage[initialisation_date==forecast_origin & member_filename=='e01']
setorder(selected,origin_month)
if(nrow(selected)!=length(origin_months)) stop('Missing representative members')

inspect <- function(row) {
  origin <- row$forecast_origin
  target <- add_months(origin,1:3)
  url <- paste0('https://thredds.nci.org.au/thredds/dodsC/',row$dataset_path)
  last_error <- ''
  for(attempt in seq_len(max_attempts)) {
    nc <- tryCatch(nc_open(url),error=function(e) {last_error <<- conditionMessage(e);NULL})
    if(is.null(nc)) {
      if(attempt<max_attempts) Sys.sleep(retry_seconds)
      next
    }
    result <- tryCatch(local({
      if(!'pr' %in% names(nc$var)) stop('Missing pr variable')
      v <- nc$var$pr
      dims <- vapply(v$dim,function(d)d$name,character(1))
      if(!identical(dims,c('lon','lat','time'))) stop('Unexpected dimension order')
      lon <- as.numeric(nc$dim$lon$vals)
      lat <- as.numeric(nc$dim$lat$vals)
      if(length(lon)!=432L || length(lat)!=324L ||
         any(diff(lon)<=0) || any(diff(lat)<=0)) stop('Unexpected native grid')
      if(!v$units %in% c('kg m-2 s-1','mm/day','mm day-1'))
        stop('Unexpected precipitation units: ',v$units)
      tu <- nc$dim$time$units
      origin_text <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$',
                         '\\1',tu)
      if(!grepl('^days since ',tu) || is.na(as.Date(origin_text)))
        stop('Unsupported time units: ',tu)
      cal <- ncatt_get(nc,'time','calendar')
      calendar <- if(isTRUE(cal$hasatt)) as.character(cal$value) else 'unspecified'
      if(!calendar %in% c('standard','gregorian','proleptic_gregorian','unspecified'))
        stop('Unsupported calendar: ',calendar)
      dates <- as.Date(origin_text)+floor(as.numeric(nc$dim$time$vals))
      valid_months <- as.Date(format(dates,'%Y-%m-01'))
      if(anyDuplicated(valid_months)) stop('Duplicate valid-month coordinates')
      indices <- match(target,valid_months)
      if(anyNA(indices)) stop('Missing target months: ',paste(target[is.na(indices)],collapse=','))
      # Metadata alone cannot confirm time-cell averaging beyond variable
      # attributes; retain cell_methods and bounds attributes for review.
      cell <- ncatt_get(nc,'pr','cell_methods')
      bounds <- ncatt_get(nc,'time','bounds')
      data.table(origin_month=row$origin_month,origin_date=as.character(origin),
                 initialisation_date=as.character(row$initialisation_date),
                 member=row$member_filename,source_url=url,
                 target_months=paste(target,collapse=','),
                 target_indices=paste(indices,collapse=','),
                 longitude_count=length(lon),latitude_count=length(lat),
                 longitude_min=min(lon),longitude_max=max(lon),
                 latitude_min=min(lat),latitude_max=max(lat),
                 units=v$units,cell_methods=if(isTRUE(cell$hasatt))as.character(cell$value) else NA_character_,
                 time_units=tu,calendar=calendar,
                 time_bounds_variable=if(isTRUE(bounds$hasatt))as.character(bounds$value) else NA_character_,
                 status='ok',detail='')
    }),error=function(e)e,finally=try(nc_close(nc),silent=TRUE))
    if(!inherits(result,'error')) return(result)
    last_error <- conditionMessage(result)
    if(attempt<max_attempts) Sys.sleep(retry_seconds)
  }
  data.table(origin_month=row$origin_month,origin_date=as.character(origin),
             initialisation_date=as.character(row$initialisation_date),
             member=row$member_filename,source_url=url,
             target_months=paste(target,collapse=','),
             target_indices=NA_character_,longitude_count=NA_integer_,latitude_count=NA_integer_,
             longitude_min=NA_real_,longitude_max=NA_real_,
             latitude_min=NA_real_,latitude_max=NA_real_,units=NA_character_,
             cell_methods=NA_character_,time_units=NA_character_,calendar=NA_character_,
             time_bounds_variable=NA_character_,status='error',detail=last_error)
}

records <- vector('list',nrow(selected))
for(i in seq_len(nrow(selected))) {
  message('Inspecting origin ',selected$origin_month[i],
          ' [',i,'/',nrow(selected),']')
  records[[i]] <- inspect(selected[i])
}
audit <- rbindlist(records,fill=TRUE)
fwrite(audit,file.path(tab_dir,'bom_access_s2_multiseason_pilot_metadata_v1.csv'))

# Explicit gate: archive listings are not enough to approve bulk extraction.
gates <- data.table(
  requirement=c('All four representative raw files open',
                'Native 432 x 324 grid consistent',
                'Three forecast-valid months found for each origin',
                'Monthly precipitation units supported',
                'November target crosses into next calendar year'),
  passed=c(all(audit$status=='ok'),
           all(audit$longitude_count==432L & audit$latitude_count==324L,na.rm=FALSE),
           all(!is.na(audit$target_indices)),
           all(audit$units %in% c('kg m-2 s-1','mm/day','mm day-1')),
           grepl('2001-01-01',audit[origin_month==11L]$target_months,fixed=TRUE))
)
gates[is.na(passed),passed:=FALSE]
fwrite(gates,file.path(tab_dir,'bom_access_s2_multiseason_pilot_gates_v1.csv'))

provenance <- data.table(audit_date=as.character(Sys.Date()),
                         inventory=manifest_path,
                         inventory_sha256=digest(file=manifest_path,algo='sha256',serialize=FALSE),
                         pilot_year=pilot_year,remote_files_inspected=nrow(selected),
                         grid_data_downloaded=FALSE)
fwrite(provenance,file.path(meta_dir,'bom_access_s2_multiseason_pilot_provenance_v1.csv'))
cat('\nMULTISEASON ACCESS-S2 PILOT METADATA VALIDATION COMPLETE\n')
print(audit[,.(origin_month,origin_date,target_months,units,
               longitude_count,latitude_count,status,detail)])
cat('\nValidation gates:\n');print(gates)
if(!all(gates$passed)) warning('Pilot gates not all satisfied: do not start bulk acquisition')
cat('No gridded forecast data acquired. No forecast skill calculated.\n')
