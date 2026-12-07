# ============================================================
# 15_extract_access_s2_lagged_rainfall_ensemble.R
# ACCESS-S2 calibrated monthly precipitation, 27-member March 2015 pilot
# Run from repository root after script 14. Requires data.table, ncdf4.
# Remote OPeNDAP point extraction only: no gridded downloads.
# Retrospective hindcast, NOT an issued operational farmer outlook.
# ============================================================
suppressPackageStartupMessages({library(data.table); library(ncdf4)})

inventory_path <- file.path('tables','agricultural_forecasting',
                            'access_s2_monthly_pr_dataset_inventory_v1.csv')
output_dir <- file.path('tables','agricultural_forecasting')
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
if(!file.exists(inventory_path)) stop('Run script 14 first: ',inventory_path)

forecast_reference_date <- as.Date('2015-03-01')
initialisation_dates <- seq(as.Date('2015-02-21'),forecast_reference_date,by='day')
members <- sprintf('e%02d',1:3)
valid_months <- as.Date(c('2015-04-01','2015-05-01','2015-06-01'))
cell_id <- 'WA_g0007_0017'
target_lat <- -30.75
target_lon <- 117.1875
base <- 'https://thredds.nci.org.au/thredds/dodsC/'
max_attempts <- 3L
pause_seconds <- 0.5

inventory <- fread(inventory_path)
stopifnot(all(c('name','path') %in% names(inventory)))
expected <- CJ(initialisation=initialisation_dates,member=members)
expected[,filename:=sprintf('maq5_pr_%s_%s.nc',format(initialisation,'%Y%m%d'),member)]
# Explicitly match exact filename and member folder; do not silently use
# another initialisation, version or ensemble member.
files <- merge(expected,inventory[,.(filename=name,path)],by='filename',all.x=TRUE,
               allow.cartesian=FALSE)
files <- files[grepl('/hindcast/calibrated/atmos/pr/monthly/',path,fixed=TRUE) &
                 endsWith(path,paste0('/',member,'/',filename))]
if(nrow(files)!=27L || anyNA(files$path) || anyDuplicated(files,by=c('initialisation','member')))
  stop('Expected exactly 27 distinct calibrated monthly precipitation files; inspect inventory')
setorder(files,initialisation,member)

month_start <- function(d) as.Date(format(d,'%Y-%m-01'))
month_days <- function(d) as.integer(seq(d,by='month',length.out=2L)[2L]-d)

extract_one <- function(row) {
  url <- paste0(base,row$path)
  last_error <- ''
  for(attempt in seq_len(max_attempts)) {
    result <- tryCatch({
      nc <- ncdf4::nc_open(url)
      on.exit(ncdf4::nc_close(nc),add=TRUE)
      if(!'pr' %in% names(nc$var)) stop('Missing pr variable')
      dims <- vapply(nc$var$pr$dim,function(x)x$name,character(1))
      if(!identical(dims,c('lon','lat','time'))) stop('Unexpected pr dimensions: ',paste(dims,collapse=','))
      units <- ncdf4::ncatt_get(nc,'pr','units')
      if(!isTRUE(units$hasatt) || units$value!='mm day-1')
        stop('Unexpected pr units: ',paste(units$value,collapse=''))
      time_units <- nc$dim$time$units
      origin <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$','\\1',time_units)
      if(!grepl('^days since ',time_units) || is.na(as.Date(origin)))
        stop('Unsupported time units: ',time_units)
      times <- as.Date(origin)+as.numeric(nc$dim$time$vals)
      months <- month_start(times)
      if(anyDuplicated(months)) stop('Duplicated forecast-valid months')
      idx <- match(valid_months,months)
      if(anyNA(idx)) stop('Missing April-June 2015 forecast-valid months')
      lon <- nc$dim$lon$vals; lat <- nc$dim$lat$vals
      ilon <- which.min(abs(lon-target_lon)); ilat <- which.min(abs(lat-target_lat))
      # Read one cell for each requested month, never a full grid.
      rates <- vapply(idx,function(ti) as.numeric(ncdf4::ncvar_get(nc,'pr',
                                                                   start=c(ilon,ilat,ti),count=c(1L,1L,1L))),numeric(1))
      if(any(!is.finite(rates)) || any(rates<0) || any(rates>=1e19))
        stop('Invalid precipitation values')
      if(abs(lon[ilon]-target_lon)>0.051 || abs(lat[ilat]-target_lat)>0.051)
        stop('Unexpected spatial displacement')
      data.table(initialisation=row$initialisation,member=row$member,
                 cell_id=cell_id,reference_date=forecast_reference_date,
                 valid_month=valid_months,forecast_time_index=idx,
                 rain_rate_mm_day=rates,days_in_month=vapply(valid_months,month_days,integer(1)),
                 monthly_rain_mm=rates*vapply(valid_months,month_days,integer(1)),
                 requested_lat=target_lat,requested_lon=target_lon,
                 forecast_lat=lat[ilat],forecast_lon=lon[ilon],
                 source_path=row$path,source_url=url)
    },error=function(e){last_error <<- conditionMessage(e);NULL})
    if(!is.null(result)) return(result)
    if(attempt<max_attempts) Sys.sleep(3*attempt)
  }
  stop('Failed ',row$filename,': ',last_error)
}

rows <- vector('list',nrow(files))
for(i in seq_len(nrow(files))) {
  message('ACCESS-S2 calibrated ensemble [',i,'/',nrow(files),'] ',files$filename[i])
  rows[[i]] <- extract_one(files[i])
  if(i<nrow(files)) Sys.sleep(pause_seconds)
}
monthly <- rbindlist(rows)
if(nrow(monthly)!=81L || anyDuplicated(monthly,by=c('initialisation','member','valid_month')))
  stop('Incomplete monthly ensemble')
seasonal <- monthly[,.(seasonal_rain_mm=sum(monthly_rain_mm),
                       n_months=.N,first_valid_month=min(valid_month),last_valid_month=max(valid_month)),
                    by=.(reference_date,cell_id,initialisation,member,forecast_lat,forecast_lon)]
if(nrow(seasonal)!=27L || any(seasonal$n_months!=3L)) stop('Incomplete 27-member seasonal ensemble')

monthly_file <- file.path(output_dir,'access_s2_201503_wa_monthly_27member_v1.csv')
seasonal_file <- file.path(output_dir,'access_s2_201503_wa_seasonal_27member_v1.csv')
fwrite(monthly,monthly_file)
fwrite(seasonal,seasonal_file)
cat('\nACCESS-S2 27-MEMBER HINDCAST EXTRACTION COMPLETE\n')
print(seasonal[,.(n=.N,mean_mm=mean(seasonal_rain_mm),
                  median_mm=median(seasonal_rain_mm),minimum_mm=min(seasonal_rain_mm),
                  maximum_mm=max(seasonal_rain_mm),sd_mm=sd(seasonal_rain_mm))])
cat('Retrospective calibrated hindcast only; no skill or operational decision-value claim.\n')
