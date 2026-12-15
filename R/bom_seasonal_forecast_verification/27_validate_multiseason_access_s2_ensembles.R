# ============================================================
# 27_validate_multiseason_access_s2_ensembles.R
# READ-ONLY validation of four 27-member ACCESS-S2 raw ensembles (2000).
# Native grid, correct valid months, rainfall plausibility, missing values,
# Australian verification-domain completeness, ensemble spread, provenance.
# No download, interpolation, modification of acquired files, or skill score.
# Run from australian-climate-extremes repository root.
# Requires: data.table, ncdf4, digest
# ============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(ncdf4)
  library(digest)
})

project <- 'bom_seasonal_forecast_verification'
tab_dir <- file.path('tables',project)
meta_dir <- file.path('metadata',project)
raw_dir <- file.path('data-raw',project,'access_s2_multiseason_1981_2018')
dir.create(tab_dir,recursive=TRUE,showWarnings=FALSE)
dir.create(meta_dir,recursive=TRUE,showWarnings=FALSE)

pilot_year <- 2000L
origins <- c(2L,5L,8L,11L)
land_threshold <- 0.80
coordinate_tolerance <- 1e-6
extreme_warning_mm <- 5000
# Full native grid is only 432 x 324 x 3 (~1.7 MB doubles per member).
# Each member is read and discarded before opening the next.

manifest_path <- file.path(tab_dir,'bom_access_s2_multiseason_candidate_manifest_v1.csv')
coverage_path <- file.path(tab_dir,'bom_raw_access_s2_land_coverage_v1.csv')
if(!file.exists(manifest_path) || !file.exists(coverage_path))
  stop('Missing script 23 manifest or script 14 land coverage')
manifest <- fread(manifest_path)
coverage <- fread(coverage_path)
required <- c('origin_year','origin_month','forecast_origin',
              'initialisation_date','member_filename','dataset_path','listed')
if(length(setdiff(required,names(manifest)))) stop('Unexpected manifest schema')
manifest[,`:=`(forecast_origin=as.Date(forecast_origin),
               initialisation_date=as.Date(initialisation_date))]
manifest <- manifest[origin_year==pilot_year & origin_month %in% origins]
setorder(manifest,origin_month,initialisation_date,member_filename)
if(nrow(manifest)!=108L || any(!manifest$listed) ||
   anyDuplicated(manifest,by=c('origin_month','initialisation_date','member_filename')))
  stop('Expected 108 unique listed members')
for(om in origins) {
  z <- manifest[origin_month==om]
  origin <- as.Date(sprintf('%04d-%02d-01',pilot_year,om))
  if(nrow(z)!=27L || !setequal(z$initialisation_date,origin-8:0) ||
     any(z[, .N,by=initialisation_date]$N!=3L) ||
     !setequal(z$member_filename,sprintf('e%02d',1:3)))
    stop('Incomplete lagged ensemble for origin ',om)
}
if(!all(c('native_lon_index','native_lat_index','land_fraction') %in% names(coverage)))
  stop('Unexpected land coverage schema')
land <- coverage[is.finite(land_fraction) & land_fraction>=land_threshold]
if(!nrow(land)) stop('No Australian verification cells')
if(any(land$native_lon_index<1|land$native_lon_index>432|
       land$native_lat_index<1|land$native_lat_index>324))
  stop('Bad native-grid indices in coverage')
land_ids <- land$native_lon_index+(land$native_lat_index-1L)*432L

add_months <- function(date,n) {
  y <- as.integer(format(date,'%Y'))
  m <- as.integer(format(date,'%m'))
  k <- y*12L+m-1L+n
  as.Date(sprintf('%04d-%02d-01',k%/%12L,k%%12L+1L))
}
read_months <- function(nc) {
  units <- nc$dim$time$units
  origin <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$','\\1',units)
  if(!grepl('^days since ',units) || is.na(as.Date(origin)))
    stop('Unsupported time coordinate units: ',units)
  dates <- as.Date(origin)+floor(as.numeric(nc$dim$time$vals))
  as.Date(format(dates,'%Y-%m-01'))
}

ref_lon <- NULL
ref_lat <- NULL
member_rows <- vector('list',nrow(manifest))
missing_rows <- list()
point_rows <- list()
# Three independent native cells to check spread, not skill.
locations <- data.table(name=c('WA wheatbelt','NSW inland','Darwin'),
                        longitude=c(117.2,147.2,130.8),latitude=c(-30.75,-33.75,-12.5))

inspect_one <- function(row) {
  key <- paste0(format(row$initialisation_date,'%Y%m%d'),'_',row$member_filename)
  name <- sprintf('raw_pr_native_%04d%02d_%s_three_months.nc',
                  row$origin_year,row$origin_month,key)
  path <- file.path(raw_dir,name)
  if(!file.exists(path)) stop('Missing output: ',path)
  nc <- nc_open(path)
  on.exit(try(nc_close(nc),silent=TRUE),add=TRUE)
  if(!'rainfall_mm' %in% names(nc$var)) stop('Missing rainfall_mm: ',key)
  v <- nc$var$rainfall_mm
  dims <- vapply(v$dim,function(d)d$name,character(1))
  if(!identical(dims,c('lon','lat','time')) ||
     !identical(as.integer(v$varsize),c(432L,324L,3L)) || v$units!='mm')
    stop('Unexpected rainfall schema: ',key)
  lon <- as.numeric(nc$dim$lon$vals)
  lat <- as.numeric(nc$dim$lat$vals)
  if(any(diff(lon)<=0) || any(diff(lat)<=0)) stop('Non-monotone coordinates')
  if(is.null(ref_lon)) {
    ref_lon <<- lon;ref_lat <<- lat
  } else if(max(abs(lon-ref_lon))>coordinate_tolerance ||
            max(abs(lat-ref_lat))>coordinate_tolerance) {
    stop('Inconsistent native grid: ',key)
  }
  expected_months <- add_months(row$forecast_origin,1:3)
  actual_months <- read_months(nc)
  if(!identical(actual_months,expected_months))
    stop('Incorrect valid months: ',key,' expected ',paste(expected_months,collapse=','),
         ' got ',paste(actual_months,collapse=','))
  init <- ncatt_get(nc,0,'initialisation_date')
  mem <- ncatt_get(nc,0,'ensemble_member')
  origin <- ncatt_get(nc,0,'forecast_origin')
  if(!isTRUE(init$hasatt) || as.character(init$value)!=as.character(row$initialisation_date) ||
     !isTRUE(mem$hasatt) || as.character(mem$value)!=row$member_filename ||
     !isTRUE(origin$hasatt) || as.character(origin$value)!=as.character(row$forecast_origin))
    stop('Provenance mismatch: ',key)
  z <- ncvar_get(nc,'rainfall_mm',start=c(1L,1L,1L),
                 count=c(432L,324L,3L),collapse_degen=FALSE)
  if(!identical(dim(z),c(432L,324L,3L))) stop('Unexpected data shape')
  good <- is.finite(z)&z>=0&z<1e19
  missing <- which(!good,arr.ind=TRUE)
  if(nrow(missing)>0L) {
    missing_rows[[length(missing_rows)+1L]] <<- data.table(
      origin_month=row$origin_month,member_key=key,
      longitude=lon[missing[,1]],latitude=lat[missing[,2]],
      valid_month=as.character(expected_months[missing[,3]]),
      inside_verification_domain=(missing[,1]+(missing[,2]-1L)*432L) %in% land_ids)
  }
  land_good <- vapply(1:3,function(k) {
    x <- as.vector(z[,,k])[land_ids]
    all(is.finite(x)&x>=0&x<1e19)
  },logical(1))
  if(!all(land_good)) stop('Missing or invalid Australian verification value: ',key)
  extreme <- sum(good & z>extreme_warning_mm)
  mean_monthly <- vapply(1:3,function(k)mean(z[,,k],na.rm=TRUE),numeric(1))
  for(j in seq_len(nrow(locations))) {
    i_lon <- which.min(abs(lon-locations$longitude[j]))
    i_lat <- which.min(abs(lat-locations$latitude[j]))
    vals <- as.numeric(z[i_lon,i_lat,])
    point_rows[[length(point_rows)+1L]] <<- data.table(
      origin_month=row$origin_month,member_key=key,location=locations$name[j],
      seasonal_mm=sum(vals))
  }
  data.table(origin_month=row$origin_month,member_key=key,
             status='ok',valid_months=paste(expected_months,collapse=','),
             grid_lon=length(lon),grid_lat=length(lat),
             missing_global=nrow(missing),missing_australian=sum(!land_good),
             negative_global=sum(is.finite(z)&z<0),
             extreme_warning_values=extreme,
             monthly_mean_1=mean_monthly[1],monthly_mean_2=mean_monthly[2],
             monthly_mean_3=mean_monthly[3],
             maximum_monthly_mm=max(z[good]),
             bytes=as.numeric(file.info(path)$size),
             sha256=digest(file=path,algo='sha256',serialize=FALSE))
}

for(k in seq_len(nrow(manifest))) {
  row <- manifest[k]
  message('Validating [',k,'/108] origin ',row$origin_month,' ',
          as.character(row$initialisation_date),' ',row$member_filename)
  member_rows[[k]] <- inspect_one(row)
}
member_summary <- rbindlist(member_rows)
missing_table <- if(length(missing_rows)) rbindlist(missing_rows) else
  data.table(origin_month=integer(),member_key=character(),longitude=numeric(),
             latitude=numeric(),valid_month=character(),inside_verification_domain=logical())
points <- rbindlist(point_rows)
spread <- points[,.(members=.N,distinct_totals=uniqueN(round(seasonal_mm,6)),
                    ensemble_sd_mm=sd(seasonal_mm),minimum_mm=min(seasonal_mm),
                    maximum_mm=max(seasonal_mm)),by=.(origin_month,location)]

season_summary <- member_summary[,.(members=.N,
                                    missing_global=sum(missing_global),
                                    missing_australian=sum(missing_australian),
                                    extreme_warning_values=sum(extreme_warning_values),
                                    mean_month_1=mean(monthly_mean_1),mean_month_2=mean(monthly_mean_2),
                                    mean_month_3=mean(monthly_mean_3),
                                    maximum_monthly_mm=max(maximum_monthly_mm)),by=origin_month]
checks <- data.table(
  requirement=c('108 unique complete member files',
                '27 members per origin','Common 432 x 324 native grid',
                'Three correct valid months per origin','No missing Australian rainfall',
                'No negative rainfall','Nonzero spread at sampled Australian sites',
                'November season crosses into February 2001'),
  passed=c(nrow(member_summary)==108L && uniqueN(member_summary$member_key)==108L,
           all(season_summary$members==27L),
           all(member_summary$grid_lon==432L & member_summary$grid_lat==324L),
           all(member_summary$status=='ok'),
           all(member_summary$missing_australian==0L),
           all(member_summary$negative_global==0L),
           all(spread$ensemble_sd_mm>0 & spread$distinct_totals>1L),
           all(grepl('2001-02-01',member_summary[origin_month==11L]$valid_months,fixed=TRUE)))
)

fwrite(member_summary,file.path(tab_dir,'bom_access_s2_multiseason_member_validation_v1.csv'))
fwrite(missing_table,file.path(tab_dir,'bom_access_s2_multiseason_missing_locations_v1.csv'))
fwrite(season_summary,file.path(tab_dir,'bom_access_s2_multiseason_validation_summary_v1.csv'))
fwrite(spread,file.path(tab_dir,'bom_access_s2_multiseason_ensemble_spread_v1.csv'))
fwrite(checks,file.path(tab_dir,'bom_access_s2_multiseason_validation_gates_v1.csv'))
cat('\n108-MEMBER MULTISEASON VALIDATION COMPLETE\n')
print(season_summary)
cat('\nValidation gates:\n');print(checks)
cat('\nMissing-value locations:\n');print(missing_table)
cat('\nAustralian ensemble spread:\n');print(spread)
cat('WARNING: Values above ',extreme_warning_mm,
    ' mm are flagged for review, not automatically erroneous.\n',sep='')
cat('No gridded downloads, regridding, or skill calculations performed.\n')
