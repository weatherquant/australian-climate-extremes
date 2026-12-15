# ============================================================
# 13_validate_raw_access_s2_ensemble.R
# Validate 27 native-grid ACCESS-S2 raw March 2000 members.
# Read-only; tiled checks; no forecast acquisition or regridding.
# Run from australian-climate-extremes repository root.
# Requires: data.table, ncdf4, digest
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(ncdf4); library(digest)
})

project <- 'bom_seasonal_forecast_verification'
tables <- file.path('tables', project)
metadata <- file.path('metadata', project)
input_dir <- file.path('data-raw', project, 'access_s2_raw_march2000_pilot')
dir.create(tables, recursive=TRUE, showWarnings=FALSE)
dir.create(metadata, recursive=TRUE, showWarnings=FALSE)

pilot_year <- 2000L
reference_date <- as.Date('2000-03-01')
target_months <- as.Date(c('2000-04-01','2000-05-01','2000-06-01'))
tile_lon <- 64L; tile_lat <- 64L
coordinate_tolerance <- 1e-6
# Plausibility flags, not automatic proof of data errors.
seasonal_warning_mm <- 5000
# Selected inland/coastal Australian grid locations used only for ensemble
# spread diagnostics; native-grid nearest neighbours, no interpolation.
locations <- data.table(location=c('WA wheatbelt','SA wheatbelt','NSW wheatbelt',
                                   'Melbourne region','Darwin region'),
                        longitude=c(117.2,138.5,147.2,145.0,130.8),
                        latitude=c(-30.75,-34.25,-33.75,-37.8,-12.5))

starts <- c(as.Date(sprintf('2000-02-%02d',21:28)),reference_date)
expected <- CJ(initialisation_date=starts,member=sprintf('e%02d',1:3))
expected[,member_key:=paste0(format(initialisation_date,'%Y%m%d'),'_',member)]
expected[,path:=file.path(input_dir,paste0('raw_pr_native_',member_key,'_aprjun.nc'))]
if(nrow(expected)!=27L || anyDuplicated(expected,by='member_key'))
  stop('Invalid expected ensemble definition')
if(any(!file.exists(expected$path))) {
  print(expected[!file.exists(path),.(member_key,path)])
  stop('Missing native-grid members; complete script 12 first')
}

read_months <- function(nc) {
  units <- nc$dim$time$units
  origin <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$','\\1',units)
  if(!grepl('^days since ',units) || is.na(as.Date(origin)))
    stop('Unsupported time origin: ',units)
  dates <- as.Date(origin)+floor(as.numeric(nc$dim$time$vals))
  as.Date(format(dates,'%Y-%m-01'))
}

reference_lon <- NULL; reference_lat <- NULL
member_rows <- vector('list',nrow(expected))
point_rows <- vector('list',nrow(expected))
for(k in seq_len(nrow(expected))) {
  item <- expected[k]
  message('Validating [',k,'/27] ',item$member_key)
  nc <- nc_open(item$path)
  result <- tryCatch(local({
    if(!'rainfall_mm' %in% names(nc$var)) stop('Missing rainfall_mm')
    v <- nc$var$rainfall_mm
    dims <- vapply(v$dim,function(d)d$name,character(1))
    if(!identical(dims,c('lon','lat','time'))) stop('Unexpected dimension order')
    if(v$units!='mm') stop('Unexpected rainfall units: ',v$units)
    lon <- as.numeric(nc$dim$lon$vals)
    lat <- as.numeric(nc$dim$lat$vals)
    if(length(lon)!=432L || length(lat)!=324L) stop('Unexpected native grid size')
    if(any(diff(lon)<=0) || any(diff(lat)<=0)) stop('Non-monotonic coordinates')
    if(is.null(reference_lon)) {
      reference_lon <<- lon; reference_lat <<- lat
    } else if(length(lon)!=length(reference_lon) || length(lat)!=length(reference_lat) ||
              max(abs(lon-reference_lon))>coordinate_tolerance ||
              max(abs(lat-reference_lat))>coordinate_tolerance) {
      stop('Native coordinates differ across members')
    }
    months <- read_months(nc)
    if(!identical(months,target_months)) stop('Unexpected valid months')
    init <- ncatt_get(nc,0,'initialisation_date')
    mem <- ncatt_get(nc,0,'ensemble_member')
    if(!isTRUE(init$hasatt) || as.character(init$value)!=as.character(item$initialisation_date) ||
       !isTRUE(mem$hasatt) || as.character(mem$value)!=item$member)
      stop('Member provenance mismatch')
    native <- ncatt_get(nc,0,'native_grid')
    if(!isTRUE(native$hasatt)) stop('Missing native-grid provenance')
    
    n <- 0; missing <- 0; negative <- 0; excessive <- 0
    sums <- numeric(3); sums_sq <- numeric(3); minval <- rep(Inf,3)
    maxval <- rep(-Inf,3)
    for(j0 in seq.int(1L,length(lat),by=tile_lat)) {
      nj <- min(tile_lat,length(lat)-j0+1L)
      for(i0 in seq.int(1L,length(lon),by=tile_lon)) {
        ni <- min(tile_lon,length(lon)-i0+1L)
        z <- ncvar_get(nc,'rainfall_mm',start=c(i0,j0,1L),
                       count=c(ni,nj,3L),collapse_degen=FALSE)
        if(!identical(dim(z),c(ni,nj,3L))) stop('Unexpected tile shape')
        for(m in 1:3) {
          x <- as.vector(z[,,m]); good <- is.finite(x)&x<1e19
          missing <- missing+sum(!good)
          negative <- negative+sum(good & x<0)
          excessive <- excessive+sum(good & x>seasonal_warning_mm)
          valid <- x[good]
          if(length(valid)) {
            sums[m] <- sums[m]+sum(valid)
            sums_sq[m] <- sums_sq[m]+sum(valid^2)
            minval[m] <- min(minval,min(valid))
            maxval[m] <- max(maxval,max(valid))
          }
        }
        n <- n+ni*nj
      }
    }
    # All months have the same number of grid points by construction.
    count <- n - missing/3  # exact only when missing evenly distributed
    if(missing>0) stop('Missing values detected: ',missing)
    if(negative>0) stop('Negative rainfall detected: ',negative)
    means <- sums/n
    sds <- sqrt(pmax(0,sums_sq/n-means^2))
    ilon <- vapply(locations$longitude,function(x)which.min(abs(lon-x)),integer(1))
    ilat <- vapply(locations$latitude,function(x)which.min(abs(lat-x)),integer(1))
    point <- rbindlist(lapply(seq_len(nrow(locations)),function(j) {
      vals <- as.numeric(ncvar_get(nc,'rainfall_mm',
                                   start=c(ilon[j],ilat[j],1L),count=c(1L,1L,3L)))
      data.table(member_key=item$member_key,location=locations$location[j],
                 longitude=lon[ilon[j]],latitude=lat[ilat[j]],
                 apr_mm=vals[1],may_mm=vals[2],jun_mm=vals[3],
                 seasonal_mm=sum(vals))
    }))
    list(summary=data.table(member_key=item$member_key,
                            initialisation_date=item$initialisation_date,member=item$member,
                            n_lon=length(lon),n_lat=length(lat),n_months=3L,
                            grid_cells=n,missing_values=missing,negative_values=negative,
                            extreme_warning_values=excessive,
                            april_mean_mm=means[1],may_mean_mm=means[2],june_mean_mm=means[3],
                            april_sd_mm=sds[1],may_sd_mm=sds[2],june_sd_mm=sds[3],
                            minimum_monthly_mm=min(minval),maximum_monthly_mm=max(maxval),
                            bytes=as.numeric(file.info(item$path)$size),
                            sha256=digest(file=item$path,algo='sha256',serialize=FALSE)),points=point)
  }),error=function(e)e)
  try(nc_close(nc),silent=TRUE)
  if(inherits(result,'error')) stop('Validation failed for ',item$member_key,': ',conditionMessage(result))
  member_rows[[k]] <- result$summary
  point_rows[[k]] <- result$points
}

members <- rbindlist(member_rows)
points <- rbindlist(point_rows)
spread <- points[,.(n_members=.N,mean_seasonal_mm=mean(seasonal_mm),
                    sd_seasonal_mm=sd(seasonal_mm),minimum_seasonal_mm=min(seasonal_mm),
                    maximum_seasonal_mm=max(seasonal_mm),distinct_seasonal_values=uniqueN(round(seasonal_mm,6))),
                 by=location]
spread[,flag_zero_spread:=sd_seasonal_mm<=1e-8]
checks <- data.table(
  check=c('27 distinct members','nine initialisations x three members',
          'common native grid','three correct forecast months',
          'no missing rainfall','no negative rainfall','nonzero ensemble spread at sampled sites'),
  passed=c(nrow(members)==27L && uniqueN(members$member_key)==27L,
           uniqueN(members$initialisation_date)==9L &&
             all(members[, .N,by=initialisation_date]$N==3L),
           all(members$n_lon==432L & members$n_lat==324L),
           all(members$n_months==3L),
           all(members$missing_values==0),
           all(members$negative_values==0),
           all(!spread$flag_zero_spread)))

fwrite(members,file.path(tables,'bom_access_s2_raw_march2000_member_validation_v1.csv'))
fwrite(points,file.path(tables,'bom_access_s2_raw_march2000_point_values_v1.csv'))
fwrite(spread,file.path(tables,'bom_access_s2_raw_march2000_ensemble_spread_v1.csv'))
fwrite(checks,file.path(tables,'bom_access_s2_raw_march2000_validation_checks_v1.csv'))
cat('\nRAW ACCESS-S2 27-MEMBER VALIDATION COMPLETE\n')
print(checks)
cat('\nMonthly native-global-grid summary ranges (mm):\n')
print(members[,.(april_mean_range=paste(round(range(april_mean_mm),2),collapse=' to '),
                 may_mean_range=paste(round(range(may_mean_mm),2),collapse=' to '),
                 june_mean_range=paste(round(range(june_mean_mm),2),collapse=' to '),
                 max_monthly_value=max(maximum_monthly_mm),
                 extreme_warning_values=sum(extreme_warning_values))])
cat('\nAustralian-location ensemble spread:\n')
print(spread)
if(!all(checks$passed)) warning('One or more validation checks failed; inspect outputs')
cat('\nRead-only validation. No regridding or skill calculation performed.\n')
