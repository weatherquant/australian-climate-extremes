# ============================================================
# 19_build_regional_access_s2_agricultural_verification.R
# v2: fixed ACCESS-S2-valid wheat-production mask per state, consistently
# applied to calibrated hindcasts, NASA POWER observations and climatology.
# Run from repository root. Requires data.table, arrow, ncdf4, scoringRules,
# digest. Existing v1 regional caches are intentionally NOT reused.
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(arrow); library(ncdf4)
  library(scoringRules); library(digest)
})

pilot_only <- FALSE
pilot_state <- 'SA'
pilot_year <- 2010L
states <- c('NSW','QLD','SA','VIC','WA')
years <- 2010:2018
baseline_start <- 1990L
min_baseline_years <- 20L
min_retained_wheat_weight <- 0.90  # explicit exploratory acceptance rule
max_attempts <- 2L
pause_seconds <- 0.4

root <- file.path('data-raw','agricultural_forecasting')
tables <- file.path('tables','agricultural_forecasting')
cache <- file.path(root,'access_s2_regional_cache_v2_fixed_mask')
dir.create(cache,recursive=TRUE,showWarnings=FALSE)
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
weights_file <- file.path(root,'weather','wheat_cell_weights.csv')
geo_file <- file.path(tables,'independent_wheat_geography_provenance_v1.csv')
weather_file <- file.path(root,'weather','daily_weather_cells.parquet')
inv_file <- file.path(tables,'access_s2_monthly_pr_dataset_inventory_v1.csv')
for(p in c(weights_file,geo_file,weather_file,inv_file))
  if(!file.exists(p)) stop('Missing input: ',p)

wt <- fread(weights_file)
geo <- fread(geo_file)
for(nm in c('state_code','cell_id','wheat_weight'))
  if(!nm %in% names(wt)) stop('Missing wheat weights column: ',nm)
for(nm in c('cell_id','latitude','longitude'))
  if(!nm %in% names(geo)) stop('Missing wheat geography column: ',nm)
geo <- unique(geo[,.(cell_id,latitude,longitude)])
if(anyDuplicated(geo,by='cell_id') || anyDuplicated(wt,by=c('state_code','cell_id')))
  stop('Duplicate geography or wheat-weight keys')
wt <- merge(wt[state_code %in% states & is.finite(wheat_weight) & wheat_weight>0,
               .(state_code,cell_id,wheat_weight)],geo,by='cell_id',all.x=TRUE)
if(anyNA(wt$latitude) || anyNA(wt$longitude)) stop('Missing wheat-cell coordinates')
if(!setequal(unique(wt$state_code),states)) stop('Missing state wheat weights')
wt[,original_weight:=wheat_weight/sum(wheat_weight),by=state_code]
inv <- fread(inv_file)
if(anyDuplicated(inv,by='path')) stop('Duplicate archive paths')

run_states <- if(pilot_only) pilot_state else states
run_years <- if(pilot_only) pilot_year else years
if(!all(run_states %in% states) || any(run_years < baseline_start+min_baseline_years))
  stop('Invalid experiment scope')

manifest <- function(year) {
  ref <- as.Date(sprintf('%04d-03-01',year))
  dates <- c(as.Date(sprintf('%04d-02-%02d',year,21:28)),ref)
  x <- CJ(initialisation=dates,member=sprintf('e%02d',1:3))
  x[,`:=`(year=year,reference_date=ref,
          filename=sprintf('maq5_pr_%s_%s.nc',format(initialisation,'%Y%m%d'),member))]
  x <- merge(x,inv[,.(filename=name,path)],by='filename',all.x=TRUE)
  if(nrow(x)!=27L || anyNA(x$path) || anyDuplicated(x,by=c('initialisation','member')) ||
     any(!grepl('/hindcast/calibrated/atmos/pr/monthly/',x$path,fixed=TRUE)) ||
     any(!endsWith(x$path,paste0('/',x$member,'/',x$filename))))
    stop('Incomplete 27-member archive inventory for ',year)
  setorder(x,initialisation,member)
  x
}

month_start <- function(x) as.Date(format(x,'%Y-%m-01'))
month_days <- function(x) as.integer(seq(x,by='month',length.out=2L)[2]-x)

# Open/close NetCDF inside a single attempt, including error paths.
read_region_field <- function(row,state) {
  cells <- wt[state_code==state]
  url <- paste0('https://thredds.nci.org.au/thredds/dodsC/',row$path)
  months <- as.Date(sprintf('%04d-%02d-01',row$year,c(4,5,6)))
  last_error <- ''
  for(attempt in seq_len(max_attempts)) {
    result <- tryCatch(local({
      nc <- ncdf4::nc_open(url)
      on.exit(try(ncdf4::nc_close(nc),silent=TRUE),add=TRUE)
      dims <- vapply(nc$var$pr$dim,function(d)d$name,character(1))
      if(!identical(dims,c('lon','lat','time'))) stop('Unexpected pr dimensions')
      unit <- ncdf4::ncatt_get(nc,'pr','units')
      if(!isTRUE(unit$hasatt) || unit$value!='mm day-1') stop('Unexpected pr units')
      tu <- nc$dim$time$units
      origin <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$','\\1',tu)
      if(!grepl('^days since ',tu) || is.na(as.Date(origin))) stop('Bad time origin')
      valid <- month_start(as.Date(origin)+as.numeric(nc$dim$time$vals))
      if(anyDuplicated(valid)) stop('Duplicate forecast months')
      ti <- match(months,valid)
      if(anyNA(ti)) stop('Missing valid forecast months')
      lon <- nc$dim$lon$vals; lat <- nc$dim$lat$vals
      li <- vapply(cells$longitude,function(z)which.min(abs(lon-z)),integer(1))
      ai <- vapply(cells$latitude,function(z)which.min(abs(lat-z)),integer(1))
      if(any(abs(lon[li]-cells$longitude)>0.051) ||
         any(abs(lat[ai]-cells$latitude)>0.051)) stop('Grid-cell coordinate mismatch')
      i0 <- min(li); j0 <- min(ai)
      nx <- max(li)-i0+1L; ny <- max(ai)-j0+1L
      if(nx*ny>200000L) stop('Spatial request exceeds safe bound')
      values <- matrix(NA_real_,nrow=nrow(cells),ncol=3L)
      for(m in 1:3) {
        grid <- ncdf4::ncvar_get(nc,'pr',start=c(i0,j0,ti[m]),
                                 count=c(nx,ny,1L),collapse_degen=FALSE)
        grid <- array(grid,dim=c(nx,ny))
        values[,m] <- grid[cbind(li-i0+1L,ai-j0+1L)]
      }
      d <- data.table(cell_id=cells$cell_id,
                      apr=values[,1],may=values[,2],jun=values[,3])
      d
    }),error=function(e) {last_error <<- conditionMessage(e);NULL})
    if(!is.null(result)) return(result)
    if(attempt<max_attempts) {
      message('Remote attempt failed: ',last_error,'; retry in 10 seconds')
      Sys.sleep(10)
    }
  }
  stop('Failed ',state,' ',row$filename,': ',last_error)
}

# Freeze the state mask from one predeclared reference member, with a
# common valid-cell intersection across its April/May/June fields.
# Every later member MUST have valid data on every frozen eligible cell.
mask_file <- function(state) file.path(cache,paste0('mask_',state,'.csv'))
load_mask <- function(state,first_row) {
  path <- mask_file(state)
  cells <- copy(wt[state_code==state])
  if(file.exists(path)) {
    mask <- fread(path)
    if(!all(c('cell_id','eligible','original_weight','analysis_weight','mask_reference_file') %in% names(mask)))
      stop('Invalid saved mask: ',path)
    if(!setequal(mask$cell_id,cells$cell_id)) stop('Saved mask geography differs')
    if(uniqueN(mask$mask_reference_file)!=1L || unique(mask$mask_reference_file)!=first_row$filename)
      stop('Saved mask derived from different reference forecast')
    mask <- merge(cells[,.(cell_id,original_weight)],
                  mask[,.(cell_id,eligible,source_original_weight=original_weight,
                          analysis_weight)],by='cell_id')
    if(any(abs(mask$original_weight-mask$source_original_weight)>1e-10))
      stop('Saved mask weights differ from source weights')
    mask[,source_original_weight:=NULL]
  } else {
    message('Establishing fixed wheat-production mask for ',state)
    d <- read_region_field(first_row,state)
    good <- is.finite(d$apr)&d$apr>=0&d$apr<1e19 &
      is.finite(d$may)&d$may>=0&d$may<1e19 &
      is.finite(d$jun)&d$jun>=0&d$jun<1e19
    mask <- merge(cells[,.(cell_id,original_weight)],
                  d[,.(cell_id)],by='cell_id')
    mask[,eligible:=good[match(cell_id,d$cell_id)]]
    retained <- sum(mask$original_weight[mask$eligible])
    if(retained<min_retained_wheat_weight)
      stop('Retained wheat-area weight below threshold: ',retained)
    mask[,analysis_weight:=ifelse(eligible,original_weight/retained,0)]
    mask[,mask_reference_file:=first_row$filename]
    fwrite(mask,path)
  }
  if(anyNA(mask$eligible) || anyNA(mask$analysis_weight) ||
     abs(sum(mask$analysis_weight)-1)>1e-8 ||
     any(mask$analysis_weight[!mask$eligible]!=0)) stop('Invalid fixed mask weights')
  retained <- sum(mask$original_weight[mask$eligible])
  if(retained<min_retained_wheat_weight) stop('Saved mask below coverage threshold')
  message(state,' retained wheat-area weight: ',round(retained,6),
          '; excluded weight: ',round(1-retained,6))
  mask
}

# Only the fixed mask's positive-weight cells enter BOTH observed and
# forecast aggregates. Do not silently renormalise a member-specific mask.
forecast_one <- function(row,state,mask) {
  cache_file <- file.path(cache,sprintf('regional_%s_%s_%s.csv',state,
                                        format(row$initialisation,'%Y%m%d'),row$member))
  if(file.exists(cache_file)) {
    out <- fread(cache_file)
  } else {
    d <- read_region_field(row,state)
    d <- merge(mask[,.(cell_id,eligible,analysis_weight)],d,by='cell_id')
    selected <- d[eligible==TRUE]
    good <- is.finite(selected$apr)&selected$apr>=0&selected$apr<1e19 &
      is.finite(selected$may)&selected$may>=0&selected$may<1e19 &
      is.finite(selected$jun)&selected$jun>=0&selected$jun<1e19
    if(!all(good)) stop('Frozen mask has missing forecast values for ',row$filename,
                        '; do not alter mask silently')
    months <- as.Date(sprintf('%04d-%02d-01',row$year,c(4,5,6)))
    rates <- vapply(c('apr','may','jun'),function(v)
      sum(selected[[v]]*selected$analysis_weight),numeric(1))
    out <- data.table(valid_month=months,rate_mm_day=as.numeric(rates),
                      monthly_mm=as.numeric(rates)*vapply(months,month_days,integer(1)))
    tmp <- paste0(cache_file,'.part'); fwrite(out,tmp)
    if(!file.rename(tmp,cache_file)) stop('Cannot save cache')
    Sys.sleep(pause_seconds)
  }
  expected <- as.Date(sprintf('%04d-%02d-01',row$year,c(4,5,6)))
  if(nrow(out)!=3L || !isTRUE(all(sort(as.Date(out$valid_month))==expected)) ||
     any(!is.finite(out$monthly_mm)) || any(out$monthly_mm<0))
    stop('Invalid fixed-mask cache: ',cache_file)
  data.table(state_code=state,year=row$year,reference_date=row$reference_date,
             initialisation=row$initialisation,member=row$member,
             forecast_mm=sum(out$monthly_mm),cache_file=cache_file,
             source_path=row$path)
}

# Prepare masks first; masks are held fixed across years and members.
masks <- list()
for(state in run_states) {
  first <- manifest(min(run_years))[1L]
  masks[[state]] <- load_mask(state,first)
}

# NASA POWER observations, restricted to the SAME fixed analysis mask.
weather <- as.data.table(arrow::read_parquet(weather_file,
                                             col_select=c('cell_id','date','rain_mm')))
weather[,date:=as.Date(date)]
if(anyDuplicated(weather,by=c('cell_id','date'))) stop('Duplicate weather cell-day')
mask_all <- rbindlist(lapply(names(masks),function(s) {
  x <- masks[[s]][eligible==TRUE,.(cell_id,analysis_weight)]
  x[,state_code:=s]
  x
}))
weather <- merge(weather,mask_all,by='cell_id',allow.cartesian=TRUE)
weather <- weather[date>=as.Date(sprintf('%04d-04-01',baseline_start)) &
                     date<=as.Date(sprintf('%04d-06-30',max(run_years)))]
weather[,`:=`(year=as.integer(format(date,'%Y')),
              month=as.integer(format(date,'%m')))]
weather <- weather[month %in% 4:6]
cell_year <- weather[,.(n_days=.N,missing=sum(!is.finite(rain_mm)),
                        total_mm=sum(rain_mm,na.rm=TRUE)),
                     by=.(state_code,cell_id,analysis_weight,year)]
cell_year[,expected_days:=as.integer(as.Date(sprintf('%04d-07-01',year))-
                                       as.Date(sprintf('%04d-04-01',year)))]
if(any(cell_year$n_days!=cell_year$expected_days) || any(cell_year$missing>0))
  stop('Incomplete NASA POWER data for fixed-mask wheat cells')
observed <- cell_year[,.(observed_mm=sum(total_mm*analysis_weight),
                         sum_weights=sum(analysis_weight)),by=.(state_code,year)]
if(any(abs(observed$sum_weights-1)>1e-8)) stop('Observed mask weights incomplete')
rm(weather,cell_year);gc(verbose=FALSE)

ensemble_list <- list();score_list <- list();k <- 0L
for(year in run_years) {
  mf <- manifest(year)
  for(state in run_states) {
    member_rows <- vector('list',27L)
    for(i in seq_len(27L)) {
      k <- k+1L
      message('ACCESS-S2 fixed-mask [',k,'/',length(run_years)*length(run_states)*27L,
              '] ',state,' ',mf$filename[i])
      member_rows[[i]] <- forecast_one(mf[i],state,masks[[state]])
    }
    members_df <- rbindlist(member_rows)
    if(nrow(members_df)!=27L || anyDuplicated(members_df,by=c('initialisation','member')))
      stop('Incomplete ensemble for ',state,' ',year)
    ensemble_list[[length(ensemble_list)+1L]] <- members_df
    baseline <- observed$observed_mm[observed$state_code==state &
                                       observed$year<year & observed$year>=baseline_start]
    y <- observed$observed_mm[observed$state_code==state & observed$year==year]
    if(length(baseline)<min_baseline_years || length(y)!=1L)
      stop('Missing pre-issue climatology or verifying observation')
    a <- as.numeric(scoringRules::crps_sample(y=y,dat=members_df$forecast_mm))
    b <- as.numeric(scoringRules::crps_sample(y=y,dat=baseline))
    if(!is.finite(a) || !is.finite(b) || b<=0) stop('Invalid CRPS')
    q20 <- as.numeric(quantile(baseline,0.2,names=FALSE))
    score_list[[length(score_list)+1L]] <- data.table(
      state_code=state,year=year,reference_date=as.Date(sprintf('%04d-03-01',year)),
      n_members=27L,n_climatology=length(baseline),observed_mm=y,
      ensemble_mean_mm=mean(members_df$forecast_mm),
      climatology_mean_mm=mean(baseline),crps_access_mm=a,
      crps_climatology_mm=b,crps_improvement_mm=b-a,
      retained_original_wheat_weight=sum(masks[[state]]$original_weight[masks[[state]]$eligible]),
      lower_quintile_threshold_mm=q20,
      forecast_prob_lower_quintile=mean(members_df$forecast_mm<q20),
      observed_lower_quintile=as.integer(y<q20))
  }
}
ensemble <- rbindlist(ensemble_list)
scores <- rbindlist(score_list)
summary <- scores[,.(n_years=.N,mean_crps_access=mean(crps_access_mm),
                     mean_crps_climatology=mean(crps_climatology_mm),
                     aggregate_crps_skill=1-mean(crps_access_mm)/mean(crps_climatology_mm),
                     lower_quintile_brier=mean((forecast_prob_lower_quintile-observed_lower_quintile)^2),
                     lower_quintile_climatology_brier=mean((0.2-observed_lower_quintile)^2),
                     retained_original_wheat_weight=unique(retained_original_wheat_weight)),by=state_code]
suffix <- if(pilot_only) 'pilot_v2' else 'multiyear_v2'
fwrite(ensemble,file.path(tables,paste0('access_s2_regional_ensemble_',suffix,'.csv')))
fwrite(scores,file.path(tables,paste0('access_s2_regional_scores_',suffix,'.csv')))
fwrite(summary,file.path(tables,paste0('access_s2_regional_summary_',suffix,'.csv')))
cat('\nFIXED-MASK REGIONAL VERIFICATION COMPLETE\n')
print(summary)
cat('Masks fixed per state and used identically for forecasts, observations,\n')
cat('and pre-issue climatology. Retrospective hindcast, not operational skill.\n')
