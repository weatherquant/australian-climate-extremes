# ============================================================
# 15_verify_raw_access_s2_march2000_spatial_skill.R
# BoM ACCESS-S2 raw hindcast: March 2000 -> April-June 2000
# Single-case spatial CRPS diagnostic, NOT an estimate of skill.
# Reuses script 14 mapping and 1981-2000 AGCD monthly archive.
# Read-only inputs; one monthly grid / one forecast member at a time.
# Requires data.table, ncdf4, ggplot2
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(ncdf4); library(ggplot2)
})
root <- 'bom_seasonal_forecast_verification'
tab <- file.path('tables',root)
raw <- file.path('data-raw',root)
fig <- file.path('figures',root)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
threshold <- 0.80
min_observed_weight <- 0.99
baseline_years <- 1981:1999
verification_year <- 2000L
months <- 4:6

map_path <- file.path(tab,'bom_agcd_to_raw_access_s2_mapping_v1.csv')
coverage_path <- file.path(tab,'bom_raw_access_s2_land_coverage_v1.csv')
manifest_path <- file.path(tab,'bom_access_s2_raw_march2000_manifest_v1.csv')
for(p in c(map_path,coverage_path,manifest_path)) if(!file.exists(p)) stop('Missing: ',p)
map <- fread(map_path)
coverage <- fread(coverage_path)
manifest <- fread(manifest_path)
needed <- c('native_lon_index','native_lat_index','agcd_lon_index','agcd_lat_index','normalized_land_weight')
if(length(setdiff(needed,names(map)))) stop('Unexpected mapping schema')
if(!all(c('native_lon_index','native_lat_index','land_fraction','native_lon','native_lat') %in% names(coverage)))
  stop('Unexpected coverage schema')
coverage <- coverage[is.finite(land_fraction) & land_fraction>=threshold]
if(nrow(coverage)!=1438L) warning('Eligible cells differ from prior 1438: ',nrow(coverage))
setkey(coverage,native_lon_index,native_lat_index)
map <- merge(map,coverage[,.(native_lon_index,native_lat_index)],
             by=c('native_lon_index','native_lat_index'))
if(!nrow(map)) stop('No eligible mapping rows')
weights <- map[,.(weight_sum=sum(normalized_land_weight)),by=.(native_lon_index,native_lat_index)]
if(any(abs(weights$weight_sum-1)>1e-7)) stop('Mapping weights do not sum to 1')

# Fine grid is identical across AGCD annual files. Precompute linear indices.
map[,fine_id:=agcd_lon_index+(agcd_lat_index-1L)*886L]
setkey(map,native_lon_index,native_lat_index)

# Single month in memory. No 38-year raster cube.
aggregate_year <- function(y) {
  path <- file.path(raw,'agcd_monthly_1981_2018',sprintf('agcd_r005_monthly_%04d.nc',y))
  if(!file.exists(path)) stop('Missing AGCD year: ',path)
  nc <- nc_open(path)
  on.exit(try(nc_close(nc),silent=TRUE),add=TRUE)
  if(!'precip' %in% names(nc$var) ||
     !identical(as.integer(nc$var$precip$varsize),c(886L,691L,12L)))
    stop('Invalid AGCD file: ',path)
  sums <- rep(0,nrow(map)); complete <- rep(TRUE,nrow(map))
  for(m in months) {
    z <- as.vector(ncvar_get(nc,'precip',start=c(1L,1L,m),
                             count=c(886L,691L,1L),collapse_degen=FALSE))
    v <- z[map$fine_id]
    good <- is.finite(v)&v>=0&v<1e19
    dt <- map[,.(native_lon_index,native_lat_index,normalized_land_weight)]
    dt[,`:=`(weighted=ifelse(good,v*normalized_land_weight,0),
             valid_weight=ifelse(good,normalized_land_weight,0))]
    a <- dt[,.(total=sum(weighted),valid_weight=sum(valid_weight)),
            by=.(native_lon_index,native_lat_index)]
    a[,month:=m]
    if(m==months[1]) all_months <- list(a) else all_months[[length(all_months)+1L]] <- a
    rm(z,v,good,dt,a)
  }
  d <- rbindlist(all_months)
  d[,monthly_mm:=ifelse(valid_weight>=min_observed_weight,
                        total/valid_weight,NA_real_)]
  result <- d[,.(seasonal_mm=if(all(is.finite(monthly_mm)))sum(monthly_mm) else NA_real_,
                 minimum_valid_weight=min(valid_weight)),
              by=.(native_lon_index,native_lat_index)]
  result[,year:=y]
  result
}

message('Aggregating 1981-1999 pre-issue AGCD climatology and verifying year')
obs <- rbindlist(lapply(c(baseline_years,verification_year),function(y) {
  message('AGCD year ',y)
  aggregate_year(y)
}))
if(anyNA(obs$seasonal_mm)) stop('Incomplete AGCD observation coverage in selected cells')

# 27 member seasonal totals, read only native-grid cells selected for verification.
manifest[,initialisation_date:=as.Date(initialisation_date)]
setorder(manifest,initialisation_date,member_filename)
if(nrow(manifest)!=27L || anyDuplicated(manifest,by=c('initialisation_date','member_filename')))
  stop('Expected 27 unique ensemble members')
member_values <- vector('list',27L)
for(k in seq_len(27L)) {
  key <- sprintf('%s_%s',format(manifest$initialisation_date[k],'%Y%m%d'),manifest$member_filename[k])
  path <- file.path(raw,'access_s2_raw_march2000_pilot',paste0('raw_pr_native_',key,'_aprjun.nc'))
  if(!file.exists(path)) stop('Missing forecast member: ',path)
  nc <- nc_open(path)
  member_values[[k]] <- tryCatch({
    if(!'rainfall_mm' %in% names(nc$var)) stop('Missing rainfall_mm')
    if(!identical(as.integer(nc$var$rainfall_mm$varsize),c(432L,324L,3L)))
      stop('Unexpected native forecast dimensions')
    # Read three global native grids, about 1.7 MB; discard immediately.
    z <- ncvar_get(nc,'rainfall_mm',start=c(1L,1L,1L),
                   count=c(432L,324L,3L),collapse_degen=FALSE)
    ids <- coverage$native_lon_index+(coverage$native_lat_index-1L)*432L
    a <- as.vector(z[,,1])[ids]
    b <- as.vector(z[,,2])[ids]
    c <- as.vector(z[,,3])[ids]
    if(any(!is.finite(a)|!is.finite(b)|!is.finite(c))) stop('Missing member values')
    data.table(native_lon_index=coverage$native_lon_index,
               native_lat_index=coverage$native_lat_index,member_key=key,
               forecast_mm=a+b+c)
  },finally=nc_close(nc))
  message('Validated forecast member ',k,'/27')
}
forecast <- rbindlist(member_values)

# Proper empirical CRPS for equally weighted samples.
# CRPS(F,y) = mean |X-y| - 0.5 mean |X-X'|.
crps_sample <- function(x,y) {
  x <- as.numeric(x)
  if(!is.finite(y) || length(x)<2L || any(!is.finite(x))) return(NA_real_)
  mean(abs(x-y)) - sum(abs(outer(x,x,'-')))/(2*length(x)^2)
}

obs_verify <- obs[year==verification_year,.(native_lon_index,native_lat_index,observed_mm=seasonal_mm)]
clim <- obs[year %in% baseline_years]
if(any(clim[, .N,by=.(native_lon_index,native_lat_index)]$N!=length(baseline_years)))
  stop('Climatology must have 19 pre-issue years per cell')
fc <- forecast[,.(forecast_samples=list(forecast_mm),n_members=.N),
               by=.(native_lon_index,native_lat_index)]
ref <- clim[,.(reference_samples=list(seasonal_mm),n_climatology=.N),
            by=.(native_lon_index,native_lat_index)]
sc <- Reduce(function(a,b)merge(a,b,by=c('native_lon_index','native_lat_index')),
             list(coverage,obs_verify,fc,ref))
if(nrow(sc)!=nrow(coverage) || any(sc$n_members!=27L) || any(sc$n_climatology!=19L))
  stop('Incomplete scoring panel')
sc[,`:=`(crps_raw=mapply(crps_sample,forecast_samples,observed_mm),
         crps_climatology=mapply(crps_sample,reference_samples,observed_mm))]
sc[,crps_difference_mm:=crps_climatology-crps_raw]
sc[,single_case_skill_ratio:=ifelse(crps_climatology>0,
                                    1-crps_raw/crps_climatology,NA_real_)]
sc[,`:=`(forecast_mean_mm=vapply(forecast_samples,mean,numeric(1)),
         climatology_mean_mm=vapply(reference_samples,mean,numeric(1)))]
sc[,c('forecast_samples','reference_samples'):=NULL]
if(any(!is.finite(sc$crps_raw)|!is.finite(sc$crps_climatology)))
  stop('Nonfinite CRPS')

fwrite(sc,file.path(tab,'bom_access_s2_raw_march2000_spatial_crps_pilot_v1.csv'))
summary <- sc[,.(n_cells=.N,mean_raw_crps_mm=mean(crps_raw),
                 mean_climatology_crps_mm=mean(crps_climatology),
                 ratio_of_mean_scores=1-mean(crps_raw)/mean(crps_climatology),
                 cells_favour_raw=sum(crps_difference_mm>0),
                 cells_favour_climatology=sum(crps_difference_mm<0))]
fwrite(summary,file.path(tab,'bom_access_s2_raw_march2000_spatial_crps_summary_v1.csv'))

p <- ggplot(sc,aes(native_lon,native_lat,colour=crps_difference_mm))+
  geom_point(size=0.7)+coord_equal()+
  scale_colour_gradient2(low='#b2182b',mid='white',high='#2166ac',midpoint=0)+
  labs(title='March 2000 ACCESS-S2 raw hindcast: April-June CRPS difference',
       subtitle='One verifying year only; positive favours raw ACCESS-S2',
       x='Longitude',y='Latitude',colour='Climatology - raw (mm)')+
  theme_minimal(base_size=11)
ggsave(file.path(fig,'bom_access_s2_raw_march2000_single_case_crps_difference.png'),
       p,width=9,height=6,dpi=200)
cat('\nSINGLE-CASE SPATIAL SCORING PILOT COMPLETE\n')
print(summary)
cat('WARNING: One year cannot establish forecast skill or statistical significance.\n')
cat('Reference uses 1981-1999 AGCD seasonal totals only.\n')
cat('No operational forecasts or calibrated hindcasts evaluated.\n')
