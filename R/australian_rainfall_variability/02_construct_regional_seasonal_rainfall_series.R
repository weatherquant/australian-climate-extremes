# ================================================================
# 02_construct_regional_seasonal_rainfall_series.R
# Australian rainfall variability: fixed regional monthly/seasonal series
# Read-only AGCD monthly 1981-2018, no new downloads.
# Regions: exploratory, fixed lon/lat boxes clipped to Australian land.
# Uses grid-cell centre inclusion and cos(latitude) area approximation.
# Outputs: fixed masks, monthly, annual and seasonal regional rainfall.
# Run from australian-climate-extremes repository root.
# Packages: data.table, ncdf4, sf, rnaturalearth
# ================================================================
required <- c('data.table','ncdf4','sf','rnaturalearth')
missing_packages <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing_packages)) stop('Install packages: ',paste(missing_packages,collapse=', '))
suppressPackageStartupMessages({library(data.table);library(ncdf4);library(sf)})

project <- 'australian_rainfall_variability'
input_dir <- file.path('data-raw','bom_seasonal_forecast_verification','agcd_monthly_1981_2018')
out_dir <- file.path('tables',project)
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
years <- 1981:2018
minimum_coverage <- 0.99
# These are deliberately fixed EXPLORATORY geographic boxes, not official
# climate districts. SE and East overlap; they are NOT independent samples.
regions <- data.table(
  region=c('Southwest_WA','Southeast_Australia','Eastern_Australia','Australia_land'),
  west=c(114,140,145,112), east=c(122,150,154,154),
  south=c(-36,-39,-38,-44.5), north=c(-29,-30,-20,-10))
fwrite(regions,file.path(out_dir,'02_region_definitions.csv'))

files <- file.path(input_dir,sprintf('agcd_r005_monthly_%04d.nc',years))
if(any(!file.exists(files))) stop('Missing AGCD years: ',paste(years[!file.exists(files)],collapse=', '))
ref <- nc_open(files[1])
if(!'precip' %in% names(ref$var)) stop('AGCD variable precip not found')
var <- ref$var$precip
if(!identical(as.integer(var$varsize),c(886L,691L,12L)) || var$units!='mm')
  stop('Unexpected AGCD dimensions or units')
# Coordinate order is taken from the actual variable, not assumed from names.
lon <- as.numeric(var$dim[[1]]$vals)
lat <- as.numeric(var$dim[[2]]$vals)
nc_close(ref)
if(length(lon)!=886L || length(lat)!=691L || any(!is.finite(lon)) ||
   any(!is.finite(lat)) || any(diff(lon)<=0) || any(diff(lat)<=0))
  stop('Unexpected AGCD coordinate arrays')

# Coastline geometry is used only to select fixed cell centres; coastal
# partial-cell fractions are not computed. This is a limitation for final work.
aus <- rnaturalearth::ne_countries(scale=50,returnclass='sf')
aus <- aus[aus$admin=='Australia',]
if(!nrow(aus)) stop('Australia geometry not found')
aus <- st_make_valid(st_transform(aus,4326))
# Bounding-box prefilter prevents constructing millions of unnecessary points.
mask_list <- vector('list',nrow(regions))
for(k in seq_len(nrow(regions))) {
  r <- regions[k]
  ix <- which(lon>=r$west & lon<=r$east)
  iy <- which(lat>=r$south & lat<=r$north)
  if(!length(ix) || !length(iy)) stop('Empty regional bounding box: ',r$region)
  grid <- CJ(lon_index=ix,lat_index=iy)
  grid[,`:=`(longitude=lon[lon_index],latitude=lat[lat_index])]
  pts <- st_as_sf(grid,coords=c('longitude','latitude'),crs=4326,remove=FALSE)
  inside <- lengths(st_intersects(pts,aus))>0L
  grid <- grid[inside]
  if(nrow(grid)<20L) stop('Too few Australian land cells in ',r$region)
  grid[,`:=`(region=r$region,
             flat_index=lon_index+(lat_index-1L)*length(lon),
             area_weight=cos(latitude*pi/180))]
  grid[,area_weight:=area_weight/sum(area_weight)]
  mask_list[[k]] <- grid
  message(r$region,': ',nrow(grid),' fixed land-cell centres')
}
mask <- rbindlist(mask_list)
setcolorder(mask,c('region','lon_index','lat_index','longitude','latitude','flat_index','area_weight'))
fwrite(mask,file.path(out_dir,'02_fixed_regional_grid_masks.csv'))

# Read exactly one month at a time. All regions use the same fixed cells and
# fixed weights across the entire record. No year-specific mask replacement.
monthly <- vector('list',length(years)*12L)
pos <- 0L
for(y in years) {
  nc <- nc_open(files[match(y,years)])
  if(!'precip' %in% names(nc$var) ||
     !identical(as.integer(nc$var$precip$varsize),c(886L,691L,12L))) {
    nc_close(nc);stop('Inconsistent AGCD file in ',y)
  }
  for(m in 1:12) {
    field <- as.vector(ncvar_get(nc,'precip',start=c(1L,1L,m),
                                 count=c(886L,691L,1L),collapse_degen=FALSE))
    z <- copy(mask[,.(region,flat_index,area_weight)])
    z[,rainfall_mm:=field[flat_index]]
    z[,valid:=is.finite(rainfall_mm)&rainfall_mm>=0&rainfall_mm<1e19]
    result <- z[,.(
      valid_area_fraction=sum(area_weight[valid]),
      n_cells=.N,n_valid_cells=sum(valid),
      rainfall_mm=if(sum(area_weight[valid])>=minimum_coverage)
        sum(area_weight[valid]*rainfall_mm[valid])/sum(area_weight[valid]) else NA_real_
    ),by=region]
    result[,`:=`(year=y,month=m)]
    pos <- pos+1L
    monthly[[pos]] <- result
  }
  nc_close(nc)
  if((y-1980L)%%5L==0L || y==2018L) message('Completed AGCD year ',y,' / 2018')
}
monthly <- rbindlist(monthly)
setorder(monthly,region,year,month)
fwrite(monthly,file.path(out_dir,'02_regional_monthly_rainfall_1981_2018.csv'))
if(anyNA(monthly$rainfall_mm)) {
  fwrite(monthly[is.na(rainfall_mm)],file.path(out_dir,'02_incomplete_months.csv'))
  stop('Regional monthly rainfall has insufficient fixed-mask coverage; see incomplete-months CSV')
}

# Annual calendar-year totals. DJF is labelled by its JANUARY year:
# DJF 1982 = Dec 1981 + Jan 1982 + Feb 1982.
annual <- monthly[,.(rainfall_mm=sum(rainfall_mm),
                     minimum_monthly_valid_area=min(valid_area_fraction)),by=.(region,year)]
fwrite(annual,file.path(out_dir,'02_regional_annual_rainfall_1981_2018.csv'))
season_map <- data.table(month=1:12,
                         season=c('DJF','DJF','MAM','MAM','MAM','JJA','JJA','JJA','SON','SON','SON','DJF'))
seasonal_input <- merge(monthly,season_map,by='month',sort=FALSE)
seasonal_input[,season_year:=year+as.integer(month==12L)]
seasonal <- seasonal_input[,.(n_months=.N,
                              rainfall_mm=sum(rainfall_mm),
                              minimum_monthly_valid_area=min(valid_area_fraction)),
                           by=.(region,season,season_year)]
seasonal <- seasonal[n_months==3L & season_year>=1981L & season_year<=2018L]
setorder(seasonal,region,season,season_year)
# 1981 DJF lacks December 1980; 2018 DJF includes December 2017.
expected <- CJ(region=regions$region,season=c('DJF','MAM','JJA','SON'))
counts <- seasonal[,.(n_years=.N,first_year=min(season_year),last_year=max(season_year),
                      missing_values=sum(!is.finite(rainfall_mm))),by=.(region,season)]
counts <- merge(expected,counts,by=c('region','season'),all.x=TRUE)
if(anyNA(counts$n_years) || any(counts$missing_values!=0L) ||
   any(counts[season=='DJF']$n_years!=37L) ||
   any(counts[season!='DJF']$n_years!=38L)) stop('Unexpected seasonal coverage')
fwrite(seasonal,file.path(out_dir,'02_regional_seasonal_rainfall_1981_2018.csv'))
fwrite(counts,file.path(out_dir,'02_regional_seasonal_coverage.csv'))

# Descriptive statistics only, no trend or change inference.
descriptive <- seasonal[,.(n_years=.N,mean_mm=mean(rainfall_mm),
                           sd_mm=sd(rainfall_mm),cv=sd(rainfall_mm)/mean(rainfall_mm),
                           min_mm=min(rainfall_mm),max_mm=max(rainfall_mm),
                           lag1_correlation=if(.N>=3L)cor(rainfall_mm[-.N],rainfall_mm[-1L]) else NA_real_),
                        by=.(region,season)]
fwrite(descriptive,file.path(out_dir,'02_regional_seasonal_descriptive.csv'))

cat('\nREGIONAL SEASONAL RAINFALL SERIES COMPLETE\n')
cat('Monthly regional records:',nrow(monthly),'\n')
cat('Annual regional records:',nrow(annual),'\n')
cat('Seasonal regional records:',nrow(seasonal),'\n')
print(counts)
cat('\nExploratory fixed bounding boxes clipped to Natural Earth 50m land.\n')
cat('Grid-cell centre and cos(latitude) weighting approximate land area.\n')
cat('Regional overlap means regional time series are not independent.\n')
cat('No Bayesian trend or variance inference has yet been performed.\n')
