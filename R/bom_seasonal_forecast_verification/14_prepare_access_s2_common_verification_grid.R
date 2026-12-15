# ============================================================
# 14_prepare_access_s2_common_verification_grid.R
# BoM seasonal forecast verification: native-grid, land-weighted AGCD mapping
# Build reusable fine-to-coarse sparse overlap weights and Apr-Jun 2000
# AGCD pilot aggregates. No forecast regridding or new remote downloads.
# Run from australian-climate-extremes repository root.
# Packages: data.table, ncdf4, sf, terra, digest
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(ncdf4); library(sf); library(terra); library(digest)
  if(!requireNamespace('rnaturalearth',quietly=TRUE)) stop('Install rnaturalearth')
})

project <- 'bom_seasonal_forecast_verification'
tables <- file.path('tables',project)
meta <- file.path('metadata',project)
raw <- file.path('data-raw',project)
for(d in c(tables,meta)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
forecast_dir <- file.path(raw,'access_s2_raw_march2000_pilot')
obs_file <- file.path(raw,'agcd_monthly_1981_2018','agcd_r005_monthly_2000.nc')
forecast_file <- file.path(forecast_dir,'raw_pr_native_20000221_e01_aprjun.nc')
if(!file.exists(forecast_file) || !file.exists(obs_file))
  stop('Missing script 11 or 12 pilot NetCDF output')

# Natural Earth 110m is an exploratory land polygon, not a high-resolution
# coastline. Replace the polygon before final coastal verification.
land_polygon_file <- NULL
land_mask_method <- if(is.null(land_polygon_file)) 'Natural Earth 110m exploratory' else land_polygon_file
min_land_fraction <- c(0.5,0.8,0.95)
# Include all native coarse cells whose rectangles overlap the AGCD domain.
# Mapping weights are computed from geometric rectangle intersections,
# multiplied by a fine-cell land mask. Not nearest-neighbour matching.

edges <- function(x) {
  mid <- (head(x,-1L)+tail(x,-1L))/2
  c(x[1]-(mid[1]-x[1]),mid,x[length(x)]+(x[length(x)]-tail(mid,1)))
}

f <- nc_open(forecast_file)
clon <- as.numeric(f$dim$lon$vals)
clat <- as.numeric(f$dim$lat$vals)
nc_close(f)
o <- nc_open(obs_file)
flon <- as.numeric(o$dim$lon$vals)
flat <- as.numeric(o$dim$lat$vals)
if(!identical(vapply(o$var$precip$dim,function(d)d$name,character(1)),
              c('lon','lat','time')) || o$var$precip$varsize[3]!=12L) {
  nc_close(o);stop('Unexpected AGCD observation schema')
}
if(length(flon)!=886L || length(flat)!=691L) {nc_close(o);stop('Unexpected AGCD grid')}

# Rasterize the coarse exploratory Australian land polygon at the fine
# observational grid. The binary mask is deliberately labelled approximate.
if(is.null(land_polygon_file)) {
  land_sf <- rnaturalearth::ne_countries(scale=110,returnclass='sf')
  land_sf <- land_sf[land_sf$admin=='Australia',]
  if(nrow(land_sf)!=1L) {nc_close(o);stop('Australia polygon unavailable')}
} else {
  land_sf <- st_read(land_polygon_file,quiet=TRUE)
}
if(is.na(st_crs(land_sf))) {nc_close(o);stop('Land polygon has no CRS')}
land_sf <- st_transform(st_make_valid(land_sf),4326)
# Terra uses descending latitude row order; retrieve by coordinate rather
# than assuming array row order.
rx <- median(diff(flon)); ry <- median(diff(flat))
r <- rast(ncols=length(flon),nrows=length(flat),
          xmin=min(flon)-rx/2,xmax=max(flon)+rx/2,
          ymin=min(flat)-ry/2,ymax=max(flat)+ry/2,crs='EPSG:4326')
land_sf$mask_value <- 1L
mask_r <- terra::rasterize(terra::vect(land_sf),r,field='mask_value',background=0,
                           touches=FALSE)
# Return a matrix in NetCDF lon,lat order by evaluating all cell centres.
coords <- expand.grid(lon=flon,lat=flat)
land_values <- terra::extract(
  mask_r,
  as.matrix(coords[, c("lon", "lat")])
)

land_flag <- as.logical(
  land_values[[ncol(land_values)]] > 0
)

land_flag[is.na(land_flag)] <- FALSE

fe_lon <- edges(flon);fe_lat <- edges(flat)
ce_lon <- edges(clon);ce_lat <- edges(clat)
# Coarse longitude is 0-360; AGCD is within 112-156, so no wrap here.
ix <- which(ce_lon[-1]>min(fe_lon) & ce_lon[-length(ce_lon)]<max(fe_lon))
iy <- which(ce_lat[-1]>min(fe_lat) & ce_lat[-length(ce_lat)]<max(fe_lat))
if(!length(ix) || !length(iy)) {nc_close(o);stop('No spatial overlap')}

mapping_file <- file.path(tables,'bom_agcd_to_raw_access_s2_mapping_v1.csv')
if(file.exists(mapping_file)) {nc_close(o);stop('Mapping already exists; do not overwrite: ',mapping_file)}
# Area proportional to longitude width in radians times sin(latitude)
# difference. Earth-radius factor cancels in normalized means/fractions.
area <- function(lon_lo,lon_hi,lat_lo,lat_hi) {
  pmax(0,(lon_hi-lon_lo)*pi/180) *
    pmax(0,sin(lat_hi*pi/180)-sin(lat_lo*pi/180))
}

# Generate sparse weights by coarse cell. Each source cell contributes to
# overlapping native rectangles, weighted by spherical overlap area.
# This is a bounded one-cell-at-a-time calculation and CSV append.
first <- TRUE
coverage <- list(); cidx <- 0L
for(j in iy) {
  for(i in ix) {
    lo_x <- ce_lon[i];hi_x <- ce_lon[i+1]
    lo_y <- ce_lat[j];hi_y <- ce_lat[j+1]
    fx <- which(fe_lon[-1]>lo_x & fe_lon[-length(fe_lon)]<hi_x)
    fy <- which(fe_lat[-1]>lo_y & fe_lat[-length(fe_lat)]<hi_y)
    if(!length(fx) || !length(fy)) next
    xlo <- pmax(fe_lon[fx],lo_x);xhi <- pmin(fe_lon[fx+1],hi_x)
    ylo <- pmax(fe_lat[fy],lo_y);yhi <- pmin(fe_lat[fy+1],hi_y)
    xx <- rep(fx,times=length(fy));yy <- rep(fy,each=length(fx))
    overlap <- area(rep(xlo,times=length(fy)),rep(xhi,times=length(fy)),
                    rep(ylo,each=length(fx)),rep(yhi,each=length(fx)))
    fine_id <- xx+(yy-1L)*length(flon)
    eligible <- land_flag[fine_id] & overlap>0
    land_area <- sum(overlap[eligible])
    cell_area <- area(lo_x,hi_x,lo_y,hi_y)
    frac <- if(cell_area>0)land_area/cell_area else NA_real_
    cidx <- cidx+1L
    coverage[[cidx]] <- data.table(native_lon_index=i,native_lat_index=j,
                                   native_lon=clon[i],native_lat=clat[j],
                                   coarse_cell_area=cell_area,land_overlap_area=land_area,
                                   land_fraction=frac,n_land_source_cells=sum(eligible))
    if(land_area<=0) next
    chunk <- data.table(native_lon_index=i,native_lat_index=j,
                        agcd_lon_index=xx[eligible],agcd_lat_index=yy[eligible],
                        overlap_area=overlap[eligible],
                        normalized_land_weight=overlap[eligible]/land_area)
    fwrite(chunk,mapping_file,append=!first,col.names=first)
    first <- FALSE
  }
  message('Mapped native latitude index ',j,' / ',max(iy))
}
if(first) {nc_close(o);stop('No Australian land intersections generated')}
coverage <- rbindlist(coverage)
coverage[,`:=`(eligible_50=land_fraction>=0.5,
               eligible_80=land_fraction>=0.8,
               eligible_95=land_fraction>=0.95)]
fwrite(coverage,file.path(tables,'bom_raw_access_s2_land_coverage_v1.csv'))

# Three-month pilot aggregation, one AGCD month in RAM (~2.5 MB), with
# mapping read by native-latitude blocks. Never hold a national time cube.
# Each mapping chunk is read once for each month; max rows limited by file.
map <- fread(mapping_file)
if(any(map$normalized_land_weight<0) || any(!is.finite(map$normalized_land_weight))) {
  nc_close(o);stop('Invalid mapping weights')
}
weight_check <- map[,.(weight_sum=sum(normalized_land_weight)),
                    by=.(native_lon_index,native_lat_index)]
if(any(abs(weight_check$weight_sum-1)>1e-8)) {
  nc_close(o);stop('Mapping weights do not sum to one')
}

result <- list()
for(m in 4:6) {
  z <- ncvar_get(o,'precip',start=c(1L,1L,m),
                 count=c(length(flon),length(flat),1L),collapse_degen=FALSE)
  z <- as.vector(z)
  good <- is.finite(z)&z>=0&z<1e19
  source_id <- map$agcd_lon_index+(map$agcd_lat_index-1L)*length(flon)
  values <- z[source_id]
  valid <- good[source_id]
  work <- map[,.(native_lon_index,native_lat_index,normalized_land_weight)]
  work[,`:=`(weighted_rain=ifelse(valid,values*normalized_land_weight,0),
             valid_weight=ifelse(valid,normalized_land_weight,0))]
  agg <- work[,.(rainfall_numerator=sum(weighted_rain),
                 observed_weight=sum(valid_weight)),
              by=.(native_lon_index,native_lat_index)]
  agg[,`:=`(month=m,rainfall_mm=ifelse(observed_weight>0,
                                       rainfall_numerator/observed_weight,NA_real_))]
  result[[length(result)+1L]] <- agg[,.(native_lon_index,native_lat_index,
                                        month,rainfall_mm,observed_weight)]
  rm(z,good,values,valid,work,agg);gc(verbose=FALSE)
}
nc_close(o)
observed <- rbindlist(result)
observed <- merge(observed,coverage[,.(native_lon_index,native_lat_index,
                                       native_lon,native_lat,land_fraction)],
                  by=c('native_lon_index','native_lat_index'),all.x=TRUE)
observed[,eligible_80:=land_fraction>=0.8 & observed_weight>=0.99]
fwrite(observed,file.path(tables,'bom_agcd_aprjun2000_on_raw_access_s2_grid_v1.csv'))

summary <- coverage[,.(n_cells=.N,eligible_50=sum(eligible_50),
                       eligible_80=sum(eligible_80),eligible_95=sum(eligible_95),
                       cells_with_land=sum(land_fraction>0))]
fwrite(summary,file.path(tables,'bom_raw_access_s2_mapping_summary_v1.csv'))
provenance <- data.table(
  source_agcd=obs_file,source_forecast_grid=forecast_file,
  land_mask_source=land_mask_method,
  mapping_file=mapping_file,
  mapping_sha256=digest(file=mapping_file,algo='sha256',serialize=FALSE),
  mapping_rows=nrow(map),coordinate_method='spherical rectangular overlap',
  run_date=as.character(Sys.Date()))
fwrite(provenance,file.path(meta,'bom_raw_access_s2_common_grid_provenance_v1.csv'))
cat('\nCOMMON GRID PREPARATION COMPLETE\n')
print(summary)
cat('Mapping rows:',nrow(map),'\n')
cat('WARNING: Land mask is exploratory; coastal thresholds require sensitivity.\n')
cat('No forecast interpolation or forecast skill calculation performed.\n')
