# ============================================================
# 10_diagnose_agcd_monthly_spatial_differences.R
# BoM seasonal forecast verification: January 2000 spatial diagnostic
# Bounded RAM, tiled OPeNDAP reads, explicit Australian land polygon.
# Outputs: difference NetCDF, land-masked statistics, diagnostic maps.
# Run from australian-climate-extremes repository root.
# Packages: data.table, ncdf4, sf, ggplot2, digest, rnaturalearth
# No full-grid arrays in R; no new daily extraction.
# ============================================================

required <- c('data.table','ncdf4','sf','ggplot2','digest','rnaturalearth')
missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop('Install packages: ',paste(missing,collapse=', '))
suppressPackageStartupMessages({
  library(data.table); library(ncdf4); library(sf); library(ggplot2); library(digest)
})

project <- 'bom_seasonal_forecast_verification'
out_dir <- file.path('tables',project)
fig_dir <- file.path('figures',project)
meta_dir <- file.path('metadata',project)
raw_dir <- file.path('data-raw',project,'agcd_monthly_pilot')
for(d in c(out_dir,fig_dir,meta_dir)) dir.create(d,recursive=TRUE,showWarnings=FALSE)

pilot_file <- file.path(raw_dir,'agcd_r005_monthly_200001_pilot.nc')
monthly_url <- paste0('https://thredds.nci.org.au/thredds/dodsC/',
                      'zv2/agcd/v1/precip/total/r005/01month/',
                      'agcd_v1_precip_total_r005_monthly_2000.nc')
if(!file.exists(pilot_file)) stop('Run script 07 first: ',pilot_file)

# Optional authoritative polygon file, if already held locally. Leave NULL
# for the bundled Natural Earth 1:110m Australia outline. The latter is a
# COARSE EXPLORATORY mask, not suitable for final coastal verification.
land_polygon_file <- NULL
land_mask_label <- if(is.null(land_polygon_file)) 'Natural Earth 110m (exploratory)' else land_polygon_file

tile_lon <- 64L
tile_lat <- 64L
coordinate_tolerance <- 1e-4
abs_tolerance_mm <- 0.01
rel_tolerance <- 0.001
max_sample_points <- 12000L
sample_stride <- 7L  # deterministic spatial thinning for maps and quantiles
max_top_discrepancies <- 50L

output_nc <- file.path(raw_dir,'agcd_monthly_minus_daily_200001_diagnostic.nc')
part_nc <- paste0(output_nc,'.part.nc')
if(file.exists(output_nc) || file.exists(part_nc))
  stop('Diagnostic output already exists. Review it before rerunning: ',output_nc)

# Obtain a documented land polygon. Do not classify land by rainfall > 0.
if(is.null(land_polygon_file)) {
  countries <- rnaturalearth::ne_countries(scale=110,returnclass='sf')
  australia <- countries[countries$admin=='Australia',]
  if(nrow(australia)!=1L) stop('Cannot identify Australia in Natural Earth')
  land <- st_geometry(australia)
} else {
  if(!file.exists(land_polygon_file)) stop('Land polygon file not found')
  polygons <- st_read(land_polygon_file,quiet=TRUE)
  if(is.na(st_crs(polygons))) stop('Land polygon has no CRS')
  land <- st_geometry(st_transform(polygons,4326))
}
land <- st_make_valid(land)
land <- st_union(land)
st_crs(land) <- 4326

# Use local functions to ensure each NetCDF connection is closed once.
run_diagnostic <- function() {
  t0 <- Sys.time()
  daily <- nc_open(pilot_file)
  on.exit(try(nc_close(daily),silent=TRUE),add=TRUE)
  monthly <- nc_open(monthly_url)
  on.exit(try(nc_close(monthly),silent=TRUE),add=TRUE)
  if(!all(c('lon','lat','time') %in% names(daily$dim)) ||
     !all(c('lon','lat','time') %in% names(monthly$dim))) stop('Missing coordinates')
  if(!'precip_total' %in% names(daily$var) ||
     !'precip' %in% names(monthly$var)) stop('Missing precipitation variable')
  for(spec in list(list(nc=daily,var='precip_total'),list(nc=monthly,var='precip'))) {
    dims <- vapply(spec$nc$var[[spec$var]]$dim,function(d)d$name,character(1))
    if(!identical(dims,c('lon','lat','time'))) stop('Unexpected variable dimension order')
    if(spec$nc$var[[spec$var]]$units!='mm') stop('Unexpected units')
  }
  lon <- as.numeric(daily$dim$lon$vals)
  lat <- as.numeric(daily$dim$lat$vals)
  if(length(lon)!=length(monthly$dim$lon$vals) ||
     length(lat)!=length(monthly$dim$lat$vals) ||
     max(abs(lon-monthly$dim$lon$vals))>coordinate_tolerance ||
     max(abs(lat-monthly$dim$lat$vals))>coordinate_tolerance)
    stop('Coordinate arrays differ')
  if(daily$dim$time$len!=1L) stop('Expected one month in daily pilot')
  tu <- monthly$dim$time$units
  origin <- sub('^days since ([0-9]{4}-[0-9]{2}-[0-9]{2}).*$','\\1',tu)
  if(!grepl('^days since ',tu) || is.na(as.Date(origin))) stop('Unsupported monthly time units')
  dates <- as.Date(origin)+floor(as.numeric(monthly$dim$time$vals))
  months <- as.Date(format(dates,'%Y-%m-01'))
  if(anyDuplicated(months)) stop('Duplicate monthly coordinates')
  ti <- match(as.Date('2000-01-01'),months)
  if(is.na(ti)) stop('January 2000 not found')
  # Verify monthly bounds, not just midpoint.
  if(!'time_bnds' %in% names(monthly$var)) stop('Monthly time bounds absent')
  bounds <- as.numeric(ncvar_get(monthly,'time_bnds',start=c(1L,ti),count=c(2L,1L)))
  if(!identical(as.character(as.Date(origin)+floor(bounds)),
                c('2000-01-01','2000-01-31')))
    stop('Monthly time bounds do not identify January 2000')
  
  xdim <- ncdim_def('lon','degrees_east',lon)
  ydim <- ncdim_def('lat','degrees_north',lat)
  tdim <- ncdim_def('time','days since 2000-01-01',0)
  dv <- ncvar_def('monthly_minus_daily','mm',list(xdim,ydim,tdim),
                  missval=1e20,prec='float',compression=2)
  mv <- ncvar_def('land_mask','1',list(xdim,ydim),
                  missval=-127L,prec='byte',compression=2)
  out <- nc_create(part_nc,list(dv,mv),force_v4=TRUE)
  output_open <- TRUE
  on.exit({if(output_open) try(nc_close(out),silent=TRUE)},add=TRUE)
  ncatt_put(out,0,'source_daily',pilot_file)
  ncatt_put(out,0,'source_monthly',monthly_url)
  ncatt_put(out,0,'land_mask_source',land_mask_label)
  ncatt_put(out,0,'interpretation','Exploratory difference only; do not infer observational accuracy')
  
  # Online exact counts and moments; a deterministic thinned sample for
  # distribution plots. No full-grid raster is retained in R memory.
  init <- function() list(n=0,n_both_valid=0,n_both_missing=0,
                          n_daily_only=0,n_monthly_only=0,n_pass=0,sum_abs=0,sum_sq=0,
                          max_abs=0,sum_diff=0)
  stats <- list(land=init(),nonland=init())
  samples <- list(); sample_n <- 0L
  worst <- data.table(longitude=numeric(),latitude=numeric(),
                      daily_mm=numeric(),monthly_mm=numeric(),difference_mm=numeric(),
                      absolute_difference_mm=numeric())
  tiles <- 0L
  nx <- length(lon);ny <- length(lat)
  for(j0 in seq.int(1L,ny,by=tile_lat)) {
    nj <- min(tile_lat,ny-j0+1L)
    for(i0 in seq.int(1L,nx,by=tile_lon)) {
      ni <- min(tile_lon,nx-i0+1L)
      a <- array(ncvar_get(daily,'precip_total',start=c(i0,j0,1L),
                           count=c(ni,nj,1L),collapse_degen=FALSE),c(ni,nj))
      b <- array(ncvar_get(monthly,'precip',start=c(i0,j0,ti),
                           count=c(ni,nj,1L),collapse_degen=FALSE),c(ni,nj))
      xx <- rep(lon[i0:(i0+ni-1L)],times=nj)
      yy <- rep(lat[j0:(j0+nj-1L)],each=ni)
      points <- st_as_sf(data.frame(x=xx,y=yy),coords=c('x','y'),crs=4326)
      on_land <- lengths(st_intersects(points,land))>0L
      mask <- matrix(as.integer(on_land),nrow=ni,ncol=nj)
      ncvar_put(out,'land_mask',mask,start=c(i0,j0),count=c(ni,nj))
      good_a <- is.finite(a)&a>=0&a<1e19
      good_b <- is.finite(b)&b>=0&b<1e19
      both <- good_a&good_b
      diff <- b-a
      diff[!both] <- NA_real_
      ncvar_put(out,'monthly_minus_daily',array(diff,c(ni,nj,1L)),
                start=c(i0,j0,1L),count=c(ni,nj,1L))
      for(group in c('land','nonland')) {
        sel <- if(group=='land') on_land else !on_land
        st <- stats[[group]]
        va <- as.vector(good_a)[sel];vb <- as.vector(good_b)[sel]
        dd <- as.vector(diff)[sel]
        st$n <- st$n+length(va)
        st$n_both_valid <- st$n_both_valid+sum(va&vb)
        st$n_both_missing <- st$n_both_missing+sum(!va&!vb)
        st$n_daily_only <- st$n_daily_only+sum(va&!vb)
        st$n_monthly_only <- st$n_monthly_only+sum(!va&vb)
        v <- which(va&vb)
        if(length(v)) {
          av <- as.vector(a)[sel][v]; bv <- as.vector(b)[sel][v]
          absd <- abs(dd[v]);rel <- absd/pmax(abs(av),1)
          st$n_pass <- st$n_pass+sum(absd<=abs_tolerance_mm|rel<=rel_tolerance)
          st$sum_abs <- st$sum_abs+sum(absd)
          st$sum_sq <- st$sum_sq+sum(dd[v]^2)
          st$sum_diff <- st$sum_diff+sum(dd[v])
          st$max_abs <- max(st$max_abs,max(absd))
        }
        stats[[group]] <- st
      }
      # Keep largest discrepancies on LAND only.
      idx <- which(on_land & as.vector(both))
      if(length(idx)) {
        candidate <- data.table(longitude=xx[idx],latitude=yy[idx],
                                daily_mm=as.vector(a)[idx],monthly_mm=as.vector(b)[idx],
                                difference_mm=as.vector(diff)[idx])
        candidate[,absolute_difference_mm:=abs(difference_mm)]
        worst <- rbindlist(list(worst,candidate),fill=TRUE)
        setorder(worst,-absolute_difference_mm)
        worst <- head(worst,max_top_discrepancies)
      }
      # Deterministic spatial thinning across the country, capped.
      ii <- rep(i0:(i0+ni-1L),times=nj)
      jj <- rep(j0:(j0+nj-1L),each=ni)
      pick <- which(on_land & as.vector(both) &
                      ii%%sample_stride==0L & jj%%sample_stride==0L)
      if(length(pick) && sample_n<max_sample_points) {
        pick <- head(pick,max_sample_points-sample_n)
        samples[[length(samples)+1L]] <- data.table(
          longitude=xx[pick],latitude=yy[pick],
          daily_mm=as.vector(a)[pick],monthly_mm=as.vector(b)[pick],
          difference_mm=as.vector(diff)[pick])
        sample_n <- sample_n+length(pick)
      }
      rm(a,b,diff,points,mask,good_a,good_b,both)
      tiles <- tiles+1L
      if(tiles%%20L==0L) message('Completed tiles: ',tiles)
    }
  }
  nc_sync(out)
  nc_close(out);output_open <- FALSE
  if(!file.rename(part_nc,output_nc)) stop('Cannot promote diagnostic NetCDF')
  summary <- rbindlist(lapply(names(stats),function(group) {
    z <- stats[[group]]
    data.table(region=group,total_cells=z$n,both_valid=z$n_both_valid,
               both_missing=z$n_both_missing,daily_only=z$n_daily_only,
               monthly_only=z$n_monthly_only,
               mean_abs_difference_mm=if(z$n_both_valid)z$sum_abs/z$n_both_valid else NA_real_,
               rmse_mm=if(z$n_both_valid)sqrt(z$sum_sq/z$n_both_valid) else NA_real_,
               mean_signed_difference_mm=if(z$n_both_valid)z$sum_diff/z$n_both_valid else NA_real_,
               maximum_abs_difference_mm=z$max_abs,
               fraction_within_tolerance=if(z$n_both_valid)z$n_pass/z$n_both_valid else NA_real_)
  }))
  list(summary=summary,samples=if(length(samples))rbindlist(samples) else data.table(),
       worst=worst,tiles=tiles,elapsed=as.numeric(difftime(Sys.time(),t0,units='secs')))
}

result <- run_diagnostic()
summary_path <- file.path(out_dir,'bom_agcd_spatial_difference_summary_v1.csv')
sample_path <- file.path(out_dir,'bom_agcd_spatial_difference_land_sample_v1.csv')
worst_path <- file.path(out_dir,'bom_agcd_spatial_difference_largest_v1.csv')
fwrite(result$summary,summary_path)
if(nrow(result$samples)) fwrite(result$samples,sample_path)
if(nrow(result$worst)) fwrite(result$worst,worst_path)

if(nrow(result$samples)) {
  s <- result$samples
  s[,relative_abs_difference:=abs(difference_mm)/pmax(abs(daily_mm),1)]
  # A spatially thinned exploratory map, not a full-resolution raster map.
  p <- ggplot(s,aes(longitude,latitude,colour=difference_mm))+
    geom_point(size=0.45)+coord_equal()+
    scale_colour_gradient2(low='#b2182b',mid='white',high='#2166ac',midpoint=0)+
    labs(title='AGCD January 2000: monthly minus summed daily rainfall',
         subtitle=paste('Land sample; mask:',land_mask_label),
         x='Longitude',y='Latitude',colour='Difference (mm)')+
    theme_minimal(base_size=11)
  ggsave(file.path(fig_dir,'bom_agcd_jan2000_difference_land_sample_v1.png'),
         p,width=9,height=6,dpi=200)
  q <- ggplot(s,aes(difference_mm))+geom_histogram(bins=80)+
    labs(title='AGCD monthly-minus-daily differences (land sample)',
         x='Difference (mm)',y='Sampled cells')+theme_minimal(base_size=11)
  ggsave(file.path(fig_dir,'bom_agcd_jan2000_difference_histogram_v1.png'),
         q,width=8,height=5,dpi=200)
  quant <- data.table(metric=c('abs_diff_median_mm','abs_diff_p90_mm',
                               'abs_diff_p99_mm','relative_abs_diff_p90'),
                      estimate=c(median(abs(s$difference_mm)),
                                 unname(quantile(abs(s$difference_mm),.9)),
                                 unname(quantile(abs(s$difference_mm),.99)),
                                 unname(quantile(s$relative_abs_difference,.9))))
  fwrite(quant,file.path(out_dir,'bom_agcd_spatial_difference_sample_quantiles_v1.csv'))
}
provenance <- data.table(month='2000-01',land_mask_source=land_mask_label,
                         source_daily=pilot_file,source_monthly=monthly_url,
                         diagnostic_nc=output_nc,
                         diagnostic_sha256=digest(file=output_nc,algo='sha256',serialize=FALSE),
                         tile_lon=tile_lon,tile_lat=tile_lat,tiles=result$tiles,
                         elapsed_seconds=result$elapsed,run_date=as.character(Sys.Date()))
fwrite(provenance,file.path(meta_dir,'bom_agcd_spatial_difference_provenance_v1.csv'))
cat('\nAGCD SPATIAL DIFFERENCE DIAGNOSTIC COMPLETE\n')
print(result$summary)
cat('Largest land discrepancies:\n')
print(head(result$worst,10L))
cat('Elapsed seconds:',round(result$elapsed,1),'\n')
cat('CAUTION: Natural Earth 110m is a coarse exploratory land mask;\n')
cat('replace with authoritative high-resolution land mask for final verification.\n')
cat('Differences do not by themselves establish which product is more accurate.\n')
