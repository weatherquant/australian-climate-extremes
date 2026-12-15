# ============================================================
# 22_test_spatial_regime_robustness.R
# BoM ACCESS-S2 March raw hindcasts, Apr-Jun 1996-2018
# Spatial regime field test, serial-dependence sensitivity, year influence.
# No download, no regridding, no causal or operational skill claims.
# Inputs: scripts 18 and 20 outputs. Run from repository root.
# Packages: data.table, ggplot2, sf, rnaturalearth
# ============================================================
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(sf)})
if(!requireNamespace('rnaturalearth',quietly=TRUE)) stop('Install rnaturalearth')
project <- 'bom_seasonal_forecast_verification'
tab <- file.path('tables',project)
fig <- file.path('figures',project)
cache <- file.path(tab,'historical_verification_cache')
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
years <- 1996:2018
B <- 2000L
seed <- 22012026L
block_lengths <- c(2L,3L,4L)
set.seed(seed)

regime_file <- file.path(tab,'bom_access_s2_regime_annual_panel_v2.csv')
if(!file.exists(regime_file)) stop('Run validated replacement script 20 first')
reg <- fread(regime_file)
if(anyDuplicated(reg,by='year') || !setequal(reg$year,years)) stop('Incomplete regime panel')
setorder(reg,year)
fields <- c('enso_janfeb','iod_janfeb','sam_janfeb')
if(any(!vapply(fields,function(f) f %in% names(reg) && all(is.finite(reg[[f]])),logical(1))))
  stop('Missing or invalid observed Jan-Feb indices')
files <- file.path(cache,sprintf('crps_%04d_land80_valid99_v1.csv',years))
if(any(!file.exists(files))) stop('Missing script 18 annual score caches')
d <- rbindlist(lapply(files,fread))
needed <- c('year','cell_id','native_lon','native_lat','land_fraction',
            'crps_raw_mm','crps_climatology_mm')
if(length(setdiff(needed,names(d)))) stop('Unexpected annual score schema')
if(anyDuplicated(d,by=c('cell_id','year'))) stop('Duplicate cell-year')
setorder(d,cell_id,year)
meta <- unique(d[,.(cell_id,native_lon,native_lat,land_fraction)],by='cell_id')
setorder(meta,cell_id)
n <- length(years);ncells <- nrow(meta)
if(nrow(d)!=n*ncells || !identical(d$year,rep(years,ncells))) stop('Incomplete panel')
D <- t(matrix(d$crps_climatology_mm-d$crps_raw_mm,nrow=n,ncol=ncells))
raw <- t(matrix(d$crps_raw_mm,nrow=n,ncol=ncells))
clim <- t(matrix(d$crps_climatology_mm,nrow=n,ncol=ncells))
if(any(!is.finite(D))) stop('Nonfinite CRPS differences')

# Rank correlation for each grid cell, using full year field as one case.
spatial_rho <- function(x,Y) {
  xr <- rank(x,ties.method='average');xr <- xr-mean(xr)
  yr <- t(apply(Y,1,rank,ties.method='average'))
  yr <- yr-rowMeans(yr)
  denom <- sqrt(sum(xr^2)*rowSums(yr^2))
  out <- as.vector(yr%*%xr)/denom
  out[!is.finite(out)] <- 0
  out
}

# Null: circular shifts of the index by 1,...,22 years. Preserves
# within-series temporal ordering, marginal distribution, and full spatial
# dependence of forecast scores. Only 22 distinct nonzero shifts exist;
# therefore exact p resolution is coarse. This is a descriptive field test.
field_rows <- list();spatial_rows <- list()
for(field in fields) {
  x <- reg[[field]]
  obs <- spatial_rho(x,D)
  shifted <- sapply(1:(n-1L),function(k) spatial_rho(x[c((k+1L):n,1:k)],D))
  observed_stat <- mean(obs^2)
  null_stat <- colMeans(shifted^2)
  field_p <- (1+sum(null_stat>=observed_stat))/(1+length(null_stat))
  # max-absolute-rho controls multiplicity against this shift null, with
  # a minimum attainable p of 1/23. No local discoveries are asserted.
  null_max <- apply(abs(shifted),2,max)
  local_p <- vapply(abs(obs),function(v) (1+sum(null_max>=v))/(n),numeric(1))
  spatial_rows[[field]] <- data.table(cell_id=meta$cell_id,driver=field,
                                      spearman_rho=obs,max_field_shift_p=local_p)
  field_rows[[field]] <- data.table(driver=field,years=n,cells=ncells,
                                    observed_mean_rho_squared=observed_stat,
                                    null_mean_rho_squared=mean(null_stat),
                                    field_shift_p=field_p,nonzero_shifts=n-1L,
                                    minimum_attainable_p=1/n,
                                    cells_max_field_p_le_0_05=sum(local_p<=.05))
}
field <- rbindlist(field_rows)
spatial <- merge(rbindlist(spatial_rows),meta,by='cell_id')
fwrite(field,file.path(tab,'bom_access_s2_regime_field_shift_test_v1.csv'))
fwrite(spatial,file.path(tab,'bom_access_s2_regime_shift_adjusted_spatial_v1.csv'))

# Circular moving-block bootstrap for national CRPSS, preserving full
# spatial fields and contiguous years within each sampled block.
block_indices <- function(n,L) {
  starts <- sample.int(n,ceiling(n/L),replace=TRUE)
  unlist(lapply(starts,function(s) ((s-1L+0:(L-1L))%%n)+1L))[seq_len(n)]
}
block <- rbindlist(lapply(block_lengths,function(L) {
  vals <- replicate(B,{
    ii <- block_indices(n,L)
    1-mean(raw[,ii,drop=FALSE])/mean(clim[,ii,drop=FALSE])
  })
  data.table(block_length=L,replicates=B,
             observed_crpss=1-mean(raw)/mean(clim),
             lower_95=as.numeric(quantile(vals,.025,names=FALSE)),
             upper_95=as.numeric(quantile(vals,.975,names=FALSE)),
             fraction_positive=mean(vals>0))
}))
fwrite(block,file.path(tab,'bom_access_s2_national_moving_block_sensitivity_v1.csv'))

# Influence on spatial index association: leave out one year at a time.
influence <- rbindlist(lapply(fields,function(field) {
  x <- reg[[field]]
  full <- spatial_rho(x,D)
  rbindlist(lapply(seq_len(n),function(i) {
    keep <- setdiff(seq_len(n),i)
    reduced <- spatial_rho(x[keep],D[,keep,drop=FALSE])
    data.table(driver=field,excluded_year=years[i],
               median_rho=median(reduced),
               mean_absolute_change=mean(abs(reduced-full)),
               maximum_absolute_change=max(abs(reduced-full)))
  }))
}))
fwrite(influence,file.path(tab,'bom_access_s2_regime_leave_one_year_out_v1.csv'))

# Display actual CRPS underperformance alongside the association tests.
# Red means climatology had lower mean CRPS, NOT a significant result.
under <- copy(meta)
under[,mean_crps_improvement_mm:=rowMeans(D)]
under[,plot_lon:=ifelse(native_lon>180,native_lon-360,native_lon)]
aus <- rnaturalearth::ne_countries(scale=110,returnclass='sf')
aus <- st_transform(aus[aus$admin=='Australia',],4326)
lim <- max(1,as.numeric(quantile(abs(under$mean_crps_improvement_mm),.98)))
p <- ggplot(under,aes(plot_lon,native_lat,fill=mean_crps_improvement_mm))+
  geom_tile(width=.8333333,height=.5555556)+
  geom_sf(data=aus,inherit.aes=FALSE,fill=NA,colour='#182b3d',linewidth=.45)+
  scale_fill_gradient2(low='#b2182b',mid='white',high='#2166ac',midpoint=0,
                       limits=c(-lim,lim),oob=scales::squish,name='Climatology - raw CRPS (mm)')+
  coord_sf(xlim=c(112,154),ylim=c(-44.5,-10),expand=FALSE,datum=NA)+
  labs(title='Raw ACCESS-S2 underperformance must remain visible',
       subtitle='March to April-June, 1996-2018. Red favours climatology; uncertainty separately assessed.',
       x='Longitude',y='Latitude')+theme_minimal(base_size=11)
ggsave(file.path(fig,'bom_access_s2_regime_robustness_underperformance_v1.png'),
       p,width=10,height=7,dpi=300)

cat('\nSPATIAL REGIME ROBUSTNESS ANALYSIS COMPLETE\n')
cat('\nCircular-shift field tests (23 years, coarse p resolution):\n');print(field)
cat('\nNational moving-block bootstrap:\n');print(block)
cat('\nLargest leave-one-year-out association changes:\n')
print(influence[order(-mean_absolute_change)][1:min(6,.N)])
cat('\nCAUTIONS: Shift null assumes approximate stationarity; 23 years give only\n')
cat('22 nonzero shifts. Block bootstrap assumes weak dependence across blocks.\n')
cat('No significant climate-regime mechanism or operational skill inferred.\n')
cat('Alternative index definitions and higher-resolution coastline remain pending.\n')
