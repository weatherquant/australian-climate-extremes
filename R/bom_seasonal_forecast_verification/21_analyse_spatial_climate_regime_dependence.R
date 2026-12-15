# ============================================================
# 21_analyse_spatial_climate_regime_dependence.R
# Spatial associations between observed ENSO/IOD/AAO and RAW ACCESS-S2
# March -> April-June CRPS improvement, 1996-2018 (23 years).
# Exploratory only. No causal attribution or driver forecast verification.
# Read-only script 18 annual score caches and script 20 regime panel.
# Run from australian-climate-extremes repository root.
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
set.seed(20261210L)
# At 23 years, bootstrap intervals are descriptive, not formal field significance.
# Whole years are resampled, retaining each year's complete spatial field.
# The primary driver fields are Jan-Feb observed anomalies. Apr-Jun is a
# retrospective sensitivity only, not a forecast-issue predictor.
drivers <- c('enso','iod','sam')
windows <- c('janfeb','aprjun')
min_sd <- 1e-10

panel_file <- file.path(tab,'bom_access_s2_regime_annual_panel_v2.csv')
if(!file.exists(panel_file)) stop('Run corrected script 20 first: ',panel_file)
panel <- fread(panel_file)
if(anyDuplicated(panel,by='year') || !setequal(panel$year,years))
  stop('Regime panel must contain 1996-2018 exactly once')
setorder(panel,year)
for(v in as.vector(outer(drivers,windows,paste,sep='_')))
  if(!v %in% names(panel) || any(!is.finite(panel[[v]])))
    stop('Missing or invalid index: ',v)

files <- file.path(cache,sprintf('crps_%04d_land80_valid99_v1.csv',years))
if(any(!file.exists(files))) stop('Missing script 18 annual score cache')
d <- rbindlist(lapply(files,fread))
required <- c('year','cell_id','native_lon','native_lat','land_fraction',
              'crps_raw_mm','crps_climatology_mm')
if(length(setdiff(required,names(d)))) stop('Unexpected score cache columns')
if(anyDuplicated(d,by=c('cell_id','year'))) stop('Duplicate cell-year scores')
setorder(d,cell_id,year)
meta <- unique(d[,.(cell_id,native_lon,native_lat,land_fraction)],by='cell_id')
setorder(meta,cell_id)
ids <- meta$cell_id
ncell <- length(ids); ny <- length(years)
if(nrow(d)!=ncell*ny || any(d[, .N,by=cell_id]$N!=ny))
  stop('Incomplete spatial score panel')
if(!identical(d$year,rep(years,times=ncell))) stop('Year order mismatch')
if(any(!is.finite(d$crps_raw_mm)|!is.finite(d$crps_climatology_mm)))
  stop('Nonfinite scores')
# Positive improvement means raw ACCESS-S2 beat climatology.
D <- matrix(d$crps_climatology_mm-d$crps_raw_mm,nrow=ny,ncol=ncell)
D <- t(D)  # cells x years
mean_improvement <- rowMeans(D)

# Compute Pearson association and slopes using vectorized matrix algebra.
# Spearman is calculated using ranks, with ties handled by average ranks.
association <- function(x,Y) {
  xr <- rank(x,ties.method='average')
  yr <- t(apply(Y,1,rank,ties.method='average'))
  xc <- xr-mean(xr)
  yc <- yr-rowMeans(yr)
  denom <- sqrt(sum(xc^2)*rowSums(yc^2))
  rho <- as.vector(yc %*% xc)/denom
  rho[!is.finite(rho)] <- NA_real_
  xcenter <- x-mean(x)
  slope <- as.vector((Y-rowMeans(Y))%*%xcenter)/sum(xcenter^2)
  list(rho=rho,slope=slope)
}

results <- list(); summary_rows <- list()
for(driver in drivers) for(window in windows) {
  field <- paste0(driver,'_',window)
  x <- panel[[field]]
  if(sd(x)<min_sd) stop('No index variability: ',field)
  a <- association(x,D)
  # Bootstrap full years for local association uncertainty. Spatial field
  # dependence is retained, but pointwise intervals do NOT control FWER.
  # We do not use these intervals to label cells as statistically significant.
  boot <- matrix(NA_real_,nrow=ncell,ncol=B)
  for(b in seq_len(B)) {
    ii <- sample.int(ny,ny,replace=TRUE)
    if(sd(x[ii])<min_sd) next
    boot[,b] <- association(x[ii],D[,ii,drop=FALSE])$rho
  }
  low <- apply(boot,1,quantile,probs=.025,na.rm=TRUE,names=FALSE)
  high <- apply(boot,1,quantile,probs=.975,na.rm=TRUE,names=FALSE)
  out <- copy(meta)
  out[,`:=`(driver=driver,window=window,n_years=ny,
            mean_crps_improvement_mm=mean_improvement,
            spearman_rho=a$rho,linear_slope_mm_per_index_unit=a$slope,
            bootstrap_pointwise_lower=low,bootstrap_pointwise_upper=high)]
  results[[field]] <- out
  summary_rows[[field]] <- data.table(driver=driver,window=window,
                                      n_years=ny,n_cells=ncell,
                                      median_rho=median(a$rho,na.rm=TRUE),
                                      min_rho=min(a$rho,na.rm=TRUE),max_rho=max(a$rho,na.rm=TRUE),
                                      cells_positive_rho=sum(a$rho>0,na.rm=TRUE),
                                      cells_negative_rho=sum(a$rho<0,na.rm=TRUE),
                                      note='Exploratory local associations; no field significance or causal inference')
  message('Completed spatial index: ',field)
}
all_results <- rbindlist(results)
fwrite(all_results,file.path(tab,'bom_access_s2_spatial_regime_associations_v1.csv'))
fwrite(rbindlist(summary_rows),file.path(tab,'bom_access_s2_spatial_regime_summary_v1.csv'))

# Map correlations using native model tiles and a fixed symmetric scale.
# These are associations, not maps of conditional forecast skill.
aus <- rnaturalearth::ne_countries(scale=110,returnclass='sf')
aus <- st_transform(aus[aus$admin=='Australia',],4326)
for(driver in drivers) {
  z <- results[[paste0(driver,'_janfeb')]]
  z[,plot_lon:=ifelse(native_lon>180,native_lon-360,native_lon)]
  p <- ggplot(z,aes(plot_lon,native_lat,fill=spearman_rho))+
    geom_tile(width=.8333333,height=.5555556)+
    geom_sf(data=aus,inherit.aes=FALSE,fill=NA,colour='#182b3d',linewidth=.45)+
    scale_fill_gradient2(low='#b2182b',mid='white',high='#2166ac',
                         midpoint=0,limits=c(-1,1),name='Spearman rho')+
    coord_sf(xlim=c(112,154),ylim=c(-44.5,-10),expand=FALSE,datum=NA)+
    labs(title=paste('Local CRPS improvement association with',toupper(driver)),
         subtitle='Observed Jan-Feb index; 1996-2018 (23 years). Exploratory, not causal.',
         x='Longitude',y='Latitude')+theme_minimal(base_size=11)
  ggsave(file.path(fig,paste0('bom_access_s2_spatial_',driver,
                              '_janfeb_association_v1.png')),
         p,width=10,height=7,dpi=300)
}
# Show underperformance independently of index association, so negative
# ACCESS-S2 results cannot be hidden by a correlation map.
negative <- copy(meta)
negative[,mean_crps_improvement_mm:=mean_improvement]
negative[,plot_lon:=ifelse(native_lon>180,native_lon-360,native_lon)]
lim <- max(1,as.numeric(quantile(abs(mean_improvement),.98)))
pneg <- ggplot(negative,aes(plot_lon,native_lat,fill=mean_crps_improvement_mm))+
  geom_tile(width=.8333333,height=.5555556)+
  geom_sf(data=aus,inherit.aes=FALSE,fill=NA,colour='#182b3d',linewidth=.45)+
  scale_fill_gradient2(low='#b2182b',mid='white',high='#2166ac',midpoint=0,
                       limits=c(-lim,lim),oob=scales::squish,name='Climatology - raw CRPS (mm)')+
  coord_sf(xlim=c(112,154),ylim=c(-44.5,-10),expand=FALSE,datum=NA)+
  labs(title='Where raw ACCESS-S2 underperformed climatology',
       subtitle='1996-2018 mean score difference; red favours climatology; uncertainty in script 19',
       x='Longitude',y='Latitude')+theme_minimal(base_size=11)
ggsave(file.path(fig,'bom_access_s2_spatial_underperformance_context_v1.png'),
       pneg,width=10,height=7,dpi=300)

cat('\nSPATIAL CLIMATE-REGIME DIAGNOSTICS COMPLETE\n')
cat('Years:',ny,'; cells:',ncell,'\n')
print(rbindlist(summary_rows))
cat('Cautions: pointwise bootstrap intervals are exploratory and do not\n')
cat('establish field significance. Observed regimes are not driver forecasts.\n')
cat('January-February final index values may not reflect real-time availability.\n')
cat('No ENSO/IOD/SAM causal attribution or operational skill claim.\n')
