# ============================================================
# 30_analyse_multiseason_skill_uncertainty.R
# Raw ACCESS-S2 multiseason CRPS, 1996-2018: uncertainty & maps
# READ ONLY: uses script 29's annual-season score CSV caches.
# No NetCDF reads, downloads, rescoring or archive modifications.
# Entire verification years resampled; spatial fields remain intact.
# Packages: data.table, ggplot2, sf, rnaturalearth, scales
# Run from australian-climate-extremes repository root.
# ============================================================
required <- c('data.table','ggplot2','sf','rnaturalearth','scales')
missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop('Install missing packages: ',paste(missing,collapse=', '))
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(sf)})

project <- 'bom_seasonal_forecast_verification'
tab <- file.path('tables',project)
fig <- file.path('figures',project)
cache <- file.path(tab,'multiseason_crps_cache')
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
origin_months <- c(2L,5L,8L,11L)
years <- 1996:2018
B <- 2000L
seed <- 30012026L
alpha <- .05
block_lengths <- c(2L,3L,4L)
set.seed(seed)

# Load and strictly check the balanced cell-year panel for each origin.
season_names <- c('March-May','June-August','September-November','December-February')
names(season_names) <- as.character(origin_months)
load_season <- function(om) {
  yy <- if(om==11L) 1996:2017 else years
  paths <- file.path(cache,sprintf('crps_%04d_origin%02d_land80_v1.csv',yy,om))
  if(any(!file.exists(paths))) stop('Missing script 29 score cache: ',paste(basename(paths[!file.exists(paths)]),collapse=', '))
  z <- rbindlist(lapply(paths,fread))
  req <- c('year','origin_month','cell_id','native_lon','native_lat','land_fraction',
           'crps_raw_mm','crps_climatology_mm')
  if(length(setdiff(req,names(z)))) stop('Unexpected score cache columns')
  if(any(z$origin_month!=om) || anyDuplicated(z,by=c('year','cell_id')) ||
     !setequal(z$year,yy) || any(!is.finite(z$crps_raw_mm)) ||
     any(!is.finite(z$crps_climatology_mm)) ||
     any(z$crps_raw_mm<0|z$crps_climatology_mm<0)) stop('Invalid score panel for origin ',om)
  setorder(z,cell_id,year)
  ids <- sort(unique(z$cell_id));n <- length(yy);nc <- length(ids)
  if(nrow(z)!=n*nc || !identical(z$year,rep(yy,nc))) stop('Unbalanced panel: ',om)
  meta <- unique(z[,.(cell_id,native_lon,native_lat,land_fraction)],by='cell_id')
  setorder(meta,cell_id)
  R <- t(matrix(z$crps_raw_mm,nrow=n,ncol=nc))
  C <- t(matrix(z$crps_climatology_mm,nrow=n,ncol=nc))
  list(years=yy,meta=meta,raw=R,clim=C)
}

# Circular moving-block bootstrap for sensitivity to serial dependence.
block_indices <- function(n,L) {
  starts <- sample.int(n,ceiling(n/L),replace=TRUE)
  unlist(lapply(starts,function(s)((s-1L+0:(L-1L))%%n)+1L))[seq_len(n)]
}
ratio <- function(R,C) 1-mean(R)/mean(C)
ci <- function(x) as.numeric(quantile(x,c(alpha/2,1-alpha/2),names=FALSE))

season_rows <- list();block_rows <- list();spatial_rows <- list();loo_rows <- list()
matrices <- list()
for(om in origin_months) {
  message('Analysing origin ',om,' (',season_names[as.character(om)],')')
  a <- load_season(om)
  matrices[[as.character(om)]] <- a
  R <- a$raw;C <- a$clim;D <- C-R
  n <- length(a$years);ncell <- nrow(R)
  observed <- ratio(R,C)
  boot <- numeric(B)
  cell_boot <- matrix(NA_real_,nrow=ncell,ncol=B)
  for(b in seq_len(B)) {
    ii <- sample.int(n,n,replace=TRUE)
    boot[b] <- ratio(R[,ii,drop=FALSE],C[,ii,drop=FALSE])
    cell_boot[,b] <- rowMeans(D[,ii,drop=FALSE])
  }
  interval <- ci(boot)
  season_rows[[as.character(om)]] <- data.table(
    origin_month=om,target_season=unname(season_names[as.character(om)]),
    n_years=n,n_cells=ncell,mean_raw_crps_mm=mean(R),
    mean_climatology_crps_mm=mean(C),crpss=observed,
    lower_95=interval[1],upper_95=interval[2],
    bootstrap_fraction_positive=mean(boot>0))
  for(L in block_lengths) {
    vals <- replicate(B,{
      ii <- block_indices(n,L)
      ratio(R[,ii,drop=FALSE],C[,ii,drop=FALSE])
    })
    bounds <- ci(vals)
    block_rows[[length(block_rows)+1L]] <- data.table(origin_month=om,
                                                      block_length=L,crpss=observed,lower_95=bounds[1],upper_95=bounds[2],
                                                      fraction_positive=mean(vals>0))
  }
  loo_rows[[as.character(om)]] <- rbindlist(lapply(seq_len(n),function(i) {
    keep <- setdiff(seq_len(n),i)
    data.table(origin_month=om,excluded_year=a$years[i],
               crpss=ratio(R[,keep,drop=FALSE],C[,keep,drop=FALSE]))
  }))
  mean_d <- rowMeans(D)
  lo <- apply(cell_boot,1,quantile,probs=alpha/2,names=FALSE)
  hi <- apply(cell_boot,1,quantile,probs=1-alpha/2,names=FALSE)
  # Approximate max-t simultaneous bootstrap intervals across all cells.
  # This controls multiplicity within a season under the bootstrap assumptions.
  sd_b <- apply(cell_boot,1,sd)
  eligible <- sd_b>1e-10
  if(!any(eligible)) stop('Zero bootstrap variation: ',om)
  deviations <- sweep(cell_boot[eligible,,drop=FALSE],1,mean_d[eligible],'-')
  max_t <- apply(abs(sweep(deviations,1,sd_b[eligible],'/')),2,max)
  critical <- as.numeric(quantile(max_t,1-alpha,names=FALSE))
  sim_lo <- mean_d-critical*sd_b
  sim_hi <- mean_d+critical*sd_b
  spatial <- copy(a$meta)
  spatial[,`:=`(origin_month=om,n_years=n,
                mean_raw_crps_mm=rowMeans(R),mean_climatology_crps_mm=rowMeans(C),
                mean_crps_improvement_mm=mean_d,
                crpss=ifelse(rowMeans(C)>0,1-rowMeans(R)/rowMeans(C),NA_real_),
                pointwise_lower_mm=lo,pointwise_upper_mm=hi,
                simultaneous_lower_mm=sim_lo,simultaneous_upper_mm=sim_hi,
                classification=fifelse(sim_lo>0,'Supported ACCESS-S2 advantage',
                                       fifelse(sim_hi<0,'Supported climatology advantage','Uncertain')))]
  spatial_rows[[as.character(om)]] <- spatial
}
season <- rbindlist(season_rows)
blocks <- rbindlist(block_rows)
spatial <- rbindlist(spatial_rows)
loo <- rbindlist(loo_rows)
fwrite(season,file.path(tab,'bom_access_s2_multiseason_national_uncertainty_v1.csv'))
fwrite(blocks,file.path(tab,'bom_access_s2_multiseason_block_bootstrap_v1.csv'))
fwrite(spatial,file.path(tab,'bom_access_s2_multiseason_spatial_uncertainty_v1.csv'))
fwrite(loo,file.path(tab,'bom_access_s2_multiseason_leave_one_year_out_v1.csv'))

# Paired season contrasts on COMMON verification years 1996-2017.
# Compare season-level national CRPSS, not cell-level pseudo-replicates.
paired <- list();pairs <- combn(origin_months,2,simplify=FALSE)
for(pair in pairs) {
  a <- matrices[[as.character(pair[1])]]
  b <- matrices[[as.character(pair[2])]]
  common <- intersect(a$years,b$years)
  ia <- match(common,a$years);ib <- match(common,b$years)
  if(length(common)<15L) stop('Insufficient common years')
  observed <- ratio(a$raw[,ia,drop=FALSE],a$clim[,ia,drop=FALSE])-
    ratio(b$raw[,ib,drop=FALSE],b$clim[,ib,drop=FALSE])
  draws <- replicate(B,{
    ii <- sample.int(length(common),length(common),replace=TRUE)
    ratio(a$raw[,ia[ii],drop=FALSE],a$clim[,ia[ii],drop=FALSE])-
      ratio(b$raw[,ib[ii],drop=FALSE],b$clim[,ib[ii],drop=FALSE])
  })
  bounds <- ci(draws)
  paired[[length(paired)+1L]] <- data.table(origin_a=pair[1],origin_b=pair[2],
                                            common_years=length(common),difference_crpss_a_minus_b=observed,
                                            lower_95=bounds[1],upper_95=bounds[2])
}
paired <- rbindlist(paired)
fwrite(paired,file.path(tab,'bom_access_s2_multiseason_paired_comparisons_v1.csv'))

# Publication-oriented maps: native grid tiles and coastline, four seasons.
aus <- rnaturalearth::ne_countries(scale=110,returnclass='sf')
aus <- st_transform(aus[aus$admin=='Australia',],4326)
spatial[,plot_lon:=ifelse(native_lon>180,native_lon-360,native_lon)]
limit <- max(1,as.numeric(quantile(abs(spatial$mean_crps_improvement_mm),.98)))
for(om in origin_months) {
  z <- spatial[origin_month==om]
  title <- unname(season_names[as.character(om)])
  p <- ggplot(z,aes(plot_lon,native_lat,fill=mean_crps_improvement_mm))+
    geom_tile(width=.8333333,height=.5555556)+
    geom_sf(data=aus,inherit.aes=FALSE,fill=NA,colour='#1e293b',linewidth=.45)+
    scale_fill_gradient2(low='#b2182b',mid='white',high='#2166ac',midpoint=0,
                         limits=c(-limit,limit),oob=scales::squish,name='Climatology - raw CRPS (mm)')+
    coord_sf(xlim=c(112,154),ylim=c(-44.5,-10),expand=FALSE,datum=NA)+
    labs(title=paste(title,'raw ACCESS-S2 CRPS difference'),
         subtitle='1996-2018 (November through 2017). Red favours climatology; blue ACCESS-S2.',
         x='Longitude',y='Latitude')+theme_minimal(base_size=11)
  ggsave(file.path(fig,sprintf('bom_access_s2_origin%02d_mean_crps_difference_v1.png',om)),
         p,width=10,height=7,dpi=300)
  z[,classification:=factor(classification,
                            levels=c('Supported climatology advantage','Uncertain','Supported ACCESS-S2 advantage'))]
  p2 <- ggplot(z,aes(plot_lon,native_lat,fill=classification))+
    geom_tile(width=.8333333,height=.5555556)+
    geom_sf(data=aus,inherit.aes=FALSE,fill=NA,colour='#1e293b',linewidth=.45)+
    scale_fill_manual(values=c('#b2182b','#d9d9d9','#2166ac'),drop=FALSE,
                      name='Approx. simultaneous 95% CI')+
    coord_sf(xlim=c(112,154),ylim=c(-44.5,-10),expand=FALSE,datum=NA)+
    labs(title=paste(title,'spatial uncertainty'),
         subtitle='Year bootstrap; approximate simultaneous intervals; exploratory land mask.',
         x='Longitude',y='Latitude')+theme_minimal(base_size=11)
  ggsave(file.path(fig,sprintf('bom_access_s2_origin%02d_spatial_uncertainty_v1.png',om)),
         p2,width=10,height=7,dpi=300)
}

cat('\nMULTISEASON SKILL UNCERTAINTY ANALYSIS COMPLETE\n')
cat('\nNational CRPSS and 95% year-bootstrap intervals:\n');print(season)
cat('\nMoving-block sensitivity:\n');print(blocks)
cat('\nPaired season differences (common years):\n');print(paired)
cat('\nSpatial classifications:\n')
print(spatial[, .N,by=.(origin_month,classification)])
cat('\nLeave-one-year-out CRPSS ranges:\n')
print(loo[,.(minimum=min(crpss),maximum=max(crpss)),by=origin_month])
cat('CAUTION: retrospective raw hindcasts; no operational outlook skill inferred.\n')
cat('Bootstrap intervals depend on temporal resampling assumptions.\n')
cat('Spatial multiplicity controlled approximately, not proof of field significance.\n')
cat('Climate-driver interactions, alternative land masks and reliability remain pending.\n')
