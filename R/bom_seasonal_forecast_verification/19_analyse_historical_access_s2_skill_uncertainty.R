# ============================================================
# 19_analyse_historical_access_s2_skill_uncertainty.R
# BoM raw ACCESS-S2, March initialisations, Apr-Jun 1996-2018
# Year-block bootstrap: national and grid-cell CRPS differences.
# All spatial cells remain together when resampling verification years.
# Read-only annual score caches from script 18. No acquisition.
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(sf)
})
if(!requireNamespace('rnaturalearth',quietly=TRUE))
  stop('Install rnaturalearth')

project <- 'bom_seasonal_forecast_verification'
tab <- file.path('tables',project)
fig <- file.path('figures',project)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
cache <- file.path(tab,'historical_verification_cache')
years <- 1996:2018
nboot <- 2000L
seed <- 19012000L
alpha <- 0.05
# Exploratory pointwise intervals, not field-significance tests.
# The simultaneous intervals below use a max-t bootstrap to control
# familywise error approximately across the mapped cells.
set.seed(seed)

files <- file.path(cache,sprintf('crps_%04d_land80_valid99_v1.csv',years))
if(any(!file.exists(files))) stop('Missing annual score files: ',paste(basename(files[!file.exists(files)]),collapse=', '))
raw <- rbindlist(lapply(files,fread))
needed <- c('year','cell_id','native_lon','native_lat','land_fraction',
            'crps_raw_mm','crps_climatology_mm')
if(length(setdiff(needed,names(raw)))) stop('Unexpected script 18 cache schema')
if(anyDuplicated(raw,by=c('year','cell_id'))) stop('Duplicate year/cell records')
if(any(!is.finite(raw$crps_raw_mm)|!is.finite(raw$crps_climatology_mm)))
  stop('Nonfinite scores')
setorder(raw,cell_id,year)
ids <- sort(unique(raw$cell_id))
ncell <- length(ids); ny <- length(years)
if(ny!=23L || nrow(raw)!=ncell*ny) stop('Incomplete annual score panel')
if(any(raw[,.(n=.N),by=cell_id]$n!=ny)) stop('Missing year for a cell')
for(id in ids) if(!identical(raw[cell_id==id]$year,years)) stop('Year ordering mismatch')

# Matrices are cell x year. 1438 x 23 is only ~0.26 MB each.
raw_mat <- matrix(raw$crps_raw_mm,nrow=ny,ncol=ncell)
clim_mat <- matrix(raw$crps_climatology_mm,nrow=ny,ncol=ncell)
raw_mat <- t(raw_mat);clim_mat <- t(clim_mat)
diff_mat <- clim_mat-raw_mat # positive: raw ACCESS-S2 better
cell_meta <- unique(raw[,.(cell_id,native_lon,native_lat,land_fraction)],by='cell_id')
setorder(cell_meta,cell_id)
if(!identical(cell_meta$cell_id,ids)) stop('Cell ordering mismatch')

mean_diff <- rowMeans(diff_mat)
mean_raw <- rowMeans(raw_mat)
mean_clim <- rowMeans(clim_mat)
skill <- ifelse(mean_clim>0,1-mean_raw/mean_clim,NA_real_)
# Bootstrap whole years, preserving each year's full spatial field.
# The primary national statistic is a ratio of means, not a mean of ratios.
national_boot <- numeric(nboot)
cell_boot <- matrix(NA_real_,nrow=ncell,ncol=nboot)
for(b in seq_len(nboot)) {
  ii <- sample.int(ny,ny,replace=TRUE)
  cell_boot[,b] <- rowMeans(diff_mat[,ii,drop=FALSE])
  national_boot[b] <- 1-mean(raw_mat[,ii,drop=FALSE])/mean(clim_mat[,ii,drop=FALSE])
}
point_low <- apply(cell_boot,1,quantile,probs=alpha/2,names=FALSE)
point_high <- apply(cell_boot,1,quantile,probs=1-alpha/2,names=FALSE)
# Simultaneous max-absolute deviation intervals, conservative in heterogeneous
# cells; spatial dependence is retained in the bootstrap resampling.
se <- apply(cell_boot,1,sd)
usable <- se>1e-10
if(!any(usable)) stop('No nonzero bootstrap variability')
max_t <- apply(abs(sweep(cell_boot[usable,,drop=FALSE],1,mean_diff[usable],'-')/
                     se[usable]),2,max)
critical <- as.numeric(quantile(max_t,1-alpha,names=FALSE))
sim_low <- mean_diff-critical*se
sim_high <- mean_diff+critical*se

spatial <- copy(cell_meta)
spatial[,`:=`(mean_raw_crps_mm=mean_raw,mean_climatology_crps_mm=mean_clim,
              mean_crps_improvement_mm=mean_diff,crps_skill_ratio=skill,
              pointwise_lower_mm=point_low,pointwise_upper_mm=point_high,
              simultaneous_lower_mm=sim_low,simultaneous_upper_mm=sim_high,
              classification=fifelse(sim_low>0,'Supported ACCESS-S2 advantage',
                                     fifelse(sim_high<0,'Supported climatology advantage',
                                             'Uncertain')))]
# Show pointwise and simultaneous evidence separately, not conflated.
spatial[,pointwise_classification:=fifelse(point_low>0,'ACCESS-S2 advantage',
                                           fifelse(point_high<0,'Climatology advantage','Uncertain'))]
fwrite(spatial,file.path(tab,'bom_access_s2_raw_spatial_uncertainty_1996_2018_v1.csv'))

observed_national <- 1-mean(raw_mat)/mean(clim_mat)
national <- data.table(
  n_years=ny,n_cells=ncell,n_bootstrap=nboot,
  mean_raw_crps_mm=mean(raw_mat),mean_climatology_crps_mm=mean(clim_mat),
  crps_skill_ratio=observed_national,
  bootstrap_lower=as.numeric(quantile(national_boot,alpha/2,names=FALSE)),
  bootstrap_upper=as.numeric(quantile(national_boot,1-alpha/2,names=FALSE)),
  bootstrap_probability_positive=mean(national_boot>0),
  bootstrap_seed=seed)
fwrite(national,file.path(tab,'bom_access_s2_raw_national_uncertainty_1996_2018_v1.csv'))

# Leave-one-year-out sensitivity. This is a descriptive influence diagnostic,
# not an independent cross-validation of the hindcast generation.
loo <- rbindlist(lapply(seq_along(years),function(i) {
  keep <- setdiff(seq_along(years),i)
  data.table(excluded_year=years[i],
             crps_skill_ratio=1-mean(raw_mat[,keep,drop=FALSE])/mean(clim_mat[,keep,drop=FALSE]))
}))
fwrite(loo,file.path(tab,'bom_access_s2_raw_leave_one_year_out_1996_2018_v1.csv'))

# Maps: native-grid tiles, coastlines, clear sign convention.
australia <- rnaturalearth::ne_countries(scale=110,returnclass='sf')
australia <- st_transform(australia[australia$admin=='Australia',],4326)
spatial[,plot_lon:=ifelse(native_lon>180,native_lon-360,native_lon)]
dx <- 0.8333333;dy <- 0.5555556
lim <- max(1,as.numeric(quantile(abs(spatial$mean_crps_improvement_mm),.98)))
base <- ggplot(spatial,aes(plot_lon,native_lat))+
  geom_tile(aes(fill=mean_crps_improvement_mm),width=dx,height=dy)+
  geom_sf(data=australia,inherit.aes=FALSE,fill=NA,colour='#182b3d',linewidth=.45)+
  scale_fill_gradient2(low='#b2182b',mid='white',high='#2166ac',midpoint=0,
                       limits=c(-lim,lim),oob=scales::squish,name='Climatology - raw CRPS (mm)')+
  coord_sf(xlim=c(112,154),ylim=c(-44.5,-10),expand=FALSE,datum=NA)+
  labs(title='Raw ACCESS-S2 versus prequential climatology, 1996-2018',
       subtitle='April-June rainfall; blue favours ACCESS-S2, red favours climatology',
       x='Longitude',y='Latitude')+theme_minimal(base_size=11)
ggsave(file.path(fig,'bom_access_s2_raw_mean_crps_difference_1996_2018_v1.png'),
       base,width=10,height=7,dpi=300)

classes <- c('Supported climatology advantage','Uncertain','Supported ACCESS-S2 advantage')
spatial[,classification:=factor(classification,levels=classes)]
p2 <- ggplot(spatial,aes(plot_lon,native_lat))+
  geom_tile(aes(fill=classification),width=dx,height=dy)+
  geom_sf(data=australia,inherit.aes=FALSE,fill=NA,colour='#182b3d',linewidth=.45)+
  scale_fill_manual(values=c('#b2182b','#d9d9d9','#2166ac'),drop=FALSE,
                    name='Simultaneous 95% interval')+
  coord_sf(xlim=c(112,154),ylim=c(-44.5,-10),expand=FALSE,datum=NA)+
  labs(title='Where is the CRPS difference supported by the 23-year sample?',
       subtitle='Year-block bootstrap; approximate simultaneous intervals across cells',
       x='Longitude',y='Latitude')+theme_minimal(base_size=11)
ggsave(file.path(fig,'bom_access_s2_raw_uncertainty_classes_1996_2018_v1.png'),
       p2,width=10,height=7,dpi=300)

cat('\nHISTORICAL ACCESS-S2 UNCERTAINTY ANALYSIS COMPLETE\n')
print(national)
cat('\nSimultaneous spatial classifications:\n')
print(spatial[, .N,by=classification])
cat('\nLeave-one-year-out CRPSS range: ',paste(round(range(loo$crps_skill_ratio),4),collapse=' to '),'\n',sep='')
cat('CAUTION: 23 years, dependent spatial cells, retrospective raw hindcasts.\n')
cat('No ENSO/IOD/SAM attribution or operational skill claim is supported yet.\n')
