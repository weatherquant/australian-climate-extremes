# ============================================================
# 16_plot_access_s2_spatial_verification.R
# Publication-oriented maps of March 2000 raw ACCESS-S2 CRPS diagnostic
# READS script 15 CSV only. No NetCDF, acquisition or scoring.
# Run from australian-climate-extremes repository root.
# Packages: data.table, ggplot2, sf, rnaturalearth, scales
# ============================================================
required <- c('data.table','ggplot2','sf','rnaturalearth','scales')
missing <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop('Install packages: ',paste(missing,collapse=', '))
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(sf)
})

project <- 'bom_seasonal_forecast_verification'
tab_dir <- file.path('tables',project)
fig_dir <- file.path('figures',project)
dir.create(fig_dir,recursive=TRUE,showWarnings=FALSE)
input <- file.path(tab_dir,'bom_access_s2_raw_march2000_spatial_crps_pilot_v1.csv')
if(!file.exists(input)) stop('Run script 15 first: ',input)
d <- fread(input)
needed <- c('native_lon','native_lat','observed_mm','forecast_mean_mm',
            'climatology_mean_mm','crps_raw','crps_climatology','crps_difference_mm',
            'single_case_skill_ratio','land_fraction')
if(length(setdiff(needed,names(d))))
  stop('Missing columns: ',paste(setdiff(needed,names(d)),collapse=', '))
if(anyDuplicated(d,by=c('native_lon','native_lat'))) stop('Duplicate native grid cells')
numeric_needed <- setdiff(needed,'single_case_skill_ratio')
if(any(!is.finite(as.matrix(d[,..numeric_needed])))) stop('Nonfinite verification values')
if(any(d$crps_raw<0|d$crps_climatology<0)) stop('Invalid CRPS')

# Coastline: bundled Natural Earth country outline, no remote downloads.
country <- rnaturalearth::ne_countries(scale=110,returnclass='sf')
australia <- country[country$admin=='Australia',]
if(nrow(australia)!=1L) stop('Australian coastline not found')
australia <- st_transform(st_make_valid(australia),4326)
# Optional state boundaries from an existing LOCAL vector file only.
state_file <- NULL  # e.g. 'metadata/bom_seasonal_forecast_verification/aus_states.gpkg'
states <- NULL
if(!is.null(state_file)) {
  if(!file.exists(state_file)) stop('State boundary file not found: ',state_file)
  states <- st_transform(st_read(state_file,quiet=TRUE),4326)
}

# Native model centres. Use rectangular tiles, not points, to reveal the
# coarse forecast resolution. The grid is regular over Australia.
d[,`:=`(native_lon=ifelse(native_lon>180,native_lon-360,native_lon),
        forecast_error_mm=forecast_mean_mm-observed_mm)]
# Single-case relative ratio can explode where baseline CRPS is near zero.
# Threshold is for display ONLY; absolute CRPS difference remains primary.
minimum_climatology_crps_mm <- 5
d[,relative_difference_pct:=ifelse(crps_climatology>=minimum_climatology_crps_mm,
                                   100*single_case_skill_ratio,NA_real_)]
# Symmetric robust colour bounds for visualisation; extremes are clipped,
# not deleted. The full numerical range is retained in the CSV.
symmetric_limit <- function(x,prob=.98,min_limit=1) {
  z <- abs(x[is.finite(x)])
  if(!length(z)) return(min_limit)
  max(min_limit,as.numeric(quantile(z,prob,names=FALSE)))
}
absolute_limit <- symmetric_limit(d$crps_difference_mm)
relative_limit <- symmetric_limit(d$relative_difference_pct,min_limit=10)
error_limit <- symmetric_limit(d$forecast_error_mm)

# Determine native cell width from unique centres; avoid assuming the
# AGCD 0.05 degree resolution applies to raw ACCESS-S2.
dx <- median(diff(sort(unique(d$native_lon))))
dy <- median(diff(sort(unique(d$native_lat))))
if(!is.finite(dx)||!is.finite(dy)||dx<=0||dy<=0) stop('Invalid native grid spacing')

base_map <- function() {
  p <- ggplot() +
    geom_sf(data=australia,fill=NA,colour='#202d3a',linewidth=.48,
            inherit.aes=FALSE)
  if(!is.null(states)) p <- p + geom_sf(data=states,fill=NA,
                                        colour='#64748b',linewidth=.28,inherit.aes=FALSE)
  p + coord_sf(xlim=c(112,154),ylim=c(-44.5,-10),expand=FALSE,datum=NA) +
    labs(x='Longitude (degrees E)',y='Latitude (degrees N)') +
    theme_minimal(base_size=11) +
    theme(panel.grid.major=element_line(colour='#e2e8f0',linewidth=.25),
          plot.title=element_text(face='bold'),legend.position='right')
}
# Add raster first and coastline last, so outlines are never obscured.
make_diverging <- function(column,limit,title,legend,subtitle) {
  ggplot(d,aes(x=native_lon,y=native_lat,fill=.data[[column]])) +
    geom_tile(width=dx,height=dy) +
    geom_sf(data=australia,inherit.aes=FALSE,fill=NA,colour='#172b3d',linewidth=.5) +
    {if(!is.null(states)) geom_sf(data=states,inherit.aes=FALSE,
                                  fill=NA,colour='#64748b',linewidth=.3) else NULL} +
    scale_fill_gradient2(low='#b2182b',mid='#f7f7f7',high='#2166ac',
                         midpoint=0,limits=c(-limit,limit),oob=scales::squish,
                         na.value='#d9d9d9',name=legend) +
    coord_sf(xlim=c(112,154),ylim=c(-44.5,-10),expand=FALSE,datum=NA) +
    labs(title=title,subtitle=subtitle,x='Longitude (degrees E)',
         y='Latitude (degrees N)') +
    theme_minimal(base_size=11) +
    theme(plot.title=element_text(face='bold'),
          panel.grid.major=element_line(colour='#e2e8f0',linewidth=.25))
}

subtitle <- paste0('April-June 2000; 27-member raw hindcast; ',nrow(d),
                   ' cells (>=80% exploratory land coverage). One forecast case only.')
p_abs <- make_diverging('crps_difference_mm',absolute_limit,
                        'CRPS difference: climatology minus ACCESS-S2',
                        'CRPS difference (mm)',subtitle)
p_rel <- make_diverging('relative_difference_pct',relative_limit,
                        'Relative CRPS difference (single case)',
                        'Relative difference (%)',
                        paste0('Blue favours ACCESS-S2; red favours climatology. Grey: baseline CRPS < ',
                               minimum_climatology_crps_mm,' mm. Not long-run skill.'))
p_err <- make_diverging('forecast_error_mm',error_limit,
                        'ACCESS-S2 ensemble-mean rainfall error',
                        'Forecast minus observed (mm)',
                        'Blue = wetter than observed; red = drier. Mean error is not a proper score.')

# Comparable sequential colour limits for observed and forecast mean.
max_rain <- max(d$observed_mm,d$forecast_mean_mm,na.rm=TRUE)
make_rain <- function(col,title) {
  ggplot(d,aes(x=native_lon,y=native_lat,fill=.data[[col]]))+
    geom_tile(width=dx,height=dy)+
    geom_sf(data=australia,inherit.aes=FALSE,fill=NA,colour='#172b3d',linewidth=.5)+
    {if(!is.null(states)) geom_sf(data=states,inherit.aes=FALSE,
                                  fill=NA,colour='#64748b',linewidth=.3) else NULL}+
    scale_fill_viridis_c(limits=c(0,max_rain),name='Rainfall (mm)')+
    coord_sf(xlim=c(112,154),ylim=c(-44.5,-10),expand=FALSE,datum=NA)+
    labs(title=title,x='Longitude (degrees E)',y='Latitude (degrees N)')+
    theme_minimal(base_size=11)+theme(plot.title=element_text(face='bold'))
}
p_obs <- make_rain('observed_mm','AGCD observed April-June rainfall')
p_fc <- make_rain('forecast_mean_mm','ACCESS-S2 ensemble-mean rainfall')

save_plot <- function(p,name,w=10,h=7) {
  ggsave(file.path(fig_dir,name),p,width=w,height=h,dpi=300,bg='white')
}
save_plot(p_abs,'bom_access_s2_march2000_crps_absolute_map_v2.png')
save_plot(p_rel,'bom_access_s2_march2000_crps_relative_map_v2.png')
save_plot(p_obs,'bom_access_s2_march2000_observed_rainfall_v2.png')
save_plot(p_fc,'bom_access_s2_march2000_forecast_mean_v2.png')
save_plot(p_err,'bom_access_s2_march2000_forecast_error_v2.png')

# Caption and numeric audit make the visual interpretation explicit.
summary <- d[,.(cells=.N,
                mean_crps_raw_mm=mean(crps_raw),
                mean_crps_climatology_mm=mean(crps_climatology),
                ratio_of_mean_scores=1-mean(crps_raw)/mean(crps_climatology),
                cells_favour_raw=sum(crps_difference_mm>0),
                cells_favour_climatology=sum(crps_difference_mm<0),
                minimum_baseline_crps_display_mm=minimum_climatology_crps_mm,
                absolute_colour_limit_mm=absolute_limit,
                relative_colour_limit_pct=relative_limit,
                error_colour_limit_mm=error_limit)]
fwrite(summary,file.path(tab_dir,'bom_access_s2_march2000_map_summary_v2.csv'))
cat('\nSPATIAL VERIFICATION MAPS COMPLETE\n')
print(summary)
cat('Maps saved in: ',fig_dir,'\n',sep='')
cat('IMPORTANT: Blue/red on CRPS maps denotes a single-case score difference,\n')
cat('not persistent skill, significance, or realised operational value.\n')
cat('Coastline is Natural Earth 110m; add a local state polygon if required.\n')
