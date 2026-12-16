# 09_prepare_publication_figures.R
# Six additional publication figures for Australian dry-season persistence.
# Uses script 05-08 outputs; no downloads or model refitting.
# Run from australian-climate-extremes project root.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
root <- 'australian_drought_persistence'
tab <- file.path('tables',root)
fig <- file.path('figures',root)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
read_required <- function(name) {
  p <- file.path(tab,name)
  if(!file.exists(p)) stop('Missing prerequisite: ',p)
  fread(p)
}
monthly <- read_required('05_agcd_v2_regional_monthly_1900_2018.csv')
seasonal <- read_required('06_regional_seasonal_rainfall_1900_2018.csv')
episodes <- read_required('06_dry_season_episodes.csv')
thresholds <- read_required('06_fixed_seasonal_thresholds.csv')
transitions <- read_required('06_transition_probabilities.csv')
bootstrap <- read_required('08_block_bootstrap_interactions.csv')
regions <- c('Southwest_WA','Southeast_Australia','Eastern_Australia')
if(nrow(monthly)!=4284L || anyDuplicated(monthly,by=c('region','year','month')) ||
   any(!is.finite(monthly$rainfall_mm)) || !setequal(monthly$region,regions))
  stop('Monthly AGCD v2 panel invalid')
if(nrow(seasonal)!=1425L || anyDuplicated(seasonal,by=c('region','sequence_id')))
  stop('Seasonal panel invalid')
if(anyDuplicated(episodes,by=c('region','percentile','episode_id')))
  stop('Episode IDs not unique')
if(!all(c(10L,20L,30L) %in% thresholds$percentile))stop('Missing thresholds')
if(nrow(bootstrap)!=54L)stop('Script 08 bootstrap results incomplete')

# 1. Century-scale regional annual rainfall time series, with a 15-year
# trailing moving mean. The moving mean is descriptive, not a trend test.
annual <- monthly[,.(rainfall_mm=sum(rainfall_mm),months=.N),by=.(region,year)]
if(any(annual$months!=12L))stop('Incomplete annual rainfall')
setorder(annual,region,year)
annual[,trailing15:=frollmean(rainfall_mm,15L,align='right'),by=region]
p <- ggplot(annual,aes(year,rainfall_mm))+
  geom_line(colour='#86a9c2',linewidth=.45)+
  geom_line(aes(y=trailing15),colour='#194d72',linewidth=1,na.rm=TRUE)+
  facet_wrap(~region,ncol=1,scales='free_y')+
  labs(title='Regional annual rainfall, 1900–2018',
       subtitle='AGCD v2 regional averages; dark line is trailing 15-year mean',
       x='Year',y='Annual rainfall (mm)')+theme_bw(base_size=11)
ggsave(file.path(fig,'09_annual_rainfall_history.png'),p,width=11,height=9,dpi=300)

# 2. Map-free region coverage figure: spatial masks are defined on AGCD
# cell centres. Display sampled cells rather than a misleading polygon map.
mask_path <- 'tables/australian_rainfall_variability/02_fixed_regional_grid_masks.csv'
if(!file.exists(mask_path))stop('Missing fixed regional masks')
mask <- fread(mask_path)
mask <- mask[mask$region %in% regions]
p <- ggplot(mask,aes(longitude,latitude))+
  geom_point(size=.06,alpha=.55,colour='#24648a')+
  facet_wrap(~region,ncol=3)+coord_fixed(ratio=1.2)+
  labs(title='Fixed AGCD grid-cell centres used for regional aggregation',
       subtitle='Exploratory land-cell masks; southeastern and eastern regions overlap',
       x='Longitude (degrees E)',y='Latitude (degrees N)')+theme_bw(base_size=10)
ggsave(file.path(fig,'09_regional_grid_masks.png'),p,width=12,height=5,dpi=300)

# 3. Dry-season frequency by decade, primary threshold; incomplete last
# decade is labelled by its actual denominator rather than treated as full.
z <- merge(seasonal,thresholds[percentile==20L],by=c('region','season'))
z[,dry:=rainfall_mm<threshold_mm]
z[,decade:=(season_year%/%10L)*10L]
decade <- z[,.(n_seasons=.N,n_dry=sum(dry),dry_fraction=mean(dry)),
            by=.(region,decade)]
fwrite(decade,file.path(tab,'09_decadal_dry_frequency.csv'))
p <- ggplot(decade,aes(decade,dry_fraction))+
  geom_col(fill='#4b82a8',width=8)+geom_hline(yintercept=.2,linetype='dashed',colour='#b45309')+
  facet_wrap(~region,ncol=1)+scale_y_continuous(labels=function(x)paste0(round(100*x),'%'))+
  labs(title='Frequency of unusually dry seasons by decade',
       subtitle='20th-percentile full-record seasonal thresholds; last decade incomplete',
       x='Decade starting',y='Dry-season fraction')+theme_bw(base_size=11)
ggsave(file.path(fig,'09_decadal_dry_frequency.png'),p,width=11,height=9,dpi=300)

# 4. Duration versus cumulative seasonal rainfall deficit, primary threshold.
e20 <- episodes[percentile==20L]
p <- ggplot(e20,aes(duration_seasons,cumulative_seasonal_deficit_mm,colour=region))+
  geom_point(alpha=.7,size=2)+facet_wrap(~region,scales='free_y')+
  scale_x_continuous(breaks=sort(unique(e20$duration_seasons)))+
  labs(title='Dry-season duration and accumulated rainfall deficit',
       subtitle='20th-percentile episodes; deficit summed relative to season-specific thresholds',
       x='Consecutive dry seasons',y='Accumulated threshold deficit (mm)',colour='Region')+
  theme_bw(base_size=10)+theme(legend.position='none')
ggsave(file.path(fig,'09_duration_vs_deficit.png'),p,width=12,height=6,dpi=300)

# 5. Longest events, ranked by duration then cumulative deficit.
top <- e20[order(region,-duration_seasons,-cumulative_seasonal_deficit_mm)]
top <- top[,head(.SD,8L),by=region]
top[,label:=paste0(onset_year,' ',onset_season,' to ',last_year,' ',last_season)]
top[,label:=factor(label,levels=rev(unique(label)))]
p <- ggplot(top,aes(duration_seasons,reorder(label,duration_seasons),fill=region))+
  geom_col()+facet_wrap(~region,ncol=1,scales='free_y')+
  labs(title='Longest observed dry-season episodes',
       subtitle='Eight longest per region at the 20th-percentile threshold; endpoint censoring recorded in data',
       x='Duration (seasons)',y='Episode dates')+theme_bw(base_size=10)+
  theme(legend.position='none')
ggsave(file.path(fig,'09_longest_dry_episodes.png'),p,width=11,height=11,dpi=300)

# 6. Rolling 30-year dry-to-dry transition probabilities. Each rolling
# window uses 30 full calendar years of original consecutive seasons.
# These overlapping estimates are descriptive, not independent samples.
setorder(z,region,sequence_id)
z[,previous_dry:=shift(dry),by=region]
z[,previous_sequence:=shift(sequence_id),by=region]
roll <- rbindlist(lapply(regions,function(r) {
  a <- z[z$region==r]
  rbindlist(lapply(1929:2018,function(endyear) {
    w <- a[season_year>=endyear-29L & season_year<=endyear &
             !is.na(previous_dry) & sequence_id-previous_sequence==1L]
    at_risk <- sum(w$previous_dry)
    data.table(region=r,end_year=endyear,n_at_risk=at_risk,
               persistence=if(at_risk>=10L)sum(w$previous_dry & w$dry)/at_risk else NA_real_)
  }))
}))
fwrite(roll,file.path(tab,'09_rolling30_persistence.csv'))
p <- ggplot(roll,aes(end_year,persistence))+
  geom_line(colour='#24648a',linewidth=.9,na.rm=TRUE)+
  geom_hline(data=transitions[percentile==20L],aes(yintercept=persistence_probability),
             linetype='dashed',colour='#b45309',inherit.aes=FALSE)+
  facet_wrap(~region,ncol=1)+scale_y_continuous(limits=c(0,1))+
  labs(title='Rolling 30-year dry-season persistence',
       subtitle='20th-percentile threshold; overlapping windows, minimum 10 prior-dry transitions',
       x='Final year of 30-year window',y='P(dry | preceding season dry)')+theme_bw(base_size=11)
ggsave(file.path(fig,'09_rolling30_persistence.png'),p,width=11,height=9,dpi=300)

# Additional threshold-sensitivity figure (seventh figure) for robustness.
p <- ggplot(transitions,aes(percentile,persistence_probability,colour=region))+
  geom_line(linewidth=.8)+geom_point(size=2)+
  scale_x_continuous(breaks=c(10,20,30))+
  scale_y_continuous(limits=c(0,1))+
  labs(title='Persistence depends on the dry-season threshold',
       subtitle='Pooled 1900–2018 transitions; descriptive, not a trend test',
       x='Dry-season threshold percentile',y='Dry-to-dry transition probability',colour='Region')+
  theme_bw(base_size=11)
ggsave(file.path(fig,'09_threshold_sensitivity.png'),p,width=10,height=6,dpi=300)

cat('\nPUBLICATION FIGURES COMPLETE\n')
cat('Seven additional PNG figures saved to: ',fig,'\n',sep='')
cat('All figures use observed AGCD v2 data and scripts 06-08 outputs.\n')
cat('Rolling windows and decadal frequencies are descriptive, not trend significance tests.\n')
