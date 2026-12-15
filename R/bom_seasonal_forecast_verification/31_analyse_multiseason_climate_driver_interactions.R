# ============================================================
# 31_analyse_multiseason_climate_driver_interactions.R
# Exploratory climate-driver interaction analysis, ACCESS-S2 raw hindcasts.
# No network, NetCDF reading, forecast rescoring, or file modification.
# Uses validated local HadISST Nino3.4 / DMI and CPC AAO (SAM proxy).
# National annual CRPS improvement (climatology minus raw ACCESS-S2).
# Tests whether interactions add OUT-OF-SAMPLE explanatory information.
# Small sample: 22-23 years per season; NOT causal attribution.
# Packages: data.table, ggplot2. Run from repository root.
# ============================================================
suppressPackageStartupMessages({library(data.table);library(ggplot2)})

root <- 'bom_seasonal_forecast_verification'
tab <- file.path('tables',root)
fig <- file.path('figures',root)
idx_dir <- file.path('data-raw',root,'climate_indices')
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
score_file <- file.path(tab,'bom_access_s2_multiseason_annual_crps_1996_2018.csv')
idx_files <- c(enso=file.path(idx_dir,'nino34_hadisst.csv'),
               iod=file.path(idx_dir,'dmi_had_monthly.txt'),
               sam=file.path(idx_dir,'aao_cpc_monthly.txt'))
if(!file.exists(score_file)) stop('Missing script 29 full annual CRPS table: ',score_file)
if(any(!file.exists(idx_files))) stop('Missing validated local index files')

# Explicit source formats, checked rather than inferred.
read_enso <- function(f) {
  x <- fread(f,check.names=FALSE)
  if(ncol(x)!=2L || names(x)[1]!='Date' ||
     !grepl('NINA34',names(x)[2],fixed=TRUE)) stop('Unexpected HadISST CSV header')
  setnames(x,c('date','value'))
  x[,date:=as.Date(date)]
  x[,value:=as.numeric(value)]
  x[value<=-99,value:=NA_real_]
  if(anyNA(x$date)) stop('Invalid ENSO dates')
  x[,.(year=as.integer(format(date,'%Y')),
       month=as.integer(format(date,'%m')),value)]
}
read_dmi <- function(f) {
  lines <- trimws(readLines(f,warn=FALSE))
  x <- rbindlist(lapply(lines,function(s) {
    v <- suppressWarnings(as.numeric(strsplit(s,'[[:space:]]+')[[1]]))
    if(length(v)!=13L || anyNA(v) || v[1]<1800 || v[1]>2100) return(NULL)
    data.table(year=as.integer(v[1]),month=1:12,value=v[-1])
  }))
  x[abs(value)>100,value:=NA_real_]
  x
}
read_aao <- function(f) {
  lines <- trimws(readLines(f,warn=FALSE))
  x <- rbindlist(lapply(lines,function(s) {
    v <- suppressWarnings(as.numeric(strsplit(s,'[[:space:]]+')[[1]]))
    if(length(v)<3L || anyNA(v[1:3]) || v[1]<1979 || v[1]>2100 ||
       v[2]<1 || v[2]>12) return(NULL)
    data.table(year=as.integer(v[1]),month=as.integer(v[2]),value=v[3])
  }))
  x[abs(value)>100,value:=NA_real_]
  x
}
indices <- list(enso=read_enso(idx_files['enso']),
                iod=read_dmi(idx_files['iod']),
                sam=read_aao(idx_files['sam']))
for(name in names(indices)) {
  x <- indices[[name]]
  if(!nrow(x) || anyDuplicated(x,by=c('year','month'))) stop('Invalid index: ',name)
}

scores <- fread(score_file)
required <- c('year','origin_month','mean_raw_crps_mm','mean_climatology_crps_mm')
if(length(setdiff(required,names(scores)))) stop('Unexpected script 29 score schema')
if(anyDuplicated(scores,by=c('year','origin_month')) ||
   any(!is.finite(scores$mean_raw_crps_mm)) ||
   any(!is.finite(scores$mean_climatology_crps_mm))) stop('Invalid score data')
origins <- c(2L,5L,8L,11L)
expected <- CJ(origin_month=origins,year=1996:2018)
expected <- expected[!(origin_month==11L & year==2018L)]
if(!setequal(paste(scores$origin_month,scores$year),
             paste(expected$origin_month,expected$year)))
  stop('Unexpected season/year coverage')
setorder(scores,origin_month,year)
scores[,improvement_mm:=mean_climatology_crps_mm-mean_raw_crps_mm]

# Two complete calendar months before origin, excluding origin month.
# For Feb 1996: December 1995 and January 1996.
preissue_months <- function(year,origin) {
  first <- as.Date(sprintf('%04d-%02d-01',year,origin))
  seq(first,by='-1 month',length.out=3L)[3:2]
}
lookup <- function(index,dates,label) {
  x <- indices[[index]]
  keys <- data.table(year=as.integer(format(dates,'%Y')),
                     month=as.integer(format(dates,'%m')))
  z <- merge(keys,x,by=c('year','month'),all.x=TRUE,sort=FALSE)
  if(nrow(z)!=length(dates) || any(!is.finite(z$value)))
    stop('Incomplete ',label,' preissue indices for ',paste(dates,collapse=','))
  mean(z$value)
}
for(driver in names(indices)) {
  scores[,(driver):=vapply(seq_len(.N),function(i) {
    dates <- preissue_months(year[i],origin_month[i])
    lookup(driver,dates,driver)
  },numeric(1))]
}
fwrite(scores,file.path(tab,'bom_access_s2_multiseason_interaction_year_panel_v1.csv'))

# Fixed ridge penalty; training-only standardisation and centring.
# No tuning to the test year. Model complexity is deliberately bounded.
# Compare main effects with one added interaction at a time.
model_types <- c('intercept','main','enso_x_iod','enso_x_sam','iod_x_sam')
ridge_lambda <- 10
build_x <- function(z,type,centre,scale) {
  p <- sweep(sweep(as.matrix(z[,.(enso,iod,sam)]),2,centre,'-'),2,scale,'/')
  colnames(p) <- c('enso','iod','sam')
  if(type=='intercept') return(matrix(1,nrow=nrow(z),ncol=1L))
  if(type=='main') return(cbind(Intercept=1,p))
  interaction <- switch(type,
                        enso_x_iod=p[,1]*p[,2],
                        enso_x_sam=p[,1]*p[,3],
                        iod_x_sam=p[,2]*p[,3])
  cbind(Intercept=1,p,Interaction=interaction)
}
fit_predict <- function(train,test,type) {
  tr <- as.matrix(train[,.(enso,iod,sam)])
  centre <- colMeans(tr)
  scale <- apply(tr,2,sd)
  scale[!is.finite(scale)|scale<1e-10] <- 1
  X <- build_x(train,type,centre,scale)
  T <- build_x(test,type,centre,scale)
  penalty <- diag(ncol(X))*ridge_lambda
  penalty[1,1] <- 0
  beta <- solve(crossprod(X)+penalty,crossprod(X,train$improvement_mm))
  as.numeric(T%*%beta)
}

# Leave-one-YEAR-out within each season. No spatial pseudo-replication.
# The indices are retrospective observations, not necessarily real-time
# available index releases, and are NOT model forecasts of ENSO/IOD/SAM.
predictions <- list(); summaries <- list()
for(om in origins) {
  z <- scores[origin_month==om]
  if(nrow(z)<20L) stop('Too few years for origin ',om)
  for(type in model_types) {
    pred <- vapply(seq_len(nrow(z)),function(i) {
      fit_predict(z[-i],z[i],type)
    },numeric(1))
    predictions[[length(predictions)+1L]] <- data.table(
      origin_month=om,year=z$year,model=type,
      observed_improvement_mm=z$improvement_mm,predicted_improvement_mm=pred,
      squared_error=(pred-z$improvement_mm)^2)
  }
}
cv <- rbindlist(predictions)
fwrite(cv,file.path(tab,'bom_access_s2_multiseason_interaction_loyo_predictions_v1.csv'))
summary <- cv[,.(n_years=.N,loyo_rmse_mm=sqrt(mean(squared_error)),
                 loyo_mae_mm=mean(abs(predicted_improvement_mm-observed_improvement_mm))),
              by=.(origin_month,model)]
main <- summary[model=='main',.(origin_month,main_rmse_mm=loyo_rmse_mm)]
summary <- merge(summary,main,by='origin_month')
summary[,rmse_improvement_over_main_mm:=main_rmse_mm-loyo_rmse_mm]
setorder(summary,origin_month,model)
fwrite(summary,file.path(tab,'bom_access_s2_multiseason_interaction_model_comparison_v1.csv'))

# Leave-one-year-out is a retrospective association diagnostic, NOT a
# prospective forecast validation: training folds include future years.
# Sign of incremental RMSE gain is descriptive and not a significance test.
for(om in origins) {
  z <- summary[origin_month==om]
  p <- ggplot(z,aes(x=reorder(model,rmse_improvement_over_main_mm),
                    y=rmse_improvement_over_main_mm,fill=rmse_improvement_over_main_mm>0))+
    geom_col(show.legend=FALSE)+coord_flip()+
    scale_fill_manual(values=c('#b2182b','#2166ac'))+
    geom_hline(yintercept=0,linetype='dashed')+
    labs(title=paste('Observed climate-driver interactions: origin',om),
         subtitle='Leave-one-year-out retrospective association; positive = lower RMSE than main effects',
         x='Model',y='RMSE improvement over main-effects model (mm)')+
    theme_minimal(base_size=11)
  ggsave(file.path(fig,sprintf('bom_access_s2_interaction_origin%02d_v1.png',om)),
         p,width=9,height=5,dpi=250)
}
cat('\nMULTISEASON CLIMATE-DRIVER INTERACTION DIAGNOSTIC COMPLETE\n')
print(summary[,.(origin_month,model,n_years,loyo_rmse_mm,
                 rmse_improvement_over_main_mm)])
cat('\nCAUTIONS:\n')
cat('* This tests association with annual national CRPS improvement, not driver forecast skill.\n')
cat('* Leave-one-year-out folds include future years; NOT real-time prediction.\n')
cat('* ENSO/IOD/SAM indices may be revised after issue date.\n')
cat('* 22-23 years per season: interaction estimates are exploratory and low-power.\n')
cat('* Spatial, seasonally varying interactions and blocked validation remain future analyses.\n')
