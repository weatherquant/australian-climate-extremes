# ============================================================
# 32_test_climate_driver_interaction_robustness.R
# Forward-only robustness of observed climate-driver interactions.
# Uses script 31 year panel, no downloads or NetCDF reads.
# Retrospective association, NOT verification of driver forecasts.
# R packages: data.table, ggplot2
# ============================================================
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
root <- 'bom_seasonal_forecast_verification'
tab <- file.path('tables',root)
fig <- file.path('figures',root)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
input <- file.path(tab,'bom_access_s2_multiseason_interaction_year_panel_v1.csv')
if(!file.exists(input)) stop('Run script 31 first: ',input)
d <- fread(input)
req <- c('year','origin_month','improvement_mm','enso','iod','sam')
if(length(setdiff(req,names(d)))) stop('Unexpected script 31 panel schema')
if(any(!is.finite(as.matrix(d[,..req]))) || anyDuplicated(d,by=c('origin_month','year')))
  stop('Missing/duplicate/nonfinite annual records')
setorder(d,origin_month,year)
origins <- c(2L,5L,8L,11L)
if(!setequal(d$origin_month,origins)) stop('Unexpected origins')
min_training <- 12L
ridge_lambda <- 10
# Fixed a priori. Never tune using held-out years.
models <- c('intercept','main','enso_x_iod','enso_x_sam','iod_x_sam')

make_x <- function(z,model,centre,spread) {
  p <- sweep(sweep(as.matrix(z[,.(enso,iod,sam)]),2,centre,'-'),2,spread,'/')
  colnames(p) <- c('enso','iod','sam')
  if(model=='intercept') return(matrix(1,nrow=nrow(z),ncol=1L))
  if(model=='main') return(cbind(Intercept=1,p))
  term <- switch(model,enso_x_iod=p[,1]*p[,2],
                 enso_x_sam=p[,1]*p[,3],iod_x_sam=p[,2]*p[,3])
  cbind(Intercept=1,p,Interaction=term)
}
forecast <- function(train,test,model) {
  q <- as.matrix(train[,.(enso,iod,sam)])
  centre <- colMeans(q)
  spread <- apply(q,2,sd)
  spread[!is.finite(spread)|spread<1e-10] <- 1
  X <- make_x(train,model,centre,spread)
  T <- make_x(test,model,centre,spread)
  penalty <- diag(ncol(X))*ridge_lambda
  penalty[1,1] <- 0
  beta <- solve(crossprod(X)+penalty,crossprod(X,train$improvement_mm))
  as.numeric(T%*%beta)
}

# Expanding-window evaluation, starting with 12 preceding years.
# All model variants use IDENTICAL held-out years per season.
pred <- list()
for(om in origins) {
  z <- d[origin_month==om]
  if(nrow(z)<min_training+5L || any(diff(z$year)!=1L))
    stop('Insufficient continuous annual data: ',om)
  for(i in (min_training+1L):nrow(z)) {
    train <- z[seq_len(i-1L)]
    test <- z[i]
    for(model in models) {
      yhat <- forecast(train,test,model)
      pred[[length(pred)+1L]] <- data.table(origin_month=om,year=test$year,
                                            model=model,observed_improvement_mm=test$improvement_mm,
                                            predicted_improvement_mm=yhat,
                                            error_mm=yhat-test$improvement_mm,
                                            squared_error_mm2=(yhat-test$improvement_mm)^2,
                                            absolute_error_mm=abs(yhat-test$improvement_mm),
                                            training_years=nrow(train))
    }
  }
}
p <- rbindlist(pred)
fwrite(p,file.path(tab,'bom_access_s2_interaction_forward_predictions_v1.csv'))

summary <- p[,.(n_test_years=.N,rmse_mm=sqrt(mean(squared_error_mm2)),
                mae_mm=mean(absolute_error_mm)),by=.(origin_month,model)]
main <- summary[model=='main',.(origin_month,main_rmse_mm=rmse_mm)]
intercept <- summary[model=='intercept',.(origin_month,intercept_rmse_mm=rmse_mm)]
summary <- merge(merge(summary,main,by='origin_month'),intercept,by='origin_month')
summary[,`:=`(rmse_gain_vs_main_mm=main_rmse_mm-rmse_mm,
              rmse_gain_vs_intercept_mm=intercept_rmse_mm-rmse_mm)]
setorder(summary,origin_month,model)
fwrite(summary,file.path(tab,'bom_access_s2_interaction_forward_model_comparison_v1.csv'))

# Paired loss differences for each candidate interaction against main effects.
# With only 9-11 held-out years, intervals are descriptive and low-power.
# A circular moving-block bootstrap of paired losses preserves short runs.
set.seed(32012026L)
B <- 3000L
block_len <- 2L
paired <- list()
for(om in origins) {
  base <- p[origin_month==om & model=='main',.(year,base_loss=squared_error_mm2)]
  for(model in setdiff(models,c('main','intercept'))) {
    # Avoid data.table name shadowing by filtering with an external scalar.
    model_name <- model
    alt <- p[p$origin_month==om & p$model==model_name,
             .(year,alternative_loss=squared_error_mm2)]
    z <- merge(base,alt,by='year')
    if(nrow(z)!=nrow(base)) stop('Unpaired losses')
    delta <- z$base_loss-z$alternative_loss # positive favours interaction
    n <- length(delta)
    draws <- replicate(B,{
      starts <- sample.int(n,ceiling(n/block_len),replace=TRUE)
      ix <- unlist(lapply(starts,function(s)((s-1L+0:(block_len-1L))%%n)+1L))[seq_len(n)]
      mean(delta[ix])
    })
    bounds <- as.numeric(quantile(draws,c(.025,.975),names=FALSE))
    # Leave-one-test-year-out influence on the observed paired loss gain.
    leave_one <- vapply(seq_len(n),function(i)mean(delta[-i]),numeric(1))
    paired[[length(paired)+1L]] <- data.table(origin_month=om,model=model_name,
                                              n_test_years=n,mean_squared_loss_gain_mm2=mean(delta),
                                              lower_95=bounds[1],upper_95=bounds[2],
                                              fraction_bootstrap_positive=mean(draws>0),
                                              leave_one_min=min(leave_one),leave_one_max=max(leave_one))
  }
}
paired <- rbindlist(paired)
# Twelve tested season-interaction combinations: report unadjusted intervals
# and a conservative Bonferroni flag, not an unsupported significance claim.
paired[,`:=`(unadjusted_interval_excludes_zero=(lower_95>0|upper_95<0),
             multiplicity_note='12 comparisons; exploratory intervals not multiplicity-adjusted')]
fwrite(paired,file.path(tab,'bom_access_s2_interaction_forward_paired_uncertainty_v1.csv'))

for(om in origins) {
  z <- summary[origin_month==om]
  g <- ggplot(z,aes(x=reorder(model,rmse_gain_vs_main_mm),
                    y=rmse_gain_vs_main_mm,fill=rmse_gain_vs_main_mm>0))+
    geom_col(show.legend=FALSE)+coord_flip()+
    geom_hline(yintercept=0,linetype='dashed')+
    scale_fill_manual(values=c('#b2182b','#2166ac'))+
    labs(title=paste('Forward-only interaction robustness: origin',om),
         subtitle='Positive gain means lower held-out RMSE than main-effects model',
         x='Model',y='RMSE gain versus main effects (mm)')+
    theme_minimal(base_size=11)
  ggsave(file.path(fig,sprintf('bom_access_s2_interaction_forward_origin%02d_v1.png',om)),
         g,width=9,height=5,dpi=250)
}
cat('\nFORWARD-ONLY CLIMATE-DRIVER INTERACTION ROBUSTNESS COMPLETE\n')
cat('Held-out years begin after 12 historical training years per origin.\n')
print(summary[,.(origin_month,model,n_test_years,rmse_mm,
                 rmse_gain_vs_main_mm,rmse_gain_vs_intercept_mm)])
cat('\nPaired squared-loss gains (positive favours interaction):\n')
print(paired[,.(origin_month,model,n_test_years,mean_squared_loss_gain_mm2,
                lower_95,upper_95,leave_one_min,leave_one_max)])
cat('\nCAUTIONS:\n')
cat('* Model choices were motivated by earlier exploratory results; held-out evaluation is not independent of that selection.\n')
cat('* Few forward test years; no interaction is declared statistically established.\n')
cat('* Indices are retrospective observations, not necessarily real-time published values.\n')
cat('* This does not test ACCESS-S2 forecasts of ENSO, IOD or SAM.\n')
cat('* Spatial interactions, alternative index definitions and operational calibration remain outside scope.\n')
