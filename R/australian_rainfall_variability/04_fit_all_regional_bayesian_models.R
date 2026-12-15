# Bayesian Gamma mean/dispersion: all 16 regional-seasonal series.
# Standalone, no brms/Stan; data.table and posterior required.
# Three independent random-walk Metropolis chains per M0-M3 model.
# Resume: each fitted model is cached separately; no NetCDF reads.
suppressPackageStartupMessages({library(data.table);library(posterior)})
set.seed(41032026)
root <- 'australian_rainfall_variability'
tab <- file.path('tables',root)
models_dir <- file.path('models',root,'all_regions')
dir.create(models_dir,recursive=TRUE,showWarnings=FALSE)
input <- file.path(tab,'02_regional_seasonal_rainfall_1981_2018.csv')
if(!file.exists(input)) stop('Run script 02 first')
data <- fread(input)
setorder(data,region,season,season_year)
model_specs <- list(M0=c('a','c'),M1=c('a','b','c'),
                    M2=c('a','c','delta'),M3=c('a','b','c','delta'))
prior_mean <- c(a=0,b=0,c=1.5,delta=0)
prior_sd <- c(a=1,b=.5,c=1,delta=.5)
chains <- 3L; warmup <- 4000L; retained <- 5000L
# Change only for a smoke test; full run processes all 16 series.
max_series <- Inf

expand <- function(theta,names_theta) {
  p <- c(a=0,b=0,c=1.5,delta=0)
  p[names_theta] <- theta
  p
}
fit_one <- function(d,model,scale_mm,seed_value) {
  set.seed(seed_value)
  names_theta <- model_specs[[model]]
  y <- d$rainfall_mm/scale_mm
  t <- (d$season_year-mean(d$season_year))/diff(range(d$season_year))
  loglik <- function(theta,pointwise=FALSE) {
    p <- expand(theta,names_theta)
    mu <- exp(p['a']+p['b']*t)
    k <- exp(p['c']+p['delta']*t)
    ll <- dgamma(y,shape=k,scale=mu/k,log=TRUE)
    if(pointwise) return(ll)
    sum(ll)
  }
  logpost <- function(theta) {
    lp <- sum(dnorm(theta,prior_mean[names_theta],prior_sd[names_theta],log=TRUE))
    ll <- loglik(theta)
    if(!is.finite(ll)) return(-Inf)
    ll+lp
  }
  start <- prior_mean[names_theta]
  opt <- optim(start,function(x)-logpost(x),method='BFGS',hessian=TRUE,
               control=list(maxit=2000))
  if(opt$convergence!=0L || !is.finite(opt$value)) stop('MAP optimisation failed')
  H <- (opt$hessian+t(opt$hessian))/2
  eig <- eigen(H,symmetric=TRUE)
  cov <- eig$vectors%*%diag(1/pmax(eig$values,0.05))%*%t(eig$vectors)
  proposal <- chol(cov+diag(1e-8,length(start)))*(1.7/sqrt(length(start)))
  chain_draws <- vector('list',chains);rates <- numeric(chains)
  for(ch in seq_len(chains)) {
    x <- as.numeric(opt$par+rnorm(length(start),sd=.15))
    lp <- logpost(x)
    draws <- matrix(NA_real_,nrow=retained,ncol=length(start))
    accepted <- 0L
    for(i in seq_len(warmup+retained)) {
      cand <- as.numeric(x+rnorm(length(x))%*%proposal)
      cand_lp <- logpost(cand)
      if(log(runif(1))<cand_lp-lp) {
        x <- cand;lp <- cand_lp;accepted <- accepted+1L
      }
      if(i>warmup) draws[i-warmup,] <- x
    }
    colnames(draws) <- names_theta
    chain_draws[[ch]] <- draws
    rates[ch] <- accepted/(warmup+retained)
  }
  list(chains=chain_draws,acceptance=rates,parameters=names_theta,
       model=model,scale_mm=scale_mm,years=d$season_year)
}

results <- list();diag_rows <- list();waic_rows <- list();post_rows <- list()
series <- unique(data[,.(region,season)])
if(is.finite(max_series)) series <- head(series,as.integer(max_series))
for(s in seq_len(nrow(series))) {
  region_name <- series$region[s];season_name <- series$season[s]
  d <- data[data$region==region_name & data$season==season_name]
  setorder(d,season_year)
  expected_years <- if(season_name=='DJF')1982:2018 else 1981:2018
  if(!identical(as.integer(d$season_year),expected_years) ||
     any(!is.finite(d$rainfall_mm)) || any(d$rainfall_mm<=0))
    stop('Invalid seasonal data: ',region_name,' ',season_name)
  scale_mm <- median(d$rainfall_mm)
  message('[',s,'/',nrow(series),'] ',region_name,' ',season_name)
  for(mi in seq_along(model_specs)) {
    model <- names(model_specs)[mi]
    key <- paste(region_name,season_name,model,sep='_')
    file <- file.path(models_dir,paste0(key,'.rds'))
    if(file.exists(file)) {
      fit <- readRDS(file)
      if(!identical(fit$years,d$season_year) ||
         !isTRUE(all.equal(fit$scale_mm,scale_mm)))
        stop('Cached fit mismatch: ',key)
    } else {
      fit <- fit_one(d,model,scale_mm,41032026L+s*100L+mi)
      tmp <- paste0(file,'.part')
      saveRDS(fit,tmp)
      if(!file.rename(tmp,file)) stop('Cannot finalise ',file)
    }
    theta <- do.call(rbind,fit$chains)
    npar <- length(fit$parameters)
    arr <- array(NA_real_,dim=c(retained,chains,npar),
                 dimnames=list(NULL,NULL,fit$parameters))
    for(ch in seq_len(chains)) arr[,ch,] <- fit$chains[[ch]]
    sm <- posterior::summarise_draws(posterior::as_draws_array(arr))
    diag_rows[[key]] <- data.table(region=region_name,season=season_name,model=model,
                                   parameter=sm$variable,rhat=sm$rhat,ess_bulk=sm$ess_bulk,
                                   ess_tail=sm$ess_tail,acceptance=mean(fit$acceptance))
    t <- (d$season_year-mean(d$season_year))/diff(range(d$season_year))
    y <- d$rainfall_mm/scale_mm
    p <- t(apply(theta,1,expand,names_theta=fit$parameters))
    # Calculate log likelihood in bounded chunks to limit peak memory.
    ll <- matrix(NA_real_,nrow=nrow(p),ncol=length(y))
    for(i in seq_len(nrow(p))) {
      mu <- exp(p[i,'a']+p[i,'b']*t)
      k <- exp(p[i,'c']+p[i,'delta']*t)
      ll[i,] <- dgamma(y,shape=k,scale=mu/k,log=TRUE)
    }
    lppd <- sum(apply(ll,2,function(z){m<-max(z);m+log(mean(exp(z-m)))}))
    p_waic <- sum(apply(ll,2,var))
    waic_rows[[key]] <- data.table(region=region_name,season=season_name,
                                   model=model,waic=-2*(lppd-p_waic),p_waic=p_waic)
    mu0 <- exp(p[,'a']-.5*p[,'b'])*scale_mm
    mu1 <- exp(p[,'a']+.5*p[,'b'])*scale_mm
    k0 <- exp(p[,'c']-.5*p[,'delta'])
    k1 <- exp(p[,'c']+.5*p[,'delta'])
    changes <- list(mean_pct=100*(mu1/mu0-1),
                    cv_pct=100*(sqrt(k0/k1)-1),
                    sd_pct=100*((mu1/sqrt(k1))/(mu0/sqrt(k0))-1))
    post_rows[[key]] <- rbindlist(lapply(names(changes),function(metric) {
      v <- changes[[metric]]
      data.table(region=region_name,season=season_name,model=model,metric=metric,
                 median=median(v),lower95=unname(quantile(v,.025)),
                 upper95=unname(quantile(v,.975)),prob_increase=mean(v>0))
    }))
    rm(ll,theta,p,arr)
  }
  # Persist summaries after every series so interruption is recoverable.
  fwrite(rbindlist(diag_rows),file.path(tab,'04_all_mcmc_diagnostics.csv'))
  fwrite(rbindlist(waic_rows),file.path(tab,'04_all_waic_comparison.csv'))
  fwrite(rbindlist(post_rows),file.path(tab,'04_all_posterior_changes.csv'))
}
diag <- rbindlist(diag_rows);waic <- rbindlist(waic_rows);post <- rbindlist(post_rows)
setorder(waic,region,season,waic)
best <- waic[, .SD[1],by=.(region,season)]
cat('\nALL-REGION BAYESIAN GAMMA FITS COMPLETE\n')
cat('Series fitted:',nrow(series),' Models:',nrow(waic),'\n')
cat('Convergence flags:',sum(diag$rhat>1.01|diag$ess_bulk<400|diag$ess_tail<400,na.rm=TRUE),'\n')
cat('\nLowest WAIC by series (exploratory):\n');print(best)
cat('\nM3 posterior change in mean, CV and SD:\n')
print(post[model=='M3',.(region,season,metric,median,lower95,upper95,prob_increase)])
cat('\nWARNING: regional boxes overlap, WAIC is not blocked validation,\n')
cat('and model/likelihood/prior sensitivity remain essential before publication.\n')
