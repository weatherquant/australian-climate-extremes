# =====================================================================
# 05_test_bayesian_variability_robustness.R
# Bayesian rainfall variability robustness: Gamma vs lognormal,
# baseline vs weak/strong slope priors, residual serial dependence,
# and forward-only predictive checks for two focal series.
# No brms/Stan or NetCDF reads. Requires data.table, posterior.
# Run from australian-climate-extremes project root.
# =====================================================================
suppressPackageStartupMessages({library(data.table);library(posterior)})
set.seed(51032026)
root <- 'australian_rainfall_variability'
tab <- file.path('tables',root)
model_dir <- file.path('models',root,'robustness')
dir.create(model_dir,recursive=TRUE,showWarnings=FALSE)
input <- file.path(tab,'02_regional_seasonal_rainfall_1981_2018.csv')
if(!file.exists(input)) stop('Run script 02 first')
dat <- fread(input)

# Two preselected mean-change cases and two variability candidates.
series <- data.table(region=c('Southwest_WA','Australia_land',
                              'Southwest_WA','Australia_land'),
                     season=c('JJA','DJF','SON','SON'))
# Gamma mean/shape and lognormal log-location/log-sd each use a linear
# time slope for both distributional parameters (M3 structure).
# Prior sensitivity is applied to BOTH slopes (log-mean, log-shape/log-SD).
prior_sds <- c(strong=.25,baseline=.5,weak=1)
likelihoods <- c('gamma','lognormal')
chains <- 3L;warmup <- 2500L;retained <- 3000L

fit_mh <- function(y,t,likelihood,slope_sd,seed) {
  set.seed(seed)
  # theta=(a,b,c,delta); gamma: log mean, log shape;
  # lognormal: log location, log SD. For lognormal CV depends on log SD.
  pmean <- c(a=0,b=0,c=if(likelihood=='gamma')1.5 else -1.0,delta=0)
  psd <- c(a=1,b=slope_sd,c=1,delta=slope_sd)
  loglik <- function(q,pointwise=FALSE) {
    if(likelihood=='gamma') {
      mu <- exp(q[1]+q[2]*t);shape <- exp(q[3]+q[4]*t)
      z <- dgamma(y,shape=shape,scale=mu/shape,log=TRUE)
    } else {
      z <- dlnorm(y,meanlog=q[1]+q[2]*t,sdlog=exp(q[3]+q[4]*t),log=TRUE)
    }
    if(pointwise) return(z)
    sum(z)
  }
  logpost <- function(q) {
    ll <- loglik(q)
    if(!is.finite(ll)) return(-Inf)
    ll+sum(dnorm(q,pmean,psd,log=TRUE))
  }
  opt <- optim(pmean,function(q)-logpost(q),method='BFGS',hessian=TRUE,
               control=list(maxit=2000))
  if(opt$convergence!=0 || !is.finite(opt$value)) stop('MAP optimisation failed')
  H <- (opt$hessian+t(opt$hessian))/2
  e <- eigen(H,symmetric=TRUE)
  cov <- e$vectors%*%diag(1/pmax(e$values,.05))%*%t(e$vectors)
  proposal <- chol(cov+diag(1e-8,4))*.85
  draws <- array(NA_real_,c(retained,chains,4),
                 dimnames=list(NULL,NULL,c('a','b','c','delta')))
  acceptance <- numeric(chains)
  for(ch in seq_len(chains)) {
    q <- as.numeric(opt$par+rnorm(4,sd=.12));lp <- logpost(q)
    accepted <- 0L
    for(i in seq_len(warmup+retained)) {
      candidate <- as.numeric(q+rnorm(4)%*%proposal)
      new_lp <- logpost(candidate)
      if(log(runif(1))<new_lp-lp) {q <- candidate;lp <- new_lp;accepted <- accepted+1L}
      if(i>warmup) draws[i-warmup,ch,] <- q
    }
    acceptance[ch] <- accepted/(warmup+retained)
  }
  list(draws=draws,acceptance=acceptance)
}

summarise_fit <- function(fit,y,t,scale_mm,likelihood) {
  dr <- as.matrix(as_draws_matrix(as_draws_array(fit$draws)))
  # Draws columns have a,b,c,delta in the posterior matrix.
  a <- dr[,'a'];b <- dr[,'b'];c <- dr[,'c'];delta <- dr[,'delta']
  if(likelihood=='gamma') {
    mu0 <- exp(a-.5*b);mu1 <- exp(a+.5*b)
    cv0 <- exp(-.5*(c-.5*delta));cv1 <- exp(-.5*(c+.5*delta))
  } else {
    sdlog0 <- exp(c-.5*delta);sdlog1 <- exp(c+.5*delta)
    mu0 <- exp(a-.5*b+.5*sdlog0^2)
    mu1 <- exp(a+.5*b+.5*sdlog1^2)
    cv0 <- sqrt(expm1(sdlog0^2));cv1 <- sqrt(expm1(sdlog1^2))
  }
  changes <- list(mean_pct=100*(mu1/mu0-1),
                  cv_pct=100*(cv1/cv0-1),
                  sd_pct=100*((mu1*cv1)/(mu0*cv0)-1))
  posterior <- rbindlist(lapply(names(changes),function(metric) {
    x <- changes[[metric]]
    data.table(metric=metric,median=median(x),
               lower95=unname(quantile(x,.025)),upper95=unname(quantile(x,.975)),
               prob_increase=mean(x>0))
  }))
  # Residual serial dependence: posterior median fitted conditional mean,
  # standardized by fitted SD, with lag-1 sample correlation.
  med <- apply(dr,2,median)
  if(likelihood=='gamma') {
    fitted <- exp(med['a']+med['b']*t)
    shape <- exp(med['c']+med['delta']*t)
    resid <- (y-fitted)/(fitted/sqrt(shape))
  } else {
    location <- med['a']+med['b']*t
    sig <- exp(med['c']+med['delta']*t)
    fitted <- exp(location+.5*sig^2)
    variance <- (exp(sig^2)-1)*exp(2*location+sig^2)
    resid <- (y-fitted)/sqrt(variance)
  }
  ac1 <- cor(resid[-length(resid)],resid[-1])
  list(posterior=posterior,lag1_residual=ac1)
}

# Forward-only predictive scoring uses training-only posterior MAP fits;
# comparison is a computationally cheap predictive sensitivity diagnostic.
# Predictive log density is evaluated via a Laplace approximation around MAP.
# This is not a fully Bayesian blocked CV and is labelled accordingly.
forward_logscore <- function(y,t,likelihood,slope_sd,min_train=20L) {
  n <- length(y);scores <- numeric(n-min_train)
  for(i in (min_train+1L):n) {
    yi <- y[1:(i-1L)];ti <- t[1:(i-1L)]
    pmean <- c(0,0,if(likelihood=='gamma')1.5 else -1,0)
    psd <- c(1,slope_sd,1,slope_sd)
    objective <- function(q) {
      if(likelihood=='gamma') {
        mu <- exp(q[1]+q[2]*ti);k <- exp(q[3]+q[4]*ti)
        ll <- sum(dgamma(yi,shape=k,scale=mu/k,log=TRUE))
      } else {
        ll <- sum(dlnorm(yi,meanlog=q[1]+q[2]*ti,
                         sdlog=exp(q[3]+q[4]*ti),log=TRUE))
      }
      -(ll+sum(dnorm(q,pmean,psd,log=TRUE)))
    }
    fit <- optim(pmean,objective,method='BFGS',hessian=TRUE)
    if(fit$convergence!=0L) stop('Forward MAP failed at ',i)
    e <- eigen((fit$hessian+t(fit$hessian))/2,symmetric=TRUE)
    V <- e$vectors%*%diag(1/pmax(e$values,.05))%*%t(e$vectors)
    z <- matrix(rnorm(4*200),200,4)%*%chol(V)
    q <- sweep(z,2,fit$par,'+')
    lp <- vapply(seq_len(nrow(q)),function(j) {
      v <- q[j,]
      if(likelihood=='gamma') {
        mu <- exp(v[1]+v[2]*t[i]);k <- exp(v[3]+v[4]*t[i])
        dgamma(y[i],shape=k,scale=mu/k,log=TRUE)
      } else dlnorm(y[i],meanlog=v[1]+v[2]*t[i],
                    sdlog=exp(v[3]+v[4]*t[i]),log=TRUE)
    },numeric(1))
    m <- max(lp);scores[i-min_train] <- m+log(mean(exp(lp-m)))
  }
  sum(scores)
}

rows <- list();diagnostics <- list();predictions <- list()
for(s in seq_len(nrow(series))) {
  region <- series$region[s];season <- series$season[s]
  d <- dat[dat$region==region & dat$season==season]
  setorder(d,season_year)
  if(nrow(d)<35 || any(!is.finite(d$rainfall_mm)) || any(d$rainfall_mm<=0))
    stop('Invalid input series: ',region,' ',season)
  scale_mm <- median(d$rainfall_mm)
  y <- d$rainfall_mm/scale_mm
  t <- (d$season_year-mean(d$season_year))/diff(range(d$season_year))
  for(likelihood in likelihoods) for(prior_name in names(prior_sds)) {
    slope_sd <- unname(prior_sds[prior_name])
    key <- paste(region,season,likelihood,prior_name,sep='_')
    file <- file.path(model_dir,paste0(key,'.rds'))
    message('Fitting or reusing ',key)
    if(file.exists(file)) fit <- readRDS(file) else {
      fit <- fit_mh(y,t,likelihood,slope_sd,51032026L+s*100L+
                      match(likelihood,likelihoods)*10L+match(prior_name,names(prior_sds)))
      tmp <- paste0(file,'.part');saveRDS(fit,tmp)
      if(!file.rename(tmp,file)) stop('Could not save ',file)
    }
    summary <- summarise_fit(fit,y,t,scale_mm,likelihood)
    sm <- posterior::summarise_draws(posterior::as_draws_array(fit$draws))
    diagnostics[[key]] <- data.table(region=region,season=season,
                                     likelihood=likelihood,prior=prior_name,parameter=sm$variable,
                                     rhat=sm$rhat,ess_bulk=sm$ess_bulk,ess_tail=sm$ess_tail,
                                     acceptance=mean(fit$acceptance),lag1_residual=summary$lag1_residual)
    z <- summary$posterior
    z[,`:=`(region=region,season=season,likelihood=likelihood,prior=prior_name)]
    rows[[key]] <- z
    # Forward scores only for baseline prior; 4 series x 2 likelihoods.
    if(prior_name=='baseline') {
      predictions[[key]] <- data.table(region=region,season=season,
                                       likelihood=likelihood,prior=prior_name,
                                       forward_log_score=forward_logscore(y,t,likelihood,slope_sd))
    }
  }
  fwrite(rbindlist(rows),file.path(tab,'05_robustness_posterior_changes.csv'))
  fwrite(rbindlist(diagnostics),file.path(tab,'05_robustness_mcmc_diagnostics.csv'))
  if(length(predictions))
    fwrite(rbindlist(predictions),file.path(tab,'05_forward_logscore_comparison.csv'))
}
cat('\nBAYESIAN VARIABILITY ROBUSTNESS COMPLETE\n')
cat('Focal series:',nrow(series),' Fits:',length(rows),'\n')
cat('Convergence flags:',sum(rbindlist(diagnostics)$rhat>1.01 |
                               rbindlist(diagnostics)$ess_bulk<400,na.rm=TRUE),'\n')
cat('\nBaseline-prior posterior changes:\n')
print(rbindlist(rows)[prior=='baseline',.(region,season,likelihood,metric,
                                          median,lower95,upper95,prob_increase)])
cat('\nForward-only approximate log scores (higher better):\n')
print(rbindlist(predictions))
cat('\nLimitations: 37-38 years; MAP-Laplace forward scores are approximate;\n')
cat('residual autocorrelation is diagnostic, not modelled; regions overlap.\n')
