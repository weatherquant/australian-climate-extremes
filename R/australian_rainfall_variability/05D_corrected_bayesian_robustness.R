# =====================================================================
# 05D_corrected_bayesian_robustness.R
# Corrected, independently checked Bayesian distributional sensitivity.
# Gamma vs lognormal; strong/baseline/weak priors; four focal series.
# Does NOT read or overwrite script 05's invalid cached model objects.
# No Stan/brms/NetCDF. Requires data.table and posterior.
# =====================================================================
suppressPackageStartupMessages({library(data.table);library(posterior)})
root <- 'australian_rainfall_variability'
tab <- file.path('tables',root)
out <- file.path('models',root,'robustness_05D_VALIDATED')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
input <- file.path(tab,'02_regional_seasonal_rainfall_1981_2018.csv')
if(!file.exists(input)) stop('Missing script 02 regional series')
data <- fread(input)
series <- data.table(region=c('Southwest_WA','Australia_land','Southwest_WA','Australia_land'),
                     season=c('JJA','DJF','SON','SON'))
likelihoods <- c('gamma','lognormal')
prior_widths <- c(strong=.25,baseline=.5,weak=1)
chains <- 3L; warmup <- 4000L; retained <- 5000L
# First run only SW WA JJA Gamma baseline. After its validation succeeds,
# set pilot_only <- FALSE and rerun for the remaining 23 fits.
pilot_only <- FALSE

# Both likelihoods use a distributional intercept and slope, but parameter c
# means log(shape) for Gamma and log(sdlog) for lognormal.
# For lognormal, a,b are the log-location trend, NOT the mean trend.
make_problem <- function(y,time,likelihood,width) {
  prior_mu <- c(a=0,b=0,c=if(likelihood=='gamma')1.5 else -1,delta=0)
  prior_sd <- c(a=1,b=width,c=1,delta=width)
  ll <- function(q,pointwise=FALSE) {
    q <- as.numeric(q)
    if(likelihood=='gamma') {
      mu <- exp(q[1]+q[2]*time)
      k <- exp(q[3]+q[4]*time)
      v <- dgamma(y,shape=k,scale=mu/k,log=TRUE)
    } else {
      location <- q[1]+q[2]*time
      sdlog <- exp(q[3]+q[4]*time)
      v <- dlnorm(y,meanlog=location,sdlog=sdlog,log=TRUE)
    }
    if(pointwise) return(v)
    sum(v)
  }
  lp <- function(q) {
    z <- ll(q)
    if(!is.finite(z)) return(-Inf)
    z+sum(dnorm(as.numeric(q),prior_mu,prior_sd,log=TRUE))
  }
  list(ll=ll,lp=lp,start=unname(prior_mu),prior_mu=prior_mu,prior_sd=prior_sd)
}

fit_one <- function(problem,seed) {
  opt <- optim(problem$start,function(q)-problem$lp(q),method='BFGS',
               hessian=TRUE,control=list(maxit=3000,reltol=1e-10))
  if(opt$convergence!=0L || !is.finite(opt$value)) stop('MAP optimisation failed')
  H <- (opt$hessian+t(opt$hessian))/2
  e <- eigen(H,symmetric=TRUE)
  if(min(e$values)<=0) stop('Non-positive MAP Hessian')
  proposal <- chol(solve(H))*.85
  set.seed(seed)
  arr <- array(NA_real_,dim=c(retained,chains,4L),
               dimnames=list(NULL,NULL,c('a','b','c','delta')))
  acceptance <- numeric(chains)
  for(ch in seq_len(chains)) {
    q <- as.numeric(opt$par+rnorm(4,sd=.08))
    lp <- problem$lp(q);accepted <- 0L
    for(i in seq_len(warmup+retained)) {
      candidate <- as.numeric(q+drop(rnorm(4)%*%proposal))
      lp_new <- problem$lp(candidate)
      if(is.finite(lp_new) && log(runif(1))<lp_new-lp) {
        q <- candidate;lp <- lp_new;accepted <- accepted+1L
      }
      if(i>warmup) arr[i-warmup,ch,] <- q
    }
    acceptance[ch] <- accepted/(warmup+retained)
  }
  list(draws=arr,map=setNames(opt$par,c('a','b','c','delta')),
       acceptance=acceptance)
}

validate <- function(fit,problem,key) {
  a <- fit$draws
  if(!identical(dimnames(a)[[3]],c('a','b','c','delta')) ||
     !identical(dim(a),c(retained,chains,4L)) || any(!is.finite(a)))
    stop('Invalid saved array: ',key)
  # Extract each coefficient directly from its named third dimension.
  raw <- sapply(c('a','b','c','delta'),function(p)as.vector(a[,,p]))
  sm <- posterior::summarise_draws(posterior::as_draws_array(a))
  if(!identical(as.character(sm$variable),colnames(raw)))
    stop('Posterior conversion reordered parameters: ',key)
  if(max(abs(apply(raw,2,median)-sm$median))>1e-8)
    stop('Direct and posterior medians disagree: ',key)
  med <- apply(raw,2,median)
  gap <- problem$lp(fit$map)-problem$lp(med)
  # Broad gate catches the previous catastrophic discrepancy, not a formal
  # goodness-of-fit test. Convergence must pass independently.
  passed <- all(is.finite(sm$rhat)) && all(sm$rhat<=1.01) &&
    all(sm$ess_bulk>=400) && all(sm$ess_tail>=400) &&
    is.finite(gap) && gap<10
  list(passed=passed,summary=sm,map_gap=gap,raw=raw)
}

posterior_changes <- function(raw,likelihood) {
  a <- raw[,'a'];b <- raw[,'b'];c <- raw[,'c'];delta <- raw[,'delta']
  if(likelihood=='gamma') {
    mu0 <- exp(a-.5*b);mu1 <- exp(a+.5*b)
    cv0 <- exp(-.5*(c-.5*delta));cv1 <- exp(-.5*(c+.5*delta))
  } else {
    s0 <- exp(c-.5*delta);s1 <- exp(c+.5*delta)
    mu0 <- exp(a-.5*b+.5*s0^2);mu1 <- exp(a+.5*b+.5*s1^2)
    cv0 <- sqrt(expm1(s0^2));cv1 <- sqrt(expm1(s1^2))
  }
  changes <- list(mean_pct=100*(mu1/mu0-1),
                  cv_pct=100*(cv1/cv0-1),
                  sd_pct=100*((mu1*cv1)/(mu0*cv0)-1))
  rbindlist(lapply(names(changes),function(metric) {
    x <- changes[[metric]]
    data.table(metric=metric,median=median(x),
               lower95=unname(quantile(x,.025)),upper95=unname(quantile(x,.975)),
               prob_increase=mean(x>0))
  }))
}

jobs <- CJ(series_id=seq_len(nrow(series)),likelihood=likelihoods,
           prior=names(prior_widths))
if(pilot_only) jobs <- jobs[series_id==1L & likelihood=='gamma' & prior=='baseline']
all_post <- list();all_diag <- list();all_gate <- list()
for(j in seq_len(nrow(jobs))) {
  job <- jobs[j]
  reg <- series$region[job$series_id];season <- series$season[job$series_id]
  # Explicit data-frame column filtering, avoiding data.table scoping.
  rows <- which(as.character(data[["region"]]) == as.character(reg) &
                  as.character(data[["season"]]) == as.character(season))
  z <- data[rows]
  data.table::setorder(z,season_year)
  expected <- as.integer(if(identical(as.character(season),"DJF")) 1982:2018 else 1981:2018)
  observed_years <- as.integer(z[["season_year"]])
  years_ok <- length(observed_years)==length(expected) &&
    all(observed_years==expected)
  values_ok <- length(z[["rainfall_mm"]])==length(expected) &&
    all(is.finite(z[["rainfall_mm"]])) &&
    all(z[["rainfall_mm"]]>0)
  if(!years_ok || !values_ok) {
    stop(sprintf(paste0("Invalid series %s %s: rows=%d; first=%s; last=%s; ",
                        "expected=%d-%d (%d rows); years_ok=%s; values_ok=%s; ",
                        "duplicate_years=%d; missing_rainfall=%d"),
                 reg,season,nrow(z),
                 if(nrow(z)) as.character(min(observed_years)) else "none",
                 if(nrow(z)) as.character(max(observed_years)) else "none",
                 min(expected),max(expected),length(expected),years_ok,values_ok,
                 anyDuplicated(observed_years),sum(!is.finite(z[["rainfall_mm"]]))))
  }
  scale_mm <- median(z$rainfall_mm)
  y <- z$rainfall_mm/scale_mm
  time <- (z$season_year-mean(z$season_year))/diff(range(z$season_year))
  problem <- make_problem(y,time,job$likelihood,unname(prior_widths[job$prior]))
  key <- paste(reg,season,job$likelihood,job$prior,sep='_')
  path <- file.path(out,paste0(key,'.rds'))
  message('[',j,'/',nrow(jobs),'] ',key)
  # Cache is reused ONLY if it passes the same independent checks.
  if(file.exists(path)) {
    fit <- readRDS(path)
    check <- validate(fit,problem,key)
    if(!check$passed) stop('Existing 05D cache failed validation: ',key)
  } else {
    fit <- fit_one(problem,51032027L+job$series_id*100L+
                     match(job$likelihood,likelihoods)*10L+match(job$prior,names(prior_widths)))
    check <- validate(fit,problem,key)
    if(!check$passed) stop('New fit failed diagnostics; not saved: ',key)
    tmp <- paste0(path,'.part')
    saveRDS(fit,tmp)
    if(!file.rename(tmp,path)) stop('Cannot save ',path)
  }
  p <- posterior_changes(check$raw,job$likelihood)
  p[,`:=`(region=reg,season=season,likelihood=job$likelihood,prior=job$prior)]
  all_post[[key]] <- p
  s <- as.data.table(check$summary)
  s[,`:=`(region=reg,season=season,likelihood=job$likelihood,prior=job$prior)]
  all_diag[[key]] <- s
  all_gate[[key]] <- data.table(region=reg,season=season,
                                likelihood=job$likelihood,prior=job$prior,map_gap=check$map_gap,
                                max_rhat=max(s$rhat),min_ess_bulk=min(s$ess_bulk),
                                min_ess_tail=min(s$ess_tail),passed=check$passed)
  # Write immediately after every successful model, preserving progress.
  fwrite(rbindlist(all_post),file.path(tab,'05D_validated_posterior_changes.csv'))
  fwrite(rbindlist(all_diag),file.path(tab,'05D_validated_mcmc_diagnostics.csv'))
  fwrite(rbindlist(all_gate),file.path(tab,'05D_validation_gates.csv'))
}
cat('\nCORRECTED ROBUSTNESS FITS COMPLETE\n')
cat('Pilot only:',pilot_only,'; models checked:',length(all_gate),'\n')
print(rbindlist(all_gate))
print(rbindlist(all_post)[,.(region,season,likelihood,prior,metric,
                             median,lower95,upper95,prob_increase)])
cat('Original script 05 caches were not used or modified.\n')
cat('No predictive model comparison claimed; distribution/prior sensitivity only.\n')
