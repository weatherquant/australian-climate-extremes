# Bayesian Gamma mean/dispersion pilot, no brms or Stan required.
# Dependencies: data.table, ggplot2 (both already installed).
# Run from australian-climate-extremes repository root.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
set.seed(31032026)
root <- 'australian_rainfall_variability'
tab <- file.path('tables',root); figs <- file.path('figures',root)
models_dir <- file.path('models',root)
for (p in c(tab,figs,models_dir)) dir.create(p,recursive=TRUE,showWarnings=FALSE)
path <- file.path(tab,'02_regional_seasonal_rainfall_1981_2018.csv')
if(!file.exists(path)) stop('Run script 02 first')
d <- fread(path)
d <- d[d$region=='Southwest_WA' & d$season=='JJA']
setorder(d,season_year)
if(nrow(d)!=38L || !identical(as.integer(d$season_year),1981:2018) ||
   any(!is.finite(d$rainfall_mm)) || any(d$rainfall_mm<=0))
  stop('Expected 38 complete positive SW WA JJA totals')
scale_mm <- median(d$rainfall_mm)
y <- d$rainfall_mm/scale_mm
t <- (d$season_year-mean(d$season_year))/diff(range(d$season_year))
# Gamma mean mu=exp(a+b*t), shape k=exp(c+delta*t).
# CV=1/sqrt(k); absolute SD=mu/sqrt(k).
# Priors: a ~ N(0,1), b ~ N(0,0.5), c ~ N(1.5,1), delta ~ N(0,0.5).
models <- list(M0=c('a','c'),M1=c('a','b','c'),
               M2=c('a','c','delta'),M3=c('a','b','c','delta'))
prior_mean <- c(a=0,b=0,c=1.5,delta=0)
prior_sd <- c(a=1,b=.5,c=1,delta=.5)
expand <- function(theta,names_theta) {
  p <- setNames(c(0,0,1.5,0),c('a','b','c','delta'))
  p[names_theta] <- theta
  p
}
loglik <- function(theta,names_theta,pointwise=FALSE) {
  p <- expand(theta,names_theta)
  mu <- exp(p['a']+p['b']*t); k <- exp(p['c']+p['delta']*t)
  ll <- dgamma(y,shape=k,scale=mu/k,log=TRUE)
  if(pointwise) return(ll)
  sum(ll)
}
logpost <- function(theta,names_theta) {
  lp <- sum(dnorm(theta,prior_mean[names_theta],prior_sd[names_theta],log=TRUE))
  ll <- loglik(theta,names_theta)
  if(!is.finite(ll)) return(-Inf)
  ll+lp
}
# Pilot random-walk Metropolis with MAP-Hessian proposal and 3 independent chains.
# 5000 retained samples per chain; warmup discarded. No external compiler.
chains <- 3L; warmup <- 4000L; retained <- 5000L
fits <- list(); diagnostics <- list(); comparisons <- list(); endpoints <- list()
for(name in names(models)) {
  names_theta <- models[[name]]
  outfile <- file.path(models_dir,paste0('03_sw_wa_jja_',name,'_mh.rds'))
  if(file.exists(outfile)) {
    fit <- readRDS(outfile)
  } else {
    start <- prior_mean[names_theta]
    opt <- optim(start,function(x)-logpost(x,names_theta),method='BFGS',hessian=TRUE,
                 control=list(maxit=2000))
    if(opt$convergence!=0L) stop('MAP optimisation failed for ',name)
    H <- (opt$hessian+t(opt$hessian))/2
    eig <- eigen(H,symmetric=TRUE)
    cov <- eig$vectors%*%diag(1/pmax(eig$values,0.05))%*%t(eig$vectors)
    # Random-walk scale, with a conservative shrinkage for small dimensions.
    proposal <- chol(cov+diag(1e-8,length(start)))*(1.7/sqrt(length(start)))
    chain_draws <- vector('list',chains); rates <- numeric(chains)
    for(ch in seq_len(chains)) {
      x <- as.numeric(opt$par+rnorm(length(start),sd=.15))
      lp <- logpost(x,names_theta)
      draws <- matrix(NA_real_,nrow=retained,ncol=length(start))
      accepted <- 0L
      for(i in seq_len(warmup+retained)) {
        cand <- as.numeric(x + rnorm(length(x))%*%proposal)
        cand_lp <- logpost(cand,names_theta)
        if(log(runif(1))<cand_lp-lp) {
          x <- cand; lp <- cand_lp; accepted <- accepted+1L
        }
        if(i>warmup) draws[i-warmup,] <- x
      }
      colnames(draws) <- names_theta
      chain_draws[[ch]] <- draws
      rates[ch] <- accepted/(warmup+retained)
    }
    fit <- list(chains=chain_draws,acceptance=rates,parameters=names_theta,
                model=name,scale_mm=scale_mm,years=d$season_year)
    saveRDS(fit,outfile)
  }
  fits[[name]] <- fit
  # Convergence: split-Rhat and ESS via posterior, already installed in user's R.
  if(requireNamespace('posterior',quietly=TRUE)) {
    arr <- array(NA_real_,dim=c(nrow(fit$chains[[1]]),length(fit$chains),length(names_theta)),
                 dimnames=list(NULL,NULL,names_theta))
    for(ch in seq_along(fit$chains)) arr[,ch,] <- fit$chains[[ch]]
    s <- posterior::summarise_draws(posterior::as_draws_array(arr))
    diagnostics[[name]] <- data.table(model=name,parameter=s$variable,
                                      rhat=s$rhat,ess_bulk=s$ess_bulk,ess_tail=s$ess_tail,
                                      acceptance_mean=mean(fit$acceptance))
  } else {
    diagnostics[[name]] <- data.table(model=name,parameter=names_theta,
                                      rhat=NA_real_,ess_bulk=NA_real_,ess_tail=NA_real_,
                                      acceptance_mean=mean(fit$acceptance))
  }
  theta <- do.call(rbind,fit$chains)
  # WAIC computed from per-year log likelihood; descriptive model comparison.
  # Not a blocked or independent out-of-sample test.
  log_lik <- t(apply(theta,1,loglik,names_theta=names_theta,pointwise=TRUE))
  lppd <- sum(apply(log_lik,2,function(z) {m<-max(z);m+log(mean(exp(z-m)))}))
  p_waic <- sum(apply(log_lik,2,var))
  comparisons[[name]] <- data.table(model=name,waic=-2*(lppd-p_waic),p_waic=p_waic)
  p <- t(apply(theta,1,expand,names_theta=names_theta))
  mu0 <- exp(p[,'a']-.5*p[,'b'])*scale_mm
  mu1 <- exp(p[,'a']+.5*p[,'b'])*scale_mm
  k0 <- exp(p[,'c']-.5*p[,'delta'])
  k1 <- exp(p[,'c']+.5*p[,'delta'])
  changes <- list(mean_pct=100*(mu1/mu0-1),
                  cv_pct=100*(sqrt(k0/k1)-1),
                  sd_pct=100*((mu1/sqrt(k1))/(mu0/sqrt(k0))-1))
  endpoints[[name]] <- rbindlist(lapply(names(changes),function(metric) {
    v <- changes[[metric]]
    data.table(model=name,metric=metric,median=median(v),
               lower95=unname(quantile(v,.025)),upper95=unname(quantile(v,.975)),
               prob_increase=mean(v>0))
  }))
  # Posterior predictive checks for observed rainfall distribution.
  idx <- sample.int(nrow(theta),min(300L,nrow(theta)))
  sims <- vapply(idx,function(i) {
    q <- p[i,];mu <- exp(q['a']+q['b']*t)
    k <- exp(q['c']+q['delta']*t)
    rgamma(length(y),shape=k,scale=mu/k)*scale_mm
  },numeric(length(y)))
  png(file.path(figs,paste0('03_pilot_ppc_',name,'.png')),width=1000,height=650)
  hist(d$rainfall_mm,probability=TRUE,col='grey85',border='white',
       main=paste('SW WA JJA posterior predictive check:',name),xlab='Seasonal rainfall (mm)')
  lines(density(d$rainfall_mm),lwd=3,col='black')
  for(i in seq_len(min(35,ncol(sims)))) lines(density(sims[,i]),col=rgb(0,.3,.8,.15))
  legend('topright',legend=c('Observed density','Posterior predictive draws'),
         col=c('black','steelblue'),lwd=c(3,1),bty='n')
  dev.off()
  message('Completed ',name,'; mean acceptance ',round(mean(fit$acceptance),2))
}
diag <- rbindlist(diagnostics); cmp <- rbindlist(comparisons); post <- rbindlist(endpoints)
fwrite(diag,file.path(tab,'03_pilot_mcmc_diagnostics.csv'))
fwrite(cmp,file.path(tab,'03_pilot_waic_comparison.csv'))
fwrite(post,file.path(tab,'03_pilot_posterior_changes.csv'))
cat('\nBAYESIAN GAMMA PILOT COMPLETE (NO BRMS)\n')
cat('SW WA JJA, 1981-2018; observed median:',round(scale_mm,1),'mm\n')
cat('\nDiagnostics:\n');print(diag)
cat('\nWAIC (smaller is better; not independent validation):\n');print(cmp)
cat('\nPosterior change over 1981-2018:\n');print(post)
if(any(is.finite(diag$rhat)&diag$rhat>1.01) ||
   any(is.finite(diag$ess_bulk)&diag$ess_bulk<400))
  warning('Convergence/ESS concerns: do not interpret posterior as final')
cat('\nNext: check convergence, prior sensitivity, serial dependence, and alternative likelihoods.\n')
