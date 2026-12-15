# 05C: targeted, independently validated Gamma M3 refit.
# Does not overwrite script 04 or script 05 saved objects.
# No Stan/brms; requires data.table and posterior.
suppressPackageStartupMessages({library(data.table);library(posterior)})
root <- 'australian_rainfall_variability'
tab <- file.path('tables',root)
file <- file.path(tab,'02_regional_seasonal_rainfall_1981_2018.csv')
d <- fread(file)
d <- d[d$region=='Southwest_WA' & d$season=='JJA']
setorder(d,season_year)
stopifnot(nrow(d)==38L,identical(as.integer(d$season_year),1981:2018),all(d$rainfall_mm>0))
y <- d$rainfall_mm/median(d$rainfall_mm)
t <- (d$season_year-mean(d$season_year))/diff(range(d$season_year))
pnames <- c('a','b','c','delta')
prior_mu <- c(0,0,1.5,0);prior_sd <- c(1,.5,1,.5)
loglik <- function(q) {
  mu <- exp(q[1]+q[2]*t);shape <- exp(q[3]+q[4]*t)
  sum(dgamma(y,shape=shape,scale=mu/shape,log=TRUE))
}
logpost <- function(q) loglik(q)+sum(dnorm(q,prior_mu,prior_sd,log=TRUE))
map <- optim(prior_mu,function(q)-logpost(q),method='BFGS',hessian=TRUE,
             control=list(maxit=2000))
if(map$convergence!=0L) stop('MAP optimisation failed')
cat('Independent MAP b:',map$par[2],' log likelihood:',loglik(map$par),'\n')
# Independent finite-difference gradient check at MAP.
h <- 1e-5
grad <- vapply(seq_len(4),function(j) {
  a <- map$par;b <- map$par;a[j] <- a[j]+h;b[j] <- b[j]-h
  (logpost(a)-logpost(b))/(2*h)
},numeric(1))
if(max(abs(grad))>.01) stop('MAP gradient check failed')
H <- (map$hessian+t(map$hessian))/2
e <- eigen(H,symmetric=TRUE)
if(min(e$values)<=0) stop('MAP Hessian not positive definite')
V <- solve(H)
proposal <- chol(V)*(.85)
set.seed(51032027)
chains <- 3L;warmup <- 4000L;kept <- 5000L
arr <- array(NA_real_,c(kept,chains,4L),dimnames=list(NULL,NULL,pnames))
acceptance <- numeric(chains)
for(ch in seq_len(chains)) {
  q <- as.numeric(map$par+rnorm(4,sd=.08))
  lp <- logpost(q);acc <- 0L
  for(i in seq_len(warmup+kept)) {
    cand <- as.numeric(q + drop(rnorm(4)%*%proposal))
    lp_new <- logpost(cand)
    if(is.finite(lp_new) && log(runif(1))<lp_new-lp) {
      q <- cand;lp <- lp_new;acc <- acc+1L
    }
    if(i>warmup) arr[i-warmup,ch,] <- q
  }
  acceptance[ch] <- acc/(warmup+kept)
}
# Validate raw stored array directly, without any posterior conversion.
b_raw <- as.vector(arr[,,'b'])
q_b <- quantile(b_raw,c(.025,.5,.975))
raw_medians <- vapply(seq_len(4),function(j)median(as.vector(arr[,,j])),numeric(1))
sm <- posterior::summarise_draws(posterior::as_draws_array(arr))
stopifnot(identical(sm$variable,pnames))
if(abs(q_b[2]-sm$median[sm$variable=='b'])>1e-10)
  stop('Saved-array to posterior conversion changes b median')
if(any(sm$rhat>1.01) || any(sm$ess_bulk<400) || any(sm$ess_tail<400))
  stop('MCMC diagnostic gate failed; DO NOT interpret this fit')
# Posterior median can differ from MAP, but a huge gap suggests a broken fit.
median_gap <- logpost(map$par)-logpost(raw_medians)
if(median_gap>10) stop('Posterior median too far below independent MAP')
old <- readRDS(file.path('models',root,'all_regions','Southwest_WA_JJA_M3.rds'))
old_b <- unlist(lapply(old$chains,function(z)z[,'b']))
old_q <- quantile(old_b,c(.025,.5,.975))
# Cross-check overlap and the approximate slope location.
if(abs(median(b_raw)-median(old_b))>.10)
  stop('New and script04 posterior b medians differ by >0.10; inspect before use')
output <- file.path('models',root,'robustness','Southwest_WA_JJA_gamma_baseline_VALIDATED_05C.rds')
saveRDS(list(draws=arr,acceptance=acceptance,map=map$par,
             source='05C independently validated Gamma M3',years=d$season_year),output)
cat('\nTARGETED GAMMA REFIT VALIDATED\n')
cat('New b quantiles:\n');print(q_b)
cat('Script04 b quantiles:\n');print(old_q)
cat('MCMC diagnostics:\n');print(sm)
cat('Mean acceptance:',mean(acceptance),' posterior MAP gap:',median_gap,'\n')
cat('Saved:',output,'\n')
cat('Original script05 caches were NOT modified.\n')
