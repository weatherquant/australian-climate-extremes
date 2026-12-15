# 05B: audit script 05 saved draws against script 04 and an independent MAP.
# Does not overwrite any saved fits. No MCMC fitting or downloads.
# Run from australian-climate-extremes repository root.
suppressPackageStartupMessages(library(data.table))
root <- 'australian_rainfall_variability'
tab <- file.path('tables',root)
input <- file.path(tab,'02_regional_seasonal_rainfall_1981_2018.csv')
old_path <- file.path('models',root,'all_regions','Southwest_WA_JJA_M3.rds')
new_path <- file.path('models',root,'robustness','Southwest_WA_JJA_gamma_baseline.rds')
stopifnot(file.exists(input),file.exists(old_path),file.exists(new_path))
d <- fread(input)
d <- d[d$region=='Southwest_WA' & d$season=='JJA']
setorder(d,season_year)
stopifnot(nrow(d)==38L,identical(as.integer(d$season_year),1981:2018),
          all(is.finite(d$rainfall_mm)),all(d$rainfall_mm>0))
y <- d$rainfall_mm/median(d$rainfall_mm)
t <- (d$season_year-mean(d$season_year))/diff(range(d$season_year))
prior_mean <- c(a=0,b=0,c=1.5,delta=0)
prior_sd <- c(a=1,b=.5,c=1,delta=.5)
loglik <- function(q) {
  q <- q[c('a','b','c','delta')]
  mu <- exp(q['a']+q['b']*t)
  shape <- exp(q['c']+q['delta']*t)
  sum(dgamma(y,shape=shape,scale=mu/shape,log=TRUE))
}
logpost <- function(q) loglik(q)+sum(dnorm(q,prior_mean,prior_sd,log=TRUE))
opt <- optim(prior_mean,function(q)-logpost(setNames(q,names(prior_mean))),
             method='BFGS',hessian=TRUE,control=list(maxit=2000))
if(opt$convergence!=0L) stop('Independent MAP failed')
map <- setNames(opt$par,names(prior_mean))
old <- readRDS(old_path);new <- readRDS(new_path)
# Direct extraction: do not rely on posterior's array reshaping.
old_mat <- do.call(rbind,old$chains)
new_arr <- new$draws
if(!identical(dim(new_arr)[3],4L) ||
   !identical(dimnames(new_arr)[[3]],names(prior_mean)))
  stop('Saved robustness array has unexpected parameter ordering')
new_mat <- matrix(NA_real_,prod(dim(new_arr)[1:2]),4,
                  dimnames=list(NULL,names(prior_mean)))
for(j in seq_len(4L)) new_mat[,j] <- as.vector(new_arr[,,j])
stopifnot(all(names(prior_mean)%in%colnames(old_mat)),all(is.finite(new_mat)))
old_mat <- old_mat[,names(prior_mean),drop=FALSE]

summarise <- function(mat,label) {
  med <- apply(mat,2,median)
  # Compare individual log posterior values, not only the posterior medians.
  ix <- unique(round(seq(1,nrow(mat),length.out=min(500,nrow(mat)))))
  lp <- apply(mat[ix,,drop=FALSE],1,logpost)
  data.table(fit=label,n_draws=nrow(mat),
             median_a=med['a'],median_b=med['b'],median_c=med['c'],median_delta=med['delta'],
             loglik_at_median=loglik(med),logpost_at_median=logpost(med),
             median_draw_logpost=median(lp),max_sampled_logpost=max(lp),
             map_logpost=logpost(map),median_logpost_gap=logpost(map)-logpost(med))
}
comparison <- rbindlist(list(summarise(old_mat,'script04'),
                             summarise(new_mat,'script05')))
cat('\nIndependent MAP parameters:\n');print(map)
cat('\nSaved posterior comparison:\n');print(comparison)
cat('\nDirect chain-specific b quantiles (script05):\n')
print(rbindlist(lapply(seq_len(dim(new_arr)[2]),function(ch) {
  z <- new_arr[,ch,'b']
  data.table(chain=ch,q025=unname(quantile(z,.025)),
             median=median(z),q975=unname(quantile(z,.975)))
})))
# Explicit audit gate: if script05's posterior median has an implausibly
# large log-posterior gap versus the independently optimised mode, do not
# reuse its saved fits for scientific inference.
flag <- comparison[fit=='script05',median_logpost_gap]>15
if(flag) {
  cat('\nFAIL: script05 saved posterior is inconsistent with independent MAP.\n')
  cat('Preserve files, but quarantine them from scientific interpretation.\n')
} else {
  cat('\nMAP-gap gate passed; further checks still needed.\n')
}
fwrite(comparison,file.path(tab,'05B_saved_draw_posterior_audit.csv'))
cat('No files were overwritten; no models refitted.\n')
