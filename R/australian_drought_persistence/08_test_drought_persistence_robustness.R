# 08_test_drought_persistence_robustness.R
# Dependence-aware sensitivity for dry-season transitions, AGCD v2 1900-2018.
# Requires data.table, ggplot2. No downloads, no new gridded processing.
# Run from australian-climate-extremes project root.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
root <- 'australian_drought_persistence'
tab <- file.path('tables',root); figs <- file.path('figures',root)
dir.create(figs,recursive=TRUE,showWarnings=FALSE)
read_data <- function(name) {
  path <- file.path(tab,name)
  if(!file.exists(path)) stop('Missing script 06/07 output: ',path)
  fread(path)
}
panel <- read_data('07_transition_model_panel.csv')
episodes <- read_data('06_dry_season_episodes.csv')
summary06 <- read_data('06_drought_episode_summary.csv')
required <- c('region','percentile','season_year','season','sequence_id','dry',
              'previous_dry','time_scaled','prior20_ratio')
if(length(setdiff(required,names(panel)))) stop('Unexpected transition schema')
if(anyDuplicated(panel,by=c('region','percentile','sequence_id')))stop('Duplicate transitions')
if(any(!is.finite(panel$prior20_ratio)) || any(!panel$dry %in% 0:1) ||
   any(!panel$previous_dry %in% 0:1))stop('Invalid model panel')
panel[,season:=factor(season,levels=c('DJF','MAM','JJA','SON'))]

B <- 500L                      # increase to 2000 for final publication
block_years <- 5L              # sensitivity below uses 3, 5, 10 years
block_lengths <- c(3L,5L,10L)
seed <- 8062026L
set.seed(seed)
# Bootstrap blocks of consecutive calendar years. Each sampled record retains
# its ORIGINAL lagged dry status and prior-only rainfall covariate; no artificial
# transitions are formed across resampled block boundaries.
block_sample <- function(z,L) {
  years <- sort(unique(z$season_year)); n <- length(years)
  starts <- sample.int(n,ceiling(n/L),replace=TRUE)
  sampled_years <- unlist(lapply(starts,function(s)
    years[((s-1L+0:(L-1L))%%n)+1L]))[seq_len(n)]
  # Duplicated years intentionally produce duplicated transition records.
  ans <- rbindlist(lapply(sampled_years,function(y) z[z$season_year==y]),use.names=TRUE)
  ans
}
form_B <- dry ~ previous_dry + season + time_scaled + previous_dry:time_scaled
form_C <- update(form_B,. ~ . + prior20_ratio)
fit_glm <- function(form,z) {
  suppressWarnings(tryCatch(glm(form,data=z,family=binomial(),
                                control=glm.control(maxit=50)),error=function(e)NULL))
}
extract <- function(fit) {
  if(is.null(fit) || !isTRUE(fit$converged) ||
     !('previous_dry:time_scaled' %in% names(coef(fit))) ||
     any(!is.finite(coef(fit))))return(NA_real_)
  unname(coef(fit)['previous_dry:time_scaled'])
}
rows <- list();boot <- list()
for(region_name in sort(unique(panel$region))) for(q in c(10L,20L,30L)) {
  z <- panel[panel$region==region_name & panel$percentile==q]
  setorder(z,sequence_id)
  if(nrow(z)<300L)stop('Insufficient transition cases')
  for(model in c('B','C')) {
    form <- if(model=='B')form_B else form_C
    original <- extract(fit_glm(form,z))
    if(!is.finite(original))stop('Original GLM failed: ',region_name,' ',q,' ',model)
    for(L in block_lengths) {
      vals <- replicate(B,extract(fit_glm(form,block_sample(z,L))))
      good <- is.finite(vals)
      if(sum(good)<.9*B)stop('Too many bootstrap failures: ',region_name,' ',q,' ',model,' L=',L)
      v <- vals[good]
      bounds <- unname(quantile(v,c(.025,.975)))
      key <- paste(region_name,q,model,L,sep='_')
      rows[[key]] <- data.table(region=region_name,percentile=q,model=model,
                                block_years=L,n_boot=B,n_valid=sum(good),interaction_log_odds=original,
                                lower95=bounds[1],upper95=bounds[2],
                                fraction_positive=mean(v>0),interval_excludes_zero=bounds[1]>0|bounds[2]<0)
      boot[[key]] <- data.table(region=region_name,percentile=q,model=model,
                                block_years=L,replicate=which(good),interaction_log_odds=v)
    }
  }
  message('Finished ',region_name,' p',q)
}
results <- rbindlist(rows); draws <- rbindlist(boot)
fwrite(results,file.path(tab,'08_block_bootstrap_interactions.csv'))
fwrite(draws,file.path(tab,'08_block_bootstrap_draws.csv'))

# Direct early/late recovery comparison with denominators and year-block CIs.
# The periods are descriptive, chosen in advance, and not independent tests.
recovery <- list()
for(region_name in sort(unique(panel$region))) for(q in c(10L,20L,30L)) {
  z <- panel[panel$region==region_name & panel$percentile==q]
  z[,period:=ifelse(season_year<=1959L,'1920-1959','1960-2018')]
  r <- z[previous_dry==1L,.(n_at_risk=.N,recovered=sum(dry==0L),
                            recovery_probability=mean(dry==0L)),by=period]
  if(nrow(r)!=2L || any(r$n_at_risk<5L))stop('Too few recovery transitions')
  for(period_name in r$period) {
    a <- r[period==period_name]
    recovery[[paste(region_name,q,period_name)]] <- data.table(
      region=region_name,percentile=q,period=period_name,
      n_at_risk=a$n_at_risk,recovered=a$recovered,
      recovery_probability=a$recovery_probability)
  }
}
recovery <- rbindlist(recovery)
fwrite(recovery,file.path(tab,'08_early_late_recovery.csv'))

# Influential years: delete one full calendar year, refit B/C, compare slope.
influence <- list()
for(region_name in sort(unique(panel$region))) for(q in c(10L,20L,30L)) {
  z <- panel[panel$region==region_name & panel$percentile==q]
  for(model in c('B','C')) {
    form <- if(model=='B')form_B else form_C
    vals <- vapply(sort(unique(z$season_year)),function(y)
      extract(fit_glm(form,z[z$season_year!=y])),numeric(1))
    if(any(!is.finite(vals)))stop('Influence refit failed')
    influence[[paste(region_name,q,model)]] <- data.table(region=region_name,
                                                          percentile=q,model=model,excluded_year=sort(unique(z$season_year)),
                                                          interaction_log_odds=vals)
  }
}
influence <- rbindlist(influence)
fwrite(influence,file.path(tab,'08_leave_one_year_out_interactions.csv'))

# Publication figures: threshold dependence, episodes, recovery.
p <- ggplot(results[model=='C'],aes(interaction_log_odds,
                                    interaction(region,percentile,sep=' / p'),colour=factor(block_years)))+
  geom_vline(xintercept=0,linetype='dashed',colour='grey50')+
  geom_errorbarh(aes(xmin=lower95,xmax=upper95),height=.15,
                 position=position_dodge(width=.5))+
  geom_point(position=position_dodge(width=.5))+
  labs(title='Changes in dry-season dependence: block-bootstrap uncertainty',
       subtitle='Model C; interaction is a log-odds contrast, not a direct persistence probability',
       x='Time interaction in log odds',y=NULL,colour='Block (years)')+
  theme_bw(base_size=10)
ggsave(file.path(figs,'08_block_bootstrap_persistence.png'),p,width=11,height=7,dpi=300)

p <- ggplot(episodes[percentile==20L],aes(duration_seasons,fill=region))+
  geom_bar(position='dodge')+
  facet_wrap(~region,ncol=1)+
  labs(title='Observed consecutive dry-season episode durations',
       subtitle='20th percentile, 1900–2018; endpoint-censored episodes included',
       x='Consecutive dry seasons',y='Episode count')+
  theme_bw(base_size=10)+theme(legend.position='none')
ggsave(file.path(figs,'08_dry_episode_durations.png'),p,width=9,height=8,dpi=300)

p <- ggplot(recovery[percentile==20L],aes(period,recovery_probability,
                                          fill=region))+
  geom_col(position='dodge')+facet_wrap(~region,ncol=1)+
  geom_text(aes(label=paste0(recovered,'/',n_at_risk)),vjust=-.2,size=3)+
  scale_y_continuous(limits=c(0,1))+
  labs(title='Observed recovery after a dry season',
       subtitle='20th percentile; descriptive proportions, denominators labelled',
       x=NULL,y='Probability next season is not dry')+
  theme_bw(base_size=10)+theme(legend.position='none')
ggsave(file.path(figs,'08_early_late_recovery.png'),p,width=9,height=8,dpi=300)

cat('\nDROUGHT PERSISTENCE ROBUSTNESS COMPLETE\n')
cat('Bootstrap replicates per fit:',B,'; block lengths:',paste(block_lengths,collapse=', '),'\n')
cat('Total comparisons:',nrow(results),'\n')
cat('\n20th percentile, Model C bootstrap intervals:\n')
print(results[percentile==20L & model=='C'])
cat('\n20th percentile early/late recovery:\n')
print(recovery[percentile==20L])
cat('\nCAUTIONS: Bootstrap resamples annual blocks of transition records;\n')
cat('it preserves observed lags within blocks but is not a generative Markov bootstrap.\n')
cat('Many thresholds/regions are explored; no multiplicity-adjusted claims.\n')
cat('Station-network homogeneity and accumulated-deficit droughts remain untested.\n')
