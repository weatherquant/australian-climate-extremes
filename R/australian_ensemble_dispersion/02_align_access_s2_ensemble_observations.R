# 02_align_access_s2_ensemble_observations.R
# ACCESS-S2 forecast-case integrity and observation-join feasibility audit.
# Run from australian-climate-extremes.Rproj root. No downloads/refits.
# Writes ONLY tables/australian_ensemble_dispersion/. Does not modify inputs.
suppressPackageStartupMessages(library(data.table))
input <- file.path('tables','agricultural_forecasting')
out <- file.path('tables','australian_ensemble_dispersion')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(!dir.exists(input))stop('Open the RStudio project at repository root.')
paths <- file.path(input,c('access_s2_march_wa_ensemble_multiyear_v1.csv',
                           'access_s2_regional_ensemble_multiyear_v2.csv'))
if(any(!file.exists(paths)))stop('Missing: ',paste(basename(paths[!file.exists(paths)]),collapse=', '))

summaries <- list(); cases <- list(); dupes <- list()
for(i in seq_along(paths)) {
  x <- fread(paths[i]); label <- basename(paths[i])
  needed <- c('year','reference_date','initialisation','member','forecast_mm')
  if(length(setdiff(needed,names(x))))stop(label,': missing ',paste(setdiff(needed,names(x)),collapse=', '))
  region <- if('state_code' %in% names(x)) 'state_code' else if('cell_id' %in% names(x)) 'cell_id' else stop('No region/cell')
  x[,`:=`(reference_date=as.IDate(reference_date),initialisation=as.IDate(initialisation))]
  x[,region_id:=as.character(get(region))]
  x[,forecast_case:=paste(region_id,year,reference_date,sep='|')]
  x[,member_key:=paste(initialisation,member,sep='|')]
  if(anyNA(x$forecast_mm)||any(!is.finite(x$forecast_mm)))warning(label,': missing/nonfinite forecast values')
  x[,lead_days:=as.integer(reference_date-initialisation)]
  ctab <- x[,.(rows=.N,unique_member_keys=uniqueN(member_key),
               initialisation_days=uniqueN(initialisation),member_labels=uniqueN(member),
               missing_forecast=sum(!is.finite(forecast_mm)),
               min_forecast=min(forecast_mm,na.rm=TRUE),max_forecast=max(forecast_mm,na.rm=TRUE),
               mean_forecast=mean(forecast_mm,na.rm=TRUE),
               min_lead_days=min(lead_days,na.rm=TRUE),max_lead_days=max(lead_days,na.rm=TRUE),
               duplicate_member_keys=.N-uniqueN(member_key)),
            by=.(region_id,year,reference_date,forecast_case)]
  ctab[,file:=label]
  cases[[i]] <- ctab
  summaries[[i]] <- data.table(file=label,rows=nrow(x),forecast_cases=nrow(ctab),
                               years=paste(sort(unique(x$year)),collapse=','),
                               regions=uniqueN(x$region_id),min_members=min(ctab$unique_member_keys),
                               median_members=median(ctab$unique_member_keys),max_members=max(ctab$unique_member_keys),
                               cases_with_27_members=sum(ctab$unique_member_keys==27),
                               cases_with_duplicates=sum(ctab$duplicate_member_keys>0),
                               issue_after_reference=sum(x$lead_days<0,na.rm=TRUE),
                               invalid_forecasts=sum(!is.finite(x$forecast_mm)))
  if(any(ctab$duplicate_member_keys>0))dupes[[i]]<-ctab[duplicate_member_keys>0]
}
case_table <- rbindlist(cases,fill=TRUE)
summary_table <- rbindlist(summaries,fill=TRUE)
fwrite(case_table,file.path(out,'02_forecast_case_integrity.csv'))
fwrite(summary_table,file.path(out,'02_ensemble_structure_summary.csv'))
if(length(dupes))fwrite(rbindlist(dupes),file.path(out,'02_duplicate_member_cases.csv'))

# Inventory candidate observation/verification datasets, without guessing
# joins or assuming seasonal observations correspond to March target month.
all_csv <- list.files(input,pattern='\\.csv$',full.names=TRUE)
candidates <- all_csv[grepl('access_s2|agcd|rain|observation|verification|regional',
                            basename(all_csv),ignore.case=TRUE)]
meta <- rbindlist(lapply(candidates,function(f){
  h <- tryCatch(names(fread(f,nrows=0,showProgress=FALSE)),error=function(e)character())
  n <- tolower(h)
  obs <- h[grepl('(^obs|observ|actual|verification|agcd|rainfall_mm|rain_mm)',n)]
  data.table(file=basename(f),observation_candidates=paste(obs,collapse=';'),
             key_candidates=paste(h[grepl('year|month|season|state|region|cell|date|lead',n)],collapse=';'),
             all_columns=paste(h,collapse=';'))
}),fill=TRUE)
fwrite(meta,file.path(out,'02_observation_source_candidates.csv'))
cat('\nACCESS-S2 CASE AND OBSERVATION ALIGNMENT AUDIT COMPLETE\n')
print(summary_table)
cat('\nPotential observation files (columns only; not joined):\n')
print(meta[nzchar(observation_candidates),.(file,observation_candidates,key_candidates)])
cat('\nCRITICAL: reference_date is not necessarily the verification month.\n')
cat('Check the original extraction scripts for forecast target period and units.\n')
cat('No observations were joined and no dispersion statistic was calculated.\n')
cat('Outputs: ',out,'\n',sep='')
