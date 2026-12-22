# 01_audit_existing_ensemble_data.R
# Read-only audit of existing ACCESS-S2 ensemble files and paired observations.
# Run from the root of australian-climate-extremes.Rproj.
# Only writes to tables/australian_ensemble_dispersion/.
# No downloads, no model fitting, no modification of source datasets.
# Packages: data.table (required); ggplot2 not needed.

suppressPackageStartupMessages(library(data.table))
root <- getwd()
input_dir <- file.path(root, 'tables', 'agricultural_forecasting')
out_dir <- file.path(root, 'tables', 'australian_ensemble_dispersion')
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
if (!dir.exists(input_dir)) stop('Missing input directory: ', input_dir,
                                 '\nOpen australian-climate-extremes.Rproj and run from its root.')

# Audit existing tables; do not assume filenames imply member-level data.
priority <- c('access_s2_march_wa_ensemble_multiyear_v1.csv',
              'access_s2_regional_ensemble_multiyear_v2.csv')
files <- list.files(input_dir, pattern='\\.csv$', full.names=TRUE)
files <- files[grepl('access_s2', basename(files), ignore.case=TRUE)]
files <- unique(c(file.path(input_dir, priority)[file.exists(file.path(input_dir,priority))], files))
if (!length(files)) stop('No ACCESS-S2 CSV files found in ', input_dir)

clean_name <- function(x) tolower(gsub('[^a-z0-9]+','_',x))
find_cols <- function(nms, patterns) {
  unique(unlist(lapply(patterns, function(p) grep(p,nms,perl=TRUE,value=TRUE))))
}
# Broad candidate detection only; the script never assumes these are correct.
patterns <- list(
  member=c('(^|_)(member|ensemble_member|realization|realisation|ens_id|member_id)(_|$)',
           '^m[0-9]+$'),
  issue=c('(^|_)(issue_date|init_date|initialization|initialisation|start_date|forecast_date)(_|$)'),
  target=c('(^|_)(valid_date|target_date|verification_date|year|season|month)(_|$)'),
  lead=c('(^|_)(lead|lead_month|lead_time|forecast_horizon)(_|$)'),
  region=c('(^|_)(region|state|station|location|site|grid_cell)(_|$)'),
  forecast=c('(^|_)(forecast|prediction|ensemble_value|pr_forecast|rainfall_forecast)(_|$)'),
  observation=c('(^|_)(observed|observation|actual|verification|truth|obs)(_|$)'))

file_inventory <- list(); column_inventory <- list(); case_inventory <- list()
notes <- list()
for (i in seq_along(files)) {
  f <- files[i]; nm <- basename(f)
  message('[',i,'/',length(files),'] ',nm)
  info <- file.info(f)
  x <- tryCatch(fread(f, nThread=2, showProgress=FALSE),error=function(e)e)
  if(inherits(x,'error')) {
    file_inventory[[i]] <- data.table(file=nm,bytes=info$size,rows=NA_integer_,
                                      columns=NA_integer_,status=paste('READ_ERROR:',conditionMessage(x)))
    next
  }
  names_norm <- clean_name(names(x))
  roles <- lapply(patterns,function(p)find_cols(names_norm,p))
  # Actual original names, types and missingness for every column.
  column_inventory[[i]] <- data.table(file=nm,column=names(x),
                                      normalized_name=names_norm,
                                      type=vapply(x,function(v)paste(class(v),collapse='/'),character(1)),
                                      missing=vapply(x,function(v)sum(is.na(v)),integer(1)),
                                      unique_values=vapply(x,uniqueN,integer(1)))
  file_inventory[[i]] <- data.table(file=nm,bytes=info$size,rows=nrow(x),
                                    columns=ncol(x),status='OK',
                                    member_candidates=paste(roles$member,collapse=';'),
                                    issue_candidates=paste(roles$issue,collapse=';'),
                                    target_candidates=paste(roles$target,collapse=';'),
                                    lead_candidates=paste(roles$lead,collapse=';'),
                                    region_candidates=paste(roles$region,collapse=';'),
                                    forecast_candidates=paste(roles$forecast,collapse=';'),
                                    observation_candidates=paste(roles$observation,collapse=';'))
  # Conservative case analysis: only if one unambiguous member column and
  # an obvious set of grouping fields. Never silently interpret row numbers
  # or a column named 'ensemble_mean' as a member identifier.
  member_cols <- which(names_norm %in% roles$member)
  group_cols <- which(names_norm %in% unique(c(roles$issue,roles$target,
                                               roles$lead,roles$region)))
  if (
    length(member_cols) == 1L &&
    length(group_cols) > 0L &&
    nrow(x) > 0L
  ) {
    
    key_cols <- names(x)[group_cols]
    member_col <- names(x)[member_cols]
    
    z <- x[
      ,
      .(
        rows = .N,
        members = uniqueN(.SD[[1L]]),
        duplicate_member_rows = .N - uniqueN(.SD[[1L]])
      ),
      by = key_cols,
      .SDcols = member_col
    ]
    
    z[, file := nm]
    
    case_inventory[[i]] <- z
  } else {
    notes[[length(notes)+1L]] <- data.table(file=nm,
                                            note='Member-level case audit not possible automatically; inspect columns.')
  }
}
fi <- rbindlist(file_inventory,fill=TRUE)
ci <- rbindlist(column_inventory,fill=TRUE)
ca <- rbindlist(case_inventory,fill=TRUE)
nt <- rbindlist(notes,fill=TRUE)
fwrite(fi,file.path(out_dir,'01_file_inventory.csv'))
fwrite(ci,file.path(out_dir,'01_column_inventory.csv'))
if(nrow(ca)) fwrite(ca,file.path(out_dir,'01_candidate_case_member_counts.csv'))
if(nrow(nt)) fwrite(nt,file.path(out_dir,'01_manual_review_notes.csv'))

# Feasibility flags are deliberately conservative: field presence does not
# prove alignment of issue times, forecast units or verification observations.
feas <- fi[status=='OK',.(file,rows,
                          has_member_candidate=nzchar(member_candidates),
                          has_forecast_candidate=nzchar(forecast_candidates),
                          has_observation_candidate=nzchar(observation_candidates),
                          has_lead_candidate=nzchar(lead_candidates),
                          has_region_candidate=nzchar(region_candidates))]
feas[,`:=`(rank_histogram_ready=FALSE,spread_skill_ready=FALSE,
           calibration_ready=FALSE,
           reason='Requires manual validation of member values, cases, units, observations and issue chronology')]
fwrite(feas,file.path(out_dir,'01_feasibility_gates.csv'))
cat('\nACCESS-S2 ENSEMBLE DATA AUDIT COMPLETE\n')
cat('Files examined:',nrow(fi),'\n')
cat('Readable files:',sum(fi$status=='OK'),'\n')
cat('Files with member candidate:',sum(feas$has_member_candidate),'\n')
cat('Files with observation candidate:',sum(feas$has_observation_candidate),'\n')
cat('Automatic candidate case summaries:',length(case_inventory),'\n')
cat('Outputs:',out_dir,'\n')
cat('\nPRIORITY FILES:\n')
print(fi[file %in% priority,.(file,rows,columns,status,member_candidates,
                              forecast_candidates,observation_candidates)])
cat('\nIMPORTANT: No dataset has yet passed the scientific alignment gate.\n')
cat('Do not compute rank histograms or spread-skill ratios until member\n')
cat('identity, case keys, units, observations and issue dates are verified.\n')
