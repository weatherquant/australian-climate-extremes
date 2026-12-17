# 02_construct_ica_catastrophe_event_dataset.R
# ICA October 2026 historical catastrophe workbook: event-level parsing/audit.
# Run from australian-climate-extremes project root in RStudio.
# Packages: readxl, data.table. NO downloads, no original-file changes.
# All event-level outputs are LOCAL/RESTRICTED pending ICA reuse review.
# Do not publish the event CSV or infer reinsurance portfolio losses from it.

suppressPackageStartupMessages({library(readxl);library(data.table)})
project <- 'australian_catastrophe_reinsurance'
raw_dir <- file.path('data-raw',project)
out_dir <- file.path('tables',project)
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
input <- file.path(raw_dir,'ICA-Historical-Normalised-Catastrophe-2026_10.xlsx')
if(!file.exists(input))stop('Missing ICA workbook: ',input)
sheet <- 'ICA_DETAILED_HISTORICAL_CATASTR'
if(!sheet %in% excel_sheets(input))stop('Missing worksheet: ',sheet)

# Confirmed 23-column order, row 5 headers. Preserve source row numbers.
fields <- c('cat_name','event_name','event_start','event_finish',
            'financial_year','state','town','description','type','year','postcode',
            'original_loss_value','normalised_loss_value_2022','total_claims_received',
            'domestic_building_claims','domestic_content_claims','domestic_motor_claims',
            'domestic_other_claims','commercial_property_claims','commercial_motor_claims',
            'commercial_bi_claims','commercial_other_claims','commercial_crop_claims')
stopifnot(length(fields)==23L)
header <- suppressWarnings(read_excel(input,sheet=sheet,range='A5:W5',
                                      col_names=FALSE,col_types='text',.name_repair='minimal'))
header <- trimws(as.character(unlist(header,use.names=FALSE)))
# The workbook has unusual displayed/encoded header text: the structural
# audit showed missing letters in some cells. Use the user-verified positional
# schema, but enforce column count and log raw headers for independent review.
if(length(header)!=23L) stop('Expected 23 header cells, got ',length(header))
header_audit <- data.table(column=seq_along(fields),
                           expected_field=fields,raw_header=header)
fwrite(header_audit,file.path(out_dir,'02_ica_raw_header_mapping.csv'))
if(!grepl('CAT',header[1],ignore.case=TRUE) ||
   !grepl('NORMALI',header[13],ignore.case=TRUE))
  warning('Header wording differs from expected labels; positional mapping needs review')
# Read all 23 columns as text, avoiding Excel mixed-type inference.
x <- suppressWarnings(read_excel(input,sheet=sheet,skip=5,col_names=FALSE,
                                 col_types=rep('text',23),.name_repair='minimal'))
x <- as.data.table(x)
if(ncol(x)!=23L)stop('Unexpected number of data columns: ',ncol(x))
setnames(x,fields)
x[,source_excel_row:=seq_len(.N)+5L]
# Drop only completely blank rows, preserving records with partial information.
nonblank <- rowSums(sapply(x[, fields, with=FALSE],function(v)!is.na(v)&nzchar(trimws(v))))>0L
x <- x[nonblank]
for(f in fields)x[, (f):=trimws(get(f))]

parse_number <- function(z) {
  z <- gsub('[$,[:space:]]','',z)
  z[z %in% c('','-','NA','N/A','n/a','NULL')] <- NA_character_
  suppressWarnings(as.numeric(z))
}
parse_date <- function(z) {
  z <- trimws(z)
  out <- as.Date(rep(NA_character_,length(z)))
  serial <- suppressWarnings(as.numeric(z))
  numeric_idx <- which(is.finite(serial) & serial>=1 & serial<=100000)
  out[numeric_idx] <- as.Date(serial[numeric_idx],origin='1899-12-30')
  remaining <- which(is.na(out)&!is.na(z)&nzchar(z))
  for(fmt in c('%Y-%m-%d','%d/%m/%Y','%m/%d/%Y','%d-%b-%Y','%d/%m/%y')) {
    if(!length(remaining))break
    p <- as.Date(z[remaining],format=fmt)
    good <- which(!is.na(p))
    if(length(good))out[remaining[good]] <- p[good]
    remaining <- which(is.na(out)&!is.na(z)&nzchar(z))
  }
  out
}

x[,`:=`(start_date=parse_date(event_start),finish_date=parse_date(event_finish),
        original_loss_numeric=parse_number(original_loss_value),
        normalised_loss_2022_numeric=parse_number(normalised_loss_value_2022),
        total_claims_numeric=parse_number(total_claims_received),
        year_numeric=parse_number(year))]
claim_fields <- grep('^(domestic_|commercial_)',fields,value=TRUE)
for(f in claim_fields)x[,(paste0(f,'_numeric')):=parse_number(get(f))]

# A source identifier can recur; do not deduplicate without inspecting rows.
x[,event_id:=fifelse(is.na(cat_name)|cat_name=='',NA_character_,cat_name)]
x[,declaration_class:=fifelse(grepl('^CAT',event_id,ignore.case=TRUE),'CAT',
                              fifelse(grepl('^SE',event_id,ignore.case=TRUE),'SE','OTHER_OR_MISSING'))]
x[,`:=`(invalid_date=!is.na(start_date)&!is.na(finish_date)&finish_date<start_date,
        missing_date=is.na(start_date)|is.na(finish_date),
        missing_normalised_loss=is.na(normalised_loss_2022_numeric),
        negative_loss=is.finite(normalised_loss_2022_numeric)&normalised_loss_2022_numeric<0,
        duplicate_id=!is.na(event_id)&(duplicated(event_id)|duplicated(event_id,fromLast=TRUE)),
        multi_state=grepl('[,/;&]|\\band\\b',state,ignore.case=TRUE))]
# Candidate weather classification only: conservative, review all ambiguous.
weather_pattern <- paste(c('cyclon','flood','storm','hail','bushfire','wildfire',
                           'rain','wind','tornado','thunder','inundat','lightning','tempest'),collapse='|')
nonweather_pattern <- paste(c('terror','attack','conflict','pandemic','earthquake',
                              'tsunami','industrial','civil unrest'),collapse='|')
text <- paste(x$event_name,x$type,x$description)
weather_hit <- grepl(weather_pattern,text,ignore.case=TRUE)
nonweather_hit <- grepl(nonweather_pattern,text,ignore.case=TRUE)
x[,weather_review_class:=fifelse(weather_hit & !nonweather_hit,'WEATHER_CANDIDATE',
                                 fifelse(nonweather_hit & !weather_hit,'NONWEATHER_CANDIDATE',
                                         'MANUAL_REVIEW'))]
# Do not use weather candidates as a validated modelling population yet.
x[,analysis_eligible:=FALSE]
x[,exclusion_reason:=fifelse(duplicate_id,'REVIEW_DUPLICATE_ID',
                             fifelse(missing_date|invalid_date,'REVIEW_DATES',
                                     fifelse(missing_normalised_loss|negative_loss,'REVIEW_LOSS',
                                             'AWAIT_MANUAL_EVENT_AND_RIGHTS_REVIEW')))]

# Record-level files remain local; user must explicitly approve sharing.
restricted <- file.path(out_dir,'02_ica_event_records_LOCAL_RESTRICTED.csv')
fwrite(x,restricted)
flags <- x[,.(source_excel_row,event_id,declaration_class,weather_review_class,
              duplicate_id,missing_date,invalid_date,missing_normalised_loss,
              negative_loss,multi_state,exclusion_reason)]
fwrite(flags,file.path(out_dir,'02_ica_record_review_flags_LOCAL_RESTRICTED.csv'))

summary <- x[,.(rows=.N,distinct_nonmissing_ids=uniqueN(event_id[!is.na(event_id)]),
                missing_ids=sum(is.na(event_id)),duplicate_id_rows=sum(duplicate_id),
                missing_dates=sum(missing_date),invalid_dates=sum(invalid_date),
                missing_normalised_losses=sum(missing_normalised_loss),
                negative_losses=sum(negative_loss),multi_state_rows=sum(multi_state)),
             by=.(declaration_class,weather_review_class)]
fwrite(summary,file.path(out_dir,'02_ica_event_audit_summary.csv'))
# Numerical column completeness only; monetary unit not yet assumed.
numeric_names <- c('original_loss_numeric','normalised_loss_2022_numeric',
                   'total_claims_numeric',paste0(claim_fields,'_numeric'))
profile <- rbindlist(lapply(numeric_names,function(f) {
  v <- x[[f]]
  data.table(field=f,nonmissing=sum(is.finite(v)),zero=sum(is.finite(v)&v==0),
             negative=sum(is.finite(v)&v<0),minimum=if(any(is.finite(v)))min(v,na.rm=TRUE)else NA_real_,
             maximum=if(any(is.finite(v)))max(v,na.rm=TRUE)else NA_real_)
}))
fwrite(profile,file.path(out_dir,'02_ica_numeric_field_profile.csv'))

cat('\nICA EVENT DATASET CONSTRUCTION / AUDIT COMPLETE\n')
cat('Workbook rows retained:',nrow(x),'\n')
cat('Workbook MD5:',unname(tools::md5sum(input)),'\n')
print(summary)
cat('\nNumeric field completeness:\n');print(profile)
cat('\nLOCAL RESTRICTED outputs:',restricted,'\n')
cat('STOP: event classification, loss units, normalisation methodology,\n')
cat('geographical allocation and ICA redistribution rights are NOT verified.\n')
cat('analysis_eligible is FALSE for every row until manual review.\n')
