# 01_audit_ica_catastrophe_data.R
# ICA Historical Normalised Catastrophe workbook: reproducible structural audit.
# Run from the australian-climate-extremes project root in RStudio.
# Requires: readxl, data.table. No network access or data alteration.
# Does not publish or export event-level ICA records.
# Source: https://insurancecouncil.com.au/industry-members/data-hub/
# Historical workbook: October 2026 release. Confirm permissions before reuse.

suppressPackageStartupMessages({
  library(readxl)
  library(data.table)
})

project <- 'australian_catastrophe_reinsurance'
raw_dir <- file.path('data-raw', project)
out_dir <- file.path('tables', project)
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

# Save the ICA workbook here, retaining its original name if possible.
# Alternatively set input_file explicitly below.
input_file <- file.path(raw_dir, 'ICA-Historical-Normalised-Catastrophe-2026_10.xlsx')
if (!file.exists(input_file)) {
  candidates <- list.files(raw_dir, pattern='\\.xlsx$', full.names=TRUE,
                           ignore.case=TRUE)
  if (length(candidates)==1L) input_file <- candidates
}
if (!file.exists(input_file)) stop(
  'ICA workbook not found. Save the original .xlsx in: ', raw_dir,
  '\nExpected: ICA-Historical-Normalised-Catastrophe-2026_10.xlsx')

# Audit provenance without assuming redistribution rights.
file_metadata <- data.table(
  filename=basename(input_file),
  bytes=as.numeric(file.info(input_file)$size),
  last_modified=as.character(file.info(input_file)$mtime),
  md5=unname(tools::md5sum(input_file)),
  source_page='https://insurancecouncil.com.au/industry-members/data-hub/',
  source_release='October 2026 (verify against workbook)',
  rights_status='UNVERIFIED: inspect ICA disclaimer and workbook classification',
  reuse_policy='Do not redistribute original workbook or event-level rows until authorised'
)
fwrite(file_metadata, file.path(out_dir,'01_ica_source_provenance.csv'))

# The workbook may have cover sheets, multi-row headings and notes.
# Do not treat the first row as a valid header automatically.
sheets <- excel_sheets(input_file)
if (!length(sheets)) stop('Workbook has no worksheets')

safe_cell <- function(x) {
  if (length(x)==0L || is.na(x)) return('')
  y <- trimws(as.character(x))
  substr(gsub('[\\r\\n\\t]+',' ',y),1L,100L)
}

sheet_rows <- list()
header_candidates <- list()
column_rows <- list()
for (i in seq_along(sheets)) {
  sh <- sheets[i]
  message('Inspecting worksheet ',i,'/',length(sheets),': ',sh)
  # Read everything as text for an unbiased structural inspection.
  # The ICA workbook is expected to be manageable; no rows are exported.
  x <- suppressWarnings(read_excel(input_file, sheet=sh,
                                   col_names=FALSE, col_types='text',
                                   .name_repair='minimal'))
  x <- as.data.table(x)
  setnames(x,paste0('col_',seq_len(ncol(x))))
  if (ncol(x)==0L) {
    sheet_rows[[i]] <- data.table(sheet=sh,rows=0L,columns=0L,
                                  nonempty_cells=0L)
    next
  }
  present <- as.matrix(!is.na(x) & trimws(as.matrix(x))!='')
  nonempty_by_row <- rowSums(present)
  sheet_rows[[i]] <- data.table(sheet=sh,rows=nrow(x),columns=ncol(x),
                                nonempty_cells=sum(present),
                                first_nonempty_row=if(any(nonempty_by_row>0))
                                  which(nonempty_by_row>0)[1] else NA_integer_)
  # Header candidates are ranked by density of textual labels in first 30 rows.
  n <- min(30L,nrow(x))
  if (n>0L) {
    for (r in seq_len(n)) {
      vals <- vapply(as.list(x[r]),safe_cell,character(1))
      meaningful <- vals[nzchar(vals)]
      labels <- sum(grepl('[A-Za-z]',meaningful))
      header_candidates[[length(header_candidates)+1L]] <- data.table(
        sheet=sh,row=r,nonempty=length(meaningful),text_labels=labels,
        preview=paste(head(meaningful,8L),collapse=' | '))
    }
  }
  for (j in seq_len(ncol(x))) {
    v <- x[[j]]
    good <- !is.na(v) & nzchar(trimws(v))
    sample_values <- unique(trimws(v[good]))
    column_rows[[length(column_rows)+1L]] <- data.table(
      sheet=sh,column_index=j,nonempty=sum(good),
      unique_nonempty=length(sample_values),
      numeric_parse_fraction=if(sum(good)) mean(!is.na(suppressWarnings(
        as.numeric(gsub('[,$ ]','',v[good]))))) else NA_real_,
      first_value=if(length(sample_values)) safe_cell(sample_values[1]) else '')
  }
}

inventory <- rbindlist(sheet_rows,fill=TRUE)
headers <- rbindlist(header_candidates,fill=TRUE)
columns <- rbindlist(column_rows,fill=TRUE)
if(nrow(headers)) setorder(headers,sheet,-text_labels,-nonempty,row)
fwrite(inventory,file.path(out_dir,'01_ica_sheet_inventory.csv'))
fwrite(headers,file.path(out_dir,'01_ica_header_candidates.csv'))
fwrite(columns,file.path(out_dir,'01_ica_column_profile.csv'))

# We do not silently guess that a column contains normalized insured losses.
# Explicit mapping and methodology verification are mandatory before modelling.
keywords <- c('event','catastrophe','date','start','end','peril','hazard',
              'state','region','location','loss','normalis','claim','year')
if(nrow(headers)) {
  hits <- headers[Reduce(`|`,lapply(keywords,function(k)
    grepl(k,headers$preview,ignore.case=TRUE,fixed=TRUE)))]
  fwrite(hits,file.path(out_dir,'01_ica_candidate_data_headers.csv'))
}

checklist <- data.table(
  issue=c('Data-use permissions','Declared event definition','Sheet/header mapping',
          'Event identifier uniqueness','Event start/end dates','Peril coding',
          'Geographic footprint','Nominal loss measure','Normalised loss measure',
          'Normalisation base year/method','Missing/zero losses',
          'Duplicate or overlapping events','Reporting regime changes',
          'Insured exposure and penetration','Event-to-portfolio attribution'),
  status='NOT YET VERIFIED',
  required_before=c('public redistribution','frequency inference','data extraction',
                    'event counts','event timing','peril stratification',
                    'regional dependence','severity modelling','severity modelling',
                    'intertemporal comparisons','loss modelling',
                    'aggregation','historical trend inference',
                    'tail/capital inference','reinsurance portfolio modelling')
)
fwrite(checklist,file.path(out_dir,'01_ica_methodological_gate.csv'))

cat('\nICA WORKBOOK STRUCTURAL AUDIT COMPLETE\n')
cat('Input:',normalizePath(input_file,winslash='/'),'\n')
cat('MD5:',file_metadata$md5,'\n')
print(inventory)
cat('\nTop candidate header rows (structural, not validated):\n')
print(head(headers,12L))
cat('\nOutputs saved under:',out_dir,'\n')
cat('STOP GATE: event-level parsing, loss normalisation, licensing and\n')
cat('geographical attribution have NOT yet been verified.\n')
cat('No event-level records were exported. No statistical conclusions drawn.\n')
