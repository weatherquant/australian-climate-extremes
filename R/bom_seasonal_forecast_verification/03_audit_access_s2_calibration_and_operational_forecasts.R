# ============================================================
# 03_audit_access_s2_calibration_and_operational_forecasts.R
# Bureau of Meteorology seasonal forecast verification
# Documentary and local metadata audit; NO gridded downloads.
# Run from australian-climate-extremes repository root.
# Required package: data.table
# ============================================================

if (!requireNamespace('data.table', quietly=TRUE))
  stop('Install data.table first: install.packages("data.table")')
suppressPackageStartupMessages(library(data.table))

project <- 'bom_seasonal_forecast_verification'
table_dir <- file.path('tables',project)
meta_dir <- file.path('metadata',project)
dir.create(table_dir,recursive=TRUE,showWarnings=FALSE)
dir.create(meta_dir,recursive=TRUE,showWarnings=FALSE)

# Documentary evidence reviewed when preparing this audit. These records
# describe WHAT a source establishes; they do not infer missing methodology.
sources <- data.table(
  source_id=c('NCI_DATASET','NCI_ARCHIVE','BOM_SYSTEM','BOM_MODEL','WEDD2022','BOM_OUTLOOK'),
  publisher=c('Bureau of Meteorology / NCI','NCI','Bureau of Meteorology',
              'Bureau of Meteorology','Wedd et al. (2022)','Bureau of Meteorology'),
  title=c('Seasonal Prediction ACCESS-S2 Hindcast (1981-2018)',
          'Bureau of Meteorology ACCESS-S2 (ux62)',
          'ACCESS-S climate forecast system',
          'The model',
          'ACCESS-S2: the upgraded Bureau of Meteorology multi-week to seasonal prediction system',
          'Producing long-range forecasts'),
  url=c('https://doi.org/10.25914/60627ad0ba3ee',
        'https://opus.nci.org.au/spaces/NDP/pages/145883282/Bureau+of+Meteorology+ACCESS-S2+ux62',
        'https://www.bom.gov.au/government-and-industry/research-and-development/research-and-development-projects/access-s-climate-forecast-system',
        'https://www.bom.gov.au/climate/ahead/about/model/access.html',
        'https://doi.org/10.1071/ES22026',
        'https://www.bom.gov.au/resources/learn-and-explore/climate-knowledge-centre/producing-long-range-forecasts'),
  source_type=c('dataset metadata','archive documentation','official system documentation',
                'official model documentation','peer-reviewed article','official public guidance'),
  stringsAsFactors=FALSE
)

# Evidence levels: 'documented' means explicitly supported by named source;
# 'unverified' is NOT evidence that a procedure was absent.
claims <- data.table(
  claim_id=c('HC_PERIOD','HC_DESIGN','CAL_METHOD','CAL_CV','CAL_TRAIN','OP_START',
             'HIST_OPERATIONAL','REALTIME_SIZE','HC_REALTIME_MATCH','RAW_CAL_COMPARABLE',
             'DRIVER_ARCHIVE','PUBLIC_SKILL'),
  topic=c('hindcast coverage','hindcast ensemble','calibration method',
          'calibration cross-validation','calibration training exclusions',
          'operational ACCESS-S2 start','historical operational vintages',
          'operational ensemble size','hindcast versus issued outlooks',
          'raw/calibrated comparison','ENSO/IOD/SAM forecast inputs',
          'public skill information'),
  status=c('documented','documented','documented','unverified','unverified',
           'documented','unverified','documented','unverified','unverified',
           'unverified','documented'),
  finding=c(
    'ACCESS-S2 retrospective hindcast archive covers 1981-2018.',
    'Seasonal lagged hindcast is 27 members from 9 start dates with 3 members each.',
    'Dataset description identifies quantile-quantile matching for calibrated 5 km products.',
    'No explicit exclusion of the verifying year established from sources reviewed.',
    'Calibration training windows, future-year use, and fold design not established.',
    'Bureau states ACCESS-S2 began producing operational seasonal outlooks in October 2021.',
    'An issue-date archive of what users actually saw has not been located or verified.',
    'Bureau describes current long-range forecasts using a 99-member ensemble.',
    'The 27-member hindcast is not automatically equivalent to the issued 99-member product.',
    'Variable definitions, time aggregation and grids must be checked before paired comparison.',
    'Need forecast SST and/or circulation fields, index definitions and observed indices.',
    'Bureau publishes explanatory information about forecast accuracy; not a substitute for casewise verification.'
  ),
  source_id=c('NCI_DATASET','NCI_ARCHIVE','NCI_DATASET',NA,NA,'BOM_SYSTEM',
              NA,'BOM_OUTLOOK',NA,NA,NA,'BOM_OUTLOOK'),
  decision=c('retain','retain','retain','BLOCK_STRICT_PREQUENTIAL',
             'BLOCK_STRICT_PREQUENTIAL','retain','BLOCK_OPERATIONAL_VALUE',
             'retain','BLOCK_EQUIVALENCE','CHECK_METADATA','DEFER_DRIVER_TEST',
             'REFERENCE_ONLY'),
  stringsAsFactors=FALSE
)

questions <- data.table(
  priority=c(1L,1L,1L,2L,2L,2L,3L,3L),
  question=c(
    'Was each verifying year excluded when calibrating its ACCESS-S2 hindcast?',
    'Which years and observational data were used for each quantile-mapping fit?',
    'Can cross-validated calibrated hindcasts or calibration folds be obtained?',
    'What exactly was issued to users at each operational forecast date?',
    'Which forecast version, ensemble size, postprocessing and lead definition were issued?',
    'Can raw and calibrated hindcasts be paired on identical members and valid months?',
    'Which historical forecast SST and circulation fields support ENSO, IOD and SAM indices?',
    'What gridded observation product and version should define verification truth?'
  ),
  required_evidence=c(
    'Bureau methodology or calibration code with explicit held-out-year rules',
    'Training-period table, observation source/version and fold definitions',
    'Published cross-validated products or reproducible calibration code',
    'Dated operational forecast products and their availability timestamps',
    'Versioned operational product specification',
    'Matched NetCDF variable/time/grid metadata and member-key audit',
    'Forecast ocean/atmosphere product catalogue and index definitions',
    'Documented national observation grid, temporal coverage and revisions'
  ),
  status='OPEN'
)

# Incorporate the successful script 02 catalogue audit, without assuming
# catalogue success proves cross-validation or operational issuance.
coverage_path <- file.path(table_dir,'bom_access_s2_product_coverage_v1.csv')
comparison_path <- file.path(table_dir,'bom_access_s2_raw_calibrated_comparison_v1.csv')
catalogue_path <- file.path(table_dir,'bom_access_s2_historical_catalog_audit_v1.csv')
local_inputs <- data.table(file=c(coverage_path,comparison_path,catalogue_path),
                           present=file.exists(c(coverage_path,comparison_path,catalogue_path)))
coverage <- if(file.exists(coverage_path)) fread(coverage_path) else data.table()
comparison <- if(file.exists(comparison_path)) fread(comparison_path) else data.table()
catalogue <- if(file.exists(catalogue_path)) fread(catalogue_path) else data.table()
if(nrow(coverage) && all(c('product','variable','years') %in% names(coverage))) {
  if(any(coverage$years!=38L)) warning('Some listed product/variable combinations have fewer than 38 years')
}
if(nrow(catalogue) && 'status' %in% names(catalogue) && any(catalogue$status!='ok'))
  warning('Some script 02 catalogues failed; inventory may be incomplete')

# Design gate: do not silently upgrade retrospective hindcasts to a
# genuinely out-of-sample or operational verification claim.
gates <- data.table(
  gate=c('metadata_inventory','calibration_independence',
         'operational_vintage_equivalence','driver_forecast_availability',
         'observational_reference'),
  status=c(if(nrow(coverage)>0 && nrow(comparison)>0) 'LOCAL_AUDIT_PRESENT' else 'INCOMPLETE',
           'UNRESOLVED','UNRESOLVED','UNRESOLVED','UNRESOLVED'),
  permitted_claim=c(
    'Listed archive availability only',
    'No strict out-of-sample calibrated skill claim',
    'No historical user-facing forecast or realised decision-value claim',
    'No attribution of rainfall forecast failures to driver forecast errors',
    'No final continental verification scores until reference selected'
  )
)

fwrite(sources,file.path(meta_dir,'bom_access_s2_documentary_sources_v1.csv'))
fwrite(claims,file.path(meta_dir,'bom_access_s2_evidence_register_v1.csv'))
fwrite(questions,file.path(meta_dir,'bom_access_s2_open_methodology_questions_v1.csv'))
fwrite(gates,file.path(meta_dir,'bom_access_s2_verification_gates_v1.csv'))
fwrite(local_inputs,file.path(table_dir,'bom_access_s2_local_audit_inputs_v1.csv'))

cat('\nBOM ACCESS-S2 CALIBRATION AND OPERATIONAL AUDIT COMPLETE\n')
cat('Documented claims:',sum(claims$status=='documented'),
    '| Unverified claims:',sum(claims$status=='unverified'),'\n')
cat('Local script 02 coverage:',nrow(coverage),'product-variable rows\n')
cat('Local raw/calibrated comparison:',nrow(comparison),'rows\n')
cat('\nVerification gates:\n')
print(gates)
cat('\nPriority 1 questions:\n')
print(questions[priority==1L,.(question,status)])
cat('\nNo gridded data downloaded. No calibration independence inferred.\n')
