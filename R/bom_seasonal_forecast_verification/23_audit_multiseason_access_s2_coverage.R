# ============================================================
# 23_audit_multiseason_access_s2_coverage.R
# BoM ACCESS-S2 RAW hindcast multiseason metadata coverage audit
# No remote calls, no forecast downloads, no changes to agriculture.
# Run from australian-climate-extremes repository root.
# Requires: data.table
# ============================================================
suppressPackageStartupMessages(library(data.table))

project <- 'bom_seasonal_forecast_verification'
tab_dir <- file.path('tables', project)
meta_dir <- file.path('metadata', project)
dir.create(tab_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(meta_dir, recursive=TRUE, showWarnings=FALSE)

inventory_file <- file.path(tab_dir,
                            'bom_access_s2_historical_inventory_1981_2018_v1.csv')
if(!file.exists(inventory_file)) stop('Run script 02 first: ',inventory_file)

inv <- fread(inventory_file)
required <- c('product','variable','initialisation_date',
              'member_filename','dataset_path')
if(length(setdiff(required,names(inv))))
  stop('Inventory missing columns: ',paste(setdiff(required,names(inv)),collapse=', '))
inv[,initialisation_date:=as.Date(initialisation_date)]
if(anyNA(inv$initialisation_date)) stop('Unparseable inventory dates')
inv <- inv[product=='raw_model' & variable=='pr',
           .(initialisation_date,member_filename,dataset_path)]
if(anyDuplicated(inv,by=c('initialisation_date','member_filename')))
  stop('Duplicate raw precipitation initialisation/member keys')

# Four initialisation months, three verifying months each.
# The March case is retained as a known reference, not acquired again.
seasons <- data.table(
  origin_month=c(2L,5L,8L,11L),
  origin_label=c('February','May','August','November'),
  target_label=c('March-May','June-August','September-November','December-February'))
years <- 1981:2018
members <- sprintf('e%02d',1:3)

# The seasonal hindcast candidate uses three members on each of nine
# lagged initialisation dates: the first of the month and preceding 8 days.
# This is an archive coverage hypothesis; a separate product-method audit
# is still needed to establish official ensemble equivalence for each season.
expected <- rbindlist(lapply(seq_len(nrow(seasons)),function(s) {
  rbindlist(lapply(years,function(y) {
    origin <- as.Date(sprintf('%04d-%02d-01',y,seasons$origin_month[s]))
    dates <- origin - 8:0
    z <- CJ(initialisation_date=dates,member_filename=members)
    z[,`:=`(origin_year=y,origin_month=seasons$origin_month[s],
            origin_label=seasons$origin_label[s],
            target_label=seasons$target_label[s],
            forecast_origin=origin)]
    z
  }))
}))

# All 27 combinations per origin-year are explicit, including dates
# crossing into the previous calendar month/year.
expected <- merge(expected,inv,
                  by=c('initialisation_date','member_filename'),all.x=TRUE,sort=FALSE)
expected[,listed:=!is.na(dataset_path)]
setorder(expected,origin_month,origin_year,initialisation_date,member_filename)
if(any(expected[, .N,by=.(origin_month,origin_year)]$N!=27L))
  stop('Internal candidate ensemble calendar error')

# Target season months: offset 1,2,3 from forecast origin, potentially
# crossing into the following year (November -> Dec/Jan/Feb).
add_months <- function(date,n) {
  y <- as.integer(format(date,'%Y'))
  m <- as.integer(format(date,'%m'))
  i <- 12L*y+(m-1L)+n
  as.Date(sprintf('%04d-%02d-01',i%/%12L,(i%%12L)+1L))
}
expected[,`:=`(
  target_start=add_months(forecast_origin,1L),
  target_end_month=add_months(forecast_origin,3L))]
# The AGCD observations currently acquired end in December 2018.
expected[,observations_available_in_local_archive:=
           target_end_month<=as.Date('2018-12-01')]

summary <- expected[,.(
  expected_members=.N,
  listed_members=sum(listed),
  missing_members=sum(!listed),
  unique_initialisations=uniqueN(initialisation_date),
  unique_members=uniqueN(member_filename),
  target_start=first(target_start),
  target_end_month=first(target_end_month),
  local_observation_coverage=all(observations_available_in_local_archive),
  complete_27_member_listing=all(listed)),
  by=.(origin_month,origin_label,target_label,origin_year)]
setorder(summary,origin_month,origin_year)
missing <- expected[listed==FALSE,
                    .(origin_year,origin_label,forecast_origin,
                      initialisation_date,member_filename,target_label)]

season_summary <- summary[,.(
  origin_years=.N,
  years_complete=sum(complete_27_member_listing),
  years_incomplete=sum(!complete_27_member_listing),
  listed_members=sum(listed_members),
  expected_members=sum(expected_members),
  complete_and_observed_years=sum(complete_27_member_listing & local_observation_coverage)),
  by=.(origin_month,origin_label,target_label)]
setorder(season_summary,origin_month)

fwrite(summary,file.path(tab_dir,'bom_access_s2_multiseason_annual_coverage_v1.csv'))
fwrite(season_summary,file.path(tab_dir,'bom_access_s2_multiseason_summary_v1.csv'))
fwrite(missing,file.path(tab_dir,'bom_access_s2_multiseason_missing_members_v1.csv'))
# Full manifest is small (~4104 rows), useful for future resumable acquisition.
fwrite(expected,file.path(tab_dir,'bom_access_s2_multiseason_candidate_manifest_v1.csv'))

# Interactions are a prespecified research question, not something to
# conclude from 23 March cases. Expanded seasons increase observations,
# but ENSO/IOD/SAM and successive seasons remain temporally dependent.
interaction_plan <- data.table(
  term=c('ENSO x IOD','ENSO x SAM','IOD x SAM','ENSO x IOD x SAM'),
  priority=c('primary','primary','secondary','deferred'),
  hypothesis=c(
    'Pacific and Indian Ocean anomalies may jointly modify rainfall predictability',
    'ENSO influence may vary with Southern Annular Mode state',
    'Indian Ocean influence may vary with annular circulation',
    'Three-way interactions require substantially more independent cases'),
  method=c(
    'Continuous centred indices, shrinkage, season-specific interaction',
    'Continuous centred indices, shrinkage, season-specific interaction',
    'Exploratory only, after primary terms',
    'Not fitted in initial multiseason analysis'),
  safeguard=c(
    'Assess out-of-sample predictive improvement over main-effects model',
    'Use year/season-block uncertainty and spatial multiplicity controls',
    'Report effective sample size and sensitivity to index definitions',
    'Do not infer significance from sparse regime combinations')
)
fwrite(interaction_plan,file.path(meta_dir,
                                  'bom_access_s2_climate_driver_interaction_analysis_plan_v1.csv'))

cat('\nACCESS-S2 MULTISEASON COVERAGE AUDIT COMPLETE\n')
print(season_summary)
cat('\nMissing candidate member listings:',nrow(missing),'\n')
cat('Expected candidate records:',nrow(expected),'\n')
cat('NOTE: File listings are not NetCDF content/valid-time verification.\n')
cat('NOTE: November 2018 targets Dec 2018-Feb 2019, outside the current AGCD archive.\n')
cat('NOTE: ENSO-IOD-SAM interactions are explicitly retained for later testing.\n')
cat('No bulk acquisition or statistical interaction model performed.\n')
