# Bureau of Meteorology seasonal forecast verification

Independent research stream within `australian-climate-extremes`.

## Scope
Verify Bureau of Meteorology ACCESS-S2 seasonal outlooks and retrospective hindcasts across Australia: spatial skill, season/lead dependence, reliability, and possible relationships to ENSO, IOD and SAM. Distinguish operational issued outlooks from hindcasts and verify calibration independence before interpreting out-of-sample skill.

## Layout
- `R/bom_seasonal_forecast_verification/`: scripts beginning with `01_` (independent numbering)
- `analysis/bom_seasonal_forecast_verification/`: Quarto reports
- `data-raw/bom_seasonal_forecast_verification/`: source data and metadata (large data stay local)
- `tables/bom_seasonal_forecast_verification/`: audit and verification tables
- `figures/bom_seasonal_forecast_verification/`: maps and plots
- `metadata/bom_seasonal_forecast_verification/`: provenance, dataset contracts and checksums

## Reuse policy
Original agricultural research remains unchanged. Reuse existing acquisition utilities or observational products only with explicit source/version/coordinate/time metadata. Prefer referencing existing local data in read-only mode rather than copying large archives. If a frozen independent copy is required, record its checksum and origin. No automatic data transfer is performed by this scaffold.

## First milestone
01: audit Bureau ACCESS-S2 archive coverage, calibrated hindcast cross-validation, issue dates, variables, and observational reference candidates. No bulk acquisition until the data contract is validated.
