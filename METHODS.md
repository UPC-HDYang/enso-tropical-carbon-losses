# Methods and analysis record

## Global carbon budget and regional estimates

The analysis compares strong El Niño events using a common event definition. A strong event reaches a peak Oceanic Niño Index of at least +1.5 °C. Global budget anomalies are summed for the event onset calendar year and the following year relative to trends fitted to ENSO-neutral years. The regional inversion analyses use a July–June window and product-specific baselines. The `r1r2_global`, `r1_regional_products` and `r1_process_split` result files record the global terms, individual products, windows and region-level values.

The prespecified regional agreement criterion tests whether at least 80% of the available products, with at least three products, give a tropical land source anomaly in each event. Regional rankings and comparisons of spatial patterns are descriptive. Regional fire and non-fire results subtract the GFED fire anomaly from each inversion estimate over the matching window and baseline. Addendum 14 repeats the partition with GFED4.1s. The companion archive supplies the generating code for the derived GFED regional series.

## Satellite sensitivity and forecast

The tropical Asian sensitivity test compares estimates from all OCO-2 observations against estimates that omit ocean-glint soundings over the tropical Indian Ocean. The original design specifies a difference below half the magnitude of the event anomaly for the robustness test. The archived checks and holdout diagnostics record year-specific coverage and verification outcomes.

The forecast uses emissions and lagged Niño-3.4. The models were evaluated by holding out entire events. The 2027 forecast was frozen on 6 November 2026. Its verification uses NOAA’s subsequently published annual global CO₂ growth rate. A value inside the 80% interval is consistent with the forecast, and one outside the 95% interval fails the stated rule. The frozen prediction and interval endpoints are recorded in `report_20261106/source_data/r2_forecast_2027.json`.

## Credit-buffer comparisons and later analyses

The buffer comparison expresses event losses as a share of a 30-year land sink and compares those shares to credit-buffer reserves. The country exposure analysis weights regional carbon responses by credit issuance. These geographical aggregates describe shared exposure across countries. They do not measure a project-level reversal. The probability calculations were added after the original buffer comparison. Addenda 13–15 describe later analyses including net losses after repayment, detection limits, alternate fire data and regression uncertainty. Post hoc result objects retain their design labels.

## Original protocol record

`PROTOCOLS.tsv` records the SHA-256 of each original scientific protocol. These are authors’ frozen design and amendment records; this release makes no claim of independent registry timestamps. The internal working copies contain operational and correspondence details. An author-supplied original can be checked against the corresponding archived digest. One protocol filename uses the public alias `SERVER` for a machine label; the original file bytes supply the recorded digest. For `ms_values.py`, place originals in `docs/` using their listed basenames to perform the optional byte check. Without these optional originals the script reads archival digest values and checks the released results and their reported numerical relationships. Several original raw-data scripts require matching protocol files explicitly.
