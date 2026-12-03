# Tropical carbon losses in strong El Niño years and limits of carbon credit buffers

Data and code for the study by Haidi Yang, Masoud Rostami, Bijan Fallah and Li-Yun Fu. The results and figure specifications correspond to the authors’ 26 November 2026 archive.

Start with [the figure source data](data/Source_Data_Figures.xlsx). Its 24 data sheets cover Figures 1–9 and Table 1. The [methods summary](METHODS.md) describes the event windows, model comparisons and forecast verification rule. The companion [land-carbon repayment repository](https://github.com/UPC-HDYang/enso-land-carbon-repayment) contains the analyses of carbon uptake following El Niño.

## Reproduce the study values and figures

Run these commands at the repository root using Python 3.12. `ms_values.py` reads the archived results, checks the cross-product and post hoc comparisons, and prints selected values. Figure scripts save PDF and PNG files.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python manuscript/scripts/ms_values.py
python manuscript/scripts/ms_redraw_main.py --figures 1 3 4 5 6 7 8 9 --output reproduced/figures
python manuscript/scripts/ms_redraw_si.py --output reproduced/supplementary_figures
```

To regenerate the workbook in a separate output folder, run the following after the figure commands.

```sh
python -c "import sys; sys.path.insert(0,'manuscript/scripts'); from ms_source_figures import write; write('reproduced/Source_Data_Figures.xlsx')"
```

### Figure 2

The [reference figure](reference_figures/Fig2_regional.pdf) and its regional medians and product-level estimates are available in this repository. The original map uses a 0.5° fractional land mask to set the opacity of coastal cells. Obtain the original derived file `land_sea_mask_0.5deg.nc` from the study authors and set `ENSO_LAND_MASK` to its path. The data archive identifies `global-land-mask` as the upstream source. Its exact derived file has SHA-256 `24c24bd5a398ff668fad264897d2abeb129a07ebaeab69c201a365913956413d`. Redistribution terms for this derived file were unconfirmed. The plotting script verifies the checksum before drawing.

```sh
ENSO_LAND_MASK=/path/to/land_sea_mask_0.5deg.nc python manuscript/scripts/ms_redraw_main.py --figures 2 --output reproduced/figures
```

## Recompute two analyses from the distributed data

```sh
python code/r3_buffer_risk.py
python code/r3_posthoc_13.py
```

The first command simulates 30-year buffer losses using the archived event-frequency and loss distributions. The second recomputes the net buffer comparison, peat-fire policy detection limits, leave-one-event-out forecast residuals and two fire-window comparisons. Both write JSON under `reproduced/` and preserve existing output files. The regional, global and fire quantities used from the companion paper are distributed as field-level extracts, with [original and extract digests](manuscript_repay/source_data/ORIGINS.tsv).

## Files and provenance

| Path | Contents |
| --- | --- |
| `report_20261106/source_data/` | The 39 result objects used for the global budget, regional inversions, drivers, forecast, fire and credit-buffer analyses. `raw/` contains the historical NOAA CO₂ and ONI series used for plotting. |
| `manuscript/source_data_posthoc/` | Three additional result objects for the alternative fire partition, regression uncertainty and buffer/fire comparisons. |
| `processed/repay/` | Derived monthly GFED4.1s regional fire carbon series, including the 2017–2025 beta classes. |
| `manuscript/external/`, `figstyle/data/` | Map inputs, country credit aggregates, cited external values and relief background. |
| `code/`, `planb/` | Statistical analyses and inversion diagnostics. Some original analyses need full upstream inputs or model run directories. |
| `data/` | Source workbook, TCCON site/file identifiers and available data DOIs, original supplementary input checksums, and a raw-file manifest for the loaders. |
| `INPUTS.tsv` | Historical input names and checksums with provider, retrieval location, dependent analyses and any corresponding repository copy. `release copy or extract` indicates different bytes from the original input. |
| `PROTOCOLS.tsv` | Recorded SHA-256 digests for the 28 original design documents and addenda. |

To rerun a raw-data analysis, use `INPUTS.tsv` to identify the pinned inputs it reads and verify their SHA-256. Place provider files under `data/raw/` following the paths in the inventory. An up-to-date file served at a provider URL can differ from the recorded historical version. The original study additionally used GEOS-Chem run directories, auxiliary fields, project-specific model utilities and original protocol documents. Analyses that read these require a matching local installation. Set `GCB2D_ROOT` to its root and, when needed, `NETCDF_LIBRARY` to your local libnetcdf shared library. Obtain ObsPack, OCO-2 MIP, TCCON and other upstream products from the providers under their terms.

`SHA256SUMS` verifies the public release. The `PROVENANCE.csv` files relate archived results to the public JSON copies. Historical checksums embedded in results refer to the original inputs and scripts. Public copies use portable paths and the public raw-data readers locate their inputs relative to the repository. The methods summary describes how optional original protocols can be checked.

```sh
shasum -a 256 -c SHA256SUMS
```

[Software licence](LICENSE) · [Data licences and attribution](LICENSE-DATA.md)
