# GISTEMP to GAUL: country temperature change workflow

Standalone Python workflow that sources the latest NASA GISS Surface Temperature Analysis (GISTEMP v4), aggregates it to FAO GAUL administrative units, and runs a first tier of automated quality control. It is independent of the crop-warming (spiral and stripe) analysis and is intended for operational use by FAO.

Status: draft v0.1.0 for discussion (covers the basic framework of Activities 1 to 3 and the first part of Activity 4).

## Quick start

```bash
conda env create -f environment.yml
conda activate gistemp-gaul

# put all GAUL shapefile parts (.shp .shx .dbf .prj .cpg) in data/
python gistemp_to_gaul.py --boundaries data/GAUL_2024_L1.shp

# optional: also admin-1 outputs, or the 1200 km land-ocean product
python gistemp_to_gaul.py --boundaries data/GAUL_2024_L1.shp --levels admin0 admin1
python gistemp_to_gaul.py --boundaries data/GAUL_2024_L1.shp --dataset gistemp1200

# test on synthetic data with known answers (offline, about 30 s)
python tests/test_synthetic.py
```

All parameters live in one `Config` class at the top of the script. They can be set in a JSON file (`--config`, see `config_default.json`) or individually with `--set name=value`. Nothing in the code needs to change to use a new GISTEMP file, a new GAUL version or another boundary layer with different field names.

## Files

| File | Purpose |
|---|---|
| `gistemp_to_gaul.py` | The complete workflow (single file, documented section by section) |
| `config_default.json` | All parameters with their default values |
| `environment.yml`, `requirements.txt` | Software environment (conda or pip) |
| `tests/test_synthetic.py` | End-to-end test on synthetic inputs; also serves as sample data generator |

## Inputs

**Temperature.** GISTEMP v4 gridded monthly anomalies on a regular 2° × 2° grid, relative to 1951–1980, downloaded automatically from NASA GISS and cached in `data/` (re-downloaded when older than `max_cache_age_days`, default 7). Two products are registered:

* `gistemp250` (default): surface air temperature over land only, 250 km smoothing, `gistemp250_GHCNv4.nc.gz`.
* `gistemp1200`: Land-Ocean Temperature Index, 1200 km smoothing, `gistemp1200_GHCNv4_ERSSTv5.nc.gz` (the product used in the crop-warming notebook).

The land-only 250 km product is the default because FAO's published methodology for the FAOSTAT Temperature change on land domain describes a 250 km, land-only GISTEMP grid aggregated to GAUL. Whether FAO uses exactly this public file or a version prepared specially by GISS still needs to be confirmed. Any other URL or local file can be used with `gistemp_url` or `--gistemp-file`.

**Boundaries.** Default: GAUL 2024 level 1. Admin-1 units tile their country, so country (admin-0) statistics are built by summing admin-1 weights; no separate country file or geometric dissolve is needed. Units are keyed on `gaul0_code`, not ISO3, because ISO3 is not unique in GAUL 2024 (for example AUS covers both Australia and Ashmore and Cartier Islands, and xUK covers Akrotiri and Dekelia). Field names are parameters, so other layers work too.

## Method

1. **Download and verify.** Files are fetched with retries, written atomically, and identified by SHA-256 checksum. If the download fails but an older cached copy exists, it is used and the report says so prominently.
2. **Standardise the grid.** Longitudes are converted to −180…180, latitudes sorted south to north, the grid checked for regular global spacing, and the time axis made gap-free (whole calendar years; months not yet published are kept separate from genuinely missing data).
3. **Area weights.** For every boundary feature the fraction of each grid cell inside it is computed. Cells that are clearly entirely inside or outside are classified directly; cells crossed by a border are sampled with 10 × 10 points per cell (0.2° spacing, cosine-latitude weighted). Weights equal fraction × exact spherical cell area. Features smaller than the sampling resolution (small islands) are assigned to the cell containing them and flagged `SUBGRID_UNIT`. Weights are cached, so they are recomputed only when the boundary file or grid changes. On the full GAUL 2024 level-1 layer (3,110 features, 28 million vertices, 451 MB) the weights take about 30 seconds and a complete run about 1.5 minutes.
4. **Aggregation.** Each unit value is the area-weighted mean of the cells **that have data** in that month. Missing cells are excluded, not treated as a zero anomaly. The share of the unit's area with data (`coverage`) is reported; values with coverage below 0.5 are withheld.
5. **Periods.** Monthly values; seasons DJF, MAM, JJA, SON (DJF of year Y includes December of Y−1, following the GISS convention); meteorological year (December to November); calendar year. Seasons need all 3 months; years need 12 months (configurable).
6. **Baseline statistics.** Mean and standard deviation over 1951–1980 per unit and period (at least 20 valid years). Because GISTEMP is already expressed relative to 1951–1980, the baseline mean of a unit series should be close to zero; larger offsets indicate changing data coverage and are reported in the QC. Optional `rebaseline=true` re-centres each unit on its own baseline.

## Quality control (tier 1)

| Check | Level | Default rule |
|---|---|---|
| Grid structure | grid | regular 2° global grid, strictly increasing time, internal gaps counted, magnitudes above 20 °C flagged as implausible |
| Missing data | grid | valid cells per month over all cells inside any unit; latest month flagged if more than 5 percentage points less complete than the median of the previous 12 months (incomplete update) |
| Missing data | unit | first year with a value, missing months since 1951, mean coverage, units never having data |
| Outside historical range | cell and unit | leave-one-out: a value is flagged when it exceeds all other values for that cell (or unit) and calendar month by more than 0.5 °C, or lies below all others by more than 0.5 °C; at least 30 years of record |
| Neighbour disagreement | cell | difference to the median of the valid neighbouring cells (8-cell neighbourhood) above 2 °C, with at least 3 valid neighbours |
| Propagation to units | unit | `FLAGGED_CELLS` when flagged cells make up at least 10% of the unit's valid area in a month |
| Boundary layer | boundaries | empty geometries, invalid coordinates, duplicate codes, codes with several names or ISO3s, shared ISO3s, overlaps (cell fractions summing above 1.02), sub-grid features |

Every threshold is a parameter. The defaults are starting points to be tuned with FAO, not established standards. Two points to keep in mind when reading flags: under ongoing warming, recent record highs are expected, so a range flag means "review", not "error"; and the 1200 km product is strongly smoothed, so the neighbour check is expected to fire less often on it than on the 250 km land product.

## Outputs

Written to `outputs/<dataset>__<boundary name>/`:

| File | Content |
|---|---|
| `temperature_change_admin0_long.csv` | one row per country × year × period: value (°C), coverage, `qc_flags` |
| `temperature_change_admin0_meteorological_year_wide.csv` | countries × years, for quick inspection |
| `baseline_statistics_admin0.csv` | 1951–1980 mean and standard deviation per country and period |
| `units_admin0.csv`, `weights_admin0.csv.gz` | unit attributes, grid area, and the exact weights used |
| `qc_report.md`, `qc_summary.json` | human-readable and machine-readable QC summaries |
| `qc_*.csv` | detailed QC tables (missing by month, per-unit, cell flags, overlaps) |
| `map_boundaries_admin0.png` | the boundary layer, countries distinguished by colour |
| `map_admin0_met_year_<year>.png` | latest complete meteorological year by country |
| `map_qc_neighbour_flag_frequency.png` | where neighbour flags concentrate |
| `provenance.json`, `run.log` | inputs, URLs, checksums, parameters, library versions, timings |

The same files appear for `admin1` when requested. `qc_summary.json` is designed so that runs with different settings (other GISTEMP product, other GAUL version, other thresholds) can be compared automatically, which is the basis for the comparison scripts in Activity 4.

## Dependencies

numpy, pandas, matplotlib, and xarray with the netCDF4 engine. Shapefiles are read with a small built-in reader, so GDAL and geopandas are not required; if geopandas is installed, other vector formats such as GeoPackage are accepted too. Maps use plain matplotlib (no cartopy). No other project data is used.

## Decisions to confirm with FAO

1. **GISTEMP product.** Public `gistemp250_GHCNv4` (current default), a GISS file prepared for FAO, or the 1200 km land-ocean product.
2. **Missing data.** Is the 0.5 minimum coverage acceptable, and should low-coverage values be withheld or published with a flag? How should values be mapped to FAOSTAT observation-status flags?
3. **Baseline statistics.** Confirm the definition of the published standard deviation (sample vs population, per period over 1951–1980).
4. **Codes.** FAOSTAT area codes differ from GAUL codes. A GAUL-to-FAOSTAT concordance can be joined through `crosswalk_csv`; FAO would need to supply the table. Treatment of disputed and special areas (21 x-coded GAUL units) and of historical entities (for example the former USSR and Sudan) also needs agreement.
5. **Regional aggregates.** FAO computes regions from country values weighted by FAOSTAT country area, which requires FAOSTAT land-area data; not yet included.
6. **QC thresholds** and which additional QC metrics FAO wants.

## Checks on the real GAUL 2024 layer

The full workflow was run on GAUL 2024 level 1 with synthetic temperatures (no network access in the development environment). Country areas on the 2° grid match reference areas closely: Brazil +0.4%, Australia +0.1%, Argentina +0.1%, Germany −0.1%, Indonesia −0.4%, Canada −0.6%, Russian Federation −1.1%, Egypt −1.8%. Larger differences have known causes: GAUL codes French overseas departments separately from France, and Jammu and Kashmir and Arunachal Pradesh separately from India; reference figures for the USA include inland and coastal waters. Total mapped area is 147.5 million km², close to Earth's land area including Antarctica. Boundary QC: no duplicate codes, one cell with a 2% overlap (Moldova/Ukraine border, negligible), and 48 of 272 admin-0 units (mostly small island states and territories) smaller than the sampling resolution and flagged `SUBGRID_UNIT`.

## Known limitations

* The xarray/netCDF4 reading path and the live download could not be exercised in the development environment (no network); the synthetic test covers the classic-netCDF path and everything downstream. The first real run should be checked against a few published FAOSTAT country values.
* At 2° resolution, many small countries and most admin-1 units are represented by one or a few cells. Admin-1 output is therefore off by default.
* Boundaries are applied to all years (current GAUL borders for the full record).
