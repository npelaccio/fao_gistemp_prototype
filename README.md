# GISTEMP to GAUL: country temperature change workflow (v0.2.0)

Python workflow that turns NASA GISS Surface Temperature Analysis (GISTEMP v4) gridded monthly
anomalies into country values for the FAOSTAT *Temperature change on land* domain, with
automated quality control and full provenance. Prepared by NASA GISS / Columbia (CCSR) for FAO.

One code base runs both

* **configuration A**, which reproduces the current operational GISS-to-FAO method
  (`read_binary.py`) **exactly**: all 277 delivered files byte-identical, and
* **configuration C**, the improved method (GAUL 2024 polygons, area-fraction weights,
  exact cell areas),

and `reconcile.py` quantifies, country by country, how much each step from A to C changes the
published values.

### Results (November 2026, GISS binary January 1880 to December 2025)

| Step | Countries compared | mean abs metANN diff > 0.05 degC | > 0.1 | > 0.2 | median | max |
|---|---|---|---|---|---|---|
| A = GISS delivery | 277 files, 687,514 values | **0 differences, 277 files byte-identical** | | | | |
| A -> B (GAUL 2015 mask -> GAUL 2024 polygons) | 253 | 2 | 0 | 0 | 0.004 | 0.065 (Portugal: Azores and Madeira added) |
| B -> C (full cell -> area fraction, legacy -> exact weights) | 252 | 15 | 2 | 0 | 0.011 | 0.114 (Ascension / St Helena) |
| A -> C (total) | 251 | 12 | 2 | 0 | 0.012 | 0.122 |
| C -> C_2deg (public 2-degree file instead of the 0.5-degree binary) | 252 | 134 | 67 | 10 | 0.053 | 0.376 |

Period 1961-2025. The latitude-weight change alone is negligible (max 0.005 degC). Trend
differences A -> C are at most 0.04 degC per decade. The largest B -> C changes are small island
states and territories, where the full-cell rule counts mostly-sea cells in full (area inflation
16x to 700x), plus Yemen, Ecuador, Taiwan, Greece, Croatia (coastal and shared border cells).
Details: `reports/reconciliation_report.md`.


## Quick start

```bash
conda env create -f environment.yml      # or: pip install -r requirements.txt
conda activate gistemp-gaul

# 1. paths of the input files on this machine (edit once)
#    config_paths.json: BINARY, MASK, GAUL2024_SHP, MAPPING, ...

# 2. crosswalk GAUL 2015 -> GAUL 2024 -> FAOSTAT (about 1 min; cached)
python crosswalk.py

# 3. reconciliation A -> B -> C (about 10 min; re-uses unchanged runs)
python reconcile.py --with-2deg

# 4. one configuration on its own
python reconcile.py --write-configs configs          # writes configs/A.json, B.json, C.json, ...
python gistemp_to_gaul.py --config configs/C.json     # the prototype
python gistemp_to_gaul.py --config configs/A.json     # the GISS setup

# revision check of two deliveries (default: GISS's 2025 vs 2024 delivery)
python revision_check.py

# tests
python tests/test_synthetic.py     # 20 end-to-end checks of v0.1 (about 1 min)
python tests/test_v02.py           # v0.2 features (about 2 min; [real] tests use config_paths.json)
```

Every parameter is a field of the `Config` class in `gistemp_to_gaul.py` and can be set in a
JSON file (`--config`) or with `--set name=value` (value parsed as JSON when possible).
No path is hard-coded: scripts read `config_paths.json`, the workflow reads its Config.

## Files

| File | Purpose |
|---|---|
| `gistemp_to_gaul.py` | the workflow (readers, weights, aggregation, periods, QC, outputs) |
| `reproduce_giss_fao.py` | fast re-implementation of GISS's `read_binary.py`; ground truth for configuration A; its `load_grid_data` (safe unpickling) and `giss_table` (period rules) are reused |
| `crosswalk.py` | GAUL 2015 -> GAUL 2024 -> FAOSTAT crosswalk and review list |
| `reconcile.py` | runs A, B, C, C_legacy, C_2deg and writes the reconciliation report |
| `revision_check.py` | compares two GISS-format deliveries |
| `config_paths.json` | input paths on this machine |
| `config_default.json` | every Config setting with its default (prototype method) plus the GAUL 2024 crosswalk join |
| `configs/*.json` | the reconciliation configurations (written by `reconcile.py --write-configs`) |
| `reports/` | crosswalk, review list, reconciliation, revision check (committed) |
| `outputs/` | run outputs (not committed; re-created by the scripts) |
| `cache/` | cached weights and crosswalk rasters (not committed) |
| `tests/` | `test_synthetic.py` (v0.1), `test_v02.py` (v0.2) |

## What the workflow does

1. **Temperature input.** Either the GISS 0.5-degree binary used for the FAO deliveries
   (`gistemp_format = giss_binary`; GISTEMP 250 km smoothing, land only despite its name
   `out_data_ghcnv4_ersstv5.250`) or the public 2-degree netCDF (`netcdf`, downloaded and cached
   when no file is given). The binary is memory-mapped and validated (record length markers,
   number of months from the file size, first and last month names from the record titles,
   `9999.0` = missing; row 0 = southernmost band, column 0 = 180W). It is never loaded whole.
2. **Units and weights.** Either polygons (`boundary_source = shapefile`, default GAUL 2024 level 1,
   keyed on `gaul0_code` because ISO3 is not unique) or the GISS country mask
   (`giss_mask`: `grid_data.npy`, GAUL 2015 codes present in each 0.5-degree cell).
   For polygons the fraction of each cell inside each feature is computed by scanline
   rasterisation on `subsample x subsample` points per cell (0.05 degree on the 0.5-degree grid),
   cos-latitude weighted; features too small for any sample point are assigned to their cell
   (`SUBGRID_UNIT`). Weight of a cell for a unit:

   | border_rule | lat_weights | weight |
   |---|---|---|
   | `area_fraction` | `exact_area` | fraction x spherical cell area (prototype) |
   | `full_cell` | `legacy_giss` | 1 x `round(abs(cos(0.017453292 (lat + 0.25))), 4)` (GISS) |

   With `full_cell` a cell counts for every unit it touches: area fraction > 0 or a polygon vertex
   strictly inside the cell (so thin slivers are not missed).
3. **Aggregation.** One streaming pass keeps only the cells that belong to a unit. Per month,
   value = sum(w x T) / sum(w) over the unit's cells **with data** (missing cells are excluded,
   not counted as zero); `coverage` = share of the unit's weight with data. By default a value is
   produced whenever any cell has data (`min_valid_coverage = 0`, as GISS does); coverage and
   `coverage_tier` are reported for every value.
4. **Periods** (`period_rules = giss`, default; identical to `read_binary.py`). Months rounded to
   3 decimals; seasons DJF (with the previous December), MAM, JJA, SON = mean of the available
   months if at most 1 of 3 is missing; `metANN` (meteorological year Dec-Nov) = mean of the 4
   seasons if at most 1 is missing; all rounded to 3 decimals. **Calendar year** (not produced by
   GISS) = mean of the 12 rounded months when all 12 are present, rounded to 3 decimals.
   Coverage of a period = mean monthly coverage over its months (a missing month counts 0).
   Periods that end after the last published month are not reported. `period_rules = strict`
   keeps the v0.1 rules (seasons need 3 months, years 12).
5. **QC** (section below), outputs, maps, QC report, provenance.

## The three configurations

| | temperature | boundaries | border rule | weights | role |
|---|---|---|---|---|---|
| **A** | GISS binary | `giss_mask` (GAUL 2015) | `full_cell` | `legacy_giss` | current GISS method; must equal the delivery |
| **B** | GISS binary | GAUL 2024 polygons | `full_cell` | `legacy_giss` | isolates the boundary update |
| **C** | GISS binary | GAUL 2024 polygons | `area_fraction` | `exact_area` | prototype; B -> C isolates the border rule |
| C_legacy | GISS binary | GAUL 2024 polygons | `area_fraction` | `legacy_giss` | confirms the weight change is negligible |
| C_2deg | public 2-degree netCDF | GAUL 2024 polygons | `area_fraction` | `exact_area` | how much the 0.5-degree input matters |

All use `period_rules = giss` and no coverage threshold. Run each with
`python gistemp_to_gaul.py --config configs/<name>.json` after `reconcile.py --write-configs configs`,
or all of them with `python reconcile.py`. A writes GISS-format files named by GAUL 2015 code
(`giss_csv_key = gaul2015`, placeholders `0.csv` and `32.csv` as GISS writes them); B and C name
them by FAOSTAT code, or `gaul0_code_<GAUL 2024 code>.csv` where there is none.

## Configuration settings

Defaults are those of the `Config` class; `config_default.json` holds the prototype (C) values.
Settings new in v0.2 are marked **new**.

| Setting | Default | Meaning |
|---|---|---|
| **Temperature input** | | |
| `gistemp_format` **new** | `auto` | `giss_binary`, `netcdf`, or `auto` (binary if `gistemp_file` has the GISS record structure) |
| `gistemp_file` | none | local temperature file; for `netcdf` none = download `dataset` |
| `giss_first_year` **new** | 1880 | first year (January) of a GISS binary |
| `giss_missing_value` **new** | 9999.0 | missing-value code of a GISS binary |
| `chunk_months` **new** | 60 | months read / aggregated at a time (memory vs speed) |
| `dataset`, `gistemp_url`, `gistemp_variable`, `max_cache_age_days` | `gistemp250`, none, none, 7 | netCDF download (v0.1) |
| **Units and weights** | | |
| `boundary_source` **new** | `shapefile` | `shapefile` (polygons) or `giss_mask` (`grid_data.npy`) |
| `boundaries`, `boundary_encoding` | `data/GAUL_2024_L1.shp`, from `.cpg` | polygon layer |
| `giss_mask_file` **new** | none | path of `grid_data.npy` (read only via `load_grid_data`) |
| `giss_mask_names_csv`, `giss_mask_names_encoding` **new** | none, `latin-1` | optional GAUL 2015 names table |
| `giss_mask_max_code` **new** | 214748 | valid mask codes are `0 < code <` this |
| `border_rule` **new** | `area_fraction` | `area_fraction` or `full_cell` (GISS rule) |
| `lat_weights` **new** | `exact_area` | `exact_area` or `legacy_giss` |
| `subsample` | 10 | sample points per cell side for the area fractions |
| `weights_algorithm` **new** | `scanline` | `scanline` or `point_in_polygon` (v0.1); same result |
| `admin0_code_field`, `admin0_name_field`, `iso3_field`, `admin1_*`, `extra_admin0_fields`, `exclude_iso3`, `levels` | GAUL 2024 fields, `["admin0"]` | field names and levels (for `giss_mask`: `gaul2015_code`, `gaul2015_name`, admin0 only) |
| `crosswalk_csv`, `crosswalk_key` | none, `gaul0_code` | table joined to the units; its `faostat_code` goes into the outputs (C: `reports/crosswalk_gaul2024_units.csv` on `gaul2024_gaul0_code`; A: `reports/crosswalk_gaul2015_gaul2024_faostat.csv` on `gaul2015_code`) |
| **Statistics** | | |
| `min_valid_coverage` (changed) | 0.0 | values with coverage below this are withheld; 0 = any data |
| `period_rules` **new** | `giss` | `giss` or `strict` (v0.1) |
| `annual_min_months` | 12 | months needed for a calendar-year value (and a strict met. year) |
| `output_start_year` | 1951 | first year in the long table (GISS-format files always start in the first year of the grid) |
| `baseline_start`, `baseline_end`, `baseline_min_years`, `rebaseline`, `std_ddof` | 1951, 1980, 20, false, 1 | baseline statistics (v0.1) |
| **QC** | | |
| `qc_cell_scope` **new** | `auto` | cells tested by range/neighbour checks: `target` (in a unit), `all`, `auto` (all for netcdf, target for the binary) |
| `qc_neighbor_threshold_c`, `qc_neighbor_min_valid` | 2.0, 3 | neighbour check (fixed threshold) |
| `qc_neighbor_threshold_mode` **new** | `fixed` | `scaled_std`: threshold = `qc_neighbor_k` x std of the cell's anomalies in that calendar month |
| `qc_neighbor_k` **new** | 3.0 | factor for `scaled_std` |
| `qc_revision_threshold_c` **new** | 0.1 | revisions larger than this are flagged |
| `revision_previous` **new** | none | previous delivery (zip or folder) for the revision check |
| `qc_abs_plausible_c`, `qc_range_margin_c`, `qc_range_min_years`, `qc_low_coverage_warn`, `qc_flagged_cell_share`, `qc_latest_drop_tol`, `qc_overlap_tol` | 20, 0.5, 30, 0.8, 0.1, 0.05, 0.02 | v0.1 checks |
| **Outputs** | | |
| `coverage_tier_full`, `coverage_tier_moderate` **new** | 0.8, 0.5 | `full` >= 0.8 > `moderate` >= 0.5 > `limited` |
| `write_giss_csv` **new** | true | GISS-format `<code>.csv` files + `data.zip` |
| `giss_csv_key` **new** | `faostat` | file names: `faostat`, `gaul2024` or `gaul2015` |
| `giss_csv_placeholders` **new** | `[]` | codes written as all-missing files when absent (A: `[0, 32]`) |
| `make_maps`, `data_dir`, `out_dir`, `run_label` | true, `data`, `outputs`, auto | as v0.1 |

## Outputs of a run (`outputs/<run_label>/`)

| File | Content |
|---|---|
| `temperature_change_admin0_long.csv` | unit x year x period: codes, name, `faostat_code`, value (degC), `coverage`, `coverage_tier`, `qc_flags` |
| `giss_csv/<code>.csv`, `data.zip` | GISS-format files (header `YEAR,JAN,...,DEC,D-J-F,M-A-M,J-J-A,S-O-N,metANN`, missing `9999.0`, first year to last full year) |
| `temperature_change_admin0_meteorological_year_wide.csv` | units x years |
| `units_admin0.csv`, `weights_admin0.csv.gz` | unit attributes incl. crosswalk columns, `area_km2_on_grid` (area fractions), `area_km2_full_cell`; the exact weights used |
| `baseline_statistics_admin0.csv` | 1951-1980 mean and standard deviation |
| `qc_report.md`, `qc_summary.json`, `qc_*.csv` | QC (incl. `qc_revisions*.csv` when `revision_previous` is set) |
| `map_*.png` | boundaries, latest met. year, neighbour-flag frequency (polygon sources) |
| `provenance.json`, `run.log` | inputs with SHA-256, full Config, library versions, timings |

## Crosswalk GAUL 2015 -> GAUL 2024 -> FAOSTAT

`crosswalk.py` rasterises both layers on a common fine grid (0.1 degree, 4 x 4 samples per cell,
i.e. 0.025-degree sample points) and counts, sample point by sample point, the area shared by
every GAUL 2015 and GAUL 2024 unit. Best match = largest shared area; `best_share` = its share of
the GAUL 2015 unit, `reverse_share` = the GAUL 2015 unit's share of that GAUL 2024 unit.
`one_to_one` needs >= 0.9 both ways; `split` / `merged` / `no_match` otherwise. Units below
100 km2 are matched by location (a small GAUL 2024 unit inside them or locating back to them;
else the unit containing their centroid; else the nearest, with the distance). The formula of
the task brief, `frac2015 x frac2024 x cell area` per cell, is available as
`--set crosswalk_overlap_method=fraction_product`; it assumes the layers are independent inside a
cell and so moves about f(1 - f) of every border cell to the neighbour, which turns small
countries (Luxembourg, Andorra, San Marino, Singapore, Gambia ...) into false splits.

* `reports/crosswalk_gaul2015_gaul2024_faostat.csv`: one row per GAUL 2015 unit (276).
* `reports/crosswalk_gaul2024_units.csv`: one row per GAUL 2024 unit (272) with its FAOSTAT code:
  that of its dominant GAUL 2015 source when that source has one, is not split and has this unit
  as its own best match (`faostat_rule`); `absorbs_faostat_codes` lists other FAOSTAT series that
  end in it.
* `reports/crosswalk_review.md`: questions for FAO (policy cases, non-one-to-one units, FS = 0
  units, GAUL 2024 units without a code, name differences).

Result: 262 `one_to_one`, 13 `merged` (Azores and Madeira -> Portugal; Gaza Strip -> Palestine;
Liechtenstein, whose GAUL 2024 polygon takes 13% of its area from GAUL 2015 Switzerland and
Austria; Bird Island; Navassa (no GAUL 2024 polygon, nearest unit Haiti, 56 km); seven US
islands -> United States Minor Outlying Islands), 1 `split` (Netherlands Antilles), 0
`no_match`. All 275 codes of the GISS mask are matched; all five spot checks of the brief
(Afghanistan 2, Albania 3, Luxembourg 256, USA 231, Russian Federation 185) pass. 241 of 272
GAUL 2024 units receive a FAOSTAT code; no FAOSTAT code is used twice.


## Quality control

| Check | Level | Rule (defaults) |
|---|---|---|
| Grid structure | grid | regular global grid, time axis, record markers (binary), magnitudes above 20 degC |
| Missing data | grid / unit | valid cells per month among unit cells; latest month vs previous 12; per unit first year, missing months, mean coverage |
| Outside historical range | cell and unit | leave-one-out per calendar month, margin 0.5 degC, >= 30 years |
| Neighbour disagreement | cell | > 2 degC from the median of >= 3 valid neighbours; optional `scaled_std` (3 x the cell's own std) |
| Propagation | unit | `FLAGGED_CELLS` when flagged cells are >= 10% of the valid weight; `LOW_COVERAGE` below 0.8 |
| Boundaries | layer | empty / invalid geometries, duplicate codes, overlaps, sub-grid features; mask statistics for `giss_mask` |
| **Revisions** (new) | delivery | every value changed by more than 0.1 degC (or appearing / disappearing) versus `revision_previous` |

Revision check of GISS's own deliveries (2025 vs 2024, `reports/revision_check_giss_2025_vs_2024.md`):
129,861 of 518,511 common values (25%) changed by more than 0.1 degC, in 248 of 277 files; the
largest metANN revisions reach 0.9-1.2 degC in early, data-sparse years (Bahamas 1.24, Aksai Chin
0.94). GISTEMP's own year-to-year revisions are therefore larger than every method change in the
reconciliation, which is useful context for FAO.

`scaled_std` on the real binary cuts neighbour flags from 22,768 to 319 (north of 60N from 11,596
to 26) but also everywhere else; with k = 3 times the anomaly's own standard deviation the
threshold exceeds 2 degC almost everywhere. Kept optional (default `fixed`) pending a decision.


## Reconciliation report

`python reconcile.py` writes to `reports/`: `reconciliation_report.md` (summary counts, top 20
changes with explanatory columns, method notes), `reconciliation_by_country.csv` (one row per
one-to-one country: metANN mean / mean absolute / max absolute difference, trend difference in
degC per decade, 2025 difference, monthly mean absolute difference for A->B, B->C, A->C,
C->C_legacy, C->C_2deg; cells used, area inflation of the full-cell rule, share of weight from
shared or mostly-sea cells), `reconciliation_gaul2024_all.csv` (B->C for every GAUL 2024 unit),
`reconciliation_check_A.json`, and the maps `map_reconcile_A_to_B.png`,
`map_reconcile_B_to_C.png`.

## Known limitations

* Boundaries are applied to all years (current borders for the full record), as in the current
  GISS method.
* Station counts per country, uncertainty estimates and admin-1 outputs are out of scope for this
  version.
* The FAOSTAT codes of GAUL 2024 units come from FAO's GAUL 2015 table through the crosswalk; the
  cases in `reports/crosswalk_review.md` need FAO's decision (e.g. Palestine, Azores and Madeira,
  US Minor Outlying Islands, Netherlands Antilles successors, Akrotiri, Dekelia, Aland).
* At 0.5 degree the leave-one-out range check flags many cell-months (about a third of the
  cell x calendar-month series have one isolated extreme); it marks values for review only and
  never changes them.
* The public 2-degree netCDF is a later GISTEMP vintage than the binary, so C_2deg mixes the effect
  of resolution with data revisions.
* `full_cell` on polygons approximates GISS's 500 m-pixel presence test with 0.05-degree sample
  points plus vertices; configuration B is therefore close to, not identical with, what GISS
  would obtain from a GAUL 2024 raster.

## Provenance

Every run writes `provenance.json`: script version and SHA-256, the full Config, SHA-256 of the
temperature file and of the boundary file or mask, the first and last record titles of the
binary, library versions and run time. `reconcile.py` re-uses a run only when its Config and the
script checksum are unchanged. Validation of configuration A: `reports/reconciliation_check_A.json`.
Inputs used for the November 2026 results: GISS binary `out_data_ghcnv4_ersstv5.250`
(January 1880 to December 2025, the run delivered to FAO in February 2026), GISS mask
`grid_data.npy` (GAUL 2015), GAUL 2024 level 1 (July 2025 release), FAO `mapping.csv`.

## Dependencies

numpy, pandas, matplotlib, xarray + netCDF4 (netCDF input only). Shapefiles are read by a
built-in reader (no GDAL / geopandas). scipy is used only by `tests/test_synthetic.py` to write
a classic netCDF file.
