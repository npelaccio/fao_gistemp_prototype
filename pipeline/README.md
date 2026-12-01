# GISTEMP to GAUL pipeline (v0.8.0)

Python workflow that turns NASA GISS Surface Temperature Analysis (GISTEMP v4) gridded monthly
anomalies into country values for the FAOSTAT *Temperature change on land* domain, with
automated quality control and full provenance. Prepared by NASA GISS / Columbia (CCSR) for
GISTEMP and FAO.

This folder is self-contained: copy it anywhere and it runs. It holds only what is needed to
produce the country values. The work that compared this method with the current GISS method
(crosswalk construction, reconciliation, revision analysis) lives one level up, in the project
folder, and is not needed to run the pipeline.

## Quick start

```bash
conda env create -f environment.yml      # or: pip install -r requirements.txt
conda activate gistemp-gaul
cd pipeline                              # run from this folder (configs use relative paths)

# the prototype method (GAUL 2024, area-fraction weights); edit the input paths in the config first
python gistemp_to_gaul.py --config configs/prototype.json

# the current GISS method, reproduced exactly (GAUL 2015 mask, full cells, legacy weights)
python gistemp_to_gaul.py --config configs/giss_setup.json

# any setting can be overridden on the command line
python gistemp_to_gaul.py --config configs/prototype.json --set revision_previous='"path/to/last_year.zip"'

# the optional neighbour check is off by default; switch it on for a run
python gistemp_to_gaul.py --config configs/prototype.json --set qc_neighbor_check=true

# tests
python tests/test_synthetic.py           # 20 end-to-end checks on synthetic data (about 1 min)
python tests/test_pipeline.py            # 32 tests of the v0.2-v0.7 features (about 2 min)
```

A full run on the GISS 0.5-degree binary takes about 75 seconds and needs about 3.2 GB of memory
(about 3 minutes and 5 GB with the optional neighbour check switched on).
Outputs go to `outputs/<run_label>/`.

## Files

| File | Purpose |
|---|---|
| `gistemp_to_gaul.py` | the workflow: readers, weights, aggregation, periods, QC, outputs |
| `reproduce_giss_fao.py` | GISS's `read_binary.py` re-implemented; the pipeline uses two of its functions: `load_grid_data` (safe reading of the GISS mask) and `giss_table` (GISS period rules). Also runs on its own. |
| `configs/prototype.json` | settings of the prototype run (paths on the development machine) |
| `configs/giss_setup.json` | settings that reproduce the current GISS delivery exactly |
| `config_default.json` | every setting with its built-in default (reference only) |
| `crosswalk/crosswalk_gaul2024_units.csv` | GAUL 2024 unit -> FAOSTAT area code (pending FAO review) |
| `crosswalk/crosswalk_gaul2015_gaul2024_faostat.csv` | GAUL 2015 code -> GAUL 2024 code -> FAOSTAT code (used by `giss_setup`) |
| `crosswalk/faostat_overrides.csv` | **FAO's decisions on FAOSTAT codes**, applied on top of the proposed codes (see FAOSTAT codes) |
| `environment.yml`, `requirements.txt` | software environment |
| `tests/` | `test_synthetic.py`, `test_pipeline.py` |
| `CHANGELOG.md` | what changed in each version |

## Inputs

| Input | Used by | Notes |
|---|---|---|
| GISS 0.5-degree binary `out_data_ghcnv4_ersstv5.250` | `gistemp_file` | GISTEMP with 250 km smoothing, **land only** (despite the name). 1.8 GB; memory-mapped, never loaded whole. |
| or the public 2-degree netCDF `gistemp250_GHCNv4.nc` | `gistemp_file` (or download) | same product on a coarser grid, `gistemp_format = netcdf` |
| GAUL 2024 level 1 shapefile (`.shp .shx .dbf .prj .cpg`) | `boundaries` | prototype boundaries; units keyed on `gaul0_code` |
| or the GISS mask `grid_data.npy` | `giss_mask_file` | GAUL 2015 codes per 0.5-degree cell; GISS setup only |
| crosswalk table | `crosswalk_csv` | adds the FAOSTAT area code to every unit |

## What the workflow does

1. **Read the temperatures.** The binary is checked record by record (length markers, number of
   months from the file size, month names in the first and last titles); `9999.0` means missing.
2. **Define the units and the weight of every grid cell in each unit** (see the two choices below).
3. **Average.** For each unit and month: value = sum(weight x temperature) / sum(weight), over the
   cells that have data that month. Cells without data are left out (not counted as 0 degC).
   `coverage` = share of the unit's weight that had data. A value is produced whenever any cell has
   data, as GISS does; coverage is reported with every value instead of withholding values.
4. **Seasons and years** (GISS rules, identical to `read_binary.py`): months rounded to 3 decimals;
   DJF (with the previous December), MAM, JJA, SON = mean of the available months if at most 1 of
   3 is missing; `metANN` (December to November) = mean of the 4 seasons if at most 1 is missing.
   Extra period: calendar year = mean of all 12 months (all 12 needed). Periods that are not over
   yet (e.g. a year still in progress) are not reported.
5. **Quality control** (below), then outputs, maps, QC report and provenance record.
6. **Check for records:** every month, season and year in which a country was warmer (or colder)
   than in any earlier year, with a map of the latest year (see New records below).

### The two method choices

**Boundaries** (`boundary_source`)

* `shapefile` (prototype): country polygons, by default FAO GAUL 2024. The pipeline computes, for
  every grid cell, which fraction of it lies inside each country.
* `giss_mask` (GISS setup): GISS's file `grid_data.npy`, made years ago from FAO's 500 m GAUL 2015
  raster. For each 0.5-degree cell it only lists which GAUL 2015 codes occur in the cell
  (presence, no fractions).

**Border cells** (`border_rule`) and **latitude weights** (`lat_weights`)

| | prototype | GISS setup |
|---|---|---|
| `border_rule` | `area_fraction`: a cell half inside a country counts half | `full_cell`: every cell a country touches counts fully, for every country it touches |
| `lat_weights` | `exact_area`: true area of the cell on the sphere | `legacy_giss`: `round(abs(cos(0.017453292 (lat + 0.25))), 4)`, the `read_binary.py` formula |

### Area fractions by scanline rasterisation

To know what fraction of a grid cell lies inside a polygon, the cell is covered with a regular
lattice of sample points (`subsample` x `subsample` per cell, 10 x 10 by default, so 0.05-degree
spacing on the 0.5-degree grid) and the points inside are counted, weighted by cos(latitude).
"Scanline" is how the points are tested: instead of asking for each point "is it inside?"
(slow for countries with millions of vertices), the code takes each row of points, finds where the
polygon's edges cross that row, sorts the crossings, and fills the stretches between the 1st and
2nd crossing, the 3rd and 4th, and so on. It gives exactly the same answer as testing every point,
10 to 30 times faster. The old method is still available (`weights_algorithm = point_in_polygon`).

## Configuration settings

When this folder is used inside the project, all its configuration files are written from one
master file: edit `config_master.json` in the project folder and run `python configure.py`
there (see the project README). Used on its own, edit `configs/*.json` directly.

Every setting can be given in a JSON file (`--config`) or on the command line
(`--set name=value`; the value is read as JSON when possible). Settings new in v0.2 are marked
**new**.

| Setting | Default | Meaning |
|---|---|---|
| **Temperature input** | | |
| `gistemp_format` **new** | `auto` | `giss_binary`, `netcdf`, or `auto` (binary if `gistemp_file` has the GISS record structure) |
| `gistemp_file` | none | local temperature file; for `netcdf`, none = download `dataset` |
| `giss_first_year` **new** | 1880 | first year (January) of a GISS binary |
| `giss_missing_value` **new** | 9999.0 | missing-value code of a GISS binary |
| `chunk_months` **new** | 60 | months read and averaged at a time (memory vs speed) |
| `dataset`, `gistemp_url`, `gistemp_variable`, `max_cache_age_days` | `gistemp250`, none, none, 7 | netCDF download |
| **Units and weights** | | |
| `boundary_source` **new** | `shapefile` | `shapefile` (polygons) or `giss_mask` (`grid_data.npy`) |
| `boundaries`, `boundary_encoding` | `data/GAUL_2024_L1.shp`, from `.cpg` | polygon layer |
| `giss_mask_file` **new** | none | path of `grid_data.npy` (read only through `load_grid_data`) |
| `giss_mask_names_csv`, `giss_mask_names_encoding` **new** | none, `latin-1` | optional GAUL 2015 names table |
| `giss_mask_max_code` **new** | 214748 | valid mask codes are `0 < code <` this; others are no-data markers |
| `border_rule` **new** | `area_fraction` | `area_fraction` or `full_cell` |
| `lat_weights` **new** | `exact_area` | `exact_area` or `legacy_giss` |
| `subsample` | 10 | sample points per cell side for the area fractions |
| `weights_algorithm` **new** | `scanline` | `scanline` or `point_in_polygon`; same result |
| `admin0_code_field`, `admin0_name_field`, `iso3_field`, `admin1_*`, `extra_admin0_fields`, `exclude_iso3`, `levels` | GAUL 2024 field names, `["admin0"]` | field names and levels (with `giss_mask`: `gaul2015_code`, `gaul2015_name`, admin0 only) |
| `crosswalk_csv`, `crosswalk_key` | none, `gaul0_code` (the configs set `crosswalk/crosswalk_gaul2024_units.csv` on `gaul2024_gaul0_code`) | table joined to the units; its `faostat_code` column goes into the outputs |
| `faostat_overrides_csv` **new** | none (prototype: `crosswalk/faostat_overrides.csv`) | FAO's FAOSTAT code decisions, applied on top of `crosswalk_csv` (GAUL 2024 runs) |
| **Statistics** | | |
| `min_valid_coverage` (changed) | 0.0 | values with coverage below this are withheld; 0 = any data |
| `period_rules` **new** | `giss` | `giss` or `strict` (v0.1: seasons need all 3 months, years all 12) |
| `annual_min_months` | 12 | months needed for a calendar-year value |
| `output_start_year` | 1951 | first year in the long table (GISS-format files always start with the first year of data) |
| `baseline_start`, `baseline_end`, `baseline_min_years`, `rebaseline`, `std_ddof` | 1951, 1980, 20, false, 1 | baseline statistics |
| **Quality control** | | |
| `qc_cell_scope` **new** | `auto` | cells tested by the range check (and the neighbour check when on): `target` (cells in a unit), `all`, `auto` |
| `qc_range_method` **new** | `regional_drift` | `regional_drift`: compare each value with the surrounding land in the same month and year, allowing a fixed offset, a scaling and a slow drift; `detrended_outlier` (v0.5): remove a 31-year running mean, then flag outliers; `record` (v0.3-v0.4): record highs / lows, not detrended |
| `qc_range_region_deg`, `qc_range_region_boxes` **new** | 5.0, 3 | `regional_drift`: the region is a block of 3 x 3 boxes of 5 degrees (about 1,500 km) centred on the cell's box |
| `qc_range_region_min_cells` **new** | 10 | `regional_drift`: fewest other cells with data needed in the region |
| `qc_range_regional_z` **new** | 5.0 | `regional_drift`: flag a departure more than this many standard deviations from the cell's other departures |
| `qc_range_window_years`, `qc_range_z` **new** | 31, 4.0 | `detrended_outlier`: running-mean window and threshold |
| `qc_range_min_years` | 30 | minimum other years of record for the range check |
| `qc_range_margin_mode`, `qc_range_margin_k`, `qc_range_margin_c` | `scaled_std`, 1.5, 0.5 | margin of the `record` method: k x the std of that cell and calendar month, or a fixed value (degC) |
| `qc_range_from_year` **new** | none | flag only values from this year on (e.g. the newly delivered year); the whole record is still the reference |
| `qc_neighbor_check` **new** | false | run the optional neighbour check; the four rows below apply only when it is true |
| `qc_neighbor_distance_km` **new** | 250 | neighbours this far away (4 rows on the 0.5-degree grid, more columns toward the poles); 0 = adjacent cells |
| `qc_neighbor_threshold_mode` **new** | `difference_std` | `difference_std` (k x the leave-one-out std of the cell's difference from its neighbour median, per calendar month), `fixed`, or `anomaly_std` (experimental) |
| `qc_neighbor_k` **new** | 8.0 | k for the scaled modes |
| `qc_neighbor_threshold_c`, `qc_neighbor_min_valid` | 2.0, 3 | fixed threshold (also the fallback for records shorter than 30 years); minimum valid neighbours |
| `revision_previous` **new** | none | previous delivery (zip or folder) to compare with |
| `qc_revision_threshold_c` **new** | 0.1 | revisions larger than this are listed |
| `qc_abs_plausible_c`, `qc_low_coverage_warn`, `qc_flagged_cell_share`, `qc_latest_drop_tol`, `qc_overlap_tol` | 20, 0.8, 0.1, 0.05, 0.02 | other checks (see QC) |
| **Outputs** | | |
| `coverage_tier_full`, `coverage_tier_moderate` **new** | 0.8, 0.5 | `full` >= 0.8 > `moderate` >= 0.5 > `limited` |
| `write_giss_csv` **new** | true | GISS-format `<code>.csv` files + `data.zip` |
| `giss_csv_key` **new** | `faostat` | file names: `faostat`, `gaul2024` or `gaul2015` |
| `giss_csv_placeholders` **new** | `[]` | codes written as all-missing files if absent (GISS setup: `[0, 32]`) |
| `records_report` **new** | true | write the new-records report (see New records) |
| `records_from_year` **new** | none | report records set from this year on; none = the last year with data |
| `records_min_years` **new** | 30 | a record needs at least this many earlier years |
| `records_lows` **new** | true | also report record lows |
| `make_maps`, `data_dir`, `out_dir`, `run_label` | true, `data`, `outputs`, automatic | |

## Outputs (`outputs/<run_label>/`)

| File | Content |
|---|---|
| `temperature_change_admin0_long.csv` | one row per country x year x period (see columns below) |
| `giss_csv/<code>.csv`, `data.zip` | the files in the format delivered to FAO: `YEAR,JAN..DEC,D-J-F,M-A-M,J-J-A,S-O-N,metANN`, missing = `9999.0` |
| `temperature_change_admin0_meteorological_year_wide.csv` | countries x years (metANN), for a quick look |
| `units_admin0.csv` | one row per country: codes, names, number of cells, areas, crosswalk columns |
| `weights_admin0.csv.gz` | the weight of every (country, cell) pair actually used |
| `baseline_statistics_admin0.csv` | 1951-1980 mean and standard deviation per country and period |
| `qc_report.md`, `qc_summary.json` | quality control summary (human / machine readable) |
| `records_admin0.csv`, `records_by_year_admin0.csv` | new country records in the report year; records per year since 1880 |
| `qc_*.csv` | QC details: missing data by month, per country, cell flags, boundary overlaps, revisions |
| `map_*.png` | boundaries, latest metANN, new records (`map_records_<year>.png`); where the neighbour check fires (only when it is on) |
| `provenance.json`, `run.log` | exactly what was run: file checksums, all settings, versions, timings |

Columns of the long table: country code and name (and ISO3 / continent for GAUL 2024),
`faostat_code` (blank if none), `year`, `period` (Jan..Dec, DJF, MAM, JJA, SON,
Meteorological year, Calendar year), `period_type`, `element`, `unit` (degC), `value` (anomaly
vs 1951-1980), `coverage` (0-1, share of the country's weight with data; for seasons and years
the mean over their months, a missing month counting 0), `coverage_tier`, `qc_flags`
(`LOW_COVERAGE` coverage below 0.8; `OUTSIDE_HIST_RANGE` value that disagrees with the land around the country that month by more than
usual;
`FLAGGED_CELLS` >= 10% of the weight comes from cells flagged by the cell checks (range, implausible
magnitude, and the neighbour check when it is on);
`SUBGRID_UNIT` country smaller than the sampling resolution).

## New records

Every run lists, for each country, the periods (12 months, 4 seasons, meteorological year,
calendar year) whose value is higher (or lower) than every earlier year of the same period, with
at least 30 earlier years; ties do not count. `records_admin0.csv` holds the records set in the
report year (default: the last year with data) with the previous record, its year and the margin;
`records_by_year_admin0.csv` counts the records of every year since 1880; `map_records_<year>.png`
colours each country by the number of record-high months that year (near-white = none; hatched =
record-high meteorological year; dark grey = no value). Records report the warming on purpose and are kept separate from the QC
flags. Prototype run, 2025: 152 record-high country-months in 98 of 246 countries, 17 countries with
a record-high meteorological year (Kazakhstan, Kyrgyzstan, Uzbekistan, Bhutan, ...), no record lows.

## FAOSTAT codes: where they come from and how FAO changes them

FAOSTAT codes are **labels only**: they never change a temperature value. Every GAUL 2024 country
gets its values whether or not it has a FAOSTAT code.

**Today:** GISS delivers one file per GAUL 2015 country (`1.csv`, `148.csv`, ...), and FAO's own
`mapping.csv` (`ADM0` = GAUL 2015 code, `FS` = FAOSTAT code, `FS = 0` = no FAOSTAT code) tells FAO
which FAOSTAT area each file belongs to.

**With GAUL 2024**, the codes are carried across in three layers:

| Layer | File | Who writes it |
|---|---|---|
| 1. FAO's GAUL 2015 table | `mapping.csv` (input) | FAO |
| 2. Proposed codes for GAUL 2024 countries | `crosswalk/crosswalk_gaul2024_units.csv` (`faostat_code`, reason in `faostat_rule`) | `crosswalk.py`, by matching GAUL 2015 to GAUL 2024 polygons; rewritten whenever it runs |
| 3. FAO's decisions | **`crosswalk/faostat_overrides.csv`** | FAO, by hand; never rewritten by any script |

The pipeline reads layer 2 and then applies layer 3 on top, on every run
(`faostat_overrides_csv` in the config). The result appears as `faostat_code` in the long table,
the records table and the units table, and in the names of the GISS-format files (`299.csv`, or
`gaul0_code_<code>.csv` for a country without a code). The units table also says where each code
came from (`faostat_source`: crosswalk or override) and why (`faostat_note`).

**To change a code, add a row to `crosswalk/faostat_overrides.csv`** (do not edit the crosswalk
table: `crosswalk.py` would overwrite it):

```
gaul2024_gaul0_code,gaul2024_name,faostat_code,note
261,Palestine,299,FAO decision 2026-12: publish under FAOSTAT 299
293,Curacao,279,FAO decision 2026-12
340,Aland Islands,,FAO decision 2026-12: no separate FAOSTAT series
```

(Illustrative rows, not decisions.) Look up the GAUL 2024 code in
`crosswalk/crosswalk_gaul2024_units.csv`; leave `faostat_code` empty for "no FAOSTAT code"; lines
starting with `#` are ignored. Then rerun the pipeline. The run stops with a clear message if a
row cannot be applied (a GAUL code that does not exist, the same country twice, a code that is not
a number) and warns if two countries end up with the same FAOSTAT code; the QC report and
`provenance.json` list every override applied. The questions FAO needs to answer are in
`reports/crosswalk_review.md` (project folder). Overrides apply to GAUL 2024 runs only; the GISS
setup keeps FAO's GAUL 2015 codes.

## Quality control

| Check | What it does | Default |
|---|---|---|
| Structure | grid size and spacing, time axis, record markers, values above 20 degC in magnitude | |
| Missing data | share of country cells with data in each month; warns if the latest month is clearly less complete than the previous 12 (a broken update) | 0.05 drop |
| Range | compares each cell (and country) with the mean of the land around it in the same month and year (about 1,500 km; itself left out), allowing a fixed offset, a scaling and a slow linear drift fitted over the whole record; flags values that disagree with their surroundings much more than usual. Warming and region-wide swings cancel, and no time window is used, so the first and last years are not biased | more than 5 standard deviations from the cell's other departures, >= 30 years |
| Neighbours (optional, **off by default**) | flags a cell that differs from the median of its 8 neighbours about 250 km away by much more than it usually does; switch on with `qc_neighbor_check = true` | 8 x the leave-one-out std of its usual difference, per calendar month; >= 3 neighbours |
| Propagation | a country value gets `FLAGGED_CELLS` when flagged cells (range, implausible, and neighbour when on) carry >= 10% of its weight | |
| Boundaries | empty or invalid geometries, duplicate codes, overlapping polygons, units smaller than a sample spacing; mask statistics for `giss_mask` | |
| Revisions | compares this run's GISS-format files with a previous delivery; lists every value that moved more than 0.1 degC or appeared / disappeared | off until `revision_previous` is set |

Flags mark values for review; no check ever changes or removes a value.

## Known limitations

* Today's boundaries are applied to the whole record (also true of the current GISS method).
* The FAOSTAT codes for GAUL 2024 units come from FAO's GAUL 2015 table through a crosswalk; a
  few cases need FAO's decision (Palestine, Azores and Madeira, US Minor Outlying Islands, the
  former Netherlands Antilles, Akrotiri, Dekelia, Aland). FAO records its answers in
  `crosswalk/faostat_overrides.csv`.
* The neighbour check is off by default. On this 0.5-degree file it needed re-engineering
  (see below) and its threshold (k = 8) is a judgement call that has not yet been reviewed
  against a sample of flags; switch it on with `qc_neighbor_check = true` to use it.
* The 0.5-degree binary is blocky: 88% of cells have exactly the value of their eastern neighbour
  (runs of about 5 cells at the equator, 18 at 70N), consistent with values computed on larger
  boxes and copied onto the 0.5-degree grid. It carries no more climate detail than those boxes;
  its smaller cells follow country borders more closely. It is also why the optional neighbour
  check compares cells about 250 km apart rather than adjacent ones.
* QC thresholds were tuned on the February 2026 binary. Prototype run with the defaults:
  37,876 range flags (warm and cold balanced in every period), 66 country values with
  `OUTSIDE_HIST_RANGE` and 803 with `FLAGGED_CELLS` since 1961. In a test with 3,000 planted
  errors the regional check caught 97% (v0.5 running mean 60%, v0.4 record rule 47%). Flag rates
  are higher in the sparse 1880s and in some recent years (2015-16, 2023-25: strong El Nino years,
  possibly late-reporting stations), with warm and cold flags balanced. The thresholds are
  settings, to be revisited with FAO; flags never change values.
* The regional range check cannot see an error that shifts a whole region (about 1,500 km) at
  once, because the reference moves with it.
* Station counts per country, uncertainty estimates and admin-1 outputs are not included.

## Provenance and reproducibility

Each run writes `provenance.json`: the script version and checksum, every setting, the SHA-256
checksum of the temperature file and of the boundary file or mask, the first and last record
titles of the binary, library versions and run time. With `configs/giss_setup.json` the pipeline
reproduces the files GISS delivered to FAO in February 2026 byte for byte (277 of 277 files).

## Dependencies

numpy, pandas, matplotlib; xarray + netCDF4 only for netCDF input. Shapefiles are read by a
built-in reader (no GDAL or geopandas). scipy is used only by `tests/test_synthetic.py`.
