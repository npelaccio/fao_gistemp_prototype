# Changelog

## 0.8.0 (November 2026)

### Added
- **FAOSTAT code overrides** (`faostat_overrides_csv`; file `crosswalk/faostat_overrides.csv`):
  FAO's decisions on the FAOSTAT code of GAUL 2024 countries, applied by the pipeline on top of the
  codes proposed by `crosswalk.py`. One row per country (`gaul2024_gaul0_code`, `faostat_code`,
  empty = no code, `note`); `#` lines are comments. `crosswalk.py` never rewrites it. Rows that
  cannot be applied (unknown or repeated GAUL code, non-numeric code) stop the run with a clear
  message; a FAOSTAT code used by two countries gives a warning. The units table gains
  `faostat_source` (crosswalk / override) and `faostat_note`; the QC report and `provenance.json`
  list the overrides applied. Set for the prototype and reconciliation runs B, C, C_legacy,
  C_2deg in `config_master.json`; not for the GISS setup (GAUL 2015 codes).
- `reports/crosswalk_review.md` explains where FAO records its answers.

## 0.7.1 (November 2026)

### Changed
- Records map easier to read: sea in light blue, "no record month" near-white, "no value" dark
  grey (the two were nearly the same pale shade before), lighter country outlines so dense
  coastlines no longer look grey, and a legend for the hatching (record-high year), no record
  month and no value.

## 0.7.0 (November 2026)

### Added
- **New-records report** (`records_report`, on by default): for every country and period
  (12 months, 4 seasons, meteorological year, calendar year), values higher (record high) or lower
  (record low) than every earlier year, with at least `records_min_years` (30) earlier years; ties
  do not count. Outputs: `records_<level>.csv` (records set in the report year: default the last
  year with data, or from `records_from_year`; with the previous record, its year, the margin and
  the number of earlier years), `records_by_year_<level>.csv` (record counts for every year), and
  `map_records_<year>.png` (countries coloured by record-high months; hatched = record-high
  meteorological year). QC report section 9 "New records"; `records_lows` turns lows off.
- Prototype run, 2025: 152 record-high country-months in 98 of 246 countries; 17 countries with a
  record-high meteorological year; no record lows. 2016-2025 average: 51 annual record highs a year
  (1951-2000: 11).

## 0.6.0 (November 2026)

### Changed
- **Range check compares each value with its surroundings** (`qc_range_method = regional_drift`,
  default). Reference = mean of the other cells with data in a block of 3 x 3 boxes of 5 degrees
  around the cell (`qc_range_region_boxes`, `qc_range_region_deg`; about 1,500 km), in the same
  month and year. Per cell and calendar month, value = a + b x reference + c x year is fitted over
  the whole record (offset, scaling, slow linear drift); a departure more than 5 standard
  deviations (`qc_range_regional_z`) from the cell's other departures is flagged. No time window,
  so the start and end of the record are treated like any other year.
- Why: the v0.5 running mean is one-sided at the end of the record and lags behind the warming,
  so 2021-2025 had 3.5 times the flag rate of 1951-2000, almost all warm flags (92 vs 26 per
  100,000 cell-months). Station coverage was unchanged, so this was a method bias, not station loss.
  With the regional check, warm and cold flags are balanced in every period, and 97% of 3,000
  planted test errors are caught (v0.5: 60%) at the same number of flags.
- Countries (`OUTSIDE_HIST_RANGE`): reference = mean of the cells in the boxes the country
  touches plus the surrounding boxes, the country's own cells left out; same fit and threshold.
- Prototype run: 37,876 cell flags; 66 country values `OUTSIDE_HIST_RANGE`, 803 `FLAGGED_CELLS`
  since 1961; about 115 s.
- `qc_cell_range_flags.csv` gains `regional_mean`; `expected` is now a + b x regional mean + c x year.
- The v0.5 method remains as `qc_range_method = detrended_outlier`.

## 0.5.0 (November 2026)

### Changed
- **Range check detrended** (`qc_range_method = detrended_outlier`, default). For each cell (and
  country) and calendar month the slow climate signal is removed first: the expected value is the
  mean of the same month over the surrounding 31 years (`qc_range_window_years`), leaving out the
  value itself. A value is flagged when its departure is more than 4 standard deviations
  (`qc_range_z`) from the cell's other departures. The check now finds values that are unusual for
  their time instead of the warming itself: flags are spread evenly over the record, and in a test
  with 3,000 planted errors it caught 61% (the v0.4 record rule 47%). The record rule remains
  available as `qc_range_method = record`.
- `qc_cell_range_flags.csv` columns for the default method: `expected`, `departure_c`,
  `direction` (above_expected / below_expected), `z_score`.
- QC report section 4 is called "Unusual values (range check)".
- Run log: the QC line names the neighbour check only when it runs.

### Added
- `config_master.json` and `configure.py` (project folder): one file holds the input paths and
  every run's settings; `configure.py` writes all configuration files from it and checks them;
  `configure.py --check` lists configuration files and outputs that are out of date (outputs made
  by another version of the pipeline script). `reconcile.py` and `crosswalk.py` read the master;
  `reconcile.py --write-configs` is replaced by `configure.py`.
- Configuration files may contain notes in keys starting with `_`; they are ignored.

### Fixed
- Outputs and reports were stamped with older script versions (0.2.0 / 0.3.0) because the script
  was edited after they were made. All outputs were re-made with 0.5.0, and `configure.py --check`
  now catches this.

## 0.4.0 (November 2026)

### Changed
- **The neighbour check is optional and off by default** (`qc_neighbor_check = false`). When
  off, it is not computed at all: no neighbour flags, no `map_qc_neighbour_flag_frequency.png`
  (a stale one from an earlier run in the same folder is removed), and `FLAGGED_CELLS` comes
  from the range and implausible-magnitude checks only. Set `qc_neighbor_check = true` to run
  it with the v0.3.0 rules (neighbours ~250 km away, threshold 8 x the cell's usual difference).
- Prototype run with the defaults: about 75 s and 3.2 GB (was about 3 min and 5 GB); country
  values with `FLAGGED_CELLS` since 1961: 767 (1,205 with the neighbour check on).
- `qc_summary.json` records `neighbour_check: true/false`; the QC report says when the check
  was not run.

## 0.3.0 (November 2026)

Quality-control rules re-tuned for the 0.5-degree GISS file. Values are unchanged; only QC
flags differ.

### Changed
- **Range check**: the margin a record must beat the runner-up by now scales with each cell's
  (or country's) own variability: `qc_range_margin_mode = scaled_std` (default),
  `qc_range_margin_k = 1.5` x the standard deviation of that cell and calendar month. With the
  old fixed 0.5 degC margin, 54% of all cell x calendar-month series were flagged by chance.
  Prototype run: cell flags 785,877 -> 22,861; country records (`OUTSIDE_HIST_RANGE`) 1,070 -> 42.
  `qc_range_margin_mode = fixed` restores the old rule.
- **Neighbour check**: neighbours are now the cells about 250 km away
  (`qc_neighbor_distance_km = 250`; 4 rows on the 0.5-degree grid, more columns toward the
  poles), because the 0.5-degree file repeats box values over adjacent cells (65% of adjacent
  comparisons were with an identical copy). The threshold is `qc_neighbor_k = 8` x the
  leave-one-out standard deviation of the cell's difference from its neighbour median in that
  calendar month (`qc_neighbor_threshold_mode = difference_std`, default). Prototype run:
  34,488 flags (was 22,768), share north of 60N 27% (was 51%). `qc_neighbor_distance_km = 0` and
  `qc_neighbor_threshold_mode = fixed` restore the old rule.
- Country values with `FLAGGED_CELLS` (1961-2025): 8,416 -> 1,205.
- The neighbour mode called `scaled_std` in 0.2.0 is renamed `anomaly_std` (experimental, not recommended).

### Added
- `qc_range_from_year`: flag only values from that year on (e.g. the year added since the last
  delivery), against the whole record. 2025 alone: 696 cell flags.
- `margin_c` column in `qc_cell_range_flags.csv`; neighbour step sizes in `qc_summary.json`.
- Peak memory of a 0.5-degree run is now about 5 GB (was 3.4 GB).

## 0.2.0 (November 2026)

One workflow that reproduces the current GISS-to-FAO method exactly (configuration A) and runs
the improved method (configuration C), plus a reconciliation of every change in between.

### Added
- **GISS 0.5-degree binary input** (`gistemp_format = giss_binary`, or `auto`): memory-mapped
  reader of the mkTsMap file used for the FAO deliveries (length markers validated, time axis
  from the record count, month names checked against the first and last titles,
  `9999.0` -> missing). Settings `giss_first_year`, `giss_missing_value`.
- **Streaming pipeline**: only the cells that belong to a unit are kept in memory; QC runs in
  time chunks / cell blocks (`chunk_months`, `qc_cell_scope`); aggregation uses flat
  (unit, cell, weight) pairs and `np.bincount` per month. Full 0.5-degree run: about 2.5 min,
  about 3.3 GB peak.
- **Boundary source** `giss_mask`: the GISS country mask `grid_data.npy` (GAUL 2015 codes per
  0.5-degree cell), read only through the restricted unpickler of `reproduce_giss_fao.py`.
- **Border rule** `full_cell` (GISS rule: every cell touching a unit counts in full; with
  polygons a cell touches a unit if its area fraction is > 0 or it holds a polygon vertex)
  besides `area_fraction`.
- **Latitude weights** `legacy_giss` (`round(|cos(0.017453292 (lat + 0.25))|, 4)`, as in
  `read_binary.py`) besides `exact_area`.
- **Period rules** `giss` (default; via `reproduce_giss_fao.giss_table`) besides `strict` (v0.1).
  Calendar year kept as an extra period. Periods not yet over are not reported.
- **Outputs**: `faostat_code` and `coverage_tier` in the long table; GISS-format CSVs
  (`write_giss_csv`, `giss_csv_key` faostat / gaul2024 / gaul2015, `giss_csv_placeholders`)
  zipped as `data.zip`; crosswalk columns in the units table.
- **QC**: revision check against a previous delivery (`revision_previous`,
  `qc_revision_threshold_c`, also `revision_check.py`); optional neighbour threshold scaled by
  each cell's own variability (`qc_neighbor_threshold_mode = scaled_std`, renamed `anomaly_std`
  in 0.3.0).
- **Scanline rasteriser** (`weights_algorithm = scanline`, default): same sample points and
  result as the v0.1 point-in-polygon method, 10-30x faster, practical on 0.5- and
  0.1-degree grids.
- `crosswalk.py`: GAUL 2015 -> GAUL 2024 -> FAOSTAT crosswalk by polygon overlap, with a review
  list for FAO.
- `reconcile.py`: runs configurations A, B, C (+ C_legacy, C_2deg) and writes the
  reconciliation report; `--write-configs` exports them as JSON.
- `tests/test_v02.py`: tests for every new feature (synthetic, plus `[real]` tests that use the
  files in `config_paths.json` when present).

### Changed
- Default `min_valid_coverage` is now 0 ("any data": a value whenever coverage > 0, as GISS
  does); coverage is still reported for every value.
- Default `period_rules` is `giss`.
- Feature-weight cache key includes the algorithm and a weights version (old caches are not
  reused).
- macOS `._*` metadata files (written next to every file on exFAT drives) are ignored when
  reading or writing GISS-format folders and zips.
- QC report: boundary source, border rule, weights, revision section.

### Unchanged
- The 20 synthetic checks of v0.1 (`tests/test_synthetic.py`) pass unchanged.

## 0.1.0 (September 2026)
- First draft: public 2-degree GISTEMP netCDF, GAUL 2024 polygons, area-fraction weights,
  tier-1 QC, maps, provenance.
