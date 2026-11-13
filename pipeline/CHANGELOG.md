# Changelog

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
  each cell's own variability (`qc_neighbor_threshold_mode = scaled_std`, `qc_neighbor_k`).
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
