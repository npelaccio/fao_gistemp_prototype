# What every report and output file contains

Column-by-column reference for `reports/` (comparison work) and for the pipeline's run outputs. The concepts behind them are explained in [`../GUIDE.md`](../GUIDE.md).

## Comparison reports (reports/)

### `crosswalk_gaul2015_gaul2024_faostat.csv`

One row per GAUL 2015 country unit (276). Answers: which GAUL 2024 country does each GAUL 2015 code become, and which FAOSTAT code goes with it? Written by crosswalk.py.

| Column | Meaning |
|---|---|
| `gaul2015_code` | GAUL 2015 country code (ADM0_CODE). The current GISS files are named by this code, e.g. 148.csv = Luxembourg. |
| `gaul2015_name, gaul2015_status, gaul2015_disputed` | Name, STATUS (Member State, FR Territory, Sovereignty unsettled, ...) and DISP_AREA (YES = disputed) from FAO's GAUL 2015 table. |
| `faostat_code` | FAOSTAT area code from FAO's mapping.csv. Blank where mapping.csv has FS = 0 (29 units: disputed areas, small uninhabited islands, Azores, Madeira). |
| `gaul2024_gaul0_code, gaul2024_name, gaul2024_iso3` | The GAUL 2024 country this unit was matched to. GAUL 2024 codes are a new numbering (Mozambique is 170 in GAUL 2015, 148 in GAUL 2024). |
| `match_type` | one_to_one: at least 90% of the GAUL 2015 unit lies in the matched GAUL 2024 unit AND at least 90% of that GAUL 2024 unit comes from this GAUL 2015 unit. split: less than 90% in its best match (spread over several GAUL 2024 units). merged: mostly inside one GAUL 2024 unit, but that unit is mostly made of something else (e.g. Azores inside Portugal). no_match: nothing found. |
| `best_share` | Share of the GAUL 2015 unit's area that falls in the matched GAUL 2024 unit (0-1). 1.0 for units matched by location (match_method other than overlap). |
| `runner_up_code, runner_up_share` | The GAUL 2024 unit with the second-largest share, and that share. Usually a neighbour picking up a sliver of border. |
| `overlap_km2` | Area (km2) of the GAUL 2015 unit that lies inside any GAUL 2024 unit, counted on the 0.025-degree sample points. |
| `n_cells_in_mask` | Number of 0.5-degree cells in GISS's grid_data.npy that list this code. 0 means GISS has no cells for it (Bird Island, code 32), which is why GISS delivers an all-missing 32.csv. |
| `reverse_share` | The other direction: share of the matched GAUL 2024 unit's area that comes from this GAUL 2015 unit. For tiny GAUL 2024 units (under 100 km2) it is this unit's share of the polygon area of all GAUL 2015 units assigned to it. |
| `match_method` | overlap: largest shared area. For units under 100 km2: contains_2024_unit (a small GAUL 2024 unit lies inside it or locates back to it), centroid_fallback (the GAUL 2024 unit containing its centre), nearest_fallback (no GAUL 2024 polygon contains it; nearest one taken). |
| `fallback_distance_km` | For nearest_fallback: distance from the unit's centre to the nearest vertex of the chosen GAUL 2024 unit (Navassa Island to Haiti: 56 km). 0 for the containment methods. |
| `gaul2015_area_km2_on_grid` | Area of the GAUL 2015 unit measured with the sample points. |
| `gaul2015_polygon_area_km2` | Area computed directly from the polygon outline (a check on the previous column; differs for tiny islands that hold few sample points). |
| `overlap_share_of_own_area` | overlap_km2 / own area. Below 1 means part of the GAUL 2015 polygon lies outside every GAUL 2024 polygon, usually because coastlines were drawn differently (Azores 0.58). |
| `name_check` | same / similar / different / no_2024_unit: comparison of the two names after removing accents, capitals and words like 'island' or 'republic'. 'different' is often just a renaming (Swaziland / Eswatini). |
| `policy_question` | Filled for the cases FAO must decide explicitly (Azores, Madeira). |

### `crosswalk_gaul2024_units.csv`

One row per GAUL 2024 country unit (272): where it came from and which FAOSTAT code it gets. This is the table the pipeline joins to its outputs (pipeline/crosswalk/).

| Column | Meaning |
|---|---|
| `gaul2024_gaul0_code, gaul2024_name, gaul2024_iso3` | The GAUL 2024 unit. |
| `area_km2_on_grid` | Its area measured with the sample points. |
| `dominant_gaul2015_code, dominant_gaul2015_name` | The GAUL 2015 unit that supplies the largest part of this unit's area. |
| `dominant_share` | That part, 0-1 (Palestine: 0.94 from West Bank). |
| `gaul2015_sources` | Every GAUL 2015 unit that overlaps it, as code:share (shares of at least 0.001). Small shares are usually border slivers. |
| `gaul2015_assigned` | The GAUL 2015 units whose own best match is this unit (Palestine: 91;267 = Gaza Strip and West Bank). |
| `faostat_code` | The FAOSTAT code given to this unit: that of its dominant GAUL 2015 source, if that source has a code, is not split, and has this unit as its own best match. Blank otherwise. |
| `faostat_rule` | Why it got that code, or why it got none: 'one_to_one'; 'dominant source merged: review' (Liechtenstein); 'dominant GAUL 2015 unit ... has no FAOSTAT code (FS=0)'; '... is split over several GAUL 2024 units' (Curacao); '... is assigned to another GAUL 2024 unit' (Akrotiri, Dekelia, Aland); 'no GAUL 2015 source'. |
| `absorbs_faostat_codes` | Other GAUL 2015 units with their own FAOSTAT code that now lie inside this unit; their FAOSTAT series would end (Palestine absorbs 76 Gaza Strip; US Minor Outlying Islands absorbs 111, 139, 242). |

### `pipeline/crosswalk/faostat_overrides.csv`

FAO's decisions on FAOSTAT codes for GAUL 2024 countries, applied by the pipeline on top of the codes in crosswalk_gaul2024_units.csv on every run. Written by hand; no script ever rewrites it. Lines starting with # are comments.

| Column | Meaning |
|---|---|
| `gaul2024_gaul0_code` | The GAUL 2024 country (look it up in crosswalk_gaul2024_units.csv). Each country at most once. |
| `gaul2024_name` | The country name, for readability only. |
| `faostat_code` | The FAOSTAT area code to use; empty = no FAOSTAT code. |
| `note` | Who decided, when and why. |

### `crosswalk_review.md`

The questions for FAO, built from the two tables above: policy cases, units that are not one-to-one, units without a FAOSTAT code, codes that need confirmation, name differences.

### `reconciliation_by_country.csv`

One row per country that is one_to_one in the crosswalk (262), comparing the configurations over 1961-2025. Each metric appears once per comparison, with a prefix: AB = B minus A (new boundaries), BC = C minus B (border rule and weights), AC = C minus A (total change), C_legacy = C_legacy minus C (weights only), C_2deg = C_2deg minus C (2-degree public file instead of the 0.5-degree binary). Positive = the later configuration is warmer.

| Column | Meaning |
|---|---|
| `gaul2015_code, gaul2024_gaul0_code, name, gaul2015_name, iso3, faostat_code` | Identification of the country in both codings. |
| `<prefix>_n_years` | Years in 1961-2025 where both configurations have a metANN value. |
| `<prefix>_mean_diff` | Average of (later - earlier) metANN over those years, degC. Shows a systematic shift (one is consistently warmer). |
| `<prefix>_mean_abs_diff` | Average of |later - earlier| metANN, degC. The headline number: how much the published annual values move, whatever the sign. Used for the >0.05 / >0.1 / >0.2 counts and the maps. |
| `<prefix>_max_abs_diff` | Largest single-year |difference| in metANN, degC. |
| `<prefix>_trend_diff_per_decade` | Linear warming trend of the later configuration minus that of the earlier one, degC per decade (least-squares line through the common years; needs 30 years). Shows whether the change would alter the reported rate of warming. |
| `<prefix>_diff_last_year` | Difference in 2025, degC (blank if one of them has no 2025 value). |
| `<prefix>_monthly_mean_abs_diff` | Average |difference| of the monthly values, degC. Larger than the annual figure because monthly differences partly cancel within a year. |
| `n_cells_A, n_cells_B, n_cells_C` | Number of 0.5-degree cells used for the country in each configuration. |
| `cells_only_A, cells_only_B` | Cells used in A but not B, and in B but not A: how much the boundary update moved the country's footprint (Portugal: 20 cells only in B = Azores and Madeira). |
| `area_km2_fraction` | The country's area from the GAUL 2024 polygons (area fractions, configuration C), km2. |
| `area_inflation_full_vs_fraction` | Total area of every cell the country touches (what B counts) divided by its true area (what C counts). 1.3 for a large country; 16 for Mauritius, 700 for the Marshall Islands, where most of each touched cell is sea. |
| `A_share_w_shared_cells, B_share_w_shared_cells` | Share of the country's weight (in A or B) that comes from cells also used by another country. Under the full-cell rule those cells count fully for every country they touch. |
| `A_share_w_mostly_sea_cells, B_share_w_mostly_sea_cells` | Share of the weight that comes from cells less than half covered by land (land = all GAUL 2024 polygons together). |
| `A_share_w_shared_or_sea, B_share_w_shared_or_sea` | Share from cells that are shared, mostly sea, or both. High values explain large B -> C changes. |

### `reconciliation_gaul2024_all.csv`

Same BC_ and C_legacy_ metrics as above, for every GAUL 2024 unit (272), including those that are not one-to-one with GAUL 2015 (B and C both use GAUL 2024, so they can always be compared).

### `reconciliation_report.md, reconciliation_summary.json`

Summary counts (countries changing by more than 0.05, 0.1, 0.2 degC on average), the top 20 changes with their explanatory columns, the units not compared, and method notes. The JSON holds the same counts plus run times.

### `reconciliation_check_A.json`

The proof that configuration A reproduces the GISS delivery.

| Column | Meaning |
|---|---|
| `exact` | true when there are no differences above the tolerance and no missing-pattern mismatches. |
| `n_reference_files, n_values` | Files in GISS_OUTPUT (277) and values compared (687,514 = files x years x 17 columns). |
| `n_values_diff_gt_tol, max_abs_diff_beyond_tol, tolerance` | Values differing by more than 0.0015 degC (0) and the largest such difference. |
| `n_missing_pattern_mismatch` | Values missing (9999.0) in one but not the other (0). |
| `n_files_byte_identical` | Files identical to the last byte (277). |
| `files_only_in_A, problems` | Anything present on one side only, or other problems (none). |

### `map_reconcile_A_to_B.png, map_reconcile_B_to_C.png`

Each GAUL 2024 country coloured by its mean |metANN difference| (the _mean_abs_diff column); grey = not compared.

### `revision_check_giss_2025_vs_2024_by_unit.csv`

One row per file (country) present in both deliveries: how much GISS's own February 2026 delivery differs from the February 2025 one. Same columns appear in a pipeline run as qc_revisions_by_unit.csv when revision_previous is set.

| Column | Meaning |
|---|---|
| `file, name` | File name (GAUL 2015 code) and country name. |
| `n_compared` | Values present in both deliveries (years in both, 17 columns). |
| `n_revised_gt_threshold` | Values that changed by more than 0.1 degC. |
| `n_appeared, n_disappeared` | Values missing in the previous delivery but present now, and the reverse. |
| `max_abs_diff, mean_abs_diff` | Largest and average |change| over all columns, degC. |
| `max_abs_diff_metANN` | Largest |change| of the annual (metANN) value, degC (Aksai Chin 0.938). |
| `year_of_max, column_of_max` | Where the largest change is. |

### `revision_check_giss_2025_vs_2024_values.csv`

One row per flagged value (qc_revisions.csv in a pipeline run).

| Column | Meaning |
|---|---|
| `file, name, year, column` | Which value. |
| `previous, current, difference` | Old value, new value, new minus old (degC); blank when missing. |
| `kind` | revised (moved more than the threshold), appeared, disappeared. |

## Pipeline outputs (pipeline/outputs/<run_label>/)

### `temperature_change_admin0_long.csv`

The main output: one row per country x year x period that has a value (rows without a value are left out).

| Column | Meaning |
|---|---|
| `gaul0_code, gaul0_name, iso3_code, continent` | The country (GAUL 2024; with the GISS mask: gaul2015_code, gaul2015_name). |
| `faostat_code` | From the crosswalk; blank when the country has none. |
| `year, period, period_type` | Period = Jan..Dec (month), DJF/MAM/JJA/SON (season; DJF of 2001 = Dec 2000 + Jan + Feb 2001), Meteorological year (Dec-Nov, GISS's metANN), Calendar year (Jan-Dec, extra). |
| `element, unit` | temperature_change, degC. |
| `value` | Temperature anomaly relative to 1951-1980, degC, 3 decimals. |
| `coverage` | Share (0-1) of the country's weight that had data. For seasons and years: mean over their months, a missing month counting 0. |
| `coverage_tier` | full (coverage >= 0.8), moderate (0.5-0.8), limited (< 0.5). |
| `qc_flags` | LOW_COVERAGE: coverage < 0.8. OUTSIDE_HIST_RANGE: the value disagrees with the land around the country (country itself left out) in the same period by more than 5 standard deviations of its usual disagreement, after allowing a fixed offset, a scaling and a slow drift. FLAGGED_CELLS: at least 10% of the weight comes from cells flagged by the cell checks (range, implausible magnitude, and the neighbour check when it is switched on). SUBGRID_UNIT: country too small to contain a sample point. |

### `giss_csv/<code>.csv, data.zip`

The GISS delivery format: YEAR, JAN..DEC, D-J-F, M-A-M, J-J-A, S-O-N, metANN; 9999.0 = missing; one file per country, named by FAOSTAT code (prototype) or GAUL 2015 code (GISS setup); countries without a FAOSTAT code are named gaul0_code_<GAUL 2024 code>.csv.

### `units_admin0.csv`

One row per country.

| Column | Meaning |
|---|---|
| `n_features` | Number of polygons (GAUL 2024 admin-1 regions) that make up the country. |
| `n_cells` | Number of grid cells with a weight for this country. |
| `area_km2_on_grid` | True area from the area fractions (blank for the GISS mask, which has no fractions). |
| `area_km2_full_cell` | Total area of every cell the country touches. |
| `weight_method` | area_fraction, subgrid_fallback (country smaller than a sample spacing, put in one cell) or giss_mask. |
| `crosswalk columns` | Everything from the crosswalk table (see crosswalk_gaul2024_units.csv); area_km2_on_grid_crosswalk is the crosswalk's own area estimate. |
| `faostat_source` | Where the faostat_code comes from: crosswalk (proposed by crosswalk.py), override (faostat_overrides.csv) or empty (no code). |
| `faostat_note` | The note of the override, if any. |

### `weights_admin0.csv.gz`

The exact weights used: one row per (country, cell) pair.

| Column | Meaning |
|---|---|
| `unit` | Country code. |
| `cell` | Grid cell number = row x 720 + column on the 0.5-degree grid; row 0 = southernmost band (89.75S), column 0 = 179.75W. |
| `frac` | Fraction of the cell inside the country (1 with the GISS mask). |
| `w` | Weight used in the average: frac x cell area (prototype) or the legacy GISS row weight (full cell). |
| `area_km2, cell_area_km2` | frac x cell area, and the cell's full area. |

### `qc_units_admin0.csv`

Missing-data summary per country.

| Column | Meaning |
|---|---|
| `first_year_with_value` | First year with any monthly value. |
| `n_missing_months_since_<year>` | Months without a value since output_start_year. |
| `mean_coverage` | Average coverage over months that have data. |
| `n_months_flagged_cells` | Months in which flagged cells carry at least 10% of the weight. |
| `baseline_mean_offset_met_year_c` | Mean metANN over 1951-1980. GISTEMP anomalies are relative to 1951-1980, so this should be near 0; a larger offset means the stations covering the country changed over time. |

### `qc_missing_by_month.csv`

Per month: n_target_cells (cells in any country), n_valid_target_cells (of those, with data), n_valid_all_cells (whole grid), share_valid_target.

### `qc_cell_range_flags.csv`

Each cell-month flagged by the range check (default method: regional_drift).

| Column | Meaning |
|---|---|
| `year, month, lat, lon, value` | The flagged value and its cell centre. |
| `regional_mean` | Mean anomaly of the other cells with data in the 3 x 3 block of 5-degree boxes around the cell (about 1,500 km), same month and year. |
| `expected` | What the cell was expected to be given its surroundings: a + b x regional_mean + c x year, with a (offset), b (how strongly the cell follows its region) and c (slow drift) fitted for this cell and calendar month over the whole record. |
| `departure_c` | value - expected, degC. |
| `direction` | above_expected (warmer than its surroundings imply) or below_expected (colder). |
| `z_score` | How unusual the departure is: |departure - mean of the cell's other departures| / their standard deviation. Flagged above 5 (qc_range_regional_z). |
| `other methods` | qc_range_method = detrended_outlier (v0.5) writes the same columns without regional_mean (expected = 31-year running mean). qc_range_method = record (v0.3-v0.4) writes direction (above_max / below_min), other_values_bound, margin_c, exceedance_c. |

### `qc_cell_neighbour_flags.csv`

Each cell-month flagged by the neighbour check. The check is optional and off by default (qc_neighbor_check = false), so this file has only a header unless it is switched on.

| Column | Meaning |
|---|---|
| `value, neighbour_median, difference_c` | The cell's value, the median of its 8 neighbours about 250 km away (those with data), and the difference. |
| `n_valid_neighbours` | How many of the 8 neighbours had data (at least 3 needed). |
| `threshold_c` | The threshold this value had to exceed: 8 x the standard deviation of the cell's difference from its neighbour median in the same calendar month of all other years; 2.0 where the cell has fewer than 30 other years. |

### `records_admin0.csv`

New records for each country and period, set in the report year (default: the last year with data; records_from_year to start earlier). A record means warmer (or colder) than every earlier year of the same country and period, with at least 30 earlier years; ties do not count.

| Column | Meaning |
|---|---|
| `gaul0_code, gaul0_name, iso3_code, faostat_code` | The country (with the GISS mask: gaul2015_code, gaul2015_name); faostat_code blank if none. |
| `year, period, period_type` | When the record was set: a month (Jan..Dec), a season (DJF, MAM, JJA, SON), the meteorological year (Dec-Nov, metANN) or the calendar year. |
| `record` | high (warmer than every earlier year of that period) or low (colder than every earlier year). |
| `value` | The new record, degC (anomaly vs 1951-1980). |
| `previous_record, previous_record_year` | The record it broke, and the year that record was set. |
| `margin_c` | By how much the old record was broken, degC. |
| `n_earlier_years` | Earlier years with a value for that country and period (at least 30 for a record to count). |

### `records_by_year_admin0.csv`

Records set in every year of the record, counted over all countries: shows how often records are broken over time.

| Column | Meaning |
|---|---|
| `year` | Every year with data. |
| `n_units_with_annual_value` | Countries with a meteorological-year value that year. |
| `annual_record_highs, annual_record_lows` | Countries whose meteorological year (Dec-Nov) set a record high / low. |
| `monthly_record_highs, monthly_record_lows` | Country-months that set a record high / low (a country can set up to 12 a year). |
| `units_with_a_monthly_record_high` | Countries with at least one record-high month that year. |

### `map_records_<year>.png`

countries coloured by how many months of that year set a record high (1-12, yellow to dark red); near-white = no record month; hatching = record-high meteorological year (Dec-Nov); dark grey = no value for that year; sea in light blue. A country can be hatched but white: its year was the warmest on record although no single month was. Drawn only with polygon boundaries.

### `baseline_statistics_admin0.csv`

Per country and period: baseline (1951-1980), baseline_mean_c and baseline_std_c (sample standard deviation, needs 20 years).

### `qc_report.md, qc_summary.json, provenance.json, run.log`

QC summary (human and machine readable); what was run (settings, file checksums, versions, timing); the log.

