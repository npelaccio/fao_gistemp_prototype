<!-- Generated from GUIDE.html by tools/guide_to_markdown.py; edit GUIDE.html, then rerun. -->
*FAOSTAT Temperature change on land · v0.8.0*

# GISTEMP to GAUL, explained

What was built, why each piece exists, and how to read every number it produces. Written for the people who will run, review and extend the work.

## Contents

- [The two folders](#the-two-folders)
- [The master configuration](#the-master-configuration)
- [What the pipeline does](#what-the-pipeline-does)
- [Configurations A, B and C](#configurations-a-b-and-c)
- [The 0.5° temperature file](#the-05-temperature-file)
- [Boundary source: shapefile vs GISS mask](#boundary-source-shapefile-vs-giss-mask)
- [Border cells and latitude weights](#border-cells-and-latitude-weights)
- [Scanline rasterisation](#scanline-rasterisation)
- [Averaging and coverage](#averaging-and-coverage)
- [Seasons and years](#seasons-and-years)
- [New records](#new-records)
- [Quality control](#quality-control)
- [The crosswalk: GAUL 2015 → GAUL 2024 → FAOSTAT](#the-crosswalk-gaul-2015--gaul-2024--faostat)
- [The reconciliation](#the-reconciliation)
- [Every report column](#every-report-column)
- [Open decisions](#open-decisions)

![Warming stripes, 1961-2025](docs/guide_images/stripes.png)

*Annual (December–November) temperature change, unweighted mean of the 221–234 countries with a FAOSTAT code, from the prototype run (configuration C). From +0.24 °C in 1961 to +1.58 °C in 2025, relative to 1951–1980; warmest year 2024 (+1.95 °C).*

GISS sends FAO a file of country temperature anomalies every year. The code that makes it (`read_binary.py`) works, but it uses the 2015 edition of FAO's country boundaries, counts every grid cell a country touches in full, and is not documented or parameterised. This project rebuilt it as one configurable workflow that can do two things:

- **Reproduce what GISS does today, exactly.** With the "GISS setup" settings, all 277 files GISS delivered in February 2026 come out identical to the last byte.
- **Run an improved method.** GAUL 2024 boundaries, border cells weighted by how much of them is inside the country, true cell areas.

Because one program does both, the difference between old and new can be measured one change at a time. The answer is that the method change is small: the median country moves by about 0.01 °C, and no country's annual values move by more than 0.12 °C on average.

- **277 / 277** delivered files reproduced byte-identically
- **0.012 °C** median change per country, old → new method
- **12 of 251** countries changing by more than 0.05 °C
- **25%** of values GISTEMP itself revised by >0.1 °C between the 2024 and 2025 deliveries

## The two folders

The project folder `fao_gistemp_prototype/` now has two layers.

#### `pipeline/`: the tool

Everything needed to produce the country values and nothing else: `gistemp_to_gaul.py`, its helper `reproduce_giss_fao.py`, two ready configs (`prototype.json`, `giss_setup.json`), the FAOSTAT code tables, tests and its own README. Copy this folder anywhere and it runs.

#### the project folder: the evidence

`crosswalk.py` (builds the FAOSTAT code tables), `reconcile.py` (runs and compares A, B, C), `revision_check.py`, the `reports/` and this guide. These scripts import the workflow from `pipeline/`, so there is one copy of the code.

The crosswalk is the one bridge between them: `crosswalk.py` writes its tables to `reports/` and copies the two the pipeline needs into `pipeline/crosswalk/`.

## The master configuration

Every run is described by a configuration file: two in `pipeline/configs/` (prototype, GISS setup) and five in `configs/` (reconciliation runs A to C_2deg), plus `config_paths.json` with the input file locations. Instead of editing those one by one, edit **`config_master.json`** in the project folder and run `python configure.py`, which rewrites all of them and checks every setting.

| Part of the master | What it holds | Example |
|---|---|---|
| `paths` | where the input files are | `"BINARY": "/Volumes/…/out_data_ghcnv4_ersstv5.250"` |
| `common` | settings shared by every run (period rules, coverage tiers, all QC settings) | `"qc_range_z": 4.0`, `"qc_neighbor_check": false` |
| `pipeline_runs` | what is particular to `prototype` and `giss_setup` | `"border_rule": "area_fraction"` |
| `reconciliation_runs` | what is particular to A, B, C, C_legacy, C_2deg | `"boundary_source": "giss_mask"` |
| `crosswalk` | settings of `crosswalk.py` | `"one_to_one_share": 0.9` |

For each run, the pipeline's built-in defaults are overridden by `common`, then by the run's own settings. `{BINARY}`, `{MASK}`, `{PROJECT_DIR}` and similar are replaced by the paths of those names, so a file location is written once. Change a QC threshold once in `common` and every run uses it. `reconcile.py` and `crosswalk.py` read the master directly. Someone using only the `pipeline/` folder can still edit its two config files by hand.

**Before sending anything to FAO**, run `python configure.py --check`. It changes nothing; it lists config files that no longer match the master and outputs that were made by a different version of the pipeline script (every run records the script's version and fingerprint in `provenance.json`), and exits with an error if there are any. That is the check that would have caught outputs stamped 0.2.0 and 0.3.0 after the script had moved on.

## What the pipeline does

1. **Read the temperatures.** A grid of monthly temperature anomalies (°C relative to 1951–1980) from January 1880. Normally the GISS 0.5° file; the public 2° netCDF also works.
2. **Decide which grid cells belong to which country, and how much each counts.** This is where the old and new methods differ (boundary source, border rule, latitude weights).
3. **Average.** For every country and month, a weighted average of its cells that have data.
4. **Build seasons and years** with GISS's rules for missing months.
5. **Check and write.** Quality-control flags, the long table, the files in GISS's delivery format, maps, a QC report and a record of exactly what was run.
6. **Check for records.** List every month, season and year in which a country was warmer (or colder) than in any earlier year, count the records of every year since 1880, and map the latest year's (see [New records](#new-records)).

## Configurations A, B and C

Going from the old method to the new one changes three things at once: the boundaries, how border cells count, and the latitude weights. If you only compare old and new, you cannot tell which change caused what. So the reconciliation runs intermediate configurations, each differing from the previous one in a single respect:

|  | Boundaries | Border cells | Latitude weights | What the step from the previous row isolates |
|---|---|---|---|---|
| **A** | GISS mask (GAUL 2015) | full cell | GISS formula | nothing: must equal the GISS delivery |
| **B** | GAUL 2024 polygons | full cell | GISS formula | A → B: the new boundaries |
| **C** | GAUL 2024 polygons | area fraction | exact area | B → C: the border rule (and weights) |
| C_legacy | GAUL 2024 polygons | area fraction | GISS formula | C → C_legacy: the weights alone |
| C_2deg | GAUL 2024 polygons | area fraction | exact area | C → C_2deg: public 2° file instead of the 0.5° file |

| Step | Countries | > 0.05 °C | > 0.1 °C | > 0.2 °C | Median | Largest |
|---|---|---|---|---|---|---|
| A → B (boundaries) | 253 | 2 | 0 | 0 | 0.004 | 0.065 Portugal |
| B → C (border rule) | 252 | 15 | 2 | 0 | 0.011 | 0.114 St Helena |
| A → C (total) | 251 | 12 | 2 | 0 | 0.012 | 0.122 |
| C → C_2deg (input grid) | 252 | 134 | 67 | 10 | 0.053 | 0.376 |

Mean absolute difference of the annual (metANN) value, 1961–2025, °C. "Countries" counts the GAUL 2015 units that match one GAUL 2024 unit one-to-one and have data. The weights alone (C → C_legacy) change no country by more than 0.005 °C.

## The 0.5° temperature file

`out_data_ghcnv4_ersstv5.250` is the file GISS's code reads. Despite "ersstv5" in its name it is **land only** (GISTEMP with 250 km smoothing). It is a Fortran binary: one record per month, each holding an 80-character title such as `January_1880 … Anomaly vs 1951-1980` and 360 × 720 numbers (0.5° cells, row 0 at the South Pole, column 0 at 180°W). `9999.0` means no data. The pipeline maps the 1.8 GB file into memory without loading it, checks every record's length markers, works out the number of months from the file size, and checks the first and last titles.

**Something we found while testing the QC:** the file is "blocky". In September 2025, 88% of cells hold exactly the same value as their eastern neighbour. Along a row the same number repeats over about 5 cells near the equator and about 18 cells at 70°N. Here is a real patch over northern France:

![Real 0.5-degree anomalies over northern France, September 2025](docs/guide_images/grid_patch.png)

*September 2025 anomalies (°C), 0.5° cells from 2.25°E to 9.75°E, 49.75°N (top) to 47.25°N. Identical values run across 5, 9 and 2 cells.*

That pattern fits how GISTEMP works: the analysis is computed on 8,000 equal-area boxes, which get wider in longitude toward the poles, and the box values appear to be copied onto the 0.5° grid. It is worth confirming with whoever runs `mkTsMap`. Two consequences:

- The 0.5° file does not hold more climate detail than the boxes. Its advantage over the public 2° file is that its smaller cells follow country borders more closely, and it is the same data version GISS delivers.
- Comparing a cell with its adjacent cells mostly compares it with copies of itself. The optional neighbour check therefore looks about 250 km away (see [Neighbour check](#the-neighbour-check-optional)).

## Boundary source: shapefile vs GISS mask

The pipeline needs to know which cells belong to which country. There are two sources (setting `boundary_source`).

#### `shapefile` polygons (prototype)

- FAO's GAUL 2024 boundary file: the outline of every country, as lines of coordinates (28 million points).
- The pipeline measures, for each cell, what fraction lies inside each country (0 to 1).
- Can be updated whenever FAO releases new boundaries.
- Countries are keyed on the GAUL 2024 code (`gaul0_code`), a new numbering.

#### `giss_mask` `grid_data.npy` (GISS setup)

- A file GISS built from FAO's 500 m GAUL 2015 raster. For each of the 259,200 cells it lists the GAUL 2015 codes found in that cell, e.g. `[17]` or `[17, 40781]`.
- Presence only: no fractions. A cell with one 500 m pixel of a country counts like a cell fully inside it.
- 275 codes, 95,269 land cells, 4,982 cells listing 2 to 4 countries.
- Stored as a Python "pickle", which can run code when opened, so the pipeline opens it only through a restricted reader that allows nothing but numpy arrays.

## Border cells and latitude weights

Once the pipeline knows which cells touch a country, it must decide how much each one counts in the average. Two settings control that.

**`border_rule`.** With `area_fraction` (prototype) a cell that is 30% inside a country counts 0.3. With `full_cell` (GISS) every cell the country touches counts fully, and a cell on a border counts fully for both countries. The figure below draws an imaginary coastal country A with a land neighbour B on a 10 × 7 grid of cells and computes both versions.

![Country A and B on a grid: polygons, area fractions and full cells](docs/guide_images/border_rule.png)

*Numbers are A's weight in each cell; cells marked B also count fully for country B under full_cell.*

For a large country the two rules give almost the same average, because border cells are a small share of its cells. For a small island state they do not: under `full_cell` Mauritius counts 16 times its real area, most of it sea, and the Marshall Islands about 700 times. The temperature file is land only, so those sea cells usually have no data; when they do (cells near the coast), they pull the average toward a wider area. That is why the largest B → C changes are islands.

With polygons, `full_cell` needs a test for "touches": a cell counts if any sample point falls inside the country or a vertex of its outline lies inside the cell. The vertex part catches slivers too thin to contain a sample point, which GISS's 500 m pixels would have caught.

**`lat_weights`.** A 0.5° cell near the pole is much smaller than one at the equator, so cells are weighted by their size.

- `exact_area` (prototype): the true area of the cell on a sphere, in km².
- `legacy_giss`: `read_binary.py`'s formula, `round(|cos(0.017453292 × (0.5·i − 89.5))|, 4)` for row *i*. It is the cosine of latitude, but taken 0.25° north of the cell centre, rounded to 4 decimals, so the northernmost row gets weight 0. It is kept only to reproduce GISS exactly; the difference to exact areas is at most 0.005 °C for any country.

## Scanline rasterisation

To find what fraction of a cell lies inside a country, the pipeline lays a lattice of sample points over the cell (10 × 10 per 0.5° cell, so 0.05° apart), counts how many fall inside, and weights each by the cosine of its latitude. With 28 million outline points and millions of sample points, the usual approach of asking "is this point inside?" one point at a time is far too slow.

"Scanline" is the standard trick from computer graphics for filling shapes. Take one horizontal row of sample points. Find every place where the country's outline crosses that row and sort the crossings from west to east. Going east, you enter the country at the 1st crossing and leave at the 2nd, enter at the 3rd and leave at the 4th, and so on. Every point between an odd crossing and the next even one is inside. One sort per row replaces millions of individual tests.

![A scan row crossing a polygon outline four times](docs/guide_images/scanline.png)

*One scan row (dashed) crosses the outline four times. Points between crossings 1–2 and 3–4 are inside (filled); the gap 2–3 is a bay. Every row is handled the same way.*

It uses exactly the same sample points as the earlier point-by-point method and gives the same fractions (tested to 10^−16 on real countries), 10 to 30 times faster. The full GAUL 2024 layer takes about 10 seconds on the 0.5° grid. The old method remains available as `weights_algorithm = point_in_polygon`.

## Averaging and coverage

For each country and month:

`value = Σ (weight × anomaly) / Σ weight, over the country's cells that have data`

Cells without data are left out of both sums. They are not treated as 0 °C, which would pull data-poor early decades toward zero.

**Coverage** is the share of the country's total weight that had data that month, from 0 to 1. A country with half its land observed has coverage 0.5. GISS publishes a value whenever any cell has data, and the pipeline now does the same by default (`min_valid_coverage = 0`). Instead of withholding values, every value carries its coverage and a **coverage tier**: `full` 0.8 or more, `moderate` 0.5 to 0.8, `limited` below 0.5. FAO can then decide what to publish or flag.

## Seasons and years

The GISS rules, applied exactly as `read_binary.py` does:

1. Round each month to 3 decimals.
2. Seasons: DJF (previous December, January, February), MAM, JJA, SON. A season is the mean of its months if at most one of the three is missing.
3. metANN, the meteorological year from December to November, is the mean of the four seasons if at most one season is missing.
4. Round to 3 decimals.

The task brief's test case, country 2 (Aksai Chin) in 1883:

| Season | Months used | Missing | Value |
|---|---|---|---|
| DJF | Dec 1882 –, Jan –, Feb – | 3 | missing |
| MAM | −1.789, 1.507, −0.581 | 0 | −0.288 |
| JJA | 0.141, –, 0.334 | 1 | 0.237 |
| SON | –, −1.179, −1.546 | 1 | −1.363 |
| **metANN** | mean of MAM, JJA, SON | 1 season | **−0.471** |

The pipeline adds a **calendar year** (January to December), which GISS does not produce. It is the mean of all 12 months and needs all 12. Periods not over yet, such as a year in progress, are not reported. For seasons and years, coverage is the mean over their months, a missing month counting 0, so a season built from 2 of 3 months has coverage of at most 0.67. The v0.1 rules (every month required) remain available as `period_rules = strict`.

## New records

Every run lists, for each country, the months, seasons and years that were warmer (or colder) than every earlier year, and draws them on a map. Records report the warming on purpose. The quality checks in the next section do the opposite: the range check is built to find errors, not warming.

- **What counts as a record:** a country value higher than every earlier year of the same period (say, every earlier March), with at least 30 earlier years so that a short series does not set trivial records. Equal values do not count.
- **Which periods:** all of them in one table: the 12 months, the 4 seasons, the meteorological year (Dec–Nov, GISS's metANN) and the calendar year. Filter on `period_type`.
- **Which years:** by default the last year with data (the year just delivered); `records_from_year` reports from an earlier year on. A second table counts the records of every year since 1880.
- **A record year without a record month is possible.** A year is the average of its months: if every month is very warm but none is the warmest ever for that month, the year can still beat every earlier year. In 2025 this happened in Kazakhstan, Pakistan, Ireland, the Isle of Man and Norway, which appear hatched but white on the map.
- **Records are not errors.** They are reported separately from the QC flags. A value can be both a record and flagged by the range check, which is a reason to look at it closely.

> **2025 in the prototype run**
>
> In 2025, **98** of 246 countries set at least one record-high month (152 country-months in all), and **17** had their warmest meteorological year on record, led by Kazakhstan (+3.32 °C, beating 2020 by 0.47 °C) and Kyrgyzstan (+3.04 °C, beating 2022 by 0.39 °C). No country set a record low in any period. 2024 was more extreme: 134 countries had a record-high year and 219 at least one record-high month. Over 2016–2025, on average 51 countries a year set an annual record high and 1 country-month a year set a record low, against 11 and 16 in 1951–2000.

![Map of new country temperature records in 2025](docs/guide_images/map_records_2025.png)

*map_records_2025.png from the prototype run: colour = number of months in 2025 that set a record high for that country; near-white = none; hatched = record-high meteorological year (Dec 2024–Nov 2025); dark grey = no value.*

Files: `records_admin0.csv`, `records_by_year_admin0.csv`, `map_records_<year>.png`, and section 9 of `qc_report.md`. Settings: `records_report` (on), `records_from_year`, `records_min_years` (30), `records_lows` (on).

## Quality control

Every check **flags** values for a person to look at. None changes or removes a value. The checks work at two levels: individual grid cells, then the country values built from them.

| Check | Question it asks | Default rule | Where to look |
|---|---|---|---|
| Structure | Is the file what we expect? | grid size and spacing, months in order, record markers, no value beyond ±20 °C | qc_report §2 |
| Missing data | Did the latest update arrive complete? | latest month's share of country cells with data is not more than 5 points below the previous 12 months | qc_missing_by_month.csv |
| [Range](#the-range-check) | Does this value disagree with the land around it more than usual? | compared with the mean of the surrounding ~1,500 km in the same month and year (allowing an offset, a scaling and a slow drift), departs by more than 5 standard deviations of its usual disagreement | qc_cell_range_flags.csv |
| [Neighbour](#the-neighbour-check-optional) `off by default` | Does this cell disagree with the cells around it more than it usually does? | optional (`qc_neighbor_check = true`): differs from the median of 8 cells about 250 km away by more than 8 × its usual difference for that calendar month | qc_cell_neighbour_flags.csv |
| Propagation | Does a country value lean on flagged cells? | `FLAGGED_CELLS` when cells flagged by the range check (or the neighbour check, when on) carry 10% or more of its weight; `LOW_COVERAGE` below 0.8 | qc_flags column |
| Country range | Is this a country record? | same rule as the cell range check, on country series | `OUTSIDE_HIST_RANGE` |
| Boundaries | Is the boundary file sound? | empty or invalid shapes, duplicate codes, overlapping polygons, countries smaller than a sample spacing | qc_report §6 |
| [Revisions](#the-revision-check) | What changed since the last delivery? | any value moved more than 0.1 °C, appeared or disappeared | qc_revisions.csv |

### The range check

The range check looks for values that are out of character, the typical signature of a bad station, a transcription error or a processing fault. The hard part is telling an error apart from real climate: warming, a cold winter over a whole continent, an El Niño year. The method went through three versions, each fixing a problem found in the one before.

- **v0.3–v0.4, record rule:** flag a value that beats every other year by a margin. In a warming world that mostly flags warming: record highs after 2000 outnumbered those before 1950 by 8 to 1.
- **v0.5, 31-year running mean:** subtract the mean of the surrounding ±15 years, then flag outliers. Flags spread out over the record, but at the end of the record the window is one-sided. For 2025 the "expected" value is the mean of 2010–2024, which lags behind the warming, so 2021–2025 had **3.5 times** the flag rate of 1951–2000, almost all warm (92 against 26 cold per 100,000 cell-months). Station coverage was unchanged (832,000 against 846,000 cell-months a year), so this was the method, not station loss.
- **v0.6, regional comparison (current):** no time window at all. Each value is compared with its surroundings *in the same month and year*.

### How the regional comparison works

![The region of one cell: 3 x 3 boxes of 5 degrees](docs/guide_images/region.png)

*The region of one cell (dark square): the 3 × 3 block of 5° boxes around its own box, about 1,500 km across. Every other cell with data in the block (dots) is averaged; the cell itself is left out.*

For each cell and each calendar month (say, every October in one cell in western Siberia):

1. **Regional mean, R.** For each year, the average anomaly of all the other cells with data in its region that month. This series carries everything the region shares: the warming, a cold October across Siberia, the large-scale patterns of an El Niño year.
2. **Fit the cell to its region, once, over the whole record:** expected = a + b × R + c × year. Every year gets the same weight in this fit, so there is no edge: 1880 and 2025 are treated like 1950. One wrong value among ~146 years barely moves the fitted line.
   - **a**, an offset: the cell may run a little warmer or colder than its region on average.
   - **b**, a scaling: a coastal cell may swing less than its region and a continental one more (b below or above 1).
   - **c**, a slow drift: a cell may warm a little faster or slower than its surroundings over 146 years (a city, a mountain, a change in the stations behind it). Without this term, those cells piled up flags at the end of the record.
3. **Departure** = value − expected. Warming and region-wide swings cancel, because they are in R. What is left is the cell's own disagreement with its surroundings.
4. **Flag** the value if its departure is more than **5 standard deviations** from the cell's other departures (the value itself left out, so an error cannot hide by inflating the spread it is judged against).

**A real example from the run.** One cell at 56.25°N 74.25°E in October 1920 reads −0.06 °C. Its surroundings that month averaged −4.42 °C, a very cold October across the region. From how this cell has related to its region over 146 Octobers, it was expected to be −4.14 °C. It is 4.08 °C warmer than that, 7.2 standard deviations of its usual disagreement, so it is flagged. A plain "is this year unusual?" check would not flag it: −0.06 °C is a perfectly ordinary October for that cell. It is only odd because everything around it was very cold.

**Countries** (`OUTSIDE_HIST_RANGE`) work the same way. A country's reference is the mean of the cells in the boxes it touches plus the boxes around them, the country's own cells left out, so a country is compared with the land around it.

> **Result on the real file (prototype run, 1880–2025)**
>
> **37,876** flagged cell-months. Warm and cold flags are balanced in every period, and in a test with 3,000 errors planted in the data the check caught **97%** of them, against 60% for v0.5 and 47% for v0.4, while flagging the same total. Country values marked `OUTSIDE_HIST_RANGE` since 1961: 66.

| Period | Flags per 100,000 cell-months | vs 1951–2000 | Warm | Cold |
|---|---|---|---|---|
| 1880–1900 | 149.1 | 5.6× | 74.4 | 74.6 |
| 1901–1950 | 45.5 | 1.7× | 21.3 | 24.2 |
| 1951–2000 | 26.5 | 1.0× | 14.0 | 12.5 |
| 2001–2020 | 40.8 | 1.5× | 14.2 | 26.6 |
| 2021–2025 | 75.4 | 2.8× | 33.5 | 41.9 |

The remaining highs are about the data, not the method: warm and cold flags are balanced. The 1880s had few, scattered stations, so their values really are noisier. Recent years are not uniformly high: 2021 and 2022 are at 1.5× and 1.0×, while 2015–16 and 2023–25 (3.8×, 4.3×, 2.3×, 5.6×, 3.9×) were strong El Niño years with patchy regional patterns, possibly with late-reporting stations in 2025.

**What it cannot see:** an error that shifts a whole region at once (all stations across 1,500 km wrong in the same way), because the reference moves with it. That would need a different kind of check.

**How the options compared** on the same file, each set to flag the same total (40,007), with the same 3,000 planted errors:

| Range check | Other years used? | 2021–2025 rate vs 1951–2000 | Planted errors caught |
|---|---|---|---|
| 31-year running mean (v0.5) | ±15 years | 3.5×, mostly warm | 60% |
| Straight line within ±15 years | ±15 years | 3.3×, balanced | 58% |
| Region, same year, fixed relation | none | 15×, mostly warm | 89% |
| **Region, same year, with slow drift (v0.6)** | **none** | **2.7×, balanced** | **97%** |

Settings: `qc_range_region_deg` (5), `qc_range_region_boxes` (3), `qc_range_region_min_cells` (10), `qc_range_regional_z` (5), `qc_range_from_year` (flag only recent years). The earlier methods remain available as `qc_range_method = detrended_outlier` or `record`.

### The neighbour check (optional)

> **Off by default since v0.4.0**
>
> The neighbour check is not run unless `qc_neighbor_check = true`. Its threshold (k = 8) is a judgement call that has not yet been reviewed against a sample of flags, and on this file the check needed re-engineering (below). With it off, a 0.5° run takes about 75 seconds and 3.2 GB instead of about 3 minutes and 5 GB, and `FLAGGED_CELLS` then comes from the range check alone (1,241 country values since 1961 with the v0.5 range check). The rest of this section describes what the check does when you switch it on.

Each cell is compared with the median of 8 surrounding cells. Temperature anomalies are smooth over hundreds of kilometres, so a cell far from all its neighbours suggests a bad station or a processing error.

**What was wrong in v0.2:** the 8 neighbours were the adjacent cells and the threshold a fixed 2 °C. Because the 0.5° file repeats box values ([above](#the-05-temperature-file)), 65% of those comparisons were with an identical copy of the cell, and flags only appeared where blocks meet. More than half of all flags (51%) were north of 60°N, where winter anomalies swing widely.

Two obvious repairs both fail. Comparing with genuinely separate cells while keeping 2 °C flags 625,000 cell-months since 1951, because real neighbours 250 km apart often differ by more than 2 °C in a month. Scaling the threshold by the cell's own year-to-year variability (the v0.2 `scaled_std`) gives thresholds of 4.5 to 8 °C, which flag almost nothing anywhere.

> **What the check does when switched on**
>
> **Neighbours about 250 km away** (`qc_neighbor_distance_km = 250`), roughly one GISTEMP box and the smoothing radius: 4 rows north and south on the 0.5° grid, and more columns toward the poles (4 at the equator, 9 at 60°N, 13 at 70°N). At this distance only 19% of comparisons are copies.
>
> **A threshold based on how much this cell usually disagrees with those neighbours:** 8 × the standard deviation of (cell − neighbour median) for that calendar month (`qc_neighbor_threshold_mode = difference_std`, `qc_neighbor_k = 8`). The spread is computed from the *other* years only, so a large error cannot raise its own threshold. Where a cell has fewer than 30 other years, the fixed 2 °C is used.
>
> Prototype run with the check on: **34,488** flags over the whole record (was 22,768), **27%** north of 60°N (was 51%), 516 in 2025. (These counts were measured with the v0.4 range check.) The factor 8 was chosen to keep the volume of flags similar to before; at k = 6 there would be 86,580, at k = 10, 22,145. `qc_neighbor_distance_km = 0` with `qc_neighbor_threshold_mode = fixed` restores the old rule.

### The revision check

GISTEMP is recomputed from scratch every year. Late station reports, corrections and homogenisation changes alter past values, so last year's file and this year's differ even for 1890. The revision check compares a new delivery with the previous one, value by value, and lists everything that moved more than 0.1 °C or appeared or disappeared. Set `revision_previous` to last year's zip, or run `revision_check.py`.

Between GISS's own 2024 and 2025 deliveries, **129,861 of 518,511 values (25%)** moved more than 0.1 °C, in 248 of 277 countries. The largest annual-value revisions are 0.9 to 1.2 °C, in early, data-poor years (Bahamas 1.24 °C, Aksai Chin 0.94 °C). Those year-to-year revisions are larger than any change of method in this project, which is useful context when FAO weighs the method change.

## The crosswalk: GAUL 2015 → GAUL 2024 → FAOSTAT

FAOSTAT publishes under its own area codes. FAO's `mapping.csv` links GAUL 2015 codes to FAOSTAT codes, but the new boundaries use GAUL 2024 codes. The crosswalk finds, for each GAUL 2015 country, its GAUL 2024 successor, and carries the FAOSTAT code across.

**How.** Both boundary files are drawn on the same lattice of points 0.025° apart (about 2.8 km). Each point is labelled with the GAUL 2015 country and the GAUL 2024 country it falls in. Counting points per pair, weighted by their area, gives the area every pair of countries shares.

**Why not the formula in the brief** (fraction2015 × fraction2024 × cell area, summed per cell)? It treats the two layers as independent inside a cell. Take a cell split 60/40 between Luxembourg and Belgium in both layers. The real overlap is Luxembourg-Luxembourg 60%, Belgium-Belgium 40%, nothing crossed. The formula gives Luxembourg-Luxembourg 36%, Luxembourg-Belgium 24%, Belgium-Luxembourg 24%, Belgium-Belgium 16%. Along every border, 0.6 × 0.4 = 24% of the cell moves to the wrong pair. For a small country, border cells are a large share of the area, so Luxembourg, Andorra, San Marino, Singapore and Gambia came out as false "splits". Counting point by point avoids that. The brief's formula is still available as an option.

**Match types.** `best_share` is the share of the GAUL 2015 country inside its best GAUL 2024 match; `reverse_share` is the share of that GAUL 2024 country made of this GAUL 2015 country.

| Type | Rule | Count | Examples |
|---|---|---|---|
| `one_to_one` | both shares 0.9 or more | 262 | Luxembourg (0.992 / 0.990) |
| `merged` | mostly inside one GAUL 2024 unit that is mostly something else | 13 | Azores and Madeira → Portugal; Gaza Strip → Palestine; 7 US islands → US Minor Outlying Islands |
| `split` | best share below 0.9 | 1 | Netherlands Antilles → Curaçao (55%), Bonaire etc. (40%), Sint Maarten |
| `no_match` | nothing found | 0 |  |

**Small units.** Below 100 km², a handful of sample points is too noisy, and tiny territories were drawn very differently in 2015 and 2024. GAUL 2015 Monaco is a rough 19-point shape of 8 km²; GAUL 2024 Monaco is 2.5 km² and barely overlaps it. Small units are therefore matched by location: first a small GAUL 2024 unit inside them (or one that locates back to them), then the GAUL 2024 unit containing their centre, then the nearest one (distance reported; Navassa Island has no GAUL 2024 polygon and goes to Haiti, 56 km away).

**FAOSTAT codes for GAUL 2024 units.** A GAUL 2024 unit takes the FAOSTAT code of the GAUL 2015 unit that makes up most of it, if that unit has a code, is not split, and has this GAUL 2024 unit as its own best match. 241 of 272 units get a code and no code is used twice. The rest, and the doubtful cases, are in `reports/crosswalk_review.md` as questions for FAO.

### How FAOSTAT codes flow, and how FAO changes them

FAOSTAT codes are **labels only**: they never change a temperature value. Every GAUL 2024 country gets its values whether or not it has a code.

**Today**, GISS delivers one file per GAUL 2015 country (`1.csv`, `148.csv`, …). FAO's own `mapping.csv` has one row per GAUL 2015 code: `ADM0` (the GAUL 2015 code), `FS` (its FAOSTAT code, 0 = none) and an unused pixel count. FAO looks up each file's code in it to know which FAOSTAT area it belongs to; files with FS = 0 are not published.

**With GAUL 2024**, the codes pass through three layers:

| Layer | File | Written by |
|---|---|---|
| 1. FAO's GAUL 2015 table | `mapping.csv` | FAO (input) |
| 2. Proposed codes for GAUL 2024 countries | `pipeline/crosswalk/crosswalk_gaul2024_units.csv` (`faostat_code`, reason in `faostat_rule`) | `crosswalk.py`; rewritten whenever it runs |
| 3. FAO's decisions | **`pipeline/crosswalk/faostat_overrides.csv`** | FAO, by hand; never rewritten by any script |

On every run the pipeline reads layer 2 and applies layer 3 on top. The final codes appear as `faostat_code` in the long, records and units tables and in the names of the GISS-format files. The units table also records where each code came from (`faostat_source`: crosswalk or override) and the note (`faostat_note`).

**To change a code**, FAO adds a row to the overrides file: the GAUL 2024 code (look it up in the crosswalk table), the FAOSTAT code (empty = no FAOSTAT code) and a note saying who decided and why. Lines starting with `#` are comments. For example (illustrative, not decisions):

```
gaul2024_gaul0_code,gaul2024_name,faostat_code,note
261,Palestine,299,FAO decision 2026-12: publish under FAOSTAT 299
340,Aland Islands,,FAO decision 2026-12: no separate FAOSTAT series
```

The next run applies them. A row that cannot be applied (a GAUL code that does not exist, the same country twice, a code that is not a number) stops the run with a clear message; a FAOSTAT code given to two countries produces a warning. The QC report and `provenance.json` list every override applied. Editing the crosswalk table itself would not last: `crosswalk.py` rewrites it. The questions FAO needs to answer are in `reports/crosswalk_review.md`, which also points to this file.

## The reconciliation

`reconcile.py` runs the five configurations and first checks that A reproduces GISS's delivery: same values to 0.0015 °C, same missing values, files treated as matching when GISS wrote an all-missing placeholder (0.csv, 32.csv). If A fails, it stops. Then, for every country that is one-to-one in the crosswalk, it compares the annual series over 1961–2025, always as later minus earlier configuration:

- **mean difference**: a systematic shift (is the new method warmer for this country?);
- **mean absolute difference**: the typical size of the change in any year, whatever the sign (the headline number);
- **maximum absolute difference**: the worst single year;
- **trend difference**: the change in the fitted warming rate, °C per decade;
- **2025 difference** and **monthly mean absolute difference**;
- and explanatory columns: cells used, area inflation of the full-cell rule, and how much weight comes from cells shared with another country or mostly sea.

## Every report column

The same reference is in `reports/README.md`.

### Comparison reports (reports/)

#### `crosswalk_gaul2015_gaul2024_faostat.csv`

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

#### `crosswalk_gaul2024_units.csv`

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

#### `pipeline/crosswalk/faostat_overrides.csv`

FAO's decisions on FAOSTAT codes for GAUL 2024 countries, applied by the pipeline on top of the codes in crosswalk_gaul2024_units.csv on every run. Written by hand; no script ever rewrites it. Lines starting with # are comments.

| Column | Meaning |
|---|---|
| `gaul2024_gaul0_code` | The GAUL 2024 country (look it up in crosswalk_gaul2024_units.csv). Each country at most once. |
| `gaul2024_name` | The country name, for readability only. |
| `faostat_code` | The FAOSTAT area code to use; empty = no FAOSTAT code. |
| `note` | Who decided, when and why. |

#### `crosswalk_review.md`

The questions for FAO, built from the two tables above: policy cases, units that are not one-to-one, units without a FAOSTAT code, codes that need confirmation, name differences.

#### `reconciliation_by_country.csv`

One row per country that is one_to_one in the crosswalk (262), comparing the configurations over 1961-2025. Each metric appears once per comparison, with a prefix: AB = B minus A (new boundaries), BC = C minus B (border rule and weights), AC = C minus A (total change), C_legacy = C_legacy minus C (weights only), C_2deg = C_2deg minus C (2-degree public file instead of the 0.5-degree binary). Positive = the later configuration is warmer.

| Column | Meaning |
|---|---|
| `gaul2015_code, gaul2024_gaul0_code, name, gaul2015_name, iso3, faostat_code` | Identification of the country in both codings. |
| `<prefix>_n_years` | Years in 1961-2025 where both configurations have a metANN value. |
| `<prefix>_mean_diff` | Average of (later - earlier) metANN over those years, degC. Shows a systematic shift (one is consistently warmer). |
| `<prefix>_mean_abs_diff` | Average of \|later - earlier\| metANN, degC. The headline number: how much the published annual values move, whatever the sign. Used for the >0.05 / >0.1 / >0.2 counts and the maps. |
| `<prefix>_max_abs_diff` | Largest single-year \|difference\| in metANN, degC. |
| `<prefix>_trend_diff_per_decade` | Linear warming trend of the later configuration minus that of the earlier one, degC per decade (least-squares line through the common years; needs 30 years). Shows whether the change would alter the reported rate of warming. |
| `<prefix>_diff_last_year` | Difference in 2025, degC (blank if one of them has no 2025 value). |
| `<prefix>_monthly_mean_abs_diff` | Average \|difference\| of the monthly values, degC. Larger than the annual figure because monthly differences partly cancel within a year. |
| `n_cells_A, n_cells_B, n_cells_C` | Number of 0.5-degree cells used for the country in each configuration. |
| `cells_only_A, cells_only_B` | Cells used in A but not B, and in B but not A: how much the boundary update moved the country's footprint (Portugal: 20 cells only in B = Azores and Madeira). |
| `area_km2_fraction` | The country's area from the GAUL 2024 polygons (area fractions, configuration C), km2. |
| `area_inflation_full_vs_fraction` | Total area of every cell the country touches (what B counts) divided by its true area (what C counts). 1.3 for a large country; 16 for Mauritius, 700 for the Marshall Islands, where most of each touched cell is sea. |
| `A_share_w_shared_cells, B_share_w_shared_cells` | Share of the country's weight (in A or B) that comes from cells also used by another country. Under the full-cell rule those cells count fully for every country they touch. |
| `A_share_w_mostly_sea_cells, B_share_w_mostly_sea_cells` | Share of the weight that comes from cells less than half covered by land (land = all GAUL 2024 polygons together). |
| `A_share_w_shared_or_sea, B_share_w_shared_or_sea` | Share from cells that are shared, mostly sea, or both. High values explain large B -> C changes. |

#### `reconciliation_gaul2024_all.csv`

Same BC_ and C_legacy_ metrics as above, for every GAUL 2024 unit (272), including those that are not one-to-one with GAUL 2015 (B and C both use GAUL 2024, so they can always be compared).

#### `reconciliation_report.md, reconciliation_summary.json`

Summary counts (countries changing by more than 0.05, 0.1, 0.2 degC on average), the top 20 changes with their explanatory columns, the units not compared, and method notes. The JSON holds the same counts plus run times.

#### `reconciliation_check_A.json`

The proof that configuration A reproduces the GISS delivery.

| Column | Meaning |
|---|---|
| `exact` | true when there are no differences above the tolerance and no missing-pattern mismatches. |
| `n_reference_files, n_values` | Files in GISS_OUTPUT (277) and values compared (687,514 = files x years x 17 columns). |
| `n_values_diff_gt_tol, max_abs_diff_beyond_tol, tolerance` | Values differing by more than 0.0015 degC (0) and the largest such difference. |
| `n_missing_pattern_mismatch` | Values missing (9999.0) in one but not the other (0). |
| `n_files_byte_identical` | Files identical to the last byte (277). |
| `files_only_in_A, problems` | Anything present on one side only, or other problems (none). |

#### `map_reconcile_A_to_B.png, map_reconcile_B_to_C.png`

Each GAUL 2024 country coloured by its mean |metANN difference| (the _mean_abs_diff column); grey = not compared.

#### `revision_check_giss_2025_vs_2024_by_unit.csv`

One row per file (country) present in both deliveries: how much GISS's own February 2026 delivery differs from the February 2025 one. Same columns appear in a pipeline run as qc_revisions_by_unit.csv when revision_previous is set.

| Column | Meaning |
|---|---|
| `file, name` | File name (GAUL 2015 code) and country name. |
| `n_compared` | Values present in both deliveries (years in both, 17 columns). |
| `n_revised_gt_threshold` | Values that changed by more than 0.1 degC. |
| `n_appeared, n_disappeared` | Values missing in the previous delivery but present now, and the reverse. |
| `max_abs_diff, mean_abs_diff` | Largest and average \|change\| over all columns, degC. |
| `max_abs_diff_metANN` | Largest \|change\| of the annual (metANN) value, degC (Aksai Chin 0.938). |
| `year_of_max, column_of_max` | Where the largest change is. |

#### `revision_check_giss_2025_vs_2024_values.csv`

One row per flagged value (qc_revisions.csv in a pipeline run).

| Column | Meaning |
|---|---|
| `file, name, year, column` | Which value. |
| `previous, current, difference` | Old value, new value, new minus old (degC); blank when missing. |
| `kind` | revised (moved more than the threshold), appeared, disappeared. |

### Pipeline outputs (pipeline/outputs/&lt;run_label>/)

#### `temperature_change_admin0_long.csv`

The main output: one row per country x year x period that has a value (rows without a value are left out).

| Column | Meaning |
|---|---|
| `gaul0_code, gaul0_name, iso3_code, continent` | The country (GAUL 2024; with the GISS mask: gaul2015_code, gaul2015_name). |
| `faostat_code` | From the crosswalk; blank when the country has none. |
| `year, period, period_type` | Period = Jan..Dec (month), DJF/MAM/JJA/SON (season; DJF of 2001 = Dec 2000 + Jan + Feb 2001), Meteorological year (Dec-Nov, GISS's metANN), Calendar year (Jan-Dec, extra). |
| `element, unit` | temperature_change, degC. |
| `value` | Temperature anomaly relative to 1951-1980, degC, 3 decimals. |
| `coverage` | Share (0-1) of the country's weight that had data. For seasons and years: mean over their months, a missing month counting 0. |
| `coverage_tier` | full (coverage >= 0.8), moderate (0.5-0.8), limited (&lt; 0.5). |
| `qc_flags` | LOW_COVERAGE: coverage &lt; 0.8. OUTSIDE_HIST_RANGE: the value disagrees with the land around the country (country itself left out) in the same period by more than 5 standard deviations of its usual disagreement, after allowing a fixed offset, a scaling and a slow drift. FLAGGED_CELLS: at least 10% of the weight comes from cells flagged by the cell checks (range, implausible magnitude, and the neighbour check when it is switched on). SUBGRID_UNIT: country too small to contain a sample point. |

#### `giss_csv/<code>.csv, data.zip`

The GISS delivery format: YEAR, JAN..DEC, D-J-F, M-A-M, J-J-A, S-O-N, metANN; 9999.0 = missing; one file per country, named by FAOSTAT code (prototype) or GAUL 2015 code (GISS setup); countries without a FAOSTAT code are named gaul0_code_&lt;GAUL 2024 code>.csv.

#### `units_admin0.csv`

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

#### `weights_admin0.csv.gz`

The exact weights used: one row per (country, cell) pair.

| Column | Meaning |
|---|---|
| `unit` | Country code. |
| `cell` | Grid cell number = row x 720 + column on the 0.5-degree grid; row 0 = southernmost band (89.75S), column 0 = 179.75W. |
| `frac` | Fraction of the cell inside the country (1 with the GISS mask). |
| `w` | Weight used in the average: frac x cell area (prototype) or the legacy GISS row weight (full cell). |
| `area_km2, cell_area_km2` | frac x cell area, and the cell's full area. |

#### `qc_units_admin0.csv`

Missing-data summary per country.

| Column | Meaning |
|---|---|
| `first_year_with_value` | First year with any monthly value. |
| `n_missing_months_since_<year>` | Months without a value since output_start_year. |
| `mean_coverage` | Average coverage over months that have data. |
| `n_months_flagged_cells` | Months in which flagged cells carry at least 10% of the weight. |
| `baseline_mean_offset_met_year_c` | Mean metANN over 1951-1980. GISTEMP anomalies are relative to 1951-1980, so this should be near 0; a larger offset means the stations covering the country changed over time. |

#### `qc_missing_by_month.csv`

Per month: n_target_cells (cells in any country), n_valid_target_cells (of those, with data), n_valid_all_cells (whole grid), share_valid_target.

#### `qc_cell_range_flags.csv`

Each cell-month flagged by the range check (default method: regional_drift).

| Column | Meaning |
|---|---|
| `year, month, lat, lon, value` | The flagged value and its cell centre. |
| `regional_mean` | Mean anomaly of the other cells with data in the 3 x 3 block of 5-degree boxes around the cell (about 1,500 km), same month and year. |
| `expected` | What the cell was expected to be given its surroundings: a + b x regional_mean + c x year, with a (offset), b (how strongly the cell follows its region) and c (slow drift) fitted for this cell and calendar month over the whole record. |
| `departure_c` | value - expected, degC. |
| `direction` | above_expected (warmer than its surroundings imply) or below_expected (colder). |
| `z_score` | How unusual the departure is: \|departure - mean of the cell's other departures\| / their standard deviation. Flagged above 5 (qc_range_regional_z). |
| `other methods` | qc_range_method = detrended_outlier (v0.5) writes the same columns without regional_mean (expected = 31-year running mean). qc_range_method = record (v0.3-v0.4) writes direction (above_max / below_min), other_values_bound, margin_c, exceedance_c. |

#### `qc_cell_neighbour_flags.csv`

Each cell-month flagged by the neighbour check. The check is optional and off by default (qc_neighbor_check = false), so this file has only a header unless it is switched on.

| Column | Meaning |
|---|---|
| `value, neighbour_median, difference_c` | The cell's value, the median of its 8 neighbours about 250 km away (those with data), and the difference. |
| `n_valid_neighbours` | How many of the 8 neighbours had data (at least 3 needed). |
| `threshold_c` | The threshold this value had to exceed: 8 x the standard deviation of the cell's difference from its neighbour median in the same calendar month of all other years; 2.0 where the cell has fewer than 30 other years. |

#### `records_admin0.csv`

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

#### `records_by_year_admin0.csv`

Records set in every year of the record, counted over all countries: shows how often records are broken over time.

| Column | Meaning |
|---|---|
| `year` | Every year with data. |
| `n_units_with_annual_value` | Countries with a meteorological-year value that year. |
| `annual_record_highs, annual_record_lows` | Countries whose meteorological year (Dec-Nov) set a record high / low. |
| `monthly_record_highs, monthly_record_lows` | Country-months that set a record high / low (a country can set up to 12 a year). |
| `units_with_a_monthly_record_high` | Countries with at least one record-high month that year. |

#### `map_records_<year>.png`

countries coloured by how many months of that year set a record high (1-12, yellow to dark red); near-white = no record month; hatching = record-high meteorological year (Dec-Nov); dark grey = no value for that year; sea in light blue. A country can be hatched but white: its year was the warmest on record although no single month was. Drawn only with polygon boundaries.

#### `baseline_statistics_admin0.csv`

Per country and period: baseline (1951-1980), baseline_mean_c and baseline_std_c (sample standard deviation, needs 20 years).

#### `qc_report.md, qc_summary.json, provenance.json, run.log`

QC summary (human and machine readable); what was run (settings, file checksums, versions, timing); the log.

## Open decisions

### For FAO (from the crosswalk review list)

- Azores and Madeira: include them in Portugal (as GAUL 2024 does) or keep them out, as past deliveries did?
- Palestine is West Bank plus Gaza in GAUL 2024. It currently inherits West Bank's code 245 and Gaza's 76 ends. Should it use FAOSTAT's Palestine code 299?
- US Minor Outlying Islands absorbs Johnston, Midway and Wake (FAOSTAT 111, 139, 242).
- Netherlands Antilles is split into Curaçao, Bonaire and Sint Maarten; which codes for each?
- Akrotiri, Dekelia, Åland and the disputed areas have no FAOSTAT code.
- Publish limited-coverage values with a flag, or withhold them?

FAO records its answers on codes in `pipeline/crosswalk/faostat_overrides.csv` (see [How FAOSTAT codes flow](#how-faostat-codes-flow-and-how-fao-changes-them)).

### For GISS

- Confirm that the 0.5° file copies box values (the blockiness); if the box layout is known, the neighbour check could use it directly.
- Review the range check (region of 3 × 3 five-degree boxes, 5 standard deviations) after looking at a sample of the flags, especially in 2015–16 and 2023–25.
- Decide whether to switch the neighbour check on (`qc_neighbor_check`), after reviewing a sample of its flags at k = 8.
- Decide whether operational QC reports should show only the newly delivered year (`qc_range_from_year`).
