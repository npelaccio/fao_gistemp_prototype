# FAO GISTEMP-to-GAUL prototype: pipeline and method comparison (v0.8.0)

Work by NASA GISS / Columbia (CCSR) for GISTEMP and FAO on the FAOSTAT *Temperature change on
land* domain: an updated, documented, reproducible workflow that turns GISTEMP gridded
temperature anomalies into country values, and a quantitative comparison of the updated method
with the current operational GISS method.

**New to the project? Start with [`GUIDE.md`](GUIDE.md)**, a plain-language walk-through of the method,
the quality checks, the comparison results and every report column.

## Two parts

| Folder | For whom | What |
|---|---|---|
| [`pipeline/`](pipeline/README.md) | anyone who wants to **produce** the country values | the workflow only; self-contained, can be copied and used on its own |
| this folder (everything else) | anyone who wants to see **how the new method compares** with the current one | crosswalk construction, reconciliation of configurations A -> B -> C, revision analysis, reports; uses the code in `pipeline/` (there is one copy of the workflow) |

```
fao_gistemp_prototype/
├── pipeline/                  the workflow (see pipeline/README.md)
│   ├── gistemp_to_gaul.py
│   ├── reproduce_giss_fao.py
│   ├── configs/prototype.json, configs/giss_setup.json   (written by configure.py)
│   ├── crosswalk/             FAOSTAT code tables (copied here by crosswalk.py) and
│   │                          faostat_overrides.csv (FAO's decisions; never overwritten)
│   └── tests/                 test_synthetic.py, test_pipeline.py
├── crosswalk.py               builds the GAUL 2015 -> GAUL 2024 -> FAOSTAT crosswalk
├── reconcile.py               runs configurations A, B, C, ... and compares them
├── revision_check.py          compares two deliveries (e.g. GISS 2025 vs 2024)
├── config_master.json         THE file to edit: input paths and every run's settings
├── configure.py               writes all config files from config_master.json; --check
├── config_paths.json          input paths (written by configure.py)
├── configs/                   the reconciliation configurations (written by configure.py)
├── reports/                   all results (see reports/README.md for every column)
├── tests/test_comparison.py   tests of crosswalk.py and configure.py
├── outputs/, cache/           run outputs and caches (not under version control)
├── GUIDE.md                   plain-language explanation of everything (reads on GitHub)
├── GUIDE.html                 the same guide as a styled page (download, open in a browser)
├── docs/guide_images/         figures of GUIDE.md
└── tools/                     clean_mac_metadata.sh (macOS ._ files in .git), make_guide_figures.py
                               and guide_to_markdown.py (regenerate GUIDE.md from GUIDE.html)
```

## Results in one table

Configurations (all on the GISS 0.5-degree binary, January 1880 to December 2025, GISS period
rules, no coverage threshold):

| | boundaries | border cells | latitude weights |
|---|---|---|---|
| **A** current GISS method | GISS mask `grid_data.npy` (GAUL 2015) | counted in full | GISS formula |
| **B** GAUL 2024, all cells | GAUL 2024 polygons | counted in full | GISS formula |
| **C** GAUL 2024, prorated cells | GAUL 2024 polygons | by area fraction | exact cell area |

| Step | Countries | mean abs metANN diff > 0.05 degC | > 0.1 | > 0.2 | median | max |
|---|---|---|---|---|---|---|
| A vs the GISS delivery | 277 files, 687,514 values | **0 differences; 277 files byte-identical** | | | | |
| A -> B (new boundaries) | 253 | 2 | 0 | 0 | 0.004 | 0.065 (Portugal: Azores, Madeira added) |
| B -> C (border rule + weights) | 252 | 15 | 2 | 0 | 0.011 | 0.114 (Ascension / St Helena) |
| A -> C (total) | 251 | 12 | 2 | 0 | 0.012 | 0.122 |
| C -> public 2-degree file | 252 | 134 | 67 | 10 | 0.053 | 0.376 |

1961-2025. The latitude-weight change alone: at most 0.005 degC. Trend differences A -> C: at
most 0.04 degC per decade. For comparison, GISTEMP's own revisions between GISS's 2024 and 2025
deliveries moved 25% of all values by more than 0.1 degC.

## Using this repository on another machine

The repository holds code, configuration, reports and documentation only. The input data are
**not** included (they are large, or come under their own terms of use) and must be obtained
separately:

| Input (key in `config_master.json` "paths") | Source |
|---|---|
| `BINARY`: GISS 0.5-degree binary `out_data_ghcnv4_ersstv5.250` | GISS (the file used for the FAO deliveries) |
| `MASK`: GISS country mask `grid_data.npy` | GISS |
| `GISS_OUTPUT`, `GISS_OUTPUT_ZIP`, `PREVIOUS_RUN`: GISS deliveries to FAO | GISS |
| `MAPPING`, `GAUL2015_NAMES`, `GAUL2015_SHP`: FAO GAUL 2015 code table, names, polygons | FAO / GISS |
| `GAUL2024_SHP`: FAO GAUL 2024 level 1 (all shapefile parts) | FAO (GAUL 2024 release) |
| `NETCDF_2DEG`: public GISTEMP 250 km netCDF (optional) | data.giss.nasa.gov (`gistemp250_GHCNv4.nc.gz`) |

Steps:

```bash
git clone <repository URL> && cd fao_gistemp_prototype
conda env create -f pipeline/environment.yml && conda activate gistemp-gaul
# edit the "paths" section of config_master.json to where the inputs are on this machine
python configure.py                  # rewrites every config file with the new paths
python configure.py --check          # config files match the master
python pipeline/tests/test_synthetic.py && python pipeline/tests/test_pipeline.py
```

Tests marked `[real]` are skipped when an input file is not found. The paths committed in the
config files point to the development drive (`/Volumes/Crucial X10/...`); `configure.py`
replaces them.

**On an exFAT or FAT drive** (as during development), macOS writes `._*` metadata files next to
every file, also inside `.git`, where they can look like broken branch names and make a push
fail. Before pushing, run `bash tools/clean_mac_metadata.sh`. Working from the internal disk
avoids this altogether.

**License:** not yet chosen. A license should be added before the repository is made public
(for code written at NASA GISS, check NASA's software-release process first).

## How to reproduce everything

```bash
conda env create -f pipeline/environment.yml && conda activate gistemp-gaul
# edit config_master.json (paths and settings), then
python configure.py                  # writes every config file from the master

python crosswalk.py                  # ~1 min; writes reports/crosswalk_* and pipeline/crosswalk/
python reconcile.py --with-2deg      # ~9 min; runs A, B, C, C_legacy, C_2deg; writes reports/reconciliation_*
python revision_check.py             # GISS 2025 vs 2024 delivery; writes reports/revision_check_*

python pipeline/tests/test_synthetic.py
python pipeline/tests/test_pipeline.py
python tests/test_comparison.py

python configure.py --check          # before sharing: configs match the master, outputs are current
```

`reconcile.py` stops (exit code 2) if configuration A does not reproduce the GISS delivery.
It re-uses earlier runs whose settings and script are unchanged (`--force` re-runs all).

## The master configuration

`config_master.json` is the one file to edit. It has five parts:

| Part | What it holds |
|---|---|
| `paths` | where the input files are (written to `config_paths.json` for the scripts) |
| `common` | settings shared by every run: period rules, coverage tiers, all QC settings |
| `pipeline_runs` | the two pipeline configurations (`prototype`, `giss_setup`) and how they differ |
| `reconciliation_runs` | configurations A, B, C, C_legacy, C_2deg and how they differ |
| `crosswalk` | the settings of `crosswalk.py` |

For each run the pipeline's built-in defaults are overridden by `common`, then by the run's own
`settings`; `{BINARY}`, `{MASK}`, `{PROJECT_DIR}` and similar are replaced by the paths of
those names. `python configure.py` rewrites `config_paths.json`, `pipeline/configs/*.json` and
`configs/*.json` (and the reference `pipeline/config_default.json`) and checks every setting.
`reconcile.py` and `crosswalk.py` read the master directly. Change a QC threshold once in
`common` and every run uses it.

`python configure.py --check` changes nothing. It lists config files that no longer match the
master and outputs (in `outputs/reconcile/` and `pipeline/outputs/`) that were made by a
different version of the pipeline script, and exits with code 1 if there are any. Run it before
anything goes to FAO.

## The comparison tools

* **`crosswalk.py`**: matches every GAUL 2015 country to a GAUL 2024 country by the area they
  share (both layers drawn on a 0.025-degree lattice of sample points), carries FAO's FAOSTAT code
  across, and writes a list of questions for FAO. Small units (under 100 km2) are matched by
  location. Results: 262 one-to-one, 13 merged, 1 split, 0 unmatched.
* **`reconcile.py`**: runs the configurations and compares them country by country.
* **`revision_check.py`**: compares two deliveries value by value.

## FAOSTAT codes: how FAO changes them

FAOSTAT codes are labels only; they never change a value. `crosswalk.py` proposes a code for each
GAUL 2024 country from FAO's GAUL 2015 table (`mapping.csv`) and writes the questions it cannot
settle to `reports/crosswalk_review.md`. **FAO records its decisions in
`pipeline/crosswalk/faostat_overrides.csv`**: one row per country to change, with the GAUL 2024
code, the FAOSTAT code (empty = none) and a note. The pipeline applies that file on top of the
proposed codes on every run, and no script ever rewrites it, so rebuilding the crosswalk is safe.
Details and an example: [pipeline/README.md](pipeline/README.md#faostat-codes-where-they-come-from-and-how-fao-changes-them).

## Reports (`reports/`)

| File | Content |
|---|---|
| `crosswalk_gaul2015_gaul2024_faostat.csv` | one row per GAUL 2015 unit: its GAUL 2024 match and FAOSTAT code |
| `crosswalk_gaul2024_units.csv` | one row per GAUL 2024 unit: its sources and FAOSTAT code |
| `crosswalk_review.md` | questions for FAO |
| `reconciliation_report.md` | summary, top 20 changes, method notes |
| `reconciliation_by_country.csv` | all metrics per one-to-one country |
| `reconciliation_gaul2024_all.csv` | B -> C for every GAUL 2024 unit |
| `reconciliation_check_A.json` | proof that A reproduces the delivery |
| `map_reconcile_A_to_B.png`, `map_reconcile_B_to_C.png` | where the changes are |
| `revision_check_giss_2025_vs_2024*` | GISTEMP's own revisions between the two deliveries |

Every column of every report is explained in [`reports/README.md`](reports/README.md); the
concepts (QC checks, boundary sources, scanline, configurations) in [`GUIDE.md`](GUIDE.md).

**Start here:** [`GUIDE.md`](GUIDE.md) explains everything in plain language. `GUIDE.html` is the same
guide as a styled page; GitHub shows it as code, so download it and open it in a browser. After
editing `GUIDE.html`, regenerate the Markdown version with `python tools/make_guide_figures.py`
and `python tools/guide_to_markdown.py`.
