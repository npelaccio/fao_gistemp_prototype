#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
GISTEMP v4  ->  GAUL country statistics, with tier-1 quality control
====================================================================

What this script does
---------------------
1. Downloads the latest NASA GISS Surface Temperature Analysis (GISTEMP v4)
   gridded monthly temperature anomalies (regular 2 x 2 degree grid, anomalies
   relative to 1951-1980). Files are cached locally and checksummed.
2. Reads an administrative boundary layer. The default is FAO GAUL 2024
   level 1 (admin-1), which also carries the admin-0 (country) codes, so
   country statistics are built from it without a separate country file.
3. Computes, for every boundary unit, the fraction of each 2-degree grid cell
   that lies inside it ("area weights").
4. Aggregates the gridded anomalies to countries (admin-0) and, optionally,
   admin-1 units, as area-weighted means that use only grid cells with data.
5. Derives monthly, seasonal (DJF, MAM, JJA, SON), meteorological-year
   (Dec-Nov) and calendar-year values, plus the 1951-1980 baseline standard
   deviation, i.e. the statistics published in the FAOSTAT
   "Temperature change on land" domain.
6. Runs a first tier of automated quality control (QC):
     * missing data (grid level and unit level),
     * values outside the historically observed range,
     * values that disagree with neighbouring grid cells (default 2 degC),
     * checks on the boundary layer itself (duplicates, overlaps, sub-grid units).
7. Writes CSV outputs, maps, a QC report and a provenance record (input URLs,
   checksums, parameters, library versions) so that every run can be
   reproduced and compared with other runs.

Independence from other project code and data
---------------------------------------------
The only inputs are (a) the GISTEMP netCDF file, downloaded by the script from
NASA GISS, and (b) the boundary file supplied by the user. Nothing from the
crop-warming analysis (CropGrids, GGCMI calendars, Natural Earth, Google
Drive paths) is used.

Dependencies
------------
Python >= 3.10 and four widely used open-source packages:
    numpy, pandas, matplotlib, xarray (+ netCDF4 engine)
Shapefiles are read by a small built-in reader, so GDAL / geopandas are NOT
required. If geopandas happens to be installed, other vector formats
(GeoPackage, GeoJSON) are also accepted. If xarray is not installed, classic
(netCDF-3) files can still be read through scipy.

Usage
-----
    python gistemp_to_gaul.py --boundaries data/GAUL_2024_L1.shp
    python gistemp_to_gaul.py --config my_run.json
    python gistemp_to_gaul.py --boundaries data/GAUL_2024_L1.shp \
        --dataset gistemp1200 --levels admin0 admin1 --set qc_neighbor_threshold_c=1.5
    python gistemp_to_gaul.py --write-default-config default_config.json

Every parameter of the Config class below can be set in a JSON config file
or on the command line with --set name=value.
"""
from __future__ import annotations

import argparse
import datetime as dt
import gzip
import hashlib
import json
import logging
import math
import platform
import shutil
import struct
import sys
import time
import urllib.request
import warnings
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path

import numpy as np
import pandas as pd

__version__ = "0.8.0"
WEIGHTS_VERSION = "w3"   # bump when the feature-weight computation changes (cache key)
LOG = logging.getLogger("gistemp_to_gaul")

MONTH_NAMES = ["Jan", "Feb", "Mar", "Apr", "May", "Jun",
               "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]

# =============================================================================
# 1. CONFIGURATION
# =============================================================================

#: Registry of supported GISTEMP products. Adding a new product (for example a
#: future GISTEMP version, or a file prepared specially for FAO) only requires
#: a new entry here, or passing --set gistemp_url=... on the command line.
#: URLs verified on the GISTEMP v4 data download page in September 2026.
DATASETS = {
    "gistemp250": {
        "url": "https://data.giss.nasa.gov/pub/gistemp/gistemp250_GHCNv4.nc.gz",
        "variable": "tempanomaly",
        "description": ("GISTEMP v4 surface air temperature anomaly over land "
                        "(GHCN v4 stations, no ocean data), 250 km smoothing, "
                        "2x2 degree grid, base period 1951-1980"),
    },
    "gistemp1200": {
        "url": "https://data.giss.nasa.gov/pub/gistemp/gistemp1200_GHCNv4_ERSSTv5.nc.gz",
        "variable": "tempanomaly",
        "description": ("GISTEMP v4 Land-Ocean Temperature Index (GHCN v4 + "
                        "ERSST v5), 1200 km smoothing, 2x2 degree grid, base "
                        "period 1951-1980"),
    },
}


@dataclass
class Config:
    """All run parameters. Defaults reproduce the standard country-level run."""

    # --- Temperature input ----------------------------------------------------
    gistemp_format: str = "auto"         # "giss_binary" (GISS 0.5-degree mkTsMap file; needs
                                         # gistemp_file), "netcdf" (public 2-degree file), or
                                         # "auto": giss_binary if gistemp_file has the GISS
                                         # record structure, otherwise netcdf
    giss_first_year: int = 1880          # first year of a giss_binary file (January)
    giss_missing_value: float = 9999.0   # missing-value code of a giss_binary file
    chunk_months: int = 60               # months read / aggregated at a time
    qc_cell_scope: str = "auto"          # cells tested by the range / neighbour checks:
                                         # "target" (cells in some unit), "all" (every
                                         # cell, v0.1 behaviour; only for small grids),
                                         # "auto" = all for netcdf, target for giss_binary
    dataset: str = "gistemp250"          # key in DATASETS
    gistemp_url: str | None = None       # overrides the URL of `dataset`
    gistemp_file: str | None = None      # local .nc / .nc.gz; skips download
    gistemp_variable: str | None = None  # overrides the variable name
    max_cache_age_days: float = 7.0      # re-download if cached file is older

    # --- Boundary input -------------------------------------------------------
    boundary_source: str = "shapefile"   # "shapefile" (polygons, e.g. GAUL 2024) or
                                         # "giss_mask" (GISS grid_data.npy: GAUL 2015 codes
                                         # present in each 0.5-degree cell; presence only)
    giss_mask_file: str | None = None    # path of grid_data.npy (boundary_source giss_mask)
    giss_mask_names_csv: str | None = None   # optional GAUL 2015 names (ADM0_CODE, ADM0_NAME, ...)
    giss_mask_names_encoding: str = "latin-1"
    giss_mask_max_code: int = 214748     # valid mask codes: 0 < code < this
    border_rule: str = "area_fraction"   # "area_fraction": cell weight x fraction inside;
                                         # "full_cell": every cell touching a unit counts in
                                         # full (GISS rule); with a shapefile, a cell touches
                                         # a unit if its fraction > 0 or it holds a vertex
    lat_weights: str = "exact_area"      # "exact_area": spherical cell area; "legacy_giss":
                                         # round(|cos(0.017453292 (lat_centre + 0.25))|, 4),
                                         # the read_binary.py row weight (0.5-degree grid)
    boundaries: str = "data/GAUL_2024_L1.shp"
    boundary_encoding: str | None = None  # None: read from .cpg, else UTF-8
    admin0_code_field: str = "gaul0_code"
    admin0_name_field: str = "gaul0_name"
    iso3_field: str | None = "iso3_code"
    admin1_code_field: str | None = "gaul1_code"
    admin1_name_field: str | None = "gaul1_name"
    extra_admin0_fields: list = field(default_factory=lambda: ["continent"])
    exclude_iso3: list = field(default_factory=list)  # e.g. ["ATA"]
    levels: list = field(default_factory=lambda: ["admin0"])  # and/or "admin1"
    crosswalk_csv: str | None = None     # optional table of extra codes, joined to the
                                         # admin-0 units (e.g. reports/crosswalk_gaul2024_units.csv,
                                         # or crosswalk_gaul2015_gaul2024_faostat.csv for giss_mask);
                                         # its faostat_code column goes into the long table
    crosswalk_key: str = "gaul0_code"    # join column in crosswalk_csv
    faostat_overrides_csv: str | None = None  # FAO's own decisions on FAOSTAT codes, applied on
                                         # top of crosswalk_csv (e.g. crosswalk/faostat_overrides.csv);
                                         # one row per GAUL 2024 unit: gaul2024_gaul0_code,
                                         # faostat_code (blank = no FAOSTAT code), note.
                                         # Never rewritten by crosswalk.py

    # --- Folders ----------------------------------------------------------------
    data_dir: str = "data"
    out_dir: str = "outputs"
    run_label: str | None = None         # default: "<dataset>__<boundary stem>"

    # --- Area weights -----------------------------------------------------------
    subsample: int = 10                  # sub-points per cell side (10 -> 0.2 deg)
    weights_algorithm: str = "scanline"  # "scanline" (fast) or "point_in_polygon" (v0.1);
                                         # same sample points, same result

    # --- Statistics -------------------------------------------------------------
    baseline_start: int = 1951
    baseline_end: int = 1980
    baseline_min_years: int = 20         # min. valid years for baseline stats
    rebaseline: bool = False             # re-centre each unit on its own baseline
    std_ddof: int = 1                    # 1 = sample standard deviation
    output_start_year: int | None = 1951
    min_valid_coverage: float = 0.0      # min. share of unit area with data; 0 = any data
                                         # (a value whenever coverage > 0, as GISS does)
    annual_min_months: int = 12          # months needed for a calendar-year value (and,
                                         # under period_rules strict, a met.-year value)
    period_rules: str = "giss"           # "giss": months rounded to 3 decimals, a season is
                                         # the mean of its available months if <= 1 of 3 is
                                         # missing, metANN the mean of the 4 seasons if <= 1
                                         # is missing (read_binary.py); "strict": v0.1 rules
                                         # (seasons need 3 months, years annual_min_months)

    # --- Quality control thresholds ---------------------------------------------
    qc_abs_plausible_c: float = 20.0     # |anomaly| above this is implausible
    # Range check: flags values far outside what is normal for that cell (or country) and
    # calendar month.
    qc_range_method: str = "regional_drift"  # "regional_drift": compare each value with the mean
                                         # of the land around it (region of qc_range_region_boxes
                                         # x qc_range_region_boxes boxes of qc_range_region_deg) in
                                         # the SAME month and year, allowing an offset, a scaling
                                         # and a slow linear drift fitted over the whole record (no
                                         # time window); flag a departure more than
                                         # qc_range_regional_z standard deviations from the cell's
                                         # other departures.
                                         # "detrended_outlier" (v0.5): remove the slow climate
                                         # signal (running mean of the same calendar month over
                                         # qc_range_window_years, without the value itself), then
                                         # flag a departure more than qc_range_z standard
                                         # deviations from the cell's other departures;
                                         # "record": flag a record high / low that beats the
                                         # runner-up by a margin (v0.3-v0.4; not detrended)
    qc_range_window_years: int = 31      # running-mean window (centred; shorter at the ends)
    qc_range_z: float = 4.0              # threshold in standard deviations (detrended_outlier)
    qc_range_region_deg: float = 5.0     # regional_drift: size of the boxes the region is built of
    qc_range_region_boxes: int = 3       # regional_drift: region = this many boxes on a side
                                         # (odd), centred on the cell's box (3 x 5 deg ~ 1,500 km)
    qc_range_region_min_cells: int = 10  # regional_drift: fewest cells with data in the region
    qc_range_regional_z: float = 5.0     # regional_drift: threshold in standard deviations
    qc_range_margin_mode: str = "scaled_std"  # "scaled_std": margin = qc_range_margin_k x the
                                         # standard deviation of that cell and calendar month;
                                         # "fixed": qc_range_margin_c everywhere (v0.1-v0.2)
    qc_range_margin_k: float = 1.5
    qc_range_margin_c: float = 0.5       # fixed margin (degC)
    qc_range_min_years: int = 30         # min. record length for range check
    qc_range_from_year: int | None = None  # flag only values from this year on (e.g. the
                                         # year added since the last delivery); the whole
                                         # record is still the reference. None = all years
    # Neighbour check (optional, off by default): a cell is flagged when it differs from the
    # median of its 8 neighbours by more than a threshold.
    qc_neighbor_check: bool = False      # true = run the neighbour check (and let its flags
                                         # count towards FLAGGED_CELLS); the settings below
                                         # apply only when it is on
    qc_neighbor_distance_km: float = 250.0  # neighbours this far away (rounded to whole cells,
                                         # at least 1). GISTEMP values are box values copied
                                         # onto the 0.5-degree grid, so adjacent cells are
                                         # mostly copies; 250 km is about one box. 0 = the 8
                                         # adjacent cells (v0.1-v0.2)
    qc_neighbor_threshold_mode: str = "difference_std"  # "difference_std": qc_neighbor_k x the
                                         # standard deviation of the cell's difference from its
                                         # neighbour median in that calendar month; "fixed":
                                         # qc_neighbor_threshold_c everywhere; "anomaly_std":
                                         # qc_neighbor_k x the std of the cell's own anomalies
                                         # (experimental; too loose, use k ~ 3)
    qc_neighbor_k: float = 8.0
    qc_neighbor_threshold_c: float = 2.0 # fixed threshold, and fallback where the record is
                                         # shorter than qc_range_min_years
    qc_neighbor_min_valid: int = 3       # min. valid neighbours (of 8)
    qc_low_coverage_warn: float = 0.8    # warn below this data coverage
    qc_flagged_cell_share: float = 0.1   # unit flagged if flagged cells >= share
    qc_latest_drop_tol: float = 0.05     # latest-month completeness drop
    qc_overlap_tol: float = 0.02         # tolerated sum of fractions above 1
    revision_previous: str | None = None # previous delivery (zip or folder of GISS-format
                                         # <code>.csv, same file naming) for the revision check
    qc_revision_threshold_c: float = 0.1 # flag revisions larger than this (degC)

    # --- Outputs ---------------------------------------------------------------
    make_maps: bool = True
    coverage_tier_full: float = 0.8      # coverage_tier "full" if coverage >= this,
    coverage_tier_moderate: float = 0.5  # "moderate" if >= this, otherwise "limited"
    write_giss_csv: bool = True          # also write GISS-format <code>.csv files + data.zip
    giss_csv_key: str = "faostat"        # file names: "faostat" (FAOSTAT code where the
                                         # crosswalk gives one, else <unit key>_<code>),
                                         # "gaul2024" (GAUL 2024 gaul0_code), "gaul2015"
                                         # (GAUL 2015 code, configuration A)
    records_report: bool = True          # write the new-records report (records_<level>.csv,
                                         # records_by_year_<level>.csv, map_records_<year>.png)
    records_from_year: int | None = None # report records set from this year on; None = the last
                                         # year with data
    records_min_years: int = 30          # a record needs at least this many earlier years
    records_lows: bool = True            # also report record lows
    giss_csv_placeholders: list = field(default_factory=list)  # codes written as all-missing
                                         # files when absent (GISS writes 0.csv and 32.csv)


def load_config(path: str | None, overrides: dict) -> Config:
    """Build a Config from defaults, an optional JSON file and CLI overrides."""
    values = {}
    if path:
        with open(path, encoding="utf-8") as f:
            values.update(json.load(f))
    values.update({k: v for k, v in overrides.items() if v is not None})
    values = {k: v for k, v in values.items() if not k.startswith("_")}   # "_" keys are notes
    known = {f.name for f in fields(Config)}
    unknown = set(values) - known
    if unknown:
        raise ValueError(f"Unknown configuration keys: {sorted(unknown)}")
    cfg = Config(**values)
    apply_source_defaults(cfg)
    validate_config(cfg)
    return cfg


def is_giss_binary(path) -> bool:
    """True if the file has the GISS 0.5-degree record structure (size and first marker)."""
    p = Path(path)
    if not p.is_file() or p.stat().st_size == 0 or p.stat().st_size % GISS_RECORD.itemsize:
        return False
    with open(p, "rb") as f:
        return struct.unpack(">i", f.read(4))[0] == GISS_RECORD.itemsize - 8


def apply_source_defaults(cfg: Config) -> None:
    """Resolve gistemp_format "auto". With boundary_source giss_mask the units are GAUL 2015
    codes: report them in columns gaul2015_code / gaul2015_name unless the user chose
    other names."""
    if cfg.gistemp_format == "auto":
        cfg.gistemp_format = ("giss_binary" if cfg.gistemp_file and is_giss_binary(cfg.gistemp_file)
                              else "netcdf")
    if cfg.boundary_source == "giss_mask":
        if cfg.admin0_code_field == "gaul0_code":
            cfg.admin0_code_field = "gaul2015_code"
        if cfg.admin0_name_field == "gaul0_name":
            cfg.admin0_name_field = "gaul2015_name"
        if cfg.iso3_field == "iso3_code":
            cfg.iso3_field = None
        if cfg.extra_admin0_fields == ["continent"]:
            cfg.extra_admin0_fields = []
        if cfg.admin1_code_field == "gaul1_code":
            cfg.admin1_code_field = None


def validate_config(cfg: Config) -> None:
    """Fail early, with a clear message, on inconsistent parameters."""
    if cfg.gistemp_file is None and cfg.gistemp_url is None and cfg.dataset not in DATASETS:
        raise ValueError(f"dataset must be one of {list(DATASETS)} "
                         "or gistemp_url / gistemp_file must be given")
    bad = set(cfg.levels) - {"admin0", "admin1"}
    if bad or not cfg.levels:
        raise ValueError(f"levels must be a non-empty subset of admin0/admin1, got {cfg.levels}")
    if "admin1" in cfg.levels and not cfg.admin1_code_field:
        raise ValueError("admin1 output requested but admin1_code_field is not set")
    if cfg.baseline_start > cfg.baseline_end:
        raise ValueError("baseline_start must be <= baseline_end")
    if not 0 <= cfg.min_valid_coverage <= 1:
        raise ValueError("min_valid_coverage must be in [0, 1] (0 = any data)")
    if not 1 <= cfg.annual_min_months <= 12:
        raise ValueError("annual_min_months must be between 1 and 12")
    if cfg.subsample < 2:
        raise ValueError("subsample must be >= 2")
    choices = {"boundary_source": ("shapefile", "giss_mask"),
               "border_rule": ("area_fraction", "full_cell"),
               "lat_weights": ("exact_area", "legacy_giss"),
               "period_rules": ("giss", "strict"),
               "giss_csv_key": ("faostat", "gaul2024", "gaul2015"),
               "qc_neighbor_threshold_mode": ("fixed", "difference_std", "anomaly_std"),
               "qc_range_margin_mode": ("fixed", "scaled_std"),
               "qc_range_method": ("regional_drift", "detrended_outlier", "record"),
               "gistemp_format": ("auto", "netcdf", "giss_binary"),
               "qc_cell_scope": ("auto", "target", "all"),
               "weights_algorithm": ("scanline", "point_in_polygon")}
    for name, ok in choices.items():
        if getattr(cfg, name) not in ok:
            raise ValueError(f"{name} must be one of {ok}, got {getattr(cfg, name)!r}")
    if cfg.gistemp_format == "giss_binary" and not cfg.gistemp_file:
        raise ValueError("gistemp_format giss_binary needs gistemp_file (path of the binary)")
    if cfg.chunk_months < 1:
        raise ValueError("chunk_months must be >= 1")
    if cfg.qc_range_window_years < 3 or cfg.qc_range_z <= 0 or cfg.qc_range_regional_z <= 0:
        raise ValueError("qc_range_window_years must be >= 3, qc_range_z and qc_range_regional_z > 0")
    if cfg.qc_range_region_boxes < 1 or cfg.qc_range_region_boxes % 2 == 0 or cfg.qc_range_region_deg <= 0:
        raise ValueError("qc_range_region_boxes must be an odd number >= 1 and qc_range_region_deg > 0")
    if not 0 <= cfg.coverage_tier_moderate <= cfg.coverage_tier_full <= 1:
        raise ValueError("need 0 <= coverage_tier_moderate <= coverage_tier_full <= 1")
    if cfg.boundary_source == "giss_mask":
        if not cfg.giss_mask_file:
            raise ValueError("boundary_source giss_mask needs giss_mask_file")
        if cfg.border_rule != "full_cell":
            raise ValueError("boundary_source giss_mask records presence only: "
                             "set border_rule to full_cell")
        if cfg.levels != ["admin0"]:
            raise ValueError("boundary_source giss_mask provides admin0 units only")


# =============================================================================
# 2. SMALL UTILITIES (logging, hashing, provenance)
# =============================================================================

def utc_now() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256sum(path: Path) -> str:
    """SHA-256 checksum of a file, used to identify inputs exactly."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def library_versions() -> dict:
    """Versions of the libraries actually used in this run (for provenance)."""
    out = {"python": platform.python_version(), "platform": platform.platform()}
    for name in ("numpy", "pandas", "matplotlib", "xarray", "netCDF4",
                 "h5netcdf", "scipy", "geopandas"):
        try:
            mod = __import__(name)
            out[name] = getattr(mod, "__version__", "unknown")
        except ImportError:
            pass
    return out


def setup_logging(run_dir: Path, level: str = "INFO") -> None:
    """Log to the console and to <run_dir>/run.log."""
    run_dir.mkdir(parents=True, exist_ok=True)
    fmt = logging.Formatter("%(asctime)s %(levelname)-7s %(message)s", "%H:%M:%S")
    LOG.setLevel(level)
    LOG.handlers.clear()
    for handler in (logging.StreamHandler(sys.stdout),
                    logging.FileHandler(run_dir / "run.log", mode="w", encoding="utf-8")):
        handler.setFormatter(fmt)
        LOG.addHandler(handler)


# =============================================================================
# 3. DOWNLOAD GISTEMP
# =============================================================================

def download(url: str, dest: Path, max_age_days: float,
             retries: int = 3, timeout: int = 120) -> dict:
    """
    Download `url` to `dest` unless a cached copy younger than `max_age_days`
    exists. The file is written to a temporary name first and renamed only when
    complete, so an interrupted download never leaves a truncated file behind.
    If every attempt fails but an older cached copy exists, that copy is used
    and the fact is recorded (it then appears in the provenance and QC report).
    """
    info = {"url": url, "path": str(dest)}
    if dest.exists() and dest.stat().st_size > 0:
        age = (time.time() - dest.stat().st_mtime) / 86400
        if age <= max_age_days:
            LOG.info("Using cached %s (%.1f days old)", dest.name, age)
            info.update(downloaded=False, cache_age_days=round(age, 2))
            return info
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".part")
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            LOG.info("Downloading %s (attempt %d)", url, attempt)
            req = urllib.request.Request(
                url, headers={"User-Agent": f"gistemp_to_gaul/{__version__}"})
            with urllib.request.urlopen(req, timeout=timeout) as r, open(tmp, "wb") as f:
                shutil.copyfileobj(r, f, 1 << 20)
                info["http_last_modified"] = r.headers.get("Last-Modified")
            tmp.replace(dest)
            info.update(downloaded=True, download_utc=utc_now())
            return info
        except Exception as err:  # network errors, HTTP errors, timeouts
            last_err = err
            LOG.warning("Download failed: %s", err)
            time.sleep(5 * attempt)
    if tmp.exists():
        tmp.unlink()
    if dest.exists():
        LOG.warning("All downloads failed; falling back to STALE cached copy %s", dest)
        info.update(downloaded=False, stale_cache=True, error=str(last_err))
        return info
    raise RuntimeError(f"Could not download {url}: {last_err}")


def gunzip_if_needed(path: Path) -> Path:
    """Decompress a .gz file next to itself (only if not already up to date)."""
    if path.suffix != ".gz":
        return path
    out = path.with_suffix("")
    if not out.exists() or out.stat().st_mtime < path.stat().st_mtime:
        LOG.info("Decompressing %s", path.name)
        with gzip.open(path, "rb") as fi, open(out, "wb") as fo:
            shutil.copyfileobj(fi, fo, 1 << 20)
    return out


# =============================================================================
# 4. READ AND STANDARDISE THE GISTEMP GRID
# =============================================================================

@dataclass
class Grid:
    """
    Gridded monthly anomalies on a regular lat/lon grid.

    data   : float32 array (n_time, n_lat, n_lon), degC anomalies, NaN = missing.
             The time axis always runs from January of the first year to
             December of the last year; months after the last published month
             are NaN and are NOT counted as missing data in the QC.
    lat    : cell-centre latitudes, ascending (south to north)
    lon    : cell-centre longitudes, ascending, in [-180, 180)
    years, months : calendar year and month (1-12) of every time step
    n_published   : number of time steps actually present in the source file
                    (counted from the start of the time axis)
    """
    data: np.ndarray
    lat: np.ndarray
    lon: np.ndarray
    years: np.ndarray
    months: np.ndarray
    n_published: int
    attrs: dict

    @property
    def lat_edges(self) -> np.ndarray:
        return centres_to_edges(self.lat)

    @property
    def lon_edges(self) -> np.ndarray:
        return centres_to_edges(self.lon)

    @property
    def cell_area_km2(self) -> np.ndarray:
        """Exact area of every cell on a sphere of radius 6371 km, (n_lat, n_lon)."""
        return cell_area_km2(self.lat_edges, self.lon_edges)


def cell_area_km2(lat_edges, lon_edges) -> np.ndarray:
    """Exact area (km2) of every cell of a lat/lon grid on a sphere of radius 6371 km."""
    r = 6371.0
    le, oe = np.radians(np.asarray(lat_edges)), np.radians(np.asarray(lon_edges))
    band = r * r * (np.sin(le[1:]) - np.sin(le[:-1]))
    return np.outer(band, np.diff(oe))


def centres_to_edges(c: np.ndarray) -> np.ndarray:
    """Cell edges from equally spaced cell centres."""
    d = c[1] - c[0]
    return np.concatenate([c - d / 2, [c[-1] + d / 2]])


def _decode_time_units(values: np.ndarray, units: str) -> tuple[np.ndarray, np.ndarray]:
    """Decode CF 'days since YYYY-MM-DD' times (only needed without xarray)."""
    parts = units.split(" since ")
    if len(parts) != 2 or parts[0].strip() not in ("days", "day"):
        raise ValueError(f"Unsupported time units: {units!r}")
    origin = pd.Timestamp(parts[1].strip().split()[0])
    t = origin + pd.to_timedelta(np.asarray(values, float), unit="D")
    return t.year.values, t.month.values


def read_gistemp(path: Path, variable: str) -> Grid:
    """
    Read a GISTEMP netCDF file into a standardised Grid.

    xarray is used when available (it handles netCDF-4 and all CF decoding).
    Otherwise scipy is used, which only reads classic netCDF-3 files.
    Scale factors and fill values are applied, so missing values become NaN.
    """
    with open(path, "rb") as f:
        magic = f.read(4)
    try:
        import xarray as xr
        with xr.open_dataset(path) as ds:
            da = ds[variable]
            rename = {d: n for d, n in (("latitude", "lat"), ("longitude", "lon")) if d in da.dims}
            da = da.rename(rename).transpose("time", "lat", "lon")
            data = da.values.astype("float32")
            lat, lon = da["lat"].values.astype(float), da["lon"].values.astype(float)
            years = da["time"].dt.year.values
            months = da["time"].dt.month.values
            attrs = {k: str(v) for k, v in da.attrs.items()}
            attrs.update({f"global_{k}": str(v) for k, v in ds.attrs.items()})
            attrs["reader"] = "xarray"
    except ImportError:
        if magic[:3] != b"CDF":
            raise RuntimeError(
                "This file is netCDF-4/HDF5 and needs xarray + netCDF4 "
                "(see environment.yml).")
        from scipy.io import netcdf_file
        with netcdf_file(path, "r", mmap=False, maskandscale=True) as nc:
            var = nc.variables[variable]
            dims = list(var.dimensions)
            arr = np.ma.filled(np.ma.asarray(var[:]).astype("float32"), np.nan)
            order = [dims.index(d) for d in ("time", "lat", "lon")]
            data = np.transpose(arr, order)
            lat = nc.variables["lat"][:].astype(float)
            lon = nc.variables["lon"][:].astype(float)
            tvar = nc.variables["time"]
            years, months = _decode_time_units(tvar[:], tvar.units.decode()
                                               if isinstance(tvar.units, bytes) else tvar.units)
            attrs = {k: (v.decode() if isinstance(v, bytes) else str(v))
                     for k, v in var._attributes.items()}
            attrs["reader"] = "scipy"
    return standardise_grid(data, lat, lon, np.asarray(years), np.asarray(months), attrs)


def standardise_grid(data, lat, lon, years, months, attrs) -> Grid:
    """
    Put any regular lat/lon grid into the standard layout used downstream:
    latitudes ascending, longitudes in [-180, 180) ascending, and a complete,
    gap-free monthly time axis covering whole calendar years.
    """
    # Longitudes to [-180, 180) and ascending order.
    lon = ((np.asarray(lon, float) + 180.0) % 360.0) - 180.0
    oi = np.argsort(lon)
    lon, data = lon[oi], data[:, :, oi]
    # Latitudes ascending.
    li = np.argsort(lat)
    lat, data = np.asarray(lat, float)[li], data[:, li, :]

    # The weights assume a regular, global grid: verify it.
    for name, c, span in (("lat", lat, 180.0), ("lon", lon, 360.0)):
        d = np.diff(c)
        if not np.allclose(d, d[0], atol=1e-6):
            raise ValueError(f"{name} spacing is not uniform")
        if not np.isclose(len(c) * d[0], span, atol=1e-6):
            raise ValueError(f"{name} axis does not cover {span} degrees")

    # Plausibility of units: GISTEMP anomalies are in K (= degC differences).
    units = attrs.get("units", "")
    if units and units.strip() not in ("K", "degC", "C", "deg C", "Celsius", "kelvin", "Kelvin"):
        LOG.warning("Unexpected units attribute %r; assuming degC anomalies", units)

    # Complete monthly axis from Jan(first year) to Dec(last year).
    idx = (years - years[0]) * 12 + (months - 1)
    if np.any(np.diff(idx) <= 0):
        raise ValueError("Time axis is not strictly increasing")
    n_years = int(years[-1] - years[0] + 1)
    full = np.full((n_years * 12,) + data.shape[1:], np.nan, dtype="float32")
    full[idx] = data
    gaps = int((idx[-1] + 1) - len(idx))
    attrs = dict(attrs, n_internal_time_gaps=gaps)
    all_years = np.repeat(np.arange(years[0], years[-1] + 1), 12)
    all_months = np.tile(np.arange(1, 13), n_years)
    return Grid(full, lat, lon, all_years, all_months, int(idx[-1] + 1), attrs)


def _grid_read(self, t0: int, t1: int) -> np.ndarray:
    """Months t0..t1-1 as float32 (t, n_lat, n_lon), NaN = missing (in-memory grid)."""
    return self.data[t0:t1]


Grid.read = _grid_read
Grid.n_time = property(lambda self: len(self.years))


# --- GISS 0.5-degree binary (mkTsMap output used for the FAO deliveries) --------
GISS_NLAT, GISS_NLON = 360, 720
GISS_RECORD = np.dtype([("len1", ">i4"), ("title", "S80"),
                        ("temps", ">f4", (GISS_NLAT * GISS_NLON,)), ("len2", ">i4")])
_MONTHS_LONG = ["january", "february", "march", "april", "may", "june", "july",
                "august", "september", "october", "november", "december"]


def parse_giss_title(title: bytes) -> tuple[int, int] | None:
    """(year, month) from a title like '____January_1880_____ Tsurf(...) Anomaly ...'."""
    import re
    m = re.search(r"([A-Za-z]+)_+(\d{4})", title.decode("latin-1"))
    if not m or m.group(1).lower() not in _MONTHS_LONG:
        return None
    return int(m.group(2)), _MONTHS_LONG.index(m.group(1).lower()) + 1


class GissBinaryGrid:
    """
    The GISS 0.5-degree monthly anomaly file (Fortran unformatted sequential,
    big-endian; one record per month = int32 length | 80-byte title |
    360 x 720 float32 | int32 length). Row 0 is the southernmost band, column 0
    starts at 180W. 9999.0 = missing.

    The file is memory-mapped and never loaded whole: read(t0, t1) returns only the
    requested months. The time axis is derived from the record count (starting in
    January of first_year) and padded with missing months to whole calendar years,
    like Grid. Same metadata attributes as Grid, so the rest of the workflow can use
    either.
    """

    def __init__(self, path, first_year: int = 1880, missing: float = 9999.0):
        self.path = Path(path)
        size = self.path.stat().st_size
        if size % GISS_RECORD.itemsize:
            raise ValueError(f"{path}: size {size} is not a multiple of the record size "
                             f"{GISS_RECORD.itemsize}; not a GISS 0.5-degree binary")
        self._mm = np.memmap(self.path, dtype=GISS_RECORD, mode="r")
        n = len(self._mm)
        if n == 0:
            raise ValueError(f"{path} is empty")
        expect = GISS_RECORD.itemsize - 8
        l1, l2 = np.asarray(self._mm["len1"]), np.asarray(self._mm["len2"])
        bad = np.flatnonzero((l1 != expect) | (l2 != expect))
        if bad.size:
            raise ValueError(f"{path}: {bad.size} records with wrong length markers "
                             f"(first at record {bad[0]}); expected {expect}")
        self.missing = float(missing)
        self.first_year = int(first_year)
        t_first, t_last = bytes(self._mm[0]["title"]), bytes(self._mm[n - 1]["title"])
        p_first, p_last = parse_giss_title(t_first), parse_giss_title(t_last)
        exp_last = (first_year + (n - 1) // 12, (n - 1) % 12 + 1)
        notes = []
        if p_first is None or p_last is None:
            notes.append("could not parse month names from titles")
        else:
            if p_first != (first_year, 1):
                raise ValueError(f"first record is {p_first}, expected January {first_year} "
                                 "(set giss_first_year)")
            if p_last != exp_last:
                raise ValueError(f"last record title says {p_last} but the record count "
                                 f"implies {exp_last}")
        for msg in notes:
            LOG.warning("GISS binary: %s", msg)
        self.n_published = n
        n_years = -(-n // 12)
        self.years = np.repeat(np.arange(first_year, first_year + n_years), 12)
        self.months = np.tile(np.arange(1, 13), n_years)
        self.lat = -89.75 + 0.5 * np.arange(GISS_NLAT)
        self.lon = -179.75 + 0.5 * np.arange(GISS_NLON)
        self.data = None
        self.attrs = {"reader": "giss_binary", "n_records": n,
                      "record_bytes": GISS_RECORD.itemsize,
                      "first_title": t_first.decode("latin-1").strip(),
                      "last_title": t_last.decode("latin-1").strip(),
                      "missing_value": self.missing, "n_internal_time_gaps": 0}

    n_time = property(lambda self: len(self.years))
    lat_edges = property(lambda self: centres_to_edges(self.lat))
    lon_edges = property(lambda self: centres_to_edges(self.lon))
    cell_area_km2 = property(lambda self: cell_area_km2(self.lat_edges, self.lon_edges))

    def read(self, t0: int, t1: int) -> np.ndarray:
        t1 = min(t1, self.n_time)
        out = np.full((t1 - t0, GISS_NLAT, GISS_NLON), np.nan, dtype="float32")
        p1 = min(t1, self.n_published)
        if p1 > t0:
            block = np.asarray(self._mm["temps"][t0:p1]).astype("float32")
            block[block == self.missing] = np.nan
            out[:p1 - t0] = block.reshape(p1 - t0, GISS_NLAT, GISS_NLON)
        return out


def write_giss_binary(path, data, first_year: int = 1880, missing: float = 9999.0):
    """Write (n_months, 360, 720) anomalies (NaN = missing) in the GISS binary format
    (used by the tests; the operational files come from GISS)."""
    data = np.asarray(data, dtype="float32")
    rec = np.zeros(len(data), dtype=GISS_RECORD)
    rec["len1"] = rec["len2"] = GISS_RECORD.itemsize - 8
    for t in range(len(data)):
        y, m = first_year + t // 12, t % 12
        name = _MONTHS_LONG[m].capitalize()
        rec["title"][t] = (f"{'_' * (11 - len(name))}{name}_{y}_____________ "
                           "Tsurf(test) Anomaly vs 1951-1980").ljust(80).encode()
        rec["temps"][t] = np.where(np.isnan(data[t]), missing, data[t]).ravel()
    rec.tofile(path)


# =============================================================================
# 5. READ BOUNDARIES (built-in shapefile reader, optional geopandas)
# =============================================================================

@dataclass
class Feature:
    """One boundary feature: attribute dict and list of (n, 2) lon/lat rings."""
    attrs: dict
    rings: list


def _read_dbf(path: Path, encoding: str) -> tuple[list[dict], dict]:
    """
    Minimal dBASE III reader (the attribute table of a shapefile).
    Returns the records (one dict per feature, in file order) and read stats.
    """
    stats = {"decode_errors": 0, "deleted_records": 0}
    with open(path, "rb") as f:
        head = f.read(32)
        n_rec = struct.unpack("<I", head[4:8])[0]
        head_len, rec_len = struct.unpack("<HH", head[8:12])
        flds = []
        while True:
            d = f.read(32)
            if not d or d[0] == 0x0D:
                break
            name = d[:11].split(b"\x00")[0].decode("ascii", "replace")
            flds.append((name, chr(d[11]), d[16], d[17]))
        f.seek(head_len)
        records = []
        for _ in range(n_rec):
            raw = f.read(rec_len)
            if raw[:1] == b"*":
                stats["deleted_records"] += 1
            pos, rec = 1, {}
            for name, ftype, length, dec in flds:
                chunk = raw[pos:pos + length]
                pos += length
                try:
                    txt = chunk.decode(encoding).strip()
                except UnicodeDecodeError:
                    stats["decode_errors"] += 1
                    txt = chunk.decode(encoding, "replace").strip()
                if ftype in "NF":
                    if txt in ("", "*" * len(txt)):
                        rec[name] = None
                    else:
                        num = float(txt)
                        rec[name] = int(num) if dec == 0 and num.is_integer() else num
                elif ftype == "L":
                    rec[name] = {"T": True, "Y": True, "F": False, "N": False}.get(txt.upper()[:1])
                else:
                    rec[name] = txt
            records.append(rec)
    return records, stats


def _read_shp_polygons(path: Path) -> list[list[np.ndarray]]:
    """
    Minimal ESRI shapefile reader for polygon layers (types 5, 15, 25; only
    x/y are used). Returns, per record, the list of rings as (n, 2) arrays.
    Following the shapefile specification, outer rings and holes are stored
    as rings of opposite orientation; this code treats all rings with the
    even-odd rule, so holes and islands-in-lakes are handled correctly.
    """
    buf = Path(path).read_bytes()
    if struct.unpack(">i", buf[0:4])[0] != 9994:
        raise ValueError(f"{path} is not a shapefile")
    file_len = min(len(buf), struct.unpack(">i", buf[24:28])[0] * 2)
    shape_type = struct.unpack("<i", buf[32:36])[0]
    if shape_type not in (5, 15, 25):
        raise ValueError(f"Only polygon shapefiles are supported (type {shape_type})")
    out, pos = [], 100
    while pos + 8 <= file_len:
        _, n_words = struct.unpack(">2i", buf[pos:pos + 8])
        pos += 8
        c = buf[pos:pos + n_words * 2]
        pos += n_words * 2
        if struct.unpack("<i", c[:4])[0] == 0:          # null shape
            out.append([])
            continue
        n_parts, n_pts = struct.unpack("<2i", c[36:44])
        parts = np.frombuffer(c, "<i4", n_parts, 44)
        pts = np.frombuffer(c, "<f8", 2 * n_pts, 44 + 4 * n_parts).reshape(-1, 2)
        bounds = list(parts) + [n_pts]
        out.append([pts[bounds[i]:bounds[i + 1]].astype(float)
                    for i in range(n_parts) if bounds[i + 1] - bounds[i] >= 3])
    return out


def read_boundaries(path: str, encoding: str | None = None) -> tuple[list[Feature], dict]:
    """
    Read a polygon boundary layer in geographic WGS84 coordinates.
    Shapefiles use the built-in reader; other formats need geopandas.
    Returns the features and a dict of read statistics for the QC report.
    """
    p = Path(path)
    stats = {"path": str(p)}
    if p.suffix.lower() == ".shp":
        missing = [s for s in (".shp", ".shx", ".dbf") if not p.with_suffix(s).exists()]
        if missing:
            raise FileNotFoundError(
                f"Shapefile component(s) {missing} not found next to {p}. "
                "A shapefile needs at least .shp (geometry), .shx and .dbf.")
        prj = p.with_suffix(".prj")
        stats["prj"] = prj.read_text(errors="replace") if prj.exists() else None
        if stats["prj"] and "PROJCS" in stats["prj"].upper():
            raise ValueError("Boundaries are in a projected CRS; reproject to WGS84 (EPSG:4326)")
        if encoding is None:
            cpg = p.with_suffix(".cpg")
            encoding = cpg.read_text().strip() if cpg.exists() else "utf-8"
        records, dbf_stats = _read_dbf(p.with_suffix(".dbf"), encoding)
        rings = _read_shp_polygons(p)
        stats.update(dbf_stats, encoding=encoding, n_shp=len(rings), n_dbf=len(records))
        if len(rings) != len(records):
            raise ValueError(f"Record count mismatch: {len(rings)} shapes vs {len(records)} attributes")
        feats = [Feature(a, r) for a, r in zip(records, rings)]
    else:
        try:
            import geopandas as gpd
        except ImportError as err:
            raise RuntimeError("Non-shapefile boundaries need geopandas; "
                               "convert to .shp or install geopandas") from err
        gdf = gpd.read_file(p)
        if gdf.crs is not None and gdf.crs.to_epsg() != 4326:
            gdf = gdf.to_crs(4326)
        stats["crs"] = str(gdf.crs)
        feats = []
        for rec, geom in zip(gdf.drop(columns="geometry").to_dict("records"), gdf.geometry):
            polys = [] if geom is None or geom.is_empty else (
                [geom] if geom.geom_type == "Polygon" else list(geom.geoms))
            rings = []
            for poly in polys:
                rings.append(np.asarray(poly.exterior.coords)[:, :2])
                rings.extend(np.asarray(h.coords)[:, :2] for h in poly.interiors)
            feats.append(Feature(rec, rings))
    stats["n_features"] = len(feats)
    return feats, stats


# =============================================================================
# 6. AREA WEIGHTS: FRACTION OF EACH GRID CELL INSIDE EACH FEATURE
# =============================================================================

def _points_inside(rings: list[np.ndarray], pts: np.ndarray) -> np.ndarray:
    """Even-odd point-in-polygon test of pts (m, 2) against all rings."""
    from matplotlib.path import Path as MplPath
    inside = np.zeros(len(pts), dtype=bool)
    for ring in rings:
        x0, y0 = ring.min(axis=0)
        x1, y1 = ring.max(axis=0)
        sel = np.flatnonzero((pts[:, 0] >= x0) & (pts[:, 0] <= x1) &
                             (pts[:, 1] >= y0) & (pts[:, 1] <= y1))
        if sel.size:
            inside[sel] ^= MplPath(ring).contains_points(pts[sel])
    return inside


def _ring_area_deg2(ring: np.ndarray) -> float:
    """Signed planar area of a ring in square degrees (shoelace formula)."""
    x, y = ring[:, 0], ring[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def feature_cell_fractions(rings, lat_edges, lon_edges, n_sub):
    """
    Fraction (0-1) of each grid cell's area that lies inside one feature.

    Method (exact up to the sub-sampling resolution):
      * Only cells inside the feature's bounding box are considered.
      * Cells that contain no polygon vertex and whose (slightly inset)
        corners and centre are all inside (or all outside) are entirely inside
        (or outside): a polygon edge that crossed such a cell would either
        leave a vertex inside it or separate its corners. These cells get
        fraction 1 (or 0) directly, which makes large countries fast.
      * All other cells are sampled with n_sub x n_sub points at sub-cell
        centres; each point is weighted by cos(latitude) so the fraction is an
        area fraction on the sphere.
      * Features too small to contain any sample point (small islands) are
        assigned to the cell containing them, with a fraction equal to their
        own area divided by the cell area. Such units are flagged SUBGRID_UNIT.

    Returns (lat_index, lon_index, fraction, method).
    """
    if not rings:
        return np.array([], int), np.array([], int), np.array([]), "empty"
    allv = np.vstack(rings)
    (bx0, by0), (bx1, by1) = allv.min(axis=0), allv.max(axis=0)
    nlat, nlon = len(lat_edges) - 1, len(lon_edges) - 1
    i0 = max(np.searchsorted(lat_edges, by0, "right") - 1, 0)
    i1 = min(np.searchsorted(lat_edges, by1, "left"), nlat)
    j0 = max(np.searchsorted(lon_edges, bx0, "right") - 1, 0)
    j1 = min(np.searchsorted(lon_edges, bx1, "left"), nlon)
    i1, j1 = max(i1, i0 + 1), max(j1, j0 + 1)
    le, oe = lat_edges[i0:i1 + 1], lon_edges[j0:j1 + 1]
    ni, nj = i1 - i0, j1 - j0

    # Quick classification: test the 4 corners (moved inwards by a negligible
    # 1e-6 of the cell size, so points never sit exactly on a border that
    # follows a grid line) plus the centre of every candidate cell.
    dlat, dlon = le[1] - le[0], oe[1] - oe[0]
    e = 1e-6
    offs = np.array([[e, e], [e, 1 - e], [1 - e, e], [1 - e, 1 - e], [0.5, 0.5]])
    ci0, cj0 = np.meshgrid(np.arange(ni), np.arange(nj), indexing="ij")
    qy = le[ci0.ravel()][:, None] + offs[None, :, 0] * dlat
    qx = oe[cj0.ravel()][:, None] + offs[None, :, 1] * dlon
    q_in = _points_inside(rings, np.column_stack([qx.ravel(), qy.ravel()])).reshape(ni, nj, 5)
    n_in = q_in.sum(axis=2)
    vcount, _, _ = np.histogram2d(allv[:, 1], allv[:, 0], bins=[le, oe])
    frac = np.where((vcount == 0) & (n_in == 5), 1.0, 0.0)
    need = ~((vcount == 0) & ((n_in == 5) | (n_in == 0)))

    # Sub-sample the boundary cells.
    ci, cj = np.nonzero(need)
    if ci.size:
        u = (np.arange(n_sub) + 0.5) / n_sub
        dlat, dlon = le[1] - le[0], oe[1] - oe[0]
        py = le[ci][:, None, None] + u[None, :, None] * dlat + 0 * u[None, None, :]
        px = oe[cj][:, None, None] + u[None, None, :] * dlon + 0 * u[None, :, None]
        w = np.cos(np.radians(py))
        ins = _points_inside(rings, np.column_stack([px.ravel(), py.ravel()])).reshape(py.shape)
        frac[ci, cj] = (ins * w).sum(axis=(1, 2)) / w.sum(axis=(1, 2))

    ii, jj = np.nonzero(frac > 1e-9)
    if ii.size:
        return ii + i0, jj + j0, frac[ii, jj], "area_fraction"
    return _subgrid_fallback(rings, lat_edges, lon_edges)


def _bbox_cells(allv, lat_edges, lon_edges):
    """Index range (i0, i1, j0, j1) of the grid cells covering a vertex bounding box."""
    (bx0, by0), (bx1, by1) = allv.min(axis=0), allv.max(axis=0)
    nlat, nlon = len(lat_edges) - 1, len(lon_edges) - 1
    i0 = max(np.searchsorted(lat_edges, by0, "right") - 1, 0)
    i1 = min(np.searchsorted(lat_edges, by1, "left"), nlat)
    j0 = max(np.searchsorted(lon_edges, bx0, "right") - 1, 0)
    j1 = min(np.searchsorted(lon_edges, bx1, "left"), nlon)
    return i0, max(i1, i0 + 1), j0, max(j1, j0 + 1)


def scanline_intervals(rings, y_origin, sy, nrow, x_origin, sx, ncol):
    """
    Inside intervals of a polygon (even-odd rule over all rings) on a regular
    lattice of sample points: row r is at y_origin + (r + 0.5) sy, column c at
    x_origin + (c + 0.5) sx, for 0 <= r < nrow, 0 <= c < ncol.
    Returns (row, col_start, col_end) arrays, sorted by row then column; the
    sample points (row, c) with col_start <= c < col_end are inside.
    """
    empty = (np.array([], np.int64),) * 3
    if not rings:
        return empty
    x0s, y0s, x1s, y1s = [], [], [], []
    for r in rings:
        if not np.array_equal(r[0], r[-1]):
            r = np.vstack([r, r[:1]])
        x0s.append(r[:-1, 0]); y0s.append(r[:-1, 1]); x1s.append(r[1:, 0]); y1s.append(r[1:, 1])
    x0, y0 = np.concatenate(x0s), np.concatenate(y0s)
    x1, y1 = np.concatenate(x1s), np.concatenate(y1s)
    ylo, yhi = np.minimum(y0, y1), np.maximum(y0, y1)
    # Sample row r crosses an edge if ylo <= y_r < yhi (half-open: vertices count once).
    r_start = np.clip(np.ceil((ylo - y_origin) / sy - 0.5), 0, nrow).astype(np.int64)
    r_end = np.clip(np.ceil((yhi - y_origin) / sy - 0.5), 0, nrow).astype(np.int64)
    n = r_end - r_start
    sel = np.flatnonzero(n > 0)
    if not sel.size:
        return empty
    n = n[sel]
    e = np.repeat(sel, n)
    off = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)
    r = r_start[e] + off
    y = y_origin + (r + 0.5) * sy
    x = x0[e] + (y - y0[e]) * (x1[e] - x0[e]) / (y1[e] - y0[e])
    order = np.lexsort((x, r))
    r, x = r[order], x[order]
    cnt_row = np.bincount(r, minlength=nrow)
    if (cnt_row % 2).any():               # numerically unclosed ring: drop last crossing
        last = np.cumsum(cnt_row) - 1
        keep = np.ones(r.size, bool)
        keep[last[(cnt_row % 2) == 1]] = False
        r, x = r[keep], x[keep]
    ra, xa, xb = r[0::2], x[0::2], x[1::2]
    cs = np.clip(np.ceil((xa - x_origin) / sx - 0.5), 0, ncol).astype(np.int64)
    ce = np.clip(np.ceil((xb - x_origin) / sx - 0.5), 0, ncol).astype(np.int64)
    ok = ce > cs
    return ra[ok], cs[ok], ce[ok]


def feature_cell_fractions_scanline(rings, lat_edges, lon_edges, n_sub):
    """
    Same result as feature_cell_fractions (identical sample points, even-odd
    rule and cos(latitude) weights), computed by scanline rasterisation:
    for every row of sub-sample points, the crossings of all polygon edges are
    sorted and paired into inside intervals, and the inside points are counted
    per cell. Cost grows with the number of edges plus rows, not with
    points x vertices, so it is practical on fine grids (0.5 and 0.1 degree)
    and for features with millions of vertices.

    Returns (lat_index, lon_index, fraction, method), like feature_cell_fractions.
    """
    if not rings:
        return np.array([], int), np.array([], int), np.array([]), "empty"
    allv = np.vstack(rings)
    i0, i1, j0, j1 = _bbox_cells(allv, lat_edges, lon_edges)
    le, oe = lat_edges[i0:i1 + 1], lon_edges[j0:j1 + 1]
    ni, nj = i1 - i0, j1 - j0
    sy, sx = (le[1] - le[0]) / n_sub, (oe[1] - oe[0]) / n_sub
    nrow, ncol = ni * n_sub, nj * n_sub

    frac = np.zeros((ni, nj))
    ra, cs, ce = scanline_intervals(rings, le[0], sy, nrow, oe[0], sx, ncol)
    if ra.size:
        # Inside intervals are disjoint and sorted along the key row*BIG+col, so the
        # number of inside points before any key is a cumulative sum + partial interval.
        big = ncol + 1
        ks, ln = ra * big + cs, ce - cs
        before = np.concatenate([[0], np.cumsum(ln)[:-1]])
        q = (np.arange(nrow)[:, None] * big + np.arange(nj + 1)[None, :] * n_sub).ravel()
        m = np.searchsorted(ks, q, "right") - 1
        mm = np.clip(m, 0, None)
        F = np.where(m >= 0, before[mm] + np.clip(q - ks[mm], 0, ln[mm]), 0).reshape(nrow, nj + 1)
        cnt = np.diff(F, axis=1).reshape(ni, n_sub, nj)
        w = np.cos(np.radians(le[0] + (np.arange(nrow) + 0.5) * sy)).reshape(ni, n_sub)
        frac = (cnt * w[:, :, None]).sum(axis=1) / (n_sub * w.sum(axis=1))[:, None]

    ii, jj = np.nonzero(frac > 1e-9)
    if ii.size:
        return ii + i0, jj + j0, frac[ii, jj], "area_fraction"
    return _subgrid_fallback(rings, lat_edges, lon_edges)


def feature_vertex_cells(rings, lat_edges, lon_edges, tol: float = 1e-9):
    """
    (lat_index, lon_index) of every grid cell with a polygon vertex strictly inside it.
    Vertices lying on a cell edge are ignored: they touch two cells but the polygon may
    extend into only one of them (that cell then has a fraction > 0 anyway).
    """
    if not rings:
        return np.array([], int), np.array([], int)
    v = np.vstack(rings)
    nlat, nlon = len(lat_edges) - 1, len(lon_edges) - 1
    i = np.clip(np.searchsorted(lat_edges, v[:, 1], "right") - 1, 0, nlat - 1)
    j = np.clip(np.searchsorted(lon_edges, v[:, 0], "right") - 1, 0, nlon - 1)
    on_edge = ((np.abs(v[:, 1] - lat_edges[i]) < tol) | (np.abs(v[:, 1] - lat_edges[i + 1]) < tol) |
               (np.abs(v[:, 0] - lon_edges[j]) < tol) | (np.abs(v[:, 0] - lon_edges[j + 1]) < tol))
    flat = np.unique(i[~on_edge] * nlon + j[~on_edge])
    return flat // nlon, flat % nlon


def _subgrid_fallback(rings, lat_edges, lon_edges):
    """Fallback for features smaller than the sampling resolution."""
    nlat, nlon = len(lat_edges) - 1, len(lon_edges) - 1
    area = abs(sum(_ring_area_deg2(r) for r in rings))
    big = max(rings, key=lambda r: abs(_ring_area_deg2(r)))
    y, x = big[:, 1].mean(), big[:, 0].mean()
    i = int(np.clip(np.searchsorted(lat_edges, y, "right") - 1, 0, nlat - 1))
    j = int(np.clip(np.searchsorted(lon_edges, x, "right") - 1, 0, nlon - 1))
    cell = (lat_edges[1] - lat_edges[0]) * (lon_edges[1] - lon_edges[0])
    f = float(np.clip(area / cell, 1e-6, 1.0))
    return np.array([i]), np.array([j]), np.array([f]), "subgrid_fallback"


def compute_feature_weights(features, grid: Grid, n_sub: int,
                            algorithm: str = "scanline") -> pd.DataFrame:
    """Area-fraction table for all features: feature, lat_idx, lon_idx, frac, method."""
    rows, t0 = [], time.time()
    le, oe = grid.lat_edges, grid.lon_edges
    fn = feature_cell_fractions_scanline if algorithm == "scanline" else feature_cell_fractions
    for k, feat in enumerate(features):
        ii, jj, ff, method = fn(feat.rings, le, oe, n_sub)
        if method == "empty":
            rows.append(pd.DataFrame({"feature": [k], "lat_idx": [-1], "lon_idx": [-1],
                                      "frac": [0.0], "method": [method], "vertex": [False]}))
            continue
        # Cells holding a vertex of the feature (used by border_rule full_cell, so thin
        # slivers that contain no sample point are not missed).
        vi, vj = feature_vertex_cells(feat.rings, le, oe)
        nlon = len(oe) - 1
        has_v = np.isin(ii * nlon + jj, vi * nlon + vj)
        extra = ~np.isin(vi * nlon + vj, ii * nlon + jj)
        rows.append(pd.DataFrame({"feature": k,
                                  "lat_idx": np.concatenate([ii, vi[extra]]),
                                  "lon_idx": np.concatenate([jj, vj[extra]]),
                                  "frac": np.concatenate([ff, np.zeros(extra.sum())]),
                                  "method": method,
                                  "vertex": np.concatenate([has_v, np.ones(extra.sum(), bool)])}))
        if (k + 1) % 500 == 0:
            LOG.info("  weights: %d / %d features (%.0f s)", k + 1, len(features), time.time() - t0)
    return pd.concat(rows, ignore_index=True)


def get_feature_weights(features, grid, cfg: Config, boundary_sha: str) -> pd.DataFrame:
    """Load cached weights if the boundary file, grid and settings are unchanged."""
    key = hashlib.sha256(json.dumps([boundary_sha, grid.lat.tolist(), grid.lon.tolist(),
                                     cfg.subsample, cfg.weights_algorithm, WEIGHTS_VERSION]
                                    ).encode()).hexdigest()[:16]
    cache = Path(cfg.data_dir) / "weights_cache" / f"weights_{key}.csv.gz"
    if cache.exists():
        LOG.info("Using cached area weights %s", cache.name)
        return pd.read_csv(cache)
    LOG.info("Computing area weights for %d features (sub-sampling %dx%d)...",
             len(features), cfg.subsample, cfg.subsample)
    w = compute_feature_weights(features, grid, cfg.subsample, cfg.weights_algorithm)
    cache.parent.mkdir(parents=True, exist_ok=True)
    w.to_csv(cache, index=False)
    return w


# =============================================================================
# 7. UNITS (admin-0 / admin-1) AND THEIR WEIGHTS
# =============================================================================

def legacy_giss_row_weights(lat: np.ndarray) -> np.ndarray:
    """
    Row weights of read_binary.py: round(|cos(0.017453292 * (0.5 i - 89.5))|, 4) for row i
    of the 0.5-degree grid, i.e. the cosine at the cell centre + 0.25 degrees (so the
    northernmost row gets weight 0). Expressed via the centre latitude so it applies to
    the grid actually used; on the 0.5-degree grid it is exactly the GISS formula.
    """
    return np.array([round(abs(math.cos(0.017453292 * (float(c) + 0.25))), 4) for c in lat])


def cell_weights(grid, cfg: Config) -> np.ndarray:
    """Flat (n_lat * n_lon) weight of every grid cell for cfg.lat_weights."""
    nlon = len(grid.lon)
    if cfg.lat_weights == "legacy_giss":
        return np.repeat(legacy_giss_row_weights(grid.lat), nlon)
    return grid.cell_area_km2.ravel()


def build_units_from_mask(grid, cfg: Config) -> tuple[dict, dict]:
    """
    Units from the GISS country mask (grid_data.npy): one unit per valid GAUL 2015 code;
    a cell belongs (in full) to every code listed for it. Returns
    ({"admin0": (units, weights)}, mask statistics for the QC report).
    The mask is read only through reproduce_giss_fao.load_grid_data (restricted unpickler).
    """
    from reproduce_giss_fao import load_grid_data
    nlat, nlon = len(grid.lat), len(grid.lon)
    if (nlat, nlon) != (GISS_NLAT, GISS_NLON):
        raise ValueError(f"giss_mask is defined on the 0.5-degree grid (360 x 720); "
                         f"the temperature grid is {nlat} x {nlon}")
    arr = load_grid_data(cfg.giss_mask_file)
    cells, codes, n_invalid = [], [], 0
    for c, entry in enumerate(arr):
        for code in entry:
            code = int(code)
            if code != 0 and code < cfg.giss_mask_max_code:
                cells.append(c)
                codes.append(code)
            elif code != 0:
                n_invalid += 1
    cells, codes = np.asarray(cells, np.int64), np.asarray(codes, np.int64)
    area = grid.cell_area_km2.ravel()
    w = pd.DataFrame({"unit": codes, "cell": cells}).sort_values(["unit", "cell"], kind="stable")
    w["frac"] = 1.0
    w["w"] = cell_weights(grid, cfg)[w["cell"].values]
    w["area_km2"] = np.nan
    w["cell_area_km2"] = area[w["cell"].values]
    w = w.reset_index(drop=True)
    n_per_cell = np.bincount(cells, minlength=nlat * nlon)
    key, name = cfg.admin0_code_field, cfg.admin0_name_field
    units = pd.DataFrame({key: np.unique(codes)})
    if cfg.giss_mask_names_csv:
        nm = pd.read_csv(cfg.giss_mask_names_csv, encoding=cfg.giss_mask_names_encoding)
        nm = nm.drop_duplicates("ADM0_CODE").set_index("ADM0_CODE")
        units[name] = units[key].map(nm["ADM0_NAME"])
        for col, src in (("gaul2015_status", "STATUS"), ("gaul2015_disputed", "DISP_AREA")):
            if src in nm:
                units[col] = units[key].map(nm[src])
    g_ = w.groupby("unit")
    units["n_features"] = 0
    units["n_cells"] = g_.size().reindex(units[key]).values
    units["n_shared_cells"] = (w.assign(sh=n_per_cell[w["cell"].values] > 1).groupby("unit")["sh"]
                               .sum().reindex(units[key]).values)
    units["area_km2_on_grid"] = np.nan
    units["area_km2_full_cell"] = g_["cell_area_km2"].sum().reindex(units[key]).round(1).values
    units["weight_method"] = "giss_mask"
    stats = {"path": str(cfg.giss_mask_file), "n_codes": int(len(units)),
             "n_cells_with_a_code": int((n_per_cell > 0).sum()),
             "n_cells_shared": int((n_per_cell > 1).sum()),
             "max_codes_per_cell": int(n_per_cell.max()),
             "n_invalid_code_entries": int(n_invalid)}
    LOG.info("  mask: %d codes, %d cells, %d shared cells", stats["n_codes"],
             stats["n_cells_with_a_code"], stats["n_cells_shared"])
    return {"admin0": (units, w)}, stats


def build_units(features, fw: pd.DataFrame, grid: Grid, cfg: Config) -> dict:
    """
    Group feature weights into reporting units for each requested level.

    Admin-1 features tile their country, so country (admin-0) weights are the
    sum of the fractions of its admin-1 features in every cell. No geometric
    dissolve is needed, which keeps the dependency list short.

    Returns {level: (unit_table, weights)}, where weights has columns
    unit, cell (flat index lat_idx * n_lon + lon_idx), frac, w (= frac * cell km2).
    """
    attrs = pd.DataFrame([f.attrs for f in features])
    attrs["feature"] = np.arange(len(features))
    if cfg.exclude_iso3 and cfg.iso3_field:
        attrs = attrs[~attrs[cfg.iso3_field].isin(cfg.exclude_iso3)]
    area = grid.cell_area_km2.ravel()
    cellw = cell_weights(grid, cfg)
    fw = fw[fw["lat_idx"] >= 0].copy()
    if "vertex" not in fw:
        fw["vertex"] = False
    fw["cell"] = fw["lat_idx"] * len(grid.lon) + fw["lon_idx"]
    out = {}
    for level in cfg.levels:
        if level == "admin0":
            key = cfg.admin0_code_field
            cols = [cfg.admin0_code_field, cfg.admin0_name_field, cfg.iso3_field,
                    *cfg.extra_admin0_fields]
        else:
            key = cfg.admin1_code_field
            cols = [cfg.admin1_code_field, cfg.admin1_name_field, cfg.admin0_code_field,
                    cfg.admin0_name_field, cfg.iso3_field]
        cols = [c for c in dict.fromkeys(cols) if c and c in attrs.columns]
        m = fw.merge(attrs[["feature", key]], on="feature")
        w = (m.groupby([key, "cell"], as_index=False).agg(frac=("frac", "sum"), vertex=("vertex", "max"))
             .rename(columns={key: "unit"}))
        w["frac"] = w["frac"].clip(upper=1.0) if cfg.border_rule == "full_cell" else w["frac"]
        if cfg.border_rule == "full_cell":
            w = w[(w["frac"] > 0) | w["vertex"]].copy()
            w["w"] = cellw[w["cell"].values]
        else:
            w = w[w["frac"] > 0].copy()
            w["w"] = w["frac"] * cellw[w["cell"].values]
        w["area_km2"] = w["frac"] * area[w["cell"].values]
        w["cell_area_km2"] = area[w["cell"].values]
        w = w.drop(columns="vertex").reset_index(drop=True)
        meth = m.groupby(key)["method"].agg(lambda s: "subgrid_fallback"
                                            if (s == "subgrid_fallback").all() else "area_fraction")
        units = attrs.groupby(key, as_index=False)[cols[1:]].first() if len(cols) > 1 \
            else attrs[[key]].drop_duplicates()
        units["n_features"] = attrs.groupby(key).size().reindex(units[key]).values
        units["n_cells"] = w.groupby("unit").size().reindex(units[key]).fillna(0).astype(int).values
        units["area_km2_on_grid"] = w.groupby("unit")["area_km2"].sum().reindex(units[key]).fillna(0).round(1).values
        units["area_km2_full_cell"] = (w.groupby("unit")["cell_area_km2"].sum()
                                       .reindex(units[key]).fillna(0).round(1).values)
        units["weight_method"] = meth.reindex(units[key]).fillna("empty").values
        units = units.sort_values(key).reset_index(drop=True)
        out[level] = (units, w)
        LOG.info("  %s: %d units, %d unit-cell weights", level, len(units), len(w))
    return out


# =============================================================================
# 8. AGGREGATION TO UNITS
# =============================================================================

def aggregate(grid: Grid, units: pd.DataFrame, w: pd.DataFrame, key: str,
              cell_flags: np.ndarray, cfg: Config) -> dict:
    """
    Area-weighted mean anomaly per unit and month, using valid cells only.

        value(u, t)    = sum_c w_uc x_ct / sum_c w_uc   (c with data at t)
        coverage(u, t) = sum_c w_uc [x_ct valid] / sum_c w_uc

    Missing cells are excluded rather than treated as zero anomaly (treating
    them as zero would bias early, data-sparse decades towards 0 degC).
    Values with coverage below cfg.min_valid_coverage are set to missing.
    flag_share is the share of the valid weight that comes from cells flagged
    by the cell-level QC in that month.
    """
    flat = grid.data.reshape(len(grid.years), -1)
    fl = cell_flags.reshape(len(grid.years), -1)
    n_u, n_t = len(units), len(grid.years)
    val = np.full((n_u, n_t), np.nan)
    cov = np.zeros((n_u, n_t))
    share = np.zeros((n_u, n_t))
    groups = {u: g for u, g in w.groupby("unit")}
    for k, uid in enumerate(units[key].values):
        g = groups.get(uid)
        if g is None or g["w"].sum() <= 0:
            continue
        idx, wt = g["cell"].values, g["w"].values
        x = flat[:, idx].astype(float)
        valid = ~np.isnan(x)
        den = valid @ wt
        with np.errstate(invalid="ignore", divide="ignore"):
            val[k] = (np.where(valid, x, 0.0) @ wt) / den
            share[k] = np.where(den > 0, ((fl[:, idx] & valid) @ wt) / den, 0.0)
        cov[k] = den / wt.sum()
    val[cov < cfg.min_valid_coverage] = np.nan
    return {"value": val, "coverage": cov, "flag_share": share}


# =============================================================================
# 9. PERIOD STATISTICS (months, seasons, meteorological and calendar years)
# =============================================================================

PERIODS = ([(m, "month") for m in MONTH_NAMES] +
           [("DJF", "season"), ("MAM", "season"), ("JJA", "season"), ("SON", "season"),
            ("Meteorological year", "meteorological_year"), ("Calendar year", "calendar_year")])


def period_values(monthly: np.ndarray, cfg: Config, reducer: str = "mean") -> np.ndarray:
    """
    Convert a (unit, n_years*12) monthly array to (unit, n_years, 18 periods).

    Seasons follow the meteorological convention also used by GISS: DJF of
    year Y is December of Y-1 plus January and February of Y, and the
    meteorological year Y runs from December Y-1 to November Y.
    A season needs all 3 months; a year needs cfg.annual_min_months months.
    reducer "mean" averages values; "min" takes the minimum (used for coverage).
    """
    n_u = monthly.shape[0]
    m = monthly.reshape(n_u, -1, 12)
    dec_prev = np.concatenate([np.full((n_u, 1), np.nan), m[:, :-1, 11]], axis=1)
    met = np.concatenate([dec_prev[:, :, None], m[:, :, :11]], axis=2)  # Dec..Nov

    def red(a, need):
        cnt = (~np.isnan(a)).sum(axis=2)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            r = np.nanmean(a, axis=2) if reducer == "mean" else np.nanmin(a, axis=2)
        return np.where(cnt >= need, r, np.nan)

    parts = [m[:, :, i] for i in range(12)]
    parts += [red(met[:, :, s:s + 3], 3) for s in (0, 3, 6, 9)]
    parts += [red(met, cfg.annual_min_months), red(m, cfg.annual_min_months)]
    return np.stack(parts, axis=2)


#: Index (within the year, 0 = January) of the last month of each period; DJF etc. as above.
PERIOD_LAST_MONTH = list(range(12)) + [1, 4, 7, 10, 10, 11]


def period_values_giss(monthly: np.ndarray, cfg: Config) -> np.ndarray:
    """
    Periods with the GISS rules of read_binary.py, computed with
    reproduce_giss_fao.giss_table (so the arithmetic and rounding are GISS's own):
      * months rounded to 3 decimals first;
      * season = mean of its available months if at most 1 of 3 is missing (DJF uses
        the previous December; the first year's previous December is missing);
      * metANN ("Meteorological year") = mean of the 4 seasons if at most 1 is missing;
      * seasons and metANN rounded to 3 decimals.
    The calendar year (not produced by GISS) is the mean of the 12 rounded months when at
    least cfg.annual_min_months are present, rounded to 3 decimals.
    Returns (unit, n_years, 18) with NaN = missing.
    """
    from reproduce_giss_fao import BAD, giss_table
    n_u = monthly.shape[0]
    n_y = monthly.shape[1] // 12
    out = np.full((n_u, n_y, len(PERIODS)), np.nan)
    for u in range(n_u):
        x = np.where(np.isnan(monthly[u]), BAD, monthly[u])
        t = np.asarray(giss_table(x), dtype=float)            # (n_y, 17)
        t[t == BAD] = np.nan
        out[u, :, :16] = t[:, :16]
        out[u, :, 16] = t[:, 16]
    m = out[:, :, :12]
    cnt = (~np.isnan(m)).sum(axis=2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        cal = np.nanmean(m, axis=2)
    cal = np.vectorize(lambda v: round(v, 3) if np.isfinite(v) else np.nan, otypes=[float])(cal)
    out[:, :, 17] = np.where(cnt >= cfg.annual_min_months, cal, np.nan)
    return out


def period_aux_giss(monthly: np.ndarray, reducer: str) -> np.ndarray:
    """
    Companion of period_values_giss for per-month attributes (coverage, flags) of a
    multi-month period: "mean" = mean over ALL months of the period, a missing month
    counting as 0 (so a season built from 2 of 3 months has at most 2/3 coverage);
    "any" = 1 if any of its months is 1. monthly: (unit, n_years*12), NaN = missing.
    """
    n_u = monthly.shape[0]
    m = np.nan_to_num(monthly.reshape(n_u, -1, 12))
    dec_prev = np.concatenate([np.zeros((n_u, 1)), m[:, :-1, 11]], axis=1)
    met = np.concatenate([dec_prev[:, :, None], m[:, :, :11]], axis=2)
    red = (lambda a: a.mean(axis=2)) if reducer == "mean" else (lambda a: a.max(axis=2))
    parts = [m[:, :, i] for i in range(12)]
    parts += [red(met[:, :, s:s + 3]) for s in (0, 3, 6, 9)]
    parts += [red(met), red(m)]
    return np.stack(parts, axis=2)


def mask_unpublished(p: np.ndarray, n_published: int) -> np.ndarray:
    """Periods ending after the last published month are not reported (they are
    incomplete because they are not over yet, not because data are missing)."""
    n_y = p.shape[1]
    last = np.arange(n_y)[:, None] * 12 + np.array(PERIOD_LAST_MONTH)[None, :]
    return np.where((last >= n_published)[None], np.nan, p)


def baseline_stats(p: np.ndarray, years: np.ndarray, cfg: Config) -> tuple[np.ndarray, np.ndarray]:
    """Mean and standard deviation over the baseline years for (unit, year, period)."""
    sel = (years >= cfg.baseline_start) & (years <= cfg.baseline_end)
    b = p[:, sel, :]
    n = (~np.isnan(b)).sum(axis=1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        mean = np.nanmean(b, axis=1)
        std = np.nanstd(b, axis=1, ddof=cfg.std_ddof)
    ok = n >= cfg.baseline_min_years
    return np.where(ok, mean, np.nan), np.where(ok, std, np.nan)


# =============================================================================
# 10. QUALITY CONTROL
# =============================================================================

def qc_structure(grid: Grid, cfg: Config) -> dict:
    """Basic checks on the grid: shape, time span, implausible magnitudes."""
    pub = grid.data[:grid.n_published]
    n_implausible = int(np.nansum(np.abs(pub) > cfg.qc_abs_plausible_c))
    last = grid.n_published - 1
    return {
        "grid_shape": list(grid.data.shape[1:]),
        "resolution_deg": [float(grid.lat[1] - grid.lat[0]), float(grid.lon[1] - grid.lon[0])],
        "first_month": f"{grid.years[0]}-{grid.months[0]:02d}",
        "last_published_month": f"{grid.years[last]}-{grid.months[last]:02d}",
        "internal_time_gaps": grid.attrs.get("n_internal_time_gaps", 0),
        "n_values_abs_gt_plausible": n_implausible,
        "min_value": float(np.nanmin(pub)), "max_value": float(np.nanmax(pub)),
    }


def qc_missing_grid(grid: Grid, target: np.ndarray, cfg: Config) -> tuple[pd.DataFrame, dict]:
    """
    Missing data per month over the 'target' cells (cells that belong to at
    least one reporting unit), and a check that the latest published month is
    not markedly less complete than the preceding 12 months (a sign of an
    incomplete or broken update).
    """
    pub = grid.data[:grid.n_published].reshape(grid.n_published, -1)
    tgt = target.ravel()
    valid_t = (~np.isnan(pub[:, tgt])).sum(axis=1)
    df = pd.DataFrame({"year": grid.years[:grid.n_published], "month": grid.months[:grid.n_published],
                       "n_target_cells": int(tgt.sum()), "n_valid_target_cells": valid_t,
                       "n_valid_all_cells": (~np.isnan(pub)).sum(axis=1)})
    df["share_valid_target"] = (df["n_valid_target_cells"] / max(int(tgt.sum()), 1)).round(4)
    latest = float(df["share_valid_target"].iloc[-1])
    ref = float(df["share_valid_target"].iloc[-13:-1].median()) if len(df) > 13 else latest
    summary = {"latest_share_valid_target": latest, "prior12_median_share_valid_target": ref,
               "latest_month_incomplete": bool(ref - latest > cfg.qc_latest_drop_tol)}
    return df, summary


def qc_range_cells(grid: Grid, cfg: Config) -> tuple[pd.DataFrame, np.ndarray]:
    """
    Flag values outside the historically observed range of their own cell and
    calendar month (leave-one-out): a value is flagged if it exceeds every
    other value in the record by more than qc_range_margin_c (new maximum), or
    lies below every other value by more than the margin (new minimum).
    Only cells/months with at least qc_range_min_years values are tested.
    Note: under ongoing warming, recent record highs are expected; this flag
    identifies values for review, it does not declare them wrong.
    """
    n_y = len(grid.years) // 12
    d = grid.data.reshape(n_y, 12, *grid.data.shape[1:])
    n = (~np.isnan(d)).sum(axis=0)
    s = np.sort(d, axis=0)                     # NaNs sort to the end
    take = lambda k: np.take_along_axis(s, np.clip(k, 0, n_y - 1)[None], axis=0)[0]
    mx1, mx2, mn1, mn2 = take(n - 1), take(n - 2), s[0], s[1]
    ok = n >= cfg.qc_range_min_years + 1
    with np.errstate(invalid="ignore"):
        hi = ok & (d == mx1) & (mx1 - mx2 > cfg.qc_range_margin_c)
        lo = ok & (d == mn1) & (mn2 - mn1 > cfg.qc_range_margin_c)
    flags = (hi | lo).reshape(grid.data.shape)
    yi, mi, ii, jj = np.nonzero(hi | lo)
    df = pd.DataFrame({
        "year": grid.years[0] + yi, "month": mi + 1,
        "lat": grid.lat[ii], "lon": grid.lon[jj],
        "value": d[yi, mi, ii, jj].round(3),
        "direction": np.where(hi[yi, mi, ii, jj], "above_max", "below_min"),
        "other_values_bound": np.where(hi[yi, mi, ii, jj], mx2[mi, ii, jj], mn2[mi, ii, jj]).round(3),
    })
    df["exceedance_c"] = (df["value"] - df["other_values_bound"]).abs().round(3)
    return df, flags


def qc_neighbors(grid: Grid, cfg: Config, chunk: int = 120) -> tuple[pd.DataFrame, np.ndarray]:
    """
    Flag cells whose anomaly differs from the median of their valid
    neighbours (8-cell neighbourhood; longitude wraps around, latitude does
    not) by more than qc_neighbor_threshold_c. At least qc_neighbor_min_valid
    valid neighbours are required. The median is used instead of the mean so
    a single bad neighbour does not flag its surroundings.
    Note: the 1200 km product is strongly smoothed, so this check triggers
    far less often there than on the 250 km land product.
    """
    nt, nlat, nlon = grid.data.shape
    flags = np.zeros(grid.data.shape, dtype=bool)
    rows = []
    for t0 in range(0, grid.n_published, chunk):
        t1 = min(t0 + chunk, grid.n_published)
        x = grid.data[t0:t1]
        p = np.pad(x, ((0, 0), (1, 1), (0, 0)), constant_values=np.nan)
        nb = np.stack([np.roll(p, -dj, axis=2)[:, 1 + di:1 + di + nlat, :]
                       for di in (-1, 0, 1) for dj in (-1, 0, 1) if (di, dj) != (0, 0)])
        nvalid = (~np.isnan(nb)).sum(axis=0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            med = np.nanmedian(nb, axis=0)
        diff = x - med
        f = (~np.isnan(x)) & (nvalid >= cfg.qc_neighbor_min_valid) & \
            (np.abs(np.nan_to_num(diff)) > cfg.qc_neighbor_threshold_c)
        flags[t0:t1] = f
        ti, ii, jj = np.nonzero(f)
        if ti.size:
            rows.append(pd.DataFrame({
                "year": grid.years[t0 + ti], "month": grid.months[t0 + ti],
                "lat": grid.lat[ii], "lon": grid.lon[jj],
                "value": x[ti, ii, jj].round(3), "neighbour_median": med[ti, ii, jj].round(3),
                "difference_c": diff[ti, ii, jj].round(3), "n_valid_neighbours": nvalid[ti, ii, jj]}))
    df = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(
        columns=["year", "month", "lat", "lon", "value", "neighbour_median",
                 "difference_c", "n_valid_neighbours"])
    return df, flags


# --- Streaming versions: work on the "target" cells only, read in time chunks ------
# Used for every grid (in memory or memory-mapped). Same definitions as the
# whole-grid functions above (qc_range_cells, qc_neighbors, qc_missing_grid,
# aggregate); only the set of cells that are tested and stored differs.

def neighbour_steps(lat: np.ndarray, res_lat: float, res_lon: float, distance_km: float):
    """Cells to step north/south and east/west to reach neighbours distance_km away
    (at least 1; 1 and 1 when distance_km is 0). The east-west step grows toward the poles."""
    if distance_km <= 0:
        return np.ones(len(lat), np.int64), np.ones(len(lat), np.int64)
    km = 111.2
    di = max(1, int(round(distance_km / (km * res_lat))))
    nlon = int(round(360 / res_lon))
    coslat = np.maximum(np.cos(np.radians(lat)), 1e-6)
    dj = np.clip(np.round(distance_km / (km * res_lon * coslat)), 1, nlon // 2).astype(np.int64)
    return np.full(len(lat), di, np.int64), dj


def neighbour_index(target: np.ndarray, nlat: int, nlon: int, step_i=None, step_j=None) -> np.ndarray:
    """(n_target, 8) flat indices of the 8 neighbours, step_i rows and step_j columns away
    (default: adjacent cells); -1 beyond the poles; longitude wraps."""
    i, j = target // nlon, target % nlon
    si = np.ones_like(i) if step_i is None else step_i
    sj = np.ones_like(j) if step_j is None else step_j
    out = np.full((len(target), 8), -1, dtype=np.int64)
    k = 0
    for di in (-1, 0, 1):
        for dj in (-1, 0, 1):
            if (di, dj) == (0, 0):
                continue
            ii, jj = i + di * si, (j + dj * sj) % nlon
            ok = (ii >= 0) & (ii < nlat)
            out[ok, k] = ii[ok] * nlon + jj[ok]
            k += 1
    return out


def scan_grid(grid, target: np.ndarray, cfg: Config, in_units: np.ndarray | None = None) -> dict:
    """
    One pass over the grid in chunks of cfg.chunk_months months. Returns
      X        : float32 (n_time, n_target) values of the target cells (NaN = missing)
      nb_flags : bool (n_time, n_target) neighbour-check flags
      nb_df    : table of neighbour flags (same columns as qc_neighbors)
      missing  : per-month missing-data table (same columns as qc_missing_grid), over
                 the cells of target that belong to a unit (in_units; default: all)
      structure: qc_structure-like summary over all cells
    Only X (target cells) is kept in memory, never the whole grid.
    """
    if in_units is None:
        in_units = np.ones(len(target), dtype=bool)
    n_unit_cells = int(in_units.sum())
    nt, nlat, nlon = grid.n_time, len(grid.lat), len(grid.lon)
    ti_, tj_ = target // nlon, target % nlon
    check_nb = cfg.qc_neighbor_check
    X = np.full((nt, len(target)), np.nan, dtype="float32")
    if check_nb:
        si, sj = neighbour_steps(grid.lat[ti_], float(grid.lat[1] - grid.lat[0]),
                                 float(grid.lon[1] - grid.lon[0]), cfg.qc_neighbor_distance_km)
        nbi = neighbour_index(target, nlat, nlon, si, sj)
        nb_missing = nbi < 0
        nbi = np.where(nb_missing, 0, nbi)
        DIF = np.full((nt, len(target)), np.nan, dtype="float32")   # cell - neighbour median
        NV = np.zeros((nt, len(target)), dtype=np.int8)              # valid neighbours
    n_valid_t, n_valid_all = [], []
    vmin, vmax, n_impl = np.inf, -np.inf, 0
    need = cfg.qc_neighbor_min_valid
    for t0 in range(0, grid.n_published, cfg.chunk_months):
        t1 = min(t0 + cfg.chunk_months, grid.n_published)
        d = grid.read(t0, t1).reshape(t1 - t0, -1)
        ok_all = ~np.isnan(d)
        n_valid_all.append(ok_all.sum(axis=1))
        if ok_all.any():
            vmin, vmax = min(vmin, float(np.nanmin(d))), max(vmax, float(np.nanmax(d)))
            n_impl += int((np.abs(d[ok_all]) > cfg.qc_abs_plausible_c).sum())
        x = d[:, target]
        X[t0:t1] = x
        n_valid_t.append((~np.isnan(x[:, in_units])).sum(axis=1))
        if not check_nb:
            continue
        nb = d[:, nbi]                                   # (t, n_target, 8)
        nb[:, nb_missing] = np.nan
        nb.sort(axis=2)                                  # NaNs sort last
        nvalid = (~np.isnan(nb)).sum(axis=2)
        lo = np.take_along_axis(nb, np.clip((nvalid - 1) // 2, 0, 7)[..., None], axis=2)[..., 0]
        hi = np.take_along_axis(nb, np.clip(nvalid // 2, 0, 7)[..., None], axis=2)[..., 0]
        med = np.where(nvalid > 0, (lo + hi) / 2, np.nan).astype("float32")
        DIF[t0:t1] = np.where(nvalid >= need, x - med, np.nan)
        NV[t0:t1] = nvalid
    # Threshold of every value, then flags.
    nb_cols = ["year", "month", "lat", "lon", "value", "neighbour_median",
               "difference_c", "n_valid_neighbours", "threshold_c"]
    if not check_nb:
        nb_flags = np.zeros((nt, len(target)), dtype=bool)
        nb_df = pd.DataFrame(columns=nb_cols)
        ti = np.array([], int)
    else:
        thr = neighbour_thresholds(X, DIF, grid.months, cfg)       # (n_time, n_target)
        nb_flags = np.abs(np.nan_to_num(DIF)) > np.nan_to_num(thr, nan=np.inf)
        ti, ci = np.nonzero(nb_flags)
    if check_nb and ti.size:
        nb_df = pd.DataFrame({
            "year": grid.years[ti], "month": grid.months[ti],
            "lat": grid.lat[ti_[ci]], "lon": grid.lon[tj_[ci]],
            "value": X[ti, ci].round(3), "neighbour_median": (X[ti, ci] - DIF[ti, ci]).round(3),
            "difference_c": DIF[ti, ci].round(3), "n_valid_neighbours": NV[ti, ci],
            "threshold_c": thr[ti, ci].round(3)})
    elif check_nb:
        nb_df = pd.DataFrame(columns=nb_cols)
    if check_nb:
        del DIF, NV
    npub = grid.n_published
    miss = pd.DataFrame({"year": grid.years[:npub], "month": grid.months[:npub],
                         "n_target_cells": n_unit_cells,
                         "n_valid_target_cells": np.concatenate(n_valid_t),
                         "n_valid_all_cells": np.concatenate(n_valid_all)})
    miss["share_valid_target"] = (miss["n_valid_target_cells"] / max(n_unit_cells, 1)).round(4)
    last = npub - 1
    structure = {
        "grid_shape": [nlat, nlon],
        "resolution_deg": [float(grid.lat[1] - grid.lat[0]), float(grid.lon[1] - grid.lon[0])],
        "first_month": f"{grid.years[0]}-{grid.months[0]:02d}",
        "last_published_month": f"{grid.years[last]}-{grid.months[last]:02d}",
        "internal_time_gaps": grid.attrs.get("n_internal_time_gaps", 0),
        "n_values_abs_gt_plausible": n_impl,
        "min_value": vmin, "max_value": vmax,
        "n_qc_cells": int(len(target)),
        "neighbour_check": bool(check_nb),
    }
    if check_nb and len(target):
        structure["neighbour_step_cells_north_south"] = int(si[0])
        structure["neighbour_step_cells_east_west_range"] = [int(sj.min()), int(sj.max())]
    return {"X": X, "nb_flags": nb_flags, "nb_df": nb_df, "missing": miss, "structure": structure}


def std_by_calendar_month(A: np.ndarray, months: np.ndarray, min_n: int) -> np.ndarray:
    """(12, n_cols) sample standard deviation of A (n_time, n_cols) per calendar month,
    NaN where fewer than min_n values."""
    out = np.full((12, A.shape[1]), np.nan, dtype="float32")
    for m in range(12):
        x = A[months == m + 1].astype(np.float64)
        n = (~np.isnan(x)).sum(axis=0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            sd = np.nanstd(x, axis=0, ddof=1)
        out[m] = np.where(n >= min_n, sd, np.nan)
    return out


def loo_std_by_calendar_month(A: np.ndarray, months: np.ndarray, min_n: int) -> np.ndarray:
    """
    Leave-one-out sample standard deviation for every value of A (n_time, n_cols): the std of
    the OTHER values of the same column and calendar month, so an outlier cannot inflate the
    spread it is judged against. NaN where A is NaN or fewer than min_n other values exist.
    """
    out = np.full(A.shape, np.nan, dtype="float32")
    for m in range(1, 13):
        idx = np.flatnonzero(months[:len(A)] == m)
        x = A[idx].astype(np.float64)
        ok = ~np.isnan(x)
        x0 = np.where(ok, x, 0.0)
        n, s1, s2 = ok.sum(axis=0), x0.sum(axis=0), (x0 ** 2).sum(axis=0)
        n1 = n - 1                                           # values left after removing one
        with np.errstate(invalid="ignore", divide="ignore"):
            var = (s2 - x0 ** 2 - (s1 - x0) ** 2 / n1) / (n1 - 1)
        sd = np.sqrt(np.clip(var, 0, None))
        out[idx] = np.where(ok & (n1 >= min_n), sd, np.nan)
    return out


def neighbour_thresholds(X: np.ndarray, DIF: np.ndarray, months: np.ndarray, cfg: Config) -> np.ndarray:
    """
    Neighbour-check threshold for every value (n_time, n_target):
      fixed          : qc_neighbor_threshold_c
      difference_std : qc_neighbor_k x the standard deviation of the cell's difference from
                       its neighbour median in the same calendar month of the other years
                       (how much it normally disagrees with its neighbours)
      anomaly_std    : qc_neighbor_k x the standard deviation of the cell's own anomalies in
                       the same calendar month of the other years
    Leave-one-out, so a large value cannot raise its own threshold. The fixed value is used
    where fewer than qc_range_min_years other values exist.
    """
    if cfg.qc_neighbor_threshold_mode == "fixed":
        return np.full(X.shape, cfg.qc_neighbor_threshold_c, dtype="float32")
    src = DIF if cfg.qc_neighbor_threshold_mode == "difference_std" else X
    sd = loo_std_by_calendar_month(src, months, cfg.qc_range_min_years)
    return np.where(np.isnan(sd), cfg.qc_neighbor_threshold_c, cfg.qc_neighbor_k * sd).astype("float32")


def missing_summary(miss: pd.DataFrame, cfg: Config) -> dict:
    latest = float(miss["share_valid_target"].iloc[-1])
    ref = float(miss["share_valid_target"].iloc[-13:-1].median()) if len(miss) > 13 else latest
    return {"latest_share_valid_target": latest, "prior12_median_share_valid_target": ref,
            "latest_month_incomplete": bool(ref - latest > cfg.qc_latest_drop_tol)}


def range_margin(d: np.ndarray, cfg: Config, axis: int = 0):
    """Margin of the range check: fixed, or qc_range_margin_k x the standard deviation of
    the values along `axis` (the years) for each cell / unit and calendar month / period."""
    if cfg.qc_range_margin_mode == "fixed":
        return cfg.qc_range_margin_c
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return cfg.qc_range_margin_k * np.nanstd(d, axis=axis, ddof=1)


def detrended_departures(Y: np.ndarray, window: int) -> tuple[np.ndarray, np.ndarray]:
    """
    Along axis 0 (years): expected value = mean of the other years within a centred window of
    `window` years (shorter at the ends of the record; the value itself is left out), and the
    departure = value - expected. Removes the slow climate signal (warming) so that what is
    left is year-to-year variability plus any error. Any trailing shape is allowed.
    """
    h = window // 2
    ok = ~np.isnan(Y)
    Y0 = np.where(ok, Y, 0.0).astype(np.float64)
    zeros = np.zeros((1,) + Y.shape[1:])
    cs = np.concatenate([zeros, np.cumsum(Y0, axis=0)])
    cn = np.concatenate([zeros, np.cumsum(ok, axis=0)])
    n_y = Y.shape[0]
    lo = np.clip(np.arange(n_y) - h, 0, n_y)
    hi = np.clip(np.arange(n_y) + h + 1, 0, n_y)
    tot = cs[hi] - cs[lo] - Y0
    cnt = cn[hi] - cn[lo] - ok
    with np.errstate(invalid="ignore", divide="ignore"):
        expected = np.where(cnt > 0, tot / cnt, np.nan)
    return expected, Y - expected


def loo_zscore(R: np.ndarray, min_n: int) -> np.ndarray:
    """|R - mean of the other values| / std of the other values, along axis 0; NaN where R is
    NaN or fewer than min_n other values exist (leave-one-out: a value cannot hide itself)."""
    ok = ~np.isnan(R)
    R0 = np.where(ok, R, 0.0)
    n, s1, s2 = ok.sum(axis=0), R0.sum(axis=0), (R0 ** 2).sum(axis=0)
    n1 = n - 1
    with np.errstate(invalid="ignore", divide="ignore"):
        mu = (s1 - R0) / n1
        var = (s2 - R0 ** 2 - (s1 - R0) ** 2 / n1) / (n1 - 1)
        z = np.abs(R - mu) / np.sqrt(np.clip(var, 0, None))
    return np.where(ok & (n1 >= min_n), z, np.nan)


def region_boxes(lat: np.ndarray, lon: np.ndarray, box_deg: float):
    """Box row / column of each cell (boxes of box_deg degrees) and the number of box rows / columns."""
    nbi, nbj = int(np.ceil(180 / box_deg)), int(np.ceil(360 / box_deg))
    bi = np.clip(np.floor((np.asarray(lat) + 90) / box_deg).astype(int), 0, nbi - 1)
    bj = np.clip(np.floor((np.asarray(lon) + 180) / box_deg).astype(int), 0, nbj - 1)
    return bi, bj, nbi, nbj


def box_neighbourhood_sum(A: np.ndarray, h: int) -> np.ndarray:
    """Sum over the (2h+1) x (2h+1) block of boxes around every box; A is (rows, nbi, nbj).
    Longitude wraps; latitude stops at the poles."""
    nbi = A.shape[1]
    P = np.pad(A, ((0, 0), (h, h), (0, 0)))
    out = np.zeros_like(A)
    for di in range(-h, h + 1):
        band = P[:, h + di:h + di + nbi, :]
        for dj in range(-h, h + 1):
            out += np.roll(band, dj, axis=2)
    return out


def regional_reference(Y: np.ndarray, bi, bj, nbi: int, nbj: int, cfg: Config) -> np.ndarray:
    """
    For values Y (rows = time steps, columns = cells): the mean of all OTHER cells with data in
    the block of qc_range_region_boxes x qc_range_region_boxes boxes around each cell's box, in
    the same time step. NaN where fewer than qc_range_region_min_cells other cells have data.
    """
    rows, n = Y.shape
    ok = ~np.isnan(Y)
    Y0 = np.where(ok, Y, 0.0)
    box = bi * nbj + bj
    idx = np.arange(rows)[:, None] * (nbi * nbj) + box[None, :]
    S = np.bincount(idx.ravel(), weights=Y0.ravel(), minlength=rows * nbi * nbj).reshape(rows, nbi, nbj)
    C = np.bincount(idx[ok], minlength=rows * nbi * nbj).reshape(rows, nbi, nbj).astype(float)
    h = cfg.qc_range_region_boxes // 2
    NS = box_neighbourhood_sum(S, h).reshape(rows, -1)[:, box] - Y0
    NC = box_neighbourhood_sum(C, h).reshape(rows, -1)[:, box] - ok
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(NC >= cfg.qc_range_region_min_cells, NS / np.maximum(NC, 1), np.nan)


def drift_departures(Y: np.ndarray, R: np.ndarray, min_n: int) -> tuple[np.ndarray, np.ndarray]:
    """
    Along axis 0 (years), per column: least-squares fit Y = a + b R + c t over every year where
    both are present (t = years, so c is a slow linear drift between the series and its
    reference). Returns (expected = a + b R + c t, departure = Y - expected); NaN where Y or R
    is missing or fewer than min_n + 1 years are available. Every year has the same weight:
    there is no moving window, so the first and last years are treated like any other.
    """
    shape = Y.shape
    Y2, R2 = Y.reshape(shape[0], -1).astype(np.float64), R.reshape(shape[0], -1).astype(np.float64)
    ok = ~np.isnan(Y2) & ~np.isnan(R2)
    t = ((np.arange(shape[0]) - (shape[0] - 1) / 2) / 50.0)[:, None] * np.ones((1, Y2.shape[1]))
    one = ok.astype(np.float64)
    r = np.where(ok, R2, 0.0)
    tt = np.where(ok, t, 0.0)
    y = np.where(ok, Y2, 0.0)
    cols = (one, r, tt)
    G = np.empty((Y2.shape[1], 3, 3))
    hvec = np.empty((Y2.shape[1], 3))
    for i in range(3):
        hvec[:, i] = (cols[i] * y).sum(axis=0)
        for j in range(i, 3):
            G[:, i, j] = G[:, j, i] = (cols[i] * cols[j]).sum(axis=0)
    n = ok.sum(axis=0)
    det = np.linalg.det(G)
    good = (n >= min_n + 1) & (np.abs(det) > 1e-9 * np.maximum(np.abs(G[:, 1, 1]) * n * n, 1e-12))
    coef = np.full((Y2.shape[1], 3), np.nan)
    if good.any():
        coef[good] = np.linalg.solve(G[good], hvec[good][..., None])[..., 0]
    expected = coef[:, 0] + coef[:, 1] * R2 + coef[:, 2] * t
    expected = np.where(ok, expected, np.nan)
    return expected.reshape(shape), (Y2 - expected).reshape(shape)


def _qc_range_regional(X: np.ndarray, grid, target: np.ndarray, cfg: Config) -> tuple[pd.DataFrame, np.ndarray]:
    """qc_range_method "regional_drift" for the target cells (one calendar month at a time)."""
    nt, n = X.shape
    nlon = len(grid.lon)
    lat, lon = grid.lat[target // nlon], grid.lon[target % nlon]
    bi, bj, nbi, nbj = region_boxes(lat, lon, cfg.qc_range_region_deg)
    flags = np.zeros((nt, n), dtype=bool)
    year_of = grid.years[::12]
    rows = []
    for m in range(12):
        Y = X[m::12].astype(np.float64)                       # (years, cells)
        R = regional_reference(Y, bi, bj, nbi, nbj, cfg)
        expected, dep = drift_departures(Y, R, cfg.qc_range_min_years)
        z = loo_zscore(dep, cfg.qc_range_min_years)
        f = np.nan_to_num(z) > cfg.qc_range_regional_z
        if cfg.qc_range_from_year is not None:
            f &= (year_of >= cfg.qc_range_from_year)[:, None]
        flags[m::12] = f
        yi, ci = np.nonzero(f)
        if yi.size:
            rows.append(pd.DataFrame({
                "year": year_of[yi], "month": m + 1, "lat": lat[ci], "lon": lon[ci],
                "value": Y[yi, ci].round(3), "regional_mean": R[yi, ci].round(3),
                "expected": expected[yi, ci].round(3), "departure_c": dep[yi, ci].round(3),
                "direction": np.where(dep[yi, ci] > 0, "above_expected", "below_expected"),
                "z_score": z[yi, ci].round(2)}))
    cols = ["year", "month", "lat", "lon", "value", "regional_mean", "expected", "departure_c",
            "direction", "z_score"]
    if not rows:
        return pd.DataFrame(columns=cols), flags
    df = pd.concat(rows, ignore_index=True).sort_values(["year", "month", "lat", "lon"])
    return df.reset_index(drop=True), flags


def unit_regional_reference(X: np.ndarray, grid, target: np.ndarray, pu: np.ndarray, pt: np.ndarray,
                            n_units: int, cfg: Config) -> np.ndarray:
    """
    Monthly reference series for each unit (country): the mean of the cells with data in the
    boxes the unit touches plus the surrounding boxes (qc_range_region_boxes // 2 on every
    side), leaving out the unit's own cells. (n_units, n_time); NaN where fewer than
    qc_range_region_min_cells such cells have data.
    """
    nt, n = X.shape
    nlon = len(grid.lon)
    bi, bj, nbi, nbj = region_boxes(grid.lat[target // nlon], grid.lon[target % nlon], cfg.qc_range_region_deg)
    nbox = nbi * nbj
    box = bi * nbj + bj
    own = pd.DataFrame({"u": pu, "c": pt}).drop_duplicates()
    ou, oc = own["u"].values, own["c"].values
    touched = np.zeros((n_units, nbi, nbj))
    touched[ou, bi[oc], bj[oc]] = 1.0
    M = (box_neighbourhood_sum(touched, cfg.qc_range_region_boxes // 2) > 0).reshape(n_units, nbox).astype(float)
    out = np.full((n_units, nt), np.nan)
    for t0 in range(0, nt, cfg.chunk_months):
        x = X[t0:t0 + cfg.chunk_months].astype(np.float64)
        rows = x.shape[0]
        ok = ~np.isnan(x)
        x0 = np.where(ok, x, 0.0)
        idx = np.arange(rows)[:, None] * nbox + box[None, :]
        S = np.bincount(idx.ravel(), weights=x0.ravel(), minlength=rows * nbox).reshape(rows, nbox)
        C = np.bincount(idx[ok], minlength=rows * nbox).reshape(rows, nbox).astype(float)
        num, cnt = S @ M.T, C @ M.T
        for k in range(rows):
            num[k] -= np.bincount(ou, weights=x0[k, oc], minlength=n_units)
            cnt[k] -= np.bincount(ou, weights=ok[k, oc].astype(float), minlength=n_units)
        with np.errstate(invalid="ignore", divide="ignore"):
            out[:, t0:t0 + rows] = np.where(cnt >= cfg.qc_range_region_min_cells,
                                            num / np.maximum(cnt, 1), np.nan).T
    return out


def qc_range_target(X: np.ndarray, grid, target: np.ndarray, cfg: Config,
                    block: int = 20000) -> tuple[pd.DataFrame, np.ndarray]:
    """
    Range check on the target cells, processed in blocks of cells.
    qc_range_method "regional_drift" (default): see _qc_range_regional and drift_departures.
    qc_range_method "detrended_outlier": for each cell and calendar month, the slow
    climate signal is removed with a leave-one-out running mean over qc_range_window_years, and
    a value is flagged when its departure is more than qc_range_z standard deviations from the
    cell's other departures (above_expected / below_expected).
    qc_range_method "record": see _qc_range_record.
    Only values from qc_range_from_year on are flagged; the whole record is the reference.
    """
    if cfg.qc_range_method == "record":
        return _qc_range_record(X, grid, target, cfg, block)
    if cfg.qc_range_method == "regional_drift":
        return _qc_range_regional(X, grid, target, cfg)
    nt, n = X.shape
    n_y = nt // 12
    nlon = len(grid.lon)
    flags = np.zeros((nt, n), dtype=bool)
    rows = []
    for c0 in range(0, n, block):
        c1 = min(c0 + block, n)
        d = X[:, c0:c1].reshape(n_y, 12, c1 - c0).astype(np.float64)
        expected, dep = detrended_departures(d, cfg.qc_range_window_years)
        z = loo_zscore(dep, cfg.qc_range_min_years)
        f = np.nan_to_num(z) > cfg.qc_range_z
        if cfg.qc_range_from_year is not None:
            f &= ~(grid.years[::12] < cfg.qc_range_from_year)[:, None, None]
        flags[:, c0:c1] = f.reshape(nt, c1 - c0)
        yi, mi, ci = np.nonzero(f)
        if yi.size:
            cell = target[c0 + ci]
            rows.append(pd.DataFrame({
                "year": grid.years[0] + yi, "month": mi + 1,
                "lat": grid.lat[cell // nlon], "lon": grid.lon[cell % nlon],
                "value": d[yi, mi, ci].round(3), "expected": expected[yi, mi, ci].round(3),
                "departure_c": dep[yi, mi, ci].round(3),
                "direction": np.where(dep[yi, mi, ci] > 0, "above_expected", "below_expected"),
                "z_score": z[yi, mi, ci].round(2)}))
    cols = ["year", "month", "lat", "lon", "value", "expected", "departure_c", "direction", "z_score"]
    if not rows:
        return pd.DataFrame(columns=cols), flags
    df = pd.concat(rows, ignore_index=True).sort_values(["year", "month", "lat", "lon"])
    return df.reset_index(drop=True), flags


def _qc_range_record(X: np.ndarray, grid, target: np.ndarray, cfg: Config,
                     block: int = 20000) -> tuple[pd.DataFrame, np.ndarray]:
    """
    qc_range_method "record" (v0.3-v0.4, not detrended): for each cell and calendar month a
    value is flagged when it beats every other year by more than the margin (record high:
    above_max; record low: below_min). With qc_range_margin_mode "fixed" this equals
    qc_range_cells. Only values from qc_range_from_year on are flagged.
    """
    nt, n = X.shape
    n_y = nt // 12
    nlon = len(grid.lon)
    flags = np.zeros((nt, n), dtype=bool)
    rows = []
    for c0 in range(0, n, block):
        c1 = min(c0 + block, n)
        d = X[:, c0:c1].reshape(n_y, 12, c1 - c0)
        cnt = (~np.isnan(d)).sum(axis=0)
        s = np.sort(d, axis=0)
        take = lambda k: np.take_along_axis(s, np.clip(k, 0, n_y - 1)[None], axis=0)[0]
        mx1, mx2, mn1, mn2 = take(cnt - 1), take(cnt - 2), s[0], s[1]
        ok = cnt >= cfg.qc_range_min_years + 1
        margin = range_margin(d, cfg, axis=0)
        with np.errstate(invalid="ignore"):
            hi = ok & (d == mx1) & (mx1 - mx2 > margin)
            lo = ok & (d == mn1) & (mn2 - mn1 > margin)
        if cfg.qc_range_from_year is not None:
            early = (grid.years[::12] < cfg.qc_range_from_year)[:, None, None]
            hi, lo = hi & ~early, lo & ~early
        flags[:, c0:c1] = (hi | lo).reshape(nt, c1 - c0)
        yi, mi, ci = np.nonzero(hi | lo)
        if yi.size:
            cell = target[c0 + ci]
            rows.append(pd.DataFrame({
                "year": grid.years[0] + yi, "month": mi + 1,
                "lat": grid.lat[cell // nlon], "lon": grid.lon[cell % nlon],
                "value": d[yi, mi, ci].round(3),
                "direction": np.where(hi[yi, mi, ci], "above_max", "below_min"),
                "other_values_bound": np.where(hi[yi, mi, ci], mx2[mi, ci], mn2[mi, ci]).round(3),
                "margin_c": np.round(np.broadcast_to(margin, mx1.shape)[mi, ci], 3)}))
    cols = ["year", "month", "lat", "lon", "value", "direction", "other_values_bound", "margin_c",
            "exceedance_c"]
    if not rows:
        return pd.DataFrame(columns=cols), flags
    df = pd.concat(rows, ignore_index=True)
    df["exceedance_c"] = (df["value"] - df["other_values_bound"]).abs().round(3)
    df = df.sort_values(["year", "month", "lat", "lon"]).reset_index(drop=True)
    return df, flags


def aggregate_pairs(X: np.ndarray, flags: np.ndarray, pu: np.ndarray, pt: np.ndarray,
                    pw: np.ndarray, n_units: int, cfg: Config) -> dict:
    """
    Weighted mean per unit and month from flat (unit, target cell, weight) pairs,
    using valid cells only (np.bincount per month, as in reproduce_giss_fao.py):

        value(u, t)    = sum_c w_uc x_ct / sum_c w_uc   (c with data at t)
        coverage(u, t) = sum_c w_uc [x_ct valid] / sum_c w_uc

    A value is kept whenever coverage > 0 (any data) if min_valid_coverage is 0,
    otherwise only when coverage >= min_valid_coverage. flag_share = share of the
    valid weight coming from QC-flagged cells.
    """
    nt = X.shape[0]
    val = np.full((n_units, nt), np.nan)
    cov = np.zeros((n_units, nt))
    share = np.zeros((n_units, nt))
    tot = np.bincount(pu, weights=pw, minlength=n_units)
    has_w = tot > 0
    for t0 in range(0, nt, cfg.chunk_months):
        t1 = min(t0 + cfg.chunk_months, nt)
        V = X[t0:t1][:, pt].astype(np.float64)
        OK = ~np.isnan(V)
        F = flags[t0:t1][:, pt] & OK
        for k in range(t1 - t0):
            ok = OK[k]
            num = np.bincount(pu[ok], weights=V[k][ok] * pw[ok], minlength=n_units)
            den = np.bincount(pu[ok], weights=pw[ok], minlength=n_units)
            fden = np.bincount(pu[F[k]], weights=pw[F[k]], minlength=n_units)
            has = den > 0
            val[has, t0 + k] = num[has] / den[has]
            cov[has_w, t0 + k] = den[has_w] / tot[has_w]
            share[has, t0 + k] = fden[has] / den[has]
    if cfg.min_valid_coverage > 0:
        val[cov < cfg.min_valid_coverage] = np.nan
    return {"value": val, "coverage": cov, "flag_share": share}


def qc_unit_range(p: np.ndarray, cfg: Config, years: np.ndarray | None = None,
                  p_ref: np.ndarray | None = None) -> np.ndarray:
    """Range check on unit series (unit, year, period), same rule as the cell check. For
    regional_drift, p_ref holds each unit's reference series (unit_regional_reference turned
    into the same periods)."""
    if cfg.qc_range_method == "regional_drift":
        if p_ref is None:
            raise ValueError("regional_drift needs the units' reference series (p_ref)")
        _, dep = drift_departures(np.moveaxis(p, 1, 0), np.moveaxis(p_ref, 1, 0), cfg.qc_range_min_years)
        z = loo_zscore(dep.reshape(dep.shape[0], -1), cfg.qc_range_min_years).reshape(dep.shape)
        out = np.moveaxis(np.nan_to_num(z) > cfg.qc_range_regional_z, 0, 1)
        if cfg.qc_range_from_year is not None and years is not None:
            out &= (np.asarray(years) >= cfg.qc_range_from_year)[None, :, None]
        return out
    if cfg.qc_range_method == "detrended_outlier":
        d = np.moveaxis(p, 1, 0).astype(np.float64)                 # (year, unit, period)
        _, dep = detrended_departures(d, cfg.qc_range_window_years)
        out = np.moveaxis(np.nan_to_num(loo_zscore(dep, cfg.qc_range_min_years)) > cfg.qc_range_z, 0, 1)
        if cfg.qc_range_from_year is not None and years is not None:
            out &= (np.asarray(years) >= cfg.qc_range_from_year)[None, :, None]
        return out
    n_y = p.shape[1]
    n = (~np.isnan(p)).sum(axis=1)
    s = np.sort(p, axis=1)
    take = lambda k: np.take_along_axis(s, np.clip(k, 0, n_y - 1)[:, None, :], axis=1)[:, 0, :]
    mx1, mx2, mn1, mn2 = take(n - 1), take(n - 2), s[:, 0, :], s[:, 1, :]
    ok = (n >= cfg.qc_range_min_years + 1)[:, None, :]
    margin = range_margin(p, cfg, axis=1)
    with np.errstate(invalid="ignore"):
        hi = ok & (p == mx1[:, None, :]) & ((mx1 - mx2) > margin)[:, None, :]
        lo = ok & (p == mn1[:, None, :]) & ((mn2 - mn1) > margin)[:, None, :]
    out = hi | lo
    if cfg.qc_range_from_year is not None and years is not None:
        out &= (np.asarray(years) >= cfg.qc_range_from_year)[None, :, None]
    return out


def qc_boundaries(features, fw: pd.DataFrame, grid: Grid, cfg: Config, read_stats: dict) -> tuple[dict, pd.DataFrame]:
    """
    Checks on the boundary layer: empty geometries, coordinates outside the
    valid range, duplicate or inconsistent codes, sub-grid features, and
    overlaps (cells where the fractions of all features add up to more
    than 1 + qc_overlap_tol).
    """
    attrs = pd.DataFrame([f.attrs for f in features])
    res = dict(read_stats)
    res["n_empty_geometries"] = int(sum(1 for f in features if not f.rings))
    bad = 0
    for f in features:
        for r in f.rings:
            if (not np.isfinite(r).all() or (np.abs(r[:, 0]) > 180 + 1e-4).any()
                    or (np.abs(r[:, 1]) > 90 + 1e-4).any()):
                bad += 1
                break
    res["n_features_bad_coordinates"] = bad
    for fld in (cfg.admin0_code_field, cfg.admin1_code_field):
        if fld and fld not in attrs.columns:
            raise KeyError(f"Field {fld!r} not in boundary attributes {list(attrs.columns)}")
    if cfg.admin1_code_field:
        res["n_duplicate_admin1_codes"] = int(attrs[cfg.admin1_code_field].duplicated().sum())
    per0 = attrs.groupby(cfg.admin0_code_field)
    res["n_admin0_codes"] = int(per0.ngroups)
    res["admin0_codes_with_several_names"] = [
        str(k) for k, v in per0[cfg.admin0_name_field].nunique().items() if v > 1]
    if cfg.iso3_field:
        iso = per0[cfg.iso3_field].nunique()
        res["admin0_codes_with_several_iso3"] = [str(k) for k, v in iso.items() if v > 1]
        shared = attrs.groupby(cfg.iso3_field)[cfg.admin0_code_field].nunique()
        res["iso3_shared_by_several_admin0"] = sorted(str(k) for k, v in shared.items() if v > 1)
    res["n_subgrid_features"] = int((fw.groupby("feature")["method"].first() == "subgrid_fallback").sum())
    f = fw[fw["lat_idx"] >= 0]
    tot = f.groupby(["lat_idx", "lon_idx"])["frac"].sum().reset_index()
    ov = tot[tot["frac"] > 1 + cfg.qc_overlap_tol].copy()
    ov["lat"] = grid.lat[ov["lat_idx"].values]
    ov["lon"] = grid.lon[ov["lon_idx"].values]
    res["n_cells_overlap"] = int(len(ov))
    return res, ov[["lat", "lon", "frac"]].rename(columns={"frac": "sum_of_fractions"})


# =============================================================================
# 11. OUTPUT TABLES
# =============================================================================

def build_long_table(units, key, p_val, p_cov, p_flag, p_range, sub_units,
                     years, cfg: Config) -> pd.DataFrame:
    """
    Long table: one row per unit x year x period with a value, the minimum
    data coverage of its months and QC flags. Rows without a value are
    omitted (FAOSTAT convention); missing data are reported in the QC outputs.
    Flags: LOW_COVERAGE, OUTSIDE_HIST_RANGE, FLAGGED_CELLS, SUBGRID_UNIT.
    """
    n_u, n_y, n_p = p_val.shape
    ui, yi, pi = np.meshgrid(np.arange(n_u), np.arange(n_y), np.arange(n_p), indexing="ij")
    keep = ~np.isnan(p_val)
    if cfg.output_start_year is not None:
        keep &= (years[yi] >= cfg.output_start_year)
    ui, yi, pi = ui[keep], yi[keep], pi[keep]
    flags = np.full(ui.size, "", dtype=object)
    for mask, label in ((p_cov[ui, yi, pi] < cfg.qc_low_coverage_warn, "LOW_COVERAGE"),
                        (p_range[ui, yi, pi], "OUTSIDE_HIST_RANGE"),
                        (p_flag[ui, yi, pi], "FLAGGED_CELLS"),
                        (sub_units[ui], "SUBGRID_UNIT")):
        flags[mask] = np.where(flags[mask] == "", label, flags[mask] + ";" + label)
    cov = p_cov[ui, yi, pi]
    df = pd.DataFrame({
        key: units[key].values[ui], "year": years[yi],
        "period": [PERIODS[i][0] for i in pi], "period_type": [PERIODS[i][1] for i in pi],
        "element": "temperature_change", "unit": "degC",
        "value": p_val[ui, yi, pi].round(3), "coverage": cov.round(3),
        "coverage_tier": coverage_tier(cov, cfg),
        "qc_flags": flags,
    })
    level_name = cfg.admin0_name_field if key == cfg.admin0_code_field else cfg.admin1_name_field
    cols = [key, level_name, cfg.iso3_field, *(cfg.extra_admin0_fields if key == cfg.admin0_code_field else []),
            cfg.admin0_code_field, cfg.admin0_name_field, "faostat_code"]
    cols = [c for c in dict.fromkeys(cols) if c and c in units.columns]
    lookup = units[cols].copy()
    if "faostat_code" not in lookup:
        lookup["faostat_code"] = pd.array([pd.NA] * len(lookup), dtype="Int64")
    return lookup.merge(df, on=key, how="right")


def coverage_tier(cov: np.ndarray, cfg: Config) -> np.ndarray:
    """full >= coverage_tier_full > moderate >= coverage_tier_moderate > limited."""
    return np.where(cov >= cfg.coverage_tier_full, "full",
                    np.where(cov >= cfg.coverage_tier_moderate, "moderate", "limited"))


def attach_crosswalk(units: pd.DataFrame, key: str, cfg: Config) -> pd.DataFrame:
    """Join cfg.crosswalk_csv to the admin-0 units (left join on key = crosswalk_key)."""
    if not cfg.crosswalk_csv:
        return units
    cw = pd.read_csv(cfg.crosswalk_csv)
    if cfg.crosswalk_key not in cw:
        raise KeyError(f"crosswalk_key {cfg.crosswalk_key!r} not in {cfg.crosswalk_csv}")
    cw = cw.drop_duplicates(cfg.crosswalk_key)
    out = units.merge(cw, left_on=key, right_on=cfg.crosswalk_key, how="left",
                      suffixes=("", "_crosswalk"))
    if cfg.crosswalk_key != key and cfg.crosswalk_key in out:
        out = out.drop(columns=cfg.crosswalk_key)
    if "faostat_code" in out:
        out["faostat_code"] = out["faostat_code"].astype("Int64")
    n = int(out["faostat_code"].notna().sum()) if "faostat_code" in out else 0
    LOG.info("  crosswalk %s: %d of %d units have a FAOSTAT code", Path(cfg.crosswalk_csv).name,
             n, len(out))
    return out


def apply_faostat_overrides(units: pd.DataFrame, key: str, cfg: Config) -> tuple[pd.DataFrame, dict | None]:
    """
    Apply cfg.faostat_overrides_csv: FAO's decisions on the FAOSTAT code of GAUL 2024 units,
    replacing the code proposed by the crosswalk. Columns: gaul2024_gaul0_code (required),
    faostat_code (a number, or blank for "no FAOSTAT code"), note (why; optional); any other
    column (e.g. gaul2024_name, decided_by, date) is kept as information only.
    Adds faostat_source ("crosswalk", "override" or blank) and faostat_note to the units.
    Raises on rows that cannot be applied (unknown or repeated GAUL code, non-numeric code);
    warns when two units end up with the same FAOSTAT code.
    """
    if "faostat_code" not in units:
        units = units.assign(faostat_code=pd.array([pd.NA] * len(units), dtype="Int64"))
    units = units.copy()
    units["faostat_source"] = np.where(units["faostat_code"].notna(), "crosswalk", "")
    units["faostat_note"] = ""
    if not cfg.faostat_overrides_csv:
        return units, None
    path = Path(cfg.faostat_overrides_csv)
    if cfg.boundary_source != "shapefile":
        LOG.info("  FAOSTAT overrides not applied: units are %s codes, overrides are keyed on GAUL 2024",
                 cfg.boundary_source)
        return units, {"path": str(path), "applied": 0, "note": "not applied (units are not GAUL 2024)"}
    ov = pd.read_csv(path, dtype={"note": str}, keep_default_na=True, comment="#")
    ov.columns = [c.strip() for c in ov.columns]
    for col in ("gaul2024_gaul0_code", "faostat_code"):
        if col not in ov:
            raise ValueError(f"{path}: column {col!r} is missing (needed: gaul2024_gaul0_code, faostat_code)")
    ov = ov.dropna(how="all")
    info = {"path": str(path), "sha256": sha256sum(path), "rows": int(len(ov)), "applied": 0,
            "changes": [], "duplicate_faostat_codes": []}
    if ov.empty:
        LOG.info("  FAOSTAT overrides %s: no rows", path.name)
        return units, info
    try:
        ov["gaul2024_gaul0_code"] = ov["gaul2024_gaul0_code"].astype(int)
        codes = pd.to_numeric(ov["faostat_code"], errors="raise")
    except (ValueError, TypeError) as err:
        raise ValueError(f"{path}: gaul2024_gaul0_code and faostat_code must be whole numbers "
                         f"(faostat_code may be blank): {err}") from None
    if (codes.dropna() % 1 != 0).any():
        raise ValueError(f"{path}: faostat_code must be a whole number or blank")
    ov["faostat_code"] = codes.astype("Int64")
    dup = ov["gaul2024_gaul0_code"][ov["gaul2024_gaul0_code"].duplicated()].tolist()
    if dup:
        raise ValueError(f"{path}: GAUL 2024 code(s) listed more than once: {sorted(set(dup))}")
    unknown = sorted(set(ov["gaul2024_gaul0_code"]) - set(units[key].astype(int)))
    if unknown:
        raise ValueError(f"{path}: GAUL 2024 code(s) not in the boundary layer: {unknown}")
    pos = pd.Series(np.arange(len(units)), index=units[key].astype(int).values)
    name_col = cfg.admin0_name_field if cfg.admin0_name_field in units else key
    for r in ov.itertuples(index=False):
        i = int(pos[r.gaul2024_gaul0_code])
        old = units["faostat_code"].iloc[i]
        new = r.faostat_code
        units.iloc[i, units.columns.get_loc("faostat_code")] = new
        units.iloc[i, units.columns.get_loc("faostat_source")] = "override"
        note = getattr(r, "note", "")
        units.iloc[i, units.columns.get_loc("faostat_note")] = "" if pd.isna(note) else str(note)
        info["changes"].append({"gaul2024_gaul0_code": int(r.gaul2024_gaul0_code),
                                "name": str(units[name_col].iloc[i]),
                                "from": None if pd.isna(old) else int(old),
                                "to": None if pd.isna(new) else int(new)})
    units["faostat_code"] = units["faostat_code"].astype("Int64")
    info["applied"] = len(info["changes"])
    fs = units["faostat_code"].dropna()
    info["duplicate_faostat_codes"] = sorted(int(c) for c in fs[fs.duplicated()].unique())
    if info["duplicate_faostat_codes"]:
        LOG.warning("FAOSTAT code(s) now used by more than one unit: %s", info["duplicate_faostat_codes"])
    LOG.info("  FAOSTAT overrides %s: %d applied; %d of %d units have a FAOSTAT code", path.name,
             info["applied"], int(units["faostat_code"].notna().sum()), len(units))
    return units, info


def read_giss_csv_set(path) -> dict:
    """{file stem: DataFrame} from a zip or folder of GISS-format CSVs ('._*' ignored)."""
    import io
    import zipfile
    out = {}
    path = Path(path)
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            for name in z.namelist():
                base = Path(name).name
                if base.startswith("._") or not base.endswith(".csv") or name.startswith("__MACOSX"):
                    continue
                out[base[:-4]] = pd.read_csv(io.BytesIO(z.read(name)))
    else:
        for f in sorted(path.glob("*.csv")):
            if not f.name.startswith("._"):
                out[f.stem] = pd.read_csv(f)
    return out


def revision_check(current, previous, threshold: float = 0.1) -> dict:
    """
    Compare two GISS-format deliveries file by file (same file names), year by year and
    column by column (12 months, 4 seasons, metANN), over the years present in both.
    Returns tables:
      values  : every value revised by more than `threshold` (and every value that
                appeared or disappeared), with previous, current and difference
      by_unit : per file: values compared, revised, max |diff| (all columns / metANN),
                year and column of the largest revision
      summary : overall counts
    """
    cur, prev = read_giss_csv_set(current), read_giss_csv_set(previous)
    rows, per = [], []
    cols = GISS_CSV_COLUMNS[1:]
    for stem in sorted(set(cur) & set(prev), key=lambda x: (len(x), x)):
        a, b = prev[stem].set_index("YEAR"), cur[stem].set_index("YEAR")
        yrs = a.index.intersection(b.index)
        A, B = a.loc[yrs, cols].values.astype(float), b.loc[yrs, cols].values.astype(float)
        ma, mb = A == 9999.0, B == 9999.0
        both = ~ma & ~mb
        d = np.where(both, B - A, np.nan)
        big = both & (np.abs(np.nan_to_num(d)) > threshold)
        changed = ma != mb
        yi, ci = np.nonzero(big | changed)
        if yi.size:
            rows.append(pd.DataFrame({
                "file": stem, "year": yrs[yi], "column": [cols[k] for k in ci],
                "previous": np.where(ma[yi, ci], np.nan, A[yi, ci]),
                "current": np.where(mb[yi, ci], np.nan, B[yi, ci]),
                "difference": d[yi, ci],
                "kind": np.where(changed[yi, ci], np.where(ma[yi, ci], "appeared", "disappeared"),
                                 "revised")}))
        absd = np.abs(d)
        rec = {"file": stem, "n_compared": int(both.sum()), "n_revised_gt_threshold": int(big.sum()),
               "n_appeared": int((ma & ~mb).sum()), "n_disappeared": int((~ma & mb).sum()),
               "max_abs_diff": float(np.nanmax(absd)) if both.any() else np.nan,
               "mean_abs_diff": float(np.nanmean(absd)) if both.any() else np.nan,
               "max_abs_diff_metANN": float(np.nanmax(absd[:, -1])) if both[:, -1].any() else np.nan}
        if both.any():
            k = np.nanargmax(absd)
            rec["year_of_max"], rec["column_of_max"] = int(yrs[k // len(cols)]), cols[k % len(cols)]
        else:
            rec["year_of_max"], rec["column_of_max"] = pd.NA, None
        per.append(rec)
    vals = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(
        columns=["file", "year", "column", "previous", "current", "difference", "kind"])
    by = pd.DataFrame(per)
    summ = {"current": str(current), "previous": str(previous), "threshold_c": threshold,
            "n_files_current": len(cur), "n_files_previous": len(prev),
            "files_only_in_current": sorted(set(cur) - set(prev)),
            "files_only_in_previous": sorted(set(prev) - set(cur)),
            "n_values_compared": int(by.n_compared.sum()) if len(by) else 0,
            "n_values_revised_gt_threshold": int(by.n_revised_gt_threshold.sum()) if len(by) else 0,
            "n_files_with_revisions_gt_threshold": int((by.n_revised_gt_threshold > 0).sum()) if len(by) else 0,
            "n_values_appeared": int(by.n_appeared.sum()) if len(by) else 0,
            "n_values_disappeared": int(by.n_disappeared.sum()) if len(by) else 0,
            "max_abs_diff": float(by.max_abs_diff.max()) if len(by) else None}
    if len(by) and by.max_abs_diff.notna().any():
        top = by.loc[by.max_abs_diff.idxmax()]
        summ["largest"] = {"file": top.file, "year": int(top.year_of_max),
                           "column": top.get("column_of_max"), "abs_diff": float(top.max_abs_diff)}
    return {"values": vals, "by_unit": by, "summary": summ}


GISS_CSV_COLUMNS = ["YEAR", "JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT",
                    "NOV", "DEC", "D-J-F", "M-A-M", "J-J-A", "S-O-N", "metANN"]


def giss_csv_name(row, key: str, cfg: Config) -> str:
    """File stem for one unit under cfg.giss_csv_key."""
    if cfg.giss_csv_key == "faostat":
        fs = row.get("faostat_code")
        if fs is not None and not pd.isna(fs):
            return str(int(fs))
        return f"{key}_{row[key]}"
    if cfg.giss_csv_key == "gaul2024":
        c = row.get("gaul2024_gaul0_code", row[key]) if key != "gaul0_code" else row[key]
        return f"{key}_{row[key]}" if pd.isna(c) else str(int(c))
    c = row.get("gaul2015_code", row.get("dominant_gaul2015_code"))
    return f"{key}_{row[key]}" if c is None or pd.isna(c) else str(int(c))


def write_giss_csvs(run_dir: Path, units: pd.DataFrame, key: str, p_val: np.ndarray,
                    years: np.ndarray, n_published: int, cfg: Config) -> dict:
    """
    GISS-format files (as delivered to FAO): one <code>.csv per unit with header
    YEAR,JAN..DEC,D-J-F,M-A-M,J-J-A,S-O-N,metANN, values rounded to 3 decimals and
    written as Python floats (e.g. -0.62, 9999.0), missing = 9999.0, years from the
    first year of the grid to the last full published year; zipped as data.zip.
    """
    import csv
    import zipfile
    out = run_dir / "giss_csv"
    out.mkdir(parents=True, exist_ok=True)
    for f in out.glob("*.csv"):           # macOS '._*' metadata files vanish with their file
        if not f.name.startswith("._"):
            f.unlink(missing_ok=True)
    n_full = n_published // 12
    names, dup = {}, []
    for k, row in enumerate(units.to_dict("records")):
        stem = giss_csv_name(row, key, cfg)
        if stem in names:
            dup.append(stem)
            stem = f"{stem}_dup_{row[key]}"
        names[stem] = k
    placeholders = [str(c) for c in cfg.giss_csv_placeholders if str(c) not in names]
    for stem, k in list(names.items()) + [(c, None) for c in placeholders]:
        with open(out / f"{stem}.csv", "w", newline="") as f:
            wr = csv.writer(f, lineterminator="\n")
            wr.writerow(GISS_CSV_COLUMNS)
            for y in range(n_full):
                if k is None:
                    vals = [9999.0] * 17
                else:
                    v = p_val[k, y, :17]
                    vals = [9999.0 if np.isnan(x) else float(np.round(x, 3)) for x in v]
                wr.writerow([str(int(years[y]))] + vals)
    with zipfile.ZipFile(run_dir / "data.zip", "w", zipfile.ZIP_DEFLATED) as z:
        for f in sorted(out.glob("*.csv"), key=lambda q: q.name):
            if not f.name.startswith("._"):
                z.write(f, f.name)
    if dup:
        LOG.warning("GISS CSV names used by several units: %s", sorted(set(dup)))
    LOG.info("Wrote %d GISS-format CSVs (key %s, %d placeholders) and data.zip",
             len(names) + len(placeholders), cfg.giss_csv_key, len(placeholders))
    return {"n_files": len(names) + len(placeholders), "duplicates": sorted(set(dup)),
            "years": [int(years[0]), int(years[n_full - 1])] if n_full else []}


# =============================================================================
# 12. MAPS (matplotlib only; plate carree, no cartopy needed)
# =============================================================================

def _feature_path(rings):
    from matplotlib.path import Path as MplPath
    verts, codes = [], []
    for r in rings:
        verts.append(r)
        codes += [MplPath.MOVETO] + [MplPath.LINETO] * (len(r) - 2) + [MplPath.CLOSEPOLY]
    return MplPath(np.vstack(verts), codes)


def map_features(features, colors, title, path, cbar=None):
    """Draw every feature with the given face colours (list, one per feature)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PathCollection
    idx = [k for k, f in enumerate(features) if f.rings]
    fig, ax = plt.subplots(figsize=(14, 7.2))
    pc = PathCollection([_feature_path(features[k].rings) for k in idx],
                        facecolors=[colors[k] for k in idx], edgecolors="white", linewidths=0.08)
    ax.add_collection(pc)
    ax.set_xlim(-180, 180); ax.set_ylim(-90, 90); ax.set_aspect("equal")
    ax.set_xticks(range(-180, 181, 60)); ax.set_yticks(range(-90, 91, 30))
    ax.grid(color="0.85", lw=0.4); ax.set_axisbelow(True)
    ax.set_title(title, fontsize=11)
    if cbar is not None:
        sm, label = cbar
        fig.colorbar(sm, ax=ax, shrink=0.6, pad=0.01, label=label)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def make_maps(features, level_units, results, grid, cell_flag_freq, cfg, run_dir, label):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import cm, colors as mcolors

    key0 = cfg.admin0_code_field
    if not features:
        LOG.info("No polygons (boundary_source %s): boundary and value maps skipped",
                 cfg.boundary_source)
    codes = [f.attrs.get(key0) for f in features]
    uniq = sorted({c for c in codes if c is not None}, key=str)
    pal = plt.get_cmap("tab20")
    col_of = {c: pal((i * 7) % 20) for i, c in enumerate(uniq)}
    if "admin0" in level_units and features:
        # Greedy colouring so that neighbouring countries (sharing a grid cell
        # or touching cells) never get the same colour.
        w0 = level_units["admin0"][1]
        nlon = len(grid.lon)
        by_cell = w0.groupby("cell")["unit"].apply(set).to_dict()
        nbrs = {u: set() for u in uniq}
        for cell, us in by_cell.items():
            i, j = divmod(int(cell), nlon)
            near = set(us)
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    near |= by_cell.get((i + di) * nlon + (j + dj) % nlon, set())
            for u in us:
                nbrs.setdefault(u, set()).update(near - {u})
        colours = [pal(k) for k in (0, 2, 4, 6, 8, 10, 12, 16, 18, 1, 3, 5, 9, 11, 13, 17, 19, 7, 14, 15)]
        col_of = {}
        for u in sorted(nbrs, key=lambda x: -len(nbrs[x])):
            used = {col_of[v] for v in nbrs[u] if v in col_of}
            col_of[u] = next((c for c in colours if c not in used), colours[0])
    if features:
        map_features(features, [col_of.get(c, "0.8") for c in codes],
                     f"Boundaries: {Path(cfg.boundaries).name} ({len(uniq)} admin-0 units, "
                     f"{len(features)} features; colours distinguish countries)",
                     run_dir / "map_boundaries_admin0.png")

    if "admin0" in results and features:
        units, pv, years = results["admin0"]
        pi = [p for p, _ in PERIODS].index("Meteorological year")
        valid_years = [y for y in range(pv.shape[1]) if np.isfinite(pv[:, y, pi]).sum() > 0.5 * pv.shape[0]]
        if valid_years:
            yi = valid_years[-1]
            vals = dict(zip(units[key0].values, pv[:, yi, pi]))
            vmax = float(np.nanpercentile(np.abs(pv[:, yi, pi]), 98))
            vmax = vmax if np.isfinite(vmax) and vmax > 0 else 1.0
            norm = mcolors.TwoSlopeNorm(0, -vmax, vmax)
            cmap = plt.get_cmap("RdBu_r")
            fc = [cmap(norm(vals[c])) if c in vals and np.isfinite(vals[c]) else "0.85" for c in codes]
            sm = cm.ScalarMappable(norm=norm, cmap=cmap)
            map_features(features, fc, f"{label}: meteorological-year {years[yi]} temperature change "
                         f"(degC vs {cfg.baseline_start}-{cfg.baseline_end}); grey = no value",
                         run_dir / f"map_admin0_met_year_{years[yi]}.png",
                         cbar=(sm, "degC"))

    if not cfg.qc_neighbor_check:
        (run_dir / "map_qc_neighbour_flag_frequency.png").unlink(missing_ok=True)   # stale map of an earlier run
        return
    fig, ax = plt.subplots(figsize=(14, 7.2))
    m = ax.pcolormesh(grid.lon_edges, grid.lat_edges, np.ma.masked_equal(cell_flag_freq, 0),
                      cmap="magma_r", shading="flat")
    ax.set_aspect("equal"); ax.set_xlim(-180, 180); ax.set_ylim(-90, 90)
    thr_txt = neighbour_rule_text(cfg)
    ax.set_title(f"{label}: share of published months flagged by the neighbour check "
                 f"\n({thr_txt})", fontsize=10)
    fig.colorbar(m, ax=ax, shrink=0.6, label="share of months")
    fig.tight_layout(); fig.savefig(run_dir / "map_qc_neighbour_flag_frequency.png", dpi=150)
    plt.close(fig)


# =============================================================================
# 13. QC REPORT
# =============================================================================

def range_rule_text(cfg: Config) -> str:
    since = (f"; only values from {cfg.qc_range_from_year} on are flagged"
             if cfg.qc_range_from_year is not None else "")
    if cfg.qc_range_method == "regional_drift":
        size = cfg.qc_range_region_boxes * cfg.qc_range_region_deg
        return (f"compared with the mean of the surrounding land in the same month and year (a region "
                f"of about {size:g} x {size:g} degrees, the cell or country itself left out), allowing a "
                f"fixed offset, a scaling and a slow linear drift fitted over the whole record, a "
                f"departure more than {cfg.qc_range_regional_z:g} standard deviations from the other "
                f"departures (>= {cfg.qc_range_min_years} other years){since}")
    if cfg.qc_range_method == "detrended_outlier":
        return (f"after removing the slow climate signal (mean of the same calendar month over the "
                f"surrounding {cfg.qc_range_window_years} years, without the value itself), a departure "
                f"more than {cfg.qc_range_z:g} standard deviations from the cell's other departures "
                f"(>= {cfg.qc_range_min_years} other years){since}")
    m = (f"{cfg.qc_range_margin_k:g} x the standard deviation of that cell and calendar month"
         if cfg.qc_range_margin_mode == "scaled_std" else f"{cfg.qc_range_margin_c} degC")
    since = (f"; only values from {cfg.qc_range_from_year} on are flagged"
             if cfg.qc_range_from_year is not None else "")
    return (f"a value beating every other year of the same cell and calendar month by more than {m} "
            f"(records of >= {cfg.qc_range_min_years} years){since}")


def neighbour_rule_text(cfg: Config) -> str:
    where = ("the 8 adjacent cells" if cfg.qc_neighbor_distance_km <= 0
             else f"the 8 cells about {cfg.qc_neighbor_distance_km:g} km away")
    thr = {"fixed": f"{cfg.qc_neighbor_threshold_c} degC",
           "difference_std": f"{cfg.qc_neighbor_k:g} x the standard deviation of the cell's difference "
                             "from its neighbour median in that calendar month",
           "anomaly_std": f"{cfg.qc_neighbor_k:g} x the standard deviation of the cell's own anomalies "
                          "in that calendar month"}[cfg.qc_neighbor_threshold_mode]
    return f"more than {thr} from the median of {where}"


def find_records(p_val: np.ndarray, cfg: Config) -> dict:
    """
    New records in unit series (unit, year, period): a value is a record high when it is higher
    than every earlier year of the same unit and period (record low: lower), with at least
    cfg.records_min_years earlier years with a value. Ties are not records. Returns boolean
    arrays high / low and, for every value, the previous record and the number of earlier years.
    """
    valid = ~np.isnan(p_val)
    n_prev = np.cumsum(valid, axis=1) - valid
    hi_run = np.fmax.accumulate(np.where(valid, p_val, -np.inf), axis=1)
    lo_run = np.fmin.accumulate(np.where(valid, p_val, np.inf), axis=1)
    first = lambda fill: np.full(p_val[:, :1].shape, fill)
    prev_hi = np.concatenate([first(-np.inf), hi_run[:, :-1]], axis=1)
    prev_lo = np.concatenate([first(np.inf), lo_run[:, :-1]], axis=1)
    ok = valid & (n_prev >= cfg.records_min_years)
    with np.errstate(invalid="ignore"):
        high = ok & (p_val > prev_hi)
        low = ok & (p_val < prev_lo) if cfg.records_lows else np.zeros_like(ok)
    return {"high": high, "low": low, "prev_high": prev_hi, "prev_low": prev_lo, "n_prev": n_prev}


def records_tables(units: pd.DataFrame, key: str, p_val: np.ndarray, years: np.ndarray,
                   cfg: Config) -> tuple[pd.DataFrame, pd.DataFrame, int]:
    """
    (records set from the report year on, records per year over the whole record, report year).
    The report year is cfg.records_from_year, or else the last year with any value.
    """
    r = find_records(p_val, cfg)
    has = np.flatnonzero(~np.isnan(p_val).all(axis=(0, 2)))
    y_rep = int(cfg.records_from_year) if cfg.records_from_year is not None else int(years[has[-1]])
    names = [n for n, _ in PERIODS]
    types = [t for _, t in PERIODS]
    level_name = cfg.admin0_name_field if key == cfg.admin0_code_field else cfg.admin1_name_field
    if "faostat_code" not in units:                     # same columns as the long table
        units = units.assign(faostat_code=pd.array([pd.NA] * len(units), dtype="Int64"))
    cols = [c for c in dict.fromkeys([key, level_name, cfg.iso3_field, "faostat_code"]) if c and c in units]
    rows = []
    for kind in ("high", "low"):
        ui, yi, pi = np.nonzero(r[kind] & (years >= y_rep)[None, :, None])
        for u, y, k in zip(ui, yi, pi):
            earlier = p_val[u, :y, k]
            j = int(np.nanargmax(earlier) if kind == "high" else np.nanargmin(earlier))
            rec = {c: units[c].iloc[u] for c in cols}
            rec.update(year=int(years[y]), period=names[k], period_type=types[k], record=kind,
                       value=round(float(p_val[u, y, k]), 3), previous_record=round(float(earlier[j]), 3),
                       previous_record_year=int(years[j]),
                       margin_c=round(float(abs(p_val[u, y, k] - earlier[j])), 3),
                       n_earlier_years=int(r["n_prev"][u, y, k]))
            rows.append(rec)
    out_cols = cols + ["year", "period", "period_type", "record", "value", "previous_record",
                       "previous_record_year", "margin_c", "n_earlier_years"]
    rec_df = pd.DataFrame(rows, columns=out_cols)
    if len(rec_df):
        order = {n: i for i, n in enumerate(names)}
        rec_df = rec_df.assign(_o=rec_df.period.map(order)).sort_values(
            ["year", "record", "_o", key]).drop(columns="_o").reset_index(drop=True)
        if "faostat_code" in rec_df:
            rec_df["faostat_code"] = rec_df["faostat_code"].astype("Int64")
    mi = [i for i, t in enumerate(types) if t == "month"]
    ai = names.index("Meteorological year")
    by = pd.DataFrame({
        "year": years,
        "n_units_with_annual_value": (~np.isnan(p_val[:, :, ai])).sum(axis=0),
        "annual_record_highs": r["high"][:, :, ai].sum(axis=0),
        "annual_record_lows": r["low"][:, :, ai].sum(axis=0),
        "monthly_record_highs": r["high"][:, :, mi].sum(axis=(0, 2)),
        "monthly_record_lows": r["low"][:, :, mi].sum(axis=(0, 2)),
        "units_with_a_monthly_record_high": r["high"][:, :, mi].any(axis=2).sum(axis=0),
    })
    by = by[(~np.isnan(p_val)).any(axis=(0, 2))].reset_index(drop=True)
    return rec_df, by, y_rep


def map_records(features, rec: pd.DataFrame, units: pd.DataFrame, key0: str, year: int,
                path: Path) -> None:
    """Countries coloured by how many months of `year` set a record high (0 = near-white);
    hatching = record-high meteorological year; dark grey = no value that year."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import cm, colors as mcolors
    from matplotlib.collections import PathCollection
    from matplotlib.patches import Patch
    NO_DATA, ZERO = "#8f8f8f", "#fdfcf7"
    r = rec[(rec.year == year) & (rec.record == "high")]
    months = r[r.period_type == "month"].groupby(key0).size()
    annual = set(r[r.period == "Meteorological year"][key0])
    have = set(units[key0])
    base = plt.get_cmap("YlOrRd")
    cmap = mcolors.ListedColormap([ZERO] + [base(0.15 + 0.85 * i / 11) for i in range(12)])
    norm = mcolors.BoundaryNorm(np.arange(-0.5, 13.5, 1), 13)
    idx = [k for k, f in enumerate(features) if f.rings]
    fc = []
    for k in idx:
        c = features[k].attrs.get(key0)
        fc.append(NO_DATA if c not in have else cmap(norm(int(months.get(c, 0)))))
    fig, ax = plt.subplots(figsize=(14, 7.2))
    ax.set_facecolor("#eaf1f6")                                    # sea, so near-white land stands out
    ax.add_collection(PathCollection([_feature_path(features[k].rings) for k in idx],
                                     facecolors=fc, edgecolors="#dadada", linewidths=0.04))
    hat = [k for k in idx if features[k].attrs.get(key0) in annual]
    if hat:
        with plt.rc_context({"hatch.linewidth": 0.7, "hatch.color": "#1a1a1a"}):
            ax.add_collection(PathCollection([_feature_path(features[k].rings) for k in hat],
                                             facecolors="none", edgecolors="#1a1a1a", linewidths=0,
                                             hatch="////"))
    ax.set_xlim(-180, 180); ax.set_ylim(-90, 90); ax.set_aspect("equal")
    ax.set_xticks(range(-180, 181, 60)); ax.set_yticks(range(-90, 91, 30))
    ax.grid(color="white", lw=0.4); ax.set_axisbelow(True)
    ax.set_title(f"New country records in {year}: colour = number of months with a record-high "
                 f"temperature ({len(months)} countries with at least one)", fontsize=11)
    with plt.rc_context({"hatch.linewidth": 0.7, "hatch.color": "#1a1a1a"}):
        handles = [Patch(facecolor=ZERO, edgecolor="#1a1a1a", hatch="////", linewidth=0.5,
                         label=f"record-high year, Dec-Nov ({len(annual)} countries)"),
                   Patch(facecolor=ZERO, edgecolor="#b9b9b9", label="no record month"),
                   Patch(facecolor=NO_DATA, edgecolor="#b9b9b9", label="no value for this year")]
        ax.legend(handles=handles, loc="lower left", fontsize=9, framealpha=0.95)
    sm = cm.ScalarMappable(norm=norm, cmap=cmap)
    fig.colorbar(sm, ax=ax, shrink=0.6, pad=0.01, ticks=range(0, 13, 2), label="months with a record high")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def write_qc_report(run_dir, cfg, prov, s_struct, s_missing, bnd, n_range, n_nb,
                    unit_qc: dict, label, revisions: dict | None = None,
                    records: dict | None = None):
    """Human-readable QC summary (Markdown) plus a machine-readable JSON."""
    summary = {"structure": s_struct, "missing_grid": s_missing, "boundaries": bnd,
               "n_cell_range_flags": n_range, "n_cell_neighbour_flags": n_nb,
               "revisions": revisions, "records": records,
               "units": {lvl: {k: v for k, v in d.items() if not isinstance(v, pd.DataFrame)}
                         for lvl, d in unit_qc.items()}}
    (run_dir / "qc_summary.json").write_text(json.dumps(summary, indent=2, default=str))

    L = [f"# QC report: {label}", "",
         f"Run: {prov['run_utc']}  |  script version {__version__}", "",
         "## 1. Input", "",
         f"- Temperature data: {prov['gistemp'].get('description', '')}",
         f"- File: `{Path(prov['gistemp']['path']).name}`, SHA-256 `{prov['gistemp']['sha256'][:16]}...`",
         f"- Boundaries ({cfg.boundary_source}): `{Path(prov['boundaries']['path']).name}`, "
         f"SHA-256 `{prov['boundaries']['sha256'][:16]}...`",
         f"- Border rule: {cfg.border_rule}; latitude weights: {cfg.lat_weights}",
         "- FAOSTAT codes: " + (f"`{Path(cfg.crosswalk_csv).name}`" if cfg.crosswalk_csv else "none")
         + (f" + overrides `{Path(prov['faostat_overrides']['path']).name}` "
            f"({prov['faostat_overrides'].get('applied', 0)} applied"
            + (f"; codes used twice: {prov['faostat_overrides']['duplicate_faostat_codes']}"
               if prov['faostat_overrides'].get('duplicate_faostat_codes') else "") + ")"
            if prov.get("faostat_overrides") else ""),
         ""]
    if prov["gistemp"].get("stale_cache"):
        L += ["**WARNING: download failed; a stale cached GISTEMP file was used.**", ""]
    L += ["## 2. Grid structure", ""]
    L += [f"- {k}: {v}" for k, v in s_struct.items()]
    L += ["", "## 3. Missing data", "",
          f"- Share of target cells (cells inside any unit) with data in the latest month: "
          f"{s_missing['latest_share_valid_target']:.3f} (median of previous 12 months: "
          f"{s_missing['prior12_median_share_valid_target']:.3f})",
          f"- Latest month incomplete (drop > {cfg.qc_latest_drop_tol}): "
          f"**{s_missing['latest_month_incomplete']}**",
          "- Full monthly series: `qc_missing_by_month.csv`", ""]
    for lvl, d in unit_qc.items():
        L += [f"### {lvl}", "",
              f"- Units: {d['n_units']}; units with no value at all: {d['n_units_no_data']}",
              f"- Units represented by a single sub-grid cell (SUBGRID_UNIT): {d['n_subgrid_units']}",
              f"- Missing monthly values since {d['from_year']} (all units): {d['n_missing_months']} "
              f"of {d['n_possible_months']}",
              f"- Details per unit: `qc_units_{lvl}.csv`", ""]
    L += ["## 4. Unusual values (range check)", "",
          f"Rule: {range_rule_text(cfg)}. Cell level: **{n_range}** flagged cell-months "
          "(`qc_cell_range_flags.csv`; country level: `OUTSIDE_HIST_RANGE` in the long table). "
          + ("The warming signal and the year-to-year swings shared by a whole region cancel out, so "
             "flags point to values that disagree with their surroundings. "
             if cfg.qc_range_method == "regional_drift" else
             "The warming signal is removed first, so flags point to values that are unusual for "
             "their time, not to warming itself. " if cfg.qc_range_method == "detrended_outlier" else
             "Under ongoing warming recent record highs are expected. ")
          + "Flags are for review; values are not changed.", "",
          "## 5. Disagreement with neighbouring cells", "",
          (f"Rule: {neighbour_rule_text(cfg)}, at least {cfg.qc_neighbor_min_valid} valid neighbours. "
           f"**{n_nb}** flagged cell-months (`qc_cell_neighbour_flags.csv`, map "
           "`map_qc_neighbour_flag_frequency.png`)." if cfg.qc_neighbor_check else
           "Not run (`qc_neighbor_check` is false, the default). Set it to true to run it."), "",
          f"Unit values get FLAGGED_CELLS when cells flagged by the cell checks (range"
          f"{', neighbour' if cfg.qc_neighbor_check else ''} or implausible magnitude) make up >= "
          f"{cfg.qc_flagged_cell_share:.0%} of the unit's valid area.", "",
          "## 6. Boundary layer", ""]
    L += [f"- {k}: {v}" for k, v in bnd.items() if k not in ("prj",)]
    L += ["", "## 7. Flag counts in the output tables", ""]
    for lvl, d in unit_qc.items():
        L += [f"- {lvl}: " + ", ".join(f"{k} = {v}" for k, v in d["flag_counts"].items())]
    L += ["", "## 8. Revisions against the previous delivery", ""]
    if revisions:
        r = revisions
        L += [f"- Previous delivery: `{r['previous']}`; threshold {r['threshold_c']} degC",
              f"- Values compared: {r['n_values_compared']:,}; revised by more than the threshold: "
              f"**{r['n_values_revised_gt_threshold']:,}** in {r['n_files_with_revisions_gt_threshold']} files",
              f"- Values that appeared / disappeared: {r['n_values_appeared']} / {r['n_values_disappeared']}",
              f"- Files only in this run / only in the previous delivery: "
              f"{len(r['files_only_in_current'])} / {len(r['files_only_in_previous'])}",
              f"- Largest revision: {r.get('largest')}",
              "- Details: `qc_revisions.csv` (each flagged value), `qc_revisions_by_unit.csv`"]
    else:
        L += ["Not run (set revision_previous to a previous delivery)."]
    L += ["", "## 9. New records", ""]
    if records:
        for lvl, d in records.items():
            L += [f"Records set in {d['year']} ({lvl}; a record needs >= {cfg.records_min_years} earlier "
                  f"years; ties are not records):", "",
                  f"- Monthly record highs: **{d['monthly_highs']}** in {d['units_monthly_high']} units; "
                  f"monthly record lows: {d['monthly_lows']}",
                  f"- Record-high meteorological year (Dec-Nov): **{d['annual_highs']}** units"
                  + (f" ({', '.join(d['annual_high_names'][:15])}"
                     + (", ..." if len(d['annual_high_names']) > 15 else "") + ")" if d['annual_high_names'] else ""),
                  f"- Record-low meteorological year: {d['annual_lows']} units",
                  f"- Details: `records_{lvl}.csv`; records per year since the start: "
                  f"`records_by_year_{lvl}.csv`" + ("; map `map_records_%d.png`" % d["year"]
                                                    if d.get("map") else ""), ""]
    else:
        L += ["Not written (records_report is false)."]
    L += ["", "## 10. Parameters", "", "```json", json.dumps(asdict(cfg), indent=2), "```", ""]
    (run_dir / "qc_report.md").write_text("\n".join(L), encoding="utf-8")


# =============================================================================
# 14. MAIN WORKFLOW
# =============================================================================

def open_gistemp(cfg: Config, ds: dict):
    """Download (netCDF) or open (local netCDF / GISS binary) the temperature grid."""
    if cfg.gistemp_format == "giss_binary":
        src = Path(cfg.gistemp_file)
        g_info = {"url": None, "path": str(src), "downloaded": False, "sha256": sha256sum(src),
                  "description": "GISS 0.5-degree GISTEMP binary (mkTsMap output, 250 km "
                                 "smoothing, land only) [local file supplied by user]"}
        return GissBinaryGrid(src, cfg.giss_first_year, cfg.giss_missing_value), g_info
    if cfg.gistemp_file:
        src = Path(cfg.gistemp_file)
        g_info = {"url": None, "path": str(src), "downloaded": False}
    else:
        url = cfg.gistemp_url or ds["url"]
        src = Path(cfg.data_dir) / Path(url).name
        g_info = download(url, src, cfg.max_cache_age_days)
    g_info["sha256"] = sha256sum(src)
    g_info["description"] = (ds.get("description", "user-supplied file") +
                             (" [local file supplied by user]" if cfg.gistemp_file else ""))
    nc_path = gunzip_if_needed(src)
    return read_gistemp(nc_path, cfg.gistemp_variable or ds.get("variable", "tempanomaly")), g_info


def run(cfg: Config) -> Path:
    t_start = time.time()
    ds = DATASETS.get(cfg.dataset, {})
    apply_source_defaults(cfg)
    validate_config(cfg)
    b_stem = Path(cfg.giss_mask_file).stem if cfg.boundary_source == "giss_mask" else Path(cfg.boundaries).stem
    label = cfg.run_label or f"{cfg.dataset}__{b_stem}"
    run_dir = Path(cfg.out_dir) / label
    setup_logging(run_dir)
    LOG.info("gistemp_to_gaul %s | run %s", __version__, label)

    # --- Step 1-2: obtain and open GISTEMP -----------------------------------------
    grid, g_info = open_gistemp(cfg, ds)
    LOG.info("Grid %s x %s, %d-%02d to %d-%02d (published), reader %s", len(grid.lat), len(grid.lon),
             grid.years[0], grid.months[0], grid.years[grid.n_published - 1],
             grid.months[grid.n_published - 1], grid.attrs.get("reader"))
    if cfg.rebaseline:
        LOG.info("Re-baselining is applied to unit series, not to the grid")

    # --- Step 3: boundaries and weights -------------------------------------------
    if cfg.boundary_source == "giss_mask":
        LOG.info("Units from the GISS mask %s", cfg.giss_mask_file)
        features, b_path = [], Path(cfg.giss_mask_file)
        b_sha = sha256sum(b_path)
        level_units, bnd = build_units_from_mask(grid, cfg)
        read_stats = {"path": str(b_path)}
        overlaps = pd.DataFrame(columns=["lat", "lon", "sum_of_fractions"])
    else:
        b_path = Path(cfg.boundaries)
        features, read_stats = read_boundaries(cfg.boundaries, cfg.boundary_encoding)
        b_sha = sha256sum(b_path)
        LOG.info("Read %d boundary features", len(features))
        fw = get_feature_weights(features, grid, cfg, b_sha)
        bnd, overlaps = qc_boundaries(features, fw, grid, cfg, read_stats)
        level_units = build_units(features, fw, grid, cfg)
    LOG.info("Border rule %s, latitude weights %s", cfg.border_rule, cfg.lat_weights)
    overrides_info = None
    if "admin0" in level_units:
        u0, w0 = level_units["admin0"]
        u0, overrides_info = apply_faostat_overrides(attach_crosswalk(u0, cfg.admin0_code_field, cfg),
                                                     cfg.admin0_code_field, cfg)
        level_units["admin0"] = (u0, w0)

    # --- Step 4: cell-level QC (needed before aggregation for FLAGGED_CELLS) -------
    # One streaming pass over the grid keeps only the target cells in memory.
    n_cells = len(grid.lat) * len(grid.lon)
    unit_cells = np.unique(np.concatenate([w["cell"].values for _, w in level_units.values()]))
    scope = cfg.qc_cell_scope
    if scope == "auto":
        scope = "all" if cfg.gistemp_format == "netcdf" else "target"
    target = np.arange(n_cells) if scope == "all" else unit_cells
    in_units = np.isin(target, unit_cells)
    LOG.info("QC: structure, missing data, range%s on %d cells (%s)...",
             ", neighbours" if cfg.qc_neighbor_check else "", len(target), scope)
    scan = scan_grid(grid, target, cfg, in_units)
    X, nb_flags, nb_df, miss_df = scan["X"], scan["nb_flags"], scan["nb_df"], scan["missing"]
    s_struct = scan["structure"]
    s_missing = missing_summary(miss_df, cfg)
    range_df, range_flags = qc_range_target(X, grid, target, cfg)
    cell_flags = range_flags | nb_flags
    cell_flags |= np.abs(np.nan_to_num(X)) > cfg.qc_abs_plausible_c
    if cfg.qc_neighbor_check:
        LOG.info("  %d range flags, %d neighbour flags", len(range_df), len(nb_df))
    else:
        LOG.info("  %d range flags (neighbour check off)", len(range_df))

    # --- Step 5: aggregate, derive periods, unit-level QC, write outputs -----------
    n_years = len(grid.years) // 12
    years = grid.years[::12]
    results, unit_qc = {}, {}
    revision_summary = None
    records_summary, records_frames = {}, {}
    for level, (units, w) in level_units.items():
        key = cfg.admin0_code_field if level == "admin0" else cfg.admin1_code_field
        LOG.info("Aggregating %s (%d units)...", level, len(units))
        uidx = pd.Series(np.arange(len(units)), index=units[key].values)
        pu = uidx.reindex(w["unit"].values).values
        keep = ~pd.isna(pu)
        pu = pu[keep].astype(np.int64)
        pt = np.searchsorted(target, w["cell"].values[keep])
        agg = aggregate_pairs(X, cell_flags, pu, pt, w["w"].values[keep].astype(float),
                              len(units), cfg)
        val = agg["value"]
        if cfg.rebaseline:
            mv = val.reshape(len(units), n_years, 12)
            bmean, _ = baseline_stats(mv, years, cfg)
            val = (mv - bmean[:, None, :]).reshape(len(units), -1)
        flagged_month = np.where(np.isnan(val), np.nan,
                                 (agg["flag_share"] >= cfg.qc_flagged_cell_share).astype(float))
        mcov = np.where(np.isnan(val), np.nan, agg["coverage"])
        if cfg.period_rules == "giss":
            p_val = period_values_giss(val, cfg)
            p_cov = period_aux_giss(mcov, "mean")
            p_flag = period_aux_giss(flagged_month, "any") > 0
        else:
            p_val = period_values(val, cfg)
            p_cov = period_values(mcov, cfg, reducer="min")
            p_flag = np.nan_to_num(period_values(flagged_month, cfg, reducer="mean")) > 0
        p_val = mask_unpublished(p_val, grid.n_published)
        p_ref = None
        if cfg.qc_range_method == "regional_drift":
            ref = unit_regional_reference(X, grid, target, pu, pt, len(units), cfg)
            p_ref = mask_unpublished(period_values_giss(ref, cfg) if cfg.period_rules == "giss"
                                     else period_values(ref, cfg), grid.n_published)
        p_range = qc_unit_range(p_val, cfg, years, p_ref)
        sub = (units["weight_method"] == "subgrid_fallback").values
        b_mean, b_std = baseline_stats(p_val, years, cfg)

        long = build_long_table(units, key, p_val, p_cov, p_flag, p_range, sub, years, cfg)
        long.to_csv(run_dir / f"temperature_change_{level}_long.csv", index=False)
        pi = [p for p, _ in PERIODS].index("Meteorological year")
        ys = years >= (cfg.output_start_year or years[0])
        wide = pd.DataFrame(p_val[:, ys, pi].round(3), columns=years[ys])
        wide.insert(0, key, units[key].values)
        name_col = cfg.admin0_name_field if level == "admin0" else cfg.admin1_name_field
        if name_col in units:
            wide.insert(1, name_col, units[name_col].values)
        wide.to_csv(run_dir / f"temperature_change_{level}_meteorological_year_wide.csv", index=False)
        std_df = pd.DataFrame({key: np.repeat(units[key].values, len(PERIODS)),
                               "period": [p for p, _ in PERIODS] * len(units),
                               "baseline": f"{cfg.baseline_start}-{cfg.baseline_end}",
                               "baseline_mean_c": b_mean.ravel().round(3),
                               "baseline_std_c": b_std.ravel().round(3)})
        std_df.to_csv(run_dir / f"baseline_statistics_{level}.csv", index=False)
        units.to_csv(run_dir / f"units_{level}.csv", index=False)
        w.to_csv(run_dir / f"weights_{level}.csv.gz", index=False)
        if cfg.write_giss_csv and level == "admin0":
            write_giss_csvs(run_dir, units, key, p_val, years, grid.n_published, cfg)
            if cfg.revision_previous:
                LOG.info("Revision check against %s", cfg.revision_previous)
                rev = revision_check(run_dir / "giss_csv", cfg.revision_previous,
                                     cfg.qc_revision_threshold_c)
                rev["values"].to_csv(run_dir / "qc_revisions.csv", index=False)
                rev["by_unit"].to_csv(run_dir / "qc_revisions_by_unit.csv", index=False)
                revision_summary = rev["summary"]

        # Unit-level missing-data summary.
        y0 = cfg.output_start_year or int(years[0])
        tmask = (grid.years >= y0) & (np.arange(len(grid.years)) < grid.n_published)
        vv = val[:, tmask]
        first = [int(grid.years[np.flatnonzero(~np.isnan(r))[0]]) if np.isfinite(r).any() else None
                 for r in val]
        uq = units[[key]].copy()
        if name_col in units:
            uq[name_col] = units[name_col].values
        uq["n_cells"] = units["n_cells"].values
        uq["weight_method"] = units["weight_method"].values
        uq["first_year_with_value"] = first
        uq[f"n_missing_months_since_{y0}"] = np.isnan(vv).sum(axis=1)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            uq["mean_coverage"] = np.nanmean(np.where(agg["coverage"][:, tmask] > 0,
                                                      agg["coverage"][:, tmask], np.nan), axis=1).round(3)
        uq["n_months_flagged_cells"] = (agg["flag_share"][:, tmask] >= cfg.qc_flagged_cell_share).sum(axis=1)
        uq["baseline_mean_offset_met_year_c"] = b_mean[:, pi].round(3)
        uq.to_csv(run_dir / f"qc_units_{level}.csv", index=False)
        flag_counts = {lab: int(long["qc_flags"].str.contains(lab).sum())
                       for lab in ("LOW_COVERAGE", "OUTSIDE_HIST_RANGE", "FLAGGED_CELLS", "SUBGRID_UNIT")}
        unit_qc[level] = {"n_units": len(units),
                          "n_units_no_data": int((~np.isfinite(val)).all(axis=1).sum()),
                          "n_subgrid_units": int(sub.sum()), "from_year": y0,
                          "n_missing_months": int(np.isnan(vv).sum()),
                          "n_possible_months": int(vv.size), "flag_counts": flag_counts}
        results[level] = (units, p_val, years)
        if cfg.records_report:
            rec_df, rec_by, y_rep = records_tables(units, key, p_val, years, cfg)
            rec_df.to_csv(run_dir / f"records_{level}.csv", index=False)
            rec_by.to_csv(run_dir / f"records_by_year_{level}.csv", index=False)
            rr = rec_df[rec_df.year == y_rep]
            name_col = cfg.admin0_name_field if level == "admin0" else cfg.admin1_name_field
            ann = rr[(rr.record == "high") & (rr.period == "Meteorological year")]
            records_summary[level] = {
                "year": y_rep,
                "monthly_highs": int(((rr.record == "high") & (rr.period_type == "month")).sum()),
                "monthly_lows": int(((rr.record == "low") & (rr.period_type == "month")).sum()),
                "units_monthly_high": int(rr[(rr.record == "high") & (rr.period_type == "month")][key].nunique()),
                "annual_highs": int(len(ann)),
                "annual_lows": int(((rr.record == "low") & (rr.period == "Meteorological year")).sum()),
                "annual_high_names": [str(x) for x in (ann[name_col] if name_col in ann else ann[key])]}
            records_frames[level] = (rec_df, y_rep)
            LOG.info("  records %s: %d new records from %d (%d monthly record highs, %d record-high years)",
                     level, len(rec_df), y_rep, records_summary[level]["monthly_highs"],
                     records_summary[level]["annual_highs"])

    miss_df.to_csv(run_dir / "qc_missing_by_month.csv", index=False)
    range_df.to_csv(run_dir / "qc_cell_range_flags.csv", index=False)
    nb_df.to_csv(run_dir / "qc_cell_neighbour_flags.csv", index=False)
    overlaps.to_csv(run_dir / "qc_boundary_overlaps.csv", index=False)

    # --- Step 6: provenance, maps, report ------------------------------------------
    prov = {"script": Path(__file__).name, "script_version": __version__,
            "script_sha256": sha256sum(Path(__file__)), "run_utc": utc_now(),
            "elapsed_s": None, "config": asdict(cfg), "gistemp": g_info,
            "gistemp_attrs": grid.attrs,
            "faostat_overrides": overrides_info,
            "boundaries": {"path": str(b_path), "source": cfg.boundary_source, "sha256": b_sha,
                           "prj": read_stats.get("prj")},
            "libraries": library_versions()}
    if cfg.make_maps:
        LOG.info("Drawing maps...")
        freq = np.zeros(n_cells)
        freq[target] = nb_flags[:grid.n_published].mean(axis=0)
        freq = freq.reshape(len(grid.lat), len(grid.lon))
        make_maps(features, level_units, results, grid, freq, cfg, run_dir, label)
        if "admin0" in records_frames and features:
            rec_df, y_rep = records_frames["admin0"]
            map_records(features, rec_df, results["admin0"][0], cfg.admin0_code_field, y_rep,
                        run_dir / f"map_records_{y_rep}.png")
            records_summary["admin0"]["map"] = True
    write_qc_report(run_dir, cfg, prov, s_struct, s_missing, bnd,
                    len(range_df), len(nb_df), unit_qc, label, revision_summary,
                    records_summary or None)
    prov["elapsed_s"] = round(time.time() - t_start, 1)
    (run_dir / "provenance.json").write_text(json.dumps(prov, indent=2, default=str))
    LOG.info("Done in %.1f s. Outputs in %s", prov["elapsed_s"], run_dir)
    return run_dir


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", help="JSON file with parameters (see Config)")
    ap.add_argument("--boundaries", help="boundary file (.shp, or .gpkg with geopandas)")
    ap.add_argument("--dataset", choices=list(DATASETS))
    ap.add_argument("--gistemp-file", dest="gistemp_file", help="local GISTEMP .nc or .nc.gz")
    ap.add_argument("--data-dir", dest="data_dir")
    ap.add_argument("--out-dir", dest="out_dir")
    ap.add_argument("--levels", nargs="+", choices=["admin0", "admin1"])
    ap.add_argument("--no-maps", dest="make_maps", action="store_const", const=False)
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                    help="set any Config parameter; VALUE is parsed as JSON when possible")
    ap.add_argument("--write-default-config", metavar="PATH",
                    help="write all default parameters to a JSON file and exit")
    return ap.parse_args(argv)


def main(argv=None):
    a = parse_args(argv)
    if a.write_default_config:
        Path(a.write_default_config).write_text(json.dumps(asdict(Config()), indent=2))
        print(f"Wrote {a.write_default_config}")
        return
    over = {k: getattr(a, k) for k in ("boundaries", "dataset", "gistemp_file", "data_dir",
                                       "out_dir", "levels", "make_maps")}
    for item in a.set:
        name, _, raw = item.partition("=")
        try:
            over[name] = json.loads(raw)
        except json.JSONDecodeError:
            over[name] = raw
    run(load_config(a.config, over))


if __name__ == "__main__":
    main()
