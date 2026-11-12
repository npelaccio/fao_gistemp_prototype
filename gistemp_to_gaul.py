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

__version__ = "0.1.0"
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
    dataset: str = "gistemp250"          # key in DATASETS
    gistemp_url: str | None = None       # overrides the URL of `dataset`
    gistemp_file: str | None = None      # local .nc / .nc.gz; skips download
    gistemp_variable: str | None = None  # overrides the variable name
    max_cache_age_days: float = 7.0      # re-download if cached file is older

    # --- Boundary input -------------------------------------------------------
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
    crosswalk_csv: str | None = None     # optional table of extra codes
    crosswalk_key: str = "gaul0_code"    # join column in crosswalk_csv

    # --- Folders ----------------------------------------------------------------
    data_dir: str = "data"
    out_dir: str = "outputs"
    run_label: str | None = None         # default: "<dataset>__<boundary stem>"

    # --- Area weights -----------------------------------------------------------
    subsample: int = 10                  # sub-points per cell side (10 -> 0.2 deg)

    # --- Statistics -------------------------------------------------------------
    baseline_start: int = 1951
    baseline_end: int = 1980
    baseline_min_years: int = 20         # min. valid years for baseline stats
    rebaseline: bool = False             # re-centre each unit on its own baseline
    std_ddof: int = 1                    # 1 = sample standard deviation
    output_start_year: int | None = 1951
    min_valid_coverage: float = 0.5      # min. share of unit area with data
    annual_min_months: int = 12          # months needed for a (met.) year value

    # --- Quality control thresholds ---------------------------------------------
    qc_abs_plausible_c: float = 20.0     # |anomaly| above this is implausible
    qc_range_margin_c: float = 0.5       # margin beyond historical range
    qc_range_min_years: int = 30         # min. record length for range check
    qc_neighbor_threshold_c: float = 2.0 # max. difference to neighbour median
    qc_neighbor_min_valid: int = 3       # min. valid neighbours (of 8)
    qc_low_coverage_warn: float = 0.8    # warn below this data coverage
    qc_flagged_cell_share: float = 0.1   # unit flagged if flagged cells >= share
    qc_latest_drop_tol: float = 0.05     # latest-month completeness drop
    qc_overlap_tol: float = 0.02         # tolerated sum of fractions above 1

    # --- Outputs ---------------------------------------------------------------
    make_maps: bool = True


def load_config(path: str | None, overrides: dict) -> Config:
    """Build a Config from defaults, an optional JSON file and CLI overrides."""
    values = {}
    if path:
        with open(path, encoding="utf-8") as f:
            values.update(json.load(f))
    values.update({k: v for k, v in overrides.items() if v is not None})
    known = {f.name for f in fields(Config)}
    unknown = set(values) - known
    if unknown:
        raise ValueError(f"Unknown configuration keys: {sorted(unknown)}")
    cfg = Config(**values)
    validate_config(cfg)
    return cfg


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
    if not 0 < cfg.min_valid_coverage <= 1:
        raise ValueError("min_valid_coverage must be in (0, 1]")
    if not 1 <= cfg.annual_min_months <= 12:
        raise ValueError("annual_min_months must be between 1 and 12")
    if cfg.subsample < 2:
        raise ValueError("subsample must be >= 2")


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


def feature_vertex_cells(rings, lat_edges, lon_edges):
    """(lat_index, lon_index) of every grid cell that contains a vertex of the feature."""
    if not rings:
        return np.array([], int), np.array([], int)
    v = np.vstack(rings)
    nlat, nlon = len(lat_edges) - 1, len(lon_edges) - 1
    i = np.clip(np.searchsorted(lat_edges, v[:, 1], "right") - 1, 0, nlat - 1)
    j = np.clip(np.searchsorted(lon_edges, v[:, 0], "right") - 1, 0, nlon - 1)
    flat = np.unique(i * nlon + j)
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


def compute_feature_weights(features, grid: Grid, n_sub: int) -> pd.DataFrame:
    """Area-fraction table for all features: feature, lat_idx, lon_idx, frac, method."""
    rows, t0 = [], time.time()
    le, oe = grid.lat_edges, grid.lon_edges
    for k, feat in enumerate(features):
        ii, jj, ff, method = feature_cell_fractions(feat.rings, le, oe, n_sub)
        if method == "empty":
            rows.append(pd.DataFrame({"feature": [k], "lat_idx": [-1], "lon_idx": [-1],
                                      "frac": [0.0], "method": [method]}))
            continue
        rows.append(pd.DataFrame({"feature": k, "lat_idx": ii, "lon_idx": jj,
                                  "frac": ff, "method": method}))
        if (k + 1) % 500 == 0:
            LOG.info("  weights: %d / %d features (%.0f s)", k + 1, len(features), time.time() - t0)
    return pd.concat(rows, ignore_index=True)


def get_feature_weights(features, grid, cfg: Config, boundary_sha: str) -> pd.DataFrame:
    """Load cached weights if the boundary file, grid and settings are unchanged."""
    key = hashlib.sha256(json.dumps([boundary_sha, grid.lat.tolist(), grid.lon.tolist(),
                                     cfg.subsample, __version__]).encode()).hexdigest()[:16]
    cache = Path(cfg.data_dir) / "weights_cache" / f"weights_{key}.csv.gz"
    if cache.exists():
        LOG.info("Using cached area weights %s", cache.name)
        return pd.read_csv(cache)
    LOG.info("Computing area weights for %d features (sub-sampling %dx%d)...",
             len(features), cfg.subsample, cfg.subsample)
    w = compute_feature_weights(features, grid, cfg.subsample)
    cache.parent.mkdir(parents=True, exist_ok=True)
    w.to_csv(cache, index=False)
    return w


# =============================================================================
# 7. UNITS (admin-0 / admin-1) AND THEIR WEIGHTS
# =============================================================================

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
    fw = fw[fw["lat_idx"] >= 0].copy()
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
        w = (m.groupby([key, "cell"], as_index=False)["frac"].sum()
             .rename(columns={key: "unit"}))
        w["w"] = w["frac"] * area[w["cell"].values]
        meth = m.groupby(key)["method"].agg(lambda s: "subgrid_fallback"
                                            if (s == "subgrid_fallback").all() else "area_fraction")
        units = attrs.groupby(key, as_index=False)[cols[1:]].first() if len(cols) > 1 \
            else attrs[[key]].drop_duplicates()
        units["n_features"] = attrs.groupby(key).size().reindex(units[key]).values
        units["n_cells"] = w.groupby("unit").size().reindex(units[key]).fillna(0).astype(int).values
        units["area_km2_on_grid"] = w.groupby("unit")["w"].sum().reindex(units[key]).fillna(0).round(1).values
        units["weight_method"] = meth.reindex(units[key]).fillna("empty").values
        if level == "admin0" and cfg.crosswalk_csv:
            cw = pd.read_csv(cfg.crosswalk_csv)
            units = units.merge(cw, left_on=key, right_on=cfg.crosswalk_key, how="left",
                                suffixes=("", "_crosswalk"))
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


def qc_unit_range(p: np.ndarray, cfg: Config) -> np.ndarray:
    """Leave-one-out historical range check on unit series, (unit, year, period)."""
    n_y = p.shape[1]
    n = (~np.isnan(p)).sum(axis=1)
    s = np.sort(p, axis=1)
    take = lambda k: np.take_along_axis(s, np.clip(k, 0, n_y - 1)[:, None, :], axis=1)[:, 0, :]
    mx1, mx2, mn1, mn2 = take(n - 1), take(n - 2), s[:, 0, :], s[:, 1, :]
    ok = (n >= cfg.qc_range_min_years + 1)[:, None, :]
    with np.errstate(invalid="ignore"):
        hi = ok & (p == mx1[:, None, :]) & ((mx1 - mx2) > cfg.qc_range_margin_c)[:, None, :]
        lo = ok & (p == mn1[:, None, :]) & ((mn2 - mn1) > cfg.qc_range_margin_c)[:, None, :]
    return hi | lo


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
    df = pd.DataFrame({
        key: units[key].values[ui], "year": years[yi],
        "period": [PERIODS[i][0] for i in pi], "period_type": [PERIODS[i][1] for i in pi],
        "element": "temperature_change", "unit": "degC",
        "value": p_val[ui, yi, pi].round(3), "coverage": p_cov[ui, yi, pi].round(3),
        "qc_flags": flags,
    })
    lookup = units.drop(columns=["n_features", "n_cells", "area_km2_on_grid", "weight_method"],
                        errors="ignore")
    return lookup.merge(df, on=key, how="right")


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
    codes = [f.attrs.get(key0) for f in features]
    uniq = sorted({c for c in codes if c is not None}, key=str)
    pal = plt.get_cmap("tab20")
    col_of = {c: pal((i * 7) % 20) for i, c in enumerate(uniq)}
    if "admin0" in level_units:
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
    map_features(features, [col_of.get(c, "0.8") for c in codes],
                 f"Boundaries: {Path(cfg.boundaries).name} ({len(uniq)} admin-0 units, "
                 f"{len(features)} features; colours distinguish countries)",
                 run_dir / "map_boundaries_admin0.png")

    if "admin0" in results:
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

    fig, ax = plt.subplots(figsize=(14, 7.2))
    m = ax.pcolormesh(grid.lon_edges, grid.lat_edges, np.ma.masked_equal(cell_flag_freq, 0),
                      cmap="magma_r", shading="flat")
    ax.set_aspect("equal"); ax.set_xlim(-180, 180); ax.set_ylim(-90, 90)
    ax.set_title(f"{label}: share of published months flagged by the neighbour check "
                 f"(>{cfg.qc_neighbor_threshold_c} degC from neighbour median)")
    fig.colorbar(m, ax=ax, shrink=0.6, label="share of months")
    fig.tight_layout(); fig.savefig(run_dir / "map_qc_neighbour_flag_frequency.png", dpi=150)
    plt.close(fig)


# =============================================================================
# 13. QC REPORT
# =============================================================================

def write_qc_report(run_dir, cfg, prov, s_struct, s_missing, bnd, n_range, n_nb,
                    unit_qc: dict, label):
    """Human-readable QC summary (Markdown) plus a machine-readable JSON."""
    summary = {"structure": s_struct, "missing_grid": s_missing, "boundaries": bnd,
               "n_cell_range_flags": n_range, "n_cell_neighbour_flags": n_nb,
               "units": {lvl: {k: v for k, v in d.items() if not isinstance(v, pd.DataFrame)}
                         for lvl, d in unit_qc.items()}}
    (run_dir / "qc_summary.json").write_text(json.dumps(summary, indent=2, default=str))

    L = [f"# QC report: {label}", "",
         f"Run: {prov['run_utc']}  |  script version {__version__}", "",
         "## 1. Input", "",
         f"- Temperature data: {prov['gistemp'].get('description', '')}",
         f"- File: `{Path(prov['gistemp']['path']).name}`, SHA-256 `{prov['gistemp']['sha256'][:16]}...`",
         f"- Boundaries: `{Path(cfg.boundaries).name}`, SHA-256 `{prov['boundaries']['sha256'][:16]}...`",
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
    L += ["## 4. Values outside the historically observed range", "",
          f"Cell level (leave-one-out, same calendar month, margin {cfg.qc_range_margin_c} degC, "
          f">= {cfg.qc_range_min_years} years of record): **{n_range}** flagged cell-months "
          "(`qc_cell_range_flags.csv`). Under ongoing warming recent record highs are expected; "
          "these are flagged for review, not rejected.", "",
          "## 5. Disagreement with neighbouring cells", "",
          f"Cells more than {cfg.qc_neighbor_threshold_c} degC from the median of >= "
          f"{cfg.qc_neighbor_min_valid} valid neighbours: **{n_nb}** flagged cell-months "
          "(`qc_cell_neighbour_flags.csv`, map `map_qc_neighbour_flag_frequency.png`). "
          f"Unit values get FLAGGED_CELLS when flagged cells make up >= "
          f"{cfg.qc_flagged_cell_share:.0%} of the unit's valid area.", "",
          "## 6. Boundary layer", ""]
    L += [f"- {k}: {v}" for k, v in bnd.items() if k not in ("prj",)]
    L += ["", "## 7. Flag counts in the output tables", ""]
    for lvl, d in unit_qc.items():
        L += [f"- {lvl}: " + ", ".join(f"{k} = {v}" for k, v in d["flag_counts"].items())]
    L += ["", "## 8. Parameters", "", "```json", json.dumps(asdict(cfg), indent=2), "```", ""]
    (run_dir / "qc_report.md").write_text("\n".join(L), encoding="utf-8")


# =============================================================================
# 14. MAIN WORKFLOW
# =============================================================================

def run(cfg: Config) -> Path:
    t_start = time.time()
    ds = DATASETS.get(cfg.dataset, {})
    label = cfg.run_label or f"{cfg.dataset}__{Path(cfg.boundaries).stem}"
    run_dir = Path(cfg.out_dir) / label
    setup_logging(run_dir)
    LOG.info("gistemp_to_gaul %s | run %s", __version__, label)

    # --- Step 1: obtain GISTEMP ---------------------------------------------------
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

    # --- Step 2: read and standardise the grid ------------------------------------
    grid = read_gistemp(nc_path, cfg.gistemp_variable or ds.get("variable", "tempanomaly"))
    LOG.info("Grid %s x %s, %d-%02d to %d-%02d (published)", len(grid.lat), len(grid.lon),
             grid.years[0], grid.months[0], grid.years[grid.n_published - 1],
             grid.months[grid.n_published - 1])
    if cfg.rebaseline:
        LOG.info("Re-baselining is applied to unit series, not to the grid")

    # --- Step 3: boundaries and weights -------------------------------------------
    features, read_stats = read_boundaries(cfg.boundaries, cfg.boundary_encoding)
    b_sha = sha256sum(Path(cfg.boundaries))
    LOG.info("Read %d boundary features", len(features))
    fw = get_feature_weights(features, grid, cfg, b_sha)
    bnd, overlaps = qc_boundaries(features, fw, grid, cfg, read_stats)
    level_units = build_units(features, fw, grid, cfg)

    # --- Step 4: cell-level QC (needed before aggregation for FLAGGED_CELLS) -------
    LOG.info("QC: structure, missing data, range, neighbours...")
    s_struct = qc_structure(grid, cfg)
    target = np.zeros(grid.data.shape[1:], dtype=bool).ravel()
    for _, w in level_units.values():
        target[w["cell"].values] = True
    target = target.reshape(grid.data.shape[1:])
    miss_df, s_missing = qc_missing_grid(grid, target, cfg)
    range_df, range_flags = qc_range_cells(grid, cfg)
    nb_df, nb_flags = qc_neighbors(grid, cfg)
    cell_flags = range_flags | nb_flags
    implausible = np.abs(np.nan_to_num(grid.data)) > cfg.qc_abs_plausible_c
    cell_flags |= implausible

    # --- Step 5: aggregate, derive periods, unit-level QC, write outputs -----------
    n_years = len(grid.years) // 12
    years = grid.years[::12]
    results, unit_qc = {}, {}
    for level, (units, w) in level_units.items():
        key = cfg.admin0_code_field if level == "admin0" else cfg.admin1_code_field
        LOG.info("Aggregating %s (%d units)...", level, len(units))
        agg = aggregate(grid, units, w, key, cell_flags, cfg)
        val = agg["value"]
        if cfg.rebaseline:
            mv = val.reshape(len(units), n_years, 12)
            bmean, _ = baseline_stats(mv, years, cfg)
            val = (mv - bmean[:, None, :]).reshape(len(units), -1)
        p_val = period_values(val, cfg)
        p_cov = period_values(np.where(np.isnan(val), np.nan, agg["coverage"]), cfg, reducer="min")
        flagged_month = np.where(np.isnan(val), np.nan,
                                 (agg["flag_share"] >= cfg.qc_flagged_cell_share).astype(float))
        p_flag = np.nan_to_num(period_values(flagged_month, cfg, reducer="mean")) > 0
        p_range = qc_unit_range(p_val, cfg)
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

    miss_df.to_csv(run_dir / "qc_missing_by_month.csv", index=False)
    range_df.to_csv(run_dir / "qc_cell_range_flags.csv", index=False)
    nb_df.to_csv(run_dir / "qc_cell_neighbour_flags.csv", index=False)
    overlaps.to_csv(run_dir / "qc_boundary_overlaps.csv", index=False)

    # --- Step 6: provenance, maps, report ------------------------------------------
    prov = {"script": Path(__file__).name, "script_version": __version__,
            "script_sha256": sha256sum(Path(__file__)), "run_utc": utc_now(),
            "elapsed_s": None, "config": asdict(cfg), "gistemp": g_info,
            "gistemp_attrs": grid.attrs,
            "boundaries": {"path": cfg.boundaries, "sha256": b_sha, "prj": read_stats.get("prj")},
            "libraries": library_versions()}
    if cfg.make_maps:
        LOG.info("Drawing maps...")
        freq = nb_flags[:grid.n_published].mean(axis=0)
        make_maps(features, level_units, results, grid, freq, cfg, run_dir, label)
    write_qc_report(run_dir, cfg, prov, s_struct, s_missing, bnd,
                    len(range_df), len(nb_df), unit_qc, label)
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
