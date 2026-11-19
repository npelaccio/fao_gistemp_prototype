#!/usr/bin/env python3
"""
crosswalk.py: GAUL 2015 -> GAUL 2024 -> FAOSTAT code crosswalk by polygon overlap.

For every GAUL 2015 country (admin-0) unit it finds the GAUL 2024 country
(gaul0_code) it overlaps most, and carries the FAOSTAT area code that FAO's
mapping.csv assigns to the GAUL 2015 code.

Method
------
1. Both layers are rasterised on a common fine grid (default 0.1 degree) with
   gistemp_to_gaul.feature_cell_fractions_scanline (n_sub x n_sub sample points
   per cell, cos-latitude weighted, even-odd rule). Fractions of GAUL 2024
   admin-1 features are summed to their gaul0 unit.
2. overlap(u15, u24) = sum over cells of frac15 x frac24 x exact cell area (km2).
   Both layers tile the land, so this is the shared area to within the grid
   resolution.
3. A GAUL 2015 unit with no overlap at all (too small for the fine grid) is
   assigned to the GAUL 2024 feature containing the centroid of its largest ring
   (match_method = centroid_fallback).
4. best match = GAUL 2024 unit with the largest overlap; best_share = its share of
   the 2015 unit's overlap total; reverse_share = the 2015 unit's share of that
   2024 unit's overlap total.
5. match_type (thresholds in the config):
     no_match    no overlap and no containing 2024 polygon
     split       best_share < one_to_one_share (2015 unit spread over several 2024 units)
     merged      best_share >= threshold but reverse_share < threshold
                 (several 2015 units in one 2024 unit; this one is not the dominant one)
     one_to_one  both shares >= threshold

Outputs (in reports/ by default)
  crosswalk_gaul2015_gaul2024_faostat.csv   one row per GAUL 2015 unit
  crosswalk_gaul2024_units.csv              one row per GAUL 2024 unit (reverse view)
  crosswalk_review.md                       questions for FAO

Usage
  python crosswalk.py                       # settings from config_master.json ("crosswalk");
                                            # input paths from config_paths.json (written by configure.py)
  python crosswalk.py --set crosswalk_res_deg=0.05 --set crosswalk_subsample=4
"""
from __future__ import annotations

import argparse
import difflib
import hashlib
import json
import sys
import time
import unicodedata
from dataclasses import asdict, dataclass, fields
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "pipeline"))      # the workflow lives in pipeline/
import gistemp_to_gaul as g  # noqa: E402

# Codes FAO must decide on explicitly (expected merges; see task brief).
POLICY_CODES = {74578: "Azores Islands", 151: "Madeira Islands"}


@dataclass
class CrosswalkConfig:
    paths_file: str = str(HERE / "config_paths.json")
    gaul2015_shp: str | None = None          # default: GAUL2015_SHP in paths_file
    gaul2015_encoding: str = "cp1252"
    gaul2015_code_field: str = "ADM0_CODE"
    gaul2015_name_field: str = "ADM0_NAME"
    gaul2015_names_csv: str | None = None    # default: GAUL2015_NAMES
    gaul2015_names_encoding: str = "latin-1"
    gaul2024_shp: str | None = None          # default: GAUL2024_SHP
    gaul2024_code_field: str = "gaul0_code"
    gaul2024_name_field: str = "gaul0_name"
    gaul2024_iso3_field: str = "iso3_code"
    mapping_csv: str | None = None           # default: MAPPING
    mask: str | None = None                  # default: MASK
    crosswalk_res_deg: float = 0.1
    crosswalk_subsample: int = 4             # sample spacing = res / subsample (0.025 deg)
    # "sample_labels": shared area counted sample point by sample point (exact up to
    #   the sample spacing); "fraction_product": sum of frac15 x frac24 x cell area per
    #   cell (the formula in the task brief; overstates cross-border overlap by ~f(1-f)
    #   in every border cell, which matters for small countries).
    crosswalk_overlap_method: str = "sample_labels"
    # Units smaller than this on the sample grid (~15 samples at 0.025 deg) are matched by
    # the centroid of their largest ring: a handful of sample points is too noisy.
    crosswalk_small_unit_km2: float = 100.0
    one_to_one_share: float = 0.9
    name_similar_ratio: float = 0.8          # difflib ratio counted as the same name
    cache_dir: str = str(HERE / "cache")
    out_dir: str = str(HERE / "reports")
    # the two crosswalk tables are also copied here, for the stand-alone pipeline folder
    pipeline_copy_dir: str | None = str(HERE / "pipeline" / "crosswalk")


def load_cfg(path: str | None, sets: list[str]) -> CrosswalkConfig:
    """Settings: defaults < 'crosswalk' section of config_master.json < --config file < --set."""
    vals = {}
    master = HERE / "config_master.json"
    if master.exists():
        vals.update({k: v for k, v in json.loads(master.read_text()).get("crosswalk", {}).items()
                     if not k.startswith("_")})
    if path:
        vals.update(json.loads(Path(path).read_text()))
    for s in sets:
        k, _, v = s.partition("=")
        try:
            vals[k] = json.loads(v)
        except json.JSONDecodeError:
            vals[k] = v
    unknown = set(vals) - {f.name for f in fields(CrosswalkConfig)}
    if unknown:
        raise ValueError(f"unknown settings {sorted(unknown)}")
    cfg = CrosswalkConfig(**vals)
    p = json.loads(Path(cfg.paths_file).read_text())
    for attr, key in (("gaul2015_shp", "GAUL2015_SHP"), ("gaul2015_names_csv", "GAUL2015_NAMES"),
                      ("gaul2024_shp", "GAUL2024_SHP"), ("mapping_csv", "MAPPING"), ("mask", "MASK")):
        if getattr(cfg, attr) is None:
            setattr(cfg, attr, p[key])
    return cfg


# -----------------------------------------------------------------------------
# Fine-grid unit fractions (cached)
# -----------------------------------------------------------------------------
def fine_edges(res: float):
    nlat, nlon = int(round(180 / res)), int(round(360 / res))
    return np.linspace(-90, 90, nlat + 1), np.linspace(-180, 180, nlon + 1)


def unit_fractions(features, code_field, le, oe, n_sub, cache: Path, label: str) -> pd.DataFrame:
    """(unit, cell, frac, method) on the fine grid, summed over features of one unit."""
    if cache.exists():
        z = np.load(cache, allow_pickle=False)
        print(f"  {label}: cached fractions {cache.name}")
        return pd.DataFrame({k: z[k] for k in ("unit", "cell", "frac", "fallback")})
    t0 = time.time()
    nlon = len(oe) - 1
    parts = []
    for k, f in enumerate(features):
        ii, jj, ff, meth = g.feature_cell_fractions_scanline(f.rings, le, oe, n_sub)
        if meth == "empty":
            continue
        parts.append(pd.DataFrame({"unit": int(f.attrs[code_field]), "cell": ii * nlon + jj,
                                   "frac": ff, "fallback": meth == "subgrid_fallback"}))
        if (k + 1) % 250 == 0:
            print(f"  {label}: {k + 1}/{len(features)} features ({time.time() - t0:.0f} s)")
    df = pd.concat(parts, ignore_index=True)
    df = df.groupby(["unit", "cell"], as_index=False).agg(frac=("frac", "sum"), fallback=("fallback", "all"))
    cache.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache, **{c: df[c].values for c in df.columns})
    print(f"  {label}: {len(df):,} unit-cell fractions in {time.time() - t0:.0f} s")
    return df


def label_raster(features, code_field, res, n_sub, cache: Path, label: str):
    """
    Global raster of sample points (spacing res / n_sub) labelled with the index
    (1..K, 0 = none) of the unit that contains each point. Returns
    (raster int16 (nrow, ncol), codes array (K,), n_conflict_samples), where
    conflicts are samples claimed by two different units (layer overlaps).
    """
    if cache.exists():
        z = np.load(cache, allow_pickle=False)
        print(f"  {label}: cached label raster {cache.name}")
        return z["raster"], z["codes"], int(z["conflicts"])
    t0 = time.time()
    nrow, ncol = int(round(180 / res)) * n_sub, int(round(360 / res)) * n_sub
    s = res / n_sub
    codes = np.array(sorted({int(f.attrs[code_field]) for f in features}), dtype=np.int64)
    if len(codes) >= 32767:
        raise ValueError("too many units for an int16 label raster")
    index = {c: k + 1 for k, c in enumerate(codes)}
    raster = np.zeros((nrow, ncol), dtype=np.int16)
    conflicts = 0
    for k, f in enumerate(features):
        ra, cs, ce = g.scanline_intervals(f.rings, -90.0, s, nrow, -180.0, s, ncol)
        if not ra.size:
            continue
        r0, r1 = int(ra.min()), int(ra.max()) + 1
        c0, c1 = int(cs.min()), int(ce.max())
        diff = np.zeros((r1 - r0, c1 - c0 + 1), dtype=np.int8)
        np.add.at(diff, (ra - r0, cs - c0), 1)
        np.add.at(diff, (ra - r0, ce - c0), -1)
        inside = np.cumsum(diff, axis=1, dtype=np.int8)[:, :-1] > 0
        block = raster[r0:r1, c0:c1]
        lab = index[int(f.attrs[code_field])]
        conflicts += int(((block != 0) & (block != lab) & inside).sum())
        block[inside] = lab
        if (k + 1) % 500 == 0:
            print(f"  {label}: {k + 1}/{len(features)} features rasterised ({time.time() - t0:.0f} s)")
    cache.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache, raster=raster, codes=codes, conflicts=conflicts)
    print(f"  {label}: label raster {nrow}x{ncol} in {time.time() - t0:.0f} s "
          f"({conflicts:,} samples claimed by two units)")
    return raster, codes, conflicts


def sample_label_overlap(r15, c15, r24, c24, res, n_sub):
    """Shared area (km2) of every (2015 unit, 2024 unit) pair from two label rasters,
    plus each 2015 / 2024 unit's own area. Index 0 means 'no unit'."""
    nrow, ncol = r15.shape
    s = np.radians(res / n_sub)
    lat_e = np.radians(np.linspace(-90, 90, nrow + 1))
    row_area = 6371.0 ** 2 * s * (np.sin(lat_e[1:]) - np.sin(lat_e[:-1]))
    K15, K24 = len(c15) + 1, len(c24) + 1
    mat = np.zeros(K15 * K24)
    for r0 in range(0, nrow, 400):
        a = r15[r0:r0 + 400].astype(np.int64)
        b = r24[r0:r0 + 400].astype(np.int64)
        w = np.broadcast_to(row_area[r0:r0 + 400, None], a.shape)
        sel = (a > 0) | (b > 0)
        mat += np.bincount((a * K24 + b)[sel], weights=w[sel], minlength=K15 * K24)
    mat = mat.reshape(K15, K24)
    i, j = np.nonzero(mat[1:, 1:] > 0)
    ov = pd.DataFrame({"unit_15": c15[i], "unit_24": c24[j], "ov": mat[1:, 1:][i, j]})
    a15 = pd.Series(mat[1:, :].sum(axis=1), index=c15)
    a24 = pd.Series(mat[:, 1:].sum(axis=0), index=c24)
    return ov, a15, a24


def file_key(*items) -> str:
    return hashlib.sha256(json.dumps(items, default=str).encode()).hexdigest()[:16]


def quick_sig(path: str) -> list:
    """Cheap file signature for cache keys: size, mtime and SHA-256 of the first/last MB."""
    p = Path(path)
    st = p.stat()
    h = hashlib.sha256()
    with open(p, "rb") as f:
        h.update(f.read(1 << 20))
        f.seek(max(st.st_size - (1 << 20), 0))
        h.update(f.read(1 << 20))
    return [p.name, st.st_size, int(st.st_mtime), h.hexdigest()]


# -----------------------------------------------------------------------------
# Names
# -----------------------------------------------------------------------------
def norm_name(s: str) -> str:
    s = unicodedata.normalize("NFKD", str(s)).encode("ascii", "ignore").decode().lower()
    s = "".join(ch if ch.isalnum() else " " for ch in s)
    drop = {"the", "of", "and", "islands", "island", "republic", "de", "da", "del"}
    return " ".join(w for w in s.split() if w not in drop)


def name_check(a, b, ratio) -> str:
    if not isinstance(b, str) or not b:
        return "no_2024_unit"
    na, nb = norm_name(a), norm_name(b)
    if na == nb:
        return "same"
    if difflib.SequenceMatcher(None, na, nb).ratio() >= ratio or na in nb or nb in na:
        return "similar"
    return "different"


# -----------------------------------------------------------------------------
# Build
# -----------------------------------------------------------------------------
def approx_area_km2(rings) -> float:
    """Polygon area on the sphere, approximated ring by ring (local equirectangular
    projection at the ring's mean latitude; signed, so holes subtract)."""
    tot = 0.0
    for r in rings:
        k = np.cos(np.radians(r[:, 1].mean()))
        x, y = np.radians(r[:, 0]) * k * 6371.0, np.radians(r[:, 1]) * 6371.0
        tot += 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
    return abs(tot)


def ring_centroid(feature):
    """Vertex mean of the feature's largest ring, as a (1, 2) array (None if empty)."""
    if not feature.rings:
        return None
    big = max(feature.rings, key=lambda r: abs(g._ring_area_deg2(r)))
    return np.array([[big[:, 0].mean(), big[:, 1].mean()]])


class Locator:
    """
    Finds the unit of a target layer for a point: the target feature containing it
    ("centroid_fallback"; if several, the smallest, i.e. the most specific, e.g. an
    enclave rather than the country around it), else the feature with the nearest
    vertex ("nearest_fallback", distance in km).
    """

    def __init__(self, targets, code_field):
        self.t = [f for f in targets if f.rings]
        self.code = [int(f.attrs[code_field]) for f in self.t]
        v = [np.vstack(f.rings) for f in self.t]
        self.bb = np.array([[x[:, 0].min(), x[:, 1].min(), x[:, 0].max(), x[:, 1].max()] for x in v])
        self.area = [approx_area_km2(f.rings) for f in self.t]
        self.v = v

    def locate(self, pt):
        if pt is None:
            return None, "none", None
        x, y = pt[0]
        bb = self.bb
        cand = np.flatnonzero((bb[:, 0] <= x) & (x <= bb[:, 2]) & (bb[:, 1] <= y) & (y <= bb[:, 3]))
        inside = [(self.area[k], self.code[k]) for k in cand if g._points_inside(self.t[k].rings, pt)[0]]
        if inside:
            return min(inside)[1], "centroid_fallback", 0.0
        # nearest vertex: search features whose bounding box is within 10 degrees first
        gap = np.maximum.reduce([bb[:, 0] - x, x - bb[:, 2], bb[:, 1] - y, y - bb[:, 3], np.zeros(len(bb))])
        near = np.flatnonzero(gap <= 10) if (gap <= 10).any() else np.arange(len(bb))
        la1, lo1 = np.radians(y), np.radians(x)
        best, best_d = None, np.inf
        for k in near:
            la2, lo2 = np.radians(self.v[k][:, 1]), np.radians(self.v[k][:, 0])
            h = np.sin((la2 - la1) / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin((lo2 - lo1) / 2) ** 2
            d = float(2 * 6371.0 * np.arcsin(np.sqrt(h.min())))
            if d < best_d:
                best, best_d = self.code[k], d
        return best, "nearest_fallback", round(best_d, 1)


def build(cfg: CrosswalkConfig):
    t0 = time.time()
    print("Reading GAUL 2015 ...")
    f15, _ = g.read_boundaries(cfg.gaul2015_shp, cfg.gaul2015_encoding)
    print("Reading GAUL 2024 ...")
    f24, _ = g.read_boundaries(cfg.gaul2024_shp, None)
    res, n_sub = cfg.crosswalk_res_deg, cfg.crosswalk_subsample
    cdir = Path(cfg.cache_dir)
    k15 = file_key(quick_sig(cfg.gaul2015_shp), res, n_sub, "v1")
    k24 = file_key(quick_sig(cfg.gaul2024_shp), res, n_sub, "v1")
    layer_conflicts = {}
    if cfg.crosswalk_overlap_method == "sample_labels":
        r15, c15, layer_conflicts["gaul2015"] = label_raster(
            f15, cfg.gaul2015_code_field, res, n_sub, cdir / f"labels_gaul2015_{k15}.npz", "GAUL 2015")
        r24, c24, layer_conflicts["gaul2024"] = label_raster(
            f24, cfg.gaul2024_code_field, res, n_sub, cdir / f"labels_gaul2024_{k24}.npz", "GAUL 2024")
        ov, a15, a24 = sample_label_overlap(r15, c15, r24, c24, res, n_sub)
        del r15, r24
    elif cfg.crosswalk_overlap_method == "fraction_product":
        le, oe = fine_edges(res)
        area = g.cell_area_km2(le, oe).ravel()
        u15 = unit_fractions(f15, cfg.gaul2015_code_field, le, oe, n_sub,
                             cdir / f"fractions_gaul2015_{k15}.npz", "GAUL 2015")
        u24 = unit_fractions(f24, cfg.gaul2024_code_field, le, oe, n_sub,
                             cdir / f"fractions_gaul2024_{k24}.npz", "GAUL 2024")
        a15 = (u15.frac * area[u15.cell]).groupby(u15.unit).sum()
        a24 = (u24.frac * area[u24.cell]).groupby(u24.unit).sum()
        m = u15.merge(u24, on="cell", suffixes=("_15", "_24"))
        m["ov"] = m.frac_15 * m.frac_24 * area[m.cell.values]
        ov = m.groupby(["unit_15", "unit_24"], as_index=False)["ov"].sum()
    else:
        raise ValueError("crosswalk_overlap_method must be sample_labels or fraction_product")
    ov = ov[ov.ov > 0].copy()
    tot15 = ov.groupby("unit_15").ov.sum()
    tot24 = ov.groupby("unit_24").ov.sum()
    ov["share15"] = ov.ov / ov.unit_15.map(tot15)
    ov["share24"] = ov.ov / ov.unit_24.map(tot24)
    ov = ov.sort_values(["unit_15", "ov"], ascending=[True, False])

    # Attribute tables.
    names = pd.read_csv(cfg.gaul2015_names_csv, encoding=cfg.gaul2015_names_encoding)
    names = names.drop_duplicates("ADM0_CODE").set_index("ADM0_CODE")
    mp = pd.read_csv(cfg.mapping_csv).set_index("ADM0")
    a24attr = pd.DataFrame([f.attrs for f in f24]).groupby(cfg.gaul2024_code_field).agg(
        name=(cfg.gaul2024_name_field, "first"), iso3=(cfg.gaul2024_iso3_field, "first"))
    from reproduce_giss_fao import load_grid_data
    grid = load_grid_data(cfg.mask)
    mask_cells = {}
    for entry in grid:
        for c in set(int(x) for x in entry):
            if c != 0 and c < 214748:
                mask_cells[c] = mask_cells.get(c, 0) + 1

    codes15 = sorted(set(int(f.attrs[cfg.gaul2015_code_field]) for f in f15) | set(names.index) | set(mp.index))
    feat15_of = {int(f.attrs[cfg.gaul2015_code_field]): f for f in f15}
    feat24_of = {}
    for f in f24:   # merge admin-1 features into one pseudo-feature per gaul0 unit
        k = int(f.attrs[cfg.gaul2024_code_field])
        feat24_of.setdefault(k, g.Feature(f.attrs, []))
        feat24_of[k].rings.extend(f.rings)
    poly15 = {c: approx_area_km2(f.rings) for c, f in feat15_of.items()}
    poly24 = {c: approx_area_km2(f.rings) for c, f in feat24_of.items()}
    small = cfg.crosswalk_small_unit_km2
    cent24 = {c: ring_centroid(f) for c, f in feat24_of.items() if f.rings}
    loc15, loc24 = Locator(f15, cfg.gaul2015_code_field), Locator(f24, cfg.gaul2024_code_field)
    # Small GAUL 2024 units located in the GAUL 2015 layer.
    back24 = {c: loc15.locate(cent24[c])[0] for c in cent24 if a24.get(c, 0.0) < small}
    rows = []
    for c in codes15:
        o = ov[ov.unit_15 == c]
        nm = names.ADM0_NAME.get(c, feat15_of[c].attrs.get(cfg.gaul2015_name_field) if c in feat15_of else "")
        r = dict(gaul2015_code=c, gaul2015_name=nm,
                 gaul2015_status=names.STATUS.get(c, ""),
                 gaul2015_disputed=names.DISP_AREA.get(c, ""),
                 faostat_code=(int(mp.FS[c]) if c in mp.index and int(mp.FS[c]) != 0 else pd.NA),
                 overlap_km2=round(o.ov.sum(), 1) if len(o) else 0.0)
        if len(o) and a15.get(c, 0.0) >= small:
            b = o.iloc[0]
            r.update(gaul2024_gaul0_code=int(b.unit_24), best_share=round(b.share15, 4),
                     match_method="overlap")
            if len(o) > 1:
                r.update(runner_up_code=int(o.iloc[1].unit_24), runner_up_share=round(o.iloc[1].share15, 4))
        else:
            # Too small (or no overlap at all). In order: a small GAUL 2024 unit whose centroid
            # lies inside this unit or that locates back to it (the same small territory,
            # digitised differently; the largest such); else the GAUL 2024 unit containing this
            # unit's centroid; else the one with the nearest vertex.
            inner = [(poly24[k], k) for k, pt in cent24.items()
                     if c in feat15_of and g._points_inside(feat15_of[c].rings, pt)[0]]
            inner += [(poly24[k], k) for k, u in back24.items() if u == c]
            if inner:
                code, meth, dist = max(inner)[1], "contains_2024_unit", 0.0
            else:
                code, meth, dist = (loc24.locate(ring_centroid(feat15_of[c]))
                                    if c in feat15_of else (None, "none", None))
            r.update(match_method=meth, fallback_distance_km=dist)
            if code is not None:
                r.update(gaul2024_gaul0_code=code, best_share=1.0)
                alt = o[o.unit_24 != code]
                if len(alt):
                    r.update(runner_up_code=int(alt.iloc[0].unit_24),
                             runner_up_share=round(alt.iloc[0].share15, 4))
        r["gaul2015_area_km2_on_grid"] = round(a15.get(c, 0.0), 1)
        r["gaul2015_polygon_area_km2"] = round(poly15.get(c, 0.0), 2)
        r["overlap_share_of_own_area"] = (round(o.ov.sum() / a15[c], 4)
                                          if len(o) and a15.get(c, 0) > 0 else pd.NA)
        r["n_cells_in_mask"] = mask_cells.get(c, 0)
        rows.append(r)
    cw = pd.DataFrame(rows)
    cw["gaul2024_gaul0_code"] = cw["gaul2024_gaul0_code"].astype("Int64")

    # Reverse share: for a 2024 unit large enough to be sampled, the 2015 unit's share of
    # that unit's overlap total; for a small (or unsampled) 2024 unit, its share of the
    # polygon area of all 2015 units assigned to it.
    def reverse_share(row):
        x = row.gaul2024_gaul0_code
        if pd.isna(x):
            return pd.NA
        if tot24.get(x, 0.0) >= small:
            hit = ov[(ov.unit_15 == row.gaul2015_code) & (ov.unit_24 == x)]
            return round(float(hit.share24.iloc[0]), 4) if len(hit) else 0.0
        same = cw[cw.gaul2024_gaul0_code == x].gaul2015_code
        tot = sum(poly15.get(int(k), 0.0) for k in same)
        return round(poly15.get(row.gaul2015_code, 0.0) / tot, 4) if tot > 0 else round(1 / len(same), 4)
    cw["reverse_share"] = cw.apply(reverse_share, axis=1).astype("Float64")
    cw["gaul2024_name"] = cw.gaul2024_gaul0_code.map(a24attr["name"])
    cw["gaul2024_iso3"] = cw.gaul2024_gaul0_code.map(a24attr["iso3"])
    thr = cfg.one_to_one_share
    bs, rs = cw.best_share.astype(float), cw.reverse_share.astype(float)
    cw["match_type"] = np.select(
        [cw.gaul2024_gaul0_code.isna(), bs < thr, rs < thr],
        ["no_match", "split", "merged"], "one_to_one")
    cw["name_check"] = [name_check(a, b, cfg.name_similar_ratio)
                        for a, b in zip(cw.gaul2015_name, cw.gaul2024_name)]
    cw["policy_question"] = cw.gaul2015_code.map(
        lambda c: "expected merge into Portugal? (separate in GAUL 2015, no FAOSTAT code)"
        if c in POLICY_CODES else "")
    cols = ["gaul2015_code", "gaul2015_name", "gaul2015_status", "gaul2015_disputed", "faostat_code",
            "gaul2024_gaul0_code", "gaul2024_name", "gaul2024_iso3", "match_type", "best_share",
            "runner_up_code", "runner_up_share", "overlap_km2", "n_cells_in_mask",
            "reverse_share", "match_method", "fallback_distance_km", "gaul2015_area_km2_on_grid",
            "gaul2015_polygon_area_km2", "overlap_share_of_own_area", "name_check", "policy_question"]
    for c in cols:
        if c not in cw:
            cw[c] = pd.NA
    cw = cw[cols]
    for c in ("faostat_code", "gaul2024_gaul0_code", "runner_up_code"):
        cw[c] = cw[c].astype("Int64")

    # Reverse view: one row per GAUL 2024 unit. Its FAOSTAT code is that of its dominant
    # GAUL 2015 source, if that source is not split and its own best match is this unit.
    rev = []
    for c24, at in a24attr.iterrows():
        o = ov[ov.unit_24 == c24].sort_values("ov", ascending=False)
        src = cw[cw.gaul2024_gaul0_code == c24].sort_values("reverse_share", ascending=False)
        if tot24.get(c24, 0.0) >= small and len(o):
            dom_code, dom_share = int(o.iloc[0].unit_15), float(o.iloc[0].share24)
        elif len(src):
            dom_code, dom_share = int(src.iloc[0].gaul2015_code), float(src.iloc[0].reverse_share)
        elif len(o):
            dom_code, dom_share = int(o.iloc[0].unit_15), float(o.iloc[0].share24)
        else:   # small 2024 unit nobody was assigned to: locate it in the 2015 layer
            dom_code = back24.get(c24, loc15.locate(cent24.get(c24))[0])
            dom_share = 1.0 if dom_code is not None else None
        dom_row = cw[cw.gaul2015_code == dom_code].iloc[0] if dom_code is not None else None
        fs, rule = pd.NA, "no GAUL 2015 source"
        if dom_row is not None:
            if dom_row.gaul2024_gaul0_code != c24:
                rule = f"dominant GAUL 2015 unit {dom_code} is assigned to another GAUL 2024 unit"
            elif dom_row.match_type == "split":
                rule = f"dominant GAUL 2015 unit {dom_code} is split over several GAUL 2024 units"
            elif pd.isna(dom_row.faostat_code):
                rule = f"dominant GAUL 2015 unit {dom_code} has no FAOSTAT code (FS=0)"
            else:
                fs = dom_row.faostat_code
                rule = ("one_to_one" if dom_row.match_type == "one_to_one"
                        else f"dominant source {dom_row.match_type}: review")
        others = src[(src.gaul2015_code != dom_code) & src.faostat_code.notna()]
        rev.append(dict(
            gaul2024_gaul0_code=int(c24), gaul2024_name=at["name"], gaul2024_iso3=at["iso3"],
            area_km2_on_grid=round(a24.get(c24, 0.0), 1),
            dominant_gaul2015_code=dom_code,
            dominant_gaul2015_name=dom_row.gaul2015_name if dom_row is not None else None,
            dominant_share=round(dom_share, 4) if dom_share is not None else None,
            gaul2015_sources="; ".join(f"{int(x.unit_15)}:{x.share24:.3f}" for x in o.itertuples()
                                       if x.share24 >= 0.001),
            gaul2015_assigned=";".join(str(x) for x in sorted(src.gaul2015_code)),
            faostat_code=fs, faostat_rule=rule,
            absorbs_faostat_codes=";".join(f"{int(x.faostat_code)} ({x.gaul2015_name})"
                                           for x in others.itertuples())))
    rev = pd.DataFrame(rev)
    for c in ("dominant_gaul2015_code", "faostat_code"):
        rev[c] = rev[c].astype("Int64")
    print(f"Crosswalk built in {time.time() - t0:.0f} s")
    return cw, rev, set(mask_cells), names


# -----------------------------------------------------------------------------
# Review list
# -----------------------------------------------------------------------------
def write_review(cw, rev, cfg, path: Path, checks: list[str]):
    L = ["# GAUL 2015 -> GAUL 2024 -> FAOSTAT crosswalk: items for FAO review", "",
         f"Generated by `crosswalk.py` (overlap on a {cfg.crosswalk_res_deg} degree grid, "
         f"{cfg.crosswalk_subsample}x{cfg.crosswalk_subsample} samples per cell; "
         f"one_to_one = at least {cfg.one_to_one_share:.0%} of the area in both directions).", "",
         f"Overlap method: `{cfg.crosswalk_overlap_method}`. With `sample_labels` every sample point "
         "(spacing res/subsample) is labelled with the GAUL 2015 and the GAUL 2024 unit that contain it "
         "and shared areas are summed point by point. The alternative `fraction_product` "
         "(frac2015 x frac2024 x cell area) assumes the two layers are independent inside a cell, so in "
         "every border cell it assigns about f(1-f) of the cell to the neighbouring country; for small "
         "countries (Luxembourg, Andorra, San Marino, Singapore, Gambia ...) that alone pushes the share "
         "below the one-to-one threshold. "
         f"Units smaller than {cfg.crosswalk_small_unit_km2:g} km2 on the sample grid are matched by "
         "location instead (a small GAUL 2024 unit inside them or locating back to them; else the unit "
         "containing their centroid; else the nearest unit, distance reported).", "",
         "## How to record FAO's decisions", "",
         "The FAOSTAT codes proposed here are in `crosswalk_gaul2024_units.csv` (column `faostat_code`, "
         "with the reason in `faostat_rule`). To change a code, do not edit that table: add a row to "
         "`pipeline/crosswalk/faostat_overrides.csv` with the GAUL 2024 code (`gaul2024_gaul0_code`), the "
         "FAOSTAT code to use (`faostat_code`; leave it empty for no FAOSTAT code) and a `note` saying who "
         "decided and why. The pipeline applies that file on every run, and `crosswalk.py` never rewrites "
         "it. The answers to the questions below belong there.", "",
         "## Summary", ""]
    L += [f"- {k}: {v}" for k, v in cw.match_type.value_counts().items()]
    L += ["", "Checks:", ""] + [f"- {c}" for c in checks] + [""]

    def table(df, cols):
        out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
        for _, r in df.iterrows():
            out.append("| " + " | ".join("" if pd.isna(r[c]) else str(r[c]) for c in cols) + " |")
        return out

    L += ["## 1. Policy questions", "",
          "**Q1. Azores (GAUL 2015 code 74578) and Madeira (151)** are separate units in GAUL 2015 with no "
          "FAOSTAT code (FS=0), so FAOSTAT currently publishes nothing for them. In GAUL 2024 they fall "
          "inside the Portugal unit. Should the FAOSTAT value for Portugal include them (the default if "
          "GAUL 2024 is used as is), or should they be excluded to keep the series consistent with past "
          "deliveries?", ""]
    pol = cw[cw.gaul2015_code.isin(POLICY_CODES)]
    L += table(pol, ["gaul2015_code", "gaul2015_name", "gaul2024_gaul0_code", "gaul2024_name",
                     "match_type", "best_share", "overlap_km2"]) + [""]

    L += ["## 2. GAUL 2015 units that are not one-to-one", "",
          "For each: is the GAUL 2024 unit shown the right successor for the FAOSTAT series?", ""]
    nm = cw[cw.match_type != "one_to_one"].sort_values(["match_type", "gaul2015_code"])
    L += table(nm, ["gaul2015_code", "gaul2015_name", "gaul2015_status", "faostat_code", "match_type",
                    "gaul2024_gaul0_code", "gaul2024_name", "best_share", "runner_up_code",
                    "runner_up_share", "reverse_share", "match_method"]) + [""]

    L += ["## 3. GAUL 2015 units with no FAOSTAT code (FS = 0 in mapping.csv)", "",
          "Q: confirm these stay without a FAOSTAT series, or give the code to use.", ""]
    fs0 = cw[cw.faostat_code.isna()].sort_values("gaul2015_code")
    L += table(fs0, ["gaul2015_code", "gaul2015_name", "gaul2015_status", "gaul2015_disputed",
                     "gaul2024_gaul0_code", "gaul2024_name", "match_type", "n_cells_in_mask"]) + [""]

    L += ["## 4. GAUL 2024 units with no FAOSTAT code", "",
          "Rule used: a GAUL 2024 unit takes the FAOSTAT code of its dominant GAUL 2015 source "
          "(largest share of its area) if that source has a FAOSTAT code, is not split, and has "
          "this GAUL 2024 unit as its own best match. Q: for each unit below, which FAOSTAT code "
          "(if any) should be used?", ""]
    nf = rev[rev.faostat_code.isna()].sort_values("gaul2024_gaul0_code")
    L += table(nf, ["gaul2024_gaul0_code", "gaul2024_name", "gaul2024_iso3", "area_km2_on_grid",
                    "dominant_gaul2015_code", "dominant_gaul2015_name", "dominant_share",
                    "faostat_rule"]) + [""]

    L += ["## 5. GAUL 2024 units whose FAOSTAT code needs confirmation", "",
          "These received a FAOSTAT code under the rule above, but either the match is not "
          "one-to-one or the unit also absorbs other GAUL 2015 units that have their own FAOSTAT "
          "code (e.g. Palestine = West Bank + Gaza Strip). Q: is the code right, and should the "
          "absorbed series end?", ""]
    rv = rev[rev.faostat_code.notna() & ((rev.faostat_rule != "one_to_one") |
                                        (rev.absorbs_faostat_codes.fillna("") != ""))]
    L += table(rv.sort_values("gaul2024_gaul0_code"),
               ["gaul2024_gaul0_code", "gaul2024_name", "faostat_code", "dominant_gaul2015_name",
                "dominant_share", "faostat_rule", "absorbs_faostat_codes", "gaul2015_sources"]) + [""]

    L += ["## 6. Name differences between matched units", "",
          "Most are renamings or spelling variants (e.g. Swaziland / Eswatini). Q: confirm each pair is "
          "the same territory.", ""]
    nd = cw[cw.name_check == "different"].sort_values("gaul2015_code")
    L += table(nd, ["gaul2015_code", "gaul2015_name", "gaul2024_gaul0_code", "gaul2024_name",
                    "match_type", "best_share"]) + [""]
    path.write_text("\n".join(L), encoding="utf-8")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--config", help="JSON file with CrosswalkConfig settings")
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE")
    a = ap.parse_args(argv)
    cfg = load_cfg(a.config, a.set)
    cw, rev, mask_codes, names = build(cfg)

    checks = []
    missing = sorted(mask_codes - set(cw.gaul2015_code[cw.gaul2024_gaul0_code.notna()]))
    checks.append(f"GAUL 2015 codes in MASK: {len(mask_codes)}; all present with a GAUL 2024 match: "
                  f"{'yes' if not missing else 'NO, missing ' + str(missing)}")
    spot = {1: ("Afghanistan", 2), 3: ("Albania", 3), 148: ("Luxembourg", 256),
            259: ("United States of America", 231), 204: ("Russian Federation", 185)}
    for c, (nm, fs) in spot.items():
        r = cw[cw.gaul2015_code == c].iloc[0]
        ok = r.faostat_code == fs and r.match_type == "one_to_one"
        checks.append(f"spot check {c} {r.gaul2015_name} -> FAOSTAT {r.faostat_code} "
                      f"(expected {fs}), GAUL 2024 {r.gaul2024_gaul0_code} {r.gaul2024_name}, "
                      f"{r.match_type}: {'OK' if ok else 'FAIL'}")
    out = Path(cfg.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    cw.to_csv(out / "crosswalk_gaul2015_gaul2024_faostat.csv", index=False)
    rev.to_csv(out / "crosswalk_gaul2024_units.csv", index=False)
    write_review(cw, rev, cfg, out / "crosswalk_review.md", checks)
    (out / "crosswalk_config.json").write_text(json.dumps(asdict(cfg), indent=2))
    if cfg.pipeline_copy_dir:
        import shutil
        dst = Path(cfg.pipeline_copy_dir)
        dst.mkdir(parents=True, exist_ok=True)
        for name in ("crosswalk_gaul2015_gaul2024_faostat.csv", "crosswalk_gaul2024_units.csv"):
            shutil.copyfile(out / name, dst / name)
        print(f"Copied the crosswalk tables to {dst}")
    print("\n".join(checks))
    print(cw.match_type.value_counts().to_string())
    print(f"GAUL 2024 units without FAOSTAT code: {int(rev.faostat_code.isna().sum())} of {len(rev)}")


if __name__ == "__main__":
    main()
