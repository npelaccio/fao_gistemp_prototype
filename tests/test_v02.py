#!/usr/bin/env python3
"""
Tests for the v0.2 features (crosswalk, GISS binary reader, border rules, boundary
sources, legacy weights, GISS period rules, outputs, configuration A).

Synthetic tests always run. Tests marked [real] use the files listed in
config_paths.json and are skipped (not failed) if those files are absent.

Usage:  python tests/test_v02.py            (or: python -m pytest tests/test_v02.py)
"""
import json
import sys
import tempfile
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
import gistemp_to_gaul as g  # noqa: E402

PATHS = json.loads((ROOT / "config_paths.json").read_text())


try:                                    # under pytest, [real] tests are reported as skipped
    import pytest
    Skip = pytest.skip.Exception
except ImportError:
    class Skip(Exception):
        pass


def need(*keys):
    for k in keys:
        if not Path(PATHS[k]).exists():
            raise Skip(f"{k} not found")


# =============================================================================
# Task 1: geometry helpers and crosswalk
# =============================================================================

def test_scanline_matches_point_in_polygon():
    """Scanline fractions equal the original point-in-polygon fractions (synthetic layer)."""
    import test_synthetic as ts
    le, oe = np.arange(-90, 90.1, 2.0), np.arange(-180, 180.1, 2.0)
    for attrs, rings in ts.FEATURES:
        rings = [np.asarray(r, float) for r in rings]
        a = g.feature_cell_fractions(rings, le, oe, 10)
        b = g.feature_cell_fractions_scanline(rings, le, oe, 10)
        assert a[3] == b[3], (attrs["gaul1_name"], a[3], b[3])
        assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1]), attrs["gaul1_name"]
        # Identical up to sample points lying exactly on a diagonal edge (tie-breaking).
        assert np.abs(a[2] - b[2]).max() < 1e-3, attrs["gaul1_name"]


def test_sample_label_overlap_known_areas():
    """Shared areas of two layers whose borders differ are recovered (box at 0-10 E, 0-10 N)."""
    import crosswalk as cx
    box = lambda x0, x1, y0, y1: [np.array([(x0, y0), (x0, y1), (x1, y1), (x1, y0), (x0, y0)], float)]
    A = [g.Feature({"c": 1}, box(0, 5, 0, 10)), g.Feature({"c": 2}, box(5, 10, 0, 10))]
    B = [g.Feature({"c": 10}, box(0, 6, 0, 10)), g.Feature({"c": 20}, box(6, 10, 0, 10))]
    with tempfile.TemporaryDirectory() as d:
        ra, ca, _ = cx.label_raster(A, "c", 0.1, 4, Path(d) / "a.npz", "A")
        rb, cb, _ = cx.label_raster(B, "c", 0.1, 4, Path(d) / "b.npz", "B")
    ov, a15, a24 = cx.sample_label_overlap(ra, ca, rb, cb, 0.1, 4)
    R = 6371.0
    area = lambda x0, x1, y0, y1: R * R * np.radians(x1 - x0) * (np.sin(np.radians(y1)) - np.sin(np.radians(y0)))
    o = {(r.unit_15, r.unit_24): r.ov for r in ov.itertuples()}
    for key, exp in {(1, 10): area(0, 5, 0, 10), (2, 10): area(5, 6, 0, 10),
                     (2, 20): area(6, 10, 0, 10)}.items():
        assert abs(o[key] / exp - 1) < 1e-6, (key, o[key], exp)
    assert (1, 20) not in o
    assert abs(a15[1] / area(0, 5, 0, 10) - 1) < 1e-6


def test_locator_prefers_enclave():
    """A point inside an enclave is located in the enclave, not in the country around it."""
    import crosswalk as cx
    big = g.Feature({"c": 1}, [np.array([(0, 0), (0, 10), (10, 10), (10, 0), (0, 0)], float)])
    small = g.Feature({"c": 2}, [np.array([(4, 4), (4, 5), (5, 5), (5, 4), (4, 4)], float)])
    loc = cx.Locator([big, small], "c")
    assert loc.locate(np.array([[4.5, 4.5]]))[:2] == (2, "centroid_fallback")
    assert loc.locate(np.array([[7.0, 7.0]]))[0] == 1
    code, meth, d = loc.locate(np.array([[10.5, 5.0]]))
    # distance to the nearest VERTEX, (10, 10) or (10, 0): about 5.02 degrees
    assert code == 1 and meth == "nearest_fallback" and 540 < d < 580, (code, meth, d)


def test_crosswalk_spot_checks():
    """[real] Crosswalk spot checks from the task brief and coverage of all MASK codes."""
    p = ROOT / "reports" / "crosswalk_gaul2015_gaul2024_faostat.csv"
    if not p.exists():
        raise Skip("run crosswalk.py first")
    cw = pd.read_csv(p).set_index("gaul2015_code")
    for code, name, fs in ((1, "Afghanistan", 2), (3, "Albania", 3), (148, "Luxembourg", 256),
                           (259, "United States", 231), (204, "Russian Federation", 185)):
        r = cw.loc[code]
        assert name in r.gaul2015_name and int(r.faostat_code) == fs, (code, r.gaul2015_name, r.faostat_code)
        assert r.match_type == "one_to_one", (code, r.match_type)
        assert name.split()[0] in r.gaul2024_name, (code, r.gaul2024_name)
    assert len(cw) == 276
    assert (cw.n_cells_in_mask > 0).sum() == 275
    assert cw[cw.n_cells_in_mask > 0].gaul2024_gaul0_code.notna().all()
    assert set(cw.loc[[74578, 151]].gaul2024_name) == {"Portugal"}
    assert (cw.loc[[74578, 151]].match_type == "merged").all()
    # every FAOSTAT code is used at most once in the GAUL 2024 unit table
    rev = pd.read_csv(ROOT / "reports" / "crosswalk_gaul2024_units.csv")
    assert not rev.faostat_code.dropna().duplicated().any()


# =============================================================================
# Task 2: GISS binary reader, streaming QC and aggregation
# =============================================================================

def synthetic_binary(path, n_months=30, seed=0):
    """Small field in the exact GISS format; returns the data written."""
    rng = np.random.default_rng(seed)
    d = (0.5 * rng.normal(size=(n_months, 360, 720))).astype("float32")
    d[:, :20, :] = np.nan                       # never observed near the South Pole
    d[min(3, n_months - 1), 100:120, 200:260] = np.nan
    g.write_giss_binary(path, d, first_year=1880)
    return d


def test_giss_binary_roundtrip_and_orientation():
    """A value placed at 40.25N 105.75W is read back at that lat/lon; 9999 -> NaN; time axis."""
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "syn.250"
        d = synthetic_binary(p, n_months=30)
        i, j = int((40.25 + 89.75) / 0.5), int((-105.75 + 179.75) / 0.5)
        d[7, i, j] = 12.345
        g.write_giss_binary(p, d, first_year=1880)
        raw = np.fromfile(p, dtype=g.GISS_RECORD)
        assert raw["temps"][7][i * 720 + j] == np.float32(12.345)      # row-major, row 0 = south
        assert (raw["temps"][0][:720] == 9999.0).all()
        grid = g.GissBinaryGrid(p, 1880)
        assert grid.n_published == 30 and grid.n_time == 36             # padded to whole years
        assert grid.years[-1] == 1882 and grid.months[29] == 6
        assert grid.lat[0] == -89.75 and grid.lat[-1] == 89.75
        assert grid.lon[0] == -179.75 and grid.lon[-1] == 179.75
        x = grid.read(0, 36)
        assert x.shape == (36, 360, 720)
        assert grid.lat[i] == 40.25 and grid.lon[j] == -105.75 and x[7, i, j] == np.float32(12.345)
        assert np.isnan(x[:, :20]).all() and np.isnan(x[30:]).all()
        assert np.array_equal(np.isnan(x[:30]), np.isnan(d))
        assert grid.attrs["first_title"].startswith("____January_1880")


def test_giss_binary_rejects_bad_files():
    """Wrong length markers, truncated files and a wrong first year are refused."""
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "syn.250"
        synthetic_binary(p, n_months=5)
        for bad in ("first_year", "truncated", "marker"):
            q = Path(tmp) / f"bad_{bad}.250"
            b = bytearray(p.read_bytes())
            if bad == "truncated":
                b = b[:-10]
            if bad == "marker":
                b[g.GISS_RECORD.itemsize:g.GISS_RECORD.itemsize + 4] = (5).to_bytes(4, "big")
            q.write_bytes(bytes(b))
            try:
                g.GissBinaryGrid(q, 1881 if bad == "first_year" else 1880)
            except ValueError:
                continue
            raise AssertionError(f"{bad}: not rejected")


def _syn_netcdf_grid(tmp):
    import test_synthetic as ts
    ts.write_gistemp(Path(tmp) / "syn.nc")
    return g.read_gistemp(Path(tmp) / "syn.nc", "tempanomaly")


def test_streaming_qc_matches_whole_grid_qc():
    """scan_grid / qc_range_target give the same flags as qc_neighbors / qc_range_cells."""
    with tempfile.TemporaryDirectory() as tmp:
        grid = _syn_netcdf_grid(tmp)
    cfg = g.Config(chunk_months=37)
    rng = np.random.default_rng(3)
    target = np.sort(rng.choice(grid.data[0].size, 4000, replace=False))
    scan = g.scan_grid(grid, target, cfg)
    _, nb_full = g.qc_neighbors(grid, cfg)
    _, rg_full = g.qc_range_cells(grid, cfg)
    nt = grid.n_time
    assert np.array_equal(scan["nb_flags"], nb_full.reshape(nt, -1)[:, target])
    rdf, rflags = g.qc_range_target(scan["X"], grid, target, cfg, block=1500)
    assert np.array_equal(rflags, rg_full.reshape(nt, -1)[:, target])
    assert len(rdf) == int(rflags.sum())
    assert np.array_equal(np.isnan(scan["X"]), np.isnan(grid.data.reshape(nt, -1)[:, target]))


def test_aggregate_pairs_matches_aggregate():
    """Streaming bincount aggregation = the v0.1 dense aggregation (values, coverage, flags)."""
    with tempfile.TemporaryDirectory() as tmp:
        grid = _syn_netcdf_grid(tmp)
    rng = np.random.default_rng(5)
    rows = []
    for u in range(6):
        cells = rng.choice(grid.data[0].size, 40, replace=False)
        rows.append(pd.DataFrame({"unit": u, "cell": np.sort(cells), "w": rng.uniform(0.1, 3, 40)}))
    w = pd.concat(rows, ignore_index=True)
    units = pd.DataFrame({"u": np.arange(6)})
    flags = rng.random(grid.data.shape) < 0.05
    for mvc in (0.0, 0.5):
        cfg = g.Config(min_valid_coverage=mvc if mvc else 0.5, chunk_months=50)
        cfg.min_valid_coverage = mvc
        old = g.aggregate(grid, units, w, "u", flags, cfg) if mvc else None
        target = np.unique(w.cell)
        nt = grid.n_time
        X = grid.data.reshape(nt, -1)[:, target]
        new = g.aggregate_pairs(X, flags.reshape(nt, -1)[:, target], w.unit.values,
                                np.searchsorted(target, w.cell.values), w.w.values, 6, cfg)
        if old is None:     # mvc = 0: compare with the old code at a tiny threshold
            cfg.min_valid_coverage = 1e-12
            old = g.aggregate(grid, units, w, "u", flags, cfg)
        assert np.array_equal(np.isnan(old["value"]), np.isnan(new["value"])), mvc
        assert np.nanmax(np.abs(old["value"] - new["value"])) < 1e-9
        assert np.abs(old["coverage"] - new["coverage"]).max() < 1e-12
        assert np.abs(old["flag_share"] - new["flag_share"]).max() < 1e-12


# =============================================================================
# Task 3: boundary source, border rule, latitude weights
# =============================================================================

def test_legacy_weights_equal_read_binary():
    """legacy_giss row weights = reproduce_giss_fao (read_binary.py) weights, row by row."""
    import math
    lat = -89.75 + 0.5 * np.arange(360)
    w = g.legacy_giss_row_weights(lat)
    ref = np.array([round(abs(math.cos(0.017453292 * (0.5 * i - 89.5))), 4) for i in range(360)])
    assert np.array_equal(w, ref)
    assert w[-1] == 0.0 and w[0] == 0.0087
    cfg = g.Config(lat_weights="legacy_giss")
    grid = type("G", (), {"lat": lat, "lon": -179.75 + 0.5 * np.arange(720)})()
    cw = g.cell_weights(grid, cfg)
    assert cw.shape == (259200,) and cw[260 * 720 + 5] == ref[260]


def _shp_units(tmp, feats, border_rule, lat_weights="exact_area", res=2.0):
    import test_synthetic as ts
    base = Path(tmp) / f"L_{border_rule}_{res}"
    ts.write_shapefile(base, feats)
    features, _ = g.read_boundaries(str(base.with_suffix(".shp")))
    lat = np.arange(-90 + res / 2, 90, res)
    lon = np.arange(-180 + res / 2, 180, res)
    grid = g.Grid(np.zeros((12, len(lat), len(lon)), "float32"), lat, lon,
                  np.repeat(2000, 12), np.arange(1, 13), 12, {})
    cfg = g.Config(border_rule=border_rule, lat_weights=lat_weights, levels=["admin0"])
    fw = g.compute_feature_weights(features, grid, cfg.subsample, cfg.weights_algorithm)
    return g.build_units(features, fw, grid, cfg)["admin0"], grid


def test_border_rules():
    """full_cell counts every touched cell in full; area_fraction weights by fraction."""
    import test_synthetic as ts
    with tempfile.TemporaryDirectory() as tmp:
        (ua, wa), grid = _shp_units(tmp, ts.FEATURES, "area_fraction")
        (uf, wf), _ = _shp_units(tmp, ts.FEATURES, "full_cell")
    ua, uf = ua.set_index("gaul0_code"), uf.set_index("gaul0_code")
    area = grid.cell_area_km2.ravel()
    # grid-aligned boxes (Alpha, Beta, Gamma main island, Epsilon): same cells; a vertex on
    # a cell edge does not pull in the neighbouring cell
    assert (uf.n_cells >= ua.n_cells).all()
    assert uf.loc[1, "n_cells"] == ua.loc[1, "n_cells"] and uf.loc[5, "n_cells"] == ua.loc[5, "n_cells"]
    assert np.allclose(ua.area_km2_on_grid, uf.area_km2_on_grid)
    # full_cell weight of each pair is the full cell weight
    assert np.allclose(wf.w.values, area[wf.cell.values])
    # triangle (Phi) on the 2-degree grid: 15 touched cells vs 12.5 cells of area
    assert 1.15 < uf.loc[6, "area_km2_full_cell"] / ua.loc[6, "area_km2_on_grid"] < 1.25
    assert abs(wf[wf.unit == 6].w.sum() - uf.loc[6, "area_km2_full_cell"]) < 1.0
    # area_fraction weights are fraction x cell area
    sub = wa[wa.unit == 6]
    assert np.allclose(sub.w.values, sub.frac.values * area[sub.cell.values])


def test_full_cell_catches_slivers_by_vertex():
    """A 0.001-degree sliver with a vertex in every cell: no sample point falls inside it,
    so area_fraction keeps a single fallback cell, but full_cell finds all 12 cells."""
    xs = np.arange(0.05, 6.0, 0.25)
    top = [(x, 0.301) for x in xs]
    ring = [(xs[0], 0.300)] + top + [(xs[-1], 0.300), (xs[0], 0.300)]
    feats = [(dict(iso3_code="SLV", gaul0_code=9, gaul0_name="Sliver", gaul1_code=91,
                   gaul1_name="S", continent="T"), [ring])]
    with tempfile.TemporaryDirectory() as tmp:
        (ua, _), _ = _shp_units(tmp, feats, "area_fraction", res=0.5)
        (uf, wf), _ = _shp_units(tmp, feats, "full_cell", res=0.5)
    assert ua.n_cells.iloc[0] == 1 and ua.weight_method.iloc[0] == "subgrid_fallback"
    assert uf.n_cells.iloc[0] == 12, uf.n_cells.iloc[0]


def write_synthetic_mask(path, seed=1):
    """Object array of lists of codes (the grid_data.npy layout), incl. shared and no-data codes."""
    rng = np.random.default_rng(seed)
    arr = np.empty(259200, dtype=object)
    for c in range(259200):
        arr[c] = [np.uint32(0)]
    def put(i0, i1, j0, j1, code):
        for i in range(i0, i1):
            for j in range(j0, j1):
                arr[i * 720 + j] = [x for x in arr[i * 720 + j] if x != 0] + [np.uint32(code)]
    put(250, 260, 100, 120, 1)          # Alpha
    put(255, 265, 118, 130, 2)          # Beta, sharing cells with Alpha
    put(300, 302, 600, 603, 3)          # Gamma
    put(358, 360, 0, 720, 4)            # polar row unit (legacy weight 0 in the top row)
    put(10, 11, 10, 11, 5)              # unit in a never-observed area
    for c in rng.choice(259200, 50, replace=False):
        arr[c] = list(arr[c]) + [np.uint32(2147483647)]       # no-data codes are ignored
    np.save(path, arr, allow_pickle=True)


def _run_workflow(tmp, **over):
    cfg = g.load_config(None, dict(data_dir=str(Path(tmp) / "data"), out_dir=str(Path(tmp) / "out"),
                                   make_maps=False, **over))
    return g.run(cfg)


def test_giss_mask_full_cell_legacy_reproduces_reproduce_script():
    """giss_mask + full_cell + legacy_giss monthly values = reproduce_giss_fao.country_months
    on a synthetic binary (to the 3-decimal rounding of the delivered files)."""
    import reproduce_giss_fao as rp
    with tempfile.TemporaryDirectory() as tmp:
        b, m = Path(tmp) / "syn.250", Path(tmp) / "mask.npy"
        synthetic_binary(b, n_months=48)
        write_synthetic_mask(m)
        rd = _run_workflow(tmp, gistemp_format="giss_binary", gistemp_file=str(b),
                           boundary_source="giss_mask", giss_mask_file=str(m),
                           border_rule="full_cell", lat_weights="legacy_giss",
                           output_start_year=1880, run_label="A_syn")
        long = pd.read_csv(rd / "temperature_change_admin0_long.csv")
        grid = rp.load_grid_data(m)
        cells, kidx, w, codes = rp.build_pairs(grid)
        ref = rp.country_months(b, cells, kidx, w, len(codes))
    mon = long[long.period_type == "month"]
    names = [p for p, _ in g.PERIODS][:12]
    for k, code in enumerate(codes):
        sub = mon[mon.gaul2015_code == code]
        mine = np.full(48, np.nan)
        t = (sub.year.values - 1880) * 12 + np.array([names.index(p) for p in sub.period], dtype=int)
        mine[t] = sub.value.values
        r = np.where(ref[k] == rp.BAD, np.nan, np.round(ref[k], 3))
        assert np.array_equal(np.isnan(mine), np.isnan(r)), code
        if np.isfinite(r).any():
            assert np.nanmax(np.abs(mine - r)) <= 1e-9, code
    assert set(codes) == {1, 2, 3, 4, 5}
    assert mon[mon.gaul2015_code == 5].empty            # no data at all -> no rows


# =============================================================================
# Task 4: period and completeness rules
# =============================================================================

FIXTURE_1883 = [9999, 9999, -1.789, 1.507, -0.581, 0.141, 9999, 0.334, 9999, -1.179, -1.546, -1.182]


def test_giss_period_rules_fixture():
    """Country 2, year 1883 (task brief): seasons 9999, -0.288, 0.237, -1.363; metANN -0.471."""
    cfg = g.Config()
    m = np.full((1, 24), np.nan)                           # 1882 all missing (prev. Dec missing)
    m[0, 12:] = [np.nan if v == 9999 else v for v in FIXTURE_1883]
    p = g.period_values_giss(m, cfg)[0, 1]
    seas, ann = p[12:16], p[16]
    assert np.isnan(seas[0]) and list(seas[1:]) == [-0.288, 0.237, -1.363], seas
    assert ann == -0.471, ann
    assert np.isnan(p[17])                                 # calendar year needs 12 months
    # strict rules (v0.1): only MAM (all 3 months present); no DJF/JJA/SON/met. year
    q = g.period_values(m, g.Config(period_rules="strict"))[0, 1]
    assert np.isnan(q[12]) and np.isnan(q[14]) and np.isnan(q[15]) and np.isnan(q[16])
    assert abs(q[13] - np.mean([-1.789, 1.507, -0.581])) < 1e-12


def test_giss_period_rules_reproduce_delivered_rows():
    """[real] Seasons and metANN recomputed from the delivered monthly values equal the
    delivered seasons and metANN, for every year of three countries (incl. country 2)."""
    need("GISS_OUTPUT")
    cfg = g.Config()
    for code in (2, 1, 231):
        p = Path(PATHS["GISS_OUTPUT"]) / f"{code}.csv"
        if not p.exists():
            continue
        t = pd.read_csv(p)
        months = t.iloc[:, 1:13].values.astype(float)
        months[months == 9999.0] = np.nan
        out = g.period_values_giss(months.reshape(1, -1), cfg)[0]
        ref = t.iloc[:, 13:18].values.astype(float)
        ref[ref == 9999.0] = np.nan
        mine = out[:, 12:17]
        assert np.array_equal(np.isnan(mine), np.isnan(ref)), code
        assert np.nanmax(np.abs(mine - ref)) == 0.0, (code, np.nanmax(np.abs(mine - ref)))
        if code == 2:
            r = t[t.YEAR == 1883].iloc[0]
            assert [r["M-A-M"], r["J-J-A"], r["S-O-N"], r["metANN"]] == [-0.288, 0.237, -1.363, -0.471]


def test_giss_period_coverage_and_flags():
    """Season coverage = mean over its 3 months (missing month = 0); flags: any month."""
    cov = np.full((1, 24), 1.0)
    cov[0, 12 + 3] = np.nan                                 # April of year 2 missing
    c = g.period_aux_giss(cov, "mean")[0, 1]
    assert abs(c[13] - 2 / 3) < 1e-12 and c[14] == 1.0 and abs(c[16] - 11 / 12) < 1e-12
    fl = np.zeros((1, 24))
    fl[0, 11] = 1                                           # December of year 1 flagged
    f = g.period_aux_giss(fl, "any")[0]
    assert f[1, 12] == 1 and f[0, 12] == 0 and f[0, 17] == 1 and f[1, 16] == 1


def test_unpublished_periods_masked():
    """Periods ending after the last published month are dropped (data through Aug)."""
    p = np.zeros((1, 2, 18))
    q = g.mask_unpublished(p, 12 + 8)                       # year 2 published to August
    names = [n for n, _ in g.PERIODS]
    for n in ("Aug", "DJF", "MAM", "JJA"):
        assert q[0, 1, names.index(n)] == 0, n
    for n in ("Sep", "SON", "Meteorological year", "Calendar year"):
        assert np.isnan(q[0, 1, names.index(n)]), n
    assert not np.isnan(q[0, 0]).any()


def test_default_coverage_is_any_data():
    """min_valid_coverage defaults to 0: a value whenever any cell has data."""
    assert g.Config().min_valid_coverage == 0.0 and g.Config().period_rules == "giss"
    X = np.array([[1.0, np.nan, np.nan, np.nan]], dtype="float32")
    agg = g.aggregate_pairs(X, np.zeros_like(X, bool), np.zeros(4, int), np.arange(4),
                            np.ones(4), 1, g.Config())
    assert agg["value"][0, 0] == 1.0 and agg["coverage"][0, 0] == 0.25
    agg = g.aggregate_pairs(X, np.zeros_like(X, bool), np.zeros(4, int), np.arange(4),
                            np.ones(4), 1, g.Config(min_valid_coverage=0.5))
    assert np.isnan(agg["value"][0, 0])


# =============================================================================
# Task 5: outputs
# =============================================================================

def test_coverage_tier():
    cfg = g.Config()
    t = g.coverage_tier(np.array([1.0, 0.8, 0.79, 0.5, 0.49, 0.0]), cfg)
    assert list(t) == ["full", "full", "moderate", "moderate", "limited", "limited"]
    t = g.coverage_tier(np.array([0.7]), g.Config(coverage_tier_full=0.6))
    assert list(t) == ["full"]


def test_giss_csv_writer_format():
    """Header, Python-float formatting, 9999.0 for missing, last full year, placeholders, zip."""
    import zipfile
    cfg = g.Config(giss_csv_key="gaul2015", giss_csv_placeholders=[0, 32])
    units = pd.DataFrame({"gaul2015_code": [7, 9]})
    p = np.full((2, 3, 18), np.nan)
    p[0, 0, :17] = [0.812, -3.774, 3.8564, 0.375, -0.62, 1, 2, 3, 4, 5, 6, 7, -1.481, 1.451, -0.425,
                    -1.151, -0.4024]
    p[0, 1, 0] = -0.0004                                     # rounds to -0.0
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / "giss_csv").mkdir()
        (Path(tmp) / "giss_csv" / "._7.csv").write_bytes(b"\x00\x05")   # macOS metadata: ignored
        info = g.write_giss_csvs(Path(tmp), units, "gaul2015_code", p, np.array([1880, 1881, 1882]),
                                 30, cfg)                        # 30 months: 2 full years
        lines = (Path(tmp) / "giss_csv" / "7.csv").read_text().split("\n")
        assert lines[0] == ",".join(g.GISS_CSV_COLUMNS)
        assert lines[1] == ("1880,0.812,-3.774,3.856,0.375,-0.62,1.0,2.0,3.0,4.0,5.0,6.0,7.0,"
                            "-1.481,1.451,-0.425,-1.151,-0.402")
        assert lines[2].startswith("1881,-0.0,9999.0,") and lines[3] == "" and len(lines) == 4
        allmiss = (Path(tmp) / "giss_csv" / "9.csv").read_text().split("\n")[1]
        assert allmiss == "1880," + ",".join(["9999.0"] * 17)
        assert (Path(tmp) / "giss_csv" / "0.csv").exists() and (Path(tmp) / "giss_csv" / "32.csv").exists()
        with zipfile.ZipFile(Path(tmp) / "data.zip") as z:
            assert sorted(z.namelist()) == ["0.csv", "32.csv", "7.csv", "9.csv"]
        assert info["years"] == [1880, 1881] and info["n_files"] == 4


def test_long_table_faostat_and_csv_names():
    """Workflow run with a crosswalk: faostat_code + coverage_tier in the long table,
    GISS files named by FAOSTAT code, GAUL code otherwise; crosswalk columns in units."""
    import test_synthetic as ts
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp) / "SYN_L1"
        ts.write_shapefile(base, ts.FEATURES)
        ts.write_gistemp(Path(tmp) / "syn.nc")
        cwp = Path(tmp) / "cw.csv"
        pd.DataFrame({"gaul2024_gaul0_code": [1, 2, 3], "faostat_code": [11, 22, pd.NA],
                      "faostat_rule": ["one_to_one"] * 3}).to_csv(cwp, index=False)
        rd = _run_workflow(tmp, boundaries=str(base.with_suffix(".shp")),
                           gistemp_file=str(Path(tmp) / "syn.nc"), run_label="out5",
                           crosswalk_csv=str(cwp), crosswalk_key="gaul2024_gaul0_code")
        long = pd.read_csv(rd / "temperature_change_admin0_long.csv")
        units = pd.read_csv(rd / "units_admin0.csv")
        files = sorted(f.name for f in (rd / "giss_csv").glob("*.csv"))
        assert (rd / "data.zip").exists()
    assert {"faostat_code", "coverage", "coverage_tier", "qc_flags"} <= set(long.columns)
    fs = long.groupby("gaul0_code").faostat_code.first()
    assert fs[1] == 11 and fs[2] == 22 and pd.isna(fs[3]) and pd.isna(fs[6])
    assert set(long.coverage_tier) <= {"full", "moderate", "limited"}
    a60 = long[(long.gaul0_code == 1) & (long.year == 1960) & (long.period == "Jan")]
    assert a60.coverage_tier.iloc[0] == "moderate"            # coverage 0.544
    assert "faostat_rule" in units and "11.csv" in files and "22.csv" in files
    assert "gaul0_code_3.csv" in files and "gaul0_code_6.csv" in files and len(files) == 6


# =============================================================================
# Task 7: QC additions
# =============================================================================

def _write_delivery(folder, tables):
    folder.mkdir(parents=True, exist_ok=True)
    for stem, rows in tables.items():
        df = pd.DataFrame(rows, columns=g.GISS_CSV_COLUMNS)
        df.to_csv(folder / f"{stem}.csv", index=False)
        (folder / f"._{stem}.csv").write_bytes(b"\x00\x05junk")      # macOS metadata: ignored


def test_revision_check_synthetic():
    """Revised (> threshold), appeared and disappeared values are reported; small ones not."""
    base = [[1990] + [0.1] * 17, [1991] + [0.2] * 17]
    cur = [r[:] for r in base]
    cur[0][1] = 0.35          # JAN 1990 +0.25 -> revised
    cur[1][17] = 0.25         # metANN 1991 +0.05 -> below threshold
    cur[1][5] = 9999.0        # APR 1991 disappeared
    prev2 = [r[:] for r in base]
    prev2[0][2] = 9999.0      # FEB 1990 appears in current
    with tempfile.TemporaryDirectory() as tmp:
        _write_delivery(Path(tmp) / "prev", {"1": prev2, "5": base})
        _write_delivery(Path(tmp) / "cur", {"1": cur, "7": base})
        r = g.revision_check(Path(tmp) / "cur", Path(tmp) / "prev", 0.1)
    v, s = r["values"], r["summary"]
    assert s["files_only_in_current"] == ["7"] and s["files_only_in_previous"] == ["5"]
    assert s["n_values_revised_gt_threshold"] == 1 and s["n_values_appeared"] == 1
    assert s["n_values_disappeared"] == 1
    rv = v[v.kind == "revised"].iloc[0]
    assert (rv.year, rv.column) == (1990, "JAN") and abs(rv.difference - 0.25) < 1e-9
    assert set(v.kind) == {"revised", "appeared", "disappeared"}
    assert s["largest"]["file"] == "1" and abs(s["largest"]["abs_diff"] - 0.25) < 1e-9


def test_revision_check_giss_deliveries():
    """[real] GISS's own 2025 vs 2024 deliveries: Aksai Chin (code 2) early-record annual
    values shifted by up to 0.94 degC (known example)."""
    need("GISS_OUTPUT_ZIP", "PREVIOUS_RUN")
    r = g.revision_check(PATHS["GISS_OUTPUT_ZIP"], PATHS["PREVIOUS_RUN"], 0.1)
    by = r["by_unit"].set_index("file")
    assert 0.93 <= by.loc["2", "max_abs_diff_metANN"] <= 0.95, by.loc["2", "max_abs_diff_metANN"]
    assert r["summary"]["n_files_current"] == 277


def test_revision_check_in_workflow():
    """run() compares its GISS-format output with revision_previous and reports it."""
    import shutil
    import test_synthetic as ts
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp) / "SYN_L1"
        ts.write_shapefile(base, ts.FEATURES)
        ts.write_gistemp(Path(tmp) / "syn.nc")
        common = dict(boundaries=str(base.with_suffix(".shp")), gistemp_file=str(Path(tmp) / "syn.nc"),
                      giss_csv_key="gaul2024")
        rd = _run_workflow(tmp, run_label="first", **common)
        prev = Path(tmp) / "prev"
        shutil.copytree(rd / "giss_csv", prev)
        t = pd.read_csv(prev / "1.csv")
        t.loc[t.YEAR == 2000, "JUL"] += 0.5
        t.to_csv(prev / "1.csv", index=False)
        rd2 = _run_workflow(tmp, run_label="second", revision_previous=str(prev), **common)
        v = pd.read_csv(rd2 / "qc_revisions.csv")
        rep = (rd2 / "qc_report.md").read_text()
    assert len(v) == 1 and v.file.iloc[0] == 1 and v.year.iloc[0] == 2000 and v.column.iloc[0] == "JUL"
    assert abs(v.difference.iloc[0] + 0.5) < 1e-6
    assert "revised by more than the threshold: **1**" in rep


def test_scaled_neighbour_threshold():
    """scaled_std stops over-flagging a highly variable region but still catches a spike in
    a stable region."""
    rng = np.random.default_rng(11)
    nt, nlat, nlon = 480, 30, 60
    d = (0.2 * rng.normal(size=(nt, nlat, nlon))).astype("float32")
    d[:, 20:, :] *= 15                                   # 'Arctic': sd 3 degC, independent cells
    d[100, 5, 5] += 3.0                                  # spike in the stable region
    lat = np.linspace(-90 + 3, 90 - 3, nlat)
    lon = np.linspace(-180 + 3, 180 - 3, nlon)
    grid = g.Grid(d, lat, lon, np.repeat(np.arange(1980, 2020), 12), np.tile(np.arange(1, 13), 40), nt, {})
    target = np.arange(nlat * nlon)
    fixed = g.scan_grid(grid, target, g.Config(chunk_months=100))
    scaled = g.scan_grid(grid, target, g.Config(chunk_months=100, qc_neighbor_threshold_mode="scaled_std"))
    arctic = (target // nlon) >= 21
    nf, ns = fixed["nb_flags"][:, arctic].mean(), scaled["nb_flags"][:, arctic].mean()
    assert nf > 0.2 and ns < 0.05, (nf, ns)
    k = 5 * nlon + 5
    assert fixed["nb_flags"][100, k] and scaled["nb_flags"][100, k]
    th = g.neighbour_thresholds(grid, target, g.Config(qc_neighbor_threshold_mode="scaled_std"))
    assert th.shape == (12, nlat * nlon) and 0.4 < np.median(th[:, k]) < 0.8      # 3 x ~0.2
    assert "threshold_c" in scaled["nb_df"]


# =============================================================================
# Task 8: configuration A end to end, auto format, validation
# =============================================================================

def test_configuration_A_equals_reproduce_with_real_mask():
    """[real] Configuration A on a synthetic binary with the REAL MASK writes GISS-format
    files byte-identical to what reproduce_giss_fao.py writes for the same inputs."""
    import csv
    import reproduce_giss_fao as rp
    need("MASK")
    with tempfile.TemporaryDirectory() as tmp:
        b = Path(tmp) / "syn.250"
        synthetic_binary(b, n_months=48, seed=7)
        rd = _run_workflow(tmp, gistemp_format="giss_binary", gistemp_file=str(b),
                           boundary_source="giss_mask", giss_mask_file=PATHS["MASK"],
                           border_rule="full_cell", lat_weights="legacy_giss", period_rules="giss",
                           giss_csv_key="gaul2015", output_start_year=1880, run_label="A_real_mask")
        grid = rp.load_grid_data(PATHS["MASK"])
        cells, kidx, w, codes = rp.build_pairs(grid)
        monthly = rp.country_months(b, cells, kidx, w, len(codes))
        ref = Path(tmp) / "ref"
        ref.mkdir()
        for i, code in enumerate(codes):          # as reproduce_giss_fao.py --out does
            with open(ref / f"{code}.csv", "w", newline="") as f:
                wr = csv.writer(f, lineterminator="\n")
                wr.writerow(rp.COLS)
                for y, r in enumerate(rp.giss_table(monthly[i])):
                    wr.writerow([str(1880 + y)] + r)
        mine = sorted(f.name for f in (rd / "giss_csv").glob("*.csv"))
        theirs = sorted(f.name for f in ref.glob("*.csv"))
        assert mine == theirs and len(mine) == 275
        diff = [n for n in mine if (rd / "giss_csv" / n).read_bytes() != (ref / n).read_bytes()]
        assert not diff, diff[:5]


def test_gistemp_format_auto():
    with tempfile.TemporaryDirectory() as tmp:
        b = Path(tmp) / "syn.250"
        synthetic_binary(b, n_months=2)
        nc = Path(tmp) / "x.nc"
        nc.write_bytes(b"CDF\x01" + b"\x00" * 100)
        assert g.load_config(None, {"gistemp_file": str(b)}).gistemp_format == "giss_binary"
        assert g.load_config(None, {"gistemp_file": str(nc)}).gistemp_format == "netcdf"
        assert g.load_config(None, {}).gistemp_format == "netcdf"


def test_config_validation():
    """Inconsistent settings fail early with a clear message."""
    bad = [dict(boundary_source="giss_mask", giss_mask_file="x.npy"),            # area_fraction
           dict(boundary_source="giss_mask", border_rule="full_cell"),           # no mask file
           dict(gistemp_format="giss_binary"),                                    # no file
           dict(border_rule="half_cell"), dict(lat_weights="cosine"), dict(period_rules="loose"),
           dict(giss_csv_key="iso3"), dict(min_valid_coverage=1.5),
           dict(coverage_tier_full=0.4, coverage_tier_moderate=0.6)]
    for over in bad:
        try:
            g.load_config(None, over)
        except ValueError:
            continue
        raise AssertionError(f"accepted {over}")
    cfg = g.load_config(None, dict(boundary_source="giss_mask", giss_mask_file="x.npy",
                                   border_rule="full_cell"))
    assert cfg.admin0_code_field == "gaul2015_code" and cfg.iso3_field is None


# =============================================================================
# Runner
# =============================================================================

def main():
    tests = [(n, f) for n, f in globals().items() if n.startswith("test_") and callable(f)]
    n_fail = n_skip = 0
    for name, fn in tests:
        try:
            fn()
            print(f"PASS  {name}")
        except Skip as s:
            n_skip += 1
            print(f"SKIP  {name}  ({s})")
        except Exception:
            n_fail += 1
            print(f"FAIL  {name}\n{traceback.format_exc()}")
    print(f"{len(tests) - n_fail - n_skip}/{len(tests)} passed, {n_skip} skipped, {n_fail} failed")
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
