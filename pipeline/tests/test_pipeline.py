#!/usr/bin/env python3
"""
Tests of the v0.2 pipeline features: scanline weights, GISS binary reader, streaming QC and
aggregation, border rules, boundary sources, latitude weights, GISS period rules, outputs,
revision check, scaled neighbour threshold, configuration A, config validation.

Synthetic tests always run. Tests marked [real] use real input files whose paths are read from
config_paths.json (in this folder or its parent folder); they are skipped, not failed, when the
file or the paths are absent.

Usage:  python tests/test_pipeline.py      (or: python -m pytest tests/test_pipeline.py)
"""
import json
import sys
import tempfile
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]          # the pipeline folder
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))
import gistemp_to_gaul as g  # noqa: E402


def _load_paths() -> dict:
    for p in (ROOT / "config_paths.json", ROOT.parent / "config_paths.json"):
        if p.exists():
            return json.loads(p.read_text())
    return {}


PATHS = _load_paths()


try:                                    # under pytest, [real] tests are reported as skipped
    import pytest
    Skip = pytest.skip.Exception
except ImportError:
    class Skip(Exception):
        pass


def need(*keys):
    for k in keys:
        if k not in PATHS or not Path(PATHS[k]).exists():
            raise Skip(f"{k} not found")


# =============================================================================
# Geometry: scanline rasteriser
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
    """With the v0.1 rules (fixed margin and threshold, adjacent neighbours), scan_grid /
    qc_range_target give the same flags as the whole-grid qc_neighbors / qc_range_cells."""
    with tempfile.TemporaryDirectory() as tmp:
        grid = _syn_netcdf_grid(tmp)
    cfg = g.Config(chunk_months=37, qc_range_method="record", qc_range_margin_mode="fixed", qc_neighbor_check=True,
                   qc_neighbor_threshold_mode="fixed", qc_neighbor_distance_km=0)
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
    base = dict(data_dir=str(Path(tmp) / "data"), out_dir=str(Path(tmp) / "out"), make_maps=False)
    cfg = g.load_config(None, {**base, **over})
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
    assert "Not run (`qc_neighbor_check` is false" in rep       # neighbour check off by default


def _qc_grid(seed=11, nt=480, nlat=30, nlon=60):
    rng = np.random.default_rng(seed)
    d = (0.2 * rng.normal(size=(nt, nlat, nlon))).astype("float32")
    d[:, 20:, :] *= 15                                   # 'Arctic': sd 3 degC, independent cells
    d[100, 5, 5] += 3.0                                  # spike in the stable region
    lat = np.linspace(-90 + 3, 90 - 3, nlat)
    lon = np.linspace(-180 + 3, 180 - 3, nlon)
    years = np.repeat(np.arange(1980, 1980 + nt // 12), 12)
    return g.Grid(d, lat, lon, years, np.tile(np.arange(1, 13), nt // 12), nt, {}), rng


def test_neighbour_threshold_modes():
    """difference_std and anomaly_std stop over-flagging a highly variable region and still
    catch a spike in a stable one; difference_std thresholds are k x std(cell - median)."""
    grid, _ = _qc_grid()
    nlat, nlon = 30, 60
    target = np.arange(nlat * nlon)
    base = dict(chunk_months=100, qc_neighbor_distance_km=0, qc_neighbor_check=True)
    fixed = g.scan_grid(grid, target, g.Config(qc_neighbor_threshold_mode="fixed", **base))
    diff = g.scan_grid(grid, target, g.Config(**base))                       # default: difference_std, k 8
    anom = g.scan_grid(grid, target, g.Config(qc_neighbor_threshold_mode="anomaly_std", qc_neighbor_k=3, **base))
    arctic = (target // nlon) >= 21
    nf = fixed["nb_flags"][:, arctic].mean()
    assert nf > 0.2 and diff["nb_flags"][:, arctic].mean() < 0.01 and anom["nb_flags"][:, arctic].mean() < 0.05
    k = 5 * nlon + 5
    assert fixed["nb_flags"][100, k] and diff["nb_flags"][100, k] and anom["nb_flags"][100, k]
    # thresholds: k x the leave-one-out std of (cell - neighbour median) per calendar month
    X = grid.data.reshape(grid.n_time, -1)
    nbi = g.neighbour_index(target, nlat, nlon)
    med = np.median(X[:, nbi], axis=2)                   # no missing data in this grid
    th = g.neighbour_thresholds(X, X - med, grid.months, g.Config())
    t, c = 100, k                                        # May 1988 at the spike cell
    others = (X - med)[np.flatnonzero((grid.months == grid.months[t]) & (np.arange(grid.n_time) != t)), c]
    assert abs(th[t, c] - 8 * np.std(others, ddof=1)) < 1e-4
    assert th[t, c] < 3.0                                 # the spike does not raise its own threshold
    assert "threshold_c" in diff["nb_df"] and len(diff["nb_df"]) == int(diff["nb_flags"].sum())


def test_neighbour_check_off_by_default():
    """The neighbour check is optional and off by default: no flags, no table rows, and the
    same values and range flags as with the check on."""
    assert g.Config().qc_neighbor_check is False
    grid, _ = _qc_grid()
    target = np.arange(30 * 60)
    off = g.scan_grid(grid, target, g.Config(chunk_months=100))
    on = g.scan_grid(grid, target, g.Config(chunk_months=100, qc_neighbor_check=True))
    assert not off["nb_flags"].any() and len(off["nb_df"]) == 0 and on["nb_flags"].any()
    assert np.array_equal(off["X"], on["X"], equal_nan=True)
    assert off["structure"]["neighbour_check"] is False
    assert "neighbour_step_cells_north_south" not in off["structure"]


def test_neighbour_distance_steps():
    """Neighbours ~250 km away: 4 rows on the 0.5-degree grid, more columns toward the poles;
    0 km = the adjacent cells; indices wrap in longitude and stop at the poles."""
    lat = np.array([0.25, 45.25, 60.25, 70.25, 89.75])
    si, sj = g.neighbour_steps(lat, 0.5, 0.5, 250)
    assert list(si) == [4] * 5 and list(sj[:4]) == [4, 6, 9, 13] and sj[4] == 360
    si0, sj0 = g.neighbour_steps(lat, 0.5, 0.5, 0)
    assert list(si0) == [1] * 5 and list(sj0) == [1] * 5
    si2, sj2 = g.neighbour_steps(np.array([1.0]), 2.0, 2.0, 250)      # 2-degree grid: adjacent
    assert si2[0] == 1 and sj2[0] == 1
    cell = np.array([180 * 720 + 718])                    # 0.25N, 179.25E
    idx = g.neighbour_index(cell, 360, 720, np.array([4]), np.array([4]))[0]
    assert 184 * 720 + 2 in idx and 176 * 720 + 714 in idx            # wraps across 180
    top = np.array([358 * 720 + 10])
    assert (g.neighbour_index(top, 360, 720, np.array([4]), np.array([4]))[0] == -1).sum() == 3


def _regional_test_data(seed=8, ny=100):
    """20 x 20 cells of 0.5 degree (40-50N, 0-10E) sharing a regional signal that warms by
    3 degC over the last 30 years; cell 0 warms 1 degC more than its region; two planted errors
    at the very start and the very end of the record."""
    rng = np.random.default_rng(seed)
    lat = np.repeat(40.25 + 0.5 * np.arange(20), 20)
    lon = np.tile(0.25 + 0.5 * np.arange(20), 20)
    n = len(lat)
    years = np.repeat(np.arange(1900, 1900 + ny), 12)
    trend = np.repeat(np.where(np.arange(ny) < ny - 30, 0.0, (np.arange(ny) - (ny - 30)) * 0.1), 12)
    region = 1.5 * rng.normal(size=ny * 12) + trend
    X = (region[:, None] + 0.3 * rng.normal(size=(ny * 12, n)) + rng.normal(size=n)[None, :]).astype("float32")
    X[:, 0] += np.linspace(0, 1, ny * 12).astype("float32")              # drifting cell
    X[0 * 12 + 2, 7] += 2.5                                             # March of the first year
    X[(ny - 1) * 12 + 9, 123] -= 2.5                                    # October of the last year
    cells = ((lat + 89.75) / 0.5).astype(int) * 720 + ((lon + 179.75) / 0.5).astype(int)
    order = np.argsort(cells)
    grid = type("G", (), {"years": years, "lat": -89.75 + 0.5 * np.arange(360),
                          "lon": -179.75 + 0.5 * np.arange(720)})()
    return X[:, order], cells[order], grid, order


def test_range_regional_drift():
    """Default range check: errors at the very start and end of the record are flagged, while
    the shared regional swings, the warming and a cell that warms faster than its region are not.
    The regional reference leaves the cell itself out."""
    X, target, grid, order = _regional_test_data()
    pos = {c: k for k, c in enumerate(order)}
    df, f = g.qc_range_target(X, grid, target, g.Config())
    assert g.Config().qc_range_method == "regional_drift"
    assert f[2, pos[7]] and f[99 * 12 + 9, pos[123]]
    assert f.sum() <= 3, f.sum()                                        # nothing else (beyond chance)
    assert not f[:, pos[0]].any()                                       # drifting cell is fine
    assert set(df.columns) >= {"regional_mean", "expected", "departure_c", "z_score", "direction"}
    assert set(df.direction) <= {"above_expected", "below_expected"}
    # reference = mean of the OTHER cells in the 3 x 3 block of 5-degree boxes (all 400 cells here)
    bi, bj, nbi, nbj = g.region_boxes(grid.lat[target // 720], grid.lon[target % 720], 5.0)
    R = g.regional_reference(X[:12].astype(float), bi, bj, nbi, nbj, g.Config())
    assert np.allclose(R[0, 5], (X[0].astype(float).sum() - X[0, 5]) / 399, atol=1e-9)


def test_range_regional_drift_countries():
    """Country series are compared with the land around the country (its own cells left out)."""
    X, target, grid, order = _regional_test_data()
    pos = {c: k for k, c in enumerate(order)}
    a = [pos[c] for c in range(200)]                                    # unit 0: southern half
    b = [pos[c] for c in range(200, 400)]                               # unit 1: northern half
    pu = np.array([0] * 200 + [1] * 200)
    pt = np.array(a + b)
    ref = g.unit_regional_reference(X, grid, target, pu, pt, 2, g.Config())
    assert np.allclose(ref[0, 0], X[0, b].astype(float).mean(), atol=1e-6)   # unit 0's reference = unit 1
    val = np.stack([X[:, a].mean(axis=1), X[:, b].mean(axis=1)]).astype(float)
    val[0, 50 * 12 + 4] += 2.0                                          # bad country month
    cfg = g.Config(period_rules="strict")
    pv, pr = g.period_values(val, cfg), g.period_values(ref, cfg)
    u = g.qc_unit_range(pv, cfg, np.arange(1900, 2000), pr)
    assert u[0, 50, 4]                                                  # May 1950 ...
    ui, yi, _ = np.nonzero(u)                                           # ... and the season / years
    assert (ui == 0).all() and (yi == 50).all()                         # containing it, nothing else


def test_range_detrended_outlier():
    """Default range check: after removing a strong warming trend with the leave-one-out running
    mean, planted errors are flagged (early and late, warm and cold) but the warm recent years
    are not; the record rule without detrending flags the warming instead."""
    rng = np.random.default_rng(4)
    ny = 120
    years = np.repeat(np.arange(1900, 1900 + ny), 12)
    trend = np.where(np.arange(ny) < 70, 0.0, (np.arange(ny) - 70) * 0.06)      # flat, then +3 degC
    X = np.zeros((ny * 12, 3), dtype="float32")
    for c in range(3):
        X[:, c] = 0.4 * rng.normal(size=ny * 12) + np.repeat(trend, 12)
    X[(10 * 12) + 6, 0] += 2.5                       # July 1910, warm error
    X[(115 * 12) + 1, 1] -= 2.5                      # February 2015, cold error
    grid = type("G", (), {"years": years, "lat": np.full(3, 0.25), "lon": np.array([0.25, 0.75, 1.25])})()
    target = np.arange(3)
    df, f = g.qc_range_target(X, grid, target, g.Config(qc_range_method="detrended_outlier"))
    assert f[10 * 12 + 6, 0] and f[115 * 12 + 1, 1]
    assert f.sum() <= 4, f.sum()                     # nothing else (beyond chance)
    assert set(df.columns) >= {"expected", "departure_c", "z_score", "direction"}
    row = df[(df.year == 1910) & (df.month == 7)].iloc[0]
    assert row.direction == "above_expected" and row.z_score > 4
    # expected value = mean of the other years of that month within +/- 15 years
    jul = X[6::12, 0].astype(float)
    assert abs(row.expected - np.mean(np.delete(jul[0:26], 10))) < 1e-3
    # without detrending: the v0.1 record rule (fixed 0.5 degC) flags mostly recent warm years,
    # and the v0.3 record rule (1.5 x std, inflated by the trend) misses both planted errors
    _, fr = g.qc_range_target(X, grid, target, g.Config(qc_range_method="record", qc_range_margin_mode="fixed"))
    yrs = years[np.nonzero(fr)[0]]
    assert (yrs >= 1990).mean() > 0.5
    _, fs = g.qc_range_target(X, grid, target, g.Config(qc_range_method="record"))
    assert not fs[10 * 12 + 6, 0] and not fs[115 * 12 + 1, 1]
    # country series use the same rule
    p = X.reshape(ny, 12, 3).transpose(2, 0, 1)
    u = g.qc_unit_range(p, g.Config(qc_range_method="detrended_outlier"), np.arange(1900, 1900 + ny))
    assert u[0, 10, 6] and u[1, 115, 1]
    u2 = g.qc_unit_range(p, g.Config(qc_range_method="detrended_outlier", qc_range_from_year=2000), np.arange(1900, 1900 + ny))
    assert not u2[:, :100].any() and u2[1, 115, 1]


def test_range_margin_scaled_and_from_year():
    """Record rule (qc_range_method = record), scaled_std margin: the same 0.8 degC record gap is flagged in a stable cell but not in
    a variable one; qc_range_from_year restricts flags to recent years (cells and units)."""
    rng = np.random.default_rng(2)
    ny = 60
    X = np.zeros((ny * 12, 2), dtype="float32")
    X[:, 0] = 0.1 * rng.normal(size=ny * 12)              # stable cell
    X[:, 1] = 2.0 * rng.normal(size=ny * 12)              # variable cell
    for c in (0, 1):                                      # July: record 0.8 above all others
        jul = X[6::12, c]
        jul[40] = np.nanmax(np.delete(jul, 40)) + 0.8
        X[6::12, c] = jul
    years = np.repeat(np.arange(1900, 1900 + ny), 12)
    grid = type("G", (), {"years": years, "lat": np.array([0.25, 0.25]), "lon": np.array([0.25, 0.75])})()
    target = np.array([0, 1])
    _, ff = g.qc_range_target(X, grid, target, g.Config(qc_range_method="record", qc_range_margin_mode="fixed"))
    df, fs = g.qc_range_target(X, grid, target, g.Config(qc_range_method="record"))
    t = 40 * 12 + 6
    assert ff[t, 0] and ff[t, 1]                          # fixed 0.5: both flagged
    assert fs[t, 0] and not fs[t, 1]                      # 1.5 x std: only the stable cell
    assert "margin_c" in df and (df.margin_c > 0).all()
    _, fr = g.qc_range_target(X, grid, target, g.Config(qc_range_method="record", qc_range_margin_mode="fixed", qc_range_from_year=1950))
    assert not fr[t].any() and not fr[:50 * 12].any() and fr.sum() <= ff.sum()
    p = X.reshape(ny, 12, 2).transpose(2, 0, 1)           # (unit, year, period) analogue
    u = g.qc_unit_range(p, g.Config(qc_range_method="record"), np.arange(1900, 1900 + ny))
    assert u[0, 40, 6] and not u[1, 40, 6]
    u2 = g.qc_unit_range(p, g.Config(qc_range_method="record", qc_range_from_year=1950), np.arange(1900, 1900 + ny))
    assert not u2[:, :50].any()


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
# New records report
# =============================================================================

def test_find_records():
    """Record = beats every earlier year (ties do not count), with >= records_min_years earlier
    years; previous record value, year and margin are reported."""
    ny = 60
    years = np.arange(1966, 1966 + ny)
    p = np.zeros((3, ny, 18))
    p[0, :, :] = 0.0
    p[0, 20, 0] = 1.0                         # Jan 1986: high, but only 20 earlier years -> not a record
    p[0, 40, 0] = 1.5                         # Jan 2006: record (40 earlier years)
    p[0, 59, 0] = 1.8                         # Jan 2025: record, previous 1.5 in 2006
    p[0, 59, 16] = 0.7                        # Meteorological year 2025: record
    p[1, :, :] = 0.0
    p[1, 59, 1] = 0.0                         # Feb 2025 ties the earlier values -> not a record
    p[1, 59, 2] = -2.0                        # Mar 2025: record low
    p[2, :, :] = np.nan                       # no data -> nothing
    cfg = g.Config()
    r = g.find_records(p, cfg)
    assert not r["high"][0, 20, 0] and r["high"][0, 40, 0] and r["high"][0, 59, 0]
    assert not r["high"][1, 59, 1] and r["low"][1, 59, 2] and not r["high"][2].any()
    units = pd.DataFrame({"gaul0_code": [1, 2, 3], "gaul0_name": ["A", "B", "C"],
                          "faostat_code": pd.array([11, pd.NA, 33], dtype="Int64")})
    rec, by, y = g.records_tables(units, "gaul0_code", p, years, cfg)
    assert y == 2025 and set(rec.year) == {2025}
    jan = rec[(rec.gaul0_code == 1) & (rec.period == "Jan")].iloc[0]
    assert (jan.record, jan.value, jan.previous_record, jan.previous_record_year) == ("high", 1.8, 1.5, 2006)
    assert abs(jan.margin_c - 0.3) < 1e-9 and jan.n_earlier_years == 59 and jan.faostat_code == 11
    assert ((rec.gaul0_code == 1) & (rec.period == "Meteorological year")).sum() == 1
    assert ((rec.gaul0_code == 2) & (rec.period == "Mar") & (rec.record == "low")).sum() == 1
    row = by[by.year == 2025].iloc[0]
    assert row.annual_record_highs == 1 and row.monthly_record_lows == 1 and row.units_with_a_monthly_record_high == 1
    assert by[by.year == 2006].monthly_record_highs.iloc[0] == 1
    rec2, _, y2 = g.records_tables(units, "gaul0_code", p, years, g.Config(records_from_year=2000, records_lows=False))
    assert y2 == 2000 and set(rec2.year) == {2006, 2025} and (rec2.record == "high").all()


def test_records_in_workflow():
    """A workflow run writes the records tables and a QC report section."""
    import test_synthetic as ts
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp) / "SYN_L1"
        ts.write_shapefile(base, ts.FEATURES)
        ts.write_gistemp(Path(tmp) / "syn.nc")
        rd = _run_workflow(tmp, boundaries=str(base.with_suffix(".shp")),
                           gistemp_file=str(Path(tmp) / "syn.nc"), run_label="rec", make_maps=True)
        rec = pd.read_csv(rd / "records_admin0.csv")
        by = pd.read_csv(rd / "records_by_year_admin0.csv")
        rep = (rd / "qc_report.md").read_text()
        maps = sorted(f.name for f in rd.glob("map_records_*.png"))
    assert {"year", "period", "record", "value", "previous_record", "previous_record_year",
            "margin_c", "n_earlier_years", "faostat_code"} <= set(rec.columns)
    assert (rec.year == 2025).all() and (rec.n_earlier_years >= 30).all()
    assert (rec.margin_c > 0).all() and len(by) > 100
    assert "## 9. New records" in rep and maps == ["map_records_2025.png"]


# =============================================================================
# FAOSTAT code overrides
# =============================================================================

def _override_units():
    return pd.DataFrame({"gaul0_code": [1, 2, 3, 4], "gaul0_name": ["A", "B", "C", "D"],
                         "faostat_code": pd.array([11, 22, pd.NA, 44], dtype="Int64")})


def test_faostat_overrides():
    """Override rows replace, remove or add codes; comments are ignored; the source and note of
    every code are recorded; a code used twice is reported."""
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / "ov.csv"
        f.write_text("# FAO decisions\n# lines with # are ignored\n"
                     "gaul2024_gaul0_code,gaul2024_name,faostat_code,note\n"
                     "2,B,299,FAO 2026-12: use the new code\n"
                     "4,D,,no FAOSTAT series\n"
                     "3,C,11,same as A by mistake\n")
        cfg = g.Config(faostat_overrides_csv=str(f))
        u, info = g.apply_faostat_overrides(_override_units(), "gaul0_code", cfg)
        assert list(u.faostat_code.astype("object").where(u.faostat_code.notna(), None)) == [11, 299, 11, None]
        assert list(u.faostat_source) == ["crosswalk", "override", "override", "override"]
        assert u.faostat_note.iloc[1] == "FAO 2026-12: use the new code"
        assert info["applied"] == 3 and info["duplicate_faostat_codes"] == [11]
        assert {"gaul2024_gaul0_code": 2, "name": "B", "from": 22, "to": 299} in info["changes"]
        # header-only file: nothing changes
        f.write_text("gaul2024_gaul0_code,gaul2024_name,faostat_code,note\n")
        u2, info2 = g.apply_faostat_overrides(_override_units(), "gaul0_code", cfg)
        assert info2["applied"] == 0 and list(u2.faostat_source) == ["crosswalk"] * 2 + [""] + ["crosswalk"]
        # GISS-mask runs (GAUL 2015 units) are not touched
        u3, info3 = g.apply_faostat_overrides(_override_units(), "gaul0_code",
                                              g.Config(faostat_overrides_csv=str(f), boundary_source="giss_mask",
                                                       giss_mask_file="x", border_rule="full_cell"))
        assert info3["applied"] == 0


def test_faostat_overrides_reject_mistakes():
    """Unknown or repeated GAUL codes, a missing column and a non-numeric code are refused."""
    bad = {"unknown": "gaul2024_gaul0_code,faostat_code\n9,99\n",
           "repeated": "gaul2024_gaul0_code,faostat_code\n2,5\n2,6\n",
           "column": "gaul2024_code,faostat_code\n2,5\n",
           "text": "gaul2024_gaul0_code,faostat_code\n2,Palestine\n"}
    with tempfile.TemporaryDirectory() as tmp:
        for name, text in bad.items():
            f = Path(tmp) / f"{name}.csv"
            f.write_text(text)
            try:
                g.apply_faostat_overrides(_override_units(), "gaul0_code", g.Config(faostat_overrides_csv=str(f)))
            except ValueError:
                continue
            raise AssertionError(f"{name}: not refused")


def test_faostat_overrides_in_workflow():
    """A run with a crosswalk and overrides names the GISS-format files by the overridden codes
    and reports the overrides in the QC report and provenance."""
    import json
    import test_synthetic as ts
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp) / "SYN_L1"
        ts.write_shapefile(base, ts.FEATURES)
        ts.write_gistemp(Path(tmp) / "syn.nc")
        cwp, ovp = Path(tmp) / "cw.csv", Path(tmp) / "ov.csv"
        pd.DataFrame({"gaul2024_gaul0_code": [1, 2, 3], "faostat_code": [11, 22, pd.NA]}).to_csv(cwp, index=False)
        ovp.write_text("gaul2024_gaul0_code,faostat_code,note\n2,222,changed\n3,33,added\n")
        rd = _run_workflow(tmp, boundaries=str(base.with_suffix(".shp")), gistemp_file=str(Path(tmp) / "syn.nc"),
                           run_label="ov", crosswalk_csv=str(cwp), crosswalk_key="gaul2024_gaul0_code",
                           faostat_overrides_csv=str(ovp))
        files = sorted(f.name for f in (rd / "giss_csv").glob("*.csv"))
        units = pd.read_csv(rd / "units_admin0.csv").set_index("gaul0_code")
        long = pd.read_csv(rd / "temperature_change_admin0_long.csv")
        rep = (rd / "qc_report.md").read_text()
        prov = json.loads((rd / "provenance.json").read_text())
    assert "222.csv" in files and "33.csv" in files and "22.csv" not in files and "11.csv" in files
    assert units.loc[2, "faostat_source"] == "override" and units.loc[1, "faostat_source"] == "crosswalk"
    assert set(long[long.gaul0_code == 3].faostat_code) == {33}
    assert "overrides `ov.csv` (2 applied" in rep and prov["faostat_overrides"]["applied"] == 2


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
