#!/usr/bin/env python3
"""
Tests of the comparison tools (crosswalk.py). The pipeline itself is tested in
pipeline/tests/. [real] tests need reports/ produced by crosswalk.py.

Usage:  python tests/test_comparison.py    (or: python -m pytest tests/test_comparison.py)
"""
import sys
import tempfile
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]          # the project folder
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipeline"))
import gistemp_to_gaul as g  # noqa: E402

try:
    import pytest
    Skip = pytest.skip.Exception
except ImportError:
    class Skip(Exception):
        pass


# =============================================================================
# Crosswalk
# =============================================================================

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
# Master configuration
# =============================================================================

def test_master_config_writes_valid_configs():
    """configure.py: common < run settings, {PATH} placeholders resolved, every file valid,
    '_' notes ignored by the pipeline, reconcile.py uses the same runs."""
    import json
    import configure
    import reconcile
    master = configure.load_master()
    files = configure.expected_files(master)
    for name in ("pipeline/configs/prototype.json", "pipeline/configs/giss_setup.json",
                 "configs/A.json", "configs/B.json", "configs/C.json", "configs/C_legacy.json",
                 "configs/C_2deg.json", "config_paths.json"):
        assert name in files, name
    proto = files["pipeline/configs/prototype.json"]
    assert proto["gistemp_file"] == master["paths"]["BINARY"]               # placeholder resolved
    assert proto["qc_range_method"] == master["common"]["qc_range_method"]  # from common
    assert files["configs/C_2deg.json"]["gistemp_format"] == "netcdf"       # run overrides common
    assert not any("{" in str(v) for d in files.values() for v in d.values())
    with tempfile.TemporaryDirectory() as tmp:                              # '_' keys are notes
        q = Path(tmp) / "c.json"
        q.write_text(json.dumps(files["configs/A.json"]))
        cfg = g.load_config(str(q), {})
        assert cfg.boundary_source == "giss_mask" and cfg.qc_neighbor_check is False
    rec = reconcile.configurations(configure.MASTER)
    assert set(rec) == {"A", "B", "C", "C_legacy", "C_2deg"}
    assert {k: v for k, v in files["configs/A.json"].items() if not k.startswith("_")} == rec["A"]
    # FAO's overrides apply to the GAUL 2024 runs, not to the GISS-mask runs
    for name in ("pipeline/configs/prototype.json", "configs/B.json", "configs/C.json"):
        assert files[name]["faostat_overrides_csv"].endswith("faostat_overrides.csv"), name
    for name in ("pipeline/configs/giss_setup.json", "configs/A.json"):
        assert "faostat_overrides_csv" not in files[name], name
    ov = pd.read_csv(ROOT / "pipeline" / "crosswalk" / "faostat_overrides.csv", comment="#")
    assert list(ov.columns) == ["gaul2024_gaul0_code", "gaul2024_name", "faostat_code", "note"]


def test_master_config_change_propagates():
    """A change in 'common' reaches every run; a bad value is refused."""
    import copy
    import configure
    m = copy.deepcopy(configure.load_master())
    m["common"]["qc_range_z"] = 5.0
    files = configure.expected_files(m)
    runs = [d for f, d in files.items() if f.endswith(".json") and "configs/" in f]
    assert len(runs) == 7 and all(d["qc_range_z"] == 5.0 for d in runs)
    m["common"]["qc_range_method"] = "nonsense"
    try:
        configure.expected_files(m)
    except ValueError:
        return
    raise AssertionError("invalid setting accepted")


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
