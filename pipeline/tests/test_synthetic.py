#!/usr/bin/env python3
"""
End-to-end test of gistemp_to_gaul.py on synthetic inputs with known answers.

Runs offline (no download): it writes
  * a small polygon shapefile with GAUL-style attributes, including a country
    with a hole filled by another country, a triangle, a country split at the
    antimeridian, and a tiny island smaller than the sampling resolution;
  * a GISTEMP-like netCDF-3 file (int16, scale_factor 0.01, _FillValue 32767,
    time in "days since 1800-01-01") with injected missing data and a spike.
Then it runs the workflow and checks areas, means, flags and period logic.

Usage:  python tests/test_synthetic.py        (needs numpy, pandas, matplotlib, scipy)
"""
import shutil
import struct
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import gistemp_to_gaul as g  # noqa: E402

R = 6371.0


def box_area_km2(lon0, lon1, lat0, lat1):
    return R * R * np.radians(lon1 - lon0) * (np.sin(np.radians(lat1)) - np.sin(np.radians(lat0)))


def ring_box(x0, x1, y0, y1, clockwise=True):
    r = [(x0, y0), (x0, y1), (x1, y1), (x1, y0), (x0, y0)]
    return r if clockwise else r[::-1]


def write_shapefile(base: Path, feats):
    """Minimal polygon shapefile writer (.shp, .shx, .dbf, .prj, .cpg)."""
    recs = []
    for _, rings in feats:
        pts = [p for r in rings for p in r]
        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
        parts, k = [], 0
        for r in rings:
            parts.append(k)
            k += len(r)
        c = struct.pack("<i4d2i", 5, min(xs), min(ys), max(xs), max(ys), len(rings), len(pts))
        c += struct.pack(f"<{len(parts)}i", *parts)
        c += b"".join(struct.pack("<2d", *p) for p in pts)
        recs.append(c)
    allx = [p[0] for _, rs in feats for r in rs for p in r]
    ally = [p[1] for _, rs in feats for r in rs for p in r]
    bbox = struct.pack("<4d", min(allx), min(ally), max(allx), max(ally)) + b"\x00" * 32

    def header(length_bytes):
        return struct.pack(">7i", 9994, 0, 0, 0, 0, 0, length_bytes // 2) + \
            struct.pack("<2i", 1000, 5) + bbox

    shp, shx, off = b"", b"", 50
    for i, c in enumerate(recs):
        shx += struct.pack(">2i", off, len(c) // 2)
        shp += struct.pack(">2i", i + 1, len(c) // 2) + c
        off += 4 + len(c) // 2
    base.with_suffix(".shp").write_bytes(header(100 + len(shp)) + shp)
    base.with_suffix(".shx").write_bytes(header(100 + len(shx)) + shx)

    fdefs = [("iso3_code", "C", 3), ("gaul0_code", "N", 10), ("gaul0_name", "C", 50),
             ("gaul1_code", "N", 10), ("gaul1_name", "C", 50), ("continent", "C", 12)]
    rec_len = 1 + sum(f[2] for f in fdefs)
    hdr = struct.pack("<BBBBIHH20x", 3, 124, 1, 1, len(feats), 32 + 32 * len(fdefs) + 1, rec_len)
    for name, t, ln in fdefs:
        hdr += name.encode().ljust(11, b"\x00") + t.encode() + b"\x00" * 4 + bytes([ln, 0]) + b"\x00" * 14
    hdr += b"\x0d"
    body = b""
    for attrs, _ in feats:
        body += b" "
        for name, t, ln in fdefs:
            v = str(attrs[name]).encode("utf-8")
            body += (v.rjust(ln) if t == "N" else v.ljust(ln))[:ln]
    base.with_suffix(".dbf").write_bytes(hdr + body + b"\x1a")
    base.with_suffix(".prj").write_text('GEOGCS["GCS_WGS_1984",DATUM["D_WGS_1984",'
                                        'SPHEROID["WGS_1984",6378137.0,298.257223563]],'
                                        'PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]]')
    base.with_suffix(".cpg").write_text("UTF-8")


def A(iso, c0, n0, c1, n1, cont="Test"):
    return dict(iso3_code=iso, gaul0_code=c0, gaul0_name=n0, gaul1_code=c1, gaul1_name=n1, continent=cont)


FEATURES = [
    (A("AAA", 1, "Alpha", 11, "Alpha-West"), [ring_box(0, 10, 0, 10)]),
    (A("AAA", 1, "Alpha", 12, "Alpha-East"),
     [ring_box(10, 20, 0, 10), ring_box(12, 16, 2, 6, clockwise=False)]),       # with hole
    (A("BBB", 2, "Beta", 21, "Beta-Lake"), [ring_box(12, 16, 2, 6)]),          # fills the hole
    (A("CCC", 3, "Gamma", 31, "Gamma-1"),
     [ring_box(-60, -50, -20, -10), ring_box(-40.05, -40.0, -15.05, -15.0)]),  # + tiny islet
    (A("DDD", 4, "Delta", 41, "Delta-Islet"), [ring_box(100.01, 100.06, 30.01, 30.05)]),  # sub-grid
    (A("EEE", 5, "Epsilon", 51, "Eps-East"), [ring_box(170, 180, 60, 66)]),    # antimeridian
    (A("EEE", 5, "Epsilon", 52, "Eps-West"), [ring_box(-180, -170, 60, 66)]),
    (A("FFF", 6, "Phi", 61, "Phi-Tri"), [[(30, 0), (30, 10), (40, 0), (30, 0)]]),  # triangle
]


def write_gistemp(path: Path, last_year=2025, last_month=8, seed=1):
    """GISTEMP-like classic netCDF file on the standard 2-degree grid."""
    from scipy.io import netcdf_file
    rng = np.random.default_rng(seed)
    lat = np.arange(-89, 90, 2.0)
    lon = np.arange(-179, 180, 2.0)
    yrs = np.repeat(np.arange(1880, last_year + 1), 12)
    mos = np.tile(np.arange(1, 13), last_year - 1880 + 1)
    keep = (yrs < last_year) | (mos <= last_month)
    yrs, mos = yrs[keep], mos[keep]
    nt = len(yrs)
    LAT, LON = np.meshgrid(lat, lon, indexing="ij")
    large = np.sin(np.radians(LON)) * np.cos(np.radians(LAT))       # smooth pattern
    trend = 0.012 * (yrs - 1950)
    data = (trend[:, None, None] + 0.3 * large[None] * rng.normal(size=(nt, 1, 1))
            + 0.15 * rng.normal(size=(nt, 90, 180))).astype("float32")
    data[:, lat > 80, :] = np.nan                                    # never observed
    data[yrs < 1900, :, ::2] = np.nan                                # sparse early record
    t60 = np.flatnonzero((yrs == 1960) & (mos == 1))[0]
    ea = (LON > 10) & (LON < 20) & (LAT > 0) & (LAT < 10)            # Alpha-East missing
    data[t60][ea] = np.nan
    t10 = np.flatnonzero((yrs == 2010) & (mos == 1))[0]
    data[t10][~np.isnan(data[t10])] = 1.23                          # uniform field
    t00 = np.flatnonzero((yrs == 2000) & (mos == 7))[0]
    si, sj = np.flatnonzero(lat == 5)[0], np.flatnonzero(lon == 5)[0]
    data[t00, si, sj] += 5.0                                         # spike in Alpha-West
    raw = np.where(np.isnan(data), 32767, np.round(data / 0.01)).astype("int16")
    days = (pd.to_datetime({"year": yrs, "month": mos, "day": 15}) - pd.Timestamp("1800-01-01")).dt.days
    with netcdf_file(path, "w") as nc:
        nc.createDimension("lat", 90); nc.createDimension("lon", 180); nc.createDimension("time", nt)
        v = nc.createVariable("lat", "f4", ("lat",)); v[:] = lat; v.units = "degrees_north"
        v = nc.createVariable("lon", "f4", ("lon",)); v[:] = lon; v.units = "degrees_east"
        v = nc.createVariable("time", "i4", ("time",)); v[:] = days.values; v.units = "days since 1800-01-01 00:00:00"
        v = nc.createVariable("tempanomaly", "i2", ("time", "lat", "lon"))
        v[:] = raw; v.scale_factor = 0.01; v._FillValue = np.int16(32767); v.units = "K"
    return data, yrs, mos, (si, sj)


def main():
    tmp = Path(tempfile.mkdtemp(prefix="gg_test_"))
    try:
        base = tmp / "SYN_L1"
        write_shapefile(base, FEATURES)
        data, yrs, mos, spike = write_gistemp(tmp / "syn_gistemp.nc")
        cfg = g.load_config(None, dict(
            boundaries=str(base.with_suffix(".shp")), gistemp_file=str(tmp / "syn_gistemp.nc"),
            data_dir=str(tmp / "data"), out_dir=str(tmp / "out"), levels=["admin0", "admin1"],
            run_label="test", qc_flagged_cell_share=0.02,
            qc_neighbor_check=True))   # optional since v0.3.0; tested here
        rd = g.run(cfg)
        checks = []

        def check(name, ok, detail=""):
            checks.append((name, bool(ok), detail))

        u0 = pd.read_csv(rd / "units_admin0.csv").set_index("gaul0_code")
        u1 = pd.read_csv(rd / "units_admin1.csv").set_index("gaul1_code")
        a_west = box_area_km2(0, 10, 0, 10)
        a_hole = box_area_km2(12, 16, 2, 6)
        a_east = box_area_km2(10, 20, 0, 10) - a_hole
        rel = lambda x, y: abs(x / y - 1)
        check("area Alpha-West", rel(u1.loc[11, "area_km2_on_grid"], a_west) < 0.005,
              f"{u1.loc[11, 'area_km2_on_grid']:.0f} vs {a_west:.0f}")
        check("area Alpha-East excludes hole", rel(u1.loc[12, "area_km2_on_grid"], a_east) < 0.01,
              f"{u1.loc[12, 'area_km2_on_grid']:.0f} vs {a_east:.0f}")
        check("area Beta = hole", rel(u0.loc[2, "area_km2_on_grid"], a_hole) < 0.02,
              f"{u0.loc[2, 'area_km2_on_grid']:.0f} vs {a_hole:.0f}")
        check("admin0 Alpha = sum of admin1", rel(u0.loc[1, "area_km2_on_grid"], a_west + a_east) < 0.01)
        tri = box_area_km2(30, 40, 0, 10) / 2
        check("triangle area", rel(u0.loc[6, "area_km2_on_grid"], tri) < 0.03,
              f"{u0.loc[6, 'area_km2_on_grid']:.0f} vs {tri:.0f}")
        check("tiny islet is sub-grid fallback", u0.loc[4, "weight_method"] == "subgrid_fallback")
        w0 = pd.read_csv(rd / "weights_admin0.csv.gz")
        eps_lons = (w0[w0.unit == 5].cell % 180) * 2 - 179
        check("antimeridian unit has cells on both sides", (eps_lons > 170).any() and (eps_lons < -170).any())

        long0 = pd.read_csv(rd / "temperature_change_admin0_long.csv")
        long1 = pd.read_csv(rd / "temperature_change_admin1_long.csv")
        jan10 = long0[(long0.year == 2010) & (long0.period == "Jan")]
        check("uniform field reproduced exactly", np.allclose(jan10.value, 1.23, atol=1e-6),
              str(jan10.value.round(3).unique()))
        a60 = long0[(long0.gaul0_code == 1) & (long0.year == 1960) & (long0.period == "Jan")]
        check("partial coverage keeps admin0 value, reports coverage",
              len(a60) == 1 and 0.4 < a60.coverage.iloc[0] < 0.6,
              f"coverage {a60.coverage.tolist()}")
        e60 = long1[(long1.gaul1_code == 12) & (long1.year == 1960) & (long1.period == "Jan")]
        check("fully missing admin1 month omitted", len(e60) == 0)

        # DJF of 2001 = mean(Dec 2000, Jan 2001, Feb 2001) of the monthly values.
        s = long0[(long0.gaul0_code == 6)]
        m = s[s.period_type == "month"].set_index(["year", "period"]).value
        djf = s[(s.year == 2001) & (s.period == "DJF")].value.iloc[0]
        exp = np.mean([m[(2000, "Dec")], m[(2001, "Jan")], m[(2001, "Feb")]])
        check("DJF uses previous December", abs(djf - exp) < 2e-3, f"{djf} vs {exp:.3f}")
        check("incomplete final year has no annual value",
              not ((long0.year == 2025) & (long0.period == "Calendar year")).any())

        nb = pd.read_csv(rd / "qc_cell_neighbour_flags.csv")
        rg = pd.read_csv(rd / "qc_cell_range_flags.csv")
        hit = lambda df: ((df.year == 2000) & (df.month == 7) & (df.lat == 5) & (df.lon == 5)).any()
        check("spike caught by neighbour check", hit(nb), f"{len(nb)} neighbour flags in total")
        check("spike caught by range check", hit(rg), f"{len(rg)} range flags in total")
        a00 = long1[(long1.gaul1_code == 11) & (long1.year == 2000) & (long1.period == "Jul")]
        check("unit value carries FLAGGED_CELLS", "FLAGGED_CELLS" in str(a00.qc_flags.iloc[0]),
              str(a00.qc_flags.tolist()))
        check("sub-grid unit carries SUBGRID_UNIT flag",
              long0[long0.gaul0_code == 4].qc_flags.str.contains("SUBGRID_UNIT").all())
        import json
        qs = json.loads((rd / "qc_summary.json").read_text())
        check("no boundary overlaps detected", qs["boundaries"]["n_cells_overlap"] == 0)
        check("last published month read correctly",
              qs["structure"]["last_published_month"] == "2025-08")
        check("outputs present", all((rd / f).exists() for f in (
            "qc_report.md", "provenance.json", "map_boundaries_admin0.png",
            "map_qc_neighbour_flag_frequency.png", "baseline_statistics_admin0.csv")))

        # Second run must reuse cached weights and give identical results.
        rd2 = g.run(g.load_config(None, dict(cfg.__dict__, run_label="test2", make_maps=False)))
        same = pd.read_csv(rd2 / "temperature_change_admin0_long.csv").equals(long0)
        check("re-run with cached weights reproduces outputs", same)

        print("\n" + "=" * 70)
        for name, ok, detail in checks:
            print(f"{'PASS' if ok else 'FAIL'}  {name}  {detail}")
        n_fail = sum(not ok for _, ok, _ in checks)
        print(f"{len(checks) - n_fail}/{len(checks)} checks passed")
        return 1 if n_fail else 0
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
