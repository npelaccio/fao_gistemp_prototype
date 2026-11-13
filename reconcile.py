#!/usr/bin/env python3
"""
reconcile.py: quantify each change from the current GISS method to the prototype.

Runs (or re-uses) these configurations of gistemp_to_gaul.py on the GISS 0.5-degree
binary (paths from config_paths.json):

  A         GISS setup: giss_binary + giss_mask (GAUL 2015) + full_cell + legacy_giss
            + period_rules giss. Must reproduce GISS_OUTPUT (tolerance 0.0015, identical
            missing pattern; all-9999 reference files such as 0.csv / 32.csv match an
            absent unit). If not, the script stops with exit code 2.
  B         as A but GAUL 2024 polygons (full_cell + legacy_giss): effect of the
            boundary update.
  C         prototype: GAUL 2024 + area_fraction + exact_area: effect of the border rule
            (and the latitude weights).
  C_legacy  as C but legacy_giss weights (to confirm the weight change is negligible).
  C_2deg    optional (--with-2deg): as C but the public 2-degree netCDF.

Compares A vs B and B vs C per country for 1961-2025 (countries matched through the
crosswalk; one_to_one only, the rest listed) and writes to reports/:
  reconciliation_by_country.csv, reconciliation_gaul2024_all.csv,
  reconciliation_report.md, reconciliation_summary.json,
  map_reconcile_A_to_B.png, map_reconcile_B_to_C.png

Usage
  python reconcile.py                 # re-uses earlier runs whose configuration is unchanged
  python reconcile.py --force         # re-run every configuration
  python reconcile.py --with-2deg     # also run C_2deg
  python reconcile.py --write-configs configs   # write A/B/C/... as JSON for
                                      # python gistemp_to_gaul.py --config configs/C.json
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import os
import resource
import sys
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "pipeline"))      # the workflow lives in pipeline/
import gistemp_to_gaul as g  # noqa: E402

BAD = 9999.0
MET = "Meteorological year"
MONTHS = g.MONTH_NAMES


# -----------------------------------------------------------------------------
# Configurations
# -----------------------------------------------------------------------------
def configurations(P: dict, reports: Path, out_dir: Path, cache: Path) -> dict:
    base = dict(gistemp_format="giss_binary", gistemp_file=P["BINARY"], period_rules="giss",
                output_start_year=1880, make_maps=False, data_dir=str(cache), out_dir=str(out_dir),
                levels=["admin0"], write_giss_csv=True)
    cw15 = dict(crosswalk_csv=str(reports / "crosswalk_gaul2015_gaul2024_faostat.csv"),
                crosswalk_key="gaul2015_code")
    cw24 = dict(crosswalk_csv=str(reports / "crosswalk_gaul2024_units.csv"),
                crosswalk_key="gaul2024_gaul0_code")
    A = dict(base, boundary_source="giss_mask", giss_mask_file=P["MASK"],
             giss_mask_names_csv=P["GAUL2015_NAMES"], border_rule="full_cell",
             lat_weights="legacy_giss", giss_csv_key="gaul2015", giss_csv_placeholders=[0, 32],
             run_label="A_giss_setup", **cw15)
    B = dict(base, boundary_source="shapefile", boundaries=P["GAUL2024_SHP"], border_rule="full_cell",
             lat_weights="legacy_giss", giss_csv_key="faostat", run_label="B_gaul2024_fullcell", **cw24)
    C = dict(B, border_rule="area_fraction", lat_weights="exact_area", run_label="C_prototype")
    CL = dict(C, lat_weights="legacy_giss", run_label="C_legacy_weights")
    C2 = dict(C, gistemp_format="netcdf", gistemp_file=P["NETCDF_2DEG"], run_label="C_2deg_netcdf")
    return {"A": A, "B": B, "C": C, "C_legacy": CL, "C_2deg": C2}


def run_config(name: str, values: dict, force: bool) -> tuple[Path, dict]:
    """Run one configuration (or re-use an earlier run with the identical configuration)."""
    cfg = g.load_config(None, values)
    run_dir = Path(cfg.out_dir) / cfg.run_label
    prov = run_dir / "provenance.json"
    wanted = json.loads(json.dumps(g.asdict(cfg), default=str))
    if not force and prov.exists():
        old = json.loads(prov.read_text())
        if old.get("config") == wanted and old.get("script_sha256") == g.sha256sum(Path(g.__file__)):
            print(f"[{name}] re-using {run_dir} (same configuration and script)")
            return run_dir, {"reused": True, "elapsed_s": old.get("elapsed_s")}
    print(f"[{name}] running {cfg.run_label} ...")
    t0 = time.time()
    g.run(cfg)
    el = time.time() - t0
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1 << 30)   # macOS: bytes
    print(f"[{name}] done in {el:.0f} s (process max RSS so far {rss:.1f} GB)")
    return run_dir, {"reused": False, "elapsed_s": round(el, 1), "max_rss_gb_process": round(rss, 2)}


# -----------------------------------------------------------------------------
# Check A against the GISS delivery
# -----------------------------------------------------------------------------
def read_giss_folder(path: Path) -> dict:
    out = {}
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            for name in z.namelist():
                base = os.path.basename(name)
                if base.startswith("._") or not base.endswith(".csv"):
                    continue
                out[base[:-4]] = list(csv.reader(io.TextIOWrapper(z.open(name), "utf-8")))
    else:
        for f in sorted(Path(path).glob("*.csv")):
            if not f.name.startswith("._"):
                out[f.stem] = list(csv.reader(open(f, newline="")))
    return out


def check_A(run_dir: Path, ref_path: Path, tol: float = 0.0015) -> dict:
    ours, ref = read_giss_folder(run_dir / "giss_csv"), read_giss_folder(ref_path)
    n_val = n_diff = n_miss = n_bytes_same = 0
    worst, problems = 0.0, []
    for code, table in ref.items():
        all_bad = all(float(x) == BAD for r in table[1:] for x in r[1:])
        mine = ours.get(code)
        if mine is None:
            if not all_bad:
                problems.append(f"{code}.csv missing from configuration A")
            continue
        if mine[0] != table[0]:
            problems.append(f"{code}.csv header differs")
        rows = {r[0]: r for r in mine[1:]}
        for r in table[1:]:
            m = rows.get(r[0])
            if m is None:
                problems.append(f"{code}.csv year {r[0]} missing")
                continue
            for a, b in zip(map(float, r[1:]), map(float, m[1:])):
                n_val += 1
                if (a == BAD) != (b == BAD):
                    n_miss += 1
                elif a != BAD and abs(a - b) > tol:
                    n_diff += 1
                    worst = max(worst, abs(a - b))
        if not zipfile.is_zipfile(ref_path):
            n_bytes_same += (Path(ref_path) / f"{code}.csv").read_bytes() == \
                (run_dir / "giss_csv" / f"{code}.csv").read_bytes()
    extra = sorted(set(ours) - set(ref))
    ok = n_diff == 0 and n_miss == 0 and not problems
    return {"exact": ok, "n_reference_files": len(ref), "n_values": n_val,
            "n_values_diff_gt_tol": n_diff, "n_missing_pattern_mismatch": n_miss,
            "max_abs_diff_beyond_tol": worst, "n_files_byte_identical": n_bytes_same,
            "files_only_in_A": extra, "problems": problems[:20], "tolerance": tol}


# -----------------------------------------------------------------------------
# Series and metrics
# -----------------------------------------------------------------------------
def load_series(run_dir: Path, key: str, y0: int, y1: int):
    """metANN (unit -> {year: value}) and monthly (unit -> {(year, month): value})."""
    long = pd.read_csv(run_dir / "temperature_change_admin0_long.csv",
                       usecols=[key, "year", "period", "value"])
    long = long[(long.year >= y0) & (long.year <= y1)]
    met = long[long.period == MET]
    mon = long[long.period.isin(MONTHS)].copy()
    mon["t"] = (mon.year - y0) * 12 + mon.period.map({m: i for i, m in enumerate(MONTHS)})
    n_y = y1 - y0 + 1
    A, M = {}, {}
    for u, s in met.groupby(key):
        a = np.full(n_y, np.nan)
        a[s.year.values - y0] = s.value.values
        A[u] = a
    for u, s in mon.groupby(key):
        m = np.full(n_y * 12, np.nan)
        m[s.t.values] = s.value.values
        M[u] = m
    return A, M


def trend_per_decade(y, years):
    ok = np.isfinite(y)
    if ok.sum() < 30:
        return np.nan
    return 10 * np.polyfit(years[ok], y[ok], 1)[0]


def compare(xa, xm, ya, ym, years, last_year) -> dict:
    """Metrics of series Y minus series X (metANN arrays xa/ya, monthly xm/ym)."""
    out = {}
    if xa is None or ya is None:
        return {k: np.nan for k in ("n_years", "mean_diff", "mean_abs_diff", "max_abs_diff",
                                    "trend_diff_per_decade", "diff_last_year", "monthly_mean_abs_diff")}
    both = np.isfinite(xa) & np.isfinite(ya)
    d = (ya - xa)[both]
    out["n_years"] = int(both.sum())
    out["mean_diff"] = float(d.mean()) if d.size else np.nan
    out["mean_abs_diff"] = float(np.abs(d).mean()) if d.size else np.nan
    out["max_abs_diff"] = float(np.abs(d).max()) if d.size else np.nan
    xs, ys = np.where(both, xa, np.nan), np.where(both, ya, np.nan)
    out["trend_diff_per_decade"] = trend_per_decade(ys, years) - trend_per_decade(xs, years)
    i = int(np.flatnonzero(years == last_year)[0])
    out["diff_last_year"] = float(ya[i] - xa[i]) if both[i] else np.nan
    if xm is not None and ym is not None:
        bm = np.isfinite(xm) & np.isfinite(ym)
        out["monthly_mean_abs_diff"] = float(np.abs(ym - xm)[bm].mean()) if bm.any() else np.nan
    else:
        out["monthly_mean_abs_diff"] = np.nan
    return out


# -----------------------------------------------------------------------------
# Explanatory columns
# -----------------------------------------------------------------------------
def weights(run_dir: Path) -> pd.DataFrame:
    return pd.read_csv(run_dir / "weights_admin0.csv.gz")


def explanatory(wA, wB, wC) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per-unit cell counts, area inflation and the share of weight from shared or
    mostly-sea cells. Land fraction of a cell = sum of GAUL 2024 fractions (from C)."""
    land = wC.groupby("cell")["frac"].sum().clip(upper=1.0)

    def shares(w):
        n_units = w.groupby("cell")["unit"].nunique()
        x = w.assign(shared=w.cell.map(n_units).values > 1,
                     sea=w.cell.map(land).fillna(0.0).values < 0.5)
        tot = x.groupby("unit")["w"].sum()
        return pd.DataFrame({
            "n_cells": x.groupby("unit").size(),
            "share_w_shared_cells": x[x.shared].groupby("unit")["w"].sum().reindex(tot.index).fillna(0) / tot,
            "share_w_mostly_sea_cells": x[x.sea].groupby("unit")["w"].sum().reindex(tot.index).fillna(0) / tot,
            "share_w_shared_or_sea": x[x.shared | x.sea].groupby("unit")["w"].sum()
            .reindex(tot.index).fillna(0) / tot,
            "area_km2_cells": x.groupby("unit")["cell_area_km2"].sum(),
        })
    eB, eC = shares(wB), shares(wC)
    eB["area_km2_fraction"] = wC.groupby("unit")["area_km2"].sum()
    eB["area_inflation_full_vs_fraction"] = eB["area_km2_cells"] / eB["area_km2_fraction"]
    eA = shares(wA)
    return eA, eB.join(eC[["n_cells"]].rename(columns={"n_cells": "n_cells_C"}))


# -----------------------------------------------------------------------------
# Maps
# -----------------------------------------------------------------------------
def draw_map(features, values: dict, title: str, path: Path, vmax=0.15):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import cm, colors as mcolors
    cmap = plt.get_cmap("YlOrRd")
    norm = mcolors.Normalize(0, vmax)
    fc = []
    for f in features:
        v = values.get(f.attrs.get("gaul0_code"))
        fc.append(cmap(norm(min(v, vmax))) if v is not None and np.isfinite(v) else "0.85")
    sm = cm.ScalarMappable(norm=norm, cmap=cmap)
    g.map_features(features, fc, title, path, cbar=(sm, f"mean |difference| of metANN, degC (capped at {vmax})"))


# -----------------------------------------------------------------------------
# Report
# -----------------------------------------------------------------------------
def md_table(df: pd.DataFrame, cols, fmt=None) -> list[str]:
    fmt = fmt or {}
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        cells = []
        for c in cols:
            v = r[c]
            if isinstance(v, float) and not np.isnan(v):
                cells.append(format(v, fmt.get(c, ".3f")))
            elif v is None or (isinstance(v, float) and np.isnan(v)) or v is pd.NA:
                cells.append("")
            else:
                cells.append(str(v))
        out.append("| " + " | ".join(cells) + " |")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--paths", default=str(HERE / "config_paths.json"))
    ap.add_argument("--force", action="store_true", help="re-run every configuration")
    ap.add_argument("--with-2deg", action="store_true", help="also run C on the 2-degree netCDF")
    ap.add_argument("--first-year", type=int, default=1961)
    ap.add_argument("--last-year", type=int, default=2025)
    ap.add_argument("--reports", default=str(HERE / "reports"))
    ap.add_argument("--out-dir", default=str(HERE / "outputs" / "reconcile"))
    ap.add_argument("--write-configs", metavar="DIR",
                    help="only write the configurations as JSON files (for gistemp_to_gaul.py --config)")
    a = ap.parse_args(argv)
    P = json.loads(Path(a.paths).read_text())
    reports = Path(a.reports)
    reports.mkdir(parents=True, exist_ok=True)
    confs = configurations(P, reports, Path(a.out_dir), HERE / "cache")
    if a.write_configs:
        d = Path(a.write_configs)
        d.mkdir(parents=True, exist_ok=True)
        for name, values in confs.items():
            cfg = g.load_config(None, values)        # validates
            (d / f"{name}.json").write_text(json.dumps(values, indent=2))
            print(f"wrote {d / (name + '.json')} (run label {cfg.run_label})")
        return 0
    names = ["A", "B", "C", "C_legacy"] + (["C_2deg"] if a.with_2deg else [])

    runs, timing = {}, {}
    rd, timing["A"] = run_config("A", confs["A"], a.force)
    runs["A"] = rd
    chk = check_A(rd, Path(P["GISS_OUTPUT"]))
    print(f"[A] vs GISS_OUTPUT: exact={chk['exact']} values={chk['n_values']:,} "
          f"diff>{chk['tolerance']}={chk['n_values_diff_gt_tol']} "
          f"missing-pattern={chk['n_missing_pattern_mismatch']} "
          f"byte-identical files={chk['n_files_byte_identical']}/{chk['n_reference_files']}")
    (reports / "reconciliation_check_A.json").write_text(json.dumps(chk, indent=2))
    if not chk["exact"]:
        print("STOP: configuration A does not reproduce GISS_OUTPUT. See "
              "reports/reconciliation_check_A.json")
        return 2
    for n in names[1:]:
        runs[n], timing[n] = run_config(n, confs[n], a.force)

    y0, y1 = a.first_year, a.last_year
    years = np.arange(y0, y1 + 1)
    S = {"A": load_series(runs["A"], "gaul2015_code", y0, y1)}
    for n in names[1:]:
        S[n] = load_series(runs[n], "gaul0_code", y0, y1)

    cw = pd.read_csv(reports / "crosswalk_gaul2015_gaul2024_faostat.csv")
    cw24 = pd.read_csv(reports / "crosswalk_gaul2024_units.csv").set_index("gaul2024_gaul0_code")
    one = cw[cw.match_type == "one_to_one"]
    wA, wB, wC = weights(runs["A"]), weights(runs["B"]), weights(runs["C"])
    eA, eB = explanatory(wA, wB, wC)

    def metrics(prefix, x, y, ux, uy):
        xa, xm = S[x][0].get(ux), S[x][1].get(ux)
        ya, ym = S[y][0].get(uy), S[y][1].get(uy)
        return {f"{prefix}_{k}": v for k, v in compare(xa, xm, ya, ym, years, y1).items()}

    rows = []
    for r in one.itertuples():
        u15, u24 = int(r.gaul2015_code), int(r.gaul2024_gaul0_code)
        row = {"gaul2015_code": u15, "gaul2024_gaul0_code": u24, "name": r.gaul2024_name,
               "gaul2015_name": r.gaul2015_name, "iso3": r.gaul2024_iso3,
               "faostat_code": r.faostat_code}
        row.update(metrics("AB", "A", "B", u15, u24))
        row.update(metrics("BC", "B", "C", u24, u24))
        row.update(metrics("AC", "A", "C", u15, u24))
        row.update(metrics("C_legacy", "C", "C_legacy", u24, u24))
        if "C_2deg" in S:
            row.update(metrics("C_2deg", "C", "C_2deg", u24, u24))
        row["n_cells_A"] = eA["n_cells"].get(u15, 0)
        row["n_cells_B"] = eB["n_cells"].get(u24, 0)
        row["n_cells_C"] = eB["n_cells_C"].get(u24, 0)
        cA = set(wA.cell[wA.unit == u15])
        cB = set(wB.cell[wB.unit == u24])
        row["cells_only_A"], row["cells_only_B"] = len(cA - cB), len(cB - cA)
        row["area_km2_fraction"] = eB["area_km2_fraction"].get(u24, np.nan)
        row["area_inflation_full_vs_fraction"] = eB["area_inflation_full_vs_fraction"].get(u24, np.nan)
        for col in ("share_w_shared_cells", "share_w_mostly_sea_cells", "share_w_shared_or_sea"):
            row[f"A_{col}"] = eA[col].get(u15, np.nan)
            row[f"B_{col}"] = eB[col].get(u24, np.nan)
        rows.append(row)
    rec = pd.DataFrame(rows).sort_values("gaul2024_gaul0_code")
    rec["faostat_code"] = rec["faostat_code"].astype("Int64")
    num = rec.select_dtypes("number").columns
    rec[num] = rec[num].round(4)
    rec.to_csv(reports / "reconciliation_by_country.csv", index=False)

    # B vs C (and C vs C_legacy) for every GAUL 2024 unit, matched or not.
    rows = []
    for u24, at in cw24.iterrows():
        row = {"gaul2024_gaul0_code": u24, "name": at.gaul2024_name, "faostat_code": at.faostat_code}
        row.update(metrics("BC", "B", "C", u24, u24))
        row.update(metrics("C_legacy", "C", "C_legacy", u24, u24))
        row["area_inflation_full_vs_fraction"] = eB["area_inflation_full_vs_fraction"].get(u24, np.nan)
        row["B_share_w_shared_or_sea"] = eB["share_w_shared_or_sea"].get(u24, np.nan)
        rows.append(row)
    all24 = pd.DataFrame(rows)
    all24["faostat_code"] = all24["faostat_code"].astype("Int64")
    all24[all24.select_dtypes("number").columns] = all24.select_dtypes("number").round(4)
    all24.to_csv(reports / "reconciliation_gaul2024_all.csv", index=False)

    # Maps.
    feats, _ = g.read_boundaries(P["GAUL2024_SHP"])
    for pre, title, fn in (("AB", "A -> B (boundary update: GAUL 2015 mask -> GAUL 2024 polygons)",
                            "map_reconcile_A_to_B.png"),
                           ("BC", "B -> C (border rule full_cell -> area_fraction, legacy -> exact weights)",
                            "map_reconcile_B_to_C.png")):
        vals = dict(zip(rec.gaul2024_gaul0_code, rec[f"{pre}_mean_abs_diff"]))
        if pre == "BC":
            vals = dict(zip(all24.gaul2024_gaul0_code, all24["BC_mean_abs_diff"]))
        draw_map(feats, vals, f"Mean |metANN difference| {y0}-{y1}, {title}; grey = not compared",
                 reports / fn)

    summary = write_report(reports, rec, all24, cw, chk, timing, names, y0, y1)
    (reports / "reconciliation_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    print(json.dumps(summary["counts"], indent=2))
    return 0


def write_report(reports, rec, all24, cw, chk, timing, names, y0, y1) -> dict:
    thr = (0.05, 0.1, 0.2)
    counts = {}
    for pre in ("AB", "BC", "AC") + (("C_2deg",) if "C_2deg_mean_abs_diff" in rec else ()):
        col = rec[f"{pre}_mean_abs_diff"]
        counts[pre] = {"n_countries": int(col.notna().sum()),
                       **{f"mean_abs_diff_gt_{t}": int((col > t).sum()) for t in thr},
                       "median_mean_abs_diff": round(float(col.median()), 4),
                       "max_mean_abs_diff": round(float(col.max()), 4),
                       "median_abs_trend_diff_per_decade": round(float(rec[f"{pre}_trend_diff_per_decade"].abs().median()), 4),
                       "max_abs_trend_diff_per_decade": round(float(rec[f"{pre}_trend_diff_per_decade"].abs().max()), 4)}
    cl = rec["C_legacy_mean_abs_diff"]
    counts["C_legacy"] = {"max_mean_abs_diff": round(float(cl.max()), 5),
                          "median_mean_abs_diff": round(float(cl.median()), 5),
                          "n_gt_0.01": int((cl > 0.01).sum())}
    L = ["# Reconciliation: current GISS method (A) -> GAUL 2024 boundaries (B) -> prototype (C)", "",
         f"Period compared: {y0}-{y1} (metANN = meteorological year Dec-Nov, GISS period rules in all "
         "configurations). Generated by `reconcile.py`.", "",
         "## Configurations", "",
         "| | temperature input | boundaries | border rule | latitude weights |",
         "|---|---|---|---|---|",
         "| A | GISS 0.5-degree binary | GISS mask grid_data.npy (GAUL 2015) | full_cell | legacy_giss |",
         "| B | GISS 0.5-degree binary | GAUL 2024 polygons | full_cell | legacy_giss |",
         "| C | GISS 0.5-degree binary | GAUL 2024 polygons | area_fraction | exact_area |",
         "| C_legacy | GISS 0.5-degree binary | GAUL 2024 polygons | area_fraction | legacy_giss |"]
    if "C_2deg" in names:
        L += ["| C_2deg | public 2-degree netCDF | GAUL 2024 polygons | area_fraction | exact_area |"]
    L += ["", "Run times: " + ", ".join(f"{k} {v.get('elapsed_s')} s" + (" (re-used)" if v.get("reused") else "")
                                         for k, v in timing.items()), "",
          "## 1. Configuration A reproduces the GISS delivery", "",
          f"- Reference: GISS_OUTPUT ({chk['n_reference_files']} files); values compared: {chk['n_values']:,}",
          f"- Values differing by more than {chk['tolerance']}: **{chk['n_values_diff_gt_tol']}**; "
          f"missing-pattern mismatches: **{chk['n_missing_pattern_mismatch']}**",
          f"- Files byte-identical to the delivery: {chk['n_files_byte_identical']} of {chk['n_reference_files']}",
          f"- Result: **{'EXACT' if chk['exact'] else 'NOT EXACT'}**", "",
          "## 2. Summary of changes per country", "",
          f"Countries compared: the {len(rec)} GAUL 2015 units with a one_to_one GAUL 2024 match. "
          "'Mean |diff|' is the mean over years of |metANN difference|.", "",
          "| change | countries | mean abs diff > 0.05 | > 0.1 | > 0.2 | median | max | median abs trend diff (degC/decade) | max abs trend diff |",
          "|---|---|---|---|---|---|---|---|---|"]
    lab = {"AB": "A -> B (boundaries)", "BC": "B -> C (border rule + weights)", "AC": "A -> C (total)",
           "C_2deg": "C -> C_2deg (input grid)"}
    for pre, c in counts.items():
        if pre == "C_legacy":
            continue
        L.append(f"| {lab[pre]} | {c['n_countries']} | {c['mean_abs_diff_gt_0.05']} | "
                 f"{c['mean_abs_diff_gt_0.1']} | {c['mean_abs_diff_gt_0.2']} | {c['median_mean_abs_diff']:.3f} | "
                 f"{c['max_mean_abs_diff']:.3f} | {c['median_abs_trend_diff_per_decade']:.4f} | "
                 f"{c['max_abs_trend_diff_per_decade']:.4f} |")
    c = counts["C_legacy"]
    L += ["", f"Latitude weights alone (C vs C_legacy): median mean |diff| {c['median_mean_abs_diff']:.5f} degC, "
          f"max {c['max_mean_abs_diff']:.5f} degC, {c['n_gt_0.01']} countries above 0.01 degC.", ""]
    show = ["name", "faostat_code", "{p}_mean_abs_diff", "{p}_mean_diff", "{p}_max_abs_diff",
            "{p}_trend_diff_per_decade", "{p}_diff_last_year", "{p}_monthly_mean_abs_diff"]
    for pre, title, extra in (
            ("AB", "A -> B: boundary update", ["n_cells_A", "n_cells_B", "cells_only_A", "cells_only_B",
                                               "A_share_w_shared_or_sea", "B_share_w_shared_or_sea"]),
            ("BC", "B -> C: border rule and weights", ["n_cells_B", "n_cells_C", "area_inflation_full_vs_fraction",
                                                       "B_share_w_shared_cells", "B_share_w_mostly_sea_cells"])):
        top = rec.sort_values(f"{pre}_mean_abs_diff", ascending=False).head(20)
        cols = [s.format(p=pre) for s in show] + extra
        L += [f"## 3{'a' if pre == 'AB' else 'b'}. Top 20 changes, {title}", ""]
        L += md_table(top, cols, {c: ".0f" for c in ("n_cells_A", "n_cells_B", "n_cells_C", "cells_only_A",
                                                     "cells_only_B")} | {"area_inflation_full_vs_fraction": ".2f"})
        L += [""]
    nm = cw[cw.match_type != "one_to_one"]
    L += ["## 4. Units not compared A -> B (not one_to_one in the crosswalk)", "",
          "B -> C is still computed for every GAUL 2024 unit: `reconciliation_gaul2024_all.csv`.", ""]
    L += md_table(nm, ["gaul2015_code", "gaul2015_name", "match_type", "gaul2024_gaul0_code", "gaul2024_name"])
    L += ["", "## 5. Method notes", "",
          "- All configurations use the same input file (BINARY), the same GISS period rules and no coverage "
          "threshold, so each step isolates one change: A -> B the boundaries (GAUL 2015 mask rasterised by GISS "
          "from FAO's 500 m raster -> GAUL 2024 polygons, both with the full-cell rule and legacy weights); "
          "B -> C the border rule (full cell -> area fraction) together with the latitude weights; C vs "
          "C_legacy the weights alone.",
          "- Differences are Y - X (later configuration minus earlier). Metrics use years where both have a "
          "metANN value. Trend = ordinary least-squares slope over those years (needs >= 30 years), "
          "difference of slopes in degC per decade. 'diff_last_year' is the difference in "
          f"{y1}.",
          "- full_cell with polygons: a cell counts for a unit if any part of it is inside (area fraction > 0 "
          "at the sub-sampling resolution, 0.05 degree) or it contains a polygon vertex.",
          "- Explanatory columns: n_cells_* = cells used; cells_only_A / cells_only_B = cells used by one "
          "configuration only; area_inflation_full_vs_fraction = total area of the full cells used in B / "
          "area of the unit (area fractions, C); *_share_w_shared_cells = share of the unit's weight from "
          "cells used by more than one unit; *_share_w_mostly_sea_cells = share from cells whose GAUL 2024 "
          "land fraction is below 0.5 (all units together).",
          "- Maps: `map_reconcile_A_to_B.png`, `map_reconcile_B_to_C.png` (colour = mean |metANN difference|).",
          ""]
    if "C_2deg" in names:
        L += ["- C_2deg uses the public 2-degree netCDF, a later GISTEMP vintage than the binary; its "
              "difference to C mixes the grid resolution with data revisions.", ""]
    (reports / "reconciliation_report.md").write_text("\n".join(L), encoding="utf-8")
    return {"counts": counts, "check_A": chk, "timing": timing, "years": [y0, y1]}


if __name__ == "__main__":
    sys.exit(main())
