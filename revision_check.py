#!/usr/bin/env python3
"""
revision_check.py: compare two GISS-format deliveries (zip or folder of <code>.csv).

Flags every value revised by more than --threshold degC (default 0.1, Config
qc_revision_threshold_c) and every value that appeared or disappeared; writes
reports/revision_check_<label>.md and the value / per-unit tables next to it.

  python revision_check.py                      # GISS_OUTPUT_ZIP vs PREVIOUS_RUN
  python revision_check.py CURRENT PREVIOUS --label mine --threshold 0.05
"""
import argparse
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "pipeline"))      # the workflow lives in pipeline/
import gistemp_to_gaul as g  # noqa: E402


def main(argv=None):
    P = json.loads((HERE / "config_paths.json").read_text())
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("current", nargs="?", default=P["GISS_OUTPUT_ZIP"])
    ap.add_argument("previous", nargs="?", default=P["PREVIOUS_RUN"])
    ap.add_argument("--threshold", type=float, default=g.Config().qc_revision_threshold_c)
    ap.add_argument("--label", default="giss_2025_vs_2024")
    ap.add_argument("--names", default=P.get("GAUL2015_NAMES"), help="optional code -> name table")
    ap.add_argument("--out", default=str(HERE / "reports"))
    a = ap.parse_args(argv)
    r = g.revision_check(a.current, a.previous, a.threshold)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    by, vals, s = r["by_unit"], r["values"], r["summary"]
    if a.names and Path(a.names).exists():
        nm = pd.read_csv(a.names, encoding="latin-1").drop_duplicates("ADM0_CODE")
        nm = dict(zip(nm.ADM0_CODE.astype(str), nm.ADM0_NAME))
        by.insert(1, "name", by.file.map(nm))
        vals.insert(1, "name", vals.file.map(nm))
    by.to_csv(out / f"revision_check_{a.label}_by_unit.csv", index=False)
    vals.to_csv(out / f"revision_check_{a.label}_values.csv", index=False)
    (out / f"revision_check_{a.label}.json").write_text(json.dumps(s, indent=2, default=str))
    met = vals[(vals.column == "metANN") & (vals.kind == "revised")]
    top = by.sort_values("max_abs_diff_metANN", ascending=False).head(15)
    L = [f"# Revision check: {a.label}", "",
         f"- Current: `{s['current']}`", f"- Previous: `{s['previous']}`",
         f"- Threshold: {s['threshold_c']} degC; years compared: those present in both deliveries", "",
         "## Summary", "",
         f"- Files compared: {len(by)} (only in current: {s['files_only_in_current']}, "
         f"only in previous: {s['files_only_in_previous']})",
         f"- Values compared: {s['n_values_compared']:,}",
         f"- Values revised by more than {s['threshold_c']} degC: **{s['n_values_revised_gt_threshold']:,}** "
         f"({s['n_values_revised_gt_threshold'] / max(s['n_values_compared'], 1):.2%}) in "
         f"{s['n_files_with_revisions_gt_threshold']} files; metANN values: {len(met):,}",
         f"- Values that appeared / disappeared (missing in one delivery only): "
         f"{s['n_values_appeared']:,} / {s['n_values_disappeared']:,}",
         f"- Largest revision: {s.get('largest')}", "",
         "## Largest metANN revisions per country", "",
         "| file | name | values revised > thr | max abs diff (any column) | max abs diff metANN | year of max | column of max |",
         "|---|---|---|---|---|---|---|"]
    for _, x in top.iterrows():
        yr = x.get("year_of_max")
        yr = int(yr) if yr is not None and pd.notna(yr) else ""
        L.append(f"| {x.file} | {x.get('name', '')} | {x.n_revised_gt_threshold} | {x.max_abs_diff:.3f} | "
                 f"{x.max_abs_diff_metANN:.3f} | {yr} | {x.get('column_of_max', '')} |")
    if len(met):
        dec = (met.year // 10 * 10).value_counts().sort_index()
        L += ["", "## metANN revisions above the threshold by decade", "", "| decade | values |", "|---|---|"]
        L += [f"| {d}s | {n} |" for d, n in dec.items()]
    (out / f"revision_check_{a.label}.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L[:14]))


if __name__ == "__main__":
    main()
