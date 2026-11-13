#!/usr/bin/env python3
"""
reproduce_giss_fao.py
Re-implements the current GISS->FAO country averaging (read_binary.py) exactly,
but vectorised, so a full 1880-present run takes seconds instead of ~30 minutes.
Its purpose is step 3 of the plan: prove we reproduce the CSVs GISS sends to FAO
before changing anything.

Rules copied from read_binary.py (and confirmed against delivered CSVs):
  * input: 0.5-degree binary from mkTsMap (one Fortran record per month,
    big-endian float32, 9999 = missing); row 0 = southernmost band, column 0 = 180W
  * country mask: work/grid_data.npy (GAUL 2015 codes present in each 0.5-degree cell);
    a border cell counts IN FULL for every country it touches; codes 0 and >= 214748 ignored
  * weight of every cell in latitude row i = round(|cos(0.5*i - 89.5 degrees)|, 4)
    (note: 0.25 degrees off the true cell centre, kept on purpose to reproduce exactly)
  * month value = weighted mean of the country's cells that have data; no coverage threshold;
    missing (9999.0) only if none of its cells has data; then rounded to 3 decimals
  * seasons DJF (with previous December), MAM, JJA, SON: need at least 2 of 3 months
  * metANN = mean of the four seasons, needs at least 3 of 4; rounded to 3 decimals

Usage (run where the GISS files are):
  python reproduce_giss_fao.py --binary input/out_data_ghcnv4_ersstv5.250 \
      --grid work/grid_data.npy --compare output/data.zip --out repro_csv
  --compare accepts a data.zip or a folder of <code>.csv files (must come from the SAME run
  as the binary, because late station data change values between runs).

Needs Python 3 and numpy only. Read-only on all inputs.
"""
import argparse
import csv
import io
import math
import os
import pickle
import sys
import zipfile

import numpy as np

NLAT, NLON = 360, 720
BAD = 9999.0
RECORD = np.dtype([("len1", ">i4"), ("title", "S80"),
                   ("temps", ">f4", (NLAT * NLON,)), ("len2", ">i4")])
COLS = ["YEAR", "JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT",
        "NOV", "DEC", "D-J-F", "M-A-M", "J-J-A", "S-O-N", "metANN"]


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------
def load_grid_data(path):
    """Load grid_data.npy (an object array pickled by numpy). Only numpy's own
    array-rebuilding calls are allowed, so the file cannot run other code."""
    def numpy_attr(module, name):
        for modname in (module, module.replace("numpy.core", "numpy._core")):
            try:
                mod = __import__(modname, fromlist=[name])
                return getattr(mod, name)
            except (ImportError, AttributeError):
                continue
        raise pickle.UnpicklingError(f"cannot resolve {module}.{name}")

    allowed = {("numpy.core.multiarray", "_reconstruct"), ("numpy._core.multiarray", "_reconstruct"),
               ("numpy", "ndarray"), ("numpy", "dtype"),
               ("numpy.core.multiarray", "scalar"), ("numpy._core.multiarray", "scalar"),
               ("_codecs", "encode")}

    class SafeUnpickler(pickle.Unpickler):
        def find_class(self, module, name):
            if (module, name) not in allowed:
                raise pickle.UnpicklingError(f"blocked {module}.{name}")
            if module == "_codecs":
                import codecs
                return codecs.encode
            return numpy_attr(module, name)

    with open(path, "rb") as f:
        version = np.lib.format.read_magic(f)
        if version == (1, 0):
            shape, _, dtype = np.lib.format.read_array_header_1_0(f)
        else:
            shape, _, dtype = np.lib.format.read_array_header_2_0(f)
        if dtype != np.dtype("O"):
            f.seek(0)
            return np.load(f)
        arr = SafeUnpickler(f, encoding="latin1").load()
    if arr.shape[0] != NLAT * NLON:
        sys.exit(f"grid_data has {arr.shape[0]} cells, expected {NLAT * NLON}")
    return arr


def build_pairs(grid):
    """Flat (cell, country index) pairs and the row weight of each pair."""
    cells, codes = [], []
    for c, entry in enumerate(grid):
        for code in entry:
            code = int(code)
            if code != 0 and code < 214748:
                cells.append(c)
                codes.append(code)
    cells = np.asarray(cells, dtype=np.int64)
    codes = np.asarray(codes, dtype=np.int64)
    uniq = np.unique(codes)
    kidx = np.searchsorted(uniq, codes)
    row_w = np.array([round(abs(math.cos(0.017453292 * (0.5 * i - 89.5))), 4) for i in range(NLAT)])
    w = row_w[cells // NLON]
    return cells, kidx, w, uniq


# ---------------------------------------------------------------------------
# Computation (same arithmetic as read_binary.py)
# ---------------------------------------------------------------------------
def country_months(binary_path, cells, kidx, w, ncountry, chunk=60):
    data = np.memmap(binary_path, dtype=RECORD, mode="r")
    n = data.shape[0]
    out = np.full((ncountry, n), BAD)
    for t0 in range(0, n, chunk):
        block = np.asarray(data["temps"][t0:t0 + chunk])
        for k, temps in enumerate(block):
            v = temps[cells].astype(np.float64)
            ok = v != BAD
            num = np.bincount(kidx[ok], weights=v[ok] * w[ok], minlength=ncountry)
            den = np.bincount(kidx[ok], weights=w[ok], minlength=ncountry)
            col = np.full(ncountry, BAD)
            has = den != 0
            col[has] = num[has] / den[has]
            out[:, t0 + k] = col
    return out


def mean_if(vals, max_bad):
    good = [x for x in vals if x != BAD]
    if len(vals) - len(good) <= max_bad:
        return sum(good) / len(good)
    return BAD


def giss_table(monthly):
    """monthly: 1-D array, n_years*12 values. Returns rows like the delivered CSVs."""
    years = len(monthly) // 12
    m = [np.round(monthly[i * 12:(i + 1) * 12], 3).tolist() for i in range(years)]
    rows = []
    for y in range(years):
        prev_dec = m[y - 1][11] if y > 0 else BAD
        met = [prev_dec] + m[y][:11]
        seas = [round(mean_if(met[s:s + 3], 1), 3) for s in (0, 3, 6, 9)]
        ann = round(mean_if(seas, 1), 3)
        rows.append(m[y] + seas + [ann])
    return rows


# ---------------------------------------------------------------------------
# Comparison with delivered CSVs
# ---------------------------------------------------------------------------
def read_reference(path):
    ref = {}
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            for name in z.namelist():
                base = os.path.basename(name)
                if base.endswith(".csv") and base[:-4].isdigit():
                    ref[int(base[:-4])] = list(csv.reader(io.TextIOWrapper(z.open(name), "utf-8")))
    else:
        for base in os.listdir(path):
            if base.endswith(".csv") and base[:-4].isdigit():
                with open(os.path.join(path, base), newline="") as f:
                    ref[int(base[:-4])] = list(csv.reader(f))
    return ref


def compare(ours, first_year, ref, tol=0.0015):
    worst, n_val, n_diff, n_miss = [], 0, 0, 0
    for code, table in ref.items():
        if code not in ours:
            worst.append((float("inf"), code, "missing from reproduction"))
            continue
        mine = ours[code]
        for r in table[1:]:
            y = int(r[0]) - first_year
            if not 0 <= y < len(mine):
                continue
            for a, b in zip(map(float, r[1:]), mine[y]):
                n_val += 1
                if (a == BAD) != (b == BAD):
                    n_miss += 1
                elif a != BAD and abs(a - b) > tol:
                    n_diff += 1
        diffs = [abs(float(a) - b) for r in table[1:] if 0 <= int(r[0]) - first_year < len(mine)
                 for a, b in zip(r[1:], mine[int(r[0]) - first_year])
                 if float(a) != BAD and b != BAD]
        worst.append((max(diffs) if diffs else 0.0, code, ""))
    worst.sort(reverse=True)
    print(f"\nCompared {len(ref)} country files, {n_val:,} values")
    print(f"  values differing by more than {tol}: {n_diff:,}")
    print(f"  values missing in one but not the other: {n_miss:,}")
    print("  largest differences by country:")
    for d, code, note in worst[:10]:
        print(f"    code {code:7d}: max |diff| = {d:.4f} {note}")
    extra = sorted(set(ours) - set(ref))
    if extra:
        print(f"  codes in the reproduction but not in the reference: {len(extra)} (e.g. {extra[:8]})")
    verdict = n_diff == 0 and n_miss == 0
    print("\nRESULT:", "EXACT REPRODUCTION (to rounding)" if verdict else "differences found (see above)")
    return verdict


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--binary", required=True)
    ap.add_argument("--grid", required=True, help="work/grid_data.npy")
    ap.add_argument("--first-year", type=int, default=1880)
    ap.add_argument("--compare", help="data.zip or folder of <code>.csv from the SAME run")
    ap.add_argument("--out", help="folder to write reproduced CSVs in the GISS format")
    a = ap.parse_args()

    grid = load_grid_data(a.grid)
    cells, kidx, w, codes = build_pairs(grid)
    print(f"Mask: {len(codes)} country codes, {len(cells):,} cell-country pairs")
    monthly = country_months(a.binary, cells, kidx, w, len(codes))
    print(f"Computed {monthly.shape[1]} months for {len(codes)} countries")
    ours = {int(c): giss_table(monthly[i]) for i, c in enumerate(codes)}

    if a.out:
        os.makedirs(a.out, exist_ok=True)
        for code, rows in ours.items():
            with open(os.path.join(a.out, f"{code}.csv"), "w", newline="") as f:
                wr = csv.writer(f, lineterminator="\n")
                wr.writerow(COLS)
                for y, r in enumerate(rows):
                    wr.writerow([str(a.first_year + y)] + r)
        print(f"Wrote {len(ours)} CSVs to {a.out}")

    if a.compare:
        compare(ours, a.first_year, read_reference(a.compare))


if __name__ == "__main__":
    main()
