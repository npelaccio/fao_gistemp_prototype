#!/usr/bin/env python3
"""
make_guide_figures.py: draw the figures of the guide as PNG files for GUIDE.md.

GUIDE.html draws its diagrams in the browser; GitHub's Markdown cannot run that code, so the
same diagrams (same shapes, same rules) are drawn here with matplotlib and saved to
docs/guide_images/. The records map is copied from the latest prototype run.

  python tools/make_guide_figures.py
"""
import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.path import Path as MPath  # noqa: E402
from matplotlib.patches import PathPatch, Rectangle  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "guide_images"
LAND_A, LAND_B, SEA, ACCENT, WARM, DOT, INK, LINE = (
    "#5f9e8f", "#d9a441", "#dfeaf3", "#0d6672", "#a8432a", "#9aa8b4", "#17212b", "#d6dee5")


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / name, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", OUT / name)


def stripes():
    """Unweighted mean metANN of FAOSTAT-coded countries, configuration C, 1961-2025."""
    v = [0.24, -0.02, -0.05, -0.15, -0.29, 0.17, -0.08, -0.17, 0.04, 0.07, -0.17, -0.07, 0.22, -0.14,
         0.07, -0.26, 0.18, 0.03, 0.21, 0.20, 0.21, 0.17, 0.39, 0.09, -0.01, 0.15, 0.29, 0.48, 0.33,
         0.64, 0.38, 0.25, 0.21, 0.61, 0.63, 0.28, 0.53, 0.98, 0.75, 0.68, 0.84, 0.91, 0.85, 0.78, 0.87,
         0.88, 1.01, 0.79, 0.91, 1.09, 0.80, 0.89, 0.92, 1.10, 1.25, 1.43, 1.26, 1.29, 1.42, 1.51, 1.31,
         1.36, 1.64, 1.95, 1.58]
    cool, mid, hot = np.array([33, 102, 172]), np.array([247, 247, 247]), np.array([178, 24, 43])
    cols = []
    for x in v:
        t = min(max((x + 0.4) / 2.4, 0), 1)
        c = cool + (mid - cool) * t / 0.25 if t < 0.25 else mid + (hot - mid) * (t - 0.25) / 0.75
        cols.append(c / 255)
    fig, ax = plt.subplots(figsize=(10, 1.4))
    for i, c in enumerate(cols):
        ax.add_patch(Rectangle((1961 + i, 0), 1, 1, color=c, lw=0))
    ax.set_xlim(1961, 2026); ax.set_ylim(0, 1); ax.set_yticks([])
    ax.set_xticks([1961, 1980, 2000, 2025]); ax.tick_params(length=0, labelsize=9)
    for s in ax.spines.values():
        s.set_visible(False)
    save(fig, "stripes.png")


def grid_patch():
    """Real 0.5-degree anomalies, September 2025, northern France: identical values in runs."""
    patch = [[0.85] * 5 + [2.38] * 9 + [3.58] * 2, [1.04] * 5 + [2.70] * 9 + [3.29] * 2,
             [1.06] * 5 + [2.72] * 9 + [3.27] * 2, [1.06] * 5 + [2.72] * 9 + [3.27] * 2,
             [1.36] * 5 + [2.83] * 9 + [3.25] * 2, [1.70] * 5 + [2.95] * 9 + [3.22] * 2]
    lats = ["49.75N", "49.25N", "48.75N", "48.25N", "47.75N", "47.25N"]
    fig, ax = plt.subplots(figsize=(10, 3.2))
    a = np.array(patch)
    ax.imshow(a, cmap="OrRd", vmin=0, vmax=4.5, aspect="auto")
    for i in range(a.shape[0]):
        for j in range(a.shape[1]):
            ax.text(j, i, f"{a[i, j]:.2f}", ha="center", va="center", fontsize=8, color=INK)
    ax.set_yticks(range(6)); ax.set_yticklabels(lats, fontsize=8)
    ax.set_xticks(range(0, 16, 3)); ax.set_xticklabels([f"{2.25 + 0.5 * j:.2f}E" for j in range(0, 16, 3)], fontsize=8)
    ax.set_xticks(np.arange(-0.5, 16, 1), minor=True); ax.set_yticks(np.arange(-0.5, 6, 1), minor=True)
    ax.grid(which="minor", color="white", lw=1); ax.tick_params(which="minor", length=0)
    ax.set_title("September 2025 anomalies (degC), 0.5-degree cells, 2.25E-9.75E: identical values run "
                 "across 5, 9 and 2 cells", fontsize=9)
    save(fig, "grid_patch.png")


def _inside(poly, pts):
    return MPath(np.array(poly)).contains_points(pts)


def border_rule():
    """Country A (coast + land border with B) on a 10 x 7 grid: polygons, area fractions, full cells."""
    A = [(30, 40), (150, 20), (250, 45), (262, 110), (230, 150), (270, 215), (190, 262), (95, 245), (55, 190), (75, 120)]
    B = [(250, 45), (400, 30), (400, 280), (270, 280), (270, 215), (230, 150), (262, 110)]
    CW, NX, NY, n = 40, 10, 7, 20
    sub = (np.arange(n) + 0.5) * CW / n
    fa, fb = np.zeros((NY, NX)), np.zeros((NY, NX))
    for r in range(NY):
        for c in range(NX):
            xs, ys = np.meshgrid(c * CW + sub, r * CW + sub)
            pts = np.column_stack([xs.ravel(), ys.ravel()])
            fa[r, c], fb[r, c] = _inside(A, pts).mean(), _inside(B, pts).mean()
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.6))
    titles = ["The polygons", "area_fraction: A's weight per cell", "full_cell: A's weight per cell"]
    for k, ax in enumerate(axes):
        ax.add_patch(Rectangle((0, 0), 400, 280, color=SEA, lw=0))
        if k == 0:
            ax.add_patch(PathPatch(MPath(np.array(B + [B[0]]), closed=True), facecolor=LAND_B, alpha=.85, lw=0))
            ax.add_patch(PathPatch(MPath(np.array(A + [A[0]]), closed=True), facecolor=LAND_A, alpha=.9, lw=0))
            ax.text(150, 150, "A", fontsize=16, ha="center", va="center")
            ax.text(340, 160, "B", fontsize=16, ha="center", va="center")
            ax.text(20, 268, "sea", fontsize=10, color="#556371")
        for r in range(NY):
            for c in range(NX):
                f = fa[r, c]
                if k > 0 and f > 0:
                    alpha = (0.15 + 0.85 * f) if k == 1 else 1.0
                    ax.add_patch(Rectangle((c * CW, r * CW), CW, CW, color=LAND_A, alpha=alpha, lw=0))
                    txt = ("1" if f >= 0.995 else f"{f:.2f}".lstrip("0")) if k == 1 else "1"
                    ax.text(c * CW + CW / 2, r * CW + CW / 2, txt, fontsize=8, ha="center", va="center")
                    if k == 2 and fb[r, c] > 0:
                        ax.text(c * CW + CW - 4, r * CW + 6, "B", fontsize=7, ha="right", va="top")
                ax.add_patch(Rectangle((c * CW, r * CW), CW, CW, fill=False, ec=LINE, lw=.8))
        ax.add_patch(PathPatch(MPath(np.array(A + [A[0]]), closed=True), fill=False, ec=INK, lw=1.4))
        ax.set_xlim(0, 400); ax.set_ylim(280, 0); ax.set_aspect("equal"); ax.axis("off")
        ax.set_title(titles[k], fontsize=10)
    n_full, area = int((fa > 0).sum()), fa.sum()
    n_shared = int(((fa > 0) & (fb > 0)).sum())
    fig.suptitle(f"A covers {area:.1f} cells' worth of area. area_fraction counts exactly that; full_cell counts "
                 f"{n_full} whole cells ({n_full / area:.1f}x), {n_shared} of which (marked B) also count fully for B.",
                 fontsize=9, y=0.02)
    save(fig, "border_rule.png")


def scanline():
    """One row of sample points crosses the outline 4 times; points between 1-2 and 3-4 are inside."""
    P = [(60, 60), (260, 30), (420, 70), (590, 50), (600, 250), (470, 270), (400, 140), (330, 150), (300, 265), (120, 250), (80, 160)]
    fig, ax = plt.subplots(figsize=(10, 4.7))
    ax.add_patch(PathPatch(MPath(np.array(P + [P[0]]), closed=True), facecolor=LAND_A, alpha=.25, lw=0))
    ax.add_patch(PathPatch(MPath(np.array(P + [P[0]]), closed=True), fill=False, ec=INK, lw=1.4))
    row = 200
    xs, ys = np.meshgrid(np.arange(20, 640, 20), np.arange(20, 300, 20))
    pts = np.column_stack([xs.ravel(), ys.ravel()])
    ins = _inside(P, pts)
    on = pts[:, 1] == row
    ax.scatter(pts[~on & ~ins, 0], pts[~on & ~ins, 1], s=6, color=DOT, alpha=.6)
    ax.scatter(pts[~on & ins, 0], pts[~on & ins, 1], s=6, color=ACCENT, alpha=.6)
    ax.scatter(pts[on & ~ins, 0], pts[on & ~ins, 1], s=30, color=DOT)
    ax.scatter(pts[on & ins, 0], pts[on & ins, 1], s=30, color=ACCENT)
    ax.axhline(row, color=WARM, ls="--", lw=1.4)
    cross = []
    for i in range(len(P)):
        (x1, y1), (x2, y2) = P[i], P[i - 1]
        if (y1 > row) != (y2 > row):
            cross.append(x1 + (row - y1) * (x2 - x1) / (y2 - y1))
    for k, x in enumerate(sorted(cross)):
        ax.scatter([x], [row], s=90, color=WARM, zorder=5)
        ax.text(x, row - 14, str(k + 1), ha="center", fontsize=12)
    ax.text(8, row + 22, "scan row", fontsize=10, color="#556371")
    ax.set_xlim(0, 640); ax.set_ylim(300, 0); ax.set_aspect("equal"); ax.axis("off")
    save(fig, "scanline.png")


def region():
    """The region of one cell: the 3 x 3 block of 5-degree boxes around its box."""
    bx, ox, oy = 70, 215, 45
    fig, ax = plt.subplots(figsize=(10, 4.7))
    for r in range(-1, 4):
        for c in range(-2, 5):
            inr = 0 <= r <= 2 and 0 <= c <= 2
            ax.add_patch(Rectangle((ox + c * bx, oy + r * bx), bx, bx, facecolor=LAND_A if inr else SEA,
                                   alpha=.18 if inr else .6, ec=LINE))
    rng = np.random.default_rng(7)
    x = ox - 2 * bx + rng.random(140) * 7 * bx
    y = oy - bx + rng.random(140) * 5 * bx
    inside = (x > ox) & (x < ox + 3 * bx) & (y > oy) & (y < oy + 3 * bx)
    ax.scatter(x[~inside], y[~inside], s=10, color=DOT, alpha=.5)
    ax.scatter(x[inside], y[inside], s=10, color=ACCENT, alpha=.85)
    ax.add_patch(Rectangle((ox + bx + 28, oy + bx + 28), 14, 14, color=WARM))
    ax.add_patch(Rectangle((ox, oy), 3 * bx, 3 * bx, fill=False, ec=ACCENT, lw=2.5))
    ax.text(ox + 1.5 * bx, oy + 3 * bx + 22, "region: 3 x 3 boxes of 5 degrees (about 1,500 km)", ha="center", fontsize=11)
    ax.text(ox + 3 * bx + 8, oy + 14, "5 deg", fontsize=10, color="#556371")
    ax.text(ox + 1.5 * bx, oy + bx - 6, "the cell (left out of its own mean)", ha="center", fontsize=10)
    ax.set_xlim(0, 640); ax.set_ylim(300, -20); ax.set_aspect("equal"); ax.axis("off")
    save(fig, "region.png")


def records_map():
    src = ROOT / "pipeline" / "outputs" / "prototype" / "map_records_2025.png"
    if src.exists():
        OUT.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, OUT / "map_records_2025.png")
        print("copied", src.name)
    else:
        print("records map not found (run the prototype first):", src, file=sys.stderr)


if __name__ == "__main__":
    stripes(); grid_patch(); border_rule(); scanline(); region(); records_map()
