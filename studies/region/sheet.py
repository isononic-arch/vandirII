"""A close-up sheet of a regional tile beside real places, at 16 km, 4 km and 1 km (as the fine-relief study's sheet_west.jpg).

    python3 -m studies.region.sheet OUT.jpg x0,x1,y0,y1 "Label:FILE" ["Label:FILE" ...]

x0,x1,y0,y1 (world km, 16 x 16 km) is the window shown of each run file (8 m files are cut, 64 m ones interpolated). The
real places are out/region/real_*_8.npz (studies/region/real.py): Paparoa, Oregon Coast Range at Cape Perpetua, Big Sur.
The 4 km and 1 km close-ups are typical ground (relief near the window's median), the same spot in every run, and a window
of matching relief in each real place. Same light; colour by height above each place's own low ground.
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from studies.region.measure import cut
from studies.relief.report import best_window, rel_heights, relief_img, typical_relief

ROOT = Path(__file__).resolve().parents[2]
REAL = [("Real: Paparoa, New Zealand", "paparoa"), ("Real: Oregon Coast Range, Cape Perpetua", "oregon_perpetua"),
        ("Real: Big Sur, California", "big_sur")]


def main(argv):
    out, box = argv[0], tuple(float(v) * 1000 for v in argv[1].split(","))
    runs = []
    for spec in argv[2:]:
        lab, f = spec.split(":", 1)
        d = np.load(f)
        order = 3 if float(d["dx"]) > 8 else 1
        runs.append((lab, cut(d, box, "h", order).astype(np.float64), cut(d, box, "ocean", 1) > 0.5))
    rows = []
    for lab, name in REAL:
        d = np.load(ROOT / "out" / "region" / f"real_{name}_8.npz")
        rows.append((lab, np.nan_to_num(d["h"]).astype(np.float64)[:2000, :2000], d["sea"].astype(bool)[:2000, :2000], False))
    rows += [(lab, h, s, True) for lab, h, s in runs]
    h0, s0 = runs[-1][1], runs[-1][2]
    like4 = typical_relief(h0, s0, 500)
    r4, c4 = best_window(h0, s0, 500, like=like4)
    like1 = typical_relief(h0[r4:r4 + 500, c4:c4 + 500], s0[r4:r4 + 500, c4:c4 + 500], 125)
    r1, c1 = best_window(h0[r4:r4 + 500, c4:c4 + 500], s0[r4:r4 + 500, c4:c4 + 500], 125, like=like1)
    r1, c1 = r4 + r1, c4 + c1
    top = 1650.0
    fig, ax = plt.subplots(len(rows), 3, figsize=(10.5, 3.6 * len(rows)))
    for i, (lab, h, sea, sim) in enumerate(rows):
        h = rel_heights(h, sea)
        if sim:
            a4, a1 = (r4, c4), (r1, c1)
        else:
            a4 = best_window(h, sea, 500, like4)
            b = best_window(h[a4[0]:a4[0] + 500, a4[1]:a4[1] + 500], sea[a4[0]:a4[0] + 500, a4[1]:a4[1] + 500], 125, like1)
            a1 = (a4[0] + b[0], a4[1] + b[1])
        n = h.shape[0] * 8 / 1000
        ax[i, 0].imshow(relief_img(h, sea, top)[::4, ::4], extent=[0, n, n, 0])
        ax[i, 0].add_patch(plt.Rectangle((a4[1] * 8 / 1000, a4[0] * 8 / 1000), 4, 4, fill=False, ec="r", lw=1))
        w4 = (slice(a4[0], a4[0] + 500), slice(a4[1], a4[1] + 500))
        ax[i, 1].imshow(relief_img(h[w4], sea[w4], top), extent=[0, 4, 4, 0])
        ax[i, 1].add_patch(plt.Rectangle(((a1[1] - a4[1]) * 8 / 1000, (a1[0] - a4[0]) * 8 / 1000), 1, 1, fill=False, ec="r", lw=1))
        w1 = (slice(a1[0], a1[0] + 125), slice(a1[1], a1[1] + 125))
        ax[i, 2].imshow(relief_img(h[w1], sea[w1], top), extent=[0, 1, 1, 0], interpolation="nearest")
        ax[i, 0].set_ylabel(lab, fontsize=10)
        for a in ax[i]:
            a.set_xticks([]); a.set_yticks([])
    ax[0, 0].set_title("16 km"); ax[0, 1].set_title("4 km (red box at left)"); ax[0, 2].set_title("1 km, 8 m pixels")
    fig.suptitle(f"West's range coast (x {box[0]/1000:.0f} to {box[1]/1000:.0f}, y {box[2]/1000:.0f} to {box[3]/1000:.0f} km) beside real "
                 f"wet coastal ranges\nsame light; colour by height above each place's own low ground (0 to {top:.0f} m)", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    fig.savefig(out, dpi=62, pil_kwargs={"quality": 82})
    plt.close(fig)
    print(out)


if __name__ == "__main__":
    main(sys.argv[1:])
