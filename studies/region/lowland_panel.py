"""Picture: our gentle lowland at 8 m beside real lowlands, 4 km and 1 km across, same light and colour rule (PROPOSAL).

    python3 -m studies.region.lowland_panel OUT.jpg X,Y "Label:FILE" ["Label:FILE" ...]

X,Y (world km) is the centre of our window in each run file; the real lowlands come from out/region/real_lowland/
(studies/region/lowland.py fetch), each at the centre of its 10 km window. Colour is height above the window's own 2nd
percentile, so a flat plain and a rolling one are told apart by shading, not by absolute height.
"""
from __future__ import annotations

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LightSource

from studies.region.lowland import OUT as REAL, PLACES, slope_deg
from studies.region.measure import cut


def shade(h, sea=None):
    ls = LightSource(315, 35)
    z = h - np.percentile(h, 2)
    rgb = ls.shade(z, cmap=plt.get_cmap("gist_earth"), vert_exag=3.0, dx=8, dy=8, blend_mode="soft", vmin=-5,
                   vmax=max(30.0, float(np.percentile(z, 99)) * 1.3))
    if sea is not None:
        rgb[sea] = (0.55, 0.7, 0.85, 1.0)
    return rgb


def main(argv):
    out, (cx, cy) = argv[0], (float(v) for v in argv[1].split(","))
    rows = []
    for spec in argv[2:]:
        lab, f = spec.split(":", 1)
        d = np.load(f)
        pair = []
        for km in (4.0, 1.0):
            box = [(cx - km / 2) * 1000, (cx + km / 2) * 1000, (cy - km / 2) * 1000, (cy + km / 2) * 1000]
            h = cut(d, box, "h").astype(np.float64)
            pair.append((h, cut(d, box, "ocean", 0).astype(bool) if "ocean" in d.files else None))
        rows.append((lab, pair))
    for p in PLACES:
        d = np.load(REAL / f"{p['name']}.npz")
        h = d["h"].astype(np.float64)
        n = h.shape[0] // 2
        pair = [(h[n - int(km * 62.5):n + int(km * 62.5), n - int(km * 62.5):n + int(km * 62.5)], None) for km in (4.0, 1.0)]
        rows.append(("Real: " + p["note"], pair))
    fig, ax = plt.subplots(len(rows), 2, figsize=(10, 4.6 * len(rows)))
    for i, (lab, pair) in enumerate(rows):
        for j, (h, sea) in enumerate(pair):
            s = slope_deg(h, 8.0)
            land = ~sea if sea is not None else np.ones(h.shape, bool)
            ax[i, j].imshow(shade(h, sea))
            ax[i, j].set_title(f"{lab}\n{'4 km' if j == 0 else '1 km'} across; median slope {np.median(s[land]):.1f} deg, "
                               f"under 5 deg {(s[land] < 5).mean() * 100:.0f} %", fontsize=8)
            ax[i, j].set_xticks([])
            ax[i, j].set_yticks([])
    fig.tight_layout()
    fig.savefig(out, dpi=90, pil_kwargs=dict(quality=88))


if __name__ == "__main__":
    main(sys.argv[1:])
