"""West: the fabric on bare rock only, measured before and after beside Mount Finlayson and the Stawamus Chief (PROPOSAL).

    python3 -m studies.fabric.west FAB.npz FINE.npz [cx,cy,km ...]
"""

from __future__ import annotations

import json
import sys

import numpy as np

from sim.fabric import bare_from_fine
from studies.fabric.measure import sharpness, slope_deg, steep48
from studies.fabric.pictures import crop


def numbers(h, sea, bare):
    s = slope_deg(np.where(sea, 0, h), 8.0)
    land = ~sea
    b = land & (bare > 0.25)
    wall = land & (s > 30)
    f = lambda a, m, q: round(float(np.percentile(a[m], q)), 1) if m.sum() > 20 else None
    return dict(land_p50=f(s, land, 50), land_p90=f(s, land, 90), bare_p50=f(s, b, 50), bare_p90=f(s, b, 90),
                wall_median=f(s, wall, 50), steep48_p95=round(steep48(h, sea), 1), sharp=round(sharpness(h, sea), 2),
                bare_share=round(float(b[land].mean()), 3) if land.any() else None)


def main(path, fine, views):
    d = dict(np.load(path))
    bare = bare_from_fine(fine, d)
    sea = d["ocean"].astype(bool)
    out = {}
    # the inner box the soil step covered
    inner = bare >= 0
    f_ = np.load(fine)
    r = int(round((float(f_["z0"]) - float(d["z0"])) / 8)); c = int(round((float(f_["x0"]) - float(d["x0"])) / 8))
    sl = np.s_[r:r + f_["h"].shape[0], c:c + f_["h"].shape[1]]
    for key in ("h_before_fabric", "h"):
        out.setdefault("tile", {})[key] = numbers(d[key][sl].astype(float), sea[sl], bare[sl])
    for v in views:
        cx, cy, km = (float(x) for x in v.split(","))
        s2 = crop(d, cx, cy, km)
        for key in ("h_before_fabric", "h"):
            out.setdefault(v, {})[key] = numbers(d[key][s2].astype(float), sea[s2], bare[s2])
    print(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
