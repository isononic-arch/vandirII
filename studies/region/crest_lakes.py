"""Lakes high up (iteration 1 check, PROPOSAL): ponds near ridge crests, with what holds them. A lake needs a cause: a
64 m lake of 0.01 km2 or more (3 cells; a one-cell 64 m pit on a crest is no cause) within 300 m, or ice that dug it.

    python3 -m studies.region.crest_lakes L1_<name> [x0,x1,y0,y1]

Every lake over min_level (200 m) and 1,000 m2 is listed, with how far the highest ground within 300 m stands above it
(crest_above_m) and whether it has a cause.
"""
from __future__ import annotations

import json
import sys

import numpy as np
from scipy import ndimage as ndi

from sim.region import OUT


def crest_lakes(name, box_km=None, min_level=200.0):
    d = np.load(OUT / f"L1_{name}.npz")
    l0 = np.load(OUT.parents[0] / "planet" / "L0_64.npz")
    h, surf, oc = d["h"], d["surf"], d["ocean"]
    dx, x0, z0 = int(d["dx"]), int(d["x0"]), int(d["z0"])
    river = (d["riv_water"] > 0) & ~d["riv_lake"] if "riv_water" in d.files else np.zeros(h.shape, bool)
    water = ((surf > h + 0.3) | d["riv_lake"]) & ~oc & ~river
    lab, n = ndi.label(water)
    if not n:
        return dict(tile=name, lakes=[])
    idx = np.arange(1, n + 1)
    level = ndi.maximum(surf, lab, idx)
    area = ndi.sum(np.ones(h.shape), lab, idx) * dx * dx
    k = int(300 / dx) * 2 + 1
    top = ndi.maximum_filter(h, k)
    crest = ndi.minimum(top, lab, idx)                               # the lowest 'highest ground within 300 m' round the lake
    com = ndi.center_of_mass(np.ones(h.shape), lab, idx)
    lab64, _ = ndi.label(l0["riv_lake"], np.ones((3, 3)))
    size64 = np.bincount(lab64.ravel()) * 64 * 64 / 1e6
    size64[0] = 0
    lk64 = size64[lab64] >= 0.01
    out = []
    for i, (lv, a, cr, (r, c)) in enumerate(zip(level, area, crest, com)):
        if lv <= min_level or a < 1000:
            continue
        x, y = x0 + (c + 0.5) * dx, z0 + (r + 0.5) * dx
        if box_km and not (box_km[0] * 1000 <= x < box_km[1] * 1000 and box_km[2] * 1000 <= y < box_km[3] * 1000):
            continue
        R, C = int((y - int(l0["z0"])) // 64), int((x - int(l0["x0"])) // 64)
        m = lab == i + 1
        out.append(dict(x_km=round(x / 1000, 3), y_km=round(y / 1000, 3), area_m2=round(float(a)), level_m=round(float(lv), 1),
                        crest_above_m=round(float(cr - lv), 1), lake64_within_300m=bool(lk64[R - 5:R + 6, C - 5:C + 6].any()),
                        ice_dug=bool((d["ice_max"][m] > 1).any()) if "ice_max" in d.files else False))
    return dict(tile=name, lakes=out, without_cause=sum(not (o["lake64_within_300m"] or o["ice_dug"]) for o in out))


if __name__ == "__main__":
    a = sys.argv[1:]
    print(json.dumps(crest_lakes(a[0], [float(v) for v in a[1].split(",")] if len(a) > 1 else None), indent=1))
