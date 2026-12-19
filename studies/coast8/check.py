"""Checks of an 8 m coast tile (PROPOSAL): the harbour must stay as measured, and the shore must fall inside the
real ranges.

    python3 -m studies.coast8.check out/coast8/L1_harbour_coast.npz        # -> same name .check.json

1. Harbour: narrows width and water in the basin box (studies/region/harbour.py's boxes and measure), West's mainland
   in one piece (the largest land body holds all the land it held before, less nothing).
2. Shore profiles (studies/coast8/measure.py, the same transects as on the real lidar), split by our wave exposure:
   exposed (mean wave power 25 kW/m and over), partly (5 to 25), sheltered (under 5). Heights relative to mean sea
   level; intertidal width to our spring low water.
3. Areas built: cliffs, platforms, beaches, flats, marsh, spits, new land.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from studies.coast8 import measure as M
from studies.region.harbour import BASIN, NARROWS, narrows_m
from studies.region.measure import cut


def harbour(d, key="ocean"):
    sn = cut(d, tuple(v * 1000 for v in NARROWS), key, 1) > 0.5
    sb = cut(d, tuple(v * 1000 for v in BASIN), key, 1) > 0.5
    return dict(narrows_m=round(narrows_m(sn) or -1), basin_water_km2=round(float(sb.sum() * 64e-6), 2))


def mainland(ocean_before, ocean_after):
    lb, la = ~ocean_before, ~ocean_after
    lab, n = ndi.label(la)
    sz = np.bincount(lab.ravel())
    sz[0] = 0
    main = lab == np.argmax(sz)
    labb, nb = ndi.label(lb)
    szb = np.bincount(labb.ravel())
    szb[0] = 0
    main_b = labb == np.argmax(szb)
    return dict(one_piece=bool((main_b & ~main).sum() == 0), land_lost_cells=int((lb & ~la).sum()),
                new_land_km2=round(float((la & ~lb).sum() * 64e-6), 3))


class _D(dict):
    files = property(lambda self: list(self.keys()))


def main(path):
    d = np.load(path, allow_pickle=True)
    res = {}
    before = _D({k: d[k] for k in ("dx", "x0", "z0")})
    before["ocean"] = d["ocean_before_coast"]
    res["harbour_before"] = harbour(before)
    res["harbour_after"] = harbour(d)
    res["mainland"] = mainland(d["ocean_before_coast"], d["ocean"])
    h = d["h"].astype(np.float32)
    sea = d["ocean"]
    R = d["coast_tide_range"].astype(np.float32)
    T = M.transects(h, sea, float(d["dx"]), low_water=-0.5 * R)
    P = d["wave_power_kw"].astype(np.float32)[T["r"], T["c"]]
    res["profiles"] = {}
    for name, sel in (("exposed", P >= 25), ("partly", (P >= 5) & (P < 25)), ("sheltered", P < 5), ("all", P >= 0)):
        res["profiles"][name] = M.summary(T, sel)
    for k in ("cliff", "platform", "beach", "flat", "marsh", "spit", "creek"):
        res[k + "_km2"] = round(float(d["coast_" + k].sum() * 64e-6), 3)
    res["stacks_cells"] = int(d["coast_stacks"].sum())
    out = Path(str(path).replace(".npz", ".check.json"))
    out.write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
