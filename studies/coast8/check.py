"""Checks of an 8 m coast tile (PROPOSAL): the harbour must stay as measured, and the shore must fall inside the
real ranges.

    python3 -m studies.coast8.check out/coast8/L1_harbour_coast.npz        # -> same name .check.json

1. Harbour: narrows width and water in the basin box (studies/region/harbour.py's boxes and measure), West's mainland
   in one piece (the largest land body holds all the land it held before, less nothing).
2. Shore profiles (studies/coast8/measure.py, the same transects as on the real lidar), split by our wave exposure:
   exposed, partly, sheltered by mean wave power (config/coast_fine.yaml `exposure.classes_kw`). Heights relative to mean sea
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
    # pieces of the old mainland now standing alone: rocks of a few cells left by the cut platforms are stacks;
    # anything of 0.005 km2 or more would mean the mainland was split
    off = main_b & la & ~main
    lo, no = ndi.label(off)
    szo = np.bincount(lo.ravel())[1:] * 64e-6
    return dict(one_piece=bool((szo >= 0.005).sum() == 0), rocks_split_off=int(no), largest_split_off_km2=round(float(szo.max()) if no else 0.0, 4),
                land_lost_cells=int((lb & ~la).sum()), land_lost_km2=round(float((lb & ~la).sum() * 64e-6), 3),
                new_land_km2=round(float((la & ~lb).sum() * 64e-6), 3))


class _D(dict):
    files = property(lambda self: list(self.keys()))


def main(path):
    d = np.load(path, allow_pickle=True)
    res = {}
    before = _D({k: d[k] for k in ("dx", "x0", "z0")})
    before["ocean"] = d["ocean_before_coast"]
    x0, z0, dx = float(d["x0"]), float(d["z0"]), float(d["dx"])
    ny, nx = d["h"].shape
    inside = lambda b: (b[0] * 1000 >= x0 and b[1] * 1000 <= x0 + nx * dx and b[2] * 1000 >= z0 and b[3] * 1000 <= z0 + ny * dx)
    if inside(NARROWS) and inside(BASIN):                     # only on tiles that hold New Vanton's harbour
        res["harbour_before"] = harbour(before)
        res["harbour_after"] = harbour(d)
    res["mainland"] = mainland(d["ocean_before_coast"], d["ocean"])
    # land area before and after (bar: within 1 %), and the 64 m map's islets kept
    la0, la1 = float((~d["ocean_before_coast"]).sum() * 64e-6), float((~d["ocean"]).sum() * 64e-6)
    res["land_km2"] = dict(before=round(la0, 2), after=round(la1, 2), change_pct=round(100 * (la1 - la0) / la0, 2))
    from sim.coast_fine import ocean64_on
    L = np.load(Path(__file__).resolve().parents[2] / "out" / "planet" / "L0_64.npz")
    o64 = ocean64_on({"dx": d["dx"], "x0": d["x0"], "z0": d["z0"], "h": d["h"]}, L)
    lab, n = ndi.label(~o64)
    if n > 1:
        sz = np.bincount(lab.ravel()); sz[0] = 0
        ids = [i for i in range(1, n + 1) if i != int(np.argmax(sz))]
        kept0 = ndi.maximum((~d["ocean_before_coast"]).astype(np.uint8), lab, ids)
        kept = ndi.maximum((~d["ocean"]).astype(np.uint8), lab, ids)
        res["islets_64m"] = dict(on_tile=len(ids), in_8m_ground=int(np.sum(kept0)), kept_after=int(np.sum(kept)))
    h = d["h"].astype(np.float32)
    sea = d["ocean"]
    R = d["coast_tide_range"].astype(np.float32)
    T = M.transects(h, sea, float(d["dx"]), low_water=-0.5 * R)
    P = d["wave_power_kw"].astype(np.float32)[T["r"], T["c"]]
    res["profiles"] = {}
    from sim.coast_fine import load_cfg
    lo, hi = load_cfg()["exposure"]["classes_kw"]
    res["exposure_split_kw"] = [lo, hi]
    for name, sel in (("exposed", P >= hi), ("partly", (P >= lo) & (P < hi)), ("sheltered", P < lo), ("all", P >= 0)):
        res["profiles"][name] = M.summary(T, sel)
    for k in ("cliff", "platform", "beach", "flat", "marsh", "spit", "creek"):
        res[k + "_km2"] = round(float(d["coast_" + k].sum() * 64e-6), 3)
    res["stacks_cells"] = int(d["coast_stacks"].sum())
    out = Path(str(path).replace(".npz", ".check.json"))
    out.write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
