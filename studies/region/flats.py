"""Creeks on flats and small lakes at 8 m, against the 64 m map: the third cut's item 4 checks.

    python3 -m studies.region.flats L0.npz L1.npz x0,x1,y0,y1 [OUT.json]

- creek_sinuosity: creeks draining 0.05 to 2 km2 on flats (ground falling less than 1 % over 200 m) followed 400 m down
  their D8 path: path length over straight distance, median and share under 1.05 (ruler-straight). Low-gradient creeks on
  real floodplains wind at about 1.2 to 1.5 (from memory: Leopold and Wolman's straight class is under 1.05, meandering
  over 1.5).
- lakes: each lake of the 8 m file (riv_lake) larger than 0.01 km2, its area, its overlap with the 64 m lakes (share of
  the union, IoU) and its outline's roughness (perimeter over the perimeter of a circle of the same area). A lake that
  copies a 64 m outline at 8 m has IoU near 1 and the rounded-blocky roughness of the 64 m cells.
- trunk: the flow (m3/s) on the 64 m trunk rivers' lines at 8 m, as studies/region/measure.py.
"""
from __future__ import annotations

import json
import sys

import numpy as np
from scipy import ndimage as ndi

from studies.planet import metrics as mt
from studies.region.measure import cut


def creeks(h, sea, dx=8.0, lo=0.05, hi=2.0, reach_m=400.0):
    mt.DX = dx
    F = mt.fields(np.asarray(h, np.float64), np.asarray(sea, bool))
    area, rec = F["area"], F["rec"].ravel()
    sm = ndi.gaussian_filter(np.asarray(h, np.float64), 200.0 / dx / 2)
    gy, gx = np.gradient(sm, dx)
    flat = np.hypot(gx, gy) < 0.01
    start = np.flatnonzero((F["land"] & flat & (area >= lo) & (area <= hi)).ravel())
    if start.size == 0:
        return dict(n=0)
    start = start[:: max(1, start.size // 4000)]
    ny, nx = h.shape
    out = []
    for i in start:
        e, L, n = i, 0.0, 0
        while L < reach_m and rec[e] >= 0 and rec[e] != e and n < 200:
            r = rec[e]
            L += dx * np.hypot(r // nx - e // nx, r % nx - e % nx)
            e, n = r, n + 1
        if L >= reach_m * 0.9:
            d = dx * np.hypot(e // nx - i // nx, e % nx - i % nx)
            if d > 0:
                out.append(L / d)
    s = np.array(out)
    return dict(n=int(s.size), median=round(float(np.median(s)), 3) if s.size else None,
                share_straight=round(float((s < 1.05).mean()), 3) if s.size else None)


def lakes(lake1, lake0, dx=8.0, min_km2=0.01):
    lab, n = ndi.label(lake1)
    res = []
    for k in range(1, n + 1):
        m = lab == k
        a = m.sum() * dx * dx / 1e6
        if a < min_km2:
            continue
        sl = ndi.find_objects(m.astype(int))[0]
        sl = tuple(slice(max(s.start - 20, 0), s.stop + 20) for s in sl)
        mm, l0 = m[sl], lake0[sl]
        per = (mm ^ ndi.binary_erosion(mm)).sum() * dx
        r, c = np.nonzero(m)
        res.append(dict(x_cell=int(c.mean()), y_cell=int(r.mean()), km2=round(float(a), 3),
                        iou_64m=round(float((mm & l0).sum() / max((mm | l0).sum(), 1)), 2),
                        roughness=round(float(per / (2 * np.sqrt(np.pi * a * 1e6))), 2)))
    return res


def main(argv):
    l0, l1 = np.load(argv[0]), np.load(argv[1])
    box = tuple(float(v) * 1000 for v in argv[2].split(","))
    h1, s1 = cut(l1, box, "h"), cut(l1, box, "ocean").astype(bool)
    h0, s0 = cut(l0, box, "h", 3), cut(l0, box, "ocean", 1) > 0.5
    lake1 = cut(l1, box, "riv_lake").astype(bool) & ~s1
    lake0 = (cut(l0, box, "riv_lake", 0) > 0.5) & ~s0
    out = dict(tile=argv[1], box_km=[v / 1000 for v in box])
    out["creeks_8m"] = creeks(h1, s1)
    out["creeks_64m_interp"] = creeks(h0, s0)
    out["lakes_64m"] = lakes(lake0, lake0)
    out["lakes_8m"] = lakes(lake1, lake0)
    for d in out["lakes_8m"] + out["lakes_64m"]:
        d["x_km"] = round((box[0] + (d.pop("x_cell") + 0.5) * 8) / 1000, 2)
        d["y_km"] = round((box[2] + (d.pop("y_cell") + 0.5) * 8) / 1000, 2)
    js = json.dumps(out, indent=1)
    print(js)
    if len(argv) > 3:
        open(argv[3], "w").write(js)
    return out


if __name__ == "__main__":
    main(sys.argv[1:])
