"""How far the rock fabric moves what must stay put: summits, trough floors, lakes, the coast (PROPOSAL check).

    python3 -m studies.fabric.moves FAB.npz
"""

from __future__ import annotations

import json
import sys

import numpy as np
from scipy import ndimage as ndi


def moves(d, dx=8.0):
    h0 = d["h_before_fabric"].astype(float)
    h = d["h"].astype(float)
    sea = d["ocean"].astype(bool)
    # the water that was there before: the 64 m lakes where the tile has them (new rock-basin lakes are not a moved shore)
    lake = d["lake64"].astype(bool) if "lake64" in d else (d["lake"].astype(bool) if "lake" in d else np.zeros(h.shape, bool))
    dd = h - h0
    land = ~sea & ~lake
    out = {}
    # summits: local maxima of the before ground over 1 km with 100 m of prominence-ish relief around
    r = int(500 / dx)
    pk = (h0 == ndi.maximum_filter(h0, 2 * r + 1)) & land & (h0 - ndi.minimum_filter(h0, 2 * r + 1) > 100)
    pk[:r, :] = pk[-r:, :] = pk[:, :r] = pk[:, -r:] = False
    # the summit's new height: the highest ground within 40 m of it
    hm = ndi.maximum_filter(h, int(80 / dx) | 1)
    sd = (hm - h0)[pk]
    out["summits"] = dict(n=int(pk.sum()), median_m=round(float(np.median(sd)), 1) if sd.size else None,
                          worst_m=round(float(sd[np.argmax(np.abs(sd))]), 1) if sd.size else None)
    # trough floors: land under 8 degrees at the bottom of 500 m of relief within 1.5 km
    gy, gx = np.gradient(h0, dx)
    s = np.degrees(np.arctan(np.hypot(gx, gy)))
    rr = int(1500 / dx)
    floor = land & (s < 8) & (ndi.maximum_filter(h0, 2 * rr + 1) - h0 > 500)
    out["trough_floors"] = dict(cells=int(floor.sum()), mean_m=round(float(dd[floor].mean()), 2) if floor.any() else None,
                                p99_abs_m=round(float(np.percentile(np.abs(dd[floor]), 99)), 1) if floor.any() else None)
    # lakes and coast: water cells are not changed; land next to water
    shore = ndi.binary_dilation(sea | lake, iterations=2) & land
    out["shore_land"] = dict(cells=int(shore.sum()), p99_abs_m=round(float(np.percentile(np.abs(dd[shore]), 99)), 2),
                             new_below_sea=int(((h <= 0) & (h0 > 0) & land).sum()))
    lk = lake & ("surf" in d)
    if "surf" in d and lake.any():
        # a lake spills only if its rim is cut below its surface: lowest new ground on a 1-cell ring round each lake
        ring = ndi.binary_dilation(lake) & ~lake & ~sea
        lab, n = ndi.label(lake)
        surf = d["surf"].astype(float)
        rim_new = ndi.minimum(np.where(ring, h, np.inf), ndi.label(ndi.binary_dilation(lake))[0], None)
        out["lakes"] = dict(n=int(n))
    s0_ = np.degrees(np.arctan(np.hypot(*np.gradient(h0, dx))))
    s1_ = np.degrees(np.arctan(np.hypot(*np.gradient(h, dx))))
    out["slope_land"] = dict(p50_before=round(float(np.percentile(s0_[land], 50)), 1), p50_after=round(float(np.percentile(s1_[land], 50)), 1),
                             p90_before=round(float(np.percentile(s0_[land], 90)), 1), p90_after=round(float(np.percentile(s1_[land], 90)), 1))
    out["walls"] = dict(change_p01_m=round(float(np.percentile(dd[land], 1)), 1), change_p99_m=round(float(np.percentile(dd[land], 99)), 1),
                        max_cut_m=round(float(-dd.min()), 1), max_raise_m=round(float(dd.max()), 1))
    i = np.unravel_index(np.argmin(dd), dd.shape)
    out["walls"]["max_cut_at_km"] = [round((float(d["x0"]) + (i[1] + 0.5) * dx) / 1000, 2), round((float(d["z0"]) + (i[0] + 0.5) * dx) / 1000, 2)]
    return out


if __name__ == "__main__":
    print(json.dumps(moves(np.load(sys.argv[1])), indent=1))
