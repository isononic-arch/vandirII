"""No strait: the lowest ground between New Vanton's harbour basin and the sea on the far (inner-sea) side (PROPOSAL check).

    python3 -m studies.region.strait_check FILE [FILE ...]

The basin is the sea at (-77.5, -28.5) km; the far sea is any sea cell east of x -70 km that the basin does not reach at
sea level. The pass height is the lowest water level at which the two join (binary search on connected ground under it).
"""
from __future__ import annotations

import sys

import numpy as np
from scipy import ndimage as ndi


def pass_height(path, basin=(-77.5, -28.5), east_km=-70.0, min_far_km2=1.0):
    d = np.load(path)
    h = d["h"].astype(np.float64)
    dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    if "ocean" in d.files:
        h = np.where(d["ocean"], np.minimum(h, 0.0), h)
    r, c = int((basin[1] * 1000 - z0) / dx), int((basin[0] * 1000 - x0) / dx)
    xs = x0 + (np.arange(h.shape[1]) + 0.5) * dx
    lab, _ = ndi.label(h < 0.0)
    far = (h < 0.0) & (xs[None, :] > east_km * 1000) & (lab != lab[r, c])
    size = np.bincount(lab.ravel()) * dx * dx / 1e6                # iteration 1: the far sea is a body of 1 km2 or more,
    far &= size[lab] >= min_far_km2                                 # ... not a rock pool on a shore platform
    if not far.any():
        return None
    lo, hi = 0.0, float(h.max())
    while hi - lo > 0.5:
        L = 0.5 * (lo + hi)
        lab, _ = ndi.label(h < L)
        if lab[r, c] and (lab[far] == lab[r, c]).any():
            hi = L
        else:
            lo = L
    return hi


if __name__ == "__main__":
    for f in sys.argv[1:]:
        p = pass_height(f)
        print(f, "lowest pass from the basin to the far sea:", "no far sea in this file" if p is None else f"{round(p, 1)} m")
