"""Count one-cell stipple at the coast: islets and pools of at most a few cells, as the maps show them (land is h > 0).

    python3 -m studies.planet.stipple FILE [x0 x1 y0 y1 km]

A real coast has sea stacks and ponds, but on a 64 m grid a speck of one to four cells lying within 2 km of the
shore is almost always a numerical leftover, and it reads as noise on the map. Prints counts per 100 km of coast.
"""
from __future__ import annotations

import sys

import numpy as np
from scipy import ndimage as ndi
from skimage.measure import find_contours


def stipple(h: np.ndarray, dx: float, max_cells: int = 4, near_km: float = 2.0) -> dict:
    land = h > 0
    lab, n = ndi.label(land, np.ones((3, 3)))
    size = np.bincount(lab.ravel(), minlength=n + 1)
    main = size >= 200
    main[0] = False
    mainland = main[lab]
    near = ndi.distance_transform_edt(~mainland) * dx / 1000.0 <= near_km
    small = (size <= max_cells)
    small[0] = False
    islet_lab = np.unique(lab[small[lab] & near])
    sea_lab, m = ndi.label(~land, np.ones((3, 3)))
    ssize = np.bincount(sea_lab.ravel(), minlength=m + 1)
    pools = np.unique(sea_lab[(ssize[sea_lab] <= max_cells) & (sea_lab > 0) & near])
    coast_km = sum(np.hypot(*np.diff(c, axis=0).T).sum() for c in find_contours(mainland.astype(float), 0.5)) * dx / 1000.0
    return dict(islets=len(islet_lab), pools=len(pools), coast_km=coast_km,
                islets_per100km=100 * len(islet_lab) / max(coast_km, 1), pools_per100km=100 * len(pools) / max(coast_km, 1))


if __name__ == "__main__":
    d = np.load(sys.argv[1])
    dx = float(d["dx"])
    h = d["h"]
    if len(sys.argv) > 5:
        a, b, c, e = map(float, sys.argv[2:6])
        x0, z0 = float(d["x0"]) / 1000, float(d["z0"]) / 1000
        h = h[int((c - z0) * 1000 / dx):int((e - z0) * 1000 / dx), int((a - x0) * 1000 / dx):int((b - x0) * 1000 / dx)]
    s = stipple(h, dx)
    print(f"{s['islets']} islets and {s['pools']} pools of 1 to 4 cells within 2 km of {s['coast_km']:.0f} km of coast: "
          f"{s['islets_per100km']:.1f} and {s['pools_per100km']:.1f} per 100 km")
