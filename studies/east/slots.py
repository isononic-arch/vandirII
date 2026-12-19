"""Straight slots: narrow trenches cut deep into 8 m ground along a straight line (the "ruler lines" in the lead's
review of round 4). A slot cell is cut more than depth_m below the ground's grey closing over a disc of width_m (a
trench narrower than width_m); slot cells are joined into pieces, and a piece is a straight slot when it is at least
min_len_m long, at least `aspect` times as long as wide, and lies within tol_deg of a grid bearing (0, 45, 90, 135).
Real 10 m dry ground (John Day, Diablo, Book Cliffs) has none.

    python3 -m studies.east.slots out/region/L1_east_dry.npz [more.npz ...]   -> counts, and the largest slots' world positions
"""
from __future__ import annotations

import sys

import numpy as np
from scipy import ndimage as ndi


def slot_cells(h, dx=8.0, width_m=56.0, depth_m=4.0):
    r = int(round(width_m / dx / 2))
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    close = ndi.grey_closing(np.asarray(h, np.float64), footprint=(xx * xx + yy * yy) <= r * r)
    return close - h > depth_m


def straight_slots(h, sea=None, dx=8.0, width_m=56.0, depth_m=4.0, min_len_m=200.0, aspect=8.0, tol_deg=6.0):
    """Returns (slot cells, straight-slot cells, list of pieces: dict(row, col, length_m, bearing_deg, cells))."""
    cells = slot_cells(h, dx, width_m, depth_m)
    if sea is not None:
        cells &= ~sea
    lab, n = ndi.label(cells, structure=np.ones((3, 3)))
    straight = np.zeros(cells.shape, bool)
    pieces = []
    for k, sl in enumerate(ndi.find_objects(lab), start=1):
        m = lab[sl] == k
        if m.sum() < min_len_m / dx:
            continue
        r, c = np.nonzero(m)
        y, x = (r - r.mean()) * dx, (c - c.mean()) * dx
        cov = np.cov(np.vstack([x, y]))
        w, v = np.linalg.eigh(cov)
        length = 4.0 * np.sqrt(max(w[1], 0.0))                   # full length of a uniform bar: sqrt(12 var) ~ 3.5 to 4 sd
        width = max(4.0 * np.sqrt(max(w[0], 0.0)), dx)
        bearing = float(np.degrees(np.arctan2(v[0, 1], v[1, 1])) % 180.0)   # 0 = north-south (along rows), 90 = east-west
        off = min(abs(((bearing - a) + 90) % 180 - 90) for a in (0.0, 45.0, 90.0, 135.0))
        if length >= min_len_m and length / width >= aspect and off <= tol_deg:
            straight[sl] |= m
            pieces.append(dict(row=int(r.mean()) + sl[0].start, col=int(c.mean()) + sl[1].start, length_m=round(length),
                               bearing_deg=round(bearing), cells=int(m.sum())))
    pieces.sort(key=lambda p: -p["cells"])
    return cells, straight, pieces


def report(path, top=5):
    d = np.load(path)
    h, sea = d["h"].astype(np.float64), d["ocean"]
    x0, z0, dx = float(d["x0"]), float(d["z0"]), float(d["dx"])
    cells, straight, pieces = straight_slots(h, sea, dx)
    land_km2 = float((~sea).sum()) * dx * dx / 1e6
    print(f"{path}: slot cells {int(cells.sum())}, straight-slot cells {int(straight.sum())} in {len(pieces)} pieces "
          f"({straight.sum() * dx / 1000 / max(land_km2, 1e-9):.3f} km per km2 of land)")
    for p in pieces[:top]:
        print(f"   x {(x0 + (p['col'] + 0.5) * dx) / 1000:.2f} km, y {(z0 + (p['row'] + 0.5) * dx) / 1000:.2f} km: "
              f"{p['length_m']} m long, bearing {p['bearing_deg']} deg, {p['cells']} cells")
    return cells, straight, pieces


if __name__ == "__main__":
    for f in sys.argv[1:]:
        report(f)
