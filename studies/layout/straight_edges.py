"""Find straight stretches on a finished run: coast, lake shore and the 150 m contour (the foot of the uplands).

A stretch is listed when the line stays within TOL km of a straight chord for LEN km or more. Real coasts have a few
such reaches (fault coasts, long sand beaches; the Coorong, the Landes coast of Gascony, the Great Glen), so every hit
is to be judged by eye, not deleted blindly. Drawn outlines that survive the model show up here.

    python3 studies/layout/straight_edges.py out/planet/L0_64_northwest.npz [--tol 0.1] [--len 4] [--box x0 x1 y0 y1]

Prints one line per stretch: kind, land, length km, start and end x, y in world km (x east, y south), and a count by
land and kind at the end. With --json PATH the list is also written as JSON.
"""
from __future__ import annotations

import argparse
import json
import sys

import numpy as np
from scipy import ndimage as ndi
from skimage import measure


def lines(npz: dict, contour_m: float = 150.0):
    """Yield (kind, polyline in world km as (n, 2) x, y) for coast, lake shore and the contour."""
    h = npz["h"].astype(np.float32)
    dx, x0, z0 = float(npz["dx"]), float(npz["x0"]), float(npz["z0"])
    ocean = npz["ocean"].astype(bool)
    surf = npz["surf"].astype(np.float32)
    lake = (~ocean) & (surf - h > 0.5)
    lake = ndi.binary_opening(lake, iterations=1)
    lake_lab, n = ndi.label(lake)
    if n:                                                             # lakes of at least 0.25 km2
        size = ndi.sum(np.ones_like(h), lake_lab, np.arange(1, n + 1)) * (dx / 1000) ** 2
        lake = np.isin(lake_lab, np.flatnonzero(size >= 0.25) + 1)
    land = ~ocean
    fields = [("coast", land.astype(np.float32), 0.5), ("lake", lake.astype(np.float32), 0.5),
              (f"contour{int(contour_m)}", np.where(ocean, -1.0, h), contour_m)]
    for kind, f, lvl in fields:
        f = np.pad(f, 1, mode="edge")
        for c in measure.find_contours(f, lvl):
            c = c - 1.0
            xy = np.stack([(x0 + (c[:, 1] + 0.5) * dx) / 1000.0, (z0 + (c[:, 0] + 0.5) * dx) / 1000.0], 1)
            edge = (c[:, 0] < 3) | (c[:, 1] < 3) | (c[:, 0] > h.shape[0] - 4) | (c[:, 1] > h.shape[1] - 4)
            cut = np.flatnonzero(np.diff(edge.astype(np.int8)) != 0) + 1     # drop the run box's own border
            for part, e in zip(np.split(xy, cut), np.split(edge, cut)):
                if not e[0]:
                    yield kind, part


def straight_runs(xy: np.ndarray, tol: float, min_len: float, stride: int = 3):
    """Maximal stretches of the polyline that stay within tol of their chord and are at least min_len long."""
    n = len(xy)
    if n < 3:
        return []
    seg = np.hypot(*np.diff(xy, axis=0).T)
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    if cum[-1] < min_len:
        return []
    out = []
    i = 0
    while i < n - 2:
        j = i + 2
        best = None
        step = 4
        while j < n:
            a, b = xy[i], xy[j]
            v = b - a
            L = np.hypot(*v)
            if L < 1e-9:
                j += step
                continue
            p = xy[i:j + 1] - a
            d = np.abs(p[:, 0] * v[1] - p[:, 1] * v[0]) / L
            if d.max() > tol:
                break
            best = j
            j += step
        if best is not None and np.hypot(*(xy[best] - xy[i])) >= min_len:
            out.append((i, best, float(np.hypot(*(xy[best] - xy[i])))))
            i = best
        else:
            i += stride
    return out


def land_at(npz, xy):
    lid = npz["land_id"]
    dx, x0, z0 = float(npz["dx"]), float(npz["x0"]), float(npz["z0"])
    _, (ri, ci) = ndi.distance_transform_edt(lid >= len(npz["lands"]), return_indices=True)   # land_id is an index into lands; 255 = none
    names = list(npz["lands"])
    r = np.clip(((xy[:, 1] * 1000 - z0) / dx).astype(int), 0, lid.shape[0] - 1)
    c = np.clip(((xy[:, 0] * 1000 - x0) / dx).astype(int), 0, lid.shape[1] - 1)
    k = lid[ri[r, c], ci[r, c]]
    return [str(names[i]) if i < len(names) else "?" for i in k]


def find(path: str, tol: float = 0.1, min_len: float = 4.0, box=None, contour_m: float = 150.0):
    npz = dict(np.load(path))
    hits = []
    for kind, xy in lines(npz, contour_m):
        for i, j, L in straight_runs(xy, tol, min_len):
            a, b = xy[i], xy[j]
            if box is not None:
                mid = (a + b) / 2
                if not (box[0] <= mid[0] <= box[1] and box[2] <= mid[1] <= box[3]):
                    continue
            hits.append(dict(kind=kind, len_km=round(L, 2), x0=round(float(a[0]), 2), y0=round(float(a[1]), 2),
                             x1=round(float(b[0]), 2), y1=round(float(b[1]), 2)))
    if hits:
        mids = np.array([[(h["x0"] + h["x1"]) / 2, (h["y0"] + h["y1"]) / 2] for h in hits])
        for h, nm in zip(hits, land_at(npz, mids)):
            h["land"] = nm
    return sorted(hits, key=lambda h: (h["land"], h["kind"], -h["len_km"]))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("npz")
    ap.add_argument("--tol", type=float, default=0.1)
    ap.add_argument("--len", dest="min_len", type=float, default=4.0)
    ap.add_argument("--contour", type=float, default=150.0)
    ap.add_argument("--box", type=float, nargs=4)
    ap.add_argument("--json")
    a = ap.parse_args()
    hits = find(a.npz, a.tol, a.min_len, a.box, a.contour)
    for h in hits:
        print(f"{h['kind']:<11} {h['land']:<12} {h['len_km']:5.1f} km  ({h['x0']:7.1f}, {h['y0']:6.1f}) to ({h['x1']:7.1f}, {h['y1']:6.1f})")
    count = {}
    for h in hits:
        count.setdefault(h["land"], {}).setdefault(h["kind"], 0)
        count[h["land"]][h["kind"]] += 1
    print("total", len(hits), json.dumps(count))
    if a.json:
        json.dump(hits, open(a.json, "w"), indent=1)
    sys.exit(0)
