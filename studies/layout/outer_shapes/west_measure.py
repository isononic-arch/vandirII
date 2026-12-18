"""Numbers for West's west coast on a finished run: land and summit per land, a "fingers" share, and New Vanton's harbour.

    python3 studies/layout/outer_shapes/west_measure.py out/planet/L0_64_northwest.npz [--harbour] [--json PATH]

Fingers: a strip of land or water is a "finger" when it is narrower than w and longer than four times w, for w from
0.75 to 4 km (found by opening the land or water mask with a disc of diameter w; what the opening removes is the thin
part). The share is the part of West's sea coast (64 m cells, inside the box below) that lies on such a strip of land
or borders such a strip of water. Real drowned coasts have some (a ria is long and thin), so it is a comparison
between two runs, not a pass mark.

Harbour: the water route from the harbour mouth to its head (through the middle of the water), with its width every
half km, the narrowest place on it, the water behind that narrows, the depth, and the land of the city peninsula
inside the drawn polygon CITY. Points are in world km (x east, y south), set for the 18 December design (PROPOSAL).
"""
from __future__ import annotations

import argparse
import json

import numpy as np
from scipy import ndimage as ndi
from skimage import graph, measure
from skimage.morphology import disk

BOX = (-96.0, -40.0, -48.0, -4.0)            # West and its west-coast water, world km x0, x1, y0, y1
MOUTH, HEAD = (-85.6, -30.4), (-76.2, -28.9)  # outer end of the harbour mouth, head of the basin (world km)
CITY = [(-84.2, -31.0), (-82.6, -32.3), (-81.0, -32.4), (-80.0, -31.6), (-80.6, -30.6), (-82.4, -30.2)]  # the city peninsula, cut off at its neck
FRAME = (-92.0, -72.0, -36.0, -20.0)          # the harbour and its outer bay, for island counts


class Run:
    def __init__(self, path):
        d = np.load(path)
        self.d, self.dx = d, float(d["dx"]) / 1000.0
        self.x0, self.z0 = float(d["x0"]) / 1000.0, float(d["z0"]) / 1000.0
        self.h, self.ocean = d["h"].astype(np.float32), d["ocean"].astype(bool)
        self.lands = [str(s) for s in d["lands"]]
        self.land_id = d["land_id"]

    def rc(self, x, y):
        return int(round((y - self.z0) / self.dx - 0.5)), int(round((x - self.x0) / self.dx - 0.5))

    def window(self, box):
        r0, c0 = self.rc(box[0], box[2])
        r1, c1 = self.rc(box[1], box[3])
        return slice(max(r0, 0), r1), slice(max(c0, 0), c1)


def lands(run):
    """Land area (km2) and summit (m) of each named land: all its ground above the sea, and its biggest piece."""
    out = {}
    a = run.dx ** 2
    for i, name in enumerate(run.lands):
        m = (run.land_id == i) & ~run.ocean
        if not m.any():
            continue
        lab, n = ndi.label(m)
        big = np.bincount(lab.ravel())[1:].max() if n else 0
        out[name] = dict(land_km2=round(float(m.sum() * a), 1), main_km2=round(float(big * a), 1), summit_m=round(float(run.h[m].max()), 0))
    return out


def fingers(run, box=BOX, widths=(0.75, 1.0, 1.5, 2.0, 3.0, 4.0), min_km2=0.3):
    sl = run.window(box)
    sea = run.ocean[sl]
    land = ~sea
    west = run.land_id[sl] == run.lands.index("west")
    coast = land & ndi.binary_dilation(sea) & ndi.binary_dilation(west, iterations=40)
    hit_land = np.zeros_like(land)
    hit_water = np.zeros_like(land)
    count = {"land": 0, "water": 0}
    for w in widths:
        r = max(1, int(round(w / 2 / run.dx)))
        for kind, X, hit in (("land", land, hit_land), ("water", sea, hit_water)):
            thin = X & ~ndi.binary_opening(np.pad(X, r + 1, mode="edge"), disk(r))[r + 1: -r - 1, r + 1: -r - 1]
            lab, n = ndi.label(thin)
            for p in measure.regionprops(lab):
                if p.area * run.dx ** 2 < min_km2:
                    continue
                if p.axis_major_length * run.dx > 4 * w:
                    hit[lab == p.label] = True
                    count[kind] += 1
    on = coast & (hit_land | ndi.binary_dilation(hit_water))
    straight = None
    return dict(coast_km=round(float(coast.sum() * run.dx), 1), finger_share=round(float(on.sum() / max(coast.sum(), 1)), 3),
                finger_land_strips=count["land"], finger_water_strips=count["water"])


def harbour(run, mouth=MOUTH, head=HEAD, city=CITY):
    box = (min(mouth[0], head[0]) - 4, max(mouth[0], head[0]) + 4, min(mouth[1], head[1]) - 5, max(mouth[1], head[1]) + 5)
    sl = run.window(box)
    sea = run.ocean[sl]
    h = run.h[sl]
    dt = ndi.distance_transform_edt(sea) * run.dx
    r0, c0 = sl[0].start, sl[1].start
    a, b = run.rc(*mouth), run.rc(*head)
    a, b = (a[0] - r0, a[1] - c0), (b[0] - r0, b[1] - c0)

    def snap(p):                                                    # nearest water cell
        if sea[p]:
            return p
        rr, cc = np.nonzero(sea)
        k = np.argmin((rr - p[0]) ** 2 + (cc - p[1]) ** 2)
        return int(rr[k]), int(cc[k])
    a, b = snap(a), snap(b)
    cost = np.where(sea, 1.0 / np.maximum(dt, run.dx) ** 1.5, 1e6)
    path, _ = graph.route_through_array(cost, a, b, fully_connected=True, geometric=True)
    path = np.array(path)
    if (~sea[path[:, 0], path[:, 1]]).any():
        return dict(open=False, note="no water route from mouth to head")
    seg = np.hypot(*np.diff(path, axis=0).T) * run.dx
    s = np.concatenate([[0], np.cumsum(seg)])
    width = 2 * dt[path[:, 0], path[:, 1]]
    prof = [round(float(np.interp(t, s, width)), 2) for t in np.arange(0, s[-1], 0.5)]
    inner = (s > 1.0) & (s < s[-1] - 1.0)                           # the narrows: narrowest place away from both ends
    k = np.flatnonzero(inner)[np.argmin(width[inner])] if inner.any() else 0
    # the basin: water reached from the head without passing the narrows
    cut = sea.copy()
    rr, cc = np.ogrid[: sea.shape[0], : sea.shape[1]]
    pr, pc = path[k]
    cut[(rr - pr) ** 2 + (cc - pc) ** 2 <= (width[k] / run.dx) ** 2] = False
    lab, _ = ndi.label(cut)
    basin = lab == lab[b] if lab[b] else np.zeros_like(sea)
    bl = ndi.label(basin)[0]
    basin_ok = basin.sum() < 0.5 * sea.sum()                        # not joined back to the open sea round the narrows
    depth = -h[path[:, 0], path[:, 1]]
    # the city peninsula: land inside the drawn polygon
    from matplotlib.path import Path
    ys = run.z0 + (np.arange(sl[0].start, sl[0].stop) + 0.5) * run.dx
    xs = run.x0 + (np.arange(sl[1].start, sl[1].stop) + 0.5) * run.dx
    X, Y = np.meshgrid(xs, ys)
    inside = Path(city).contains_points(np.stack([X.ravel(), Y.ravel()], 1)).reshape(X.shape)
    # width beside the city: the widest the route gets where it passes the peninsula
    near_city = inside.any() and True
    cx, cy = np.mean(np.array(city), 0)
    px, py = run.x0 + (path[:, 1] + c0 + 0.5) * run.dx, run.z0 + (path[:, 0] + r0 + 0.5) * run.dx
    beside = np.hypot(px - cx, py - cy) < 2.5
    return dict(open=True, length_km=round(float(s[-1]), 1), width_profile_km=prof,
                width_beside_city_km=[round(float(width[beside].min()), 2), round(float(width[beside].max()), 2)] if beside.any() else None,
                narrows_km=round(float(width[k]), 2), narrows_at_km=round(float(s[k]), 1),
                narrows_xy=[round(float(px[k]), 1), round(float(py[k]), 1)],
                basin_km2=round(float(basin.sum() * run.dx ** 2), 1) if basin_ok else None,
                depth_m_median=round(float(np.median(depth)), 0), depth_m_max=round(float(depth.max()), 0),
                city_land_km2=round(float((inside & ~sea).sum() * run.dx ** 2), 1))


def islands(run, box=FRAME, min_km2=0.05):
    sl = run.window(box)
    land = ~run.ocean[sl]
    lab, n = ndi.label(land)
    edge = set(np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]])))
    sizes = [float(p.area * run.dx ** 2) for p in measure.regionprops(lab) if p.label not in edge and p.area * run.dx ** 2 >= min_km2]
    return dict(count=len(sizes), sizes_km2=sorted([round(v, 2) for v in sizes], reverse=True)[:12])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("file")
    ap.add_argument("--harbour", action="store_true")
    ap.add_argument("--json")
    a = ap.parse_args()
    run = Run(a.file)
    out = dict(lands=lands(run), fingers=fingers(run))
    if a.harbour:
        out["harbour"] = harbour(run)
        out["islands_in_frame"] = islands(run)
    print(json.dumps(out, indent=1))
    if a.json:
        json.dump(out, open(a.json, "w"), indent=1)
