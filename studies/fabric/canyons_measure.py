"""Measures of limestone canyons (barrancs, calas, wieds) at 8 m, the same code for real ground and ours (PROPOSAL study).

    python3 -m studies.fabric.canyons_measure real                 -> the real coasts (studies.fabric.places, kind "limestone canyons")
    python3 -m studies.fabric.canyons_measure TILE.npz x0,x1,y0,y1 [key]   -> a box of a tile (world km), height array `key` (default h)

  coast_spacing_m  coast length over the number of mouths of valleys draining 0.1 km2 or more
  cove_share       of the mouths draining 0.4 km2 or more, the share lying 100 m or more inside the coast generalised over
                   about 300 m (the sea reaches up the valley: a cala)
  depth_m          median depth of canyons (cells draining 0.4 to 20 km2): the highest ground within 300 m less the floor
  floor_m          median floor width across canyons draining 0.4 km2 or more (cells within 2 m of the floor and under 8 deg)
  sinuosity        canyon length over straight distance, on reaches of 1 km of the canyons draining 0.4 km2 or more
  slope_p90        90th percentile slope of land (deg)
  plateau_med      median slope of land more than 150 m from any valley draining 0.1 km2 (deg)
"""

from __future__ import annotations

import json
import sys

import numpy as np
from scipy import ndimage as ndi

from studies.planet import metrics as mt


def _fields(h, sea, dx):
    from studies.relief.common import pflood
    mt.DX = float(dx)
    z = np.where(sea, np.minimum(h, 0.0), h).astype(np.float64)
    out_ = sea.copy()
    out_[0], out_[-1], out_[:, 0], out_[:, -1] = True, True, True, True
    z = np.where(sea, z, pflood(z, out_, dx))
    return mt.fields(z, sea), z


def measure(h, sea, dx=8.0, mask=None):
    F, z = _fields(h, sea, dx)
    land = F["land"] if mask is None else F["land"] & mask
    A = F["area"]
    s = F["slope"]
    rec = F["rec"].ravel()
    out = dict(slope_p90=round(float(np.percentile(s[land], 90)), 1))
    v01 = land & (A >= 0.1)
    far = ndi.distance_transform_edt(~v01) * dx > 150
    out["plateau_med"] = round(float(np.median(s[land & far])), 1) if (land & far).sum() > 100 else None
    # mouths: valley cells draining >= 0.1 km2 whose receiver is sea
    flat = np.arange(A.size)
    r = rec
    into_sea = np.zeros(A.size, bool)
    ok = r >= 0
    into_sea[ok] = sea.ravel()[r[ok]]
    mouths = (v01.ravel() & into_sea).reshape(A.shape)
    coast = land & ndi.binary_dilation(sea, np.ones((3, 3)))
    if mask is not None:
        coast &= mask
    L = coast.sum() * dx * 0.92                          # cells along a wiggly coast, about one per dx (diagonals counted)
    nm = int(ndi.label(mouths & coast, np.ones((3, 3)))[1])
    out["coast_spacing_m"] = round(float(L / nm), 0) if nm else None
    # coves: mouths draining >= 0.4 km2 where the sea reaches 100 m up the valley: the sea within 100 m of the mouth,
    # on the land side, takes up much of a disc (the inlet) compared with a straight shore
    big = mouths & (A >= 0.4)
    lab, nb = ndi.label(big, np.ones((3, 3)))
    if nb:
        cm = ndi.center_of_mass(big, lab, np.arange(1, nb + 1))
        gl = ndi.gaussian_filter((~sea).astype(float), 150 / dx) > 0.5       # the coast generalised over ~300 m
        din = ndi.distance_transform_edt(gl) * dx                           # how far inside it
        out["cove_share"] = round(float(np.mean([din[int(a), int(b)] >= 100 for a, b in cm])), 2)
        out["big_mouths"] = nb
    # depth: highest ground within 300 m less the floor
    f = 3
    hc = ndi.maximum_filter(z, size=f)[::f, ::f]
    y, x = np.mgrid[-12:13, -12:13]
    hmax = ndi.maximum_filter(hc, footprint=(x * x + y * y <= 12 * 12))
    hmax = np.repeat(np.repeat(hmax, f, 0), f, 1)[: z.shape[0], : z.shape[1]]
    can = land & (A >= 0.4) & (A <= 20) & (z > 2)
    out["depth_m"] = round(float(np.median((hmax - z)[can])), 1) if can.sum() > 20 else None
    # floor width: across the flow at canyon cells, count cells within 2 m of the floor and gentler than 8 deg
    rr, cc = np.nonzero(can)
    if len(rr) > 20:
        rng = np.random.default_rng(0)
        pick = rng.choice(len(rr), min(400, len(rr)), replace=False)
        gy, gx = np.gradient(ndi.gaussian_filter(z, 40 / dx / 2), dx)
        widths = []
        t = np.arange(-40, 41)
        for k in pick:
            i, j = rr[k], cc[k]
            g = np.hypot(gx[i, j], gy[i, j]) + 1e-9
            ux, uy = -gy[i, j] / g, gx[i, j] / g                     # across the valley (along the contour)
            R, C = i + t * uy, j + t * ux
            prof = ndi.map_coordinates(z, [R, C], order=1, mode="nearest")
            sp = ndi.map_coordinates(s, [R, C], order=0, mode="nearest")
            on = (prof - z[i, j] < 2.0) & (sp < 8.0)
            lab1, _ = ndi.label(on)
            widths.append(float((lab1 == lab1[40]).sum() * dx) if on[40] else dx)
        out["floor_m"] = round(float(np.median(widths)), 0)
        out["floor_p75_m"] = round(float(np.percentile(widths, 75)), 0)
    # sinuosity on 1 km reaches: follow receivers 125 cells from canyon heads' downstream cells
    sins = []
    rr2, cc2 = np.nonzero(land & (A >= 0.4))
    if len(rr2):
        rng = np.random.default_rng(1)
        for k in rng.choice(len(rr2), min(300, len(rr2)), replace=False):
            p = rr2[k] * A.shape[1] + cc2[k]
            path = [p]
            for _ in range(int(1000 / dx)):
                q = rec[path[-1]]
                if q < 0 or sea.ravel()[q]:
                    break
                path.append(q)
            if len(path) * dx < 600:
                continue
            ys, xs = np.divmod(np.array(path), A.shape[1])
            length = np.hypot(np.diff(ys), np.diff(xs)).sum() * dx
            straight = np.hypot(ys[-1] - ys[0], xs[-1] - xs[0]) * dx
            sins.append(length / max(straight, dx))
        out["sinuosity"] = round(float(np.median(sins)), 2) if sins else None
    return out


def main(args):
    if args[0] == "real":
        from studies.fabric.places import PLACES
        from studies.fabric.real import load
        rows = {}
        for p in PLACES:
            if p.get("kind") != "limestone canyons":
                continue
            h, sea = load(p["name"])
            rows[p["name"]] = measure(h, sea)
            print(p["name"], rows[p["name"]], flush=True)
        return rows
    d = np.load(args[0])
    key = args[2] if len(args) > 2 else "h"
    dx = float(d["dx"])
    h = d[key].astype(float)
    sea = d["ocean"].astype(bool)
    x0, x1, y0, y1 = [float(v) * 1000 for v in args[1].split(",")]
    r0, r1 = int((y0 - float(d["z0"])) / dx), int((y1 - float(d["z0"])) / dx)
    c0, c1 = int((x0 - float(d["x0"])) / dx), int((x1 - float(d["x0"])) / dx)
    r = measure(h[r0:r1, c0:c1], sea[r0:r1, c0:c1], dx)
    print(json.dumps(r))
    return r


if __name__ == "__main__":
    main(sys.argv[1:])
