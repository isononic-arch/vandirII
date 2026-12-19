"""Numbers for a regional (8 m) tile: agreement with the 64 m whole map, and realism against real 8 m terrain.

    python3 -m studies.region.measure L0.npz L1_tile.npz x0,x1,y0,y1 [OUT.json]

x0,x1,y0,y1 (world km) is the tile without its margin. Realism numbers come from studies/planet/metrics.py, run at
8 m on the tile (`tile_metrics`), on the 64 m ground interpolated to 8 m over the same tile, and on the real tiles in
out/region/real_*_8.npz (studies/region/real.py), cut to the same size.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from sim.region import up
from sim.tectonics import load_config
from studies.planet import metrics as mt

ROOT = Path(__file__).resolve().parents[2]
KEYS = ["max_m", "slope_med", "slope_p90", "steep35", "flat5", "relief1_med", "dd_km_per_km2", "theta", "hack_h",
        "valley_spacing_km", "beta"]


def realism(h, sea, dx=8.0):
    mt.DX = float(dx)
    F = mt.fields(np.asarray(h, np.float64), np.asarray(sea, bool))
    m, notes, _ = mt.tile_metrics(F, (slice(0, h.shape[0]), slice(0, h.shape[1])))
    m["steep35"] = float((F["slope"][F["land"]] > 35).mean())
    return {k: (round(float(m[k]), 3) if k in m and np.isfinite(m[k]) else None) for k in KEYS}


def drainage_km2(recv, dx, inside=None):
    """Upstream area (km2) of every cell from a receiver grid (flat indices, -1 or itself for none): cells are passed
    on in waves, each wave the cells whose donors are all done, so the loop runs once per cell of the longest path.
    Cells outside `inside` (if given) add no area."""
    rv = np.asarray(recv).ravel().astype(np.int64)
    n = rv.size
    ok = (rv >= 0) & (rv != np.arange(n))
    rv = np.where(ok, rv, -1)
    area = np.full(n, dx * dx / 1e6)
    if inside is not None:
        area = area * np.asarray(inside).ravel()
    left = np.bincount(rv[ok], minlength=n)
    front = np.flatnonzero(left == 0)
    while front.size:
        front = front[rv[front] >= 0]
        tgt = rv[front]
        np.add.at(area, tgt, area[front])
        np.subtract.at(left, tgt, 1)
        tgt = np.unique(tgt)
        front = tgt[left[tgt] == 0]
    return area.reshape(np.shape(recv))


def cut(d, box_m, key, order=1):
    """A key of a run file over box_m (metres, on 8 m lines), at 8 m (interpolated if the file is coarser)."""
    dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    f = int(round(dx / 8))
    pad = 3
    r0, c0 = int(np.floor((box_m[2] - z0) / dx)) - pad, int(np.floor((box_m[0] - x0) / dx)) - pad
    r1, c1 = int(np.ceil((box_m[3] - z0) / dx)) + pad, int(np.ceil((box_m[1] - x0) / dx)) + pad
    a = d[key][r0:r1, c0:c1]
    if f > 1:
        a = up(a.astype(np.float32), f, order)
    i0, j0 = int(round((box_m[2] - z0 - r0 * dx) / 8)), int(round((box_m[0] - x0 - c0 * dx) / 8))
    ny, nx = int(round((box_m[3] - box_m[2]) / 8)), int(round((box_m[1] - box_m[0]) / 8))
    return a[i0:i0 + ny, j0:j0 + nx]


def coast_offset_m(sea_a, sea_b, dx=8.0):
    """Median and 90th percentile distance (m) from each coastline cell of b to the nearest coastline of a."""
    ca = sea_a ^ ndi.binary_erosion(sea_a, border_value=1)
    cb = sea_b ^ ndi.binary_erosion(sea_b, border_value=1)
    ca[[0, -1], :] = ca[:, [0, -1]] = False
    cb[[0, -1], :] = cb[:, [0, -1]] = False
    d = ndi.distance_transform_edt(~ca) * dx
    v = d[cb]
    return (round(float(np.median(v)), 1), round(float(np.percentile(v, 90)), 1)) if v.size else (None, None)


def summits(h, sea, n=5, sep_km=2.0, dx=8.0):
    """The n highest peaks at least sep_km apart: (x index, y index, height)."""
    z = np.where(sea, -1e9, h)
    k = int(sep_km * 1000 / dx) | 1
    peaks = (z == ndi.maximum_filter(z, k)) & ~sea
    e = int(300 / dx) + 1                                  # iteration 1: a 'peak' on the box's edge is a hill cut off by
    peaks[:e], peaks[-e:], peaks[:, :e], peaks[:, -e:] = False, False, False, False   # ... the box, not a summit
    r, c = np.nonzero(peaks)
    o = np.argsort(-z[r, c])[:n]
    return [(int(r[i]), int(c[i]), float(z[r[i], c[i]])) for i in o]


def main(argv):
    l0, l1 = np.load(argv[0]), np.load(argv[1])
    x0, x1, y0, y1 = (float(v) * 1000 for v in argv[2].split(","))
    box = (x0, x1, y0, y1)
    h0, h1 = cut(l0, box, "h", 3), cut(l1, box, "h")
    s0, s1 = cut(l0, box, "ocean", 1) > 0.5, cut(l1, box, "ocean").astype(bool)
    q0, q1 = cut(l0, box, "q", 1), cut(l1, box, "q")
    lake0 = (cut(l0, box, "riv_lake", 0) > 0.5) & ~s0        # lakes the river step kept (river water itself is not a lake)
    lake1 = cut(l1, box, "riv_lake").astype(bool) & ~s1
    out = dict(tile=argv[1], box_km=[v / 1000 for v in box])
    out["land_km2"] = dict(l0=round(float((~s0).sum() * 64e-6), 2), l1=round(float((~s1).sum() * 64e-6), 2))
    out["lake_km2"] = dict(l0=round(float(lake0.sum() * 64e-6), 3), l1=round(float(lake1.sum() * 64e-6), 3))
    out["coast_offset_m"] = dict(zip(("median", "p90"), coast_offset_m(s0, s1)))
    pk0 = summits(h0, s0)
    out["summits"] = []
    for r, c, z in pk0:                                         # the 8 m summit within 300 m of each 64 m summit
        w = h1[max(r - 37, 0): r + 38, max(c - 37, 0): c + 38]
        out["summits"].append(dict(x_km=round((x0 + (c + 0.5) * 8) / 1000, 2), y_km=round((y0 + (r + 0.5) * 8) / 1000, 2),
                                   l0_m=round(z), l1_m=round(float(w.max())), diff_pct=round(100 * (float(w.max()) - z) / z, 1)))
    # trunk rivers: the 64 m cells of largest flow at least 1.5 km from the sea (mouths move with the coast). Iteration 1:
    # the 64 m flow is read on its own cell (order 0; bilinear reading smeared a one-cell river 6-12 % low), and the 8 m
    # river is the cell within 750 m whose drainage area (inside the 8 m run's box) is nearest the 64 m cell's, with a
    # small cost for distance (0.05 in |log area ratio| per 250 m), not the most flow within 250 m (which could be a
    # neighbouring branch at a junction). For one round the old readings stay as l0_smeared_m3s and l1_most_within_250m_m3s.
    q0n = cut(l0, box, "q", 0)
    d0, nx0, nz0 = float(l0["dx"]), l0["recv"].shape[1], l0["recv"].shape[0]    # 64 m area counted inside the 8 m run's
    xs = float(l0["x0"]) + (np.arange(nx0) + 0.5) * d0                           # ... work box only (the 8 m run gets the
    zs = float(l0["z0"]) + (np.arange(nz0) + 0.5) * d0                           # ... rest as inflow, not as area)
    wx0, wz0 = float(l1["x0"]), float(l1["z0"])
    wx1, wz1 = wx0 + l1["h"].shape[1] * 8.0, wz0 + l1["h"].shape[0] * 8.0
    inside = ((zs > wz0) & (zs < wz1))[:, None] & ((xs > wx0) & (xs < wx1))[None, :]
    a0 = cut(dict(dx=l0["dx"], x0=l0["x0"], z0=l0["z0"], a=drainage_km2(l0["recv"], d0, inside)), box, "a", 0)
    beyond = cut(dict(dx=l0["dx"], x0=l0["x0"], z0=l0["z0"], a=drainage_km2(l0["recv"], d0, ~inside)), box, "a", 0)   # comes in as inflow
    # the 64 m cell's delivery: its natural flow over the runoff of its catchment (well under 1 where the 64 m routing
    # splits flow at a junction, so its flow there is not a fair yardstick)
    rb = load_config()["run"].get("river_boost", {})
    b0, pw, bm = float(rb.get("from_m3s", 0.12)) * 3.156e7, float(rb.get("power", 0.0)), float(rb.get("max", 400.0))
    qb = l0["q"].astype(np.float64)
    qn = np.where(qb > b0, b0 * (qb / b0) ** (1.0 / (1.0 + pw)), qb) if pw > 0 else qb
    qn = np.where(qn / b0 > bm ** (1.0 / pw), qb / bm, qn) if pw > 0 else qn
    sup = drainage_km2(l0["recv"], d0, inside * np.maximum(l0["runoff"], 0.0)) * 1e6     # m3/yr
    deliv = cut(dict(dx=l0["dx"], x0=l0["x0"], z0=l0["z0"], a=qn / np.maximum(sup, 1.0)), box, "a", 0)
    a1 = cut(dict(dx=l1["dx"], x0=l1["x0"], z0=l1["z0"], a=drainage_km2(l1["recv"], float(l1["dx"]))), box, "a")
    inland = ndi.distance_transform_edt(~(s0 | s1)) * 8.0 > 1500.0
    land_q0 = np.where(inland & ~lake0, q0n, 0)
    smeared = np.where(inland & ~lake0, q0, 0)
    pts = []
    qq = land_q0.copy()
    for _ in range(6):
        r, c = np.unravel_index(np.argmax(qq), qq.shape)
        if qq[r, c] <= 0:
            break
        win = (slice(max(r - 31, 0), r + 32), slice(max(c - 31, 0), c + 32))
        w = np.where(~s1, q1, 0)[win]
        wa = (slice(max(r - 94, 0), min(r + 95, q1.shape[0])), slice(max(c - 94, 0), min(c + 95, q1.shape[1])))   # match within 750 m: area first, then nearness
        ii, jj = np.mgrid[wa[0], wa[1]]
        miss = np.where(~s1[wa] & (q1[wa] > 0), np.abs(np.log(np.maximum(a1[wa], 1e-6) / max(a0[r, c], 1e-6))), np.inf)
        miss = miss + 0.05 * np.hypot(ii - r, jj - c) * 8.0 / 250.0
        i, j = np.unravel_index(np.argmin(miss), miss.shape)
        i, j = np.unravel_index(np.argmin(miss), miss.shape)
        pts.append(dict(x_km=round((x0 + (c + 0.5) * 8) / 1000, 2), y_km=round((y0 + (r + 0.5) * 8) / 1000, 2),
                        l0_m3s=round(float(qq[r, c]) / 3.156e7, 2), l1_m3s=round(float(q1[wa][i, j]) / 3.156e7, 2),
                        l0_km2=round(float(a0[r, c]), 2), l0_delivery=round(float(deliv[r, c]), 3),
                        l0_km2_beyond_box=round(float(beyond[r, c]), 2), l1_km2=round(float(a1[wa][i, j]), 2),
                        l1_offset_m=round(float(np.hypot(wa[0].start + i - r, wa[1].start + j - c)) * 8.0),
                        l0_smeared_m3s=round(float(smeared[win].max()) / 3.156e7, 2), l1_most_within_250m_m3s=round(float(w.max()) / 3.156e7, 2)))
        qq[max(r - 250, 0): r + 250, max(c - 250, 0): c + 250] = 0     # next point at least 2 km away
    out["rivers"] = pts
    out["realism"] = {"64 m interpolated": realism(h0, s0), "8 m regional": realism(h1, s1)}
    n = h1.shape[0]
    for p in sorted((ROOT / "out" / "region").glob("real_*_8.npz")):
        d = np.load(p)
        h, sea = d["h"], d["sea"]
        k = min(n, h.shape[0], h.shape[1])
        out["realism"]["real " + p.stem[5:-2]] = realism(np.nan_to_num(h[:k, :k]), sea[:k, :k])
    js = json.dumps(out, indent=1)
    print(js)
    if len(argv) > 3:
        Path(argv[3]).write_text(js)


if __name__ == "__main__":
    main(sys.argv[1:])
