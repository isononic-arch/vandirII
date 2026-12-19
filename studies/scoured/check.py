"""Checks the scoured step must pass (PROPOSAL work).

    python3 -m studies.scoured.check moves TILE.npz            summits, trough floors, sea, walls: how far they moved
    python3 -m studies.scoured.check seam A.npz B.npz          two overlapping tiles: do they agree in the overlap?
    python3 -m studies.scoured.check streaks TILE.npz cx,cy km  the 64 m map's diagonal streaks, before and after the step

moves: summits are cells highest within 1 km on land (the whole window inside the tile); trough floors are cells on 64 m
rivers of 0.3 m3/s or more lying 150 m or more below the highest ground within 1.5 km; walls are land steeper than 28 degrees. New sea: land before that is at or below 0 m
after. The change is the step's own (scoured_dz); the water step that follows is North's.
streaks: in a square of the tile, the ground with its plane removed, Hann-windowed and transformed; the power at
wavelengths 256 to 640 m in the two diagonal sectors (within 22.5 degrees of 45 and 135) over the power in the two axis
sectors (within 22.5 degrees of 0 and 90). 1.0 means no preference; the 64 m map's diagonal ripple raises it.
seam: on the cells both tiles hold, the share within 0.01 m and 1 m and the largest difference, for land.
"""

from __future__ import annotations

import json
import sys

import numpy as np
from scipy import ndimage as ndi


def moves(path):
    d = np.load(path)
    dx = float(d["dx"])
    h, hb = d["h"].astype(float), d["h_before_scoured"].astype(float)
    sea = d["ocean"].astype(bool)
    land = ~sea
    dz = d["scoured_dz"].astype(float)        # this step's own change (the water step after it fills small hollows)
    n = int(1000 / dx) | 1
    inside = np.zeros(hb.shape, bool)
    inside[n // 2:-(n // 2), n // 2:-(n // 2)] = True        # a summit's whole 1 km window lies in the tile
    top = (hb >= ndi.maximum_filter(hb, n) - 0.01) & land & inside
    # trough floors: on a 64 m river and at least 150 m below the highest ground within 1.5 km (sim.iceforms' trough rule)
    floor = land & (d["q64"] > 0.3 * 3.156e7) & (hb < ndi.maximum_filter(hb, int(3000 / dx) | 1) - 150.0)
    gy, gx = np.gradient(hb, dx)
    wall = land & (np.degrees(np.arctan(np.hypot(gx, gy))) > 28)
    act = d["scoured_w"] > 0.5
    r = dict(summits=dict(n=int(top.sum()), max_abs_m=round(float(np.abs(dz[top]).max()) if top.any() else 0.0, 2)),
             trough_floors=dict(cells=int(floor.sum()), p99_abs_m=round(float(np.percentile(np.abs(dz[floor]), 99)) if floor.any() else 0.0, 2),
                                max_abs_m=round(float(np.abs(dz[floor]).max()) if floor.any() else 0.0, 2)),
             walls=dict(cells=int(wall.sum()), p99_abs_m=round(float(np.percentile(np.abs(dz[wall]), 99)) if wall.any() else 0.0, 2)),
             new_sea_cells=int((land & (hb > 0) & (hb + dz <= 0)).sum()),             # by this step; North's water step after it rounds 64 m lake shores
             acted_km2=round(float(act.sum() * dx * dx / 1e6), 2),
             acted=dict(p1=round(float(np.percentile(dz[act], 1)), 1), p99=round(float(np.percentile(dz[act], 99)), 1),
                        rms=round(float(dz[act].std()), 2)) if act.any() else {},
             long_wave_600m_max=round(float(np.abs(ndi.gaussian_filter(dz, 300 / dx)).max()), 2))
    print(json.dumps(r, indent=1))
    return r


def seam(a, b):
    A, B = np.load(a), np.load(b)
    dx = float(A["dx"])
    ox = int(round((float(B["x0"]) - float(A["x0"])) / dx))
    oz = int(round((float(B["z0"]) - float(A["z0"])) / dx))
    ha, hb = A["h"], B["h"]
    r0, c0 = max(0, oz), max(0, ox)
    r1, c1 = min(ha.shape[0], oz + hb.shape[0]), min(ha.shape[1], ox + hb.shape[1])
    if r1 <= r0 or c1 <= c0:
        raise SystemExit("no overlap")
    sa = np.s_[r0:r1, c0:c1]
    sb = np.s_[r0 - oz:r1 - oz, c0 - ox:c1 - ox]
    land = ~A["ocean"][sa] & ~B["ocean"][sb]
    d = np.abs(ha[sa].astype(float) - hb[sb].astype(float))[land]
    la, lb = A["lake"][sa][land], B["lake"][sb][land]
    r = dict(overlap_km2=round(float(land.sum() * dx * dx / 1e6), 2), within_0_01m=round(float((d <= 0.01).mean()), 5),
             within_1m=round(float((d <= 1).mean()), 5), max_m=round(float(d.max()), 3), lakes_agree=round(float((la == lb).mean()), 5))
    print(json.dumps(r))
    return r


def diag_ratio(h, dx=8.0, wl=(256.0, 640.0)):
    n = min(h.shape)
    z = h[:n, :n].astype(float)
    yy, xx = np.mgrid[:n, :n]
    A = np.c_[xx.ravel(), yy.ravel(), np.ones(n * n)]
    z = z - (A @ np.linalg.lstsq(A, z.ravel(), rcond=None)[0]).reshape(n, n)
    w = np.hanning(n)
    P = np.abs(np.fft.fftshift(np.fft.fft2(z * w[:, None] * w[None, :]))) ** 2
    k = np.fft.fftshift(np.fft.fftfreq(n, dx))
    KX, KY = np.meshgrid(k, k)
    kr = np.hypot(KX, KY)
    band = (kr >= 1 / wl[1]) & (kr <= 1 / wl[0])
    ang = np.degrees(np.arctan2(KY, KX)) % 90.0
    diag = band & (np.abs(ang - 45) < 22.5)
    axis = band & ~diag
    return float(P[diag].sum() / max(P[axis].sum(), 1e-12))


def streaks(path, cx, cy, km):
    d = np.load(path)
    dx = float(d["dx"])
    n = int(km * 1000 / dx)
    c = int((cx * 1000 - float(d["x0"])) / dx) - n // 2
    r = int((cy * 1000 - float(d["z0"])) / dx) - n // 2
    sl = np.s_[max(r, 0):r + n, max(c, 0):c + n]
    out = dict(before=round(diag_ratio(d["h_before_scoured"][sl], dx), 2), after=round(diag_ratio(d["h"][sl], dx), 2))
    if "h64" in d:
        out["map_64m"] = round(diag_ratio(d["h64"][sl], dx), 2)
    print(json.dumps(out))
    return out


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "moves":
        moves(a[1])
    elif a[0] == "streaks":
        cx, cy = (float(v) for v in a[2].split(","))
        streaks(a[1], cx, cy, float(a[3]))
    else:
        seam(a[1], a[2])
