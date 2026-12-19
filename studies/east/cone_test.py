"""Does the 8 m kernel prefer grid directions? A round cone with random roughness, eroded with the relief-stage settings,
then the angular spectrum of its short waves (PROPOSAL test, iteration 7; for the grid-grain session).

    python3 -m studies.east.cone_test [years] [seed]        # default 60000 years; about 15 s

Prints diagonal over axis power in three wavelength bands (1 = no preference; below 1 = the grid axes are favoured) and
the slope-direction grid bias (1 = none). First result (19 December): 0.29 at 16-40 m, 0.39 at 40-80 m, 0.55 at
80-160 m; slope bias 0.98.
"""

from __future__ import annotations

import sys
import time

import numpy as np
from scipy import ndimage as ndi


def run(years=60000, seed=3, n=600, dx=8.0):
    from sim.transfer import slope_limit_8m, unify
    yy, xx = np.mgrid[:n, :n]
    r = np.hypot(yy - n / 2, xx - n / 2) * dx
    h = np.maximum(0, 600 - r * 0.25) + 5.0                         # a round cone, 14 degrees
    h += np.random.default_rng(seed).normal(0, 1.0, (n, n))
    ocean = r > 2350
    h[ocean] = -5
    sed = np.zeros((n, n), np.float32)
    K = np.full((n, n), 2e-6, np.float32)
    Sc = slope_limit_8m(np.zeros((n, n), int), ["shale"], xx * dx + 30000.0, yy * dx)
    P = np.full((n, n), 0.3, np.float32)
    t0 = time.time()
    hu, _, _ = unify(h, sed, ocean, K, Sc, P, np.zeros((n, n)), dx, years, (1000, 1000), 0, log=None)
    a = hu - ndi.gaussian_filter(hu, 8)
    a[ocean] = 0
    a = a[100:-100, 100:-100]
    F = np.abs(np.fft.fft2(a * np.outer(np.hanning(a.shape[0]), np.hanning(a.shape[1])))) ** 2
    KY, KX = np.meshgrid(np.fft.fftfreq(a.shape[0]), np.fft.fftfreq(a.shape[1]), indexing="ij")
    k = np.hypot(KX, KY)
    ang = np.degrees(np.arctan2(KY, KX)) % 90
    out = {}
    with np.errstate(divide="ignore"):
        wl = np.where(k > 0, 1 / np.where(k > 0, k, 1), np.inf) * dx
    for lo, hi in ((16, 40), (40, 80), (80, 160)):
        ring = (wl >= lo) & (wl < hi)
        dg = ring & (np.abs(ang - 45) < 10)
        ax = ring & ((ang < 10) | (ang > 80))
        out[f"{lo}-{hi} m"] = float(F[dg].mean() / F[ax].mean())
    gy, gx = np.gradient(hu, dx)
    m = ~ocean & (np.hypot(gx, gy) > 0.05)
    A = np.degrees(np.arctan2(gy[m], gx[m])) % 45
    out["slope_grid_bias"] = float((np.minimum(A, 45 - A) <= 3).mean() / (6 / 45))
    out["seconds"] = round(time.time() - t0, 1)
    return out


if __name__ == "__main__":
    a = sys.argv[1:]
    res = run(float(a[0]) if a else 60000, int(a[1]) if len(a) > 1 else 3)
    for k, v in res.items():
        print(f"{k}: {v:.2f}" if isinstance(v, float) else f"{k}: {v}")
