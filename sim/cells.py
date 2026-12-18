"""Process models for river features that are not lines (PROPOSAL): braided reaches and deltas, each run on its own
fine grid in a window round the feature, seeded from the 64 m ground and the river's boosted flow and sand.

Both use Murray and Paola's (1994, Nature 371) cellular rules (sim/cells.c): water in each cell is shared among the
three cells downstream in proportion to slope^n, sand moves as a power of stream power, and the bed rises or falls
with the difference between sand in and sand out, with a little sand moving sideways down the slope.

* A braided reach runs on a grid that follows the river's valley axis. Threads that split and rejoin round
  lens-shaped bars, and the width of the gravel plain, come out of the run (the Tagliamento, the Rakaia).
* A delta runs on a polar grid round the apex. Where the river meets still water the slope vanishes, sand drops,
  a mouth bar forms and splits the flow; the channels push out, fill and switch, building lobes of sand into the sea,
  with waves smoothing the front (in the spirit of DeltaRCM, Liang, Voller and Paola 2015; this is the simpler
  Murray and Paola routing, not DeltaRCM's random walks). The sand is the river's supply over `delta_years`.

Each result is a PATCH: a small regular raster (ground, water level, class) with its origin and cell size, which
the 1 m stage reads where it exists.
"""
from __future__ import annotations

import ctypes
import subprocess
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

_HERE = Path(__file__).resolve().parent
_LIB = None
WALL = 1e9
YEAR = 3.156e7


def _lib():
    global _LIB
    if _LIB is None:
        src, so = _HERE / "cells.c", _HERE / "_cells.so"
        if not so.exists() or so.stat().st_mtime < src.stat().st_mtime:
            subprocess.run(["gcc", "-O3", "-march=native", "-shared", "-fPIC", "-o", str(so), str(src), "-lm"], check=True)
        lib = ctypes.CDLL(str(so))
        f64 = np.ctypeslib.ndpointer(np.float64, flags="C")
        lib.mp_run.argtypes = [ctypes.c_int, ctypes.c_int, f64, f64, f64, f64, ctypes.c_double, ctypes.c_int] + \
            [ctypes.c_double] * 10 + [f64, ctypes.c_uint]
        lib.mp_run.restype = None
        _LIB = lib
    return _LIB


def run(z, ds, dn, qin, qs_in, iters, c, sea=-1e9, wave_k=0.0, seed=1, K=1.0):
    """Run the cellular model in place on z (rows downstream). Returns the mean discharge per cell."""
    z = np.ascontiguousarray(z, np.float64)
    qmean = np.zeros_like(z)
    nr, nc = z.shape
    _lib().mp_run(nr, nc, z, np.ascontiguousarray(ds, np.float64), np.ascontiguousarray(dn, np.float64),
                  np.ascontiguousarray(qin, np.float64), float(qs_in), int(iters), float(c["mp_n"]), float(c["mp_m"]), float(K),
                  float(c["mp_C"]), float(c["mp_lateral"]), 1.0, float(c["mp_maxdz"]), float(sea), float(wave_k),
                  1e-5, qmean, int(seed))
    return z, qmean


def sample(a, x, y, dx, x0, z0, order=1):
    return ndi.map_coordinates(a, [(y - z0) / dx - 0.5, (x - x0) / dx - 0.5], order=order, mode="nearest")


def to_patch(X, Y, fields, valid, cell, pad=0.0):
    """Resample fields known at scattered model cells (X, Y world m) onto a regular patch of `cell` m."""
    x0, x1 = X[valid].min() - pad, X[valid].max() + pad
    z0, z1 = Y[valid].min() - pad, Y[valid].max() + pad
    nx, ny = int((x1 - x0) / cell) + 1, int((z1 - z0) / cell) + 1
    gx = x0 + (np.arange(nx) + 0.5) * cell
    gy = z0 + (np.arange(ny) + 0.5) * cell
    GX, GY = np.meshgrid(gx, gy)
    t = cKDTree(np.c_[X[valid], Y[valid]])
    d, j = t.query(np.c_[GX.ravel(), GY.ravel()])
    inside = (d < 1.2 * cell).reshape(GX.shape)
    out = {}
    for k, a in fields.items():
        v = a[valid][j].reshape(GX.shape)
        if v.dtype.kind == "f":
            v = np.where(inside, v, np.nan)
        else:
            v = np.where(inside, v, 0)
        out[k] = v
    return dict(x0=float(x0), z0=float(z0), cell=float(cell), **out)


def braid_patch(x, y, b, zb, qm3s, h, dx, X0, Z0, c, rng):
    """A braided reach from its centreline (x, y), width b and bank level zb along it."""
    cell = float(np.clip(np.median(b) / c["braid_cells_per_width"], c["cell_min_m"], c["cell_max_m"]))
    s = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), np.diff(y)))])
    ns = int(s[-1] / cell)
    if ns < 20:
        return None
    sr = np.linspace(0, s[-1], ns)
    ax, ay = np.interp(sr, s, x), np.interp(sr, s, y)
    ax, ay = ndi.gaussian_filter1d(ax, 2.0, mode="nearest"), ndi.gaussian_filter1d(ay, 2.0, mode="nearest")
    tx, ty = np.gradient(ax), np.gradient(ay)
    tn = np.hypot(tx, ty)
    nx_, ny_ = -ty / tn, tx / tn
    W = c["braid_half_widths"] * float(np.median(b))
    ncol = int(2 * W / cell) | 1
    n = (np.arange(ncol) - ncol // 2) * cell
    X = ax[:, None] + nx_[:, None] * n[None, :]
    Y = ay[:, None] + ny_[:, None] * n[None, :]
    zax = np.minimum.accumulate(np.interp(sr, s, zb))
    ground = sample(h, X.ravel(), Y.ravel(), dx, X0, Z0, 1).reshape(X.shape)
    D = c["depth_coef"] * float(np.median(b)) ** c["depth_exp"]
    rel = np.clip(ground - zax[:, None], 0, None)
    z = zax[:, None] + rel + rng.normal(0, c["braid_rough"] * D, X.shape)        # the valley floor at bank level, a little rough
    bm = float(np.median(b))
    up = c["braid_inflow_share"] + (1 - c["braid_inflow_share"]) * np.clip(sr / (3.0 * W), 0, 1)
    tp = np.minimum(up, np.clip((sr[-1] - sr) / (3.0 * W), 0, 1))           # the plain opens where the gravel spreads, closes to the channel
    tp = tp * tp * (3 - 2 * tp)
    half = 0.5 * bm + (W - 0.5 * bm) * tp
    z[np.abs(n)[None, :] > half[:, None]] = WALL
    z[:, [0, -1]] = WALL
    nr = z.shape[0]
    ds = np.full(nr, cell)
    dn = np.full(nr, cell)
    q = qm3s
    k0 = max(int(half[0] / cell), 1)                                        # the flow and gravel spread across the plain's head
    qin = np.zeros(ncol)
    qin[ncol // 2 - k0: ncol // 2 + k0 + 1] = q / (2 * k0 + 1)
    S = max(float((zax[0] - zax[-1]) / max(s[-1], 1)), 1e-4)
    qs_cell = (q / (2 * k0 + 1) * S + c["mp_C"]) ** c["mp_m"]
    K = c["braid_rate"] * D * cell * cell / max(qs_cell, 1e-12)               # a few percent of the depth per step
    qs_in = c["braid_supply"] * K * (2 * k0 + 1) * qs_cell                  # more gravel arrives than the channel can carry
    z0 = z.copy()
    z, qmean = run(z, ds, dn, qin, qs_in, c["braid_iters"], c, seed=int(rng.integers(1 << 30)), K=K)
    wet = ndi.median_filter(qmean > c["braid_wet_share"] * q, 3)             # threads, without one-cell specks
    lab, nl = ndi.label(wet)
    if nl:
        wet &= (ndi.sum(wet, lab, np.arange(nl + 1)) >= 8)[lab]
    depth = np.where(wet, D * np.clip(qmean / q, 0, 1) ** 0.4, 0.0)
    active = (qmean > 1e-3 * q) | (np.abs(z - z0) > 0.1 * D)
    active = ndi.binary_closing(active, iterations=2) & (z < WALL)
    cls = np.where(wet, 1, np.where(active, 6, 0)).astype(np.uint8)          # channel, braid plain
    zz = np.where(z >= WALL, z0, z)
    water = np.where(wet, zz + depth, np.nan)
    hh = np.where(wet, zz, zz)
    valid = (z < WALL) & active
    if valid.sum() < 20:
        return None
    p = to_patch(X, Y, dict(h=hh, water=water, cls=cls), valid, cell)
    p["kind"] = "braid"
    p["threads"] = float(np.mean([ndi.label(wet[i])[1] for i in range(nr // 4, 3 * nr // 4)]))
    p["plain_w"] = float(np.mean(active.sum(1)) * cell)
    return p


def delta_patch(ax, ay, th0, b, za, qm3s, kept, h, ocean, dx, X0, Z0, c, rng):
    """A delta built from an apex (ax, ay) by the river's sand over `delta_years`, facing th0 (radians)."""
    V = c["delta_sand_conc"] * qm3s * YEAR * c["delta_years"]               # m3 of sand delivered
    thick = c["delta_front_depth_m"] + 1.0
    R = float(np.sqrt(2 * V / thick / np.pi))                                # the half-disc that sand would fill
    Rmax = float(np.clip(2.2 * R, 6 * b, c["delta_window_km"] * 1000))
    cell = float(np.clip(min(Rmax / 160, b / 3), c["cell_min_m"], c["cell_max_m"]))
    r = np.arange(int(b / cell) + 2, int(Rmax / cell)) * cell
    half = np.deg2rad(c["delta_half_angle_deg"])
    dth = cell / (0.5 * Rmax)
    th = th0 + np.arange(-half, half + dth, dth)
    TH, RR = np.meshgrid(th, r)
    X = ax + RR * np.cos(TH)
    Y = ay + RR * np.sin(TH)
    ground = sample(h, X.ravel(), Y.ravel(), dx, X0, Z0, 1).reshape(X.shape)
    sea = sample(ocean.astype(np.float64), X.ravel(), Y.ravel(), dx, X0, Z0, 1).reshape(X.shape) > 0.5
    z = ground + rng.normal(0, 0.05, X.shape)
    z[(~sea) & (ground > za + 2.0)] = WALL                                    # high ground beside the delta is wall
    z[:, [0, -1]] = WALL
    nr, nc = z.shape
    ds = np.full(nr, cell)
    dn = r * dth
    k0 = max(int(b / (2 * dn[0])), 1)
    j0 = nc // 2
    qin = np.zeros(nc)
    qin[j0 - k0: j0 + k0 + 1] = qm3s / (2 * k0 + 1)
    iters = int(c["delta_iters"])
    S_in = max(float(c["delta_inlet_slope"]), 1e-4)
    cap = (2 * k0 + 1) * (qm3s / (2 * k0 + 1) * S_in + c["mp_C"]) ** c["mp_m"]
    K = V / iters / max(cap, 1e-12)                                         # so the inlet carries the river's supply
    z0 = z.copy()
    wave = c["delta_wave"] / max(kept, 0.3)
    z, qmean = run(z, ds, dn, qin, V / iters, iters, c, sea=0.0, wave_k=wave, seed=int(rng.integers(1 << 30)), K=K)
    zz = np.where(z0 >= WALL, z0, z)
    zz = np.where(z0 < WALL, ndi.median_filter(zz, 3), zz)                   # the cell grid's speckle smoothed away
    land = zz > 0.0
    land = ndi.binary_opening(ndi.binary_closing(land, iterations=2), iterations=1) | (land & (z0 > 0.3))
    zz = np.where(land, np.maximum(zz, 0.1), np.minimum(zz, -0.1))
    built = land & (z0 < 0.3)
    qmeann = qmean
    wet = ndi.median_filter((qmeann / dn[:, None] > c["delta_wet_share"] * qm3s / b) & land, 3)   # unit discharge near the river's own
    lab, nl = ndi.label(~land & (z0 < WALL))
    open_sea = np.zeros(nl + 1, bool)
    open_sea[np.unique(lab[-1, :])] = True
    open_sea[np.unique(lab[:, [1, -2]])] = True
    open_sea[0] = False
    lagoon = (~land) & ~open_sea[lab] & (z0 < WALL)
    D = c["depth_coef"] * b ** c["depth_exp"]
    depth = np.where(wet, D * np.clip(qmeann / qm3s, 0, 1) ** 0.4, 0.0)
    hh = np.where(wet, zz - depth, zz)
    water = np.where(wet, zz, np.where(~land, 0.0, np.nan))
    cls = np.where(wet, 1, np.where(lagoon, 9, np.where(built, 8, 0))).astype(np.uint8)
    valid = z0 < WALL
    p = to_patch(X, Y, dict(h=hh, water=water, cls=cls), valid, cell)
    p["kind"] = "delta"
    p["radius_m"] = R
    p["built_km2"] = float((built * (dn[:, None] * ds[:, None])).sum() / 1e6)
    return p
