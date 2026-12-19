"""Measures of East's landforms, the same code for real places and our 8 m ground (PROPOSAL, iteration 7).

    dolines(h, sea, dx)        closed hollows of doline size: count per km2, diameters, depths
    crater(h, dx, rc)          diameter rim to rim, depth, rim height above the plain, wall slope, floor width
    long_profile(...)          steepness and concavity of channel long profiles (chi analysis)

Doline detection follows the usual DEM method (closed depressions from depression filling, e.g. Doctor and Young 2013,
de Carvalho Junior and others 2013): a hollow counts if it is at least `min_depth` deep and between `min_m2` and
`max_m2` in area. Real data are coarser than 8 m (EU-DEM about 25 m), so the smallest real dolines are missed: the
counts are lower bounds for the real places, and ours are measured the same way at the same size limits.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi


def dolines(h, sea, dx=8.0, min_depth=1.5, min_m2=1500.0, max_m2=5e5, gentle_deg=12.0, edge=3):
    from studies.relief.common import fill
    sea = np.asarray(sea, bool)
    out = sea.copy()
    out[:edge], out[-edge:], out[:, :edge], out[:, -edge:] = True, True, True, True
    z = np.where(sea, np.minimum(h, 0.0), h).astype(np.float64)
    dep = fill(z, out) - z
    lab, n = ndi.label(dep > 0.05, np.ones((3, 3)))
    idx = np.arange(1, n + 1)
    if n == 0:
        return dict(n=0, per_km2=0.0, per_km2_gentle=0.0, diam_med_m=np.nan, diam_p90_m=np.nan, depth_med_m=np.nan, ratio_med=np.nan)
    dmax = ndi.maximum(dep, lab, idx)
    area = ndi.sum(np.ones_like(dep), lab, idx) * dx * dx
    ok = (dmax >= min_depth) & (area >= min_m2) & (area <= max_m2)
    land = ~sea
    gy, gx = np.gradient(ndi.gaussian_filter(z, 1.0), dx)
    slope = np.degrees(np.arctan(np.hypot(gx, gy)))
    land_km2 = land.sum() * dx * dx / 1e6
    gentle_km2 = (land & (slope < gentle_deg)).sum() * dx * dx / 1e6
    diam = 2 * np.sqrt(area[ok] / np.pi)
    return dict(n=int(ok.sum()), per_km2=float(ok.sum() / max(land_km2, 1e-9)), per_km2_gentle=float(ok.sum() / max(gentle_km2, 1e-9)),
                diam_med_m=float(np.median(diam)) if ok.any() else np.nan,
                diam_p90_m=float(np.percentile(diam, 90)) if ok.any() else np.nan,
                depth_med_m=float(np.median(dmax[ok])) if ok.any() else np.nan,
                ratio_med=float(np.median(dmax[ok] / diam)) if ok.any() else np.nan,
                hollow_share=float(np.isin(lab, idx[ok]).sum() / max(land.sum(), 1)))


def crater(h, dx, rc, r_guess_m, n_az=72, before=None):
    """Shape of a crater centred near row, col `rc`. The centre is refined to the lowest point of the smoothed floor
    first. Rim crest = the highest point of each radial profile between 0.6 and 1.3 x r_guess (wider reaches neighbouring hills); the plain = the median
    height between 2.5 and 3.5 rim radii."""
    h = np.asarray(h, np.float64)
    hs = ndi.gaussian_filter(h, 40.0 / dx)
    r0, c0 = rc
    w = int(0.5 * r_guess_m / dx)
    blk = hs[int(r0) - w:int(r0) + w + 1, int(c0) - w:int(c0) + w + 1]
    i, j = np.unravel_index(np.argmin(blk), blk.shape)
    r0, c0 = int(r0) - w + i, int(c0) - w + j
    rr = np.arange(0, 4.0 * r_guess_m, dx / 2)
    az = np.linspace(0, 2 * np.pi, n_az, endpoint=False)
    R = rr[None, :] / dx
    prof = ndi.map_coordinates(h, [r0 + R * np.sin(az)[:, None], c0 + R * np.cos(az)[:, None]], order=1, mode="nearest")
    lo, hi = np.searchsorted(rr, 0.6 * r_guess_m), np.searchsorted(rr, 1.3 * r_guess_m)
    k = lo + np.argmax(prof[:, lo:hi], axis=1)
    crest_r = rr[k]
    crest_h = prof[np.arange(n_az), k]
    Rm = float(np.median(crest_r))
    a, b = np.searchsorted(rr, 2.5 * Rm), np.searchsorted(rr, 3.5 * Rm)
    plain = float(np.median(prof[:, a:b]))
    inner = np.hypot(*np.mgrid[-int(Rm / dx):int(Rm / dx) + 1, -int(Rm / dx):int(Rm / dx) + 1]) * dx < 0.5 * Rm
    sub = h[r0 - int(Rm / dx): r0 + int(Rm / dx) + 1, c0 - int(Rm / dx): c0 + int(Rm / dx) + 1]
    floor = float(np.min(sub[inner[:sub.shape[0], :sub.shape[1]]]))
    flat = (sub <= floor + 2.0) & inner[:sub.shape[0], :sub.shape[1]]
    floor_d = 2 * np.sqrt(flat.sum() * dx * dx / np.pi)
    # steepest stretch of the inner wall, over 24 m, median over azimuths
    wall = []
    for p, kk in zip(prof, k):
        seg = p[: kk + 1]
        step = max(1, int(24 / (dx / 2)))
        if len(seg) > step:
            wall.append(np.max((seg[step:] - seg[:-step]) / (step * dx / 2)))
    crest = float(np.median(crest_h))
    if before is not None:                                   # rim above the ground it was built on (hilly ground has no plain)
        bp = ndi.map_coordinates(np.asarray(before, np.float64), [r0 + (crest_r / dx) * np.sin(az), c0 + (crest_r / dx) * np.cos(az)], order=1)
        plain_rim = float(np.median(crest_h - bp))
    D = 2 * Rm
    return dict(diameter_m=D, depth_m=crest - floor, depth_ratio=(crest - floor) / D, rim_above_plain_m=crest - plain,
                rim_ratio=(crest - plain) / D, floor_below_plain_m=plain - floor, wall_deg=float(np.degrees(np.arctan(np.median(wall)))),
                floor_width_m=floor_d, rim_above_old_ground_m=(plain_rim if before is not None else np.nan), crest_spread_m=float(np.percentile(crest_h, 90) - np.percentile(crest_h, 10)),
                centre_rc=(r0, c0))


def long_profiles(h, sea, dx, min_km2=1.0, theta_ref=0.45):
    """Channel steepness (ksn, m^0.9) at the reference concavity, and the best-fit concavity of the main channels, from
    slope-area data on channels draining at least min_km2 (Wobus and others 2006). Uses studies/planet/metrics fields."""
    from studies.planet import metrics as mt
    mt.DX = float(dx)
    F = mt.fields(np.where(sea, np.minimum(h, 0.0), h), sea)
    A = F["area"] * 1e6
    ch = F["land"] & (F["area"] >= min_km2) & (F["rec"] >= 0)
    z = F["z"].ravel()
    rec = F["rec"].ravel()
    idx = np.flatnonzero(ch.ravel())
    # slope over about 10 cells downstream (8 m cells are noisy one by one)
    e = idx.copy()
    L = np.zeros(idx.size)
    for _ in range(10):
        nxt = np.where(rec[e] >= 0, rec[e], e)
        L += np.where(nxt != e, F["step"].ravel()[e], 0.0)
        e = nxt
    S = (z[idx] - z[e]) / np.maximum(L, 1.0)
    Aa = A.ravel()[idx]
    ok = (S > 1e-4) & (L > 5 * dx)
    if ok.sum() < 30:
        return dict(ksn_med=np.nan, concavity=np.nan)
    ksn = S[ok] * Aa[ok] ** theta_ref
    b = np.polyfit(np.log10(Aa[ok]), np.log10(S[ok]), 1)[0]
    return dict(ksn_med=float(np.median(ksn)), concavity=float(-b), channel_km=float(ok.sum() * dx / 1000))
