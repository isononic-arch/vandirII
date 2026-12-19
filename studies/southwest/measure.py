"""Realism numbers for South-west and South at 8 m. The same code measures our tiles and the real places.

  slope_med, slope_p90   slope of land, degrees
  gully_km_km2           gully density: km of channel per km2 whose bed is cut at least `cut_m` below a surface closed
                         over 120 m (a valley, not a flow path across a smooth slope), draining at least 0.005 km2
  cut_share              share of land lying more than `cut_m` below that closed surface (how much of the ground is
                         valley side or gully rather than original flow top)
  rough_m                standard deviation of height after a 40 m low-pass is removed: the short-wave roughness of
                         lava tops (a'a and levees show here; soiled ground is smooth)

Channel density on real models is limited by their native cell size (16 to 60 m, real.csv); each place's native size
is reported beside its numbers.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

from studies.relief.common import pflood

OFF8 = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]


def slope_deg(h, dx):
    gy, gx = np.gradient(h, float(dx))
    return np.degrees(np.arctan(np.hypot(gx, gy)))


def d8_area(h, outlet, dx):
    """Drainage area (km2) by D8 on priority-flooded heights. outlet: cells where water leaves (sea, edge)."""
    out = outlet.copy()
    out[0], out[-1], out[:, 0], out[:, -1] = True, True, True, True
    z = pflood(np.where(out, np.minimum(h, np.nanmin(h)), h), out, dx)
    ny, nx = z.shape
    zp = np.pad(z, 1, constant_values=np.inf)
    best = np.zeros(z.shape)
    rec = -np.ones(z.shape, np.int64)
    idx = np.arange(z.size).reshape(z.shape)
    for dy, dxx in OFF8:
        g = (z - zp[1 + dy:1 + dy + ny, 1 + dxx:1 + dxx + nx]) / (dx * np.hypot(dy, dxx))
        m = g > best
        best[m] = g[m]
        rec[m] = (idx + dy * nx + dxx)[m]
    rec[out] = -1
    order = np.argsort(z, axis=None)[::-1]
    a = np.ones(z.size)
    r = rec.ravel()
    order = order[r[order] >= 0]
    for i in order:                          # python loop over ~2 M cells: a few seconds
        a[r[i]] += a[i]
    return a.reshape(z.shape) * dx * dx / 1e6, rec


def incision(h, dx, width_m=120.0):
    """Depth of each cell below the ground closed over `width_m` (a disc): gullies and valleys narrower than that."""
    r = max(1, int(round(width_m / 2 / dx)))
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    disc = (yy * yy + xx * xx) <= r * r
    return ndi.grey_closing(h, footprint=disc) - h


def measures(h, sea, dx, mask=None, cut_m=2.0, a_min_km2=0.005, smooth_m=0.0):
    """Numbers over land (and inside `mask` when given). smooth_m: Gaussian sigma applied first, so a sharp 8 m surface
    is measured as a real model with a coarser native cell would see it (16 to 30 m native: sigma about 8 to 12 m)."""
    h = np.where(np.isfinite(h), h, 0.0).astype(np.float64)
    if smooth_m > 0:
        h = ndi.gaussian_filter(h, smooth_m / dx)
    land = ~sea
    m = land if mask is None else land & mask
    m = m & ndi.binary_erosion(np.ones_like(land), iterations=4, border_value=0)     # off the raster edge
    if m.sum() < 500:
        return {}
    s = slope_deg(h, dx)
    area, _ = d8_area(h, sea, dx)
    cut = incision(h, dx)
    ch = m & (area >= a_min_km2) & (cut >= cut_m)
    low = h - ndi.gaussian_filter(h, 40.0 / dx / 2.0)
    km2 = m.sum() * dx * dx / 1e6
    return dict(km2=round(km2, 2), slope_med=round(float(np.median(s[m])), 1),
                slope_p90=round(float(np.percentile(s[m], 90)), 1),
                gully_km_km2=round(float(ch.sum() * dx / 1000 / km2), 2),
                cut_share=round(float((cut[m] >= cut_m).mean()), 3),
                rough_m=round(float(np.std(low[m])), 2))


def fan_profile(h, apex_rc, toe_rc, dx):
    """Mean gradient (degrees) along a straight line from a fan's apex to its toe."""
    (r0, c0), (r1, c1) = apex_rc, toe_rc
    L = np.hypot(r1 - r0, c1 - c0) * dx
    return float(np.degrees(np.arctan((h[r0, c0] - h[r1, c1]) / L)))


def ravines(h, sea, dx, mask=None, n=400, length_m=3000.0, min_depth_m=5.0, min_slope_deg=3.0, seed=0, smooth_m=0.0):
    """Consequent ravines measured across the dip: transects length_m long, perpendicular to the slope of the ground
    smoothed over 400 m, on land steeper than min_slope_deg. Along each, valleys are local lows standing at least
    min_depth_m below the higher ground on BOTH sides within half a spacing. Returns median spacing (m), median and 90th
    percentile depth (m), and the share of transects that cross at least two ravines."""
    from scipy.signal import find_peaks
    h = np.where(np.isfinite(h), h, 0.0).astype(np.float64)
    if smooth_m > 0:
        h = ndi.gaussian_filter(h, smooth_m / dx)
    big = ndi.gaussian_filter(h, 400.0 / dx)
    gy, gx = np.gradient(big, dx)
    S = np.degrees(np.arctan(np.hypot(gx, gy)))
    land = ~sea & ndi.binary_erosion(~sea, iterations=int(length_m / dx / 2) + 2)
    ok = land & (S > min_slope_deg)
    if mask is not None:
        ok &= mask
    idx = np.flatnonzero(ok.ravel())
    if idx.size < 50:
        return {}
    rng = np.random.default_rng(seed)
    idx = rng.choice(idx, min(n, idx.size), replace=False)
    ny, nx = h.shape
    t = np.arange(-length_m / 2, length_m / 2, dx / 2)
    spac, dep, multi = [], [], 0
    for i in idx:
        r, c = divmod(i, nx)
        g = np.hypot(gx[r, c], gy[r, c])
        ux, uy = -gy[r, c] / g, gx[r, c] / g                            # along the contour
        rr, cc = r + t * uy / dx, c + t * ux / dx
        if rr.min() < 0 or cc.min() < 0 or rr.max() > ny - 1 or cc.max() > nx - 1:
            continue
        prof = ndi.map_coordinates(h, [rr, cc], order=1) - ndi.map_coordinates(big, [rr, cc], order=1)
        lows, pr = find_peaks(-prof, prominence=min_depth_m)
        if len(lows) >= 2:
            multi += 1
            spac.extend(np.diff(t[lows]).tolist())
        dep.extend(pr["prominences"].tolist())
    if not dep:
        return dict(spacing_m=None, depth_m=0.0, depth_p90_m=0.0, multi_share=0.0)
    return dict(spacing_m=round(float(np.median(spac)), 0) if spac else None, depth_m=round(float(np.median(dep)), 1),
                depth_p90_m=round(float(np.percentile(dep, 90)), 1), per_km=round(len(dep) / (len(idx) * length_m / 1000), 2),
                multi_share=round(multi / len(idx), 2))


def texture(h, sea, dx, mask=None, smooth_m=10.0, bump_m=2.0):
    """What the eye sees on a flank at 5 km: bumps_km2 = closed knobs per km2 (local highs standing bump_m or more above
    the ground smoothed over 150 m, at least 100 m apart), and grain_spread_deg = the spread of the bearings of the
    short-wave relief (structure tensor of the ground less a 150 m smooth) about the dip: about 10 to 25 degrees where
    the grain runs down the slope (levees, channels, gullies), near 45 where it points every way (worms, blobs)."""
    h = np.where(np.isfinite(h), h, 0.0).astype(np.float64)
    if smooth_m > 0:
        h = ndi.gaussian_filter(h, smooth_m / dx)
    land = ~sea & ndi.binary_erosion(~sea, iterations=20)
    m = land if mask is None else land & mask
    if m.sum() < 2000:
        return {}
    big = ndi.gaussian_filter(h, 400.0 / dx)
    res = h - ndi.gaussian_filter(h, 150.0 / dx / 2)
    pk = (res == ndi.maximum_filter(res, size=int(100 / dx) | 1)) & (res > bump_m) & m
    gy, gx = np.gradient(res, dx)
    by, bx = np.gradient(big, dx)
    # local orientation of the grain: the direction of least change (along ridges and channels)
    J11, J22, J12 = (ndi.gaussian_filter(a, 40.0 / dx) for a in (gx * gx, gy * gy, gx * gy))
    theta = 0.5 * np.arctan2(2 * J12, J11 - J22) + np.pi / 2         # along-grain direction
    coh = np.sqrt((J11 - J22) ** 2 + 4 * J12 ** 2) / (J11 + J22 + 1e-12)
    dip = np.arctan2(by, bx)
    d = np.angle(np.exp(2j * (theta - dip))) / 2                     # axial difference, -90..90 degrees
    sel = m & (np.hypot(bx, by) > np.tan(np.radians(2.0)))
    w = coh[sel]
    spread = float(np.degrees(np.sqrt(np.average(d[sel] ** 2, weights=w + 1e-9)))) if sel.sum() > 100 else np.nan
    return dict(bumps_km2=round(float(pk.sum()) / (m.sum() * dx * dx / 1e6), 2), grain_spread_deg=round(spread, 1),
                coherence=round(float(np.median(coh[m])), 2))


def grain_lengths(h, sea, dx, mask=None, n=300, length_m=1200.0, seed=1, min_slope_deg=3.0):
    """How long the grain runs down the slope against how wide it is across (round 5, for the lava-lobe grain). The
    ground less its 150 m smooth is sampled on transects length_m long, along the dip and across it; for each, the
    lag (m) where its autocorrelation first falls below 1/e. Returns the median lag along and across, their ratio
    (above 3: a grain running down the slope; about 1: blobs), and the sd of the residual across the grain (m)."""
    h = np.where(np.isfinite(h), h, 0.0).astype(np.float64)
    res = h - ndi.gaussian_filter(h, 150.0 / dx / 2)
    big = ndi.gaussian_filter(h, 400.0 / dx)
    gy, gx = np.gradient(big, dx)
    S = np.degrees(np.arctan(np.hypot(gx, gy)))
    land = ~sea & ndi.binary_erosion(~sea, iterations=int(length_m / dx / 2) + 2)
    ok = land & (S > min_slope_deg)
    if mask is not None:
        ok &= mask
    idx = np.flatnonzero(ok.ravel())
    if idx.size < 50:
        return {}
    rng = np.random.default_rng(seed)
    idx = rng.choice(idx, min(n, idx.size), replace=False)
    ny, nx = h.shape
    t = np.arange(-length_m / 2, length_m / 2, dx / 2)

    def efold(p):
        p = p - p.mean()
        v = (p * p).mean()
        if v <= 0:
            return np.nan
        for k in range(1, len(p) // 2):
            if (p[:-k] * p[k:]).mean() / v < np.exp(-1):
                return k * dx / 2
        return len(p) // 2 * dx / 2

    al, ac, sd = [], [], []
    for i in idx:
        r, c = divmod(i, nx)
        g = np.hypot(gx[r, c], gy[r, c])
        ux, uy = gx[r, c] / g, gy[r, c] / g                          # down/up the dip
        for (vx, vy), out in (((ux, uy), al), ((-uy, ux), ac)):
            rr, cc = r + t * vy / dx, c + t * vx / dx
            if rr.min() < 0 or cc.min() < 0 or rr.max() > ny - 1 or cc.max() > nx - 1:
                continue
            p = ndi.map_coordinates(res, [rr, cc], order=1)
            out.append(efold(p))
            if out is ac:
                sd.append(p.std())
    a, b = np.nanmedian(al), np.nanmedian(ac)
    return dict(along_m=round(float(a)), across_m=round(float(b)), ratio=round(float(a / b), 2), relief_sd_m=round(float(np.median(sd)), 2))


def channel_continuity(h, sea, dx, mask=None, head_km2=0.02, cut_m=1.0):
    """Share of the drainage lines (D8, area over head_km2) that are cut at least cut_m into the ground (closed over
    120 m), and the share of drainage-line length whose whole way on to the sea or the edge stays cut: how much of the
    visible gully grain runs on unbroken (round 5, the lead's 'share of length continuous to the coast')."""
    h = np.where(np.isfinite(h), h, 0.0).astype(np.float64)
    area, rec = d8_area(h, sea, dx)
    cut = incision(h, dx) >= cut_m
    ch = (area >= head_km2) & ~sea
    r = rec.ravel()
    good = (cut & ch).ravel().copy()
    order = np.argsort(np.where(ch, area, np.inf), axis=None)[::-1]      # downstream first (largest area first)
    cont = np.zeros(h.size, bool)
    for i in order:
        if not ch.ravel()[i]:
            continue
        j = r[i]
        cont[i] = good[i] and (j < 0 or not ch.ravel()[j] or cont[j])
    m = ch if mask is None else ch & mask
    return dict(cut_share=round(float(good.reshape(h.shape)[m].mean()), 2), continuous_share=round(float(cont.reshape(h.shape)[m].mean()), 2))
