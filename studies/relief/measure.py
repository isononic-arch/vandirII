"""Realism numbers at 8 m for the fine-relief study, the same code for simulated and real tiles.

Builds on studies/planet/metrics.py (slope, relief, drainage at 1 km2, concavity, Hack, spectral slope over 200 m to 10 km,
landform classes) and studies/tools/report.py (grid bias), and adds the measures the 8 m question needs:

  beta_fine       spectral slope between 40 and 600 m (shorter waves are blurred in the real data, whose native cells are
                  10 to 25 m; see README)
  pw_<band>       log10 of the height power in wavelength bands 16-32 m ... 2-8 km, for the spectrum-by-band table
  dd_fine         drainage density (km per km2) of channels draining 0.01 km2 or more: the fine valley network
  hilltop_curv    median curvature (1/m, negative = convex) on hilltops, from a surface smoothed at 12 m
  valley_b        valley cross-section shape: height above the channel grows as distance^b, b near 1 a V, near 2 a U
  valley_floor_m  median width of valley floor (ground within 2 m of the channel) across channels of 1 to 20 km2
  steep35         share of land steeper than 35 degrees
  grid_bias       1.0 = slopes do not favour the grid's eight directions
  pits_per_km2    closed hollows outside lakes, per km2 of land (raw: real elevation models hold many small ones)
  hollow_share    share of land inside closed hollows deeper than 2 m (would-be lakes)
  downhill        share of land whose steepest-descent path reaches the sea, a lake or the tile edge (the clean-up makes
                  this 1.0 for every candidate; real models score low because of their many tiny pits)
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

from studies.planet import metrics as mt
from studies.relief.common import pits

BANDS = [(16, 32), (32, 64), (64, 128), (128, 256), (256, 512), (512, 1024), (1024, 2048), (2048, 8192)]


def spectrum_bands(z, dx):
    from studies.relief.real import radial_spectrum
    k, p = radial_spectrum(z, dx, nb=48)
    wl = 1 / k
    out = {}
    for a, b in BANDS:
        m = (wl >= a) & (wl < b) & np.isfinite(p)
        out[f"pw_{a}_{b}"] = float(np.log10(np.nanmean(p[m]))) if m.any() else np.nan
    fit = (wl >= 40) & (wl <= 600) & np.isfinite(p) & (p > 0)
    out["beta_fine"] = float(-np.polyfit(np.log10(k[fit]), np.log10(p[fit]), 1)[0])
    return out, (k, p)


def grid_bias(h, sea, dx):
    gy, gx = np.gradient(h, float(dx))
    m = ~sea & (np.hypot(gx, gy) > 0.035)
    a = np.degrees(np.arctan2(gy[m], gx[m])) % 45
    return float((np.minimum(a, 45 - a) <= 3).mean() / (6 / 45))


def hilltop_curvature(z, land, area_km2, gm, dx):
    zs = ndi.gaussian_filter(z, 12.0 / dx)
    lap = ndi.laplace(zs) / dx / dx
    one = area_km2 <= 1.5 * dx * dx / 1e6
    top = land & one & np.isin(gm, (mt.RI, mt.PK))
    top &= ndi.binary_erosion(land, np.ones((5, 5)))
    return float(np.median(lap[top])) if top.sum() > 50 else np.nan


def valley_shape(z, land, area_km2, rec, dx, n=2500, seed=0):
    """Height above the channel at distances 8 to 240 m across the flow, at channel cells of 1 to 20 km2."""
    ch = land & (area_km2 >= 1) & (area_km2 <= 20) & (rec >= 0)
    idx = np.flatnonzero(ch.ravel())
    if idx.size < 50:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    idx = rng.choice(idx, min(n, idx.size), replace=False)
    ny, nx = z.shape
    r0, c0 = idx // nx, idx % nx
    # flow direction from a few cells down the river, which follows the valley better than one D8 step
    e = idx.copy()
    for _ in range(4):
        e = np.where(rec.ravel()[e] >= 0, rec.ravel()[e], e)
    dr, dc = e // nx - r0, e % nx - c0
    L = np.hypot(dr, dc)
    ok = L > 0
    r0, c0, dr, dc, L = r0[ok], c0[ok], dr[ok] / L[ok], dc[ok] / L[ok], L[ok]
    d = np.arange(1, 31) * dx
    pr, pc = -dc, dr                                        # perpendicular
    z0 = z[r0, c0]
    rise = []
    for s in (1, -1):
        rr = r0[:, None] + s * pr[:, None] * d[None, :] / dx
        cc = c0[:, None] + s * pc[:, None] * d[None, :] / dx
        rise.append(ndi.map_coordinates(z, [rr, cc], order=1, mode="nearest") - z0[:, None])
    rise = np.maximum(0.5 * (rise[0] + rise[1]), 0)
    med = np.median(rise, axis=0)
    fit = (d >= 16) & (d <= 160) & (med > 0.2)
    b = float(np.polyfit(np.log(d[fit]), np.log(med[fit]), 1)[0]) if fit.sum() >= 5 else np.nan
    floor = np.array([d[np.argmax(r > 2.0)] if (r > 2.0).any() else d[-1] for r in rise]) * 2
    return b, float(np.median(floor))


def downhill_share(z, sea, lake=None):
    """Share of land whose steepest-descent path (to strictly lower neighbours) ends at the sea, a lake or the edge."""
    ny, nx = z.shape
    zp = np.pad(z, 1, mode="edge")
    best = np.zeros(z.shape)
    rec = np.arange(z.size).reshape(z.shape)
    idx = rec.copy()
    for dy, dx_ in mt.OFF:
        g = (z - zp[1 + dy:1 + dy + ny, 1 + dx_:1 + dx_ + nx]) / np.hypot(dy, dx_)
        m = g > best
        best[m] = g[m]
        rec[m] = (idx + dy * nx + dx_)[m]
    outlet = sea.copy()
    outlet[0], outlet[-1], outlet[:, 0], outlet[:, -1] = True, True, True, True
    if lake is not None:
        outlet |= lake
    r = rec.ravel().copy()
    r[outlet.ravel()] = np.flatnonzero(outlet.ravel())
    for _ in range(int(np.ceil(np.log2(z.size))) + 2):       # pointer jumping to each cell's end point
        r = r[r]
    land = ~sea.ravel()
    return float(outlet.ravel()[r][land].mean())


def measure(h, sea, dx=8.0, lake=None):
    """All numbers for one raster (heights in m, sea mask). Lakes, if given, are flat water surfaces in h."""
    mt.DX = float(dx)
    h = np.where(sea, np.minimum(h, 0.0), h)
    F = mt.fields(h, sea)
    m, notes, curves = mt.tile_metrics(F, (slice(0, h.shape[0]), slice(0, h.shape[1])))
    land = F["land"]
    m["steep35"] = float((F["slope"][land] > 35).mean())
    m["grid_bias"] = grid_bias(F["z"], sea, dx)
    sb, spec = spectrum_bands(F["z"], dx)
    m.update(sb)
    ch = land & (F["area"] >= 0.01) & (F["rec"] >= 0)
    m["dd_fine"] = F["step"][ch].sum() / 1000 / m["land_km2"]
    m["hilltop_curv"] = hilltop_curvature(F["z"], land, F["area"], F["gm"], dx)
    m["valley_b"], m["valley_floor_m"] = valley_shape(F["z"], land, F["area"], F["rec"], dx)
    zr = np.where(sea, np.minimum(h, -0.01), h)         # the sea at its own depth, so land just below 0 m drains into it
    pm = pits(zr, sea, lake)
    m["pits_per_km2"] = float(pm.sum() / m["land_km2"])
    m["downhill"] = downhill_share(zr, sea, lake)
    from studies.relief.common import fill
    out = sea.copy(); out[0], out[-1], out[:, 0], out[:, -1] = True, True, True, True
    dep = fill(F["z"], out) - F["z"]
    if lake is not None:
        dep[lake] = 0
    lab, n = ndi.label(dep > 0.01)
    deep = ndi.maximum(dep, lab, np.arange(1, n + 1)) > 2.0 if n else np.zeros(0, bool)
    m["hollow_share"] = float(np.isin(lab, np.arange(1, n + 1)[deep])[land].mean()) if n else 0.0
    m["notes"] = "; ".join(notes)
    curves["spec_fine"] = spec
    curves["slope_hist"] = np.histogram(F["slope"][land], bins=np.arange(0, 81, 1))[0] / land.sum()
    return m, curves


SHOW = ["slope_med", "slope_p90", "steep35", "beta", "beta_fine", "dd_fine", "dd_km_per_km2", "hilltop_curv", "valley_b",
        "valley_floor_m", "theta", "hyp_integral", "relief1_med", "grid_bias", "pits_per_km2", "hollow_share", "downhill"]
