"""Consequent ravines seeded on South-west's old ground before the 8 m relief stage (PROPOSAL, 19 December 2026).

A shield's flank is a smooth cone: the 8 m relief stage has no hollows to start from, so its old dry flank stays smooth
(one wandering gully per few km) where real old flanks are ruled by parallel barrancos straight down the dip (Tenerife,
La Gomera, Gran Canaria). This step draws those starts: streamlines down the ground smoothed over `smooth_m`, begun
`spacing_m` apart across the dip on ground at least `min_age_ka` old (the map's own volcano ages, sim.lava_age.piles),
merging where they close in, cut in as V-shaped hollows deepening with age and with the area they drain. The relief stage
and the sea-level cycle then erode them like any valley. Settings: `ravines` in config/southwest.yaml.

    python3 -m sim.dryflank region NAME   runs: refinement, this step on the saved state, then the rest of the 8 m pass.
"""
from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi


def base_age_ka(shape, dx, x0, z0, land="southwest"):
    """Age (ka) of the youngest volcano built on each cell, from the map's design (NaN where none)."""
    from sim.lava_age import piles
    ny, nx = shape
    box = ((x0 - 3000) / 1000, (x0 + nx * dx + 3000) / 1000, (z0 - 3000) / 1000, (z0 + ny * dx + 3000) / 1000)
    age = np.full(shape, np.nan)
    for v in sorted(piles(box, land, dx, shape, x0, z0), key=lambda v: -v["age"]):
        age[v["rise"] > 5] = v["age"] * 1e3
    return age


def streamlines(hr, ok, out, spacing_m, dx, hs=None):
    """Ravine lines: streamlines straight down the gradient of `hr` (bilinear, not the grid's eight directions), begun
    spacing_m apart on `ok` ground, highest first, each ending where it joins one already drawn. Returns the line raster
    (path id) and the length of line above each line cell (cells)."""
    ny, nx = hr.shape
    hs = hr if hs is None else hs
    gy_, gx_ = (g.tolist() for g in np.gradient(hr, float(dx)))      # nested lists: fast scalar lookups in the loop below
    sp = spacing_m / dx
    starts = [(int(r), int(cc)) for r in np.arange(sp / 2, ny, sp * 0.87)
              for cc in np.arange(sp / 2 + (sp / 2 if int(r / (sp * 0.87)) % 2 else 0), nx, sp) if ok[int(r), int(cc)]]
    starts.sort(key=lambda p: -hs[p])
    taken = np.zeros(hr.shape, bool)
    paths = np.zeros(hr.shape, np.int32)
    along = np.zeros(hr.shape, np.float32)
    n_paths = 0
    near = int(0.45 * sp)
    for r, cc in starts:
        if taken[r, cc]:
            continue
        path = []
        fr, fc = float(r), float(cc)
        joined = 0.0
        for _ in range(4 * max(ny, nx)):
            ir_, ic_ = int(round(fr)), int(round(fc))
            if not (0 < ir_ < ny - 1 and 0 < ic_ < nx - 1) or out[ir_, ic_] or not ok[ir_, ic_]:
                break
            if not path or (ir_, ic_) != path[-1]:
                if paths[ir_, ic_] and path:
                    joined = along[ir_, ic_]
                    break
                path.append((ir_, ic_))
            i0, j0 = int(fr), int(fc)
            ty, tx = fr - i0, fc - j0
            g0 = (gy_[i0][j0] * (1 - ty) * (1 - tx) + gy_[i0 + 1][j0] * ty * (1 - tx) + gy_[i0][j0 + 1] * (1 - ty) * tx
                  + gy_[i0 + 1][j0 + 1] * ty * tx)
            g1 = (gx_[i0][j0] * (1 - ty) * (1 - tx) + gx_[i0 + 1][j0] * ty * (1 - tx) + gx_[i0][j0 + 1] * (1 - ty) * tx
                  + gx_[i0 + 1][j0 + 1] * ty * tx)
            gn = (g0 * g0 + g1 * g1) ** 0.5
            if gn < 1e-5:
                break
            fr -= 0.7 * g0 / gn
            fc -= 0.7 * g1 / gn
        if len(path) < 8:
            continue
        n_paths += 1
        p = np.array(path)
        paths[p[:, 0], p[:, 1]] = n_paths
        along[p[:, 0], p[:, 1]] = np.maximum(along[p[:, 0], p[:, 1]], np.arange(1, len(p) + 1))
        for (a_, b_) in path[::3]:
            taken[max(a_ - near, 0):a_ + near + 1, max(b_ - near, 0):b_ + near + 1] = True
    return paths, along, n_paths


def carve(h, paths, along, ok, age_ka, dx, c):
    """V-shaped ravines on the lines, deepening down the line (length drained) and with age, floors rounded."""
    A_km2 = along * dx * c["spacing_m"] / 1e6
    fage = np.sqrt(np.clip(np.where(np.isfinite(age_ka), age_ka, 0) / c["full_age_ka"], 0, 1))
    D = np.where(paths > 0, np.minimum(c["depth_m"] * np.maximum(A_km2, 0.05) ** c.get("area_exp", 0.3), c["depth_max_m"]) * fage, 0.0)
    D = ndi.grey_dilation(D, size=3)                                   # the line one or two cells wide
    dist, (ir, ic) = ndi.distance_transform_edt(D <= 0, return_indices=True)
    cut = np.clip(D[ir, ic] - dist * dx * np.tan(np.radians(c["wall_deg"])), 0, None) * ok
    return ndi.gaussian_filter(cut, c.get("round_m", 12.0) / dx)


def seed(h, sea_level, dx, x0, z0, c, log=print):
    """Cut ravine starts into h (in place). Returns the depth cut (m)."""
    from studies.relief.common import fbm, pflood
    ny, nx = h.shape
    age = base_age_ka(h.shape, dx, x0, z0)
    land = h > sea_level
    old = land & np.isfinite(age) & (age >= c["min_age_ka"])
    yy, xx = np.mgrid[:ny, :nx]
    hs = ndi.gaussian_filter(h, c["smooth_m"] / dx)
    hr = hs + c["wander_m"] * fbm(x0 + (xx + 0.5) * dx, z0 + (yy + 0.5) * dx, 1500.0, 300.0, 2.0, 6101)
    out = ~land
    out[0], out[-1], out[:, 0], out[:, -1] = True, True, True, True
    hr = pflood(hr, out, dx, 1e-3)
    S = np.degrees(np.arctan(np.hypot(*np.gradient(hs, float(dx)))))
    gyx = np.stack(np.gradient(hr, float(dx)))                         # routing-surface gradient (rows, cols)
    ok = old & (S > c["min_slope_deg"])
    # start points: a hex-ish lattice `spacing` apart, kept where the ground is old and steep enough
    sp = c["spacing_m"] / dx
    starts = [(int(r), int(cc)) for r in np.arange(sp / 2, ny, sp * 0.87)
              for cc in np.arange(sp / 2 + (sp / 2 if int(r / (sp * 0.87)) % 2 else 0), nx, sp) if ok[int(r), int(cc)]]
    starts.sort(key=lambda p: -hs[p])                                   # highest first, so lower ones merge into them
    taken = np.zeros(h.shape, bool)
    paths = np.zeros(h.shape, np.int32)
    area_steps = np.zeros(h.shape, np.float32)                          # length upstream along the drawn path (cells)
    n_paths = 0
    near = int(0.45 * sp)
    for r, cc in starts:
        if taken[r, cc]:
            continue
        path = []
        fr, fc = float(r), float(cc)
        for _ in range(4 * max(ny, nx)):
            ir_, ic_ = int(round(fr)), int(round(fc))
            if not (0 < ir_ < ny - 1 and 0 < ic_ < nx - 1) or out[ir_, ic_] or not old[ir_, ic_]:
                break
            if path and (ir_, ic_) == path[-1]:
                pass
            else:
                if paths[ir_, ic_] and path:                            # joined a ravine already drawn
                    path.append((ir_, ic_))
                    break
                path.append((ir_, ic_))
            # a streamline: one cell straight down the gradient (bilinear), not along the grid's eight directions
            g = ndi.map_coordinates(gyx, [[0, 1], [fr, fr], [fc, fc]], order=1)
            gn = np.hypot(g[0], g[1])
            if gn < 1e-5:
                break
            fr -= 0.7 * g[0] / gn
            fc -= 0.7 * g[1] / gn
        if len(path) < 8:
            continue
        n_paths += 1
        p = np.array(path)
        paths[p[:, 0], p[:, 1]] = n_paths
        area_steps[p[:, 0], p[:, 1]] = np.maximum(area_steps[p[:, 0], p[:, 1]], np.arange(1, len(p) + 1))
        for (a, b) in path[::3]:
            taken[max(a - near, 0):a + near + 1, max(b - near, 0):b + near + 1] = True
    # depth along each path: grows with the length drained (a stand-in for area: a ravine of length L drains about
    # L x spacing), and with age; V cross-section with walls at wall_deg
    A_km2 = area_steps * dx * c["spacing_m"] / 1e6
    fage = np.sqrt(np.clip(np.where(np.isfinite(age), age, 0) / c["full_age_ka"], 0, 1))
    D = np.where(paths > 0, np.minimum(c["depth_m"] * np.maximum(A_km2, 0.05) ** 0.3, c["depth_max_m"]) * fage, 0.0)
    Dmax = ndi.grey_dilation(D, size=int(2 * c["depth_max_m"] / np.tan(np.radians(c["wall_deg"])) / dx) | 1)
    dist, (ir, ic) = ndi.distance_transform_edt(paths == 0, return_indices=True)
    Dn = D[ir, ic]
    cut = np.clip(Dn - dist * dx * np.tan(np.radians(c["wall_deg"])), 0, None) * old
    h -= cut
    log(f"ravine seeds: {n_paths} paths on {old.sum() * dx * dx / 1e6:.0f} km2 of old ground, cut up to {cut.max():.1f} m, "
        f"mean over old ground {cut[old].mean():.2f} m")
    return cut
