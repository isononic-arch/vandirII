"""Measures of rivers, valleys and estuaries, the same way on real ground and on ours (iteration 2, PROPOSAL work).

Every function takes plain arrays: heights h (m, row 0 north), a sea mask and the cell size dx (m), so a real place
fetched by studies/water/real.py and an 8 m tile of sim/region.py are measured by the same code.

- route(): flow over the ground with the project's own kernel, every process off (facet routing, lakes filled).
- trunks(): the main rivers' long profiles (distance, water surface, catchment) by following the largest donor up.
- profile_stats(): concavity (theta, from slope against area) and normalised steepness ksn (theta 0.45).
- sections(): valley cross-sections square to the river: floor width (ground within 2 m of the water), width at 10, 20
  and 50 m above it, and the mean side slope between 5 and 50 m above.
- funnel(): the width of ground below high water against distance from the mouth, and the convergence length Lb of
  W(x) = W0 exp(-x / Lb).
"""
from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

from sim.lem import Params, step

YEAR = 3.156e7


def route(h, sea, dx, P=None):
    """Catchment (km2) or flow (m3/yr when P is runoff in m/yr), water surface and downstream links over h."""
    h = np.array(h, np.float64)
    hh = np.where(sea, np.minimum(h, -0.5), np.maximum(h, 0.01))
    z = np.zeros(h.shape, np.float32)
    P = np.ones(h.shape, np.float32) if P is None else np.asarray(P, np.float32)
    par = Params(kw=0.0, kd=0.0, k_lat=0.0, g=0.0, k_coast=0.0)
    q, surf, ocean, recv = step(hh, z.copy(), z.copy(), z, z, P, np.full(h.shape, 1e3, np.float32), z, dx, 1, 1.0, 0.0, par)
    return q, surf, ocean, recv


def donors_max(q, recv):
    """For each cell, the donor carrying the most water (-1 if none)."""
    n = q.size
    qf, rf = q.ravel(), recv.ravel()
    don = np.full(n, -1, np.int64)
    best = np.zeros(n)
    idx = np.flatnonzero(rf >= 0)
    order = idx[np.argsort(qf[idx])]                       # small first; the last write per receiver wins (largest)
    don[rf[order]] = order
    best[rf[order]] = qf[order]
    return don


def trunks(q, surf, ocean, recv, dx, n=4, min_area_km2=5.0, sep_m=2000.0, edge_m=200.0):
    """The n largest rivers' long profiles. Each starts at the lowest land cell of its river (where it meets the sea or
    leaves the window) and follows the largest donor upstream. Returns a list of dicts with arrays d (m from the start,
    upstream positive), z (water surface m), a (catchment km2), r, c (cells)."""
    ny, nx = q.shape
    A = q / 1e6
    rf = recv.ravel()
    land = ~ocean
    # outlets: land cells draining into the sea or out of the window
    out_cells = []
    flat = np.flatnonzero(land.ravel())
    r_ = rf[flat]
    ends = (r_ < 0) | ocean.ravel()[np.where(r_ >= 0, r_, 0)]
    out_cells = flat[ends]
    out_cells = out_cells[np.argsort(-A.ravel()[out_cells])]
    don = donors_max(q, recv)
    res, taken = [], []
    for o in out_cells:
        if len(res) >= n or A.ravel()[o] < min_area_km2:
            break
        r0, c0 = divmod(int(o), nx)
        if any(np.hypot(r0 - r, c0 - c) * dx < sep_m for r, c in taken):
            continue
        path = [int(o)]
        while don[path[-1]] >= 0 and A.ravel()[don[path[-1]]] > 0.05:
            path.append(int(don[path[-1]]))
        p = np.array(path)
        r, c = np.divmod(p, nx)
        d = np.r_[0, np.cumsum(np.hypot(np.diff(r), np.diff(c)) * dx)]
        keep = (r * dx > edge_m) | True
        res.append(dict(d=d, z=surf.ravel()[p].astype(float), a=A.ravel()[p], r=r, c=c))
        taken.append((r0, c0))
    return res


def profile_stats(t, smooth_m=200.0, a_min_km2=0.5, theta_ref=0.45):
    """Concavity theta (log S against log A, S over smooth_m windows, above a_min) and median ksn (A in m2)."""
    d, z, a = t["d"], t["z"], t["a"]
    if len(d) < 10:
        return {}
    step_ = np.median(np.diff(d)) if len(d) > 1 else 8.0
    w = max(int(smooth_m / max(step_, 1)), 3)
    zs = ndi.uniform_filter1d(np.maximum.accumulate(z), w)    # the surface never falls upstream (ponds removed)
    S = np.gradient(zs, d)
    ok = (a > a_min_km2) & (S > 1e-4) & (z > 1.0)
    if ok.sum() < 8:
        return dict(n=int(ok.sum()))
    la, ls = np.log(a[ok] * 1e6), np.log(S[ok])
    slope, icpt = np.polyfit(la, ls, 1)
    ksn = S[ok] * (a[ok] * 1e6) ** theta_ref
    return dict(theta=round(float(-slope), 3), ksn_median=round(float(np.median(ksn)), 1), n=int(ok.sum()),
                length_km=round(float(d[-1]) / 1000, 2), relief_m=round(float(z.max() - z[0]), 1),
                area_km2=round(float(a[0]), 1))


def _flow_dir(r, c, k, span=12):
    a, b = max(k - span, 0), min(k + span, len(r) - 1)
    dr, dc = float(r[a] - r[b]), float(c[a] - c[b])              # downstream to upstream along the list
    n = np.hypot(dr, dc)
    return (dr / n, dc / n) if n > 0 else (1.0, 0.0)


def sections(h, t, dx, every_m=250.0, reach_m=1500.0, a_min_km2=1.0, rock=None, keep=False):
    """Valley cross-sections square to the river along trunk t. Returns a list of dicts: d, a (km2), floor (width of ground
    within 2 m of the channel's lowest ground, m), w10, w20, w50 (width below 10, 20, 50 m above it), side (mean slope
    degrees between 5 and 50 m above), rock (unit id at the channel, if a rock raster is given)."""
    ny, nx = h.shape
    out = []
    next_d = every_m
    s = np.arange(-reach_m, reach_m + dx / 2, dx / 2)
    for k in range(len(t["d"])):
        if t["d"][k] < next_d or t["a"][k] < a_min_km2:
            continue
        next_d = t["d"][k] + every_m
        r0, c0 = t["r"][k], t["c"][k]
        fr, fc = _flow_dir(t["r"], t["c"], k)
        pr, pc = -fc, fr                                             # square to the flow
        rr, cc = r0 + pr * s / dx, c0 + pc * s / dx
        inside = (rr >= 0) & (rr <= ny - 1) & (cc >= 0) & (cc <= nx - 1)
        if inside.mean() < 0.9:
            continue
        z = ndi.map_coordinates(h, [np.clip(rr, 0, ny - 1), np.clip(cc, 0, nx - 1)], order=1)
        mid = len(s) // 2
        near = np.abs(s) <= 3 * dx
        z0 = float(z[near].min())

        def width(above):
            m = z <= z0 + above
            j0 = int(np.argmin(np.where(near, z, np.inf)))
            if not m[j0]:
                return np.nan
            a_, b_ = j0, j0
            while a_ > 0 and m[a_ - 1]:
                a_ -= 1
            while b_ < len(m) - 1 and m[b_ + 1]:
                b_ += 1
            if a_ == 0 or b_ == len(m) - 1:
                return np.nan                                        # not closed inside the reach
            return (b_ - a_ + 1) * dx / 2

        sl = np.degrees(np.arctan(np.abs(np.gradient(z, dx / 2))))
        band = (z > z0 + 5) & (z < z0 + 50)
        out.append(dict(d=float(t["d"][k]), a=float(t["a"][k]), floor=width(2.0), w10=width(10.0), w20=width(20.0),
                        w50=width(50.0), side=float(sl[band].mean()) if band.any() else np.nan,
                        rock=int(rock[r0, c0]) if rock is not None else -1, z=z0,
                        **(dict(s=s.astype(np.float32), dz=(z - z0).astype(np.float32)) if keep else {})))
    return out


def funnel(h, dx, hw, box=None, open_sea_m=400.0, deep_m=-2.0):
    """Width of ground below high water (hw, m) against distance from the open sea, inside box (r0, r1, c0, c1 cells).
    The open sea is deep water (under deep_m) that survives an opening of open_sea_m and touches the window's edge.
    Returns x (m), W (m) and the fit W0, Lb over the stretch where the funnel narrows."""
    from skimage.graph import MCP_Geometric
    ny, nx = h.shape
    deep = h < deep_m
    k = max(int(open_sea_m / dx), 1)
    op = ndi.binary_opening(deep, structure=np.ones((3, 3), bool), iterations=k // 2)
    lab, nlab = ndi.label(op)
    edge = np.unique(np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]])
    sea = np.isin(lab, edge[edge > 0])
    wet = h <= hw
    sel = np.ones(h.shape, bool)
    if box is not None:
        sel[:] = False
        sel[box[0]:box[1], box[2]:box[3]] = True
    wet &= sel | sea
    cost = np.where(wet, 1.0, np.inf)
    m = MCP_Geometric(cost)
    starts = np.argwhere(sea & sel) if (sea & sel).any() else np.argwhere(sea)
    dist, _ = m.find_costs(starts)
    dist = dist * dx
    est = wet & sel & ~sea & np.isfinite(dist)
    if not est.any():
        return dict(x=[], W=[])
    bins = np.arange(0, float(dist[est].max()) + 2 * dx, 4 * dx)
    hist, _ = np.histogram(dist[est], bins)
    W = hist * dx * dx / (4 * dx)
    x = bins[:-1] + 2 * dx
    ok = W > 2 * dx
    fit = {}
    if ok.sum() > 4:
        j = int(np.argmax(np.where(ok, W, 0)))                       # fit from the widest point inward
        xs, ws = x[j:][W[j:] > 2 * dx], W[j:][W[j:] > 2 * dx]
        if len(xs) > 4:
            b, a = np.polyfit(xs, np.log(ws), 1)
            fit = dict(W0=round(float(np.exp(a + b * xs[0])), 1), Lb_km=round(float(-1 / b) / 1000, 2) if b < 0 else None,
                       length_km=round(float(xs[-1]) / 1000, 2), x_widest_km=round(float(x[j]) / 1000, 2))
    return dict(x=x.tolist(), W=W.tolist(), **fit)


def funnel_path(h, dx, hw, seed_rc, open_sea_m=400.0, deep_m=-2.0, every_m=100.0, reach_m=4000.0):
    """Estuary width below high water along its axis. The axis is the path through ground below hw from seed_rc (a
    cell up the estuary) to the open sea that keeps furthest from the banks. At each point every_m along it the width is
    the stretch of ground below hw on a line square to the axis, through the axis point. Returns x (m from the mouth,
    the point where the axis enters the open sea), W (m), and W0, Lb (km) of a fit W = W0 exp(-x / Lb)."""
    from skimage.graph import MCP_Geometric
    ny, nx = h.shape
    deep = h < deep_m
    k = max(int(open_sea_m / dx), 1)
    op = ndi.binary_opening(deep, structure=np.ones((3, 3), bool), iterations=k // 2)
    lab, _ = ndi.label(op)
    edge = np.unique(np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]])
    sea = np.isin(lab, edge[edge > 0])
    wet = (h <= hw) | sea
    dbank = ndi.distance_transform_edt(wet) * dx
    cost = np.where(wet, 1.0 / (1.0 + dbank / 50.0), np.inf)
    if len(seed_rc) == 4:                                           # a box (r0, r1, c0, c1): the wet cell in it farthest
        b = seed_rc                                                 # along the water from the open sea
        dcost = MCP_Geometric(np.where(wet, 1.0, np.inf))
        dd, _ = dcost.find_costs(np.argwhere(sea)[:: max(1, int(sea.sum() // 20000))])
        sub = np.where(np.isfinite(dd[b[0]:b[1], b[2]:b[3]]), dd[b[0]:b[1], b[2]:b[3]], -1)
        i, j = np.unravel_index(int(np.argmax(sub)), sub.shape)
        seed_rc = (b[0] + i, b[2] + j)
    r0, c0 = int(seed_rc[0]), int(seed_rc[1])
    if not wet[r0, c0]:                                            # the seed snaps to the nearest wet cell
        _, ind = ndi.distance_transform_edt(~wet, return_indices=True)
        r0, c0 = int(ind[0][r0, c0]), int(ind[1][r0, c0])
    m = MCP_Geometric(cost)
    cum, _ = m.find_costs([(r0, c0)])
    cs = np.where(sea, cum, np.inf)
    if not np.isfinite(cs).any():
        return dict(x=[], W=[])
    e = np.unravel_index(int(np.argmin(cs)), cs.shape)
    path = np.array(m.traceback(e))                                # seed first, ends at the first open-sea cell
    p = path[::-1]                                                  # mouth first
    d = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T) * dx)]
    s = np.arange(-reach_m, reach_m + dx / 2, dx / 2)
    xs, Ws, As = [], [], []
    nxt = 0.0
    for kk in range(len(p)):
        if d[kk] < nxt:
            continue
        nxt = d[kk] + every_m
        a, b = max(kk - 6, 0), min(kk + 6, len(p) - 1)
        dr, dc = float(p[b, 0] - p[a, 0]), float(p[b, 1] - p[a, 1])
        n_ = np.hypot(dr, dc) or 1.0
        pr, pc = -dc / n_, dr / n_
        rr, cc = p[kk, 0] + pr * s / dx, p[kk, 1] + pc * s / dx
        z = ndi.map_coordinates(h, [np.clip(rr, 0, ny - 1), np.clip(cc, 0, nx - 1)], order=1, cval=1e3)
        out = (rr < 0) | (rr > ny - 1) | (cc < 0) | (cc > nx - 1)
        mk = (z <= hw) & ~out
        j = len(s) // 2
        if not mk[j]:
            continue
        a_, b_ = j, j
        while a_ > 0 and mk[a_ - 1]:
            a_ -= 1
        while b_ < len(mk) - 1 and mk[b_ + 1]:
            b_ += 1
        xs.append(float(d[kk]))
        Ws.append((b_ - a_ + 1) * dx / 2)
        seg = z[a_:b_ + 1]
        As.append(float(np.clip(-seg, 0, None).sum() * dx / 2))     # cross-section under mean sea level (m2)
    xs, Ws = np.array(xs), np.array(Ws)
    fit = {}
    ok = Ws < 2 * reach_m - dx
    if ok.sum() > 5:
        b, a = np.polyfit(xs[ok], np.log(Ws[ok]), 1)
        fit = dict(W0=round(float(np.exp(a)), 1), Lb_km=round(float(-1 / b) / 1000, 2) if b < 0 else None,
                   length_km=round(float(xs[-1]) / 1000, 2))
    return dict(x=xs.tolist(), W=Ws.tolist(), A=As, path=p, **fit)
