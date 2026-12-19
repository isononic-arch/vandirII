"""Grid grain measures (PROPOSAL, grid-grain study, 19 December 2026). The same code runs on real ground and on ours.

1. Axis bias by wavelength: power along the two diagonals over power along the two grid axes, in bands of wavelength.
   Real ground has no reason to know the grid, so it should sit near 1. Power is the 2-D periodogram of the raster
   (a plane removed, radial Hann window); a wave vector counts as "axis" within `half_deg` of 0 or 90 degrees, "diagonal"
   within `half_deg` of 45 or 135 degrees. Turning a DEM by 45 degrees should turn r into about 1/r (the check of the
   measure itself).
2. Straight valleys on the grid bearings: channels over `a_min_km2` are traced on a D8-routed, depression-filled copy of
   the raster (the same routing on every raster, ours and real); each channel is cut into links between confluences, and
   straight runs are stretches over `run_m` whose cells all lie within `dev_m` of the chord joining the run's ends (a
   test that does not favour grid bearings); a run's bearing is its chord's. The share of valley length in straight runs is split by the run's bearing: within tol of the four grid
   bearings (0, 45, 90, 135) against the other bearings, per degree of bearing so both are rates.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

BANDS = ((16, 40), (40, 80), (80, 160), (160, 256), (256, 640), (640, 1280))


def _detrend(h):
    ny, nx = h.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    A = np.c_[xx.ravel(), yy.ravel(), np.ones(h.size)]
    c, *_ = np.linalg.lstsq(A, h.ravel(), rcond=None)
    return h - (A @ c).reshape(h.shape)


def round_window(ny, nx):
    """A radial Hann window on the inscribed circle. A separable (square) Hann window leaks the strong long-wave power
    along the two grid axes, which would itself read as axis bias at short waves."""
    y = (np.arange(ny) + 0.5 - ny / 2) / (ny / 2)
    x = (np.arange(nx) + 0.5 - nx / 2) / (nx / 2)
    r = np.hypot(x[None, :], y[:, None])
    return np.where(r < 1, 0.5 * (1 + np.cos(np.pi * r)), 0.0)


def spectrum(h, dx, mask=None):
    """Periodogram of a raster (plane removed, radial Hann window). Masked cells (sea) are set to the mean before windowing."""
    a = np.asarray(h, np.float64).copy()
    if mask is not None:
        a[mask] = np.nan
    m = np.nanmean(a)
    a = np.where(np.isfinite(a), a, m)
    a = _detrend(a)
    ny, nx = a.shape
    w = round_window(ny, nx)
    P = np.abs(np.fft.fft2(a * w)) ** 2
    ky = np.fft.fftfreq(ny, dx)[:, None]
    kx = np.fft.fftfreq(nx, dx)[None, :]
    return P, kx, ky


def axis_ratio(h, dx, mask=None, bands=BANDS, half_deg=15.0, spec=None):
    """{band: diagonal power / axis power}. Wavelength bands in metres."""
    P, kx, ky = spec if spec is not None else spectrum(h, dx, mask)
    k = np.hypot(kx, ky)
    th = np.degrees(np.arctan2(np.abs(ky), np.abs(kx)))                  # 0..90
    ax = (th < half_deg) | (th > 90 - half_deg)
    dg = np.abs(th - 45) < half_deg
    out = {}
    for lo, hi in bands:
        ring = (k > 1.0 / hi) & (k <= 1.0 / lo)
        a, d = P[ring & ax], P[ring & dg]
        out[(lo, hi)] = float(d.mean() / a.mean()) if a.size > 3 and d.size > 3 else float("nan")
    return out


def rotate45(h):
    """The raster turned 45 degrees (bilinear), cropped to the largest square inside the original."""
    r = ndi.rotate(np.asarray(h, np.float64), 45, reshape=False, order=1, mode="nearest")
    n = h.shape[0]
    c = int(n * (1 - 1 / np.sqrt(2)) / 2) + 2
    return r[c:n - c, c:n - c]


# ------------------------------------------------------------------------------------------------ straight valleys
_OX = np.array([1, 1, 0, -1, -1, -1, 0, 1])
_OY = np.array([0, 1, 1, 1, 0, -1, -1, -1])


def d8(h, dx, sea=None, eps=1e-5):
    """Routing for tracing: the ice step's priority-flood router (sim/ice.c ice_route: closed hollows filled with a tiny
    rise, flats drained towards their spill, each cell to its steepest already-flooded neighbour). Sea cells are lowered
    so they drain first. Returns receiver index (-1 at outlets), the order from outlets upward and drainage area (m2)."""
    from sim import ice
    a = np.asarray(h, np.float64).copy()
    if sea is not None and sea.any():
        a[sea] = np.nanmin(a[~sea]) - 100.0 if (~sea).any() else 0.0
    ny, nx = a.shape
    sf = np.zeros_like(a)
    recv = np.zeros(a.shape, np.int32)
    order = np.zeros(a.size, np.int32)
    dist = np.zeros(a.shape, np.float32)
    ice._lib().ice_route(np.ascontiguousarray(a), sf, recv, order, dist, nx, ny, float(dx), float(eps))
    rec = recv.ravel().astype(np.int64)
    rec[rec < 0] = -1
    if sea is not None:
        rec[sea.ravel()] = -1
    A = np.full(a.size, dx * dx)
    for i in order[::-1]:
        r = rec[i]
        if r >= 0:
            A[r] += A[i]
    return rec, order, A.reshape(a.shape)


def streams(rec, A, ch):
    """Main-stem decomposition of the channel cells: a stream starts at a channel head and runs down until it joins a
    larger stream (it is not the largest channel donor of the cell it enters, which ends it). Every channel cell is on
    exactly one stream, and a trunk is not cut where side channels join it. Yields arrays of cell indices, downstream."""
    Af = A.ravel()
    ci = np.flatnonzero(ch & (rec >= 0))
    r = rec[ci]
    o = np.lexsort((Af[ci], r))                       # by receiver, then area: the last of each receiver is its main donor
    main = np.full(rec.size, -1, np.int64)
    rs, cs = r[o], ci[o]
    last = np.r_[rs[1:] != rs[:-1], True]
    main[rs[last]] = cs[last]
    has_donor = np.zeros(rec.size, bool)
    has_donor[r] = True
    for hd in np.flatnonzero(ch & ~has_donor):
        path = [hd]
        j = rec[hd]
        prev = hd
        while j >= 0:
            path.append(j)
            if main[j] != prev or not ch[j]:
                break
            prev, j = j, rec[j]
        yield np.array(path)


def straight_runs(xs, ys, dx, run_m=400.0, dev_m=12.0, step=4, max_pts=200):
    """Straight runs along one polyline (cell coordinates): from each start (every `step` points, or the end of the last
    run) the longest stretch whose points all lie within dev_m of the chord joining its ends. A D8 staircase along any
    bearing strays at most about 0.7 cells from its chord, so the test does not favour grid bearings. Returns a list of
    (start index, end index, chord bearing in degrees 0..180) for runs of at least run_m."""
    n = len(xs)
    out = []
    s = 0
    dev = dev_m / dx
    while s < n - 2:
        e1 = min(n, s + max_pts)
        X, Y = xs[s:e1] - xs[s], ys[s:e1] - ys[s]           # points relative to the start
        L = np.hypot(X, Y)
        # deviation of point j from chord s->e: |X_e Y_j - Y_e X_j| / L_e, for all e (rows) and j (cols), j <= e
        D = np.abs(X[:, None] * Y[None, :] - Y[:, None] * X[None, :]) / np.maximum(L[:, None], 1e-9)
        D = np.where(np.tri(len(X), dtype=bool), D, 0.0)
        ok = np.maximum.accumulate((D > dev).any(axis=1)) == 0  # every e up to the first failure
        e = int(np.flatnonzero(ok)[-1]) if ok.any() else 0
        if L[e] * dx >= run_m:
            b = np.degrees(np.arctan2(Y[e], X[e])) % 180.0
            out.append((s, s + e, b))
            s = s + e
        else:
            s += step
    return out


def straight_share(h, dx, sea=None, a_min_km2=0.1, run_m=400.0, tol_deg=5.0, dev_m=12.0, routed=None, margin_m=0.0):
    """Share of channel length in straight runs over run_m (chord test, dev_m) on grid bearings and on other bearings.
    Returns dict(grid, other (shares of all channel length), grid_per_deg, other_per_deg, ratio, length_km, runs).
    ratio = grid_per_deg / other_per_deg: 1 means grid bearings are no more favoured than any other."""
    ny, nx = h.shape
    rec, order, A = routed if routed is not None else d8(h, dx, sea)
    ch = (A.ravel() >= a_min_km2 * 1e6) & (rec >= 0)
    if sea is not None:
        ch &= ~sea.ravel()
    m = int(margin_m / dx)
    tot = grid_len = other_len = 0.0
    nruns = 0
    for p in streams(rec, A, ch):
        if len(p) < 3:
            continue
        p = np.array(path)
        ys, xs = (p // nx).astype(float), (p % nx).astype(float)
        seg = np.hypot(np.diff(xs), np.diff(ys)) * dx
        inside = ((xs[:-1] >= m) & (xs[:-1] < nx - m) & (ys[:-1] >= m) & (ys[:-1] < ny - m)) if m > 0 else np.ones(len(seg), bool)
        tot += seg[inside].sum()
        for s0, e0, b in straight_runs(xs, ys, dx, run_m, dev_m):
            Lin = seg[s0:e0][inside[s0:e0]].sum()
            nruns += 1
            g = min(abs(((b - c) + 90) % 180 - 90) for c in (0, 45, 90, 135))
            if g <= tol_deg:
                grid_len += Lin
            else:
                other_len += Lin
    grid_deg = 4 * 2 * tol_deg
    other_deg = 180.0 - grid_deg
    g, o = grid_len / max(tot, 1), other_len / max(tot, 1)
    return dict(grid=g, other=o, grid_per_deg=g / grid_deg, other_per_deg=o / other_deg,
                ratio=(g / grid_deg) / max(o / other_deg, 1e-9), length_km=tot / 1000.0, runs=nruns)


def straight_share_turned(h, dx, sea=None, theta=22.5, tol_deg=5.0, **kw):
    """Straight valleys measured on the raster turned by theta degrees, so the tracing's own grid (D8 draws straight runs
    along its 8 bearings on planes and flats, on any ground) lies 22.5 degrees off the world's grid. Run bearings are
    turned back to world bearings and sorted into three classes of equal width (2 tol each, four bearings each):
      grid     within tol of 0, 45, 90, 135 (world grid)
      control  within tol of 11.25, 33.75, ... (halfway between the world grid and the tracing grid: neither)
      tracing  within tol of 22.5, 67.5, ... (the tracing grid's own bearings, for reference)
    Returns shares of channel length and excess = grid / control (1 = world grid bearings not favoured)."""
    from scipy import ndimage as ndi
    a = np.asarray(h, np.float64)
    s = np.zeros(a.shape, bool) if sea is None else np.asarray(sea, bool)
    valid = ndi.rotate((~s).astype(np.float32), theta, reshape=True, order=0, mode="constant", cval=0.0) > 0.5
    fill = float(np.nanmin(a)) - 50.0
    r = ndi.rotate(np.where(s, fill, a), theta, reshape=True, order=1, mode="constant", cval=fill)
    sea_r = ~valid
    ny, nx = r.shape
    rec, order, A = d8(r, dx, sea_r)
    out = dict(grid=0.0, control=0.0, tracing=0.0, length_km=0.0, runs=0)
    ch = (A.ravel() >= kw.get("a_min_km2", 0.1) * 1e6) & (rec >= 0) & ~sea_r.ravel()
    tot = 0.0
    acc = dict(grid=0.0, control=0.0, tracing=0.0)
    for p in streams(rec, A, ch):
        if len(p) < 3:
            continue
        ys, xs = (p // nx).astype(float), (p % nx).astype(float)
        seg = np.hypot(np.diff(xs), np.diff(ys)) * dx
        tot += seg.sum()
        for s0, e0, b in straight_runs(xs, ys, dx, kw.get("run_m", 400.0), kw.get("dev_m", 12.0)):
            # ndi.rotate turns the picture by +theta counter-clockwise; rows run down, so a bearing atan2(dy, dx) in the
            # turned raster is the world bearing minus theta... turned back:
            wb = (b + theta) % 180.0
            L = seg[s0:e0].sum()
            out["runs"] += 1
            d = lambda c: abs(((wb - c) + 90) % 180 - 90)
            if min(d(c) for c in (0, 45, 90, 135)) <= tol_deg:
                acc["grid"] += L
            elif min(d(c) for c in (11.25, 33.75, 56.25, 78.75, 101.25, 123.75, 146.25, 168.75)) <= tol_deg / 2:
                acc["control"] += 2 * L / 2      # eight half-width windows: the same 40 degrees in all as the grid class
            elif min(d(c) for c in (22.5, 67.5, 112.5, 157.5)) <= tol_deg:
                acc["tracing"] += L
    for k in acc:
        out[k] = acc[k] / max(tot, 1)
    out["length_km"] = tot / 1000.0
    out["excess"] = out["grid"] / max(out["control"], 1e-9)
    return out
