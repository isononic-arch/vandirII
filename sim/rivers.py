"""River planform: meanders, oxbows, floodplains, braids, estuaries and deltas for the big rivers (PROPOSAL).

The erosion kernel routes water cell to cell on a 64 m grid, so a 200 m river is a staircase of cells with no bends
of its own. This step, run after the ice ages and the shore sorting, gives every river wider than `rivers.min_width_m`
a channel that a person standing beside it would believe:

1. Small lakes the kernel left strung along a big river (flooded hollows) are filled to floodplain; each river is
   traced as a polyline, smoothed, and continued upstream as the kernel's flow path so no line starts from nothing.
2. Where a real river would meander (gentle slope, room on the valley floor) the centreline migrates for a few
   thousand model years under the classic bend-flow rule (Ikeda, Parker and Sawai 1981; Howard and Knutson 1984):
   a bend moves outward at a rate set by its own curvature and the curvature just upstream, so bends grow, travel
   downstream and tighten until their necks meet; each neck cut-off leaves an oxbow lake (the Allier, the Tisza).
   Bank strength varies (loose sand against rock, and patchy clay plugs), so some bends grow big and irregular and
   others stay tight. Valley walls hold the belt; steep reaches stay straight, or braid on loose gravel into a wide
   bed of shifting threads round lens-shaped bars (the Tagliamento, the Durance, the Rakaia).
3. At the sea a mouth on a coast that keeps its sand (`kept_share` high) builds a delta: a fan of sand pushed into
   the sea, sized from the river's flow, with distributaries, levees, lagoons between them and a smooth wave-trimmed
   front (the Rhone and the Camargue, the Ebro, the Po). Other mouths have a tidal reach: the channel widens
   exponentially toward the sea between mud flats (the Gironde, the Scheldt), or in a narrow drowned valley (a ria)
   simply runs out into deepening water.
4. The product is a set of vectors (centrelines with width, depth, bank and water level at every node; oxbows; belts;
   braid plains and threads; delta branches; tidal reaches; creeks) saved as `riv_*` arrays in the planet file. The
   finer levels rebuild the channel from them. Their footprint on the 64 m raster is written into the ground: channel
   carved, floodplain flattened at bank height across the meander belt, low levees, the water surface, and a class.

    python3 -m sim.rivers out/planet/L0_64_east.npz [east]   ->  ..._rivers.npz beside it (trials only)
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
from scipy.signal import lfilter
from scipy.spatial import cKDTree

YEAR = 3.156e7
OFF = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
# feature classes on the rasters
NONE, CHANNEL, BAR, OXBOW, FLOODPLAIN, LEVEE, BRAIDPLAIN, MUDFLAT, DELTAPLAIN, LAGOON = range(10)
CLASS_NAMES = ["none", "channel", "bar", "oxbow", "floodplain", "levee", "braid plain", "mud flat", "delta plain", "lagoon"]
# kinds of vector line (per node)
KINDS = ["meandering", "transitional", "straight", "braided", "lake", "delta", "oxbow", "thread", "belt", "braidplain", "tidal", "creek"]

DEFAULTS = dict(
    enabled=True,
    min_width_m=25.0,          # rivers narrower than this are left as the erosion kernel drew them
    width_coef=7.0,            # width m = width_coef * sqrt(flow m3/s) (Leopold and Maddock 1953)
    depth_coef=0.3,            # bankfull depth m = depth_coef * width ^ depth_exp
    depth_exp=0.6,
    water_share=0.6,           # ordinary water depth as a share of bankfull depth
    years=3000,                # model years of bend migration
    dt_years=2.0,
    migration_per_year=0.04,   # outward bank migration in channel widths per year for a bend of radius one width
    friction=0.02,             # channel friction coefficient Cf: sets how far downstream a bend's flow is felt
    omega=-1.0, gamma=2.5,     # Ikeda, Parker and Sawai's weights of local and upstream curvature
    seed_amp=0.4,              # starting bends, in channel widths, about 12 widths long
    bank_noise=0.6,            # spread of bank strength (log units) over patches about bank_noise_km across
    bank_noise_km=1.2,
    rock_resistance=0.6,       # banks of rock (little loose sediment) migrate at this share of the rate in sand
    max_bend=0.55,             # tightest bend: curvature x width (radius at least about 1.8 widths)
    cutoff_widths=1.6,         # a neck is cut when two loops' centrelines come this close (in widths)
    cutoff_min_widths=8.0,     # ... and are at least this far apart along the channel
    belt_max_widths=9.0,       # the belt reaches at most this far either side of the valley axis (in widths)
    room_above_bank_m=4.0,     # valley floor counts as room for the belt if no higher than this above the bank
    braid_factor=1.0,          # scales the Leopold and Wolman braid line, slope = 0.012 Q^-0.44 (Q in m3/s)
    meander_free_below=0.6,    # free meanders where slope is below this share of the braid line ...
    meander_none_above=1.6,    # ... none above this share
    braid_min_sed_m=0.5,       # a steep reach braids only on loose sediment at least this thick; else it is confined
    braid_min_km=1.5,
    braid_plain_widths=4.5,    # a braid plain is this many single-thread widths across
    braid_threads=6,
    levee_m=0.8, levee_widths=1.0,
    oxbow_fill=0.5,            # share of an oxbow's depth already silted up
    oxbow_keep_years=1200,     # loops cut off longer ago than this are silted up and left as floodplain
    lake_fill_km2=0.6,         # lakes smaller than this on a big river are filled to floodplain
    creek_km=8.0,              # each river is drawn this far further upstream as the kernel's flow path ...
    creek_min_width_m=3.0,     # ... while it is at least this wide
    delta_kept=2.0,            # a mouth whose coast keeps at least this share of sand builds a delta
    delta_radius_coef=0.15,    # delta radius km = coef x sqrt(flow m3/s) x sqrt(kept_share / 4) ...
    delta_radius_min_km=1.5,
    delta_radius_max_km=6.0,
    delta_half_angle_deg=70.0,
    delta_branches=3,
    delta_main_share=0.7,      # flow share of the main distributary (the Grand Rhone carries about 85 to 90%)
    delta_lagoons=2,
    delta_apex_freedom=0.3,    # meander freedom left to the river above a delta apex
    estuary_efold_km=8.0,      # a tidal channel widens by e every this many km toward the sea (Gironde, Scheldt at our squeeze)
    estuary_flare_max=6.0,
    tidal_limit_m=1.0,         # the tidal reach starts where the bank is this low
    tidal_max_km=8.0,          # a channel is drawn at most this far into its inlet
    smooth_cells=1.5,
)


def config(cfg: dict | None) -> dict:
    c = dict(DEFAULTS)
    c.update((cfg or {}).get("rivers", {}) or {})
    return c


def width_m(q, c=DEFAULTS):
    return c["width_coef"] * np.sqrt(np.maximum(q, 0.0) / YEAR)


def depth_m(w, c=DEFAULTS):
    return c["depth_coef"] * np.maximum(w, 0.0) ** c["depth_exp"]


# ---------------------------------------------------------------------------------------------- the network
def receivers(h, q, surf, ocean=None):
    """Each cell's downstream neighbour: the lowest (by water surface) neighbour carrying more water; at the coast the
    lowest sea neighbour. -1 if none."""
    ny, nx = h.shape
    z = np.maximum(surf, h)
    best = np.full(h.shape, -1, np.int64)
    low = np.full(h.shape, np.inf)
    idx = np.arange(ny * nx).reshape(ny, nx)
    for dy, dx in OFF:
        zn = np.roll(z, (-dy, -dx), (0, 1))
        qn = np.roll(q, (-dy, -dx), (0, 1))
        ok = (qn > q) & (zn < low)
        best = np.where(ok, np.roll(idx, (-dy, -dx), (0, 1)), best)
        low = np.where(ok, zn, low)
    if ocean is not None:
        lows = np.full(h.shape, np.inf)
        for dy, dx in OFF:
            zn = np.roll(z, (-dy, -dx), (0, 1))
            on = np.roll(ocean, (-dy, -dx), (0, 1))
            ok = (best < 0) & on & ~ocean & (zn < lows)
            best = np.where(ok, np.roll(idx, (-dy, -dx), (0, 1)), best)
            lows = np.where(ok, zn, lows)
    best[[0, -1], :] = -1
    best[:, [0, -1]] = -1
    return best


def trace(h, q, surf, ocean, dx, c, rec=None):
    """The rivers wider than the threshold as streams: lists of cells from source to mouth or junction.

    The trunk is followed up from its mouth by always taking the largest inflow; every other inflow starts a
    tributary that ends where it joins. Returns a list of dicts (cells (row, col), parent index, mouth flag) and the
    downstream links used.
    """
    w = width_m(q, c)
    land = ~ocean
    river = land & (w >= c["min_width_m"])
    rec = receivers(h, q, surf, ocean) if rec is None else rec
    ny, nx = h.shape
    flat_r = rec.ravel()
    rv = river.ravel().copy()
    lv = land.ravel()
    front = np.flatnonzero(rv)
    while len(front):                                                        # a river keeps going until it reaches the sea
        t = flat_r[front]
        t = np.unique(t[t >= 0])
        t = t[lv[t] & ~rv[t]]
        rv[t] = True
        front = t
    donors: dict[int, list[int]] = {}
    for i in np.flatnonzero(rv):
        t = flat_r[i]
        if t >= 0:
            donors.setdefault(int(t), []).append(int(i))
    qf = q.ravel()
    outlets = [int(i) for i in np.flatnonzero(rv) if flat_r[i] < 0 or not rv[flat_r[i]]]
    streams = []
    stack = [(o, -1, int(flat_r[o])) for o in sorted(outlets, key=lambda i: -qf[i])]
    while stack:
        start, parent, after = stack.pop(0)
        cells = [start]
        cur = start
        while True:
            ds = [d for d in donors.get(cur, []) if rv[d]]
            if not ds:
                break
            ds.sort(key=lambda d: -qf[d])
            for d in ds[1:]:
                stack.append((d, len(streams), cur))
            cur = ds[0]
            cells.append(cur)
        cells = cells[::-1]                                                   # source first
        mouth = parent < 0 and after >= 0 and ocean.ravel()[after]
        if after >= 0:
            cells.append(after)                                               # end on the junction cell or the first sea cell
        rc = np.array(np.unravel_index(np.array(cells), (ny, nx))).T
        streams.append(dict(cells=rc, parent=parent, mouth=bool(mouth)))
    return streams, rec


def creek_path(cell, q, c, dx, ny, nx, donors_of):
    """The kernel's flow path upstream of a river's first cell, while it is at least `creek_min_width_m` wide."""
    path = [cell]
    cur = cell
    for _ in range(int(c["creek_km"] * 1000 / dx)):
        ds = donors_of(cur)
        if len(ds) == 0:
            break
        d = int(ds[np.argmax(q.ravel()[ds])])
        if width_m(q.ravel()[d], c) < c["creek_min_width_m"]:
            break
        path.append(d)
        cur = d
    return np.array(np.unravel_index(np.array(path[::-1]), (ny, nx))).T


# ---------------------------------------------------------------------------------------------- geometry helpers
def resample(x, y, step, *attrs):
    """Resample a polyline to nodes `step` apart along it (step may vary: an array per node). Attributes follow."""
    s = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), np.diff(y)))])
    if np.ndim(step):
        sig = np.concatenate([[0.0], np.cumsum(np.diff(s) / (0.5 * (step[1:] + step[:-1])))])
        n = max(int(np.ceil(sig[-1])), 2)
        sn = np.interp(np.linspace(0, sig[-1], n + 1), sig, s)
    else:
        n = max(int(np.ceil(s[-1] / step)), 2)
        sn = np.linspace(0, s[-1], n + 1)
    out = [np.interp(sn, s, x), np.interp(sn, s, y)]
    out += [np.interp(sn, s, a) for a in attrs]
    return out


def curvature(x, y):
    if len(x) < 3:
        return np.zeros(len(x))
    dx_, dy_ = np.gradient(x), np.gradient(y)
    ddx, ddy = np.gradient(dx_), np.gradient(dy_)
    return (dx_ * ddy - dy_ * ddx) / np.maximum((dx_ ** 2 + dy_ ** 2) ** 1.5, 1e-9)


def normals(x, y):
    if len(x) < 2:
        return np.zeros(len(x)), np.ones(len(x))
    tx, ty = np.gradient(x), np.gradient(y)
    n = np.maximum(np.hypot(tx, ty), 1e-9)
    return -ty / n, tx / n


def length(x, y):
    return float(np.hypot(np.diff(x), np.diff(y)).sum())


def arclen(x, y):
    return np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), np.diff(y)))])


def self_intersections(x, y):
    """Number of pairs of non-adjacent segments of a polyline that cross."""
    p = np.c_[x, y]
    a, b = p[:-1], p[1:]
    if len(a) < 3:
        return 0
    t = cKDTree((a + b) / 2)
    seg = np.hypot(*(b - a).T)
    pairs = t.query_pairs(float(seg.max()) * 1.01 + 1e-9, output_type="ndarray")
    if not len(pairs):
        return 0
    i, j = pairs.min(1), pairs.max(1)
    keep = j - i > 1
    i, j = i[keep], j[keep]

    def orient(p, q, r):
        return np.sign((q[:, 0] - p[:, 0]) * (r[:, 1] - p[:, 1]) - (q[:, 1] - p[:, 1]) * (r[:, 0] - p[:, 0]))
    o1, o2 = orient(a[i], b[i], a[j]), orient(a[i], b[i], b[j])
    o3, o4 = orient(a[j], b[j], a[i]), orient(a[j], b[j], b[i])
    return int(((o1 * o2 < 0) & (o3 * o4 < 0)).sum())


# ---------------------------------------------------------------------------------------------- migration
def migrate(x, y, b, f, room, c, rng, years=None, erod=None):
    """Curvature-driven migration of one centreline with neck cut-offs (Howard and Knutson 1984).

    x, y: node positions (m); b: width (m); f: freedom 0..1 per node (0 = held straight); room(x, y) -> 0..1, where
    the valley floor allows the channel; erod(x, y) -> bank erodibility. Both ends stay pinned. Returns x, y, b, f,
    the oxbows cut off (x, y, b, age) and the paths swept (the belt).
    """
    years = c["years"] if years is None else years
    nsteps = int(years / c["dt_years"])
    b = np.maximum(b, 1.0)
    x, y, b, f = resample(x, y, 0.5 * b, b, f)
    n = len(x)
    pin = np.ones(n)
    pin[:3] = pin[-3:] = 0
    s = arclen(x, y) / np.maximum(b, 1)                                      # in widths
    nx_, ny_ = normals(x, y)                                                 # starting bends about 12 widths long, all the way along
    lam = 12.0 * rng.uniform(0.8, 1.25)
    wob = np.sin(2 * np.pi * s / lam + rng.uniform(0, 2 * np.pi)) * (0.6 + 0.4 * ndi.gaussian_filter1d(rng.standard_normal(n), 6.0))
    wob = wob * c["seed_amp"] * f * pin
    ok = np.asarray(room(x + nx_ * wob * b, y + ny_ * wob * b), float)
    x, y = x + nx_ * wob * b * ok, y + ny_ * wob * b * ok
    oxbows, swept = [], [(x.copy(), y.copy(), b.copy())]
    Dm = float(np.median(depth_m(b, c)))
    alpha = 2.0 * c["friction"] * float(np.median(b)) / Dm * 0.5           # decay per node (nodes are half a width apart)
    a = np.exp(-alpha)
    if f.max() <= 0.01:
        return x, y, b, f, oxbows, swept
    for it in range(nsteps):
        C = curvature(x, y)
        R0 = C * b
        conv = lfilter([1.0], [1.0, -a], R0) * (1 - a)                        # curvature felt from upstream, decaying downstream
        R1 = c["omega"] * R0 + c["gamma"] * conv
        rate = c["migration_per_year"] * b * f * np.clip(R1, -2, 2)
        if erod is not None:
            rate = rate * erod(x, y)
        rate[:3] = rate[-3:] = 0                                             # the ends stay where they are
        nx_, ny_ = normals(x, y)
        mv = -rate * c["dt_years"]                                           # positive R1 moves the bank outward
        xn, yn = x + nx_ * mv, y + ny_ * mv
        ok = np.where(np.isfinite(xn) & np.isfinite(yn), room(xn, yn), 0.0)
        x, y = x + (xn - x) * ok, y + (yn - y) * ok
        if it % 5 == 0:
            x, y, b, f = resample(x, y, 0.5 * b, b, f)
            sharp = np.abs(curvature(x, y) * b) > c["max_bend"]               # no bend tighter than the bank can hold
            for _ in range(3):
                w_ = np.where(sharp, 0.5, 0.25)
                w_[[0, -1]] = 0
                xs, ys = x.copy(), y.copy()
                xs[1:-1] = (1 - 2 * w_[1:-1]) * x[1:-1] + w_[1:-1] * (x[:-2] + x[2:])
                ys[1:-1] = (1 - 2 * w_[1:-1]) * y[1:-1] + w_[1:-1] * (y[:-2] + y[2:])
                x, y = xs, ys
        if it % 10 == 0:
            x, y, b, f, cut = cutoff(x, y, b, f, c)
            oxbows += [(ox, oy, ob, years - it * c["dt_years"]) for ox, oy, ob in cut]
        if it % 100 == 0:
            swept.append((x.copy(), y.copy(), b.copy()))
    x, y, b, f, cut = cutoff(x, y, b, f, c)
    oxbows += [(ox, oy, ob, 0.0) for ox, oy, ob in cut]
    swept.append((x.copy(), y.copy(), b.copy()))
    return x, y, b, f, oxbows, swept


def cutoff(x, y, b, f, c):
    """Cut every neck where two loops of the channel have nearly met; the loops become oxbow lakes."""
    cut = []
    tree = cKDTree(np.c_[x, y])
    bmax = float(b.max())
    pairs = tree.query_pairs(c["cutoff_widths"] * bmax, output_type="ndarray")
    if not len(pairs):
        return x, y, b, f, cut
    i, j = pairs.min(1), pairs.max(1)
    d = np.hypot(x[i] - x[j], y[i] - y[j])
    keep = (j - i > 2 * c["cutoff_min_widths"]) & (d < c["cutoff_widths"] * 0.5 * (b[i] + b[j]))
    if not keep.any():
        return x, y, b, f, cut
    i, j = i[keep], j[keep]
    drop = np.zeros(len(x), bool)
    last = -1
    for k in np.argsort(i):
        if i[k] <= last:
            continue
        jj = j[i == i[k]].max()
        cut.append((x[i[k]: jj + 1].copy(), y[i[k]: jj + 1].copy(), b[i[k]: jj + 1].copy()))
        drop[i[k] + 1: jj] = True
        last = jj
    return x[~drop], y[~drop], b[~drop], f[~drop], cut


# ---------------------------------------------------------------------------------------------- the step
class Raster:
    """Lookups on the 64 m raster by world metres."""

    def __init__(self, a, dx, x0, z0):
        self.a, self.dx, self.x0, self.z0 = a, dx, x0, z0

    def ij(self, x, y):
        c = np.clip(np.nan_to_num((x - self.x0) / self.dx).astype(int), 0, self.a.shape[1] - 1)
        r = np.clip(np.nan_to_num((y - self.z0) / self.dx).astype(int), 0, self.a.shape[0] - 1)
        return r, c

    def __call__(self, x, y):
        return self.a[self.ij(x, y)]


def braid_slope(qs, c):
    """Leopold and Wolman's (1957) line: rivers steeper than 0.012 Q^-0.44 (Q bankfull m3/s) braid."""
    return c["braid_factor"] * 0.012 * np.maximum(qs, 1e-3) ** -0.44


def fill_small_lakes(h, surf, ocean, q, dx, c):
    """Lakes the kernel left on a big river that are smaller than `lake_fill_km2` are filled to their water level
    (the river has silted its hollows), so the river runs through floodplain, not a string of beads."""
    lake = (~ocean) & (surf - h > 1.0)
    lab, n = ndi.label(lake)
    if not n:
        return h, surf, np.zeros(h.shape, bool)
    big = width_m(q, c) >= c["min_width_m"]
    area = np.bincount(lab.ravel(), minlength=n + 1) * dx * dx / 1e6
    onriver = np.bincount(lab.ravel(), weights=big.ravel().astype(float), minlength=n + 1) > 0
    fill = onriver & (area < c["lake_fill_km2"])
    fill[0] = False
    m = fill[lab]
    h = h.copy()
    surf = surf.copy()
    h[m] = surf[m] - 0.3
    surf[m] = h[m]
    return h, surf, m


def tidal_path(x_end, y_end, h, ocean, dx, x0, z0, c, D, open_w=1500.0):
    """From a river's mouth out along its inlet: follow the middle of the water (farthest from land) until the water is
    deeper than the channel or the inlet opens out. Returns x, y (m) and the inlet's width at each node."""
    dist = ndi.distance_transform_edt(ocean) * dx
    r, cc = int((y_end - z0) / dx), int((x_end - x0) / dx)
    ny, nx = h.shape
    path = [(r, cc)]
    seen = {(r, cc)}
    prev = None
    for _ in range(int(c["tidal_max_km"] * 1000 / dx)):
        best, bv = None, -np.inf
        for dy, dx_ in OFF:
            a, b2 = r + dy, cc + dx_
            if not (0 <= a < ny and 0 <= b2 < nx) or not ocean[a, b2] or (a, b2) in seen:
                continue
            v = dist[a, b2]
            if prev is not None:
                v += 20.0 * (dy * prev[0] + dx_ * prev[1]) / np.hypot(dy, dx_)   # keep going the same way
            if v > bv:
                best, bv = (a, b2), v
        if best is None:
            break
        prev = (best[0] - r, best[1] - cc)
        r, cc = best
        seen.add(best)
        path.append(best)
        if -h[r, cc] > max(3.0 * D, 8.0) or 2 * dist[r, cc] > open_w:
            break
    p = np.array(path, float)
    px, py = x0 + (p[:, 1] + 0.5) * dx, z0 + (p[:, 0] + 0.5) * dx
    if len(px) > 4:
        px, py = ndi.gaussian_filter1d(px, 4.0, mode="nearest"), ndi.gaussian_filter1d(py, 4.0, mode="nearest")
    px[0], py[0] = x_end, y_end
    inlet = 2.0 * dist[p[:, 0].astype(int), p[:, 1].astype(int)]
    return px[1:], py[1:], inlet[1:]


def planform(h, q, ocean, surf, sed, dx, x0, z0, cfg=None, kept=None, seed=0, log=print, recv=None):
    """The whole step on one raster. Returns the product (dict) including the ground after lake filling and delta
    building (`h_base`, `ocean`, `surf`, `lagoon`)."""
    c = config(cfg)
    rng = np.random.default_rng(seed)
    t0 = time.time()
    h = h.astype(np.float64)
    ocean = ndi.binary_propagation(ocean, mask=ocean | (h < 0.0))           # below-sea flats and inlet heads joined to the sea are sea
    surf = np.maximum(surf.astype(np.float64), h)
    h, surf, filled = fill_small_lakes(h, surf, ocean, q, dx, c)
    rec = receivers(h, q, surf, ocean)
    if recv is not None:                                                     # the kernel's own links where it has them
        r_ = np.asarray(recv, np.int64).reshape(h.shape)
        ok = (r_ >= 0) & (r_ != np.arange(h.size).reshape(h.shape)) & ~ocean
        rec = np.where(ok, r_, rec)
    streams, rec = trace(h, q, surf, ocean, dx, c, rec)
    lake = (~ocean) & (surf - h > 1.0)
    ny, nx = h.shape
    S = Raster(sed, dx, x0, z0)
    L = Raster(lake, dx, x0, z0)
    O = Raster(ocean, dx, x0, z0)
    K = Raster(np.ones(h.shape) if kept is None else kept, dx, x0, z0)
    zs = np.maximum(surf, h)
    # bank strength: patchy, and rock where there is little loose sediment
    noise = ndi.gaussian_filter(rng.standard_normal(h.shape), c["bank_noise_km"] * 1000 / dx / 2)
    noise /= max(float(noise.std()), 1e-9)
    erod_a = np.exp(c["bank_noise"] * noise) * np.where(ndi.gaussian_filter(sed.astype(np.float64), 1.0) > 1.0, 1.0, c["rock_resistance"])
    ERD = Raster(erod_a, dx, x0, z0)

    # 1. smooth traces with flow, a descending water level and per-node freedom
    for k, s in enumerate(streams):
        rc = s["cells"]
        px = x0 + (rc[:, 1] + 0.5) * dx
        py = z0 + (rc[:, 0] + 0.5) * dx
        qq = q[rc[:, 0], rc[:, 1]].astype(np.float64)
        if s["parent"] >= 0 or s["mouth"]:
            qq[-1] = qq[-2]                                                  # the junction or sea cell carries the parent's flow
        qq = np.maximum.accumulate(qq)                                       # flow never shrinks downstream
        zz = zs[rc[:, 0], rc[:, 1]]
        if s["mouth"]:
            zz[-1] = 0.0
        zz = np.minimum.accumulate(zz)                                       # water runs downhill
        n = len(px)
        if n > 4:
            ax = ndi.gaussian_filter1d(px, c["smooth_cells"], mode="nearest")
            ay = ndi.gaussian_filter1d(py, c["smooth_cells"], mode="nearest")
            ax[0], ay[0], ax[-1], ay[-1] = px[0], py[0], px[-1], py[-1]
        else:
            ax, ay = px, py
        s["axis"] = (ax, ay)
        s["q0"], s["z0"] = qq, zz
        sarc = arclen(ax, ay)
        win = max(int(2000 / dx), 3)
        zsm = ndi.uniform_filter1d(zz, win, mode="nearest")
        sl = np.maximum(-np.gradient(zsm, sarc + np.arange(n) * 1e-3), 0) if n > 1 else np.zeros(n)
        sl = ndi.uniform_filter1d(sl, win, mode="nearest")
        ratio = sl / braid_slope(qq / YEAR, c)
        free = np.clip((c["meander_none_above"] - ratio) / (c["meander_none_above"] - c["meander_free_below"]), 0, 1)
        inlake = L(ax, ay).astype(bool) | O(ax, ay).astype(bool)
        free[inlake] = 0
        tosea = (sarc[-1] - sarc) if s["mouth"] else np.full(n, np.inf)
        br = (ratio > c["meander_none_above"]) & (ndi.uniform_filter1d(S(ax, ay), win, mode="nearest") > c["braid_min_sed_m"]) & ~inlake & (tosea > 2000)
        lab, nl = ndi.label(br)
        for r_ in range(1, nl + 1):                                          # a braided reach is at least braid_min_km long
            m_ = lab == r_
            if np.ptp(sarc[m_]) < c["braid_min_km"] * 1000:
                br[m_] = False
        s["braid0"] = br
        free[br] = 0
        s["delta"] = False
        if s["mouth"] and float(K(ax[-1:], ay[-1:])[0]) >= c["delta_kept"]:  # a delta coast: the river above the apex stays calm
            Q = qq[-1] / YEAR
            R = float(np.clip(c["delta_radius_coef"] * np.sqrt(Q) * np.sqrt(float(K(ax[-1:], ay[-1:])[0]) / 4.0),
                              c["delta_radius_min_km"], c["delta_radius_max_km"])) * 1000
            s["delta"], s["delta_R"] = True, R
            free[tosea < 2.5 * R] = np.minimum(free[tosea < 2.5 * R], c["delta_apex_freedom"])
        s["ratio"], s["free0"], s["lake0"] = ratio, free, inlake

    # 2. room on the valley floor: ground no higher than the bank plus a margin, near this river
    room_a = np.zeros(h.shape, bool)
    if streams:
        allx = np.concatenate([s["axis"][0] for s in streams])
        ally = np.concatenate([s["axis"][1] for s in streams])
        allz = np.concatenate([s["z0"] for s in streams])
        allb = np.concatenate([width_m(s["q0"], c) for s in streams])
        tree = cKDTree(np.c_[allx, ally])
        YY, XX = np.mgrid[0:ny, 0:nx]
        cx, cy = x0 + (XX + 0.5) * dx, z0 + (YY + 0.5) * dx
        reach = c["belt_max_widths"] * max(float(allb.max()), 1.0) + dx
        d, ii = tree.query(np.c_[cx.ravel(), cy.ravel()], distance_upper_bound=reach)
        d, ii = d.reshape(h.shape), ii.reshape(h.shape)
        hit = np.isfinite(d)
        zb_near = np.where(hit, allz[np.minimum(ii, len(allz) - 1)], np.inf)
        b_near = np.where(hit, allb[np.minimum(ii, len(allb) - 1)], 0)
        near = hit & (d <= c["belt_max_widths"] * b_near + 0.5 * dx)
        room_a = near & (h - zb_near <= c["room_above_bank_m"]) & ~ocean & ~lake
        room_a = ndi.binary_opening(room_a, iterations=1) | (hit & (d < 0.75 * dx))
    ROOM = Raster(ndi.gaussian_filter(room_a.astype(np.float32), 1.0), dx, x0, z0)

    def room(xx, yy):                                                       # 0 outside the valley floor, easing to 1 inside
        return np.clip((ROOM(xx, yy) - 0.25) / 0.5, 0, 1)

    # 3. migrate, longest-lived first; tributaries meet their parent's final line at an acute angle
    oxbows, belts, braids = [], [], []
    for k, s in enumerate(streams):
        ax, ay = s["axis"]
        b = width_m(s["q0"], c)
        f = s["free0"].astype(np.float64)
        if len(ax) < 6:
            x, y, bb, ff = resample(ax, ay, np.maximum(0.5 * b, 4.0), b, f)
            ox, sw = [], [(x, y, bb)]
        else:
            f = ndi.gaussian_filter1d(f, 3.0)
            x, y, bb, ff, ox, sw = migrate(ax, ay, b, f, room, c, rng, erod=ERD)
        if s["parent"] >= 0:
            x, y, bb, ff, s["join"] = join(x, y, bb, ff, streams[s["parent"]])
        s["x"], s["y"], s["b"], s["f"] = x, y, bb, ff
        if ox:                                                               # newest first; a loop later crossed by the river is gone
            keep_pts = cKDTree(np.c_[x, y])
            kept_ox = []
            for o in sorted(ox, key=lambda o: o[3]):
                if o[3] > c["oxbow_keep_years"]:                             # older loops have silted into scars
                    continue
                bm = float(np.median(o[2]))
                mid = np.c_[o[0], o[1]][4:-4]
                if len(mid) < 4:
                    continue
                dd, _ = keep_pts.query(mid)
                if (dd < 1.0 * bm).mean() > 0.3:
                    continue
                if any((cKDTree(np.c_[k_[0], k_[1]]).query(mid)[0] < bm).mean() > 0.3 for k_ in kept_ox):
                    continue
                kept_ox.append(o)
            ox = kept_ox
        oxbows += ox
        belts += sw
    # 4. water level, depth and kind along every final centreline
    for k, s in enumerate(streams):
        ax, ay = s["axis"]
        at = cKDTree(np.c_[ax, ay])
        _, j = at.query(np.c_[s["x"], s["y"]])
        j = np.maximum.accumulate(j)                                         # walking down the channel never walks back up the valley
        z = np.minimum.accumulate(s["z0"][j])
        if s["parent"] >= 0:
            p = streams[s["parent"]]
            z = np.minimum.accumulate(np.maximum(z, p["zbank"][s["join"]]))
        s["zbank"] = z
        s["q"] = s["q0"][j]
        s["kind"] = np.where(s["lake0"][j], "lake", np.where(s["braid0"][j], "braided",
                             np.where(s["free0"][j] > 0.5, "meandering", np.where(s["free0"][j] > 0.05, "transitional", "straight"))))
    # 5. mouths: delta or tidal reach
    deltas = []
    h_base = h.copy()
    ocean = ocean.copy()
    lagoon = np.zeros(h.shape, bool)
    for k, s in enumerate(streams):
        if s.get("delta"):
            dl = build_delta(s, k, h_base, ocean, lagoon, dx, x0, z0, c, rng)
            if dl:
                deltas.append(dl)
                continue
        if s["mouth"]:
            tidal(s, h_base, ocean, dx, x0, z0, c)
    for s in streams:
        s["b"] = width_m(s["q"], c) * s.get("flare", 1.0)                  # width follows flow, node by node
        s.setdefault("outer", np.zeros(len(s["x"])))
        s["D"] = depth_m(width_m(s["q"], c), c)
        s["zw"] = np.minimum.accumulate(np.where(s["zbank"] <= 0.5, np.maximum(s["zbank"] - (1 - c["water_share"]) * s["D"], 0.0),
                                                 s["zbank"] - (1 - c["water_share"]) * s["D"]))
    for dl in deltas:
        for br in dl["branches"]:
            br["D"] = depth_m(br["b"], c)
            br["zw"] = np.minimum.accumulate(np.maximum(br["zbank"] - (1 - c["water_share"]) * br["D"], 0.0))
    # braided reaches: many threads across a wide gravel bed
    for k, s in enumerate(streams):
        lab, n = ndi.label(s["kind"] == "braided")
        for r in range(1, n + 1):
            ix = np.flatnonzero(lab == r)
            if len(ix) >= 8:
                braids.append(braid(s, ix, c, rng))
    # creeks: each river continues upstream as the kernel's flow path, so no line starts from nothing
    creeks = []
    order = np.argsort(rec.ravel(), kind="stable")
    rs = rec.ravel()[order]

    def donors_of(i):
        return order[np.searchsorted(rs, i): np.searchsorted(rs, i, side="right")]
    for s in streams:
        rc = s["cells"][0]
        p = creek_path(int(rc[0] * nx + rc[1]), q, c, dx, ny, nx, donors_of)
        if len(p) < 3:
            continue
        px, py = x0 + (p[:, 1] + 0.5) * dx, z0 + (p[:, 0] + 0.5) * dx
        px, py = ndi.gaussian_filter1d(px, 1.5, mode="nearest"), ndi.gaussian_filter1d(py, 1.5, mode="nearest")
        px[-1], py[-1] = s["x"][0], s["y"][0]
        qq = np.maximum.accumulate(q[p[:, 0], p[:, 1]].astype(np.float64))
        zz = np.maximum(np.minimum.accumulate(zs[p[:, 0], p[:, 1]]), s["zbank"][0])
        b = width_m(qq, c)
        D = depth_m(b, c)
        creeks.append(dict(x=px, y=py, b=b, zbank=zz, D=D, zw=zz - (1 - c["water_share"]) * D, q=qq))
    log(f"rivers: {len(streams)} streams, {sum(len(s['x']) for s in streams)} nodes, {len(oxbows)} oxbows, "
        f"{len(deltas)} deltas, {len(braids)} braided reaches, {int(filled.sum())} lake cells filled in {time.time() - t0:.0f} s")
    prod = dict(streams=streams, oxbows=[dict(x=o[0], y=o[1], b=o[2], age=o[3]) for o in oxbows], belts=belts, deltas=deltas, braids=braids,
                creeks=creeks, dx=dx, x0=x0, z0=z0, cfg=c, h_base=h_base, ocean=ocean, lagoon=lagoon,
                surf=np.where(lagoon, 0.0, np.maximum(surf, h_base)))
    oxbank(prod)
    return prod


def join(x, y, b, f, p):
    """Bring a tributary into its parent's final channel at an acute angle, pointing downstream."""
    pt = cKDTree(np.c_[p["x"], p["y"]])
    dd, jj = pt.query(np.c_[x, y])
    inside = dd < 0.5 * p["b"][jj]
    first = int(np.argmax(inside)) if inside.any() else len(x) - 1
    x, y, b, f = x[: first + 1], y[: first + 1], b[: first + 1], f[: first + 1]
    jp = int(jj[first])
    P = np.array([p["x"][jp], p["y"][jp]])
    i0, i1 = max(jp - 2, 0), min(jp + 2, len(p["x"]) - 1)
    t = np.array([p["x"][i1] - p["x"][i0], p["y"][i1] - p["y"][i0]])
    t /= max(np.hypot(*t), 1e-9)
    Lj = max(4.0 * float(b[-1]), 1.5 * float(p["b"][jp]))
    s = arclen(x, y)
    k = int(np.searchsorted(s, s[-1] - 2 * Lj))
    if 0 < k < len(x) - 2:
        A = np.array([x[k], y[k]])
        C = P - t * Lj                                                       # approach from upstream of the junction
        u = np.linspace(0, 1, max(len(x) - k, 4))[:, None]
        bz = (1 - u) ** 2 * A + 2 * u * (1 - u) * C + u ** 2 * P
        x = np.concatenate([x[:k], bz[:, 0]])
        y = np.concatenate([y[:k], bz[:, 1]])
        b = np.concatenate([b[:k], np.full(len(bz), b[-1])])
        f = np.concatenate([f[:k], np.zeros(len(bz))])
    else:
        x[-1], y[-1] = P
    return x, y, b, f, jp


def oxbank(prod):
    """An oxbow's bank level is that of the nearest point of its river."""
    if not prod["streams"] or not prod["oxbows"]:
        return
    pts = np.concatenate([np.c_[s["x"], s["y"]] for s in prod["streams"]])
    zb = np.concatenate([s["zbank"] for s in prod["streams"]])
    t = cKDTree(pts)
    for o in prod["oxbows"]:
        _, j = t.query(np.c_[o["x"], o["y"]])
        o["zbank"] = np.full(len(o["x"]), float(np.median(zb[j])))


def tidal(s, h, ocean, dx, x0, z0, c):
    """The tidal reach: from where the bank falls to `tidal_limit_m` the channel widens exponentially toward the sea
    between mud flats (the Gironde, the Scheldt), out into the inlet until the water is deep; in a narrow ria the
    inlet's own width caps it and the channel runs out into deepening water."""
    D = float(depth_m(width_m(s["q"][-1], c), c))
    wm = float(width_m(s["q"][-1], c))
    tx, ty, inlet = tidal_path(s["x"][-1], s["y"][-1], h, ocean, dx, x0, z0, c, D, open_w=max(4.0 * wm, 3 * dx))
    n0 = len(s["x"])
    if len(tx):
        s["x"] = np.concatenate([s["x"], tx]); s["y"] = np.concatenate([s["y"], ty])
        for key in ("q", "f"):
            s[key] = np.concatenate([s[key], np.full(len(tx), s[key][-1])])
        s["zbank"] = np.concatenate([np.minimum(s["zbank"], np.inf), np.zeros(len(tx))])
        s["kind"] = np.concatenate([s["kind"], np.full(len(tx), "tidal")])
    n = len(s["x"])
    sarc = arclen(s["x"], s["y"])
    lim = np.flatnonzero(s["zbank"] > c["tidal_limit_m"])
    i0 = min(int(lim.max()) + 1 if len(lim) else 0, n - 1)
    st = np.clip(sarc - sarc[i0], 0, None)
    flare = np.minimum(np.exp(st / (c["estuary_efold_km"] * 1000.0)), c["estuary_flare_max"])
    w = np.maximum(width_m(s["q"], c), 1.0)
    cap = np.full(n, np.inf)
    outer = np.zeros(n)
    idx = np.arange(n)
    if len(tx):
        cap[n0:] = 0.8 * inlet
        outer[n0:] = np.minimum(inlet, 2.6 * w[n0:] * flare[n0:])
    land_t = (idx < n0) & (idx >= i0)
    outer[land_t] = 2.0 * w[land_t] * flare[land_t]
    s["flare"] = np.maximum(np.minimum(flare, cap / w), 1.0)
    s["outer"] = outer
    s["kind"] = np.where((idx >= i0) & (s["kind"] != "lake"), "tidal", s["kind"])
    s["mouth_kind"] = "estuary"


def build_delta(s, k, h, ocean, lagoon, dx, x0, z0, c, rng):
    """A delta: a fan of sand from an apex out into the sea with a smooth wave-trimmed front, cusps at the
    distributary mouths, lagoons between them, and the distributaries across it (the Rhone, the Ebro, the Po).
    Changes h, ocean and lagoon in place; the trunk stops at the apex."""
    x, y, zb = s["x"], s["y"], s["zbank"]
    R = s["delta_R"]
    sarc = arclen(x, y)
    togo = sarc[-1] - sarc
    ia = int(np.argmin(np.abs(togo - 0.9 * R)))
    if togo[ia] < 0.5 * R:
        return None
    A = np.array([x[ia], y[ia]])
    M = np.array([x[-1], y[-1]])
    th0 = np.arctan2(M[1] - A[1], M[0] - A[0])
    half = np.deg2rad(c["delta_half_angle_deg"])
    Ra = np.hypot(*(M - A)) + R
    nb = int(c["delta_branches"])
    angs = [th0 + rng.uniform(-0.15, 0.15)]
    for i in range(1, nb):
        sgn = 1 if i % 2 else -1
        angs.append(th0 + sgn * rng.uniform(0.45, 0.7) * half)
    ny, nx = h.shape
    YY, XX = np.mgrid[0:ny, 0:nx]
    cx, cy = x0 + (XX + 0.5) * dx, z0 + (YY + 0.5) * dx
    r = np.hypot(cx - A[0], cy - A[1])
    th = np.arctan2(cy - A[1], cx - A[0])
    dth = np.angle(np.exp(1j * (th - th0)))
    rf = Ra * (1 - 0.35 * (dth / half) ** 2)
    for a in angs:                                                           # cusps where the branches reach the sea
        rf = rf + 0.08 * Ra * np.exp(-(np.angle(np.exp(1j * (th - a))) / 0.12) ** 2)
    fan = (np.abs(dth) < half) & (r < rf)
    za = max(float(zb[ia]), 1.5)
    plain = 0.8 + (za - 0.8) * np.clip(1 - r / np.maximum(rf, 1), 0, 1) ** 2
    low = fan & (h < plain + 2.0)
    h[low] = plain[low]                                                      # sand fills the bay and smooths the old pitted shore
    pro = (np.abs(dth) < half * 1.1) & (r >= rf) & (r < rf + 1500)
    slope_z = -1.0 - (r - rf) * 0.01
    h[pro] = np.maximum(h[pro], slope_z[pro])                                # the prodelta slope in front
    sa = sorted(angs)                                                        # lagoons between the branches, behind a sand barrier
    for i in range(min(int(c["delta_lagoons"]), len(sa) - 1)):
        am = 0.5 * (sa[i] + sa[i + 1])
        C = A + 0.62 * Ra * np.array([np.cos(am), np.sin(am)])
        u = (cx - C[0]) * np.cos(am) + (cy - C[1]) * np.sin(am)
        v = -(cx - C[0]) * np.sin(am) + (cy - C[1]) * np.cos(am)
        el = (u / (0.13 * Ra)) ** 2 + (v / (0.16 * Ra * abs(sa[i + 1] - sa[i]))) ** 2 + 0.3 * np.sin(3 * np.arctan2(v, u)) * 0.3 < 1
        el &= fan & (r < rf - 350)
        h[el] = -0.7
        lagoon |= el
    ocean &= h < 0.0
    ocean &= ~lagoon
    qm = float(s["q"][ia])
    shares = [c["delta_main_share"]] + [(1 - c["delta_main_share"]) / max(nb - 1, 1)] * (nb - 1)
    branches = []
    for a, sh in zip(angs, shares):
        da = np.angle(np.exp(1j * (a - th0)))
        Lr = Ra * (1 - 0.35 * (da / half) ** 2) + 0.08 * Ra + 250
        b = float(width_m(qm * sh, c))
        t = np.linspace(0, 1, max(int(Lr / (0.5 * b)), 8))
        lam = rng.uniform(10, 16) * b
        wig = 1.5 * b * np.sin(2 * np.pi * t * Lr / lam + rng.uniform(0, 6.3)) * np.sin(np.pi * t)
        d0 = np.array([np.cos(a), np.sin(a)])
        nrm = np.array([-d0[1], d0[0]])
        bend = 0.15 * Lr * np.sin(np.pi * t) * rng.uniform(-1, 1)
        P = A[None, :] + (t * Lr)[:, None] * d0[None, :] + (wig + bend)[:, None] * nrm[None, :]
        zz = np.where(t * Lr < Lr - 250, za * (1 - t) + 0.3 * t, 0.0)
        branches.append(dict(x=P[:, 0], y=P[:, 1], b=np.full(len(t), b), zbank=np.minimum.accumulate(zz), q=np.full(len(t), qm * sh)))
    for key in ("x", "y", "b", "f", "zbank", "q", "kind"):
        s[key] = s[key][: ia + 1]
    s["mouth_kind"] = "delta"
    return dict(stream=k, apex=(float(A[0]), float(A[1])), branches=branches, radius=float(Ra), th0=float(th0))


def braid(s, ix, c, rng):
    """A braided reach: a wide gravel bed tapering in and out of the single channel, with threads that part and
    rejoin round lens-shaped bars (the Tagliamento, the Rakaia)."""
    x, y, b = s["x"][ix], s["y"][ix], s["b"][ix]
    x, y = ndi.gaussian_filter1d(x, 4.0, mode="nearest"), ndi.gaussian_filter1d(y, 4.0, mode="nearest")
    nx_, ny_ = normals(x, y)
    sarc = arclen(x, y)
    bm = float(np.median(b))
    P = c["braid_plain_widths"] * b
    taper = np.clip(np.minimum(sarc, sarc[-1] - sarc) / (2.0 * c["braid_plain_widths"] * bm), 0, 1)
    taper = taper * taper * (3 - 2 * taper)
    plain = b + (P - b) * taper
    threads = []
    nt = int(c["braid_threads"])
    L = sarc[-1]
    for t in range(nt):
        off = np.zeros(len(x))
        for _ in range(2):
            lam = float(np.median(P)) * rng.uniform(2.0, 5.0)
            off += rng.uniform(0.5, 1.0) * np.sin(2 * np.pi * sarc / lam + rng.uniform(0, 2 * np.pi))
        off = np.tanh(off)
        wv = b * rng.uniform(0.15, 0.4) * (0.6 + 0.4 * np.sin(2 * np.pi * sarc / (rng.uniform(4, 8) * bm) + rng.uniform(0, 6)))
        if t == 0:                                                          # the main thread runs the whole reach
            win = np.ones(len(x))
            wv = np.maximum(wv, 0.35 * b)
        else:                                                               # the others split off and rejoin within it
            a0 = rng.uniform(0, 0.6) * L
            a1 = min(a0 + rng.uniform(0.25, 0.7) * L, L)
            win = np.clip(np.minimum(sarc - a0, a1 - sarc) / (3 * bm), 0, 1)
        off = off * np.maximum(0.5 * plain - wv, 0) * taper * win
        tw = wv * taper + b * (1 - taper) / max(nt * 0.5, 1)
        keep = win > 0
        if keep.sum() >= 4:
            threads.append(dict(x=(x + nx_ * off)[keep], y=(y + ny_ * off)[keep], b=tw[keep], zbank=s["zbank"][ix][keep]))
    return dict(ix=ix, threads=threads, plain_w=plain, x=x, y=y, zbank=s["zbank"][ix])


# ---------------------------------------------------------------------------------------------- vectors <-> geometry
def vectors(prod):
    """Flat arrays for the planet file: every polyline's nodes with a line id and a kind per node, width, outer width
    (tidal funnel or braid plain), bankfull depth, bank level, water level and flow (m3/s)."""
    c = prod["cfg"]
    out = dict(line=[], x=[], y=[], width=[], outer=[], depth=[], bank=[], level=[], kind=[], q=[])
    lid = 0
    parents = []

    def add(x, y, b, D, zb, zw, kind, q, outer=0.0, parent=-1):
        nonlocal lid
        n = len(x)
        bc = lambda a: np.broadcast_to(np.asarray(a, np.float64), (n,))
        out["line"].append(np.full(n, lid)); out["x"].append(np.asarray(x)); out["y"].append(np.asarray(y))
        out["width"].append(bc(b)); out["outer"].append(bc(outer)); out["depth"].append(bc(D))
        out["bank"].append(bc(zb)); out["level"].append(bc(zw))
        out["kind"].append(np.broadcast_to(np.asarray(kind), (n,))); out["q"].append(bc(q))
        parents.append(parent)
        lid += 1
    sid = {}
    for k, s in enumerate(prod["streams"]):
        sid[k] = lid
        kinds = np.array([KINDS.index(str(k_)) for k_ in s["kind"]])
        add(s["x"], s["y"], s["b"], s["D"] * (kinds != 4), s["zbank"], s["zw"], kinds, s["q"] / YEAR, s["outer"],
            sid.get(s["parent"], -1))
    for d in prod["deltas"]:
        for br in d["branches"]:
            add(br["x"], br["y"], br["b"], br["D"], br["zbank"], br["zw"], 5, br["q"] / YEAR, 0.0, sid[d["stream"]])
    for o in prod["oxbows"]:
        D = depth_m(o["b"], c) * (1 - c["oxbow_fill"]) * (1 - 0.6 * o.get("age", 0) / max(c["years"], 1))
        add(o["x"], o["y"], o["b"] * 0.8, D, o["zbank"], o["zbank"] - 0.3 * D, 6, 0.0)
    for br in prod["braids"]:
        add(br["x"], br["y"], br["plain_w"], 0.0, br["zbank"], br["zbank"], 9, 0.0, br["plain_w"])
        for t in br["threads"]:
            D = depth_m(t["b"], c) * 0.6
            add(t["x"], t["y"], t["b"], D, t["zbank"], t["zbank"] - 0.5 * D, 7, 0.0)
    for cr in prod["creeks"]:
        add(cr["x"], cr["y"], cr["b"], cr["D"], cr["zbank"], cr["zw"], 11, cr["q"] / YEAR)
    for x, y, b in prod["belts"]:                                             # the paths swept: the meander belt
        add(x[::2], y[::2], b[::2], 0.0, 0.0, 0.0, 8, 0.0)
    if not out["x"]:
        add(np.zeros(0), np.zeros(0), 0.0, 0.0, 0.0, 0.0, 0, 0.0)
    v = {"riv_" + k: np.concatenate(a).astype(np.int32 if k in ("line", "kind") else np.float32) for k, a in out.items()}
    v["riv_kinds"] = np.array(KINDS)
    v["riv_parent"] = np.array(parents, np.int32)
    return v


def lines_of(v, kinds=None):
    """The vector lines as a list of dicts of arrays (x, y, width, outer, depth, bank, level, kind, q)."""
    line = np.asarray(v["riv_line"])
    if len(line) == 0:
        return []
    cuts = np.flatnonzero(np.diff(line)) + 1
    keys = ("x", "y", "width", "outer", "depth", "bank", "level", "kind", "q")
    parts = {k: np.split(np.asarray(v["riv_" + k], np.float64), cuts) for k in keys}
    out = []
    for i in range(len(cuts) + 1):
        L = {k: parts[k][i] for k in keys}
        L["kind"] = L["kind"].astype(int)
        L["id"] = i
        if kinds is None or int(L["kind"][0]) in kinds or (set(np.unique(L["kind"])) & set(kinds)):
            out.append(L)
    return out


def geometry(v):
    """Split the riv_* vectors back into lines for painting."""
    lines, belts, plains = [], [], []
    for L in lines_of(v):
        kk = int(L["kind"][0])
        x, y = L["x"], L["y"]
        if kk == 8:
            belts.append((x, y, L["width"]))
        elif kk == 9:
            plains.append(dict(x=x, y=y, w=L["outer"], zb=L["bank"]))
        elif len(x) >= 2:
            lines.append(dict(x=x, y=y, b=L["width"], outer=L["outer"], zb=L["bank"], zw=L["level"], D=L["depth"], C=curvature(x, y),
                              cls=OXBOW if kk == 6 else CHANNEL, main=kk not in (6, 7, 11)))
    return dict(lines=lines, belts=belts, plains=plains)


# ---------------------------------------------------------------------------------------------- painting
def paint(geo, h, dx, X0, Z0, box=None, px=None, ocean=None, lagoon=None, cfg=None):
    """Ground, water level, bed depth and feature class on a raster of `px` metres covering `box` (world m: x0, x1,
    z0, z1; default: the whole 64 m raster) from the vector geometry. `h` is the ground before the channels."""
    c = config({"rivers": cfg} if cfg else None)
    ny0, nx0 = h.shape
    if box is None:
        box = (X0, X0 + nx0 * dx, Z0, Z0 + ny0 * dx)
    px = px or dx
    bx0, bx1, bz0, bz1 = box
    nx, ny = int(round((bx1 - bx0) / px)), int(round((bz1 - bz0) / px))
    xs = bx0 + (np.arange(nx) + 0.5) * px
    ys = bz0 + (np.arange(ny) + 0.5) * px
    co = np.meshgrid((ys - Z0) / dx - 0.5, (xs - X0) / dx - 0.5, indexing="ij")
    g = ndi.map_coordinates(h.astype(np.float64), co, order=3, mode="nearest")
    base = g.copy()
    sea = (ndi.map_coordinates(ocean.astype(np.float32), co, order=1, mode="nearest") > 0.5) if ocean is not None else g <= 0
    lag = (ndi.map_coordinates(lagoon.astype(np.float32), co, order=1, mode="nearest") > 0.5) if lagoon is not None else np.zeros(g.shape, bool)
    water = np.full(g.shape, np.nan)
    water[lag] = 0.0
    bed = np.zeros(g.shape)
    cls = np.zeros(g.shape, np.uint8)
    cls[lag] = LAGOON
    bed[lag] = np.maximum(-g[lag], 0)

    def raster(lines, scale):
        im = Image.new("L", (nx, ny), 0)
        dr = ImageDraw.Draw(im)
        for x, y, w in lines:
            w = np.broadcast_to(w, x.shape)
            u, v = (x - bx0) / px, (y - bz0) / px
            if len(u) == 0 or u.max() < -50 or v.max() < -50 or u.min() > nx + 50 or v.min() > ny + 50:
                continue
            for a in range(0, len(x) - 1, 4):                                # in pieces, each at its own width
                e = min(a + 5, len(x))
                pts = list(zip(u[a:e].tolist(), v[a:e].tolist()))
                if len(pts) > 1:
                    wd = max(int(round(float(w[a:e].max()) * scale / px)), 1)
                    dr.line(pts, fill=255, width=wd, joint="curve")
                    if wd > 3:
                        rr_ = wd / 2
                        dr.ellipse([pts[0][0] - rr_, pts[0][1] - rr_, pts[0][0] + rr_, pts[0][1] + rr_], fill=255)
        return np.asarray(im) > 0

    lines = geo["lines"]
    belt = raster(geo["belts"], 1.6) | raster([(L["x"], L["y"], L["b"]) for L in lines if L["cls"] == OXBOW], 1.6)
    bplain = raster([(p["x"], p["y"], p["w"]) for p in geo["plains"]], 1.0)
    reachw = raster([(L["x"], L["y"], np.maximum(L["b"] * (2 + 2 * c["levee_widths"]), L["outer"])) for L in lines], 1.0)
    cand = belt | bplain | reachw
    if not cand.any() or not lines:
        return dict(h=g, water=water, bed=bed, cls=cls, base=base)
    P = np.concatenate([np.c_[L["x"], L["y"]] for L in lines])
    A = {k: np.concatenate([np.broadcast_to(L[k], L["x"].shape) for L in lines]) for k in ("b", "outer", "zb", "zw", "D", "C")}
    nrm = np.concatenate([np.c_[normals(L["x"], L["y"])] for L in lines])
    lid = np.concatenate([np.full(len(L["x"]), L["cls"]) for L in lines])
    main = np.concatenate([np.full(len(L["x"]), L["main"]) for L in lines])
    rr, cc = np.nonzero(cand)
    q = np.c_[xs[cc], ys[rr]]
    _, jm = cKDTree(P[main] if main.any() else P).query(q)
    zfp = (A["zb"][main] if main.any() else A["zb"])[jm]
    d, j0 = cKDTree(P).query(q)
    off = ((q[:, 0] - P[j0, 0]) * nrm[j0, 0] + (q[:, 1] - P[j0, 1]) * nrm[j0, 1])
    off = np.sign(off) * np.minimum(np.abs(off), d)
    b, outer, D, zb, zw, C = (A[k][j0] for k in ("b", "outer", "D", "zb", "zw", "C"))
    xi = np.clip(2 * off / np.maximum(b, 1e-6), -50, 50)
    ins = np.abs(xi) < 1
    gg = g[rr, cc]
    seav = sea[rr, cc]
    lagv = lag[rr, cc]
    # floodplain: the swept belt and the braid plains flattened at bank height
    inbelt = (belt[rr, cc] | bplain[rr, cc]) & ~seav & ~lagv
    edge = ndi.distance_transform_edt(cand)[rr, cc] * px
    blend = np.clip(edge / (2.0 * dx), 0, 1)
    gg = np.where(inbelt, gg * (1 - blend) + zfp * blend, gg)
    clsv = np.where(inbelt, FLOODPLAIN, cls[rr, cc]).astype(np.uint8)
    clsv[bplain[rr, cc] & ~seav] = BRAIDPLAIN
    # mud flats either side of a tidal channel, up to the funnel's edge
    tid = (outer > b) & (~ins) & (np.abs(off) < 0.5 * outer) & (lid[j0] == CHANNEL)
    tt = np.clip((np.abs(off) - 0.5 * b) / np.maximum(0.5 * outer - 0.5 * b, 1), 0, 1)
    mud = -0.9 + 1.1 * tt
    mfl = tid & (gg < mud) & (gg > -4.0)
    gg = np.where(mfl, mud, gg)
    lower = tid & ~seav & (gg > mud) & (gg < 3.0)                            # on land the funnel is cut down to the flats
    gg = np.where(lower, mud, gg)
    clsv[(mfl | lower) & (gg > -1.0)] = MUDFLAT
    # levees: a low ridge beside the main channels on the floodplain
    lv = (~ins) & (np.abs(xi) < 1 + 2 * c["levee_widths"]) & (lid[j0] == CHANNEL) & (D > 0) & ~seav & ~tid & ~lagv & (zb > 0.5)
    rise = c["levee_m"] * np.clip(1 - (np.abs(xi) - 1) / (2 * c["levee_widths"]), 0, 1) * np.clip(b / 100.0, 0.15, 1.0)
    gg = np.where(lv, np.maximum(gg, zb + rise), gg)
    clsv[lv & (rise > 0.15)] = LEVEE
    # the channel: deeper on the outside of a bend, a point bar on the inside
    asym = np.clip(-C * b * 1.5, -0.8, 0.8)                                  # curvature > 0 turns left: the outside is to the right
    shape = (1 - xi ** 2) * (1 + asym * xi)
    bedz = zb - D * np.clip(shape, 0, None) * 1.25
    chan = ins & (D > 0)
    gg = np.where(chan, np.minimum(gg, bedz), gg)
    wet = chan & (bedz < zw - 0.05)
    clsv[chan] = np.where(lid[j0][chan] == OXBOW, OXBOW, np.where(wet[chan], CHANNEL, BAR))
    g[rr, cc] = gg
    wv = water[rr, cc]
    wv[wet] = zw[wet]
    water[rr, cc] = wv
    bv = bed[rr, cc]
    bv[wet] = (zw - gg)[wet]
    bed[rr, cc] = bv
    cls[rr, cc] = clsv
    return dict(h=g, water=water, bed=bed, cls=cls, base=base)


def footprint(geo, h, surf, ocean, lagoon, dx, X0, Z0, cfg=None, sub=4, tile=256):
    """The step's footprint on the 64 m raster, painted at dx/sub and averaged up, tile by tile."""
    ny, nx = h.shape
    hn = h.astype(np.float64).copy()
    sn = surf.astype(np.float64).copy()
    wfrac = np.zeros(h.shape, np.float32)
    bed = np.zeros(h.shape, np.float32)
    cls = np.zeros(h.shape, np.uint8)
    pts = [np.c_[L["x"], L["y"]] for L in geo["lines"]] + [np.c_[x, y] for x, y, _ in geo["belts"]]
    if not pts:
        return dict(h=hn, surf=sn, water=wfrac, bed=bed, cls=cls)
    P = np.concatenate(pts)
    pr, pc = ((P[:, 1] - Z0) / dx).astype(int), ((P[:, 0] - X0) / dx).astype(int)
    pri_of = np.array([0, 9, 7, 8, 3, 4, 5, 6, 2, 1])                       # which class names a 64 m cell: the most telling one present
    for r0 in range(0, ny, tile):
        for c0 in range(0, nx, tile):
            r1, c1 = min(r0 + tile, ny), min(c0 + tile, nx)
            if not ((pr >= r0 - 20) & (pr < r1 + 20) & (pc >= c0 - 20) & (pc < c1 + 20)).any() and not lagoon[r0:r1, c0:c1].any():
                continue
            box = (X0 + c0 * dx, X0 + c1 * dx, Z0 + r0 * dx, Z0 + r1 * dx)
            o = paint(geo, h, dx, X0, Z0, box, dx / sub, ocean, lagoon, cfg)
            blk = lambda a: a.reshape(r1 - r0, sub, c1 - c0, sub).mean((1, 3))
            dh = blk(o["h"] - o["base"])
            hn[r0:r1, c0:c1] += dh
            wet = np.isfinite(o["water"])
            wf = blk(wet.astype(np.float64))
            wl = np.max(np.where(wet, o["water"], -np.inf).reshape(r1 - r0, sub, c1 - c0, sub), axis=(1, 3))
            wfrac[r0:r1, c0:c1] = wf
            bed[r0:r1, c0:c1] = blk(o["bed"])
            cl = o["cls"].reshape(r1 - r0, sub, c1 - c0, sub).transpose(0, 2, 1, 3).reshape(r1 - r0, c1 - c0, sub * sub)
            pri = pri_of[cl]
            best = np.take_along_axis(cl, pri.argmax(-1)[..., None], -1)[..., 0]
            cls[r0:r1, c0:c1] = np.where(pri.max(-1) > 0, best, cls[r0:r1, c0:c1])
            touched = np.abs(dh) > 1e-3
            ss = sn[r0:r1, c0:c1]
            hh = hn[r0:r1, c0:c1]
            ss[:] = np.where(wf >= 0.5, np.maximum(wl, hh), np.where(touched, hh, ss))
    return dict(h=hn, surf=sn, water=wfrac, bed=bed, cls=cls)


def apply(d: dict, cfg: dict | None, kept=None, log=print):
    """Run the step on a planet-pass result held as a dict of arrays; returns the updated dict: h, sed, surf and ocean
    changed; riv_* vectors and rasters added. riv_dh is the change the channels made and riv_base_dh the lake filling
    and delta building, so the ground the vectors paint on is h - riv_dh and the ground before the step is
    h - riv_dh - riv_base_dh."""
    c = config(cfg)
    if not c.get("enabled", True):
        return d
    t0 = time.time()
    dx, X0, Z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    prod = planform(d["h"], d["q"], d["ocean"], d["surf"], d["sed"], dx, X0, Z0, cfg, kept, log=log, recv=d.get("recv"))
    v = vectors(prod)
    geo = geometry(v)
    fp = footprint(geo, prod["h_base"], prod["surf"], prod["ocean"], prod["lagoon"], dx, X0, Z0, c)
    out = dict(d)
    h0 = np.asarray(d["h"], np.float64)
    out["h"] = fp["h"].astype(np.float32)
    out["sed"] = np.clip(d["sed"] + (fp["h"] - h0), 0, None).astype(np.float32)   # banks, levees and the delta are sand; channels cut it
    out["ocean"] = prod["ocean"] & (fp["h"] < 0.0)
    out["surf"] = np.where(out["ocean"], 0.0, fp["surf"]).astype(np.float32)
    out["riv_water"] = fp["water"]
    out["riv_bed"] = fp["bed"]
    out["riv_class"] = fp["cls"]
    out["riv_class_names"] = np.array(CLASS_NAMES)
    out["riv_dh"] = (fp["h"] - prod["h_base"]).astype(np.float32)
    out["riv_base_dh"] = (prod["h_base"] - h0).astype(np.float32)
    out["riv_lagoon"] = prod["lagoon"]
    out["riv_ocean0"] = np.asarray(d["ocean"])
    out.update(v)
    log(f"rivers: planform and footprint in {time.time() - t0:.0f} s")
    return out


if __name__ == "__main__":
    from sim.tectonics import load_config
    path = Path(sys.argv[1])
    cfg = load_config()
    d = dict(np.load(path))
    kept = d.get("kept")
    if kept is None and len(sys.argv) > 2:
        kp = path.with_name(f"kept_{sys.argv[2]}.npy")
        if kp.exists():
            kept = np.load(kp)
        else:
            from sim.grid import Grid
            from sim.planet import kept_share
            from sim.tectonics import World
            kept = kept_share(World(64, Grid.load(), cfg, cfg["run"]["boxes"][sys.argv[2]]))
            np.save(kp, kept)
    if "riv_dh" in d:                                                        # a result that already has the step: undo it first
        d["h"] = d["h"] - d["riv_dh"] - d["riv_base_dh"]
        d["ocean"] = d["riv_ocean0"]
    d = {k: v for k, v in d.items() if not k.startswith("riv_")}
    out = apply(d, cfg, kept)
    dst = path.with_name(path.stem + "_rivers.npz")
    np.savez_compressed(dst, **out)
    print(dst)
