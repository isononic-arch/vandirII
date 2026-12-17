"""River planform: meanders, oxbows, floodplains, braids and delta channels for the big rivers (PROPOSAL).

The erosion kernel routes water cell to cell on a 64 m grid, so a 200 m river is a staircase of cells with no bends
of its own. This step, run after the ice ages and the shore sorting, gives every river wider than `rivers.min_width_m`
a channel that a person standing beside it would believe:

1. Each river is traced as a polyline and smoothed, so no 64 m step survives.
2. Where a real river would meander (gentle slope, room on the valley floor) the centreline migrates for a few
   thousand model years under the classic bend-flow rule (Ikeda, Parker and Sawai 1981; Howard and Knutson 1984):
   a bend moves outward at a rate set by its own curvature and by the curvature just upstream, which makes bends
   grow, travel downstream and tighten until their necks meet. Each neck cut-off leaves an oxbow lake, like the
   Allier below Moulins or the Tisza. Where the valley floor is narrow the bends are held by the walls; where the
   river is steep (the Leopold and Wolman 1957 slope-discharge line) it stays straight, and if its bed is loose
   gravel it braids, like the Tagliamento.
3. At the sea, a mouth on a coast that keeps its sand (`kept_share` high) splits into distributaries across the
   delta plain (the Rhone and the Camargue); a mouth the sea has drowned flares into its funnel (the Gironde).
4. The result is a vector product (centrelines with width, depth and water level at every node; oxbows; delta
   branches; braid threads) that the finer levels rebuild the channel from, and its footprint on the 64 m raster:
   ground lowered to the bed in the channel, floodplain flattened at bank height across the meander belt, low
   natural levees, the water surface, and a feature class.

Run alone on a saved planet-pass result:

    python3 -m sim.rivers out/planet/L0_64_east.npz [east]   ->  ..._rivers.npz (vectors) beside it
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
NONE, CHANNEL, BAR, OXBOW, FLOODPLAIN, LEVEE, BRAIDPLAIN = 0, 1, 2, 3, 4, 5, 6
CLASS_NAMES = ["none", "channel", "bar", "oxbow", "floodplain", "levee", "braid plain"]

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
    seed_wobble=0.15,          # starting wobble of the smoothed trace, in channel widths
    cutoff_widths=1.2,         # a neck is cut when the banks of two loops come this close (centreline gap in widths)
    belt_max_widths=9.0,       # the belt reaches at most this far either side of the valley axis (in widths)
    room_above_bank_m=4.0,     # valley floor counts as room for the belt if no higher than this above the bank
    braid_factor=1.0,          # scales the Leopold and Wolman braid line, slope = 0.012 Q^-0.44 (Q in m3/s)
    meander_free_below=0.6,    # free meanders where slope is below this share of the braid line ...
    meander_none_above=1.6,    # ... none above this share
    braid_min_sed_m=0.5,       # a steep reach braids only on loose sediment at least this thick; else it is confined
    levee_m=0.8, levee_widths=1.0,
    oxbow_fill=0.5,
    oxbow_keep_years=1200,     # loops cut off longer ago than this are silted up and left as floodplain            # share of an oxbow's depth already silted up
    delta_kept=2.0,            # a mouth whose coast keeps at least this share of sand builds a delta
    delta_apex_m=4.0,          # the delta apex is where the river's bank first stands this high
    delta_max_km=9.0,
    delta_branches=3,
    delta_main_share=0.7,      # flow share of the main distributary (the Grand Rhone carries about 85 to 90%)
    estuary_flare_km=4.0,      # a drowned mouth flares over this length ...
    estuary_flare_max=3.0,     # ... to at most this many times its width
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
    """Each cell's downstream neighbour: the lowest (by water surface) neighbour carrying more water. -1 if none."""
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
    if ocean is not None:                                                    # at the coast: into the lowest sea neighbour
        lows = np.full(h.shape, np.inf)
        for dy, dx in OFF:
            zn = np.roll(z, (-dy, -dx), (0, 1))
            on = np.roll(ocean, (-dy, -dx), (0, 1))
            ok = (best < 0) & on & ~ocean & (zn < lows)
            best = np.where(ok, np.roll(idx, (-dy, -dx), (0, 1)), best)
            lows = np.where(ok, zn, lows)
        best = np.where((best < 0) & ~ocean & ~np.isinf(lows), best, best)
    best[[0, -1], :] = -1
    best[:, [0, -1]] = -1
    return best


def trace(h, q, surf, ocean, dx, c):
    """The rivers wider than the threshold as streams: lists of cells from source to mouth or junction.

    The trunk is followed up from its mouth by always taking the largest inflow; every other inflow starts a
    tributary that ends where it joins. Returns a list of dicts: cells (row, col), parent index, mouth flag.
    """
    w = width_m(q, c)
    land = ~ocean
    river = land & (w >= c["min_width_m"])
    rec = receivers(h, q, surf, ocean)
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
    return streams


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
    dx_, dy_ = np.gradient(x), np.gradient(y)
    ddx, ddy = np.gradient(dx_), np.gradient(dy_)
    return (dx_ * ddy - dy_ * ddx) / np.maximum((dx_ ** 2 + dy_ ** 2) ** 1.5, 1e-9)


def normals(x, y):
    tx, ty = np.gradient(x), np.gradient(y)
    n = np.maximum(np.hypot(tx, ty), 1e-9)
    return -ty / n, tx / n


def length(x, y):
    return float(np.hypot(np.diff(x), np.diff(y)).sum())


# ---------------------------------------------------------------------------------------------- migration
def migrate(x, y, b, f, room, c, rng, years=None):
    """Curvature-driven migration of one centreline with neck cut-offs (Howard and Knutson 1984).

    x, y: node positions (m); b: width (m); f: freedom 0..1 per node (0 = held straight); room(x, y) -> bool, where
    the valley floor allows the channel. Returns x, y, b, f, the oxbows cut off and the paths swept (the belt).
    """
    years = c["years"] if years is None else years
    nsteps = int(years / c["dt_years"])
    b = np.maximum(b, 1.0)
    x, y, b, f = resample(x, y, 0.5 * b, b, f)
    nx_, ny_ = normals(x, y)                                                 # a small seed wobble, a few widths long
    wob = ndi.gaussian_filter1d(rng.standard_normal(len(x)), 3.0)
    wob *= c["seed_wobble"] / max(np.std(wob), 1e-9) * f
    wob[:4] = wob[-4:] = 0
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
        rate[:3] = rate[-3:] = 0
        nx_, ny_ = normals(x, y)
        mv = -rate * c["dt_years"]                                           # positive R1 moves the bank outward (away from the centre of curvature)
        xn, yn = x + nx_ * mv, y + ny_ * mv
        ok = np.where(np.isfinite(xn) & np.isfinite(yn), room(xn, yn), 0.0)
        x, y = x + (xn - x) * ok, y + (yn - y) * ok
        if it % 5 == 0:
            x, y, b, f = resample(x, y, 0.5 * b, b, f)
            x[1:-1] = 0.25 * x[:-2] + 0.5 * x[1:-1] + 0.25 * x[2:]           # numerical damping at the node scale only
            y[1:-1] = 0.25 * y[:-2] + 0.5 * y[1:-1] + 0.25 * y[2:]
        if it % 10 == 0:
            x, y, b, f, cut = cutoff(x, y, b, f, c)
            oxbows += [(ox, oy, ob, years - it * c["dt_years"]) for ox, oy, ob in cut]
        if it % 100 == 0:
            swept.append((x.copy(), y.copy(), b.copy()))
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
    keep = (j - i > 40) & (d < c["cutoff_widths"] * 0.5 * (b[i] + b[j]))
    if not keep.any():
        return x, y, b, f, cut
    i, j = i[keep], j[keep]
    o = np.argsort(i)
    drop = np.zeros(len(x), bool)
    last = -1
    for k in o:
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
        c = np.clip(((x - self.x0) / self.dx).astype(int), 0, self.a.shape[1] - 1)
        r = np.clip(((y - self.z0) / self.dx).astype(int), 0, self.a.shape[0] - 1)
        return r, c

    def __call__(self, x, y):
        return self.a[self.ij(x, y)]

    def lin(self, x, y):
        return ndi.map_coordinates(self.a.astype(np.float64), [(y - self.z0) / self.dx - 0.5, (x - self.x0) / self.dx - 0.5], order=1, mode="nearest")


def braid_slope(qs, c):
    """Leopold and Wolman's (1957) line: rivers steeper than 0.012 Q^-0.44 (Q bankfull m3/s) braid."""
    return c["braid_factor"] * 0.012 * np.maximum(qs, 1e-3) ** -0.44


def planform(h, q, ocean, surf, sed, dx, x0, z0, cfg=None, kept=None, seed=0, log=print):
    """The whole step on one raster. Returns the vector product (dict) and the footprint rasters (dict)."""
    c = config(cfg)
    rng = np.random.default_rng(seed)
    t0 = time.time()
    h = h.astype(np.float64)
    streams = trace(h, q, surf, ocean, dx, c)
    lake = (~ocean) & (surf - h > 1.0)
    H = Raster(h, dx, x0, z0)
    S = Raster(sed, dx, x0, z0)
    L = Raster(lake, dx, x0, z0)
    O = Raster(ocean, dx, x0, z0)
    Q = Raster(q, dx, x0, z0)
    K = Raster(np.ones(h.shape) if kept is None else kept, dx, x0, z0)
    zs = np.maximum(surf, h)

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
        sg = c["smooth_cells"]
        if n > 4:
            ax = ndi.gaussian_filter1d(px, sg, mode="nearest")
            ay = ndi.gaussian_filter1d(py, sg, mode="nearest")
            ax[0], ay[0], ax[-1], ay[-1] = px[0], py[0], px[-1], py[-1]
        else:
            ax, ay = px, py
        s["axis"] = (ax, ay)
        s["q0"], s["z0"] = qq, zz
        sarc = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(ax), np.diff(ay)))])
        s["s0"] = sarc
        # valley slope over about a kilometre, against the braid line
        win = max(int(2000 / dx), 3)
        zsm = ndi.uniform_filter1d(zz, win, mode="nearest")
        sl = np.maximum(-np.gradient(zsm, sarc + np.arange(n) * 1e-3), 0) if n > 1 else np.zeros(n)
        sl = ndi.uniform_filter1d(sl, win, mode="nearest")
        ratio = sl / braid_slope(qq / YEAR, c)
        free = np.clip((c["meander_none_above"] - ratio) / (c["meander_none_above"] - c["meander_free_below"]), 0, 1)
        inlake = L(ax, ay).astype(bool) | O(ax, ay).astype(bool)
        free[inlake] = 0
        s["ratio"], s["free0"], s["lake0"] = ratio, free, inlake
        tosea = (sarc[-1] - sarc) if s["mouth"] else np.full(n, np.inf)
        br = (ratio > c["meander_none_above"]) & (ndi.uniform_filter1d(S(ax, ay), win, mode="nearest") > c["braid_min_sed_m"]) & ~inlake & (tosea > 2000)
        lab, nl = ndi.label(br)
        for r_ in range(1, nl + 1):                                          # a braided reach is at least 2 km long
            m_ = lab == r_
            if np.ptp(sarc[m_]) < 2000:
                br[m_] = False
        s["braid0"] = br

    # 2. room on the valley floor: ground no higher than the bank plus a margin, near this river
    allx = np.concatenate([s["axis"][0] for s in streams]) if streams else np.zeros(1)
    ally = np.concatenate([s["axis"][1] for s in streams]) if streams else np.zeros(1)
    allz = np.concatenate([s["z0"] for s in streams]) if streams else np.zeros(1)
    allb = np.concatenate([width_m(s["q0"], c) for s in streams]) if streams else np.zeros(1)
    tree = cKDTree(np.c_[allx, ally])
    ny, nx = h.shape
    YY, XX = np.mgrid[0:ny, 0:nx]
    cx, cy = x0 + (XX + 0.5) * dx, z0 + (YY + 0.5) * dx
    near = np.zeros(h.shape, bool)
    reach = c["belt_max_widths"] * max(float(allb.max()), 1.0) + dx
    d, ii = tree.query(np.c_[cx.ravel(), cy.ravel()], distance_upper_bound=reach)
    d, ii = d.reshape(h.shape), ii.reshape(h.shape)
    hit = np.isfinite(d)
    zb_near = np.where(hit, allz[np.minimum(ii, len(allz) - 1)], np.inf)
    b_near = np.where(hit, allb[np.minimum(ii, len(allb) - 1)], 0)
    near = hit & (d <= c["belt_max_widths"] * b_near + 0.5 * dx)
    room_a = near & (h - zb_near <= c["room_above_bank_m"] + depth_m(b_near, c) * 0.0) & ~ocean & ~lake
    room_a = ndi.binary_opening(room_a, iterations=1) | (hit & (d < 0.75 * dx))
    ROOM = Raster(ndi.gaussian_filter(room_a.astype(np.float32), 1.0), dx, x0, z0)

    def room(xx, yy):                                                       # 0 outside the valley floor, easing to 1 inside
        return np.clip((ROOM(xx, yy) - 0.25) / 0.5, 0, 1)

    # 3. migrate, longest-lived first; tributaries re-attach to their parent's final line
    oxbows, belts, braids = [], [], []
    for k, s in enumerate(streams):
        ax, ay = s["axis"]
        b = width_m(s["q0"], c)
        f = s["free0"].astype(np.float64)
        if len(ax) < 6:
            x, y, bb, ff, ox, sw = *resample(ax, ay, np.maximum(0.5 * b, 4.0), b, f), [], []
            sw = [(x, y, bb)]
        else:
            f = ndi.gaussian_filter1d(f, 3.0)
            x, y, bb, ff, ox, sw = migrate(ax, ay, b, f, room, c, rng)
        if s["parent"] >= 0:                                                 # meet the parent's final channel
            p = streams[s["parent"]]
            pt = cKDTree(np.c_[p["x"], p["y"]])
            dd, jj = pt.query(np.c_[x, y])
            inside = dd < 0.5 * p["b"][jj]
            first = int(np.argmax(inside)) if inside.any() else len(x) - 1
            x, y, bb, ff = x[: first + 1], y[: first + 1], bb[: first + 1], ff[: first + 1]
            x[-1], y[-1] = p["x"][jj[first]], p["y"][jj[first]]
            s["join"] = int(jj[first])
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
                if any((cKDTree(np.c_[k[0], k[1]]).query(mid)[0] < bm).mean() > 0.3 for k in kept_ox):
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
        z = np.minimum.accumulate(s["z0"][j])                                # bank level, descending along the channel
        if s["parent"] >= 0:
            p = streams[s["parent"]]
            z = np.minimum.accumulate(np.maximum(z, p["zbank"][s["join"]]))
        s["zbank"] = z
        s["q"] = s["q0"][j]
        s["kind"] = np.where(s["lake0"][j], "lake", np.where(s["braid0"][j], "braided",
                             np.where(s["free0"][j] > 0.5, "meandering", np.where(s["free0"][j] > 0.05, "transitional", "straight"))))
        s["ratio_n"] = s["ratio"][j]
    # 5. mouths: delta or estuary
    deltas = []
    for k, s in enumerate(streams):
        if not s["mouth"]:
            continue
        mx, my = s["x"][-1], s["y"][-1]
        if float(K(np.array([mx]), np.array([my]))[0]) >= c["delta_kept"]:
            dl = delta(s, k, h, sed, ocean, dx, x0, z0, c, rng)
            if dl:
                deltas.append(dl)
                continue
        flare(s, ocean, dx, x0, z0, c)
    for s in streams:
        b = width_m(s["q"], c)                                               # width follows flow, node by node
        if "flare" in s:
            b = b * s["flare"]
        s["b"] = b
        s["D"] = depth_m(width_m(s["q"], c), c)
        s["zw"] = np.maximum(s["zbank"] - (1 - c["water_share"]) * s["D"], np.where(s["zbank"] <= 0.5, 0.0, -1e9))
        s["zw"] = np.minimum.accumulate(s["zw"])
    for dl in deltas:
        for br in dl["branches"]:
            br["D"] = depth_m(br["b"], c)
            br["zw"] = np.minimum.accumulate(np.maximum(br["zbank"] - (1 - c["water_share"]) * br["D"], 0.0))
    # braided reaches: several threads across a wide gravel plain
    for k, s in enumerate(streams):
        m = s["kind"] == "braided"
        if m.sum() < 8:
            continue
        lab, n = ndi.label(m)
        for r in range(1, n + 1):
            ix = np.flatnonzero(lab == r)
            if len(ix) < 8:
                continue
            braids.append(braid(s, ix, c, rng))
    log(f"rivers: {len(streams)} streams, {sum(len(s['x']) for s in streams)} nodes, {len(oxbows)} oxbows, "
        f"{len(deltas)} deltas, {len(braids)} braided reaches in {time.time() - t0:.0f} s")
    prod = dict(streams=streams, oxbows=[dict(x=o[0], y=o[1], b=o[2], age=o[3]) for o in oxbows], belts=belts, deltas=deltas, braids=braids,
                dx=dx, x0=x0, z0=z0, cfg=c, _ocean=ocean)
    for o in prod["oxbows"]:                                                # an oxbow keeps the bank level of where it was cut
        z = H.lin(o["x"], o["y"])
        o["zbank"] = np.full(len(o["x"]), float(np.median(z)))
        for s in streams:
            pass
    oxbank(prod)
    return prod


def oxbank(prod):
    """An oxbow's bank level is that of the nearest point of its river."""
    pts = np.concatenate([np.c_[s["x"], s["y"]] for s in prod["streams"]]) if prod["streams"] else np.zeros((1, 2))
    zb = np.concatenate([s["zbank"] for s in prod["streams"]]) if prod["streams"] else np.zeros(1)
    t = cKDTree(pts)
    for o in prod["oxbows"]:
        _, j = t.query(np.c_[o["x"], o["y"]])
        o["zbank"] = np.full(len(o["x"]), float(np.median(zb[j])))


def flare(s, ocean, dx, x0, z0, c):
    """A drowned mouth: the channel widens towards the sea, as the Gironde and the Thames do."""
    x, y = s["x"], s["y"]
    sarc = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), np.diff(y)))])
    togo = sarc[-1] - sarc
    Lf = c["estuary_flare_km"] * 1000.0
    s["flare"] = 1.0 + (c["estuary_flare_max"] - 1.0) * np.exp(-togo / (Lf / 3.0)) * (togo < Lf)
    s["mouth_kind"] = "estuary"


def delta(s, k, h, sed, ocean, dx, x0, z0, c, rng):
    """Distributaries from an apex across the delta plain to the shore, as the Rhone splits at Arles."""
    from skimage.graph import route_through_array
    x, y, zb = s["x"], s["y"], s["zbank"]
    sarc = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), np.diff(y)))])
    togo = sarc[-1] - sarc
    cand = np.flatnonzero((zb >= c["delta_apex_m"]) & (togo <= c["delta_max_km"] * 1000))
    ia = int(cand.max()) if len(cand) else int(np.argmax(togo <= c["delta_max_km"] * 1000))
    if togo[ia] < 1500:                                                      # too short to split
        return None
    ra, ca = int((y[ia] - z0) / dx), int((x[ia] - x0) / dx)
    R = togo[ia] * 1.4
    ny, nx = h.shape
    YY, XX = np.mgrid[0:ny, 0:nx]
    dist = np.hypot((XX - ca) * dx, (YY - ra) * dx)
    shore = ocean & ndi.binary_dilation(~ocean, iterations=1) & (dist < R) & (dist > 0.6 * togo[ia])
    plain = (~ocean) & (h < c["delta_apex_m"] + 3) & (dist < R)
    if shore.sum() < 3 or plain.sum() * dx * dx < 2e6:
        return None
    sr, sc = np.nonzero(shore)
    mr, mc = int((y[-1] - z0) / dx), int((x[-1] - x0) / dx)
    targets = [(mr, mc)]
    nb = int(c["delta_branches"])
    for _ in range(nb - 1):                                                  # spread the others along the shore
        dd = np.min([np.hypot(sr - a, sc - b2) for a, b2 in targets], axis=0)
        if dd.max() * dx < 0.5 * togo[ia]:
            break
        j = int(np.argmax(dd))
        targets.append((int(sr[j]), int(sc[j])))
    cost = 1.0 + np.clip(h, 0, None) * 2.0 + (~plain & ~ocean) * 50.0 + ocean * 3.0
    cost[ra, ca] = 1.0
    qm = float(s["q"][ia])
    shares = [c["delta_main_share"]] + [(1 - c["delta_main_share"]) / max(len(targets) - 1, 1)] * (len(targets) - 1)
    branches = []
    for (tr, tc), sh in zip(targets, shares):
        path, _ = route_through_array(cost, (ra, ca), (tr, tc), fully_connected=True, geometric=True)
        p = np.array(path)
        if len(p) < 4:
            continue
        px, py = x0 + (p[:, 1] + 0.5) * dx, z0 + (p[:, 0] + 0.5) * dx
        px = ndi.gaussian_filter1d(px, 5.0, mode="nearest"); py = ndi.gaussian_filter1d(py, 5.0, mode="nearest")
        px[0], py[0] = x[ia], y[ia]
        b = float(width_m(qm * sh, c))
        bx, by = resample(px, py, 0.5 * b)
        zz = np.linspace(zb[ia], 0.3, len(bx))
        branches.append(dict(x=bx, y=by, b=np.full(len(bx), b), zbank=zz, q=np.full(len(bx), qm * sh)))
    if not branches:
        return None
    # the trunk stops at the apex; its lower course is the main branch
    for key in ("x", "y", "b", "f", "zbank", "q", "kind", "ratio_n"):
        s[key] = s[key][: ia + 1]
    s["mouth_kind"] = "delta"
    return dict(stream=k, apex=(float(x[ia]), float(y[ia])), branches=branches, radius=float(R))


def braid(s, ix, c, rng):
    """Threads that part and rejoin across a gravel plain about three channel widths wide (the Tagliamento)."""
    x, y, b = s["x"][ix], s["y"][ix], s["b"][ix]
    x, y = ndi.gaussian_filter1d(x, 4.0, mode="nearest"), ndi.gaussian_filter1d(y, 4.0, mode="nearest")
    nx_, ny_ = normals(x, y)
    sarc = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), np.diff(y)))])
    taper = np.clip(np.minimum(sarc, sarc[-1] - sarc) / (3 * np.median(b)), 0, 1)
    threads = []
    for t in range(3):
        lam = np.median(b) * rng.uniform(5, 9)
        ph = rng.uniform(0, 2 * np.pi)
        wob = ndi.gaussian_filter1d(rng.standard_normal(len(x)), 8.0)
        off = (np.sin(2 * np.pi * sarc / lam + ph) + 0.8 * wob / max(np.abs(wob).max(), 1e-9)) * 0.75 * b * taper
        threads.append(dict(x=x + nx_ * off, y=y + ny_ * off, b=b / 2.5, zbank=s["zbank"][ix]))
    return dict(ix=ix, threads=threads, plain_w=3.2 * b, x=x, y=y, zbank=s["zbank"][ix])


# ---------------------------------------------------------------------------------------------- painting
def _lines(c):
    """Every channel line to paint: (x, y, width, bank level, water level, depth, curvature, class)."""
    out = []
    for s in c["streams"]:
        if len(s["x"]) < 2:
            continue
        lake = s["kind"] == "lake"
        out.append(dict(x=s["x"], y=s["y"], b=s["b"], zb=s["zbank"], zw=s["zw"], D=s["D"] * (~lake), C=curvature(s["x"], s["y"]), cls=CHANNEL))
    for d in c["deltas"]:
        for br in d["branches"]:
            out.append(dict(x=br["x"], y=br["y"], b=br["b"], zb=br["zbank"], zw=br["zw"], D=br["D"], C=curvature(br["x"], br["y"]), cls=CHANNEL))
    for br in c["braids"]:
        for t in br["threads"]:
            D = depth_m(t["b"], c["cfg"]) * 0.6
            out.append(dict(x=t["x"], y=t["y"], b=t["b"], zb=t["zbank"], zw=t["zbank"] - D * 0.5, D=D, C=np.zeros(len(t["x"])), cls=CHANNEL))
    for o in c["oxbows"]:
        D = depth_m(o["b"], c["cfg"]) * (1 - c["cfg"]["oxbow_fill"]) * (1 - 0.6 * o.get("age", 0) / max(c["cfg"]["years"], 1))
        out.append(dict(x=o["x"], y=o["y"], b=o["b"] * 0.8, zb=o["zbank"], zw=o["zbank"] - 0.3 * D, D=D, C=np.zeros(len(o["x"])), cls=OXBOW))
    return out


def paint(prod, h, box=None, px=None, ocean=None):
    """Ground, water surface, bed depth and feature class on a raster of `px` metres covering `box` (world m:
    x0, x1, z0, z1; default: the whole 64 m raster). The vectors are the truth; this is their footprint."""
    dx, X0, Z0 = prod["dx"], prod["x0"], prod["z0"]
    c = prod["cfg"]
    ny0, nx0 = h.shape
    if box is None:
        box = (X0, X0 + nx0 * dx, Z0, Z0 + ny0 * dx)
    px = px or dx
    bx0, bx1, bz0, bz1 = box
    nx, ny = int(round((bx1 - bx0) / px)), int(round((bz1 - bz0) / px))
    xs = bx0 + (np.arange(nx) + 0.5) * px
    ys = bz0 + (np.arange(ny) + 0.5) * px
    g = ndi.map_coordinates(h.astype(np.float64), np.meshgrid((ys - Z0) / dx - 0.5, (xs - X0) / dx - 0.5, indexing="ij"), order=3, mode="nearest")
    base = g.copy()
    oc = prod.get("_ocean") if ocean is None else ocean
    if oc is not None:
        sea = ndi.map_coordinates(oc.astype(np.float32), np.meshgrid((ys - Z0) / dx - 0.5, (xs - X0) / dx - 0.5, indexing="ij"), order=1, mode="nearest") > 0.5
    else:
        sea = g <= 0
    water = np.full(g.shape, np.nan)
    bed = np.zeros(g.shape)
    cls = np.zeros(g.shape, np.uint8)
    S = 1

    def raster(lines, scale):
        im = Image.new("L", (nx * S, ny * S), 0)
        dr = ImageDraw.Draw(im)
        for x, y, w in lines:
            w = np.broadcast_to(w, x.shape)
            u, v = (x - bx0) / px * S, (y - bz0) / px * S
            if u.max() < -50 or v.max() < -50 or u.min() > nx * S + 50 or v.min() > ny * S + 50:
                continue
            for a in range(0, len(x) - 1, 16):                               # in pieces, each at its own width
                e = min(a + 17, len(x))
                pts = list(zip(u[a:e].tolist(), v[a:e].tolist()))
                if len(pts) > 1:
                    dr.line(pts, fill=255, width=max(int(round(float(w[a:e].max()) * scale / px * S)), 1), joint="curve")
        return np.asarray(im) > 0

    # floodplain: the swept belt flattened at bank height; braid plains likewise
    belt = raster([(x, y, b) for x, y, b in prod["belts"]], 1.6) | raster([(o["x"], o["y"], o["b"]) for o in prod["oxbows"]], 1.6)
    bplain = raster([(br["x"], br["y"], np.full(1, br["plain_w"].max())) for br in prod["braids"]], 1.0)
    lines = _lines(prod)
    reachw = raster([(L["x"], L["y"], L["b"]) for L in lines], 1.0 + 2 * c["levee_widths"] + 1.0)
    cand = belt | bplain | reachw
    if not cand.any():
        return dict(h=g, water=water, bed=bed, cls=cls, base=base)
    P = np.concatenate([np.c_[L["x"], L["y"]] for L in lines])
    A = {k: np.concatenate([np.broadcast_to(L[k], L["x"].shape) for L in lines]) for k in ("b", "zb", "zw", "D", "C")}
    nrm = np.concatenate([np.c_[normals(L["x"], L["y"])] for L in lines])
    lid = np.concatenate([np.full(len(L["x"]), L["cls"]) for L in lines])
    rr, cc = np.nonzero(cand)
    q = np.c_[xs[cc], ys[rr]]
    # nearest main-channel node sets the floodplain level; nearest of any line sets the channel
    main = lid == CHANNEL
    tm = cKDTree(P[main])
    _, jm = tm.query(q)
    zfp = A["zb"][main][jm]
    t = cKDTree(P)
    d, j = t.query(q, k=4)
    # signed offset across the nearest line segment
    j0 = j[:, 0]
    off = ((q[:, 0] - P[j0, 0]) * nrm[j0, 0] + (q[:, 1] - P[j0, 1]) * nrm[j0, 1])
    along = np.hypot(q[:, 0] - P[j0, 0], q[:, 1] - P[j0, 1])
    off = np.sign(off) * np.minimum(np.abs(off), along)
    b, D, zb, zw, C = (A[k][j0] for k in ("b", "D", "zb", "zw", "C"))
    xi = np.clip(2 * off / np.maximum(b, 1e-6), -3, 3)
    ins = np.abs(xi) < 1
    gg = g[rr, cc]
    seav = sea[rr, cc]
    inbelt = (belt[rr, cc] | bplain[rr, cc]) & ~seav
    fl = np.where(inbelt, zfp, gg)                                            # flatten the belt at bank height
    edge = ndi.distance_transform_edt(cand)[rr, cc] * px
    blend = np.clip(edge / (2.0 * dx), 0, 1)
    gg = np.where(inbelt, gg * (1 - blend) + fl * blend, gg)
    gg = np.where(inbelt & (gg > fl), np.minimum(gg, fl + (gg - fl) * (1 - blend)), gg)
    clsv = np.where(inbelt, FLOODPLAIN, NONE).astype(np.uint8)
    clsv[bplain[rr, cc] & ~seav] = BRAIDPLAIN
    # levees: a low ridge beside the main channels on the floodplain
    lv = (~ins) & (np.abs(xi) < 1 + 2 * c["levee_widths"]) & (lid[j0] == CHANNEL) & (D > 0) & ~seav
    rise = c["levee_m"] * np.clip(1 - (np.abs(xi) - 1) / (2 * c["levee_widths"]), 0, 1) * np.clip(b / 100.0, 0.3, 1.0)
    gg = np.where(lv, np.maximum(gg, np.minimum(np.maximum(gg, zb), zb) + rise), gg)
    clsv[lv & (rise > 0.15)] = LEVEE
    # the channel: deeper on the outside of a bend, a point bar on the inside
    asym = np.clip(-C * b * 1.5, -0.8, 0.8)                                  # curvature > 0 turns left: outside is to the right (xi < 0)
    shape = (1 - xi ** 2) * (1 + asym * xi)
    bedz = zb - D * np.clip(shape, 0, None) * 1.25
    chan = ins & (D > 0) & ~(seav & (gg < bedz))
    gg = np.where(chan, np.minimum(gg, bedz), gg)
    wet = chan & (bedz < zw - 0.05)
    clsv[chan] = np.where(lid[j0][chan] == OXBOW, OXBOW, np.where(wet[chan], CHANNEL, BAR))
    g[rr, cc] = gg
    wv = np.full(len(rr), np.nan)
    wv[wet] = zw[wet]
    water[rr, cc] = wv
    bed[rr, cc] = np.where(wet, zw - gg, 0)
    cls[rr, cc] = clsv
    return dict(h=g, water=water, bed=bed, cls=cls, base=base)


def footprint(prod, h, surf, ocean, sub=4, tile=256):
    """The step's footprint on the 64 m raster, painted at dx/sub and averaged up, tile by tile."""
    dx, X0, Z0 = prod["dx"], prod["x0"], prod["z0"]
    ny, nx = h.shape
    hn = h.astype(np.float64).copy()
    sn = surf.astype(np.float64).copy()
    wfrac = np.zeros(h.shape, np.float32)
    bed = np.zeros(h.shape, np.float32)
    cls = np.zeros(h.shape, np.uint8)
    pts = [np.c_[L["x"], L["y"]] for L in _lines(prod)] + [np.c_[x, y] for x, y, _ in prod["belts"]]
    if not pts:
        return dict(h=hn, surf=sn, water=wfrac, bed=bed, cls=cls)
    P = np.concatenate(pts)
    pr, pc = ((P[:, 1] - Z0) / dx).astype(int), ((P[:, 0] - X0) / dx).astype(int)
    for r0 in range(0, ny, tile):
        for c0 in range(0, nx, tile):
            r1, c1 = min(r0 + tile, ny), min(c0 + tile, nx)
            if not ((pr >= r0 - 20) & (pr < r1 + 20) & (pc >= c0 - 20) & (pc < c1 + 20)).any():
                continue
            box = (X0 + c0 * dx, X0 + c1 * dx, Z0 + r0 * dx, Z0 + r1 * dx)
            o = paint(prod, h, box, dx / sub, ocean)
            blk = lambda a: a.reshape(r1 - r0, sub, c1 - c0, sub).mean((1, 3))
            dh = blk(o["h"] - o["base"])
            hn[r0:r1, c0:c1] += dh
            wet = np.isfinite(o["water"])
            wf = blk(wet.astype(np.float64))
            wl = np.nanmax(np.where(wet, o["water"], -np.inf).reshape(r1 - r0, sub, c1 - c0, sub), axis=(1, 3))
            wfrac[r0:r1, c0:c1] = wf
            bed[r0:r1, c0:c1] = blk(o["bed"])
            cl = o["cls"].reshape(r1 - r0, sub, c1 - c0, sub).transpose(0, 2, 1, 3).reshape(r1 - r0, c1 - c0, sub * sub)
            pri = np.array([0, 6, 4, 5, 1, 3, 2])[cl]                       # which class names a 64 m cell: the most telling one present
            best = np.take_along_axis(cl, pri.argmax(-1)[..., None], -1)[..., 0]
            cls[r0:r1, c0:c1] = np.where(pri.max(-1) > 0, best, cls[r0:r1, c0:c1])
            touched = np.abs(dh) > 1e-3
            ss = sn[r0:r1, c0:c1]
            hh = hn[r0:r1, c0:c1]
            ss[:] = np.where(wf >= 0.5, np.maximum(wl, hh), np.where(touched, np.maximum(hh, np.minimum(ss, hh)), ss))
    return dict(h=hn, surf=sn, water=wfrac, bed=bed, cls=cls)


# ---------------------------------------------------------------------------------------------- save
def vectors(prod):
    """Flat arrays for the npz: every polyline's nodes with an id, kind, width, depth, bank and water level."""
    rows = []
    kinds = ["meandering", "transitional", "straight", "braided", "lake", "delta", "oxbow", "thread"]
    lid = 0
    out = dict(line=[], x=[], y=[], width=[], depth=[], bank=[], water=[], kind=[], q=[])
    def add(x, y, b, D, zb, zw, kind, q):
        nonlocal lid
        n = len(x)
        out["line"].append(np.full(n, lid)); out["x"].append(x); out["y"].append(y)
        out["width"].append(np.broadcast_to(b, (n,))); out["depth"].append(np.broadcast_to(D, (n,)))
        out["bank"].append(np.broadcast_to(zb, (n,))); out["water"].append(np.broadcast_to(zw, (n,)))
        out["kind"].append(np.broadcast_to(kind, (n,))); out["q"].append(np.broadcast_to(q, (n,)))
        lid += 1
    for s in prod["streams"]:
        add(s["x"], s["y"], s["b"], s["D"], s["zbank"], s["zw"], np.array([kinds.index(k) for k in s["kind"]]), s["q"] / YEAR)
    parents = np.array([s["parent"] for s in prod["streams"]] + [-1] * 0)
    for d in prod["deltas"]:
        for br in d["branches"]:
            add(br["x"], br["y"], br["b"], br["D"], br["zbank"], br["zw"], 5, br["q"] / YEAR)
    for o in prod["oxbows"]:
        D = depth_m(o["b"], prod["cfg"]) * (1 - prod["cfg"]["oxbow_fill"])
        add(o["x"], o["y"], o["b"], D, o["zbank"], o["zbank"] - 0.3 * D, 6, 0.0)
    for br in prod["braids"]:
        for t in br["threads"]:
            D = depth_m(t["b"], prod["cfg"]) * 0.6
            add(t["x"], t["y"], t["b"], D, t["zbank"], t["zbank"] - 0.5 * D, 7, 0.0)
    if not out["x"]:
        add(np.zeros(0), np.zeros(0), 0.0, 0.0, 0.0, 0.0, 0, 0.0)
    v = {("riv_" + ("level" if k == "water" else k)): np.concatenate(a).astype(np.float32 if k not in ("line", "kind") else np.int32) for k, a in out.items()}
    v["riv_kinds"] = np.array(kinds)
    v["riv_parent"] = parents.astype(np.int32)
    return v


def apply(d: dict, cfg: dict | None, kept=None, log=print):
    """Run the step on a planet-pass result held as a dict of arrays; returns the updated dict (h, surf changed;
    riv_* vectors and rasters added)."""
    c = config(cfg)
    if not c.get("enabled", True):
        return d
    t0 = time.time()
    prod = planform(d["h"], d["q"], d["ocean"], d["surf"], d["sed"], float(d["dx"]), float(d["x0"]), float(d["z0"]), cfg, kept, log=log)
    fp = footprint(prod, d["h"], d["surf"], d["ocean"])
    out = dict(d)
    dh = fp["h"] - d["h"]
    out["h"] = fp["h"].astype(np.float32)
    out["sed"] = np.clip(d["sed"] + np.minimum(dh, 0) * 0 + np.maximum(dh, 0), 0, None).astype(np.float32)   # banks and levees built of sand
    out["sed"] = np.where(dh < 0, np.maximum(d["sed"] + dh, 0), out["sed"]).astype(np.float32)
    out["surf"] = fp["surf"].astype(np.float32)
    out["riv_water"] = fp["water"]
    out["riv_bed"] = fp["bed"]
    out["riv_class"] = fp["cls"]
    out["riv_class_names"] = np.array(CLASS_NAMES)
    out.update(vectors(prod))
    out["_prod"] = prod
    log(f"rivers: planform and footprint in {time.time() - t0:.0f} s")
    return out


if __name__ == "__main__":
    import pickle

    from sim.tectonics import load_config
    path = Path(sys.argv[1])
    cfg = load_config()
    kept = None
    if len(sys.argv) > 2:
        kp = path.with_name(f"kept_{sys.argv[2]}.npy")
        if kp.exists():
            kept = np.load(kp)
        else:
            from sim.grid import Grid
            from sim.planet import kept_share
            from sim.tectonics import World
            kept = kept_share(World(64, Grid.load(), cfg, cfg["run"]["boxes"][sys.argv[2]]))
            np.save(kp, kept)
    d = dict(np.load(path))
    out = apply(d, cfg, kept)
    prod = out.pop("_prod")
    dst = path.with_name(path.stem + "_rivers.npz")
    np.savez_compressed(dst, **out)
    with open(path.with_name(path.stem + "_rivers.pkl"), "wb") as fh:
        pickle.dump(prod, fh)
    print(dst)
