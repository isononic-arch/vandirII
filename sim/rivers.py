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

from sim import cells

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
    depth_coef=0.5,            # bankfull depth m = depth_coef * flow(m3/s) ^ depth_exp; the ordinary water depth is water_share of it
    riffle_share=0.75,         # depth on the straight crossings between bends (riffles), as a share of the reach's depth ...
    pool_share=1.25,           # ... and at the tightest bends (pools)
    depth_exp=0.4,
    meanders=True,             # feature switches: bend migration ...
    braids=True,               # ... braided reaches (cellular model) ...
    tidal=True,                # ... tidal funnels ...
    oxbows=True,               # ... oxbow lakes
    max_cut_depths=2.5,        # hard limits: no cell lowered more than this many channel depths below the ground before the step ...
    max_floodplain_change_m=2.0,  # ... floodplain and other cells change by at most this ...
    max_raise_m=3.0,           # ... and nothing is raised more than this (levee or bar height)
    water_share=0.6,           # ordinary water depth as a share of bankfull depth
    years=3000,                # model years of bend migration
    dt_years=2.0,
    migration_per_year=0.04,   # outward bank migration in channel widths per year for a bend of radius one width
    friction=0.01,             # channel friction coefficient Cf (sand-bed rivers 0.003-0.01): sets how far downstream a bend's flow is felt
    omega=-1.0, gamma=2.5,     # Ikeda, Parker and Sawai's weights of local and upstream curvature
    seed_amp=0.4,              # starting bends, in channel widths, about 12 widths long
    bank_noise=0.6,            # spread of bank strength (log units) over patches about bank_noise_km across
    bank_noise_km=1.2,
    rock_resistance=0.6,       # banks of rock (little loose sediment) migrate at this share of the rate in sand
    bend_ease=0.1,             # light easing of every free bend each few steps (bank roughness): damps hairpins without straightening
    max_bend=0.55,             # tightest bend: curvature x width (radius at least about 1.8 widths)
    cutoff_widths=1.6,         # a neck is cut when two loops' centrelines come this close (in widths)
    cutoff_min_widths=8.0,     # ... and are at least this far apart along the channel
    belt_max_widths=9.0,       # the belt reaches at most this far either side of the valley axis (in widths)
    room_above_bank_m=4.0,     # valley floor counts as room for the belt if no higher than this above the bank
    braid_factor=1.0,          # scales the Leopold and Wolman braid line, slope = 0.012 Q^-0.44 (Q in m3/s)
    meander_free_below=0.6,    # free meanders where slope is below this share of the braid line ...
    meander_none_above=1.6,
    confined_below_widths=2.0, # a valley floor narrower than this many channel widths holds the river to the valley's own path
    free_above_widths=5.0,     # ... and one wider than this lets it bend freely
    confined_seed=0.0,         # starting bends kept on valley-bound reaches, as a share of a free reach's (they do not grow there)
    confined_freedom=0.0,      # bend freedom kept on steep and confined reaches (0: the bend model straightens them against the walls)    # ... none above this share
    braid_min_sed_m=0.5,       # a steep reach braids only on loose sediment at least this thick; else it is confined
    braid_min_km=1.5,
    braid_min_slope=0.002,     # braids only on steep ground (a mountain front), never on a lowland plain
    braid_cells_per_width=9.0, # braided reaches run on a grid of width/this cells ...
    braid_half_widths=4.0,     # ... reaching this many river widths either side of the valley axis
    braid_iters=3000,          # steps of the cellular braid model
    braid_rate=0.02,           # bed change per step in an inflow cell, as a share of the depth
    braid_rough=0.3,           # starting roughness of the gravel bed, in depths
    braid_inflow_share=0.6,    # the plain's head, where the river spreads its gravel, as a share of the full plain
    braid_supply=1.0,          # gravel arriving at the reach as a multiple of what its inlet channel can carry
    braid_wet_share=0.03,      # a cell is a thread if it carries at least this share of the river
    mp_n=0.5,                  # Murray and Paola: water shared among downstream cells as slope^n ...
    mp_m=2.5,                  # ... sand flux = K (Q S + C)^m ...
    mp_C=0.0,
    mp_lateral=0.1,            # ... and this share of it moves sideways down the cross-slope
    mp_maxdz=0.3,              # most a bed cell changes in one step (m)
    cell_min_m=8.0,            # finest and coarsest cells of the process-model patches
    cell_max_m=24.0,
    levee_m=0.8, levee_widths=1.0,
    oxbow_end_silt=0.2,        # share of an oxbow's loop silted up at each end, leaving a crescent
    mudflats=False,            # pale intertidal flats beside tidal reaches (off: still drawn in 64 m steps)
    oxbow_fill=0.5,            # share of an oxbow's depth already silted up
    oxbow_keep_years=1200,     # loops cut off longer ago than this are silted up and left as floodplain
    lake_fill_km2=0.6,         # lakes smaller than this on a big river are filled to floodplain
    creek_km=8.0,              # each river is drawn this far further upstream as the kernel's flow path ...
    creek_min_width_m=3.0,     # ... while it is at least this wide
    delta_kept=2.0,            # a mouth whose coast keeps at least this share of sand builds a delta
    delta_min_width_m=100.0,   # smaller rivers on a sand-keeping coast end in a plain mouth (a spit and lagoon at the 1 m stage)
    delta_sand_conc=2e-5,      # sand reaching the mouth as a share of the water's volume (bed and sandy load)
    delta_years=3000,          # the delta is built by that sand since the sea reached today's level
    delta_front_depth_m=8.0,   # depth of water the delta front builds into
    delta_window_km=8.0,       # largest radius of the delta model's window
    delta_iters=1500,          # steps of the cellular delta model
    delta_inlet_slope=2e-4,    # bed slope that sets the inlet's sand capacity
    delta_wave=0.02,           # wave smoothing of the delta front per step, divided by the coast's kept share
    delta_wet_share=0.2,       # a delta cell is a channel if its flow per metre is at least this share of the river's
    delta_half_angle_deg=80.0, # the delta model's window opens this far either side of the river's direction
    delta_apex_freedom=0.3,    # meander freedom left to the river above a delta apex
    tidal_range_m=4.0,         # spring tidal range on open coasts (PROPOSAL: macro-tidal north and west) ...
    tidal_zones=[[-45.0, -4.0, -62.0, 35.0, 0.5], [-120.0, 110.0, 40.0, 140.0, 0.8]],  # ... except: x0, x1, y0, y1 km, range m
    estuary_prism_coef=100.0,  # extra width at the mouth m = coef x tidal range x sqrt(flow m3/s) (Gironde, Scheldt, Thames)
    estuary_conv_widths=4.5,   # the funnel narrows by e over this many mouth widths upstream (Savenije 2005)
    estuary_cut_above_m=0.3,   # the funnel spreads over ground no higher than this above high water, and never cuts hills
    tidal_limit_m=0.5,         # the tidal reach starts where the bank is this far above high water
    smooth_cells=1.5,
)


def config(cfg: dict | None) -> dict:
    c = dict(DEFAULTS)
    c.update((cfg or {}).get("rivers", {}) or {})
    return c


def width_m(q, c=DEFAULTS):
    return c["width_coef"] * np.sqrt(np.maximum(q, 0.0) / YEAR)


def depth_m(w, c=DEFAULTS):
    """Bankfull depth from width, through the flow: depth = depth_coef x Q^depth_exp (Leopold and Maddock 1953)."""
    return c["depth_coef"] * (np.maximum(w, 0.0) / c["width_coef"]) ** (2 * c["depth_exp"])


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
    years = (c["years"] if c["meanders"] else 0) if years is None else years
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
    wob = wob * c["seed_amp"] * np.maximum(f, c["confined_seed"]) * pin     # a held reach still swings a little between its valley sides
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
            ds_ = np.hypot(np.diff(x), np.diff(y)) / np.maximum(0.5 * b[:-1], 1e-6)
            if ds_.max() > 1.5 or ds_.min() < 0.5:                           # each resample cuts corners: only when the spacing has drifted
                x, y, b, f = resample(x, y, 0.5 * b, b, f)
            sharp = np.abs(curvature(x, y) * b) > c["max_bend"]               # no bend tighter than the bank can hold
            for _ in range(3):
                w_ = np.where(sharp, 0.5, c["bend_ease"]) * f        # only too-tight bends of free reaches are eased; a held reach keeps the valley path
                w_[[0, -1]] = 0
                xs, ys = x.copy(), y.copy()
                xs[1:-1] = (1 - 2 * w_[1:-1]) * x[1:-1] + w_[1:-1] * (x[:-2] + x[2:])
                ys[1:-1] = (1 - 2 * w_[1:-1]) * y[1:-1] + w_[1:-1] * (y[:-2] + y[2:])
                ok = np.asarray(room(xs, ys), float)                         # easing a bend must not cut across a spur either
                x, y = x + (xs - x) * ok, y + (ys - y) * ok
        if it % 10 == 0:
            x, y, b, f, cut = cutoff(x, y, b, f, c)
            oxbows += [(ox, oy, ob, years - it * c["dt_years"]) for ox, oy, ob in cut]
        if it % 100 == 0:
            swept.append((x.copy(), y.copy(), b.copy()))
    x, y, b, f, cut = cutoff(x, y, b, f, c)
    oxbows += [(ox, oy, ob, 0.0) for ox, oy, ob in cut]
    swept.append((x.copy(), y.copy(), b.copy()))
    return x, y, b, f, oxbows, swept


def straight_runs(x, y, b, span_widths=12.0, tol_widths=0.3):
    """Stretches of a centreline that run straight: for each node, whether the window of `span_widths` widths starting
    there stays within `tol_widths` widths of its own chord (a canal). Returns a boolean per node."""
    sarc = arclen(x, y)
    out = np.zeros(len(x), bool)
    j = 0
    for i in range(len(x)):
        L = span_widths * float(b[i])
        while j < len(x) - 1 and sarc[j] - sarc[i] < L:
            j += 1
        if sarc[j] - sarc[i] < L:
            break
        X, Y = x[i: j + 1] - x[i], y[i: j + 1] - y[i]
        t = np.array([X[-1], Y[-1]]) / max(np.hypot(X[-1], Y[-1]), 1e-9)
        out[i] = np.abs(X * t[1] - Y * t[0]).max() < tol_widths * float(b[i])
    return out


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


def planform(h, q, ocean, surf, sed, dx, x0, z0, cfg=None, kept=None, seed=0, log=print, recv=None):
    """The whole step on one raster. Returns the product (dict) including the ground after lake filling and delta
    building (`h_base`, `ocean`, `surf`, `lagoon`)."""
    c = config(cfg)
    rng = np.random.default_rng(seed)
    t0 = time.time()
    h = h.astype(np.float64)
    ocean = np.asarray(ocean, bool)                                          # the planet pass's own sea flag (sea_mask): a lake below sea level is not sea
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
        zz = np.maximum.accumulate(zz[::-1])[::-1]                           # water runs downhill: a pit or lake floor fills to its downstream sill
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
        free = np.clip((c["meander_none_above"] - ratio) / (c["meander_none_above"] - c["meander_free_below"]), c["confined_freedom"], 1)  # a steep or confined reach still swings between its valley walls
        inlake = L(ax, ay).astype(bool) | O(ax, ay).astype(bool)
        free[inlake] = 0
        tosea = (sarc[-1] - sarc) if s["mouth"] else np.full(n, np.inf)
        br = (ratio > c["meander_none_above"]) & (ndi.uniform_filter1d(S(ax, ay), win, mode="nearest") > c["braid_min_sed_m"]) & ~inlake & (tosea > 2000) & (sl > c["braid_min_slope"])
        lab, nl = ndi.label(br)
        for r_ in range(1, nl + 1):                                          # a braided reach is at least braid_min_km long
            m_ = lab == r_
            if np.ptp(sarc[m_]) < c["braid_min_km"] * 1000:
                br[m_] = False
        s["braid0"] = br
        free[br] = 0
        s["delta"] = False
        if s["mouth"] and float(K(ax[-1:], ay[-1:])[0]) >= c["delta_kept"] and width_m(qq[-1], c) >= c["delta_min_width_m"]:  # a delta coast: the river above the apex stays calm
            Q = qq[-1] / YEAR
            R = delta_radius(Q, c)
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
        # graded: a bank resists more the higher it stands above the river's bank level, none on the floor itself
        # (no opening: a valley floor only one or two 64 m cells wide is still floor)
        room_a = np.where(near & ~ocean & ~lake, np.clip(1 - np.maximum(h - zb_near, 0) / c["room_above_bank_m"], 0, 1), 0.0)
        room_a = np.maximum(room_a, (hit & (d < 0.75 * dx)).astype(float))
    ROOM = Raster(ndi.gaussian_filter(np.asarray(room_a, np.float32), 0.7), dx, x0, z0)

    def room(xx, yy):                                                       # 0 at the valley wall, 1 on the floor
        return np.clip(ROOM(xx, yy), 0, 1)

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
            # a river bends freely only where its valley floor is several channels wide; between walls it keeps the
            # valley's own path (the bend model would pull it taut there, like a string in a groove)
            floor = floor_width(ax, ay, b, room, c["belt_max_widths"], dx)
            f = f * np.clip((floor / np.maximum(b, 1.0) - c["confined_below_widths"])
                            / (c["free_above_widths"] - c["confined_below_widths"]), 0, 1)
            s["free0"] = f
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
        oxbows += ox if c["oxbows"] else []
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
    patches = []
    for k, s in enumerate(streams):
        if s.get("delta"):
            p = delta_cells(s, h_base, ocean, lagoon, float(K(s["x"][-1:], s["y"][-1:])[0]), dx, x0, z0, c, rng)
            if p:
                patches.append(p)
                deltas.append(p)
                continue
        if s["mouth"] and c["tidal"]:
            tidal(s, h_base, ocean, dx, x0, z0, c)
    Osea = Raster(ocean.astype(np.float64), dx, x0, z0)
    for s in streams:                                                        # a river stops where it meets the sea (a fjord is sea)
        wet = Osea(s["x"], s["y"]) > 0.5
        if wet.any() and int(np.argmax(wet)) + 1 < len(s["x"]):
            n1 = max(int(np.argmax(wet)) + 1, 2)
            for key in ("x", "y", "b", "f", "zbank", "q", "kind", "outer", "flare"):
                if key in s and np.ndim(s[key]) and len(s[key]) > n1:
                    s[key] = s[key][:n1]
    for s in streams:
        s["b"] = width_m(s["q"], c) * s.get("flare", 1.0)                  # width follows flow, node by node
        s.setdefault("outer", np.zeros(len(s["x"])))
        s["D"] = depth_m(width_m(s["q"], c), c)
        s["zw"] = np.minimum.accumulate(np.where(s["zbank"] <= 0.5, np.maximum(s["zbank"] - (1 - c["water_share"]) * s["D"], 0.0),
                                                 s["zbank"] - (1 - c["water_share"]) * s["D"]))
    # braided reaches: the cellular model on the reach's own fine grid makes the threads, bars and plain
    for k, s in enumerate(streams):
        lab, n = ndi.label(s["kind"] == "braided")
        for r in range(1, n + 1):
            ix = np.flatnonzero(lab == r)
            if len(ix) >= 8 and c["braids"]:
                p = cells.braid_patch(s["x"][ix], s["y"][ix], width_m(s["q"][ix], c), s["zbank"][ix], float(np.median(s["q"][ix])) / YEAR,
                                      h_base, dx, x0, z0, c, rng)
                if p:
                    patches.append(p)
                    braids.append(p)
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
        zz = np.maximum(np.maximum.accumulate(zs[p[:, 0], p[:, 1]][::-1])[::-1], s["zbank"][0])
        b = width_m(qq, c)
        D = depth_m(b, c)
        creeks.append(dict(x=px, y=py, b=b, zbank=zz, D=D, zw=zz - (1 - c["water_share"]) * D, q=qq))
    log(f"rivers: {len(streams)} streams, {sum(len(s['x']) for s in streams)} nodes, {len(oxbows)} oxbows, "
        f"{len(deltas)} deltas, {len(braids)} braided reaches, {int(filled.sum())} lake cells filled in {time.time() - t0:.0f} s")
    prod = dict(streams=streams, oxbows=[dict(x=o[0], y=o[1], b=o[2], age=o[3]) for o in oxbows], belts=belts, deltas=deltas, braids=braids,
                patches=patches, room=ROOM, erod=ERD,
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


def tidal_range(x, y, c):
    """Spring tidal range (m) at a mouth: the open-coast value unless a zone in `tidal_zones` holds the point."""
    for x0_, x1_, y0_, y1_, r in c["tidal_zones"]:
        if x0_ * 1000 <= x <= x1_ * 1000 and y0_ * 1000 <= y <= y1_ * 1000:
            return float(r)
    return float(c["tidal_range_m"])


def tide_at(x, y, c):
    """tidal_range for arrays of points."""
    r = np.full(np.shape(x), float(c["tidal_range_m"]))
    done = np.zeros(np.shape(x), bool)
    for x0_, x1_, y0_, y1_, v in c["tidal_zones"]:
        m = ~done & (x >= x0_ * 1000) & (x <= x1_ * 1000) & (y >= y0_ * 1000) & (y <= y1_ * 1000)
        r[m] = v
        done |= m
    return r


def tidal(s, h, ocean, dx, x0, z0, c):
    """The tidal reach as the tide shapes it: an estuary's width decays exponentially upstream, B = b + Bt exp(-x/a)
    (Langbein 1963; Savenije 2005), with Bt set by the tidal prism (tidal range and flow) and the convergence length a
    a few mouth widths; the high-water funnel holds intertidal flats either side of a low-water channel that keeps the
    river's bends. The tide reaches up to where the bank stands `tidal_limit_m` above high water. In a narrow ria the
    inlet's own width caps the funnel and the channel runs down its axis into deepening water."""
    D = float(depth_m(width_m(s["q"][-1], c), c))
    wm = float(width_m(s["q"][-1], c))
    tr = tidal_range(float(s["x"][-1]), float(s["y"][-1]), c)
    n0 = len(s["x"])                                                         # the river stops where it meets the sea
    n = len(s["x"])
    sarc = arclen(s["x"], s["y"])
    lim = np.flatnonzero(s["zbank"] > 0.5 * tr + c["tidal_limit_m"])
    i0 = min(int(lim.max()) + 1 if len(lim) else 0, n - 1)
    w = np.maximum(width_m(s["q"], c), 1.0)
    Bt = c["estuary_prism_coef"] * tr * np.sqrt(float(s["q"][min(n0, n) - 1]) / YEAR)
    a = max(c["estuary_conv_widths"] * Bt, 1.0)
    xm = np.clip(sarc[n0 - 1] - sarc, 0, None)                              # distance up from the coast
    ramp = np.clip((sarc - sarc[i0]) / (10.0 * w), 0, 1)                    # nothing above the tidal limit
    B = w + Bt * np.exp(-xm / a) * ramp
    idx = np.arange(n)
    hw = 0.5 * tr + c["estuary_cut_above_m"]                                 # the tide spreads only over ground it can already flood
    B = np.maximum(np.minimum(B, valley_width(s["x"], s["y"], B, h, ocean, dx, x0, z0, hw)), w)
    s["flare"] = np.ones(n)                                                  # the low-water channel keeps the river's own width
    s["outer"] = np.where(idx >= i0, B, 0.0)
    s["kind"] = np.where((idx >= i0) & (s["kind"] != "lake"), "tidal", s["kind"])
    s["mouth_kind"] = "estuary"
    s["tide"] = tr


def floor_width(x, y, b, room, reach_widths, dx):
    """Width of valley floor across each node (m): how far along the normal, both ways, the ground stays floor
    (`room` above one half), out to `reach_widths` channel widths, plus the channel itself."""
    nx_, ny_ = normals(x, y)
    out = np.asarray(b, float).copy()
    lim = reach_widths * np.asarray(b, float)
    for side in (-1, 1):
        reach = np.zeros(len(x))
        alive = np.ones(len(x), bool)
        for d in np.arange(1, int(lim.max() / (dx / 2)) + 2) * (dx / 2):
            alive &= (np.asarray(room(x + side * nx_ * d, y + side * ny_ * d)) > 0.5) & (d <= lim)
            if not alive.any():
                break
            reach[alive] = d
        out += np.maximum(reach - 0.5 * np.asarray(b, float), 0)
    return out


def valley_width(x, y, B, h, ocean, dx, x0, z0, top):
    """Width across each node, along its normal and at most B, of ground no higher than `top` (or sea): how far the
    tide can spread before it meets the valley side."""
    nx_, ny_ = normals(x, y)
    H = Raster(np.where(ocean, -10.0, h), dx, x0, z0)
    out = np.zeros(len(x))
    steps = np.arange(1, 400) * (dx / 2)
    for side in (-1, 1):
        reach = np.zeros(len(x))
        alive = np.ones(len(x), bool)
        for d in steps:
            if not alive.any() or d > 0.5 * B.max():
                break
            z = H(x + side * nx_ * d, y + side * ny_ * d)
            alive &= (z <= top) & (d <= 0.5 * B)
            reach[alive] = d
        out += reach
    return out


def delta_radius(Q, c):
    """Radius (m) of the half-disc the river's sand over `delta_years` would fill to the depth of the delta front."""
    V = c["delta_sand_conc"] * Q * YEAR * c["delta_years"]
    return float(np.sqrt(2 * V / (np.pi * (c["delta_front_depth_m"] + 1.0))))


def delta_cells(s, h, ocean, lagoon, kept, dx, x0, z0, c, rng):
    """A delta built by the cellular model from the river's apex at the coast (sim/cells.py). The trunk stops at the
    apex; the 64 m ground, sea and lagoons take the patch's averaged result (changed in place). None if no room."""
    O = Raster(ocean.astype(np.float64), dx, x0, z0)
    wet = O(s["x"], s["y"]) > 0.5
    io = int(np.argmax(wet)) if wet.any() else len(s["x"]) - 1
    ia = max(io - 1, 1)
    j0, j1 = max(ia - 8, 0), min(io + 2, len(s["x"]) - 1)
    th0 = float(np.arctan2(s["y"][j1] - s["y"][j0], s["x"][j1] - s["x"][j0]))
    Q = float(s["q"][ia]) / YEAR
    b = float(width_m(s["q"][ia], c))
    p = cells.delta_patch(float(s["x"][ia]), float(s["y"][ia]), th0, b, float(s["zbank"][ia]), Q, kept, h, ocean, dx, x0, z0, c, rng)
    if p is None:
        return None
    mean, cover, lag = patch_to_grid(p, h.shape, dx, x0, z0)
    m = cover > 0.5
    h[m] = mean[m]
    lagoon |= lag & m
    ocean[m] = (h[m] < 0.0) & ~lagoon[m]
    for key in ("x", "y", "b", "f", "zbank", "q", "kind"):
        s[key] = s[key][: ia + 1]
    s["mouth_kind"] = "delta"
    p["stream_apex"] = (float(s["x"][ia]), float(s["y"][ia]))
    return p


def patch_to_grid(p, shape, dx, X0, Z0):
    """A patch averaged onto the 64 m raster: mean ground, the share of each cell the patch covers, and lagoon."""
    ny, nx = p["h"].shape
    gx = p["x0"] + (np.arange(nx) + 0.5) * p["cell"]
    gy = p["z0"] + (np.arange(ny) + 0.5) * p["cell"]
    GX, GY = np.meshgrid(gx, gy)
    r, cc = ((GY - Z0) / dx).astype(int), ((GX - X0) / dx).astype(int)
    ok = np.isfinite(p["h"]) & (r >= 0) & (r < shape[0]) & (cc >= 0) & (cc < shape[1])
    i = (r * shape[1] + cc)[ok]
    n = np.bincount(i, minlength=shape[0] * shape[1]).reshape(shape)
    sm = np.bincount(i, weights=p["h"][ok], minlength=n.size).reshape(shape)
    lg = np.bincount(i, weights=(p["cls"][ok] == LAGOON).astype(float), minlength=n.size).reshape(shape)
    full = (dx / p["cell"]) ** 2
    return sm / np.maximum(n, 1), n / full, lg > 0.5 * np.maximum(n, 1)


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
        add(s["x"], s["y"], s["b"], s["D"] * (kinds != 4) * (kinds != 3), s["zbank"], s["zw"], kinds, s["q"] / YEAR, s["outer"],
            sid.get(s["parent"], -1))
    for o in prod["oxbows"]:                                                 # the ends silt up within decades: a crescent, not a ring
        n_ = len(o["x"])
        bo = float(np.median(o["b"]))
        k0_, k1_ = int(c["oxbow_end_silt"] * n_), int((1 - c["oxbow_end_silt"]) * n_)
        while k1_ - k0_ > 4 and np.hypot(o["x"][k1_ - 1] - o["x"][k0_], o["y"][k1_ - 1] - o["y"][k0_]) < 2.0 * bo:
            k0_, k1_ = k0_ + 1, k1_ - 1                                       # silt further until the ends stand apart
        o = dict(o, x=o["x"][k0_:k1_], y=o["y"][k0_:k1_], b=np.asarray(o["b"])[k0_:k1_] if np.ndim(o["b"]) else o["b"],
                 zbank=o["zbank"][k0_:k1_])
        if len(o["x"]) < 4 or np.hypot(o["x"][-1] - o["x"][0], o["y"][-1] - o["y"][0]) < 2.0 * bo:
            continue                                                         # a ring that will not open is left as floodplain
        D = depth_m(o["b"], c) * (1 - c["oxbow_fill"]) * (1 - 0.6 * o.get("age", 0) / max(c["years"], 1))
        add(o["x"], o["y"], o["b"] * 0.8, D, o["zbank"], o["zbank"] - 0.3 * D, 6, 0.0)
    for cr in prod["creeks"]:
        add(cr["x"], cr["y"], cr["b"], cr["D"], cr["zbank"], cr["zw"], 11, cr["q"] / YEAR)
    for x, y, b in prod["belts"]:                                             # the paths swept: the meander belt
        add(x[::2], y[::2], b[::2], 0.0, 0.0, 0.0, 8, 0.0)
    if not out["x"]:
        add(np.zeros(0), np.zeros(0), 0.0, 0.0, 0.0, 0.0, 0, 0.0)
    v = {"riv_" + k: np.concatenate(a).astype(np.int32 if k in ("line", "kind") else np.float32) for k, a in out.items()}
    v["riv_kinds"] = np.array(KINDS)
    v["riv_parent"] = np.array(parents, np.int32)
    v.update(patch_arrays(prod.get("patches", [])))
    return v


PATCH_KINDS = ["braid", "delta"]


def patch_arrays(patches):
    """Patches for the planet file: riv_patch_meta rows (kind, x0, z0, cell m, rows, cols) and per patch
    riv_patch{i}_h (ground m), riv_patch{i}_water (water level m, NaN where dry) and riv_patch{i}_cls (class)."""
    v = {"riv_patch_meta": np.array([[PATCH_KINDS.index(p["kind"]), p["x0"], p["z0"], p["cell"], *p["h"].shape] for p in patches],
                                    np.float64).reshape(-1, 6)}
    for i, p in enumerate(patches):
        v[f"riv_patch{i}_h"] = p["h"].astype(np.float32)
        v[f"riv_patch{i}_water"] = p["water"].astype(np.float32)
        v[f"riv_patch{i}_cls"] = p["cls"].astype(np.uint8)
    return v


def patches_of(v):
    """The patches back from the planet file's arrays."""
    if "riv_patch_meta" not in v:
        return []
    out = []
    for i, m in enumerate(np.asarray(v["riv_patch_meta"])):
        out.append(dict(kind=PATCH_KINDS[int(m[0])], x0=float(m[1]), z0=float(m[2]), cell=float(m[3]),
                        h=np.asarray(v[f"riv_patch{i}_h"], np.float64), water=np.asarray(v[f"riv_patch{i}_water"], np.float64),
                        cls=np.asarray(v[f"riv_patch{i}_cls"])))
    return out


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
            C = curvature(x, y)
            lab, n = ndi.label(L["kind"] != 4)                               # a lake is the ground and its water level: a river
            for r in range(1, n + 1):                                        # has no channel, banks or bed of its own across it
                m = lab == r
                if m.sum() >= 2:
                    lines.append(dict(x=x[m], y=y[m], b=L["width"][m], outer=L["outer"][m], zb=L["bank"][m], zw=L["level"][m],
                                      D=L["depth"][m], C=C[m], cls=OXBOW if kk == 6 else CHANNEL, main=kk not in (6, 7, 11)))
    return dict(lines=lines, belts=belts, plains=plains, patches=patches_of(v), lake=v.get("riv_lake"))


# ---------------------------------------------------------------------------------------------- painting
def paint(geo, h, dx, X0, Z0, box=None, px=None, ocean=None, lagoon=None, cfg=None):
    """As paint_lines, then the process-model patches laid over it where they exist."""
    o = paint_lines(geo, h, dx, X0, Z0, box, px, ocean, lagoon, cfg)
    ny0, nx0 = h.shape
    if box is None:
        box = (X0, X0 + nx0 * dx, Z0, Z0 + ny0 * dx)
    px = px or dx
    bx0, bx1, bz0, bz1 = box
    ny, nx = o["h"].shape
    xs = bx0 + (np.arange(nx) + 0.5) * px
    ys = bz0 + (np.arange(ny) + 0.5) * px
    for p in geo.get("patches", []):
        pny, pnx = p["h"].shape
        cj = ((xs - p["x0"]) / p["cell"]).astype(int)
        ri = ((ys - p["z0"]) / p["cell"]).astype(int)
        okc, okr = (cj >= 0) & (cj < pnx) & (xs >= p["x0"]), (ri >= 0) & (ri < pny) & (ys >= p["z0"])
        if not okc.any() or not okr.any():
            continue
        R_, C_ = np.meshgrid(np.flatnonzero(okr), np.flatnonzero(okc), indexing="ij")
        ph = p["h"][ri[R_], cj[C_]]
        m = np.isfinite(ph)
        if not m.any():
            continue
        pw, pc = p["water"][ri[R_], cj[C_]], p["cls"][ri[R_], cj[C_]]
        rr, cc = R_[m], C_[m]
        o["h"][rr, cc] = ph[m]
        o["water"][rr, cc] = pw[m]
        o["bed"][rr, cc] = np.where(np.isfinite(pw[m]), np.maximum(pw[m] - ph[m], 0), 0)
        o["cls"][rr, cc] = np.where(pc[m] > 0, pc[m], o["cls"][rr, cc])
    if geo.get("lake") is not None:                                          # a lake keeps its own floor and water: no channel,
        lk = np.asarray(geo["lake"], bool)                                   # bank, belt or creek is painted across it
        ri = np.clip(((ys - Z0) / dx).astype(int), 0, ny0 - 1)
        cj = np.clip(((xs - X0) / dx).astype(int), 0, nx0 - 1)
        m = lk[np.ix_(ri, cj)]
        o["h"][m] = o["base"][m]
        o["water"][m] = np.nan
        o["bed"][m] = 0
        o["cls"][m] = 0
    return o


def paint_lines(geo, h, dx, X0, Z0, box=None, px=None, ocean=None, lagoon=None, cfg=None):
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
    tid = c["mudflats"] & (outer > b) & (~ins) & (np.abs(off) < 0.5 * outer) & (lid[j0] == CHANNEL)
    tt = np.clip((np.abs(off) - 0.5 * b) / np.maximum(0.5 * outer - 0.5 * b, 1), 0, 1)
    tr = tide_at(xs[cc], ys[rr], c)
    mud = -0.3 * tr + 0.8 * tr * np.sqrt(tt)                                 # flats from low water up toward high water
    mfl = tid & (gg < mud) & (gg > -4.0) & ~seav                              # flats in the funnel, not out at sea
    gg = np.where(mfl, mud, gg)
    lower = tid & ~seav & (gg > mud) & (gg < 0.5 * tr + c["estuary_cut_above_m"])                            # on land the funnel is cut down to the flats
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
    along = c["riffle_share"] + (c["pool_share"] - c["riffle_share"]) * np.abs(asym) / 0.8    # pools at the bends, riffles on the crossings between
    bedz = zb - D * along * np.clip(shape, 0, None) * 1.25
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
        pts = [np.zeros((0, 2))]
    P = np.concatenate(pts)
    pr, pc = ((P[:, 1] - Z0) / dx).astype(int), ((P[:, 0] - X0) / dx).astype(int)
    pri_of = np.array([0, 9, 7, 8, 3, 4, 5, 6, 2, 1])                       # which class names a 64 m cell: the most telling one present
    for r0 in range(0, ny, tile):
        for c0 in range(0, nx, tile):
            r1, c1 = min(r0 + tile, ny), min(c0 + tile, nx)
            if not ((pr >= r0 - 20) & (pr < r1 + 20) & (pc >= c0 - 20) & (pc < c1 + 20)).any() and not lagoon[r0:r1, c0:c1].any() \
                    and not any(patch_hits(p, X0 + c0 * dx, X0 + c1 * dx, Z0 + r0 * dx, Z0 + r1 * dx) for p in geo.get("patches", [])):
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
            pond = ss > h[r0:r1, c0:c1] + 0.5                                  # a lake keeps its own surface
            ss[:] = np.where(pond, ss, np.where(wf >= 0.5, np.maximum(wl, hh), np.where(touched, hh, ss)))
            hh[pond] = h[r0:r1, c0:c1][pond]                                  # and its own floor: no channel, bank or belt across it
            for a_ in (wfrac, bed, cls):
                a_[r0:r1, c0:c1][pond] = 0
    return dict(h=hn, surf=sn, water=wfrac, bed=bed, cls=cls)


def limit(h, h_base, h0, v, cls, dx, X0, Z0, c):
    """Hard limits on what the step may do to the ground, whatever the features did: the erosion model already cut
    the valleys and this step only shapes the channel inside them. No cell is lowered more than `max_cut_depths`
    channel depths below the ground before the step (only within a channel's reach), other cells change by at most
    `max_floodplain_change_m`, and nothing is raised more than `max_raise_m`. Returns the limited h and h_base."""
    ny, nx = h.shape
    allow = np.full(h.shape, float(c["max_floodplain_change_m"]))
    D, W = np.asarray(v["riv_depth"], np.float64), np.asarray(v["riv_width"], np.float64)
    m = D > 0
    if m.any():
        t = cKDTree(np.c_[np.asarray(v["riv_x"])[m], np.asarray(v["riv_y"])[m]])
        YY, XX = np.mgrid[0:ny, 0:nx]
        cx, cy = X0 + (XX.ravel() + 0.5) * dx, Z0 + (YY.ravel() + 0.5) * dx
        reach = float(W[m].max()) / 2 + dx
        dd, jj = t.query(np.c_[cx, cy], distance_upper_bound=reach)
        hit = np.isfinite(dd)
        jj = np.minimum(jj, m.sum() - 1)
        near = hit & (dd <= W[m][jj] / 2 + 0.75 * dx)
        a = allow.ravel()
        a[near] = np.maximum(a[near], c["max_cut_depths"] * D[m][jj[near]])
        allow = a.reshape(h.shape)
    lo, hi = h0 - allow, h0 + c["max_raise_m"]
    return np.clip(h, lo, hi), np.clip(h_base, lo, hi)


def patch_hits(p, bx0, bx1, bz0, bz1):
    ny, nx = p["h"].shape
    return p["x0"] < bx1 and p["x0"] + nx * p["cell"] > bx0 and p["z0"] < bz1 and p["z0"] + ny * p["cell"] > bz0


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
    v["riv_lake"] = (np.asarray(prod["surf"]) - np.asarray(prod["h_base"]) > 1.0) & ~np.asarray(prod["ocean"], bool)   # lakes the step kept
    geo = geometry(v)
    fp = footprint(geo, prod["h_base"], prod["surf"], prod["ocean"], prod["lagoon"], dx, X0, Z0, c)
    out = dict(d)
    h0 = np.asarray(d["h"], np.float64)
    hn, hb = limit(fp["h"], prod["h_base"], h0, v, fp["cls"], dx, X0, Z0, c)
    fp["h"] = hn
    prod["h_base"] = hb
    out["h"] = fp["h"].astype(np.float32)
    out["sed"] = np.clip(d["sed"] + (fp["h"] - h0), 0, None).astype(np.float32)   # banks, levees and the delta are sand; channels cut it
    # the step turns land into sea only on a channel whose ground was already below high water, joined to the sea
    sea0 = np.asarray(d["ocean"], bool)
    grow = (fp["cls"] == CHANNEL) & (h0 < 1.0)
    out["ocean"] = ndi.binary_propagation(sea0 & (fp["h"] < 0.0), mask=(sea0 | grow) & (fp["h"] < 0.0))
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
