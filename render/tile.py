"""The West test tile: the 8 m regional pass written as 1 m blocks. PROPOSAL (19 December 2026, Nick: "Write test tile !").

A 4 x 4 km box (8 x 8 region files) on the south shore of New Vanton's harbour, read from an 8 m tile of sim/region.py
and the surface maps (soil, plants, coast), and written for Minecraft 26.3 with the block writer of render/chunks.py.
Settings: config/tile.yaml. Every draw is keyed on world position, so a neighbouring tile would meet this one.

1. Ground: the 8 m heights read on to 1 m with Catmull-Rom (keeps the 8 m shapes), plus fine detail (3 to 48 m
   wavelengths) whose size follows the ground kind: rock most, then scree, soil, floodplain, beach least.
2. Water: rivers from the regional pass's river vectors, creeks from its 8 m flow (catchments over creek_min_km2), cut
   as channels with banks a block above the water. Minecraft water is level, so each channel's water surface is the
   simulated level rounded to whole blocks; where it drops one block, flowing water spreads up to 7 blocks below the
   step as vanilla water would (a riffle). Lakes level at their own surface. The sea to y 62 (render/seafloor
   `top_block_y`), which stands for mean sea level.
3. Columns: bedrock; rock by unit (config `rock`: layered beds on a dipping, gently folded plane, or blotches in
   massive rock); weathered rock; layered alluvium or marine sediment under flats; soil; the surface by ground kind
   and plant group; low plants. No trees.
4. Edges: a ring one region wide round the box in which the ground sinks smoothly to the generated sea floor (y -50).

    python3 -m render.tile write OUT_DIR [--tile L1.npz] [--fine FINE.npz] [--workers 2] [--only rx,rz;...]
    python3 -m render.tile pictures OUT_DIR PICTURE_DIR SMALL_DIR
    python3 -m render.tile verify OUT_DIR [OUT.json]
"""
from __future__ import annotations

import argparse
import json
import os
import resource
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from scipy.special import ndtr

from . import anvil, chunks, seafloor
from .testworld import _catmull_rom, _lattice, _seed, value_noise

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "config" / "tile.yaml"
OUT = Path(os.environ.get("VANDIR_OUT") or ROOT / "out")   # inputs: the map files (not in git)
INPUTS = {
    "tile": OUT / "region" / "L1_harbour_v3.npz",      # ground and fine maps must be the same cut
    "soil": OUT / "soil" / "soil_64.npz",
    "veg": OUT / "veg" / "veg_64.npz",
    "coast": OUT / "coast" / "coast_64.npz",
    "fine": OUT / "fine" / "harbour_v3_fine.npz",      # None: fall back to the 64 m soil and plant maps
}
WATER_TOP = 62
MIN_Y = chunks.MIN_Y
KINDS = ["rock", "scree", "beach", "shingle", "mud", "alluvium", "wet", "stony", "soil"]
GROUPS = ["conifer", "broadleaf", "riparian", "wet", "open", "heath", "dune", "snow"]
LUT_LEN = 4096
NCOL = 11         # channel points: x, z, half-width, depth, level, water slope, downstream ux, uz, kind (0 live, 1 old
                  # loop), curvature (1/m, positive turning toward the left normal (-uz, ux)), mouth share (0 river,
                  # rising to 1 where it meets the sea: the bed grades from gravel to sand to mud)


def load_cfg(path=CONFIG) -> dict:
    return yaml.safe_load(Path(path).read_text())


def mc(b: str) -> str:
    return b if ":" in b else "minecraft:" + b


# --------------------------------------------------------------------------------------------------- the palette
class Blocks:
    """Global palette: every block state the tile may write."""

    def __init__(self, cfg):
        names = ["air", "bedrock", "water", "stone", "dirt", "gravel", "sand", "mud", "clay", "coarse_dirt",
                 "grass_block", "podzol", "moss_block", "rooted_dirt", "cobblestone", "snow_block", "seagrass"]
        for u in cfg["rock"].values():
            for k in ("beds", "scree", "regolith"):
                names += [e[0] for e in u[k]]
        for k in ("alluvium", "marine"):
            names += [e[0] for e in cfg[k]]
        for s in cfg["styles"].values():
            names += [e[0] for e in s["top"] if e[0] not in ("rock", "scree")]
            names += [e[0] for e in s["plants"]]
            if s["soil"] not in ("rock", "scree"):
                names.append(s["soil"])
        seen, states = set(), []
        for n in names:
            if n not in seen:
                seen.add(n)
                states.append(mc(n))
        self.double = {}
        for n in ("tall_grass", "large_fern"):          # two-block plants: lower half here, upper half added below
            if mc(n) in states:
                i = states.index(mc(n))
                states[i] = (mc(n), {"half": "lower"})
                states.append((mc(n), {"half": "upper"}))
                self.double[i] = len(states) - 1
        self.flow0 = len(states)                        # flowing water, level 1..7
        states += [("minecraft:water", {"level": str(k)}) for k in range(1, 8)]
        self.states = states
        self.pal = chunks.Palette(states)
        self.idx = {}
        for i, s in enumerate(states):
            self.idx.setdefault(s if isinstance(s, str) else s[0], i)
        if len(states) > 255:
            raise ValueError("palette over 255 states")

    def __getitem__(self, n: str) -> int:
        return self.idx[mc(n)]

    def name(self, i: int) -> str:
        s = self.states[i]
        return s if isinstance(s, str) else s[0] + "[" + ",".join(f"{k}={v}" for k, v in s[1].items()) + "]"


def _bed_lut(beds, seed, length=LUT_LEN, blocks=None):
    """A sequence of beds (block ids) along a vertical coordinate, from [block, weight, min m, max m] entries."""
    rng = np.random.default_rng(seed)
    beds = [b for b in beds if b[1] > 0]
    w = np.array([b[1] for b in beds], float)
    w /= w.sum()
    lut = np.empty(length, np.uint8)
    y, last = 0, -1
    while y < length:
        k = int(rng.choice(len(beds), p=w))
        if k == last and len(beds) > 1:
            continue
        t = max(1, int(round(rng.uniform(beds[k][2], beds[k][3]))))
        lut[y:y + t] = blocks[beds[k][0]]
        y += t
        last = k
    return lut


# ------------------------------------------------------------------------------------------- noise and resampling
_STD = {}


def fbm(x0, z0, n, seed, wls, gain=0.8):
    """Value-noise fBm keyed on world position, scaled to unit standard deviation."""
    key = (tuple(wls), gain)
    if key not in _STD:
        ref = sum(value_noise(1_000_003, -2_000_011, 512, wl, 99 + 7919 * i) * (wl / wls[0]) ** gain
                  for i, wl in enumerate(wls))
        _STD[key] = float(ref.std())
    out = np.zeros((n, n))
    for i, wl in enumerate(wls):
        out += value_noise(x0, z0, n, wl, seed + 7919 * i) * (wl / wls[0]) ** gain
    return out / _STD[key]


def uniform(x0, z0, n, name, wls):
    """Clumpy noise mapped to 0..1, roughly uniform: patches whose size follows the wavelengths."""
    return ndtr(fbm(x0, z0, n, _seed(name), wls))


def white(x0, z0, n, name):
    """A value 0..1 per block, keyed on world position."""
    ix, iz = np.meshgrid(np.arange(x0, x0 + n), np.arange(z0, z0 + n))
    return (_lattice(ix, iz, _seed(name)) + 1) / 2


def _linear(coord0, n, origin, step, size):
    x = coord0 + np.arange(n) + 0.5
    f = (x - origin) / step - 0.5
    i = np.clip(np.floor(f).astype(int), 0, size - 2)
    t = np.clip(f - i, 0, 1)
    k0 = int(i.min())
    m = int(i.max()) + 2 - k0
    W = np.zeros((n, m))
    W[np.arange(n), i - k0] = 1 - t
    W[np.arange(n), i + 1 - k0] = t
    return W, k0


class Up:
    """Reads 8 m context arrays on to 1 m blocks for one window (x0, z0, n)."""

    def __init__(self, ctx, x0, z0, n):
        self.c, self.x0, self.z0, self.n = ctx, x0, z0, n
        ny, nx = ctx["h"].shape
        self.cr = (_catmull_rom(x0, n, ctx["x0"], 8, nx), _catmull_rom(z0, n, ctx["z0"], 8, ny))
        self.li = (_linear(x0, n, ctx["x0"], 8, nx), _linear(z0, n, ctx["z0"], 8, ny))

    def smooth(self, a):
        (Wx, kx), (Wz, kz) = self.cr
        return Wz @ a[kz:kz + Wz.shape[1], kx:kx + Wx.shape[1]].astype(np.float64) @ Wx.T

    def lin(self, a):
        (Wx, kx), (Wz, kz) = self.li
        return Wz @ a[kz:kz + Wz.shape[1], kx:kx + Wx.shape[1]].astype(np.float64) @ Wx.T

    def near(self, a, jitter=None):
        X = self.x0 + np.arange(self.n) + 0.5
        Z = self.z0 + np.arange(self.n) + 0.5
        Xg, Zg = np.meshgrid(X, Z)
        if jitter is not None:
            Xg = Xg + jitter[0]
            Zg = Zg + jitter[1]
        c = np.clip(((Xg - self.c["x0"]) / 8).astype(int), 0, a.shape[1] - 1)
        r = np.clip(((Zg - self.c["z0"]) / 8).astype(int), 0, a.shape[0] - 1)
        return a[r, c]


def pick(weights, us):
    """Sequential choice: index k with probability weights[k] (weights sum to 1 per block), from uniforms us[k]."""
    out = np.full(weights[0].shape, len(weights) - 1, np.int16)
    done = np.zeros(weights[0].shape, bool)
    rem = np.ones(weights[0].shape)
    for k, (w, u) in enumerate(zip(weights, us)):
        p = np.clip(w / np.maximum(rem, 1e-9), 0, 1)
        sel = ~done & (u < p)
        out[sel] = k
        done |= sel
        rem = rem - w
    return out


# ------------------------------------------------------------------------------------------------- the context
def box_blocks(cfg):
    b = cfg["box"]
    x0, z0 = b["rx0"] * 512, b["rz0"] * 512
    return x0, z0, x0 + b["regions"] * 512, z0 + b["regions"] * 512


def regions(cfg):
    b = cfg["box"]
    r = b["ring_regions"]
    inner = [(b["rx0"] + i, b["rz0"] + j) for j in range(b["regions"]) for i in range(b["regions"])]
    allr = [(b["rx0"] + i, b["rz0"] + j) for j in range(-r, b["regions"] + r) for i in range(-r, b["regions"] + r)]
    return inner, [x for x in allr if x not in set(inner)]


def _resample64(a, d64, x0, z0, ny, nx, order=1):
    """A 64 m raster (or stack) read on to the 8 m crop grid at cell centres."""
    X = x0 + (np.arange(nx) + 0.5) * 8
    Z = z0 + (np.arange(ny) + 0.5) * 8
    cx = (X - float(d64["x0"])) / 64 - 0.5
    cz = (Z - float(d64["z0"])) / 64 - 0.5
    CZ, CX = np.meshgrid(cz, cx, indexing="ij")
    if a.ndim == 2:
        return ndi.map_coordinates(a.astype(np.float32), [CZ, CX], order=order, mode="nearest")
    return np.stack([ndi.map_coordinates(s.astype(np.float32), [CZ, CX], order=order, mode="nearest") for s in a])


def _sub64(d64, x0, z0, ny, nx, pad=3):
    """Slice of a 64 m grid covering the crop, with pad cells."""
    c0 = int((x0 - float(d64["x0"])) // 64) - pad
    r0 = int((z0 - float(d64["z0"])) // 64) - pad
    return r0, c0, r0 + ny * 8 // 64 + 2 * pad + 1, c0 + nx * 8 // 64 + 2 * pad + 1


def fetch_exposure(ocean, cell=8.0, fmax=2000.0, ndir=16, land_m=200.0):
    """Wave exposure as fetch: the open-water distance along ndir directions (capped at fmax), averaged as a share
    of fmax, for cells within land_m of open water (zero elsewhere). A ray from a land cell first crosses the land
    between it and the water, then counts water until it meets land again. Off the map counts as water.
    A straight shore on a 2 km basin scores about 0.3 to 0.4, a bay head behind a point well under 0.25."""
    ny, nx = ocean.shape
    op = ndi.binary_opening(ocean, structure=np.ones((7, 7), bool))
    rr, cc = np.nonzero(ndi.distance_transform_edt(~op) * cell <= land_m)
    out = np.zeros(ocean.shape, np.float32)
    if not len(rr):
        return out
    K, L = int(fmax / cell), int(land_m / cell) + 1
    acc = np.zeros(len(rr), np.float32)
    for a in np.arange(ndir) * 2 * np.pi / ndir:
        dy, dx = np.sin(a), np.cos(a)
        started, done = np.zeros(len(rr), bool), np.zeros(len(rr), bool)
        n = np.zeros(len(rr), np.float32)
        for k in range(1, K + L):
            r, c = np.rint(rr + dy * k).astype(int), np.rint(cc + dx * k).astype(int)
            inb = (r >= 0) & (r < ny) & (c >= 0) & (c < nx)
            w = np.where(inb, op[np.clip(r, 0, ny - 1), np.clip(c, 0, nx - 1)], True)
            started |= w & ~done
            done |= started & ~w
            if k > L:
                done |= ~started
            n += started & ~done
            if done.all():
                break
        acc += np.minimum(n * cell, fmax) / fmax
    out[rr, cc] = acc / ndir
    return out


def build_context(cfg, paths, log=print):
    """Everything a region job needs, cut from the inputs at 8 m round the box, ring and halo: a few tens of MB."""
    t0 = time.time()
    bx0, bz0, bx1, bz1 = box_blocks(cfg)
    m = cfg["box"]["ring_regions"] * 512 + cfg["box"]["halo"] + 64
    T = np.load(paths["tile"], allow_pickle=True)
    tx0, tz0, dx = int(T["x0"]), int(T["z0"]), int(T["dx"])
    if dx != 8:
        raise ValueError("the tile must be 8 m")
    c0, r0 = (bx0 - m - tx0) // 8, (bz0 - m - tz0) // 8
    c1, r1 = (bx1 + m - tx0) // 8, (bz1 + m - tz0) // 8
    full_ny, full_nx = T["h"].shape
    if c0 < 0 or r0 < 0 or c1 > full_nx or r1 > full_ny:
        raise ValueError("box, ring and halo do not fit inside the 8 m tile")
    sl = np.s_[r0:r1, c0:c1]
    ctx = {"x0": tx0 + c0 * 8, "z0": tz0 + r0 * 8, "box": (bx0, bz0, bx1, bz1)}
    for k in ("h", "sed", "q", "runoff", "surf"):
        ctx[k] = T[k][sl].astype(np.float32)
    ctx["ocean"] = T["ocean"][sl]
    if "coast_class" in T.files and cfg["shore"].get("use_8m_classes", True):   # the 8 m coast pass (sim/coast_fine.py)
        ctx["coast8"] = (T["coast_class"][sl].astype(np.uint8), [str(v) for v in T["coast_class_names"]])
    ctx["units"] = T["units"][sl]
    ctx["lake"] = T["riv_lake"][sl]
    ctx["rivcls"] = T["riv_class"][sl]
    rec = T["recv"][sl].astype(np.int64)
    ny, nx = ctx["h"].shape
    rr, rc = rec // full_nx - r0, rec % full_nx - c0
    ok = (rr >= 0) & (rr < ny) & (rc >= 0) & (rc < nx)
    ctx["recv"] = np.where(ok, rr * nx + rc, -1)
    # lake levels: the water surface of each lake
    lab, nl = ndi.label(ctx["lake"])
    lvl = np.full(ctx["h"].shape, np.nan, np.float32)
    for i, s in enumerate(ndi.find_objects(lab), 1):
        mk = lab[s] == i
        lvl[s][mk] = float(np.median(ctx["surf"][s][mk]))
    ctx["lake_level"] = lvl
    open_sea = ndi.binary_opening(ctx["ocean"], structure=np.ones((7, 7), bool))   # not up narrow tidal channels
    ctx["sea_dist"] = (ndi.distance_transform_edt(~open_sea) * 8).astype(np.float32)
    sc = cfg["shore"]
    pf = int(sc["fetch_max_m"] / 8)                                    # rays see the water beyond the crop
    fr0, fc0 = max(r0 - pf, 0), max(c0 - pf, 0)
    fe = fetch_exposure(T["ocean"][fr0:min(r1 + pf, full_ny), fc0:min(c1 + pf, full_nx)], 8.0,
                        sc["fetch_max_m"], sc["fetch_dirs"])
    ctx["fetch"] = fe[r0 - fr0:r1 - fr0, c0 - fc0:c1 - fc0]
    unit_names = list(yaml.safe_load(open(ROOT / "config" / "planet.yaml"))["rock"]["units"])
    ctx["unit_names"] = unit_names
    # river vectors, densified to 1 m
    names = [str(n) for n in T["riv_kinds"]]
    want = [names.index(k) for k in cfg["water"]["vector_kinds"] if k in names]
    X, Y, L = T["riv_x"], T["riv_y"], T["riv_line"]
    keep = np.isin(T["riv_kind"], want) & (T["riv_width"] > 0)
    inside = (X > bx0 - m) & (X < bx1 + m) & (Y > bz0 - m) & (Y < bz1 + m)
    wc = cfg["water"]
    ox_kind = names.index("oxbow") if "oxbow" in names else -1
    pts, marsh = [], []
    for line in np.unique(L[keep & inside]):
        j = np.flatnonzero((L == line) & keep & inside)
        oxbow = bool(np.all(T["riv_kind"][j] == ox_kind))
        segs = []
        for a, b in zip(j[:-1], j[1:]):
            if b != a + 1:
                continue
            seg = np.hypot(X[b] - X[a], Y[b] - Y[a])
            if seg > 30:
                continue
            k = max(int(np.ceil(seg)), 1)
            t = np.arange(k) / k
            row = lambda v: v[a] + (v[b] - v[a]) * t
            segs.append(np.c_[row(X), row(Y), row(T["riv_width"]) / 2, np.maximum(row(T["riv_depth"]), wc["min_depth_m"]),
                              row(T["riv_level"])])
        if not segs:
            continue
        P = np.concatenate(segs)
        if oxbow:
            # an old cut-off loop: narrower and shallower than the live river, silted shut at both ends, marsh round it
            s_ = np.r_[0, np.cumsum(np.hypot(np.diff(P[:, 0]), np.diff(P[:, 1])))]
            plug = float(np.clip(wc["oxbow_plug_frac"] * s_[-1], *wc["oxbow_plug_m"]))
            tt = np.clip((np.minimum(s_, s_[-1] - s_) - plug) / plug, 0, 1)   # nothing over the plug, then opens up
            taper = tt * tt * (3 - 2 * tt)
            b = P[:, 2] * wc["oxbow_width_factor"]
            wet_ = b * taper >= 1.0
            plugd = np.maximum(np.maximum(s_[wet_][0] - s_, s_ - s_[wet_][-1]), 0) if wet_.any() else s_ * 0 + 1
            marsh.append(np.c_[P[:, :2], b + wc["oxbow_marsh_m"], plugd, b])
            ctr = P[:, :2].mean(0)                       # the loop's inside (the old point bar) is toward its centre
            P[:, 2] = b * taper
            P[:, 3] = np.maximum(P[:, 3] * wc["oxbow_depth_factor"] * np.sqrt(taper), wc["min_depth_m"])
            P = P[P[:, 2] >= 1.0]
            if len(P) < 2:
                continue
        mouth = None
        if not oxbow:
            P, mouth = _river_mouth(P, ctx, wc)
            if len(P) < 2:
                continue
        Q = _with_flow(P, 1.0 if oxbow else 0.0, mouth, 1 if oxbow else wc["level_smooth_m"])
        if oxbow:                                        # kappa column: which side is the loop's inside (+1 or -1)
            Q[:, 9] = np.sign((ctr[0] - Q[:, 0]) * -Q[:, 7] + (ctr[1] - Q[:, 1]) * Q[:, 6])
        pts.append(Q)
    # a river line's free end (one that meets no other line and not the sea) narrows to a point over a few widths,
    # as a side channel silts shut or a headwater thins out, instead of ending in a round cap
    if len(pts) > 1:
        lid = np.concatenate([np.full(len(Q), i) for i, Q in enumerate(pts)])
        allp = np.concatenate(pts)
        kd = cKDTree(allp[:, :2])
        for i, Q in enumerate(pts):
            if Q[0, 8] > 0.5 or len(Q) < 4:
                continue
            s_ = np.r_[0, np.cumsum(np.hypot(np.diff(Q[:, 0]), np.diff(Q[:, 1])))]
            for e, dist_e in ((0, s_), (len(Q) - 1, s_[-1] - s_)):
                if Q[e, 10] > 0 or not (bx0 - m + 200 < Q[e, 0] < bx1 + m - 200 and bz0 - m + 200 < Q[e, 1] < bz1 + m - 200):
                    continue                                     # the sea, or cut by the edge of the context
                near = kd.query_ball_point(Q[e, :2], Q[e, 2] + wc["free_end_join_m"])
                if any(lid[k] != i for k in near):
                    continue
                L = max(wc["free_end_taper_widths"] * 2 * Q[e, 2], wc["free_end_taper_m"])
                tt = np.clip(dist_e / L, 0, 1)
                f = 0.1 + 0.9 * tt * tt * (3 - 2 * tt)
                Q[:, 2] = np.maximum(Q[:, 2] * f, np.minimum(Q[:, 2], 0.5))
                Q[:, 3] = np.maximum(Q[:, 3] * np.sqrt(f), wc["min_depth_m"])
    V = np.concatenate(pts) if pts else np.zeros((0, NCOL))
    ox = V[:, 8] > 0.5
    if ox.any() and (~ox).any():                       # the old loop stands at or just under the live river beside it
        _, jl = cKDTree(V[~ox, :2]).query(V[ox, :2])
        V[ox, 4] = np.minimum(V[ox, 4], V[~ox][jl, 4].min() - wc["oxbow_below_river_m"])
    ctx["oxbow_marsh"] = (np.concatenate(marsh) if marsh else np.zeros((0, 5))).astype(np.float32)   # x z r plug b
    # drop river points out at sea
    oc = ctx["ocean"]
    ci = np.clip(((V[:, 0] - ctx["x0"]) / 8).astype(int), 0, nx - 1)
    ri = np.clip(((V[:, 1] - ctx["z0"]) / 8).astype(int), 0, ny - 1)
    V = V[~(oc[ri, ci] & (V[:, 4] < 0.3) & (V[:, 10] <= 0))]
    ctx["rivers"] = V.astype(np.float32)
    ctx["creeks"] = _creeks(ctx, cfg, V).astype(np.float32)
    if "coast_creeks" in T.files and cfg["shore"].get("use_8m_classes", True):    # tidal creeks of the 8 m coast pass
        ctx["creeks"] = np.concatenate([ctx["creeks"]] + coast8_creeks(T["coast_creeks"], (bx0 - m, bz0 - m, bx1 + m, bz1 + m)))
    log(f"context: rivers {len(V)} points, creeks {len(ctx['creeks'])} points, {time.time() - t0:.0f} s")
    _surface_inputs(ctx, cfg, paths, log)
    for k in ("q", "runoff", "surf", "recv"):
        del ctx[k]
    return ctx


def _river_mouth(P, ctx, wc):
    """A river that reaches the sea is carried on to it as one channel: it keeps going down the 8 m sea floor until
    the water there is mouth_depth_m deep, widens seaward over the last flare_m, its water falls to sea level and
    its bed to at least mouth_depth_m under it. Returns the line (downstream last) and its mouth share 0..1."""
    ny, nx = ctx["h"].shape
    ci = np.clip(((P[:, 0] - ctx["x0"]) / 8).astype(int), 0, nx - 1)
    ri = np.clip(((P[:, 1] - ctx["z0"]) / 8).astype(int), 0, ny - 1)
    insea = ctx["ocean"][ri, ci] & (P[:, 4] < 0.3)
    if not insea.any():
        return P, None
    if P[0, 4] < P[-1, 4]:                                       # downstream last
        P, ci, ri, insea = P[::-1].copy(), ci[::-1], ri[::-1], insea[::-1]
    h8 = ctx["h"][ri, ci]
    deep = np.flatnonzero(insea & (h8 < -wc["mouth_depth_m"]) & (np.arange(len(P)) >= np.argmax(insea)))
    if len(deep):
        P = P[:deep[0] + 1]
    s_ = np.r_[0, np.cumsum(np.hypot(np.diff(P[:, 0]), np.diff(P[:, 1])))]
    f = np.clip(1 - (s_[-1] - s_) / wc["mouth_flare_m"], 0, 1)
    sm = f * f * (3 - 2 * f)
    P[:, 2] *= 1 + (wc["mouth_flare"] - 1) * sm
    P[:, 4] = P[:, 4] * (1 - sm)
    P[:, 3] = np.maximum(P[:, 3], P[:, 4] + wc["mouth_depth_m"] * sm)
    return P, sm


def _with_flow(P, kind, mouth=None, level_smooth=1):
    """Add the water slope (m per m, smoothed) and the downstream unit direction to a line of points x, z, b, depth, level.
    level_smooth (points): the level is first smoothed along the line and kept falling downstream, so a staircase of
    8 m levels becomes an even fall and the riffle fronts can be placed by their slant, not by the 8 m cell edges."""
    n = len(P)
    dx, dz = np.gradient(P[:, 0]), np.gradient(P[:, 1])
    ds = np.maximum(np.hypot(dx, dz), 1e-6)
    sgn = 1.0 if P[-1, 4] <= P[0, 4] else -1.0                  # orient downstream
    if level_smooth > 1 and n > 2:
        P = P.copy()
        ls = ndi.uniform_filter1d(P[:, 4], min(n, int(level_smooth)), mode="nearest")
        ls = np.minimum.accumulate(ls) if sgn > 0 else np.minimum.accumulate(ls[::-1])[::-1]
        keep = np.zeros(n, bool) if mouth is None else mouth > 0
        P[:, 4] = np.where(keep, np.minimum(P[:, 4], ls), ls)
    lv = ndi.uniform_filter1d(P[:, 4], min(n, 11), mode="nearest")
    sl = np.abs(ndi.uniform_filter1d(-np.gradient(lv) / ds, min(n, 11), mode="nearest"))   # the local fall, m per m
    ux, uz = sgn * dx / ds, sgn * dz / ds
    th = np.unwrap(np.arctan2(uz, ux))
    kap = np.gradient(th) / ds
    kap = ndi.uniform_filter1d(kap, min(n, 31), mode="nearest")
    return np.c_[P[:, :5], sl, ux, uz, np.full(n, kind), kap, np.zeros(n) if mouth is None else mouth]


def _creeks(ctx, cfg, V):
    """Creeks from the 8 m flow: cells draining over creek_min_km2, traced down the receivers, smoothed, with a
    water level that never rises downstream and never ends below the river, lake or sea it runs into."""
    w = cfg["water"]
    h, ny, nx = ctx["h"].astype(np.float64), *ctx["h"].shape
    A = ctx["q"] / (np.maximum(ctx["runoff"], 0.05) * 1e6)          # km2 (q is m3 a year)
    X = ctx["x0"] + (np.arange(nx) + 0.5) * 8
    Z = ctx["z0"] + (np.arange(ny) + 0.5) * 8
    XX, ZZ = np.meshgrid(X, Z)
    Vl = V[V[:, 8] < 0.5] if len(V) else V                           # live channels (old loops are crossed, not joined)
    if len(Vl):
        dv, jv = cKDTree(Vl[:, :2]).query(np.c_[XX.ravel(), ZZ.ravel()])
        near_river = (dv <= Vl[jv, 2] + 10).reshape(h.shape)
        head_clear = (dv <= Vl[jv, 2] + w["creek_head_clear_m"]).reshape(h.shape)
        rlev = Vl[jv, 4].reshape(h.shape)
    else:
        near_river = np.zeros(h.shape, bool)
        head_clear = near_river
        rlev = np.zeros(h.shape)
    creek = (A >= w["creek_min_km2"]) & ~ctx["ocean"] & ~ctx["lake"] & ~near_river
    cr = creek.ravel()
    rec = ctx["recv"].ravel()
    a = A.ravel()
    width = np.clip(w["creek_width"][0] * a ** w["creek_width"][1], w["creek_width"][2], w["creek_width"][3])
    depth = np.maximum(w["creek_depth"][0] + w["creek_depth"][1] * a ** w["creek_depth"][2], w["min_depth_m"])
    lv = h.ravel() - depth
    cells = np.flatnonzero(cr)
    order = cells[np.argsort(ctx["q"].ravel()[cells])]               # upstream first
    for i in order:                                                  # never rising downstream
        j = rec[i]
        if j >= 0 and cr[j]:
            lv[j] = min(lv[j], lv[i])
    term = np.full(cr.shape, np.nan)
    lake_l = ctx["lake_level"].ravel()
    for i in cells:
        j = rec[i]
        if j < 0 or cr[j]:
            continue
        if ctx["ocean"].ravel()[j]:
            term[i] = 0.0
        elif ctx["lake"].ravel()[j]:
            term[i] = lake_l[j]
        elif near_river.ravel()[j]:
            term[i] = rlev.ravel()[j]
        else:
            term[i] = lv[i]
    for i in order[::-1]:                                            # downstream first: not below what it runs into
        j = rec[i]
        if j >= 0 and cr[j]:
            lv[i] = max(lv[i], lv[j])
        elif np.isfinite(term[i]):
            lv[i] = max(lv[i], term[i])
    # chains of cells from each head down to a junction or the end
    donors = np.zeros(cr.shape, bool)
    jj = rec[cells]
    donors[jj[jj >= 0][cr[jj[jj >= 0]]]] = True
    heads = cells[~donors[cells]]
    seen = np.zeros(cr.shape, bool)
    out = []
    xc, zc = XX.ravel(), ZZ.ravel()
    oc, hr = ctx["ocean"].ravel(), h.ravel()
    live = V[V[:, 8] < 0.5] if len(V) else V
    tree = cKDTree(live[:, :2]) if len(live) else None
    for hd in heads[np.argsort(-a[heads])]:
        chain = [hd]
        seen[hd] = True
        j = rec[hd]
        while j >= 0 and cr[j] and not seen[j]:
            chain.append(j)
            seen[j] = True
            j = rec[j]
        c = np.array(chain)
        hc = head_clear.ravel()[c]
        if hc[0]:                                                    # no creek head right by a river: no stub
            k0 = int(np.argmin(hc)) if not hc.all() else len(c)
            c = c[k0:]
            if len(c) < 2:
                continue
        P = np.c_[xc[c], zc[c], width[c] / 2, depth[c], lv[c]]
        tail = np.zeros((0, 5))
        if j >= 0 and cr[j]:                                         # a junction with a creek drawn before:
            # end on its line as drawn (it wanders), at its own width: the receiving creek's width here would swell
            # the tail into a round bulb where the two lines do not quite meet
            tail = np.c_[xc[j], zc[j], P[-1, 2], P[-1, 3], lv[j]]
            if out:
                D = np.concatenate(out)
                k = int(np.argmin((D[:, 0] - xc[j]) ** 2 + (D[:, 1] - zc[j]) ** 2))
                if (D[k, 0] - xc[j]) ** 2 + (D[k, 1] - zc[j]) ** 2 < 24 ** 2:
                    tail = np.r_[tail, [[D[k, 0], D[k, 1], P[-1, 2], P[-1, 3], min(lv[j], D[k, 4])]]]
        elif j >= 0 and oc[j]:
            tail = _sea_tail(j, P[-1], ctx, w, hr, oc, xc, zc)
        elif j >= 0 and ctx["lake"].ravel()[j]:
            tail = np.c_[xc[j], zc[j], P[-1, 2], P[-1, 3], lake_l[j]]
        elif j >= 0 and near_river.ravel()[j] and tree is not None:
            # run on into the river: end on its nearest centre-line point, at its level, so the water joins
            _, k = tree.query([xc[j], zc[j]])
            tail = np.r_[[[xc[j], zc[j], P[-1, 2], P[-1, 3], max(min(P[-1, 4], lv[c[-1]]), live[k, 4])]],
                         [[live[k, 0], live[k, 1], P[-1, 2], P[-1, 3], live[k, 4]]]]
        Pt = _wander(np.vstack([P, tail]), len(P), w, float(A.ravel()[c].max()), h, ctx)
        if Pt is not None:
            out.append(_with_flow(Pt, 0.0))
    return np.concatenate(out) if out else np.zeros((0, NCOL))


def _sea_tail(j, last, ctx, w, hr, oc, xc, zc):
    """A creek reaching the sea over a flat: carry it on down the 8 m sea floor until the water is really there,
    widening seaward like a tidal creek (a few metres at the marsh edge, 10 m or more at low water)."""
    ny, nx = ctx["h"].shape
    path = [j]
    for _ in range(w["sea_tail_max_cells"]):
        if hr[path[-1]] < -w["sea_tail_depth_m"]:
            break
        r, c = divmod(path[-1], nx)
        nb = [(rr * nx + cc) for rr in (r - 1, r, r + 1) for cc in (c - 1, c, c + 1)
              if 0 <= rr < ny and 0 <= cc < nx and (rr, cc) != (r, c) and oc[rr * nx + cc] and rr * nx + cc not in path]
        if not nb:
            break
        k = min(nb, key=lambda q: hr[q])
        if hr[k] > hr[path[-1]] + 0.05:
            break
        path.append(k)
    p = np.array(path)
    f = np.linspace(0, 1, len(p) + 1)[1:]
    b0 = last[2]
    b1 = max(w["sea_tail_width_m"] / 2, 2 * b0)
    return np.c_[xc[p], zc[p], b0 + (b1 - b0) * f, np.maximum(last[3], w["sea_tail_depth_m"] * f), np.zeros(len(p))]


def _wander(P, n_own, w, area, h, ctx):
    """Smooth a chain of 8 m cell centres into a creek line that wanders irregularly. On flat ground the 8 m flow
    zigzags in a regular pattern, so the line is first smoothed hard and then given its own irregular bends, keyed on
    the world position of its head; on slopes it stays in the valley bottom. The ends never move."""
    if len(P) < 2:
        return None
    x0, z0 = P[0, 0], P[0, 1]
    run = np.hypot(P[-1, 0] - x0, P[-1, 1] - z0) + 1
    fall = max(P[0, 4] - P[-1, 4], 0)
    flat = fall / run < w["creek_flat_slope"]
    win = w["creek_smooth_cells"][0 if flat else 1]
    Q = P.copy()
    if len(Q) > win and win > 1:
        for k in (0, 1):
            sm = ndi.uniform_filter1d(Q[:, k], win, mode="nearest")
            Q[1:-1, k] = sm[1:-1]
    for _ in range(3):                                               # Chaikin: round the corners, keep the ends
        if len(Q) < 3:
            break
        R = np.empty((2 * (len(Q) - 1), 5))
        R[0::2] = 0.75 * Q[:-1] + 0.25 * Q[1:]
        R[1::2] = 0.25 * Q[:-1] + 0.75 * Q[1:]
        Q = np.vstack([Q[:1], R, Q[-1:]])
    seg = np.hypot(np.diff(Q[:, 0]), np.diff(Q[:, 1]))
    s = np.r_[0, np.cumsum(seg)]
    if s[-1] < 1:
        return None
    t = np.arange(0, s[-1], 1.0)
    D = np.stack([np.interp(t, s, Q[:, k]) for k in range(5)], 1)
    # the head narrows to a point over a few widths, as a gully or a marsh creek does, instead of ending square
    hb = max(2 * float(D[0, 2]), 1.5)
    tt = np.clip(t / max(w["creek_head_taper"] * hb, w["creek_head_taper_m"]), 0, 1)
    D[:, 2] = np.maximum(D[:, 2] * (0.35 + 0.65 * tt * tt * (3 - 2 * tt)), 0.6)
    # irregular bends: two octaves of random knots along the line, keyed on the head's position
    rng = np.random.default_rng(_seed(f"creek_{int(x0)}_{int(z0)}"))
    b = float(np.median(D[:, 2]))
    amp = w["creek_wander"][0 if flat else 1] * max(2 * b, 2.0)
    if fall / run < w["creek_wander_min_slope"]:                    # not on steep step-pool creeks: they keep to the
        amp = max(amp, w["creek_wander_min_m"][0 if flat else 1])    # gully, and a wander there strands pools
    off = np.zeros(len(t))
    for lam, g in ((max(w["creek_wander_wl"] * 2 * b, 24.0), 1.0), (max(w["creek_wander_wl"] * b, 10.0), 0.45)):
        kn = np.arange(-1, t[-1] / lam + 3) * lam + rng.uniform(0, lam)
        val = rng.uniform(-1, 1, len(kn))
        off += g * np.interp(t, kn, val)
    end = np.clip(np.minimum(t, t[-1] - t) / max(3 * amp, 8.0), 0, 1)
    off *= amp * end * end * (3 - 2 * end)
    dx, dz = np.gradient(D[:, 0]), np.gradient(D[:, 1])
    ds = np.maximum(np.hypot(dx, dz), 1e-6)
    D[:, 0] += -dz / ds * off
    D[:, 1] += dx / ds * off
    return D


def _surface_inputs(ctx, cfg, paths, log):
    """Ground-kind weights, plant-group weights, canopy, outcrop, soil and regolith depth, coast class and seagrass,
    on the 8 m crop grid: from the 8 m surface maps when given (paths['fine']), else from the 64 m chain."""
    ny, nx = ctx["h"].shape
    x0, z0 = ctx["x0"], ctx["z0"]
    S = np.load(paths["soil"], allow_pickle=True)
    r0, c0, r1, c1 = _sub64(S, x0, z0, ny, nx)
    sub = {"x0": float(S["x0"]) + c0 * 64, "z0": float(S["z0"]) + r0 * 64}
    snames = [str(n) for n in S["class_names"]]
    ctx["regolith_m"] = _resample64(S["regolith_m"][r0:r1, c0:c1], sub, x0, z0, ny, nx)
    F = np.load(paths["fine"], allow_pickle=True) if paths.get("fine") else None
    if F is not None:
        fx0, fz0 = int(F["x0"]), int(F["z0"])
        fc, fr = (x0 - fx0) // 8, (z0 - fz0) // 8
        fsl = np.s_[fr:fr + ny, fc:fc + nx]
        if fc < 0 or fr < 0 or fc + nx > F["h"].shape[1] or fr + ny > F["h"].shape[0]:
            raise ValueError("the 8 m surface maps do not cover the box, ring and halo")
        shares = F["soil_shares"][(slice(None),) + fsl].astype(np.float32) / 250
        snames = [str(n) for n in F["soil_names"]]
        ctx["soil_m"] = F["soil_m"][fsl].astype(np.float32)
        ctx["outcrop"] = F["outcrop"][fsl].astype(np.float32) / 100
        vnames = [str(n) for n in F["names"]]
        mix = F["mix"][(slice(None),) + fsl].astype(np.float32) / 250
        ctx["canopy"] = np.nan_to_num(F["canopy"][fsl].astype(np.float32))
        ctx["surface_source"] = f"8 m maps {paths['fine']}"
        del F
    else:
        shares = _resample64(S["shares"][:, r0:r1, c0:c1].astype(np.float32) / 250, sub, x0, z0, ny, nx)
        ctx["soil_m"] = _resample64(S["soil_m"][r0:r1, c0:c1], sub, x0, z0, ny, nx)
        ctx["outcrop"] = _resample64(S["outcrop"][r0:r1, c0:c1].astype(np.float32) / 100, sub, x0, z0, ny, nx)
        Vg = np.load(paths["veg"], allow_pickle=True)
        vnames = [str(n) for n in Vg["names"]]
        H, W = (int(v) for v in Vg["shape"])
        idx = np.full(H * W, -1, np.int64)
        idx[Vg["flat"]] = np.arange(Vg["flat"].size)
        ii = idx.reshape(H, W)[r0:r1, c0:c1]
        mixall = Vg["mix"]
        mix64 = np.where(ii[None] >= 0, mixall[:, np.maximum(ii, 0)], 0).astype(np.float32) / 250
        can64 = np.where(ii >= 0, Vg["canopy"][np.maximum(ii, 0)], 0).astype(np.float32)
        mix = _resample64(mix64, sub, x0, z0, ny, nx)
        ctx["canopy"] = _resample64(np.nan_to_num(can64), sub, x0, z0, ny, nx)
        ctx["surface_source"] = f"64 m maps {paths['soil']}, {paths['veg']}"
        del mixall, Vg
    kinds = np.zeros((len(KINDS), ny, nx), np.float32)
    for k, n in enumerate(KINDS):
        for c in cfg["ground"]["kinds"][n]:
            if c in snames:
                kinds[k] += shares[snames.index(c)]
    ctx["kinds"] = kinds
    groups = np.zeros((len(GROUPS), ny, nx), np.float32)
    for g, n in enumerate(GROUPS):
        for c in cfg["veg_groups"][n]:
            if c in vnames:
                groups[g] += mix[vnames.index(c)]
    ctx["groups"] = groups
    ctx["seagrass"] = sum(mix[vnames.index(c)] for c in cfg["veg_groups"]["seagrass"] if c in vnames).astype(np.float32)
    # coast: class of the nearest 64 m shore cell, beach width
    C = np.load(paths["coast"], allow_pickle=True)
    shore = C["shore"][r0:r1, c0:c1]
    dom = C["dominant"][r0:r1, c0:c1]
    if shore.any():
        _, (ir, ic) = ndi.distance_transform_edt(~shore, return_indices=True)
        cls = dom[ir, ic]
    else:
        cls = np.full(shore.shape, 255, np.uint8)
    ctx["coast"] = _resample64(cls, sub, x0, z0, ny, nx, order=0).astype(np.uint8)
    ctx["coast_names"] = [str(n) for n in C["class_names"]]
    bw = C["beach_width_m"][r0:r1, c0:c1].astype(np.float32)
    ctx["beach_w"] = _resample64(np.nan_to_num(bw), sub, x0, z0, ny, nx)
    ctx["tide_range"] = float(np.nanmax(C["tide_range_spring"][r0:r1, c0:c1]))
    log(f"surface inputs: {ctx['surface_source']}")


def coast8_creeks(C, box):
    """The coast pass's tidal creek lines (x, z, half width, depth, level, line id) inside box, as channel points."""
    out = []
    for i in np.unique(C[:, 5]):
        P = C[C[:, 5] == i, :5].astype(np.float64)
        P = P[(P[:, 0] > box[0]) & (P[:, 0] < box[2]) & (P[:, 1] > box[1]) & (P[:, 1] < box[3])]
        if len(P) >= 3:
            out.append(_with_flow(P, 0.0, None).astype(np.float32))
    return out


def coast8_masks(coast8, up, jit, sc):
    """Where each shore band may lie, from the 8 m coast pass's classes (sim/coast_fine.py), at 1 m: the wave-washed
    band only on its beaches and shingle, boulders only on its cliffs, platforms and boulder shores, mud and marsh only
    on its flats and marsh. Each class is read on to 1 m with the jittered nearest cell and widened by
    `shore.coast8_reach_m`, so the 8 m cells set where a band may be and the writer's own 1 m rule (heights, distance to
    tidal water, edge noise) sets its shape: no 8 m polygon edge survives. `known`: within reach of any class."""
    cls, names = coast8
    pad = list(names) + ["none"] * (256 - len(names))
    cn = np.array(pad)[up.near(cls, jit)]
    r = int(sc.get("coast8_reach_m", 6))
    grow = lambda m: ndi.binary_dilation(m, iterations=r) if r > 0 else m
    return {"wave": grow(np.isin(cn, ["sand_beach", "shingle", "skerry"])),
            "foot": grow(np.isin(cn, ["cliff_hard", "cliff_soft", "platform", "boulder", "rock_shore"])),
            "tidal": grow(np.isin(cn, ["tidal_flat", "salt_marsh", "mangrove"])),
            "flat": grow(cn == "tidal_flat"), "marsh": grow(np.isin(cn, ["salt_marsh", "mangrove"])),
            "known": grow(cn != "none")}


def detached_water(wtop, top, min_keep=0, allowed=None):
    """Water bodies (8-connected, wtop > top) that are not joined to the main one (the largest: the sea, its rivers and
    creeks) and do not touch the array edge (where they may join outside). Bodies mostly over `allowed` (a mask: the
    beds of old cut-off loops, drawn detached on purpose) are left out. Returns a list of (size, label mask slice
    bounds, min level, max level), largest first."""
    wet = wtop > top
    lab, n = ndi.label(wet, structure=np.ones((3, 3), bool))
    if n == 0:
        return []
    size = np.bincount(lab.ravel(), minlength=n + 1)
    size[0] = 0
    main = int(size.argmax())
    edge = np.unique(np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]])
    out = []
    for i, s in enumerate(ndi.find_objects(lab), 1):
        if i == main or i in edge or size[i] < min_keep:
            continue
        lv = wtop[s][lab[s] == i]
        if allowed is not None and allowed[s][lab[s] == i].mean() > 0.5:
            continue
        out.append((int(size[i]), (s[0].start, s[0].stop, s[1].start, s[1].stop), int(lv.min()), int(lv.max())))
    return sorted(out, reverse=True)


def _breach(top, wtop, oxbow, lake, reach, reach_sea=None):
    """Water left a few blocks short of the network (a creek stopped by a sliver of ground, a pool by the shore) is
    joined to the nearest water of the network by a notch two blocks wide at the lower of the two levels. The network
    is every body touching the window edge. Old loops and lakes are left alone. Changes top and wtop in place and
    returns the notch blocks."""
    wet = wtop > top
    lab, n = ndi.label(wet, structure=np.ones((3, 3), bool))
    notch = np.zeros(top.shape, bool)
    if n == 0:
        return notch
    edge = np.zeros(n + 1, bool)
    edge[np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]]] = True
    edge[0] = False
    net = edge[lab]
    if not net.any():
        return notch
    dist, (ir, ic) = ndi.distance_transform_edt(~net, return_indices=True)
    keep = np.zeros(n + 1, bool)
    keep[lab[oxbow | lake]] = True
    for i, sl in enumerate(ndi.find_objects(lab), 1):
        if sl is None or edge[i] or keep[i]:
            continue
        m = lab[sl] == i
        d = np.where(m, dist[sl], np.inf)
        k = np.unravel_index(int(np.argmin(d)), d.shape)
        tail = reach_sea is not None and int(wtop[sl][m].min()) <= WATER_TOP     # a creek already down to sea level
        if d[k] > (reach_sea if tail else reach):
            continue
        r0, c0 = k[0] + sl[0].start, k[1] + sl[1].start
        r1, c1 = ir[r0, c0], ic[r0, c0]
        lev = min(int(wtop[r1, c1]), int(wtop[lab == i].min()))
        steps = int(max(abs(r1 - r0), abs(c1 - c0))) + 1
        rr = np.rint(np.linspace(r0, r1, steps)).astype(int)
        cc = np.rint(np.linspace(c0, c1, steps)).astype(int)
        line = np.zeros(top.shape, bool)
        line[rr, cc] = True
        line = ndi.binary_dilation(line, np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]], bool)) & ~wet
        top[line] = np.minimum(top[line], lev - 1)
        wtop[line] = lev
        notch |= line
    return notch


# ---------------------------------------------------------------------------------------------- one region's ground
def beach_strip(ok, seadist, fxw, slope, n1, shingle_over_sand, sc, allow=None):
    """The beach strip along open water (PROPOSAL), as on the fetch-limited shores of Puget Sound and Saanich Inlet.
    ok: ground that may carry it (dry, not rock, low enough); seadist: blocks from open water; fxw: fetch exposure of
    the nearest water; slope: shore slope (degrees, ground above sea level); n1: edge noise (about -2 to 2);
    shingle_over_sand: the 8 m maps' shingle minus sand share; allow: optional mask from a coast pass (where a beach
    may be). Width 3 to 15 blocks, wider with exposure, narrower on steeper ground, ragged; none below the first
    fetch; gravel at low exposure grading to sand at high. Returns (strip, gravelly, width)."""
    f0, f1 = sc["fetch_beach"]
    efr = np.clip((fxw - f0) / (f1 - f0), 0, 1)
    bw0, bw1 = sc["beach_m"]
    s0, s1 = sc["beach_slope_deg"]
    sfac = np.clip(1 - (slope - s0) / (s1 - s0), 0.3, 1)
    width = np.clip((bw0 + (bw1 - bw0) * efr) * sfac + sc["beach_ragged_blocks"] * n1, bw0, bw1)
    strip = ok & (seadist <= width) & (fxw >= f0 + 0.01 * n1)
    if allow is not None:
        strip &= allow
    gravelly = (1 - efr) + sc["beach_8m_pull"] * shingle_over_sand + 0.12 * n1 > 0.5
    return strip, gravelly, width


def ring_weight(cfg, X, Z):
    bx0, bz0, bx1, bz1 = box_blocks(cfg)
    ddx = np.maximum(np.maximum(bx0 - X, X - bx1), 0)
    ddz = np.maximum(np.maximum(bz0 - Z, Z - bz1), 0)
    t = np.clip(np.hypot(ddx, ddz) / cfg["box"]["ring_band_m"], 0, 1)
    return t * t * t * (t * (t * 6 - 15) + 10)


def _channel(points, X, Z, reach, k=8):
    """Nearest channel geometry for blocks (flat X, Z): inside mask, distance beyond the edge, level, depth, depth share."""
    n = X.size
    res = {"inside": np.zeros(n, bool), "edge": np.full(n, np.inf), "level": np.zeros(n), "depth": np.zeros(n),
           "frac": np.zeros(n), "b": np.zeros(n), "lat": np.zeros(n), "slope": np.zeros(n), "kind": np.zeros(n),
           "kappa": np.zeros(n), "mouth": np.zeros(n)}
    if len(points) == 0:
        return res
    sel = (points[:, 0] > X.min() - reach) & (points[:, 0] < X.max() + reach) & \
          (points[:, 1] > Z.min() - reach) & (points[:, 1] < Z.max() + reach)
    P = points[sel]
    if len(P) == 0:
        return res
    kk = min(k, len(P))
    d, j = cKDTree(P[:, :2]).query(np.c_[X, Z], k=kk, distance_upper_bound=reach)
    if kk == 1:
        d, j = d[:, None], j[:, None]
    ok = np.isfinite(d)
    jj = np.where(ok, j, 0)
    b = np.where(ok, P[jj, 2], 0)
    ins = ok & (d < b)
    best = np.where(ins, b, -1).argmax(1)                       # inside: the widest channel there
    edge = np.where(ok, d - b, np.inf).min(1)
    near = np.where(ok, d - b, np.inf).argmin(1)
    pick_ = np.where(ins.any(1), best, near)
    r = np.arange(n)
    jp = jj[r, pick_]
    res["inside"] = ins.any(1)
    res["edge"] = edge
    res["level"] = P[jp, 4]
    res["depth"] = P[jp, 3]
    res["b"] = P[jp, 2]
    if P.shape[1] >= NCOL:
        res["lat"] = (X - P[jp, 0]) * -P[jp, 7] + (Z - P[jp, 1]) * P[jp, 6]    # signed distance across the flow
        res["slope"] = P[jp, 5]
        res["kind"] = P[jp, 8]
        res["kappa"] = P[jp, 9]
        res["mouth"] = P[jp, 10]
    res["frac"] = np.where(res["inside"], np.sqrt(np.clip(1 - (d[r, pick_] / np.maximum(b[r, pick_], 1e-6)) ** 2, 0, 1)), 0)
    return res


def ground(ctx, cfg, rx, rz):
    """Every per-column field of region (rx, rz) at 1 m: heights, water, surface, plants, soil. Core 512 x 512."""
    H = cfg["box"]["halo"]
    n = 512 + 2 * H
    x0, z0 = rx * 512 - H, rz * 512 - H
    up = Up(ctx, x0, z0, n)
    Xc = x0 + np.arange(n) + 0.5
    Zc = z0 + np.arange(n) + 0.5
    XX, ZZ = np.meshgrid(Xc, Zc)
    sq = seafloor.load()
    w_ring = ring_weight(cfg, XX, ZZ)
    gfloor = cfg["box"]["generator_floor_y"] - WATER_TOP

    e8 = up.smooth(ctx["h"])
    gy, gx = np.gradient(e8)
    slope8 = np.degrees(np.arctan(np.hypot(gx, gy)))
    ocean_up = up.lin(ctx["ocean"].astype(np.float32)) > 0.5
    lake_up = up.lin(ctx["lake"].astype(np.float32)) > 0.5
    lake_lv = up.near(ctx["lake_level"])
    sed = np.maximum(up.lin(ctx["sed"]), 0)
    jit = (fbm(x0, z0, n, _seed("unit_jx"), [24, 8]) * 5, fbm(x0, z0, n, _seed("unit_jz"), [24, 8]) * 5)
    unit = up.near(ctx["units"], jit).astype(np.int16)
    rivcls = up.near(ctx["rivcls"], jit)
    coast = up.near(ctx["coast"], jit)
    beach_w = np.clip(up.lin(ctx["beach_w"]), 0, 60)
    canopy = np.clip(up.lin(ctx["canopy"]), 0, 1)
    seagrass = np.clip(up.lin(ctx["seagrass"]), 0, 1)
    soil_m = np.clip(up.lin(ctx["soil_m"]), 0, cfg["columns"]["soil_max_m"])
    reg_m = np.clip(up.lin(ctx["regolith_m"]) - soil_m, 0, cfg["columns"]["regolith_max_m"])
    outcrop = np.clip(up.lin(ctx["outcrop"]), 0, 1)
    kw = np.stack([np.clip(up.lin(k), 0, None) for k in ctx["kinds"]])
    gw = np.stack([np.clip(up.lin(g), 0, None) for g in ctx["groups"]])

    # ---- ground kind: rock, then scree, then the soil kinds
    gc = cfg["ground"]
    p_rock = np.clip(np.maximum(kw[0], outcrop) + gc["rock_per_deg"] * np.maximum(slope8 - gc["rock_slope_deg"], 0), 0, 1)
    s0, s1 = gc["scree_slope_deg"]
    p_scree = np.clip(kw[1] + 0.35 * np.clip((slope8 - s0) / (s1 - s0), 0, 1) * (p_rock > 0.05), 0, 1) * (1 - p_rock)
    alluv_hint = ((sed > 2) & (slope8 < gc["alluvium_slope_deg"])) | np.isin(rivcls, [2, 4, 5, 6, 8])
    soil_w = kw[2:].copy()
    sdist8 = up.lin(ctx["sea_dist"])
    inland = (sdist8 > gc["shore_kinds_m"]) | (e8 > 8) | (slope8 > 12)
    # sand and shingle only within reach of the waves: the 8 m soil map paints beach sand across the low plain
    # inland (a fault of the 8 m soil step, to be fixed there); here it becomes floodplain ground
    unwashed = (sdist8 > cfg["shore"]["beach_kind_m"]) | (e8 > cfg["shore"]["beach_kind_top_m"])
    for k in (0, 1, 2):                                                # beach, shingle, mud only near the sea
        gone = inland | (unwashed if k < 2 else False)
        soil_w[3] += np.where(gone, soil_w[k], 0)
        soil_w[k] = np.where(gone, 0, soil_w[k])
    soil_w[3] += 0.8 * alluv_hint                                      # alluvium
    soil_w = soil_w / np.maximum(soil_w.sum(0), 1e-6) * (1 - p_rock - p_scree)
    wts = [p_rock, p_scree] + list(soil_w)
    us = [uniform(x0, z0, n, f"kind_{k}", [40, 14, 5]) for k in KINDS]
    kind = pick(wts, us)

    # ---- fine detail, sized by ground kind
    dc = cfg["detail"]
    amp = np.array([dc["amp"][k] for k in KINDS])[kind]
    amp = np.where(e8 < 0, dc["amp"]["sea"], amp)
    amp *= np.clip(np.abs(e8) / dc["shore_calm_m"], 0, 1) * 0.8 + 0.2
    det = fbm(x0, z0, n, _seed("tile_detail"), dc["wavelengths"], dc["gain"])

    # ---- channels
    flat = lambda a: a.ravel()
    wc = cfg["water"]
    reach = float(max(ctx["rivers"][:, 2].max(initial=1), ctx["creeks"][:, 2].max(initial=1))) + wc["bank_m"] + 8
    rv = _channel(ctx["rivers"], flat(XX), flat(ZZ), reach)
    ck = _channel(ctx["creeks"], flat(XX), flat(ZZ), reach)
    use_r = rv["inside"] | (~ck["inside"] & (rv["edge"] <= ck["edge"]))
    G = {k: np.where(use_r, rv[k], ck[k]).reshape(n, n) for k in ("level", "depth", "frac", "b", "lat", "slope", "kind",
                                                                   "mouth")}
    chan = (rv["inside"] | ck["inside"]).reshape(n, n)
    edge = np.minimum(rv["edge"], ck["edge"]).reshape(n, n)
    is_river = use_r.reshape(n, n)
    calm = np.clip((edge - wc["bank_m"]) / dc["channel_calm_m"], 0, 1)
    amp *= calm
    amp *= 1 - w_ring
    e = e8 + det * amp
    # break the one-block contour lines on smooth slopes: a little short-wave roughness on land well above the sea, so
    # each step's edge wanders a few blocks instead of tracing the contour (the step faces are what show as stripes)
    if dc.get("step_break_m", 0) > 0:
        e = e + dc["step_break_m"] * fbm(x0, z0, n, _seed("step_break"), dc["step_break_wl_m"]) * calm * (1 - w_ring) * \
            np.clip((e8 - 3) / 5, 0, 1) * np.clip((slope8 - 2) / 6, 0, 1)

    # ---- the ring: sink smoothly to the generated sea floor
    g8 = seafloor.game_elevation(e8, sq)
    off = w_ring * (g8 - gfloor)
    g = seafloor.game_elevation(e, sq) - off
    lev = G["level"] - off
    bed = np.minimum(g, lev - G["depth"] * np.maximum(G["frac"], 0.35))
    g = np.where(chan, bed, g)
    top = np.rint(WATER_TOP + g).astype(np.int32)
    # Minecraft water is level by the block, so a river is pools and one-block steps. Where the step falls is moved
    # along the river by a slant and a bow across the channel and a little noise, all in metres of river, so riffle
    # fronts lie oblique and curved and irregular, as on a gravel-bed river, and never close into rings.
    bb = np.maximum(G["b"], 1.0)
    u = np.clip(G["lat"] / bb, -1.2, 1.2)
    sf = np.tanh(1.5 * fbm(x0, z0, n, _seed("riffle_slant"), [wc["riffle_wl_m"], wc["riffle_wl_m"] / 3]))
    slant = wc["riffle_skew"] * np.sign(sf) * (wc["riffle_skew_min"] + (1 - wc["riffle_skew_min"]) * np.abs(sf))
    bow = wc["riffle_bow"] * np.tanh(fbm(x0, z0, n, _seed("riffle_bow"), [wc["riffle_wl_m"] * 1.5]))
    shift = G["lat"] * slant + bow * bb * u * u + wc["riffle_rag"] * bb * fbm(x0, z0, n, _seed("riffle_rag"), [12, 5])
    lev_q = lev + np.where(G["kind"] < 0.5, np.clip(G["slope"], 0, 0.2) * shift, 0)
    yw_ch = np.rint(WATER_TOP + lev_q).astype(np.int32)
    top = np.where(chan, np.minimum(top, yw_ch - 1), top)

    # an old cut-off loop (PROPOSAL) lies in the scar of its old channel, its water at the river's level: on the outside
    # of the loop the old cut bank stands as one steep vegetated scarp, on the inside the old point bar rises gently
    # (Snohomish and Nooksack cut-offs; the scar's depth is that of the ground above the river, here up to 6 m)
    oxp = ctx["rivers"][ctx["rivers"][:, 8] > 0.5]
    ox_in = np.zeros((n, n), bool)
    oxe = np.full((n, n), np.inf)
    if len(oxp):
        ox = _channel(oxp, flat(XX), flat(ZZ), float(oxp[:, 2].max()) + 2 * wc["oxbow_ramp_m"] + wc["oxbow_plug_m"][1])
        oxe = ox["edge"].reshape(n, n)
        ox_in = (ox["lat"] * ox["kappa"]).reshape(n, n) > 0
        live_far = np.where(rv["kind"] < 0.5, rv["edge"], np.inf).reshape(n, n) > wc["bank_m"] + 3
        yox = np.rint(WATER_TOP + ox["level"].reshape(n, n) - off).astype(np.int32)
        oxe_f = np.where(np.isfinite(oxe), oxe, 1e9)
        rise = np.where(ox_in, np.floor(oxe_f * wc["oxbow_ramp_rise_m"] / wc["oxbow_ramp_m"]),
                        np.ceil(oxe_f * wc["oxbow_scarp_grade"]))
        reach = np.where(ox_in, wc["oxbow_ramp_m"], wc["oxbow_ramp_rise_m"] / wc["oxbow_scarp_grade"] + 2)
        # never under the bank of another stream (a creek beside the scar keeps its banks)
        live_far &= ~((G["kind"].reshape(n, n) < 0.5) & (edge < wc["bank_m"] + 3))
        gr = ~chan & (oxe_f <= reach) & live_far
        top = np.where(gr, np.maximum(np.minimum(top, yox + rise.astype(np.int32)), yox), top)
        # the silted ends: the old channel filled to a block over the water, the ground round them graded the same way
        om_ = ctx["oxbow_marsh"]
        pl = om_[om_[:, 3] > 0]
        if len(pl):
            dpl, jpl = cKDTree(pl[:, :2]).query(np.c_[flat(XX), flat(ZZ)], distance_upper_bound=wc["oxbow_ramp_m"] + 40)
            ep = (np.where(np.isfinite(dpl), dpl, 1e9) - pl[np.minimum(jpl, len(pl) - 1), 4]).reshape(n, n)
            ylo = yox
            ok_p = ~chan & live_far & (ep <= wc["oxbow_ramp_m"]) & np.isfinite(oxe)
            capp = ylo + 1 + np.floor(np.maximum(ep, 0) * wc["oxbow_ramp_rise_m"] / wc["oxbow_ramp_m"]).astype(np.int32)
            top = np.where(ok_p, np.maximum(np.minimum(top, capp), ylo + 1), top)

    # banks hold the water (at least level with it, or bank_rise_blocks above), except where the channel meets the sea.
    # Inside another channel there is no bank: creeks run open into their river.
    bank = ~chan & (edge < wc["bank_m"] + 0.05 * G["b"]) & (yw_ch > WATER_TOP) & ~lake_up
    top = np.where(bank, np.maximum(top, yw_ch + wc.get("bank_rise_blocks", 0)), top)

    # ---- water
    wtop = top.copy()
    chw = chan & (yw_ch > WATER_TOP)
    wtop[chw] = yw_ch[chw]
    lk = lake_up & ~chan
    yl = np.rint(WATER_TOP + np.nan_to_num(lake_lv, nan=-999) - off).astype(np.int32)
    if lk.any():
        rim = ndi.binary_dilation(lk, iterations=2) & ~lk & ~chan
        ylr = ndi.grey_dilation(np.where(lk, yl, -9999), size=5)
        top = np.where(rim & (top < ylr), ylr, top)
        lkw = lk & (top < yl)
        wtop[lkw] = yl[lkw]
    else:
        lkw = lk
    low = (top < WATER_TOP) & ~chw & ~lkw
    seeds = low & (ocean_up | (w_ring > 0) | (chan & (yw_ch <= WATER_TOP)))
    lab, nlab = ndi.label(low)
    size = np.bincount(lab.ravel(), minlength=nlab + 1)
    border = np.zeros(nlab + 1, bool)
    border[np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]]] = True
    chan_sea = np.zeros(nlab + 1, bool)
    chan_sea[lab[low & chan & (yw_ch <= WATER_TOP)]] = True
    seeded = np.zeros(nlab + 1, bool)
    seeded[lab[seeds]] = True
    ok = seeded & (border | chan_sea | (size >= wc["sea_pocket_min_blocks"]))
    ok[0] = False
    sea = ok[lab] & low
    top = np.where(low & ~sea, WATER_TOP, top)                       # closed hollows below the sea: filled to y 62
    wtop[sea] = WATER_TOP
    notch = _breach(top, wtop, (G["kind"] > 0.5) & chan, lkw, wc["breach_max_m"], wc["breach_sea_m"])
    chw = chw | notch
    water = wtop > top

    # riffles: below each one-block drop, flowing water spreads like vanilla water
    flow = np.zeros((n, n), np.int8)
    ywc = np.where(chw, wtop, -10 ** 6)
    for t in range(1, wc["lip_blocks"] + 1):
        Mt = ndi.maximum_filter(ywc, size=2 * t + 1)
        f = chw & (flow == 0) & (Mt >= wtop + 1)
        flow[f] = t
    # the thin flowing layer below a step stands one block over the still water: the bank beside it must hold it
    fl_top = ndi.grey_dilation(np.where(flow > 0, wtop + 1, -10 ** 6), footprint=np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]], bool))
    hold = ~water & (top < fl_top)
    top[hold] = fl_top[hold]
    wtop[hold] = top[hold]

    # ---- surface style
    gy2, gx2 = np.gradient(np.maximum(top, wtop).astype(np.float64))     # a bank above water is not a rock face
    slope1 = np.degrees(np.arctan(np.hypot(gx2, gy2)))
    kind = np.where(~water & ~chan & (slope1 > gc["bare_face_deg"]), 0, kind)
    gwn = gw / np.maximum(gw.sum(0), 1e-6)
    usg = [uniform(x0, z0, n, f"group_{k}", [60, 20, 7]) for k in GROUPS]
    group = pick(list(gwn), usg)
    group = np.where(gw.sum(0) < 0.05, GROUPS.index("open"), group)
    glade = uniform(x0, z0, n, "glade", [48, 18, 6]) < (1 - canopy)
    seadist = ndi.distance_transform_edt(~sea)
    landdist = ndi.distance_transform_edt(sea)                        # from each sea block to the nearest dry block
    style = np.full((n, n), "", object)
    gname = np.array(GROUPS)[group]
    for gname_, st in (("conifer", "conifer"), ("broadleaf", "broadleaf"), ("riparian", "riparian"), ("wet", "wet"),
                       ("open", "open"), ("heath", "heath"), ("dune", "backshore"), ("snow", "snow")):
        style[gname == gname_] = st
    style[(np.isin(gname, ["conifer", "broadleaf", "riparian"])) & glade] = "glade"
    knm = np.array(KINDS)[kind]
    style[knm == "alluvium"] = np.where(np.isin(style[knm == "alluvium"], ["broadleaf", "conifer"]), "riparian",
                                        style[knm == "alluvium"])
    for k, st in (("rock", "rock"), ("scree", "scree"), ("beach", "beach"), ("shingle", "shingle"), ("mud", "mud"),
                  ("wet", "wet"), ("stony", "stony")):
        style[knm == k] = st
    # ---- the shore (PROPOSAL): zoned by the tide, the waves and the ground, all at 1 m so no edge follows the 8 m
    # cells, as at the heads of Saanich Inlet (Goldstream), Cowichan Bay and the Nanaimo estuary:
    # - bare mud lowest, next to tidal water (the sea and every channel at sea level), wrapping the creeks;
    # - salt marsh above it, up to a little over spring high water, only where joined to tidal water;
    # - a beach strip of gravel or sand wherever the shore faces open water and no flat or marsh fronts it;
    # - boulders only at the foot of steep or rocky shores.
    # Noise only roughens each band's edge by a few metres; it is never the pattern.
    sc = cfg["shore"]
    half = ctx["tide_range"] / 2
    hw = WATER_TOP + int(np.ceil(half))
    zf = np.clip(g, top - WATER_TOP - 0.5, top - WATER_TOP + 0.5)       # height above mean sea level, not rounded
    open_w = sea & ~chan                                               # open water, not the river or creek mouths
    tidal_w = sea | (chw & (wtop <= WATER_TOP + 1))                    # water the tide reaches
    expo = ndi.uniform_filter(open_w.astype(np.float32), 2 * sc["exposure_radius_m"] + 1, mode="nearest")
    seadist = ndi.distance_transform_edt(~open_w)
    n1 = fbm(x0, z0, n, _seed("shore_edge"), sc["edge_wl_m"])           # about -2 to 2
    dry = ~water & ~chan
    # the shore's own steepness: of the ground above sea level only, so a drop under the water (the 8 m sea floor
    # falling away from a low plain) makes neither a rocky shore nor a narrow beach
    gyl, gxl = np.gradient(up.smooth(np.maximum(ctx["h"], 0)))
    slope_l = np.degrees(np.arctan(np.hypot(gxl, gyl)))
    p_rock_l = np.clip(np.maximum(kw[0], outcrop) + gc["rock_per_deg"] * np.maximum(slope_l - gc["rock_slope_deg"], 0), 0, 1)
    rocky = (slope_l >= sc["boulder_slope_deg"]) | (p_rock_l > sc["boulder_rock_share"])
    sha = np.clip(up.lin(ctx["kinds"][KINDS.index("shingle")]), 0, 1)
    bea = np.clip(up.lin(ctx["kinds"][KINDS.index("beach")]), 0, 1)
    # waves (PROPOSAL): exposure is the fetch over open water (8 m, so seams agree). Where a shore faces open water
    # and no tidal flat fronts it, a beach strip runs along the waterline, as on the fetch-limited shores of Puget
    # Sound and Saanich Inlet: 3 to 15 blocks wide, wider with exposure, narrower on steeper shore ground, ragged;
    # gravel where exposure is low, grading to sand where it is high. Sheltered shores (bay heads) get mud and marsh.
    fx = up.lin(ctx["fetch"])
    sheltered = fx < sc["fetch_mud"] + 0.01 * n1
    # exposure as seen from the land: the fetch at the nearest tidal water (a channel at sea level counts as sheltered)
    tdist, (ti, tj) = ndi.distance_transform_edt(~tidal_w, return_indices=True)
    fxw = np.where(chan[ti, tj], 0.0, fx[ti, tj])
    sheltered_l = fxw < sc["fetch_mud"] + 0.01 * n1
    wave, gravelly, swash = beach_strip(dry & ~rocky & (top <= hw + 2), seadist, fxw, slope_l, n1, sha - bea, sc)
    foot = dry & rocky & (top <= hw) & (seadist <= sc["boulder_m"] + 0.5 * sc["edge_noise_blocks"] * n1) & \
        (slope1 < gc["bare_face_deg"])
    # the tide: low ground joined to tidal water. Mud out to a distance from sheltered tidal water (a bay head, or a
    # creek or river at sea level) that grows as the ground lies lower under neap high water; marsh beyond, up to
    # spring high water. On an exposed shore the tide's flats are behind the beach only along channels; in sheltered
    # water the flat runs to the waterline and there is no beach.
    low = dry & (top <= hw) & ~foot & ~rocky
    lab_, _ = ndi.label(low | tidal_w)
    joined = np.isin(lab_, np.unique(lab_[tidal_w])) & low & (tdist <= sc["tidal_reach_m"])
    if "coast8" in ctx:                                                # the 8 m coast pass says where each band may lie
        m8 = coast8_masks(ctx["coast8"], up, jit, sc)
        wave &= m8["wave"]
        foot &= m8["foot"]
        joined &= m8["tidal"] | ~m8["known"]
    below = np.clip(sc["mhwn_m"] - zf, -1, 1)                           # metres under neap high water
    # up a tidal creek the flat narrows with distance from open water (the tide's silt runs out), as up the sloughs
    # of the Skagit and Snohomish deltas: full width at the shore, mud_taper_min of it mud_taper_m inland
    taper = np.clip(1 - sdist8 / sc["mud_taper_m"], sc["mud_taper_min"], 1)        # 8 m: seams agree
    mud_w = np.maximum(sc["mud_m"] * (1 + below / sc["mud_per_m"]), 0) * taper + sc["edge_noise_blocks"] * n1
    mud = joined & sheltered_l & (tdist <= mud_w)
    if "coast8" in ctx:                                                # mud on the pass's flats, marsh on its marsh
        mud = (mud & (m8["flat"] | ~m8["known"])) | (joined & m8["flat"] & ~m8["marsh"])
    marsh = joined & ~mud & (zf <= half + sc["high_marsh_above_m"])
    wave &= ~((mud | marsh) & sheltered_l)                              # a flat fronting sheltered water: no beach
    mud &= ~wave
    marsh &= ~wave
    style[mud] = "mud"
    style[mud & (ndi.distance_transform_edt(~(chan & water)) <= sc["mud_bank_m"])] = "mud_bank"
    style[marsh] = "marsh"
    # pans: a few bare mud hollows in the middle of the marsh, away from creeks, channels and the upland edge
    inner_m = ndi.distance_transform_edt(marsh) >= sc["pan_clear_m"]
    inner_m &= (tdist >= sc["pan_clear_m"]) & (edge >= sc["pan_clear_m"])
    # each holds a block of standing water (PROPOSAL), as pans do after spring tides (Wash, Dengie, Fraser marshes);
    # outlines are made irregular by a finer noise, and only hollows of pan_blocks are kept
    pu = uniform(x0, z0, n, "marsh_pan", sc["pan_wl_m"]) + sc["pan_rag"] * (uniform(x0, z0, n, "marsh_pan_rag", [4, 2]) - 0.5)
    pan0 = inner_m & (pu > 1 - sc["pan_share"])
    plab, npan = ndi.label(pan0)
    pan = np.zeros((n, n), bool)
    if npan:
        psz = np.bincount(plab.ravel(), minlength=npan + 1)
        ring = ndi.grey_dilation(plab, size=3) * (plab == 0)                # label of the pan each ring block borders
        rtop = ndi.minimum(top, ring, index=np.arange(1, npan + 1))       # the lowest ground round each pan
        okp = np.r_[False, (psz[1:] >= sc["pan_blocks"][0]) & (psz[1:] <= sc["pan_blocks"][1])]
        pan = okp[plab] & pan0
        wl = np.r_[0, np.asarray(rtop, np.int32)][plab]
        top = np.where(pan, np.minimum(top, wl) - 1, top).astype(top.dtype)
        wtop = np.where(pan, wl, wtop).astype(wtop.dtype)
        water = water | pan
        dry = dry & ~pan
    style[pan] = "marsh_pan"
    style[wave & gravelly] = "shingle"
    style[wave & ~gravelly & (top <= hw)] = "beach"
    style[wave & ~gravelly & (top > hw)] = "backshore"
    style[foot] = "boulder"
    # mud, beach and dune of the 8 m maps that the tide and waves do not reach: wet meadow, floodplain or meadow
    stray = dry & ~mud & ~marsh & ~wave & ~foot & np.isin(style, ["mud", "beach", "backshore", "shingle"])
    style[stray] = np.where(edge[stray] < sc["stray_sand_riparian_m"], "riparian",
                            np.where(style[stray] == "mud", "wet", "open"))
    # point bars: sand and gravel on the inside of river bends, a crescent widest at the bend's apex
    rk = rv["kappa"].reshape(n, n)
    rb = np.maximum(rv["b"].reshape(n, n), 1.0)
    inner = rv["lat"].reshape(n, n) * rk > 0
    bar_w = sc["point_bar_widths"] * 2 * rb * np.clip(np.abs(rk) * rb / sc["point_bar_kappa_b"], 0, 1) ** 1.5
    bar = dry & inner & (rv["kind"].reshape(n, n) < 0.5) & (rv["edge"].reshape(n, n) <= bar_w + 0.4 * sc["edge_noise_blocks"] * n1) & \
        (top <= np.where(chw, wtop, WATER_TOP) + 1) & (bar_w > 1.5)
    style[bar] = "point_bar"
    # under water: the sea floor by shelter; mud off muddy shores, sand or shingle off beaches, boulders at cliff feet
    depth = WATER_TOP - top
    near_kind = np.where(style == "boulder", 3, np.where(style == "shingle", 2, np.where(np.isin(style, ["beach", "backshore"]), 1, 0)))
    _, (lr, lc) = ndi.distance_transform_edt(open_w | chan | water, return_indices=True)
    nk = near_kind[lr, lc]
    # the beach face (PROPOSAL): off a beach the floor rises to the waterline at about 1 in 8 (sand) or 1 in 5
    # (gravel) instead of standing as the 8 m sea floor's step; only ever raised, and always kept under water
    # past beach_face_m the face steepens to 1 in 2 until it meets the floor, so it never ends in a step
    fm = sc["beach_face_m"]
    face = open_w & np.isin(nk, (1, 2)) & ~sheltered & (landdist <= fm + 40)
    if face.any():
        grad = np.where(nk == 2, sc["beach_face_grad"][1], sc["beach_face_grad"][0])
        fall = np.minimum(landdist - 1, fm - 1) * grad + np.maximum(landdist - fm, 0) * 0.5
        ft = WATER_TOP - 1 - np.floor(fall).astype(np.int32)
        top = np.where(face, np.maximum(top, np.minimum(ft, WATER_TOP - 1)), top).astype(top.dtype)
    style[sea] = np.where(~sheltered[sea] | (expo[sea] > sc["exposure_open"] + 0.03 * n1[sea]), np.where(depth[sea] <= 8, "sea_shallow", "sea_deep"), "mud")
    if "coast8" in ctx:                                                # the 8 m pass's flats under water are mud
        style[sea & m8["tidal"] & (depth <= 4)] = "mud"
    close = open_w & (depth <= 2)
    style[close & (nk == 1) & (landdist <= swash + 3)] = "beach"
    style[close & (nk == 2) & (landdist <= swash + 3)] = "shingle"
    style[close & (nk == 3) & (landdist <= 3 + n1)] = "boulder"
    # channels: their own beds, also where they run at sea level; tidal creeks have muddy beds
    chs = water & chan & ~(G["kind"] > 0.5)
    mo = G["mouth"][chs] + 0.08 * n1[chs]                           # river beds grade to sand, then mud, at the mouth
    style[chs] = np.where(is_river[chs], np.where(mo > 0.7, "mud", np.where(mo > 0.35, "river_sand", "river_bed")),
                          np.where(wtop[chs] <= WATER_TOP + 1, "mud", "creek_bed"))
    # old cut-off loops: marsh round the water and over the silted ends
    # old cut-off loops: the silted ends are mud for their length (20 to 40 m), then marsh; a low marsh fringe on the
    # inside (the old point bar), only a narrow one under the outer scarp
    om = ctx.get("oxbow_marsh")
    if om is not None and len(om):
        sel = (om[:, 0] > x0 - 60) & (om[:, 0] < x0 + n + 60) & (om[:, 1] > z0 - 60) & (om[:, 1] < z0 + n + 60)
        if sel.any():
            d, j = cKDTree(om[sel, :2]).query(np.c_[XX.ravel(), ZZ.ravel()], distance_upper_bound=60)
            q = om[sel][np.minimum(j, sel.sum() - 1)]
            d = np.where(np.isfinite(d), d, 1e9).reshape(n, n)
            rr_, plg, bo = q[:, 2].reshape(n, n), q[:, 3].reshape(n, n), q[:, 4].reshape(n, n)
            nz = 0.5 * sc["edge_noise_blocks"] * n1
            fringe = np.where(ox_in | (plg > 0), rr_, bo + wc["oxbow_outer_marsh_m"])
            ok_ = dry & ~np.isin(style, ["rock", "scree"])
            style[ok_ & (d < fringe + nz)] = "wet"
            style[ok_ & (plg > 0) & (d < bo + 0.3 * nz)] = "mud"
    style[chw & ~chs] = np.where(is_river[chw & ~chs], "river_bed", "creek_bed")
    style[chw & (G["kind"] > 0.5)] = "oxbow_bed"
    style[lkw] = "lake_bed"
    style[water & (style == "")] = "lake_bed"
    style[style == ""] = "open"
    # grass, moss and podzol never under water
    return dict(x0=x0, z0=z0, n=n, H=H, top=top, wtop=wtop, flow=flow, water=water, sea=sea, chan=chan, style=style,
                kind=kind, unit=unit, sed=sed, soil_m=soil_m, reg_m=reg_m, seagrass=seagrass, w_ring=w_ring,
                slope=slope1, e8=e8)


# -------------------------------------------------------------------------------------------------- the columns
class Materials:
    """Lookup tables built once per process from config/tile.yaml."""

    def __init__(self, cfg, unit_names):
        self.cfg = cfg
        self.B = B = Blocks(cfg)
        get = lambda name: B[name]
        self.unit_names = unit_names
        nu = len(unit_names)
        self.rock = np.zeros((nu, LUT_LEN), np.uint8)
        self.vert = np.ones(nu)
        self.massive = np.zeros(nu, bool)
        self.mtab = []
        self.scree = []
        self.regol = []
        for u, name in enumerate(unit_names):
            spec = cfg["rock"].get(name, cfg["rock"]["greywacke"])
            self.rock[u] = _bed_lut(spec["beds"], _seed(f"beds_{name}"), blocks=_Lookup(get))
            self.massive[u] = bool(spec.get("massive"))
            self.mtab.append(_weighted([(b[0], b[1]) for b in spec["beds"]], get))
            self.scree.append(_weighted(spec["scree"], get))
            self.regol.append(_weighted(spec["regolith"], get))
        self.alluv = _bed_lut(cfg["alluvium"], _seed("alluvium"), blocks=_Lookup(get))
        self.marine = _bed_lut(cfg["marine"], _seed("marine"), blocks=_Lookup(get))
        self.styles = {}
        for s, spec in cfg["styles"].items():
            tops = [(e[0], e[1]) for e in spec["top"]]
            plants = [(get(p), c) for p, c in spec["plants"]]
            self.styles[s] = (tops, plants, spec["soil"])
        self.clumpy = {s for s, spec in cfg["styles"].items() if spec.get("clumps")}


class _Lookup:
    def __init__(self, f):
        self.f = f

    def __getitem__(self, k):
        return self.f(k)


def _weighted(entries, get):
    ids = np.array([get(e[0]) for e in entries], np.uint8)
    w = np.array([e[1] for e in entries], float)
    return ids, np.cumsum(w / w.sum())


def columns(t, M: Materials, cfg):
    """Block ids per column of the core 512 x 512 and the layer function for the writer."""
    H = t["H"]
    c = np.s_[H:H + 512, H:H + 512]
    x0, z0 = t["x0"] + H, t["z0"] + H
    B = M.B
    top, wtop, flow, style = t["top"][c], t["wtop"][c], t["flow"][c], t["style"][c]
    unit = np.clip(t["unit"][c], 0, len(M.unit_names) - 1)
    water = t["water"][c]
    cc = cfg["columns"]
    # bedding: a dipping plane with gentle folds; massive rock in blotches
    X = x0 + np.arange(512)[None, :] + 0.5
    Z = z0 + np.arange(512)[:, None] + 0.5
    dip = np.tan(np.radians(cc["dip_deg"]))
    az = np.radians(cc["dip_toward_deg"])
    plane = dip * (X * np.sin(az) - Z * np.cos(az))                  # rises against the dip direction (z is south)
    fold = value_noise(x0, z0, 512, cc["fold_wl_m"], _seed("fold")) * cc["fold_amp_m"]
    blot = fbm(x0, z0, 512, _seed("massive"), [70, 24, 8, 3])     # massive rock: patches in plan, not beds
    massive = M.massive[unit]
    vert = np.ones((512, 512))
    roff = (np.mod(np.floor(plane + fold), LUT_LEN)).astype(np.int64)
    mus = [u for u in np.unique(unit) if M.massive[u]]

    def massive_fill(out, Y):
        """Massive rock (granite, crushed fault rock): the block from a patchy field that drifts slowly with height."""
        for uid in mus:
            m = unit == uid
            uu = ndtr(blot[m][None] + 0.004 * (Y.reshape(-1, 1) - 300))
            ids, cum = M.mtab[uid]
            sel = ids[np.minimum(np.searchsorted(cum, uu), len(ids) - 1)]
            out[:, m] = sel
        return out

    u_top = white(x0, z0, 512, "top_pick") * 0.5 + uniform(x0, z0, 512, "top_clump", [10, 4, 2]) * 0.5
    u_clump = uniform(x0, z0, 512, "top_patch", [9, 4, 2])           # patches, for flats that are not speckled
    u_plant = white(x0, z0, 512, "plant_pick")
    u_scree = white(x0, z0, 512, "scree_pick")
    u_reg = white(x0, z0, 512, "reg_pick")

    def rock_at(y):
        idx = (np.floor(vert * y).astype(np.int64) + roff) % LUT_LEN
        r = M.rock[unit, idx]
        for uid in mus:
            m = unit == uid
            ids, cum = M.mtab[uid]
            r[m] = ids[np.minimum(np.searchsorted(cum, ndtr(blot[m] + 0.004 * (y[m] - 300))), len(ids) - 1)]
        return r

    def from_cum(table, u):
        ids, cum = table
        return ids[np.minimum(np.searchsorted(cum, u), len(ids) - 1)]

    scree_id = np.zeros((512, 512), np.uint8)
    reg_id = np.zeros((512, 512), np.uint8)
    for uid in np.unique(unit):
        m = unit == uid
        scree_id[m] = from_cum(M.scree[uid], u_scree[m])
        reg_id[m] = from_cum(M.regol[uid], u_reg[m])

    surf = np.zeros((512, 512), np.uint8)
    sub = np.zeros((512, 512), np.uint8)
    sub_d = np.zeros((512, 512), np.int32)
    plant = np.zeros((512, 512), np.uint8)
    rock_top = rock_at(top)
    soil_d = np.rint(t["soil_m"][c]).astype(np.int32)
    for s in np.unique(style):
        m = style == s
        tops, plants, soil = M.styles[s]
        names = [n for n, _ in tops]
        w = np.array([v for _, v in tops], float)
        cum = np.cumsum(w / w.sum())
        k = np.minimum(np.searchsorted(cum, (u_clump if s in M.clumpy else u_top)[m]), len(names) - 1)
        ids = np.array([0 if n in ("rock", "scree") else B[n] for n in names], np.uint8)[k]
        isrock = np.array([n == "rock" for n in names])[k]
        isscree = np.array([n == "scree" for n in names])[k]
        ids = np.where(isrock, rock_top[m], np.where(isscree, scree_id[m], ids))
        surf[m] = ids
        if soil == "rock":
            sub[m], sub_d[m] = 0, 0
        elif soil == "scree":
            sub[m], sub_d[m] = scree_id[m], 2
        else:
            sub[m] = B[soil]
            sub_d[m] = np.maximum(soil_d[m], 1) if s not in ("stony",) else np.minimum(soil_d[m], 1)
        if plants:
            cumu = 0.0
            pl = np.zeros(m.sum(), np.uint8)
            up_ = u_plant[m]
            for pid, chance in plants:
                if s == "sea_shallow" and pid == B["seagrass"]:
                    chance = 0.0
                hit = (pl == 0) & (up_ >= cumu) & (up_ < cumu + chance)
                pl[hit] = pid
                cumu += chance
            plant[m] = pl
    # seagrass from the plant map, on sandy shallow floor
    sg = (style == "sea_shallow") & (surf == B["sand"]) & (u_plant < 0.45 * t["seagrass"][c]) & (wtop - top >= 2)
    plant[sg] = B["seagrass"]
    # nothing that needs air under water; grass-type tops under water become dirt
    dryonly = water & (plant != B["seagrass"])
    plant[dryonly] = 0
    plant[(flow > 0)] = 0
    for nm in ("grass_block", "podzol", "moss_block", "mycelium"):
        if mc(nm) in B.idx:
            surf[water & (surf == B[nm])] = B["dirt"]
    # loose sediment under flats and sea floor, else weathered rock
    sed_d = np.where(np.isin(style, ["riparian", "river_bed", "oxbow_bed", "creek_bed", "lake_bed", "sea_deep", "sea_shallow", "mud", "mud_bank",
                                     "beach", "backshore", "shingle", "wet"]) | (t["kind"][c] == KINDS.index("alluvium")),
                     np.minimum(np.rint(t["sed"][c]), cc["sed_max_m"]), 0).astype(np.int32)
    marine = water & t["sea"][c]
    reg_d = np.where(sed_d > 0, 0, np.rint(t["reg_m"][c])).astype(np.int32)
    reg_d[np.isin(style, ["rock"])] = 0
    soff = (np.floor(fbm(x0, z0, 512, _seed("sed_wave"), [200, 60]) * 1.5)).astype(np.int64)

    dbl = np.zeros(256, np.uint8)
    for lo, hi in B.double.items():
        dbl[lo] = hi
    plant_up = dbl[plant]
    flow_id = np.where(flow > 0, B.flow0 + flow.astype(np.int32) - 1, 0).astype(np.uint8)
    high = np.maximum(np.maximum(top, wtop), np.where(flow > 0, wtop + 1, top))
    high = np.maximum(high, np.where(plant > 0, top + 1, high))
    high = np.maximum(high, np.where(plant_up > 0, top + 2, high))
    motion = np.maximum(np.maximum(top, wtop), np.where(flow > 0, wtop + 1, top))
    WATER = B["water"]
    AIR = B["air"]
    soil_top = top - sub_d
    sed_top = soil_top
    sed_bot = soil_top - sed_d
    reg_bot = soil_top - reg_d

    def layer(y0, n):
        Y = np.arange(y0, y0 + n, dtype=np.int64)[:, None, None]
        idx = (Y + roff[None]) % LUT_LEN
        out = M.rock[unit[None], idx]
        if mus:
            massive_fill(out, np.arange(y0, y0 + n))
        if y0 + n - 1 > int(sed_bot.min()):
            sl = (Y + soff[None]) % LUT_LEN
            seds = np.where(marine[None], M.marine[sl], M.alluv[sl])
            np.copyto(out, seds, where=(Y > sed_bot[None]) & (Y <= sed_top[None]) & (sed_d[None] > 0))
            np.copyto(out, np.broadcast_to(reg_id[None], out.shape), where=(Y > reg_bot[None]) & (Y <= soil_top[None]) & (reg_d[None] > 0))
            np.copyto(out, np.broadcast_to(sub[None], out.shape), where=(Y > soil_top[None]) & (Y < top[None]))
            np.copyto(out, np.broadcast_to(surf[None], out.shape), where=Y == top[None])
        if y0 + n - 1 > int(top.min()):
            np.copyto(out, np.uint8(AIR), where=Y > top[None])
            np.copyto(out, np.uint8(WATER), where=(Y > top[None]) & (Y <= wtop[None]))
            np.copyto(out, np.broadcast_to(flow_id[None], out.shape), where=(Y == wtop[None] + 1) & (flow_id[None] > 0))
            np.copyto(out, np.broadcast_to(plant[None], out.shape), where=(Y == top[None] + 1) & (plant[None] > 0))
            np.copyto(out, np.broadcast_to(plant_up[None], out.shape), where=(Y == top[None] + 2) & (plant_up[None] > 0))
        if y0 <= MIN_Y < y0 + n:
            out[MIN_Y - y0] = B["bedrock"]
        return out

    land = (~water).reshape(32, 16, 32, 16).mean(axis=(1, 3))
    biome = np.where(land > 0.3, cfg["biomes"]["land"], cfg["biomes"]["sea"]).astype(object)
    floor = top.copy()
    cols = chunks.RegionColumns(layer, high, floor, biome, None, motion)
    keep = dict(top=top.astype(np.int16), wtop=wtop.astype(np.int16), flow=flow.astype(np.int8), surf=surf,
                plant=plant, style=np.array(style, dtype="U12"), sub=sub, sub_d=sub_d.astype(np.int16),
                sed_d=sed_d.astype(np.int16), reg_d=reg_d.astype(np.int16), unit=unit.astype(np.uint8))
    return cols, keep


# ------------------------------------------------------------------------------------------------------ writing
_CTX = None
_M = None
_CFG = None


def _init(ctx, cfg):
    global _CTX, _M, _CFG
    _CTX, _CFG = ctx, cfg
    _M = Materials(cfg, ctx["unit_names"])


def _job(args):
    rx, rz, out_dir = args
    t0 = time.perf_counter()
    t = ground(_CTX, _CFG, rx, rz)
    t1 = time.perf_counter()
    cols, keep = columns(t, _M, _CFG)
    t2 = time.perf_counter()
    payloads, st = chunks.encode_region(rx, rz, cols, _M.B.pal, anvil.ZLIB, 6)
    t3 = time.perf_counter()
    sizes = anvil.write_region(Path(out_dir) / "region" / anvil.region_name(rx, rz), payloads, anvil.ZLIB)
    np.savez_compressed(Path(out_dir) / "cols" / f"r.{rx}.{rz}.npz", **keep)
    t4 = time.perf_counter()
    top = keep["top"]
    return {"rx": rx, "rz": rz, "ground_s": t1 - t0, "columns_s": t2 - t1, "encode_s": t3 - t2, "write_s": t4 - t3,
            **sizes, **st, "max_y": int(cols.top.max()), "min_y": int(top.min()),
            "land_share": float((keep["wtop"] <= keep["top"]).mean()),
            "peak_rss_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024}


def write(out_dir, paths, cfg, workers=2, only=None, log=print):
    out_dir = Path(out_dir)
    (out_dir / "region").mkdir(parents=True, exist_ok=True)
    (out_dir / "cols").mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    ctx = build_context(cfg, paths, log)
    t_ctx = time.time() - t0
    inner, ring = regions(cfg)
    regs = only or inner + ring
    jobs = [(rx, rz, str(out_dir)) for rx, rz in regs]
    t1 = time.time()
    if workers <= 1:
        _init(ctx, cfg)
        res = [_job(j) for j in jobs]
    else:
        with ProcessPoolExecutor(workers, initializer=_init, initargs=(ctx, cfg)) as ex:
            res = list(ex.map(_job, jobs))
    wall = time.time() - t1
    for r in res:
        r["ring"] = (r["rx"], r["rz"]) in set(ring)
    summary = {"inputs": {k: str(v) for k, v in paths.items()}, "surface_source": ctx["surface_source"],
               "context_s": t_ctx, "regions": len(res), "wall_s": wall, "workers": workers,
               "main_peak_rss_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
               "rivers_points": int(len(ctx["rivers"])), "creek_points": int(len(ctx["creeks"])),
               "tide_range_spring_m": ctx["tide_range"], "palette": [Blocks(cfg).name(i) for i in range(len(Blocks(cfg).states))],
               "per_region": res}
    (out_dir / "write_stats.json").write_text(json.dumps(summary, indent=1))
    log(f"{len(res)} regions in {wall:.0f} s with {workers} workers; "
        f"{sum(r['file'] for r in res) / 2 ** 20:.0f} MiB of region files")
    return summary


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    w = sp.add_parser("write")
    w.add_argument("out_dir")
    for k in ("tile", "soil", "veg", "coast", "fine"):
        w.add_argument(f"--{k}", default=None)
    w.add_argument("--workers", type=int, default=2)
    w.add_argument("--only", default="")
    p = sp.add_parser("pictures")
    p.add_argument("out_dir")
    p.add_argument("pic_dir")
    p.add_argument("small_dir")
    p.add_argument("--tile", default=None)
    v = sp.add_parser("verify")
    v.add_argument("out_dir")
    v.add_argument("out_json", nargs="?")
    v.add_argument("--tile", default=None)
    a = ap.parse_args()
    cfg = load_cfg()
    if a.cmd == "write":
        paths = dict(INPUTS)
        for k in ("tile", "soil", "veg", "coast", "fine"):
            if getattr(a, k):
                paths[k] = Path(getattr(a, k))
        only = [tuple(int(v) for v in r.split(",")) for r in a.only.split(";")] if a.only else None
        write(a.out_dir, paths, cfg, a.workers, only)
    elif a.cmd == "pictures":
        from .tile_views import pictures
        pictures(a.out_dir, a.pic_dir, a.small_dir, cfg, written_tile(a.out_dir, a.tile))
    elif a.cmd == "verify":
        from .tile_views import verify
        verify(a.out_dir, a.out_json, cfg, written_tile(a.out_dir, a.tile))


def written_tile(out_dir, tile=None):
    """The 8 m tile a written folder is checked against: --tile, else the one named in its write_stats.json.
    Never the default: a check against another tile's sea and land reports nonsense (sea at y 62: 0.75 not 0.998)."""
    if tile:
        return Path(tile)
    f = Path(out_dir) / "write_stats.json"
    if f.exists():
        t = json.loads(f.read_text()).get("inputs", {}).get("tile")
        if t:
            return Path(t)
    raise SystemExit(f"no --tile given and {f} names none: pass the 8 m tile this folder was written from")


if __name__ == "__main__":
    main()
