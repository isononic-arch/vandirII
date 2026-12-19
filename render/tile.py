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
    if "coast_class" in T.files:                        # a tile from the 8 m coast pass (sim/coast_fine.py)
        ctx["coast8"] = dict(cls=T["coast_class"][sl], names=[str(n) for n in T["coast_class_names"]],
                             beach_w=T["coast_beach_width_m"][sl].astype(np.float32),
                             tide=float(np.nanmax(T["coast_tide_range"][sl].astype(np.float32))))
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
    unit_names = list(yaml.safe_load(open(ROOT / "config" / "planet.yaml"))["rock"]["units"])
    ctx["unit_names"] = unit_names
    # river vectors, densified to 1 m
    names = [str(n) for n in T["riv_kinds"]]
    want = [names.index(k) for k in cfg["water"]["vector_kinds"] if k in names]
    X, Y, L = T["riv_x"], T["riv_y"], T["riv_line"]
    keep = np.isin(T["riv_kind"], want) & (T["riv_width"] > 0)
    inside = (X > bx0 - m) & (X < bx1 + m) & (Y > bz0 - m) & (Y < bz1 + m)
    pts = []
    for line in np.unique(L[keep & inside]):
        j = np.flatnonzero((L == line) & keep & inside)
        for a, b in zip(j[:-1], j[1:]):
            if b != a + 1:
                continue
            seg = np.hypot(X[b] - X[a], Y[b] - Y[a])
            if seg > 30:
                continue
            k = max(int(np.ceil(seg)), 1)
            t = np.arange(k) / k
            row = lambda v: v[a] + (v[b] - v[a]) * t
            pts.append(np.c_[row(X), row(Y), row(T["riv_width"]) / 2, np.maximum(row(T["riv_depth"]), cfg["water"]["min_depth_m"]),
                             row(T["riv_level"])])
    V = np.concatenate(pts) if pts else np.zeros((0, 5))
    # drop river points out at sea
    oc = ctx["ocean"]
    ci = np.clip(((V[:, 0] - ctx["x0"]) / 8).astype(int), 0, nx - 1)
    ri = np.clip(((V[:, 1] - ctx["z0"]) / 8).astype(int), 0, ny - 1)
    V = V[~(oc[ri, ci] & (V[:, 4] < 0.3))]
    ctx["rivers"] = V.astype(np.float32)
    ctx["creeks"] = _creeks(ctx, cfg, V).astype(np.float32)
    log(f"context: rivers {len(V)} points, creeks {len(ctx['creeks'])} points, {time.time() - t0:.0f} s")
    _surface_inputs(ctx, cfg, paths, log)
    for k in ("q", "runoff", "surf", "recv"):
        del ctx[k]
    return ctx


def _creeks(ctx, cfg, V):
    """Creeks from the 8 m flow: cells draining over creek_min_km2, traced down the receivers, smoothed, with a
    water level that never rises downstream and never ends below the river, lake or sea it runs into."""
    w = cfg["water"]
    h, ny, nx = ctx["h"].astype(np.float64), *ctx["h"].shape
    A = ctx["q"] / (np.maximum(ctx["runoff"], 0.05) * 1e6)          # km2 (q is m3 a year)
    X = ctx["x0"] + (np.arange(nx) + 0.5) * 8
    Z = ctx["z0"] + (np.arange(ny) + 0.5) * 8
    XX, ZZ = np.meshgrid(X, Z)
    if len(V):
        dv, jv = cKDTree(V[:, :2]).query(np.c_[XX.ravel(), ZZ.ravel()])
        near_river = (dv <= V[jv, 2] + 10).reshape(h.shape)
        rlev = V[jv, 4].reshape(h.shape)
    else:
        near_river = np.zeros(h.shape, bool)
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
    for hd in heads[np.argsort(-a[heads])]:
        chain = [hd]
        seen[hd] = True
        j = rec[hd]
        while j >= 0 and cr[j] and not seen[j]:
            chain.append(j)
            seen[j] = True
            j = rec[j]
        if j >= 0:
            chain.append(j)                                          # the junction or the cell it runs into
        c = np.array(chain)
        P = np.c_[xc[c], zc[c], width[c] / 2, depth[c], lv[c]]
        if j >= 0 and not cr[j]:                                     # the last vertex takes the last creek cell's values
            P[-1, 2:] = P[-2, 2:] if len(P) > 1 else P[-1, 2:]
        for _ in range(3):                                           # Chaikin: round the 8 m zigzag, keep the ends
            if len(P) < 3:
                break
            Q = np.empty((2 * (len(P) - 1), 5))
            Q[0::2] = 0.75 * P[:-1] + 0.25 * P[1:]
            Q[1::2] = 0.25 * P[:-1] + 0.75 * P[1:]
            P = np.vstack([P[:1], Q, P[-1:]])
        seg = np.hypot(np.diff(P[:, 0]), np.diff(P[:, 1]))
        s = np.r_[0, np.cumsum(seg)]
        if s[-1] < 1:
            continue
        t = np.arange(0, s[-1], 1.0)
        out.append(np.stack([np.interp(t, s, P[:, k]) for k in range(5)], 1))
    return np.concatenate(out) if out else np.zeros((0, 5))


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
    c8 = ctx.pop("coast8", None)
    if c8 is not None:                                  # the 8 m coast pass's own classes win over the 64 m ones
        # no fill: a column with no shore class gets no shore surface (the old nearest-class fill drew a ring of
        # constant width round every shore)
        ctx["coast"], ctx["coast_names"] = c8["cls"].astype(np.uint8), c8["names"]
        ctx["coast_8m"] = True
        ctx["beach_w"] = c8["beach_w"]
        ctx["tide_range"] = c8["tide"]
        ctx["surface_source"] += "; coast classes from the 8 m coast pass"
    log(f"surface inputs: {ctx['surface_source']}")


# ---------------------------------------------------------------------------------------------- one region's ground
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
           "frac": np.zeros(n), "b": np.zeros(n)}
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
    inland = (up.lin(ctx["sea_dist"]) > gc["shore_kinds_m"]) | (e8 > 8) | (slope8 > 12)
    if ctx.get("coast_8m"):                                            # beach, shingle and mud soils only where the
        cn8 = np.array(ctx["coast_names"] + ["none"] * (256 - len(ctx["coast_names"])))[coast]   # 8 m coast pass put them
        inland |= ~ndi.binary_dilation(np.isin(cn8, ["sand_beach", "shingle", "tidal_flat", "salt_marsh", "mangrove"]), iterations=4)
    for k in (0, 1, 2):                                                # beach, shingle, mud only near the sea
        soil_w[3] += np.where(inland, soil_w[k], 0)
        soil_w[k] = np.where(inland, 0, soil_w[k])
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
    G = {k: np.where(use_r, rv[k], ck[k]).reshape(n, n) for k in ("level", "depth", "frac", "b")}
    chan = (rv["inside"] | ck["inside"]).reshape(n, n)
    edge = np.minimum(rv["edge"], ck["edge"]).reshape(n, n)
    is_river = use_r.reshape(n, n)
    calm = np.clip((edge - wc["bank_m"]) / dc["channel_calm_m"], 0, 1)
    amp *= calm
    amp *= 1 - w_ring
    e = e8 + det * amp

    # ---- the ring: sink smoothly to the generated sea floor
    g8 = seafloor.game_elevation(e8, sq)
    off = w_ring * (g8 - gfloor)
    g = seafloor.game_elevation(e, sq) - off
    lev = G["level"] - off
    bed = np.minimum(g, lev - G["depth"] * np.maximum(G["frac"], 0.35))
    g = np.where(chan, bed, g)
    top = np.rint(WATER_TOP + g).astype(np.int32)
    yw_ch = np.rint(WATER_TOP + lev).astype(np.int32)
    top = np.where(chan, np.minimum(top, yw_ch - 1), top)

    # banks a block above the water, except where the channel meets the sea
    bank = ~chan & (edge < wc["bank_m"] + 0.05 * G["b"]) & (yw_ch > WATER_TOP) & ~lake_up
    top = np.where(bank, np.maximum(top, yw_ch + 1), top)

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
    lab, _ = ndi.label(low)
    sea = np.isin(lab, np.unique(lab[seeds])) & low
    top = np.where(low & ~sea, WATER_TOP, top)                       # closed hollows below the sea: filled to y 62
    wtop[sea] = WATER_TOP
    water = wtop > top

    # riffles: below each one-block drop, flowing water spreads like vanilla water
    flow = np.zeros((n, n), np.int8)
    ywc = np.where(chw, wtop, -10 ** 6)
    for t in range(1, wc["lip_blocks"] + 1):
        Mt = ndi.maximum_filter(ywc, size=2 * t + 1)
        f = chw & (flow == 0) & (Mt >= wtop + 1)
        flow[f] = t

    # ---- surface style
    gy2, gx2 = np.gradient(top.astype(np.float64))
    slope1 = np.degrees(np.arctan(np.hypot(gx2, gy2)))
    kind = np.where(~water & ~chan & (slope1 > gc["bare_face_deg"]), 0, kind)
    gwn = gw / np.maximum(gw.sum(0), 1e-6)
    usg = [uniform(x0, z0, n, f"group_{k}", [60, 20, 7]) for k in GROUPS]
    group = pick(list(gwn), usg)
    group = np.where(gw.sum(0) < 0.05, GROUPS.index("open"), group)
    if ctx.get("coast_8m"):                                            # dune plants only behind the 8 m pass's beaches
        cn8 = np.array(ctx["coast_names"] + ["none"] * (256 - len(ctx["coast_names"])))[coast]
        no_dune = ~ndi.binary_dilation(np.isin(cn8, ["sand_beach"]), iterations=40)
        group = np.where((group == GROUPS.index("dune")) & no_dune, GROUPS.index("open"), group)
    glade = uniform(x0, z0, n, "glade", [48, 18, 6]) < (1 - canopy)
    seadist = ndi.distance_transform_edt(~sea)
    landdist = ndi.distance_transform_edt(sea)                        # from each sea block to the nearest dry block
    cn = ctx["coast_names"]
    cname = np.array(cn + ["none"] * (256 - len(cn)))[coast]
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
    style[np.isin(rivcls, [2]) & ~water] = "shingle"                    # gravel bars
    # the shore: beach, shingle or boulders by the coast class, up to spring high water and a little above
    hw = WATER_TOP + int(np.ceil(ctx["tide_range"] / 2))
    if ctx.get("coast_8m"):
        _shore_8m(style, cname, water, sea, top, slope1, landdist, hw, gc)
    else:
        _shore_64m(style, cname, water, sea, top, slope1, slope8, seadist, landdist, beach_w, ocean_up, hw, gc)
    style[chw] = np.where(is_river[chw], "river_bed", "creek_bed")
    style[lkw] = "lake_bed"
    style[water & (style == "")] = "lake_bed"
    style[style == ""] = "open"
    # grass, moss and podzol never under water
    return dict(x0=x0, z0=z0, n=n, H=H, top=top, wtop=wtop, flow=flow, water=water, sea=sea, chan=chan, style=style,
                kind=kind, unit=unit, sed=sed, soil_m=soil_m, reg_m=reg_m, seagrass=seagrass, w_ring=w_ring,
                slope=slope1, e8=e8)


def _shore_64m(style, cname, water, sea, top, slope1, slope8, seadist, landdist, beach_w, ocean_up, hw, gc):
    """The shore from the 64 m coast types: a band by distance from the sea (the first test tile's rule)."""
    near_sea = seadist <= np.maximum(beach_w, 6)
    shore_kind = np.where(np.isin(cname, ["sand_beach", "skerry"]), "beach",
                          np.where(np.isin(cname, ["shingle"]), "shingle",
                                   np.where(np.isin(cname, ["tidal_flat", "salt_marsh", "mangrove"]), "mud", "boulder")))
    fore = ~water & (near_sea | ocean_up) & (top <= hw) & (slope1 < gc["bare_face_deg"])
    style[fore] = shore_kind[fore]
    # flat ground between the tides (the sea's own floor above y 61, or low flats by it): bare mud low down,
    # salt marsh up toward spring high water; boulders only on a sloping shore
    flatshore = fore & (slope8 < gc["tidal_flat_deg"]) & (shore_kind != "beach")
    style[flatshore & (top <= WATER_TOP + 1)] = "mud"
    style[flatshore & (top > WATER_TOP + 1)] = "wet"
    back = ~water & near_sea & (top > hw) & (top <= hw + 2) & (shore_kind == "beach") & (slope1 < 20)
    style[back] = "backshore"
    depth = WATER_TOP - top
    # under water: the low-tide shore by coast class close in (boulders only at the cliff foot), then the sea floor
    low_shore = sea & (depth <= 2) & (landdist <= np.where(shore_kind == "boulder", 5, np.maximum(beach_w, 8)))
    style[sea] = np.where(depth[sea] <= 8, "sea_shallow", "sea_deep")
    style[low_shore] = shore_kind[low_shore]


def _shore_8m(style, cname, water, sea, top, slope1, landdist, hw, gc):
    """The shore from the 8 m coast pass (sim/coast_fine.py): each column takes the landform the pass built under it
    (read on to 1 m with a jittered nearest cell), at its own height. Sand only on beaches, mud only on flats, marsh
    on the marsh, boulders only at the foot of cliffs and on platforms; a column with no shore class keeps its soil
    and plants. No band of fixed width."""
    beach = cname == "sand_beach"
    shingle = cname == "shingle"
    mud = np.isin(cname, ["tidal_flat", "mangrove"])
    marsh = cname == "salt_marsh"
    rocky = np.isin(cname, ["cliff_hard", "cliff_soft", "platform", "boulder"])
    dry = ~water
    style[dry & beach & (top <= hw + 1)] = "beach"
    style[dry & beach & (top > hw + 1) & (top <= hw + 3) & (slope1 < 20)] = "backshore"
    style[dry & shingle & (top <= hw + 2)] = "shingle"
    style[dry & mud] = "mud"
    style[dry & marsh] = "wet"
    style[dry & rocky & (top <= hw) & (slope1 < gc["bare_face_deg"])] = "boulder"
    depth = WATER_TOP - top
    style[sea] = np.where(depth[sea] <= 8, "sea_shallow", "sea_deep")
    low = sea & (depth <= 3)
    style[low & beach] = "beach"
    style[low & shingle] = "shingle"
    style[low & (mud | marsh)] = "mud"
    style[low & rocky & (landdist <= 5)] = "boulder"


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
        k = np.minimum(np.searchsorted(cum, u_top[m]), len(names) - 1)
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
    sed_d = np.where(np.isin(style, ["riparian", "river_bed", "creek_bed", "lake_bed", "sea_deep", "sea_shallow", "mud",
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
        pictures(a.out_dir, a.pic_dir, a.small_dir, cfg, Path(a.tile) if a.tile else INPUTS["tile"])
    elif a.cmd == "verify":
        from .tile_views import verify
        verify(a.out_dir, a.out_json, cfg, Path(a.tile) if a.tile else INPUTS["tile"])


if __name__ == "__main__":
    main()
