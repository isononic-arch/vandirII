"""Rock fabric at 8 m: structure-controlled relief on bare rock (PROPOSAL, iteration 9 of ITERATION_PLAN.md, brought forward).

The 8 m ground is the 64 m ground made smooth: between about 16 and 250 m it has no roughness, so its rock walls read
as smooth sheets with scratches on them. Real walls (Naeroyfjord, Romsdal, Yosemite, Lofoten) are rough at every scale,
and the roughness is the rock's own structure: faces are joint planes, benches are bed tops and sheeting surfaces,
ribs and buttresses are strong blocks, gullies run along weak joints, and what fell lies at the foot.

The method (no gully rules): rock is cut into blocks by families of planes (the map's beds and folds, split into beds;
two steep joint sets on the map's joint azimuths; sheeting joints that follow the ground). Each block has a strength,
from the map's hard and soft units and from a hash of its world-position indices. On bare steep rock the weak blocks
have been quarried out to some depth below the smooth 8 m ground and the strong ones stand proud; the new ground is the
top of the blocks that remain, found column by column. Faces steeper than the rock holds at 8 m are trimmed, and part of
the rock that was removed runs down the fall line and comes to rest at the foot as scree.

    python3 -m sim.fabric TILE.npz [OUT.npz] [--fine FINE.npz]   # --fine: act only on bare rock as sim/tile_chain.py maps it
    python3 -m sim.fabric TILE.npz [OUT.npz]       # any 8 m tile file with h, ocean, units, x0, z0, dx (sim/region.py or
                                                    # sim/iceforms.py) -> out/fabric/<tile>_fabric.npz (+ .json)

Settings: config/fabric.yaml. Everything here is a proposal until Nick confirms it.
"""

from __future__ import annotations

import json
import resource
import sys
import time
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parent.parent
CONFIG = ROOT / "config" / "fabric.yaml"
OUT = ROOT / "out" / "fabric"


def load_cfg(path=CONFIG):
    return yaml.safe_load(Path(path).read_text())


def peak_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6


D8 = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]

# ---------------------------------------------------------------- hashing keyed on world position

_M1 = np.uint64(0xBF58476D1CE4E5B9)
_M2 = np.uint64(0x94D049BB133111EB)


def _mix(x):
    x = x ^ (x >> np.uint64(30))
    x = x * _M1
    x = x ^ (x >> np.uint64(27))
    x = x * _M2
    return x ^ (x >> np.uint64(31))


def salt_of(name: str) -> np.uint64:
    import hashlib
    return np.uint64(int.from_bytes(hashlib.sha256(name.encode()).digest()[:8], "little"))


def hash01(salt, *idx):
    """A uniform number in [0, 1) for each tuple of integer indices, the same on every machine and tile."""
    with np.errstate(over="ignore"):
        h = np.full(np.shape(idx[0]), salt, np.uint64)
        for i in idx:
            h = _mix(h ^ (np.asarray(i).astype(np.int64).view(np.uint64) + np.uint64(0x9E3779B97F4A7C15)))
    return (h >> np.uint64(11)).astype(np.float64) / float(1 << 53)


def value_noise(X, Y, wl_m, salt, octaves=2):
    """Smooth noise in [-1, 1] on world metres (cubic-eased lattice of hashed values), keyed on position."""
    out = np.zeros(np.shape(X))
    amp, tot = 1.0, 0.0
    for o in range(octaves):
        L = wl_m / 2 ** o
        gx, gy = np.floor(X / L), np.floor(Y / L)
        fx, fy = X / L - gx, Y / L - gy
        fx, fy = fx * fx * (3 - 2 * fx), fy * fy * (3 - 2 * fy)
        s = salt + np.uint64(o)
        v00 = hash01(s, gx, gy)
        v10 = hash01(s, gx + 1, gy)
        v01 = hash01(s, gx, gy + 1)
        v11 = hash01(s, gx + 1, gy + 1)
        v = (v00 * (1 - fx) + v10 * fx) * (1 - fy) + (v01 * (1 - fx) + v11 * fx) * fy
        out += amp * (2 * v - 1)
        tot += amp
        amp *= 0.5
    return out / tot


def warped_noise(X, Y, wl_m, salt, octaves=2):
    """Value noise without lattice lines: each octave turned by its own angle and its coordinates warped by a second
    noise of half the wavelength, so a sharpened field shows no straight edges or rounded boxes (lattice value noise,
    sharpened, drew both on North's plateau edge)."""
    out = np.zeros(np.shape(X))
    amp, tot = 1.0, 0.0
    for o in range(octaves):
        L = wl_m / 2 ** o
        t = 0.7 + 1.3 * o + float(hash01(salt + np.uint64(50 + o), np.array([o]))[0])
        xr, yr = X * np.cos(t) + Y * np.sin(t), -X * np.sin(t) + Y * np.cos(t)
        wx = 0.35 * L * value_noise(xr, yr, 0.5 * L, salt + np.uint64(60 + o), 1)
        wy = 0.35 * L * value_noise(xr, yr, 0.5 * L, salt + np.uint64(70 + o), 1)
        out += amp * value_noise(xr + wx, yr + wy, L, salt + np.uint64(80 + o), 1)
        tot += amp
        amp *= 0.5
    return out / tot


def smooth01(x):
    x = np.clip(x, 0.0, 1.0)
    return x * x * (3 - 2 * x)


def slope_deg(h, dx):
    gy, gx = np.gradient(h, dx)
    return np.degrees(np.arctan(np.hypot(gx, gy)))


# ---------------------------------------------------------------- the map's own beds

def bed_tables(world, sl, units_cfg):
    """From the map's rock design (sim.tectonics.World on this tile's 8 m box): for each cell, the bed phase s0 (so the
    bed surface through height z has phase z + s0, the same quantity World.rock uses), the index of its province's rock
    recipe, and per recipe the cumulative thicknesses and the log erodibility of each unit. Bodies (blobs of another
    rock) are kept as a flag; caps and volcanic piles are left to the surface unit."""
    w = world
    s0 = np.zeros((w.ny, w.nx), np.float32).ravel()
    rec = np.full(w.ny * w.nx, -1, np.int16)
    tables = []
    k_of = {n: np.log(w.cfg["rock"]["units"][n]["k"]) for n in w.unit_names}
    for i, p in enumerate(w.design.provinces):
        idx = w._pidx[i]
        if not len(idx):
            continue
        r = p["rock"]
        X, Y = w.Xw.ravel()[idx], w.Yw.ravel()[idx]
        s = r.get("wander_m", 50) * w.dip_wander.ravel()[idx]
        if "dip" in r:
            az, grad = np.deg2rad(r["dip"][0]), r["dip"][1]
            s = s + grad * (X * np.sin(az) - Y * np.cos(az))
        if "dome" in r:
            cx, cy, grad = r["dome"]
            s = s + grad * np.hypot(X - cx, Y - cy)
        if "folds" in r:
            wl, amp = r["folds"][:2]
            if "along" in r:
                u = w.across(r["along"]).ravel()[idx]
            else:
                az = np.deg2rad(r["folds"][2])
                u = X * np.cos(az) + Y * np.sin(az)
            s = s - amp * np.sin(2 * np.pi * u / wl + 1.3 * w.fold_wander.ravel()[idx])
        s0[idx] = s
        thick = np.cumsum(r["thick"]).astype(np.float64)
        lk = np.array([k_of[n] for n in r["units"]])
        ref = float(np.sum(lk * np.asarray(r["thick"])) / thick[-1])
        rec[idx] = len(tables)
        tables.append(dict(thick=thick, lk=lk - ref))
    return s0.reshape(w.ny, w.nx)[sl], rec.reshape(w.ny, w.nx)[sl], tables


def cached_beds(world, x0, z0, dx, shape, c):
    """bed_tables for a tile, kept in out/fabric/cache keyed on the box and the map's rock design (about 45 s to build)."""
    import hashlib
    import pickle
    from sim.tectonics import load_config
    pc = load_config()
    key = hashlib.sha256(json.dumps([x0, z0, dx, list(shape), pc["rock"], pc.get("provinces", pc.get("lands"))], sort_keys=True,
                                    default=str).encode()).hexdigest()[:16]
    f = OUT / "cache" / f"beds_{key}.pkl"
    if f.exists():
        return pickle.loads(f.read_bytes())
    ny, nx = shape
    if world is None:
        from sim.tectonics import World
        world = World(int(dx), box=(x0 / 1000 - 1.1, (x0 + nx * dx) / 1000 + 1.1, z0 / 1000 - 1.1, (z0 + ny * dx) / 1000 + 1.1))
    a, b = int((z0 - world.z0) // dx), int((x0 - world.x0) // dx)
    r = bed_tables(world, (slice(a, a + ny), slice(b, b + nx)), c["units"])
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_bytes(pickle.dumps(r))
    return r


# ---------------------------------------------------------------- exposure and ice

def exposure(h, sed, water, dx, c, bare=None, scour=None, ice_on=None, bare_share=None):
    """Wall exposure (steep bare rock) and scour exposure (gentle rock under thick ice at the glacial maximum, where the
    same blocks give knock-and-lochan relief instead of cliffs). Returns (w, w_wall, w_scour, smoothed slope)."""
    e = c["exposure"]
    hs = ndi.gaussian_filter(h, e["smooth_m"] / (2 * dx))
    s = slope_deg(hs, dx)
    a, b = e["slope_deg"]
    if c.get("walls_only"):                          # steep rock only: nothing on ground gentler than walls_min_deg
        a = max(a, e["walls_min_deg"])
        b = max(b, a + 6)
        bare, scour = None, None
    ww = smooth01((s - a) / (b - a))
    if bare is not None:
        ww = np.maximum(ww, e["bare_floor"] * bare.astype(float) * smooth01((s - 12) / 10))
    cover = np.exp(-np.maximum(sed, 0) / e["sed_m"])
    ww = ww * cover
    if bare_share is not None:                       # soil-mantled, forested land (West): only where the 8 m soil step says
        ww = np.minimum(ww, smooth01(bare_share / e["bare_full"]))   # ... bare rock (cliffs, knob faces, sea cliffs)
    ws = np.zeros(h.shape)
    sc = c.get("scour", {})
    if sc.get("enabled") and scour is not None and ice_on is not None:
        ws = np.clip(scour, 0, 1) * ice_on * (1 - smooth01((s - sc["max_deg"] + 4) / 8)) * cover
    if water.any():
        d = ndi.distance_transform_edt(~water) * dx
        f = smooth01(d / e["water_m"] - 0.5)
        ww, ws = ww * f, ws * f
    return np.maximum(ww, ws), ww, ws, s


def ice_factor(h, ice_max, h64, dx, c):
    """Amplitude by the side a face turns to the glacial-maximum ice flow: plucked lee faces blocky, stoss smooth."""
    ic = c["ice"]
    if ice_max is None:
        return np.ones(h.shape)
    surf = ndi.gaussian_filter((h64 if h64 is not None else h) + ice_max, ic["flow_smooth_m"] / dx / 2)
    gy, gx = np.gradient(surf, dx)
    m = np.hypot(gx, gy) + 1e-9
    vx, vy = -gx / m, -gy / m
    g = ndi.gaussian_filter(h, 80 / dx)
    gy, gx = np.gradient(g, dx)
    m = np.hypot(gx, gy) + 1e-9
    fx, fy = -gx / m, -gy / m                      # the way a face looks (down its fall line)
    cosang = fx * vx + fy * vy
    f = ic["side"] + (ic["lee"] - ic["side"]) * np.clip(cosang, 0, 1) + (ic["stoss"] - ic["side"]) * np.clip(-cosang, 0, 1)
    on = smooth01(ice_max / ic["min_ice_m"] - 0.5)
    return 1 + (f - 1) * on, vx, vy, on


# ---------------------------------------------------------------- knock-and-lochan on ice-scoured gentle rock

def scour_relief(X, Y, vx, vy, joint_az, c, salt):
    """Knobs and rock basins on gentle rock the ice scoured (Lewis, Assynt, Hardangervidda's edge): rock is cut by three
    steep joint sets (the map's two and one between them) into blocks 100 to 300 m across; the ice quarried along the
    joints (the troughs that hold the lochans) and abraded each block into a rounded knob, gentle on its up-ice side and
    plucked steep on its down-ice side. Each block has its own height (some are basins) and its own roundness. Returns
    the change of height (m) before the scour exposure is applied."""
    g = c["scour"]
    sets = [joint_az[0], joint_az[1], 0.5 * (joint_az[0] + joint_az[1]) + 90.0]
    js, fs, dots = [], [], []
    for i, az in enumerate(sets):
        a = np.deg2rad(az)
        sp = g["spacing_m"][0] + (g["spacing_m"][1] - g["spacing_m"][0]) * (i / 2.0)
        acr = X * np.cos(a) + Y * np.sin(a) + g["bend_m"] * value_noise(X, Y, 2000.0, salt + np.uint64(300 + i), 2)
        u = acr / sp + g["wander"] * value_noise(X, Y, 700.0, salt + np.uint64(310 + i), 2)
        j = np.floor(u)
        js.append(j.astype(np.int64))
        fs.append(u - j)
        dots.append(np.cos(a) * vx + np.sin(a) * vy)
    # height and shape of each block (the cell of the three sets it lies in)
    hgt = g["amp_m"] * (g["knob_bias"] + (1 - g["knob_bias"]) * (2 * hash01(salt + np.uint64(320), *js) - 1))
    rnd = 0.4 + 0.8 * hash01(salt + np.uint64(321), *js)            # roundness exponent: domes to flat-topped knobs
    # across each joint: a sine profile (zero on the joint: the quarried trough between blocks); along the joint set most
    # nearly across the ice flow, the crest moves down-ice and the down-ice side is steep (plucked)
    k = np.argmax(np.abs(np.stack(dots)), axis=0)
    prof = np.ones(X.shape)
    for i in range(3):
        f = fs[i]
        down = np.where(dots[i] > 0, f, 1 - f)                       # 0 at the up-ice joint, 1 at the down-ice joint
        lee = g["crest"]                                              # crest position, as a share of the block
        stoss = np.where(down < lee, np.sin(0.5 * np.pi * np.clip(down / lee, 0, 1)),
                         np.clip(np.cos(0.5 * np.pi * np.clip((down - lee) / (1 - lee), 0, 1)), 0, 1) ** g["pluck"])
        plain = np.sin(np.pi * f)
        prof = prof * np.where(k == i, stoss, plain)
    return hgt * np.clip(prof, 0, 1) ** (rnd / 3.0)               # geometric mean of the three profiles, then roundness


# ---------------------------------------------------------------- low rock ribs (for the scoured-ground session)

def ribs(X, Y, grain_az_deg=None, strength=1.0, cfg=None):
    """Low rock ribs on ice-scoured gentle rock: crests along the grain (the rock's foliation or main joint set),
    discontinuous, pinching out and wandering, scaled by `strength` (0..1: full on sound rock, none in weak zones).
    X, Y are world metres (any shape); grain_az_deg the crests' compass direction (scalar or array; default the map's
    first joint set). Returns metres to add, mean about zero, with no exposure applied. Keyed only on world position.

    Measured (studies.fabric.measure.rib_crests, crests 0.5 m or more proud): at 8 m, Lewis 112 m apart and 1.7 m high,
    Parry Sound 120 m and 1.8 m, Hardangervidda's edge 112 m and 1.3 m (median); at 2 m the same ground shows ribs
    66 to 76 m apart and 1.0 to 1.2 m high. The grain is mild (crest counts 1.3 to 1.4 times higher across it)."""
    c = (cfg or load_cfg())["ribs"]
    if grain_az_deg is None:
        from sim.tectonics import load_config
        grain_az_deg = load_config()["rock"]["joints"]["azimuths_deg"][0]
    salt = salt_of(c.get("salt", "ribs"))
    a = np.deg2rad(grain_az_deg)
    along = X * np.sin(a) - Y * np.cos(a)
    across = X * np.cos(a) + Y * np.sin(a)
    v = warped_noise(across, along / c["stretch"], 2.0 * c["spacing_m"], salt, 2)
    ridge = np.clip(1 - np.abs(v) / c["ridge_width"], 0, 1) ** c["sharp"]                # crests where v crosses zero
    pinch = smooth01((warped_noise(X, Y, c["pinch_m"], salt + np.uint64(5), 2) + c["pinch_bias"]) / 0.6)
    r = c["height_m"] * ridge * pinch * np.clip(strength, 0, 1)
    return r - c["height_m"] * c["mean_share"] * np.clip(strength, 0, 1)


# ---------------------------------------------------------------- the block search

class Family:
    """One family of planes on the cells of one rock unit."""

    def __init__(self, spec, k, salt, P, joint_az):
        self.kind, self.spec, self.k = spec["kind"], spec, k
        self.salt = salt + np.uint64(101 * (k + 1))
        X, Y = P["X"], P["Y"]
        self.stag = spec.get("stagger", 0.0)
        if self.kind == "zone":                         # rock-mass strength zones stretched along a steep joint set: buttresses and
            a = np.deg2rad(joint_az[spec.get("map_set", 0)] + spec.get("turn_deg", 0.0))      # ... couloirs, smooth slabs and rotten belts
            acr = X * np.cos(a) + Y * np.sin(a)
            along = X * np.sin(a) - Y * np.cos(a)
            v = warped_noise(acr, along / spec.get("stretch", 3.0), spec["wl_m"], self.salt + np.uint64(9), spec.get("octaves", 3))
            self.v = np.tanh(spec.get("edge", 2.0) * v) / np.tanh(spec.get("edge", 2.0) * 0.6)   # sharpened: zones have edges
            self.sp = np.ones(len(X))
            return
        sp = spec.get("spacing_m", spec.get("bed_m"))
        # spacing varies from place to place through a phase that wanders (a ratio of absolute coordinates would draw rings)
        self.sp = np.full(len(X), 0.5 * (sp[0] + sp[1]))
        # the wander stays well under the planes' own gradient, so no trace closes on itself into a loop
        self.phase = 0.5 * (sp[1] - sp[0]) / self.sp[0] * value_noise(X, Y, 1800.0, self.salt + np.uint64(7), 2)
        if self.kind == "bedding":                      # bed partings wander and die out: no ruled lines across a face
            self.base = P["s0"] + spec.get("warp_m", 0.0) * value_noise(X, Y, spec.get("warp_wl_m", 300.0), self.salt + np.uint64(5), 2)
            self.fade = np.clip(0.5 + 1.2 * value_noise(X, Y, spec.get("fade_wl_m", 500.0), self.salt + np.uint64(6), 2), 0, 1)
        elif self.kind == "sheeting":
            self.base = -P["hs"]
        else:                                           # steep joint: strike from the map's joint set plus a turn
            a = np.deg2rad(joint_az[spec.get("map_set", 0)] + spec.get("turn_deg", 0.0))
            dip = np.deg2rad(spec["dip_deg"])
            # joints bend gently: a sideways wander of bend_m over 3 km (a rotation of absolute world coordinates, tried
            # first, swung traces through kilometres and drew whorls)
            acr = X * np.cos(a) + Y * np.sin(a) + spec.get("bend_m", 120.0) * value_noise(X, Y, 3000.0, self.salt + np.uint64(3), 2)
            self.nx, self.ny = np.full(len(X), np.cos(a)), np.full(len(X), np.sin(a))
            self.along = X * np.sin(a) - Y * np.cos(a)
            self.zc = np.cos(dip)
            warp = spec.get("warp_m", 0.0) * value_noise(X, Y, spec.get("warp_wl_m", 300.0), self.salt + np.uint64(5), 2)
            self.base = acr * np.sin(dip) + warp

    def coord(self, z, sel, other):
        """Plane coordinate in spacings at height z on cells sel, staggered by the index of the family before."""
        if self.kind == "joint":
            p = self.base[sel] + z * self.zc
        else:
            p = self.base[sel] + z
        u = p / self.sp[sel] + self.phase[sel]
        if other is not None and self.stag:
            u = u + self.stag * hash01(self.salt + np.uint64(11), other)
        return u


def block_r(P, fams, contr, slots, spec, cells, zl, ampl, salt, tables, recs):
    """Quarry depth of the block at height zl in each cell, in units of the unit's amplitude (+ deeper, - stands proud)."""
    idx_all = []
    r = np.zeros(len(cells))
    other = None
    rough = np.ones(len(cells))
    for f, cf, (weak, slot_m, slot_w) in zip(fams, contr, slots):
        if f.kind == "zone":
            zv = f.v[cells]
            wallw = 1 - P["sc"][cells] if P.get("sc") is not None else 1.0     # buttresses are wall forms
            r += cf * zv * wallw
            rough *= 1 + f.spec.get("rough", 0.0) * np.clip(zv, -1, 1)
            continue
        u = f.coord(zl, cells, other)
        j = np.floor(u).astype(np.int64)
        if f.kind == "bedding" and P.get("sc") is not None:   # on scoured ground beds do not split blocks (no rings where
            jb = np.where(P["sc"][cells] > 0.5, 0, j)          # ... folded beds cross near-flat rock)
        else:
            jb = j
        idx_all.append(jb)
        if f.kind == "bedding":                         # hard beds thin out and pinch along strike: contrast fades in and out
            hard = hash01(f.salt, j) < f.spec["share_hard"]
            sh = f.spec["share_hard"]
            bcut = 1 - spec.get("scour_bed_cut", 0.0) * P["sc"][cells] if P.get("sc") is not None else 1.0
            r += cf * bcut * f.fade[cells] * np.where(hard, -1.0, sh / (1 - sh))
        elif cf:
            r += cf * (2 * hash01(f.salt + np.uint64(1), j, *(idx_all[:-1])) - 1)
        if weak > 0:
            fr = u - j
            near = np.where(fr < 0.5, j, j + 1)
            d = np.minimum(fr, 1 - fr) * f.sp[cells]
            gate = hash01(f.salt + np.uint64(2), near) < weak
            if f.kind == "joint":       # a weak zone runs some hundreds of metres, then dies out
                seg = np.floor(f.along[cells] / 400.0)
                gate &= hash01(f.salt + np.uint64(4), near, seg) < 0.8
            sw_ = 1 - spec.get("scour_slot_cut", 0.75) * P["sc"][cells] if P.get("sc") is not None else 1.0  # shallow troughs on scoured ground
            r += sw_ * np.where(gate, slot_m * np.clip(1 - d / slot_w, 0, 1), 0.0) / np.maximum(ampl, 1e-6)
        other = jb
    if idx_all:
        quiet = 1 - spec.get("scour_quiet", 0.0) * P["sc"][cells] if P.get("sc") is not None else 1.0
        r += quiet * rough * (2 * hash01(salt + np.uint64(17), *idx_all) - 1)
    if P.get("sc") is not None and spec.get("scour_ramp", 0):    # roches moutonnees: each block rises gently down-ice and
        best, q = np.zeros(len(cells)), np.zeros(len(cells))     # ... breaks off at its down-ice joint (plucked lee face)
        js = []
        for f in fams:
            if f.kind != "joint":
                continue
            u = f.coord(zl, cells, None)
            js.append(np.floor(u).astype(np.int64))
            fr = u - js[-1]
            dot = f.nx[cells] * P["vx"][cells] + f.ny[cells] * P["vy"][cells]
            take = np.abs(dot) > best
            q = np.where(take, np.where(dot > 0, fr, 1 - fr), q)
            best = np.where(take, np.abs(dot), best)
        # each joint block its own knob: most low, a few prominent (no washboard of equal ramps)
        size = hash01(salt + np.uint64(29), *js) ** 2 if js else 1.0
        r += spec["scour_ramp"] * P["sc"][cells] * size * (0.5 - q)
    if tables:                                          # the map's own hard and soft units at this height
        hk = np.zeros(len(cells))
        rs = recs
        s = zl + P["s0"][cells]
        for ti in np.unique(rs):
            if ti < 0:
                continue
            m = rs == ti
            t = tables[ti]
            ui = np.minimum(np.searchsorted(t["thick"], np.mod(s[m], t["thick"][-1]), side="right"), len(t["thick"]) - 1)
            hk[m] = t["lk"][ui]
        r += spec["hard_gain"] * np.clip(hk, -1.5, 1.5)
    return r


def quarry(P, fams, spec, sel, w, zstep, salt, tables, rec):
    """New ground for the cells sel: the highest z whose block is kept, i.e. (h0 - z) >= w * r(block)."""
    h0 = P["h0"][sel]
    wv = w[sel]
    amp = spec["amp_m"] * P["ice"][sel]
    contr = [f.spec.get("contrast", 0.0) for f in fams]
    slots = [(f.spec.get("weak", 0.0), f.spec.get("slot_m", 0.0), f.spec.get("slot_w_m", 6.0)) for f in fams]
    rmax = amp * (1.0 + sum(contr) + spec["hard_gain"] * 1.5) + max([s[1] for s in slots] + [0.0])
    top = h0 + wv * rmax
    bot = h0 - wv * rmax
    nstep = int(np.ceil((2 * rmax * wv).max() / zstep)) + 2
    found = np.zeros(len(h0), bool)
    znew = bot.copy()
    rec_s = rec[sel]
    for i in range(nstep):
        z = top - i * zstep
        live = ~found & (z >= bot - zstep)
        if not live.any():
            break
        L = np.where(live)[0]
        zl = z[L]
        r = block_r(P, fams, contr, slots, spec, sel[L], zl, amp[L], salt, tables, rec_s[L])
        R = np.clip(wv[L] * amp[L] * r, -spec.get("max_raise_m", 40.0), spec.get("max_cut_m", 60.0))
        ok = (h0[L] - zl) >= R
        if ok.any():
            Lk = L[ok]
            # inside a block the face is h0 - R; at a block boundary it is the boundary (within one step)
            zs = np.minimum(zl[ok] + zstep, h0[L][ok] - R[ok]) if i else h0[L][ok] - R[ok]
            znew[Lk] = np.maximum(zl[ok], zs) if i else np.minimum(top[Lk], zs)
            found[Lk] = True
    return znew


# ---------------------------------------------------------------- gullies along weak lines

def drainage_area(h, sea, dx):
    """Drainage area (m2) by steepest descent on the depression-filled ground (sim/ice.c's router)."""
    from sim import ice
    z = np.ascontiguousarray(np.where(sea, np.minimum(h, 0), h), np.float64)
    zf, recv, order, _ = ice.route(z, dx, eps=0.0)
    N = z.size
    Q, W = np.zeros(N), np.zeros(N)
    M = np.ones(N)
    ice._lib().ice_balance(order, np.ascontiguousarray(recv, np.int32), M, np.zeros(N, np.uint8), Q, W, N, float(dx), 1.0, 1.0, 0.3)
    return Q.reshape(z.shape)


def mfd_area(z, dx, iters, p=1.5, stop=None):
    """Drainage area (m2) with flow split among all lower neighbours by slope^p (Freeman 1991), relaxed for `iters`
    steps, so it holds for flow paths up to about iters cells (hillslopes and walls). No grid-aligned lines on planes."""
    ny, nx = z.shape
    zp = np.pad(z, 1, mode="edge")
    F = []
    tot = np.zeros(z.shape)
    for dy, dxx in D8:
        nb = zp[1 + dy:1 + dy + ny, 1 + dxx:1 + dxx + nx]
        sl = np.clip((z - nb) / (dx * np.hypot(dy, dxx)), 0, None) ** p
        F.append(sl)
        tot += sl
    tot = np.where(tot > 0, tot, 1.0)
    F = [f / tot for f in F]
    if stop is not None:
        F = [np.where(stop, 0.0, f) for f in F]
    A = np.full(z.shape, dx * dx)
    for _ in range(iters):
        An = np.full(z.shape, dx * dx)
        for (dy, dxx), f in zip(D8, F):
            q = np.pad(A * f, 1)
            An += q[1 - dy:1 - dy + ny, 1 - dxx:1 - dxx + nx]
        if np.allclose(An, A, rtol=1e-4):
            break
        A = An
    return A


def carve(h, weak_m, w, depth_m, water, dx, c):
    """Gullies where flow and falling rock gather, steered by the rock's weak lines: route flow (split among all lower
    neighbours) on the ground with the fabric's quarry depth taken off, so weak rock draws it; cut a gully where flow
    converges more than on the open wall around it, to a depth that grows with that convergence and with drainage area;
    give it V sides at side_deg so spurs stand sharp between gullies. Returns the lowering (m) and the area."""
    g = c["carve"]
    hr = ndi.gaussian_filter(h - g["weak_route"] * weak_m, g["route_smooth_m"] / dx / 2)
    A = mfd_area(hr, dx, g["iters"], g["mfd_p"], stop=water)
    conv = A / (ndi.gaussian_filter(A, g["conv_m"] / dx / 2) + dx * dx)
    la = np.log(np.maximum(A, 1.0))
    head = smooth01((la - np.log(g["a_head_m2"])) / (np.log(g["a_full_m2"]) - np.log(g["a_head_m2"])))
    cv = smooth01((np.log(conv) - np.log(g["conv"][0])) / (np.log(g["conv"][1]) - np.log(g["conv"][0])))
    weak01 = smooth01(0.5 + weak_m / (2 * g["weak_ref_m"]))
    L = depth_m * head * cv * w * (1 - g["weak_gain"] + 2 * g["weak_gain"] * weak01)
    L = np.minimum(L, g.get("max_share", 1.3) * depth_m)
    L[water] = 0.0
    step = dx * np.tan(np.deg2rad(g["side_deg"]))
    for _ in range(int(np.ceil(L.max() / step)) + 2):
        L2 = np.maximum(L, (ndi.maximum_filter(L, 3) - step) * (w > 0.02))
        if np.allclose(L2, L):
            break
        L = L2
    if g.get("recentre", True):                       # the 64 m ground is the wall's mean surface: spurs stand above it, gullies
        L = L - ndi.gaussian_filter(L, g["recentre_m"] / dx / 2) * w     # ... below, so the wall keeps its place
    return L, A


def d8_local(z, dx):
    """Steepest-descent receiver (flat index, -1 at pits and the edge) and the slope to it."""
    ny, nx = z.shape
    zp = np.pad(z, 1, mode="constant", constant_values=np.inf)
    best = np.zeros(z.shape)
    recv = np.full(z.shape, -1, np.int64)
    flat = np.arange(z.size).reshape(z.shape)
    fp = np.pad(flat, 1, mode="constant", constant_values=-1)
    for dy, dxx in D8:
        nb = zp[1 + dy:1 + dy + ny, 1 + dxx:1 + dxx + nx]
        sl = (z - nb) / (dx * np.hypot(dy, dxx))
        b = sl > best
        best = np.where(b, sl, best)
        recv = np.where(b, fp[1 + dy:1 + dy + ny, 1 + dxx:1 + dxx + nx], recv)
    return recv.ravel().astype(np.int32), best


def incise(h, K, w, depth_m, water, tan, dx, c):
    """A short run of channel cutting on bare rock, with no soil creep to round it off: flow is routed on the current
    ground (rough after the block step, so it is not tied to straight grid lines), cuts in proportion to the rock's
    erodibility K (weak lines fast, strong blocks slow), area^0.5 and slope, and faces left steeper than the rock holds
    fail back (trim). Gullies find the weak rock and spurs stay sharp between them. Returns the new ground."""
    from sim import ice
    g = c["incise"]
    z = h.copy()
    n = g["steps"]
    dt = 1.0 / (n * np.sqrt(g["a_full_m2"]))
    cap = g.get("max_share", 1.3) * depth_m
    keep = (w < 0.02) | water
    for _ in range(n):
        # plain steepest descent with no pit filling: a cell's area is the sum of the ground above it and nothing else,
        # so overlapping tiles agree wherever they share the ground upslope
        zr = ndi.gaussian_filter(np.where(water, np.minimum(z, 0), z), g.get("route_sigma_cells", 1.0))
        recv, S = d8_local(zr, dx)
        N = z.size
        order = np.argsort(zr, axis=None, kind="stable").astype(np.int32)
        Q, W = np.zeros(N), np.zeros(N)
        ice._lib().ice_balance(order, recv, np.ones(N), np.zeros(N, np.uint8), Q, W, N, float(dx), 1.0, 1.0, 0.3)
        A = Q.reshape(z.shape)
        S = np.clip(S, 0, 2)
        la = np.log(np.maximum(A, 1))
        head = smooth01((la - np.log(g["a_head_m2"])) / np.log(4.0))
        tail = 1 - smooth01((la - np.log(g["a_valley_m2"])) / np.log(4.0))     # valley streams are the erosion kernel's
        E = depth_m * K * np.sqrt(np.minimum(A, g["a_full_m2"])) * S * head * tail * w * dt
        zr_ = zr.ravel()
        drop = np.where(recv >= 0, zr_ - zr_[np.maximum(recv, 0)], 0.0).reshape(z.shape)
        E = np.minimum(E, 0.8 * np.clip(drop, 0, None))                         # never below the cell it drains to
        z = z - E
        z = trim(z, tan, dx, keep, iters=6)
        z = np.maximum(z, h - cap)                                               # no cell lowered more than the cap in all
    return z


# ---------------------------------------------------------------- trimming and scree

def trim(h, tan, dx, keep, iters=30):
    """Lower any cell standing more than tan x distance above a neighbour (faces steeper than the rock holds)."""
    h = h.copy()
    for _ in range(iters):
        lim = np.full(h.shape, np.inf)
        for dy in (-1, 0, 1):
            for dxx in (-1, 0, 1):
                if dy == 0 and dxx == 0:
                    continue
                d = dx * np.hypot(dy, dxx)
                nb = np.roll(np.roll(h, dy, 0), dxx, 1)
                lim = np.minimum(lim, nb + tan * d)
        lim[0, :] = lim[-1, :] = lim[:, 0] = lim[:, -1] = np.inf
        new = np.where(keep, h, np.minimum(h, lim))
        if np.allclose(new, h):
            break
        h = new
    return h


def scree(h, debris, water, dx, c):
    """Run loose rock down the fall line; at each cell a share comes to rest, more on gentler ground, then the deposit
    is relaxed to the angle of repose. Rock reaching water is lost to it (the coast and lake shores stay)."""
    t = c["talus"]
    ny, nx = h.shape
    best = np.full(h.shape, 0.0)
    recv = np.full(h.shape, -1, np.int64)
    flat = np.arange(h.size).reshape(h.shape)
    hp = np.pad(h, 1, mode="edge")
    fp = np.pad(flat, 1, mode="edge")
    for dy, dxx in D8:
        nb = hp[1 + dy:1 + dy + ny, 1 + dxx:1 + dxx + nx]
        s = (h - nb) / (dx * np.hypot(dy, dxx))
        better = s > best
        best = np.where(better, s, best)
        recv = np.where(better, fp[1 + dy:1 + dy + ny, 1 + dxx:1 + dxx + nx], recv)
    ang = np.degrees(np.arctan(best))
    rest = np.clip((t["stop_deg"] + 2 - ang) / 6, 0.0, 1.0)         # share that stops in a cell: 1 on gentle ground, 0 on walls
    rest = np.where(recv < 0, 1.0, rest).ravel()
    recv = recv.ravel()
    wat = water.ravel()
    carry = debris.ravel().astype(np.float64).copy()
    dep = np.zeros(h.size)
    for _ in range(t["hops"]):
        if carry.max() < 1e-3:
            break
        stop = carry * rest
        stop[wat] = 0.0
        dep += stop
        move = carry - stop
        move[wat] = 0.0
        carry = np.bincount(np.where(recv >= 0, recv, np.arange(h.size)), move, h.size)
    dep = dep.reshape(h.shape)
    # relax to the angle of repose (only the loose layer moves)
    tan = np.tan(np.deg2rad(t["repose_deg"]))
    g = h + dep
    for _ in range(40):
        moved = False
        for dy, dxx in D8[:4] + D8[4:]:
            nb = np.roll(np.roll(g, dy, 0), dxx, 1)
            ex = (g - nb) - tan * dx * np.hypot(dy, dxx)
            m = (ex > 0.05) & (dep > 0)
            if not m.any():
                continue
            mv = np.minimum(ex / 4, dep) * m
            dep -= mv
            back = np.roll(np.roll(mv, -dy, 0), -dxx, 1)
            dep += back
            g = h + dep
            moved = True
        if not moved:
            break
    dep[water] = 0.0
    return dep


# ---------------------------------------------------------------- the whole step

def apply(h, sed, ocean, units, unit_names, x0, z0, dx, cfg=None, lake=None, ice_max=None, h64=None, bare=None,
          world=None, joint_az=None, scour=None, bare_share=None, log=print):
    """Return (new h, new sed, fields) for an 8 m tile. h is ground height (m), sed loose cover (m), x0/z0 the tile's
    world origin (m). `world` (sim.tectonics.World) is built here when not given."""
    t0 = time.time()
    c = cfg or load_cfg()
    salt = salt_of(c["seed_salt"])
    ny, nx = h.shape
    water = ocean.copy()
    if lake is not None:
        water |= lake
    X = x0 + (np.arange(nx) + 0.5) * dx
    Y = z0 + (np.arange(ny) + 0.5) * dx
    XX, YY = np.meshgrid(X, Y)
    if ice_max is not None:
        ice, vx, vy, ice_on = ice_factor(h, ice_max, h64, dx, c)
    else:
        ice, vx, vy, ice_on = np.ones(h.shape), np.zeros(h.shape), np.zeros(h.shape), np.zeros(h.shape)
    w, w_wall, w_scour, slope_s = exposure(h, sed, water, dx, c, bare, scour, ice_on, bare_share)
    scour_share = np.zeros(h.shape)                    # the block step works on walls; scoured ground gets scour_relief
    w = w_wall
    # the map's beds and joint azimuths
    if joint_az is None:
        from sim.tectonics import load_config
        joint_az = load_config()["rock"]["joints"]["azimuths_deg"]
    if world is False:                                  # no map design (tests): flat beds, no hard and soft units
        s0, rec, tables = np.zeros(h.shape), np.full(h.shape, -1, np.int16), []
    else:
        s0, rec, tables = cached_beds(world, x0, z0, dx, h.shape, c)
    t_beds = time.time() - t0
    hs_by = {}
    out = h.astype(np.float64).copy()
    stats = dict(units={})
    on = (w > 0.02) & ~water
    groups = []
    weak_m = np.zeros(h.shape)
    depth = np.zeros(h.shape)
    wr = w.ravel()
    CH = 200_000
    for ui, name in enumerate(unit_names):
        cells = on & (units == ui)
        n = int(cells.sum())
        if not n:
            continue
        spec = c["units"].get(name, c["units"]["default"])
        fm = tuple(f.get("follow_m", 0) for f in spec["families"] if f["kind"] == "sheeting")
        for fmv in fm:
            if fmv not in hs_by:
                hs_by[fmv] = ndi.gaussian_filter(h.astype(np.float64), fmv / dx / 2)
        idx = np.flatnonzero(cells)
        sc_ = scour_share.ravel()[idx]
        ampmul = 1 + (spec.get("scour_amp_m", spec["amp_m"]) / spec["amp_m"] - 1) * sc_
        P = dict(X=XX.ravel()[idx], Y=YY.ravel()[idx], h0=h.ravel()[idx].astype(np.float64), s0=s0.ravel()[idx].astype(np.float64),
                 ice=ice.ravel()[idx] * ampmul, hs=hs_by[fm[0]].ravel()[idx] if fm else None,
                 sc=sc_, vx=vx.ravel()[idx], vy=vy.ravel()[idx])
        usalt = salt + np.uint64(1000 * (ui + 1))
        fams = [Family(f, k, usalt, P, joint_az) for k, f in enumerate(spec["families"])]
        recs = rec.ravel()[idx]
        contr = [f.spec.get("contrast", 0.0) for f in fams]
        slots = [(f.spec.get("weak", 0.0), f.spec.get("slot_m", 0.0), f.spec.get("slot_w_m", 6.0)) for f in fams]
        amp = spec["amp_m"] * P["ice"]
        R0 = np.empty(len(idx))
        for s_ in range(0, len(idx), CH):
            cc = np.arange(s_, min(s_ + CH, len(idx)))
            R0[cc] = amp[cc] * block_r(P, fams, contr, slots, spec, cc, P["h0"][cc], amp[cc], usalt, tables, recs[cc])
        weak_m.ravel()[idx] = R0 * wr[idx]
        depth.ravel()[idx] = spec.get("gully_m", 0.0) * ice.ravel()[idx] * (1 - sc_)
        groups.append((ui, name, n, idx, P, fams, spec, usalt, recs))
    lower = np.zeros(h.shape)
    if c.get("carve", {}).get("enabled") and depth.any():
        lower, _ = carve(h, weak_m, w, depth, water, dx, c)
        out = out - lower
    stats["carve"] = dict(mean_m=round(float(lower[on].mean()), 2) if on.any() else 0.0, max_m=round(float(lower.max()), 1),
                          min_m=round(float(lower.min()), 1))
    for ui, name, n, idx, P, fams, spec, usalt, recs in groups:
        P["h0"] = out.ravel()[idx].copy()
        h_c = P["h0"].copy()
        sel = np.arange(len(idx))
        znew = np.empty(len(idx))
        for s_ in range(0, len(idx), CH):
            ss = sel[s_:s_ + CH]
            znew[s_:s_ + CH] = quarry(P, fams, spec, ss, wr[idx] * c.get("quarry_share", 1.0), c["search_m"], usalt, tables, recs)
        out.ravel()[idx] = znew
        stats["units"][name] = dict(cells=n, mean_change_m=round(float((znew - h.ravel()[idx]).mean()), 2),
                                    quarry_change_m=round(float((znew - h_c).mean()), 2))
        log(f"  fabric {name}: {n} cells, mean change {stats['units'][name]['mean_change_m']} m", flush=True)
    if c.get("quarry_recentre_m"):                     # the top kept block favours the proudest one: take the local mean change
        dq = np.where(on, out - h, 0.0)                  # ... back out so the wall keeps its place (300 m)
        sig = c["quarry_recentre_m"] / dx / 2
        wsum = ndi.gaussian_filter(on.astype(float), sig)
        out = out - np.where(on, ndi.gaussian_filter(dq, sig) / np.maximum(wsum, 1e-3), 0.0) * w
    if c.get("incise", {}).get("enabled") and depth.any():
        tan_i = np.full(h.shape, np.tan(np.deg2rad(c["units"]["default"]["trim_deg"])))
        for ui, name in enumerate(unit_names):
            if c["units"].get(name):
                tan_i[units == ui] = np.tan(np.deg2rad(c["units"][name]["trim_deg"]))
        if c.get("no_steepen_over_deg"):
            tan_i = np.minimum(tan_i, np.tan(np.deg2rad(np.maximum(c["no_steepen_over_deg"], slope_deg(h, dx) + 2.0))))
        gi = c["incise"]
        # gullies only on crush zones and weak lines (rock breaking along them, not running water rilling a smooth wall),
        # and only on walls: none under min_deg
        K = gi["k_base"] + smooth01((weak_m - gi["weak_thr_m"]) / gi["weak_ref_m"])
        K = K * smooth01((slope_s - gi["min_deg"]) / 6)
        w_inc = w
        before = out.copy()
        out = incise(out, K, w_inc, depth, water, tan_i, dx, c)
        cutm = before - out
        if gi.get("lip_m"):                            # couloir heads eat back into the gentle lip above a wall, unevenly
            wall = w > 0.5
            if wall.any():
                dist = ndi.distance_transform_edt(~wall) * dx
                lo, hi = gi["lip_m"]
                dlim = lo + (hi - lo) * 0.5 * (1 + value_noise(XX, YY, gi.get("lip_wl_m", 150.0), salt + np.uint64(400), 2))
                lip = (w < 0.5) & ~water & (dist < dlim)
                L = np.where(wall & (cutm > gi.get("lip_min_cut_m", 8.0)), cutm, 0.0)
                step = dx * np.tan(np.deg2rad(gi.get("lip_head_deg", 40.0)))
                for _ in range(int(hi / dx) + 2):     # each head's hollow reaches back with walls at lip_head_deg
                    L = np.where(lip, np.maximum(L, ndi.maximum_filter(L, 3) - step), L)
                L = np.where(lip, np.clip(L, 0, gi.get("lip_max_m", 50.0)), 0.0)
                out = out - L
                cutm = cutm + L
                stats["lip"] = dict(km2=round(float((L > 1).sum() * dx * dx / 1e6), 2), max_m=round(float(L.max()), 1))
        if c["incise"].get("recentre", True):
            out = out + ndi.gaussian_filter(cutm, c["incise"]["recentre_m"] / dx / 2) * w
        lower = lower + cutm
        stats["incise"] = dict(mean_m=round(float(cutm[on].mean()), 2) if on.any() else 0.0, max_m=round(float(cutm.max()), 1))
    if w_scour.any():
        dzs = scour_relief(XX, YY, vx, vy, joint_az, c, salt)
        dzs = ndi.gaussian_filter(dzs, c["scour"]["round_m"] / dx / 2)        # abraded: rounded at the ice's scale
        out = out + w_scour * dzs
        stats["scour"] = dict(km2=round(float((w_scour > 0.5).sum() * dx * dx / 1e6), 1), rms_m=round(float(dzs[w_scour > 0.5].std()), 2) if (w_scour > 0.5).any() else 0.0)
    if c.get("despeckle", True):                       # single-cell pits and spikes (block corners caught by the grid) go;
        med = ndi.median_filter(out, 3)                  # ... step edges, which a median keeps, stay
        out = np.where(on, med, out)
    t_q = time.time() - t0
    # faces steeper than the rock holds at 8 m
    removed = np.clip(h - lower - out, 0, None)                     # block quarry; the gullies' rock is counted apart
    lower_cut = np.clip(lower, 0, None)
    if c.get("failure_trim", True):
        tan = np.full(h.shape, np.tan(np.deg2rad(c["units"]["default"]["trim_deg"])))
        for ui, name in enumerate(unit_names):
            spec = c["units"].get(name)
            if spec:
                tan[units == ui] = np.tan(np.deg2rad(spec["trim_deg"]))
        if c.get("no_steepen_over_deg"):             # (West) no face left steeper than it was where it was already steeper than
            s0_ = slope_deg(h, dx)                    # ... this (Mount Finlayson: steepest 48 m 45.7 deg)
            tan = np.minimum(tan, np.tan(np.deg2rad(np.maximum(c["no_steepen_over_deg"], s0_ + 2.0))))
        keep = ~on
        tr = trim(out, tan, dx, keep)
        removed += out - tr
        out = tr
    debris = c["talus"]["share"] * removed + c["talus"].get("gully_share", 0.0) * lower_cut
    dep = scree(out, debris, water, dx, c)
    out = out + dep
    sed2 = np.maximum(sed, 0) + dep
    # no ground above the highest point of the ground before within summit_guard_m (summits keep their height; the
    # regional pass clips 8 m ground to 1.008 x the 64 m summit within 1 km)
    # only round the summits themselves: a guard applied everywhere clipped raised ground into flat rectangles (the
    # square window of the maximum filter), seen by the lead on North's plateau edge
    gm = int(c.get("summit_guard_m", 1000) / dx) | 1
    hm = ndi.maximum_filter(h, gm)
    peaks = (h >= hm) & (h > ndi.minimum_filter(h, gm) + 50)
    near = ndi.distance_transform_edt(~peaks) * dx < c.get("summit_guard_near_m", 200)
    out = np.where(near, np.minimum(out, hm), out)
    # no ground raised near lakes (a raised outlet sill would raise the lake: North's seam test, 19 December)
    if lake is not None and lake.any() and c.get("lake_no_raise_m", 300):
        near = ndi.distance_transform_edt(~lake) * dx < c.get("lake_no_raise_m", 300)
        out = np.where(near, np.minimum(out, h), out)
    # nothing on the sea or lakes changes, and no land is lowered into the sea
    out = np.where(water, h, out)
    out = np.where(~water & (h > 0), np.maximum(out, np.minimum(h, 1.0)), out)
    stats.update(seconds=dict(beds=round(t_beds, 1), quarry=round(t_q - t_beds, 1), total=round(time.time() - t0, 1)),
                 exposed_share=round(float(on.mean()), 3), scree_m3=round(float(dep.sum() * dx * dx)),
                 removed_m3=round(float(removed.sum() * dx * dx)), peak_gb=round(peak_gb(), 2))
    return out.astype(np.float32), sed2.astype(np.float32), dict(w=w.astype(np.float32), dep=dep.astype(np.float32), ice=ice.astype(np.float32), carve=lower.astype(np.float32)), stats


def on_tile(t, h, sed, lake, scour, keep, cfg=None, walls_only=None, log=print):
    """For sim/iceforms.py: the fabric on a tile's haloed 8 m ground (t is iceforms' cut). Returns h, sed, keep (with the
    ground before the fabric and the fabric's fields added) and a short report."""
    names = list(t["world"].cfg["rock"]["units"])
    if walls_only is not None:
        cfg = dict(cfg or load_cfg(), walls_only=bool(walls_only))
    h2, sed2, f, stats = apply(h, sed, t["ocean"], t["units"], names, float(t["x0"]), float(t["z0"]), float(t["dx"]), cfg=cfg,
                               lake=lake if lake is not None else t.get("lake64"), ice_max=t.get("ice_max"), h64=t.get("h64"),
                               world=t["world"], scour=scour, log=log)
    keep = dict(keep, h_before_fabric=np.asarray(h, np.float32), fabric_w=f["w"], fabric_scree=f["dep"], fabric_carve=f["carve"])
    return h2.astype(np.float64), sed2.astype(np.float64), keep, dict(seconds=stats["seconds"], exposed_share=stats["exposed_share"])


def bare_from_fine(path, like=None):
    """The bare-rock share (0..1) from sim/tile_chain.py's output (its surface material shares), placed on the grid of
    the tile `like` (a dict with h, x0, z0, dx) by world position; 0 where the fine file does not reach."""
    f = np.load(path, allow_pickle=False)
    names = [str(n) for n in (f["soil_names"] if "soil_names" in f else f["class_names"])]
    sh = f["soil_shares"] if "soil_shares" in f else f["shares"]
    b = sh[names.index("bare_rock")].astype(np.float32) / 250.0
    if like is None:
        return b
    out = np.zeros(like["h"].shape, np.float32)
    dx = float(like["dx"])
    r = int(round((float(f["z0"]) - float(like["z0"])) / dx))
    c = int(round((float(f["x0"]) - float(like["x0"])) / dx))
    ny, nx = out.shape
    r0, c0 = max(r, 0), max(c, 0)
    r1, c1 = min(r + b.shape[0], ny), min(c + b.shape[1], nx)
    out[r0:r1, c0:c1] = b[r0 - r:r1 - r, c0 - c:c1 - c]
    return out


def run_file(src, dst=None, log=print, fine=None, cfg=None):
    d = dict(np.load(src, allow_pickle=False))
    bare_share = bare_from_fine(fine, d) if fine else None
    from sim.tectonics import load_config
    names = list(load_config()["rock"]["units"])
    h, sed, f, stats = apply(d["h"].astype(np.float64), d.get("sed", np.zeros(d["h"].shape)), d["ocean"].astype(bool), d["units"], names,
                             float(d["x0"]), float(d["z0"]), float(d["dx"]), cfg=cfg, lake=d.get("lake"), ice_max=d.get("ice_max"),
                             h64=d.get("h64"), bare=d.get("bare"), scour=d.get("scour"), bare_share=bare_share, log=log)
    d["h_before_fabric"] = d["h"]
    d["h"], d["sed"] = h, sed
    if "surf" in d:
        d["surf"] = np.maximum(d["surf"], h).astype(np.float32)
    d["fabric_w"], d["fabric_scree"], d["fabric_carve"] = f["w"], f["dep"], f["carve"]
    OUT.mkdir(parents=True, exist_ok=True)
    dst = Path(dst) if dst else OUT / (Path(src).stem + "_fabric.npz")
    np.savez_compressed(dst, **d)
    stats["source"] = str(src)
    dst.with_suffix(".json").write_text(json.dumps(stats, indent=1))
    log(json.dumps(stats))
    return dst


if __name__ == "__main__":
    a = sys.argv[1:]
    fine = None
    if "--fine" in a:                                   # bare rock only, from the 8 m soil step (West: soil-mantled ranges)
        i = a.index("--fine")
        fine = a[i + 1]
        del a[i:i + 2]
    cfg = load_cfg()
    while "--set" in a:                                 # --set key.sub=value (YAML value), e.g. --set no_steepen_over_deg=46
        i = a.index("--set")
        k, v = a[i + 1].split("=", 1)
        o = cfg
        ks = k.split(".")
        for q in ks[:-1]:
            o = o[q]
        o[ks[-1]] = yaml.safe_load(v)
        del a[i:i + 2]
    run_file(a[0], a[1] if len(a) > 1 else None, fine=fine, cfg=cfg)
