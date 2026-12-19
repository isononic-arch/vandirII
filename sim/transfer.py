"""Fine relief from real ground for East's dry country (PROPOSAL, iteration 7; settings in config/east.yaml).

Nick's ruling of 19 December: on East's dry soft-rock hills the 8 m detail comes from a collage of real dry places (the
fine-relief study's candidate B, 9 of 10 measures inside the real range against 5 for our own kernel); on the wet
river-cut ranges our own kernel makes it. This module is B built into the 8 m pass (sim/region.py calls `apply`), in the
brief's five steps:

1. Real ground is split into scales; only the band under about 600 m (Gaussian sigma `split_sigma_m`) is taken.
2. It is laid on our ground in 1.3 km patches on a world lattice, each turned so the real slope's downhill direction
   follows ours, mirrored by a position-keyed coin, rescaled by slope, faded on our valley floors and at the coast. Our
   ground's band over 600 m (its drainage, height range and coast) is kept as it is.
3. The detail is added in proportion to the recipe weight (`recipe_weight`): 1 on dry soft rock, 0 on wet ranges.
4. One unifying erosion pass (the kernel at 8 m, 20,000 model years) joins the patches into one drainage net; then dry
   channels get flat gravel floors (ramblas) and small closed hollows are filled.
5. The 8 m pass routes the water again afterwards (sim/region.py `guide_rivers`), so rivers on the detail join ours.

Every choice is keyed on world position, read from the 64 m whole map (never from the 8 m ground, which differs a little
between boxes): the lattice node, the real window it takes, the turn, the mirror, the amplitude, the valley floors, the
recipe weight, and the kernel's random draws (`origin`). Two overlapping boxes therefore lay the same detail.

No source is a yardstick (studies/east/places.py), and a node takes window (i + b j) mod M of its pool, with b chosen
so the same window comes back as far away as the pool allows (`spread_multiplier`).
"""

from __future__ import annotations

import time
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[1]
CFG = yaml.safe_load((ROOT / "config" / "east.yaml").read_text())
for _item in filter(None, __import__("os").environ.get("VANDIR_EAST_SET", "").split(",")):   # trials without editing the
    _k, _v = _item.split("=", 1)                                                             # file, as VANDIR_SET does for
    _node, *_rest = CFG, *_k.strip().split(".")                                              # planet.yaml:
    for _p in _rest[:-1]:                                                                    # VANDIR_EAST_SET="transfer.recipe=B"
        _node = _node.setdefault(_p, {})
    _node[_rest[-1]] = yaml.safe_load(_v)
CACHE = ROOT / "out" / "east" / "sources"


def smoothstep(x):
    x = np.clip(x, 0, 1)
    return x * x * (3 - 2 * x)


# ---------------------------------------------------------------- the 64 m map on an 8 m box
class Coarse:
    """Whole-map (64 m) rasters read onto an 8 m box exactly as sim/region.Whole.fine does (nested cells, grid_mode), so a
    field read here is the same in every box that covers the same ground."""

    def __init__(self, l0, box, dx):
        self.l0, self.box, self.dx = l0, tuple(int(v) for v in box), int(dx)
        self.D = int(l0["dx"])
        self.gx0, self.gz0 = int(l0["x0"]), int(l0["z0"])

    def cut(self, a, pad):
        d, box = self.D, self.box
        r0, c0 = (box[2] - self.gz0) // d - pad, (box[0] - self.gx0) // d - pad
        r1, c1 = (box[3] - self.gz0) // d + pad, (box[1] - self.gx0) // d + pad
        ny, nx = a.shape
        out = a[max(r0, 0): min(r1, ny), max(c0, 0): min(c1, nx)]
        return np.pad(out, ((max(-r0, 0), max(r1 - ny, 0)), (max(-c0, 0), max(c1 - nx, 0))), mode="edge")

    def fine(self, key_or_array, order=3, pad=3):
        a = self.l0[key_or_array] if isinstance(key_or_array, str) else key_or_array
        f = self.D // self.dx
        z = ndi.zoom(np.asarray(self.cut(np.asarray(a), pad), np.float64 if order else a.dtype), f, order=order, mode="nearest",
                     grid_mode=True)
        return z[pad * f: -pad * f, pad * f: -pad * f]

    def world_xy(self, shape):
        ny, nx = shape
        X = self.box[0] + (np.arange(nx) + 0.5) * self.dx
        Y = self.box[2] + (np.arange(ny) + 0.5) * self.dx
        return np.meshgrid(X, Y)


def unit_names(l0, world=None):
    if world is not None and hasattr(world, "unit_names"):
        return list(world.unit_names)
    from sim.tectonics import load_config
    return list(load_config()["rock"]["units"])


# ---------------------------------------------------------------- which recipe where
def recipe_weight(runoff, units, names, land_ok, dx, cfg=None, rock_smooth_m=None):
    """Weight of B (real detail) against A (our kernel), 0 to 1: dry(runoff) x rock(unit), blurred into a band.
    `runoff` in m/yr as the kernel's rivers get it (map runoff x province share); `land_ok` the cells of the lands
    named in config/east.yaml. Works on any raster (64 m for the whole-East picture, 8 m in the pass)."""
    rc = cfg or CFG["recipe"]
    dry = smoothstep((rc["runoff_wet"] - runoff) / (rc["runoff_wet"] - rc["runoff_dry"]))
    table = np.array([rc["rock"].get(n, rc["rock"]["default"]) for n in names], np.float64)
    rock = table[np.clip(units, 0, len(table) - 1)]
    landf = land_ok.astype(np.float64)
    if rock_smooth_m is not None:                       # 8 m rock: the rock part follows the outcrops (a soft edge of about
        sr = float(rock_smooth_m) / dx                  # rock_smooth_m), the climate part stays a wide band
        rock = ndi.gaussian_filter(rock * landf, sr, mode="nearest") / np.maximum(ndi.gaussian_filter(landf, sr, mode="nearest"), 1e-6)
        dry = ndi.gaussian_filter(dry * landf, rc["smooth_m"] / dx, mode="nearest") / np.maximum(ndi.gaussian_filter(landf, rc["smooth_m"] / dx, mode="nearest"), 1e-6)
        return np.where(land_ok, dry * rock, 0.0)
    s = rc["smooth_m"] / dx
    num = ndi.gaussian_filter(dry * rock * landf, s, mode="nearest")
    den = ndi.gaussian_filter(landf, s, mode="nearest")
    return np.where(land_ok, num / np.maximum(den, 1e-6), 0.0)


# ---------------------------------------------------------------- scales
def lowpass_land(h, land, sigma_m, dx):
    from sim.finetools import lowpass_land as lp
    return lp(h, land, sigma_m, dx)


def downslope(h, land, sigma_m, dx):
    z = lowpass_land(h, land, sigma_m, dx)
    gy, gx = np.gradient(z, dx)
    return np.arctan2(-gy, -gx), np.hypot(gx, gy)


def seed_of(*parts):
    from sim.finetools import seed_of as so
    return so(*parts)


# ---------------------------------------------------------------- the real places, prepared once
class Source:
    """One real place: its fine band, regional downslope and slope, local fine-band size, and slot centres (windows on a
    grid, far enough from the edge and the sea that a turned patch stays on land)."""

    def __init__(self, name, h=None, sea=None, dx=8.0):
        tc = CFG["transfer"]
        self.name = name
        cache = CACHE / f"{name}_s{int(tc['split_sigma_m'])}.npz"      # the band depends on the split
        if h is None and cache.exists():
            d = np.load(cache)
            for k in ("fine", "theta", "slope", "rms", "centres"):
                setattr(self, k, d[k])
            return
        if h is None:
            from studies.east.real import load
            h, sea = load(name)
        land = ~sea & np.isfinite(h)
        h = np.where(np.isfinite(h), h, 0.0).astype(np.float64)
        low = lowpass_land(h, land, tc["split_sigma_m"], dx)
        self.fine = np.where(land, h - low, 0.0).astype(np.float32)
        th, sl = downslope(h, land, tc["aspect_sigma_m"], dx)
        self.theta, self.slope = th.astype(np.float32), sl.astype(np.float32)
        reach = (tc["lattice_m"] + tc["ramp_m"]) / 2 * np.sqrt(2)
        r = int(np.ceil(reach / dx)) + 2
        frac = ndi.uniform_filter(land.astype(np.float32), 2 * r + 1)
        ok = frac > 0.985
        ok[:r], ok[-r:], ok[:, :r], ok[:, -r:] = False, False, False, False
        step = int(round(tc["slot_m"] / dx))
        sub = np.zeros_like(ok)
        sub[r::step, r::step] = True
        self.centres = np.argwhere(ok & sub)
        self.rms = np.sqrt(ndi.gaussian_filter(self.fine.astype(np.float64) ** 2, 100.0 / dx)).astype(np.float32)
        CACHE.mkdir(parents=True, exist_ok=True)
        np.savez(cache, fine=self.fine, theta=self.theta, slope=self.slope, rms=self.rms, centres=self.centres)


def spread_multiplier(M):
    """b in 1..M-1 for which nodes (i, j) sharing (i + b j) mod M lie furthest apart. Returns b and that distance in
    lattice steps."""
    best, bd = 1, 0.0
    V = int(np.sqrt(M)) + 6
    v = np.arange(-V, V + 1)
    v = v[v != 0]
    for b in range(1, M):
        u = (-b * v) % M
        u = np.where(u > M // 2, u - M, u)
        d = min(float(np.min(np.hypot(u, v))), float(M))
        if d > bd:
            best, bd = b, d
    return best, bd


class Pool:
    """The real places of one kind of country, their windows split into slope classes, and the amplitude model."""

    def __init__(self, kind, n_class=None):
        from studies.east.places import places
        self.kind = kind
        self.sources = [Source(p["name"]) for p in places(kind, "src")]
        if not self.sources:
            raise ValueError(f"no sources for {kind}")
        tc = CFG["transfer"]
        n_class = int(n_class or (tc["slope_classes"] if kind == "east_dry" else 1))
        scr = tc.get("straight_screen")
        far = [straight_distance(s.name, scr) if scr else None for s in self.sources]
        reach = float(scr["reach_m"]) if scr else 0.0
        slots = [(k, int(r), int(c), float(s.slope[r, c])) for k, s in enumerate(self.sources) for r, c in s.centres
                 if far[k] is None or far[k][r, c] >= reach]
        sl = np.array([a[3] for a in slots])
        order = np.argsort(sl, kind="stable")
        self.edges = np.quantile(sl, np.linspace(0, 1, n_class + 1))[1:-1]
        self.classes = []
        for part in np.array_split(order, n_class):
            lst = [slots[i] for i in part]
            b, d = spread_multiplier(len(lst))
            self.classes.append((lst, b, d))
        s = np.concatenate([x.slope[::7, ::7].ravel() for x in self.sources])
        r = np.concatenate([x.rms[::7, ::7].ravel() for x in self.sources])
        keep = r > 0
        s, r = s[keep], r[keep]
        e = np.quantile(s, np.linspace(0, 1, 21))
        self.gm = 0.5 * (e[1:] + e[:-1])
        self.gv = np.maximum.accumulate(np.array([np.median(r[(s >= a) & (s <= b)]) for a, b in zip(e[:-1], e[1:])]))

    def g(self, s):
        return np.interp(s, self.gm, self.gv)

    def describe(self, lattice_m):
        return ", ".join(f"{len(c[0])} windows (same window at least {c[2] * lattice_m / 1000:.0f} km apart)" for c in self.classes)


def straight_distance(name, scr, dx=8.0):
    """PROPOSAL. Distance (m) on a real place's raster to the nearest long straight line of strong curvature: a mesa's
    cliff rim, a strike ridge, a river's cut bank, a road cut. Laid on our hills as texture, a turned copy of one reads as
    a ruler-drawn line (Caineville's mesa rim made the lines at tile 1's spot 2), so windows near one are not used.
    Curvature is the Laplacian of the ground over sigma cells; its strongest pct per cent are searched for straight runs
    (probabilistic Hough) at least min_len_m long. Cached in out/east/sources."""
    cache = CACHE / f"{name}_straight.npz"
    key = np.array([float(scr["lap_sigma_cells"]), float(scr["pct"]), float(scr["min_len_m"]), float(scr["gap_cells"])])
    if cache.exists():
        d = np.load(cache)
        if np.array_equal(d["key"], key):
            return d["dist"]
    from skimage.draw import line as dline
    from skimage.transform import probabilistic_hough_line
    from studies.east.real import load
    h, sea = load(name)
    lap = ndi.gaussian_laplace(np.asarray(h, np.float64), float(scr["lap_sigma_cells"]))
    edge = (np.abs(lap) > np.percentile(np.abs(lap), float(scr["pct"]))) & ~sea
    segs = probabilistic_hough_line(edge, threshold=40, line_length=int(round(float(scr["min_len_m"]) / dx)),
                                    line_gap=int(scr["gap_cells"]), rng=1)
    m = np.zeros(h.shape, bool)
    for (c0, r0), (c1, r1) in segs:
        rr, cc = dline(r0, c0, r1, c1)
        m[rr, cc] = True
    dist = (ndi.distance_transform_edt(~m) * dx).astype(np.float32) if m.any() else np.full(h.shape, 1e9, np.float32)
    CACHE.mkdir(parents=True, exist_ok=True)
    np.savez(cache, dist=dist, key=key)
    return dist


_POOLS = {}


def pool(kind):
    if kind not in _POOLS:
        _POOLS[kind] = Pool(kind)
    return _POOLS[kind]


# ---------------------------------------------------------------- the transferred detail
def detail(co, shape, land8, h64, units64, names, area64, ocean64, log=print, units8=None):
    """The transferred fine band on the box (m), before weighting. Returns (detail, record of patches).
    Everything that decides a patch is read from 64 m fields (h64, units64, area64, ocean64 on the 8 m box)."""
    tc = CFG["transfer"]
    dx = float(co.dx)
    land64 = ~ocean64
    theta_t, slope_t = downslope(h64, land64, tc["aspect_sigma_m"], dx)
    kinds = tc["kinds"]
    kind_of_unit = [kinds.get(n, kinds["default"]) for n in names]
    rr_tab = tc.get("rock_rough", {"default": 1.0})
    rock_rough = np.array([float(rr_tab.get(n, rr_tab["default"])) for n in names])
    S, T = float(tc["lattice_m"]), float(tc["ramp_m"])
    half = (S + T) / 2
    ny, nx = shape
    x0, z0 = float(co.box[0]), float(co.box[2])
    acc = np.zeros(shape)
    acc2 = np.zeros(shape)
    rec = []
    i0, i1 = int(np.floor((x0 - half) / S)), int(np.ceil((x0 + nx * dx + half) / S))
    j0, j1 = int(np.floor((z0 - half) / S)), int(np.ceil((z0 + ny * dx + half) / S))
    jit = np.radians(float(tc.get("turn_jitter_deg", 0.0)))
    for j in range(j0, j1 + 1):
        for i in range(i0, i1 + 1):
            X, Y = i * S, j * S
            c0, c1 = int(np.floor((X - half - x0) / dx)), int(np.ceil((X + half - x0) / dx))
            r0, r1 = int(np.floor((Y - half - z0) / dx)), int(np.ceil((Y + half - z0) / dx))
            c0, c1, r0, r1 = max(c0, 0), min(c1, nx), max(r0, 0), min(r1, ny)
            if c1 <= c0 or r1 <= r0 or not land8[r0:r1, c0:c1].any():
                continue
            # the node's own 64 m fields at its world position (a node beyond the box takes the nearest cell inside it: its
            # patch reaches only the outer 650 m of the 8 m pass's 4 km margin, which no tile keeps)
            rc, cc = int(np.clip((Y - z0) / dx, 0, ny - 1)), int(np.clip((X - x0) / dx, 0, nx - 1))
            th, st = float(theta_t[rc, cc]), float(slope_t[rc, cc])
            kind = kind_of_unit[int(units64[rc, cc])]
            P = pool(kind)
            cl = int(np.searchsorted(P.edges, st))
            lst, b, _ = P.classes[cl]
            k, rs, cs, _ = lst[(i + b * j) % len(lst)]
            hsh = seed_of("east", "transfer", i, j)
            mir = bool(hsh & 1)
            th = th + jit * (((hsh >> 8) & 0xFFFF) / 65535.0 * 2 - 1)
            src = P.sources[k]
            ths = float(src.theta[rs, cs])
            rr, ccg = np.mgrid[r0:r1, c0:c1]
            ox = (x0 + (ccg + 0.5) * dx) - X
            oy = (z0 + (rr + 0.5) * dx) - Y
            phi = th - ths
            a, bb = np.cos(-phi), np.sin(-phi)
            sx, sy = a * ox - bb * oy, bb * ox + a * oy
            if mir:
                ca, sa = np.cos(2 * ths), np.sin(2 * ths)
                sx, sy = ca * sx + sa * sy, sa * sx - ca * sy
            coords = [rs + sy / dx, cs + sx / dx]
            f = ndi.map_coordinates(src.fine, coords, order=1, mode="nearest")
            if tc.get("amp_by_cause", False):
                # the texture's strength follows causes a walker can name, never the patch it came from: the real band is
                # divided by its own local size (about 100 m round) and set to the size real dry ground has at our slope
                # (the pool's size-against-slope curve) times a factor for our rock. Taking each patch's own roughness
                # made rounded 1 to 2 km clumps of ravines beside smooth ground (the lead's review of tile 1)
                rsz = ndi.map_coordinates(src.rms, coords, order=1, mode="nearest")
                ur = (units8 if units8 is not None else units64)[r0:r1, c0:c1]          # the 8 m rock: thin beds count
                rf = rock_rough[np.clip(ur, 0, len(rock_rough) - 1)]
                amp = np.clip(P.g(slope_t[r0:r1, c0:c1]) / np.maximum(rsz, 0.25 * float(np.median(P.gv))), *tc["amp_clip_cause"]) * rf
            else:
                ss = ndi.map_coordinates(src.slope, coords, order=1, mode="nearest")
                amp = np.clip(P.g(slope_t[r0:r1, c0:c1]) / np.maximum(P.g(ss), 1e-3), *tc["amp_clip"])
            w = smoothstep((half - np.abs(ox)) / T) * smoothstep((half - np.abs(oy)) / T)
            acc[r0:r1, c0:c1] += w * f * amp
            acc2[r0:r1, c0:c1] += w * w
            rec.append((i, j, kind == "east_lime", k, rs, cs, int(mir), float(np.degrees(phi)), cl))
    d = acc / np.sqrt(np.maximum(acc2, 1e-9))
    # valley floors of the 64 m map keep their floors; detail fades out at the coast of the 64 m map and off the 8 m land
    va = float(tc["valley_km2"])
    damp = 1 - (1 - float(tc["valley_keep"])) * smoothstep(np.log10(np.maximum(area64, 1e-6) / va))
    coast = smoothstep(ndi.distance_transform_edt(land64) * dx / float(tc["coast_taper_m"]))
    d *= damp * coast * land8
    if log:
        for kind in sorted(_POOLS):
            log(f"  transfer pool {kind}: {len(_POOLS[kind].sources)} places, " + _POOLS[kind].describe(S))
        log(f"  transfer: {len(rec)} patches")
    return d, np.array(rec, dtype=np.float64)


# ---------------------------------------------------------------- the unifying pass
def unify(h_start, sed, ocean, K, Sc, P, area64, dx, years, origin, salt, log=print, kd=None):
    """The kernel at 8 m with the fine-relief study's settings (config/relief.yaml `process`), no uplift, wavelengths over
    `nudge_sigma_m` held to the start by a slow uplift or sinking field, an open rim, and the kernel's random draws keyed
    on world position (`origin`, `salt`) so overlapping boxes agree."""
    from sim.lem import Params, step
    from sim.tectonics import load_config
    from sim.finetools import open_rim
    from sim.finetools import RCFG

    pc = dict(RCFG["process"])
    if CFG["transfer"].get("unify_kd") is not None:                 # creep on bare dry ground is slower than on wet ranges
        pc["kd"] = float(CFG["transfer"]["unify_kd"])
    if kd is not None:                                              # a caller's own creep rate (the crater's rock walls)
        pc["kd"] = float(kd)
    h = np.asarray(h_start, np.float64).copy()
    sed = np.asarray(sed, np.float32).copy()
    fixed = ocean.copy()
    fixed[:2], fixed[-2:], fixed[:, :2], fixed[:, -2:] = True, True, True, True
    land = ~ocean
    lo, hi = pc.get("k_fade_km2", (0.3, 3.0))
    fade = np.clip(np.log10(hi / np.maximum(area64, 1e-6)) / np.log10(hi / lo), 0, 1)
    Kf = (K * (1 + (pc["k_factor"] - 1) * fade)).astype(np.float32)
    rb = load_config()["run"]["river_boost"]
    par = Params(m=0.45, p0=1.5, kd=pc["kd"], kw=0.0, keep=0.06, boost_from=rb["from_m3s"], boost_power=rb["power"],
                 boost_max=rb["max"], boost_cut=rb["cut_share"], boost_load=0.0, a_ch=pc["a_ch_m2"], nl_creep=pc["nl_creep"],
                 a_lat=pc["a_lat_km2"], seed=seed_of("relief", "process") % 1000)
    ref = lowpass_land(h, land, RCFG["nudge_sigma_m"], dx)
    nsteps = max(1, int(round(years / pc["dt"])))
    every = int(pc["nudge_every"])
    z = np.zeros(h.shape, np.float32)
    q = None
    t0 = time.time()
    for s in range(0, nsteps, every):
        n = min(every, nsteps - s)
        U = np.where(land & ~fixed, (ref - lowpass_land(h, land, RCFG["nudge_sigma_m"], dx)) / (n * float(pc["dt"])), 0.0).astype(np.float32)
        q, surf, oc, recv = step(h, sed, z.copy(), U, Kf, P, Sc, z, dx, n, float(pc["dt"]), 0.0, par, origin=origin, salt=salt + s)
        open_rim(h, h_start, ocean)
    if log:
        log(f"  unify: {nsteps} steps of {pc['dt']} yr in {time.time() - t0:.0f} s")
    return h, sed, q


def slope_limit_8m(units, names, X, Y):
    """Failure slope (tan) at 8 m per rock (config/relief.yaml sc8_deg), varied with position-keyed noise."""
    from sim.finetools import RCFG, fbm
    deg = np.array([RCFG["sc8_deg"].get(n, RCFG["sc8_deg"]["default"]) for n in names], float)
    Sc = np.tan(np.radians(deg))[units]
    nz = fbm(X, Y, 240.0, 30.0, 3.0, seed_of("relief", "sc8") & 0x7FFFFFFF)
    return (Sc * (1 + RCFG["sc8_noise"] * nz)).astype(np.float32)


# ---------------------------------------------------------------- rambla floors
def drainage_area(h, ocean, dx, origin):
    """Drainage area (km2) over the ground, from the kernel's routing with nothing moved (keyed draws)."""
    from sim.lem import Params, step
    par = Params(kw=0.0, kd=0.0, k_lat=0.0, g=0.0, k_coast=0.0, eps=1e-5)
    z = np.zeros(h.shape, np.float32)
    hh = np.array(h, np.float64)
    q, surf, oc, recv = step(hh, z.copy(), z.copy(), z, z, np.ones(h.shape, np.float32), np.full(h.shape, 1e3, np.float32), z,
                             dx, 1, 1.0, 0.0, par, origin=origin, salt=10 ** 6 + 7)
    return q / 1e6, recv


def rambla_floors(h, sed, ocean, weight, dx, origin):
    """Flat gravel beds in dry channels: width = coef x sqrt(area km2), lowered to the channel's level (the lowest channel
    cell within reach), and covered by gravel. Only where weight > 0, scaled by it. Returns h, sed, floor mask."""
    tc = CFG["transfer"]
    A, _ = drainage_area(h, ocean, dx, origin)
    ch = (~ocean) & (A >= float(tc["rambla_from_km2"])) & (weight > 0.05)
    if not ch.any():
        return h, sed, np.zeros(h.shape, bool)
    width = np.minimum(float(tc["rambla_coef_m"]) * np.sqrt(A), float(tc["rambla_max_m"]))
    half = width / 2
    level = np.full(h.shape, np.inf)
    for r in range(1, int(np.ceil(float(tc["rambla_max_m"]) / 2 / dx)) + 1):
        sel = ch & (half >= r * dx) & (half < (r + 1) * dx)
        if r == 1:
            sel = ch & (half < 2 * dx)
        if not sel.any():
            continue
        src = np.where(sel, h, np.inf)
        yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
        lv = ndi.grey_erosion(src, footprint=(xx * xx + yy * yy) <= r * r + 0.5, mode="constant", cval=np.inf)
        level = np.minimum(level, lv)
    floor = np.isfinite(level) & (level < h) & ~ocean
    with np.errstate(invalid="ignore"):
        dz = np.where(floor, (level + 0.15 - h) * weight, 0.0)        # a gravel bed a little above the low-water line
    dz = np.minimum(dz, 0.0)
    # the level steps down where the lowest channel cell in reach changes: smoothed over about 20 m so the floor falls
    # evenly (one cell of smoothing left a ladder of cross steps along trunk floors), and the banks are steep, not sheer
    dz = np.minimum(ndi.gaussian_filter(dz, 2.5), 0.0)
    h = h + dz
    sed = np.maximum(sed, np.where(floor, 1.5 * weight, 0.0)).astype(np.float32)
    return h, sed, floor & (dz < -0.05)


# ---------------------------------------------------------------- the hook called by sim/region.py
def apply(h, sed, ocean, w, l0, box, dx, origin, log=print, stats=None, years=None):
    """Lay real detail on the dry country of an 8 m box (sim/region.py, `region.transfer`). Returns h, sed and a record
    (weight, detail, floors). Boxes with none of the lands in config/east.yaml come back unchanged."""
    t0 = time.time()
    co = Coarse(l0, box, dx)
    names = unit_names(l0, w)
    lands = list(w.lands)
    ok_ids = [lands.index(n) for n in CFG["lands"] if n in lands]
    land_ok = np.isin(w.land_id, ok_ids) & ~ocean
    if not land_ok.any():
        return h, sed, {}
    runoff = co.fine(l0["runoff"].astype(np.float64), 1) * w.runoff_share
    units64 = co.fine("units", 0).astype(np.int64)
    rsm = CFG["recipe"].get("rock_smooth_8m_m")
    wgt = recipe_weight(runoff, w.rock(h - sed).astype(np.int64) if rsm else units64, names, land_ok, dx, rock_smooth_m=rsm)
    if wgt.max() <= 0.01:
        return h, sed, dict(east_weight=wgt.astype(np.float32))
    h64 = co.fine("h")
    ocean64 = co.fine(l0["ocean"].astype(np.float32), 1) > 0.5
    Pk = np.maximum(runoff, 0.05)
    area64 = np.clip(co.fine(l0["q"].astype(np.float64), 1), 0, None) / Pk / 1e6
    land8 = ~ocean
    d, rec = detail(co, h.shape, land8, h64, units64, names, area64, ocean64, log=log, units8=w.rock(h - sed).astype(np.int64))
    tc = CFG["transfer"]
    recipe = str(tc.get("recipe", "B")).upper()
    if recipe == "C":
        # C: our kernel's own valley network is the skeleton, kept whole; the real detail is only hillside texture between
        # its channels, fading out near every channel, and added on top (nothing of our ground is taken away)
        a8, _ = drainage_area(h, ocean, dx, origin)
        ch = (a8 >= float(tc["c_channel_km2"])) & land8
        dist = ndi.distance_transform_edt(~ch) * dx
        f0, f1 = tc["c_fade_m"]
        hill = smoothstep((dist - float(f0)) / (float(f1) - float(f0)))
        start = np.where(land8, h + wgt * hill * float(tc["c_amp"]) * d, h)
        years = float(tc["c_unify_years"])
        del a8, ch, dist
    else:
        low = lowpass_land(h, land8, tc["split_sigma_m"], dx)
        start = np.where(land8, h + wgt * (low + d - h), h)
        years = years or tc["unify_years"]
    # the unifying pass, over the whole box (its edge is the 8 m pass's 4 km margin away from the tile)
    if years > 0:
        K, _ = w.erodibility(w.rock(start - sed))
        X, Y = co.world_xy(h.shape)
        Sc = slope_limit_8m(w.rock(start - sed), names, X, Y)
        P = runoff.astype(np.float32)
        hu, su, q = unify(start, sed, ocean, K, Sc, P, area64, dx, years, origin, 0, log=log)
    else:
        hu, su = start, np.asarray(sed, np.float32)
    hn = start + wgt * (hu - start)
    sn = np.where(wgt > 0, np.clip(sed + np.minimum(hn - h, 0.0), 0, None) + wgt * np.maximum(su - sed, 0.0), sed).astype(np.float32)
    # gravel beds in dry channels, then small closed hollows filled (the study's clean-up), only where B acts
    hn, sn, floors = rambla_floors(hn, sn, ocean, wgt, dx, origin)
    from sim.finetools import clean_drainage
    g, _, lake = clean_drainage(hn, ocean, dx, float(tc["lake_min_depth_m"]), float(tc["lake_min_area_m2"]))
    act = wgt > 0.01
    hn = np.where(act, g, hn)
    sn = np.where(act, sn + np.maximum(g - hn, 0.0).astype(np.float32), sn)
    if stats is not None:
        stats.setdefault("east", {})["transfer"] = dict(recipe=recipe, seconds=round(time.time() - t0, 1), patches=int(len(rec)),
                                                        weight_mean=round(float(wgt[land_ok].mean()), 3),
                                                        floors_km2=round(float(floors.sum()) * dx * dx / 1e6, 2),
                                                        # every patch: lattice i, j, limestone?, source, row, col, mirrored, turn deg, slope class
                                                        patch_list=[[round(float(v), 1) for v in r] for r in rec])
    log(f"  transfer done in {time.time() - t0:.0f} s; mean weight on East's land {wgt[land_ok].mean():.2f}")
    return hn, sn, dict(east_weight=wgt.astype(np.float32), east_detail=(wgt * d).astype(np.float32), east_floor=floors)
