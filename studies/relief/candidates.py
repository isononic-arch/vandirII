"""The four candidate sources of fine relief, each turning a tile's upsampled 64 m surface into 8 m ground.

A  process only      the project's kernel as a refinement: no uplift, 8 m failure slopes per rock, channel heads, nonlinear
                     creep, long wavelengths held to the 64 m surface by nudging
B  real detail       fine scales (under about 600 m) of real 8 m terrain from several matching places, laid on the 64 m
                     surface in patches turned to follow its downslope direction, rescaled by local slope, then a short
                     unifying erosion pass
C  hybrid            B's surface as the starting roughness for A's full run
D  shaped noise      position-keyed noise, stretched down the slope, sharpened into ridges and damped on valley floors

Every candidate ends with the same drainage clean-up (common.clean_drainage), so every stream runs downhill to the sea, a
lake or the tile edge.
"""

from __future__ import annotations

import time

import numpy as np
from scipy import ndimage as ndi

from studies.relief import common as cm
from studies.relief.common import CFG


def _smoothstep(x):
    x = np.clip(x, 0, 1)
    return x * x * (3 - 2 * x)


def land_of(t):
    return ~t["ocean"]


def coast_taper(t, metres):
    d = ndi.distance_transform_edt(~t["ocean"]) * float(t["dx"])
    return _smoothstep(d / metres)


def base_surface(t):
    """The long-wavelength surface every candidate builds on: the 64 m surface with its upsampling ripple and its own
    sub-kilometre detail removed (CFG split_sigma_m)."""
    return cm.lowpass_land(t["h0"], land_of(t), CFG["split_sigma_m"], float(t["dx"]))


# ---------------------------------------------------------------- the kernel as an 8 m refinement

def run_process(t, h_start, years, log=print, cfg=None):
    """Erode h_start with the kernel at 8 m, with no tectonic uplift, holding wavelengths above CFG nudge_sigma_m to the 64 m
    surface by a slow uplift or sinking field recomputed every nudge_every steps.
    The sea and a 2-cell rim at the tile edge stay fixed. Returns the new surface, the discharge and the sediment depth."""
    from sim.lem import Params, step
    from sim.tectonics import load_config

    pc = dict(CFG["process"], **(cfg or {}))
    dx = float(t["dx"])
    h = np.asarray(h_start, np.float64).copy()
    sed = t["sed0"].astype(np.float32).copy()
    ocean = t["ocean"]
    fixed = ocean.copy()
    fixed[:2], fixed[-2:], fixed[:, :2], fixed[:, -2:] = True, True, True, True
    h_start0 = h.copy()
    land = ~ocean
    # The speed-up stands for the time the fine valley network needs to form. Trunk rivers were graded by the 64 m run, so it
    # fades out with the 64 m drainage area: full below k_fade_km2[0], none above k_fade_km2[1]
    a64 = t["q64"] * 3.156e7 / np.maximum(t["P"], 0.05) / 1e6
    lo, hi = pc.get("k_fade_km2", (0.3, 3.0))
    fade = np.clip(np.log10(hi / np.maximum(a64, 1e-6)) / np.log10(hi / lo), 0, 1)
    K = (t["K"] * (1 + (pc["k_factor"] - 1) * fade)).astype(np.float32)
    Sc = cm.slope_limit_8m(t)
    U = np.zeros(h.shape, np.float32)
    wave, expo = np.zeros(h.shape, np.float32), np.zeros(h.shape, np.float32)
    rb = load_config()["run"]["river_boost"]
    par = Params(m=0.45, p0=1.5, kd=pc["kd"], kw=0.0, keep=0.06, boost_from=rb["from_m3s"], boost_power=rb["power"],
                 boost_max=rb["max"], boost_cut=rb["cut_share"], boost_load=0.0, a_ch=pc["a_ch_m2"], nl_creep=pc["nl_creep"], a_lat=pc["a_lat_km2"],
                 seed=cm.seed_of("relief", "process") % 1000)
    for k in ("g", "s_dep", "k_lat", "keep", "m"):                 # other kernel settings, for trials (--set g=0)
        if k in pc:
            setattr(par, k, float(pc[k]))
    ref = cm.lowpass_land(t["h0"], land, CFG["nudge_sigma_m"], dx)
    nsteps = max(1, int(round(years / pc["dt"])))
    every = int(pc["nudge_every"])
    q = None
    t0 = time.time()
    for s in range(0, nsteps, every):
        n = min(every, nsteps - s)
        # spectral nudge, as slow rock uplift (or sinking): the long-wavelength part the run has drifted from the 64 m surface
        # is put back over the next n steps, so rivers keep cutting through it and stay graded (an instant correction lifted
        # valley floors as smooth bumps and dammed the rivers)
        U = np.where(land & ~fixed, (ref - cm.lowpass_land(h, land, CFG["nudge_sigma_m"], dx)) / (n * float(pc["dt"])), 0.0).astype(np.float32)
        q, surf, oc, recv = step(h, sed, wave, U, K, t["P"], Sc, expo, dx, n, float(pc["dt"]), 0.0, par)
        open_rim(h, h_start0, ocean)
        if log and (s // every) % 5 == 0:
            log(f"  step {s + n}/{nsteps} ({time.time() - t0:.0f} s)")
    return h, q, sed


def open_rim(h, h_start, ocean, w=2):
    """An open tile edge: the outer w cells take the change of the cell just inside them, so a river that cuts down inside
    the tile is not dammed by an edge held at its old height. The sea stays as it is."""
    for k in range(w - 1, -1, -1):
        for a, b in (((k, slice(None)), (k + 1, slice(None))), ((-1 - k, slice(None)), (-2 - k, slice(None))),
                     ((slice(None), k), (slice(None), k + 1)), ((slice(None), -1 - k), (slice(None), -2 - k))):
            new = h_start[a] + (h[b] - h_start[b])
            h[a] = np.where(ocean[a], h_start[a], new)
    h[ocean] = h_start[ocean]


# ---------------------------------------------------------------- A: process only

def cand_a(t, log=print, cfg=None):
    pc = dict(CFG["process"], **(cfg or {}))
    X, Y = cm.world_xy(t)
    rough = pc["roughness_m"] * cm.fbm(X, Y, 64.0, 8.0, 2.5, cm.seed_of("relief", "rough") & 0x7FFFFFFF)
    start = cm.lowpass_land(t["h0"], land_of(t), 40.0, float(t["dx"])) + np.where(land_of(t), rough, 0.0)
    h, q, sed = run_process(t, start, pc["years"], log, cfg)
    return finish(t, h, dict(q=q, sed=sed))


def finish(t, h, extra):
    g, surf, lake = cm.clean_drainage(h, t["ocean"], float(t["dx"]))
    out = dict(h=g.astype(np.float32), surf=surf.astype(np.float32), lake=lake)
    out.update({k: np.asarray(v, np.float32) for k, v in extra.items() if v is not None})
    return out


# ---------------------------------------------------------------- B: real detail transfer

class Source:
    """One real place prepared for transfer: its fine band, its regional downslope and slope, and its slots (windows on a
    grid, far enough from the edge and the sea that a turned patch stays on land)."""

    def __init__(self, name, h, sea, dx=8.0, reach_m=None, slot_m=None):
        tc = CFG["transfer"]
        reach_m = reach_m or (tc["lattice_m"] + tc["ramp_m"]) / 2 * np.sqrt(2)   # a turned patch's corner
        slot_m = slot_m or tc["slot_m"]
        land = ~sea & np.isfinite(h)
        h = np.where(np.isfinite(h), h, 0.0).astype(np.float64)
        self.name = name
        self.low = cm.lowpass_land(h, land, CFG["split_sigma_m"], dx)
        self.fine = np.where(land, h - self.low, 0.0)
        self.theta, self.slope = cm.downslope(h, land, CFG["aspect_sigma_m"], dx)
        r = int(np.ceil(reach_m / dx)) + 2
        frac = ndi.uniform_filter(land.astype(np.float32), 2 * r + 1)
        ok = (frac > 0.985)
        ok[:r], ok[-r:], ok[:, :r], ok[:, -r:] = False, False, False, False
        step = int(round(slot_m / dx))
        sub = np.zeros_like(ok)
        sub[r::step, r::step] = True
        self.centres = np.argwhere(ok & sub)
        self.rms = np.sqrt(ndi.gaussian_filter(self.fine ** 2, 100.0 / dx))
        self.land = land


def spread_multiplier(M, need=16):
    """b in 1..M-1 for which the lattice of nodes (i, j) sharing (i + b j) mod M has the longest shortest vector."""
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


def slot_table(sources, n_class):
    """All slots of all sources, split into n_class slope classes: [(edges), [(slots of class c), b_c, spacing_c]]."""
    allslots = [(k, int(r), int(c), float(src.slope[r, c])) for k, src in enumerate(sources) for r, c in src.centres]
    n_class = max(1, min(n_class, len(allslots)))
    sl = np.array([a[3] for a in allslots])
    order = np.argsort(sl, kind="stable")
    edges = np.quantile(sl, np.linspace(0, 1, n_class + 1))[1:-1]
    classes = []
    for part in np.array_split(order, n_class):
        lst = [allslots[i] for i in part]
        b, d = spread_multiplier(len(lst))
        classes.append((lst, b, d))
    return edges, classes


def amplitude_model(sources):
    """Typical size of the fine band (local rms, m) against regional gradient, pooled over the sources: g(slope)."""
    s = np.concatenate([x.slope[x.land][::7] for x in sources])
    r = np.concatenate([x.rms[x.land][::7] for x in sources])
    edges = np.quantile(s, np.linspace(0, 1, 21))
    mid = 0.5 * (edges[1:] + edges[:-1])
    med = np.array([np.median(r[(s >= a) & (s <= b)]) for a, b in zip(edges[:-1], edges[1:])])
    return mid, np.maximum.accumulate(med)                       # never smaller on steeper ground


def cand_b_detail(t, sources, log=print, salt="b", cfg=None):
    """The transferred fine band for a tile, before the unifying pass. Returns (detail, record of patches used)."""
    tc = dict(CFG["transfer"], **{k: v for k, v in (cfg or {}).items() if k in CFG["transfer"]})
    dx = float(t["dx"])
    land = land_of(t)
    theta_t, slope_t = cm.downslope(t["h0"], land, CFG["aspect_sigma_m"], dx)
    gm, gv = amplitude_model(sources)
    g = lambda s: np.interp(s, gm, gv)
    S, T = float(tc["lattice_m"]), float(tc["ramp_m"])
    half = (S + T) / 2
    edges, classes = slot_table(sources, int(tc["slope_classes"]))
    ny, nx = land.shape
    x0, z0 = float(t["x0"]), float(t["z0"])
    acc = np.zeros(land.shape)
    acc2 = np.zeros(land.shape)
    rec = []
    i0, i1 = int(np.floor((x0 - half) / S)), int(np.ceil((x0 + nx * dx + half) / S))
    j0, j1 = int(np.floor((z0 - half) / S)), int(np.ceil((z0 + ny * dx + half) / S))
    for j in range(j0, j1 + 1):
        for i in range(i0, i1 + 1):
            X, Y = i * S, j * S
            c0, c1 = int(np.floor((X - half - x0) / dx)), int(np.ceil((X + half - x0) / dx))
            r0, r1 = int(np.floor((Y - half - z0) / dx)), int(np.ceil((Y + half - z0) / dx))
            c0, c1, r0, r1 = max(c0, 0), min(c1, nx), max(r0, 0), min(r1, ny)
            if c1 <= c0 or r1 <= r0 or not land[r0:r1, c0:c1].any():
                continue
            rc, cc = int(np.clip((Y - z0) / dx, 0, ny - 1)), int(np.clip((X - x0) / dx, 0, nx - 1))
            th, st = theta_t[rc, cc], slope_t[rc, cc]
            # the node's slope class, then its slot: (i + b j) mod M, so nodes that share a slot are about `spacing` lattice
            # steps apart (over 16 km), whatever tile is being made. The mirror is a position-keyed coin.
            cl = int(np.searchsorted(edges, st))
            lst, b, _ = classes[cl]
            k, rs, cs, _ = lst[(i + b * j) % len(lst)]
            mir = bool(cm.seed_of("relief", salt, "mirror", i, j) & 1)
            src = sources[k]
            ths = src.theta[rs, cs]
            rr, ccg = np.mgrid[r0:r1, c0:c1]
            ox = (x0 + (ccg + 0.5) * dx) - X                      # metres east of the node
            oy = (z0 + (rr + 0.5) * dx) - Y                      # metres south of the node
            # turn the target offset into the source frame so the source's downslope lines up with the target's
            phi = th - ths
            a, b = np.cos(-phi), np.sin(-phi)
            sx, sy = a * ox - b * oy, b * ox + a * oy
            if mir:                                             # mirror across the source's downslope line
                ca, sa = np.cos(2 * ths), np.sin(2 * ths)
                sx, sy = ca * sx + sa * sy, sa * sx - ca * sy
            coords = [rs + sy / dx, cs + sx / dx]
            f = ndi.map_coordinates(src.fine, coords, order=1, mode="nearest")
            ss = ndi.map_coordinates(src.slope, coords, order=1, mode="nearest")
            amp = np.clip(g(slope_t[r0:r1, c0:c1]) / np.maximum(g(ss), 1e-3), *tc["amp_clip"])
            wx = _smoothstep((half - np.abs(ox)) / T)
            wy = _smoothstep((half - np.abs(oy)) / T)
            w = wx * wy
            acc[r0:r1, c0:c1] += w * f * amp
            acc2[r0:r1, c0:c1] += w * w
            rec.append((i, j, k, int(rs), int(cs), int(mir), float(np.degrees(phi)), cl))
    detail = acc / np.sqrt(np.maximum(acc2, 1e-9))
    detail *= coast_taper(t, tc["coast_taper_m"]) * land
    if log:
        log(f"  {len(rec)} patches from {len(sources)} places; slots per slope class " +
            ", ".join(f"{len(c[0])} (same slot at least {c[2] * S / 1000:.0f} km apart)" for c in classes))
    return detail, np.array(rec)


def cand_b(t, sources, log=print, cfg=None, unify=True):
    detail, rec = cand_b_detail(t, sources, log, cfg=cfg)
    start = base_surface(t) + detail
    start = np.where(land_of(t), start, t["h0"])
    if unify:
        uy = (cfg or {}).get("unify_years", CFG["transfer"]["unify_years"])
        h, q, sed = run_process(t, start, uy, log, {k: v for k, v in (cfg or {}).items() if k in CFG["process"]})
    else:
        h, q, sed = start, None, None
    out = finish(t, h, dict(q=q, sed=sed, detail=detail))
    out["patches"] = rec
    return out


def cand_c(t, sources, log=print, cfg=None):
    detail, rec = cand_b_detail(t, sources, log, cfg=cfg)
    start = np.where(land_of(t), base_surface(t) + detail, t["h0"])
    pc = dict(CFG["process"], **{k: v for k, v in (cfg or {}).items() if k in CFG["process"]})
    h, q, sed = run_process(t, start, pc["years"], log, pc)
    out = finish(t, h, dict(q=q, sed=sed))
    out["patches"] = rec
    return out


# ---------------------------------------------------------------- D: shaped noise

def oriented_noise(X, Y, theta, nc, salt, n_dir=12):
    """Noise stretched along the local downslope direction: noise drawn in n_dir fixed orientations (each seamless and
    position-keyed) and blended by how close each is to the local direction (an axis, so 180 degrees apart are the same)."""
    out = np.zeros(X.shape)
    wsum2 = np.zeros(X.shape)
    for k in range(n_dir):
        a = np.pi * (k + 0.5) / n_dir                          # offset, so no direction lies along the grid
        u = X * np.cos(a) + Y * np.sin(a)                       # along the direction
        v = -X * np.sin(a) + Y * np.cos(a)
        n = cm.fbm(u / nc["stretch"], v, nc["wl_max_m"], nc["wl_min_m"], nc["beta"], salt + 104729 * k)
        ridged = (1 - np.abs(n) - 0.202) / 0.603                # expected mean and spread of 1 - |n| for unit normal n
        n = (1 - nc["ridged_share"]) * n + nc["ridged_share"] * ridged
        d = np.angle(np.exp(2j * (theta - a))) / 2              # angular distance on the axis, -90 to 90 degrees
        w = np.clip(1 - np.abs(d) / (np.pi / n_dir), 0, 1)
        out += w * n
        wsum2 += w * w
    return out / np.sqrt(np.maximum(wsum2, 1e-9))


def cand_d(t, log=print, cfg=None, kind="west"):
    nc = dict(CFG["noise"], **(cfg or {}))
    dx = float(t["dx"])
    land = land_of(t)
    X, Y = cm.world_xy(t)
    theta, slope = cm.downslope(t["h0"], land, CFG["aspect_sigma_m"], dx)
    n = oriented_noise(X, Y, theta, nc, cm.seed_of("relief", "d") & 0x7FFFFFFF)
    a, b = nc["amp"][kind]
    amp = a + b * slope
    area = t["q64"] * 3.156e7 / np.maximum(t["P"], 0.1) / 1e6       # km2 of the 64 m drainage
    va = nc["valley_km2"]
    damp = 1 - 0.85 * _smoothstep(np.log10(np.maximum(area, 1e-6) / va))   # full at va, 15% left at 10 x va
    detail = n * amp * damp * coast_taper(t, CFG["transfer"]["coast_taper_m"]) * land
    h = np.where(land, base_surface(t) + detail, t["h0"])
    return finish(t, h, dict(detail=detail))
