"""The coast at 8 m: wave exposure, cliffs, platforms, stacks, beaches, spits, tombolos, flats, marsh and creeks.

PROPOSAL, 19 December 2026 (iteration 3 of ITERATION_PLAN.md; checklist section 2 "Coasts"). Settings:
config/coast_fine.yaml for the shapes, config/coast.yaml for the wind, swell, wave growth, drift and the coast-type
recipe (the 64 m chain's, unchanged). Reads an 8 m tile of sim/region.py and the whole map's tide (out/coast/coast_64.npz);
writes a copy of the tile with the changed ground and the shore class:

    python3 -m sim.coast_fine out/region/L1_harbour.npz            # -> out/coast8/L1_harbour_coast.npz (+ .json)

In nature's order:

1. Waves (exposure). Rays are cast on a 32 m grid made of the whole map's sea with the tile's own 8 m sea laid in, so
   a cove 200 m wide is sheltered and a shore facing the inner sea sees 36 km of fetch, not the tile's edge. Wind sea,
   ocean swell, wave power and longshore drift use the formulas of sim/coast.py `waves`.
2. Coast types: sim/coast.py `recipe` on the 8 m ground with those waves and the tide, smoothed along the shore.
3. Cliffs: on hard or soft cliff shores the face is built up from the waterline to the cliff top at the rock's face
   angle (ground is raised, never cut, so the shoreline stays). Valley mouths and streams are left open.
4. Wave-cut platforms at the cliff foot: a bench from about mean sea level down to low water, wider in soft rock and on
   exposed shores, laid on the shallow floor in front; none in front of plunging cliffs.
5. Stacks on jointed hard cliffs under big storm waves.
6. Beaches: a beach face up to a berm above spring high water, the dry beach, a storm ridge on exposed shores, and the
   Dean profile out to the closure depth. Ground much higher than the profile is the toe of a bluff and is kept.
7. Spits where strong drift runs out of shore to follow, grown from the drift's volume over the years since the sea
   rose; they hook at the tip and stop short of other land so an inlet stays open. Tombolos and salients behind small
   islands close to shore.
8. Tidal flats from mean sea level down to low water on sheltered, gentle shores with mud; salt marsh on the land from
   mean high water up to spring high water; tidal creeks cut into both from routing on a roughened surface.
9. Out: ground (h), sea (ocean), the shore class (names of sim/coast.py CLASSES), and per-cell sizes.

Every random draw is keyed on world position, so tiles agree where they overlap.
"""
from __future__ import annotations

import heapq
import json
import os
import resource
import sys
import time
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

from sim import coast as CO
from sim import tides as TD
from studies.planet import harbours as HB

ROOT = Path(__file__).resolve().parent.parent
CONFIG = ROOT / "config" / "coast_fine.yaml"
OUTROOT = Path(os.environ.get("VANDIR_OUT") or ROOT / "out")
L0 = ROOT / "out" / "planet" / "L0_64.npz"
C64 = OUTROOT / "coast" / "coast_64.npz"
YEAR = 3.156e7
CLASSES = CO.CLASSES


def load_cfg(path: Path = CONFIG) -> dict:
    return yaml.safe_load(Path(path).read_text())


def peak_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def ramp(v, lo, hi):
    return np.clip((np.asarray(v, np.float32) - lo) / max(hi - lo, 1e-9), 0, 1)


def vnoise(xi, zi, scale_cells, salt):
    """Smooth noise of about scale_cells, roughly -1 to 1, keyed on world cells (blurred block hash)."""
    k = max(1, int(scale_cells))
    g = hash01(xi // k, zi // k, salt) - 0.5
    g = ndi.gaussian_filter(g, k / 2.0)
    return (g / max(float(np.abs(g).max()), 1e-6)).astype(np.float32)


def hash01(xi, zi, salt):
    """Uniform 0..1 from integer world cell indices (any shape), stable across tiles."""
    a = (np.asarray(xi, np.int64) * 73856093) ^ (np.asarray(zi, np.int64) * 19349663) ^ (salt * 83492791)
    a = (a ^ (a >> 13)) * 1274126177
    a = a ^ (a >> 16)
    return ((a & 0xFFFFFF).astype(np.float64) / float(0xFFFFFF)).astype(np.float32)


# --------------------------------------------------------------------------------------------- 1. waves at 8 m
def composite_water(T, L, cw):
    """The whole map's sea on a cw grid, with the tile's 8 m sea laid in. Returns water, the tile's offset (rows, cols)
    on that grid, and the tile's block factor."""
    ldx = float(L["dx"])
    f_up = int(round(ldx / cw))
    big = np.repeat(np.repeat(np.asarray(L["ocean"], bool), f_up, 0), f_up, 1)
    dx = float(T["dx"])
    f = int(round(cw / dx))
    r0 = int(round((float(T["z0"]) - float(L["z0"])) / cw))
    c0 = int(round((float(T["x0"]) - float(L["x0"])) / cw))
    tw = TD.block(np.asarray(T["ocean"], np.float64), f) >= 0.5
    ny, nx = tw.shape
    rr0, cc0 = max(r0, 0), max(c0, 0)
    rr1, cc1 = min(r0 + ny, big.shape[0]), min(c0 + nx, big.shape[1])
    big[rr0:rr1, cc0:cc1] = tw[rr0 - r0: rr1 - r0, cc0 - c0: cc1 - c0]
    return big, (r0, c0), f


def wave_climate(eff, la, dlim, nb_p, cfg):
    """sim/coast.py `waves` from the fetch on: mean and storm wave height, power, net and gross drift and its
    direction, for n shore sea cells. eff: (n, NH) effective fetch; la: latitude; dlim: depth-limited wave height cap;
    nb_p: seaward normal bearing."""
    wc = cfg["waves"]
    U = CO.belt_value(la, wc["mean_wind_ms"])
    Us = CO.belt_value(la, wc["storm_wind_ms"])
    hsw0 = CO.belt_value(la, wc["swell_hs_m"])
    hss0 = CO.belt_value(la, wc["storm_swell_hs_m"])
    Tsw = np.interp(la, [29.0, 37.0], [8.0, 11.0]).astype(np.float32)
    wd = HB.wind_from(la)
    sd = CO.swell_from(la)
    head = HB.HEAD[None, :]
    rose = CO.vonmises(head - wd[:, None], wc["rose_kappa"])
    rose = wc["rose_floor"] / HB.NH + (1 - wc["rose_floor"]) * rose / rose.sum(1, keepdims=True)
    srose = CO.vonmises(head - sd[:, None], 3.0)
    srose = srose / srose.sum(1, keepdims=True)
    openness = np.clip(eff / HB.OPEN_FETCH_USED, 0, 1) ** 1.5
    hs_w = HB.hs_fetch(eff, U[:, None]).astype(np.float32)
    Tw = np.maximum(4.5 * np.sqrt(np.maximum(hs_w, 0.02)), 1.0)
    E_w = rose * hs_w ** 2
    E_s = srose * openness * hsw0[:, None] ** 2
    hs_tot = np.sqrt((E_w + E_s).sum(1))
    cap = np.minimum(1.0, dlim / np.maximum(hs_tot, 1e-6)) ** 2
    E_w *= cap[:, None]
    E_s *= cap[:, None]
    hs_mean = np.sqrt((E_w + E_s).sum(1))
    power = 0.49 * (E_w * Tw + E_s * Tsw[:, None]).sum(1)
    wt = np.sqrt(0.35 + 0.65 * rose / rose.max(1, keepdims=True))
    hs_st_w = (HB.hs_fetch(eff, Us[:, None]) * wt).max(1)
    sw_open = np.sqrt((srose * openness).sum(1))
    hs_storm = np.minimum(np.sqrt(hs_st_w ** 2 + (hss0 * sw_open) ** 2), np.maximum(dlim, 0.3) * 1.3)
    alpha = (head - nb_p[:, None] + 180.0) % 360.0 - 180.0
    ok = np.abs(alpha) < 90.0
    comps = [(np.sqrt(E_w / np.maximum(rose, 1e-9)), rose, Tw),
             (np.sqrt(E_s / np.maximum(srose * openness, 1e-9)) * (srose * openness > 1e-6), srose * openness,
              Tsw[:, None] + 0 * eff)]
    q_t = np.zeros(len(la))
    gross = np.zeros(len(la))
    for Hc, fr, T in comps:
        Hb = np.minimum(Hc, dlim[:, None])
        c0 = CO.G * T / (2 * np.pi)
        cb = np.sqrt(CO.G * np.maximum(Hb, 0.05) / wc["breaker_ratio"])
        ab = np.arcsin(np.clip(np.sin(np.radians(alpha)) * cb / c0, -1, 1))
        q = wc["cerc_k"] / 0.39 * 0.0909 * Hb ** 2.5 * np.sin(2 * ab) * fr * ok * YEAR * wc["storm_factor"]
        q_t -= q.sum(1)
        gross += np.abs(q).sum(1)
    tb = np.radians(nb_p + 90.0)
    return dict(hs_mean=hs_mean, hs_storm=hs_storm, power_kw=power, drift_m3yr=q_t, drift_gross=gross,
                drift_e=q_t * np.sin(tb), drift_s=-q_t * np.cos(tb), normal=nb_p)


def waves8(T, L, cfg, ccfg, log=print):
    """Wave climate on every cell of the 8 m tile (each cell takes the value of the nearest shore sea cell of the
    cw grid). Also returns the cw shore cells' fields for drift tracing."""
    cw = float(ccfg["waves"]["cell_m"])
    big, (r0, c0), f = composite_water(T, L, cw)
    tny, tnx = -(-T["h"].shape[0] // f), -(-T["h"].shape[1] // f)
    # shore sea cells inside the tile's footprint on the cw grid
    sub = big[max(r0, 0): r0 + tny, max(c0, 0): c0 + tnx]
    land = ~big
    st4 = ndi.generate_binary_structure(2, 1)
    near_land = ndi.binary_dilation(land[max(r0 - 1, 0): r0 + tny + 1, max(c0 - 1, 0): c0 + tnx + 1], structure=st4)
    oy, ox = (1 if r0 > 0 else 0), (1 if c0 > 0 else 0)
    near_land = near_land[oy: oy + sub.shape[0], ox: ox + sub.shape[1]]
    shore = sub & near_land
    rs, cs = np.nonzero(shore)
    log(f"  waves: {len(rs)} shore sea cells at {cw:.0f} m")
    t0 = time.time()
    raw = HB.ray_fetch(big, rs + r0, cs + c0, cw)
    log(f"  waves: rays in {time.time() - t0:.0f} s")
    opn = raw >= HB.OPEN_FETCH - 1
    eff = HB.effective_fetch(raw, opn).astype(np.float32)
    del raw
    # depth on the cw grid from the tile, for the depth-limited cap (as sim/coast.py: inshore depth, or shallower banks)
    h = np.asarray(T["h"], np.float32)
    ocean = np.asarray(T["ocean"], bool)
    dep = np.nan_to_num(TD.block(np.where(ocean, np.maximum(-h, 0), np.nan), f), nan=0.0)
    water_t = TD.block(ocean.astype(np.float64), f) >= 0.5
    k1 = max(1, int(round(1000.0 / cw)))
    mdep = ndi.uniform_filter(dep, 2 * k1 + 1) / np.maximum(ndi.uniform_filter(water_t.astype(float), 2 * k1 + 1), 1e-3)
    wcfg = cfg["waves"]
    dlim = wcfg["breaker_ratio"] * np.maximum(np.minimum(mdep[rs, cs], wcfg["inshore_depth_m"]), np.maximum(dep[rs, cs], 0.5))
    lat = TD.block(np.asarray(T["lat"], np.float64), f)[rs, cs]
    nb, _ = CO.shore_normal(~sub, cw, ccfg["waves"]["normal_smooth_m"])
    vals = wave_climate(eff, lat.astype(np.float32), dlim.astype(np.float32), nb[rs, cs], cfg)
    vals["fetch_mean_km"] = eff.mean(1) / 1000.0
    vals["open_share"] = (eff >= HB.OPEN_FETCH_USED * 0.99).mean(1)
    # nearest shore cell for every cw cell, then every 8 m cell
    has = np.zeros(sub.shape, bool)
    has[rs, cs] = True
    _, (ri, ci) = ndi.distance_transform_edt(~has, return_indices=True)
    idx = np.full(sub.shape, -1, np.int64)
    idx[rs, cs] = np.arange(len(rs))
    near = idx[ri, ci]
    ny, nx = h.shape
    rr = np.minimum(np.arange(ny) // f, sub.shape[0] - 1)
    cc = np.minimum(np.arange(nx) // f, sub.shape[1] - 1)
    near8 = near[rr][:, cc]
    out = {}
    for k, v in vals.items():
        out[k] = np.asarray(v, np.float32)[near8]
    for k in ("drift_e", "drift_s"):
        out[k] = ndi.gaussian_filter(out[k], 2.0)
    a = np.radians(vals["normal"])
    e = ndi.gaussian_filter(np.sin(a)[near8].astype(np.float32), 2.0)
    n_ = ndi.gaussian_filter(np.cos(a)[near8].astype(np.float32), 2.0)
    out["normal"] = (np.degrees(np.arctan2(e, n_)) % 360).astype(np.float32)
    out["wave_from"] = out["normal"]
    return out, dict(n_shore=int(len(rs)), cell_m=cw)


# --------------------------------------------------------------------------------------------- 2. coast types
def tide_on(T, C):
    if C is None:                                  # no tide solve on disk: a uniform 3.5 m spring range (trials only)
        z = np.zeros(T["h"].shape, np.float32)
        return dict(range_spring=z + 3.5, current_spring=z)
    X, Z = TD.centres(T["h"].shape, float(T["dx"]), float(T["x0"]), float(T["z0"]))
    ldx, lx0, lz0 = float(C["dx"]), float(C["x0"]), float(C["z0"])
    take = lambda k: TD.interp(np.asarray(C[k], np.float64), ldx, lx0, lz0, X, Z).astype(np.float32)
    return dict(range_spring=take("tide_range_spring"), current_spring=take("tide_current_spring"))


KEEP = ("shares", "shore", "hard", "stacks", "sand_supply")


def recipe_tiled(F, W, Td, dx, x0, z0, cfg, block, margin, log=print):
    """sim/coast.py `recipe` in blocks with a margin (its widest window is 4 km of river mouths), to hold memory down.
    Only the keys the 8 m pass uses are kept."""
    ny, nx = F["h"].shape
    out = None
    for r0 in range(0, ny, block):
        for c0 in range(0, nx, block):
            r1, c1 = min(r0 + block, ny), min(c0 + block, nx)
            a0, b0 = max(r0 - margin, 0), max(c0 - margin, 0)
            a1, b1 = min(r1 + margin, ny), min(c1 + margin, nx)
            sl = np.s_[a0:a1, b0:b1]
            cut = lambda D: {k: (v[sl] if isinstance(v, np.ndarray) and v.shape == (ny, nx) else v) for k, v in D.items()}
            Fi = cut(F)
            if not (Fi["ocean"].any() and (~Fi["ocean"]).any()):
                continue
            Ri = CO.recipe(Fi, cut(W), cut(Td), dx, x0 + b0 * dx, z0 + a0 * dx, cfg, log=log)
            if out is None:
                out = {k: (np.zeros((len(CLASSES), ny, nx), np.float32) if k == "shares" else
                           np.zeros((ny, nx), Ri[k].dtype)) for k in KEEP}
            inner = np.s_[r0 - a0: r1 - a0, c0 - b0: c1 - b0]
            for k in KEEP:
                if k == "shares":
                    out[k][:, r0:r1, c0:c1] = Ri[k][(slice(None),) + inner]
                else:
                    out[k][r0:r1, c0:c1] = Ri[k][inner]
            del Ri
    return out


def classes(T, W, Td, cfg, ccfg, log=print):
    h = np.asarray(T["h"], np.float32)
    F = dict(h=h, ocean=np.asarray(T["ocean"], bool), units=np.asarray(T["units"]), lat=np.asarray(T["lat"], np.float32),
             sed=np.asarray(T["sed"], np.float32), q_m3s=np.asarray(T["q"], np.float32) / YEAR)
    if "rain" in T:
        F["rain"] = np.asarray(T["rain"], np.float32)
    R = recipe_tiled(F, W, Td, float(T["dx"]), float(T["x0"]), float(T["z0"]), cfg, ccfg["classes"]["block_cells"],
                     ccfg["classes"]["margin_cells"], log)
    sh = R.pop("shares")                                      # smoothed in place, class by class (memory)
    s = ccfg["classes"]["smooth_m"] / float(T["dx"]) / 2.0
    shore = R["shore"]
    wsum = np.maximum(ndi.gaussian_filter(shore.astype(np.float32), s), 1e-6)
    for i in range(sh.shape[0]):
        sh[i] = np.where(shore, ndi.gaussian_filter(sh[i], s) / wsum, 0)
    R["shares_s"] = sh
    R["dominant"] = np.where(shore, np.argmax(sh, 0), 255).astype(np.uint8)
    return R


# --------------------------------------------------------------------------------------------- 3-8. landforms
def build(T, W, Td, R, cfg, ccfg, log=print):
    """The landforms on the 8 m ground. Returns new h, the shore class, and per-cell sizes and masks."""
    dx = float(T["dx"])
    h0 = np.asarray(T["h"], np.float32)
    ocean0 = np.asarray(T["ocean"], bool)
    h, ocean, cut_info = retreat(h0, ocean0, W, Td, R, cfg, ccfg, dx, log)
    land = ~ocean
    ny, nx = h.shape
    q = np.asarray(T["q"], np.float32) / YEAR
    xi = (float(T["x0"]) / dx + np.arange(nx)).astype(np.int32)[None, :] + np.zeros((ny, 1), np.int32)
    zi = (float(T["z0"]) / dx + np.arange(ny)).astype(np.int32)[:, None] + np.zeros((1, nx), np.int32)
    Rng = Td["range_spring"]
    mhw = ccfg["tide"]["mhw_share"] * Rng
    mhws = ccfg["tide"]["mhws_share"] * Rng
    mlw = -mhw
    S = R["shares_s"]
    ix = {k: i for i, k in enumerate(CLASSES)}
    expo = ramp(np.log(np.maximum(W["power_kw"], 0.01)), np.log(cfg["coast"]["exposed_power_kw"][0]),
                np.log(cfg["coast"]["exposed_power_kw"][1]))
    hard = R["hard"]
    # distances and nearest shore cells
    d_sea, (sr, sc) = ndi.distance_transform_edt(land, return_indices=True)      # land cells: to the nearest sea cell
    d_sea = d_sea.astype(np.float32) * dx
    d_land, (lr, lc) = ndi.distance_transform_edt(ocean, return_indices=True)   # sea cells: to the nearest land cell
    d_land = d_land.astype(np.float32) * dx
    # every cell reads the shore properties of the shore cell nearest it (land side: the sea cell; sea side: the land cell)
    shore_land = land & (d_sea <= 1.5 * dx)
    # the same, smooth: a normalised Gaussian of the shore cells' values, so zones do not end in the straight edges
    # of the nearest-cell map (a sea cell 400 m out reads the shore round it, not one shore cell)
    shore_any = (land & (d_sea <= 1.5 * dx)) | (ocean & (d_land <= 1.5 * dx))
    sig = ccfg["classes"]["spread_m"] / dx
    den = ndi.gaussian_filter(shore_any.astype(np.float32), sig)

    def sp(a):
        a = np.broadcast_to(np.asarray(a, np.float32), (ny, nx))
        num = ndi.gaussian_filter(np.where(shore_any, a, 0).astype(np.float32), sig)
        return np.where(den > 0.02, num / np.maximum(den, 1e-6), pick(a)).astype(np.float32)
    jitter = (hash01(xi // 4, zi // 4, 31) - 0.5) * 0.3                  # flags interleave a little along the shore

    def flag(a):
        return sp(np.asarray(a, np.float32)) > 0.5 + jitter
    rpick = np.where(land, sr, lr).astype(np.int32)
    cpick = np.where(land, sc, lc).astype(np.int32)
    del sr, sc, lr, lc

    def pick(a):                                               # property of the waterline in front / behind
        return a[rpick, cpick]

    class _Sx:                                                 # shares at the nearest waterline, class by class
        def __getitem__(self, i):
            return S[i][rpick, cpick]
    Sx = _Sx()
    cls = np.full((ny, nx), 255, np.uint8)
    info = dict(cut_info)

    # ---- 3. cliffs: build the face up to the top within reach
    cc = ccfg["cliff"]
    rc = max(1, int(round(cc["reach_m"] / dx)))
    top = ndi.maximum_filter(np.where(land, h, -1e9), size=2 * rc + 1).astype(np.float32)
    cl_share = Sx[ix["cliff_hard"]] + Sx[ix["cliff_soft"]]
    hard_side = Sx[ix["cliff_hard"]] >= Sx[ix["cliff_soft"]]
    face_tan = np.where(hard_side, np.tan(np.radians(cc["face_deg"]["hard"])), np.tan(np.radians(cc["face_deg"]["soft"])))
    toe = pick(mhws).astype(np.float32)
    target = np.minimum(top, toe + (d_sea - 0.5 * dx) * face_tan)
    # sheltered shores stay low: waves must reach the foot to cut a face (hard rock needs more than soft)
    expo_l = pick(expo)
    wave_ok = np.where(hard_side, expo_l >= cc["min_exposure"]["hard"], expo_l >= cc["min_exposure"]["soft"])
    is_cliff = (land & wave_ok & (cl_share >= cc["min_share"]) & (top >= cc["min_top_m"]) & (d_sea <= cc["reach_m"])
                & (h >= cc["valley_ratio"] * top) & (q < cc["stream_q_m3s"]))
    is_cliff = ndi.binary_opening(is_cliff, iterations=1) | (is_cliff & (d_sea > 1.5 * dx))
    raise_ = np.where(is_cliff, np.maximum(target - h, 0), 0)
    h = h + raise_
    cliff_front = land & is_cliff & (d_sea <= 1.5 * dx)
    info["cliff_raised_m3"] = float(raise_.sum() * dx * dx)
    cliff_h_at = np.where(cliff_front, top, 0).astype(np.float32)

    # ---- 4. platforms in front of cliffs (and rocky shores), on the shallow floor
    pc = ccfg["platform"]
    w_hard = pc["width_m"]["hard"][0] + (pc["width_m"]["hard"][1] - pc["width_m"]["hard"][0]) * expo
    w_soft = pc["width_m"]["soft"][0] + (pc["width_m"]["soft"][1] - pc["width_m"]["soft"][0]) * expo
    rocky = S[ix["cliff_hard"]] + S[ix["cliff_soft"]] + S[ix["platform"]] + 0.5 * S[ix["rock_shore"]]
    wp = sp((hard * w_hard + (1 - hard) * w_soft) * ramp(rocky, 0.25, 0.6) * (0.3 + 0.7 * expo))
    wp = wp * (0.75 + 0.5 * hash01(xi // 6, zi // 6, 11))
    front_depth = ndi.minimum_filter(np.where(ocean & (d_land <= 3 * dx), h, 0), size=7)   # floor at the cliff foot
    plunging = pick(front_depth) < -pc["max_fill_m"]
    plat_lv = (-0.05 * Rng - (0.35 * Rng) * np.clip(d_land / np.maximum(wp, 1), 0, 1)).astype(np.float32)
    in_plat = ocean & (wp > dx) & ~plunging & (d_land <= wp)
    edge = ocean & (wp > dx) & ~plunging & (d_land > wp)
    plat_step = plat_lv - pc["outer_drop"] * np.maximum(d_land - wp, 0)
    newp = np.where(in_plat, plat_lv, np.where(edge, np.maximum(h, np.minimum(plat_step, -0.1)), h))
    ok = (newp - h) <= pc["max_fill_m"]
    h = np.where(ok & (in_plat | edge), np.where(in_plat, newp, np.maximum(h, newp)), h)
    h = np.where(ocean, np.minimum(h, -0.05), h)
    platform = in_plat & ok
    info["platform_km2"] = float(platform.sum() * dx * dx / 1e6)

    # ---- 5. stacks
    sk = ccfg["stacks"]
    st_share = pick(R["stacks"])
    p_cell = sk["per_km"] / 1000.0 * dx / max(1.0, np.mean(wp[platform]) / dx if platform.any() else 1.0)
    cand = platform & (st_share >= sk["min_share"]) & (d_land >= 1.5 * dx)
    u = hash01(xi, zi, 21)
    seeds = cand & (u < p_cell * st_share)
    stacks = np.zeros((ny, nx), bool)
    if seeds.any():
        rad = sk["radius_m"][0] + (sk["radius_m"][1] - sk["radius_m"][0]) * hash01(xi, zi, 22)
        hsh = sk["height_share"][0] + (sk["height_share"][1] - sk["height_share"][0]) * hash01(xi, zi, 23)
        topb = pick(top)
        sr_, sc_ = np.nonzero(seeds)
        for r, c in zip(sr_, sc_):
            rr_ = int(np.ceil(rad[r, c] / dx))
            a0, a1, b0, b1 = max(r - rr_, 0), min(r + rr_ + 1, ny), max(c - rr_, 0), min(c + rr_ + 1, nx)
            yy, xx = np.mgrid[a0:a1, b0:b1]
            dd = np.hypot(yy - r, xx - c) * dx
            disc = dd <= max(rad[r, c], 0.6 * dx)
            hs_ = topb[r, c] * hsh[r, c] * (1 - 0.3 * (dd / max(rad[r, c], 1)) ** 4)
            blk = h[a0:a1, b0:b1]
            blk[disc] = np.maximum(blk[disc], hs_[disc])
            stacks[a0:a1, b0:b1] |= disc
    info["stacks"] = int(seeds.sum())

    # ---- 6. beaches
    bc = ccfg["beach"]
    sand_s = Sx[ix["sand_beach"]]
    shing_s = Sx[ix["shingle"]]
    is_beach_shore = (sand_s + shing_s) >= bc["min_share"]
    # pocket beaches: a cove (the land wraps round the water) at a valley mouth, on a shore that waves reach
    pk = bc["pocket"]
    rcv = max(1, int(round(pk["cove_m"] / dx)))
    wrap = ndi.uniform_filter(land.astype(np.float32), 2 * rcv + 1)
    gy, gx = np.gradient(ndi.uniform_filter(np.where(land, h, 0), 3), dx)
    gentle_mouth = (np.degrees(np.arctan(np.hypot(gx, gy))) < pk["mouth_deg"]) | (q >= pk["stream_q_m3s"])
    pocket = pick((wrap >= pk["wrap"]).astype(np.float32)) * pick(gentle_mouth.astype(np.float32)) * (pick(expo) >= pk["min_exposure"])
    pocket = ndi.binary_dilation(pocket > 0.5, iterations=2) & (land | ocean)
    is_beach_shore = is_beach_shore | pocket
    info["pocket_cells"] = int(pocket.sum())
    shingle = shing_s > sand_s
    hs = W["hs_mean"]
    hs_st = W["hs_storm"]
    tanb = np.where(shingle, bc["face_slope"]["shingle"],
                    bc["face_slope"]["sand_sheltered"] + (bc["face_slope"]["sand_exposed"] - bc["face_slope"]["sand_sheltered"]) * expo)
    berm = mhws + np.maximum(bc["berm_min_m"], bc["berm_runup"] * hs) * np.where(shingle, 1.6, 1.0)   # gravel stands higher (Chesil)
    face_w = berm / tanb
    dry_w = bc["dry_width_m"][0] + (bc["dry_width_m"][1] - bc["dry_width_m"][0]) * expo * (0.5 + 0.5 * R["sand_supply"])
    ridge = bc["storm_ridge_m"] * expo * ramp(hs_st, 1.5, 4.0)
    berm_l = sp(berm)
    face_l = sp(face_w)
    dry_l = sp(dry_w)
    ridge_l = sp(ridge)
    tanb_l = sp(tanb)
    beach_here = flag(is_beach_shore)
    d0 = np.maximum(d_sea - 0.5 * dx, 0)
    prof_land = np.where(d0 <= face_l, d0 * tanb_l,
                         berm_l + ridge_l * np.exp(-((d0 - face_l - 0.8 * dry_l) / np.maximum(0.25 * dry_l, 6)) ** 2)
                         + 0.004 * np.maximum(d0 - face_l, 0))
    zone_land = land & beach_here & (d0 <= face_l + dry_l) & ~is_cliff
    dz = h - prof_land
    keep_bluff = dz > bc["max_cut_m"]
    fill_ok = -dz <= bc["max_fill_m"]
    beach_land = zone_land & ~keep_bluff & fill_ok
    # once a transect meets a bluff toe, cells beyond it stay (no beach behind the bluff)
    h = np.where(beach_land, prof_land, h)
    # sea side: Dean profile to the closure depth
    A = np.where(shingle, bc["dean_a"]["shingle"], bc["dean_a"]["sand"])
    A_s = sp(A)
    dc = sp(bc["closure_hs"] * np.maximum(hs, 0.3))
    xs = np.maximum(d_land - 0.5 * dx, 0)
    dean = -A_s * xs ** (2.0 / 3.0)
    x_c = (dc / A_s) ** 1.5
    wgt = np.clip(1 - (xs - 0.7 * x_c) / np.maximum(0.3 * x_c, dx), 0, 1)
    zone_sea = ocean & beach_here & (xs <= x_c) & ~platform
    new_sea = np.minimum(wgt * dean + (1 - wgt) * h, -0.05)
    chg = new_sea - h
    sea_ok = zone_sea & (chg <= bc["max_fill_m"]) & (chg >= -bc["max_cut_m"]) & ~stacks
    h = np.where(sea_ok, new_sea, h)
    beach_w = np.where(beach_land | (land & (d_sea <= 1.5 * dx) & beach_here), face_l + dry_l, 0).astype(np.float32)
    info["beach_land_km2"] = float(beach_land.sum() * dx * dx / 1e6)

    # ---- 8. flats and marsh (before spits, which may shelter them later; simple order for the first tile)
    fc = ccfg["flats"]
    flat_s = Sx[ix["tidal_flat"]] + Sx[ix["salt_marsh"]] + Sx[ix["mangrove"]]
    flat_shore = (flat_s >= 0.3) & (Rng >= fc["min_range_m"]) & (Td["current_spring"] < fc["scour_speed_ms"])
    slope_f = fc["slope"][0] + (fc["slope"][1] - fc["slope"][0]) * (1 - ramp(Rng, 1.5, 5.0))
    wf = np.minimum(fc["max_width_m"], (Rng / 2) / slope_f)
    wf_s = sp(wf) * (1.0 + fc["edge_wobble"] * vnoise(xi, zi, fc["edge_scale_m"] / dx, 61))   # the outer edge wanders
    flat_here = flag(flat_shore)
    fz = -0.05 + (sp(mlw) + 0.05) * np.clip(xs / np.maximum(wf_s, dx), 0, 1) ** fc["convex"]
    zone_f = ocean & flat_here & (xs <= wf_s) & ~platform & ~stacks
    fill = fz - h
    flat = zone_f & (fill <= fc["max_fill_m"]) & (fill > -1.5)
    lab, nlab = ndi.label(flat)                              # flats grow out from the shore: no detached banks
    if nlab:
        keep = np.unique(lab[flat & (d_land <= 2 * dx)])
        flat = np.isin(lab, keep[keep > 0])
    h = np.where(flat & (fill > 0), fz, h)                   # mud settles in the shallows; nothing is dug out
    # marsh: low land near a flat shore, flattened between mean high water and spring high water
    # salt marsh: low ground joined to a flat shore by ground no higher than spring high water plus a little, however
    # far up the valley that reaches (within marsh_reach_m): the tide sets its edge, not the distance (Willapa's
    # river marshes, the Wash)
    tol = fc["marsh_tol_m"] * (1.0 + 0.4 * vnoise(xi, zi, 200 / dx, 71))
    lim = pick(mhws) + tol
    low = land & ~is_cliff & (h <= lim) & (ndi.uniform_filter(h, 5) <= lim) & (d_sea <= fc["marsh_reach_m"])
    lab, nlab = ndi.label(low)
    marsh_zone = low
    if nlab:
        touch = np.unique(lab[low & (d_sea <= 1.5 * dx) & flat_here])
        marsh_zone = np.isin(lab, touch[touch > 0])
    m_lo, m_hi = pick(mhw), pick(mhws) + 0.15
    h = np.where(marsh_zone, np.clip(0.5 * h + 0.5 * ndi.uniform_filter(h, 7), m_lo, m_hi), h)
    # creeks
    creek = np.zeros((ny, nx), bool)
    tidal = flat | marsh_zone
    if tidal.sum() > 50:
        creek, cdepth = creeks(h, tidal, ocean, xi, zi, pick(mlw), dx, fc)
        h = np.where(creek, h - cdepth, h)
    info["flat_km2"] = float(flat.sum() * dx * dx / 1e6)
    info["marsh_km2"] = float(marsh_zone.sum() * dx * dx / 1e6)

    # ---- 7. spits and tombolos
    sp_mask, sp_info = spits(h, ocean, W, R, berm, Td["current_spring"], xi, zi, dx, ccfg, log)
    h = np.where(sp_mask > 0, np.maximum(h, sp_mask), h)
    tb_mask, tb_info = tombolos(h, ocean, berm, expo, R["sand_supply"], dx, ccfg, log)
    h = np.where(tb_mask > 0, np.maximum(h, tb_mask), h)
    info["spits"] = sp_info
    info["tombolos"] = tb_info

    # ---- the new sea: old sea still below mean sea level, joined to the open sea; lakes untouched
    # (pieces cut off behind a bar stay sea: a lagoon holds tidal water through its inlet or seeps through the barrier)
    new_ocean = ocean & (h < 0)
    new_land_made = (~(h < 0)) & ocean
    info["new_land_km2"] = float(new_land_made.sum() * dx * dx / 1e6)

    # ---- class raster: the dominant smoothed type at the shore, landforms built here written over it
    near_shore = (land & (d_sea <= 3 * dx)) | (ocean & (d_land <= 3 * dx))
    base = pick(R["dominant"])
    cls = np.where(near_shore, base, 255).astype(np.uint8)
    bsel = beach_land | (sea_ok & (h > pick(mlw) - 0.5))
    cls[bsel] = np.where(pick(shingle), ix["shingle"], ix["sand_beach"])[bsel]
    csel = is_cliff & (d_sea <= 2 * dx)
    cls[csel] = np.where(hard_side, ix["cliff_hard"], ix["cliff_soft"])[csel]
    cls[platform] = ix["platform"]
    cls[flat] = ix["tidal_flat"]
    cls[marsh_zone] = ix["salt_marsh"]
    cls[(sp_mask > 0) | (tb_mask > 0)] = ix["sand_beach"]
    cls[stacks] = ix["cliff_hard"]
    cls = majority(cls, ccfg["classes"]["majority_cells"])
    out = dict(h=h.astype(np.float32), ocean=new_ocean, coast_class=cls, beach_width_m=beach_w,
               cliff_height_m=cliff_h_at, platform=platform, stacks=stacks, flat=flat, marsh=marsh_zone, creek=creek,
               spit=(sp_mask > 0) | (tb_mask > 0), exposure=expo.astype(np.float32), tide_range=Rng.astype(np.float32),
               cliff=is_cliff, beach=beach_land)
    return out, info


def majority(cls, k):
    """The most common shore class in a k x k window (255, no class, is left alone)."""
    if k <= 1:
        return cls
    ids = np.unique(cls[cls != 255])
    best = np.zeros(cls.shape, np.float32)
    out = cls.copy()
    for i in ids:
        f = ndi.uniform_filter((cls == i).astype(np.float32), k)
        take = (f > best) & (cls != 255)
        out[take] = i
        best = np.maximum(best, f)
    return out


def retreat(h, ocean, W, Td, R, cfg, ccfg, dx, log=print):
    """Wave-cut platforms cut INTO exposed rocky shores where the water at the foot is too deep to build one in front
    (the cliff has retreated across its own platform: Cape Perpetua's benches, the Olympic coast). Ground within the
    cut width of the waterline is planed to the platform level (mean sea level to low water), so it becomes shore
    platform under water at high tide. Land bodies narrower than `keep_body` times the cut are left whole, so no neck
    of the mainland is cut through."""
    pc = ccfg["platform"]
    land = ~ocean
    expo = ramp(np.log(np.maximum(W["power_kw"], 0.01)), np.log(cfg["coast"]["exposed_power_kw"][0]),
                np.log(cfg["coast"]["exposed_power_kw"][1]))
    ix = {k: i for i, k in enumerate(CLASSES)}
    S = R["shares_s"]
    rocky = S[ix["cliff_hard"]] + S[ix["cliff_soft"]] + S[ix["platform"]] + 0.5 * S[ix["rock_shore"]]
    hard = R["hard"]
    d_sea, (sr, sc) = ndi.distance_transform_edt(land, return_indices=True)
    d_sea = d_sea.astype(np.float32) * dx
    # depth of the floor just off the waterline, read at the nearest sea cell
    dep = np.where(ocean, -h, 0).astype(np.float32)
    foot = ndi.maximum_filter(dep, size=5)[sr, sc]
    w_full = (hard * pc["width_m"]["hard"][1] + (1 - hard) * pc["width_m"]["soft"][1])[sr, sc]
    e = expo[sr, sc]
    cut_w = pc["cut_share"] * w_full * ramp(e, pc["cut_exposure"][0], pc["cut_exposure"][1]) * ramp(rocky[sr, sc], 0.25, 0.6)
    cut_w = np.where(foot > pc["max_fill_m"], cut_w, 0.0)
    body = ndi.maximum_filter(d_sea, size=2 * int(np.ceil(pc["cut_share"] * pc["width_m"]["soft"][1] * pc["keep_body"] / dx)) + 1)
    cut = land & (d_sea <= cut_w) & (cut_w > dx) & (body >= pc["keep_body"] * np.maximum(cut_w, dx))
    Rng = Td["range_spring"]
    lvl = (-0.05 * Rng - 0.3 * Rng * np.clip(1 - d_sea / np.maximum(cut_w, 1), 0, 1)).astype(np.float32)
    h2 = np.where(cut, np.minimum(h, lvl), h)
    oc2 = ocean | (cut & (h2 < 0))
    # the mainland must stay one piece: undo cuts in any land piece split off from the largest one
    lab, n = ndi.label(~oc2)
    if n > 1:
        sz = np.bincount(lab.ravel())
        sz[0] = 0
        lab0, n0 = ndi.label(land)
        sz0 = np.bincount(lab0.ravel())
        sz0[0] = 0
        main0 = lab0 == np.argmax(sz0)
        main1 = lab == np.argmax(sz)
        lost = main0 & ~oc2 & ~main1
        if lost.any():
            undo = ndi.binary_dilation(lost, iterations=int(pc["width_m"]["soft"][1] / dx)) & cut
            h2 = np.where(undo, h, h2)
            oc2 = np.where(undo, ocean, oc2)
    info = dict(retreat_km2=round(float((oc2 & ~ocean).sum() * dx * dx / 1e6), 3))
    log(f"  platforms cut into exposed rock: {info['retreat_km2']} km2")
    return h2.astype(np.float32), oc2, info


def creeks(h, tidal, ocean, xi, zi, mlw, dx, fc):
    """Tidal creeks: route water on the flat and marsh (roughened, world-keyed) to the sea and cut a channel where the
    catchment passes `creek_area_km2`. Priority flood from the edge of the tidal area toward low water."""
    ny, nx = h.shape
    noise = np.zeros((ny, nx), np.float32)
    for k, sc_ in enumerate((96, 40, 16)):
        g = hash01(xi // (sc_ // 8), zi // (sc_ // 8), 40 + k)
        noise += ndi.uniform_filter(g, 3) * (0.5 ** k)
    z = h + fc["creek_noise_m"] * (noise - noise.mean()) / max(noise.std(), 1e-6)
    # outlets: tidal cells next to water deeper than the flat (or off the flat), and the tile edge
    deep = ocean & ~tidal
    outlet = tidal & ndi.binary_dilation(deep, iterations=1)
    rows, cols = np.nonzero(tidal)
    idx = -np.ones((ny, nx), np.int64)
    idx[rows, cols] = np.arange(len(rows))
    recv = -np.ones(len(rows), np.int64)
    done = np.zeros(len(rows), bool)
    order = []
    hp = []
    for i in np.flatnonzero(outlet[rows, cols]):
        heapq.heappush(hp, (float(z[rows[i], cols[i]]), int(i)))
        done[i] = True
    nb = [(-1, 0), (1, 0), (0, -1), (0, 1), (-1, -1), (-1, 1), (1, -1), (1, 1)]
    while hp:
        zz, i = heapq.heappop(hp)
        order.append(i)
        r, c = rows[i], cols[i]
        for dr, dc in nb:
            rr, cc = r + dr, c + dc
            if 0 <= rr < ny and 0 <= cc < nx:
                j = idx[rr, cc]
                if j >= 0 and not done[j]:
                    done[j] = True
                    recv[j] = i
                    heapq.heappush(hp, (max(float(z[rr, cc]), zz), int(j)))
    area = np.full(len(rows), dx * dx / 1e6)
    for i in reversed(order):
        if recv[i] >= 0:
            area[recv[i]] += area[i]
    a_c = fc["creek_area_km2"]
    a, b = fc["creek_depth"]
    ch = area >= a_c
    creek = np.zeros((ny, nx), bool)
    creek[rows[ch], cols[ch]] = True
    depth = np.zeros((ny, nx), np.float32)
    depth[rows[ch], cols[ch]] = a * (area[ch] / a_c) ** b
    # widen the bigger creeks by a cell
    wide = creek & (depth > 1.5)
    creek |= ndi.binary_dilation(wide) & tidal
    depth = np.maximum(depth, ndi.grey_dilation(depth * wide, size=3) * 0.7) * creek
    depth = np.minimum(depth, np.maximum(h - (mlw - 0.5), 0))
    return creek, depth


def spits(h, ocean, W, R, berm, cur, xi, zi, dx, ccfg, log=print):
    """Spits where strong drift runs out of shore to follow (a bay mouth, the end of a headland). A site is a shore sea
    cell whose net drift passes `min_drift_m3yr` and whose shore falls away down-drift: the water `probe_m` ahead is
    more than `away_m` from land. The strongest site in each `spacing_m` wins. The spit grows along the drift from the
    site, one cell at a time, while the drift's volume over `age_yr` lasts, the water ahead is no deeper than
    `max_depth_m`, the spring current is slower than `scour_speed_ms` and no other land is within `inlet_m` (the tide
    keeps an inlet open). Only a free arm counts: its tip must stand `away_m` from the old shore. The last share hooks
    landward. Returns crest heights (0 where none) and a list."""
    sc = ccfg["spits"]
    ny, nx = h.shape
    out = np.zeros((ny, nx), np.float32)
    land = ~ocean & (h >= 0)
    st4 = ndi.generate_binary_structure(2, 1)
    shore_sea = ocean & ndi.binary_dilation(land, structure=st4)
    de, ds = W["drift_e"], W["drift_s"]
    q = np.hypot(de, ds)
    sand = R["sand_supply"]
    d_land = ndi.distance_transform_edt(~land).astype(np.float32) * dx
    cand = shore_sea & (q >= sc["min_drift_m3yr"]) & (sand > 0.15) & (cur < sc["scour_speed_ms"])
    rs, cs = np.nonzero(cand)
    if len(rs) == 0:
        return out, []
    ue, us = de[rs, cs] / q[rs, cs], ds[rs, cs] / q[rs, cs]
    pr = np.clip(np.rint(rs + us * sc["probe_m"] / dx), 0, ny - 1).astype(int)
    pc = np.clip(np.rint(cs + ue * sc["probe_m"] / dx), 0, nx - 1).astype(int)
    away = ocean[pr, pc] & (d_land[pr, pc] >= sc["away_m"])
    rs, cs = rs[away], cs[away]
    order = np.argsort(-q[rs, cs])
    taken = []
    spit_list = []
    for o in order:
        r, c = int(rs[o]), int(cs[o])
        if any(np.hypot(r - a, c - b) * dx < sc["spacing_m"] for a, b in taken):
            continue
        taken.append((r, c))
        vol = q[r, c] * sc["age_yr"] * sc["trap"]
        ue0, us0 = de[r, c] / q[r, c], ds[r, c] / q[r, c]
        nb = np.radians(W["normal"][r, c])
        ne, nn = np.sin(nb), -np.cos(nb)          # seaward normal (east, south)
        x, y = float(c), float(r)
        L, used, far = 0.0, 0.0, 0.0
        th = np.arctan2(us0, ue0)
        th_land = np.arctan2(-nn, -ne)
        turn = np.sign((th_land - th + np.pi) % (2 * np.pi) - np.pi)          # +1 or -1: the way to the land side
        k_curve = np.radians(sc["curve_deg_per_km"]) * dx / 1000.0
        rng = np.random.default_rng(int(hash01(xi[0, c], zi[r, 0], 51) * 1e9))
        wob = np.cumsum(rng.normal(0, 1, 4000))                                # a slow wander of heading and width
        wob = ndi.gaussian_filter1d(wob - np.linspace(0, wob[-1], 4000), 25)
        wob = wob / max(np.abs(wob).max(), 1e-6)
        pts = []
        while L < sc["max_len_m"]:
            i = len(pts)
            th += turn * k_curve + np.radians(sc["wander_deg"]) * (wob[min(i + 1, 3999)] - wob[min(i, 3999)]) * 10
            x += np.cos(th)
            y += np.sin(th)
            ir, ic = int(round(y)), int(round(x))
            if not (0 <= ir < ny and 0 <= ic < nx):
                break
            dep = max(-float(h[ir, ic]), 0.0)
            if land[ir, ic] or dep > sc["max_depth_m"] or cur[ir, ic] >= sc["scour_speed_ms"]:
                break
            far = max(far, float(d_land[ir, ic]))
            if far >= sc["inlet_m"] + 4 * dx and d_land[ir, ic] < sc["inlet_m"]:
                break                                 # out in the water, then closing on land again: leave the inlet
            w = sc["width_m"][1] - (sc["width_m"][1] - sc["width_m"][0]) * min(L / 2000.0, 1.0)
            w *= 1.0 + sc["width_wobble"] * wob[min(i * 3 % 3999, 3999)]
            dv = w * (float(berm[ir, ic]) + dep) * dx
            if used + dv > vol or (L + dx) * w / 1e6 > sc["max_area_km2"]:
                break
            used += dv
            pts.append([y, x, w])
            L += dx
        if far < sc["away_m"] or len(pts) < 6:
            continue
        n_hook = int(len(pts) * sc["recurve_share"])
        if n_hook > 2:
            y, x, _ = pts[-n_hook - 1]
            th0 = np.arctan2(pts[-n_hook - 1][0] - pts[-n_hook - 3][0], pts[-n_hook - 1][1] - pts[-n_hook - 3][1])
            cut = len(pts)
            for i in range(n_hook):
                t = (i + 1) / n_hook
                thh = th0 + turn * np.radians(sc["recurve_deg"]) * t ** 1.5
                x += np.cos(thh) * 0.8
                y += np.sin(thh) * 0.8
                ir, ic = int(round(y)), int(round(x))
                if not (0 <= ir < ny and 0 <= ic < nx) or d_land[ir, ic] < sc["inlet_m"]:
                    cut = len(pts) - n_hook + i              # the hook stops short of the shore: the lagoon keeps its inlet
                    break
                pts[-n_hook + i][0], pts[-n_hook + i][1] = y, x
            pts = pts[:cut]
        # older recurves: short landward ridges left behind along the outer part, as the tip moved on (Dungeness, Spurn)
        extra = []
        step = max(3, int(sc["recurve_every_m"] / dx))
        for j in range(int(len(pts) * 0.35), len(pts) - n_hook, step):
            y, x, w = pts[j]
            thj = np.arctan2(pts[j][0] - pts[j - 2][0], pts[j][1] - pts[j - 2][1]) + turn * np.radians(65)
            nstub = int((0.3 + 0.7 * hash01(xi[0, c] + j, zi[r, 0], 52)) * sc["recurve_len_m"] / dx)
            for k in range(nstub):
                x += np.cos(thj)
                y += np.sin(thj)
                ir, ic = int(round(y)), int(round(x))
                if not (0 <= ir < ny and 0 <= ic < nx) or land[ir, ic]:
                    break
                extra.append([y, x, 0.45 * w * (1 - k / max(nstub, 1))])
        pts = pts + extra
        P = np.array(pts)
        pad = int(sc["width_m"][1] / dx) + 8
        r0, r1 = int(max(P[:, 0].min() - pad, 0)), int(min(P[:, 0].max() + pad, ny))
        c0, c1 = int(max(P[:, 1].min() - pad, 0)), int(min(P[:, 1].max() + pad, nx))
        yy, xx = np.mgrid[r0:r1, c0:c1]
        crest = np.full(yy.shape, -1e9, np.float32)
        for (py, px, w) in P:
            dd = np.hypot(yy - py, xx - px) * dx
            bh = float(berm[int(min(max(round(py), 0), ny - 1)), int(min(max(round(px), 0), nx - 1))])
            crest = np.maximum(crest, np.where(dd <= w / 2, bh, bh - (dd - w / 2) * sc["flank_slope"]))
        blk = out[r0:r1, c0:c1]
        made = crest > h[r0:r1, c0:c1]
        blk[made] = np.maximum(blk[made], crest[made])
        area = float(((crest > 0) & ~land[r0:r1, c0:c1]).sum() * dx * dx / 1e6)
        spit_list.append(dict(x_km=round((float(xi[0, c]) + 0.5) * dx / 1000, 2), y_km=round((float(zi[r, 0]) + 0.5) * dx / 1000, 2),
                              length_m=round(L), area_km2=round(area, 3), drift_m3yr=round(float(q[r, c]))))
    log(f"  spits: {len(spit_list)}")
    return out, spit_list


def tombolos(h, ocean, berm, expo, sand, dx, ccfg, log=print):
    """Tombolos (and salients) behind small islands close to the shore, where waves bend round the island into its
    shadow and sand is there to move: the gap must face waves (`min_exposure`) and have sand (`min_sand`)."""
    tc = ccfg["tombolo"]
    ny, nx = h.shape
    out = np.zeros((ny, nx), np.float32)
    land = h >= 0
    lab, n = ndi.label(land)
    if n < 2:
        return out, []
    sz = np.bincount(lab.ravel()) * dx * dx / 1e6
    sz[0] = 0
    main_ = int(np.argmax(sz))
    d_main, (mr, mc) = ndi.distance_transform_edt(lab != main_, return_indices=True)
    d_main = d_main * dx
    res = []
    for k in range(1, n + 1):
        if k == main_ or not (tc["island_km2"][0] <= sz[k] <= tc["island_km2"][1]):
            continue
        rr, cc = np.nonzero(lab == k)
        j = np.argmin(d_main[rr, cc])
        gap = float(d_main[rr[j], cc[j]])
        if gap > tc["max_gap_m"] or gap < 2 * dx:
            continue
        rm, cm = mr[rr[j], cc[j]], mc[rr[j], cc[j]]
        rg, cg = (rr[j] + rm) // 2, (cc[j] + cm) // 2
        if expo[rg, cg] < tc["min_exposure"] or ndi.maximum_filter(sand, 9)[rg, cg] < tc["min_sand"]:
            continue
        # island width across the line to the mainland
        vy, vx = mr[rr[j], cc[j]] - rr[j], mc[rr[j], cc[j]] - cc[j]
        nrm = np.hypot(vy, vx) + 1e-9
        perp = (rr * (-vx) + cc * vy) / nrm
        width = float((perp.max() - perp.min() + 1) * dx)
        ratio = gap / max(width, dx)
        if ratio > tc["salient_ratio"]:
            continue
        # the floor along the line
        t = np.linspace(0, 1, max(3, int(gap / dx) + 2))
        ly = rr[j] + vy * t
        lx = cc[j] + vx * t
        dmax = float(-h[np.rint(ly).astype(int), np.rint(lx).astype(int)].min())
        if dmax > tc["max_depth_m"]:
            continue
        kind = "tombolo" if ratio <= tc["ratio"] else "salient"
        reach = 1.0 if kind == "tombolo" else 0.45                 # a salient grows only part way
        r0, r1 = int(max(min(ly.min(), ly.max()) - 12, 0)), int(min(max(ly.min(), ly.max()) + 12, ny))
        c0, c1 = int(max(min(lx.min(), lx.max()) - 12, 0)), int(min(max(lx.min(), lx.max()) + 12, nx))
        yy, xx = np.mgrid[r0:r1, c0:c1]
        # distance to the segment from the mainland end (t = 1) back towards the island
        px, py = lx[-1], ly[-1]
        sx, sy = lx[0] - px, ly[0] - py
        L2 = sx * sx + sy * sy + 1e-9
        tt = np.clip(((xx - px) * sx + (yy - py) * sy) / L2, 0, reach)
        dd = np.hypot(xx - (px + tt * sx), yy - (py + tt * sy)) * dx
        w = tc["width_m"] * (1.0 + 0.4 * (1 - tt / max(reach, 1e-6)))  # a little wider where it meets the mainland
        bh = float(np.median(berm[rr, cc]))
        prof = np.where(dd <= w / 2, bh, bh - (dd - w / 2) * ccfg["spits"]["flank_slope"])
        blk = out[r0:r1, c0:c1]
        made = prof > h[r0:r1, c0:c1]
        blk[made] = np.maximum(blk[made], prof[made])
        res.append(dict(kind=kind, island_km2=round(float(sz[k]), 3), gap_m=round(gap), width_m=round(width)))
    log(f"  tombolos and salients: {len(res)}")
    return out, res


def exposure_cfg(cfg, ccfg):
    """The 64 m coast settings with the 8 m pass's own exposure scale (config/coast_fine.yaml `exposure`)."""
    import copy
    cfg = copy.deepcopy(cfg)
    cfg["coast"]["exposed_power_kw"] = list(ccfg["exposure"]["power_kw"])
    return cfg


# --------------------------------------------------------------------------------------------- run
def run(tile: Path, out: Path | None = None, cfg=None, ccfg=None, log=print):
    t_all = time.time()
    cfg = cfg or CO.load_cfg()
    ccfg = ccfg or load_cfg()
    cfg = exposure_cfg(cfg, ccfg)
    Z = np.load(tile, allow_pickle=True)
    T = {k: Z[k] for k in ("h", "ocean", "units", "sed", "q", "lat", "rain", "dx", "x0", "z0") if k in Z.files}
    L = np.load(L0)
    C = np.load(C64, allow_pickle=True) if C64.exists() else None
    if C is None:
        log("  NO TIDE FILE: uniform 3.5 m spring range (trial only)")
    stats = {}
    t0 = time.time()
    W, wi = waves8(T, L, cfg, ccfg, log)
    stats["waves"] = dict(seconds=round(time.time() - t0), **wi)
    Td = tide_on(T, C)
    t0 = time.time()
    R = classes(T, W, Td, cfg, ccfg, log)
    stats["classes"] = dict(seconds=round(time.time() - t0), peak_mb=round(peak_mb()))
    t0 = time.time()
    B, info = build(T, W, Td, R, cfg, ccfg, log)
    stats["build"] = dict(seconds=round(time.time() - t0), peak_mb=round(peak_mb()), **info)
    out = out or OUTROOT / ccfg["out"]["dir"] / (Path(tile).stem + "_coast.npz")
    out.parent.mkdir(parents=True, exist_ok=True)
    del R
    T2 = {k: Z[k] for k in Z.files if k not in ("h", "ocean")}
    T2["h_before_coast"] = np.asarray(T["h"], np.float32)
    T2["ocean_before_coast"] = np.asarray(T["ocean"], bool)
    T2["h"] = B["h"]
    T2["ocean"] = B["ocean"]
    T2["coast_class"] = B["coast_class"]
    T2["coast_class_names"] = np.array(CLASSES)
    for k in ("beach_width_m", "cliff_height_m", "exposure", "tide_range"):
        T2["coast_" + k] = B[k].astype(np.float16)
    for k in ("platform", "stacks", "flat", "marsh", "creek", "spit", "cliff", "beach"):
        T2["coast_" + k] = B[k]
    for k in ("hs_mean", "hs_storm", "power_kw", "fetch_mean_km", "open_share"):
        T2["wave_" + k] = W[k].astype(np.float16)
    T2["wave_drift_m3yr"] = W["drift_m3yr"].astype(np.float32)
    np.savez_compressed(out, **T2)
    stats["seconds"] = round(time.time() - t_all)
    stats["peak_mb"] = round(peak_mb())
    out.with_suffix(".json").write_text(json.dumps(stats, indent=1, default=float))
    log(json.dumps(stats, default=float))
    return out


if __name__ == "__main__":
    a = sys.argv[1:]
    if not a:
        sys.exit(__doc__)
    print(run(Path(a[0]), Path(a[1]) if len(a) > 1 else None))
