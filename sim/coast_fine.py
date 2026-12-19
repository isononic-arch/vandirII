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
    """config/coast_fine.yaml, with overrides from VANDIR_COAST_SET="a.b=v;c.d=w" (values read as YAML)."""
    cfg = yaml.safe_load(Path(path).read_text())
    for item in filter(None, os.environ.get("VANDIR_COAST_SET", "").split(";")):
        key, val = item.split("=", 1)
        node = cfg
        *parts, last = key.strip().split(".")
        for part in parts:
            node = node[part]
        node[last] = yaml.safe_load(val)
    return cfg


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
    q = np.asarray(T["q"], np.float32) / YEAR
    h, ocean, isl_info = drown_islets(h0, ocean0, np.asarray(T["ocean64"], bool), R, W, cfg, ccfg, dx, log)
    h, ocean, cut_info = retreat(h, ocean, W, Td, R, cfg, ccfg, dx, log)
    h, ocean, sm_info = smooth_shore(h, ocean, W, Td, R, q, Td["current_spring"], cfg, ccfg, dx, log,
                                     ocean64=np.asarray(T["ocean64"], bool))   # cleans the cut edges too
    xi0 = (float(T["x0"]) / dx + np.arange(h.shape[1])).astype(np.int32)[None, :] + np.zeros((h.shape[0], 1), np.int32)
    zi0 = (float(T["z0"]) / dx + np.arange(h.shape[0])).astype(np.int32)[:, None] + np.zeros((1, h.shape[1]), np.int32)
    h, ocean, rd_info = round_straight(h, ocean, W, Td, cfg, ccfg, xi0, zi0, dx, log)
    sm_info.update(rd_info)
    del xi0, zi0
    cut_info.update(isl_info, **sm_info)
    land = ~ocean
    ny, nx = h.shape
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

    # ---- 7. spits first: their lee holds the quietest water, where flats and marsh grow
    sp_mask, sp_lee, sp_info = spits(h, ocean, W, R, berm, mhws, expo, Td["current_spring"], xi, zi, dx, ccfg, log)
    h = np.where(sp_mask > 0, np.maximum(h, sp_mask), h)
    tb_mask, tb_info = tombolos(h, ocean, berm, expo, R["sand_supply"], dx, ccfg, log)
    h = np.where(tb_mask > 0, np.maximum(h, tb_mask), h)
    info["spits"] = sp_info
    info["tombolos"] = tb_info
    built = (sp_mask > 0) | (tb_mask > 0)

    # ---- 8. tidal flats and salt marsh, bounded by heights, not distances. Mud raises the shallow floor of quiet
    # water towards low water: the floor down to low water minus `max_fill_m` is lifted, deeper floor (channels) is
    # left, so a flat ends at a contour of the old floor and at its channels, as real flats do. Its share fades with
    # the shore's flat score (no sharp lateral ends).
    fc = ccfg["flats"]
    flat_s = Sx[ix["tidal_flat"]] + Sx[ix["salt_marsh"]] + Sx[ix["mangrove"]]
    flat_shore = ramp(flat_s, 0.15, 0.45) * (Rng >= fc["min_range_m"]) * (Td["current_spring"] < fc["scour_speed_ms"])
    # the flat score spreads out from the shore as a wide normalised Gaussian (sediment spreading from the shore that
    # feeds it), so lateral edges are smooth curves, never the straight edges of a nearest-shore map
    sg = fc["spread_m"] / dx
    den_f = ndi.gaussian_filter(shore_any.astype(np.float32), sg)
    num_f = ndi.gaussian_filter(np.where(shore_any, np.broadcast_to(flat_shore, (ny, nx)), 0).astype(np.float32), sg)
    wgt = np.where(den_f > 1e-4, num_f / np.maximum(den_f, 1e-6), 0).astype(np.float32)
    wgt = np.maximum(wgt, sp_lee.astype(np.float32))
    wgt = wgt * np.clip(1.0 - d_land / fc["max_width_m"], 0, 1) ** 0.5
    wgt = np.clip(wgt * (1.0 + fc["edge_wobble"] * vnoise(xi, zi, fc["edge_scale_m"] / dx, 61)), 0, 1)
    # the floor in front of rocky and steep shores drops away: a shelf left at the tide's level by the 8 m ground
    # (its drape of drowned floors) does not fit a mountain shore. Blended by the flat score, so flats keep theirs.
    nf = ccfg["nearshore"]
    # it descends at the rock's slope until it meets the 64 m map's own floor there, then follows that: no step, no ditch
    rock_floor = -(nf["toe_m"] + d_land * (nf["slope"][0] + (nf["slope"][1] - nf["slope"][0]) * sp(hard)))
    rock_floor = np.maximum(rock_floor, np.minimum(np.asarray(T["h64"], np.float32), -nf["toe_m"]))
    lower_zone = ocean & ~platform & ~stacks & ~built & ~sea_ok & (d_land <= nf["reach_m"])
    target = wgt * h + (1 - wgt) * np.minimum(h, rock_floor)
    h = np.where(lower_zone, np.minimum(h, target), h).astype(np.float32)
    info["nearshore_lowered_km2"] = round(float((lower_zone & (target < h + 0.01) & (rock_floor < h)).sum() * dx * dx / 1e6), 3)
    # ---- delta fronts at sheltered river mouths (Goldstream, Cowichan, Nanaimo, Squamish; the Skokomish in Hood
    # Canal): the river's sediment builds a fan of bare flat from mean sea level down to low water, then a front
    # sloping down to the basin floor, instead of a plain at +1 m standing over deep water. Narrow channels (a tidal
    # river) are left as they are; the river's channel is carried across the flat by the creek routing below.
    dl = ccfg["delta"]
    rch = max(1, int(round(dl["channel_m"] / 2 / dx)))
    wide = ndi.distance_transform_edt(~(ndi.distance_transform_edt(ocean) > rch)) <= rch
    narrow = ocean & ~wide
    qmax = ndi.maximum_filter(q, size=7)
    # one source per river: the river's cells (land, flow over min_q) that touch the sea, grouped; each group's
    # strongest cell is moved to the nearest wide water (the mouth of its estuary channel)
    st4 = ndi.generate_binary_structure(2, 1)
    riv_mouth = land & (q >= dl["min_q_m3s"]) & ndi.binary_dilation(ocean, structure=st4)
    src = np.zeros((ny, nx), bool)
    qsrc = np.zeros((ny, nx), np.float32)
    n_src = 0
    if riv_mouth.any():
        labm, nm = ndi.label(riv_mouth, structure=np.ones((3, 3)))
        _, (wr, wc) = ndi.distance_transform_edt(~wide, return_indices=True)
        for k in range(1, nm + 1):
            rr_, cc_ = np.nonzero(labm == k)
            j = int(np.argmax(q[rr_, cc_]))
            r1, c1 = wr[rr_[j], cc_[j]], wc[rr_[j], cc_[j]]
            if expo[r1, c1] < dl["max_exposure"] and np.hypot(r1 - rr_[j], c1 - cc_[j]) * dx <= dl["max_channel_m"]:
                src[r1, c1] = True
                qsrc[r1, c1] = max(qsrc[r1, c1], float(q[rr_[j], cc_[j]]))
                n_src += 1
    info["delta_sources"] = n_src
    delta_fill = np.zeros((ny, nx), bool)
    if src.any():
        D, (dr_, dc_) = ndi.distance_transform_edt(~src, return_indices=True)
        D = D.astype(np.float32) * dx
        qs = qsrc[dr_, dc_]
        Rd = dl["radius_m"] * np.maximum(qs, 1e-3) ** dl["radius_exp"] * (1.0 + dl["lobe_wobble"] * vnoise(xi, zi, dl["lobe_scale_m"] / dx, 81))
        fl = dl["flat_share"] * Rd
        mlw_d = sp(mlw)
        tgt = np.where(D <= fl, -0.05 + (mlw_d + 0.05) * np.clip(D / np.maximum(fl, dx), 0, 1) ** 0.7,
                       mlw_d - (D - fl) * dl["front_slope"])
        delta_fill = ocean & wide & (D <= 3 * Rd) & (tgt > h) & (tgt - h <= dl["max_fill_m"]) & (expo < dl["max_exposure"])
        h = np.where(delta_fill, tgt, h).astype(np.float32)
        del D, dr_, dc_, qs, Rd, fl, tgt
    info["delta_km2"] = round(float(delta_fill.sum() * dx * dx / 1e6), 3)
    F = fc["max_fill_m"]
    mlw_s = sp(mlw)
    raise_by = np.clip(mlw_s - h, 0, F) * np.clip((h - (mlw_s - 2 * F)) / F, 0, 1) * wgt
    zone = ocean & ~platform & ~stacks & ~built & ~narrow & (Td["current_spring"] < fc["scour_speed_ms"])
    hn = np.where(zone, h + raise_by, h)
    # the intertidal floor between low water and mean sea level is evened a little (mud drapes it)
    inter = zone & (hn >= mlw_s) & (expo < fc["max_exposure"])        # any quiet floor above low water is a flat
    hn = np.where(inter, np.minimum(0.6 * hn + 0.4 * ndi.uniform_filter(hn, 5), -0.05), hn)
    flat = inter
    lab, nlab = ndi.label(flat)                              # flats grow out from the shore: no detached banks
    if nlab:
        keep = np.unique(lab[flat & (d_land <= 2 * dx)])
        flat = np.isin(lab, keep[keep > 0])
    h = np.where(zone & (flat | (hn < mlw_s)), hn, h)
    # salt marsh: low ground joined to a flat shore, between mean high water neaps and springs. Below neap high
    # water it stays bare mud; above spring high water plus a little it is dry land. The edges are contours.
    mhwn = ccfg["tide"]["mhwn_share"] * Rng
    tol = fc["marsh_tol_m"] * (1.0 + 0.4 * vnoise(xi, zi, 200 / dx, 71))
    lim = pick(mhws) + tol
    hs5 = ndi.uniform_filter(h, 5)
    low = land & ~is_cliff & (h <= lim) & (hs5 <= lim) & (d_sea <= fc["marsh_reach_m"])
    lab, nlab = ndi.label(low)
    tidal_land = np.zeros_like(low)
    if nlab:
        here = (wgt > 0.3) | sp_lee | delta_fill
        touch = np.unique(lab[low & (d_sea <= 1.5 * dx) & ndi.binary_dilation(here & ocean, iterations=2)])
        tidal_land = np.isin(lab, touch[touch > 0])
    hm = np.where(tidal_land, np.minimum(0.5 * h + 0.5 * hs5, pick(mhws) + 0.15), h)
    marsh_low = pick(mhwn) - fc["marsh_below_neaps_m"] + 0.15 * vnoise(xi, zi, 60 / dx, 73)      # pioneer marsh starts a little below neaps
    marsh_zone = tidal_land & (hm >= marsh_low)
    upper_mud = tidal_land & ~marsh_zone
    h = np.where(tidal_land, hm, h)
    flat = flat | upper_mud
    # creeks: trees grown headward from the low-water edge, as lines for the block writer to cut at 1 m (not on the
    # 8 m cells); and each river's own channel across its delta flat, down the flat to the low-water edge
    creek = np.zeros((ny, nx), bool)
    tidal = flat | marsh_zone
    creek_lines = []
    if tidal.sum() > 50:
        from sim import coast_creeks as CK
        deep = ocean & ~tidal & (h < sp(mlw))
        creek_lines = CK.grow(tidal, deep, float(T["x0"]), float(T["z0"]), dx, ccfg["creeks"], log)
        bars = []
        n_before = len(creek_lines)
        creek_lines += river_across_flats(src, qsrc, tidal, deep & ~narrow, float(T["x0"]), float(T["z0"]), dx, ccfg["creeks"], bars)
        # middle-ground bars between the arms: low sand shoals up to about mean low water plus a little
        XX = float(T["x0"]) + (np.arange(nx) + 0.5) * dx
        ZZ = float(T["z0"]) + (np.arange(ny) + 0.5) * dx
        for bx, bz, th, w, L in bars:
            c0_, c1_ = int((bx - L - float(T["x0"])) / dx), int((bx + L - float(T["x0"])) / dx) + 1
            r0_, r1_ = int((bz - L - float(T["z0"])) / dx), int((bz + L - float(T["z0"])) / dx) + 1
            c0_, r0_ = max(c0_, 0), max(r0_, 0)
            if c1_ <= c0_ or r1_ <= r0_:
                continue
            gx_, gz_ = np.meshgrid(XX[c0_:c1_] - bx, ZZ[r0_:r1_] - bz)
            u = gx_ * np.cos(th) + gz_ * np.sin(th)
            v = -gx_ * np.sin(th) + gz_ * np.cos(th)
            e = (u / (0.45 * L)) ** 2 + (v / (0.9 * w)) ** 2
            crest = sp(mlw)[r0_:r1_, c0_:c1_] + ccfg["creeks"]["bar_above_mlw_m"]
            hb = np.where(e < 1, crest - (crest - h[r0_:r1_, c0_:c1_]) * e, -1e9)
            blk = h[r0_:r1_, c0_:c1_]
            raise_ = ocean[r0_:r1_, c0_:c1_] & (hb > blk)
            blk[raise_] = hb[raise_]
            flat[r0_:r1_, c0_:c1_] |= raise_
        info["mouth_bars"] = len(bars)
        info["river_lines_m"] = [int(len(P)) for P in creek_lines[n_before:]]
    info["flat_km2"] = float(flat.sum() * dx * dx / 1e6)
    info["marsh_km2"] = float(marsh_zone.sum() * dx * dx / 1e6)

    # ---- the new sea: old sea still below mean sea level, joined to the open sea; lakes untouched
    # (pieces cut off behind a bar stay sea: a lagoon holds tidal water through its inlet or seeps through the barrier)
    new_ocean = ocean & (h < 0)
    new_land_made = (~(h < 0)) & ocean
    info["new_land_km2"] = float(new_land_made.sum() * dx * dx / 1e6)

    # ---- class raster: the dominant smoothed type at the shore, landforms built here written over it
    # the shore zone: ground between low water and spring high water plus the waves' run-up, joined to the waterline.
    # Its width is the slope across that height band, so it changes all the time: nothing under a face, a few metres
    # on a steep rocky shore, hundreds of metres on a flat. (Not a band of fixed width.)
    hb = ccfg["classes"]
    runup = hb["runup_m"][0] + hb["runup_m"][1] * pick(W["hs_mean"]) * pick(expo)
    zone_l = land & (h <= pick(mhws) + runup) & (d_sea <= hb["reach_m"])
    zone_s = ocean & (h >= pick(mlw)) & (d_land <= hb["reach_m"])
    zone = zone_l | zone_s
    labz, nz = ndi.label(zone)
    wl = (land & (d_sea <= 1.0 * dx)) | (ocean & (d_land <= 1.0 * dx))
    if nz:
        keepz = np.unique(labz[zone & wl])
        zone = np.isin(labz, keepz[keepz > 0])
    near_shore = zone
    base = pick(R["dominant"])
    # a cliff or platform class only where one was built here; elsewhere the shore is a low rocky one
    cliffy = np.isin(base, [ix["cliff_hard"], ix["cliff_soft"], ix["platform"]])
    base = np.where(cliffy, ix["rock_shore"], base).astype(np.uint8)
    # ... and wherever the ground itself meets the sea in a face (35 degrees or more, 5 m or more of rise within
    # 24 m of the waterline), whoever made it: the same definition as studies/coast8/tables.py
    gy, gx = np.gradient(h, dx)
    steep = np.degrees(np.arctan(np.hypot(gx, gy))) >= 35
    face = land & (d_sea <= 3 * dx) & ndi.maximum_filter(steep & land, size=5) & \
        (ndi.maximum_filter(np.where(land, h, -1e9), size=7) - pick(np.zeros_like(h)) >= 5)
    base = np.where(face & (base == ix["rock_shore"]), np.where(hard >= 0.5, ix["cliff_hard"], ix["cliff_soft"]), base).astype(np.uint8)
    cls = np.where(near_shore, base, 255).astype(np.uint8)
    fsel = face & (d_sea <= 2 * dx)                                # a face: its own cells only
    cls[fsel] = np.where(hard >= 0.5, ix["cliff_hard"], ix["cliff_soft"])[fsel]
    bsel = beach_land | (sea_ok & (h > pick(mlw) - 0.5))
    cls[bsel] = np.where(pick(shingle), ix["shingle"], ix["sand_beach"])[bsel]
    csel = is_cliff & (d_sea <= 2 * dx)
    cls[csel] = np.where(hard_side, ix["cliff_hard"], ix["cliff_soft"])[csel]
    cls[platform] = ix["platform"]
    cls[flat] = ix["tidal_flat"]
    cls[marsh_zone] = ix["salt_marsh"]
    cls[(sp_mask > 0) | (tb_mask > 0)] = ix["sand_beach"]
    cls[stacks] = ix["cliff_hard"]
    keep_none = cls == 255
    cls = majority(cls, ccfg["classes"]["majority_cells"])
    cls[keep_none] = 255                                           # the filter cleans speckle, it does not widen the band
    out = dict(h=h.astype(np.float32), ocean=new_ocean, coast_class=cls, beach_width_m=beach_w,
               cliff_height_m=cliff_h_at, platform=platform, stacks=stacks, flat=flat, marsh=marsh_zone, creek=creek,
               spit=(sp_mask > 0) | (tb_mask > 0), exposure=expo.astype(np.float32), tide_range=Rng.astype(np.float32),
               cliff=is_cliff, beach=beach_land, creek_lines=creek_lines)
    return out, info


def river_across_flats(src, qsrc, tidal, deep, x0, z0, dx, c, bars=None):
    """Each river's channel from its mouth across the delta flat to the low-water edge: down the distance-to-deep
    field, with a slow wander; width from the river's flow (`river_width`: a x Q^b, m)."""
    out = []
    bars = [] if bars is None else bars
    if not src.any():
        return out
    dist = ndi.distance_transform_edt(~deep) * dx
    dist = ndi.gaussian_filter(dist, 1.5)
    gy, gx = np.gradient(dist)
    ny, nx = tidal.shape
    for r, cc in zip(*np.nonzero(src)):
        q = float(qsrc[r, cc])
        w = c["river_width"][0] * max(q, 0.1) ** c["river_width"][1]
        pos = np.array([r, cc], float)
        P = [pos.copy()]
        wob = (r * 0.37 + cc * 0.11) % 6.28
        for _ in range(int(c["max_len_m"] / c["step_m"])):
            ri, ci = int(round(pos[0])), int(round(pos[1]))
            if not (0 <= ri < ny and 0 <= ci < nx) or deep[ri, ci]:
                break
            g = np.array([-gy[ri, ci], -gx[ri, ci]])
            if np.hypot(*g) < 1e-6:
                break
            th = np.arctan2(g[0], g[1]) + np.radians(c["wander_deg"]) * 0.5 * np.sin(wob)
            wob += c["step_m"] / c["wander_m"]
            pos = pos + c["step_m"] / dx * np.array([np.sin(th), np.cos(th)])
            P.append(pos.copy())
        P = np.array(P)
        if len(P) < 3:
            continue
        X = x0 + (P[:, 1] + 0.5) * dx
        Z = z0 + (P[:, 0] + 0.5) * dx
        s = np.r_[0, np.cumsum(np.hypot(np.diff(X), np.diff(Z)))]
        t = np.arange(0, s[-1], 1.0)
        sm = lambda v: ndi.gaussian_filter1d(np.interp(t, s, v), 3, mode="nearest")
        Xs, Zs = sm(X), sm(Z)
        dep = c["depth"][0] + c["depth"][1] * w
        # the trunk splits into two arms around a middle-ground bar (Wright 1977; the Skokomish and Nisqually fronts):
        # the split stands at `split_share` of the way across, the arms part at `arm_deg` and narrow to width / sqrt 2
        k = int(len(t) * c["split_share"])
        if len(t) - k < 3 * w or k < 3:
            flare = 1.0 + c["mouth_flare"] * (t / max(s[-1], 1.0)) ** 2
            out.append(np.c_[Xs, Zs, w / 2 * flare, np.full(len(t), dep), np.zeros(len(t))].astype(np.float32))
            continue
        out.append(np.c_[Xs[:k], Zs[:k], np.full(k, w / 2), np.full(k, dep), np.zeros(k)].astype(np.float32))
        ux, uz = Xs[k] - Xs[k - 3], Zs[k] - Zs[k - 3]
        th0 = np.arctan2(uz, ux)
        n_arm = len(t) - k + int(2 * w)
        for sgn in (-1, 1):
            th = th0 + sgn * np.radians(c["arm_deg"])
            ta = np.arange(n_arm, dtype=np.float32)
            bend = sgn * np.radians(c["arm_deg"]) * 0.5 * (ta / n_arm) ** 2         # the arms straighten seaward
            ax_ = Xs[k] + np.cumsum(np.cos(th - bend))
            az_ = Zs[k] + np.cumsum(np.sin(th - bend))
            wa = w / np.sqrt(2) * (1.0 + c["mouth_flare"] * (ta / n_arm) ** 2)
            out.append(np.c_[ax_, az_, wa / 2, np.full(n_arm, dep * 0.8), np.zeros(n_arm)].astype(np.float32))
        bars.append((Xs[k] + np.cos(th0) * (n_arm * 0.55), Zs[k] + np.sin(th0) * (n_arm * 0.55), th0, w, n_arm))
    return out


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


def smooth_shore(h, ocean, W, Td, R, q, cur, cfg, ccfg, dx, log=print, ocean64=None):
    """Waves straighten an exposed shore: small headlands are cut back to platform, small inlets fill with beach.
    The radius grows with exposure (`smooth.radius_m`): an open shore loses every wiggle narrower than about twice
    it, a sheltered harbour keeps its drowned-valley raggedness. Opening and closing are done with distance
    transforms at a few radii, each cell taking the result for its own exposure. River mouths (a stream of
    `river_q_m3s` within `river_m`) and fast tidal water stay open; the mainland must stay one piece."""
    c = ccfg["smooth"]
    land = ~ocean
    expo = ramp(np.log(np.maximum(W["power_kw"], 0.01)), np.log(cfg["coast"]["exposed_power_kw"][0]),
                np.log(cfg["coast"]["exposed_power_kw"][1]))
    radii = np.array(c["radius_m"], np.float32) / dx                     # [sheltered, exposed] in cells
    rcell = radii[0] + (radii[1] - radii[0]) * expo ** c["exposure_power"]
    if ocean64 is not None:
        # spur ridges of the 8 m relief that run out past the 64 m map's shore into its sea are planed harder: a thin
        # finger of rock standing in the swell does not last (the "outer cliffs" spikes)
        beyond = ndi.binary_dilation(ocean64, iterations=2)
        rcell = np.where(beyond, np.maximum(rcell, c["beyond_64m_radius_m"] / dx * np.maximum(expo, 0.3) ** 0.5), rcell)
    # the signed distance to the waterline (cells; land positive), smoothed with a Gaussian whose width follows the
    # exposure, blended continuously between a few widths so there are no seams; the new waterline is its zero
    phi = (ndi.distance_transform_edt(land) - ndi.distance_transform_edt(ocean)).astype(np.float32)
    phi = np.clip(phi, -3 * radii[1], 3 * radii[1])
    levels = np.linspace(radii[0], radii[1], 5)
    sm = [ndi.gaussian_filter(phi, max(lv / 2.0, 0.5)) for lv in levels]
    t = np.clip((rcell - levels[0]) / (levels[1] - levels[0]), 0, len(levels) - 1 - 1e-6)
    k = np.floor(t).astype(int)
    f = (t - k).astype(np.float32)
    phis = np.zeros_like(phi)
    for i in range(len(levels) - 1):
        m = k == i
        phis[m] = (1 - f[m]) * sm[i][m] + f[m] * sm[i + 1][m]
    del sm
    new_land = phis > 0
    cut = land & ~new_land
    fill = ocean & new_land
    river = ndi.maximum_filter((q >= c["river_q_m3s"]).astype(np.uint8), size=2 * int(c["river_m"] / dx) + 1) > 0
    fill &= ~river & (cur < c["scour_speed_ms"])
    cut &= ~river
    Rng = Td["range_spring"]
    h2 = h.copy()
    h2[cut] = np.minimum(h[cut], (-0.15 * Rng[cut] - 0.3)).astype(np.float32)            # planed to the platform
    fill_h = (c["fill_height_share"] * Rng).astype(np.float32)                         # below spring high water
    h2[fill] = np.maximum(h[fill], fill_h[fill])                                       # a bay-head beach or flat
    oc2 = (ocean & ~fill) | cut
    # new water must join the sea it was cut from: pockets inside the land stay land
    lab_s, ns = ndi.label(oc2)
    joined = np.unique(lab_s[ocean & oc2])
    pocket = oc2 & ~np.isin(lab_s, joined[joined > 0])
    oc2 &= ~pocket
    h2 = np.where(pocket, h, h2)
    cut &= ~pocket
    # the mainland stays one piece
    lab0, _ = ndi.label(land)
    sz0 = np.bincount(lab0.ravel()); sz0[0] = 0
    main0 = lab0 == np.argmax(sz0)
    lab, n = ndi.label(~oc2)
    sz = np.bincount(lab.ravel()); sz[0] = 0
    main1 = lab == np.argmax(sz)
    lost = main0 & ~oc2 & ~main1
    if lost.sum() * dx * dx > 0.005e6:
        undo = ndi.binary_dilation(lost, iterations=int(radii[1]) + 2) & cut
        h2 = np.where(undo, h, h2)
        oc2 = np.where(undo, ocean, oc2)
    info = dict(smooth_cut_km2=round(float((cut & oc2).sum() * dx * dx / 1e6), 3),
                smooth_fill_km2=round(float((fill & ~oc2).sum() * dx * dx / 1e6), 3))
    log(f"  shore smoothed by exposure: cut {info['smooth_cut_km2']} km2, filled {info['smooth_fill_km2']} km2")
    return h2, oc2, info


def round_straight(h, ocean, W, Td, cfg, ccfg, xi, zi, dx, log=print):
    """PROPOSAL, off by default (`rounding.enabled`): sheltered shores that run dead straight for hundreds of metres
    (edges the 64 m map drew along its grid: the knob on the harbour's south shore, the south end of the north-west
    island) are given the small coves and points of a drowned coast. The signed distance to the waterline is moved by
    a smooth world-keyed wave of `amplitude_m` and `wavelength_m`, weighted by how straight the shore is there (shore
    cells within `window_m` against the count a straight line would have) and by shelter. Ground that becomes sea is
    lowered to a shallow floor; ground that becomes land is raised to just above high water (a low point or a filled
    cove head)."""
    c = ccfg["rounding"]
    if not c.get("enabled", False):
        return h, ocean, dict(rounding="off")
    land = ~ocean
    expo = ramp(np.log(np.maximum(W["power_kw"], 0.01)), np.log(cfg["coast"]["exposed_power_kw"][0]),
                np.log(cfg["coast"]["exposed_power_kw"][1]))
    st4 = ndi.generate_binary_structure(2, 1)
    shore = land & ndi.binary_dilation(ocean, structure=st4)
    k = 2 * int(c["window_m"] / dx) + 1
    count = ndi.uniform_filter(shore.astype(np.float32), k) * k * k
    straight_line = 2 * c["window_m"] / dx                               # shore cells a straight line leaves in the window
    ratio = count / straight_line
    w = ramp(c["straight_ratio"][1] - ratio, 0.0, c["straight_ratio"][1] - c["straight_ratio"][0])
    w = ndi.gaussian_filter(np.where(shore, w, 0).astype(np.float32), c["window_m"] / dx / 3)
    w = np.clip(w / max(float(w.max()), 1e-6) * 2.0, 0, 1) * (1 - ramp(expo, c["exposure"][0], c["exposure"][1]))
    phi = (ndi.distance_transform_edt(land) - ndi.distance_transform_edt(ocean)).astype(np.float32) * dx
    wave = vnoise(xi, zi, c["wavelength_m"] / dx / 2, 91) + 0.5 * vnoise(xi, zi, c["wavelength_m"] / dx / 5, 92)
    phi2 = phi + c["amplitude_m"] * w * wave
    to_sea = land & (phi2 < 0) & (phi < c["amplitude_m"] * 1.5)
    to_land = ocean & (phi2 > 0) & (phi > -c["amplitude_m"] * 1.5)
    Rng = Td["range_spring"]
    h2 = h.copy()
    h2[to_sea] = np.minimum(h[to_sea], -(0.3 + 0.03 * np.abs(phi2[to_sea])))
    h2[to_land] = np.maximum(h[to_land], 0.5 * Rng[to_land] + 0.3 + 0.02 * phi2[to_land])
    oc2 = (ocean & ~to_land) | to_sea
    info = dict(rounding_to_sea_km2=round(float(to_sea.sum() * dx * dx / 1e6), 3),
                rounding_to_land_km2=round(float(to_land.sum() * dx * dx / 1e6), 3))
    log(f"  straight sheltered shores rounded: {info}")
    return h2.astype(np.float32), oc2, info


def drown_islets(h, ocean, ocean64, R, W, cfg, ccfg, dx, log=print):
    """Land the 64 m map does not have needs a cause. Islets of the 8 m ground are kept where the 64 m map has land,
    or where they are hard rock off an exposed shore close to the mainland (a stack or skerry); the rest (drowned
    hilltops of the 8 m relief left in bays) go back under water as shoals."""
    c = ccfg["islets"]
    land = ~ocean
    lab, n = ndi.label(land)
    if n < 2:
        return h, ocean, dict(islets_drowned=0)
    sz = np.bincount(lab.ravel()) * dx * dx / 1e6
    sz[0] = 0
    main = int(np.argmax(sz))
    d_main = ndi.distance_transform_edt(lab != main) * dx
    expo = ramp(np.log(np.maximum(W["power_kw"], 0.01)), np.log(cfg["coast"]["exposed_power_kw"][0]),
                np.log(cfg["coast"]["exposed_power_kw"][1]))
    near64 = ndi.binary_dilation(~ocean64, iterations=c["map64_reach_cells"])   # an islet on or beside 64 m land stays
    ids = np.arange(1, n + 1)
    has64 = ndi.maximum(near64, lab, ids)
    hard_m = ndi.mean(R["hard"], lab, ids)
    expo_m = ndi.maximum(expo, lab, ids)
    dmin = ndi.minimum(d_main, lab, ids)
    keep = np.zeros(n + 1, bool)
    keep[main] = True
    big = sz[1:] >= c["keep_km2"]
    stack = (hard_m >= c["stack_hard"]) & (expo_m >= c["stack_exposure"]) & (dmin <= c["stack_reach_m"])
    keep[1:] |= big | has64 | stack
    drown = land & ~keep[lab]
    h2 = np.where(drown, np.minimum(h, -c["shoal_depth_m"]), h).astype(np.float32)
    oc2 = ocean | drown
    info = dict(islets=int(n - 1), islets_drowned=int((~keep[1:]).sum()), islets_drowned_km2=round(float(drown.sum() * dx * dx / 1e6), 3))
    log(f"  islets: {info['islets']}, drowned {info['islets_drowned']} ({info['islets_drowned_km2']} km2)")
    return h2, oc2, info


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
    cut_w = ndi.gaussian_filter(cut_w.astype(np.float32), 3.0)            # the retreat varies smoothly along the shore
    body = ndi.maximum_filter(d_sea, size=2 * int(np.ceil(pc["cut_share"] * pc["width_m"]["soft"][1] * pc["keep_body"] / dx)) + 1)
    sig = pc.get("edge_smooth_m", 0) / dx
    if sig > 0:
        # waves refract on to headlands and cut them back hardest (the Olympic coast's Point of Arches: the points are
        # planed to reef and stacks, the cliff line behind runs smooth). The cliff foot is the shore blurred over
        # `edge_smooth_m`, moved inland by the cut width: a thin spur is planed whole to platform, coves are left be;
        # no cut reaches further than `max_reach` cut widths from the old waterline. The mainland check below holds.
        phi = (d_sea - ndi.distance_transform_edt(ocean) * dx).astype(np.float32)
        phi = ndi.gaussian_filter(np.clip(phi, -4 * sig * dx, 4 * sig * dx), sig)
        cut = land & (phi <= cut_w) & (cut_w > dx) & (d_sea <= pc.get("max_reach", 3.0) * cut_w)
    else:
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
        if sig > 0:                                     # small pieces left on the platform stand as stacks and reefs
            sz_l = np.bincount(lab.ravel(), minlength=n + 1) * dx * dx
            lost &= sz_l[lab] >= pc.get("stack_keep_m2", 5000)
        if lost.any():
            undo = ndi.binary_dilation(lost, iterations=int(pc["width_m"]["soft"][1] / dx)) & cut
            h2 = np.where(undo, h, h2)
            oc2 = np.where(undo, ocean, oc2)
    info = dict(retreat_km2=round(float((oc2 & ~ocean).sum() * dx * dx / 1e6), 3))
    log(f"  platforms cut into exposed rock: {info['retreat_km2']} km2")
    return h2.astype(np.float32), oc2, info


def creeks(h, tidal, ocean, xi, zi, mlw, dx, fc, inflow=None):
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
    if inflow is not None:                                   # a river entering the flat: its channel carries on across it
        area += inflow[rows, cols]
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


def spits(h, ocean, W, R, berm, mhws, expo, cur, xi, zi, dx, ccfg, log=print):
    """Spits on the pattern of Dungeness and Sidney Spit: they grow from a headland or a turn in the shore, in the
    drift direction, over a shallow shelf (under `max_depth_m`), from a narrow root to a wider recurved tip, standing
    `crest_m` above spring high water, with a lagoon behind.

    A site is a shore sea cell with enough sand-carrying drift (the drift is capped by what the cliffs and rivers
    supply: `drift_cap_m3yr`, scaled by the shore's sand supply) whose shore falls away down-drift (the water `probe_m`
    ahead is `away_m` from land) and whose first `shelf_m` ahead is shallower than `max_depth_m`. Sites are ranked by
    the length they can grow and the best `max_per_tile`, `spacing_m` apart, are built. The path bends slowly landward,
    stops where the water deepens, the tide runs fast, or other land comes within `inlet_m`. Returns crest heights
    (0 where none), the lee (lagoon) mask and a list."""
    sc = ccfg["spits"]
    ny, nx = h.shape
    out = np.zeros((ny, nx), np.float32)
    lee = np.zeros((ny, nx), bool)
    land = ~ocean & (h >= 0)
    st4 = ndi.generate_binary_structure(2, 1)
    shore_sea = ocean & ndi.binary_dilation(land, structure=st4)
    de, ds = W["drift_e"], W["drift_s"]
    q_raw = np.hypot(de, ds)
    sand = R["sand_supply"]
    q = np.minimum(q_raw, sc["drift_cap_m3yr"]) * np.clip(sand / 0.5, 0.05, 1.0)       # supply-limited drift
    d_land = ndi.distance_transform_edt(~land).astype(np.float32) * dx
    cand = shore_sea & (q >= sc["min_drift_m3yr"]) & (cur < sc["scour_speed_ms"])
    rs, cs = np.nonzero(cand)
    if len(rs) == 0:
        return out, lee, []
    ue, us = de[rs, cs] / q_raw[rs, cs], ds[rs, cs] / q_raw[rs, cs]
    pr = np.clip(np.rint(rs + us * sc["probe_m"] / dx), 0, ny - 1).astype(int)
    pc = np.clip(np.rint(cs + ue * sc["probe_m"] / dx), 0, nx - 1).astype(int)
    ok = ocean[pr, pc] & (d_land[pr, pc] >= sc["away_m"])
    for f in np.linspace(0.25, 1.0, 4):                                  # a shallow shelf ahead
        rr_ = np.clip(np.rint(rs + us * f * sc["shelf_m"] / dx), 0, ny - 1).astype(int)
        cc_ = np.clip(np.rint(cs + ue * f * sc["shelf_m"] / dx), 0, nx - 1).astype(int)
        ok &= (-h[rr_, cc_]) <= sc["max_depth_m"]
    rs, cs = rs[ok], cs[ok]

    def grow(r, c):
        vol = q[r, c] * sc["age_yr"] * sc["trap"]
        ue0, us0 = de[r, c] / q_raw[r, c], ds[r, c] / q_raw[r, c]
        nb = np.radians(W["normal"][r, c])
        ne, nn = np.sin(nb), -np.cos(nb)
        th = np.arctan2(us0, ue0)
        turn = np.sign((np.arctan2(-nn, -ne) - th + np.pi) % (2 * np.pi) - np.pi) or 1.0
        k_curve = np.radians(sc["curve_deg_per_km"]) * dx / 1000.0
        rng = np.random.default_rng(int(hash01(xi[0, c], zi[r, 0], 51) * 1e9))
        wob = ndi.gaussian_filter1d(rng.normal(0, 1, 2000), 30)
        wob /= max(np.abs(wob).max(), 1e-6)
        x, y = float(c), float(r)
        L, used, far = 0.0, 0.0, 0.0
        pts = []
        wm = 0.5 * (sc["width_m"][0] + sc["width_m"][1])
        while L < sc["max_len_m"]:
            i = len(pts)
            th += turn * k_curve + np.radians(sc["wander_deg"]) * 0.05 * wob[min(i, 1999)]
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
                break
            dv = wm * (float(mhws[ir, ic]) + sc["crest_m"][1] + dep) * dx
            if used + dv > vol or (L + dx) * wm / 1e6 > sc["max_area_km2"]:
                break
            used += dv
            pts.append([y, x, th])
            L += dx
        return pts, L, far, turn

    plans = []
    for r, c in zip(rs, cs):
        pts, L, far, turn = grow(int(r), int(c))
        if far >= sc["away_m"] and L >= sc["min_len_m"]:
            plans.append((L * q[r, c] ** 0.25, int(r), int(c), pts, L, turn))
    plans.sort(key=lambda t: -t[0])
    taken, spit_list = [], []
    for score, r, c, pts, L, turn in plans:
        if len(taken) >= sc["max_per_tile"] or any(np.hypot(r - a, c - b) * dx < sc["spacing_m"] for a, b in taken):
            continue
        taken.append((r, c))
        n = len(pts)
        # the tip hooks landward; older recurves are left on the lee side of the outer part (Dungeness, Spurn)
        n_hook = max(3, int(n * sc["recurve_share"]))
        y, x, th0 = pts[-n_hook - 1] if n > n_hook + 1 else pts[0]
        for i in range(max(0, n - n_hook), n):
            t = (i - (n - n_hook) + 1) / n_hook
            thh = th0 + turn * np.radians(sc["recurve_deg"]) * t ** 1.5
            x += np.cos(thh) * 0.8
            y += np.sin(thh) * 0.8
            ir, ic = int(round(y)), int(round(x))
            if not (0 <= ir < ny and 0 <= ic < nx) or d_land[ir, ic] < sc["inlet_m"] * 0.5:
                pts = pts[:i]
                break
            pts[i] = [y, x, thh]
        n = len(pts)
        P = np.array([[p[0], p[1], sc["width_m"][0] + (sc["width_m"][1] - sc["width_m"][0]) * (k / max(n - 1, 1)) ** 1.5]
                      for k, p in enumerate(pts)])
        extra = []
        step = max(3, int(sc["recurve_every_m"] / dx))
        for j in range(int(n * 0.5), max(int(n * 0.5), n - n_hook), step):
            y, x, w = P[j]
            thj = pts[j][2] + turn * np.radians(70)
            nstub = int((0.4 + 0.6 * hash01(xi[0, c] + j, zi[r, 0], 52)) * sc["recurve_len_m"] / dx)
            for k in range(nstub):
                x += np.cos(thj)
                y += np.sin(thj)
                ir, ic = int(round(y)), int(round(x))
                if not (0 <= ir < ny and 0 <= ic < nx) or land[ir, ic]:
                    break
                extra.append([y, x, 0.5 * w * (1 - 0.6 * k / max(nstub, 1))])
        if extra:
            P = np.vstack([P, np.array(extra)])
        crest_m = sc["crest_m"][0] + (sc["crest_m"][1] - sc["crest_m"][0]) * float(expo[r, c])
        pad = int(sc["width_m"][1] / dx) + 12
        r0, r1 = int(max(P[:, 0].min() - pad, 0)), int(min(P[:, 0].max() + pad, ny))
        c0, c1 = int(max(P[:, 1].min() - pad, 0)), int(min(P[:, 1].max() + pad, nx))
        yy, xx = np.mgrid[r0:r1, c0:c1]
        crest = np.full(yy.shape, -1e9, np.float32)
        for (py, px, w) in P:
            dd = np.hypot(yy - py, xx - px) * dx
            top = float(mhws[int(min(max(round(py), 0), ny - 1)), int(min(max(round(px), 0), nx - 1))]) + crest_m
            prof = np.where(dd <= w / 2, top - crest_m * 0.5 * (2 * dd / max(w, 1)) ** 2, top - crest_m * 0.5 - (dd - w / 2) * sc["flank_slope"])
            crest = np.maximum(crest, prof)
        blk = out[r0:r1, c0:c1]
        made = crest > h[r0:r1, c0:c1]
        blk[made] = np.maximum(blk[made], crest[made])
        # the lee: water within lee_m on the landward side of the spit (between it and the shore)
        A = np.array(pts)
        for (py, px, th) in A[:: max(1, int(40 / dx))]:
            nxv, nyv = np.cos(th + turn * np.pi / 2), np.sin(th + turn * np.pi / 2)
            for s_ in np.arange(dx, sc["lee_m"], dx):
                ir, ic = int(round(py + nyv * s_ / dx)), int(round(px + nxv * s_ / dx))
                if not (0 <= ir < ny and 0 <= ic < nx) or land[ir, ic]:
                    break
                lee[max(ir - 2, 0):ir + 3, max(ic - 2, 0):ic + 3] = True
        area = float(((crest > 0) & ~land[r0:r1, c0:c1]).sum() * dx * dx / 1e6)
        spit_list.append(dict(x_km=round((float(xi[0, c]) + 0.5) * dx / 1000, 2), y_km=round((float(zi[r, 0]) + 0.5) * dx / 1000, 2),
                              length_m=round(L), area_km2=round(area, 3), drift_m3yr=round(float(q[r, c])),
                              drift_uncapped_m3yr=round(float(q_raw[r, c]))))
    lee &= ocean & (out <= 0) & (-h <= 4.0)
    log(f"  spits: {len(spit_list)} of {len(plans)} sites")
    return out, lee, spit_list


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
    """The 64 m coast settings with the 8 m pass's own exposure scale and ocean swell (config/coast_fine.yaml
    `exposure`)."""
    import copy
    cfg = copy.deepcopy(cfg)
    cfg["coast"]["exposed_power_kw"] = list(ccfg["exposure"]["power_kw"])
    for k in ("swell_hs_m", "storm_swell_hs_m"):
        if k in ccfg["exposure"]:
            cfg["waves"][k] = dict(ccfg["exposure"][k])
    return cfg


def h64_on(T, L):
    """The whole map's ground on the tile's grid (cubic, smooth)."""
    from sim import tides as TD_
    X, Z = TD_.centres(T["h"].shape, float(T["dx"]), float(T["x0"]), float(T["z0"]))
    fc = (X - float(L["x0"])) / float(L["dx"]) - 0.5
    fr = (Z - float(L["z0"])) / float(L["dx"]) - 0.5
    return ndi.map_coordinates(np.asarray(L["h"], np.float32), [fr, fc], order=3, mode="nearest").astype(np.float32)


def ocean64_on(T, L):
    """The whole map's sea on the tile's grid (nearest 64 m cell)."""
    dx = float(T["dx"])
    ny, nx = T["h"].shape
    c = ((float(T["x0"]) + (np.arange(nx) + 0.5) * dx - float(L["x0"])) // float(L["dx"])).astype(int)
    r = ((float(T["z0"]) + (np.arange(ny) + 0.5) * dx - float(L["z0"])) // float(L["dx"])).astype(int)
    o = np.asarray(L["ocean"], bool)
    return o[np.clip(r, 0, o.shape[0] - 1)][:, np.clip(c, 0, o.shape[1] - 1)]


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
    T["ocean64"] = ocean64_on(T, L)
    T["h64"] = h64_on(T, L)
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
    L = B.get("creek_lines") or []
    T2["coast_creeks"] = (np.concatenate([np.c_[P, np.full(len(P), i, np.float32)] for i, P in enumerate(L)])
                          if L else np.zeros((0, 6), np.float32))           # x, z, half width, depth, level, line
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
