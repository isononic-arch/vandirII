"""Soil and surface: what the ground is made of, how deep it is, and what it is good for (brief step 7).

PROPOSAL, 18 December 2026. Every rule and number lives in config/soil.yaml and waits for Nick's confirmation.

The surface is the result of causes, in the order nature applies them:

1. Rock weathers into soil. Production is fastest on bare rock and falls off as soil thickens (the soil
   production function, Heimsath et al. 1997). It runs faster in warm wet country and on weak rock.
2. Erosion strips soil: faster where the country has more relief, where slopes are steep, and on convex
   ridges. Hollows and slope feet collect what comes down. Where erosion outruns production, rock is bare.
3. Ice scoured soil and weathered rock away from the ground it covered, so in-situ soil there is only as old
   as the time since the ice left. Ice dumped till on gentle low ground, meltwater spread outwash beyond it,
   the sea stood on the ice-pressed lowlands and left marine clay, and wind lifted silt from the outwash and
   laid it down as loess.
4. Water sorts what is loose: river alluvium (gravel, sand or silt by stream power), lake clay, fen peat in
   wet hollows, blanket peat on cool wet gentle ground, salt crust beside lakes in dry country.
5. The coast: beach sand where waves bring sand to gentle low shores, dunes downwind of exposed sand beaches,
   mangrove mud on warm sheltered shores.
6. Volcanoes: young lava is bare for thousands of years (longer in dry country), with ash on the cones.

Each surface material gets a continuous share in every pixel. The materials are stacked like a pile: each one,
from the top down, takes its share of what the ones above it left. So shares always sum to one, and they
change gradually wherever their causes do; they change abruptly only at rock contacts and cliff feet.

Lengths are metres and rates metres per million years, so the same code runs at 64 m, 8 m and 1 m.

Inputs (`build`): a dict of rasters on one grid, as in out/planet/L0_64.npz: h, ocean, units, rain, temp,
runoff, q, plus optional sed, surf, riv_class, lat, land_id, lands, ice_max (0 to 1), vol_age (Myr).
Output keys are listed in OUTPUT_KEYS and in studies/soil/README.md.
"""

from __future__ import annotations

import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parent.parent
CONFIG = ROOT / "config" / "soil.yaml"
PLANET = ROOT / "config" / "planet.yaml"
OUT = ROOT / "out" / "soil"
SECONDS_PER_YEAR = 3.156e7

OUTPUT_KEYS = {
    "shares": "uint8 (n_class, rows, cols): share of each surface material, 0 to 250 (divide by 250)",
    "class_names": "names of the surface materials, in the order of `shares`",
    "dominant": "uint8: index of the largest share (255 on the sea)",
    "soil_m": "float32: soil profile depth averaged over the pixel, m (0 on bare rock)",
    "regolith_m": "float32: all loose and weathered material over hard rock, m",
    "peat_m": "float32: peat depth averaged over the pixel, m",
    "sand": "uint8: sand per cent of the fine earth", "silt": "uint8: silt per cent", "clay": "uint8: clay per cent",
    "stony": "uint8: stones per cent",
    "drainage": "uint8: 0 free-draining to 100 waterlogged",
    "drainage_class": "uint8: 0 excessive, 1 well, 2 moderately well, 3 imperfect, 4 poor, 5 very poor",
    "ph": "float32: pH tendency of the topsoil",
    "fertility": "uint8: 0 to 100",
    "capability": "uint8: index into capability_names",
    "capability_names": "water, arable_prime, arable_good, arable_fair, pasture, rough_grazing, forest_land, wetland, barren",
    "arable": "uint8: continuous arable suitability 0 to 100",
    "outcrop": "uint8: per cent of the pixel where bedrock or lava shows",
    "cliff": "uint8: 0 to 100, a rock wall (hard rock on a slope near its limit, or a cliffed shore)",
    "ice": "uint8: the ice-age cover used, 0 to 100 (estimated unless ice_max was given)",
}


# ---------------------------------------------------------------------------------------------- small tools

def load_config(path: Path = CONFIG) -> dict:
    return yaml.safe_load(Path(path).read_text())


def _ss(x):
    x = np.clip(x, 0.0, 1.0)
    return x * x * (3 - 2 * x)


def up(v, at, over):
    """0 at or below `at`, 1 at `at + over` and above, smooth between."""
    return _ss((np.asarray(v, np.float32) - at) / over).astype(np.float32)


def down(v, at, over):
    """1 at or below `at - over`, 0 at `at` and above, smooth between."""
    return _ss((at - np.asarray(v, np.float32)) / over).astype(np.float32)


def coarsen(a: np.ndarray, f: int, how: str = "mean") -> np.ndarray:
    """Block-reduce by an integer factor (edge blocks padded by repeating the edge)."""
    if f <= 1:
        return a.astype(np.float32)
    r, c = a.shape
    pr, pc = (-r) % f, (-c) % f
    b = np.pad(a, ((0, pr), (0, pc)), mode="edge").reshape((r + pr) // f, f, (c + pc) // f, f)
    return getattr(b, how)(axis=(1, 3)).astype(np.float32)


def refine(b: np.ndarray, f: int, shape) -> np.ndarray:
    """Back from a coarse grid to the fine one, by linear interpolation between block centres."""
    if f <= 1:
        return b[: shape[0], : shape[1]].astype(np.float32)
    rr = (np.arange(shape[0], dtype=np.float32) + 0.5) / f - 0.5
    cc = (np.arange(shape[1], dtype=np.float32) + 0.5) / f - 0.5
    out = np.empty(shape, np.float32)
    for i0 in range(0, shape[0], 512):                                  # in strips, to keep memory flat
        R, C = np.meshgrid(rr[i0:i0 + 512], cc, indexing="ij")
        out[i0:i0 + 512] = ndi.map_coordinates(b, [R, C], order=1, mode="nearest")
    return out


def _factor(dx: float, target_m: float) -> int:
    return max(1, int(round(target_m / dx)))


def _lookup(v, table, worse_above=False):
    """Best capability rank allowed by a value, from a table of [threshold, rank] rows (first row met wins)."""
    out = np.full(np.shape(v), table[-1][1], np.int16)
    done = np.zeros(np.shape(v), bool)
    for thr, rank in table:
        m = ~done & ((v <= thr) if worse_above else (v >= thr))
        out[m] = rank
        done |= m
    return out


# ---------------------------------------------------------------------------------------------- terrain

def wind_vectors(cfg) -> dict:
    """Unit vectors (east, south) the wind blows toward, for the two belts."""
    w = cfg["wind"]
    out = {}
    for k in ("westerly", "trade"):
        b = np.radians(w[f"{k}_from_deg"] + 180.0)
        out[k] = (float(np.sin(b)), float(-np.cos(b)))
    return out


def wind_weights(lat, cfg):
    w = cfg["wind"]
    west = up(lat, w["trade_to_lat"], w["westerly_from_lat"] - w["trade_to_lat"])
    return {"westerly": west, "trade": 1.0 - west}


def _shift_sum(src, vec, dists_m, weights, cell_m, cval):
    """sum_k w_k * src(x - d_k * vec): what arrives at x from upwind."""
    out = np.zeros_like(src)
    for d, wt in zip(dists_m, weights):
        out += wt * ndi.shift(src, (d * vec[1] / cell_m, d * vec[0] / cell_m), order=1, mode="constant", cval=cval)
    return out


def upwind_exposure(ocean, lat, dx, cfg):
    """Share of open sea upwind within about 16 km: 1 on a shore facing the wind across open water."""
    f = _factor(dx, cfg["wind"]["grid_m"])
    oc = coarsen(ocean.astype(np.float32), f)
    latc = coarsen(lat, f)
    cell = dx * f
    dists = [500, 1000, 2000, 4000, 8000, 16000]
    wts = [1.0 / len(dists)] * len(dists)
    ww = wind_weights(latc, cfg)
    ex = np.zeros_like(oc)
    for k, vec in wind_vectors(cfg).items():
        ex += ww[k] * _shift_sum(oc, vec, dists, wts, cell, 1.0)
    return refine(ex, f, ocean.shape)


def downwind_smear(src, lat, dx, cfg, reach_m, grid_m=None):
    """Carry a source field downwind with an exponential fall-off of `reach_m`. A wide full source gives 1."""
    f = _factor(dx, grid_m or cfg["wind"]["grid_m"])
    s = coarsen(src, f)
    latc = coarsen(lat, f)
    cell = dx * f
    step = max(cell, reach_m / 8.0)
    dists = np.arange(0.0, 4 * reach_m + step, step)
    wts = np.exp(-dists / reach_m)
    wts /= wts.sum()
    ww = wind_weights(latc, cfg)
    out = np.zeros_like(s)
    for k, vec in wind_vectors(cfg).items():
        out += ww[k] * _shift_sum(s, vec, dists, wts, cell, 0.0)
    out = ndi.gaussian_filter(out, max(0.5, reach_m / 4.0 / cell))
    return refine(out, f, src.shape)


def terrain(f: dict, cfg: dict) -> dict:
    """Slope, convexity, relief, height above the nearest stream, distances to sea and lakes, slope feet."""
    t = cfg["terrain"]
    h = f["h"].astype(np.float32)
    dx = float(f["dx"])
    ocean = f["ocean"].astype(bool)
    hl = np.where(ocean, np.maximum(h, -5.0), h).astype(np.float32)   # the sea bed is not a hollow in the land
    gy, gx = np.gradient(hl, dx)
    S = np.hypot(gx, gy).astype(np.float32)
    del gx, gy

    conv, n = np.zeros_like(h), 0
    for s in t["curvature_scales_m"]:
        if s < 1.5 * dx:
            continue
        conv -= ndi.gaussian_laplace(hl, s / dx) / (dx * dx) * s     # convexity: + on ridges, - in hollows
        n += 1
    if n == 0:                                                        # a very coarse grid: the plain 3x3 Laplacian
        conv = -ndi.laplace(hl) / (dx * dx) * dx
        n = 1
    conv = np.clip(conv / n, -1.0, 1.0).astype(np.float32)

    fr = _factor(dx, t["relief_radius_m"] / 10.0)
    hc = np.where(ocean, 0.0, h).astype(np.float32)
    big = int(round(2 * t["relief_radius_m"] / (dx * fr))) + 1
    relief = ndi.maximum_filter(coarsen(hc, fr, "max"), big) - ndi.minimum_filter(coarsen(hc, fr, "min"), big)
    relief = refine(relief, fr, h.shape)

    surf = f.get("surf")
    surf = h if surf is None else np.maximum(surf, h)
    lake = (~ocean) & (surf > h + 0.5)
    if f.get("riv_lake") is not None:
        lake |= f["riv_lake"].astype(bool) & ~ocean
    fs = _factor(dx, t["runoff_smooth_m"] / 4.0)
    ro = refine(ndi.gaussian_filter(coarsen(f["runoff"], fs), 4.0), fs, h.shape)
    area = f["q"] / np.maximum(ro, 0.02)                               # catchment area, m2 (flow over the local runoff)
    chan = (~ocean) & (area > t["channel_area_km2"] * 1e6)
    if f.get("riv_class") is not None:
        chan |= f["riv_class"] == 1
    chan |= lake
    dist_ch, ind = ndi.distance_transform_edt(~chan, return_indices=True)
    ref = surf[ind[0], ind[1]]
    hand = np.maximum(h - ref, 0.0).astype(np.float32)
    Qch = (f["q"][ind[0], ind[1]] / SECONDS_PER_YEAR).astype(np.float32)
    Ssm = ndi.gaussian_filter(np.where(chan, S, 0.0), max(0.7, 300 / dx)) / np.maximum(ndi.gaussian_filter(chan.astype(np.float32), max(0.7, 300 / dx)), 1e-3)
    Sch = np.maximum(Ssm[ind[0], ind[1]], 1e-4).astype(np.float32)
    del ind, ref, Ssm

    dsea = (ndi.distance_transform_edt(~ocean) * dx).astype(np.float32)
    if lake.any():
        dl, il = ndi.distance_transform_edt(~lake, return_indices=True)
        dlake = (dl * dx).astype(np.float32)
        lake_rise = (h - surf[il[0], il[1]]).astype(np.float32)
        del il, dl
    else:
        dlake = np.full(h.shape, 1e9, np.float32)
        lake_rise = np.full(h.shape, 1e9, np.float32)

    r = max(1, int(round(t["foot_radius_m"] / dx)))
    Smax = ndi.maximum_filter(S, 2 * r + 1)
    hmax = ndi.maximum_filter(hl, 2 * r + 1)
    foot = up(Smax - S, 0.15, 0.3) * up(hmax - h, 10.0, 30.0) * down(S, 0.35, 0.15)
    return dict(S=S, conv=conv, relief=relief, hand=hand, Qch=Qch, Sch=Sch, dsea=dsea, dlake=dlake,
                lake_rise=lake_rise, lake=lake, foot=foot.astype(np.float32), Smax=Smax, dist_ch=(dist_ch * dx).astype(np.float32))


def estimate_ice(f: dict, cfg: dict) -> np.ndarray:
    """Ice-age cover, 0 to 1, as the lead's estimate: all of North, West north of 46.5 N, East above about 900 m.
    Replaced by `ice_max` once the ice step saves it."""
    e = cfg["ice"]["estimate"]
    h, lat = f["h"], f["lat"]
    names = [str(n) for n in f["lands"]]
    lid = f["land_id"]
    ice = np.zeros(h.shape, np.float32)
    if "north" in names:
        ice[lid == names.index("north")] = 1.0
    if "west" in names:                                                  # the edge wanders by up to half a degree, keyed on world position
        m = lid == names.index("west")
        dx = float(f["dx"])
        xk = (float(f.get("x0", 0)) + (np.nonzero(m)[1] + 0.5) * dx) / 1000.0
        yk = (float(f.get("z0", 0)) + (np.nonzero(m)[0] + 0.5) * dx) / 1000.0
        wob = 0.3 * np.sin(2 * np.pi * xk / 9.0 + 1.3) + 0.15 * np.sin(2 * np.pi * xk / 3.7 + 0.4 + 0.3 * yk) + 0.1 * np.sin(2 * np.pi * yk / 5.3)
        ice[m] = up(lat[m] + wob, e["west_north_of_deg"] - 0.4, 0.8)
    if "east" in names:
        m = lid == names.index("east")
        ice[m] = up(h[m], e["east_above_m"] - 150.0, 300.0)
    return ice


def assign_lands(f: dict) -> np.ndarray:
    """land_id with the few unnamed land cells (255) given to the nearest named land."""
    lid = f["land_id"]
    miss = lid == 255
    if not miss.any():
        return lid
    _, ind = ndi.distance_transform_edt(miss, return_indices=True)
    return lid[ind[0], ind[1]]


# ---------------------------------------------------------------------------------------------- the model

def build(f: dict, cfg: dict | None = None, planet_cfg: dict | None = None, diag: bool = False) -> dict:
    """Run the soil stage on one set of rasters. Returns full-grid rasters (see OUTPUT_KEYS)."""
    cfg = cfg or load_config()
    pc = planet_cfg or yaml.safe_load(PLANET.read_text())
    unit_names = list(pc["rock"]["units"])
    units_cfg = pc["rock"]["units"]
    rk = cfg["rock"]
    rocktab = np.array([rk.get(n, [1.0, 40, 40, 20, 6.5, 0.6, 0.0]) for n in unit_names], np.float32)
    kunit = np.array([units_cfg[n]["k"] for n in unit_names], np.float32)
    scunit = np.array([units_cfg[n]["slope"] for n in unit_names], np.float32)
    dx = float(f["dx"])
    h = f["h"].astype(np.float32)
    ocean = f["ocean"].astype(bool)
    shape = h.shape
    if f.get("lat") is None:
        raise ValueError("lat is needed (wind belts)")
    lat = f["lat"].astype(np.float32)

    T = terrain(f, cfg)
    if f.get("ice_max") is not None:
        ice = np.clip(f["ice_max"].astype(np.float32), 0, 1)
    else:
        ice = estimate_ice(f, cfg)
    expo = upwind_exposure(ocean, lat, dx, cfg)

    work = ~ocean
    idx = np.flatnonzero(work)
    g = lambda a: np.asarray(a).ravel()[idx]
    S, conv, relief, hand, Qch, Sch = g(T["S"]), g(T["conv"]), g(T["relief"]), g(T["hand"]), g(T["Qch"]), g(T["Sch"])
    dsea, dlake, lake_rise, lake, foot, dist_ch = g(T["dsea"]), g(T["dlake"]), g(T["lake_rise"]), g(T["lake"]), g(T["foot"]), g(T["dist_ch"])
    hh, temp, rain, runoff = g(h), g(f["temp"]).astype(np.float32), g(f["rain"]).astype(np.float32), g(f["runoff"]).astype(np.float32)
    u = g(f["units"]).astype(np.intp)
    iv, ex = g(ice), g(expo)
    sed = g(f["sed"]).astype(np.float32) if f.get("sed") is not None else np.zeros_like(hh)
    weath, rsand, rsilt, rclay, rph, rbase, rcarb = (rocktab[u, i] for i in range(7))
    hard = np.clip((1.2 - kunit[u]) / 0.9, 0, 1).astype(np.float32)      # 1 on gneiss, granite, basalt; 0 on shale and clay
    sc_rock = scunit[u]
    vol_age = g(f["vol_age"]) if f.get("vol_age") is not None else np.full_like(hh, np.nan)
    n = idx.size
    del T

    # ---- 1. in-situ soil: production against erosion (Heimsath et al. 1997)
    w = cfg["weathering"]
    e = cfg["erosion"]
    fT = np.exp(w["temp_per_c"] * (temp - 10.0))
    fP = np.clip(np.maximum(rain, 0.01) ** w["rain_exp"], w["rain_floor"], 2.0)
    P0 = w["p0_m_myr"] * weath * fT * fP
    fS = 1.0 / (1.0 - np.minimum(S / e["slope_crit"], 0.95) ** 2)
    ls = e["semiarid_peak"]                                             # wash is fastest in semi-arid country (Langbein and Schumm 1958)
    fLS = 1.0 + ls[2] * np.exp(-(((rain - ls[0]) / ls[1]) ** 2))
    E = (e["base_m_myr"] + e["relief_m_myr"] * (relief / 1000.0) ** e["relief_exp"]) * fS * np.exp(e["convex_gain"] * conv) * fLS
    h0 = w["h0_m"]
    Hss = h0 * np.log(np.maximum(P0 / E, 1.0))
    Hpg = h0 * np.log1p(P0 * w["postglacial_myr"] / h0)
    H = (1 - iv) * Hss + iv * np.minimum(Hss, Hpg)
    H = H + 2.0 * np.clip(-conv / 0.3, 0, 1) * (1 - 0.5 * iv) + 1.5 * foot   # colluvium in hollows and at slope feet
    rs = e["rock_slope"]
    H = np.minimum(H, w["soil_max_m"]) * down(S, rs[1], rs[1] - rs[0])
    sap = w["saprolite_m"] * weath * fT * fP * np.exp(-E / 50.0) * (1 - iv)

    # ---- 2. causes of each deposit, as 0..1 strengths
    c, wa, co, wi, vo, cd, tr = cfg["coast"], cfg["water"], cfg["coast"], cfg["wind"], cfg["volcanic"], cfg["cold"], cfg["tropics"]
    gentle = lambda a, o: down(S, a, o)
    age_ok = np.isfinite(vol_age)
    tau = vo["bare_years"] * 1e-6 * np.maximum(rain, 0.1) ** -1.5
    lava = np.where(age_ok, np.exp(-np.where(age_ok, vol_age, 1e3) / tau), 0.0)
    afull = np.zeros(shape, np.float32)                                 # ash falls round the vent and thins outward: no edge at the volcano's foot
    afull.ravel()[idx] = np.where(age_ok, np.exp(-np.where(age_ok, vol_age, 1e3) / vo["ash_myr"]), 0.0)
    fa = _factor(dx, 256.0)
    afull = refine(ndi.gaussian_filter(coarsen(afull, fa), vo["ash_blur_m"] / (dx * fa)), fa, shape)
    ash = vo["ash_share"] * np.clip(1.4 * g(afull), 0, 1) * gentle(0.6, 0.3)
    del afull
    ash = np.maximum(ash, (u == unit_names.index("ash")) * 0.9 if "ash" in unit_names else 0.0)

    coastal = np.clip((c["beach_width_m"] + dx - dsea) / dx, 0, 1)
    warm = up(temp, co["mangrove"]["temp_c"][0], co["mangrove"]["temp_c"][1])
    mangrove = 0.9 * warm * down(ex, 0.5, 0.3) * down(dsea, co["mangrove"]["reach_m"] + dx, co["mangrove"]["reach_m"]) \
        * down(hh, co["mangrove"]["height_m"], 2.0) * gentle(0.05, 0.04)
    beach_pot = coastal * gentle(0.25, 0.2) * down(hh, c["beach_height_m"], 6.0) * (0.5 + 0.5 * ex) * (1 - 0.5 * hard * up(S, 0.08, 0.1))
    beach = beach_pot * (1 - mangrove)
    dsrc = np.zeros(shape, np.float32)
    dsrc.ravel()[idx] = beach_pot * ex * down(rain, 2.2, 1.4)
    dune = np.clip(1.6 * g(downwind_smear(dsrc, lat, dx, cfg, c["dune_reach_m"], grid_m=min(cfg["wind"]["grid_m"], 128))), 0, 1)
    dune *= down(hh, c["dune_height_m"], 20.0) * gentle(0.25, 0.15) * (1 - coastal)
    del dsrc

    sa = wa["salt"]
    dry = down(rain, sa["rain_m"], 0.15) * down(runoff, sa["runoff_m"], 0.04)
    salt = dry * down(dlake, sa["reach_m"], sa["reach_m"] * 0.7) * down(lake_rise, 5.0, 4.0) * gentle(0.03, 0.025)

    wet_site = down(hand, wa["wet_hand_m"], wa["wet_hand_m"]) * gentle(0.03, 0.025)
    fen_t = 0.6 * wet_site * up(runoff, *wa["fen_runoff_m"]) * down(temp, 22.0, 2.0)
    fen_tr = 0.9 * up(temp, 22.0, 1.0) * up(rain, 1.8, 0.4) * down(hh, 15.0, 10.0) * gentle(0.02, 0.015) * down(hand, 4.0, 3.0)
    fen = np.maximum(fen_t, fen_tr)
    bl = wa["blanket"]
    blanket = bl["share"] * down(temp, *bl["temp_c"]) * up(rain, *bl["rain_m"]) * gentle(*bl["slope"]) * (1 - 0.5 * np.clip(conv / 0.3, 0, 1))

    rv = np.zeros(n, np.float32)
    if f.get("riv_class") is not None:
        rcl = f["riv_class"]
        m = np.isin(rcl, [1, 2, 3, 4, 5, 6, 7, 8]).astype(np.float32)
        rv = g(np.clip(ndi.gaussian_filter(m, max(0.5, 40.0 / dx)) * 2.0, 0, 1))
    ts = wa["sed_trust_slope"]
    sed_t = sed * down(S, ts[0] + ts[1], ts[1])                         # no loose sediment kept on steep ground
    valley = down(hand, *wa["floodplain_hand_m"]) * gentle(*wa["floodplain_slope"]) * up(Qch, 0.02, 0.1)
    alluv = np.maximum.reduce([valley, rv, up(sed_t, 0.5, 2.5) * gentle(0.08, 0.06)])
    width = 7.0 * np.sqrt(np.maximum(Qch, 1e-3))
    omega = 9810.0 * Qch * Sch / width
    logw = np.log10(np.maximum(omega, 1e-3)) - 0.5 * dist_ch / 200.0
    lo, hi = np.log10(wa["stream_power_w_m2"][0]), np.log10(wa["stream_power_w_m2"][1])
    p_grav = up(logw, hi - 0.25, 0.5)
    p_silt = down(logw, lo + 0.25, 0.5)
    p_sand = np.clip(1 - p_grav - p_silt, 0, 1)

    lakeclay = 0.8 * down(dlake, wa["lake_reach_m"], wa["lake_reach_m"]) * down(lake_rise, wa["lake_rise_m"], 6.0) * gentle(0.05, 0.04) * (1 - dry)

    icf = np.zeros(shape, np.float32)
    icf.ravel()[idx] = iv
    fi = _factor(dx, 1000.0)
    lnd = coarsen((~ocean).astype(np.float32), fi)                       # mean ice over the land around: the sea does not thin the ice
    sig = 10000.0 / (dx * fi)
    core = np.clip(2 * refine(ndi.gaussian_filter(coarsen(icf, fi), sig) / np.maximum(ndi.gaussian_filter(lnd, sig), 1e-3), fi, shape) - 1, 0, 1)
    ml = cfg["ice"]["marine_limit_m"] * g(core)
    marine = 0.9 * (ml > 1) * down(hh, ml, 15.0) * gentle(0.05, 0.04) * down(dsea, 15000.0, 10000.0)
    dice = g(ndi.distance_transform_edt(icf < 0.5) * dx) if (icf >= 0.5).any() else np.full(n, 1e9, np.float32)
    # meltwater rivers: outwash lies along streams that carried the melt (a broad belt beside bigger streams), not on every flat
    melt_belt = down(dist_ch, 400.0 + 150.0 * np.sqrt(np.maximum(Qch, 0)), 300.0) * up(Qch, 0.05, 0.3)
    vf_broad = down(hand, 25.0, 12.0) * gentle(0.06, 0.04) * melt_belt  # valley trains and terraces: gravel under today's thin flood silt
    outwash = vf_broad * (0.6 * iv + 0.8 * (1 - iv) * np.exp(-dice / cfg["ice"]["outwash_reach_m"]) * (dice > 0))
    del icf

    lsrc = np.zeros(shape, np.float32)
    lsrc.ravel()[idx] = outwash + 0.3 * alluv * p_silt * down(rain, 0.7, 0.3)
    loess_m = wi["loess_m"] * g(downwind_smear(lsrc, lat, dx, cfg, wi["loess_reach_m"]))
    del lsrc
    loess = up(loess_m, 0.3, 1.0) * gentle(0.15, 0.1) * (1 - valley) * (0.3 + 0.7 * down(rain, 1.5, 0.8))

    till = iv * gentle(0.4, 0.3) * (0.35 + 0.65 * (1 - hard)) * (0.4 + 0.6 * down(hand, 120.0, 100.0))
    till_m = cfg["ice"]["till_m"] * (0.3 + 0.7 * (1 - hard)) * gentle(0.3, 0.25) + 0.5

    wall = up(S, cd["wall_slope"][0], cd["wall_slope"][1]) * (0.4 + 0.6 * hard)
    wfull = np.zeros(shape, np.float32)
    wfull.ravel()[idx] = wall
    r = max(1, int(round(cfg["terrain"]["foot_radius_m"] / dx)))
    wall_up = g(ndi.maximum_filter(wfull, 2 * r + 1))
    del wfull
    frost = down(temp, cd["frost_temp_c"][0], cd["frost_temp_c"][1])
    sl = cd["scree_slope"]
    below = np.clip(wall_up - wall, 0, 1)                                # under a wall, not the wall itself
    scree = np.clip(0.7 * below * (0.35 + 0.65 * frost) * up(S, sl[0] - 0.15, 0.15) * down(S, sl[1], 0.15) + 0.2 * wall, 0, 1)
    bf = cd["blockfield"]
    blockf = 0.9 * down(temp, *bf["temp_c"]) * gentle(*bf["slope"]) * (0.3 + 0.7 * hard)
    scour = cfg["ice"]["scour_bare"] * iv * hard                         # ice-scoured hard rock: knobs and slabs between the hollows (knock and lochan)
    rock = np.maximum.reduce([np.exp(-H / w["bare_scale_m"]), up(S, 0.9, 0.3), scour])
    thin = down(H, 0.45, 0.3)
    redc = up(temp, *tr["red_clay"]["temp_c"]) * up(rain, *tr["red_clay"]["rain_m"]) * (1 - rcarb) * (1 - np.where(age_ok & (vol_age < 0.1), 1.0, 0.0))
    terra = rcarb * up(temp, *tr["terra_rossa_temp_c"])

    # ---- 3. the pile: each material takes its share of what is left
    names = [k["name"] for k in cfg["classes"]]
    strength = dict(young_lava=lava, volcanic_ash=ash, beach_sand=beach, mangrove_mud=mangrove, dune_sand=dune, salt_crust=salt,
                    fen_peat=fen, blanket_peat=blanket, alluvium=alluv, lake_clay=lakeclay, marine_clay=marine, outwash=outwash,
                    loess=loess, glacial_till=till, scree=scree, blockfield=blockf, bare_rock=rock, thin_stony_soil=thin)
    sh = np.zeros((len(names), n), np.float32)
    left = np.ones(n, np.float32)
    for k in ["young_lava", "volcanic_ash", "beach_sand", "mangrove_mud", "dune_sand", "salt_crust", "fen_peat", "blanket_peat",
              "outwash", "alluvium", "lake_clay", "marine_clay", "loess", "glacial_till", "scree", "blockfield", "bare_rock", "thin_stony_soil"]:
        a = np.clip(strength[k], 0, 1) * left
        if k == "alluvium":
            for nm, p in (("alluvial_gravel", p_grav), ("alluvial_sand", p_sand), ("alluvial_silt", p_silt)):
                sh[names.index(nm)] = a * p
        else:
            sh[names.index(k)] = a
        left -= a
    rc = np.clip(redc, 0, 1) * left
    tr_ = np.clip(terra, 0, 1) * (left - rc)
    sh[names.index("red_clay")] = rc
    sh[names.index("terra_rossa")] = tr_
    sh[names.index("residual_soil")] = np.maximum(left - rc - tr_, 0)
    lk = lake.astype(bool)                                              # lake floors: lake clay, or salt where the lake dries
    sh[:, lk] = 0
    sh[names.index("salt_crust"), lk] = dry[lk]
    sh[names.index("lake_clay"), lk] = 1 - dry[lk]
    sh /= np.maximum(sh.sum(0), 1e-6)

    # ---- 4. depths
    C = {k["name"]: k for k in cfg["classes"]}
    soil = np.zeros(n, np.float32)
    rego = np.zeros(n, np.float32)
    for i, nm in enumerate(names):
        k = C[nm]
        if k["depth"] is None:
            d = H + (sap if nm in ("residual_soil", "red_clay", "terra_rossa") else 0.0)
            s_ = H * (1.2 if nm == "red_clay" else 1.0) if nm != "thin_stony_soil" else np.minimum(H, 0.4)
        else:
            d = np.full(n, k["depth"], np.float32)
            if nm.startswith("alluvial"):
                d = np.maximum(d, np.minimum(sed_t, 60.0))
            elif nm == "glacial_till":
                d = till_m
            elif nm == "loess":
                d = np.maximum(loess_m, 0.5)
            elif nm == "fen_peat":
                d = np.where(fen_tr > fen_t, wa["peat_m"]["tropical"], wa["peat_m"]["fen"]) + 1.0
            s_ = np.minimum(k["soil"], d) if k["soil"] else np.zeros(n, np.float32)
        soil += sh[i] * np.minimum(s_, w["soil_max_m"])
        rego += sh[i] * d
    peat_m = sh[names.index("blanket_peat")] * wa["peat_m"]["blanket"] + sh[names.index("fen_peat")] * np.where(fen_tr > fen_t, wa["peat_m"]["tropical"], wa["peat_m"]["fen"])
    soil[lk] = 0
    rego[lk] = np.maximum(rego[lk], 2.0)

    # ---- 5. texture, stones, drainage, pH, fertility
    fine = np.ones(len(names), np.float32)
    for nm in ("bare_rock", "young_lava"):
        fine[names.index(nm)] = 0.02
    tex = np.zeros((3, n), np.float32)
    stony = np.zeros(n, np.float32)
    for i, nm in enumerate(names):
        k = C[nm]
        if k["tex"] == "rock":
            t3 = np.stack([rsand, rsilt, rclay])
            if nm == "thin_stony_soil":
                t3 = 0.7 * t3 + 0.3 * np.array([[70], [20], [10]], np.float32)
        elif nm == "glacial_till":
            t3 = 0.5 * np.stack([rsand, rsilt, rclay]) + 0.5 * np.array(k["tex"], np.float32)[:, None]
        else:
            t3 = np.broadcast_to(np.array(k["tex"], np.float32)[:, None], (3, n))
        wgt = sh[i] * fine[i]
        tex += wgt * t3
        stony += sh[i] * k["stony"]
    tex /= np.maximum(tex.sum(0), 1e-6) / 100.0
    sand, silt, clay = tex

    site_wet = wet_site
    base = 0.25 + 0.45 * site_wet + 0.3 * up(clay, 25, 25) - 0.25 * up(sand, 60, 30) + 0.15 * up(runoff, 0.8, 1.5) - 0.2 * up(S, 0.1, 0.3)
    bias = dict(fen_peat=0.95, blanket_peat=0.85, mangrove_mud=1.0, salt_crust=0.6, dune_sand=0.05, beach_sand=0.1, outwash=0.08,
                scree=0.03, blockfield=0.1, bare_rock=0.05, young_lava=0.03, alluvial_gravel=0.15)
    drain = np.zeros(n, np.float32)
    for i, nm in enumerate(names):
        v = bias.get(nm)
        if v is None:
            v = base + (0.15 if nm in ("marine_clay", "lake_clay") else 0.0)
        drain += sh[i] * v
    drain = np.clip(drain, 0, 1)
    dclass = np.digitize(drain, [0.15, 0.3, 0.45, 0.6, 0.8]).astype(np.uint8)

    phc = dict(blanket_peat=4.0, fen_peat=5.5, salt_crust=9.0, marine_clay=7.2, loess=7.6, beach_sand=7.8, dune_sand=7.0, mangrove_mud=6.5,
               red_clay=5.0, terra_rossa=7.2, outwash=6.2, alluvial_gravel=6.6, alluvial_sand=6.6, alluvial_silt=6.8, lake_clay=6.8, volcanic_ash=6.2)
    carb = dict(loess=0.5, beach_sand=0.8, marine_clay=0.3, salt_crust=1.0, terra_rossa=0.7)
    ph = np.zeros(n, np.float32)
    cb = np.zeros(n, np.float32)
    for i, nm in enumerate(names):
        ph += sh[i] * phc.get(nm, rph)
        cb += sh[i] * carb.get(nm, rcarb)
    ph = np.clip(ph - 0.7 * np.clip(runoff, 0, 2.5) * (1 - 0.7 * cb) + 0.4 * down(runoff, 0.1, 0.1) * cb, 3.5, 9.5)

    bonus = dict(alluvial_silt=1.15, loess=1.15, volcanic_ash=1.15, red_clay=0.6, fen_peat=0.4, blanket_peat=0.3, salt_crust=0.1,
                 dune_sand=0.3, beach_sand=0.2, young_lava=0.05, bare_rock=0.0, scree=0.1, blockfield=0.1, outwash=0.7)
    cls_f = np.zeros(n, np.float32)
    for i, nm in enumerate(names):
        cls_f += sh[i] * bonus.get(nm, 1.0)
    parts = [(up(soil, 0.05, 0.8), 1.0),                                # depth
             (1 - np.clip(np.abs(clay - 22) / 70 + np.abs(sand - 40) / 120, 0, 0.7), 1.0),   # loam is best
             (1 - np.clip((5.8 - ph) / 2.0, 0, 0.7) - np.clip((ph - 8.0) / 1.5, 0, 0.8), 1.0),
             (0.5 + 0.5 * rbase, 0.7),                                    # how rich the parent rock is
             (1 - 0.8 * up(drain, 0.55, 0.35) - 0.4 * down(drain, 0.15, 0.1), 1.0),
             (1 - 0.6 * stony, 0.7)]
    lg = sum(wt * np.log(np.maximum(v, 1e-4)) for v, wt in parts) / sum(wt for _, wt in parts)
    fert = np.clip(np.exp(lg) * cls_f, 0, 1)                            # a weighted geometric mean: one bad factor pulls it down, not to nothing

    # ---- 6. land capability (worst limitation wins)
    cap_cfg = cfg["capability"]
    sdeg = np.degrees(np.arctan(S))
    rank = np.ones(n, np.int16)
    rank = np.maximum(rank, _lookup(temp, cap_cfg["temp_c"]))
    rank = np.maximum(rank, _lookup(rain, cap_cfg["dry_rain_m"]))
    rank = np.maximum(rank, np.where(temp < 12.0, _lookup(rain, cap_cfg["wet_rain_m"], worse_above=True), 1))
    rank = np.maximum(rank, _lookup(sdeg, cap_cfg["slope_deg"], worse_above=True))
    rank = np.maximum(rank, _lookup(soil, cap_cfg["soil_m"]))
    rank = np.maximum(rank, _lookup(stony, cap_cfg["stony"], worse_above=True))
    rank = np.maximum(rank, np.where(ph < 4.5, 4, np.where(ph < 5.0, 3, 1)))
    rank = np.maximum(rank, np.where(fert < 0.2, 4, np.where(fert < 0.33, 3, 1)))
    rank = np.maximum(rank, np.where(drain > 0.7, 4, np.where(drain > 0.55, 2, 1)))
    rank = np.where(rank == 6, 5, rank)                                 # "too steep for grazing" is settled below with the trees
    tc = cap_cfg["tree_climate"]
    trees = (temp >= tc["temp_c"]) & (rain >= tc["rain_m"]) & (soil >= 0.25) & (drain < 0.8)
    rank = np.where((rank >= 5) & trees & ((sdeg >= 18) | (stony > 0.45) | (temp >= 5.0)), 6, rank)
    barren = sum(sh[names.index(k)] for k in ("bare_rock", "scree", "blockfield", "young_lava", "salt_crust", "beach_sand"))
    peatb, wetl = sh[names.index("blanket_peat")], sh[names.index("fen_peat")] + sh[names.index("mangrove_mud")]
    rank = np.where(peatb > 0.5, np.maximum(rank, 5), rank)
    rank = np.where((wetl > 0.5) | (drain > 0.85), 7, rank)
    rank = np.where(barren > 0.6, 8, rank)
    rank = np.where((soil < 0.15) & (rank < 8) & (rank != 7), np.where(trees | (temp > 3), 5, 8), rank)
    rank = np.where(lk, 0, rank)
    if f.get("riv_class") is not None:
        rank = np.where(g(f["riv_class"]) == 1, 0, rank)
    arable = np.clip(fert * down(sdeg, 11, 8) * up(temp, 5.0, 3.0) * up(rain, 0.28, 0.2) * (1 - 0.6 * up(drain, 0.55, 0.3)) * (1 - barren), 0, 1)

    # ---- 7. rock showing, cliffs
    bare_i = names.index("bare_rock")
    outcrop = np.clip(sh[bare_i] + sh[names.index("young_lava")] + 0.3 * sh[names.index("scree")] + 0.3 * sh[names.index("blockfield")]
                      + 0.25 * sh[names.index("thin_stony_soil")], 0, 1)
    cliff = np.maximum(up(S, 0.75 * sc_rock, 0.25 * sc_rock) * (0.3 + 0.7 * hard),
                       (dsea <= 1.5 * dx) * up(S, 0.3, 0.3) * (0.5 + 0.5 * hard))

    # ---- back to full rasters
    def full(v, dtype=np.float32, fill=0):
        a = np.full(shape, fill, dtype)
        a.ravel()[idx] = v
        return a

    q8 = lambda v: np.clip(np.rint(v), 0, 255).astype(np.uint8)
    shares = np.zeros((len(names),) + shape, np.uint8)
    for i in range(len(names)):
        shares[i].ravel()[idx] = q8(sh[i] * 250)
    out = dict(
        shares=shares, class_names=np.array(names), dominant=full(np.argmax(sh, 0).astype(np.uint8), np.uint8, 255),
        soil_m=full(soil), regolith_m=full(rego), peat_m=full(peat_m),
        sand=full(q8(sand), np.uint8), silt=full(q8(silt), np.uint8), clay=full(q8(clay), np.uint8), stony=full(q8(stony * 100), np.uint8),
        drainage=full(q8(drain * 100), np.uint8), drainage_class=full(dclass, np.uint8, 255), ph=full(ph, np.float32, np.nan),
        fertility=full(q8(fert * 100), np.uint8), capability=full(rank.astype(np.uint8), np.uint8, 0),
        capability_names=np.array(cap_cfg["names"]), arable=full(q8(arable * 100), np.uint8),
        outcrop=full(q8(outcrop * 100), np.uint8), cliff=full(q8(cliff * 100), np.uint8), ice=q8(ice * 100),
        dx=int(dx), x0=int(f.get("x0", 0)), z0=int(f.get("z0", 0)),
    )
    out["insitu_m"] = full(H)                                            # the weathering model's own soil, before deposits (diagnostic)
    if diag:                                                             # internals, for checking the rules
        lim = dict(temp=_lookup(temp, cap_cfg["temp_c"]), dry=_lookup(rain, cap_cfg["dry_rain_m"]),
                   wet=np.where(temp < 12.0, _lookup(rain, cap_cfg["wet_rain_m"], worse_above=True), 1),
                   slope=_lookup(sdeg, cap_cfg["slope_deg"], worse_above=True), soil=_lookup(soil, cap_cfg["soil_m"]),
                   stony=_lookup(stony, cap_cfg["stony"], worse_above=True), ph=np.where(ph < 4.5, 4, np.where(ph < 5.0, 3, 1)),
                   fert=np.where(fert < 0.2, 4, np.where(fert < 0.33, 3, 1)), drain=np.where(drain > 0.7, 4, np.where(drain > 0.55, 2, 1)))
        out["diag"] = dict(P0=P0, E=E, conv=conv, relief=relief, S=S, Hss=Hss, fert=fert, drain=drain, idx=idx, **{"lim_" + k: v for k, v in lim.items()})
    return out


# ---------------------------------------------------------------------------------------------- runs and queries

def load_inputs(path: Path, vol_age_path: Path | None = None) -> dict:
    d = np.load(path)
    keys = ["h", "ocean", "units", "rain", "temp", "runoff", "q", "sed", "surf", "riv_class", "riv_lake", "lat", "land_id", "lands",
            "dx", "x0", "z0", "ice_max"]
    f = {k: d[k] for k in keys if k in d.files}
    f["dx"] = int(f["dx"])
    if "land_id" in f:
        f["land_id"] = assign_lands(f)
    if vol_age_path is not None and Path(vol_age_path).exists():
        va = np.load(vol_age_path)
        if va["vol_age"].shape == f["h"].shape:
            f["vol_age"] = va["vol_age"]
    return f


def area_tables(out: dict, f: dict) -> tuple[list[str], list[str]]:
    """Rows of km2 per land for the surface classes and the capability classes."""
    dx = out["dx"]
    km2 = dx * dx / 1e6
    names = [str(s) for s in out["class_names"]]
    lands = [str(s) for s in f["lands"]]
    land = ~f["ocean"]
    lid = f["land_id"]
    rows_s = ["land, km2, " + ", ".join(names)]
    rows_c = ["land, km2, " + ", ".join(str(s) for s in out["capability_names"])]
    for i, ln in enumerate(lands + ["all"]):
        m = land & ((lid == i) if ln != "all" else True)
        a = m.sum() * km2
        sh = [(out["shares"][k][m].astype(np.float64).sum() / 250 * km2) for k in range(len(names))]
        rows_s.append(f"{ln}, {a:.0f}, " + ", ".join(f"{v:.1f}" for v in sh))
        cp = np.bincount(out["capability"][m], minlength=len(out["capability_names"])) * km2
        rows_c.append(f"{ln}, {a:.0f}, " + ", ".join(f"{v:.1f}" for v in cp))
    return rows_s, rows_c


def main():
    import time
    src = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("/home/user/vandirII/out/planet/L0_64.npz")
    t0 = time.time()
    f = load_inputs(src, OUT / "vol_age_64.npz")
    out = build(f)
    OUT.mkdir(parents=True, exist_ok=True)
    dst = OUT / f"soil_{out['dx']}.npz"
    np.savez_compressed(dst, **out, land_id=f["land_id"], lands=f["lands"], source=str(src))
    rs, rc = area_tables(out, f)
    (OUT / f"surface_km2_{out['dx']}.csv").write_text("\n".join(rs) + "\n")
    (OUT / f"capability_km2_{out['dx']}.csv").write_text("\n".join(rc) + "\n")
    print("\n".join(rc))
    print(f"wrote {dst} in {time.time() - t0:.0f} s")


@lru_cache(maxsize=2)
def _open(path: str):
    d = np.load(path)
    return {k: d[k] for k in d.files}


def point(x_km: float, y_km: float, path: str | Path | None = None) -> dict:
    """The soil report for one world position (x east, y south, in km): what a drop report prints.

    Reads the saved soil rasters (default out/soil/soil_64.npz, or an 8 m tile file)."""
    p = str(path or OUT / "soil_64.npz")
    d = _open(p)
    dx = int(d["dx"])
    r = int((y_km * 1000 - int(d["z0"])) // dx)
    c = int((x_km * 1000 - int(d["x0"])) // dx)
    if not (0 <= r < d["soil_m"].shape[0] and 0 <= c < d["soil_m"].shape[1]):
        raise ValueError("outside the soil raster")
    if d["dominant"][r, c] == 255:
        return {"x_km": x_km, "y_km": y_km, "sea": True}
    names = [str(s) for s in d["class_names"]]
    shares = d["shares"][:, r, c] / 250.0
    order = np.argsort(-shares)
    mix = {names[i]: round(float(shares[i]), 2) for i in order if shares[i] >= 0.02}
    dn = ["excessive", "well", "moderately well", "imperfect", "poor", "very poor"]
    return {
        "x_km": x_km, "y_km": y_km, "surface_mix": mix,
        "soil_depth_m": round(float(d["soil_m"][r, c]), 2), "regolith_m": round(float(d["regolith_m"][r, c]), 1),
        "peat_m": round(float(d["peat_m"][r, c]), 2),
        "texture_pct": {"sand": int(d["sand"][r, c]), "silt": int(d["silt"][r, c]), "clay": int(d["clay"][r, c])},
        "stones_pct": int(d["stony"][r, c]), "drainage": dn[int(d["drainage_class"][r, c])],
        "ph": round(float(d["ph"][r, c]), 1), "fertility": int(d["fertility"][r, c]),
        "capability": str(d["capability_names"][d["capability"][r, c]]), "rock_showing_pct": int(d["outcrop"][r, c]),
    }


if __name__ == "__main__":
    main()
