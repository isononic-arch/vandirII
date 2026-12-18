"""Coasts: wave exposure, longshore drift and the coast recipe for every shore cell (PROPOSAL, 18 December 2026).

Brief step 9 (and the coast half of step 7). Background maps: nothing here changes the terrain. The 8 m coast pass
builds the landforms; the vegetation and soil stages read the shares (keys in studies/coast/README.md, "Hooks").

1. Waves. Wind from the belts of the brief (NW westerlies north of 37 N, ENE trades south of 29 N, calmer between),
   spread round its prevailing direction, grows a sea over the fetch to the first land (CERC fetch-limited growth,
   the same rays and formulas as studies/planet/harbours.py). Ocean swell reaches only shores open to the ocean.
   Out: mean and storm wave height, mean direction, wave power, and the longshore drift of sand (the CERC formula with
   Snell refraction to the breaker line) as a signed along-shore rate and a vector.
2. The recipe. Every cell within `coast.shore_band_m` of the waterline gets blended shares of 13 coast types from
   tide range, wave power, rock hardness, the slope behind and in front of the shore, sand and gravel supply, climate
   and ice history; and the sizes that go with them (beach and flat widths, cliff height, platform width, dune belt).
3. River mouths: each mouth is placed in Galloway's triangle by river, wave and tide strength, and named.
4. Features: spits, tombolos, tidal islands, barriers, tidal races, funnel estuaries, flats, dune fields and surf
   coasts, with world-km positions (studies/coast/features.py writes the list).

`run(fields, dx, x0, z0, large=None)` works at any cell size: lengths are metres and noise is fixed to world
position. On an 8 m tile, pass `large` (the whole-map result, or its path) for the wide-view fields: the tide and the
offshore waves. `point(x_km, y_km)` gives the drop report's coast part.

    python3 -m sim.coast                 # whole map: out/planet/L0_64.npz + out/coast/tides_64.npz -> out/coast/coast_64.npz
    python3 -m sim.coast point X Y
"""
from __future__ import annotations

import os
import sys
import time
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

from studies.planet import harbours as HB
from sim import tides as TD

ROOT = Path(__file__).resolve().parent.parent
CONFIG = ROOT / "config" / "coast.yaml"
PLANET = ROOT / "config" / "planet.yaml"
L0 = ROOT / "out" / "planet" / "L0_64.npz"
OUT = Path(os.environ.get("VANDIR_OUT") or ROOT / "out") / "coast"   # VANDIR_OUT: write (and read the chain's files) elsewhere
G = 9.81
YEAR = 3.156e7

CLASSES = ["cliff_hard", "platform", "cliff_soft", "boulder", "rock_shore", "shingle", "sand_beach",
           "tidal_flat", "salt_marsh", "mangrove", "skerry", "fjord", "reef"]
LABELS = {
    "cliff_hard": "Hard-rock cliff (stacks and arches where jointed)", "platform": "Shore platform under a cliff",
    "cliff_soft": "Soft retreating cliff", "boulder": "Boulder shore", "rock_shore": "Low rocky shore",
    "shingle": "Shingle beach", "sand_beach": "Sand beach", "tidal_flat": "Tidal mud and sand flat",
    "salt_marsh": "Salt marsh", "mangrove": "Mangrove", "skerry": "Skerry coast", "fjord": "Fjord shore",
    "reef": "Reef coast (from the reef step)"}
COLOURS = {
    "cliff_hard": "#5b4a63", "platform": "#9b8da0", "cliff_soft": "#b3774f", "boulder": "#7d7d7d", "rock_shore": "#a39f94",
    "shingle": "#c6c2b4", "sand_beach": "#f1dc8f", "tidal_flat": "#8f7a5a", "salt_marsh": "#7fa06a", "mangrove": "#2f5f35",
    "skerry": "#c9a3b9", "fjord": "#3f5f8f", "reef": "#3fd0c0"}
MOUTH_TYPES = ["funnel estuary", "bar-built estuary", "ria", "wave-shaped delta", "river-shaped delta",
               "tide-shaped delta", "fjord-head delta"]


def load_cfg(path: Path = CONFIG) -> dict:
    with open(path) as f:
        return yaml.safe_load(f)


def up(v, at, over):
    """Smooth step from 0 (at `at`) to 1 (at `at + over`)."""
    t = np.clip((np.asarray(v, np.float32) - at) / over, 0, 1)
    return t * t * (3 - 2 * t)


def down(v, at, over):
    return 1 - up(v, at, over)


def ramp(v, lo, hi):
    return up(v, lo, hi - lo)


def unit_table():
    pc = yaml.safe_load(open(PLANET))
    names = list(pc["rock"]["units"])
    k = np.array([pc["rock"]["units"][n]["k"] for n in names], np.float32)
    joint = np.array([bool(pc["rock"]["units"][n].get("jointed")) or n in ("basalt", "limestone", "chalk", "sandstone") for n in names])
    return names, k, joint


def world_noise(xs, zs, scale_m, seed):
    from sim.veg import world_noise as wn
    return wn(xs, zs, scale_m, seed, 3)


# ---------------------------------------------------------------------------------------------------- waves
def belt_value(lat, d):
    """Blend a per-belt value by latitude: trade at or below 29 N, calm at 33 N, westerly at or above 37 N."""
    return np.interp(lat, [29.0, 33.0, 37.0], [d["trade"], d["calm"], d["westerly"]]).astype(np.float32)


def swell_from(lat):
    """Bearing the ocean swell comes from: west-north-west in the westerlies (the storms' track), east-north-east in the
    trades."""
    t = np.clip((np.asarray(lat, float) - 29.0) / 8.0, 0, 1)
    e = (1 - t) * np.sin(np.radians(70.0)) + t * np.sin(np.radians(290.0))
    n = (1 - t) * np.cos(np.radians(70.0)) + t * np.cos(np.radians(290.0))
    return np.degrees(np.arctan2(e, n)) % 360.0


def vonmises(delta_deg, kappa):
    return np.exp(kappa * (np.cos(np.radians(delta_deg)) - 1.0))


def shore_normal(land_frac, dx, smooth_m):
    """Bearing (deg, 0 north, 90 east) of the seaward normal, from the gradient of the smoothed land share."""
    s = ndi.gaussian_filter(land_frac.astype(np.float32), max(0.7, smooth_m / dx / 2.0))
    gs, ge = np.gradient(s)            # d/drow (south), d/dcol (east)
    east, north = -ge, gs              # seaward = down the land share: -grad; north = -south
    mag = np.hypot(east, north)
    return (np.degrees(np.arctan2(east, north)) % 360.0).astype(np.float32), mag


def waves(ocean, h, lat, dx, x0, z0, cfg, log=print):
    """Wave climate at every sea cell beside land, on a grid of `waves.coarse_m` (or dx if coarser), extended to every
    cell by the nearest such sea cell. Returns full-size float32 grids on the input grid."""
    wc = cfg["waves"]
    f = max(1, int(round(wc["coarse_m"] / dx)))
    cw = dx * f
    water = TD.block(ocean.astype(np.float64), f) >= 0.5
    dep = np.nan_to_num(TD.block(np.where(ocean, np.maximum(-h, 0), np.nan), f), nan=0.0)
    latc = TD.block(lat, f)
    land = ~water
    st4 = ndi.generate_binary_structure(2, 1)
    shore = water & ndi.binary_dilation(land, structure=st4)
    rs, cs = np.nonzero(shore)
    n = len(rs)
    log(f"  waves: {n} shore sea cells at {cw:.0f} m")
    if n == 0:
        z = np.zeros(ocean.shape, np.float32)
        return dict(hs_mean=z, hs_storm=z.copy(), wave_from=z.copy(), power_kw=z.copy(), drift_m3yr=z.copy(),
                    drift_e=z.copy(), drift_s=z.copy(), drift_gross=z.copy(), normal=z.copy())
    raw = HB.ray_fetch(water, rs, cs, cw)
    opn = raw >= HB.OPEN_FETCH - 1
    eff = HB.effective_fetch(raw, opn).astype(np.float32)                 # (n, NH) m
    del raw
    la = latc[rs, cs]
    U = belt_value(la, wc["mean_wind_ms"])
    Us = belt_value(la, wc["storm_wind_ms"])
    hsw0 = belt_value(la, wc["swell_hs_m"])
    hss0 = belt_value(la, wc["storm_swell_hs_m"])
    Tsw = np.interp(la, [29.0, 37.0], [8.0, 11.0]).astype(np.float32)
    wd = HB.wind_from(la)
    sd = swell_from(la)
    head = HB.HEAD[None, :]
    rose = vonmises(head - wd[:, None], wc["rose_kappa"])
    rose = wc["rose_floor"] / HB.NH + (1 - wc["rose_floor"]) * rose / rose.sum(1, keepdims=True)
    srose = vonmises(head - sd[:, None], 3.0)
    srose = srose / srose.sum(1, keepdims=True)
    openness = np.clip(eff / HB.OPEN_FETCH_USED, 0, 1) ** 1.5             # swell needs open ocean along the ray and its neighbours
    hs_w = HB.hs_fetch(eff, U[:, None]).astype(np.float32)               # wind sea by heading, mean wind
    Tw = np.maximum(4.5 * np.sqrt(np.maximum(hs_w, 0.02)), 1.0)
    E_w = rose * hs_w ** 2
    E_s = srose * openness * hsw0[:, None] ** 2
    # depth-limited: waves at the shore cell cannot exceed breaker_ratio x the water there
    # waves are reported just outside the surf zone, at `inshore_depth_m`, unless the sea floor stays shallower than
    # that for a km out (flats and banks, where the waves break and fade far from the shore)
    k1 = max(1, int(round(1000.0 / cw)))
    mdep = ndi.uniform_filter(dep, 2 * k1 + 1) / np.maximum(ndi.uniform_filter(water.astype(float), 2 * k1 + 1), 1e-3)
    dlim = wc["breaker_ratio"] * np.maximum(np.minimum(mdep[rs, cs], wc["inshore_depth_m"]), np.maximum(dep[rs, cs], 0.5))
    hs_tot = np.sqrt((E_w + E_s).sum(1))
    cap = np.minimum(1.0, dlim / np.maximum(hs_tot, 1e-6)) ** 2
    E_w *= cap[:, None]
    E_s *= cap[:, None]
    hs_mean = np.sqrt((E_w + E_s).sum(1))
    E = E_w + E_s
    ang = np.radians(HB.HEAD)
    ve, vn = (E * np.sin(ang)).sum(1), (E * np.cos(ang)).sum(1)
    wfrom = np.degrees(np.arctan2(ve, vn)) % 360.0
    power = 0.49 * (E_w * Tw + E_s * Tsw[:, None]).sum(1)                # kW per metre of crest (deep-water formula)
    # storm: the worst heading of the storm wind, weighted towards the prevailing quarter, plus storm swell
    wt = np.sqrt(0.35 + 0.65 * rose / rose.max(1, keepdims=True))
    hs_st_w = (HB.hs_fetch(eff, Us[:, None]) * wt).max(1)
    sw_open = np.sqrt((srose * openness).sum(1))
    hs_storm = np.minimum(np.sqrt(hs_st_w ** 2 + (hss0 * sw_open) ** 2), np.maximum(dlim, 0.3) * 1.3)
    # longshore drift: CERC, waves refracted to the breaker line by Snell's law
    nb, mag = shore_normal(land, cw, wc["shore_smooth_m"])
    nb_p = nb[rs, cs]
    alpha = (head - nb_p[:, None] + 180.0) % 360.0 - 180.0               # angle of the wave's source from the seaward normal
    ok = np.abs(alpha) < 90.0
    H_comp = [(np.sqrt(E_w / np.maximum(rose, 1e-9)), rose, Tw), (np.sqrt(E_s / np.maximum(srose * openness, 1e-9)) * (srose * openness > 1e-6), srose * openness, Tsw[:, None] + 0 * eff)]
    q_t = np.zeros(n, np.float64)
    gross = np.zeros(n, np.float64)
    for Hc, fr, T in H_comp:
        Hb = np.minimum(Hc, dlim[:, None])
        c0 = G * T / (2 * np.pi)
        cb = np.sqrt(G * np.maximum(Hb, 0.05) / wc["breaker_ratio"])
        sab = np.clip(np.sin(np.radians(alpha)) * cb / c0, -1, 1)
        ab = np.arcsin(sab)
        q = wc["cerc_k"] / 0.39 * 0.0909 * Hb ** 2.5 * np.sin(2 * ab) * fr * ok * YEAR * wc["storm_factor"]
        q_t -= q.sum(1)                          # waves from +alpha drive sand towards -t
        gross += np.abs(q).sum(1)
    tb = np.radians(nb_p + 90.0)
    de, ds = q_t * np.sin(tb), -q_t * np.cos(tb)
    vals = dict(hs_mean=hs_mean, hs_storm=hs_storm, power_kw=power, drift_m3yr=q_t, drift_e=de, drift_s=ds,
                drift_gross=gross, wave_from_e=np.sin(np.radians(wfrom)), wave_from_n=np.cos(np.radians(wfrom)),
                normal_e=np.sin(np.radians(nb_p)), normal_n=np.cos(np.radians(nb_p)))
    has = np.zeros(water.shape, bool)
    has[rs, cs] = True
    _, (ri, ci) = ndi.distance_transform_edt(~has, return_indices=True)
    out = {}
    rr = np.minimum(np.arange(ocean.shape[0]) // f, water.shape[0] - 1)
    cc = np.minimum(np.arange(ocean.shape[1]) // f, water.shape[1] - 1)
    for k, v in vals.items():
        gfull = np.zeros(water.shape, np.float32)
        gfull[rs, cs] = v
        gfull = gfull[ri, ci]
        if k.startswith(("drift", "wave_from", "normal")):
            gfull = ndi.gaussian_filter(gfull, 1.0)                       # drift and directions vary smoothly along a shore
        out[k] = gfull[rr][:, cc]
    out["wave_from"] = (np.degrees(np.arctan2(out.pop("wave_from_e"), out.pop("wave_from_n"))) % 360.0).astype(np.float32)
    out["normal"] = (np.degrees(np.arctan2(out.pop("normal_e"), out.pop("normal_n"))) % 360.0).astype(np.float32)
    return out


# ---------------------------------------------------------------------------------------------------- the recipe
def islet_share(ocean, dx):
    """Share of the ground within 3 km that is islands under 1 km2."""
    land = ~ocean.astype(bool)
    lab, nl = ndi.label(land)
    area = np.bincount(lab.ravel(), minlength=nl + 1) * dx * dx / 1e6
    small = (area < 1.0) & (np.arange(nl + 1) > 0)
    return _disc_mean(small[lab] & land, 3000.0 / dx)


def _disc_mean(a, r_cells):
    if r_cells < 1:
        return a.astype(np.float32)
    return ndi.uniform_filter(a.astype(np.float32), size=2 * int(r_cells) + 1, mode="nearest")


def recipe(F: dict, W: dict, T: dict, dx: float, x0: float, z0: float, cfg: dict, log=print) -> dict:
    """Shares of the coast types and their sizes on every shore cell. F: terrain and climate fields; W: waves;
    T: tides (range_spring, current_spring). All on one grid."""
    c = cfg["coast"]
    h, ocean = F["h"], F["ocean"].astype(bool)
    ny, nx = h.shape
    land = ~ocean
    names, kunit, joint = unit_table()
    # distances to the waterline
    dl, (lri, lci) = ndi.distance_transform_edt(ocean, return_indices=True)      # for sea cells: to the nearest land cell
    dl = dl.astype(np.float32) * dx
    ds = ndi.distance_transform_edt(land).astype(np.float32) * dx               # for land cells: to the nearest sea cell
    band = c["shore_band_m"] + 0.5 * dx
    shore = np.where(ocean, dl <= band, ds <= band)
    # rock at the shore: sea cells read the nearest land's rock
    units = F.get("units")
    if units is None:
        units = np.full(h.shape, names.index("sandstone"), np.uint8)
    u_sh = np.where(ocean, units[lri, lci], units).astype(np.intp)
    del lri, lci
    k = kunit[u_sh]
    hard = down(k, c["hard_k"][0], c["hard_k"][1] - c["hard_k"][0])
    hard = _disc_mean(hard, 120.0 / dx)
    jointed = _disc_mean(joint[u_sh].astype(np.float32), 120.0 / dx)
    reef = _disc_mean((u_sh == names.index("reef")) | ((units == names.index("reef")) & ocean), 400.0 / dx) if "reef" in names else np.zeros_like(h)
    reef = np.clip(2.5 * reef, 0, 1)
    # the ground behind: highest land within 250 m (cliff height) and the sea in front: mean depth within 400 m
    r_back = max(1, int(round(250.0 / dx)))
    hland = np.where(land, h, 0.0).astype(np.float32)
    cliff_h = ndi.maximum_filter(hland, size=2 * r_back + 1)
    back_slope = cliff_h / 250.0
    rf = max(1, int(round(400.0 / dx)))
    dsea = np.where(ocean, np.maximum(-h, 0), 0).astype(np.float32)
    nsea = _disc_mean(ocean, rf)
    mdep = _disc_mean(dsea, rf) / np.maximum(nsea, 1e-3)
    fore_slope = np.clip(mdep / 300.0, 1e-4, 1.0)
    deep_close = up(mdep, 30.0, 60.0)
    # forcing
    R = T["range_spring"].astype(np.float32)
    P = W["power_kw"].astype(np.float32)
    lo, hi = c["exposed_power_kw"]
    expo = up(np.log(np.maximum(P, 0.01)), np.log(lo), np.log(hi / lo))
    shel = 1 - expo
    rain = F.get("rain", np.full(h.shape, 1.0, np.float32))
    ice = F.get("ice", np.zeros(h.shape, np.float32))
    # mangrove against salt marsh: frost and cold water set mangroves' poleward edge, so the coldest month's sea decides,
    # not the yearly mean (mangroves stop near the 20 C winter isotherm of the sea; Avicennia goes a little further on
    # warm currents, Bermuda at 32 N; memory, after Duke et al. 1998). Without sea_tc the design latitude gives it.
    sea_tc = F.get("sea_tc")
    if sea_tc is None:
        from sim.climate import coldest_month_sea
        sea_tc = coldest_month_sea(F.get("lat", np.full(h.shape, 45.0, np.float32))).astype(np.float32)
    warm = up(sea_tc, c["mangrove_sea_tc"][0], c["mangrove_sea_tc"][1] - c["mangrove_sea_tc"][0])
    # supply: river sand (flow at mouths within ~4 km), soft cliffs and loose ground nearby, reef sand, glacial gravel
    q = F.get("q_m3s")
    if q is None:
        q = np.zeros(h.shape, np.float32)
    mouthq = np.where(land & (ds <= 1.5 * dx), q, 0).astype(np.float32)
    rq = max(1, int(round(4000.0 / dx)))
    river_sum = ndi.uniform_filter(mouthq, size=2 * rq + 1) * (2 * rq + 1) ** 2      # river flow reaching the sea within 4 km
    river_sup = up(np.log10(1 + river_sum), 0.0, np.log10(1 + c["sand_supply_q_m3s"]))
    soft_cliff_src = (1 - hard) * up(back_slope, 0.05, 0.15) * expo
    sed = F.get("sed", np.zeros(h.shape, np.float32))
    loose = up(np.where(land, sed, 0), 0.5, 3.0) * down(back_slope, 0.08, 0.1)
    shelf = down(fore_slope, 0.004, 0.01)                                 # sand stored on gentle shelves since the sea rose
    ra = max(1, int(round(3000.0 / dx)))
    sand = np.clip(0.55 * river_sup + 0.6 * _disc_mean(soft_cliff_src, ra) + 0.5 * _disc_mean(loose, ra) + 0.35 * shelf + 0.7 * reef, 0, 1)
    gravel = np.clip(0.55 * ice + 0.45 * _disc_mean(hard * up(back_slope, 0.1, 0.2), ra) + 0.3 * river_sup * up(back_slope, 0.05, 0.1), 0, 1)
    sand = sand * (1 - 0.4 * gravel)
    # islets: share of small islands within 3 km (skerry coasts); given whole-map when run in tiles
    islet = F["islet"] if "islet" in F else islet_share(ocean, dx)
    XC, ZC = TD.centres(h.shape, dx, x0, z0)
    # scores
    steep = up(back_slope, *(c["cliff_slope"][0], c["cliff_slope"][1] - c["cliff_slope"][0]))
    gentle = down(back_slope, 0.04, 0.08)
    S = {}
    S["cliff_hard"] = hard * steep * (0.45 + 0.55 * expo)
    S["cliff_soft"] = (1 - hard) * up(back_slope, 0.08, 0.17) * (0.35 + 0.65 * expo)
    S["platform"] = 0.5 * (S["cliff_hard"] * 0.6 + S["cliff_soft"]) * up(R, 1.0, 3.0) * (0.3 + 0.7 * expo) * (0.4 + 0.6 * (1 - hard))
    S["boulder"] = (0.5 * hard + 0.5 * ice) * up(back_slope, 0.03, 0.09) * down(back_slope, 0.2, 0.2) * (0.3 + 0.7 * expo) * (1 - 0.6 * sand)
    S["rock_shore"] = hard * gentle * (1 - 0.7 * sand) * (0.5 + 0.5 * shel) * 0.6
    S["shingle"] = gravel * down(back_slope, 0.15, 0.15) * up(fore_slope, 0.008, 0.02) * (0.3 + 0.7 * expo) * 0.9
    S["sand_beach"] = sand * down(back_slope, 0.12, 0.12) * (0.25 + 0.75 * up(P, 0.5, 4.0)) * (1 - 0.6 * up(R / np.maximum(P, 0.2), 1.0, 2.0))
    flatness = down(fore_slope, c["flat_slope"][0], c["flat_slope"][1] - c["flat_slope"][0])
    flat_base = up(R, c["flat_range_m"][0], c["flat_range_m"][1] - c["flat_range_m"][0]) * flatness * gentle * (0.25 + 0.75 * shel)
    S["tidal_flat"] = flat_base * (0.5 + 0.5 * np.maximum(sand, river_sup))
    marsh_site = flatness * gentle * shel ** 1.5 * up(np.maximum(river_sup, loose), 0.0, 0.5)
    S["salt_marsh"] = (1 - warm) * marsh_site * (0.35 + 0.65 * up(R, 1.0, 2.5)) * 0.9
    S["mangrove"] = warm * (flatness * gentle * shel ** 1.5) * 1.3
    # skerries: islets, or a strandflat's rocky shoals, the low wave-cut rock shelf the ice left (western Norway)
    shoal = _disc_mean(ocean & (h > -8), 1500.0 / dx) / np.maximum(_disc_mean(ocean, 1500.0 / dx), 1e-3)
    S["skerry"] = hard * ice * np.maximum(up(islet, 0.02, 0.08), up(shoal, 0.15, 0.25) * down(back_slope, 0.15, 0.15)) * 1.2
    S["fjord"] = ice * steep * deep_close * (0.4 + 0.6 * shel) * 1.4
    S["reef"] = reef * 1.5
    # a little patchiness fixed to the world, so types interleave along a shore instead of meeting at a line
    for i, kname in enumerate(CLASSES):
        if kname != "reef":
            S[kname] = S[kname] * np.clip(1 + 0.35 * world_noise(XC, ZC, 1500.0, 100 + i), 0.3, 1.7)
    floor = 0.02
    S["rock_shore"] = S["rock_shore"] + floor * hard
    S["sand_beach"] = S["sand_beach"] + floor * (1 - hard)
    tot = sum(S.values())
    shares = np.stack([np.where(shore, S[kk] / tot, 0).astype(np.float32) for kk in CLASSES])
    del tot
    # sizes
    sizes = {}
    sizes["tidal_flat_width_m"] = np.where(shore, np.clip(R / np.maximum(fore_slope * 0.6, 1e-4), 0, 10000), 0) * (shares[CLASSES.index("tidal_flat")] + shares[CLASSES.index("salt_marsh")] + shares[CLASSES.index("mangrove")] > 0.15)
    # beach width (dry beach plus the part between the tides): wider with waves, sand and tide
    hs = W["hs_mean"]
    sizes["beach_width_m"] = np.where(shore, (20 + 25 * np.minimum(hs, 3) + 15 * R) * (0.5 + sand) * (0.4 + 0.6 * down(fore_slope, 0.01, 0.03)), 0)
    sizes["cliff_height_m"] = np.where(shore & (land | (dl <= 2 * dx)), cliff_h, 0) * (shares[CLASSES.index("cliff_hard")] + shares[CLASSES.index("cliff_soft")] > 0.2)
    sizes["platform_width_m"] = np.where(shares[CLASSES.index("platform")] > 0.05, 40 + 35 * R * (0.5 + 0.5 * (1 - hard)), 0)
    # stacks and arches: jointed hard cliffs cut by big waves (the Old Man of Hoy, the Twelve Apostles, Etretat)
    stacks = shares[CLASSES.index("cliff_hard")] * jointed * up(W["hs_storm"], 3.0, 3.0)
    # dunes behind sand beaches facing the wind (onshore component of the prevailing wind), dry enough not to grow over
    wfrom = HB.wind_from(F.get("lat", np.full(h.shape, 45.0, np.float32)))
    onshore = np.cos(np.radians(wfrom - W["normal"]))
    U = belt_value(F.get("lat", np.full(h.shape, 45.0, np.float32)), cfg["waves"]["mean_wind_ms"])
    src = shares[CLASSES.index("sand_beach")] * up(onshore, 0.0, 0.6) * up(U, 5.0, 3.0) * down(rain, c["dune_rain_m"], 0.8) * up(sizes["beach_width_m"], 30, 60) * sand
    src = np.where(shore, src, 0).astype(np.float32)
    src_sm = ndi.maximum_filter(src, size=3)
    _, (ri, ci) = ndi.distance_transform_edt(src_sm <= 0.02, return_indices=True)
    reach = 600.0 + 2500.0 * src_sm[ri, ci]                             # Cornwall's towans 0.5 to 1 km; the Landes 5 to 10 km (memory)
    dist_src = np.hypot(np.arange(ny)[:, None] - ri, np.arange(nx)[None, :] - ci) * dx
    dune = np.where(land, src_sm[ri, ci] * np.exp(-dist_src / reach) * down(h, 45.0, 30.0) * down(back_slope, 0.15, 0.1), 0).astype(np.float32)
    dune = np.clip(1.6 * dune, 0, 1)
    del ri, ci, dist_src
    sizes["dune_belt_m"] = np.where(src > 0.05, reach * 1.2, 0).astype(np.float32)
    # raised beach: marine clay left by the sea on ice-pressed ground (soil stage), near today's coast
    mc = F.get("marine_clay", np.zeros(h.shape, np.float32))
    raised = (land & (ds <= 3000)) * up(mc, c["marine_clay_min"], 0.2) * down(back_slope, 0.15, 0.1)
    # barrier potential: gentle shelf, sand, moderate waves, tide range not large (Hayes 1979: barriers are longest on
    # coasts under 2 m range and gone above 4 m), no cliffs
    barrier = shore * shelf * sand * up(P, 1.0, 3.0) * down(P, 40.0, 40.0) * down(R, 2.5, 2.0) * gentle * (1 - hard)
    out = dict(shares=shares, shore=shore, stacks=stacks.astype(np.float32), dune=dune, raised_beach=raised.astype(np.float32),
               barrier=barrier.astype(np.float32), sand_supply=np.where(shore, sand, 0).astype(np.float32),
               gravel_supply=np.where(shore, gravel, 0).astype(np.float32), exposure=np.where(shore, expo, 0).astype(np.float32),
               hard=hard.astype(np.float32), fore_slope=fore_slope.astype(np.float32), back_slope=back_slope.astype(np.float32))
    for kk, v in sizes.items():
        out[kk] = np.asarray(v, np.float32)
    return out


# ---------------------------------------------------------------------------------------------------- river mouths
def drainage_area(ocean, recv, runoff, q, dx):
    """Upstream area (km2) of every land cell from the receiver grid."""
    land = ~ocean.ravel()
    rv = recv.ravel().astype(np.int64)
    n = rv.size
    area = land * dx * dx / 1e6
    donors = np.zeros(n, np.int32)
    ok = land & (rv >= 0)
    np.add.at(donors, rv[ok], 1)
    stack = list(np.flatnonzero(land & (donors == 0)))
    area = area.astype(np.float64)
    while stack:
        i = stack.pop()
        r = rv[i]
        if r < 0 or not land[r]:
            continue
        area[r] += area[i]
        donors[r] -= 1
        if donors[r] == 0:
            stack.append(r)
    return area.reshape(ocean.shape)


def mouths(L, out_tides, W, R, cfg, log=print):
    """Classify the mouths of rivers with basins of `mouths.min_basin_km2` or more. L: the whole-map run (npz dict),
    W: waves, R: recipe output, out_tides: tides. Returns a list of dicts."""
    from studies.planet import river_ladder as RL
    m = RL.mouths(str(L["_path"]), cfg["mouths"]["min_basin_km2"])
    dx, x0, z0 = float(L["dx"]), float(L["x0"]), float(L["z0"])
    h, ocean = L["h"], L["ocean"].astype(bool)
    recv = L["recv"].ravel()
    qf = L["q"].ravel() / YEAR
    ny, nx = h.shape
    # upstream walk: each cell's biggest donor
    land = ~ocean.ravel()
    best = -np.ones(h.size, np.int64)
    ok = np.flatnonzero(land & (recv >= 0))
    order = np.argsort(qf[ok])
    for i in ok[order]:                                                   # ascending: the biggest donor wins last
        best[recv[i]] = i
    sea_frac = ndi.uniform_filter(ocean.astype(np.float32), size=int(2 * 3000 / dx) + 1)
    res = []
    for j in range(len(m["x"])):
        x, y = m["x"][j], m["y"][j]
        r, cc = int((y * 1000 - z0) / dx), int((x * 1000 - x0) / dx)
        Q = float(m["flow"][j])
        # the sea next to the mouth
        r0, r1, c0, c1 = max(0, r - 3), min(ny, r + 4), max(0, cc - 3), min(nx, cc + 4)
        sea_w = ocean[r0:r1, c0:c1]
        if not sea_w.any():
            continue
        rng = float(out_tides["range_spring"][r, cc])
        hw = 0.5 * rng
        k3 = int(3000 / dx)                                              # the coast the mouth opens onto, within 3 km
        wr = (slice(max(0, r - k3), r + k3 + 1), slice(max(0, cc - k3), cc + k3 + 1))
        P = float(np.percentile(W["power_kw"][wr][ocean[wr]], 90))
        # inlet: how enclosed the water at the mouth is, and the sea distance out to open water
        enclosed = 1 - float(sea_frac[r, cc])
        # the drowned valley: walk upstream while the valley floor lies below high water springs + 1 m
        i = r * nx + cc
        L_t = 0.0
        tidal_cells = 0
        while best[i] >= 0 and h.ravel()[best[i]] < hw + 1.0 and L_t < 40000:
            i = best[i]
            L_t += dx
        # tidal prism: low ground below high water within 1.5 km of the lower valley and the inlet
        rr0, rr1, cc0, cc1 = max(0, r - 40), min(ny, r + 41), max(0, cc - 40), min(nx, cc + 41)
        win_low = (~ocean[rr0:rr1, cc0:cc1]) & (h[rr0:rr1, cc0:cc1] < hw)
        prism = rng * (win_low.sum() * dx * dx + 0.3 * (ocean[rr0:rr1, cc0:cc1] & (sea_frac[rr0:rr1, cc0:cc1] < 0.6)).sum() * dx * dx)
        ice = float(R["ice"][r, cc]) if "ice" in R else 0.0
        steep = float(R["back_slope"][r0:r1, c0:c1].mean())
        hard = float(R["hard"][r, cc])
        deep = float(np.max(np.where(ocean[r0:r1, c0:c1], -h[r0:r1, c0:c1], 0)))
        # Galloway's triangle: river by flow, waves by power, tide by range squared (tidal energy), each on a log scale
        fr = np.log10(1 + Q / 20.0)
        fw = np.log10(1 + P / 3.0)
        ft = np.log10(1 + (rng / 1.5) ** 2) * (1.0 + 0.5 * up(enclosed, 0.55, 0.3))
        tot = fr + fw + ft + 1e-9
        fr, fw, ft = fr / tot, fw / tot, ft / tot
        drowned = (enclosed > 0.65) or (L_t > 1500)          # a straight coast has half sea round it; an inlet much less
        if ice > 0.5 and deep > 40 and enclosed > 0.6:
            kind = "fjord-head delta"
        elif drowned:
            # a drowned valley in hard rock with steep sides stays a ria, whatever the tide (Galicia, Brittany's Aulne);
            # in soft ground the tide shapes a funnel, or waves build a bar across the mouth
            if (steep > 0.15 or hard > 0.5) and fw < 0.4:
                kind = "ria"
            elif ft >= max(fw, fr) and rng >= 2.0:
                kind = "funnel estuary"
            elif fw >= max(ft, fr) or (fw > 0.3 and rng < 2.0):
                kind = "bar-built estuary"
            else:
                kind = "funnel estuary" if rng >= 2.0 else "bar-built estuary"
        else:
            kind = ["river-shaped delta", "wave-shaped delta", "tide-shaped delta"][int(np.argmax([fr, fw, ft]))]
        Wr = 7 * np.sqrt(max(Q, 0.01))
        # mouth width from the tidal prism (O'Brien 1931: A = 6.56e-5 P in SI), width/depth 60
        A = 6.56e-5 * prism
        W0 = max(Wr, float(np.sqrt(60 * A))) if rng >= 1.0 else Wr
        Lf = L_t + 3000.0 * up(enclosed, 0.55, 0.3)
        b = Lf / np.log(W0 / Wr) if W0 > 1.05 * Wr else np.inf
        res.append(dict(x=round(x, 2), y=round(y, 2), flow_m3s=round(Q, 1), basin_km2=round(float(m["basin"][j]), 0),
                        range_m=round(rng, 2), power_kw=round(P, 1), river=round(fr, 2), wave=round(fw, 2), tide=round(ft, 2),
                        kind=kind, enclosed=round(enclosed, 2), tidal_valley_km=round(L_t / 1000, 1),
                        funnel_mouth_m=round(W0, 0), funnel_length_km=round(Lf / 1000, 1),
                        funnel_convergence_km=round(b / 1000, 1) if np.isfinite(b) else None, river_width_m=round(Wr, 0)))
    return res


# ---------------------------------------------------------------------------------------------------- run
def run(fields: dict, dx: float, x0: float, z0: float, large=None, cfg: dict | None = None, tides: dict | None = None, log=print) -> dict:
    """The coast at any cell size. fields: h, ocean (required); units, temp, rain, lat, sed, q_m3s, ice, marine_clay
    (optional). large: the whole-map result (dict or path to coast_64.npz) for the tide and offshore waves; or pass
    tides (range_spring, current_spring on this grid) directly. Without either, a uniform 3 m spring tide is used."""
    cfg = cfg or load_cfg()
    h = fields["h"].astype(np.float32)
    ocean = fields["ocean"].astype(bool)
    shape = h.shape
    if "lat" not in fields:
        from sim.veg import lat_of_z
        zs = z0 + (np.arange(shape[0]) + 0.5) * dx
        fields = dict(fields, lat=np.broadcast_to(np.asarray(lat_of_z(zs), np.float32)[:, None], shape).copy())
    if large is not None:
        Lg = np.load(large) if isinstance(large, (str, Path)) else large
        X, Z = TD.centres(shape, dx, x0, z0)
        ldx, lx0, lz0 = float(Lg["dx"]), float(Lg["x0"]), float(Lg["z0"])

        def take(key):
            return TD.interp(np.asarray(Lg[key], np.float64), ldx, lx0, lz0, X, Z).astype(np.float32)
        T = dict(range_spring=take("tide_range_spring"), current_spring=take("tide_current_spring"))
        W = {k: take("wave_" + k) for k in ("hs_mean", "hs_storm", "power_kw", "drift_m3yr", "drift_e", "drift_s", "drift_gross")}
        # directions: interpolate unit vectors
        for k in ("wave_from", "normal"):
            a = np.radians(np.asarray(Lg["wave_" + k], np.float64))
            e = TD.interp(np.sin(a), ldx, lx0, lz0, X, Z)
            n = TD.interp(np.cos(a), ldx, lx0, lz0, X, Z)
            W[k] = (np.degrees(np.arctan2(e, n)) % 360).astype(np.float32)
        # the shore's own direction at this resolution
        W["normal"], _ = shore_normal(~ocean, dx, cfg["waves"]["shore_smooth_m"])
    else:
        W = waves(ocean, h, fields["lat"], dx, x0, z0, cfg, log=log)
        T = tides if tides is not None else dict(range_spring=np.full(shape, 3.0, np.float32), current_spring=np.zeros(shape, np.float32))
    R = recipe(fields, W, T, dx, x0, z0, cfg, log=log)
    R["waves"] = W
    R["tides"] = T
    return R


def pack(R: dict, T_full: dict, dx, x0, z0, mouth_list=None) -> dict:
    """Arrays for coast_64.npz, with clearly named keys (see OUTPUT_KEYS)."""
    q8 = lambda v: np.clip(np.rint(v * 250), 0, 250).astype(np.uint8)
    W = R["waves"]
    out = dict(
        shares=np.stack([q8(s) for s in R["shares"]]), class_names=np.array(CLASSES), shore=R["shore"],
        dominant=np.where(R["shore"], np.argmax(R["shares"], 0), 255).astype(np.uint8),
        tide_range_spring=T_full["range_spring"], tide_range_neap=T_full["range_neap"], tide_high_water=T_full["high_water_m"],
        tide_current_spring=T_full["current_spring"], tide_scour=T_full["scour"], tide_phase_M2=T_full["phase_M2"],
        wave_hs_mean=W["hs_mean"], wave_hs_storm=W["hs_storm"], wave_power_kw=W["power_kw"], wave_from=W["wave_from"],
        wave_normal=W["normal"], wave_drift_m3yr=W["drift_m3yr"], wave_drift_e=W["drift_e"], wave_drift_s=W["drift_s"],
        wave_drift_gross=W["drift_gross"],
        stacks=q8(R["stacks"]), dune=q8(R["dune"]), raised_beach=q8(R["raised_beach"]), barrier=q8(R["barrier"]),
        sand_supply=q8(R["sand_supply"]), gravel_supply=q8(R["gravel_supply"]), exposure=q8(R["exposure"]),
        beach_width_m=R["beach_width_m"].astype(np.float16), tidal_flat_width_m=R["tidal_flat_width_m"].astype(np.float16),
        cliff_height_m=R["cliff_height_m"].astype(np.float16), platform_width_m=R["platform_width_m"].astype(np.float16),
        dune_belt_m=R["dune_belt_m"].astype(np.float16), back_slope=R["back_slope"].astype(np.float16),
        fore_slope=R["fore_slope"].astype(np.float16),
        dx=int(dx), x0=int(x0), z0=int(z0))
    if mouth_list is not None:
        import json
        out["mouths_json"] = np.array(json.dumps(mouth_list, default=float))
    return out


def pack_tiled(P: dict, T: dict, dx, x0, z0, mouth_list=None) -> dict:
    import json
    W = P.pop("waves")
    out = dict(P)
    out.update(class_names=np.array(CLASSES), dominant=np.where(P["shore"], np.argmax(P["shares"], 0), 255).astype(np.uint8),
               tide_range_spring=T["range_spring"], tide_range_neap=T["range_neap"], tide_high_water=T["high_water_m"],
               tide_current_spring=T["current_spring"], tide_scour=T["scour"], tide_phase_M2=T["phase_M2"],
               wave_hs_mean=W["hs_mean"], wave_hs_storm=W["hs_storm"], wave_power_kw=W["power_kw"], wave_from=W["wave_from"],
               wave_normal=W["normal"], wave_drift_m3yr=W["drift_m3yr"], wave_drift_e=W["drift_e"], wave_drift_s=W["drift_s"],
               wave_drift_gross=W["drift_gross"], dx=int(dx), x0=int(x0), z0=int(z0))
    if mouth_list is not None:
        out["mouths_json"] = np.array(json.dumps(mouth_list, default=float))
    return out


OUTPUT_KEYS = {
    "shares": "uint8 (13, rows, cols): share of each coast type on shore cells, 0 to 250 (divide by 250); 0 off the shore",
    "class_names": "names of the coast types, in the order of `shares`",
    "shore": "bool: within coast.shore_band_m of the waterline, either side",
    "dominant": "uint8: index of the largest share (255 off the shore)",
    "tide_range_spring / tide_range_neap": "float32: tidal range, m",
    "tide_high_water": "float32: mean high water springs above mean sea level, m",
    "tide_current_spring": "float32: peak spring tidal current, m/s",
    "tide_scour": "float32: 0 to 1, bed scoured to rock and gravel by the tide",
    "tide_phase_M2": "float32: M2 phase lag, degrees",
    "wave_hs_mean / wave_hs_storm": "float32: significant wave height at the shore, mean and yearly storm, m",
    "wave_power_kw": "float32: mean wave power, kW per metre of crest",
    "wave_from": "float32: mean direction the waves come from, compass degrees",
    "wave_normal": "float32: seaward normal of the shore, compass degrees",
    "wave_drift_m3yr": "float32: net longshore drift, m3 a year, signed along the shore (+ = to the right looking out to sea... see README)",
    "wave_drift_e / wave_drift_s": "float32: net drift vector, east and south components, m3 a year",
    "wave_drift_gross": "float32: gross drift (both ways), m3 a year",
    "stacks, dune, raised_beach, barrier, sand_supply, gravel_supply, exposure": "uint8 0 to 250: 0 to 1 strengths",
    "beach_width_m, tidal_flat_width_m, cliff_height_m, platform_width_m, dune_belt_m": "float16: sizes, m",
    "back_slope, fore_slope": "float16: gradient of the land behind (over 250 m) and of the sea floor in front (over 400 m)",
    "mouths_json": "JSON list: every classified river mouth",
}


def run_tiled(F: dict, T: dict, dx, x0, z0, cfg, tile=1024, margin=96, log=print) -> dict:
    """The whole map in tiles (the recipe only looks a few km round each cell), written straight into the packed
    arrays of coast_64.npz. Waves are cast once over the whole map. Keeps the memory near 3 GB at 64 m."""
    h, ocean = F["h"], F["ocean"].astype(bool)
    ny, nx = h.shape
    W = waves(ocean, h, F["lat"], dx, x0, z0, cfg, log=log)
    F = dict(F, islet=islet_share(ocean, dx))
    nc = len(CLASSES)
    P = dict(shares=np.zeros((nc, ny, nx), np.uint8), shore=np.zeros((ny, nx), bool))
    u8 = ("stacks", "dune", "raised_beach", "barrier", "sand_supply", "gravel_supply", "exposure", "hard")
    f16 = ("beach_width_m", "tidal_flat_width_m", "cliff_height_m", "platform_width_m", "dune_belt_m", "back_slope", "fore_slope")
    for k in u8:
        P[k] = np.zeros((ny, nx), np.uint8)
    for k in f16:
        P[k] = np.zeros((ny, nx), np.float16)
    q8 = lambda v: np.clip(np.rint(v * 250), 0, 250).astype(np.uint8)
    for r0 in range(0, ny, tile):
        for c0 in range(0, nx, tile):
            ra, rb, ca, cb = max(0, r0 - margin), min(ny, r0 + tile + margin), max(0, c0 - margin), min(nx, c0 + tile + margin)
            win = (slice(ra, rb), slice(ca, cb))
            core_src = (slice(r0 - ra, r0 - ra + min(tile, ny - r0)), slice(c0 - ca, c0 - ca + min(tile, nx - c0)))
            core = (slice(r0, r0 + min(tile, ny - r0)), slice(c0, c0 + min(tile, nx - c0)))
            oc = ocean[win]
            if oc.all() or (~oc).all():
                continue
            sub = {k: v[win] for k, v in F.items() if isinstance(v, np.ndarray) and v.shape == h.shape}
            R = recipe(sub, {k: v[win] for k, v in W.items()}, {k: v[win] for k, v in T.items() if np.ndim(v) == 2},
                       dx, x0 + ca * dx, z0 + ra * dx, cfg, log=log)
            P["shares"][(slice(None),) + core] = q8(R["shares"][(slice(None),) + core_src])
            P["shore"][core] = R["shore"][core_src]
            for k in u8:
                P[k][core] = q8(R[k][core_src])
            for k in f16:
                P[k][core] = R[k][core_src].astype(np.float16)
            del R, sub
        log(f"  recipe rows {r0}-{min(ny, r0 + tile)} done")
    P["waves"] = W
    return P


def load_fields(path: Path = L0, glac: dict | None = None, sea_cool: np.ndarray | None = None) -> tuple[dict, dict]:
    """The whole-map inputs. The ice-age cover and the marine clay below the raised shoreline come from the soil
    stage's ice-age step (sim.soil.glacial), which needs nothing from the coast, so coast and soil do not read each
    other in a loop (studies/chain/README.md). glac: that step's result if the chain already has it.
    sea_cool: C to take off the coldest-month sea (a cold current), if known."""
    d = np.load(path, allow_pickle=True)
    L = {k: d[k] for k in ("h", "ocean", "units", "temp", "rain", "lat", "sed", "q", "recv", "runoff", "land_id", "lands", "dx", "x0", "z0")}
    L["_path"] = path
    F = dict(h=L["h"], ocean=L["ocean"], units=L["units"], temp=L["temp"], rain=L["rain"], lat=L["lat"], sed=L["sed"],
             q_m3s=(L["q"] / YEAR).astype(np.float32))
    if glac is None:
        from sim import soil as SO
        glac = SO.glacial(dict(h=L["h"], ocean=L["ocean"], lat=L["lat"], land_id=SO.assign_lands(L), lands=L["lands"],
                               dx=int(L["dx"]), x0=int(L["x0"]), z0=int(L["z0"])))
    F["ice"] = glac["ice"]
    F["marine_clay"] = glac["marine"]
    from sim.climate import coldest_month_sea
    F["sea_tc"] = (coldest_month_sea(L["lat"]) - (0 if sea_cool is None else sea_cool)).astype(np.float32)
    return L, F


def main(argv):
    if argv and argv[0] == "point":
        print(point(float(argv[1]), float(argv[2])))
        return
    import json
    import resource
    t0 = time.time()
    cfg = load_cfg()
    L, F = load_fields()
    Tz = np.load(OUT / "tides_64.npz")
    T = {k: Tz[k] for k in ("range_spring", "range_neap", "high_water_m", "current_spring", "scour", "phase_M2")}
    dx, x0, z0 = float(L["dx"]), float(L["x0"]), float(L["z0"])
    P = run_tiled(F, T, dx, x0, z0, cfg)
    print(f"recipe done {time.time() - t0:.0f} s, peak memory {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.2f} GB")
    Rm = dict(back_slope=P["back_slope"], hard=P["hard"].astype(np.float32) / 250, ice=F.get("ice", np.zeros(L["h"].shape, np.float32)))
    ml = mouths(L, T, P["waves"], Rm, cfg)
    print(f"{len(ml)} mouths classified, {time.time() - t0:.0f} s")
    out = pack_tiled(P, T, dx, x0, z0, ml)
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUT / "coast_64.npz", **out)
    with open(OUT / "mouths.json", "w") as f:
        json.dump(ml, f, indent=1, default=float)
    print(f"wrote {OUT / 'coast_64.npz'} in {time.time() - t0:.0f} s, peak memory {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.2f} GB")


def point(x_km: float, y_km: float, path: Path | None = None) -> dict:
    """The drop report's coast part: tide, waves and the coast types at the nearest shore cell."""
    d = np.load(path or OUT / "coast_64.npz")
    dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    r, c = int((y_km * 1000 - z0) // dx), int((x_km * 1000 - x0) // dx)
    shore = d["shore"]
    k = 40
    win = shore[max(0, r - k):r + k + 1, max(0, c - k):c + k + 1]
    rep = {"tide_spring_range_m": round(float(d["tide_range_spring"][r, c]), 2),
           "tide_peak_current_ms": round(float(d["tide_current_spring"][r, c]), 2)}
    if not win.any():
        rep["coast"] = "no shore within 2.5 km"
        return rep
    rr, cc = np.nonzero(win)
    j = np.argmin((rr + max(0, r - k) - r) ** 2 + (cc + max(0, c - k) - c) ** 2)
    sr, sc = rr[j] + max(0, r - k), cc[j] + max(0, c - k)
    sh = d["shares"][:, sr, sc] / 250.0
    names = [str(x) for x in d["class_names"]]
    top = np.argsort(-sh)[:4]
    rep.update({
        "nearest_shore_km": round(float(np.hypot(sr - r, sc - c) * dx / 1000), 2),
        "coast_types": {LABELS[names[i]]: round(float(sh[i]), 2) for i in top if sh[i] > 0.03},
        "wave_mean_m": round(float(d["wave_hs_mean"][sr, sc]), 2), "wave_storm_m": round(float(d["wave_hs_storm"][sr, sc]), 2),
        "waves_from_deg": int(d["wave_from"][sr, sc]), "wave_power_kw_m": round(float(d["wave_power_kw"][sr, sc]), 1),
        "drift_m3_per_year": int(np.hypot(d["wave_drift_e"][sr, sc], d["wave_drift_s"][sr, sc])),
        "drift_towards_deg": int(np.degrees(np.arctan2(d["wave_drift_e"][sr, sc], -d["wave_drift_s"][sr, sc])) % 360),
        "beach_width_m": int(d["beach_width_m"][sr, sc]), "flat_width_m": int(d["tidal_flat_width_m"][sr, sc]),
        "cliff_height_m": int(d["cliff_height_m"][sr, sc])})
    return rep


if __name__ == "__main__":
    main(sys.argv[1:])
