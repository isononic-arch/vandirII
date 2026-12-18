"""Vegetation zones: a continuous score for every plant community, from climate, terrain, rock, soil and water.

Brief, simulation step 8. Every community is a PROPOSAL; its settings, real analogues and leading tree species
live in config/veg.yaml.

    python3 -m sim.veg                       whole map from out/planet/L0_64.npz -> out/veg/veg_64.npz
    python3 -m sim.veg drop X Y              drop report at world km X (east), Y (south)
    python3 -m sim.veg tile FILE.npz         a regional tile (any resolution) -> out/veg/<name>_veg.npz

How it works:

1. `drivers()` turns the rasters into the drivers plants answer to (sim/climate_fine.py does the climate part).
   Fields that need a wide view come from the whole-map file when a regional tile is run.
2. `scores()` gives each community a score: the product of soft ranges on its drivers (config/veg.yaml), times
   patch noise fixed to world position (so tiles at any resolution agree), times its weight.
3. The mix is the scores raised to a sharpening power and normalised: a stack of shares that sum to 1 in every
   cell. Neighbouring communities blend wherever their ranges overlap; nothing is a winner-takes-all map.
4. Canopy cover, canopy height, disturbance (avalanche tracks, old burns, windthrow) and old growth follow.

Outputs are on the same grid as the input; large rasters stay out of git (out/ is ignored).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

from sim import climate_fine as cf

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "config" / "veg.yaml"
L0 = ROOT / "out" / "planet" / "L0_64.npz"
OUT = ROOT / "out" / "veg"
LAT0, LAT_PER_M = 63.7055385, 0.0147692308 / 64.0   # latitude at the whole map's top edge (z = -96256), and per m south
Z_TOP = -96256.0


def load_cfg(path: Path = CONFIG) -> dict:
    cfg = yaml.safe_load(Path(path).read_text())
    from sim.tectonics import load_config                            # the climate proposal (studies/climate/README.md), one switch
    prop = load_config().get("climate_proposal") or {}               # for the whole map and the seasons: off changes nothing here
    if prop.get("enabled") and prop.get("veg"):
        _merge(cfg, prop["veg"])
    return cfg


def _merge(base: dict, over: dict):
    for k, val in over.items():
        if isinstance(val, dict) and isinstance(base.get(k), dict):
            _merge(base[k], val)
        else:
            base[k] = val


def unit_names() -> list[str]:
    from sim.tectonics import load_config
    return list(load_config()["rock"]["units"])


def lat_of_z(z_m):
    """Latitude by design at world z (m, south positive), as on the whole map."""
    return (LAT0 - LAT_PER_M * (np.asarray(z_m, np.float64) - Z_TOP)).astype(np.float32)


# ---------------------------------------------------------------- noise fixed to the world

def _hash(ix, iy, seed):
    h = (ix.astype(np.int64) * 374761393 + iy.astype(np.int64) * 668265263 + seed * 2147483647) & 0xFFFFFFFF
    h = ((h ^ (h >> 13)) * 1274126177) & 0xFFFFFFFF
    return ((h ^ (h >> 16)) & 0xFFFF).astype(np.float32) / 65535.0


def world_noise(xs, zs, scale_m, seed, octaves=3):
    """Smooth value noise in -1..1 at world positions (m). The same at any resolution and in any tile."""
    out = np.zeros(np.broadcast(xs, zs).shape, np.float32)
    amp, tot = 1.0, 0.0
    for o in range(octaves):
        s = scale_m / 2 ** o
        gx, gz = xs / s, zs / s
        ix, iz = np.floor(gx), np.floor(gz)
        fx, fz = gx - ix, gz - iz
        fx, fz = fx * fx * (3 - 2 * fx), fz * fz * (3 - 2 * fz)
        k = seed * 31 + o
        v = (_hash(ix, iz, k) * (1 - fx) * (1 - fz) + _hash(ix + 1, iz, k) * fx * (1 - fz)
             + _hash(ix, iz + 1, k) * (1 - fx) * fz + _hash(ix + 1, iz + 1, k) * fx * fz)
        out += amp * (2 * v - 1)
        tot += amp
        amp *= 0.5
    return out / tot


# ---------------------------------------------------------------- drivers

def large_from_l0(x0, z0, dx, shape, l0=L0, cfg=None):
    """The wide-view fields for a tile, sampled from the whole-map file (computed once and cached), returned in the
    coarse form run() expects (factor 1: already at the tile's cells)."""
    cache = OUT / "large_64.npz"
    if cache.exists():
        g = dict(np.load(cache))
    else:
        d = np.load(l0)
        g = cf.large_scale(d["h"], d["ocean"], d["lat"][:, 0], float(d["dx"]), cfg=(cfg or load_cfg())["large"])
        g["x0"], g["z0"], g["dx"] = float(d["x0"]), float(d["z0"]), float(d["dx"]) * g.pop("_f")
        OUT.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(cache, **g)
    r = (z0 + dx * (np.arange(shape[0]) + 0.5) - float(g["z0"])) / float(g["dx"]) - 0.5
    c = (x0 + dx * (np.arange(shape[1]) + 0.5) - float(g["x0"])) / float(g["dx"]) - 0.5
    rr, cc = np.meshgrid(r, c, indexing="ij")
    out = {k: ndi.map_coordinates(np.asarray(v, np.float32), [rr, cc], order=1, mode="nearest").astype(np.float32)
           for k, v in g.items() if k not in ("x0", "z0", "dx")}
    out["_f"] = 1
    return out


def young_lava(xs_km, zs_km, cfg):
    """0 to 1: ground on a young lava field or cinder cone (volcanoes in config/planet.yaml younger than
    `max_age_myr`), the youngest and nearest the vent highest."""
    yl = cfg["young_lava"]
    out = np.zeros(np.broadcast(xs_km, zs_km).shape, np.float32)
    for vol in _volcanoes():
        age = float(vol.get("age_myr", 9))
        if age > yl["max_age_myr"]:
            continue
        youth = 1 - age / (yl["max_age_myr"] * 1.2)
        for vx, vy, share in vol["vents"]:
            r = float(vol.get("radius_km", 1.0)) * share * yl["radius_share"]
            dd = np.hypot(xs_km - vx, zs_km - vy)
            near = dd < 1.6 * r
            if not near.any():
                continue
            wob = np.zeros_like(dd)
            xb, zb = np.broadcast_arrays(xs_km, zs_km)
            wob[near] = yl["edge_noise"] * world_noise(xb[near] * 1000.0, zb[near] * 1000.0, yl["edge_scale_m"], seed=900)
            dd = dd / (1 + wob)
            np.maximum(out, youth * cf.smooth(dd, r, 0.5 * r), out=out)
    return out


_VOLC = None


def _volcanoes():
    global _VOLC
    if _VOLC is None:
        from sim.tectonics import load_config
        _VOLC = [v for v in load_config().get("volcanoes", []) if "vents" in v]
    return _VOLC


def _rock_groups(units, un, cfg):
    uid = {n: i for i, n in enumerate(un or [])}
    out = {}
    for name, members in cfg["rock"]["groups"].items():
        ids = [uid[u] for u in members if u in uid]
        out[name] = ids
    return out, uid


def local_drivers(f, win, inner, dx, x0, z0, lat_rows, LS, G, cfg, dom):
    """Drivers that need only a few km of neighbourhood, for one window of the grid; returned as vectors over the
    domain cells inside `inner` (slices of the full grid), plus those cells' flat indices."""
    sy, sx_ = win
    h = f["h"][sy, sx_].astype(np.float32)
    ny, nx = f["h"].shape
    lat = np.ascontiguousarray(np.broadcast_to(lat_rows[sy][:, None], h.shape), np.float32)
    D = {"h": h, "lat": lat}
    slope, aspect, curv = cf.terrain(h, dx)
    D["slope"], D["aspect"] = slope, aspect
    D["sun"] = cf.sun_index(slope, aspect, lat)
    rows, cols = np.arange(sy.start, sy.stop), np.arange(sx_.start, sx_.stop)
    for k, c in LS.items():
        if k != "_f":
            D[k] = cf.coarse_sample(c, LS["_f"], rows, cols)
    D["sx"] = cf.shelter(h, dx, lat, cfg["exposure"]["reach_m"])
    for k, g in G.items():
        D[k] = g[sy, sx_].astype(np.float32)
    sea_local = D["shore_open"] * np.exp(-D["dist_sea"] / 3000.0)
    D["expo"] = cf.wind_exposure(h, dx, lat, D["sx"], sea_local, cfg["exposure"])
    D["pool"] = cf.cold_pool(h, dx, slope, cfg["pool"])
    # the input rain and the latitude belts carry straight east-west edges in places (the 64 m rain floor depends
    # on latitude alone over East's south): warp and vary them with noise fixed to the world, so no belt is a line
    wb = cfg["wobble"]
    XX = (x0 + dx * (cols + 0.5))[None, :] * np.ones((rows.size, 1))
    ZZ = (z0 + dx * (rows + 0.5))[:, None] * np.ones((1, cols.size))
    wx = wb["warp_m"] * world_noise(XX, ZZ, wb["warp_scale_m"], seed=601) / dx
    wz = wb["warp_m"] * world_noise(XX, ZZ, wb["warp_scale_m"], seed=602) / dx
    rr_, cc_ = np.meshgrid(np.arange(rows.size, dtype=np.float32), np.arange(cols.size, dtype=np.float32), indexing="ij")
    rain = ndi.map_coordinates(f["rain"][sy, sx_].astype(np.float32), [rr_ + wz, cc_ + wx], order=1, mode="nearest")
    rain = (rain * np.exp(wb["rain_noise"] * world_noise(XX, ZZ, wb["rain_scale_m"], seed=603))).astype(np.float32)
    D["lat_belt"] = (lat + wb["belt_deg"] * world_noise(XX, ZZ, wb["belt_scale_m"], seed=604)).astype(np.float32)
    del XX, ZZ, wx, wz, rr_, cc_
    D["fog"] = cf.fog_belt(h, lat, D["windward"], D["sea_up"], rain, cfg["fog"])
    cc_cfg = cfg.get("cold_current") or {}
    if cc_cfg:                                                       # low summer fog on a cold-current coast (Namib, Baja)
        D["fog"] = np.maximum(D["fog"], D["cold"] * cf.smooth(h, cc_cfg["fog_top_m"], 0.5 * cc_cfg["fog_top_m"]) * cc_cfg["fog_strength"])
    bg = np.interp(lat, [22, 27, 32, 38, 46, 61], [1.0, 1.25, 0.55, 0.75, 1.25, 1.5]).astype(np.float32)
    D["orog"] = np.clip(1 - bg / np.maximum(rain, 0.05), 0, 1).astype(np.float32)
    D["temp"], D["rain"] = f["temp"][sy, sx_].astype(np.float32), rain
    sed = f["sed"][sy, sx_].astype(np.float32) if "sed" in f else np.zeros_like(h)
    units = f["units"][sy, sx_] if "units" in f else None
    un = f.get("unit_names")
    D["soil"] = f["soil"][sy, sx_].astype(np.float32) if "soil" in f else cf.soil_standin(slope, curv, sed, h, units, un)
    xk = (x0 + dx * (cols + 0.5)) / 1000.0
    zk = (z0 + dx * (rows + 0.5)) / 1000.0
    D["young"] = young_lava(xk[None, :], zk[:, None], cfg)
    if "soil" not in f:
        D["soil"] = D["soil"] * (1 - 0.85 * D["young"])
    groups, uid = _rock_groups(units, un, cfg)
    blur = cfg["rock"]["blur_m"] / dx
    for name, ids in groups.items():
        m = np.isin(units, ids).astype(np.float32) if units is not None else np.zeros_like(h)
        D["rock_" + name] = ndi.gaussian_filter(m, blur) if blur > 0.5 else m
    D["sed"] = sed
    D["loose"] = cf.smooth(sed, 0.3, 2.0)
    steep = ndi.maximum_filter(cf.smooth(slope, 10, 20), size=max(3, int(round(1500 / dx)) | 1))
    D["fan"] = (D["loose"] * cf.smooth(slope, 0.5, 2.0) * cf.smooth(slope, 9, 5) * steep).astype(np.float32)
    D["hollow"] = (cf.smooth(-cf.tpi(h, dx, 3000.0), 5, 40) * cf.smooth(slope, 4, 1)).astype(np.float32)
    D["tpi_v"] = cf.tpi(h, dx, 1000.0)
    D["lake"] = f["riv_lake"][sy, sx_].astype(np.float32) if "riv_lake" in f else np.zeros_like(h)
    D["reef"] = (units == uid["reef"]).astype(np.float32) if units is not None and "reef" in uid else np.zeros_like(h)
    oc = f["ocean"][sy, sx_]
    D["ocean"] = oc.astype(np.float32)
    D["sea_tc"] = (27.0 - 0.48 * (lat - 15.0) - (0.5 + 0.1 * (lat - 10.0))).astype(np.float32)   # coldest-month sea, as sim/climate.py
    D["sea_tc"] -= cc_cfg.get("sea_cool_c", 0.0) * D["cold"]                                      # upwelled water
    # the window's inner part, as vectors
    iy = slice(inner[0].start - sy.start, inner[0].stop - sy.start)
    ix = slice(inner[1].start - sx_.start, inner[1].stop - sx_.start)
    dm = dom[inner]
    rr, cc = np.nonzero(dm)
    flat = (rr + inner[0].start) * nx + (cc + inner[1].start)
    return {k: a[iy, ix][dm].astype(np.float32) for k, a in D.items()}, flat


def domain(f, dist_sea, cfg):
    """Cells the stage works on: land and lakes, and sea shallower than the kelp and seagrass limit near land."""
    oc = f["ocean"]
    return (~oc) | (oc & (f["h"] > -cfg["sea"]["max_depth_m"]) & (dist_sea < cfg["sea"]["max_km"] * 1000))


# ---------------------------------------------------------------- scores and mix

def trap(x, r):
    """Soft range [a, b, c, d]: 0 below a, rising to 1 at b, 1 to c, falling to 0 at d. None leaves a side open."""
    a, b, c, d = (list(r) + [None, None])[:4]
    out = np.ones_like(x, dtype=np.float32)
    if a is not None:
        out *= cf.smooth(x, a, b)
    if c is not None:
        out *= cf.smooth(x, d, c)
    return out


def band_of(v, i=None):
    """Climate band for species lists: tropical, warm, dry, cold or temperate."""
    g = (lambda k: v[k]) if i is None else (lambda k: v[k][i])
    tc, tw, al = g("tc"), g("tw"), g("alpha")
    return np.select([tc >= 17.5, (tw < 14) | (tc < -6), al < 0.5, tc >= 4.5], ["tropical", "cold", "dry", "warm"], "temperate")


def derived(v, cfg):
    """Driver combinations shared by many communities (added to the vector dict)."""
    c = cfg["derived"]
    v["peat"] = (cf.smooth(v["tw"], 18, 14) * cf.smooth(v["mi"], 1.3, 2.2) * cf.smooth(v["slope"], 9, 3)
                 * (0.5 + 0.5 * cf.smooth(v["twi"], 7, 11))).astype(np.float32)
    v["wetland"] = np.maximum(v["flood"], cf.smooth(v["twi"], c["wet_twi"][0], c["wet_twi"][1]) * cf.smooth(v["slope"], 3, 0.8)).astype(np.float32)
    v["tidal"] = (cf.smooth(v["h"], 5.0, 1.5) * cf.smooth(v["dist_sea"], 900, 0) * (1 - v["ocean"]) * cf.smooth(v["slope"], 3, 0.5)).astype(np.float32)
    v["coastsand"] = (cf.smooth(v["dist_sea"], 500, 0) * cf.smooth(v["h"], 25, 3) * np.maximum(v["loose"], v["rock_sand"]) * (1 - v["ocean"])).astype(np.float32)
    v["steep"] = cf.smooth(v["slope"], 30, 42)
    # blanket bog: peat over whole hillsides where it is cool, very wet and oceanic (Flow Country, Connemara)
    v["blanket"] = (cf.smooth(v["tw"], 16, 13) * cf.smooth(v["pe"], 1.2, 1.9) * cf.smooth(v["slope"], 16, 7)
                    * cf.smooth(v["cont"], 0.6, 0.35) * cf.smooth(v["tc"], -5, -2)).astype(np.float32)
    return v


def scores(v, cfg, xs, zs, log=print):
    """Score of every community in every cell (K x n), and the community names."""
    comm = cfg["communities"]
    names = list(comm)
    S = np.zeros((len(names), v["h"].size), np.float32)
    noise_cfg = cfg["noise"]
    for k, n in enumerate(names):
        c = comm[n]
        s = np.full(v["h"].size, float(c.get("weight", 1.0)), np.float32)
        realm = c.get("realm", "land")
        s *= {"land": (1 - v["ocean"]) * (1 - v["lake"]), "lake": v["lake"] * (1 - v["ocean"]), "sea": v["ocean"]}[realm]
        for drv, rng in c["when"].items():
            s *= trap(v[drv], rng)
        for drv, gain in (c.get("boost") or {}).items():          # soft preferences: multiply by 1 + gain x driver
            s *= np.clip(1 + gain * v[drv], 0.0, None)
        if c.get("patchy", True) and s.any():
            sc = c.get("patch_m", noise_cfg["scale_m"])
            s *= np.exp(noise_cfg["strength"] * world_noise(xs, zs, sc, seed=1000 + k)).astype(np.float32)
        S[k] = s
    log(f"  scored {len(names)} communities")
    return S, names


def mix(S, cfg):
    """Shares that sum to 1 (in place on S), and how well the best community fits (its raw score)."""
    fit = S.max(0)
    np.maximum(S, 1e-12, out=S)
    np.power(S, cfg["mix"]["sharpen"], out=S)
    S /= S.sum(0)
    return S, fit


def structure(v, P, names, cfg, xs, zs):
    """Canopy cover (0 to 1), canopy height (m), and the disturbance fields."""
    comm = cfg["communities"]
    cov = np.array([comm[n].get("canopy", 0.0) for n in names], np.float32)
    ht = np.array([comm[n].get("height_m", 0.0) for n in names], np.float32)
    canopy = cov @ P
    height = (ht * cov) @ P / np.maximum(canopy, 1e-3)
    st = cfg["structure"]
    # stunting: near the treeline, on wind-blasted ground, on thin soil, on wet peat
    stunt = (cf.smooth(v["tw"], st["stunt_tw"][0], st["stunt_tw"][1]) * (1 - st["wind_cut"] * v["expo"] ** 1.5)
             * (0.45 + 0.55 * cf.smooth(v["soil"], 0.1, 0.6)))
    height = height * stunt
    canopy = canopy * (1 - 0.6 * v["steep"]) * (0.5 + 0.5 * cf.smooth(v["soil"], 0.05, 0.4))
    # natural clumps and gaps at the scale of groves
    canopy = canopy * np.clip(1 + st["gap_strength"] * world_noise(xs, zs, st["gap_m"], seed=77), 0, None)
    dist = disturbance(v, canopy, cfg, xs, zs)
    canopy = canopy * (1 - 0.85 * dist["avalanche"]) * (1 - 0.7 * dist["burn"]) * (1 - 0.6 * dist["windthrow"])
    height = height * (1 - 0.7 * dist["avalanche"]) * (1 - 0.6 * dist["burn"]) * (1 - 0.5 * dist["windthrow"])
    height = height * (1 + 0.25 * dist["old_growth"])
    return np.clip(canopy, 0, 1).astype(np.float32), np.maximum(height, 0).astype(np.float32), dist


def disturbance(v, canopy, cfg, xs, zs):
    """Cheap fields for forests with a past (checklist section 7). Avalanche tracks are filled in on the grid by
    `avalanche_tracks`; here: old burns, storm-flattened patches and old growth."""
    d = cfg["disturbance"]
    fire = cf.smooth(v["deficit"], d["fire_deficit_m"][0], d["fire_deficit_m"][1]) * cf.smooth(v["tw"], 15, 20) * np.clip(canopy * 2, 0, 1)
    burn_n = world_noise(xs, zs, d["burn_patch_m"], seed=501, octaves=2)
    burn = cf.smooth(burn_n, 0.55 - 0.45 * fire, 0.75 - 0.45 * fire) * (fire > 0.05)
    storm_n = world_noise(xs, zs, d["storm_patch_m"], seed=502, octaves=2)
    windthrow = cf.smooth(storm_n, 0.75 - 0.35 * v["expo"], 0.9 - 0.35 * v["expo"]) * cf.smooth(v["expo"], 0.3, 0.6) * np.clip(canopy * 2, 0, 1)
    old = (cf.smooth(v["expo"], 0.45, 0.15) * cf.smooth(fire, 0.4, 0.05) * cf.smooth(v["slope"], 30, 12)
           * cf.smooth(v["mi"], 0.9, 1.5) * np.clip(canopy * 1.5, 0, 1) * (0.5 + 0.5 * cf.smooth(-v.get("tpi_v", np.zeros_like(canopy)), 0, 40)))
    return {"burn": burn.astype(np.float32), "windthrow": windthrow.astype(np.float32), "old_growth": old.astype(np.float32),
            "avalanche": v.get("avalanche", np.zeros_like(canopy)).astype(np.float32)}


def avalanche_tracks(v, flat, recv, dx, cfg, xs=None, zs=None):
    """Release zones on steep snowy slopes, run down the flow path until the ground flattens (0 to 1 per cell).
    Snow releases from gullies and hollows, not whole walls: release needs a hollow in the slope, and only some
    gullies run in any century (patch noise fixed to the world)."""
    a = cfg["disturbance"]
    rel = (cf.smooth(v["slope"], a["release_deg"][0], a["release_deg"][1]) * cf.smooth(v["slope"], 55, 48)
           * cf.smooth(v["snowd"], a["snow_days"][0], a["snow_days"][1])
           * cf.smooth(-v["tpi_v"], 0.0, a["gully_m"])).astype(np.float32)
    if xs is not None:
        rel *= cf.smooth(world_noise(xs, zs, a["gully_patch_m"], seed=503, octaves=2), -0.1, 0.25)
    if recv is None:
        return rel
    track = rel.copy()
    r = recv.ravel()
    cur = flat[rel > 0.3]
    strength = rel[rel > 0.3]
    for _ in range(int(a["runout_m"] / dx)):
        nxt = r[cur]
        j = np.searchsorted(flat, nxt)
        ok = (nxt >= 0) & (j < flat.size)
        ok[ok] &= flat[j[ok]] == nxt[ok]
        cur, j, strength = nxt[ok], j[ok], strength[ok]
        strength = strength * np.where(v["slope"][j] > a["stop_deg"], 1.0, 0.6)
        keep = strength > 0.1
        cur, j, strength = cur[keep], j[keep], strength[keep]
        if cur.size == 0:
            break
        np.maximum.at(track, j, strength)
    return np.clip(track, 0, 1)


# ---------------------------------------------------------------- the whole stage

CLIMATE_KEYS = ["tw", "tc", "gdd5", "gdd0", "frost", "season", "sshare", "pet", "pe", "mi", "alpha", "alpha0", "deficit", "snowd", "perm"]


def run(f: dict, dx: float, x0: float, z0: float, cfg: dict | None = None, large: dict | None = None, log=print):
    """The vegetation stage on one raster set (any resolution). Works through the grid in windows so memory stays
    small; fields that follow water or the coast are computed over the whole set first.

    Returns a dict: per-cell vectors over the domain cells (`flat` holds their flat indices), the mix stack as
    uint8 shares (250 = all), canopy, height, disturbance, and the drivers."""
    cfg = cfg or load_cfg()
    h = f["h"]
    shape = h.shape
    lat_rows = (f["lat"][:, 0] if "lat" in f else lat_of_z(z0 + dx * (np.arange(shape[0]) + 0.5))).astype(np.float32)
    LS = large if large is not None else cf.large_scale(h, f["ocean"], lat_rows, dx, cfg=cfg["large"])
    log("  wide view done")
    slope, _, _ = cf.terrain(h, dx)
    surf = f.get("surf", h)
    twi, hand, qs = cf.wetness(h, surf, f.get("q", np.zeros_like(h)), f["runoff"], slope, dx, f.get("recv"), cfg["water"])
    del slope
    if hand is None:
        hand = np.maximum(cf.tpi(h, dx, 400.0) + 20.0, 0).astype(np.float32)
        qs = np.zeros_like(h)
    if f.get("recv") is not None and cf.LAST_OUTLET is not None:
        closed = (~f["ocean"].ravel()[cf.LAST_OUTLET.ravel()]).reshape(h.shape)    # water ends inland: a closed basin
    else:
        closed = np.ones(h.shape, bool)
    cf.LAST_OUTLET = None
    flood, corridor = cf.flood_and_corridor(hand, qs, f.get("riv_class"), f.get("riv_class_names"), cfg["water"])
    G = {"closed": closed.astype(np.float16), "twi": twi.astype(np.float16), "hand": np.minimum(hand, 6e4).astype(np.float16), "qs": qs.astype(np.float16),
         "flood": flood.astype(np.float16), "corridor": corridor.astype(np.float16)}
    del twi, hand, qs, flood, corridor
    log("  water done")
    dist, shore_open, salt, open_water = cf.coast_fields(f["ocean"], h, dx, lat_rows, cfg["coast"])
    G.update({"dist_sea": dist, "shore_open": shore_open.astype(np.float16), "salt": salt.astype(np.float16),
              "open_water": open_water.astype(np.float16)})
    del shore_open, salt, open_water
    G["cold"] = cf.cold_current(f["ocean"], dx, x0, z0, cfg.get("cold_current")).astype(np.float16)
    dom = domain(f, dist, cfg)
    log("  coast done")
    # windows
    tile = int(cfg["tiles"]["size_m"] / dx)
    marg = int(np.ceil(cfg["tiles"]["margin_m"] / dx))
    parts, flats = [], []
    for r0 in range(0, shape[0], tile):
        for c0 in range(0, shape[1], tile):
            inner = (slice(r0, min(r0 + tile, shape[0])), slice(c0, min(c0 + tile, shape[1])))
            if not dom[inner].any():
                continue
            win = (slice(max(0, r0 - marg), min(shape[0], r0 + tile + marg)), slice(max(0, c0 - marg), min(shape[1], c0 + tile + marg)))
            vv, fl = local_drivers(f, win, inner, dx, x0, z0, lat_rows, LS, G, cfg, dom)
            parts.append(vv)
            flats.append(fl)
    del G
    flat = np.concatenate(flats)
    order = np.argsort(flat)
    flat = flat[order]
    v = {k: np.concatenate([p[k] for p in parts])[order] for k in parts[0]}
    del parts, flats
    log(f"  local drivers done: {flat.size} cells")
    v["gw"] = np.clip(np.maximum(v["corridor"], 0.8 * v["flood"]) * cfg["water"]["gw_share"], 0, 1).astype(np.float32)
    cf.seasons(v, {**cfg["seasons"], "cold_current": cfg.get("cold_current") or {}})
    log("  seasons done")
    rr, cc = np.divmod(flat, shape[1])
    xs = (x0 + dx * (cc + 0.5)).astype(np.float64)
    zs = (z0 + dx * (rr + 0.5)).astype(np.float64)
    v["avalanche"] = avalanche_tracks(v, flat, f.get("recv"), dx, cfg, xs, zs)
    derived(v, cfg)
    S, names = scores(v, cfg, xs, zs, log)
    P, fit = mix(S, cfg)
    del S
    canopy, height, dist_ = structure(v, P, names, cfg, xs, zs)
    out = dict(names=np.array(names), flat=flat.astype(np.int64), shape=np.array(shape), dx=dx, x0=x0, z0=z0,
               mix=np.round(P * 250).astype(np.uint8), fit=fit.astype(np.float32),
               canopy=canopy, height=height, **{"dist_" + k: x for k, x in dist_.items()})
    out["v"] = v
    return out


def grid(out, key_or_vec, fill=np.nan):
    """A per-cell vector of the stage back on the 2-D grid."""
    vec = out[key_or_vec] if isinstance(key_or_vec, str) else key_or_vec
    a = np.full(tuple(out["shape"]), fill, np.float32)
    a.ravel()[out["flat"]] = vec
    return a


def save(out, path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    keep = {k: v for k, v in out.items() if k not in ("drivers", "v")}
    keep.update({"drv_" + k: out["v"][k].astype(np.float16) for k in load_cfg()["save_drivers"] if k in out["v"]})
    np.savez_compressed(path, **keep)


def load(path: Path):
    d = np.load(path)
    out = {k: d[k] for k in d.files if not k.startswith("drv_")}
    out["drivers"] = {k[4:]: d[k].astype(np.float32) for k in d.files if k.startswith("drv_")}
    out["shape"] = tuple(out["shape"])
    return out


def species_for(cfg, name, band):
    sp = cfg["communities"][name].get("species", [])
    if isinstance(sp, dict):
        return sp.get(band) or sp.get("temperate") or next(iter(sp.values()))
    return sp


def drop_report(x_km: float, y_km: float, out=None, cfg=None, top: int = 4) -> dict:
    """What a visitor dropped at world (x_km east, y_km south) should see: the community mix, canopy, leading
    species, and the drivers behind them (the brief's drop test)."""
    cfg = cfg or load_cfg()
    out = out if out is not None else load(OUT / "veg_64.npz")
    dx = float(out["dx"])
    r = int((y_km * 1000 - float(out["z0"])) // dx)
    c = int((x_km * 1000 - float(out["x0"])) // dx)
    ny, nx = out["shape"]
    if not (0 <= r < ny and 0 <= c < nx):
        raise ValueError("outside the raster")
    cell = r * nx + c
    j = np.searchsorted(out["flat"], cell)
    rep = {"x_km": x_km, "y_km": y_km}
    if j >= out["flat"].size or out["flat"][j] != cell:
        rep["community_mix"] = []
        rep["note"] = "open sea deeper than the kelp and seagrass limit"
        return rep
    drv = {k: round(float(v[j]), 3) for k, v in out["drivers"].items()}
    rep["drivers"] = drv
    shares = out["mix"][:, j].astype(float) / 250.0
    order = np.argsort(shares)[::-1][:top]
    names = list(out["names"])
    vb = {k: np.array([drv.get(k, np.nan)]) for k in ("tc", "tw", "alpha")}
    band = str(band_of(vb)[0])
    rep["band"] = band
    rep["community_mix"] = [(names[i], round(float(shares[i]), 2)) for i in order if shares[i] >= 0.02]
    rep["canopy"] = round(float(out["canopy"][j]), 2)
    rep["canopy_height_m"] = round(float(out["height"][j]), 1)
    rep["height_class"] = height_class(float(out["height"][j]), float(out["canopy"][j]))
    rep["leading_species"] = {names[i]: species_for(cfg, names[i], band)[:4] for i in order[:2] if shares[i] >= 0.1}
    rep["analogues"] = {names[i]: cfg["communities"][names[i]].get("analogues", "") for i in order[:2] if shares[i] >= 0.1}
    rep["disturbance"] = {k[5:]: round(float(out[k][j]), 2) for k in out if k.startswith("dist_") and float(out[k][j]) > 0.05}
    rep["fit"] = round(float(out["fit"][j]), 3)
    return rep


HEIGHT_CLASSES = [(0.05, "none"), (2, "dwarf or krummholz, under 2 m"), (8, "scrub or stunted trees, 2 to 8 m"),
                  (20, "low forest, 8 to 20 m"), (35, "tall forest, 20 to 35 m"), (1e9, "giant forest, over 35 m")]


def height_class(h_m, canopy):
    """Plain words for the tree cover: how closed, and how tall."""
    if canopy < 0.05:
        return "no trees"
    cover = "closed" if canopy >= 0.6 else "open" if canopy >= 0.3 else "scattered"
    for lim, name in HEIGHT_CLASSES[1:]:
        if h_m < lim:
            return f"{cover}: {name}"
    return f"{cover}: {HEIGHT_CLASSES[-1][1]}"


def height_class_index(h, canopy):
    hc = np.digitize(h, [2, 8, 20, 35]) + 1
    return np.where(canopy < 0.05, 0, hc).astype(np.uint8)


def load_l0(path=L0):
    d = np.load(path)
    keys = ["h", "ocean", "rain", "temp", "runoff", "q", "surf", "sed", "units", "recv", "riv_class", "riv_lake", "lat"]
    f = {k: d[k] for k in keys}
    f["riv_class_names"] = d["riv_class_names"]
    f["unit_names"] = unit_names()
    return f, float(d["dx"]), float(d["x0"]), float(d["z0"]), d


def run_tile(path: Path, cfg=None, log=print):
    """Run the stage on a regional tile. The tile needs h (m) and ocean; rain, temp and runoff are sampled from
    the whole-map file when missing; q, recv, sed, units, soil are used when present. Positions from x0, z0, dx."""
    cfg = cfg or load_cfg()
    t = np.load(path)
    dx, x0, z0 = float(t["dx"]), float(t["x0"]), float(t["z0"])
    f = {k: t[k] for k in t.files}
    shape = f["h"].shape
    if "ocean" not in f:
        f["ocean"] = f["h"] <= 0
    f.setdefault("unit_names", unit_names())
    need = [k for k in ("rain", "temp", "runoff") if k not in f]
    if need:
        d = np.load(L0)
        r = (z0 + dx * (np.arange(shape[0]) + 0.5) - float(d["z0"])) / float(d["dx"]) - 0.5
        c = (x0 + dx * (np.arange(shape[1]) + 0.5) - float(d["x0"])) / float(d["dx"]) - 0.5
        rr, cc = np.meshgrid(r, c, indexing="ij")
        lat = lat_of_z(z0 + dx * (np.arange(shape[0]) + 0.5))[:, None]
        for k in need:
            val = ndi.map_coordinates(d[k], [rr, cc], order=1, mode="nearest")
            if k == "temp":                                          # re-apply the lapse rate to the fine heights
                h0 = ndi.map_coordinates(np.maximum(d["h"], 0), [rr, cc], order=1, mode="nearest")
                val = val - 6.0 * (np.maximum(f["h"], 0) - h0) / 1000.0
            f[k] = val.astype(np.float32)
    large = large_from_l0(x0, z0, dx, shape, cfg=cfg)
    return run(f, dx, x0, z0, cfg, large, log)


def main(argv):
    cfg = load_cfg()
    if len(argv) >= 1 and argv[0] == "drop":
        import json
        print(json.dumps(drop_report(float(argv[1]), float(argv[2]), cfg=cfg), indent=1, default=str))
        return
    if len(argv) >= 1 and argv[0] == "tile":
        p = Path(argv[1])
        out = run_tile(p, cfg)
        save(out, OUT / (p.stem + "_veg.npz"))
        return
    import time
    t0 = time.time()
    f, dx, x0, z0, _ = load_l0()
    out = run(f, dx, x0, z0, cfg, log=lambda s: print(f"{time.time() - t0:6.1f}s {s}", flush=True))
    save(out, OUT / f"veg_{int(dx)}.npz")
    print(f"{time.time() - t0:6.1f}s saved {OUT / f'veg_{int(dx)}.npz'}")


if __name__ == "__main__":
    main(sys.argv[1:])
