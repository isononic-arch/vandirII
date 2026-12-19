"""The surface chain on an 8 m tile: climate that follows the 8 m ground, soil, plants and land capability.

PROPOSAL, 19 December 2026 (iteration 4 of ITERATION_PLAN.md; modules B, G and H of studies/layout/interest_plan.md).
Settings: config/fine.yaml, laid over config/veg.yaml and config/soil.yaml for 8 m tiles only. The 64 m whole-map
chain (python3 -m sim.chain) does not read any of it, so the 64 m map and its outputs stay as they are.

    python3 -m sim.tile_chain out/region/L1_harbour_v3.npz              # -> out/fine/harbour_v3_fine.npz (+ .json)
    python3 -m sim.tile_chain TILE.npz --box -80,-70,-30,-20 --name nv  # only part of a tile
    python3 -m sim.tile_chain point TILE_fine.npz X Y                   # the drop report at world km X east, Y south

Any 8 m tile from sim/region.py works (it needs h, ocean, q, surf, recv, units, sed, riv_class, riv_lake, lat;
the ice-age record is used when present). In nature's order:

1. Climate (module B). Temperature: the 64 m field reduced to sea level with the whole map's lapse rate, read on to
   the 8 m grid smoothly (cubic), corrected so every 64 m block keeps its 64 m mean, then raised again on the 8 m
   ground. Rain and runoff: the 64 m fields read on smoothly, rain lifted on the windward side of small hills and
   lowered in their lee, and corrected so every 64 m block keeps its 64 m total. Slope facing (sun), cold-air pools,
   the cloud belt and the coastal fog belt are worked out on the 8 m ground inside the vegetation stage.
2. Water fields over the whole work area (wetness, height above the nearest stream, closed basins), so crops agree.
3. The tile is worked in crops, each with `work.margin_km` of ground round it and in its own process: soil
   (sim/soil.py build), vegetation (sim/veg.py run) with the soil wired in, land capability from the water balance.
   Only each crop's inner part is kept. Every random draw is keyed on world position, so crops and tiles agree.
"""
from __future__ import annotations

import json
import os
import resource
import sys
import time
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parent.parent
CONFIG = ROOT / "config" / "fine.yaml"
OUT = Path(os.environ.get("VANDIR_OUT") or ROOT / "out") / "fine"
L0 = ROOT / "out" / "planet" / "L0_64.npz"
F = 8                                                                    # 64 m / 8 m

DRIVERS = ("tw", "tc", "temp", "rain", "pe", "fog", "sun", "aspect", "slope", "alpha", "alpha0", "snowd", "expo", "pool",
           "corridor", "droughty", "sshare", "deficit", "mi", "soil", "hand", "dist_sea", "gdd5")


def load_cfg(path: Path = CONFIG) -> dict:
    cfg = yaml.safe_load(Path(path).read_text())
    if os.environ.get("VANDIR_FINE_NO_TREE_TW"):                    # switch for comparisons: trees read the plain summer warmth
        cfg["veg"]["derived"].pop("tree_tw", None)
    for extra in filter(None, os.environ.get("VANDIR_FINE_OVER", "").split(":")):   # switch, off unless set: proposal files
        _merge(cfg, yaml.safe_load(Path(extra).read_text()))     # laid over this config (8 m tiles only), for side-by-side trials
    return cfg


def _merge(base: dict, over: dict) -> dict:
    for k, val in over.items():
        if isinstance(val, dict) and isinstance(base.get(k), dict):
            _merge(base[k], val)
        else:
            base[k] = val
    return base


def soil_cfg(fcfg=None):
    from sim import soil as SO
    return _merge(SO.load_config(), (fcfg or load_cfg()).get("soil") or {})


def veg_cfg(fcfg=None):
    from sim import veg as VG
    return _merge(VG.load_cfg(), (fcfg or load_cfg()).get("veg") or {})


# ------------------------------------------------------------------------------------------------ module B: climate
def block_mean(a, f=F):
    ny, nx = a.shape
    return a.reshape(ny // f, f, nx // f, f).mean(axis=(1, 3))


def up8(c, pad, shape, order=3, f=F):
    """A coarse field (with `pad` coarse cells round the fine grid) read on to the fine grid at cell centres."""
    rr = (np.arange(shape[0], dtype=np.float32) + 0.5) / f - 0.5 + pad
    cc = (np.arange(shape[1], dtype=np.float32) + 0.5) / f - 0.5 + pad
    out = np.empty(shape, np.float32)
    for i0 in range(0, shape[0], 1024):
        R, C = np.meshgrid(rr[i0:i0 + 1024], cc, indexing="ij")
        out[i0:i0 + 1024] = ndi.map_coordinates(c, [R, C], order=order, mode="nearest")
    return out


def conserve(fine, target, iters, mult=False, f=F):
    """Correct a smooth fine field so that its mean over each coarse block equals `target` (coarse, same blocks).
    The correction is itself read on smoothly, so no block edge shows; a few rounds bring it within a few
    thousandths."""
    pad = 2
    for _ in range(iters):
        bm = block_mean(fine, f)
        if mult:
            r = np.pad(target / np.maximum(bm, 1e-6), pad, mode="edge")
            fine = fine * np.maximum(up8(r, pad, fine.shape, order=1, f=f), 0.0)
        else:
            r = np.pad(target - bm, pad, mode="edge")
            fine = fine + up8(r, pad, fine.shape, order=1, f=f)
    return fine.astype(np.float32)


def climate(h8, x0, z0, dx, l0, lat8, cfg):
    """Temperature, rain and runoff on the 8 m grid (x0, z0 on the 64 m grid; shape a multiple of 8), from the
    whole-map file `l0` (an open npz). Returns the fields and the 64 m check."""
    c = cfg["climate"]
    lap = c["lapse_c_per_km"] / 1000.0
    ny, nx = h8.shape
    pad = 4
    r0 = int(round((z0 - float(l0["z0"])) / 64.0)) - pad
    c0 = int(round((x0 - float(l0["x0"])) / 64.0)) - pad
    cut = lambda k: np.asarray(l0[k][r0:r0 + ny // F + 2 * pad, c0:c0 + nx // F + 2 * pad], np.float32)
    h64 = np.maximum(cut("h"), 0.0)
    tsl = cut("temp") + lap * h64                                        # sea-level-equivalent temperature
    inner = (slice(pad, -pad), slice(pad, -pad))
    t8 = conserve(up8(tsl, pad, h8.shape, 3), tsl[inner], c["conserve_iters"])
    temp = (t8 - lap * np.maximum(h8, 0.0)).astype(np.float32)
    # rain: smooth in log space (stays positive), the small hills' share, then the 64 m totals kept
    rain64 = np.maximum(cut("rain"), 1e-3)
    rain = np.exp(up8(np.log(rain64), pad, h8.shape, 3))
    ro = c["rain_orog"]
    if ro.get("gain"):
        hs = ndi.gaussian_filter(np.maximum(h8, 0.0), ro["smooth_m"] / dx)
        hb = up8(np.pad(block_mean(np.maximum(h8, 0.0)), pad, mode="edge"), pad, h8.shape, 1)
        gy, gx = np.gradient(hs - hb, dx)                                # only what the 64 m grid cannot see
        from sim import climate_fine as cf
        w = cf.westerly_share(lat8)
        lift = w * (gx * np.sin(np.radians(135.0)) - gy * np.cos(np.radians(135.0))) + \
            (1 - w) * (gx * np.sin(np.radians(245.0)) - gy * np.cos(np.radians(245.0)))
        rain = rain * np.exp(ro["gain"] * np.clip(lift, -ro["clip"], ro["clip"]))
        del hs, hb, gy, gx, lift
    target = rain64[inner]
    rr = c.get("rain_relief") or {}
    if rr.get("enabled"):                                             # PROPOSAL, off by default (config/proposals/south_plants.yaml):
        # rain follows the ground within windows of rr["km"]: ridges and spurs wetter, valley floors and basins drier,
        # each window's mean kept. The 64 m rain is smooth over several km, so without this a dry pocket in the lee of a
        # range has a round outline that the plants trace (South's seasonal-forest disc near -62.5, 101).
        hpos = np.maximum(h8, 0.0)
        sig = rr["km"] * 1000.0 / dx / 2.0
        rel = (hpos - ndi.gaussian_filter(hpos, sig)) / 100.0
        fac = np.exp(rr["gain_per_100m"] * np.clip(rel, -rr["clip_100m"], rr["clip_100m"]))
        fb = block_mean(fac)
        fb = fb / ndi.gaussian_filter(fb, sig / F)                    # each window keeps its mean
        rain = rain * fac
        target = target * fb
    rain = conserve(rain, target, c["conserve_iters"], mult=True)
    runoff64 = np.maximum(cut("runoff"), 1e-4)
    runoff = conserve(np.exp(up8(np.log(runoff64), pad, h8.shape, 3)), runoff64[inner], c["conserve_iters"], mult=True)
    check = {"temp_sea_level_c_max_abs": float(np.abs(block_mean(temp + lap * np.maximum(h8, 0)) - tsl[inner]).max()),
             "rain_share_max_abs": float(np.abs(block_mean(rain) / rain64[inner] - 1).max()),
             "runoff_share_max_abs": float(np.abs(block_mean(runoff) / runoff64[inner] - 1).max()),
             "temp_c_mean_abs_vs_64m": float(np.abs(block_mean(temp) - cut("temp")[inner]).mean()),
             "ground_m_mean_abs_vs_64m": float(np.abs(block_mean(np.maximum(h8, 0)) - h64[inner]).mean())}
    return temp, rain.astype(np.float32), runoff, check


# ------------------------------------------------------------------------------------------------ the work area
def snap_box(box_km, t, margin_m, l0):
    """Rows and columns of the tile for the box (snapped outward to the 64 m grid) and for the work area (the box
    plus a margin, clipped to the tile, also on the 64 m grid)."""
    dx = int(t["dx"])
    x0t, z0t = int(t["x0"]), int(t["z0"])
    ny, nx = t["h"].shape
    gx0, gz0 = int(l0["x0"]), int(l0["z0"])
    def col(xm, up):
        g = (np.ceil if up else np.floor)((xm - gx0) / 64.0) * 64 + gx0
        return int((g - x0t) // dx)
    def row(zm, up):
        g = (np.ceil if up else np.floor)((zm - gz0) / 64.0) * 64 + gz0
        return int((g - z0t) // dx)
    b = (col(box_km[0] * 1000, False), col(box_km[1] * 1000, True), row(box_km[2] * 1000, False), row(box_km[3] * 1000, True))
    m = int(margin_m // 64) * F
    w = (max(b[0] - m, (-(x0t - gx0) // dx) % F), min(b[1] + m, nx - (nx - b[1]) % F),
         max(b[2] - m, (-(z0t - gz0) // dx) % F), min(b[3] + m, ny - (ny - b[3]) % F))
    w = (w[0], w[0] + (w[1] - w[0]) // F * F, w[2], w[2] + (w[3] - w[2]) // F * F)
    return b, w


def remap_recv(recv, nx_from, r0, c0, shape):
    """Receivers (flat indices on a grid nx_from wide) as flat indices on a window starting at (r0, c0); -1 where
    the receiver lies outside the window or there is none."""
    rv = recv.astype(np.int64)
    r, c = rv // nx_from - r0, rv % nx_from - c0
    ok = (rv >= 0) & (r >= 0) & (r < shape[0]) & (c >= 0) & (c < shape[1])
    return np.where(ok, r * shape[1] + c, -1).astype(np.int64)


def prepare(tile_path, box_km, wdir: Path, fcfg, log=print):
    """Cut the work area, work out its climate and water fields, and write them as .npy files the crops read."""
    from sim import climate_fine as cf
    from sim import veg as VG
    t = np.load(tile_path)
    l0 = np.load(os.environ.get("VANDIR_L0") or L0)
    dx = float(t["dx"])
    b, w = snap_box(box_km, t, fcfg["work"]["margin_km"] * 1000, l0)
    sl = (slice(w[2], w[3]), slice(w[0], w[1]))
    shape = (w[3] - w[2], w[1] - w[0])
    x0, z0 = float(t["x0"]) + w[0] * dx, float(t["z0"]) + w[2] * dx
    wdir.mkdir(parents=True, exist_ok=True)
    keep = ("h", "ocean", "units", "sed", "q", "surf", "riv_class", "riv_lake", "lat", "land_id", "ice_max", "ice_till",
            "vol_age")                                                # vol_age: lava age by flow (sim/dryflank.py), when present
    a = {k: np.ascontiguousarray(t[k][sl]) for k in keep if k in t.files}
    a["recv"] = remap_recv(t["recv"][sl], t["h"].shape[1], w[2], w[0], shape).astype(np.int32)
    temp, rain, runoff, check = climate(a["h"], x0, z0, dx, l0, a["lat"], fcfg)
    a.update(temp=temp, rain=rain, runoff=runoff)
    log(f"  climate: 64 m means kept within {check['temp_sea_level_c_max_abs']:.4f} C and {check['rain_share_max_abs']:.4%} of rain")
    vcfg = veg_cfg(fcfg)
    slope, _, _ = cf.terrain(a["h"], dx)
    twi, hand, qs = cf.wetness(a["h"], np.maximum(a["surf"], a["h"]), a["q"], a["runoff"], slope, dx, a["recv"], vcfg["water"])
    closed = (~a["ocean"].ravel()[cf.LAST_OUTLET.ravel()]).reshape(shape)
    out_edge = (a["recv"].ravel() < 0).reshape(shape) & ~a["ocean"]   # water leaving the work area is not a closed basin
    end_edge = out_edge.ravel()[cf.LAST_OUTLET.ravel()].reshape(shape)
    closed &= ~end_edge
    cf.LAST_OUTLET = None
    a.update(pre_twi=twi, pre_hand=hand, pre_qs=qs, pre_closed=closed)
    del slope, twi, hand, qs, closed
    a.update(coast_pre(a["ocean"], a["h"], a["lat"], x0, z0, dx, l0, vcfg, fcfg))
    for k, v in a.items():
        np.save(wdir / f"{k}.npy", v)
    meta = dict(dx=dx, x0=x0, z0=z0, shape=list(shape), box_rows=[b[2] - w[2], b[3] - w[2]], box_cols=[b[0] - w[0], b[1] - w[0]],
                lands=[str(s) for s in t["lands"]], riv_class_names=[str(s) for s in t["riv_class_names"]], climate_check=check,
                tile=str(tile_path))
    (wdir / "meta.json").write_text(json.dumps(meta, indent=1))
    return meta


def dist_sea_64(x0, z0, shape, dx, l0, reach_km):
    """Distance to the sea (m) on the 8 m grid from the whole map's 64 m sea, looking up to reach_km beyond the
    work area: the sea a work area cannot see still counts, so tiles with different boxes agree."""
    pad = int(np.ceil(reach_km * 1000 / 64.0))
    r0 = int(round((z0 - float(l0["z0"])) / 64.0)) - pad
    c0 = int(round((x0 - float(l0["x0"])) / 64.0)) - pad
    ny, nx = shape[0] // F + 2 * pad, shape[1] // F + 2 * pad
    oc = np.ones((ny, nx), bool)                                     # beyond the whole map's edge: sea
    src = l0["ocean"]
    ra, ca = max(r0, 0), max(c0, 0)
    rb, cb = min(r0 + ny, src.shape[0]), min(c0 + nx, src.shape[1])
    oc[ra - r0:rb - r0, ca - c0:cb - c0] = np.asarray(src[ra:rb, ca:cb]).astype(bool)
    d64 = ndi.distance_transform_edt(~oc) * 64.0 - 32.0               # centre to the sea cell's near edge
    d64 = np.maximum(d64, 0.0).astype(np.float32)
    rr = (np.arange(shape[0]) + 0.5) / F - 0.5 + pad
    cc = (np.arange(shape[1]) + 0.5) / F - 0.5 + pad
    out = np.empty(shape, np.float32)
    for i0 in range(0, shape[0], 1024):
        R, C = np.meshgrid(rr[i0:i0 + 1024], cc, indexing="ij")
        out[i0:i0 + 1024] = ndi.map_coordinates(d64, [R, C], order=1, mode="nearest")
    return out


def coast_on_crop(x0, z0, shape, dx, fcfg):
    """PROPOSAL, off by default (`coast_from_64` in a proposal file): the 64 m coast stage's shore types, widths and tide
    (out/coast/coast_64.npz, written by python3 -m sim.chain) read onto an 8 m crop, so the soil stage lays beaches,
    tidal flats, marsh and mangrove where the coast stage found them (sheltered by fetch and reefs, with the tide),
    instead of its stand-in rules, which count any sea upwind as exposure. Shares and widths are read on smoothly; the
    soil stage places each type by its width from the 8 m waterline and the tide's height bands."""
    path = Path(os.environ.get("VANDIR_OUT") or ROOT / "out") / "coast" / "coast_64.npz"
    d = np.load(path)
    d0 = int(d["dx"])
    ny, nx = shape
    rr = (z0 + (np.arange(ny) + 0.5) * dx - int(d["z0"])) / d0 - 0.5
    cc = (x0 + (np.arange(nx) + 0.5) * dx - int(d["x0"])) / d0 - 0.5
    RR, CC = np.meshgrid(rr, cc, indexing="ij")
    rd = lambda a, o: ndi.map_coordinates(np.asarray(a, np.float32), [RR, CC], order=o, mode="nearest")
    out = {"class_names": d["class_names"]}
    out["shares"] = np.stack([rd(a, 1) for a in d["shares"]]).astype(np.float32) / (250.0 if d["shares"].dtype == np.uint8 else 1.0)
    out["shore"] = rd(d["shore"], 0) > 0.5
    for k in ("beach_width_m", "tidal_flat_width_m", "tide_range_spring", "tide_high_water"):
        out[k] = rd(np.nan_to_num(d[k]), 1)
    for k in ("dune", "raised_beach"):
        a = d[k]
        out[k] = rd(a, 1) / (250.0 if a.dtype == np.uint8 else 1.0)
    return out


def coast_pre(ocean, h, lat, x0, z0, dx, l0, vcfg, fcfg):
    """Distance to the sea and the nearest shore's openness and salt, once over the whole work area (as the water
    fields), so crops agree at their seams; the distance also reads the whole map's sea beyond the work area."""
    from sim import climate_fine as cf
    lat_rows = np.asarray(lat[:, 0], np.float32)
    dist, shore_open, salt, open_water = cf.coast_fields(ocean, h, dx, lat_rows, vcfg["coast"])
    far = dist_sea_64(x0, z0, ocean.shape, dx, l0, fcfg["work"].get("sea_reach_km", 12.0))
    dist = np.where(ocean, 0.0, np.minimum(dist, np.maximum(far, 0.0))).astype(np.float32)
    # the cold current's reach (nearest shore, then a blur) once over the whole work area too: per crop it drew straight
    # seams in the fog and the plants along the crop edges (found on South-west's fog coast, 19 December)
    cold = cf.cold_current(ocean, dx, x0, z0, vcfg.get("cold_current")).astype(np.float16)
    return dict(pre_dist_sea=dist, pre_shore_open=shore_open.astype(np.float16), pre_salt=salt.astype(np.float16),
                pre_open_water=open_water.astype(np.float16), pre_cold=cold)


def crops(meta, fcfg):
    """Inner windows (in work-area rows and cols) tiling the box, and their windows with margin."""
    dx = meta["dx"]
    br, bc = meta["box_rows"], meta["box_cols"]
    size = int(fcfg["work"]["crop_km"] * 1000 / dx)
    m = int(fcfg["work"]["margin_km"] * 1000 / dx)
    ny, nx = meta["shape"]
    def cuts(a, b):
        n = max(1, int(round((b - a) / size)))
        e = np.linspace(a, b, n + 1).round().astype(int)
        return list(zip(e[:-1], e[1:]))
    out = []
    for r0, r1 in cuts(*br):
        for c0, c1 in cuts(*bc):
            out.append(dict(inner=(r0, r1, c0, c1), win=(max(0, r0 - m), min(ny, r1 + m), max(0, c0 - m), min(nx, c1 + m))))
    return out


# ------------------------------------------------------------------------------------------------ one crop
def run_crop(wdir: str, win, inner, out_path: str, fcfg_path: str = str(CONFIG)):
    """Soil, vegetation and land capability on one crop of the work area; saves the inner part."""
    from sim import soil as SO
    from sim import veg as VG
    wdir = Path(wdir)
    fcfg = load_cfg(Path(fcfg_path))
    meta = json.loads((wdir / "meta.json").read_text())
    dx = meta["dx"]
    r0, r1, c0, c1 = win
    ny_w, nx_w = meta["shape"]
    sl = (slice(r0, r1), slice(c0, c1))
    shape = (r1 - r0, c1 - c0)
    ld = lambda k: np.ascontiguousarray(np.load(wdir / f"{k}.npy", mmap_mode="r")[sl])
    have = {p.stem for p in wdir.glob("*.npy")}
    x0, z0 = meta["x0"] + c0 * dx, meta["z0"] + r0 * dx
    f = {k: ld(k) for k in ("h", "ocean", "units", "rain", "temp", "runoff", "q", "sed", "surf", "riv_class", "riv_lake", "lat",
                            "land_id", "ice_max", "ice_till", "vol_age") if k in have}
    f["lands"] = np.array(meta["lands"])
    f.update(dx=int(dx), x0=int(x0), z0=int(z0))
    t0 = time.time()
    scfg = soil_cfg(fcfg)
    cfc = fcfg.get("coast_from_64") or {}
    cs = None
    if cfc.get("enabled") and "land_id" in f:                       # only on lands with no 8 m coast pass of their own
        ids, n_ = np.unique(f["land_id"][~f["ocean"]], return_counts=True)
        main = str(f["lands"][ids[np.argmax(n_)]]) if len(ids) and ids[np.argmax(n_)] < len(f["lands"]) else ""
        if main in cfc.get("lands", []):
            cs = coast_on_crop(x0, z0, f["h"].shape, dx, fcfg)
    s_out = SO.build(f, cfg=scfg, coast=cs)
    t_soil = time.time() - t0
    vcfg = veg_cfg(fcfg)
    vf = {k: f[k] for k in ("h", "ocean", "rain", "temp", "runoff", "q", "surf", "sed", "units", "riv_class", "riv_lake", "lat")}
    vf["recv"] = remap_recv(ld("recv"), nx_w, r0, c0, shape)
    vf["riv_class_names"] = np.array(meta["riv_class_names"])
    vf["unit_names"] = VG.unit_names()
    for k in ("pre_twi", "pre_hand", "pre_qs", "pre_closed", "pre_dist_sea", "pre_shore_open", "pre_salt", "pre_open_water",
              "pre_cold"):
        if k in have:
            vf[k] = ld(k)
    large = VG.large_from_l0(x0, z0, dx, shape, cfg=vcfg)
    sd = {k: s_out[k] for k in VG.SOIL_KEYS if k in s_out}
    v = VG.run(vf, dx, x0, z0, vcfg, large, log=lambda s: None, soil=sd, coast=None)
    t_veg = time.time() - t0 - t_soil
    wb = {k: VG.grid(v, v["v"][k]) for k in ("alpha0", "surplus")}
    SO.apply_water_balance(s_out, f, wb, scfg)
    ir0, ir1, ic0, ic1 = inner[0] - r0, inner[1] - r0, inner[2] - c0, inner[3] - c0
    cut = lambda a: np.asarray(a)[..., ir0:ir1, ic0:ic1]
    K = len(v["names"])
    mix = np.zeros((K,) + shape, np.uint8)
    mix.reshape(K, -1)[:, v["flat"]] = v["mix"]
    res = dict(names=v["names"], mix=cut(mix), canopy=cut(VG.grid(v, v["canopy"], 0)), height=cut(VG.grid(v, v["height"], 0)),
               fit=cut(VG.grid(v, v["fit"], 0)), avalanche=cut(VG.grid(v, v["dist_avalanche"], 0)),
               soil_shares=cut(s_out["shares"]), soil_names=s_out["class_names"], soil_m=cut(s_out["soil_m"]),
               drainage=cut(s_out["drainage"]), capability=cut(s_out["capability"]), capability_rain_only=cut(s_out["capability_rain_only"]),
               capability_names=s_out["capability_names"], arable=cut(s_out["arable"]), outcrop=cut(s_out["outcrop"]),
               peat_m=cut(s_out["peat_m"]), fertility=cut(s_out["fertility"]))
    for k in DRIVERS:
        if k in v["v"]:
            res["drv_" + k] = cut(VG.grid(v, v["v"][k])).astype(np.float16 if k not in ("dist_sea", "hand") else np.float32)
    np.savez(out_path, **res, t_soil=t_soil, t_veg=t_veg)


def _child(args, q):
    try:
        t0 = time.time()
        run_crop(*args)
        q.put(("ok", time.time() - t0, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6))
    except Exception:
        import traceback
        q.put(("error", traceback.format_exc(), resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6))


def _in_child(args):
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    q = ctx.Queue()
    p = ctx.Process(target=_child, args=(args, q))
    p.start()
    status, res, peak = q.get()
    p.join()
    if status != "ok":
        raise RuntimeError(res)
    return res, peak


# ------------------------------------------------------------------------------------------------ the whole tile
def run(tile_path, box_km=None, name=None, out_dir: Path = OUT, fcfg_path: Path = CONFIG, log=print, keep_work=False):
    """The chain on one tile; writes out/fine/<name>_fine.npz and .json. Returns the json dict."""
    t_all = time.time()
    tile_path = Path(tile_path)
    fcfg = load_cfg(fcfg_path)
    if box_km is None:
        box_km = json.loads(tile_path.with_suffix(".json").read_text())["box_km"]
    name = name or tile_path.stem.replace("L1_", "")
    out_dir = Path(out_dir)
    wdir = out_dir / f"_work_{name}"
    import subprocess
    t0 = time.time()
    # prepare in a child too, so the tile's full arrays never sit beside the crops
    code = ("import sys, json; from pathlib import Path; from sim import tile_chain as T; "
            f"T.prepare(Path({str(tile_path)!r}), {list(box_km)!r}, Path({str(wdir)!r}), T.load_cfg(Path({str(fcfg_path)!r})))")
    pr = subprocess.run([sys.executable, "-c", "import resource; " + code + "; print('PEAK', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6)"],
                        cwd=ROOT, capture_output=True, text=True)
    if pr.returncode:
        raise RuntimeError(pr.stderr)
    peak_prep = float(pr.stdout.strip().split("PEAK")[-1])
    meta = json.loads((wdir / "meta.json").read_text())
    stats = dict(tile=str(tile_path), box_km=list(box_km), name=name, dx=meta["dx"], climate_check=meta["climate_check"],
                 stages={"prepare (climate, water)": dict(seconds=round(time.time() - t0, 1), peak_gb=round(peak_prep, 2))})
    log(f"prepared {name}: {time.time() - t0:.0f} s, peak {peak_prep:.2f} GB")
    parts = []
    for i, cp in enumerate(crops(meta, fcfg)):
        p = wdir / f"crop_{i}.npz"
        sec, peak = _in_child((str(wdir), cp["win"], cp["inner"], str(p), str(fcfg_path)))
        stats["stages"][f"crop {i}"] = dict(seconds=round(sec, 1), peak_gb=round(peak, 2), cells=int(np.prod([cp["win"][1] - cp["win"][0], cp["win"][3] - cp["win"][2]])))
        parts.append((cp, p))
        log(f"  crop {i}: {sec:.0f} s, peak {peak:.2f} GB")
    t0 = time.time()
    br, bc = meta["box_rows"], meta["box_cols"]
    shape = (br[1] - br[0], bc[1] - bc[0])
    res = {}
    for cp, p in parts:
        d = np.load(p)
        r0, r1, c0, c1 = cp["inner"]
        sl = (slice(r0 - br[0], r1 - br[0]), slice(c0 - bc[0], c1 - bc[0]))
        for k in d.files:
            a = d[k]
            if a.ndim >= 2:
                if k not in res:
                    res[k] = np.zeros(a.shape[:-2] + shape, a.dtype)
                res[k][(...,) + sl] = a
            elif k not in res:
                res[k] = a
    wsl = (slice(br[0], br[1]), slice(bc[0], bc[1]))
    for k in ("h", "ocean", "units", "riv_class", "riv_lake", "q"):
        res[k] = np.load(wdir / f"{k}.npy", mmap_mode="r")[wsl].copy()
    dx = meta["dx"]
    res.update(dx=dx, x0=meta["x0"] + bc[0] * dx, z0=meta["z0"] + br[0] * dx)
    for k in ("t_soil", "t_veg"):
        res.pop(k, None)
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{name}_fine.npz"
    np.savez_compressed(path, **res)
    stats["stages"]["stitch and save"] = dict(seconds=round(time.time() - t0, 1))
    stats["areas_km2"] = area_table(res)
    stats["seconds"] = round(time.time() - t_all, 1)
    stats["peak_gb"] = max(s.get("peak_gb", 0) for s in stats["stages"].values())
    stats["land_km2"] = round(float((~res["ocean"]).sum() * dx * dx / 1e6), 2)
    path.with_suffix(".json").write_text(json.dumps(stats, indent=1))
    if not keep_work:
        import shutil
        shutil.rmtree(wdir, ignore_errors=True)
    log(f"wrote {path} in {stats['seconds']:.0f} s, peak {stats['peak_gb']:.2f} GB")
    return stats


def area_table(res) -> dict:
    """km2 of land by plant community and by land capability class."""
    dx = float(res["dx"])
    km2 = dx * dx / 1e6
    land = ~np.asarray(res["ocean"], bool)
    names = [str(n) for n in res["names"]]
    veg = {n: round(float(res["mix"][i][land].astype(np.float64).sum() / 250 * km2), 2) for i, n in enumerate(names)}
    capn = [str(n) for n in res["capability_names"]]
    cap = np.bincount(res["capability"][land], minlength=len(capn)) * km2
    return {"vegetation": {k: v for k, v in sorted(veg.items(), key=lambda kv: -kv[1]) if v > 0.005},
            "capability": {n: round(float(c), 2) for n, c in zip(capn, cap)}}


# ------------------------------------------------------------------------------------------------ the drop report
def point(path, x_km, y_km, top=4) -> dict:
    d = np.load(path)
    dx = float(d["dx"])
    r, c = int((y_km * 1000 - float(d["z0"])) // dx), int((x_km * 1000 - float(d["x0"])) // dx)
    names = [str(n) for n in d["names"]]
    sh = d["mix"][:, r, c] / 250.0
    o = np.argsort(-sh)[:top]
    sn = [str(n) for n in d["soil_names"]]
    ss = d["soil_shares"][:, r, c] / 250.0
    so = np.argsort(-ss)[:3]
    drv = {k[4:]: round(float(d[k][r, c]), 2) for k in d.files if k.startswith("drv_")}
    return {"x_km": x_km, "y_km": y_km, "elevation_m": round(float(d["h"][r, c]), 1), "sea": bool(d["ocean"][r, c]),
            "community_mix": [(names[i], round(float(sh[i]), 2)) for i in o if sh[i] >= 0.02],
            "canopy": round(float(d["canopy"][r, c]), 2), "canopy_height_m": round(float(d["height"][r, c]), 1),
            "soil": {sn[i]: round(float(ss[i]), 2) for i in so if ss[i] >= 0.02}, "soil_depth_m": round(float(d["soil_m"][r, c]), 2),
            "capability": str(d["capability_names"][d["capability"][r, c]]), "drivers": drv}


def main(argv):
    if argv and argv[0] == "point":
        print(json.dumps(point(argv[1], float(argv[2]), float(argv[3])), indent=1))
        return
    box = [float(v) for v in argv[argv.index("--box") + 1].split(",")] if "--box" in argv else None
    name = argv[argv.index("--name") + 1] if "--name" in argv else None
    run(argv[0], box, name, keep_work="--keep" in argv, log=lambda s: print(time.strftime("%H:%M:%S"), s, flush=True))


if __name__ == "__main__":
    main(sys.argv[1:])
