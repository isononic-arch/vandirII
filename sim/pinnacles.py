"""Tropical pinnacle karst on an 8 m tile (PROPOSAL, 19 December 2026; checklist 2.41, Nick's substitute for rock towers).

    python3 -m sim.pinnacles TILE.npz   ->  out/southwest/<tile>_karst.npz (+ .json)

Hot, wet limestone dissolves fastest along its joints: two sets of fractures widen into slots (grikes) tens of metres
deep, and the blocks between are sharpened into blades and spires (Gunung Mulu's pinnacles, Madagascar's tsingy). Water
goes underground, so the field has no surface streams; closed hollows (dolines, cockpits) pock it.

At 8 m the grikes are one cell wide and the spires one to a few cells: this is the 8 m expression and a mask for the
1 m stamps of a later level. Depth grows with rain and warmth (`pinnacles` in config/southwest.yaml); joints are
position-keyed lines on the world grid, so tiles agree.

Writes h, karst (0 to 1 strength), grike_m (depth cut).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parent.parent
CFG = ROOT / "config" / "southwest.yaml"
OUT = ROOT / "out" / "southwest"


def ramp(x, a, b):
    return np.clip((x - a) / (b - a), 0, 1)


def joints(X, Y, strike_deg, spacing, salt):
    """Distance (m) to the nearest joint of a straight set striking at strike_deg (a compass bearing): parallel straight
    planes, spacing varying between the two values from joint to joint (each joint's position jittered by a hash of its
    index), so the plan is a ragged grid of straight corridors, as at Bemaraha and Mulu."""
    th = np.radians(strike_deg)
    u = X * np.cos(th) - Y * np.sin(th)                              # across the strike (x east, y south)
    s0, s1 = spacing
    s = 0.5 * (s0 + s1)
    k = np.floor(u / s)
    jit = ((np.sin(k * 12.9898 + salt * 78.233) * 43758.5453) % 1.0 - 0.5) * (s1 - s0) * 0.8
    centre = (k + 0.5) * s + jit
    d = np.abs(u - centre)
    return np.minimum(d, np.abs(u - ((k + 1.5) * s + ((np.sin((k + 1) * 12.9898 + salt * 78.233) * 43758.5453) % 1.0 - 0.5) * (s1 - s0) * 0.8)))


def map_joint_azimuths():
    """The map's own two joint sets (config/planet.yaml rock.joints.azimuths_deg, as the rock-fabric session reads them)."""
    from sim.tectonics import load_config
    j = load_config()["rock"].get("joints") or {}
    az = j.get("azimuths_deg") or [35, 110]
    return float(az[0]), float(az[1])


def _hash(*k):
    """0..1 per integer key (arrays), the same everywhere so stamps agree across tiles."""
    v = np.zeros(np.broadcast(*k).shape) if len(k) > 1 else np.zeros(np.shape(k[0]))
    for i, x in enumerate(k):
        v = v + np.asarray(x, np.float64) * (12.9898 + 41.27 * i)
    return (np.sin(v) * 43758.5453) % 1.0


def joint_set(X, Y, az_deg, spacing_m, keep, salt, width, seg_m=None, seg_keep=1.0, turn_deg=0.0, bend_m=0.0, bend_scale_m=250.0):
    """One set of straight joints opened into corridors. Joints sit in bins spacing_m apart across the strike; a bin
    holds a joint with probability keep, at a random place in it, so the gaps between joints vary several-fold. Each
    joint has its own half-width (lognormal: width = (median, log-sd, min, max)) and its own small turn. With seg_m, a
    joint runs in segments of about that length and each segment is open with probability seg_keep: it starts and stops.
    Returns (distance to the open wall, m: negative inside a corridor; the along-strike coordinate; joint ids)."""
    best = np.full(X.shape, np.inf)
    along = np.zeros(X.shape)
    jid = np.zeros(X.shape, np.int64)
    th0 = np.radians(az_deg)
    u0 = X * np.cos(th0) - Y * np.sin(th0)                        # across the strike (x east, y south)
    v0 = X * np.sin(th0) + Y * np.cos(th0)                        # along it
    if bend_m:                                                    # the whole set curves together (neighbours stay apart): a
        from studies.relief.common import fbm                     # ... bend of bend_m over bend_scale_m along the strike
        u0 = u0 + bend_m * fbm(v0, 0.15 * u0, bend_scale_m * 2, bend_scale_m * 0.5, 2.0, 900 + salt)
    k0 = np.floor(u0 / spacing_m).astype(np.int64)
    for dk in (-2, -1, 0, 1, 2):
        k = k0 + dk
        on = _hash(k, salt) < keep
        centre = (k + 0.15 + 0.7 * _hash(k, salt + 2)) * spacing_m
        z = np.sqrt(-2 * np.log(np.maximum(_hash(k, salt + 3), 1e-6))) * np.cos(2 * np.pi * _hash(k, salt + 4))   # normal
        w = np.clip(np.exp(np.log(width[0]) + width[1] * z), width[2], width[3])
        u = u0
        if seg_m:                                                 # segments, each open or shut and turned a little about
            ph = _hash(k, salt + 5) * seg_m                       # ... its own middle
            sk = np.floor((v0 + ph) / seg_m)
            on = on & (_hash(k * 7919 + sk, salt + 6) < seg_keep)
            loc = (v0 + ph) - (sk + 0.5) * seg_m
            u = u0 + np.tan(np.radians(turn_deg) * (2 * _hash(k * 7919 + sk, salt + 7) - 1)) * loc
        d = np.where(on, np.abs(u - centre) - w, np.inf)
        better = d < best
        best = np.where(better, d, best)
        along = np.where(better, v0, along)
        jid = np.where(better, k, jid)
    return best, along, jid


def stamp_1m(x0, z0, size_m, depth_m, spacing_m, cfg, salt=11, pad_m=48):
    """See _stamp. Worked on a pad_m margin and cropped, so a stamp depends only on world position: blocks and tiles
    stamped separately agree where they meet (the knife edges and block splits look up to about 40 m around)."""
    p = int(pad_m)
    z = _stamp(x0 - p, z0 - p, int(size_m) + 2 * p, depth_m, spacing_m, cfg, salt)
    return z[p:p + int(size_m), p:p + int(size_m)]


def _stamp(x0, z0, size_m, depth_m, spacing_m, cfg, salt=11):
    """A pinnacle field at 1 m (for the block writer and for pictures), round 4 after the lead's review (not a street
    grid): one dominant set of long straight joints on the map's first azimuth, gaps between them varying several-fold;
    a weaker cross set 60 to 80 degrees off it whose joints start and stop; corridors from 1 m slots to 15 m canyons
    (the wide ones floored with soil and forest); between them knife-edged blades broken into spires whose tops differ
    by 10 to 20 m from their neighbours, sides fluted by rain (rillenkarren). Tsingy de Bemaraha, Mulu's Pinnacles,
    the Shilin. Returns heights relative to the plateau top (0)."""
    from studies.relief.common import fbm
    cfg = cfg or {}
    sc = cfg.get("stamp") or cfg.get("pinnacles", {}).get("stamp", {})
    n = int(size_m)
    yy, xx = np.mgrid[:n, :n].astype(np.float64)
    X, Y = x0 + xx + 0.5, z0 + yy + 0.5
    a1, _ = map_joint_azimuths()
    cross = a1 + sc.get("cross_deg", 70.0)
    # the main set's joints are dense in places and sparse in others (keep varies over 60 m), so blades stand 3 to 30 m apart
    dens = np.clip(0.6 + 0.6 * fbm(X, Y, 120.0, 30.0, 2.0, 309 + salt), 0.35, 0.95)
    # round 5: the long set bends 10 to 20 degrees over about 100 m and its joints die out after 60 to 200 m
    d1, v1, j1 = joint_set(X, Y, a1, spacing_m * 0.7, dens, 301 + salt, (1.2, 0.9, 0.5, 7.5),
                           seg_m=sc.get("main_seg_m", 140.0), seg_keep=0.8, bend_m=sc.get("bend_m", 14.0))
    d2, v2, j2 = joint_set(X, Y, cross, spacing_m * 3.0, 0.5, 401 + salt, (0.6, 0.6, 0.4, 3.0),
                           seg_m=spacing_m * 2.5, seg_keep=0.35, turn_deg=8.0, bend_m=sc.get("bend_m", 14.0) * 0.5)
    # flutes: the walls wander along the strike, so the sides read as vertical grooves (2 to 3 m apart at 1 m blocks)
    d1 = d1 + 0.4 * np.sin(2 * np.pi * v1 / 2.6 + 3 * _hash(j1, 9)) * (d1 > -0.5)
    wall = np.minimum(d1, d2)                                      # metres from the nearest open corridor wall
    d1c = np.clip(d1, 0.0, 30.0)
    # spires: each blade (between two main joints) broken along its length into spires 8 to 30 m long, each with its
    # own top, 0 to 18 m below the plateau (neighbours differ by 10 to 20 m)
    sp_len = 8.0 + 22.0 * _hash(j1, 11 + salt)
    sp = np.floor(v1 / sp_len + _hash(j1, 12))
    top = -sc.get("top_spread_m", 18.0) * _hash(j1 * 104729 + sp.astype(np.int64), 13 + salt) ** 0.8
    top = top - 0.06 * depth_m * np.clip(fbm(X, Y, 150.0, 20.0, 2.0, 306 + salt) + 0.5, 0, 1.5)
    notch = np.abs(((v1 / sp_len + _hash(j1, 12)) % 1.0) - 0.5) * 2 * sp_len / 2          # m from the spire's middle
    # knife edges: the sides fall steeply (about 70 degrees) from the crest to the corridor wall
    tan_side = sc.get("side_tan", 2.7)
    # knife edges across the main set: the crest runs midway between two main joints (each blade's own half-width)
    # round 5: no flat tops. Each block rises from its walls (main and cross joints) to a ridge or a point at its middle
    wc = ndi.distance_transform_edt(wall > 0)                    # m to the nearest open corridor, any direction
    big = ndi.maximum_filter(wc, size=21) > sc.get("split_over_m", 10.0)
    if big.any():                                                 # round 6: a block too broad (joints sparse there) is split
        d3, _, _ = joint_set(X, Y, a1 + 40.0, spacing_m * 1.2, 0.8, 501 + salt, (0.6, 0.5, 0.4, 2.0),   # by a finer set,
                             seg_m=spacing_m * 4, seg_keep=0.7, bend_m=sc.get("bend_m", 14.0) * 0.5)    # no lone pyramid
        wall = np.where(big, np.minimum(wall, d3), wall)
        wc = ndi.distance_transform_edt(wall > 0)
    crest = np.maximum(ndi.maximum_filter(wc, size=int(sc.get("crest_window_m", 41))), 1.0)
    fall = sc.get("fall_share", 0.6) * depth_m * np.clip((crest - wc) / crest, 0, 1) ** 0.7   # ridge or point at the middle,
    z = top - fall - 3 * tan_side * np.clip(notch - 0.5 * sp_len + 1.5, 0, None)          # ... then a cliff at the wall
    floor = -depth_m * np.clip(0.85 + 0.15 * fbm(X, Y, 30.0, 4.0, 2.0, 307 + salt), 0.7, 1.0)
    z = np.maximum(z, floor)
    rubble = 0.9 * np.abs(fbm(X, Y, 6.0, 1.5, 2.0, 310 + salt))                       # fallen blocks on the floors
    z = np.where(wall < 0, floor + rubble + 0.5 * np.clip(-wall - 2.0, 0, None) / 5.0, z)   # corridor floors; wide ones soil-floored
    return z


def run(tile, out=None, cfg=None, log=print):
    from sim.tectonics import load_config
    cfg = cfg or yaml.safe_load(CFG.read_text())
    c = cfg["pinnacles"]
    t = np.load(tile)
    dx, x0, z0 = int(t["dx"]), int(t["x0"]), int(t["z0"])
    h = t["h"].astype(np.float64)
    oc = t["ocean"]
    names = list(load_config()["rock"]["units"])
    lime = (t["units"] == names.index("limestone")) & ~oc
    ny, nx = h.shape
    yy, xx = np.mgrid[:ny, :nx]
    X = x0 + (xx + 0.5) * dx
    Y = z0 + (yy + 0.5) * dx
    S = np.degrees(np.arctan(np.hypot(*np.gradient(ndi.gaussian_filter(h, 2), float(dx)))))
    edge = ramp(ndi.distance_transform_edt(lime) * dx, 0, c["edge_km"] * 1000)
    # bare, well-drained limestone well above the water table: high above the nearest valley floor or the sea
    base = ndi.grey_erosion(h, size=int(c["base_km"] * 1000 / dx) | 1)
    above = ramp(h - np.maximum(base, 0), *c["above_m"])
    k = (ramp(t["rain"], *c["rain_m"]) * ramp(t["temp"], *c["temp_c"]) * edge * above * (S < c["slope_max_deg"])).astype(np.float64)
    k = ndi.gaussian_filter(k, 3)
    w = c["grike_m"]
    a1, a2 = map_joint_azimuths()                                     # the map's own joint sets
    d1 = joints(X, Y, a1, c["spacing_m"], 301)
    d2 = joints(X, Y, a2, c["spacing_m"], 302)
    g = np.maximum(np.exp(-(d1 / w) ** 2), np.exp(-(d2 / w) ** 2))
    # blocks between joints are sharpened toward their middle: spire tops highest at the block centre
    from studies.relief.common import fbm
    blk = np.minimum(d1, d2)
    spire = np.clip(blk / (0.5 * c["spacing_m"][0]), 0, 1) ** 0.6
    blockvar = np.clip(0.5 + 0.35 * fbm(X, Y, 200.0, 25.0, 2.0, 303), 0, 1)   # blocks stand to different heights
    D = (c["depth_m"][0] + (c["depth_m"][1] - c["depth_m"][0]) * k) * k
    cut = D * (0.15 + 0.85 * (1 - spire) * (0.7 + 0.3 * blockvar)) + D * 0.4 * g
    cut = np.where(k > 0.02, cut, 0.0)
    # dolines
    rng = np.random.default_rng(int(abs(x0 * 31 + z0)) % (1 << 30))
    area = k.sum() * dx * dx / 1e6
    n = rng.poisson(c["dolines_per_km2"] * area)
    p = (k / k.sum()).ravel() if k.sum() > 0 else None
    dol = np.zeros_like(h)
    if n and p is not None:
        for i in rng.choice(h.size, n, p=p):
            r, cc = divmod(i, nx)
            R = rng.uniform(*c["doline_m"]) / 2 / dx
            rr = np.hypot(yy[max(r - int(R) - 2, 0):r + int(R) + 3, max(cc - int(R) - 2, 0):cc + int(R) + 3] - r,
                          xx[max(r - int(R) - 2, 0):r + int(R) + 3, max(cc - int(R) - 2, 0):cc + int(R) + 3] - cc)
            sub = dol[max(r - int(R) - 2, 0):r + int(R) + 3, max(cc - int(R) - 2, 0):cc + int(R) + 3]
            np.maximum(sub, c["doline_depth_share"] * 2 * R * dx * np.clip(1 - (rr / R) ** 2, 0, 1), out=sub)
    hn = h - cut - dol * k
    name = Path(tile).stem.replace("L1_", "")
    OUT.mkdir(parents=True, exist_ok=True)
    out = Path(out or OUT / f"{name}_karst.npz")
    # for the block writer: a pinnacle-field class with the spire height and the spacing the 1 m stamp should use
    field = (k > c["field_min"]) & lime
    spire_h = np.where(field, D, 0.0).astype(np.float32)               # m, top of spire above the grike floors
    spacing = np.where(field, c["fine_spacing_m"][0] + (c["fine_spacing_m"][1] - c["fine_spacing_m"][0]) * (1 - k), 0.0).astype(np.float32)
    np.savez_compressed(out, dx=dx, x0=x0, z0=z0, h=hn.astype(np.float32), karst=k.astype(np.float32), grike_m=cut.astype(np.float32),
                        pinnacle_field=field, spire_h_m=spire_h, spire_spacing_m=spacing)
    rep = dict(field_km2=round(float(field.sum()) * dx * dx / 1e6, 1),
               spire_h_m=[round(float(np.percentile(spire_h[field], q)), 1) for q in (10, 50, 90)] if field.any() else [],
               limestone_km2=round(float(lime.sum()) * dx * dx / 1e6, 1), pinnacle_km2=round(float((k > 0.5).sum()) * dx * dx / 1e6, 2),
               depth_mean_m=round(float(cut[k > 0.5].mean()), 1) if (k > 0.5).any() else 0, dolines=int(n))
    out.with_suffix(".json").write_text(json.dumps(rep, indent=1))
    log(json.dumps(rep))
    # the finished tile for the tile chain: the regional tile with the karst ground (the regional tile is not changed)
    full = dict(t)
    full["h"] = hn.astype(np.float32)
    # the 1 m stamp's inputs for the block writer (round 6): where, how deep, how far apart, on which bearing. The writer
    # calls stamp_1m(x0_m, z0_m, size_m, pin_depth_m, pin_spacing_m, cfg) for each block of pinnacle ground, with world
    # metres, so stamps of neighbouring blocks and tiles agree; heights it returns are relative to this tile's h.
    a1, a2 = map_joint_azimuths()
    full["pin_field"] = field                                         # bool: pinnacle ground
    full["pin_depth_m"] = spire_h.astype(np.float32)                  # spire height above the corridor floors (m)
    full["pin_spacing_m"] = spacing.astype(np.float32)                # the main joint set's bin spacing (m)
    full["pin_bearing_deg"] = np.float32(a1)                          # the main set's strike (compass), map rock.joints
    full["pin_cross_deg"] = np.float32(a1 + float((c.get("stamp") or {}).get("cross_deg", 70.0)))
    wet = t["surf"] > t["h"] + 0.05                                   # water stays where it was; grikes and dolines stay dry
    full["surf"] = np.where(wet, np.maximum(t["surf"], full["h"]), full["h"]).astype(np.float32)
    ft = Path(tile).with_name(f"L1_{name}_karst.npz")
    np.savez_compressed(ft, **full)
    if Path(tile).with_suffix(".json").exists():
        ft.with_suffix(".json").write_text(Path(tile).with_suffix(".json").read_text())
    return rep


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    run(sys.argv[1])
