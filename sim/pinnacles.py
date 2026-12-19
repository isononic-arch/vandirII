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


def stamp_1m(x0, z0, size_m, depth_m, spacing_m, cfg, salt=11):
    """A pinnacle field at 1 m (for the block writer and for pictures): two straight joint sets on the map's azimuths plus
    a third, finer set, widened into straight corridors 1 to 3 m wide; between them blade-shaped fins sharpened along the
    finer set, their tops near a common level (the old plateau surface, Bemaraha's), sides fluted by rain (rillenkarren).
    Returns heights relative to the plateau top (0)."""
    from studies.relief.common import fbm
    n = int(size_m)
    yy, xx = np.mgrid[:n, :n].astype(np.float64)
    X, Y = x0 + xx + 0.5, z0 + yy + 0.5
    a1, a2 = map_joint_azimuths()
    d1 = joints(X, Y, a1, (spacing_m * 1.6, spacing_m * 3.0), 301)                  # main corridors
    d2 = joints(X, Y, a2, (spacing_m * 2.0, spacing_m * 4.0), 302)
    d3 = joints(X, Y, a1 + 4, (spacing_m * 0.8, spacing_m * 2.4), 303 + salt)      # the finer set the blades follow
    gate = fbm(X, Y, 40.0, 8.0, 2.0, 308 + salt) > -0.1                              # fine joints run a few tens of metres, then die
    wid = 0.8 + 0.7 * np.clip(fbm(X, Y, 60.0, 8.0, 2.0, 305 + salt) + 0.5, 0, 1.5)    # corridor half-width 0.8 to 1.9 m
    corridor = (d1 < wid) | (d2 < wid * 0.8)
    blade = np.clip(d3 / (0.5 * spacing_m * 0.7), 0, 1) ** 0.6                      # knife edges along the fine set
    top = -0.08 * depth_m * np.clip(fbm(X, Y, 150.0, 20.0, 2.0, 306 + salt) + 0.5, 0, 1.5)   # tops near a common level
    z = top - depth_m * 0.35 * (1 - blade) * gate                                   # slots between blades, shallower, patchy
    z = np.where(corridor, -depth_m * (0.9 + 0.1 * fbm(X, Y, 30.0, 4.0, 2.0, 307 + salt)), z)
    flutes = 0.25 * np.abs(np.sin(xx * 1.3 + yy * 0.2)) * (z < top - 0.3)            # rain flutes down the sides
    return z - flutes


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
