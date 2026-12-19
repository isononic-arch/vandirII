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
    """Grike lines of one joint set: zero lines of gradient noise stretched along the strike, so they run roughly
    parallel, wander, end and branch as real joint sets do. Returns the distance (m) to the nearest line."""
    from studies.relief.common import gradient_noise
    th = np.radians(strike_deg)
    u = X * np.cos(th) - Y * np.sin(th)                              # across the strike
    v = X * np.sin(th) + Y * np.cos(th)                              # along it
    wl = 2.0 * 0.5 * (spacing[0] + spacing[1])                        # two zero lines per wavelength
    n = gradient_noise(u, v * 0.22, wl, salt) + 0.35 * gradient_noise(u, v * 0.4, wl * 0.5, salt + 17)
    g = np.hypot(*np.gradient(n)) + 1e-9                              # first-order distance to the zero line
    return np.abs(n) / g * (X[0, 1] - X[0, 0])


def stamp_1m(x0, z0, size_m, depth_m, spacing_m, cfg, salt=11):
    """A pinnacle field at 1 m (for the block writer and for pictures): the 8 m joint sets plus a finer set inside the
    blocks (spacing_m), grikes 1 to 3 m wide cut depth_m deep, blades sharpened to knife edges along the fine joints,
    small solution flutes on the spire flanks. Returns heights relative to the spire tops (0 at the highest)."""
    from studies.relief.common import fbm
    n = int(size_m)
    yy, xx = np.mgrid[:n, :n].astype(np.float64)
    X, Y = x0 + xx + 0.5, z0 + yy + 0.5
    st = cfg["strike_deg"]
    d1 = joints(X, Y, st, cfg["spacing_m"], 301)
    d2 = joints(X, Y, st + cfg["set_angle_deg"], cfg["spacing_m"], 302)
    d3 = joints(X, Y, st + 12, (spacing_m * 0.8, spacing_m * 1.2), 303 + salt)          # fine set, nearly along the first
    d4 = joints(X, Y, st + cfg["set_angle_deg"] - 8, (spacing_m * 1.2, spacing_m * 2.0), 304 + salt)
    big = np.minimum(d1, d2)
    fine = np.minimum(d3, d4)
    var = np.clip(0.55 + 0.3 * fbm(X, Y, 120.0, 10.0, 2.0, 305 + salt), 0.15, 1.0)    # blocks stand to different heights
    top = depth_m * var
    blade = np.clip(fine / (0.5 * spacing_m), 0, 1) ** 0.8                              # knife edges between fine joints
    z = top * blade
    z = np.where(big < np.clip(1.0 + 0.8 * var, 1.0, 2.5), -0.1 * depth_m, z)            # main grikes: deep slots
    z = np.where(fine < 0.7, z - 0.6 * top, z)                                         # fine grikes
    z += 0.35 * fbm(X, Y, 4.0, 1.0, 1.5, 306 + salt) * np.clip(z / depth_m, 0, 1)       # flutes and rough tops
    return z - z.max()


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
    d1 = joints(X, Y, c["strike_deg"], c["spacing_m"], 301)
    d2 = joints(X, Y, c["strike_deg"] + c["set_angle_deg"], c["spacing_m"], 302)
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
