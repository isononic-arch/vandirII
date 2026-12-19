"""Lava ages as a surface on an 8 m tile (PROPOSAL, 19 December 2026; checklist 1.26, interest plan module I).

    python3 -m sim.lava_age TILE.npz [GROUND.npz]   ->  out/southwest/<tile>_lava.npz (+ .json)

GROUND, when given, is a file with a changed `h` on the same grid (the salt-lake step's output); it is worked on in
place of the tile's own ground.

The map's eruption record (`volcanoes` in config/planet.yaml) gives one age per volcano. A real volcano's surface is a
patchwork of flows, young ones lying over old. The rule here (config/southwest.yaml `lava_age`, a proposal):

1. Flows. Each volcano's built pile (sim.tectonics.World, warped as the map is) is seeded with flows, more of them high
   on the pile. Each flow runs down the steepest way on the smoothed ground for a drawn length and width, and gets an age
   drawn in log-age between the volcano's age and end_share of it (the active field runs on to historic flows). Painted
   oldest first, so the youngest flow at each cell is the surface age.
2. Forms. Each flow adds its thickness with steep fronts and margins, levees and a sunk channel in its upper part, and
   a'a rubble or pahoehoe tumuli by slope. Forms are rounded and their roughness fades with age and rain.
3. Gullies. The 8 m pass gullied all ground alike. On each flow only the share d = 1 - exp(-age / tau) of that cut
   detail is kept (tau shorter in wetter ground), over the ground smoothed under it: young flows are smooth and uncut,
   old ones carry the full 8 m gully network. Big valleys, lakes and the shore keep their 8 m form.

Writes h (new ground), age_ka (surface age, NaN off volcanic ground), surface (0 not volcanic, 1 fresh a'a, 2 fresh
pahoehoe, 3 lichen-grey, 4 patchy soil, 5 soiled, 6 deeply weathered), flow_id, thick_m.
"""
from __future__ import annotations

import json
import sys
import zlib
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parent.parent
CFG = ROOT / "config" / "southwest.yaml"
OUT = ROOT / "out" / "southwest"


def load_cfg():
    return yaml.safe_load(CFG.read_text())


def rng_for(*parts):
    return np.random.default_rng(zlib.crc32("/".join(map(str, parts)).encode()))


def piles(box_km, land, dx_out, shape, x0, z0):
    """Each volcano's built height on the tile grid (m), from the map's design at 64 m, warped as the map is."""
    from sim.tectonics import World
    w = World(64, box=box_km)
    lands = {v["name"]: v.get("land") for v in w.cfg.get("volcanoes", [])}
    out = []
    for v in w.vol:
        if v.get("bank") or lands.get(v["name"]) != land:
            continue
        rise = np.zeros((w.ny, w.nx), np.float32)
        rise[v["sl"]] = np.clip(v["rise"], 0, None)
        if rise.max() < 5:
            continue
        # onto the tile grid: tile cell centres in metres
        ys = (z0 + (np.arange(shape[0]) + 0.5) * dx_out - w.z0) / 64.0 - 0.5
        xs = (x0 + (np.arange(shape[1]) + 0.5) * dx_out - w.x0) / 64.0 - 0.5
        YY, XX = np.meshgrid(ys, xs, indexing="ij")
        r = ndi.map_coordinates(rise, [YY, XX], order=1, mode="constant", cval=0.0)
        out.append(dict(name=v["name"], age=v["age"] / 1e6, rise=r.astype(np.float32), top=float(rise.max())))
    return out


def trace(hs, r, c, n_max, dx):
    """Steepest-descent path on smoothed ground from (r, c), at most n_max steps; stops at a pit or the edge."""
    ny, nx = hs.shape
    path = [(r, c)]
    for _ in range(n_max):
        r0, r1, c0, c1 = max(r - 1, 0), min(r + 2, ny), max(c - 1, 0), min(c + 2, nx)
        win = hs[r0:r1, c0:c1]
        k = np.unravel_index(np.argmin(win), win.shape)
        rr, cc = r0 + k[0], c0 + k[1]
        if (rr, cc) == (r, c) or not (0 < rr < ny - 1 and 0 < cc < nx - 1):
            break
        r, c = rr, cc
        path.append((r, c))
    return np.array(path)


def run(tile, ground=None, out=None, cfg=None, log=print):
    cfg = cfg or load_cfg()
    c = cfg["lava_age"]
    t = np.load(tile)
    dx, x0, z0 = int(t["dx"]), int(t["x0"]), int(t["z0"])
    h = (np.load(ground)["h"] if ground else t["h"]).astype(np.float64)
    oc = t["ocean"]
    water = (t["surf"] - t["h"] > 0.05) & ~oc
    if ground:
        g = np.load(ground)
        water = (g["lake"] | g["salt_flat"] | g["basin"]) if "basin" in g else water
    ny, nx = h.shape
    box = ((x0 - 3000) / 1000, (x0 + nx * dx + 3000) / 1000, (z0 - 3000) / 1000, (z0 + ny * dx + 3000) / 1000)
    rain = np.clip(t["rain"].astype(np.float64), 0.05, None)
    land = ~oc

    # ---- 1. flows
    vols = piles(box, "southwest", dx, h.shape, x0, z0)
    allages = [v["age"] for v in vols]
    young = min(allages) if allages else 0
    hs = ndi.gaussian_filter(h, 100.0 / dx)
    age = np.full(h.shape, np.nan, np.float32)
    fid = np.zeros(h.shape, np.int32)
    thick = np.zeros(h.shape, np.float32)
    forms = np.zeros(h.shape, np.float32)
    flows = []
    for v in vols:
        built = (v["rise"] > 5) & land
        if built.sum() == 0:
            continue
        age[built & ~(age < v["age"] * 1e3)] = v["age"] * 1e3        # oldest surface of this pile (ka), youngest volcano wins
        a_hi = v["age"] * 1e3
        a_lo = c["youngest_ka"] if v["age"] < c["active_myr"] else a_hi * c["end_share"]
        km2 = built.sum() * dx * dx / 1e6
        rng = rng_for("lava", v["name"], x0, z0)
        n = int(rng.poisson(c["flows_per_km2"] * km2))
        p = (v["rise"] / max(v["rise"].max(), 1.0)).clip(0, 1) ** c["vent_bias"] * built
        if p.sum() <= 0 or n == 0:
            continue
        starts = rng.choice(h.size, size=n, p=(p / p.sum()).ravel())
        ages = np.exp(rng.uniform(np.log(a_lo), np.log(a_hi), n))
        for s, a in zip(starts, ages):
            flows.append(dict(vol=v["name"], r=int(s // nx), c=int(s % nx), age=float(a), seed=int(rng.integers(1 << 30)),
                              L=float(rng.lognormal(np.log(c["length_km"][0] * 1000), c["length_km"][1])),
                              W=float(rng.lognormal(np.log(c["width_m"][0]), c["width_m"][1])),
                              T=float(rng.lognormal(np.log(c["thick_m"][0]), c["thick_m"][1]))))
    flows.sort(key=lambda f: -f["age"])                               # oldest first
    S = np.degrees(np.arctan(np.hypot(*np.gradient(hs, float(dx)))))
    tan_e = np.tan(np.radians(c["edge_deg"]))
    yy, xx = np.mgrid[:ny, :nx]
    for k, f in enumerate(flows, 1):
        path = trace(hs, f["r"], f["c"], int(f["L"] / dx), dx)
        if len(path) < 5:
            continue
        # footprint: distance to the path, width growing downflow, lobate margin
        pad = int(1.3 * f["W"] / dx) + 4
        r0, r1 = max(path[:, 0].min() - pad, 0), min(path[:, 0].max() + pad, ny)
        c0, c1 = max(path[:, 1].min() - pad, 0), min(path[:, 1].max() + pad, nx)
        sub = np.ones((r1 - r0, c1 - c0), bool)
        sub[path[:, 0] - r0, path[:, 1] - c0] = False
        dist, (ir, ic) = ndi.distance_transform_edt(sub, return_indices=True)
        dist *= dx
        along = np.zeros(sub.shape)
        along[path[:, 0] - r0, path[:, 1] - c0] = np.linspace(0, 1, len(path))
        s_along = along[ir, ic]
        rng = np.random.default_rng(f["seed"])
        ph = rng.uniform(0, 2 * np.pi, 3)
        Y, X = yy[r0:r1, c0:c1] * dx / 1000.0, xx[r0:r1, c0:c1] * dx / 1000.0
        wob = 1 + 0.35 * np.sin(X * 9.1 + Y * 4.3 + ph[0]) * np.sin(Y * 7.7 - X * 3.1 + ph[1]) + 0.15 * np.sin(X * 23 + Y * 19 + ph[2])
        half = 0.5 * f["W"] * (0.45 + 0.75 * np.sqrt(s_along)) * wob
        # rounded snout past the last point
        inside = (dist < half) & land[r0:r1, c0:c1] & ~water[r0:r1, c0:c1]
        if inside.sum() < 10:
            continue
        T = f["T"]
        edge = np.clip((half - dist) * tan_e / T, 0, 1)
        top = T * (3 * edge ** 2 - 2 * edge ** 3)
        lev = s_along < c["levee_share"]
        cw = 0.12 * f["W"]
        levee = np.where(lev & (dist < cw), -0.3 * T * (1 - dist / cw),
                         np.where(lev & (dist < 2.2 * cw), c["levee_m"] * T * np.sin(np.pi * (dist - cw) / (1.2 * cw)), 0.0))
        shape = np.where(inside, top + levee * (edge > 0.5), 0.0)
        a = age[r0:r1, c0:c1]
        newer = inside & ~(a < f["age"])
        a[newer] = f["age"]
        fid[r0:r1, c0:c1][newer] = k
        thick[r0:r1, c0:c1][newer] = T
        fm = forms[r0:r1, c0:c1]
        fm[newer] = shape[newer]                                       # a young flow buries the forms under it
        f["km2"] = float(newer.sum() * dx * dx / 1e6)
    log(f"{len(flows)} flows on {len(vols)} piles; youngest volcano {young * 1e3:.0f} ka")

    # ---- 2. ageing of forms and roughness
    vol = np.isfinite(age)
    A = np.where(vol, age, 1e4).astype(np.float64)
    rr = rain / 0.3
    sig = np.clip(c["soften_m_per_ka"] * 8 * np.sqrt(A) / dx, 0, 6)
    soft = np.zeros_like(forms, dtype=np.float64)
    for s_lo, s_hi in [(0, 0.5), (0.5, 1.5), (1.5, 3), (3, 6.1)]:
        m = (sig >= s_lo) & (sig < s_hi)
        if m.any():
            soft[m] = ndi.gaussian_filter(forms.astype(np.float64), 0.5 * (s_lo + s_hi))[m]
    fade = np.exp(-A / c["rough_tau_ka"] * rr)
    pah = (S < c["pahoehoe_slope_deg"])
    from studies.relief.common import fbm
    X = x0 + (xx + 0.5) * dx
    Y = z0 + (yy + 0.5) * dx
    n_aa = fbm(X, Y, 64.0, 16.0, 1.6, 4101)
    n_tu = np.clip(fbm(X, Y, 80.0, 24.0, 2.0, 4102), 0, None) * 2.0
    rough = np.where(pah, c["tumuli_m"] * n_tu, c["rough_aa_m"] * n_aa) * fade * (fid > 0)

    # ---- 3. gullies kept by age
    base = ndi.gaussian_filter(h, c["base_sigma_m"] / dx)
    detail = h - base
    tau = c["gully_tau_ka_1m"] / rain
    d = np.where(vol, 1 - np.exp(-A / tau), 1.0)
    from studies.southwest.measure import d8_area
    area, _ = d8_area(h, oc, dx)
    keep = (area > c["keep_area_km2"]) | water
    keep = ndi.binary_dilation(keep, iterations=3)
    shore = ndi.distance_transform_edt(~oc) * dx < c["coast_keep_m"]
    d = np.where(keep | shore, 1.0, d)
    d = ndi.gaussian_filter(d, 2.0)
    hn = base + d * detail + np.where(keep | shore, 0.0, soft + rough)
    hn = np.where(oc, h, hn)

    # ---- classes
    cl = np.zeros(h.shape, np.uint8)
    b = c["classes_ka"]
    cl[vol & (A < b[0]) & ~pah] = 1
    cl[vol & (A < b[0]) & pah] = 2
    cl[vol & (A >= b[0]) & (A < b[1])] = 3
    cl[vol & (A >= b[1]) & (A < b[2])] = 4
    cl[vol & (A >= b[2]) & (A < b[3])] = 5
    cl[vol & (A >= b[3])] = 6
    cl[oc] = 0

    name = Path(tile).stem.replace("L1_", "")
    OUT.mkdir(parents=True, exist_ok=True)
    out = Path(out or OUT / f"{name}_lava.npz")
    np.savez_compressed(out, dx=dx, x0=x0, z0=z0, h=hn.astype(np.float32), age_ka=age, surface=cl, flow_id=fid,
                        thick_m=thick, gully_keep=d.astype(np.float32))
    km = lambda m: round(float(m.sum()) * dx * dx / 1e6, 2)
    rep = dict(flows=len(flows), piles=[dict(name=v["name"], age_ka=round(v["age"] * 1e3, 1)) for v in vols],
               class_km2={n: km(cl == i) for i, n in enumerate(["none", "fresh_aa", "fresh_pahoehoe", "lichen", "patchy_soil",
                                                                "soiled", "weathered"])},
               change_m=dict(mean=round(float(np.abs(hn - h)[land].mean()), 2), p99=round(float(np.percentile(np.abs(hn - h)[land], 99)), 1)))
    out.with_suffix(".json").write_text(json.dumps(rep, indent=1))
    log(json.dumps(rep))
    return rep


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    run(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
