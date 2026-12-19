"""A blast a decade or two ago, drawn by rule on the cold island's 64 m region run (PROPOSAL; Nick's thought, not a ruling).

    python3 -m studies.layout.cold_island.blast RUN.npz OUT.npz

What it carves, from config/cold_island.yaml `blast` (README, "A blast a decade or two ago"):
1. a horseshoe crater open to the north, its back wall just south of the old summit, its floor at floor_m falling toward
   the breach (St Helens 1980; Bezymianny 1956);
2. a breach channel down the north flank, fading out at the coast;
3. the slid mass as hummocky ground in a fan at the north foot and out into the sea, building a new point of land
   (Augustine 1883, Ritter 1888);
4. mudflow fills along the largest valleys from the summit, with fresh fans where they meet the sea (Redoubt).
Fifteen years is too young for any of the map's simulated processes, so the forms are drawn by rule, as the brief's
spits and bars are. Everything else in the file is kept; ground the blast changed is marked (`blast_zone`, `blast_kind`:
1 crater, 2 breach, 3 slide, 4 mudflow).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[3]


def load_cfg():
    return yaml.safe_load((ROOT / "config" / "cold_island.yaml").read_text())["blast"]


def carve(d: dict, c: dict) -> dict:
    h = d["h"].astype(np.float64).copy()
    dx = float(d["dx"])
    ocean = d["ocean"].copy()
    ny, nx = h.shape
    land_id = d["land_id"]
    names = [str(n) for n in d["lands"]]
    isl = land_id == names.index("cold_isle")
    hs = np.where(isl & ~ocean, h, -1e9)
    rs, cs = np.unravel_index(np.argmax(hs), h.shape)
    summit = float(h[rs, cs])
    yy, xx = np.mgrid[:ny, :nx]
    b = np.radians(c["bearing_deg"])
    ue, un = np.sin(b), np.cos(b)                                     # unit vector toward the opening (east, north)
    # local coordinates in km: v along the opening (north positive), u across it
    ex, ny_ = (xx - cs) * dx / 1000.0, -(yy - rs) * dx / 1000.0        # east and north of the summit
    v = ex * ue + ny_ * un
    u = ex * un - ny_ * ue
    W, L = c["crater_km"]
    back = c["back_km"]
    vc = (v + back) / L                                               # 0 at the back wall, 1 at the opening
    # a horseshoe: an ellipse whose back is round and whose front is open (straight sides toward the breach)
    ell = (u / (W / 2)) ** 2 + np.clip((0.5 - vc) / 0.5, 0, None) ** 2 <= 1.0
    crater = ell & (vc >= 0) & (vc <= 1)
    floor = c["floor_m"] - c["floor_fall"] * 1000 * np.clip(vc * L, 0, None)
    new = h.copy()
    kind = np.zeros(h.shape, np.uint8)
    m = crater & (h > floor)
    new[m] = floor[m]
    kind[m] = 1
    # the breach channel down the north flank, fading to nothing at the coast
    br = (np.abs(u) <= c["breach_km"] / 2) & (vc > 1) & ~ocean
    if br.any():
        hv = h[br]
        top = float(hv.max()) if hv.size else 0.0
        depth = c["breach_depth_m"] * np.clip(h / max(top, 1.0), 0, 1)
        cut = np.where(br, np.minimum(h, np.maximum(h - depth, 0.5)), h)
        sel = br & (cut < new)
        new[sel] = cut[sel]
        kind[sel & (kind == 0)] = 2
    removed = float(np.clip(h - new, 0, None).sum() * dx * dx)
    # the slid mass: a fan of hummocks at the breach foot, out into the sea
    a = c["avalanche"]
    fv0 = float(v[br].max()) if br.any() else float(v[crater].max())
    foot_v = max(fv0 - 0.6, float(v[crater].max()))
    dv = v - foot_v
    ang = np.degrees(np.arctan2(u, np.maximum(dv, 1e-6)))
    fan = (dv > 0) & (dv <= a["fan_km"][1]) & (np.abs(ang) <= a["fan_deg"] / 2)
    rng = np.random.default_rng(a["seed"])
    k = max(2, int(round(a["hummock_km"] * 1000 / dx)))
    bumps = ndi.gaussian_filter(rng.standard_normal(h.shape), k / 2.0)
    bumps = bumps / (bumps[fan].std() + 1e-9)
    shape_r = np.clip(1 - dv / a["fan_km"][1], 0, 1) * np.clip(1 - np.abs(ang) / (a["fan_deg"] / 2), 0, 1)
    base = shape_r ** 0.7
    hmin, hmax = a["hummock_m"]
    lump = np.clip(bumps, -1.5, 2.5) * (hmax - hmin) / 4.0 + (hmin + hmax) / 2.0
    thick = np.where(fan, base * np.maximum(lump, 2.0), 0.0)
    vol_on = a["share_on_land"] * removed
    if thick.sum() > 0:
        thick *= vol_on / (thick.sum() * dx * dx)
    new = new + thick
    kind[(thick > 1.0) & (kind == 0)] = 3
    # mudflows: the largest valleys from near the summit, traced down the run's own flow paths
    lh = c["lahars"]
    recv = d["recv"].ravel()
    q = d["q"].ravel()
    near = (np.hypot(ex, ny_) <= lh["reach_km"]) & isl & ~crater & ~ocean & (h > lh.get("start_share", 0.55) * summit)   # valley heads high on the cone
    starts = np.flatnonzero(near.ravel())
    paths, used = [], set()
    order = starts[np.argsort(-q[starts])]
    for s0 in order:
        path, i = [], int(s0)
        for _ in range(4000):
            if i < 0 or ocean.ravel()[i]:
                break
            path.append(i)
            j = int(recv[i])
            if j == i:
                break
            i = j
        if len(path) < 5:
            continue
        mouth = path[-1]
        if any(np.hypot((mouth % nx) - (m2 % nx), (mouth // nx) - (m2 // nx)) * dx < 800 for m2 in used):
            continue
        used.add(mouth)
        paths.append(path)
        if len(paths) >= lh["count"]:
            break
    flat = new.ravel()                                                # views: changes land in new and kind
    kflat = kind.ravel()
    wid = int(round(lh.get("fill_width_m", dx) / dx / 2))              # the fill's half-width in cells (0 on 64 m cells)
    for path in paths:
        idx = np.array(path)
        if wid > 0:                                                   # as wide as on the 64 m design, whatever the cell size
            mk = np.zeros(h.size, bool)
            mk[idx] = True
            mk = ndi.binary_dilation(mk.reshape(h.shape), iterations=wid).ravel() & ~ocean.ravel()
            idx = np.flatnonzero(mk)
        flat[idx] += lh["fill_m"]
        kflat[idx[kflat[idx] == 0]] = 4
        r, cc = divmod(int(idx[-1]), nx)
        fan2 = np.hypot(xx - cc, yy - r) * dx / 1000.0 <= lh["fan_km"]
        add = np.where(fan2, lh["fan_m"] * (1 - np.hypot(xx - cc, yy - r) * dx / 1000.0 / lh["fan_km"]), 0)
        new += add * (h > -15)
        kind[(add > 0.5) & (h > -15) & (kind == 0)] = 4
    out = dict(d)
    out["h"] = new.astype(np.float32)
    out["surf"] = np.maximum(d["surf"], out["h"])
    out["ocean"] = ocean & (out["h"] < 0)
    out["blast_zone"] = kind > 0
    out["blast_kind"] = kind
    rep = dict(old_summit_m=round(summit), new_summit_m=round(float(out["h"][isl].max())),
               crater_cells=int((kind == 1).sum()), crater_floor_m=[round(float(new[kind == 1].min())), round(float(new[kind == 1].max()))] if (kind == 1).any() else None,
               removed_km3=round(removed / 1e9, 4), slide_on_land_km3=round(vol_on / 1e9, 4),
               new_land_km2=round(float(((~out["ocean"]) & ocean).sum() * dx * dx / 1e6), 3),
               land_km2_before=round(float((~ocean & isl).sum() * dx * dx / 1e6), 2),
               land_km2_after=round(float((~out["ocean"] & (isl | ((~out["ocean"]) & ocean))).sum() * dx * dx / 1e6), 2),
               lahar_valleys=len(paths))
    return out, rep


def main(argv):
    src, dst = Path(argv[0]), Path(argv[1])
    d = dict(np.load(src))
    out, rep = carve(d, load_cfg())
    np.savez_compressed(dst, **out)
    dst.with_suffix(".json").write_text(json.dumps(rep, indent=1))
    print(json.dumps(rep))


if __name__ == "__main__":
    main(sys.argv[1:])
