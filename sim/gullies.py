"""Gullies by drainage on the finished lava ground (South-west, 8 m only; PROPOSAL, round 5 after the lead's review).

Every gully starts at a head, where enough ground drains to it, and runs on downslope until it joins another or reaches
the sea or a lake: it is the drainage network itself (D8 on the ground plus a little noise, so paths meander), never a
line drawn on the map. Depth grows with the area drained and with the age of the lava it cuts (young lava is too
permeable to carry runoff). Targets, measured on 1 km transects across the dip at 31 to 56 m native (terrarium):
Haleakala's dry south-west flank, gullies 152 m apart, median 3.7 m deep, p90 12.6, 4.9 per km; Kohala's west 148 m,
3.5 m, 16.5, 4.9 per km; Mauna Kea's west 224 m, 3.4 m, 9.7, 2.7 per km.

    python3 -m sim.gullies NAME         (rewrites out/southwest/NAME_lava.npz h; keeps the ground before as h_pre_gullies)

Settings: `gullies` in config/southwest.yaml.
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


def carve(h, age_ka, sea, water, dx, c, x0=0, z0=0):
    """Returns (cut m, channel mask, drained area km2)."""
    from studies.relief.common import fbm
    from studies.southwest.measure import d8_area
    ny, nx = h.shape
    yy, xx = np.mgrid[:ny, :nx]
    X, Y = x0 + (xx + 0.5) * dx, z0 + (yy + 0.5) * dx
    hr = ndi.gaussian_filter(h, c["route_smooth_m"] / dx) + c["route_noise_m"] * fbm(X, Y, c["route_noise_scale_m"][1],
                                                                                    c["route_noise_scale_m"][0], 2.0, 8101)
    stop = sea | water
    if c.get("router", "d8") == "mfd":                               # round 5b: flow split among all lower neighbours by
        from sim.fabric import mfd_area                              # slope^p (Freeman 1991): paths follow the true fall line,
        from studies.relief.common import pflood                     # no grid-aligned runs with 45 and 90 degree jogs
        edge = stop.copy()
        edge[0], edge[-1], edge[:, 0], edge[:, -1] = True, True, True, True
        hz = pflood(hr, edge, dx, 1e-4)
        area = mfd_area(hz, float(dx), int(c["mfd_iters"]), p=c["mfd_p"], stop=stop) / 1e6
    else:
        area, _ = d8_area(hr, stop, dx)
    A = np.where(np.isfinite(age_ka), age_ka, 1e4)
    agef = 1 - np.exp(-A / c["tau_ka"])
    ch = (area >= c["head_km2"]) & ~sea & ~water
    r = area / c["head_km2"]
    if c.get("single_path"):                                         # round 6: one path per gully, joining only downslope
        return carve_paths(h, hr, area, agef, sea, water, dx, c)
    grow = np.clip((r - 0.5) / 0.5, 0, 1) ** 2 if c.get("router", "d8") == "mfd" else ch.astype(float)   # heads fade in
    D = np.where(~sea & ~water, c["depth_m"] * grow * np.clip(r, 1, None) ** c["area_exp"] * agef, 0.0)
    D = np.minimum(D, c["depth_max_m"])
    k = int(np.ceil(c["depth_max_m"] / np.tan(np.radians(c["wall_deg"])) / dx))
    yy_, xx_ = np.mgrid[-k:k + 1, -k:k + 1]
    cone_ = -np.hypot(yy_, xx_) * dx * np.tan(np.radians(c["wall_deg"]))       # V sides: the deepest line within reach
    cut = np.clip(ndi.grey_dilation(D, structure=cone_, size=cone_.shape), 0, None)
    cut = ndi.gaussian_filter(cut, c["round_m"] / dx)
    cut = np.where(sea | water, 0.0, cut)
    return cut, ch, area


def carve_paths(h, hr, area, agef, sea, water, dx, c):
    """The lead's review of round 5: split-flow routing finds where water goes (the drained area and the heads), but
    each gully is carved along ONE path: from its head it walks down the fall line of the routing ground (continuous
    direction, sim.lobes.walk) until it meets a gully already laid (a junction) or the sea or a lake. Paths never
    split downslope, so the net is side-by-side gullies joining only downslope, not a braid. Depth from the drained
    area at each cell; where the 8 m pass already cut a ravine, only the depth beyond that cut is added."""
    from sim.lobes import walk
    from studies.southwest.measure import incision
    ny, nx = h.shape
    rng = np.random.default_rng(int(c.get("seed", 8121)))
    head = (area >= c["head_km2"]) & (area < c["head_km2"] * c.get("head_band", 1.6)) & ~sea & ~water
    # heads at least head_gap_m apart, high ones first
    cand = np.flatnonzero(head.ravel())
    cand = cand[np.argsort(-hr.ravel()[cand])]
    gap = max(1, int(c.get("head_gap_m", 60) / dx))
    taken = np.zeros((ny // gap + 1, nx // gap + 1), bool)
    heads = []
    for i in cand:
        r_, c_ = divmod(int(i), nx)
        if not taken[r_ // gap, c_ // gap]:
            taken[r_ // gap, c_ // gap] = True
            heads.append((r_, c_))
    stop = sea | water
    occ = stop.copy()                                                # the walk ends on water or on a gully already laid
    D = np.zeros(h.shape)
    for r_, c_ in heads:
        p = walk(hr, r_, c_, int(c.get("max_len_m", 20000) / dx), rng, c.get("inertia", 0.5), c.get("wobble_deg", 3.0),
                 stop=occ)
        for k, (pr, pc) in enumerate(p):
            if stop[pr, pc]:
                break
            if occ[pr, pc] and k > 0 and k == len(p) - 1:            # the last step: joined a gully already laid
                break
            d = c["depth_m"] * np.clip(area[pr, pc] / c["head_km2"], 1, None) ** c["area_exp"] * agef[pr, pc]
            D[pr, pc] = max(D[pr, pc], d)
        n = min(k + 1, len(p)) if len(p) else 0
        if n:
            q = p[:n]
            occ[q[:, 0], q[:, 1]] = True
            # mark the cells beside the path too, so a later gully joins instead of running alongside one cell apart
            occ[np.clip(q[:, 0] + 1, 0, ny - 1), q[:, 1]] = True
            occ[q[:, 0], np.clip(q[:, 1] + 1, 0, nx - 1)] = True
    D = np.minimum(D, c["depth_max_m"])
    have = incision(h, dx)                                           # what the 8 m pass already cut
    D = np.where(D > 0, np.clip(D - c.get("existing_share", 1.0) * have, 0, None), 0.0)
    k = int(np.ceil(c["depth_max_m"] / np.tan(np.radians(c["wall_deg"])) / dx))
    yy_, xx_ = np.mgrid[-k:k + 1, -k:k + 1]
    cone_ = -np.hypot(yy_, xx_) * dx * np.tan(np.radians(c["wall_deg"]))
    cut = np.clip(ndi.grey_dilation(D, structure=cone_, size=cone_.shape), 0, None)
    cut = ndi.gaussian_filter(cut, c["round_m"] / dx)
    cut = np.where(stop, 0.0, cut)
    return cut, D > 0, area


def run(name, cfg=None, log=print):
    cfg = cfg or yaml.safe_load(CFG.read_text())
    c = cfg["gullies"]
    t = np.load(ROOT / "out" / "region" / f"L1_{name}.npz")
    lv = dict(np.load(OUT / f"{name}_lava.npz"))
    lk = np.load(OUT / f"{name}_lakes.npz")
    dx, x0, z0 = int(lv["dx"]), int(lv["x0"]), int(lv["z0"])
    h = lv.get("h_pre_gullies", lv["h"]).astype(np.float64)
    water = lk["lake"] | lk["basin"] | lk["salt_flat"]
    cone = lv["cone"]
    cut, ch, area = carve(h, lv["age_ka"].astype(np.float64), t["ocean"], water | cone, dx, c, x0, z0)
    lv["h_pre_gullies"] = h.astype(np.float32)
    lv["h"] = (h - cut).astype(np.float32)
    lv["gully_m"] = cut.astype(np.float32)
    np.savez_compressed(OUT / f"{name}_lava.npz", **lv)
    land = ~t["ocean"]
    rep = dict(channel_km=round(float(ch.sum()) * dx / 1000), channel_km_per_km2=round(float(ch.sum() * dx / 1000 / (land.sum() * dx * dx / 1e6)), 2),
               cut_mean_m=round(float(cut[land].mean()), 2), cut_p99_m=round(float(np.percentile(cut[land], 99)), 1))
    log("gullies: " + json.dumps(rep))
    return rep


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    run(sys.argv[1])
