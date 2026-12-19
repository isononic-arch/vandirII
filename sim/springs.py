"""Springs and oases on South-west's dry flank (PROPOSAL, 19 December 2026; checklist 2.81).

    python3 -m sim.springs out/region/L1_NAME_dry.npz   ->  out/southwest/NAME_springs.npz (+ .json)

Rain on young, open lava soaks in instead of running off. The water runs down under the lava, following the ground,
until it meets tighter ground (older, soiled lava, tuff, lake clays), where it comes up as springs: the lava-contact
springs of Hawaii and the Canaries, and the palm oases of Fuerteventura's barrancos. Recharge is rain x recharge_share
on permeable cells, carried down the ground's flow paths; a spring is where a path leaves permeable ground for tight
ground. Springs within cluster_m are one oasis; those over min_m3_yr keep an oasis green (a pool and wet ground in
proportion to the flow). Settings: `springs` in config/southwest.yaml. Needs a finished tile (`vol_age`).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "out" / "southwest"


def run(tile, cfg=None, log=print):
    from studies.southwest.measure import d8_area
    cfg = cfg or yaml.safe_load((ROOT / "config" / "southwest.yaml").read_text())
    c = cfg["springs"]
    t = np.load(tile)
    dx, x0, z0 = int(t["dx"]), int(t["x0"]), int(t["z0"])
    h = t["h"].astype(np.float64)
    oc = t["ocean"]
    water = (t["surf"] - t["h"] > 0.05) & ~oc
    age_ka = t["vol_age"] * 1000.0
    perm = np.isfinite(age_ka) & (age_ka < c["permeable_ka"]) & ~oc & ~water
    rech = np.where(perm, t["rain"] * c["recharge_share"], 0.0) * dx * dx        # m3/yr per cell
    _, rec = d8_area(h, oc, dx)
    r = rec.ravel()
    order = np.argsort(h, axis=None)[::-1]
    order = order[r[order] >= 0]
    acc = rech.ravel().copy()
    spring = np.zeros(h.size)
    pv = perm.ravel()
    for i in order:                                                    # carry recharge down; release it where permeable ends
        j = r[i]
        if pv[i] and not pv[j]:
            spring[j] += acc[i]
        elif pv[j]:
            acc[j] += acc[i]
    spring = spring.reshape(h.shape)
    lab, n = ndi.label(ndi.binary_dilation(spring > 0, iterations=int(c["cluster_m"] / dx / 2)))
    q = ndi.sum(spring, lab, range(1, n + 1))
    keep = np.flatnonzero(q >= c["min_m3_yr"]) + 1
    oasis = np.zeros(h.shape, bool)
    rep = []
    for k in keep:
        m = (lab == k) & (spring > 0)
        rr, cc = np.unravel_index(np.argmax(np.where(m, spring, 0)), h.shape)
        ls = float(q[k - 1]) / 3.156e4
        if h[rr, cc] < c["min_height_m"] or ndi.binary_dilation(oc, iterations=3)[rr, cc]:
            continue
        area = c["pool_m2_per_ls"] * ls
        rad = max(1, int(np.sqrt(area / np.pi) / dx))
        # the wet ground runs down the barranco from the spring
        path, j = [], rr * h.shape[1] + cc
        for _ in range(int(3 * rad) + 3):
            path.append(j)
            if r[j] < 0:
                break
            j = r[j]
        sub = np.zeros(h.size, bool)
        sub[path] = True
        oasis |= ndi.binary_dilation(sub.reshape(h.shape), iterations=rad)
        rep.append(dict(x=round((x0 + cc * dx) / 1000, 2), y=round((z0 + rr * dx) / 1000, 2), flow_ls=round(ls, 1),
                        h_m=round(float(h[rr, cc])), oasis_ha=round(float(np.pi * rad * rad * dx * dx / 1e4), 1)))
    rep.sort(key=lambda d: -d["flow_ls"])
    name = Path(tile).stem.replace("L1_", "")
    name = name[:-4] if name.endswith("_dry") else name
    np.savez_compressed(OUT / f"{name}_springs.npz", dx=dx, x0=x0, z0=z0, spring_m3=spring.astype(np.float32), oasis=oasis)
    (OUT / f"{name}_springs.json").write_text(json.dumps(rep, indent=1))
    log(f"{len(rep)} oases; recharge on permeable lava {rech.sum() / 1e6:.2f} million m3/yr; springs carry "
        f"{spring.sum() / 1e6:.2f} million m3/yr")
    for d in rep[:10]:
        log(json.dumps(d))
    return rep


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    run(sys.argv[1])
