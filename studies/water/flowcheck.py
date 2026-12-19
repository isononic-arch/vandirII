"""Why the 8 m flows read high against the 64 m flows (iteration 2, PROPOSAL work).

    python3 -m studies.water.flowcheck [L1.npz] [OUT.json]

The 64 m map's flow (`q` in L0_64.npz) is routed in the last step of the sea-level cycle with runoff from
`climate(h - sea, ..., **climate.settings(cfg), pad_km, origin)` on the ground of that step: the climate block WITH the
climate proposal laid over it (Nick switched it on, 18 December). The 8 m pass (sim/region.py, Whole.runoff) calls
`climate(ck_h - sea, ..., **cfg["climate"])`: the climate block WITHOUT the proposal, on the checkpoint's ground.

This compares the two runoffs over each land and over a tile's box, and routes the 64 m ground with each, so the
size of the difference in flow is measured, not argued.
"""
from __future__ import annotations

import json
import sys

import numpy as np

from sim.climate import climate, settings as climate_settings
from sim.planet import load_config
from sim.tectonics import ROOT

L0 = ROOT / "out" / "planet"


def main(l1_path=None, out=None):
    cfg = load_config()
    l0 = np.load(L0 / "L0_64.npz")
    ck = np.load(L0 / "L0_64_presea.npz")
    dx = int(l0["dx"])
    lat, land = l0["lat"], l0["land_id"]
    old = climate(ck["h"] - 0.0, dx, lat, regions=land, **cfg["climate"])[2]                # what the 8 m pass uses
    new_ck = climate(ck["h"] - 0.0, dx, lat, regions=land, **climate_settings(cfg))[2]       # proposal on, checkpoint ground
    new_fin = climate(l0["h"] - 0.0, dx, lat, regions=land, **climate_settings(cfg))[2]     # proposal on, finished ground
    res = {}
    names = [str(n) for n in l0["lands"]]
    ocean = l0["ocean"]
    for v, n in enumerate(names):
        m = (land == v) & ~ocean
        if not m.any():
            continue
        res[n] = dict(km2=round(float(m.sum()) * dx * dx / 1e6, 1),
                      runoff_region_m=round(float(old[m].mean()), 4),
                      runoff_proposal_checkpoint_m=round(float(new_ck[m].mean()), 4),
                      runoff_proposal_final_m=round(float(new_fin[m].mean()), 4),
                      ratio_region_over_final=round(float(old[m].sum() / max(new_fin[m].sum(), 1e-9)), 3))
    if l1_path:
        t = np.load(l1_path)
        x0, z0, ny, nx = int(t["x0"]), int(t["z0"]), *t["h"].shape
        r0, c0 = (z0 - int(l0["z0"])) // dx, (x0 - int(l0["x0"])) // dx
        r1, c1 = r0 + ny * 8 // dx, c0 + nx * 8 // dx
        m = ~ocean[r0:r1, c0:c1]
        res["tile"] = dict(runoff_region_m=round(float(old[r0:r1, c0:c1][m].mean()), 4),
                           runoff_proposal_final_m=round(float(new_fin[r0:r1, c0:c1][m].mean()), 4),
                           ratio=round(float(old[r0:r1, c0:c1][m].sum() / new_fin[r0:r1, c0:c1][m].sum()), 3))
    txt = json.dumps(res, indent=1)
    print(txt)
    if out:
        open(out, "w").write(txt)
    np.savez_compressed(ROOT / "out" / "water" / "runoff_compare.npz", old=old.astype(np.float32), new_ck=new_ck.astype(np.float32),
                        new_fin=new_fin.astype(np.float32))


if __name__ == "__main__":
    main(*sys.argv[1:])
