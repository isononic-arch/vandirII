"""Flow on the 64 m ground with the two runoffs, at the harbour tile's trunk rivers (iteration 2, PROPOSAL work).

    python3 -m studies.water.flowcheck64 [x0,x1,y0,y1 km]

Routes the finished 64 m ground with the kernel (every process off) twice: with the runoff the 8 m pass uses (climate
block alone) and with the 64 m map's own (climate proposal on), both times the provinces' runoff share and the
life-size ladder, and reports both against the map's own flow at the box's largest rivers.
"""
from __future__ import annotations

import sys

import numpy as np

from sim.climate import climate, settings as climate_settings
from sim.grid import Grid
from sim.lem import Params, step
from sim.region import boost_kw
from sim.tectonics import ROOT, World, load_config

YEAR = 3.156e7


def main(box="-90,-68,-39,-17"):
    cfg, grid = load_config(), Grid.load()
    l0 = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    ck = np.load(ROOT / "out" / "planet" / "L0_64_presea.npz")
    w = World(64, grid, cfg, None)
    h = l0["h"].astype(np.float64)
    res = {}
    for tag, ground, cc in (("region_style", ck["h"], cfg["climate"]), ("proposal_ck", ck["h"], climate_settings(cfg)),
                            ("proposal_final", l0["h"], climate_settings(cfg))):
        r = climate(ground - 0.0, 64, l0["lat"], regions=l0["land_id"], **cc)[2] * w.runoff_share
        par = Params(kw=0.0, kd=0.0, k_lat=0.0, g=0.0, k_coast=0.0, seed=int(cfg["run"].get("seed", 0)), **boost_kw(cfg["run"]))
        z = np.zeros(h.shape, np.float32)
        hh = h.copy()
        q = step(hh, z.copy(), z.copy(), z, z, r.astype(np.float32), np.full(h.shape, 1e3, np.float32), z, 64, 1, 1.0, 0.0, par)[0]
        res[tag] = q
    b = [float(v) * 1000 for v in box.split(",")]
    r0, r1 = int((b[2] - l0["z0"]) // 64), int((b[3] - l0["z0"]) // 64)
    c0, c1 = int((b[0] - l0["x0"]) // 64), int((b[1] - l0["x0"]) // 64)
    q0 = l0["q"][r0:r1, c0:c1].astype(np.float64)
    land = ~l0["ocean"][r0:r1, c0:c1]
    qq = np.where(land, q0, 0)
    print("x km, y km, map m3/s, region-style, proposal on checkpoint, proposal on final ground (life-size)")
    for _ in range(8):
        r, c = np.unravel_index(np.argmax(qq), qq.shape)
        if qq[r, c] <= 0:
            break
        vals = [res[k][r0 + r, c0 + c] / YEAR for k in ("region_style", "proposal_ck", "proposal_final")]
        print(f"{(l0['x0'] + (c0 + c + 0.5) * 64) / 1000:7.2f} {(l0['z0'] + (r0 + r + 0.5) * 64) / 1000:7.2f} {q0[r, c] / YEAR:7.2f} "
              + " ".join(f"{v:7.2f} ({v / (q0[r, c] / YEAR):.2f})" for v in vals))
        qq[max(r - 30, 0): r + 30, max(c - 30, 0): c + 30] = 0


if __name__ == "__main__":
    main(*sys.argv[1:])
