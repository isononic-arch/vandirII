"""Rivers that enter an 8 m tile across its edge: does their water arrive in the right valley? (PROPOSAL check)

    python3 -m studies.region.inflow_check L1_<name> [min_m3s]

For each 64 m inflow (sim/region.Whole.inflow on the tile's work box) of at least min_m3s (default 0.1, natural flow),
the 64 m receivers are walked 16 to 32 cells (1 to 2 km) into the box; at that point the 8 m flow (most within 250 m)
is set against the 64 m flow there. Under 0.8 or over 1.25 is a fault.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

from sim.grid import Grid
from sim.region import OUT, Whole
from sim.tectonics import load_config


def check(name, min_m3s=0.1):
    cfg = load_config()
    W = Whole(cfg, Grid.load())
    js = json.loads((OUT / f"L1_{name}.json").read_text())
    d = np.load(OUT / f"L1_{name}.npz")
    box = js.get("work_box_m") or [int(d["x0"]), int(d["x0"]) + d["h"].shape[1] * int(d["dx"]),
                                   int(d["z0"]), int(d["z0"]) + d["h"].shape[0] * int(d["dx"])]   # a re-finish has no work_box_m
    q1, dx, x0, z0 = d["q"], int(d["dx"]), int(d["x0"]), int(d["z0"])
    sea1 = d["ocean"]
    inflow = W.inflow(box)
    q0 = W.l0["q"]
    recv = W.l0["recv"].ravel()
    ny0, nx0 = q0.shape
    r0, c0 = (box[2] - W.z0) // W.dx, (box[0] - W.x0) // W.dx
    rows = []
    for r, c in zip(*np.nonzero(inflow >= min_m3s * 3.156e7)):
        i = (r + r0) * nx0 + (c + c0)
        path = [i]
        for _ in range(32):
            j = recv[path[-1]]
            jr, jc = divmod(j, nx0) if j >= 0 else (-1, -1)
            if j < 0 or W.l0["ocean"].ravel()[j] or not (r0 + 1 <= jr < r0 + inflow.shape[0] - 1 and c0 + 1 <= jc < c0 + inflow.shape[1] - 1):
                break                                          # the sea, or the river leaves the box again
            path.append(j)
        if len(path) < 9:                                      # it leaves the box again within half a kilometre
            continue
        k = path[min(len(path) - 1, 24)]                       # about 1.5 km in (1 to 2 km)
        rr, cc = divmod(k, nx0)
        xm, zm = W.x0 + (cc + 0.5) * W.dx, W.z0 + (rr + 0.5) * W.dx
        fr, fc = int((zm - z0) // dx), int((xm - x0) // dx)
        win = np.where(sea1, 0, q1)[max(fr - 31, 0): fr + 32, max(fc - 31, 0): fc + 32]
        q64 = float(q0[rr, cc]) / 3.156e7
        q8 = float(win.max()) / 3.156e7 if win.size else 0.0
        rows.append(dict(in_x_km=round((W.x0 + (c + c0 + 0.5) * W.dx) / 1000, 2), in_y_km=round((W.z0 + (r + r0 + 0.5) * W.dx) / 1000, 2),
                         inflow_natural_m3s=round(float(inflow[r, c]) / 3.156e7, 3), cells_walked=len(path) - 1,
                         at_x_km=round(xm / 1000, 2), at_y_km=round(zm / 1000, 2), q64_m3s=round(q64, 3), q8_m3s=round(q8, 3),
                         ratio=round(q8 / q64, 2) if q64 > 0 else None))
    for x in rows:
        x["fault"] = x["ratio"] is not None and not (0.8 <= x["ratio"] <= 1.25)
    return dict(tile=name, total_inflow_natural_m3s=round(float(inflow.sum()) / 3.156e7, 3), inflows=rows,
                faults=sum(x["fault"] for x in rows))


if __name__ == "__main__":
    a = sys.argv[1:]
    print(json.dumps(check(a[0], float(a[1]) if len(a) > 1 else 0.1), indent=1))
