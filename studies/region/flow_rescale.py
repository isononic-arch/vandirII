"""Iteration 1, PROPOSAL (not applied): the flow rescale table.

    python3 -m studies.region.flow_rescale west_1_v4 west_2_v4 ...  ->  out/region/flow_rescale_v4.json

Flow rescale proposal (not applied). At each check river of a tile: the 64 m map's natural flow, the sum of the
runoff over its 64 m catchment, their ratio (the 64 m delivery), the 8 m natural flow, and the boosted flow before and
after scaling the 8 m natural flow by the 64 m delivery at that river."""
import json, sys

import numpy as np

from sim.region import Whole, upstream_of
from sim.grid import Grid
from sim.tectonics import load_config
cfg = load_config(); W = Whole(cfg, Grid.load())
rb = cfg["run"]["river_boost"]; b0 = float(rb["from_m3s"]); p = float(rb["power"]); bm = float(rb["max"])
boost = lambda q: q * np.minimum(np.maximum(q / b0, 1.0) ** p, bm)
def natural(q):                                   # m3/s, inverts the ladder
    qn = np.where(q > b0, b0 * (q / b0) ** (1 / (1 + p)), q)
    return np.where(qn / b0 > bm ** (1 / p), q / bm, qn)
rf = W.runoff(0.0, final=True)                    # m/yr
recv = W.l0["recv"]; ny, nx = recv.shape
q64n = W.natural_q() / 3.156e7
rows = []
for t in sys.argv[1:]:
    m = json.load(open(f"out/region/checks_{t}/measure.json"))
    for rv in m["rivers"]:
        X, Z = rv["x_km"] * 1000, rv["y_km"] * 1000
        R, C = int((Z - W.z0) // 64), int((X - W.x0) // 64)
        up = upstream_of(recv.ravel(), np.array([R * nx + C]))
        s64 = float(rf.ravel()[up].sum()) * 4096 / 3.156e7
        q8b = rv["l1_m3s"]                            # the most 8 m flow within 250 m, as the measure reads it
        n8 = float(natural(np.array(q8b)))
        k = float(q64n[R, C]) / s64
        after = float(boost(np.array(n8 * k)))
        f64 = float(W.l0["q"][R, C]) / 3.156e7         # the 64 m file's own flow on that cell (measure.py reads it smoothed)
        rows.append(dict(tile=t, l0_file_m3s=round(f64, 2), before_file=round(q8b / f64, 3), after_file=round(after / f64, 3), x_km=rv["x_km"], y_km=rv["y_km"], l0_m3s=rv["l0_m3s"], l0_check=round(float(boost(np.array(q64n[R, C]))), 2), l1_m3s=round(q8b, 2),
                         before=round(q8b / rv["l0_m3s"], 3), delivery64=round(k, 3), nat64=round(float(q64n[R, C]), 3),
                         nat8=round(n8, 3), nat_ratio=round(n8 / float(q64n[R, C]), 3), l1_after_m3s=round(after, 2),
                         after=round(after / rv["l0_m3s"], 3)))
        print(json.dumps(rows[-1]), flush=True)
json.dump(rows, open("out/region/flow_rescale_v4.json", "w"), indent=1)
