"""Do two overlapping tiles agree? The fabric run on two overlapping windows of one tile file (PROPOSAL check).

    python3 -m studies.fabric.seam TILE.npz [overlap_km] [margin_km]

Each window is run alone; the share of land in the overlap (away from both windows' own edges by margin_km) within
1 m and 0.1 m of the other window's result is reported.
"""

from __future__ import annotations

import json
import sys

import numpy as np

from sim import fabric

OUT_DIFF = fabric.OUT / "seam_diff.npy"


def main(path, overlap_km=3.2, margin_km=0.8):
    d = np.load(path)
    from sim.tectonics import load_config
    names = list(load_config()["rock"]["units"])
    dx = float(d["dx"])
    ny, nx = d["h"].shape
    ov = int(overlap_km * 1000 / dx)
    mid = nx // 2
    wins = [(0, mid + ov // 2), (mid - ov // 2, nx)]
    outs = []
    for c0, c1 in wins:
        sl = np.s_[:, c0:c1]
        g = lambda k: d[k][sl] if k in d else None
        h, *_ = fabric.apply(d["h"][sl].astype(float), d["sed"][sl], d["ocean"][sl].astype(bool), d["units"][sl], names,
                             float(d["x0"]) + c0 * dx, float(d["z0"]), dx, lake=g("lake"), ice_max=g("ice_max"),
                             h64=g("h64"), bare=g("bare"), log=lambda *a, **k: None)
        outs.append((c0, h))
    m = int(margin_km * 1000 / dx)
    a0, a1 = mid - ov // 2 + m, mid + ov // 2 - m
    A = outs[0][1][m:-m, a0 - outs[0][0]:a1 - outs[0][0]]
    B = outs[1][1][m:-m, a0 - outs[1][0]:a1 - outs[1][0]]
    land = ~d["ocean"][m:-m, a0:a1]
    diff = np.abs(A - B)[land]
    r = dict(cells=int(land.sum()), within_1m=round(float((diff <= 1).mean()), 4), within_0_1m=round(float((diff <= 0.1).mean()), 4),
             p99_m=round(float(np.percentile(diff, 99)), 2), max_m=round(float(diff.max()), 1))
    # where the differences are: distance from the nearer window edge, and the largest one's place
    bad = np.zeros(land.shape, bool)
    bad[land] = diff > 1
    rows, cols = np.nonzero(bad)
    if len(rows):
        edge_km = np.minimum(np.minimum(cols, bad.shape[1] - 1 - cols) * dx + m * dx, 1e9) / 1000
        r["bad_edge_km_p50"] = round(float(np.median(edge_km)), 2)
        k = np.argmax(np.abs(A - B))
        i, j = np.unravel_index(k, A.shape)
        r["max_at_km"] = [round((float(d["x0"]) + (a0 + j + 0.5) * dx) / 1000, 2), round((float(d["z0"]) + (m + i + 0.5) * dx) / 1000, 2)]
        np.save(str(OUT_DIFF), np.abs(A - B))
    print(json.dumps(r))
    return r


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], *(float(v) for v in a[1:]))
