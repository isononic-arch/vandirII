"""Count a run's rivers by width at the mouth, to check there is a ladder of sizes and not a gap.

    python3 -m studies.planet.river_ladder FILE [FILE ...]

Each FILE is a run under out/planet. A river is counted once, at its mouth, if its basin is 5 km2 or more. Width is
7 x sqrt(flow in m3/s), the rule the river step uses. "natural" is the flow the rain supplies before the 1:4.2
rule (run.river_boost) enlarges it. With several files the table has one column each (before and after); the list of
the widest rivers is for the last file. Positions are world km (x east, y south).
"""
from __future__ import annotations

import sys

import numpy as np

YEAR = 3.156e7
EDGES = [0, 3, 6, 10, 15, 25, 40, 60, 80, 300]


def mouths(path, min_basin_km2=5.0):
    d = np.load(path, allow_pickle=True)
    ocean = d["ocean"].astype(bool).ravel()
    land = ~ocean
    nx = d["ocean"].shape[1]
    dx = float(d["dx"])
    recv = d["recv"].ravel().astype(np.int64)
    q = d["q"].ravel() / YEAR
    donors = np.zeros(ocean.size, np.int32)
    ok = land & (recv >= 0)
    np.add.at(donors, recv[ok], 1)
    nat = np.where(land, d["runoff"].ravel() * dx * dx / YEAR, 0.0)       # natural flow, summed down the drainage tree
    area = land * dx * dx / 1e6
    stack = list(np.flatnonzero(land & (donors == 0)))
    while stack:
        i = stack.pop()
        r = recv[i]
        if r < 0 or ocean[r]:
            continue
        nat[r] += nat[i]
        area[r] += area[i]
        donors[r] -= 1
        if donors[r] == 0:
            stack.append(r)
    m = np.flatnonzero(ok)
    m = m[ocean[recv[m]]]
    m = m[area[m] >= min_basin_km2]
    return dict(width=7 * np.sqrt(q[m]), flow=q[m], natural=nat[m], basin=area[m],
                x=float(d["x0"]) / 1000 + (m % nx) * dx / 1000, y=float(d["z0"]) / 1000 + (m // nx) * dx / 1000)


def main(paths):
    if not paths:
        sys.exit(__doc__)
    runs = [mouths(p) for p in paths]
    print("width m  | " + " | ".join(p.split("/")[-1][:24] for p in paths))
    for a, b in zip(EDGES[:-1], EDGES[1:]):
        print(f"{a:3d}-{b:3d}  | " + " | ".join(f"{int(((r['width'] >= a) & (r['width'] < b)).sum()):5d}" for r in runs))
    r = runs[-1]
    print("widest in the last file: width m, flow m3/s, natural m3/s, basin km2, mouth x y")
    for i in np.argsort(-r["width"])[:24]:
        print(f"{r['width'][i]:5.0f} {r['flow'][i]:7.1f} {r['natural'][i]:5.1f} {r['basin'][i]:5.0f}  {r['x'][i]:7.1f} {r['y'][i]:7.1f}")


if __name__ == "__main__":
    main(sys.argv[1:])
