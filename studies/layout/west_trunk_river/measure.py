"""Numbers for West's trunk river on the dry inner-sea side (PROPOSAL, 18 December).

    python3 studies/layout/west_trunk_river/measure.py RUN.npz [--ref BEFORE.npz] [--json PATH]

World km, x east, y south. What it measures on a 64 m run:
- the lee's river basins: every basin of West's main body that reaches the sea east of the range's crest, with its
  area and its natural flow (runoff summed down the run's own flow paths, before run.river_boost);
- the trunk: the biggest of them. Its basin, its natural flow and the width the map's river ladder gives it
  (run.river_boost, then width 7 sqrt(Q)), at the mouth and where it crosses the grain land; its length from the
  farthest source; where its mouth is; and the river step's own width there (riv_width);
- the honest ceiling: all lee basins added together, as if one river took them all;
- flat ground (slope under 5%, under 150 m) and its rain in the grain land, and West's summit and area;
- New Vanton's checks, from studies/layout/new_vanton_strait/measure.py (harbour, strait, rivers by the city).
"""
from __future__ import annotations

import argparse
import json
import sys

import numpy as np
from scipy import ndimage as ndi

sys.path.insert(0, ".")
from studies.layout.new_vanton_strait import measure as nvm      # noqa: E402

YEAR = 3.156e7
GRAIN = (-65.0, -50.0, -36.0, -20.0)      # the dry grain land (studies/soil/README.md)
LEE = (-76.0, -44.0, -40.0, -10.0)         # West's main body east of the range crest, to the inner sea
CROSS_X = -58.0                            # "where it crosses the lowland": the trunk's flow where it passes this x


def boost(q, rb):
    """The map's river ladder (config run.river_boost): natural m3/s to the flow the river step sizes rivers by."""
    f0, pw, mx = rb["from_m3s"], rb["power"], rb["max"]
    return q * np.clip((np.maximum(q, 1e-9) / f0) ** pw, 1.0, mx) if q > f0 else q


def width(qb, coef=7.0):
    return coef * np.sqrt(qb)


def accumulate(run, box):
    """Natural flow (m3/s) on every land cell of the box, and each cell's mouth (flat index in the box, -1 if it leaves
    the box), from the run's own receivers and runoff."""
    sl = run.window(box)
    nx = run.h.shape[1]
    recv = run.d["recv"][sl].astype(np.int64)
    ocean = run.ocean[sl]
    H, W = ocean.shape
    r0, c0 = sl[0].start, sl[1].start
    ry, rx = recv // nx - r0, recv % nx - c0
    inside = (recv >= 0) & (ry >= 0) & (ry < H) & (rx >= 0) & (rx < W)
    loc = np.where(inside, ry * W + rx, -1).ravel()
    land = (~ocean).ravel()
    flow = np.where(land, run.d["runoff"][sl].ravel() * run.dx_m ** 2 / YEAR, 0.0)
    donors = np.zeros(H * W, np.int32)
    ok = land & (loc >= 0)
    np.add.at(donors, loc[ok], 1)
    order = []
    stack = list(np.flatnonzero(land & (donors == 0)))
    dn = donors.copy()
    while stack:
        i = stack.pop()
        order.append(i)
        r = loc[i]
        if r < 0 or not land[r]:
            continue
        flow[r] += flow[i]
        dn[r] -= 1
        if dn[r] == 0:
            stack.append(r)
    order = np.array(order)
    mouth = np.full(H * W, -1, np.int64)
    for i in order[::-1]:
        r = loc[i]
        mouth[i] = i if (r < 0 or not land[r]) else mouth[r]
    # longest path to each cell (km), for river length
    length = np.zeros(H * W)
    step = np.zeros(H * W)
    rr, cc = np.divmod(np.arange(H * W), W)
    ok2 = loc >= 0
    step[ok2] = np.hypot(rr[ok2] - loc[ok2] // W, cc[ok2] - loc[ok2] % W) * run.dx
    for i in order:
        r = loc[i]
        if r >= 0 and land[r] and length[i] + step[i] > length[r]:
            length[r] = length[i] + step[i]
    return dict(sl=sl, flow=flow.reshape(H, W), mouth=mouth.reshape(H, W), loc=loc, land=land.reshape(H, W),
                length=length.reshape(H, W), H=H, W=W)


def lee_basins(run, rb, box=LEE, west_main=None):
    A = accumulate(run, box)
    X, Y = run.grid(A["sl"])
    land = A["land"]
    m = A["mouth"]
    ids, counts = np.unique(m[land & (m >= 0)], return_counts=True)
    out = []
    a = run.dx ** 2
    for i, n in zip(ids, counts):
        r, c = divmod(int(i), A["W"])
        x, y = X[r, c], Y[r, c]
        if n * a < 3:
            continue
        cells = land & (m == i)
        # a lee basin: its mouth is east of the range (x > -70 or north shore east of -70) and not a windward basin
        if x < -70.5:
            continue
        q = float(A["flow"][r, c])
        qb = boost(q, rb)
        out.append(dict(x=round(float(x), 2), y=round(float(y), 2), km2=round(float(n * a), 1), q_nat=round(q, 2),
                        q_ladder=round(float(qb), 1), width_ladder_m=round(float(width(qb)), 1),
                        length_km=round(float(A["length"][r, c]), 1), west_km=round(float(X[cells].min()), 1), _id=int(i)))
    out.sort(key=lambda t: -t["km2"])
    return A, out


def trunk(run, rb, A, b, cross_x=CROSS_X):
    """Follow the trunk from its mouth up the biggest-flow branch; report width where it crosses x = cross_x."""
    X, Y = run.grid(A["sl"])
    m = A["mouth"]
    cells = A["land"] & (m == b["_id"])
    flow = A["flow"]
    loc = A["loc"].reshape(A["H"], A["W"])
    # the main stem: from the mouth, step to the donor with most flow
    W = A["W"]
    donors = {}
    for i in np.flatnonzero(cells.ravel()):
        r = loc.ravel()[i]
        if r >= 0:
            donors.setdefault(int(r), []).append(int(i))
    cur = b["_id"]
    stem = [cur]
    while cur in donors:
        cur = max(donors[cur], key=lambda j: flow.ravel()[j])
        stem.append(cur)
    stem = np.array(stem)
    sx, sy = X.ravel()[stem], Y.ravel()[stem]
    sq = flow.ravel()[stem]
    big = sq > 0.12
    k = np.flatnonzero(big)
    cross = None
    near = np.flatnonzero(np.abs(sx - cross_x) < run.dx)
    if near.size:
        j = near[0]
        cross = dict(x=round(float(sx[j]), 2), y=round(float(sy[j]), 2), q_nat=round(float(sq[j]), 2),
                     width_ladder_m=round(float(width(boost(float(sq[j]), rb))), 1))
    # the river step's own width near the mouth
    d = run.d
    rx, ry, rw = d["riv_x"] / 1000, d["riv_y"] / 1000, d["riv_width"]
    dd = np.hypot(rx - b["x"], ry - b["y"])
    riv_w = round(float(rw[dd < 0.4].max()), 1) if (dd < 0.4).any() else None
    st = d["riv_width"]
    # every km along the stem from the mouth: x, y, natural flow, ladder width, ground height
    hh = run.h[A["sl"]].ravel()[stem]
    s = np.concatenate([[0], np.cumsum(np.hypot(np.diff(sx), np.diff(sy)))])
    prof = [dict(km=round(float(t), 1), x=round(float(np.interp(t, s, sx)), 1), y=round(float(np.interp(t, s, sy)), 1),
                 h=round(float(np.interp(t, s, hh)), 0), q=round(float(np.interp(t, s, sq)), 2),
                 w=round(float(width(boost(float(np.interp(t, s, sq)), rb))), 0)) for t in np.arange(0, s[-1], 2.0)]
    return dict(stem_km=round(float(s[-1]), 1), river_km=round(float(s[k[-1]]) if k.size else 0.0, 1), cross=cross,
                river_step_width_at_mouth_m=riv_w, profile=prof)


def summit(run, box=(-82.0, -44.0, -44.0, -10.0)):
    sl = run.window(box)
    h = np.where(run.ocean[sl], -1e9, run.h[sl])
    r, c = np.unravel_index(np.argmax(h), h.shape)
    X, Y = run.grid(sl)
    return dict(m=round(float(h[r, c]), 0), x=round(float(X[r, c]), 1), y=round(float(Y[r, c]), 1))


def soil_box(path, box=GRAIN):
    """Land capability (km2 per class) in a box, from a soil stage file (sim/soil.py, out/soil/soil_64.npz)."""
    d = np.load(path)
    dx = int(d["dx"]) / 1000.0
    c0, c1 = int((box[0] * 1000 - int(d["x0"])) // int(d["dx"])), int((box[1] * 1000 - int(d["x0"])) // int(d["dx"]))
    r0, r1 = int((box[2] * 1000 - int(d["z0"])) // int(d["dx"])), int((box[3] * 1000 - int(d["z0"])) // int(d["dx"]))
    cap = d["capability"][r0:r1, c0:c1]
    names = [str(s) for s in d["capability_names"]]
    n = np.bincount(cap.ravel(), minlength=len(names)) * dx * dx
    return {k: round(float(v), 1) for k, v in zip(names, n)}


def main(argv=None):
    from sim.tectonics import load_config
    ap = argparse.ArgumentParser()
    ap.add_argument("file")
    ap.add_argument("--ref", default=None, help="run before the proposal (for the basin's old shore)")
    ap.add_argument("--json")
    ap.add_argument("--quick", action="store_true", help="lee numbers only, no New Vanton checks")
    ap.add_argument("--soil", help="a soil stage file: print the grain land's capability classes and stop")
    a = ap.parse_args(argv)
    if a.soil:
        print(json.dumps(soil_box(a.soil), indent=1))
        return
    rb = load_config()["run"]["river_boost"]
    run = nvm.R(a.file)
    run.dx_m = run.dx * 1000
    A, bs = lee_basins(run, rb)
    tot = sum(b["km2"] for b in bs)
    qt = sum(b["q_nat"] for b in bs)
    out = dict(lee_basins=[{k: v for k, v in b.items() if k != "_id"} for b in bs[:8]],
               lee_all=dict(km2=round(tot, 1), q_nat=round(qt, 2), width_if_one_river_m=round(float(width(boost(qt, rb))), 1)),
               trunk=trunk(run, rb, A, bs[0]) if bs else None,
               flat_grain=nvm.flat(run, GRAIN), flat_inner=nvm.flat(run, nvm.INNER), summit=summit(run), lands=nvm.lands(run))
    if not a.quick:
        ref = nvm.basin_window(a.ref or a.file)
        out.update(harbour=nvm.harbour(run, ref), strait={k: v for k, v in nvm.strait(run, ref=ref).items() if k in
                   ("open", "length_km", "width_km", "pinch_km", "depth_m", "lowest_pass_m")}, rivers=nvm.rivers(run))
    print(json.dumps(out, indent=1, default=float))
    if a.json:
        json.dump(out, open(a.json, "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
