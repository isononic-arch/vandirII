"""Tidal creek trees on flats and marsh, drawn as lines at 1 m (PROPOSAL, 19 December 2026).

Real creek networks on tidal flats and marsh (the Skokomish and Nisqually deltas, Goldstream, Cowichan) are trees that
grow headward from the low-water edge into the flat: winding, branching at acute angles, narrowing toward their heads,
spaced so no point of the flat lies far from a creek (D'Alpaos and others 2005, from memory). This grows such trees in
continuous coordinates, not on the 8 m cells, and hands them to the block writer as channel lines.

    lines = grow(tidal, deep, xi0, zi0, dx, cfg)   ->  list of (n, 5) arrays: x, z (world m), half width, depth, level

1. Seeds on the tidal area's seaward edge (where it meets water deeper than low water), at about `seed_m` apart,
   world-keyed.
2. Each tip steps `step_m` headward: down the distance-to-drainage field's slope reversed (toward the least drained
   ground), with persistence and a slow wander. It branches every `branch_m` or so at 25 to 50 degrees and stops where
   another creek is within `stop_m`, at the tidal area's landward edge, or at `max_len_m`.
3. Every cell of the tidal area drains to its nearest creek point; the drained area accumulates down each creek and
   into its parent. Width = `width[0]` x area^`width[1]` (m, area in m2), between `width[2]` and `width[3]`;
   depth = `depth[0]` + `depth[1]` x width. Water level is the sea's (0 m).
"""
from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree


def _hash(a, b, salt):
    m = (1 << 63) - 1
    v = ((int(a) * 73856093) ^ (int(b) * 19349663) ^ (int(salt) * 83492791)) & m
    v = ((v ^ (v >> 13)) * 1274126177) & m
    return float((v ^ (v >> 16)) & 0xFFFFFF) / float(0xFFFFFF)


def grow(tidal, deep, x0, z0, dx, c, log=print):
    ny, nx = tidal.shape
    if tidal.sum() < 20:
        return []
    st4 = ndi.generate_binary_structure(2, 1)
    edge = tidal & ndi.binary_dilation(deep, structure=st4)
    er, ec = np.nonzero(edge)
    # seeds: world-keyed choice along the edge, at least seed_m apart
    pref = np.array([_hash(int(x0 / dx) + c_, int(z0 / dx) + r_, 7) for r_, c_ in zip(er, ec)])
    order = np.argsort(pref)
    seeds = []
    tree = None
    for i in order:
        p = (er[i], ec[i])
        if seeds and cKDTree(np.array(seeds)).query(p)[0] * dx < c["seed_m"]:
            continue
        seeds.append(p)
        if len(seeds) > c["max_seeds"]:
            break
    # the field to climb: distance from water deeper than low water and from creeks drawn so far
    drained = deep.copy()
    lines, parents, tips = [], [], []
    for r_, c_ in seeds:
        nb = np.array([r_, c_], float)
        # initial heading: away from the deep water
        dd = ndi.distance_transform_edt(~deep[max(r_ - 6, 0):r_ + 7, max(c_ - 6, 0):c_ + 7])
        gy, gx = np.gradient(dd)
        cy, cx = min(r_, 6), min(c_, 6)
        th = np.arctan2(gy[cy, cx], gx[cy, cx]) if (gy[cy, cx] or gx[cy, cx]) else _hash(r_, c_, 3) * 2 * np.pi
        lines.append([nb.copy()])
        parents.append((-1, -1))
        tips.append(dict(line=len(lines) - 1, pos=nb, th=th, wob=_hash(r_, c_, 5) * 100, len=0.0, since=0.0))
    step = c["step_m"] / dx
    rounds = 0
    while tips and rounds < c["max_rounds"]:
        rounds += 1
        dist = ndi.distance_transform_edt(~drained) * dx
        dist[~tidal] = 0
        gy, gx = np.gradient(ndi.gaussian_filter(dist, 1.5))
        new_tips = []
        for t in tips:
            alive = True
            for _ in range(c["steps_per_round"]):
                r_, c_ = int(round(t["pos"][0])), int(round(t["pos"][1]))
                if not (0 <= r_ < ny and 0 <= c_ < nx) or not tidal[r_, c_]:
                    alive = False
                    break
                g = np.array([gy[r_, c_], gx[r_, c_]])
                gth = np.arctan2(g[0], g[1]) if np.hypot(*g) > 1e-6 else t["th"]
                t["wob"] += c["step_m"] / c["wander_m"]
                wander = np.radians(c["wander_deg"]) * np.sin(t["wob"]) * (0.6 + 0.4 * np.sin(1.7 * t["wob"] + 1.0))
                dth = (gth - t["th"] + np.pi) % (2 * np.pi) - np.pi
                t["th"] += c["steer"] * dth
                hd = t["th"] + wander
                t["pos"] = t["pos"] + step * np.array([np.sin(hd), np.cos(hd)])
                t["len"] += c["step_m"]
                t["since"] += c["step_m"]
                lines[t["line"]].append(t["pos"].copy())
                rr_, cc_ = int(round(t["pos"][0])), int(round(t["pos"][1]))
                if not (0 <= rr_ < ny and 0 <= cc_ < nx) or not tidal[rr_, cc_]:
                    alive = False
                    break
                # look ahead (the creek's own line lies behind the tip): stop where other drained ground is close
                la = t["pos"] + (c["stop_m"] + dx) / dx * np.array([np.sin(t["th"]), np.cos(t["th"])])
                ar, ac = int(round(la[0])), int(round(la[1]))
                ahead = dist[ar, ac] if (0 <= ar < ny and 0 <= ac < nx) else 0.0
                if (ahead < c["stop_m"] and t["len"] > 2 * c["stop_m"]) or t["len"] > c["max_len_m"]:
                    alive = False
                    break
                # branch: a side creek at an acute angle, now and then
                if t["since"] > c["branch_m"] * (0.6 + 0.8 * _hash(rr_, cc_, 11)):
                    t["since"] = 0.0
                    side = 1 if _hash(rr_, cc_, 12) > 0.5 else -1
                    ang = np.radians(c["branch_deg"][0] + (c["branch_deg"][1] - c["branch_deg"][0]) * _hash(rr_, cc_, 13))
                    lines.append([t["pos"].copy()])
                    parents.append((t["line"], len(lines[t["line"]]) - 1))
                    new_tips.append(dict(line=len(lines) - 1, pos=t["pos"].copy(), th=t["th"] + side * ang,
                                         wob=_hash(rr_, cc_, 14) * 100, len=0.0, since=0.0))
            if alive:
                new_tips.append(t)
        # mark the creeks drawn so far as drained
        for L in lines:
            P = np.array(L)
            ri = np.clip(np.round(P[:, 0]).astype(int), 0, ny - 1)
            ci = np.clip(np.round(P[:, 1]).astype(int), 0, nx - 1)
            drained[ri, ci] = True
        tips = new_tips
    # drained area: every tidal cell to its nearest creek point
    pts, owner, idx = [], [], []
    for li, L in enumerate(lines):
        for k, p in enumerate(L):
            pts.append(p)
            owner.append(li)
            idx.append(k)
    pts = np.array(pts)
    owner = np.array(owner)
    idx = np.array(idx)
    if len(pts) < 2:
        return []
    tr, tc = np.nonzero(tidal)
    _, j = cKDTree(pts).query(np.c_[tr, tc])
    cell_area = np.bincount(j, minlength=len(pts)) * dx * dx
    area = [np.zeros(len(L)) for L in lines]
    for k in range(len(pts)):
        area[owner[k]][idx[k]] += cell_area[k]
    # accumulate from each creek's head to its root, then into the parent at the junction (children come after
    # parents in the list, so walk it backwards)
    for li in range(len(lines) - 1, -1, -1):
        a = area[li][::-1].cumsum()[::-1]                           # point 0 is the root (seaward end)
        area[li] = a
        pl, pk = parents[li]
        if pl >= 0:
            area[pl][: pk + 1] += a[0]
    out = []
    for li, L in enumerate(lines):
        P = np.array(L)
        if len(P) < 3:
            continue
        w = np.clip(c["width"][0] * area[li] ** c["width"][1], c["width"][2], c["width"][3])
        dep = c["depth"][0] + c["depth"][1] * w
        # to world metres, densified to about 1 m
        X = x0 + (P[:, 1] + 0.5) * dx
        Z = z0 + (P[:, 0] + 0.5) * dx
        s = np.r_[0, np.cumsum(np.hypot(np.diff(X), np.diff(Z)))]
        if s[-1] < c["min_len_m"]:
            continue
        t = np.arange(0, s[-1], 1.0)
        sm = lambda v: ndi.gaussian_filter1d(np.interp(t, s, v), 3, mode="nearest")
        out.append(np.c_[sm(X), sm(Z), np.interp(t, s, w) / 2, np.interp(t, s, dep), np.zeros(len(t))].astype(np.float32))
    log(f"  tidal creeks: {len(out)} lines, {sum(len(o) for o in out) / 1000:.1f} km")
    return out


def sinuosity(lines, min_len=200.0):
    """Length along each creek over the straight distance between its ends (creeks of min_len or more)."""
    r = []
    for P in lines:
        L = np.hypot(np.diff(P[:, 0]), np.diff(P[:, 1])).sum()
        if L >= min_len:
            r.append(L / max(np.hypot(P[-1, 0] - P[0, 0], P[-1, 1] - P[0, 1]), 1.0))
    return np.array(r)
