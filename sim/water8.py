"""West's water on 8 m tiles (iteration 2 of ITERATION_PLAN.md, module E). PROPOSAL, 19 December 2026.

Reads a finished 8 m tile of sim/region.py (and the 64 m map it was cut from) and builds the water on top of its
ground, in nature's order. It changes nothing in sim/region.py or the kernel: it is a stage after the tile, with its
own settings in config/water8.yaml, and its result is a separate file the block writer can read (render/tile.py,
`--water`).

1. Flow. The tile's flow is re-routed on its own downstream links with the runoff the 64 m map used (the climate
   block with Nick's climate proposal laid over it). The 8 m pass routes runoff without the proposal, which is why its
   flows read high against the 64 m map (studies/water/flowcheck.py). Then the life-size ladder of run.river_boost.
2. Channels. Every cell draining at least channel.min_km2 carries a channel; width and depth from the life-size flow
   by the map's hydraulic geometry (bankfull width 7 Q^0.5, depth 0.5 Q^0.4; Leopold and Maddock 1953), checked against
   gauged rivers (studies/water/README.md). Rivers of 10 m and more keep the bends the river step drew (riv_* vectors);
   smaller ones follow the 8 m flow, rounded.
3. Lakes. Each 64 m lake stands at its 64 m level. Where the 8 m outlet is cut below that level, a rock lip is put back
   on the outlet (a sill), as real lake outlets are held by a rock lip or a moraine.
4. Long profiles. The water surface never rises downstream. Where the bed steps down over rock the water steps too:
   rapids where the bed falls steeply over rock, falls where it drops more than fall_min_m almost at once.
5. Valley floors by rock (floors.*): in weak rock a river planes a floor many channels wide; in hard rock it keeps a
   narrow one. The ground is lowered to the floor (never raised), within max_cut_m.
6. Tides. The reach of each river below high water is tidal: its water stands at mean sea level (y 62 in the game)
   and ground between low and high water is flat or marsh. The dry-side estuary is shaped as a funnel (estuary.*).

    python3 -m sim.water8 TILE.npz [OUT.npz] [--mouth x,y ...]    # world km: river mouths to shape as funnel estuaries

Output (out/water/<tile>_water.npz): h (the ground after floors and sills), wl (water surface, NaN where dry), bed,
kind (0 dry, 1 river, 2 lake, 3 sea, 4 tidal, 5 rapid, 6 fall, 7 marsh, 8 flat), Q (life-size m3/s), Qn (natural),
A (km2), width (m), and vectors V (x, y, half width, depth, level, kind, Q) the writer cuts at 1 m.
"""
from __future__ import annotations

import json
import os
import resource
import sys
import time
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

from sim.tectonics import ROOT

CONFIG = ROOT / "config" / "water8.yaml"
OUT = Path(os.environ.get("VANDIR_OUT") or ROOT / "out")
YEAR = 3.156e7
KIND = dict(dry=0, river=1, lake=2, sea=3, tidal=4, rapid=5, fall=6, marsh=7, flat=8)


def load_cfg(path=CONFIG) -> dict:
    return yaml.safe_load(Path(path).read_text())


def peak_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6


# ------------------------------------------------------------------------------------------------ flow
def depth_order(recv):
    """Hops from each cell to its outlet, by pointer doubling (recv -1 = outlet)."""
    n = recv.size
    anc = recv.ravel().astype(np.int64).copy()
    cnt = (anc >= 0).astype(np.int64)
    for _ in range(64):
        live = anc >= 0
        if not live.any():
            break
        a = anc[live]
        cnt[live] += cnt[a]
        anc[live] = anc[a]
    return cnt


def accumulate(local, recv, order=None):
    """Sum `local` down the downstream links: each cell's total is its own plus all its donors'."""
    r = recv.ravel().astype(np.int64)
    q = local.ravel().astype(np.float64).copy()
    d = depth_order(recv) if order is None else order
    idx = np.argsort(-d, kind="stable")
    ds = d[idx]
    cuts = np.flatnonzero(np.diff(ds)) + 1
    for part in np.split(idx, cuts):                  # deepest first: a level's donors are all one level deeper
        rr = r[part]
        ok = rr >= 0
        np.add.at(q, rr[ok], q[part[ok]])
    return q.reshape(local.shape), d


def boost(qn, rb):
    """The life-size ladder of run.river_boost, as sim/lem.c applies it (great_* off). qn in m3/s."""
    p, q0, bm = float(rb.get("power", 0.0)), float(rb.get("from_m3s", 0.12)), float(rb.get("max", 400.0))
    if p <= 0:
        return qn
    r = np.maximum(qn / q0, 1.0)
    return qn * np.minimum(r ** p, bm)


def unboost(qb, rb):
    """Inverse of boost (as sim/region.py Whole.natural_q)."""
    p, b0, bm = float(rb.get("power", 0.0)), float(rb.get("from_m3s", 0.12)), float(rb.get("max", 400.0))
    if p <= 0:
        return qb
    qn = np.where(qb > b0, b0 * (qb / b0) ** (1.0 / (1.0 + p)), qb)
    return np.where(qn / b0 > bm ** (1.0 / p), qb / bm, qn)


def runoff_ratio(T, planet_cfg, l0_dir):
    """The 64 m map's runoff (climate proposal on, finished ground: the map routes its last step on it) over the 8 m
    pass's runoff (proposal off, checkpoint ground: sim/region.py Whole.runoff), read on to the tile's cells."""
    from sim.climate import climate, settings as climate_settings
    ck = np.load(l0_dir / "L0_64_presea.npz")
    l0 = np.load(l0_dir / "L0_64.npz")
    dx0 = int(l0["dx"])
    x0, z0 = int(T["x0"]), int(T["z0"])
    ny, nx = T["h"].shape
    f = dx0 // int(T["dx"])
    r0, c0 = (z0 - int(l0["z0"])) // dx0 - 2, (x0 - int(l0["x0"])) // dx0 - 2
    r1, c1 = r0 + ny // f + 5, c0 + nx // f + 5
    old = climate(ck["h"], dx0, l0["lat"], regions=l0["land_id"], **planet_cfg["climate"])[2]
    new = climate(l0["h"], dx0, l0["lat"], regions=l0["land_id"], **climate_settings(planet_cfg))[2]   # as the map's last step
    rat = (new / np.maximum(old, 1e-4))[r0:r1, c0:c1]
    rat = ndi.zoom(rat, f, order=1, grid_mode=True, mode="nearest")
    o = (z0 - (int(l0["z0"]) + r0 * dx0)) // int(T["dx"]), (x0 - (int(l0["x0"]) + c0 * dx0)) // int(T["dx"])
    return rat[o[0]:o[0] + ny, o[1]:o[1] + nx].astype(np.float32), float(old.mean()), float(new.mean())


def flows(T, cfg, planet_cfg, l0_dir, log=print):
    """Natural flow Qn and life-size flow Q (m3/s), catchment A (km2) on the tile's own downstream links."""
    rb = planet_cfg["run"].get("river_boost", {})
    dx = float(T["dx"])
    recv = T["recv"]
    qn_old = unboost(T["q"].astype(np.float64) / YEAR, rb)         # natural flow as routed by the 8 m pass
    r = recv.ravel().astype(np.int64)
    don_sum = np.zeros(qn_old.size)
    ok = r >= 0
    np.add.at(don_sum, r[ok], qn_old.ravel()[ok])
    local = np.maximum(qn_old.ravel() - don_sum, 0.0).reshape(qn_old.shape)   # each cell's own runoff, plus inflow at the rim
    order = depth_order(recv)
    A, _ = accumulate(np.full(qn_old.shape, dx * dx / 1e6), recv, order)
    info = {}
    if cfg["flow"].get("reroute", True):
        rat, mo, mn = runoff_ratio(T, planet_cfg, l0_dir)
        rim = np.zeros(qn_old.shape, bool)
        rim[:3], rim[-3:], rim[:, :3], rim[:, -3:] = True, True, True, True
        inflow = local > 50 * np.median(local[local > 0]) if (local > 0).any() else np.zeros_like(rim)
        scale = np.where(inflow & ~rim, 1.0, rat)                   # water from outside the box came from the 64 m map
        local = local * scale
        info = dict(runoff_ratio_mean=round(float(rat[~T["ocean"]].mean()), 3), whole_map_runoff_old_m=round(mo, 4),
                    whole_map_runoff_new_m=round(mn, 4))
    Qn, _ = accumulate(local, recv, order)
    Q = boost(Qn, rb)
    log(f"flows: natural {Qn.max():.2f} m3/s at most, life-size {Q.max():.1f}; {info}")
    return Qn.astype(np.float32), Q.astype(np.float32), A.astype(np.float32), info


# ------------------------------------------------------------------------------------------------ geometry
def geometry(Q, cfg):
    c = cfg["channel"]
    W = np.maximum(c["width_coef"] * np.power(np.maximum(Q, 0), c["width_exp"]), c["min_width_m"])
    Db = c["depth_coef"] * np.power(np.maximum(Q, 0), c["depth_exp"])
    D = np.maximum(c["water_share"] * Db, c["min_depth_m"])
    return W.astype(np.float32), Db.astype(np.float32), D.astype(np.float32)


# ------------------------------------------------------------------------------------------------ lakes
def lakes(T, l0, cfg, h, log=print):
    """Lakes held at their 64 m level, with a rock sill on an outlet cut below it. Returns h (changed only on sills),
    the lake mask and the lake level raster (NaN off lakes), and a report per lake."""
    lc = cfg["lakes"]
    dx = int(T["dx"])
    x0, z0 = int(T["x0"]), int(T["z0"])
    ny, nx = h.shape
    dx0 = int(l0["dx"])
    f = dx0 // dx
    r0, c0 = (z0 - int(l0["z0"])) // dx0, (x0 - int(l0["x0"])) // dx0
    lk0 = l0["riv_lake"][r0:r0 + ny // f + 1, c0:c0 + nx // f + 1]
    lv0 = np.maximum(l0["surf"], l0["h"])[r0:r0 + ny // f + 1, c0:c0 + nx // f + 1]
    lab0, n0 = ndi.label(lk0)
    lake8 = T["riv_lake"].astype(bool)
    surf8 = np.maximum(T["surf"], T["h"])
    level = np.full(h.shape, np.nan, np.float32)
    mask = np.zeros(h.shape, bool)
    rep = []
    h = h.copy()
    recv = T["recv"].ravel()
    for i in range(1, n0 + 1):
        m0 = lab0 == i
        if m0.sum() * dx0 * dx0 / 1e6 < lc["min_km2"]:
            continue
        target = float(np.median(lv0[m0]))
        up0 = np.kron(m0, np.ones((f, f), bool))[:ny, :nx]
        if up0.sum() == 0:
            continue
        seed = up0 & (lake8 | (h < target))
        if not seed.any():
            continue
        now = float(np.median(surf8[up0 & lake8])) if (up0 & lake8).any() else float(h[up0].min())
        added = 0.0
        sill_cells = 0
        if lc.get("hold_level", True) and now < target - 0.3:
            # the outlet: from the lake's lowest cell follow the flow out; the first stretch below target is the gorge
            area = ndi.binary_dilation(up0, iterations=max(1, 96 // dx))
            j = int(np.flatnonzero((up0 & lake8).ravel() if (up0 & lake8).any() else up0.ravel())[0])
            cand = np.flatnonzero((seed & area).ravel())
            j = int(cand[np.argmin(h.ravel()[cand])])
            path = []
            steps = 0
            while j >= 0 and steps < 4000:
                path.append(j)
                j = int(recv[j])
                steps += 1
                if j >= 0 and not area.ravel()[j] and h.ravel()[j] >= target:
                    break
            path = np.array(path)
            out_of_lake = ~up0.ravel()[path]
            gorge = path[out_of_lake]
            if len(gorge):
                lip = gorge[: max(1, lc["sill_len_m"] // dx)]
                rr, cc = np.divmod(lip, nx)
                sill = np.zeros(h.shape, bool)
                sill[rr, cc] = True
                sill = ndi.binary_dilation(sill, iterations=2)       # the lip spans the gorge (24 m)
                need = np.clip(target - h, 0, lc["sill_rock_m"]) * sill
                h += need
                added = float(need.max())
                sill_cells = int((need > 0).sum())
        # the lake: ground under the level, connected to the 64 m outline
        under = h < target - 0.05
        lab, _ = ndi.label(under)
        ids = np.unique(lab[up0 & under])
        lk = np.isin(lab, ids[ids > 0]) & ndi.binary_dilation(up0, iterations=max(1, 192 // dx))
        mask |= lk
        level[lk] = target
        rep.append(dict(km2_64=round(float(m0.sum()) * dx0 * dx0 / 1e6, 3), km2_8=round(float(lk.sum()) * dx * dx / 1e6, 3),
                        level_64=round(target, 1), level_8_before=round(now, 1), sill_rock_m=round(added, 1), sill_cells=sill_cells,
                        x_km=round((x0 + float(np.mean(np.nonzero(up0)[1])) * dx) / 1000, 2),
                        y_km=round((z0 + float(np.mean(np.nonzero(up0)[0])) * dx) / 1000, 2)))
    log(f"lakes: {len(rep)} held, {sum(r['sill_rock_m'] > 0 for r in rep)} given sills")
    return h, mask, level, rep


# ------------------------------------------------------------------------------------------------ channels and profiles
def channel_chains(A, recv, ok, order):
    """Chains of channel cells from each head (or junction) down to the next junction or the end."""
    r = recv.ravel()
    okf = ok.ravel()
    cells = np.flatnonzero(okf)
    nd = np.zeros(okf.size, np.int32)
    rr = r[cells]
    good = rr >= 0
    np.add.at(nd, rr[good][okf[rr[good]]], 1)
    starts = cells[(nd[cells] != 1)]                          # heads (0 donors) and junctions (2 or more)
    chains = []
    for s in starts:
        c = [int(s)]
        j = int(r[s])
        while j >= 0 and okf[j] and nd[j] == 1:
            c.append(j)
            j = int(r[j])
        chains.append((np.array(c), j))                        # j: the cell it runs into (junction, lake, sea, or -1)
    return chains


def smooth_line(P, passes):
    for _ in range(passes):
        if len(P) < 3:
            break
        Q = np.empty((2 * (len(P) - 1), P.shape[1]))
        Q[0::2] = 0.75 * P[:-1] + 0.25 * P[1:]
        Q[1::2] = 0.25 * P[:-1] + 0.75 * P[1:]
        P = np.vstack([P[:1], Q, P[-1:]])
    return P


def profile_levels(zb, s, D, W, rock, pc):
    """Water level along a chain (upstream first) from the bed zb at distances s: bed smoothed over smooth_m, the water D
    above it, never rising downstream. Then the steps, on rock only:
    - a fall where the bed drops at least fall_min_m (and at least fall_min_w times the river's width, capped) over a
      run steeper than fall_slope and fall_contrast times the reach's own slope (reach_m): the whole drop is put at the
      run's upstream end, the lip, and the water below runs in the gorge the fall has cut back through (Elk Falls,
      Englishman River Falls: a lip, a plunge pool, a slot canyon below);
    - rapids (broken water over boulders and ledges) where the bed is steeper than rapid_slope and the water is not
      already falling.
    Returns level, kind."""
    n = len(zb)
    kind = np.full(n, KIND["river"], np.int8)
    if n < 3:
        return np.minimum.accumulate(zb + D), kind
    ds = float(np.median(np.diff(s))) or 8.0
    w = max(int(pc["smooth_m"] / ds), 1)
    zs = np.minimum.accumulate(ndi.uniform_filter1d(zb, w, mode="nearest"))   # graded bed, never rising downstream
    lev = np.minimum.accumulate(zs + D)
    k = max(int(pc["step_window_m"] / ds), 1)
    kr = max(int(pc["reach_m"] / ds), k + 1)
    loc = np.r_[(lev[:-k] - lev[k:]) / (k * ds), np.zeros(k)]                  # slope over the next step window
    zpad = np.r_[np.full(kr, lev[0]), lev, np.full(kr, lev[-1])]
    reach = (zpad[:-2 * kr] - zpad[2 * kr:])[: n] / (2 * kr * ds)              # slope over the reach around each point
    steep = rock & (loc > pc["fall_slope"]) & (loc > pc["fall_contrast"] * np.maximum(reach, 1e-4))
    lab, nl = ndi.label(steep)
    for i in range(1, nl + 1):
        j = np.flatnonzero(lab == i)
        a, b = int(j[0]), min(int(j[-1]) + k, n - 1)
        drop = float(lev[a] - lev[b])
        need = max(pc["fall_min_m"], min(pc["fall_min_w"] * float(W[a]), pc["fall_min_cap_m"]))
        if drop < need:
            continue
        lev[a + 1: b + 1] = np.minimum(lev[a + 1: b + 1], lev[b])               # the whole drop at the lip
        kind[a] = KIND["fall"]
        kind[a + 1: b + 1] = KIND["river"]
    rap = rock & (loc > pc["rapid_slope"]) & (kind == KIND["river"])
    kind[rap] = KIND["rapid"]
    return lev, kind


def build_channels(T, h, Q, A, W, D, lake, lake_level, sea, cfg, tide_hw, log=print):
    """Water level, kind and vectors along every channel. Returns rasters wl, kind (on channel cells) and vectors."""
    c, pc = cfg["channel"], cfg["profile"]
    dx = float(T["dx"])
    ny, nx = h.shape
    x0, z0 = float(T["x0"]), float(T["z0"])
    recv = T["recv"]
    ok = (A >= c["min_km2"]) & ~sea & ~lake
    order = depth_order(recv)
    chains = channel_chains(A, recv, ok, order)
    sed = T["sed"]
    rock = (sed < pc["rock_sed_m"]).ravel()
    hf, Qf, Wf, Df = h.ravel(), Q.ravel(), W.ravel(), D.ravel()
    lvlf = lake_level.ravel()
    seaf, lakef = sea.ravel(), lake.ravel()
    level = np.full(h.size, np.nan)
    kindr = np.zeros(h.size, np.int8)
    # process chains from the largest flow down? No: levels need the downstream level first, so outlets first.
    cend = np.array([ch[0][-1] for ch in chains]) if chains else np.zeros(0, int)
    pri = np.argsort(order.ravel()[cend])                       # chains nearest their outlet first
    vecs = []
    hw = tide_hw.ravel()
    for ci in pri:
        cells, into = chains[ci]
        zb = hf[cells].astype(np.float64)
        rr, cc = np.divmod(cells, nx)
        s = np.r_[0, np.cumsum(np.hypot(np.diff(rr), np.diff(cc)) * dx)]
        lev, kind = profile_levels(zb, s, Df[cells], Wf[cells], rock[cells], pc)
        # never below what it runs into
        if into >= 0 and seaf[into]:
            floor_l = 0.0
        elif into >= 0 and lakef[into]:
            floor_l = float(lvlf[into])
        elif into >= 0 and np.isfinite(level[into]):
            floor_l = float(level[into])
        else:
            floor_l = -np.inf
        lev = np.maximum(lev, floor_l)
        # never above the ground beside it by more than the bankfull margin: the bed is cut to fit later
        # tidal reach: below high water the river stands at mean sea level
        tidal = lev - Df[cells] < hw[cells]
        if into >= 0 and (seaf[into] or kindr[into] == KIND["tidal"]):
            # tidal from the mouth up to the first point whose bed stands above high water
            t = np.zeros(len(cells), bool)
            for k in range(len(cells) - 1, -1, -1):
                if zb[k] - 0.0 > hw[cells[k]] and lev[k] > hw[cells[k]]:
                    break
                t[k] = True
            tidal = t
        else:
            tidal = np.zeros(len(cells), bool)
        lev = np.where(tidal, 0.0, lev)
        kind = np.where(tidal, KIND["tidal"], kind)
        level[cells] = lev
        kindr[cells] = kind
        X = x0 + (cc + 0.5) * dx
        Y = z0 + (rr + 0.5) * dx
        V = np.c_[X, Y, Wf[cells] / 2, Df[cells], lev, kind, Qf[cells]]
        if into >= 0:
            ri, cj = divmod(int(into), nx)
            end = V[-1].copy()
            end[0], end[1] = x0 + (cj + 0.5) * dx, z0 + (ri + 0.5) * dx
            V = np.vstack([V, end])
        vecs.append(V)
    log(f"channels: {len(chains)} chains, {int(np.isfinite(level).sum())} cells")
    return level.reshape(h.shape), kindr.reshape(h.shape), vecs


def densify(vecs, passes, kinds_keep=True):
    """Round each chain (Chaikin) and resample at 1 m. Kinds are carried by nearest vertex."""
    out = []
    for V in vecs:
        if len(V) < 2:
            continue
        P = smooth_line(V[:, :5].astype(np.float64), passes)
        seg = np.hypot(np.diff(P[:, 0]), np.diff(P[:, 1]))
        s = np.r_[0, np.cumsum(seg)]
        if s[-1] < 1:
            continue
        t = np.arange(0, s[-1], 1.0)
        D = np.stack([np.interp(t, s, P[:, k]) for k in range(5)], 1)
        # the level: a step stays a step (no smoothing across a fall): take the vertex level, monotone
        sv = np.r_[0, np.cumsum(np.hypot(np.diff(V[:, 0]), np.diff(V[:, 1])))]
        sv = sv * (s[-1] / max(sv[-1], 1e-6))
        j = np.clip(np.searchsorted(sv, t, side="right") - 1, 0, len(V) - 1)
        D[:, 4] = np.minimum.accumulate(V[j, 4])
        kind = V[j, 5]
        q = V[j, 6]
        out.append(np.c_[D, kind, q])
    return np.concatenate(out).astype(np.float32) if out else np.zeros((0, 7), np.float32)


# ------------------------------------------------------------------------------------------------ valley floors
def floors(T, h, level, Q, W, Db, chan, lake, sea, units, unit_names, cfg, log=print):
    """Lower the ground beside each river to a floor whose width follows the river and the rock. Never raises ground."""
    fc = cfg["floors"]
    if not fc.get("enabled", True):
        return h, np.zeros(h.shape, np.float32)
    dx = float(T["dx"])
    weak = np.isin(units, [unit_names.index(u) for u in fc["weak"] if u in unit_names])
    hard = np.isin(units, [unit_names.index(u) for u in fc["hard"] if u in unit_names])
    coef = np.where(weak, fc["floor_coef"]["weak"], np.where(hard, fc["floor_coef"]["hard"], fc["floor_coef"]["mid"]))
    fmax = np.where(weak, fc["floor_max_m"]["weak"], np.where(hard, fc["floor_max_m"]["hard"], fc["floor_max_m"]["mid"]))
    src = chan & np.isfinite(level) & (Q >= fc["min_flow"])
    if not src.any():
        return h, np.zeros(h.shape, np.float32)
    half = np.where(src, np.minimum(coef * W, fmax) / 2.0, 0.0)   # floor half width at each channel cell, by its rock
    dist, (ir, ic) = ndi.distance_transform_edt(~src, return_indices=True)
    dist = dist * dx
    hw_ = half[ir, ic]
    fl = level[ir, ic] + fc["floor_above_water_m"] + fc["floor_grade"] * Db[ir, ic] * np.clip(dist / np.maximum(hw_, 1), 0, 1)
    toe = fc["toe_m"]
    # inside the floor: the floor; beyond it the wall foot rises over toe_m to meet the old ground (a concave foot)
    t = np.clip((dist - hw_) / toe, 0, None)
    cap = fl + np.where(dist <= hw_, 0.0, (t ** 2) * toe * 0.5)
    new = np.minimum(h, np.maximum(cap, h - fc["max_cut_m"]))
    keep = sea | lake | (dist > hw_ + 3 * toe)
    new = np.where(keep, h, new)
    cut = (h - new).astype(np.float32)
    log(f"floors: {float((cut > 0.5).sum()) * dx * dx / 1e6:.2f} km2 lowered, mean {float(cut[cut > 0.5].mean()) if (cut > 0.5).any() else 0:.1f} m")
    return new, cut


# ------------------------------------------------------------------------------------------------ tides
def tide_hw(T, cfg, l0, out_dir=OUT):
    """High water above mean sea level on the tile's cells, from the chain's tide map (spring range / 2)."""
    tc = cfg["tide"]
    p = out_dir / tc["file"]
    d = np.load(p)
    if "high_water_m" in d.files:                                # mean high water springs above mean sea level
        rng, share = d["high_water_m"], 1.0
    else:
        rng, share = d["range_spring"], tc["hw_share"]
    dx0 = int(l0["dx"])
    dx = int(T["dx"])
    f = dx0 // dx
    ny, nx = T["h"].shape
    r0, c0 = (int(T["z0"]) - int(l0["z0"])) // dx0, (int(T["x0"]) - int(l0["x0"])) // dx0
    cut = np.nan_to_num(rng[r0:r0 + ny // f + 1, c0:c0 + nx // f + 1], nan=0.0)
    big = ndi.grey_dilation(cut, size=5)                          # inland cells take the nearest coast's range
    up = np.kron(np.where(cut > 0, cut, big), np.ones((f, f)))[:ny, :nx]
    return (share * up).astype(np.float32)


def intertidal(h, sea, hw, cfg, wl, kind):
    """Ground between mean sea level and high water joined to the sea: flats, and salt marsh in the top band."""
    lo, hi = cfg["tide"]["marsh_band_m"]
    low = (h > 0) & (h < hw + hi)
    lab, _ = ndi.label(low | sea)
    ids = np.unique(lab[sea])
    joined = np.isin(lab, ids[ids > 0]) & low
    marsh = joined & (h > hw - lo)
    flat = joined & ~marsh
    kind = np.where(flat & (kind == 0), KIND["flat"], kind)
    kind = np.where(marsh & (kind == 0), KIND["marsh"], kind)
    return kind


# ------------------------------------------------------------------------------------------------ estuary
def main_stem(Q, recv, start, nx, q_min=0.0):
    """Cells from `start` up the river, always to the donor carrying the most water."""
    r = recv.ravel()
    Qf = Q.ravel()
    idx = np.flatnonzero(r >= 0)
    don = np.full(r.size, -1, np.int64)
    o = idx[np.argsort(Qf[idx])]
    don[r[o]] = o                                                # the largest donor wins (written last)
    path = [int(start)]
    while don[path[-1]] >= 0 and Qf[don[path[-1]]] > q_min and len(path) < 100000:
        path.append(int(don[path[-1]]))
    return np.array(path)


def estuary(T, h, Q, W, sea, hw, cfg, log=print):
    """A funnel at each named river mouth (estuary.mouths, world km). The lower valley, cut when the sea stood low and
    drowned when it rose, is filled by tidal mud to the flats' level: below high water the width follows
    W(x) = W0 exp(-x / Lb) from the mouth until it is no wider than end_share times the river's channel. Across
    it: a low-water channel (low_channel_share of the width) cut below mean sea level, mud flats rising to high water,
    salt marsh in the top band at the margins. Ground is only lowered, by at most max_lower_m, and the valley wall
    meets the marsh over toe_m. Returns h and a report."""
    ec = cfg["estuary"]
    if not ec.get("enabled", True) or not ec.get("mouths"):
        return h, []
    dx = float(T["dx"])
    ny, nx = h.shape
    x0, z0 = float(T["x0"]), float(T["z0"])
    rep = []
    h = h.copy()
    for mx, my in ec["mouths"]:
        r0, c0 = int((my * 1000 - z0) // dx), int((mx * 1000 - x0) // dx)
        if not (0 <= r0 < ny and 0 <= c0 < nx):
            continue
        k = int(ec.get("search_m", 600) // dx)
        win = np.s_[max(r0 - k, 0): r0 + k + 1, max(c0 - k, 0): c0 + k + 1]
        cand = np.where(~sea[win] & ndi.binary_dilation(sea[win], iterations=2), Q[win], 0)
        if cand.max() <= 0:
            continue
        rr, cc = np.unravel_index(int(np.argmax(cand)), cand.shape)
        start = (rr + win[0].start) * nx + (cc + win[1].start)
        path = main_stem(Q, T["recv"], start, nx, q_min=0.2 * float(Q.ravel()[start]))
        pr, pc = np.divmod(path, nx)
        sd = np.r_[0, np.cumsum(np.hypot(np.diff(pr), np.diff(pc)) * dx)]
        Wr = float(W.ravel()[start])
        Wx = ec["mouth_width_m"] * np.exp(-sd / (ec["converge_km"] * 1000))
        # the drowned reach ends where the valley floor stands more than max_lower_m over high water: the low stand's
        # cutting reached only so far up a small river (the knickpoint of the last low sea)
        hp = h.ravel()[path]
        hw_p = hw.ravel()[path]
        over = np.flatnonzero(ndi.uniform_filter1d(hp, 9) - hw_p > ec["max_lower_m"])
        L = min(float(sd[over[0]]) if len(over) else float(sd[-1]), ec["max_length_km"] * 1000)
        taper = ec["head_taper_km"] * 1000
        Wx = Wx * np.clip((L - sd) / taper, 0, 1) ** 0.7               # the head narrows quickly to the river (tidal limit)
        keep = (sd <= L) & (Wx > ec["end_share"] * Wr)
        if not keep.any():
            continue
        L = float(sd[keep][-1])
        n = int(keep.sum())
        axis = np.zeros(h.shape, bool)
        axis[pr[:n], pc[:n]] = True
        dist, (ir, ic) = ndi.distance_transform_edt(~axis, return_indices=True)
        dist *= dx
        pos = np.full(h.size, -1, np.int64)
        pos[path[:n]] = np.arange(n)
        j = pos[(ir * nx + ic).ravel()].reshape(h.shape)
        B = np.where(j >= 0, Wx[np.clip(j, 0, n - 1)] / 2.0, 0.0)
        hwl = hw
        u = np.where(B > 0, dist / np.maximum(B, 1.0), np.inf)        # 0 on the axis, 1 at the high-water line
        ch = ec["low_channel_share"]
        depth = ec["channel_depth_m"]
        # a low-water channel, flats rising to high water, marsh at the top
        z = np.where(u <= ch, -depth * (1 - (u / ch) ** 2) - 0.3,
            np.where(u <= ec["marsh_from"], -0.3 + (hwl - ec["marsh_below_hw_m"] + 0.3) * ((u - ch) / (ec["marsh_from"] - ch)) ** 1.5,
                     hwl - ec["marsh_below_hw_m"] + (ec["marsh_below_hw_m"] + 0.05) * (u - ec["marsh_from"]) / (1 - ec["marsh_from"])))
        toe = ec["toe_m"]
        beyond = np.clip((dist - B) / toe, 0, None)
        z = np.where(u <= 1, z, hwl + 0.05 + beyond ** 2 * toe * 0.4)
        inside = (j >= 0) & (dist <= B + 3 * toe)
        new = np.where(inside, np.minimum(h, np.maximum(z, h - ec["max_lower_m"])), h)
        lowered = h - new
        h = new
        rep.append(dict(mouth_x_km=round((x0 + (c0 + 0.5) * dx) / 1000, 2), mouth_y_km=round((z0 + (r0 + 0.5) * dx) / 1000, 2),
                        river_width_m=round(Wr, 1), river_Q_m3s=round(float(Q.ravel()[start]), 2), tidal_length_km=round(L / 1000, 2),
                        width_at_mouth_m=round(float(Wx[0]), 0), lowered_km2=round(float((lowered > 0.3).sum()) * dx * dx / 1e6, 2),
                        lowered_max_m=round(float(lowered.max()), 1), lowered_mean_m=round(float(lowered[lowered > 0.3].mean()) if (lowered > 0.3).any() else 0, 1),
                        high_water_m=round(float(np.median(hw[pr[:n], pc[:n]])), 2)))
    log(f"estuary: {rep}")
    return h, rep


# ------------------------------------------------------------------------------------------------ run
def run(tile, out=None, box_km=None, log=print, l0_dir=None, cfg=None, mouths=None):
    t0 = time.time()
    cfg = cfg or load_cfg()
    if mouths:
        cfg["estuary"]["mouths"] = mouths
    from sim.tectonics import load_config
    pcfg = load_config()
    l0_dir = Path(l0_dir or OUT / "planet")
    T = dict(np.load(tile))
    l0 = np.load(l0_dir / "L0_64.npz")
    stats = dict(tile=str(tile), stages={})

    def mark(stage, t, **kw):
        stats["stages"][stage] = dict(seconds=round(time.time() - t, 1), peak_gb=round(peak_gb(), 2), **kw)
        log(f"{stage}: {stats['stages'][stage]}")

    t = time.time()
    Qn, Q, A, info = flows(T, cfg, pcfg, l0_dir, log)
    mark("flows", t, **info)
    W, Db, D = geometry(Q, cfg)
    h = T["h"].astype(np.float64)
    sea = T["ocean"].astype(bool)
    t = time.time()
    h, lake, lake_level, lrep = lakes(T, l0, cfg, h, log)
    mark("lakes", t, lakes=lrep)
    hw = tide_hw(T, cfg, l0)
    t = time.time()
    h_e, erep = estuary(T, h, Q, W, sea, hw, cfg, log)
    est_cut = (h - h_e).astype(np.float32)
    h = h_e
    sea = ndi.binary_propagation(sea, mask=sea | (h < 0))          # the drowned funnel's channel joins the sea
    mark("estuary", t, estuaries=erep)
    t = time.time()
    level, kind, vecs = build_channels(T, h, Q, A, W, D, lake, lake_level, sea, cfg, hw, log)
    mark("channels", t)
    unit_names = list(pcfg["rock"]["units"])
    t = time.time()
    chan = np.isfinite(level)
    h2, cut = floors(T, h, level, Q, W, Db, chan, lake, sea, T["units"], unit_names, cfg, log)
    mark("floors", t, km2=round(float((cut > 0.5).sum()) * 64 / 1e6, 2))
    cut = (cut + est_cut).astype(np.float32)
    # the bed under the channel cells, the water surface
    bed = np.where(chan, np.minimum(h2, level - D), h2)
    wl = np.where(chan, level, np.nan)
    wl = np.where(lake, lake_level, wl)
    wl = np.where(sea, 0.0, wl)
    kind = np.where(lake, KIND["lake"], kind)
    kind = np.where(sea, KIND["sea"], kind)
    kind = intertidal(h2, sea, hw, cfg, wl, kind)
    V = densify(vecs, cfg["channel"]["smooth_passes"])
    name = Path(tile).stem.replace("L1_", "")
    out = Path(out or OUT / "water" / f"{name}_water.npz")
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out, h=h2.astype(np.float32), wl=wl.astype(np.float32), bed=bed.astype(np.float32), kind=kind.astype(np.int8),
                        Q=Q, Qn=Qn, A=A, width=np.where(chan, W, 0).astype(np.float32), cut=cut, hw=hw, lake=lake,
                        lake_level=lake_level, V=V, x0=T["x0"], z0=T["z0"], dx=T["dx"])
    stats["seconds"] = round(time.time() - t0, 1)
    stats["peak_gb"] = round(peak_gb(), 2)
    out.with_suffix(".json").write_text(json.dumps(stats, indent=1))
    log(f"wrote {out} in {stats['seconds']} s, peak {stats['peak_gb']} GB")
    return out


if __name__ == "__main__":
    a = sys.argv[1:]
    box, mouths = None, []
    while "--mouth" in a:
        i = a.index("--mouth")
        mouths.append([float(v) for v in a[i + 1].split(",")])
        del a[i:i + 2]
    if "--box" in a:
        i = a.index("--box")
        box = tuple(float(v) for v in a[i + 1].split(","))
        del a[i:i + 2]
    if not a:
        sys.exit(__doc__)
    run(a[0], a[1] if len(a) > 1 else None, box, mouths=mouths)


def writer_context(ctx, water_path, sl, log=print):
    """Hand the water stage to the block writer (render/tile.py, --water): the ground after floors and sills, the lakes
    at their held levels, and every channel as 1 m points (x, y, half width, depth, level). Creeks are in the same list,
    so the writer's own creek tracing is switched off."""
    Wt = np.load(water_path)
    ctx["h"] = Wt["h"][sl].astype(np.float32)
    ctx["lake"] = Wt["lake"][sl]
    ctx["lake_level"] = np.where(ctx["lake"], Wt["lake_level"][sl], np.nan).astype(np.float32)
    V = Wt["V"]
    ny, nx = ctx["h"].shape
    x1, z1 = ctx["x0"] + nx * 8, ctx["z0"] + ny * 8
    inside = (V[:, 0] > ctx["x0"]) & (V[:, 0] < x1) & (V[:, 1] > ctx["z0"]) & (V[:, 1] < z1)
    V = V[inside]
    ci = np.clip(((V[:, 0] - ctx["x0"]) / 8).astype(int), 0, nx - 1)
    ri = np.clip(((V[:, 1] - ctx["z0"]) / 8).astype(int), 0, ny - 1)
    V = V[~(ctx["ocean"][ri, ci] & (V[:, 4] < 0.3))]
    ctx["rivers"] = V[:, :5].astype(np.float32)
    ctx["creeks"] = np.zeros((0, 5), np.float32)
    ctx["water_source"] = str(water_path)
    log(f"water stage {water_path}: {len(V)} channel points")
