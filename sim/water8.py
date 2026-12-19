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
kind (0 dry, 1 river, 2 lake, 3 sea, 4 tidal, 5 rapid, 6 fall, 7 salt marsh, 8 tidal flat, 9 fen), Q (life-size m3/s), Qn (natural),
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
KIND = dict(dry=0, river=1, lake=2, sea=3, tidal=4, rapid=5, fall=6, marsh=7, flat=8, fen=9, sandflat=10)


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


def place_inflow(T, local, A, l0_dir, rb, inward):
    """Water the 64 m rivers carry into the tile across its edge, put on the 8 m valley line a few 64 m cells inside:
    each 64 m river is followed `inward` cells down its 64 m path from where it enters, and its natural flow is added to
    the 8 m cell that drains the most inside that 64 m cell. (The 8 m pass puts it on the lowest cell of the first 64 m
    cell, which can drain the wrong way: on the dry-side tile it sent West's dry-side river 12 km south.)"""
    l0 = np.load(l0_dir / "L0_64.npz")
    dx0, dx = int(l0["dx"]), int(T["dx"])
    f = dx0 // dx
    ny, nx = local.shape
    r0, c0 = (int(T["z0"]) - int(l0["z0"])) // dx0, (int(T["x0"]) - int(l0["x0"])) // dx0
    r1, c1 = r0 + ny // f, c0 + nx // f
    recv = l0["recv"].ravel()
    NX = l0["recv"].shape[1]
    inside = np.zeros(l0["recv"].shape, bool)
    inside[r0:r1, c0:c1] = True
    ring = ndi.binary_dilation(inside) & ~inside & ~l0["ocean"]
    cells = np.flatnonzero(ring)
    rc = recv[cells]
    ok = rc >= 0
    cells, rc = cells[ok], rc[ok]
    into = inside.ravel()[rc]
    qn = unboost(l0["q"].ravel().astype(np.float64) / YEAR, rb)
    local = local.copy()
    total = 0.0
    for src, dst in zip(cells[into], rc[into]):
        q_in = float(qn[src])
        if q_in <= 1e-4:
            continue
        j = int(dst)
        for _ in range(inward):                                    # a few 64 m cells down the river, inside the tile
            nj = int(recv[j])
            if nj < 0 or not inside.ravel()[nj] or l0["ocean"].ravel()[nj]:
                break
            j = nj
        rr, cc = (j // NX - r0) * f, (j % NX - c0) * f
        blk = A[rr:rr + f, cc:cc + f]
        if blk.size == 0:
            continue
        a, b = np.unravel_index(int(np.argmax(blk)), blk.shape)
        local[rr + a, cc + b] += q_in
        total += q_in
    return local, total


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
        k = max(int(96 // dx), 3)                                   # the 8 m pass puts the 64 m inflow on cells near the rim
        rim[:k], rim[-k:], rim[:, :k], rim[:, -k:] = True, True, True, True
        med = np.median(local[local > 0]) if (local > 0).any() else 0.0
        inflow = rim & (local > 50 * med) & ~T["ocean"]
        info["inflow_8m_pass_m3s"] = round(float(local[inflow].sum()), 3)
        scale = np.where(inflow, 0.0, rat)                          # the 8 m pass's inflow is taken out and put back below
        info["inflow_m3s"] = 0.0
        local = local * scale
        info.update(runoff_ratio_mean=round(float(rat[~T["ocean"]].mean()), 3), whole_map_runoff_old_m=round(mo, 4),
                    whole_map_runoff_new_m=round(mn, 4))
        local, placed = place_inflow(T, local, A, l0_dir, rb, cfg["flow"]["inflow_in_cells"])
        info["inflow_m3s"] = round(placed, 3)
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
    """Lakes at the 64 m level (the lead's ruling, 19 December: the level wins over the outline). A lake's surface is flat
    at its outlet's sill. For each 64 m lake (min_km2 and up): the water stands at the 64 m level and fills the ground
    under that level joined to the 64 m outline, whatever outline the 8 m ground gives. If that water would run away
    (off the window, into the sea, or over max_area_ratio x the 64 m area), a rock lip of at most lip_max_m is put on the
    outlet; if that is not enough the lake keeps the tile's own level and is reported. No other fill. Lakes joined at one
    level are one lake. The tile's own lakes the 64 m map lacks keep their level (own_min_km2 and up); smaller hollows
    are filled to their spill as fen. Returns h, the lake mask, the level raster (NaN off lakes), the fill raster (m
    added), a report per lake, totals, and the fen mask."""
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
    h = h.copy()
    fill = np.zeros(h.shape, np.float32)
    rep = []
    recv = T["recv"].ravel()
    near_c = max(1, int(round(lc["near_m"] / dx)))
    covered = np.zeros(h.shape, bool)
    for i in range(1, n0 + 1):
        m0 = lab0 == i
        if m0.sum() * dx0 * dx0 / 1e6 < lc["min_km2"]:
            continue
        target = float(np.median(lv0[m0]))
        # the outline: the 64 m lake share read on to 8 m and smoothed over half a 64 m cell (no staircase)
        b64 = ndi.find_objects(m0.astype(np.int8))[0]
        p64 = 3
        s64 = np.s_[max(b64[0].start - p64, 0): b64[0].stop + p64, max(b64[1].start - p64, 0): b64[1].stop + p64]
        share = ndi.zoom(m0[s64].astype(np.float32), f, order=1, grid_mode=True, mode="nearest")
        share = ndi.gaussian_filter(share, 0.5 * f)
        up0 = np.zeros((ny, nx), bool)
        rr0, cc0 = s64[0].start * f, s64[1].start * f
        hh_, ww_ = min(share.shape[0], ny - rr0), min(share.shape[1], nx - cc0)
        up0[rr0:rr0 + hh_, cc0:cc0 + ww_] = share[:hh_, :ww_] > 0.5
        if not up0.any():
            continue
        if (mask & up0).sum() > 0.5 * up0.sum():                    # joined to a lake already made at this level: one lake
            rep.append(dict(km2_64=round(float(m0.sum()) * dx0 * dx0 / 1e6, 3), level_64=round(target, 1), held=True, joined=True,
                            x_km=round((x0 + float(np.mean(np.nonzero(up0)[1])) * dx) / 1000, 2),
                            y_km=round((z0 + float(np.mean(np.nonzero(up0)[0])) * dx) / 1000, 2)))
            continue
        b0 = ndi.find_objects(up0.astype(np.int8))[0]
        pad = int(lc["search_m"] / dx)
        sl = np.s_[max(b0[0].start - pad, 0): b0[0].stop + pad, max(b0[1].start - pad, 0): b0[1].stop + pad]
        o = up0[sl]
        hs = h[sl]
        sea_s = T["ocean"][sl]
        near = ndi.binary_dilation(o, iterations=near_c)
        before = float(np.median(surf8[sl][o & lake8[sl]])) if (o & lake8[sl]).any() else float(hs[o].min())
        area64 = float(m0.sum()) * dx0 * dx0

        def flood(hh):
            under = hh < target
            lab, _ = ndi.label(under)
            ids = np.unique(lab[o & under])
            R = np.isin(lab, ids[ids > 0])
            edge = R[0].any() or R[-1].any() or R[:, 0].any() or R[:, -1].any()
            leak = edge or (R & sea_s).any() or R.sum() * dx * dx > lc["max_area_ratio"] * area64
            return R, leak

        R, leak = flood(hs)
        lip_m, held = 0.0, True
        add = np.zeros(hs.shape)
        if leak:
            # the outlet: down the flow from the lake's lowest point to the first cell past `near`: put a rock lip there
            # at the level, if a lip of at most lip_max_m does it (a lake's surface is flat at its outlet's sill)
            cand = np.flatnonzero((o & (hs < target)).ravel())
            lip = None
            if len(cand):
                k_ = cand[np.argmin(hs.ravel()[cand])]
                j = int((k_ // o.shape[1] + sl[0].start) * nx + k_ % o.shape[1] + sl[1].start)
                path = []
                for _ in range(5000):
                    r_, c_ = divmod(j, nx)
                    lr, lc_ = r_ - sl[0].start, c_ - sl[1].start
                    if not (0 <= lr < o.shape[0] and 0 <= lc_ < o.shape[1]):
                        break
                    if not near[lr, lc_]:
                        path.append((lr, lc_))
                        if len(path) >= 3:
                            break
                    j = int(recv[j])
                    if j < 0:
                        break
                if path:
                    lipm = np.zeros(hs.shape, bool)
                    for pr_, pc_ in path:
                        lipm[pr_, pc_] = True
                    lipm = ndi.binary_dilation(lipm, iterations=2)
                    add = np.where(lipm, np.maximum(target + 0.05 - hs, 0.0), 0.0)
                    lip_m = float(add.max())
            if lip_m <= lc["lip_max_m"] and lip_m > 0:
                R, leak = flood(hs + add)
            held = not leak
        if held:
            hs += add
            fill[sl] += add.astype(np.float32)
            mask[sl] |= R
            level[sl][R] = target
        else:
            own = near & lake8[sl]                                     # the tile's own lake there, at its own level
            if own.any():
                mask[sl] |= own
                level[sl][own] = float(np.median(surf8[sl][own]))
            R = own
        covered[sl] |= near
        rep.append(dict(km2_64=round(area64 / 1e6, 3), km2_8=round(float(R.sum()) * dx * dx / 1e6, 3),
                        area_ratio=round(float(R.sum()) * dx * dx / area64, 2), level_64=round(target, 1),
                        level_8_before=round(before, 1), held=bool(held), lip_rock_m=round(lip_m, 1) if held else 0.0,
                        lip_needed_m=round(lip_m, 1),
                        x_km=round((x0 + float(np.mean(np.nonzero(up0)[1])) * dx) / 1000, 2),
                        y_km=round((z0 + float(np.mean(np.nonzero(up0)[0])) * dx) / 1000, 2)))
    # the 8 m tile's own lakes where the 64 m map has none: those of own_min_km2 and up keep their own level; smaller ones
    # (hollows the 8 m pass left on valley floors: no ice, no landslide made them) are filled to their spill as fen
    labx, nxl = ndi.label(lake8 & ~covered & ~T["ocean"])
    own, kept, fen = 0.0, 0, np.zeros(h.shape, bool)
    for k, s_ in enumerate(ndi.find_objects(labx), 1):
        mk = labx[s_] == k
        lv = float(np.median(surf8[s_][mk]))
        if mk.sum() * dx * dx / 1e6 >= lc["own_min_km2"]:
            level[s_][mk] = lv
            mask[s_] |= mk
            own += float(mk.sum()) * dx * dx / 1e6
            kept += 1
        else:
            add = np.where(mk, np.maximum(lv - h[s_], 0.0), 0.0)
            h[s_] += add
            fill[s_] += add.astype(np.float32)
            fen[s_] |= mk
    log(f"lakes: {sum(r['held'] for r in rep)} of {len(rep)} held at the 64 m level, {sum(r.get('lip_rock_m', 0) > 0 for r in rep)} with a rock lip; "
        f"{kept} of the tile's own lakes kept ({own:.2f} km2), {nxl - kept} small hollows filled as fen ({fen.sum() * dx * dx / 1e6:.2f} km2)")
    return h, mask, level, fill, rep, dict(own_lakes=kept, own_lakes_km2=round(own, 3), fen_hollows=int(nxl - kept),
                                           fen_km2=round(float(fen.sum()) * dx * dx / 1e6, 3)), fen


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


def profile_levels(zb, s, D, W, rock, pc, hardness=None, hardbed=None):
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
    if hardness is not None:
        # falls at rock contacts: where a river on bare rock leaves hard rock for weak rock downstream, the weak rock
        # below wears back faster and the drop of the reach below gathers at the contact (cap-rock falls: Englishman
        # River Falls, Little Qualicum Falls, Niagara). The fall takes the drop the next contact_reach_m makes beyond
        # what that reach's own grade further down would make.
        kc = max(int(pc["contact_reach_m"] / ds), 2)
        for a in np.flatnonzero((hardness[:-1] == 2) & (hardness[1:] == 0) & rock[:-1] & rock[1:]):
            b = min(a + kc, n - 1)
            c_ = min(b + kc, n - 1)
            if b <= a + 1 or kind[a] == KIND["fall"]:
                continue
            grade = (lev[b] - lev[c_]) / max(s[c_] - s[b], ds) if c_ > b else 0.0
            excess = float(lev[a] - lev[b] - grade * (s[b] - s[a]))
            need = max(pc["fall_min_m"], min(pc["fall_min_w"] * float(W[a]), pc["fall_min_cap_m"]))
            if excess < need:
                continue
            drop_to = lev[a] - excess
            lev[a + 1: b + 1] = np.minimum(lev[a + 1: b + 1], np.maximum(drop_to - grade * (s[a + 1: b + 1] - s[a + 1]), lev[b]))
            kind[a] = KIND["fall"]
        lev = np.minimum.accumulate(lev)
    if hardbed is not None and n > 8:
        # falls where a river crosses a hard bed standing proud of its graded profile (the fourth cut's strata): the
        # water runs over the ledge and drops at its downstream edge into a short gorge cut back through the soft beds
        # below, as Elk Falls, Englishman River Falls and Little Qualicum Falls drop off resistant basalt and conglomerate
        wg = max(int(pc["ledge_grade_m"] / ds), 3)
        zg = np.minimum.accumulate(ndi.uniform_filter1d(ndi.minimum_filter1d(zb, wg, mode="nearest"), wg, mode="nearest"))
        proud = (zs - zg > pc["ledge_proud_m"]) & hardbed & (W >= pc["ledge_min_width_m"]) & (kind != KIND["fall"])
        lab, nl = ndi.label(proud)
        for i in range(1, nl + 1):
            j = np.flatnonzero(lab == i)
            b = int(j[-1])
            floor_b = float(zg[b] + D[b])
            drop = float(lev[b] - floor_b)
            if drop < max(pc["fall_min_m"], pc["ledge_min_drop_m"]):
                continue
            lev[b + 1:] = np.minimum(lev[b + 1:], np.maximum(zg[b + 1:] + D[b + 1:], floor_b - 0.0))
            kind[b] = KIND["fall"]
        lev = np.minimum.accumulate(lev)
    # rapids: broken water over rock, measured over two widths at least (a big river's bed is not read cell by cell)
    kw = np.maximum(k, (2 * W / ds).astype(int))
    rough = np.array([(lev[i] - lev[min(i + kw[i], n - 1)]) / max((min(i + kw[i], n - 1) - i) * ds, ds) for i in range(n)])
    rap = rock & (rough > pc["rapid_slope"]) & (kind == KIND["river"])
    kind[rap] = KIND["rapid"]
    return lev, kind


def hard_beds(T, pcfg, log=print):
    """The fourth cut's hard beds (sim/region.py strata_band, `region.relief.strata`) on the tile: they are keyed on world
    position and on the rock's height, so they are worked out again here, not read from the file."""
    from sim.grid import Grid
    from sim.region import strata_band
    from sim.tectonics import World
    rl = pcfg["region"].get("relief") or {}
    if not rl.get("strata"):
        return None
    ny, nx = T["h"].shape
    x0, z0, dx = float(T["x0"]), float(T["z0"]), int(T["dx"])
    w = World(dx, Grid.load(), pcfg, (x0 / 1000, (x0 + nx * dx) / 1000, z0 / 1000, (z0 + ny * dx) / 1000))
    band = strata_band(w, (T["h"] - T["sed"]).astype(np.float64), rl)
    if band is None or band.shape != (ny, nx):
        return None
    hard = (band > 1.0) & (T["sed"] < 1.0)
    log(f"hard beds: {hard.mean() * 100:.0f} % of the tile at the surface")
    return hard


def build_channels(T, h, Q, A, W, D, lake, lake_level, sea, cfg, tide_hw, log=print, hardness=None, hardbed=None):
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
        lev, kind = profile_levels(zb, s, Df[cells], Wf[cells], rock[cells], pc,
                                   None if hardness is None else hardness.ravel()[cells],
                                   None if hardbed is None else hardbed.ravel()[cells])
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
        if tidal.any():
            # a tidal channel is never narrower than its river and widens seaward (the tide's prism grows toward the
            # mouth): W = W_river exp((L - x) / Lb) from the tidal limit (x = L) to the mouth (x = 0), capped
            tc = cfg["tide"]
            xm = s[-1] - s
            Lt = float(xm[tidal].max())
            f = np.where(tidal, np.minimum(np.exp((Lt - xm) / (tc["channel_lb_km"] * 1000)), tc["channel_max_factor"]), 1.0)
            wnew = np.maximum.accumulate(Wf[cells] * f)               # never narrower downstream
            Wf[cells] = np.where(tidal, wnew, Wf[cells])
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


def river_vectors(T, level, kind, Q, W, D, big, kinds, log=print):
    """Rivers of the river step's width and up keep the bends it drew (riv_* vectors, 1 m apart after densifying);
    each point takes width, depth, life-size flow, level and kind from the nearest big channel cell of this stage.
    Returns rows (x, y, half width, depth, level, kind, Q) and the line ids."""
    names = [str(k) for k in T["riv_kinds"]]
    want = [names.index(k) for k in kinds if k in names]
    keep = np.isin(T["riv_kind"], want) & (T["riv_width"] > 0)
    if not keep.any() or not big.any():
        return np.zeros((0, 7), np.float32)
    dx = float(T["dx"])
    x0, z0 = float(T["x0"]), float(T["z0"])
    br, bc = np.nonzero(big)
    tree = cKDTree(np.c_[x0 + (bc + 0.5) * dx, z0 + (br + 0.5) * dx])
    X, Y, Ln = T["riv_x"], T["riv_y"], T["riv_line"]
    out = []
    for line in np.unique(Ln[keep]):
        j = np.flatnonzero((Ln == line) & keep)
        if len(j) < 2:
            continue
        P = np.c_[X[j], Y[j]].astype(np.float64)
        seg = np.hypot(np.diff(P[:, 0]), np.diff(P[:, 1]))
        s = np.r_[0, np.cumsum(seg)]
        if s[-1] < 2:
            continue
        t = np.arange(0, s[-1], 1.0)
        xx, yy = np.interp(t, s, P[:, 0]), np.interp(t, s, P[:, 1])
        d, k = tree.query(np.c_[xx, yy])
        ok = d < 3 * dx
        if ok.sum() < 2:
            continue
        r, c = br[k], bc[k]
        lev = level[r, c].astype(np.float64)
        if lev[0] < lev[-1]:                                       # the line may run either way: keep it downstream
            xx, yy, lev, r, c, ok = xx[::-1], yy[::-1], lev[::-1], r[::-1], c[::-1], ok[::-1]
        lev = np.minimum.accumulate(lev)
        rows = np.c_[xx, yy, W[r, c] / 2, D[r, c], lev, kind[r, c], Q[r, c]][ok]
        out.append(rows)
    V = np.concatenate(out).astype(np.float32) if out else np.zeros((0, 7), np.float32)
    log(f"rivers on the river step's bends: {len(V)} points")
    return V


def bend(P, t, V, b):
    """Bends where the valley floor has room: a sine of wavelength wl_widths x the river's width along the line, its
    amplitude amp_widths x the width at most and never more than room_share of the room to the valley wall (so a river
    confined by its walls stays straight, as in a gorge; one on a wide floor meanders, as the Cowichan below Skutz Falls).
    Ends stay put. Phase keyed on world position."""
    w = 2.0 * float(np.median(V[:, 2]))
    if w < b["min_width_m"]:
        return P
    room = b["room"]
    dx, x0, z0 = b["dx"], b["x0"], b["z0"]
    ny, nx = room.shape
    ri = np.clip(((P[:, 1] - z0) // dx).astype(int), 0, ny - 1)
    ci = np.clip(((P[:, 0] - x0) // dx).astype(int), 0, nx - 1)
    rm = ndi.uniform_filter1d(room[ri, ci], max(int(4 * w), 3), mode="nearest")
    amp = np.clip(np.minimum(b["amp_widths"] * w, b["room_share"] * rm - w / 2), 0, None)
    amp = ndi.uniform_filter1d(amp, max(int(4 * w), 3), mode="nearest")
    ends = np.minimum(np.minimum(t, t[-1] - t) / max(2 * w * b["wl_widths"] / 4, 40.0), 1.0)
    amp = amp * ends
    if b.get("_tidal") is not None and len(b["_tidal"]) == len(amp) and w >= b.get("wander_max_width_m", 15):
        amp = amp * ~b["_tidal"]                                     # big tidal reaches keep their line; creeks wander
    lam = b["wl_widths"] * w
    phase = (P[0, 0] * 0.0137 + P[0, 1] * 0.0091) % (2 * np.pi)
    tx, ty = np.gradient(P[:, 0]), np.gradient(P[:, 1])
    tn = np.hypot(tx, ty) + 1e-9
    off = amp * np.sin(2 * np.pi * t / lam + phase)
    if b.get("wander_m", 0) > 0 and w < b.get("wander_max_width_m", 15):
        # small streams on open ground also wander over a few hundred metres (two waves of unrelated length)
        a2 = np.clip(np.minimum(b["wander_m"], b["room_share"] * rm - w), 0, None) * ends
        a2 = ndi.uniform_filter1d(a2, 50, mode="nearest")
        off = off + a2 * (0.7 * np.sin(2 * np.pi * t / b["wander_wl_m"] + 1.7 * phase)
                          + 0.3 * np.sin(2 * np.pi * t / (0.41 * b["wander_wl_m"]) + 2.9 * phase))
    Q2 = np.c_[P[:, 0] - ty / tn * off, P[:, 1] + tx / tn * off]
    if b.get("oxbows") is not None and w >= b["oxbow_min_width_m"]:
        # abandoned loops: at every oxbow_every-th apex where the bend is full, a crescent cut off just outside it
        ph = (2 * np.pi * t / lam + phase) % (2 * np.pi)
        apex = np.flatnonzero((np.abs(ph - np.pi / 2) < np.pi / lam) | (np.abs(ph - 3 * np.pi / 2) < np.pi / lam))
        apex = apex[np.r_[True, np.diff(apex) > 2]] if len(apex) else apex
        for k, i in enumerate(apex):
            if k % b["oxbow_every"] != 1 or amp[i] < 1.5 * w:
                continue
            sgn = np.sign(off[i])
            nx_, ny_ = -ty[i] / tn[i] * sgn, tx[i] / tn[i] * sgn
            u = (np.sin(Q2[i, 0] * 0.0113 + Q2[i, 1] * 0.0171) * 43758.5453) % 1.0   # position-keyed draws
            v = (np.sin(Q2[i, 0] * 0.0197 - Q2[i, 1] * 0.0089) * 24634.6345) % 1.0
            r = lam / 4.0 * (0.7 + 0.6 * u)                         # loops of different size,
            span = 1.4 + 1.2 * v                                    # partly silted up at different lengths,
            tilt = (u - 0.5) * 1.2                                  # and left at different angles
            ex = 1.0 + 0.5 * v                                      # elongated along the old channel
            cx, cy = Q2[i, 0] + nx_ * (r + 1.5 * w), Q2[i, 1] + ny_ * (r + 1.5 * w)
            ang0 = np.arctan2(-ny_, -nx_) + tilt
            a = np.linspace(-span, span, 80)
            lx, ly = r * np.cos(a), ex * r * np.sin(a)
            ca, sa = np.cos(ang0), np.sin(ang0)
            b["oxbows"].append((np.c_[cx + ca * lx - sa * ly, cy + sa * lx + ca * ly], w * (0.6 + 0.3 * u),
                                float(V[min(i, len(V) - 1), 4])))
    return Q2


def densify(vecs, passes, round_widths=1.5, bends=None):
    """Round each chain (Chaikin), resample at 1 m, and round it again over round_widths x its width (a 40 m river
    bends over about 60 m, not at every 8 m cell); the ends stay put so chains still meet. Kinds by nearest vertex."""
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
        sig = float(np.clip(round_widths * 2 * np.median(V[:, 2]), 0, 60))
        if sig > 4 and len(D) > 8:
            ramp = np.minimum(np.minimum(t, t[-1] - t) / (2 * sig), 1.0)          # 0 at the ends, 1 inside
            for k in (0, 1):
                sm = ndi.gaussian_filter1d(D[:, k], sig, mode="nearest")
                D[:, k] = (1 - ramp) * D[:, k] + ramp * sm
        if bends is not None and len(D) > 16:
            sv0 = np.r_[0, np.cumsum(np.hypot(np.diff(V[:, 0]), np.diff(V[:, 1])))]
            sv0 = sv0 * (s[-1] / max(sv0[-1], 1e-6))
            kt = V[np.clip(np.searchsorted(sv0, t, side="right") - 1, 0, len(V) - 1), 5]
            bends["_tidal"] = ndi.binary_dilation(kt == KIND["tidal"], iterations=40)   # tidal reaches keep their line
            D[:, :2] = bend(D[:, :2], t, V, bends)
            wv = 2.0 * float(np.median(V[:, 2]))
            if wv >= bends.get("sinu_min_width_m", 15) and t[-1] > 20 * wv:
                # sinuosity over windows of 20 widths along the chain
                step = max(int(20 * wv), 2)
                for i0 in range(0, len(D) - step, step):
                    seg = D[i0:i0 + step + 1, :2]
                    arc = float(np.hypot(*np.diff(seg, axis=0).T).sum())
                    chord = float(np.hypot(*(seg[-1] - seg[0])))
                    if chord > 0:
                        bends.setdefault("sinu", []).append((wv, arc / chord))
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
    """Lower the ground beside each river to a floor whose width follows the river and the rock; big rivers get a meander
    belt floor and low natural levees (the only ground raised here, by at most levee_m)."""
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
    bc = fc.get("belt") or {}
    if bc:                                                          # big rivers sweep a meander belt several widths wide
        coef = np.where(W >= bc["min_width_m"], np.maximum(coef, bc["widths"]), coef)
        fmax = np.where(W >= bc["min_width_m"], np.maximum(fmax, bc["max_m"]), fmax)
    half = np.where(src, np.minimum(coef * W, fmax) / 2.0, 0.0)   # floor half width at each channel cell, by its rock
    dist, (ir, ic) = ndi.distance_transform_edt(~src, return_indices=True)
    dist = dist * dx
    hw_ = half[ir, ic]
    base = np.where(src, np.maximum(h, level + fc["floor_above_water_m"]), 0.0)   # the river's own ground, or over its water
    fl = base[ir, ic] + fc["floor_grade"] * Db[ir, ic] * np.clip(dist / np.maximum(hw_, 1), 0, 1)
    # planation from the valley bottom outward: inside the floor's width, ground standing at most relief_m (by rock) over
    # the floor is planed to it; the next toe_rise_m blend into the wall; spurs and hillsides higher than that stay
    rel = np.where(weak, fc["relief_m"]["weak"], np.where(hard, fc["relief_m"]["hard"], fc["relief_m"]["mid"]))
    rel = rel[ir, ic]
    above = h - fl
    inside = (dist <= hw_) & ~sea & ~lake
    t = np.clip((above - rel) / fc["toe_rise_m"], 0.0, 1.0)
    new = np.where(inside & (above > 0), fl + np.where(above <= rel, 0.0, t * above), h)
    dz = ndi.gaussian_filter(h - new, 1.0)                                    # no sharp steps where neighbours differ
    new = np.where(inside | (dz > 0.05), h - np.minimum(dz, fc["max_cut_m"]), h)
    new = np.where(sea | lake, h, np.minimum(new, h))
    if bc:
        # natural levees where the floor is wide: the bank built a little over the floor by overbank sand, highest at the
        # bank and gone within a few channel widths (the lower Cowichan's and the Nisqually's are 0.5 to 1 m)
        wide = (hw_ >= 2 * W[ir, ic]) & (W[ir, ic] >= bc["min_width_m"])
        e = dist - W[ir, ic] / 2.0
        lev_h = bc["levee_m"] * np.clip(1 - e / (bc["levee_widths"] * W[ir, ic]), 0, 1) * (e > 0)
        new = np.where(wide & inside & ~sea & ~lake, new + lev_h, new)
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


def intertidal(h, sea, hw, cfg, wl, kind, chan, dx):
    """Ground between mean sea level and high water joined to the sea, near a river mouth (within mouth_reach_m of a
    channel): mud flats, and salt marsh in the top band. The open shore's flats and marsh are the coast stage's work
    (West's coast, iteration 3), so they are left unmarked here."""
    lo, hi = cfg["tide"]["marsh_band_m"]
    low = (h > 0) & (h < hw + hi)
    lab, _ = ndi.label(low | sea)
    ids = np.unique(lab[sea])
    joined = np.isin(lab, ids[ids > 0]) & low
    near = ndi.distance_transform_edt(~(chan & (np.nan_to_num(wl, nan=1e9) <= hw + 0.5))) * dx <= cfg["tide"]["mouth_reach_m"]
    joined &= near
    marsh = joined & (h > cfg["estuary"]["neap_share"] * hw)          # salt marsh lies between neap and spring high water
    flat = joined & ~marsh
    kind = np.where(flat & (kind == 0), KIND["flat"], kind)
    kind = np.where(marsh & (kind == 0), KIND["marsh"], kind)
    return kind


# ------------------------------------------------------------------------------------------------ estuary
def upstream_of(recv, start):
    """Cells whose downstream path passes through `start` (flat bool), by pointer doubling."""
    anc = recv.ravel().astype(np.int64).copy()
    hit = np.zeros(anc.size, bool)
    hit[start] = True
    for _ in range(64):
        live = anc >= 0
        if not live.any():
            break
        a = anc[live]
        hit[live] |= hit[a]
        anc[live] = anc[a]
    return hit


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


def _reach(h, path, sd, W0, Wr, hw, ec, dx):
    """Width below high water along a path from its mouth, and how far the drowned reach runs: W0 exp(-x / Lb), until
    the valley floor stands max_lower_m over high water (the low stand's cutting reached only so far up a small river:
    the knickpoint of the last low sea), narrowing over head_taper_km to end_share x the river."""
    Wx = W0 * np.exp(-sd / (ec["converge_km"] * 1000))
    hp = h.ravel()[path]
    over = np.flatnonzero(ndi.uniform_filter1d(hp, 9) - hw.ravel()[path] > ec["max_lower_m"])
    L = min(float(sd[over[0]]) if len(over) else float(sd[-1]), ec["max_length_km"] * 1000)
    Wx = Wx * np.clip((L - sd) / (ec["head_taper_km"] * 1000), 0, 1) ** 0.7
    keep = (sd <= L) & (Wx > ec["end_share"] * Wr)
    n = int(np.flatnonzero(keep)[-1]) + 1 if keep.any() else 0
    return Wx, n


def _drown(h, hw, pr, pc, sd, Wx, n, ec, x0, z0, dx, phase):
    """Shape one drowned reach along cells (pr, pc)[:n]: a smooth axis, a low-water channel swinging across mud flats,
    salt marsh at the margins, valley sides at side_deg. Ground is only lowered. Returns the new ground."""
    ny, nx = h.shape
    sm = ec["axis_smooth_m"] / dx
    ax_x = ndi.gaussian_filter1d(x0 + (pc[:n] + 0.5) * dx, sm, mode="nearest")
    ax_y = ndi.gaussian_filter1d(z0 + (pr[:n] + 0.5) * dx, sm, mode="nearest")
    sa = np.r_[0, np.cumsum(np.hypot(np.diff(ax_x), np.diff(ax_y)))]
    if sa[-1] < 4 * dx:
        return h
    tt = np.arange(0, sa[-1], 2.0)
    AX, AY = np.interp(tt, sa, ax_x), np.interp(tt, sa, ax_y)
    Bt = np.interp(tt, sd[:n] * sa[-1] / max(sd[n - 1], 1.0), Wx[:n]) / 2.0
    reach = float(Bt.max()) + ec["side_reach_m"]
    rlo = max(int((AY.min() - reach - z0) // dx), 0)
    rhi = min(int((AY.max() + reach - z0) // dx) + 1, ny)
    clo = max(int((AX.min() - reach - x0) // dx), 0)
    chi = min(int((AX.max() + reach - x0) // dx) + 1, nx)
    sub = np.s_[rlo:rhi, clo:chi]
    gy, gx = np.mgrid[rlo:rhi, clo:chi]
    dist, jj = cKDTree(np.c_[AX, AY]).query(np.c_[x0 + (gx.ravel() + 0.5) * dx, z0 + (gy.ravel() + 0.5) * dx],
                                            distance_upper_bound=reach)
    far = ~np.isfinite(dist)
    jj = np.where(far, 0, jj)
    dist = np.where(far, 1e9, dist).reshape(gy.shape)
    B = Bt[jj].reshape(gy.shape)
    hs = h[sub]
    hwl = hw[sub]
    u = dist / np.maximum(B, 1.0)                                   # 0 on the axis, 1 at the high-water line
    ch, depth = ec["low_channel_share"], ec["channel_depth_m"]
    mf, mb = ec["marsh_from"], ec["marsh_below_hw_m"]
    # the low-water channel swings across its flats (the Deben's at about ten channel widths a bend), and the marsh edge
    # is ragged; both keyed on world position so neighbouring tiles agree
    tx, ty = np.gradient(AX), np.gradient(AY)
    tn = np.hypot(tx, ty) + 1e-9
    vx = x0 + (gx + 0.5) * dx - AX[jj].reshape(gy.shape)
    vy = z0 + (gy + 0.5) * dx - AY[jj].reshape(gy.shape)
    sgn = np.sign((tx[jj] / tn[jj]).reshape(gy.shape) * vy - (ty[jj] / tn[jj]).reshape(gy.shape) * vx)
    lat = sgn * dist
    s_al = tt[jj].reshape(gy.shape)
    lam = ec["bend_channel_widths"] * 2 * ch * np.maximum(B, 1.0)
    off = ec["bend_amp"] * B * np.sin(2 * np.pi * s_al / np.maximum(lam, 1.0) + phase)
    uc = np.abs(lat - off) / np.maximum(B, 1.0)
    # the low-water channel widens in the bends' pools and narrows on the crossings between them, and wanders in width
    # over longer reaches (two waves of unrelated length, keyed on position along the axis and on the mouth's place)
    ch = ch * (1 + ec["channel_width_var"] * (0.6 * np.cos(4 * np.pi * s_al / np.maximum(lam, 1.0) + phase)
                                              + 0.4 * np.sin(2 * np.pi * s_al / 1900.0 + 2.1 * phase)))
    from render.testworld import value_noise
    noise = value_noise(int(x0 // dx) + clo, int(z0 // dx) + rlo, max(gy.shape), max(int(ec["edge_noise_m"] / dx), 2),
                        4242)[:gy.shape[0], :gy.shape[1]]
    un = u * (1 + ec["edge_noise"] * noise)
    zf = -0.3 + (hwl - mb + 0.3) * np.clip((uc - ch) / (mf - ch), 0, 1) ** ec["flat_exp"]
    z = np.where(uc <= ch, -depth * (1 - (uc / ch) ** 2) - 0.3,
        np.where(un <= mf, zf, np.maximum(zf, hwl - mb + (mb + 0.05) * np.clip((un - mf) / (1 - mf), 0, 1))))
    side = np.tan(np.radians(ec["side_deg"]))
    z = np.where(un <= 1, z, hwl + 0.05 + (dist - B) * side)        # valley sides at side_deg up to the old ground
    # the cut allowed falls from max_lower_m at the high-water line to side_cap_m over side_decay_m: the valley side is a
    # slope, not a bluff, and spurs further out keep their shape
    out_d = np.maximum(dist - B, 0.0)
    cap = ec["side_cap_m"] + (ec["max_lower_m"] - ec["side_cap_m"]) * np.exp(-out_d / ec["side_decay_m"])
    want = np.maximum(hs - z, 0.0)
    cs = 0.8 * cap                                                  # exact up to 0.8 x the cap, then eased in: no step
    cut = np.where(want <= cs, want, cs + (cap - cs) * np.tanh((want - cs) / (cap - cs)))
    fade = np.clip((ec["side_reach_m"] - np.maximum(dist - B, 0.0)) / 100.0, 0.0, 1.0)   # no step at the band's edge
    new = h.copy()
    new[sub] = hs - np.where(far.reshape(gy.shape), 0.0, cut * fade)
    return new


def estuary(T, h, Q, W, sea, hw, cfg, log=print):
    """A drowned river mouth at each named mouth (estuary.mouths, world km). The lower valley, cut when the sea stood
    low and drowned when it rose, is filled by tidal mud to the flats' level. Below high water the width follows
    W(x) = W0 exp(-x / Lb) from the mouth; the reach runs up the valley until its floor stands max_lower_m over high
    water. Across it: a low-water channel swinging across mud flats, salt marsh at the margins, valley sides at
    side_deg. Tributaries that join inside the drowned reach are drowned too, as side creeks, W0 scaled by the square
    root of their share of the flow (Martlesham Creek on the Deben, Holbrook Creek on the Stour). Ground is only
    lowered. Returns h and a report."""
    ec = cfg["estuary"]
    if not ec.get("enabled", True) or not ec.get("mouths"):
        return h, []
    dx = float(T["dx"])
    ny, nx = h.shape
    x0, z0 = float(T["x0"]), float(T["z0"])
    recv = T["recv"].ravel()
    rep = []
    h0 = h.copy()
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
        Qm = float(Q.ravel()[start])
        path = main_stem(Q, T["recv"], start, nx, q_min=0.2 * Qm)
        pr, pc = np.divmod(path, nx)
        sd = np.r_[0, np.cumsum(np.hypot(np.diff(pr), np.diff(pc)) * dx)]
        Wr = float(W.ravel()[start])
        Wx, n = _reach(h0, path, sd, ec["mouth_width_m"], Wr, hw, ec, dx)
        if n < 2:
            continue
        h = np.minimum(h, _drown(h0, hw, pr, pc, sd, Wx, n, ec, x0, z0, dx, 0.7 * mx))
        # side creeks: tributaries joining the drowned reach
        onpath = np.zeros(h.size, bool)
        onpath[path[:n]] = True
        Qf = Q.ravel()
        arms = 0
        onstem = np.zeros(h.size, bool)
        onstem[path] = True
        donors = np.flatnonzero((recv >= 0) & onpath[np.where(recv >= 0, recv, 0)] & ~onstem)
        donors = donors[Qf[donors] >= ec["arm_min_share"] * Qm]
        for d0 in donors[np.argsort(-Qf[donors])][: ec["arms_max"]]:
            j = int(recv[d0])
            k_ = int(np.flatnonzero(path[:n] == j)[0])
            W0a = float(Wx[k_]) * (Qf[d0] / Qm) ** 0.5
            tp = main_stem(Q, T["recv"], int(d0), nx, q_min=0.2 * float(Qf[d0]))
            tpr, tpc = np.divmod(tp, nx)
            tsd = np.r_[0, np.cumsum(np.hypot(np.diff(tpr), np.diff(tpc)) * dx)]
            Wa, na = _reach(h0, tp, tsd, W0a, float(W.ravel()[d0]), hw, ec, dx)
            if na < 4:
                continue
            h = np.minimum(h, _drown(h0, hw, tpr, tpc, tsd, Wa, na, ec, x0, z0, dx, 1.3 * arms + 0.5))
            arms += 1
        lowered = h0 - h
        rep.append(dict(mouth_x_km=round((x0 + (c0 + 0.5) * dx) / 1000, 2), mouth_y_km=round((z0 + (r0 + 0.5) * dx) / 1000, 2),
                        river_width_m=round(Wr, 1), river_Q_m3s=round(Qm, 2), drowned_length_km=round(float(sd[n - 1]) / 1000, 2),
                        width_at_mouth_m=round(float(Wx[0]), 0), side_creeks=arms,
                        lowered_km2=round(float((lowered > 0.3).sum()) * dx * dx / 1e6, 2),
                        lowered_max_m=round(float(lowered.max()), 1),
                        lowered_mean_m=round(float(lowered[lowered > 0.3].mean()) if (lowered > 0.3).any() else 0, 1),
                        high_water_m=round(float(np.median(hw[pr[:n], pc[:n]])), 2)))
    log(f"estuary: {rep}")
    return h, rep


def lowstand_ground(tile_path, stages=("relief", "seg0", "seg2")):
    """The deepest ground the 8 m pass's rivers cut before today's high stand: the lowest of its saved states at the end
    of the fine-relief stage (graded to the long-term sea level) and of each low stand of the sea-level cycle. The
    lumped high stand of the cycle filled that valley and the final pin to the 64 m map (which holds no drowned valley)
    raised it, so the tile itself does not show it. On the dry-side tile (fourth cut) the valley lay at -15 to -23 m at
    today's coast, -2 m 1 km inland, +3 m 2 km inland; the high stand filled 17 m of it; the last low stand (30,000
    years) recut only 1 to 2 m."""
    name = Path(tile_path).stem.replace("L1_", "")
    low = None
    for st in stages:
        p = Path(tile_path).parent / f"_state_{name}_{st}.npz"
        if p.exists():
            a = np.load(p)["h"].astype(np.float64)
            low = a if low is None else np.minimum(low, a)
    return low


handover = []                                                      # the trunk at the neap high-water line, per mouth
estuary_vectors = []                                               # 1 m centrelines of estuary channels and marsh creeks
estuary_masks = {}                                                 # rasters the estuary step leaves for the kind map


def river_yield(T, start, ec, pcfg):
    """Sediment yield from the model itself: the whole map's uplift rate (which erosion balances over millions of years
    in our engine) averaged over the river's 64 m catchment, times rock density, times the share delivered to the mouth
    (delivery ratio for a basin of a few hundred km2). t/km2/yr."""
    from sim.grid import Grid
    from sim.tectonics import World
    l0 = np.load(OUT / "planet" / "L0_64.npz")
    dx = float(T["dx"])
    nx = T["h"].shape[1]
    X = float(T["x0"]) + (start % nx + 0.5) * dx
    Y = float(T["z0"]) + (start // nx + 0.5) * dx
    R, C = int((Y - l0["z0"]) // 64), int((X - l0["x0"]) // 64)
    recv = l0["recv"]
    nyl, nxl = recv.shape
    qq = l0["q"][max(R - 4, 0):R + 5, max(C - 4, 0):C + 5]
    i, j = np.unravel_index(int(np.argmax(qq)), qq.shape)
    st = (max(R - 4, 0) + i) * nxl + max(C - 4, 0) + j
    d = depth_order(recv)
    lab = np.zeros(recv.size, bool)
    lab[st] = True
    rf = recv.ravel()
    for k in np.argsort(d):
        jj = rf[k]
        if jj >= 0 and lab[jj]:
            lab[k] = True
    m = lab.reshape(recv.shape) & ~l0["ocean"]
    w = World(64, Grid.load(), pcfg, None)
    U = float(np.asarray(w.U)[m].mean())
    return U * ec["rock_t_m3"] * 1e6 * ec["delivery"]


def mouth_drift(T, mx, my):
    """Gross wave-driven drift along the shore at a mouth (m3/yr), from the chain's coast map."""
    try:
        c = np.load(OUT / "coast" / "coast_64.npz")
    except OSError:
        return 0.0
    R, C = int((my * 1000 - float(c["z0"])) // 64), int((mx * 1000 - float(c["x0"])) // 64)
    return float(np.nanmax(c["wave_drift_gross"][max(R - 3, 0):R + 4, max(C - 3, 0):C + 4]))


def marsh_creeks(surf, marsh, outlets, dx, x0, z0, ec, nz):
    """Tidal creeks draining a marsh: water routed over the marsh surface (with its own small relief) to the channels
    and the flats; a creek wherever the marsh area draining through a cell passes creek_min_m2, its width growing with
    the square root of that area (creeks widen seaward and branch landward, as on the Salmon River's and the Nanaimo
    River's marshes). Returns 1 m centrelines (x, y, half width, depth, level 0, kind tidal, 0)."""
    if not marsh.any():
        return []
    from studies.water.measure import route
    b = ndi.find_objects(marsh.astype(np.int8))[0]
    pad = 4
    sl = np.s_[max(b[0].start - pad, 0): b[0].stop + pad, max(b[1].start - pad, 0): b[1].stop + pad]
    m = marsh[sl]
    zz = surf[sl] + ec["creek_relief_m"] * nz[sl]
    out_ = (~m) | outlets[sl]
    q, s_, oc, rc = route(np.where(out_, -1.0, zz + 2.0), out_, dx)
    A = q / 1.0                                                     # m2 (uniform unit runoff over m2 cells)
    cr = m & (A >= ec["creek_min_m2"])
    lines = []
    if not cr.any():
        return lines
    rcf = rc.ravel()
    order = depth_order(rc)
    chains = channel_chains(A, rc, cr, order)
    for cells, into in chains:
        rr, cc = np.divmod(cells, m.shape[1])
        if into >= 0:
            ri2, ci2 = divmod(int(into), m.shape[1])
            rr, cc = np.r_[rr, ri2], np.r_[cc, ci2]
        if len(rr) < 2:
            continue
        Pc = np.c_[(cc + sl[1].start + 0.5) * dx, (rr + sl[0].start + 0.5) * dx].astype(np.float64)
        a_ = A[rr, cc]
        Pc = smooth_line(np.c_[Pc, a_], 3)
        s2 = np.r_[0, np.cumsum(np.hypot(*np.diff(Pc[:, :2], axis=0).T))]
        t2 = np.arange(0, s2[-1], 1.0)
        if len(t2) < 2:
            continue
        X2, Y2, A2 = (np.interp(t2, s2, Pc[:, k]) for k in range(3))
        wv = np.clip(ec["creek_width_coef"] * np.sqrt(A2), ec["creek_width_min_m"], ec["creek_width_max_m"])
        lines.append(np.c_[X2 + x0, Y2 + z0, wv / 2, 0.3 + wv / 4, np.zeros(len(t2)), np.full(len(t2), KIND["tidal"]), np.zeros(len(t2))])
    return lines


def drowned_valley(T, h, Q, W, D, sea, hw, cfg, low, log=print):
    """A drowned river mouth from causes (PROPOSAL, after the lead's review of 19 December).
    1. The buried valley: the 8 m pass's ground at the end of its last low stand. Where the river and its tributaries
       cut below today's ground then, the valley floor is lowered to that cut (the floor band only: ground standing
       more than floor_band_m over the river today keeps its height, so the valley sides keep their slopes).
    2. The flood: everything under high water joined to the sea through that lowered floor is estuary; side valleys
       whose floors lie under high water drown whatever their streams carry.
    3. The fill: tidal mud and sand from the river's sediment yield (yield_t_km2_yr over the river's natural catchment,
       over highstand_years, trapped share trap) fills the drowned valley head first to the tidal surface: a low-water
       channel whose cross-section follows the tidal prism landward of it (Jarrett 1976: about 6.6e-5 m2 per m3 for
       unjettied inlets) and narrows to the river's own channel at the head, mud flats beside it, salt marsh at the
       margins; what yield is left over turns flats into marsh from the head down (a bay-head delta and marsh).
    Returns h and a report."""
    ec = cfg["estuary"]
    estuary_vectors.clear()
    estuary_masks.clear()
    handover.clear()
    if low is None or not ec.get("mouths"):
        return h, []
    dx = float(T["dx"])
    ny, nx = h.shape
    x0, z0 = float(T["x0"]), float(T["z0"])
    recv = T["recv"]
    rep = []
    h = h.copy()
    for mx, my in ec["mouths"]:
        r0, c0 = int((my * 1000 - z0) // dx), int((mx * 1000 - x0) // dx)
        k = int(ec.get("search_m", 600) // dx)
        win = np.s_[max(r0 - k, 0): r0 + k + 1, max(c0 - k, 0): c0 + k + 1]
        cand = np.where(~sea[win] & ndi.binary_dilation(sea[win], iterations=2), Q[win], 0)
        if cand.max() <= 0:
            continue
        rr, cc = np.unravel_index(int(np.argmax(cand)), cand.shape)
        start = (rr + win[0].start) * nx + (cc + win[1].start)
        Qm = float(Q.ravel()[start])
        path = main_stem(Q, recv, start, nx, q_min=0.2 * Qm)
        pr, pc = np.divmod(path, nx)
        sd = np.r_[0, np.cumsum(np.hypot(np.diff(pr), np.diff(pc)) * dx)]
        # the network near the mouth: channels within reach_km of it
        reach = ec["reach_km"] * 1000
        ch = (Q >= ec["net_min_m3s"]) & ~sea
        yy, xx = np.ogrid[:ny, :nx]
        ch &= np.hypot(yy - r0, xx - c0) * dx <= reach
        # 1. the buried floor: how far the low stand cut under today's ground along each channel (smoothed)
        low_v = ndi.minimum_filter(low, size=2 * int(ec["thalweg_m"] / dx) + 1)   # the old valley's thalweg near today's
        cut_c = np.where(ch, np.maximum(h - low_v, 0.0), 0.0)                    # channel (it need not lie under it)
        dist = ndi.distance_transform_edt(~ch) * dx
        # the old valley as the low stand left it, where it lay under today's high water near the network; everything
        # above keeps today's ground, so today's valley floor beside it stands as a low terrace over a short bluff
        low_s = ndi.gaussian_filter(low, 1.0)
        old_v = ((low_s < hw + ec["old_side_m"]) & (low_s < h - 0.5) & (dist <= ec["floor_reach_m"])
                 & (h < hw + ec["old_side_m"] + 2 * ec["bluff_m"]))    # only where today's floor is itself low: a low bluff
        lab_v, _ = ndi.label(old_v)                                 # only the old valley joined to the drowned part
        keep_v = np.unique(lab_v[old_v & (low_s < hw)])
        old_v = np.isin(lab_v, keep_v[keep_v > 0])
        pre = np.where(old_v, np.minimum(h, low_s), h)              # the old valley's own sides as banks up to old_side_m
        # 2. the flood: under high water, joined to the sea
        under = pre < hw
        lab, _ = ndi.label(under | sea)
        seedm = np.zeros(h.shape, bool)
        seedm[start // nx, start % nx] = True
        ids = np.unique(lab[sea & ndi.binary_dilation(seedm, iterations=3)])
        F = np.isin(lab, ids[ids > 0]) & under & ~sea & (np.hypot(yy - r0, xx - c0) * dx <= reach)
        # only this river's own drowned valley: the piece of flooded ground holding its trunk (joined over land, not
        # through the sea); low pockets elsewhere along the shore belong to other streams and the coast stage
        lab_f, _ = ndi.label(F)
        on_ = np.zeros(h.size, bool)
        on_[path] = True
        keep_f = np.unique(lab_f[on_.reshape(h.shape) & F])
        F = np.isin(lab_f, keep_f[keep_f > 0])
        if F.sum() < 4:
            rep.append(dict(mouth_x_km=mx, mouth_y_km=my, drowned_km2=0.0, low_stand_cut_max_m=round(float(cut_c.max()), 1)))
            continue
        # distance along the water from the mouth, and the axis (the trunk's cells inside F)
        on = np.zeros(h.size, bool)
        on[path] = True
        axis = on.reshape(h.shape) & F
        from skimage.graph import MCP_Geometric
        mcp = MCP_Geometric(np.where(F | sea, 1.0, np.inf))
        mouth_cells = np.argwhere(sea & ndi.binary_dilation(F, iterations=1))
        xfm, _ = mcp.find_costs(mouth_cells)
        xfm = np.where(F, xfm * dx, np.nan)
        L = float(np.nanmax(xfm))
        hwn = ec["neap_share"] * hw                                 # neap high water: the marsh's seaward edge
        from render.testworld import value_noise
        nz = value_noise(int(x0 // dx), int(z0 // dx), max(ny, nx), max(int(ec["front_noise_m"] / dx), 2), 777)[:ny, :nx]
        xf = np.nan_to_num(xfm, nan=-1.0)
        # the main channel's line: from the drowned valley's head to the sea along the old thalweg
        head = np.unravel_index(int(np.nanargmax(xfm)), xfm.shape)
        cost = np.where(F | sea, np.exp(np.clip((pre - np.nanmin(np.where(F, pre, np.nan))) / 3.0, 0, 20)), np.inf)
        m2 = MCP_Geometric(cost)
        cc_, _ = m2.find_costs([head])
        ends = np.argwhere(sea & ndi.binary_dilation(F, iterations=1))
        e = tuple(ends[np.argmin(cc_[ends[:, 0], ends[:, 1]])])
        tb = np.array(m2.traceback(e))                              # head to mouth
        # sediment from both ends (the lead's review): river mud from the head, sea sand from the mouth
        from sim.tectonics import load_config as _lc
        pcfg_ = _lc()
        rb = pcfg_["run"].get("river_boost", {})
        qn_m = float(unboost(np.array(Qm), rb))
        ro = float(np.median(T["runoff"][F | ch])) if (F | ch).any() else 0.1
        A_nat = qn_m * YEAR / max(ro, 0.02) / 1e6
        yld = river_yield(T, start, ec, pcfg_) if ec.get("yield_t_km2_yr") in (None, "model") else float(ec["yield_t_km2_yr"])
        Vs = yld * A_nat * ec["highstand_years"] / ec["bulk_t_m3"] * ec["trap"]
        drift = mouth_drift(T, mx, my)
        Vm = drift * ec["highstand_years"] * ec["sand_capture"]
        # target surfaces: a plain falling seaward from spring high water at the head to neap high water (marsh), and
        # sand flats from the mouth rising inland towards neap high water
        frac = np.clip(xf / max(L, 1.0), 0, 1)                      # 1 at the head, 0 at the mouth
        z_marsh = hwn + (hw - 0.05 - hwn) * frac ** ec["plain_exp"]
        z_flat = -0.2 + (hwn - 0.15 + 0.2) * np.clip(frac + 0.08 * nz, 0, 1) ** 0.3   # flats show at mid-tide, lobed
        cells = np.flatnonzero(F.ravel())
        need_m = np.maximum(z_marsh.ravel()[cells] - pre.ravel()[cells], 0) * dx * dx
        need_f = np.maximum(z_flat.ravel()[cells] - pre.ravel()[cells], 0) * dx * dx
        key = xf.ravel()[cells] + ec["front_noise_m"] * nz.ravel()[cells]        # ragged, lobed fronts
        from_head = cells[np.argsort(-key)]
        from_mouth = cells[np.argsort(key)]
        # sea sand first (it builds the flood-tide flats at the mouth), then river mud from the head as marsh
        sand = np.zeros(h.size, bool)
        cs = np.cumsum(np.maximum(z_flat.ravel()[from_mouth] - pre.ravel()[from_mouth], 0) * dx * dx)
        sand[from_mouth[cs <= Vm]] = True
        marsh = np.zeros(h.size, bool)
        base_ = np.where(sand, np.maximum(z_flat.ravel(), pre.ravel()), pre.ravel())    # mud builds marsh on sand too,
        shelter = (frac.ravel() + 0.12 * nz.ravel()) >= 1 - ec["marsh_reach_share"]   # but not in the outer reach (ragged)
        rest = from_head[shelter[from_head]]
        cm = np.cumsum(np.maximum(z_marsh.ravel()[rest] - base_[rest], 0) * dx * dx)
        marsh[rest[cm <= Vs]] = True
        used_s = float(cm[cm <= Vs][-1]) if (cm <= Vs).any() else 0.0
        left = Vs - used_s
        # what river mud is left fills the gap between marsh and sand to flat level, head first
        gap = from_head[~marsh[from_head] & ~sand[from_head]]
        cg = np.cumsum(np.maximum(z_flat.ravel()[gap] - pre.ravel()[gap], 0) * dx * dx)
        mudflat = np.zeros(h.size, bool)
        mudflat[gap[cg <= left]] = True
        exported = max(left - (float(cg[-1]) if len(cg) else 0.0), 0.0) + max(Vm - (float(cs[-1]) if len(cs) else 0.0), 0.0)
        surf = pre.ravel().copy()
        surf[marsh] = z_marsh.ravel()[marsh]
        surf[sand | mudflat] = np.maximum(z_flat.ravel()[sand | mudflat], np.minimum(pre.ravel()[sand | mudflat], z_flat.ravel()[sand | mudflat]))
        surf[marsh] = z_marsh.ravel()[marsh]
        sand &= ~marsh
        surf = surf.reshape(h.shape)
        marsh = marsh.reshape(h.shape)
        # the low-water channel, sized by the prism the final surface holds landward of each section (Jarrett 1976),
        # meandering across its flats at about 12 of its widths and tapering to the river's width at the head
        depth_t = np.clip(hw - np.maximum(surf, -hw), 0, 2 * hw)
        depth_t = np.where(marsh, 0.1 * depth_t, depth_t)         # marsh holds little of the tide
        o_ = np.argsort(-xf[F])
        pr_l = np.cumsum(dx * dx * depth_t[F][o_])
        Ac = ec["jarrett"] * np.interp(xf, xf[F][o_][::-1], pr_l[::-1])
        dch = np.sqrt(np.maximum(Ac, 0) / ec["channel_wd"])
        wch = np.maximum(ec["channel_wd"] * dch, W.ravel()[start])
        dch = np.maximum(dch, D.ravel()[start])
        P = np.c_[(tb[:, 1] + 0.5) * dx, (tb[:, 0] + 0.5) * dx].astype(np.float64)
        P = np.c_[ndi.gaussian_filter1d(P[:, 0], 3), ndi.gaussian_filter1d(P[:, 1], 3)]
        sa_ = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]
        tx_, ty_ = np.gradient(P[:, 0]), np.gradient(P[:, 1])
        tn_ = np.hypot(tx_, ty_) + 1e-9
        wl_ = wch[tb[:, 0], tb[:, 1]]
        dist_shore = ndi.distance_transform_edt(F) * dx
        room = dist_shore[tb[:, 0], tb[:, 1]]
        # room on each side separately: a channel along one wall swings out across its flats and back to the wall
        nxv, nyv = -ty_ / tn_, tx_ / tn_
        steps = np.arange(1, int(400 / dx) + 1) * dx
        side = []
        for sgn in (1.0, -1.0):
            Xs = P[:, 0][:, None] + sgn * nxv[:, None] * steps[None, :]
            Ys = P[:, 1][:, None] + sgn * nyv[:, None] * steps[None, :]
            ri_ = np.clip((Ys // dx).astype(int), 0, ny - 1)
            ci_ = np.clip((Xs // dx).astype(int), 0, nx - 1)
            out_ = ~F[ri_, ci_]
            first = np.where(out_.any(1), out_.argmax(1), len(steps))
            side.append(ndi.uniform_filter1d(np.r_[0.0, steps][first].astype(np.float64), 15, mode="nearest"))
        room_p = np.clip(0.8 * side[0] - wl_ / 2, 0, None)
        room_m = np.clip(0.8 * side[1] - wl_ / 2, 0, None)
        amp_ = ec["bend_amp_widths"] * wl_ * np.clip(sa_ / 60.0, 0, 1) * np.clip((sa_[-1] - sa_) / 60.0, 0, 1)
        phase_ = np.cumsum(np.r_[0, np.diff(sa_)] / (ec["bend_channel_widths"] * np.maximum(wl_, 4.0))) * 2 * np.pi
        off_ = np.clip(amp_ * np.sin(phase_ + 0.9 * mx), -room_m, room_p)
        off_ = ndi.gaussian_filter1d(off_, 6, mode="nearest")
        CL = np.c_[P[:, 0] - ty_ / tn_ * off_, P[:, 1] + tx_ / tn_ * off_]            # the channel's centreline (m)
        lines = [(CL, wl_, dch[tb[:, 0], tb[:, 1]])]
        # distributaries on the seaward plain: one or two more channels from a fork to the plain's seaward edge
        n_d = int(ec["distributaries"])
        if n_d > 0:
            kf = int(np.argmin(np.abs(xf[tb[:, 0], tb[:, 1]] - ec["fork_share"] * L)))
            edge_c = np.argwhere(F & ndi.binary_dilation(sea, iterations=1) & ~ndi.binary_dilation(
                np.isin(np.arange(h.size).reshape(h.shape), tb[-3:, 0] * nx + tb[-3:, 1]), iterations=int(150 / dx)))
            if len(edge_c):
                fork = tuple(tb[kf])
                nz2 = value_noise(int(x0 // dx), int(z0 // dx), max(ny, nx), max(int(90 / dx), 2), 991)[:ny, :nx]
                cst = np.where(F | sea, 1.0 + 3.0 * marsh + 4.0 * (nz2 + 1.0) + 0.5 * np.maximum(surf, 0), np.inf)
                # keep off the (bent) main channel except at the fork: distributaries part from it, never cross it
                mc_ = np.zeros(h.shape, bool)
                mc_[np.clip((CL[:, 1] // dx).astype(int), 0, ny - 1), np.clip((CL[:, 0] // dx).astype(int), 0, nx - 1)] = True
                d_mc = ndi.distance_transform_edt(~mc_) * dx
                yy_, xx_ = np.ogrid[:ny, :nx]
                d_fk = np.hypot(yy_ - tb[kf][0], xx_ - tb[kf][1]) * dx
                cst = np.where((d_mc < 0.5 * float(wl_[kf]) + 2 * dx) & (d_fk > 2.5 * float(wl_[kf])) & ~sea, cst + 60.0, cst)
                m3 = MCP_Geometric(cst)
                c3, _ = m3.find_costs([fork])
                cand = edge_c[np.isfinite(c3[edge_c[:, 0], edge_c[:, 1]])]
                chosen = []
                for _ in range(n_d):
                    if not len(cand):
                        break
                    dmin = np.full(len(cand), 1e9)
                    for q_ in [tb[-1]] + chosen:
                        dmin = np.minimum(dmin, np.hypot(cand[:, 0] - q_[0], cand[:, 1] - q_[1]))
                    j_ = int(np.argmax(dmin))
                    if dmin[j_] * dx < 150:
                        break
                    chosen.append(cand[j_])
                    tb2 = np.array(m3.traceback(tuple(cand[j_])))
                    P2 = np.c_[(tb2[:, 1] + 0.5) * dx, (tb2[:, 0] + 0.5) * dx].astype(np.float64)
                    P2 = np.c_[ndi.gaussian_filter1d(P2[:, 0], 3), ndi.gaussian_filter1d(P2[:, 1], 3)]
                    s2_ = np.r_[0, np.cumsum(np.hypot(*np.diff(P2, axis=0).T))]
                    tx2, ty2 = np.gradient(P2[:, 0]), np.gradient(P2[:, 1])
                    tn2 = np.hypot(tx2, ty2) + 1e-9
                    w2 = max(float(wl_[kf]) * ec["distributary_share"] ** 0.5, 6.0)
                    a2 = ec["bend_amp_widths"] * w2 * np.clip(s2_ / 100.0, 0, 1) * np.clip((s2_[-1] - s2_) / 60.0, 0, 1)
                    o2 = a2 * np.sin(2 * np.pi * s2_ / (ec["bend_channel_widths"] * w2) + 1.3 * len(chosen))
                    P2 = np.c_[P2[:, 0] - ty2 / tn2 * o2, P2[:, 1] + tx2 / tn2 * o2]
                    share = ec["distributary_share"]
                    lines.append((P2, np.full(len(P2), max(wl_[kf] * share ** 0.5, W.ravel()[start] * 0.6)),
                                  np.full(len(P2), max(float(dch[fork]) * share ** 0.4, 0.8))))
        # cut the channels into the surface (and keep them as 1 m centrelines for the writer), on the plain above neap
        # high water only: seaward of that line the flats, the trunk's arms and bars are the coast pass's (lead's
        # ruling of 19 December). Where the trunk first meets the line it is handed over as one channel.
        chan_m = np.zeros(h.shape, bool)
        V_out = []
        above = (surf >= hwn - 0.05) & ~sea                          # the plain above neap high water, before cutting
        for li, (Cl, wv, dv) in enumerate(lines):
            s_ = np.r_[0, np.cumsum(np.hypot(*np.diff(Cl, axis=0).T))]
            t_ = np.arange(0, s_[-1], 1.0)
            X_, Y_ = np.interp(t_, s_, Cl[:, 0]), np.interp(t_, s_, Cl[:, 1])
            wv_, dv_ = np.interp(t_, s_, wv), np.interp(t_, s_, dv)
            ri = np.clip((Y_ // dx).astype(int), 0, ny - 1)
            ci = np.clip((X_ // dx).astype(int), 0, nx - 1)
            up_ = above[ri, ci]
            if li == 0:
                # the trunk's hand-over: its first point (from the head) below neap high water
                j_ = int(np.argmax(~up_)) if (~up_).any() else len(up_) - 1
                j2 = min(j_ + 5, len(X_) - 1)
                brg = float(np.degrees(np.arctan2(X_[j2] - X_[max(j_ - 5, 0)], -(Y_[j2] - Y_[max(j_ - 5, 0)]))) % 360)
                handover.append(dict(x=round(float(X_[j_] + x0), 1), z=round(float(Y_[j_] + z0), 1),
                                     width_m=round(float(wv_[j_]), 1), bed_m=round(float(-0.3 - dv_[j_]), 2),
                                     bearing_deg=round(brg, 1), Q_m3s=round(Qm, 2), mouth_x_km=mx, mouth_y_km=my))
                continue                                              # the river's own line is the trunk above the line
            keep_ = up_
            if not keep_.any():
                continue
            X_, Y_, wv_, dv_, ri, ci = X_[keep_], Y_[keep_], wv_[keep_], dv_[keep_], ri[keep_], ci[keep_]
            V_out.append(np.c_[X_ + x0, Y_ + z0, wv_ / 2, dv_, np.zeros(len(X_)), np.full(len(X_), KIND["tidal"]), np.zeros(len(X_))])
            for half_w in np.unique(np.clip((wv_ / 2 // dx).astype(int), 0, 40)):
                sel = (wv_ / 2 // dx).astype(int).clip(0, 40) == half_w
                mm = np.zeros(h.shape, bool)
                mm[ri[sel], ci[sel]] = True
                if half_w > 0:
                    mm = ndi.binary_dilation(mm, iterations=int(half_w))
                chan_m |= mm
                dcut = float(np.median(dv_[sel])) if sel.any() else 1.0
                surf = np.where(mm & F & above, np.minimum(surf, -0.3 - dcut), surf)
        # marsh creeks: a branching network draining the marsh to the channels, widening seaward with the area it drains
        creekV = marsh_creeks(surf, marsh, chan_m | ~F | ~above, dx, x0, z0, ec, nz)   # creeks end on the flats
        V_out += creekV
        new = np.where(F, surf, h)
        edge = ndi.binary_dilation(F, iterations=1) & ~F & ~sea   # where tidal water meets a slope: a low bluff at most
        new = np.where(edge, np.maximum(np.minimum(h, hw + ec["bluff_m"]), np.minimum(h, new.max())), new)
        lowered = h - new
        h = new
        estuary_vectors.extend(V_out)
        sm_ = sand.reshape(h.shape) if sand.ndim == 1 else sand
        estuary_masks["sand"] = estuary_masks.get("sand", np.zeros(h.shape, bool)) | sm_
        mk_ = marsh.reshape(h.shape) if marsh.ndim == 1 else marsh
        estuary_masks["marsh"] = estuary_masks.get("marsh", np.zeros(h.shape, bool)) | mk_
        estuary_masks["plain"] = estuary_masks.get("plain", np.zeros(h.shape, bool)) | F
        prism = float((dx * dx * depth_t[F]).sum())
        rep.append(dict(mouth_x_km=mx, mouth_y_km=my, river_Q_m3s=round(Qm, 2), river_width_m=round(float(W.ravel()[start]), 1),
                        low_stand_cut_max_m=round(float(cut_c.max()), 1),
                        drowned_km2=round(float(F.sum()) * dx * dx / 1e6, 2), drowned_length_km=round(L / 1000, 2),
                        catchment_natural_km2=round(A_nat, 1), yield_t_km2_yr=round(yld, 1), river_sediment_m3=round(Vs, -3),
                        drift_m3_yr=round(drift, 0), sea_sand_m3=round(Vm, -3), exported_m3=round(exported, -3),
                        marsh_km2=round(float(marsh.sum()) * dx * dx / 1e6, 3),
                        sand_flats_km2=round(float(sand.sum()) * dx * dx / 1e6, 3),
                        mud_flats_km2=round(float(mudflat.sum()) * dx * dx / 1e6, 3),
                        spring_prism_m3=round(prism, -3), inlet_area_jarrett_m2=round(ec["jarrett"] * prism, 0),
                        channel_width_mouth_m=round(float(wl_[-1]), 0), distributaries=len(lines) - 1,
                        marsh_creeks_km=round(sum(len(v) for v in creekV) / 1000, 2),
                        lowered_max_m=round(float(lowered.max()), 1), raised_max_m=round(float(-lowered.min()), 1)))
    log(f"drowned valley: {rep}")
    return h, rep


# ------------------------------------------------------------------------------------------------ run
CHAN_CLASS = dict(none=0, river=1, creek=2, slough=3, oxbow=4, lake=5, fall=6, rapid=7)


def handover_arrays(T, V, lake, oxbow_m, cfg):
    """The channels as 8 m arrays for the coast pass and the block writer (lead's ruling of 19 December): a centre-line
    mask (cells a 1 m centreline passes through), the widest channel width there (m) and a class (CHAN_CLASS: river,
    creek under creek_max_width_m, slough = tidal channel or marsh creek above neap high water, oxbow, lake, fall,
    rapid). Bed and water surface heights are the file's `bed` and `wl`."""
    ny, nx = T["h"].shape
    dx = float(T["dx"])
    centre = np.zeros((ny, nx), bool)
    width = np.zeros((ny, nx), np.float32)
    cls = np.zeros((ny, nx), np.uint8)
    cls[lake] = CHAN_CLASS["lake"]
    cls[oxbow_m] = CHAN_CLASS["oxbow"]
    if len(V):
        r = ((V[:, 1] - float(T["z0"])) // dx).astype(int)
        c = ((V[:, 0] - float(T["x0"])) // dx).astype(int)
        ok = (r >= 0) & (r < ny) & (c >= 0) & (c < nx)
        r, c, Vk = r[ok], c[ok], V[ok]
        centre[r, c] = True
        np.maximum.at(width, (r, c), (2 * Vk[:, 2]).astype(np.float32))
        k = Vk[:, 5]
        w = 2 * Vk[:, 2]
        code = np.where(k == KIND["tidal"], CHAN_CLASS["slough"],
                        np.where(w < cfg["channel"].get("creek_max_width_m", 3.0), CHAN_CLASS["creek"], CHAN_CLASS["river"]))
        code = np.where(k == KIND["rapid"], CHAN_CLASS["rapid"], code)
        code = np.where(k == KIND["fall"], CHAN_CLASS["fall"], code)
        order = np.argsort(np.select([code == CHAN_CLASS["fall"], code == CHAN_CLASS["rapid"]], [3, 2], 1), kind="stable")
        cls[r[order], c[order]] = code[order].astype(np.uint8)    # falls win, then rapids, then the rest
    return dict(chan_centre=centre.astype(np.uint8), chan_width=width, chan_class=cls)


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
    h, lake, lake_level, lfill, lrep, lown, fen = lakes(T, l0, cfg, h, log)
    mark("lakes", t, lakes=lrep, **lown)
    hw = tide_hw(T, cfg, l0)
    t = time.time()
    if cfg["estuary"].get("method", "funnel") == "drowned":
        h_e, erep = drowned_valley(T, h, Q, W, D, sea, hw, cfg, lowstand_ground(tile, tuple(cfg["estuary"]["buried_from"])), log)
    else:
        h_e, erep = estuary(T, h, Q, W, sea, hw, cfg, log)
    est_cut = (h - h_e).astype(np.float32)
    h_est = h_e if erep else None
    h = h_e
    sea = ndi.binary_propagation(sea, structure=np.ones((3, 3), bool), mask=sea | (h < 0))   # the drowned channel joins the sea
    # specks: land under speck_m2 and speck_m high wholly in the sea (single cells the 8 m pass's shore sorting left a
    # few decimetres proud) are sea, not islets
    lab_l, nl_ = ndi.label(~sea)
    if nl_:
        sz = ndi.sum(np.ones(h.shape), lab_l, np.arange(1, nl_ + 1)) * float(T["dx"]) ** 2
        mx_ = ndi.maximum(h, lab_l, np.arange(1, nl_ + 1))
        drop = np.flatnonzero((sz < cfg["tide"]["speck_m2"]) & (mx_ < cfg["tide"]["speck_m"])) + 1
        spk = np.isin(lab_l, drop)
        h = np.where(spk, np.minimum(h, -0.3), h)
        sea = sea | spk
    mark("estuary", t, estuaries=erep)
    t = time.time()
    unit_names = list(pcfg["rock"]["units"])
    fcfg = cfg["floors"]
    hardness = np.where(np.isin(T["units"], [unit_names.index(u) for u in fcfg["weak"] if u in unit_names]), 0,
                        np.where(np.isin(T["units"], [unit_names.index(u) for u in fcfg["hard"] if u in unit_names]), 2, 1)).astype(np.int8)
    hardbed = hard_beds(T, pcfg, log) if cfg["profile"].get("ledges", True) else None
    level, kind, vecs = build_channels(T, h, Q, A, W, D, lake, lake_level, sea, cfg, hw, log, hardness, hardbed)
    fl_i = np.flatnonzero(kind.ravel() == KIND["fall"])
    rcv = T["recv"].ravel()[fl_i]
    ok_ = rcv >= 0
    drop = np.where(ok_, level.ravel()[fl_i] - level.ravel()[np.where(ok_, rcv, 0)], 0.0)
    falls = [dict(x_km=round((float(T["x0"]) + (i % h.shape[1] + 0.5) * float(T["dx"])) / 1000, 2),
                  y_km=round((float(T["z0"]) + (i // h.shape[1] + 0.5) * float(T["dx"])) / 1000, 2),
                  height_m=round(float(d_), 1), width_m=round(float(W.ravel()[i]), 1), Q_m3s=round(float(Q.ravel()[i]), 3))
             for i, d_ in zip(fl_i, drop) if np.isfinite(d_)]
    falls.sort(key=lambda f_: -f_["Q_m3s"])
    rap = kind == KIND["rapid"]
    mark("channels", t, falls=len(falls), falls_list=falls[:40], rapids_km=round(float(rap.sum()) * float(T["dx"]) / 1000, 1),
         channel_km=round(float(np.isfinite(level).sum()) * float(T["dx"]) / 1000, 1))
    unit_names = list(pcfg["rock"]["units"])
    t = time.time()
    chan = np.isfinite(level)
    h2, cut = floors(T, h, level, Q, W, Db, chan, lake, sea, T["units"], unit_names, cfg, log)
    if "plain" in estuary_masks:                                   # the estuary's own fill stands: no river floor cut
        keep = estuary_masks["plain"] & ~chan                       # into its marsh and flats
        h2 = np.where(keep, h, h2)
        cut = np.where(keep, 0.0, cut)
    mark("floors", t, km2=round(float((cut > 0.5).sum()) * 64 / 1e6, 2))
    cut = (cut + est_cut).astype(np.float32)
    # the bed under the channel cells, the water surface
    bed = np.where(chan, np.minimum(h2, level - D), h2)
    wl = np.where(chan, level, np.nan)
    wl = np.where(lake, lake_level, wl)
    wl = np.where(sea, 0.0, wl)
    kind = np.where(lake, KIND["lake"], kind)
    kind = np.where(sea, KIND["sea"], kind)
    kind = intertidal(h2, sea, hw, cfg, wl, kind, chan, float(T["dx"]))
    kind = np.where(fen & (kind == 0), KIND["fen"], kind)
    if "plain" in estuary_masks:
        # the estuary's marsh as its fill made it (above neap high water); flats elsewhere on the plain
        em = estuary_masks["marsh"] & ~sea & ~chan & (h2 > cfg["estuary"]["neap_share"] * hw - 0.1)
        kind = np.where(em & np.isin(kind, [0, KIND["flat"]]), KIND["marsh"], kind)
    if "sand" in estuary_masks:
        # sea sand shows at the surface only near open water, where waves keep the mud winnowed out (the outer flats of
        # the Nanaimo and Cowichan estuaries); further in, the same fill is capped by mud
        # exposure: the share of the tile's open water within a radius (a narrow tidal arm is sheltered, the open
        # harbour edge is not; the block writer judges its beaches the same way)
        ecf = cfg["estuary"]
        rad = max(int(ecf["sand_exposure_radius_m"] / float(T["dx"])), 1)
        expo = ndi.uniform_filter(T["ocean"].astype(np.float32), 2 * rad + 1, mode="nearest")
        near = expo >= ecf["sand_exposure"]
        kind = np.where(estuary_masks["sand"] & near & (kind == KIND["flat"]), KIND["sandflat"], kind)
    bc = cfg["channel"]["bends"]
    bends = None
    if bc.get("enabled", True):
        # room: distance from each cell to the nearest ground standing wall_m over the river's water (the valley wall)
        _, (ir, ic) = ndi.distance_transform_edt(~chan, return_indices=True)
        lvl_near = np.where(chan, level, level[ir, ic])
        wall = (h2 > lvl_near + bc["wall_m"]) | lake
        room = (ndi.distance_transform_edt(~wall) * float(T["dx"])).astype(np.float32)
        bends = dict(bc, room=room, dx=float(T["dx"]), x0=float(T["x0"]), z0=float(T["z0"]))
    if bends is not None:
        bends["oxbows"] = []
    V = densify(vecs, cfg["channel"]["smooth_passes"], cfg["channel"]["round_widths"], bends)
    river_ends = []
    if estuary_vectors:                                            # the estuaries' channels and marsh creeks
        if len(V) and "plain" in estuary_masks:
            # in a drowned valley the river's own line is the one trunk down to neap high water; seaward of it the
            # coast pass draws the arms (a second trunk line beside it braided with it at the head)
            dxx = float(T["dx"])
            vr = ((V[:, 1] - float(T["z0"])) // dxx).astype(int).clip(0, h2.shape[0] - 1)
            vc = ((V[:, 0] - float(T["x0"])) // dxx).astype(int).clip(0, h2.shape[1] - 1)
            below = estuary_masks["plain"] & ~(kind == KIND["marsh"])  # flats, channels and sea of the drowned valley
            drop_ = below[vr, vc].copy()
            # each line (points run downstream, 1 m apart) stops for good at its first point on the flats: what lies
            # beyond, even on a marsh patch, is the coast pass's
            brk = np.r_[True, np.hypot(np.diff(V[:, 0]), np.diff(V[:, 1])) >= 3.0]
            line_id = np.cumsum(brk)
            first = np.full(line_id.max() + 1, np.iinfo(np.int64).max)
            np.minimum.at(first, line_id[drop_], np.flatnonzero(drop_))
            drop_ |= np.arange(len(V)) >= first[line_id]
            # channel ends for the coast pass: the last point of each line before it leaves the plain above neap HW
            nxt = np.r_[drop_[1:], False]
            joined_ = np.r_[~brk[1:], False]
            for i_ in np.flatnonzero(~drop_ & nxt & joined_):
                j0 = max(i_ - 6, 0)
                brg = float(np.degrees(np.arctan2(V[i_, 0] - V[j0, 0], -(V[i_, 1] - V[j0, 1]))) % 360)
                river_ends.append([V[i_, 0], V[i_, 1], 2 * V[i_, 2], V[i_, 4] - V[i_, 3], brg, V[i_, 6]])
            V = V[~drop_]                                            # every river stops there (the coast's beyond)
            # the 8 m rasters agree: no river cells on the drowned valley's flats
            onV = np.zeros(h2.shape, bool)
            onV[((V[:, 1] - float(T["z0"])) // dxx).astype(int).clip(0, h2.shape[0] - 1),
                ((V[:, 0] - float(T["x0"])) // dxx).astype(int).clip(0, h2.shape[1] - 1)] = True
            onV = ndi.binary_dilation(onV, iterations=1)
            # river cells on the flats, and those along the valley's edge that no remaining line passes through (a
            # tributary's 8 m route hugging the arm: a ruled straight strip)
            gone = (below | (ndi.binary_dilation(estuary_masks["plain"], iterations=3) & ~onV)) & ~sea & \
                np.isin(kind, [KIND["river"], KIND["rapid"], KIND["fall"], KIND["tidal"]])
            kind = np.where(gone, np.where(below, KIND["flat"], KIND["dry"]), kind)
            wl = np.where(gone, np.nan, wl)
            bed = np.where(gone, h2, bed)
            chan = chan & ~gone
            # the trunk's hand-over is the river's own end there: the end carrying the most water near each mouth
            E_ = np.array(river_ends, np.float64).reshape(-1, 6)
            for ho in handover:
                near_ = np.hypot(E_[:, 0] - ho["x"], E_[:, 1] - ho["z"]) < 1500
                if near_.any():
                    e_ = E_[near_][np.argmax(E_[near_][:, 5])]
                    ho.update(x=round(float(e_[0]), 1), z=round(float(e_[1]), 1), width_m=round(float(e_[2]), 1),
                              bed_m=round(float(e_[3]), 2), bearing_deg=round(float(e_[4]), 1))
        V = np.concatenate([V] + [np.asarray(v, np.float32) for v in estuary_vectors])
    if len(V):
        # the tidal reach over the flats is the main low-water channel: carve it under mean sea level at its width (it
        # widens seaward), so it is never narrower than its river; the tile's own narrower channel stays as a side creek
        tp = V[:, 5] == KIND["tidal"]
        if tp.any():
            dxx = float(T["dx"])
            vr = ((V[tp, 1] - float(T["z0"])) // dxx).astype(int).clip(0, h2.shape[0] - 1)
            vc = ((V[tp, 0] - float(T["x0"])) // dxx).astype(int).clip(0, h2.shape[1] - 1)
            # above neap high water only: seaward of it the channel is the coast pass's
            onflat = (h2[vr, vc] < hw[vr, vc] + 0.3) & (h2[vr, vc] >= cfg["estuary"]["neap_share"] * hw[vr, vc] - 0.05) & ~sea[vr, vc]
            if onflat.any():
                cm = np.zeros(h2.shape, bool)
                cm[vr[onflat], vc[onflat]] = True
                hwid = np.zeros(h2.shape, np.float32)
                hwid[vr[onflat], vc[onflat]] = V[tp, 2][onflat]
                dd, (ir2, ic2) = ndi.distance_transform_edt(~cm, return_indices=True)
                inside = (dd * dxx <= np.maximum(hwid[ir2, ic2], 0.75 * dxx)) & ~lake
                cut_z = -0.5 - D[ir2, ic2]
                h2 = np.where(inside, np.minimum(h2, cut_z), h2)
                sea = ndi.binary_propagation(sea, structure=np.ones((3, 3), bool), mask=sea | inside)
                kind = np.where(sea, KIND["sea"], kind)
                wl = np.where(sea, 0.0, wl)
    n_ox = 0
    oxbow_m = np.zeros(h2.shape, bool)
    near_chan = None
    if bends is not None and bends["oxbows"]:
        dxx = float(T["dx"])
        for pts, ww, lv in bends["oxbows"]:
            ri = ((pts[:, 1] - float(T["z0"])) // dxx).astype(int)
            ci = ((pts[:, 0] - float(T["x0"])) // dxx).astype(int)
            ok = (ri >= 1) & (ri < h2.shape[0] - 1) & (ci >= 1) & (ci < h2.shape[1] - 1)
            if ok.mean() < 1 or sea[ri, ci].any() or lake[ri, ci].any() or (h2[ri, ci] > lv + bc["wall_m"]).any():
                continue                                           # only on the open floor
            if near_chan is None:
                near_chan = ndi.binary_dilation(chan, iterations=max(2, int(ww // dxx) + 2))
                vr = ((V[:, 1] - float(T["z0"])) // dxx).astype(int).clip(0, h2.shape[0] - 1)
                vc = ((V[:, 0] - float(T["x0"])) // dxx).astype(int).clip(0, h2.shape[1] - 1)
                near_chan[vr, vc] = True
                near_chan = ndi.binary_dilation(near_chan, iterations=2)
            if near_chan[ri, ci].any():
                continue                                           # never across the living channel
            m = np.zeros(h2.shape, bool)
            m[ri, ci] = True
            if ww > 1.5 * dxx:
                m = ndi.binary_dilation(m, iterations=int(ww // (2 * dxx)))
            ox_lv = lv + 0.3                                        # the floodplain's water table
            h2 = np.where(m, np.minimum(h2, ox_lv - 1.0), h2)
            lake = lake | m
            oxbow_m |= m
            lake_level = np.where(m, ox_lv, lake_level)
            n_ox += 1
    stats["oxbows"] = n_ox
    if bends is not None and bends.get("sinu"):
        sv = np.array([v for _, v in bends["sinu"]])
        stats["sinuosity_rivers_15m_up"] = dict(n=int(len(sv)), median=round(float(np.median(sv)), 2),
                                                p10=round(float(np.percentile(sv, 10)), 2), p90=round(float(np.percentile(sv, 90)), 2))
    if n_ox:
        wl = np.where(lake, lake_level, wl)
        kind = np.where(lake & (kind != KIND["sea"]), KIND["lake"], kind)
        bed = np.where(lake & ~chan, h2, bed)
    name = Path(tile).stem.replace("L1_", "")
    out = Path(out or OUT / "water" / f"{name}_water.npz")
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out, h=h2.astype(np.float32), fill=lfill, wl=wl.astype(np.float32), bed=bed.astype(np.float32), kind=kind.astype(np.int8),
                        Q=Q, Qn=Qn, A=A, width=np.where(chan, W, 0).astype(np.float32), cut=cut, hw=hw, lake=lake,
                        lake_level=lake_level, V=V, x0=T["x0"], z0=T["z0"], dx=T["dx"],
                        **{f"estuary_{k}": v.astype(np.uint8) for k, v in estuary_masks.items()},
                        **handover_arrays(T, V, lake, oxbow_m, cfg),
                        handover=np.array([[r_["x"], r_["z"], r_["width_m"], r_["bed_m"], r_["bearing_deg"], r_["Q_m3s"]]
                                           for r_ in handover], np.float32).reshape(-1, 6),
                        channel_ends=np.array(river_ends, np.float32).reshape(-1, 6),
                        **({"h_estuary": h_est.astype(np.float32)} if h_est is not None else {}))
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
