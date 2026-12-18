"""The regional pass (L1): the whole-map result taken down to 8 m, one box at a time.

    python3 -m sim.region west harbour                  ->  out/region/L1_harbour.npz
    python3 -m sim.region west -90,-68,-39,-17 mybox    ->  out/region/L1_mybox.npz  (x0,x1,y0,y1 in world km)
    python3 -m sim.region west harbour --stop refine    ->  stop after a stage (refine, sea, ice), for trials
    python3 -m sim.region west harbour --resume sea     ->  start again after the sea-level cycle (saved on every run as
                                                            out/region/_state_harbour_sea.npz), to try the later stages

Tile names are under `region.tiles` in config/planet.yaml. The output holds the same keys as the whole-map file
(out/planet/L0_64.npz) with dx = 8, so studies/planet/closeup.py, atlas, metrics and oblique work on it unchanged.
Next to it, L1_<name>.json records the time and peak memory of every stage.

It needs two whole-map files: out/planet/L0_64_presea.npz, the state just before the sea-level cycle
(`VANDIR_CHECKPOINT=1 python3 -m sim.planet full` writes it beside L0_64.npz without changing that file), and
out/planet/L0_64.npz itself.

What it does, in nature's order, each at 8 m:
1. Cut the box, with a margin (`region.margin_km`), out of the checkpoint.
2. Refine 64 -> 32 -> 16 -> 8 m. At each level the surface is interpolated, given the same position-keyed roughness
   the whole-map run adds when it refines, and eroded for a short burst at the long-term sea level, so side valleys,
   spurs and gullies grow at the new cell size. After each burst the long wavelengths (longer than about
   `steer_km`) are pinned back to the 64 m surface, so the big shape cannot drift, and a band along the box edge is
   eased back to it, so the edge stays a faithful boundary.
3. The sea-level cycle of `run.sea_cycle`, with the same years, at time steps short enough for 8 m cells.
4. The ice ages (sim/ice.py), waves sorting the shore sand, rivers' own beds (sim/rivers.py), reefs (sim/reef.py).
5. Climate: rainfall comes from the whole-map run, never from the box alone, because a box alone misses the rain
   shadow of its neighbours (HANDOFF.md). Temperature follows the 8 m ground.

Flow entering the box from outside is added where the 64 m rivers cross its edge, at their natural (unboosted) flow;
the kernel boosts it as it does any river. Every random draw is keyed on world position (`sim/lem.c` with `origin`),
so two overlapping boxes draw the same numbers in their overlap.

The erosion engine is called in one place only, `erode()`, so another engine can be swapped in.
"""

from __future__ import annotations

import json
import os
import resource
import sys
import time
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from sim import ice, reef
from sim.climate import climate, sea_level_temperature
from sim.grid import Grid
from sim.lem import Params, step
from sim.planet import carry_flow, exposure, kept_share, sea_mask, shore_sort
from sim.tectonics import ROOT, World, load_config

OUT = ROOT / "out" / "region"
L0 = ROOT / "out" / "planet"


# ------------------------------------------------------------------------------------------------ the engine
def erode(h, sed, wave, U, K, P, Sc, expo, dx, iters, dt, sea, par, kept, origin, salt):
    """The one call into the erosion engine. Same contract as sim.lem.step: h, sed and wave change in place; returns
    discharge (m3/yr), water surface, sea mask and downstream neighbours. `origin` (row, col of the box's first cell on
    the whole map's grid at this cell size) and `salt` key the random draws on world position."""
    return step(h, sed, wave, U, K, P, Sc, expo, dx, iters, dt, sea, par, kept, origin=origin, salt=salt)


# ------------------------------------------------------------------------------------------------ grids
def peak_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def up(a, f, order=3):
    """Refine by a whole factor on nested cells: fine cell centres sit where the grid rule puts them (grid_mode)."""
    if f == 1:
        return np.array(a)
    return ndi.zoom(a, f, order=order, mode="nearest", grid_mode=True)


def lowpass(a, sigma_cells):
    return ndi.gaussian_filter(a, sigma_cells, mode="nearest")


def steer(h, sed, target, dx, steer_km):
    """Pin wavelengths longer than about steer_km to the target; shorter ones stay free. A Gaussian of spread s halves
    the power at a wavelength of about 5.3 s. Ground lowered by the pin loses its loose cover first."""
    s = steer_km * 1000.0 / 5.3 / dx
    dh = lowpass(target, s) - lowpass(h, s)
    h += dh
    np.maximum(sed + np.minimum(dh, 0.0), 0.0, out=sed)
    return dh


def edge_weight(shape, dx, band_km):
    """1 on the box edge, falling smoothly to 0 at band_km inside it."""
    ny, nx = shape
    e = np.minimum(np.minimum(np.arange(nx)[None, :], np.arange(nx)[None, ::-1]),
                   np.minimum(np.arange(ny)[:, None], np.arange(ny)[::-1, None])) * dx / 1000.0
    t = np.clip(1 - e / band_km, 0, 1)
    return (t * t * (3 - 2 * t)).astype(np.float32)


class Whole:
    """The whole-map inputs: the checkpoint before the sea-level cycle and the finished 64 m file."""

    def __init__(self, cfg, grid, ck=None, final=None):
        self.cfg, self.grid = cfg, grid
        self.ck = np.load(ck or os.environ.get("VANDIR_L0_PRESEA") or L0 / "L0_64_presea.npz")   # the environment variables
        self.l0 = np.load(final or os.environ.get("VANDIR_L0") or L0 / "L0_64.npz")              # name other whole-map files
        self.dx = int(self.ck["dx"])
        self.x0, self.z0 = int(self.ck["x0"]), int(self.ck["z0"])
        self._climate = {}

    def cut(self, a, box, pad):
        """Cells of a whole-map raster over box (x0, x1, z0, z1 in m), with `pad` extra cells all round."""
        d = self.dx
        r0, c0 = (box[2] - self.z0) // d - pad, (box[0] - self.x0) // d - pad
        r1, c1 = (box[3] - self.z0) // d + pad, (box[1] - self.x0) // d + pad
        ny, nx = a.shape
        out = a[max(r0, 0): min(r1, ny), max(c0, 0): min(c1, nx)]
        return np.pad(out, ((max(-r0, 0), max(r1 - ny, 0)), (max(-c0, 0), max(c1 - nx, 0))), mode="edge")

    def fine(self, a, box, dx, order=3, pad=3):
        """A whole-map raster read on to the box at dx."""
        f = self.dx // dx
        return up(self.cut(a, box, pad), f, order)[pad * f: -pad * f, pad * f: -pad * f]

    def runoff(self, sea):
        """Whole-map runoff (m/yr, before the provinces' runoff share) with the sea at `sea`, from the checkpoint's ground.
        The rain model needs the whole map: a box alone loses its neighbours' rain shadow."""
        if sea not in self._climate:
            h = self.ck["h"]
            _, _, r = climate(h - sea, self.dx, self.l0["lat"], regions=self.l0["land_id"], **self.cfg["climate"])
            self._climate[sea] = r
        return self._climate[sea]

    def natural_q(self):
        """The 64 m run's flow without the life-size boost (m3/yr), inverting run.river_boost (great_* off)."""
        rb = self.cfg["run"].get("river_boost", {})
        q = self.l0["q"].astype(np.float64)
        p, b0, bm = float(rb.get("power", 0.0)), float(rb.get("from_m3s", 0.12)) * 3.156e7, float(rb.get("max", 400.0))
        if p <= 0:
            return q
        qn = np.where(q > b0, b0 * (q / b0) ** (1.0 / (1.0 + p)), q)
        return np.where(qn / b0 > bm ** (1.0 / p), q / bm, qn)

    def inflow(self, box):
        """Natural flow (m3/yr) the 64 m rivers carry into the box across its edge, on the 64 m cells inside the edge."""
        d = self.dx
        r0, c0 = (box[2] - self.z0) // d, (box[0] - self.x0) // d
        r1, c1 = (box[3] - self.z0) // d, (box[1] - self.x0) // d
        recv = self.l0["recv"]
        ny, nx = recv.shape
        inside = np.zeros((ny, nx), bool)
        inside[r0:r1, c0:c1] = True
        ring = ndi.binary_dilation(inside, iterations=1) & ~inside
        sea = self.l0["ocean"]
        cells = np.flatnonzero(ring & ~sea)
        rc = recv.ravel()[cells]
        ok = rc >= 0
        cells, rc = cells[ok], rc[ok]
        into = inside.ravel()[rc]
        qn = self.natural_q().ravel()
        out = np.zeros((r1 - r0, c1 - c0))
        rr, cc = rc[into] // nx - r0, rc[into] % nx - c0
        np.add.at(out, (rr, cc), qn[cells[into]])
        return out


# ------------------------------------------------------------------------------------------------ the pass
def strength(w, h, sed, rg):
    """Erodibility and slope limit at this cell size. The rock's slope limits were set at 64 m, where a cell averages a
    face with its ledges and gullies; an 8 m cell sees the face itself, which stands steeper. `sc_factor` scales the
    limit (as a tangent) and `sc_min_deg` is the gentlest any rock may stand at 8 m (soil-mantled slopes in wet ranges
    reach 30 to 35 degrees before they slide)."""
    K, Sc = w.erodibility(w.rock(h - sed))
    f, lo = float(rg.get("sc_factor", 1.0)), np.tan(np.radians(float(rg.get("sc_min_deg", 0.0))))
    hi = np.tan(np.radians(float(rg.get("sc_max_deg", 89.0))))
    return K, np.clip(np.maximum(Sc * f, lo), None, hi).astype(np.float32)


def boost_kw(rc):
    rb = rc.get("river_boost", {})
    return dict(boost_from=float(rb.get("from_m3s", 0.12)), boost_power=float(rb.get("power", 0.0)), boost_max=float(rb.get("max", 400.0)),
                boost_load=float(rb.get("mouth_load", 0.0)), boost_cut=float(rb.get("cut_share", 1.0)),
                great_from=float(rb.get("great_from_m3s", 0.0)), great_full=float(rb.get("great_full_m3s", 0.0)))


def place_inflow(P, qin64, h, dx, f):
    """Add each 64 m inflow to the lowest fine cell of its 64 m cell, keeping off the box's outermost fine cells (they
    are the kernel's outlets). P is runoff in m/yr, so a flow Q (m3/yr) is Q / dx2 on one cell."""
    ny, nx = h.shape
    for r, c in zip(*np.nonzero(qin64 > 0)):
        a0, a1 = max(r * f, 2), min((r + 1) * f, ny - 2)
        b0, b1 = max(c * f, 2), min((c + 1) * f, nx - 2)
        if a1 <= a0 or b1 <= b0:
            continue
        blk = h[a0:a1, b0:b1]
        i, j = np.unravel_index(np.argmin(blk), blk.shape)
        P[a0 + i, b0 + j] += qin64[r, c] / (dx * dx)


def run(name, box_km, cfg=None, stop=None, log=print, whole=None, out_dir=None, resume=None):
    cfg = cfg or load_config()
    grid = Grid.load()
    rg, rc = cfg["region"], cfg["run"]
    W = whole or Whole(cfg, grid)
    t_all = time.time()
    stats = dict(name=name, box_km=list(box_km), stages={})

    def mark(stage, t0, **kw):
        stats["stages"][stage] = dict(seconds=round(time.time() - t0, 1), peak_mb=round(peak_mb()), **kw)
        log(f"[{stage}] {time.time() - t0:.0f} s, peak {peak_mb():.0f} MB " + " ".join(f"{k}={v}" for k, v in kw.items()))

    m = float(rg["margin_km"])
    work_km = (box_km[0] - m, box_km[1] + m, box_km[2] - m, box_km[3] + m)
    base = float(rc["base_level_m"])
    seed = int(rc.get("seed", 0))
    boost = boost_kw(rc)
    kd = float(rg.get("kd", Params().kd))                        # soil creep: it shapes only what 8 m cells resolve

    state = Path(out_dir or OUT) / f"_state_{name}_sea.npz"          # the box after the sea-level cycle, to try later stages
    if resume == "sea":
        st = np.load(state)
        w = World(int(st["dx"]), grid, cfg, work_km)
        box, kept, origin, salt = (w.x0, w.x1, w.z0, w.z1), kept_share(w), tuple(st["origin"]), int(st["salt"])
        h, sed, q, surf, ocean, recv = (st[k] for k in ("h", "sed", "q", "surf", "ocean", "recv"))
        h = h.astype(np.float64)
        stats["resumed_from"] = str(state)
        return finish(name, w, W, h, sed, q, surf, ocean, recv, kept, box, stats, out_dir, cfg, rg, stop, mark, t_all, log)

    # --------------------------------------------------------------- refine 64 -> 32 -> 16 -> 8 at the long-term sea level
    t0 = time.time()
    w = World(W.dx, grid, cfg, work_km)
    box = (w.x0, w.x1, w.z0, w.z1)                               # metres, snapped to the 1024 m lines of the grid
    stats["work_box_m"] = list(map(int, box))
    h = W.cut(W.ck["h"], box, 0).astype(np.float64)
    sed = W.cut(W.ck["sed"], box, 0).astype(np.float32)
    wave = W.cut(W.ck["wave"], box, 0).astype(np.float32)
    qin64 = W.inflow(box)
    stats["inflow_m3s"] = round(float(qin64.sum() / 3.156e7), 3)
    del w
    salt = 0
    for dx, dt, nsteps in rg["levels"]:
        t1 = time.time()
        f = W.dx // dx
        h = up(h, 2, 3)
        sed = np.clip(up(sed, 2, 1), 0, None).astype(np.float32)
        wave = np.zeros(h.shape, np.float32)                     # the waves' undercutting is per cell; it restarts
        w = World(dx, grid, cfg, work_km)
        assert h.shape == w.X.shape, (h.shape, w.X.shape)
        w.U = w.U * float(rg.get("uplift_share", 1.0))
        h += 1.5 * w.noise("refine", 4 * dx / 1000.0, 2) * (h > base)   # as sim/planet.py does at every refinement
        target = W.fine(W.ck["h"], box, dx).astype(np.float64)
        kept = kept_share(w)
        par = Params(kw=0.0, keep=float(rc.get("kept_long", 0.06)), seed=seed, kd=kd, **{**boost, "boost_load": 0.0})
        P = W.fine(W.runoff(base), box, dx, 1).astype(np.float32) * w.runoff_share
        place_inflow(P, qin64, h, dx, f)
        expo = np.zeros(h.shape, np.float32)
        edge = edge_weight(h.shape, dx, float(rg["edge_km"]))
        origin = ((w.z0 - grid.z0) // dx, (w.x0 - grid.x0) // dx)
        chunk = int(rg.get("chunk", 4))
        for s in range(0, nsteps, chunk):
            K, Sc = strength(w, h, sed, rg)
            n = min(chunk, nsteps - s)
            q, surf, ocean, recv = erode(h, sed, wave, w.U, K, P, Sc, expo, dx, n, dt, base, par, kept, origin, salt)
            salt += n
            steer(h, sed, target, dx, float(rg["steer_km"]))
            h[:] = h * (1 - edge) + target * edge
        mark(f"refine_{dx}m", t1, steps=nsteps, dt=dt, cells=int(h.size), highest=round(float(h.max() - base)))
        del K, Sc, P, target
    if stop == "refine":
        return save(name, w, W, h, sed, q, surf, ocean, recv, kept, {}, None, stats, out_dir, cfg)

    # --------------------------------------------------------------- the sea-level cycle at 8 m
    dx = w.dx
    t1 = time.time()
    cb = cfg["carbonate"]
    dt_max = float(rg["sea_dt_max"])
    sea_total = 0
    for k, (sea, dt, nsteps, waves, keep) in enumerate(rc["sea_cycle"]):
        t2 = time.time()
        split = int(np.ceil(dt / dt_max))
        dt8, n8 = dt / split, nsteps * split
        par = Params(kw=Params().kw if waves else 0.0, keep=keep, seed=seed, kd=kd, **boost)
        sink = float(rc.get("sink_keep", 0.0))
        kept_s = kept * (1 + (sink / keep - 1) * np.clip(kept - 1, 0, 1)) if waves and 0 < keep < sink else kept
        P = W.fine(W.runoff(float(sea)), box, dx, 1).astype(np.float32) * w.runoff_share
        place_inflow(P, qin64, h, dx, W.dx // dx)
        chunk = int(rg.get("chunk", 4)) * split
        for s in range(0, n8, chunk):
            K, Sc = strength(w, h, sed, rg)
            expo = np.zeros(h.shape, np.float32)
            if waves:
                expo = sea_exposure(W, h, box, dx, float(sea), rc)
                expo *= np.where(w.lat < cb["warm_south_of_deg"], cb.get("reef_shelter", 1.0), 1.0).astype(np.float32)
            n = min(chunk, n8 - s)
            q, surf, ocean, recv = erode(h, sed, wave, w.U, K, P, Sc, expo, dx, n, dt8, float(sea), par, kept_s, origin, salt)
            salt += n
        sea_total += n8
        log(f"sea at {sea} m: {n8} steps of {dt8:.0f} yr, land {(~ocean).sum() * dx * dx / 1e6:.1f} km2, {time.time() - t2:.0f} s")
    mark("sea_cycle", t1, steps=sea_total, land_km2=round(float((~ocean).sum() * dx * dx / 1e6), 2))
    del K, Sc, P, expo
    state.parent.mkdir(parents=True, exist_ok=True)
    np.savez(state, h=h, sed=sed, q=q, surf=surf, ocean=ocean, recv=recv, dx=dx, origin=np.array(origin), salt=salt)
    if stop == "sea":
        return save(name, w, W, h, sed, q, surf, ocean, recv, kept, {}, None, stats, out_dir, cfg)
    return finish(name, w, W, h, sed, q, surf, ocean, recv, kept, box, stats, out_dir, cfg, rg, stop, mark, t_all, log)


def finish(name, w, W, h, sed, q, surf, ocean, recv, kept, box, stats, out_dir, cfg, rg, stop, mark, t_all, log):
    """Everything after the sea-level cycle: ice, the final pin, the shore, the rivers' beds, then reefs and climate."""
    dx = w.dx

    # --------------------------------------------------------------- the ice ages, the shore, the rivers' beds, the reefs
    t1 = time.time()
    lake_level = iced = None
    icerec = {}
    sea_was = ocean.copy()
    if cfg.get("ice") and cfg["ice"].get("enabled", True):
        h, sed, ice_max, lake_level, icerec = ice_stage(W, h, sed, box, dx, cfg, rg)
        changed = ice_max > 1
        iced = ndi.binary_dilation(changed, iterations=2)
        ocean = sea_mask(h, ocean)
        surf = np.where(iced, np.where(ocean, 0.0, -1e9), surf)
        lakes = np.isfinite(lake_level)
        mark("ice", t1, ice_km2=round(float(changed.sum() * dx * dx / 1e6), 1), lakes_km2=round(float(lakes.sum() * dx * dx / 1e6), 2))
        del ice_max, changed
    if rg.get("final_steer", False):                             # pin the long wavelengths to the finished 64 m ground
        t2 = time.time()
        h0 = h.copy()
        dh = steer(h, sed, W.fine(W.l0["h"], box, dx).astype(np.float64), dx, float(rg["steer_km"]))
        # lakes on land move with their ground; the sea's surface does not (a drowned cell the pin lifts out of the sea is
        # land, not a lake standing at its old sea level plus the lift)
        surf = np.where((surf > h0 + 1e-3) & ~ocean, surf + dh, h)
        if lake_level is not None:
            lake_level = lake_level + dh
        del h0
        ocean = sea_mask(h, ocean | (h < 0) & (W.fine(W.l0["ocean"].astype(np.float32), box, dx, 1) > 0.5))
        mark("final_steer", t2, mean_abs_m=round(float(np.abs(dh).mean()), 2), max_abs_m=round(float(np.abs(dh).max()), 1))
        del dh
    t1 = time.time()
    h_was = h.copy()
    for _ in range(2):
        shore_sort(h, sed, dx, keep=iced)
    surf = np.where(h != h_was, h, surf)
    del h_was
    ocean = sea_mask(h, ocean)
    q = carry_flow(q, recv, sea_was & ~ocean, ~ocean, reach=int(96 * 64 / dx))   # the same 6 km reach as at 64 m
    if lake_level is not None:
        surf = np.where(np.isfinite(lake_level), np.maximum(lake_level, h), surf)
    mark("shore", t1)
    if rg.get("guide_rivers", False):                            # keep the 64 m rivers' courses across flats, then route again
        t1 = time.time()
        h, guided = guide_rivers(h, W.l0, box, dx, float(rg.get("guide_max_m", 3.0)))
        P = W.fine(W.runoff(0.0), box, dx, 1).astype(np.float32) * w.runoff_share
        place_inflow(P, W.inflow(box), h, dx, W.dx // dx)
        q, surf_k, ocean_k, recv = route_only(h, P, dx, kept, (int((w.z0 - W.grid.z0) // dx), int((w.x0 - W.grid.x0) // dx)), cfg)
        ocean = sea_mask(h, ocean | ocean_k)
        surf = np.where(ocean, 0.0, np.maximum(surf_k, h))
        if lake_level is not None:
            surf = np.where(np.isfinite(lake_level), np.maximum(lake_level, h), surf)
        mark("guide_and_route", t1, guided_cells=int(guided))
        del P, surf_k, ocean_k
    riv = {}
    if stop == "ice":
        return save(name, w, W, h, sed, q, surf, ocean, recv, kept, icerec, lake_level, stats, out_dir, cfg)
    t1 = time.time()
    if (cfg.get("rivers") or {}).get("enabled", False):
        from sim import rivers
        rv = rivers.apply(dict(h=h, sed=sed, q=q, surf=np.maximum(surf, h), ocean=ocean, recv=recv, dx=dx, x0=w.x0, z0=w.z0), cfg, kept, log=log)
        h, sed, surf, ocean = rv["h"].astype(np.float64), rv["sed"], rv["surf"], rv["ocean"]
        riv = {k: v for k, v in rv.items() if k.startswith("riv_")}
        del rv
    mark("rivers", t1)
    stats["seconds"] = round(time.time() - t_all, 1)
    return save(name, w, W, h, sed, q, surf, ocean, recv, kept, {**icerec, **riv}, lake_level, stats, out_dir, cfg, coral=True)


def guide_rivers(h, l0, box, dx, max_m):
    """Hold the 64 m rivers (the river step's centrelines, 10 m wide and more) to their courses across flat ground.

    On a wide flat floor the 8 m kernel's water follows the flood fill's paths, which are straight and can leave the
    valley by any side (New Vanton's river was sent across its floodplain into the next valley). Walking each 64 m
    centreline downstream, a cell is lowered to just under the lowest ground met so far upstream, so the line falls
    all the way; but only by up to `max_m`: where more would be needed the 8 m valley has moved and is trusted.
    Returns the new ground and the number of cells lowered."""
    h = h.copy()
    x, y, line, lev = l0["riv_x"], l0["riv_y"], l0["riv_line"], l0["riv_level"]
    ny, nx = h.shape
    c = ((x - box[0]) / dx).astype(np.int64)
    r = ((y - box[2]) / dx).astype(np.int64)
    inside = (c >= 2) & (c < nx - 2) & (r >= 2) & (r < ny - 2)
    n = 0
    for k in np.unique(line[inside]):
        i = np.flatnonzero((line == k) & inside)
        if i.size < 4:
            continue
        if lev[i[0]] < lev[i[-1]]:                                  # walk downstream
            i = i[::-1]
        run = np.inf
        for rr, cc in zip(r[i], c[i]):
            z = h[rr, cc]
            if z <= 0.0:                                            # the sea or a drowned reach: the walk ends
                break
            if z > run + max_m:                                     # the 8 m valley lies elsewhere here
                continue
            if z >= run:
                h[rr, cc] = run - 0.05
                n += 1
            run = min(run, h[rr, cc])
    return h, n


def route_only(h, P, dx, kept, origin, cfg):
    """Water routed over the finished ground with nothing moved: the kernel with every process off. Flow, water
    surface, sea and downstream links then fit the ground the later stages left, not the last erosion step's."""
    rb = cfg["run"]
    par = Params(kw=0.0, kd=0.0, k_lat=0.0, g=0.0, k_coast=0.0, seed=int(rb.get("seed", 0)), **boost_kw(rb))
    z = np.zeros(h.shape, np.float32)
    hh = np.array(h, np.float64)
    out = erode(hh, z.copy(), z.copy(), z, z, P, np.full(h.shape, 1e3, np.float32), z, dx, 1, 1.0, 0.0, par, kept, origin, 10 ** 6)
    assert np.array_equal(hh, h), "routing must not move ground"
    return out


def ice_stage(W, h, sed, box, dx, cfg, rg):
    """The ice ages (sim/ice.py) on a coarser grid (`region.ice_dx`) that reaches `ice_context_km` beyond the box, so ice
    from the ranges outside flows in. The ground outside the box is the finished 64 m ground (the only whole-map surface
    there is; it has been under ice once already, so this is context, not a result). The ice's change of the ground is
    then laid on the 8 m surface, and under thick ice the 8 m detail finer than the ice grid is planed off: ice wipes out
    gullies and leaves smooth, ice-moulded rock. Returns h, sed, the most ice (m) and the lake level (nan off lakes)."""
    di = int(rg.get("ice_dx", 32))
    f, fi = di // dx, W.dx // di
    ctx = 16 * int(round(float(rg.get("ice_context_km", 12.0)) / 1.024))     # whole 1024 m steps, as World snaps boxes
    H = up(W.cut(W.l0["h"], box, ctx), fi, 3).astype(np.float64)
    S = np.clip(up(W.cut(W.l0["sed"], box, ctx), fi, 1), 0, None).astype(np.float32)
    ny, nx = h.shape[0] // f, h.shape[1] // f
    blk = lambda a: a.reshape(ny, f, nx, f).mean(axis=(1, 3))
    o = ctx * fi
    hb = blk(h)
    H[o: o + ny, o: o + nx] = hb
    S[o: o + ny, o: o + nx] = blk(sed)
    big = (box[0] - ctx * W.dx, box[1] + ctx * W.dx, box[2] - ctx * W.dx, box[3] + ctx * W.dx)
    wb = World(di, W.grid, cfg, tuple(v / 1000.0 for v in big))
    assert wb.X.shape == H.shape, (wb.X.shape, H.shape)
    rain = up(W.cut(W.l0["rain"], box, ctx), fi, 1).astype(np.float32)
    temp = (sea_level_temperature(wb.lat) - 6.0 * np.maximum(H, 0.0) / 1000.0).astype(np.float32)
    g = ice.carve_planet(dict(h=H, sed=S, rain=rain, temp=temp, lat=wb.lat, units=wb.rock(H - S), dx=di, x0=wb.x0, z0=wb.z0), cfg)
    del wb, rain, temp
    dH = g["h"][o: o + ny, o: o + nx] - hb
    dS = g["sed"][o: o + ny, o: o + nx] - blk(sed)
    ice_max = up(g["ice_max"][o: o + ny, o: o + nx], f, 1)
    ll = g["lake_level"][o: o + ny, o: o + nx]
    till = up(g["till"][o: o + ny, o: o + nx], f, 1)
    fjord = up(g["fjords"][o: o + ny, o: o + nx].astype(np.float32), f, 1) > 0.5
    del g, H, S
    thick = np.clip((ice_max - 50.0) / 150.0, 0, 1)              # under 50 m of ice nothing is planed; over 200 m all of it
    fine = h - up(hb, f, 1)
    h = h + up(dH, f, 1) - fine * thick
    sed = np.clip(sed + up(dS, f, 1), 0, None).astype(np.float32)
    lake = up(np.where(np.isfinite(ll), ll, -1e4), f, 0)
    reach = ice_max > 1.0
    # only hollows the ice dug hold its lakes: the ice step's own lake test also passes closed hollows on thick loose
    # sediment, which on the mosaic of the 8 m box and its 64 m surroundings drowned river flats far from any ice
    dug = ndi.binary_dilation(reach, iterations=max(1, int(500 / dx)))
    lake_level = np.where((lake > h + 0.5) & dug, lake, np.nan)
    rec = dict(ice_max=ice_max.astype(np.float32), ice_limit=reach & ~ndi.binary_erosion(reach, border_value=1),
               ice_till=np.clip(till, 0, None).astype(np.float32), ice_fjord=fjord & (h < 0))   # as sim/planet.ice_record
    return h, sed, ice_max, lake_level, rec


def sea_exposure(W, h, box, dx, sea, rc):
    """Wave exposure needs the sea for 10 km round, beyond the box: computed at 64 m on a wider cut, with the box's own
    8 m sea averaged into it, then read back at 8 m."""
    pad = int(np.ceil(12000 / W.dx))
    mask = (W.cut(W.ck["h"], box, pad) < sea).astype(np.float32)
    f = W.dx // dx
    own = (h < sea).astype(np.float32)
    ny, nx = own.shape[0] // f, own.shape[1] // f
    mask[pad: pad + ny, pad: pad + nx] = own.reshape(ny, f, nx, f).mean(axis=(1, 3))
    lat = W.cut(W.l0["lat"], box, pad)
    e = exposure(mask > 0.5, W.dx, lat, float(rc.get("lee_wave_share", 1.0)), float(rc.get("wave_fetch_km", 5.0)))
    return np.clip(up(e, f, 1)[pad * f: -pad * f, pad * f: -pad * f], 0, 1).astype(np.float32)


def save(name, w, W, h, sed, q, surf, ocean, recv, kept, riv, lake_level, stats, out_dir, cfg, coral=False):
    t1 = time.time()
    dx = w.dx
    box = (w.x0, w.x1, w.z0, w.z1)
    if coral:
        h, built = reef.grow(h, q, w)
    else:
        built = np.zeros(h.shape, bool)
    surf = np.maximum(surf, h)
    if lake_level is not None:
        surf = np.where(np.isfinite(lake_level), np.maximum(lake_level, h), surf)
    # climate: rain from the whole map, temperature from the 8 m ground
    p = W.fine(W.l0["rain"], box, dx, 1).astype(np.float32)
    t = (sea_level_temperature(w.lat) - 6.0 * np.maximum(h, 0.0) / 1000.0).astype(np.float32)
    pet = np.maximum(0.25, 0.058 * t + 0.20)
    runoff = (p * np.exp(-pet / np.maximum(p, 1e-3))).astype(np.float32)
    units = w.rock(h - sed)
    units[built] = w.unit_id["reef"]
    ocean = sea_mask(h, ocean)
    out = Path(out_dir or OUT)
    out.mkdir(parents=True, exist_ok=True)
    path = out / f"L1_{name}{os.environ.get('VANDIR_TAG', '')}.npz"
    np.savez_compressed(path, h=h.astype(np.float32), sed=np.asarray(sed, np.float32), q=q.astype(np.float32), surf=surf.astype(np.float32),
                        ocean=ocean, recv=recv.astype(np.int32), units=units, rain=p, temp=t, runoff=runoff, lat=w.lat.astype(np.float32),
                        dx=dx, x0=w.x0, z0=w.z0, land_id=w.land_id, lands=np.array(w.lands), kept=kept, **riv)
    stats["stages"]["reef_climate_save"] = dict(seconds=round(time.time() - t1, 1), peak_mb=round(peak_mb()))
    stats["peak_mb"] = round(peak_mb())
    path.with_suffix(".json").write_text(json.dumps(stats, indent=1))
    return path


def tile_box(cfg, spec):
    tiles = cfg["region"]["tiles"]
    if spec in tiles:
        return tuple(float(v) for v in tiles[spec])
    return tuple(float(v) for v in spec.split(","))


if __name__ == "__main__":
    # python3 -m sim.region west <tile name | x0,x1,y0,y1> [name] [--stop refine|sea|ice]
    args = sys.argv[1:]
    stop = None
    resume = None
    if "--resume" in args:
        i = args.index("--resume")
        resume = args[i + 1]
        del args[i: i + 2]
    if "--stop" in args:
        i = args.index("--stop")
        stop = args[i + 1]
        del args[i: i + 2]
    if not args or args[0] != "west":
        sys.exit(__doc__)
    cfg = load_config()
    spec = args[1]
    name = args[2] if len(args) > 2 else spec
    print(run(name, tile_box(cfg, spec), cfg, stop=stop, resume=resume))
