"""The planet pass (L0): uplift against rivers, with rainfall that answers to the mountains.

Runs coarse for millions of years, refines the grid twice, then plays the last swing of sea level:
down while the rivers cut across the shelf, and back up to drown their lower valleys.

    python3 -m sim.planet            ->  out/planet/L0.npz
"""

from __future__ import annotations

import importlib
import json
import os
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from sim import ice, reef
from sim.climate import climate, settings as climate_settings, surface_temperature
from sim.grid import Grid
from sim import lem
from sim.lem import Params, step
from sim.tectonics import ROOT, World, load_config, smoothstep

OUT = ROOT / "out" / "planet"


def exposure(ocean: np.ndarray, dx: float, lat: np.ndarray | None = None, lee_share: float = 1.0, fetch_km: float = 5.0) -> np.ndarray:
    """How open each place is to waves, 0 to 1: the share of sea nearby and in the wider neighbourhood.

    With `lat` given, swell comes from where the wind does (north-west in the westerlies, east-north-east in the
    trades, as in sim/climate.py): a shore with land a few km upwind of it gets only `lee_share` of the attack.
    """
    o = ocean.astype(np.float32)
    near = ndi.uniform_filter(o, max(3, int(round(1500 / dx)) | 1))
    wide = ndi.uniform_filter(ndi.zoom(o, 0.25, order=1), max(3, int(round(9000 / dx / 4)) | 1))
    if lat is not None and lee_share < 1.0:
        n = fetch_km * 1000.0 / dx / 4
        up = lambda az: ndi.shift(wide, (n * np.cos(np.deg2rad(az)), -n * np.sin(np.deg2rad(az))), order=1, mode="nearest")   # the sea share upwind
        wl = np.clip((ndi.zoom(lat, 0.25, order=1)[: wide.shape[0], : wide.shape[1]] - 29.0) / 8.0, 0, 1)
        wl = np.pad(wl, ((0, wide.shape[0] - wl.shape[0]), (0, wide.shape[1] - wl.shape[1])), mode="edge")
        open_up = np.clip((wl * up(315.0) + (1 - wl) * up(65.0) - 0.45) / 0.4, 0, 1)
        wide = wide * (lee_share + (1 - lee_share) * open_up)
    wide = ndi.zoom(wide, (o.shape[0] / wide.shape[0], o.shape[1] / wide.shape[1]), order=1)
    return np.clip(4.0 * near * wide, 0, 1).astype(np.float32)


def shore_sort(h: np.ndarray, sed: np.ndarray, dx: float, sea: float = 0.0, keep: np.ndarray | None = None) -> None:
    """Waves and tides spread loose sand at the shoreline into smooth bars and flats. Changes h and sed in place.

    The delta walker in the erosion kernel drops river sand cell by cell, which leaves a stipple of
    one-cell islets and pools at river mouths. Real shores of loose sand are smooth: within a few metres
    of sea level the sand surface is averaged over about 250 m, never cutting into rock, and sand islets
    too small to survive a storm are left as shoals just under the water.
    `keep` marks ground to leave alone (rock and till the ice carved or dumped: skerries are not sand).
    """
    rock = h - sed
    loose = np.ones(h.shape, bool) if keep is None else ~keep
    for _ in range(3):
        band = (sed > 0.3) & (np.abs(h - sea) < 5.0) & loose
        wgt = ndi.gaussian_filter(band.astype(np.float32), 250.0 / dx)      # sand is averaged with sand only: mixing in the valley
        smooth = ndi.gaussian_filter(np.where(band, h, 0.0), 250.0 / dx) / np.maximum(wgt, 1e-6)   # walls beside a narrow estuary
        h[band] = np.maximum(rock[band], smooth[band])                      # would lift its floor out of the sea
    # A sand flat lying within a few decimetres of sea level is neither land nor water cell by cell: the tide covers the
    # lower part (a mud flat, drawn as shallow water) and leaves the upper part as beach. The line between them follows
    # the smoothed surface, so it is a smooth shoreline and not a stipple of one-cell islets.
    flat = (sed > 0.3) & (np.abs(h - sea) < 0.4) & loose
    h[flat] = np.maximum(rock[flat], np.where(h[flat] > sea + 0.15, sea + 0.4, sea - 0.4))
    for land_side in (True, False):                                 # sand islets, then pools cut off behind sand
        m = (h > sea) if land_side else (h <= sea)
        lab, n = ndi.label(m)
        if not n:
            continue
        size = np.bincount(lab.ravel(), minlength=n + 1) * dx * dx
        top = ndi.maximum(sed, lab, np.arange(n + 1))
        small = (size < 60000.0) & (top > 0.3)
        small[0] = False
        cells = small[lab] & (sed > 0.3) & loose
        if land_side:
            h[cells] = np.maximum(rock[cells], sea - 0.6)
        else:
            h[cells] = np.maximum(h[cells], sea + 0.4)
    np.subtract(h, rock, out=rock)
    sed[:] = np.clip(rock, 0, None)


def kept_share(w) -> np.ndarray:
    """How much of a river's sand its mouth keeps, relative to the usual share (provinces' `kept_share`, default 1).

    Quiet, near-tideless coasts keep it and build deltas; strongly tidal ones flush it out to sea. Blended across
    about a kilometre so a province edge leaves no line in the sea floor, and exactly 1 a few km away, so coasts
    that set nothing run exactly as before.
    """
    out = np.ones(w.prov.shape, np.float32)
    for i, p in enumerate(w.design.provinces):
        if "kept_share" in p:
            out[w.prov == i] = p["kept_share"]
    if not (out != 1).any():
        return out
    out = ndi.gaussian_filter(out, 1000.0 / w.dx)
    out[np.abs(out - 1) < 1e-3] = 1.0
    return out


def refine(a: np.ndarray, shape, order=3) -> np.ndarray:
    return ndi.zoom(a, (shape[0] / a.shape[0], shape[1] / a.shape[1]), order=order)


def run(levels=None, log=print, box=None, tag=None, checkpoint=None, cfg=None):
    """The whole planet pass. `box` (x0, x1, y0, y1 in world km) runs one region only, saved under `tag`.

    `checkpoint` (a path, or the environment variable VANDIR_CHECKPOINT=1 for out/planet/L0_<dx>_presea.npz) saves the
    state just before the sea-level cycle: the surface, its loose sediment and the waves' undercutting. The regional
    pass (sim/region.py) starts from it. Saving copies the arrays and changes nothing in the run.

    A region run is for trying things quickly. Its sea-floor edges are open, rain from land outside the
    box is missing, and heights come out a few percent different from the whole-world run.
    """
    cfg, grid = (cfg or load_config()), Grid.load()
    salts = SaltLog(log) if box is None else None                # salt replay (PROPOSAL, off by default): whole map only
    pad = 0.0 if box is None else 70.0                          # a region is surrounded by open sea for the rain model
    rc = cfg["run"]
    levels = levels or rc["levels"]
    base = float(rc["base_level_m"])
    total = sum(dt * n for _, dt, n in levels)
    built = set()
    rb = rc.get("river_boost", {})                              # life-size rivers (DECISIONS.md, 17 December)
    boost = dict(boost_from=float(rb.get("from_m3s", 0.12)), boost_power=float(rb.get("power", 0.0)), boost_max=float(rb.get("max", 400.0)),
                 boost_load=float(rb.get("mouth_load", 0.0)), boost_cut=float(rb.get("cut_share", 1.0)),
                 great_from=float(rb.get("great_from_m3s", 0.0)), great_full=float(rb.get("great_full_m3s", 0.0)))
    ccfg = climate_settings(cfg)                                 # the climate block, with the proposal merged in when it is on
    seed = int(rc.get("seed", 0))                               # VANDIR_SET="run.seed=1" re-rolls the kernel's random draws only
    par = Params(kw=0.0, keep=float(rc.get("kept_long", 0.06)), seed=seed, **{**boost, "boost_load": 0.0})   # the extra mouth sand belongs to the
                                                                # last sea-level cycle only: over millions of years it would silt up the seas
    t_now, h, sed, w = 0.0, None, None, None
    for dx, dt, nsteps in levels:
        t0 = time.time()
        w = World(dx, grid, cfg, box)
        kept = kept_share(w)
        if h is None:
            h, sed = w.h0.astype(np.float64), np.zeros(w.h0.shape, np.float32)
        else:
            h = refine(h, w.X.shape).astype(np.float64) + 1.5 * w.noise("refine", 4 * dx / 1000.0, 2) * (h_land_mask(refine(h, w.X.shape), base))
            sed = np.clip(refine(sed, w.X.shape, 1), 0, None).astype(np.float32)
        expo = np.zeros(h.shape, np.float32)
        wave = np.zeros(h.shape, np.float32)
        runoff = np.full(h.shape, par.p0, np.float32)
        sub = 4
        for s in range(0, nsteps, sub):
            for v in w.vol:                                      # a volcano is built when its time comes
                if v["name"] not in built and total - t_now <= v["age"]:
                    w.build(h, v)
                    built.add(v["name"])
            if s % rc["climate_every"] == 0:
                _, _, runoff = climate(h - base, dx, w.lat, regions=w.land_id, pad_km=pad, origin=(w.x0, w.z0), **ccfg)
                runoff = runoff * w.runoff_share
            K, Sc = w.erodibility(w.rock(h - sed))
            n = min(sub, nsteps - s)
            q, surf, ocean, recv = step(h, sed, wave, w.U, K, runoff, Sc, expo, dx, n, dt, base, par, kept,
                                        salt_fix=salts.fix(f"{dx} m") if salts else None)
            if salts:
                salts.note(f"{dx} m")
            t_now += n * dt
        if dx == levels[-1][0]:
            for v in w.vol:                                      # the very youngest, missed by the coarse time steps
                if v["name"] not in built:
                    w.build(h, v)
                    built.add(v["name"])
        land = ~ocean
        log(f"{dx} m: {nsteps} steps of {dt} yr in {time.time() - t0:.0f} s; highest {h.max() - base:.0f} m above the low sea; land {land.sum() * dx * dx / 1e6:.0f} km2")

    # the last swing of sea level, at the finest level
    dx = levels[-1][0]
    if checkpoint is None and os.environ.get("VANDIR_CHECKPOINT"):
        checkpoint = OUT / ((f"L0_{dx}_presea" if tag is None else f"L0_{dx}_{tag}_presea") + os.environ.get("VANDIR_TAG", "") + ".npz")
    if checkpoint is not None:
        save_checkpoint(checkpoint, h, sed, wave, w, t_now, base)
        log(f"checkpoint before the sea-level cycle: {checkpoint}")
    cb = cfg["carbonate"]
    for sea, dt, nsteps, waves, keep in rc["sea_cycle"]:
        par = Params(kw=Params().kw if waves else 0.0, keep=keep, seed=seed, **boost)
        # A drowned valley is flushed at every fall of the sea, so the lumped high stand keeps one high stand's sand there.
        # A quiet sinking shelf drawn to keep its river's mud (kept_share above 1) is never flushed: it keeps sink_keep.
        sink = float(rc.get("sink_keep", 0.0))
        kept_s = kept * (1 + (sink / keep - 1) * np.clip(kept - 1, 0, 1)) if waves and 0 < keep < sink else kept
        for s in range(0, nsteps, 2):
            _, _, runoff = climate(h - sea, dx, w.lat, regions=w.land_id, pad_km=pad, origin=(w.x0, w.z0), **ccfg)
            runoff = runoff * w.runoff_share
            K, Sc = w.erodibility(w.rock(h - sed))
            if waves:
                expo = exposure(h < sea, dx, w.lat, float(rc.get("lee_wave_share", 1.0)), float(rc.get("wave_fetch_km", 5.0)))
                expo *= np.where(w.lat < cb["warm_south_of_deg"], cb.get("reef_shelter", 1.0), 1.0).astype(np.float32)   # reefs break the swell
            q, surf, ocean, recv = step(h, sed, wave, w.U, K, runoff, Sc, expo, dx, min(2, nsteps - s), dt, float(sea), par, kept_s,
                                        salt_fix=salts.fix(f"sea {sea} m") if salts else None)
            if salts:
                salts.note(f"sea {sea} m")
        log(f"sea at {sea} m: land {(~ocean).sum() * dx * dx / 1e6:.0f} km2, highest {h.max() - sea:.0f} m")
    if salts:
        salts.finish()
    lake_level = carved = iced = None
    icerec = {}                                                 # the ice-age record, saved with the result (new keys only)
    sea_was = ocean.copy()                                      # the sea as the river step last saw it
    if cfg.get("ice") and cfg["ice"].get("enabled", True):       # the ice ages carve the far north (sim/ice.py)
        t0 = time.time()
        p, t, _ = climate(h, dx, w.lat, regions=w.land_id, pad_km=pad, origin=(w.x0, w.z0), **ccfg)
        if (cfg.get("climate_proposal") or {}).get("enabled") and cfg["climate_proposal"].get("ice_keeps_old_temperature", True):
            t = surface_temperature(h, dx, w.lat, cold_seas=ccfg.get("cold_seas"), origin=(w.x0, w.z0))   # the ice ages keep the air they
                                                                # were tuned on (studies/climate/README.md); a cold sea (PROPOSAL) still counts
        g = ice.carve_planet(dict(h=h, sed=sed, rain=p, temp=t, lat=w.lat, units=w.rock(h - sed), dx=dx, x0=w.x0, z0=w.z0), cfg)
        changed = carved = g["h"] != h.astype(np.float32)
        # Skerries and moraine are not beach sand, so the shoreline step leaves alone what the ice covered. (The ice step
        # also shifts low sandy ground far from any ice, by up to a few metres: that is still sand for the waves to sort.)
        iced = ndi.binary_dilation(g["ice_max"] > 1, iterations=2)
        h, sed = g["h"].astype(np.float64), g["sed"]
        ocean = np.where(changed, g["ocean"], ocean)
        surf = np.where(changed, np.where(g["ocean"], 0.0, -1e9), surf)   # the river step's water surface no longer fits carved ground
        lake_level = np.where(g["lakes"], g["lake_level"], np.nan)
        icerec = ice_record(g)
        log(f"ice ages: {time.time() - t0:.0f} s; ice reached {(g['ice_max'] > 1).sum() * dx * dx / 1e6:.0f} km2, "
            f"{g['lakes'].sum() * dx * dx / 1e6:.1f} km2 of new lakes")
    h_was = h.copy()
    for _ in range(2):                                          # waves smooth the loose sand at the shoreline. The second round
        shore_sort(h, sed, dx, keep=iced)                       # clears the one-cell bars and pools the first leaves at its own edges
    surf = np.where(h != h_was, h, surf)                        # the old water surface no longer fits ground the waves moved
    ocean = sea_mask(h, ocean)                                  # ground the sea cycle, ice or sand has since raised is land,
    q = carry_flow(q, recv, sea_was & ~ocean, ~ocean)           # and the river crosses it at its full flow
    riv = {}
    if lake_level is not None:                                  # the river step must see the lakes the ice dug as lakes
        surf = np.where(np.isfinite(lake_level), np.maximum(lake_level, h), surf)
    if (cfg.get("rivers") or {}).get("enabled", False):         # meanders, oxbows, floodplains, braids and deltas (sim/rivers.py)
        from sim import rivers
        rv = rivers.apply(dict(h=h, sed=sed, q=q, surf=np.maximum(surf, h), ocean=ocean, recv=recv, dx=dx, x0=w.x0, z0=w.z0), cfg, kept, log=log)
        h, sed, surf, ocean = rv["h"].astype(np.float64), rv["sed"], rv["surf"], rv["ocean"]
        riv = {k: v for k, v in rv.items() if k.startswith("riv_")}
    h, coral = reef.grow(h, q, w)                               # coral builds on what erosion left
    surf = np.maximum(surf, h)
    if lake_level is not None:                                  # lakes the ice dug (the river step's lakes are refilled by it)
        surf = np.where(np.isfinite(lake_level), np.maximum(lake_level, h), surf)
    p, t, runoff = climate(h, dx, w.lat, regions=w.land_id, pad_km=pad, origin=(w.x0, w.z0), **ccfg)
    units = w.rock(h - sed)
    units[coral] = w.unit_id["reef"]
    OUT.mkdir(parents=True, exist_ok=True)
    name = (f"L0_{dx}" if tag is None else f"L0_{dx}_{tag}") + os.environ.get("VANDIR_TAG", "") + ".npz"   # VANDIR_TAG names a trial
    ocean = sea_mask(h, ocean)
    np.savez_compressed(OUT / name, h=h.astype(np.float32), sed=sed, q=q.astype(np.float32), surf=surf.astype(np.float32), ocean=ocean,
                        recv=recv.astype(np.int32),             # each cell's downstream neighbour (row * width + column) at the last river step
                        units=units, rain=p, temp=t, runoff=runoff, lat=w.lat.astype(np.float32), dx=dx, x0=w.x0, z0=w.z0,
                        land_id=w.land_id, lands=np.array(w.lands), kept=kept, **icerec, **riv)
    return OUT / name


SALTS = ROOT / "studies" / "planet" / "agreed_salts.json"


class SaltLog:
    """Salt replay (PROPOSAL, 19 December 2026; off by default). The erosion kernel salts every call's random draws with
    a sum of ground height over the whole raster (sim/lem.c), so a change anywhere, even a small island on the open
    ocean, re-draws every river's random choices on every land. Recording the agreed run's salts, call by call, and
    feeding them back makes a trial draw the same numbers as the agreed map.

    VANDIR_SALT_RECORD=1 (or a path) writes the salts of this whole-map run to studies/planet/agreed_salts.json.
    VANDIR_SALT_REPLAY=1 (or a path) feeds them back. A run whose kernel calls do not line up with the recording (a
    different count, or a call at a different stage) stops with an error: a misaligned list is never replayed.
    Neither set: the kernel's own salts, exactly as before."""

    def __init__(self, log=print):
        rec, rep = os.environ.get("VANDIR_SALT_RECORD"), os.environ.get("VANDIR_SALT_REPLAY")
        pick = lambda v: SALTS if v in ("1", "true", "yes") else Path(v)
        self.mode = "replay" if rep else ("record" if rec else None)
        self.path = pick(rep) if rep else (pick(rec) if rec else None)
        self.calls, self.i, self.log = [], 0, log
        if self.mode == "replay":
            self.want = json.loads(self.path.read_text())["calls"]
            log(f"salt replay: {len(self.want)} recorded calls from {self.path}")

    def fix(self, stage):
        if self.mode != "replay":
            return None
        if self.i >= len(self.want) or self.want[self.i][0] != stage:
            got = self.want[self.i][0] if self.i < len(self.want) else "the end of the recording"
            raise RuntimeError(f"salt replay misaligned at kernel call {self.i}: this run is at '{stage}', the recording at '{got}'")
        return int(self.want[self.i][1])

    def note(self, stage):
        if self.mode == "replay" and lem.LAST_SALT != int(self.want[self.i][1]):
            raise RuntimeError(f"salt replay: call {self.i} used {lem.LAST_SALT}, not the recorded {self.want[self.i][1]}")
        self.calls.append([stage, int(lem.LAST_SALT)])
        self.i += 1

    def finish(self):
        if self.mode == "replay" and self.i != len(self.want):
            raise RuntimeError(f"salt replay misaligned: this run made {self.i} kernel calls, the recording has {len(self.want)}")
        if self.mode == "record":
            stages = {}
            for st, _ in self.calls:
                stages[st] = stages.get(st, 0) + 1
            self.path.write_text(json.dumps({"note": "the agreed whole map's kernel salts, one per call in call order (sim/planet.py, "
                                             "SaltLog). Recorded with VANDIR_SALT_RECORD; replayed with VANDIR_SALT_REPLAY.",
                                             "count": len(self.calls), "stages": stages, "calls": self.calls}, indent=0) + "\n")
            self.log(f"salt record: {len(self.calls)} kernel calls written to {self.path}")
        elif self.mode == "replay":
            self.log(f"salt replay: all {self.i} kernel calls drew the agreed salts")


# ------------------------------------------------------------------ overlays (PROPOSAL, 19 December 2026)
# A small new piece far out on the open ocean (the cold island, studies/layout/cold_island) is built in its own run box and
# laid into the agreed whole map, so that every other land keeps the agreed map bit for bit in every array. The piece's
# builder writes an `overlays` entry, and its strip() gives back the config without the piece: the agreed map is built
# from that, then the box with the piece, by the same code, and the box is laid in, feathered over a ring of deep open
# sea at the box's edge. Outside the box nothing is recomputed. What the piece would truly change outside its box (its
# rain field, tides) is left out on purpose and measured in the piece's README.

def run_with_overlays(levels=None, log=print, tag=None, checkpoint=None):
    """The whole map with its overlays: the map without them, then each overlay's box, laid in."""
    path = ROOT / "config" / "planet.yaml"
    text = path.read_text()
    full = load_config()
    base_text = text
    for ov in full["overlays"]:
        base_text = importlib.import_module(ov["builder"]).strip(base_text)
    with tempfile.NamedTemporaryFile("w", suffix=".yaml", delete=False) as f:
        f.write(base_text)
    base_cfg = load_config(Path(f.name))
    os.unlink(f.name)
    want_ck = checkpoint is not None or bool(os.environ.get("VANDIR_CHECKPOINT"))
    log("overlays: the whole map without them first")
    out = run(levels, log, tag=tag, checkpoint=checkpoint, cfg=base_cfg)
    keep = os.environ.get("VANDIR_KEEP_BASE")                   # a copy of the map without the overlays, for proofs
    if keep:
        import shutil
        shutil.copy(out, Path(keep) / out.name)
    dx = int(levels[-1][0]) if levels else int(full["run"]["levels"][-1][0])
    ck = OUT / ((f"L0_{dx}_presea" if tag is None else f"L0_{dx}_{tag}_presea") + os.environ.get("VANDIR_TAG", "") + ".npz") if want_ck else None
    ckd = dict(np.load(ck)) if ck is not None and ck.exists() else None
    if keep and ck is not None and ck.exists():
        shutil.copy(ck, Path(keep) / ck.name)
    d = dict(np.load(out))
    for ov in full["overlays"]:
        name = ov["name"]
        box = full["run"]["boxes"][name]
        log(f"overlay {name}: its box {box} with the piece")
        bout = run(levels, log, box=box, tag=name, checkpoint=(OUT / f"L0_{dx}_{name}_presea_overlay.npz") if ckd is not None else None, cfg=full)
        b = dict(np.load(bout))
        lay_in(d, b, box, float(ov.get("feather_km", 2.5)), log)
        if ckd is not None:
            bc = dict(np.load(OUT / f"L0_{dx}_{name}_presea_overlay.npz"))
            lay_in(ckd, bc, box, float(ov.get("feather_km", 2.5)), log, keys=("h", "sed", "wave"))
    np.savez_compressed(out, **d)
    if ckd is not None:
        np.savez(ck, **ckd)
    log(f"overlays laid in: {out}")
    return out


def overlay_weight(shape, dx, x0, z0, box, feather_km):
    """0 outside the box (x0, x1, y0, y1 world km), rising smoothly to 1 over feather_km inside its edges."""
    ny, nx = shape
    xk = (x0 + dx * (np.arange(nx) + 0.5)) / 1000.0
    zk = (z0 + dx * (np.arange(ny) + 0.5)) / 1000.0
    ex = np.minimum(xk - box[0], box[1] - xk)[None, :]
    ez = np.minimum(zk - box[2], box[3] - zk)[:, None]
    e = np.minimum(ex, ez)
    return np.where(e >= 0, smoothstep(e / feather_km), 0.0)


def lay_in(d, b, box, feather_km, log=print, keys=None):
    """Lay the box run `b` into the whole-map arrays `d` in place. Inside the ring every array is the box's; in the ring,
    which must be open sea deeper than 100 m in both, ground and sediment are blended and the rest is the map's."""
    dx = float(d["dx"])
    r0, c0 = int(round((float(b["z0"]) - float(d["z0"])) / dx)), int(round((float(b["x0"]) - float(d["x0"])) / dx))
    nyb, nxb = b["h"].shape
    sl = (slice(r0, r0 + nyb), slice(c0, c0 + nxb))
    w = overlay_weight((nyb, nxb), dx, float(b["x0"]), float(b["z0"]), box, feather_km)
    ring = (w > 0) & (w < 1)
    deep = (b["h"] < -100) & (d["h"][sl] < -100)
    if not deep[ring].all():
        raise RuntimeError(f"overlay ring is not all open sea deeper than 100 m: {int((~deep & ring).sum())} cells")
    inner = w >= 1
    NX = d["h"].shape[1]
    for k in (keys or b.keys()):
        if k in ("dx", "x0", "z0", "t_now", "base", "lands", "riv_class_names", "riv_kinds") or k.startswith("riv_") and np.ndim(b[k]) != 2:
            continue
        if k not in d or np.ndim(b[k]) != 2 or b[k].shape != (nyb, nxb):
            continue
        a = d[k][sl]
        if k == "recv":                                  # a cell's downstream neighbour, as a flat index: into the whole map
            rv = b[k]
            rr, cc = np.divmod(np.maximum(rv, 0), nxb)
            val = np.where(rv >= 0, (rr + r0) * NX + (cc + c0), -1).astype(a.dtype)
        else:
            val = b[k]
        if k in ("h", "sed", "wave"):
            new = (w * val + (1 - w) * a).astype(a.dtype)
            new = np.where(inner, val, np.where(w > 0, new, a))
        else:
            new = np.where(inner, val, a).astype(a.dtype)
        d[k][sl] = new
    if keys is None:
        if "lands" in b:
            d["lands"] = b["lands"]                     # the piece's land is appended: no other land's id changes
        if "riv_line" in b and np.size(b["riv_line"]):  # the piece's river lines, appended with their own ids
            off = int(d["riv_line"].max()) + 1 if np.size(d["riv_line"]) else 0
            poff = int(np.size(d.get("riv_parent", [])))
            for k in ("riv_x", "riv_y", "riv_width", "riv_outer", "riv_depth", "riv_bank", "riv_level", "riv_kind", "riv_q"):
                d[k] = np.concatenate([d[k], b[k]])
            d["riv_line"] = np.concatenate([d["riv_line"], b["riv_line"] + off])
            if "riv_parent" in b:
                d["riv_parent"] = np.concatenate([d["riv_parent"], np.where(b["riv_parent"] >= 0, b["riv_parent"] + poff, -1)])
        log(f"  laid in: {int(inner.sum())} cells from the box, {int(ring.sum())} feathered on open sea")


def ice_record(g: dict) -> dict:
    """What the ice ages leave for later stages (the drop test, moraines, drumlins, raised beaches), from sim/ice.py's result:
    ice_max   the thickest ice that stood on each cell at any stage, m (0 where the ice never reached)
    ice_limit True on the outermost ice-covered cells, where the ice stopped: its greatest extent, where end moraines lie
    ice_till  till and moraine the ice left, m
    ice_fjord sea the ice deepened by more than `fjord_cut_m`"""
    reach = g["ice_max"] > 1.0
    return dict(ice_max=np.asarray(g["ice_max"], np.float32), ice_limit=reach & ~ndi.binary_erosion(reach, border_value=1),
                ice_till=np.asarray(g["till"], np.float32), ice_fjord=np.asarray(g["fjords"], bool))


def save_checkpoint(path, h, sed, wave, w, t_now, base):
    """The state of the run just before the sea-level cycle, enough to replay everything after it at a finer cell size."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    np.savez(path, h=np.array(h, np.float64), sed=np.array(sed, np.float32), wave=np.array(wave, np.float32), dx=w.dx,
             x0=w.x0, z0=w.z0, t_now=t_now, base=base)


def sea_mask(h, ocean):
    """The sea: ground below sea level that is joined to water already known to be sea. Ground since raised above
    the sea is land, and ground since lowered below it beside the sea (ice-cut inlets, wave-cut sand) is sea."""
    lab, _ = ndi.label(h < 0.0, structure=np.ones((3, 3)))
    keep = np.unique(lab[ocean & (h < 0.0)])
    return np.isin(lab, keep[keep > 0])


def carry_flow(q, recv, gap, land, reach=96):
    """Carry each river's flow down across `gap` cells: land now, but sea when the river step last ran (bay-head
    flats), where the kernel's flow is not a river's. Follows the downstream links for up to `reach` cells."""
    q = np.array(q, np.float64)
    flat, r = q.ravel(), recv.ravel()
    q[gap] = 0.0
    src = np.flatnonzero(land.ravel() & (r >= 0))
    src = src[gap.ravel()[r[src]]]
    for _ in range(reach):
        if src.size == 0:
            break
        np.maximum.at(flat, r[src], flat[src])
        nxt = r[src]
        nxt = nxt[r[nxt] >= 0]
        src = np.unique(nxt[gap.ravel()[r[nxt]]])
    return q


def h_land_mask(h, base):
    return (h > base).astype(np.float64)


if __name__ == "__main__":
    # python3 -m sim.planet [coarse|medium|full] [region]     region = a name under run.boxes in config/planet.yaml
    args = sys.argv[1:]
    cfg = load_config()
    lv = None
    if args and args[0] in ("coarse", "medium", "full"):          # "coarse" stops at the first level, "medium" at the second
        lv = cfg["run"]["levels"][: {"coarse": 1, "medium": 2, "full": 3}[args.pop(0)]]
    box = tag = None
    if args:
        tag = args[0]
        box = cfg["run"]["boxes"][tag]
    if box is None and cfg.get("overlays"):                    # a piece laid into the agreed map (PROPOSAL, the cold island)
        print(run_with_overlays(lv))
    else:
        print(run(lv, box=box, tag=tag))
