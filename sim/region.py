"""The regional pass (L1): the whole-map result taken down to 8 m, one box at a time.

    python3 -m sim.region west harbour                  ->  out/region/L1_harbour.npz
    python3 -m sim.region west -90,-68,-39,-17 mybox    ->  out/region/L1_mybox.npz  (x0,x1,y0,y1 in world km)
    python3 -m sim.region west harbour --stop refine    ->  stop after a stage (refine, sea, ice), for trials
    python3 -m sim.region west harbour --resume sea     ->  start again after the sea-level cycle (saved on every run as
                                                            out/region/_state_harbour_sea.npz), to try the later stages
    python3 -m sim.region west harbour --resume auto    ->  after a crash: start again after the last stage saved (refine,
                                                            relief, each part of the sea-level cycle, sea)
    python3 -m sim.region west harbour --no-state       ->  write no _state_ resume files (or VANDIR_NO_STATE=1); the
                                                            same tile, plus its join copy L1_harbour_ice; a cut means
                                                            starting the tile again
    python3 -m sim.region join OUT A B [--feather 3] [--box x0,x1,y0,y1]  ->  tiles run with --stop ice, feathered over their
                                                            overlaps, then rivers, reefs and climate on the joined raster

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

import copy
import json
import os
import resource
import sys
import time
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from sim import ice, reef
from sim.climate import climate, sea_level_temperature, settings as climate_settings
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


def lowpass_long(a, dx, sigma_m):
    """Gaussian low-pass of spread sigma_m, done on 4 x coarser blocks when the spread is wide (the field it makes is
    smooth, and a 250 m Gaussian on 14 million 8 m cells costs seconds each call). Boxes are whole 1024 m steps, so the
    blocks fit."""
    s = sigma_m / dx
    ny, nx = a.shape
    if s < 8 or ny % 4 or nx % 4:
        return lowpass(a, s)
    b = np.asarray(a, np.float64).reshape(ny // 4, 4, nx // 4, 4).mean(axis=(1, 3))
    return up(lowpass(b, s / 4), 4, 1)


def pin_uplift(h, target, dx, sigma_m, years):
    """The pin as slow uplift (or sinking): the long-wavelength gap between the ground and the target, as a rate (m/yr)
    that closes it over the next `years`. Rivers keep cutting while the ground moves, so valley floors stay graded; an
    instant correction lifted valley fills as smooth bumps and left them below their outlets (second cut, fine-relief
    study)."""
    return (lowpass_long(target - h, dx, sigma_m) / years).astype(np.float32)


def open_rim(h, h_ref, w=2):
    """An open box edge: the outer w cells take the change (since h_ref) of the cell just inside them, so a river that cuts
    down inside the box is not dammed by an edge held at its old height (the kernel's rim cells are fixed outlets)."""
    for k in range(w - 1, -1, -1):
        h[k, :] = h_ref[k, :] + (h[k + 1, :] - h_ref[k + 1, :])
        h[-1 - k, :] = h_ref[-1 - k, :] + (h[-2 - k, :] - h_ref[-2 - k, :])
        h[:, k] = h_ref[:, k] + (h[:, k + 1] - h_ref[:, k + 1])
        h[:, -1 - k] = h_ref[:, -1 - k] + (h[:, -2 - k] - h_ref[:, -2 - k])


def relief_cfg():
    """The 8 m failure angles per rock (config/relief.yaml, calibrated on real slope tails in the fine-relief study)."""
    import yaml
    return yaml.safe_load((ROOT / "config" / "relief.yaml").read_text())


def sc_floor(W, box, dx, factor):
    """The gentlest failure slope (tan) an 8 m cell may have: the 64 m ground's own slope there (before and after the
    sea-level cycle, the steeper) times `factor`. Rock that stands at 45 degrees over a 64 m cell stands at least that steep
    at 8 m; without this floor the 8 m angles per rock (34 to 46 degrees) chop down the 64 m map's steepest faces (median
    44.5 degrees above 1,000 m on West's range) and the summits with them."""
    out = None
    for a in (W.ck["h"], W.l0["h"]):
        gy, gx = np.gradient(W.fine(a, box, dx).astype(np.float64), float(dx))
        s = np.hypot(gx, gy)
        out = s if out is None else np.maximum(out, s)
    return (out * factor).astype(np.float32)


def sc8_field(w, noise=None):
    """Failure slope (tan) at 8 m: an angle per rock unit (relief.yaml sc8_deg) and a position-keyed multiplier (1 +
    sc8_noise x noise of 30 to 240 m) so failed faces are not planed into flat facets. Returns (table per unit, multiplier);
    the slope of a cell is table[unit] x multiplier. Same numbers as the fine-relief study's common.slope_limit_8m;
    `noise` (fourth cut) overrides sc8_noise."""
    from studies.relief.common import fbm, seed_of
    rcfg = relief_cfg()
    tab = np.tan(np.radians(np.array([rcfg["sc8_deg"].get(n, rcfg["sc8_deg"]["default"]) for n in w.unit_names], float)))
    amp = float(rcfg["sc8_noise"] if noise is None else noise)
    mul = 1 + amp * fbm(w.X * 1000.0, w.Y * 1000.0, 240.0, 30.0, 3.0, seed_of("relief", "sc8") & 0x7FFFFFFF)
    return tab, mul.astype(np.float32)


# ------------------------------------------------------------------------------------------------ fourth cut (PROPOSAL)
def slope64(W, box, dx):
    """Slope (tan) of the finished 64 m ground read on to the box at dx, averaged over one 64 m cell: what the 64 m map
    says the ground is like at the spot (gentle flat, rolling ground, hillside)."""
    gy, gx = np.gradient(W.fine(W.l0["h"], box, dx).astype(np.float64), float(dx))
    return ndi.uniform_filter(np.hypot(gx, gy), max(1, W.dx // dx)).astype(np.float32)


def gentle_weight(W, box, dx, rl):
    """1 on ground the 64 m map holds gentle (under gentle_deg[0]), 0 on hillsides (over gentle_deg[1]), a smoothstep
    between. Real lowlands of this kind (Saanich, the Willamette floor, the Skagit flats, Lynden, the Canterbury plain's
    edge) have 80 to 99 % of their 8 m ground under 5 degrees (studies/region/lowland.py): they are built by deposition, so
    the speed-up that stands for a million years of valley cutting must not act there."""
    lo, hi = rl.get("gentle_deg", (4.0, 9.0))
    s = np.degrees(np.arctan(slope64(W, box, dx)))
    t = np.clip((hi - s) / (hi - lo), 0, 1)
    return (t * t * (3 - 2 * t)).astype(np.float32)


def channel_head_k(q, s64, rl, a_ch, p0=1.5):
    """Channel heads that move with slope (Montgomery and Dietrich 1988: the area a channel needs falls as the slope
    squared, A_c tan^2 = const; on Oregon's steep soil-mantled slopes a few thousand m2, on lowland ground tens to hundreds
    of thousands). The kernel takes one channel-head area (a_ch, set for steep ground); this returns the erodibility
    multiplier that turns its head rule 1 / (1 + (a_ch/A)^2) into 1 / (1 + (A_c/A)^2) with A_c = a_ch (tan ref / tan s)^2,
    capped. A is the runoff-weighted area of the last routing (q / p0, as the kernel counts it)."""
    cfg = rl.get("ach_by_slope") or {}
    ref = np.tan(np.radians(float(cfg.get("ref_deg", 25.0))))
    amax = float(cfg.get("max_m2", 5e5))
    ac = np.minimum(a_ch * (ref / np.maximum(s64, np.tan(np.radians(1.0)))) ** 2, amax)
    ac = np.maximum(ac, a_ch)
    A = np.maximum(q / p0, 1.0)
    return ((1 + (a_ch / A) ** 2) / (1 + (ac / A) ** 2)).astype(np.float32)


def strata_band(w, h, rl):
    """Hard and soft beds in the 8 m failure slope (PROPOSAL, fourth cut): a face does not fail at one angle but in steps,
    hard beds standing as cliff bands over gentler soft beds (the Olympic and Paparoa greywackes, the jointed granite of
    the Gulf Islands' knobs). Beds follow the rock's own structure surface (height plus the design's dip wander), with a
    position-keyed bed thickness. Returns the multiplier of the failure slope (tan): `soft` on soft beds, `hard` on the
    `share_hard` of the thickness that is hard."""
    from studies.relief.common import fbm, seed_of
    st = rl.get("strata") or {}
    if not st:
        return None
    p0, p1 = st.get("period_m", (25.0, 60.0))
    if not hasattr(w, "_bed_p"):
        u = fbm(w.X * 1000.0, w.Y * 1000.0, 2000.0, 250.0, 3.0, seed_of("relief", "bed_period") & 0x7FFFFFFF)
        w._bed_p = (p0 + (p1 - p0) * np.clip(0.5 + 0.35 * u, 0, 1)).astype(np.float32)
        w._bed_off = (float(st.get("wander_m", 30.0)) * w.dip_wander
                      + 6.0 * fbm(w.X * 1000.0, w.Y * 1000.0, 400.0, 50.0, 3.0, seed_of("relief", "bed_wave") & 0x7FFFFFFF)).astype(np.float32)
    s = (h + w._bed_off) / w._bed_p
    share = float(st.get("share_hard", 0.25))
    tw = float(st.get("thickness_wander", 0.0))
    if tw > 0:                                          # each bed its own thickness of hard rock, and hard beds that thin
        k = np.floor(s)                                 # ... out sideways into lenses: no evenly ruled stripes on a face
        r = np.sin(k * 12.9898 + 78.233) * 43758.5453   # a fixed draw per bed (beds are keyed on height, so on world position)
        r = r - np.floor(r)
        if not hasattr(w, "_bed_lens"):
            w._bed_lens = fbm(w.X * 1000.0, w.Y * 1000.0, float(st.get("lens_m", 600.0)), 60.0, 3.0,
                              seed_of("relief", "bed_lens") & 0x7FFFFFFF).astype(np.float32)
        share = share * np.clip(1.0 + tw * (2.0 * r - 1.0) + tw * w._bed_lens, 0.0, 2.0)
    hard = (s - np.floor(s)) < share
    return np.where(hard, float(st.get("hard", 1.6)), float(st.get("soft", 0.8))).astype(np.float32)


def k_fade(W, box, dx, P, rl):
    """Erodibility multiplier at 8 m: k_factor on hillsides and small valleys, fading to 1 between k_fade_km2 of the 64 m
    map's drainage area (natural flow over runoff): the fine valley network needs about a million years to form, the run
    stands for that with a faster rate; trunk rivers were graded at 64 m and keep their rate."""
    lo, hi = rl.get("k_fade_km2", (0.3, 3.0))
    a64 = np.clip(W.fine(W.natural_q(), box, dx, 1), 0, None) / np.maximum(P, 0.05) / 1e6
    fade = np.clip(np.log10(hi / np.maximum(a64, 1e-6)) / np.log10(hi / lo), 0, 1)
    if rl.get("gentle_deg"):                            # fourth cut: no speed-up on ground the 64 m map holds gentle
        fade = fade * (1 - gentle_weight(W, box, dx, rl))
    guard = float(rl.get("lake_guard_m", 0.0))
    if guard > 0:                                       # a lake's floor and outlet keep the plain rate: its sill is rock,
        lk = W.fine(W.l0["riv_lake"].astype(np.float32), box, dx, 1) > 0.5        # not a hillside gully
        fade = np.where(ndi.binary_dilation(lk, iterations=max(1, int(guard / dx))), 0.0, fade)
    return (1 + (float(rl["k_factor"]) - 1) * fade).astype(np.float32)


def strength8(w, h, sed, kfac, sc, rl=None, khead=None):
    """Erodibility (x the fade factor) and the 8 m failure slopes (never gentler than the floor sc[2], if given), for the
    fine-relief stage and the sea-level cycle. Fourth cut: hard and soft beds step both the slope and its floor
    (`rl.strata`), and `khead` (channel heads that move with slope) multiplies the erodibility."""
    units = w.rock(h - sed)
    K, _ = w.erodibility(units)
    Sc = sc[0][units] * sc[1]
    band = strata_band(w, h - sed, rl) if rl else None
    if band is not None:
        Sc = Sc * band
    if len(sc) > 2 and sc[2] is not None:
        np.maximum(Sc, sc[2] if band is None else sc[2] * band, out=Sc)
    K = K * kfac
    if khead is not None:
        K = K * khead
    return K.astype(np.float32), Sc.astype(np.float32)


class Pin:
    """The pin as slow uplift with memory (a proportional-integral nudge). Each chunk the uplift closes the long-wavelength
    gap to the target over the chunk (proportional) plus a running estimate of the erosion it must keep up with
    (integral), so steady erosion leaves no standing gap behind it; a plain relaxation always lags by one chunk's erosion."""

    def __init__(self, dx, sigma_m, beta=0.5):
        self.dx, self.sigma, self.beta, self.ui = dx, sigma_m, beta, None

    def __call__(self, h, target, years, cap=None):
        g = lowpass_long(target - h, self.dx, self.sigma)
        if self.ui is None:
            self.ui = np.zeros(h.shape, np.float32)
        elif self.beta > 0:
            self.ui += (self.beta * g / self._last).astype(np.float32)
        self._last = years
        self.gap = float(np.abs(g).mean())
        U = (g / years).astype(np.float32) + self.ui
        if cap is not None:                                      # no lift above the summit guard (sinking is always allowed)
            np.minimum(U, np.maximum((cap - h) / years, 0.0).astype(np.float32), out=U)
        return U


def summit_cap(targets, dx, share=0.008, sep_m=2000.0, dome_m=60.0):
    """The summit guard: on the dome round each summit of the 64 m ground (cells within dome_m of the highest ground within
    sep_m), the pin may not lift the 8 m ground above (1 + share) x that summit. Under a pin that keeps the mean over about
    a kilometre, valleys cut into a narrow hill make the pin lift the whole patch, and its top rose up to 5 % above the 64 m
    summit (tile B, third cut); real 8 m summits stand 0 to 2 % above the same ground averaged to 64 m (Paparoa, Oregon
    Coast Range, Big Sur). Elsewhere: no cap (inf)."""
    t = np.max(np.stack(targets), axis=0) if len(targets) > 1 else targets[0]
    k = int(sep_m / dx) | 1
    b = 4 if t.shape[0] % 4 == 0 and t.shape[1] % 4 == 0 else 1
    tb = t.reshape(t.shape[0] // b, b, t.shape[1] // b, b).max(axis=(1, 3)) if b > 1 else t
    zmax = up(ndi.maximum_filter(tb, max(3, k // b | 1)), b, 0) if b > 1 else ndi.maximum_filter(t, k)
    dome = (zmax > 0) if dome_m is None else (t > zmax - dome_m) & (zmax > 0)     # dome_m None: everywhere
    return np.where(dome, zmax * (1 + share), np.inf).astype(np.float64)


def squash_to_cap(h, cap, band=10.0):
    """How much to lower each cell so no ground stands above `cap`, keeping a peak a peak: on each patch that rises
    above cap - band and somewhere above cap, heights over cap - band are squashed smoothly into the last `band`
    metres (h' = base + band (1 - exp(-(h - base) / band)), base = cap - band), so the order of heights is kept and no
    flat table is left. Elsewhere nothing moves."""
    base = cap - band
    near = h > base
    if not near.any():
        return np.zeros(h.shape)
    lab, n = ndi.label(near)
    hit = np.zeros(n + 1, bool)
    hit[np.unique(lab[h > cap])] = True
    hit[0] = False
    m = hit[lab]
    e = np.where(m, h - base, 0.0)
    return np.where(m, e - band * (1.0 - np.exp(-e / band)), 0.0)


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

    def runoff(self, sea, final=False):
        """Whole-map runoff (m/yr, before the provinces' runoff share) with the sea at `sea`, from the checkpoint's ground
        (the ground the erosion stages start from), or with final=True from the finished 64 m ground (fourth cut: for the
        last routing of the finished 8 m ground, as the whole-map run routes its own finished ground). The rain model needs
        the whole map: a box alone loses its neighbours' rain shadow."""
        key = (sea, bool(final))
        if key not in self._climate:
            h = self.l0["h"] if final else self.ck["h"]
            # exactly as sim/planet.py calls it on the whole map: the climate block with the proposal laid over it, no pad
            # (the whole map is not a region), the map's own origin (fourth cut: the old call used the climate block alone)
            _, _, r = climate(h - sea, self.dx, self.l0["lat"], regions=self.l0["land_id"], pad_km=0.0, origin=(self.x0, self.z0),
                              **climate_settings(self.cfg))
            self._climate[key] = r
        return self._climate[key]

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
        tgt = rc[into]
        # Iteration 1 (the West water session's find): the 8 m inflow goes on the lowest fine cell of its 64 m cell, and
        # in the first 64 m cell inside the edge that cell may drain to another valley (on the dry side it sent a river
        # 12 km south to another mouth). So each inflow follows the 64 m receivers `inflow_steps` cells into the box,
        # staying a cell clear of the edge and out of the sea, where the river runs in its own valley.
        n_in = int((self.cfg.get("region") or {}).get("inflow_steps", 0))
        if n_in > 0:
            sea_f = sea.ravel()
            for k in range(tgt.size):
                t = tgt[k]
                for _ in range(n_in):
                    j = recv.ravel()[t]
                    if j < 0 or sea_f[j]:
                        break
                    jr, jc = divmod(int(j), nx)
                    if not (r0 + 1 <= jr < r1 - 1 and c0 + 1 <= jc < c1 - 1):
                        break
                    t = j
                tgt[k] = t
        rr, cc = tgt // nx - r0, tgt % nx - c0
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


STAGES = ("refine", "relief", "seg0", "seg1", "seg2", "seg3", "seg4", "seg5", "seg6", "seg7", "sea")


def no_state():
    """--no-state or VANDIR_NO_STATE=1: write no _state_ resume files. The finished tile is the same; a run cut short
    starts again from the beginning. With no states there is no `--resume sea`, so the run also writes its copy for
    the joins (L1_<name>_ice, what `--stop ice` gives) itself on the way through the finish."""
    return os.environ.get("VANDIR_NO_STATE", "") not in ("", "0")


def state_path(out_dir, name, stage):
    return Path(out_dir or OUT) / f"_state_{name}_{stage}.npz"


def latest_state(out_dir, name):
    """The last stage saved for this box, for --resume auto (a run dies with the machine; its states survive). A part
    state (saved every few thousand model years inside the relief stage and the sea-level cycle) counts if it is newer
    than every whole stage."""
    best, t = None, -1.0
    for st in STAGES + ("part",):
        p = state_path(out_dir, name, st)
        if p.exists() and p.stat().st_mtime > t:
            best, t = st, p.stat().st_mtime
    return best


def run(name, box_km, cfg=None, stop=None, log=print, whole=None, out_dir=None, resume=None):
    cfg = cfg or load_config()
    grid = Grid.load()
    rg, rc = cfg["region"], cfg["run"]
    rl = rg.get("relief") or {}
    W = whole or Whole(cfg, grid)
    # >>> m3-east: the whole map's 256 m diagonal ripple notched out of both whole-map surfaces this pass reads (start,
    # pins, slope floors, targets), so it cannot grow back from them (sim/finetools.notch_ripple; PROPOSAL, off by default;
    # a local filter, so overlapping boxes agree). Notching the start alone failed: the relief stage regrew the ripple
    if rg.get("notch_ripple", False):
        from sim.finetools import notch_ripple
        W.ck, W.l0 = dict(W.ck), dict(W.l0)
        W.ck["h"] = notch_ripple(W.ck["h"]).astype(W.ck["h"].dtype)
        W.l0["h"] = notch_ripple(W.l0["h"]).astype(W.l0["h"].dtype)
    # <<< m3-east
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
    uplift_pin = bool(rg.get("pin_as_uplift", False))
    sig = float(rg.get("nudge_sigma_m", 250.0))
    use_rim = bool(rg.get("open_rim", False))
    fine_on = bool(rl.get("enabled", False))

    if resume == "auto":
        resume = latest_state(out_dir, name)
        log(f"resuming after: {resume}")
    if resume == "sea":                                          # the box after the sea-level cycle, to try later stages
        st = np.load(state_path(out_dir, name, "sea"))
        w = World(int(st["dx"]), grid, cfg, work_km)
        box, kept, origin, salt = (w.x0, w.x1, w.z0, w.z1), kept_share(w), tuple(st["origin"]), int(st["salt"])
        h, sed, q, surf, ocean, recv = (st[k] for k in ("h", "sed", "q", "surf", "ocean", "recv"))
        h = h.astype(np.float64)
        stats["resumed_from"] = str(state_path(out_dir, name, "sea"))
        if "stats" in st.files:
            stats["stages"].update(json.loads(str(st["stats"]))["stages"])
        return finish(name, w, W, h, sed, q, surf, ocean, recv, kept, box, stats, out_dir, cfg, rg, stop, mark, t_all, log)

    def save_state(stage, **kw):
        if no_state():                                           # --no-state: no resume files (a crash restarts the tile)
            return
        p = state_path(out_dir, name, stage)
        p.parent.mkdir(parents=True, exist_ok=True)
        np.savez(p, dx=dx, origin=np.array(origin), salt=salt, stats=json.dumps(stats), **kw)

    def load_state(stage):
        st = np.load(state_path(out_dir, name, stage))
        stats["resumed_from"] = stage
        stats["stages"].update(json.loads(str(st["stats"]))["stages"])
        return st

    # --------------------------------------------------------------- refine 64 -> 32 -> 16 -> 8 at the long-term sea level
    qin64 = pin_ui0 = None
    part_of, part_step, part_P, part_fetch = None, 0, None, None
    if resume in (None, ""):
        t0 = time.time()
        w = World(W.dx, grid, cfg, work_km)
        box = (w.x0, w.x1, w.z0, w.z1)                           # metres, snapped to the 1024 m lines of the grid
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
            wave = np.zeros(h.shape, np.float32)                 # the waves' undercutting is per cell; it restarts
            w = World(dx, grid, cfg, work_km)
            assert h.shape == w.X.shape, (h.shape, w.X.shape)
            w.U = w.U * float(rg.get("uplift_share", 1.0))
            rough = 1.5 * w.noise("refine", 4 * dx / 1000.0, 2) * (h > base)   # as sim/planet.py does at every refinement
            if rl.get("gentle_deg"):                             # fourth cut: gentle 64 m ground keeps only a little of it
                rough = rough * (1 - (1 - float(rl.get("gentle_rough_share", 0.15))) * gentle_weight(W, box, dx, rl))
            h += rough
            del rough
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
                U = w.U
                if uplift_pin:                                   # the pin as uplift over this chunk, not at once after it
                    U = w.U + pin_uplift(h, target, dx, float(rg["steer_km"]) * 1000.0 / 5.3, n * dt)
                q, surf, ocean, recv = erode(h, sed, wave, U, K, P, Sc, expo, dx, n, dt, base, par, kept, origin, salt)
                salt += n
                if not uplift_pin:
                    steer(h, sed, target, dx, float(rg["steer_km"]))
                h[:] = h * (1 - edge) + target * edge
            mark(f"refine_{dx}m", t1, steps=nsteps, dt=dt, cells=int(h.size), highest=round(float(h.max() - base)))
            del K, Sc, P, target
        save_state("refine", h=h, sed=sed, wave=wave)
        if stop == "refine":
            return save(name, w, W, h, sed, q, surf, ocean, recv, kept, {}, None, stats, out_dir, cfg)
        resume = "refine"
    else:
        dx = int(rg["levels"][-1][0])
        w = World(dx, grid, cfg, work_km)
        w.U = w.U * float(rg.get("uplift_share", 1.0))
        kept = kept_share(w)
        st = load_state(resume)
        origin, salt = tuple(int(v) for v in st["origin"]), int(st["salt"])
        h, sed, wave = st["h"].astype(np.float64), st["sed"].astype(np.float32), st["wave"].astype(np.float32)
        rim_ref = st["rim_ref"].astype(np.float64) if "rim_ref" in st.files else None
        pin_ui0 = (st["pin_ui"], float(st["pin_last"])) if "pin_ui" in st.files else None
        if resume == "part":                                     # inside the relief stage or a part of the sea-level cycle
            part_of, part_step = str(st["part_of"]), int(st["step"])
            part_P = st["P"] if "P" in st.files else None        # inflow placed and fetch walked at the stage's start, as
            part_fetch = st["fetch"] if "fetch" in st.files else None   # the run straight through had them
            log(f"  part state: {part_of}, step {part_step}")
        del st
    box = (w.x0, w.x1, w.z0, w.z1)
    dx = w.dx
    if qin64 is None:
        qin64 = W.inflow(box)
    f8 = W.dx // dx

    # --------------------------------------------------------------- fine relief from process (third cut, PROPOSAL)
    kfac = sc = None
    q_last = None                                                # the last routing's flow, for channel heads by slope
    khead = lambda q: None
    if fine_on:
        P0 = W.fine(W.runoff(base), box, dx, 1).astype(np.float32) * w.runoff_share
        kfac = k_fade(W, box, dx, P0, rl)
        sc = sc8_field(w, rl.get("sc_noise")) + (sc_floor(W, box, dx, float(rl.get("sc_floor_factor", 1.1))) if rl.get("sc_floor_factor") else None,)
        s64 = slope64(W, box, dx) if rl.get("ach_by_slope") else None
        a_ch0 = float(rl.get("a_ch_m2", 2000.0))
        khead = lambda q: channel_head_k(q, s64, rl, a_ch0) if (s64 is not None and q is not None) else None
        fpar = dict(kd=float(rl.get("kd", 0.01)), a_ch=float(rl.get("a_ch_m2", 2000.0)), nl_creep=float(rl.get("nl_creep", 1.0)),
                    a_lat=float(rl.get("a_lat_km2", Params().a_lat)))
    if resume == "refine" or part_of == "relief":
        if resume == "refine":
            rim_ref = h.copy()
        if fine_on:
            t1 = time.time()
            target = W.fine(W.ck["h"], box, dx).astype(np.float64)
            par = Params(kw=0.0, keep=float(rc.get("kept_long", 0.06)), seed=seed, **{**boost, "boost_load": 0.0}, **fpar)
            P = P0.copy()
            place_inflow(P, qin64, h, dx, f8)
            if part_of == "relief" and part_P is not None:
                P = part_P
            expo = np.zeros(h.shape, np.float32)
            if float(rl.get("roughness_m", 0.0)) > 0 and part_of != "relief":            # starting roughness of 8 to 64 m, so drainage can organise
                from studies.relief.common import fbm, seed_of
                rr = float(rl["roughness_m"]) * fbm(w.X * 1000.0, w.Y * 1000.0, 64.0, 8.0, 2.5, seed_of("relief", "rough") & 0x7FFFFFFF) * (h > base)
                if rl.get("gentle_deg"):
                    rr = rr * (1 - (1 - float(rl.get("gentle_rough_share", 0.15))) * gentle_weight(W, box, dx, rl))
                h += rr
                del rr
            rdt = float(rl.get("dt", 500.0))
            nsteps = int(round(float(rl["years"]) / rdt))
            every = int(rl.get("nudge_every", 10))
            pin = Pin(dx, sig, float(rg.get("pin_memory", 0.0)))
            if part_of == "relief" and pin_ui0 is not None:
                pin.ui, pin._last = pin_ui0[0].astype(np.float32), pin_ui0[1]
            cap = summit_cap([target], dx, float(rg["summit_guard"])) if rg.get("summit_guard") else None
            save_every = int(rg.get("part_every_steps", 60))
            for s in range(part_step if part_of == "relief" else 0, nsteps, every):
                if s > 0 and s % save_every == 0 and s != (part_step if part_of == "relief" else 0):
                    save_state("part", h=h, sed=sed, wave=wave, rim_ref=rim_ref, part_of="relief", step=s, pin_ui=pin.ui, pin_last=pin._last, P=P)
                n = min(every, nsteps - s)
                K, Sc = strength8(w, h, sed, kfac, sc, rl, khead(q_last))
                U = w.U + pin(h, target, n * rdt, cap)
                q, surf, ocean, recv = erode(h, sed, wave, U, K, P, Sc, expo, dx, n, rdt, base, par, kept, origin, salt)
                q_last = q
                salt += n
                if use_rim:
                    open_rim(h, rim_ref)
                if (s // every) % 6 == 0:
                    log(f"  relief step {s + n}/{nsteps} ({time.time() - t1:.0f} s), long-wave gap before this chunk {pin.gap:.2f} m")
            gap = lowpass_long(target - h, dx, sig)
            mark("relief", t1, steps=nsteps, dt=rdt, years=int(nsteps * rdt), long_gap_mean_abs_m=round(float(np.abs(gap).mean()), 2))
            del K, Sc, P, target, U, gap
        save_state("relief", h=h, sed=sed, wave=wave, rim_ref=rim_ref)
        if stop == "relief":
            return save(name, w, W, h, sed, q, surf, ocean, recv, kept, {}, None, stats, out_dir, cfg)
        resume = "relief"

    # --------------------------------------------------------------- the sea-level cycle at 8 m
    t1 = time.time()
    cb = cfg["carbonate"]
    dt_max = float(rg["sea_dt_max"])
    sea_total = 0
    if part_of and part_of.startswith("seg"):
        first = int(part_of[3:])
    else:
        first = 0 if resume in ("relief", "refine", "part") else int(resume[3:]) + 1
    years_all = sum(float(dt) * int(n) for _, dt, n, _, _ in rc["sea_cycle"])
    years_done = sum(float(dt) * int(n) for _, dt, n, _, _ in rc["sea_cycle"][:first])
    s_start = 0
    if part_of and part_of.startswith("seg"):
        sea_, dt_, _, _, _ = rc["sea_cycle"][first]
        s_start = part_step
        years_done += part_step * dt_ / int(np.ceil(dt_ / dt_max))
    ck8 = l08 = None
    if uplift_pin:                                              # the pin's target moves from the checkpoint to the finished
        ck8 = W.fine(W.ck["h"], box, dx).astype(np.float64)       # 64 m ground in step with the cycle's years
        l08 = W.fine(W.l0["h"], box, dx).astype(np.float64)
    q = None
    pin = Pin(dx, sig, float(rg.get("pin_memory", 0.0)))
    cap = summit_cap([ck8, l08], dx, float(rg["summit_guard"])) if (uplift_pin and rg.get("summit_guard")) else None
    if pin_ui0 is not None and (resume.startswith("seg") or (part_of or "").startswith("seg")):   # the pin's memory, as the run left it
        pin.ui, pin._last = pin_ui0[0].astype(np.float32), pin_ui0[1]
    for k, (sea, dt, nsteps, waves, keep) in enumerate(rc["sea_cycle"]):
        if k < first:
            continue
        t2 = time.time()
        split = int(np.ceil(dt / dt_max))
        dt8, n8 = dt / split, nsteps * split
        extra = fpar if (fine_on and rl.get("in_sea_cycle", True)) else dict(kd=kd)
        par = Params(kw=Params().kw if waves else 0.0, keep=keep, seed=seed, wave_sub=int(rg.get("wave_sub", 1)), **boost, **extra)
        sink = float(rc.get("sink_keep", 0.0))
        kept_s = kept * (1 + (sink / keep - 1) * np.clip(kept - 1, 0, 1)) if waves and 0 < keep < sink else kept
        P = W.fine(W.runoff(float(sea)), box, dx, 1).astype(np.float32) * w.runoff_share
        place_inflow(P, qin64, h, dx, f8)
        resumed_here = k == first and s_start > 0
        if resumed_here and part_P is not None:
            P = part_P
        chunk = int(rg.get("chunk", 4)) * split
        if uplift_pin:                                           # the pin's uplift is recomputed every pin_years
            chunk = max(1, int(round(float(rg.get("pin_years", 5000)) / dt8)))
        fetch = None
        if waves and rg.get("fetch_waves", False):               # wave power from fetch: a sheltered harbour is not an open coast
            t3 = time.time()
            fetch = part_fetch if (resumed_here and part_fetch is not None) else fetch_power(W, h, box, dx, float(sea), rg)
            stats.setdefault("fetch", []).append(dict(sea=float(sea), seconds=round(time.time() - t3, 1),
                                                      share_below_10pct=round(float((fetch < 0.1).mean()), 3)))
        s0 = s_start if k == first else 0
        save_every = chunk * int(rg.get("part_every_chunks", 10))      # a part state about every 50,000 model years
        for s in range(s0, n8, chunk):
            if s > s0 and s % save_every == 0:
                save_state("part", h=h, sed=sed, wave=wave, rim_ref=rim_ref, part_of=f"seg{k}", step=s, P=P,
                           **(dict(pin_ui=pin.ui, pin_last=pin._last) if (uplift_pin and pin.ui is not None) else {}),
                           **(dict(fetch=fetch) if fetch is not None else {}))
            if fine_on and rl.get("in_sea_cycle", True):
                K, Sc = strength8(w, h, sed, kfac, sc, rl, khead(q_last))
                if waves:                                        # the speed-up stands for valley-forming time, not for wave
                    near = ndi.binary_dilation(h < float(sea), iterations=int(round(64.0 / dx)))   # time: the kernel's waves
                    K = np.where(near, K / kfac, K).astype(np.float32)   # read K, so cliffs keep the 64 m rate
                    del near
            else:
                K, Sc = strength(w, h, sed, rg)
            expo = np.zeros(h.shape, np.float32)
            if waves:
                expo = sea_exposure(W, h, box, dx, float(sea), rc)
                expo *= np.where(w.lat < cb["warm_south_of_deg"], cb.get("reef_shelter", 1.0), 1.0).astype(np.float32)
                if fetch is not None:
                    expo *= fetch
            n = min(chunk, n8 - s)
            U = w.U
            if uplift_pin:
                years_done += n * dt8
                fr = years_done / years_all
                U = w.U + pin(h, ck8 + fr * (l08 - ck8), n * dt8, cap)
            q, surf, ocean, recv = erode(h, sed, wave, U, K, P, Sc, expo, dx, n, dt8, float(sea), par, kept_s, origin, salt)
            q_last = q
            salt += n
            if use_rim:
                open_rim(h, rim_ref)
        sea_total += n8
        log(f"sea at {sea} m: {n8} steps of {dt8:.0f} yr, land {(~ocean).sum() * dx * dx / 1e6:.1f} km2, {time.time() - t2:.0f} s")
        stats["stages"][f"sea_seg{k}"] = dict(seconds=round(time.time() - t2, 1), peak_mb=round(peak_mb()), steps=n8)
        if k < len(rc["sea_cycle"]) - 1:
            extra_state = dict(pin_ui=pin.ui, pin_last=pin._last) if (uplift_pin and pin.ui is not None) else {}
            save_state(f"seg{k}", h=h, sed=sed, wave=wave, rim_ref=rim_ref, **extra_state)
    mark("sea_cycle", t1, steps=sea_total, land_km2=round(float((~ocean).sum() * dx * dx / 1e6), 2))
    if uplift_pin:
        gap = lowpass_long(l08 - h, dx, sig)
        stats["stages"]["sea_cycle"]["long_gap_mean_abs_m"] = round(float(np.abs(gap).mean()), 2)
        del gap, ck8, l08, cap
    del K, Sc, P, expo
    save_state("sea", h=h, sed=sed, q=q, surf=surf, ocean=ocean, recv=recv)
    if stop == "sea":
        return save(name, w, W, h, sed, q, surf, ocean, recv, kept, {}, None, stats, out_dir, cfg)
    return finish(name, w, W, h, sed, q, surf, ocean, recv, kept, box, stats, out_dir, cfg, rg, stop, mark, t_all, log)


def finish(name, w, W, h, sed, q, surf, ocean, recv, kept, box, stats, out_dir, cfg, rg, stop, mark, t_all, log):
    """Everything after the sea-level cycle: ice, the final pin, the shore, the rivers' beds, then reefs and climate."""
    dx = w.dx

    # --------------------------------------------------------------- the ice ages, the shore, the rivers' beds, the reefs
    t1 = time.time()
    if rg.get("drape_m", 0) > 0:                                   # mud settles in drowned basins over the low stands' channels
        n = drape(h, sed, ocean, dx, float(rg["drape_m"]), float(rg.get("drape_width_m", 64.0)), float(rg.get("drape_below_m", 2.0)))
        mark("drape", t1, draped_km2=round(n * dx * dx / 1e6, 2))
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
        tgt = W.fine(W.l0["h"], box, dx).astype(np.float64)
        if rg.get("summit_guard"):                               # the guard holds here too: no lift above it on summit domes
            hs, ss = h.copy(), sed.copy()
            dh = steer(hs, ss, tgt, dx, float(rg["steer_km"]))
            cap = summit_cap([tgt], dx, float(rg["summit_guard"]))
            dh = np.where(dh > 0, np.minimum(dh, np.maximum(cap - h, 0.0)), dh)
            h += dh
            np.maximum(sed + np.minimum(dh, 0.0), 0.0, out=sed)
            del hs, ss, cap
        else:
            dh = steer(h, sed, tgt, dx, float(rg["steer_km"]))
        del tgt
        # lakes on land move with their ground; the sea's surface does not (a drowned cell the pin lifts out of the sea is
        # land, not a lake standing at its old sea level plus the lift)
        surf = np.where((surf > h0 + 1e-3) & ~ocean, surf + dh, h)
        if lake_level is not None:
            lake_level = lake_level + dh
        del h0
        ocean = sea_mask(h, ocean | (h < 0) & (W.fine(W.l0["ocean"].astype(np.float32), box, dx, 1) > 0.5))
        mark("final_steer", t2, mean_abs_m=round(float(np.abs(dh).mean()), 2), max_abs_m=round(float(np.abs(dh).max()), 1))
        del dh
    if rg.get("summit_clip") and rg.get("summit_guard"):         # iteration 1 (PROPOSAL): no 8 m ground above (1 + guard) x the
        t2 = time.time()                                         # ... highest 64 m ground within a kilometre, dome or not: on
        tgt = W.fine(W.l0["h"], box, dx).astype(np.float64)      # ... west_1 a hard-bed spire 140 m off a summit, beside its
        cap = summit_cap([tgt], dx, float(rg["summit_guard"]), dome_m=None)   # ... dome, was lifted 2.2 % above it
        over = squash_to_cap(h, cap, float(rg.get("summit_clip_band_m", 10.0)))
        h -= over
        np.maximum(sed - over.astype(np.float32), 0.0, out=sed)
        surf = np.where((over > 0) & ~ocean, h, surf)           # a spire's top holds no water
        mark("summit_clip", t2, cells=int((over > 0).sum()), max_m=round(float(over.max()), 1))
        del tgt, cap, over
    if rg.get("hold_flats_m"):                                   # PROPOSAL: low coastal flats keep their 64 m height
        t2 = time.time()
        tgt = W.fine(W.l0["h"], box, dx).astype(np.float64)
        sea0 = W.fine(W.l0["ocean"].astype(np.float32), box, dx, 1) > 0.5
        lift = hold_flats(h, tgt, sea0, dx, float(rg["hold_flats_m"]), float(rg.get("hold_flats_slope", 0.01)))
        h += lift
        sed += lift.astype(np.float32)
        surf = np.where(lift > 0, np.maximum(surf, h), surf)
        ocean = sea_mask(h, ocean)
        mark("hold_flats", t2, km2=round(float((lift > 0).sum()) * dx * dx / 1e6, 2),
             mean_m=round(float(lift[lift > 0].mean()) if (lift > 0).any() else 0.0, 2), max_m=round(float(lift.max()), 1))
        del tgt, sea0, lift
    if rg.get("fill_hollows", False) and not rg.get("clean_up", False):                            # closed hollows with no cause to hold a lake are graded to their outlets
        t2 = time.time()
        origin = (int((w.z0 - W.grid.z0) // dx), int((w.x0 - W.grid.x0) // dx))
        keep = np.isfinite(lake_level) if lake_level is not None else np.zeros(h.shape, bool)
        l0lake = ndi.gaussian_filter(W.fine(W.l0["riv_lake"].astype(np.float32), box, dx, 3), 32.0 / dx)   # lakes the 64 m map
        keep |= ndi.binary_dilation(l0lake > 0.5, iterations=max(1, int(64 / dx)))    # holds keep their water (rounded outline)
        filled, on_sed = graded_fill(h, sed, keep, dx, origin, float(rg.get("fill_grade", 5e-4)))
        amp = float(rg.get("fill_relief_m", 0.0))
        if amp > 0:                                              # a flood plain is not a table: bars and swales of a few
            dz = amp * np.clip(w.noise("swale", float(rg.get("fill_relief_km", 0.15)), 2) / 3.0, -1, 1) * filled   # decimetres, so water wanders
            h += dz                                              # across it instead of running straight to the outlet
            np.maximum(sed + dz.astype(np.float32), 0.0, out=sed)
            del dz
        surf = np.where(filled, h, surf)
        mark("fill_hollows", t2, filled_km2=round(float(filled.sum()) * dx * dx / 1e6, 2), on_loose_km2=round(float(on_sed) * dx * dx / 1e6, 2))
        del keep, l0lake, filled
    if (rg.get("iceforms") or {}).get("enabled", False):        # ICE FORMS HOOK (PROPOSAL, North, iteration 6): sim/iceforms.py
        from sim import iceforms; t2 = time.time(); h, sed, surf_i, lake_i = iceforms.on_region(h, sed, ocean, w.x0, w.z0, dx, rg["iceforms"], log); surf = np.where(lake_i, surf_i, surf); lake_level = np.where(lake_i, surf_i, lake_level if lake_level is not None else np.nan); mark("iceforms", t2)  # noqa: E702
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
    # >>> m3-east (PROPOSAL, iteration 7): East's dry-country detail, the crater, karst; sim/east8.py, config/east.yaml
    if rg.get("east_transfer", False):                           # fine relief from real ground where East is dry
        from sim import east8
        h, sed, icerec = east8.transfer(h, sed, ocean, w, W, box, dx, icerec, stats, log)
    if rg.get("east_crater", False):                             # the crater at spot B (Nick, 19 December)
        from sim import east8
        h, sed, icerec = east8.crater(h, sed, ocean, w, W, box, dx, icerec, stats, log)
    if rg.get("east_karst", False):                              # dolines, sinking streams and dry valleys on limestone
        from sim import east8
        h, sed, icerec = east8.karst(h, sed, ocean, w, W, box, dx, icerec, stats, log)
    if rg.get("east_karst", False) or rg.get("east_crater", False):   # dolines and the crater are hollows with a cause
        from sim import east8
        lake_level = east8.causes(h, icerec, lake_level)
    # <<< m3-east
    if rg.get("guide_rivers", False):                            # keep the 64 m rivers' courses across flats, then route again
        t1 = time.time()
        h, guided = guide_rivers(h, W.l0, box, dx, float(rg.get("guide_max_m", 3.0)))
        if rg.get("clean_up", False):
            h = clean_stage(h, sed, ocean, lake_level, W, box, dx, rg, stats, mark)
        P = W.fine(W.runoff(0.0, final=True), box, dx, 1).astype(np.float32) * w.runoff_share
        place_inflow(P, W.inflow(box), h, dx, W.dx // dx)
        q, surf_k, ocean_k, recv = route_only(h, P, dx, kept, (int((w.z0 - W.grid.z0) // dx), int((w.x0 - W.grid.x0) // dx)), cfg)
        ocean = sea_mask(h, ocean | ocean_k)
        surf = np.where(ocean, 0.0, np.maximum(surf_k, h))
        if lake_level is not None:
            surf = np.where(np.isfinite(lake_level), np.maximum(lake_level, h), surf)
        mark("guide_and_route", t1, guided_cells=int(guided))
        del P, surf_k, ocean_k
    # >>> m3-east: closed hollows in East's dry country hold only the water their catchment supplies (sim/east8.py)
    if rg.get("east_dry_lakes", False):
        from sim import east8
        h, sed, surf, icerec = east8.dry_lakes(h, sed, surf, q, ocean, w, W, box, dx, icerec, stats, log)
    # <<< m3-east
    riv = {}
    if stop == "ice":
        return save(name, w, W, h, sed, q, surf, ocean, recv, kept, icerec, lake_level, stats, out_dir, cfg)
    if stop is None and no_state():                              # the join copy, as `--resume sea --stop ice` would give it
        save(name, w, W, h, sed, q, surf, ocean, recv, kept, icerec, lake_level, copy.deepcopy(stats), out_dir, cfg, tag="_ice")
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


def hold_flats(h, target, sea0, dx, max_m=10.0, slope=0.01):
    """PROPOSAL. Low coastal flats keep their 64 m height: where the 64 m ground is land, under max_m above the sea and
    gentler than `slope` (a delta top, a tidal flat, a bay-head floodplain) or sunk just under the sea at 8 m (less than half max_m deep; a cliff
    the waves cut back is left), ground the 8 m run left lower is raised to
    the 64 m height by sediment. Valleys cut into hills are not touched. Real bay-head flats build up to about high
    tide within a few thousand years of the sea's rise (the Waimea flats at Nelson, the Firth of Thames). Returns the
    lift (m, 0 off the flats): the flat's shortfall averaged over about 100 m, so the creeks cut into it keep their
    depth."""
    gy, gx = np.gradient(ndi.gaussian_filter(target, 64.0 / dx), dx)
    flat = ~sea0 & (target > 0.0) & (target < max_m) & ((np.hypot(gx, gy) < slope) | ((h < 0.0) & (h > -max_m / 2)))   # or sunk
    lack = ndi.gaussian_filter(np.where(flat, target - h, 0.0), 100.0 / dx)     # the flat's mean shortfall, so creeks
    share = ndi.gaussian_filter(flat.astype(np.float64), 100.0 / dx)             # cut into it keep their depth
    return np.where(flat, np.clip(lack / np.maximum(share, 1e-3), 0.0, max_m), 0.0)


def keep_mask(W, box, dx, lake_level, shape):
    """Water with a cause: lakes the ice dug, and lakes the 64 m map holds (rounded outline)."""
    keep = np.isfinite(lake_level) if lake_level is not None else np.zeros(shape, bool)
    l0lake = ndi.gaussian_filter(W.fine(W.l0["riv_lake"].astype(np.float32), box, dx, 3), 32.0 / dx)
    return keep | ndi.binary_dilation(l0lake > 0.5, iterations=max(1, int(64 / dx)))


def clean_up(h, sed, ocean, keep, dx, depth_m=3.0, area_m2=5000.0, eps=1e-4, gentle=None, gentle_depth_m=0.0, nocause_depth_m=0.0):
    """The last drainage clean-up (the fine-relief study's common.clean_drainage, with causes): closed hollows shallower
    than depth_m or smaller than area_m2 are filled by priority-flood with a rise of eps per metre, so every stream runs
    downhill to the sea, a lake or the box edge (Barnes and others 2014). Deeper, larger hollows and any hollow touching
    `keep` stay as lakes. Changes h and sed in place. Returns (filled mask, lake mask, numbers)."""
    from studies.relief.common import fill, pflood
    out = ocean.copy()
    out[0], out[-1], out[:, 0], out[:, -1] = True, True, True, True
    z = np.where(ocean, np.minimum(h, 0.0), h)
    zf = fill(z, out)
    dep = zf - z
    wet = (dep > 1e-6) & ~ocean
    lab, n = ndi.label(wet, np.ones((3, 3)))
    lake = np.zeros(h.shape, bool)
    if n:
        idx = np.arange(1, n + 1)
        dmax = ndi.maximum(dep, lab, idx)
        area = ndi.sum(np.ones(h.shape), lab, idx) * dx * dx
        kept = ndi.maximum(keep.astype(np.uint8), lab, idx) > 0
        deep = dmax >= max(depth_m, nocause_depth_m)      # iteration 1: on any ground a hollow with no cause holds water
        if gentle is not None and gentle_depth_m > depth_m:   # fourth cut: a hollow on ground the 64 m map holds gentle is a
            on_flat = ndi.mean(gentle.astype(np.float64), lab, idx) > 0.5     # fill or a floodplain, not a lake, unless deeper
            deep = np.where(on_flat, dmax >= gentle_depth_m, deep)          # than gentle_depth_m or it has a cause
        lake = np.isin(lab, idx[(deep & (area >= area_m2)) & ~kept])
        lake |= np.isin(lab, idx[kept]) & keep             # a hollow with a cause holds water on the cause's own cells only;
                                                           # the rest of the hollow is filled to drain into it
    nums = dict(hollow_km2=round(float((wet & ~keep).sum()) * dx * dx / 1e6, 3),
                hollow_over_1m_km2=round(float((wet & ~keep & (dep > 1.0)).sum()) * dx * dx / 1e6, 3),
                hollow_volume_m3=round(float(dep[wet & ~keep].sum()) * dx * dx),
                lakes_without_cause_km2=round(float((lake & ~ndi.binary_dilation(keep, iterations=2)).sum()) * dx * dx / 1e6, 3))
    g = pflood(np.where(lake, zf, z), out | lake, dx, eps)
    dz = np.where(~ocean & ~lake, np.maximum(g - h, 0.0), 0.0)
    h += dz
    sed += dz.astype(np.float32)
    filled = dz > 1e-3
    nums.update(filled_km2=round(float(filled.sum()) * dx * dx / 1e6, 3), filled_mean_m=round(float(dz[filled].mean()) if filled.any() else 0.0, 2))
    return filled, lake, nums


def hold_lakes(h, sed, ocean, lake0, level0, floor0, dx, rise_m=0.3, max_m=3.0, min_km2=0.01):
    """PROPOSAL. Hold the 64 m map's lakes at 8 m: each lake (pieces of one lake joined, at least min_km2) keeps its
    64 m outline and level. Inside the outline the ground is lowered to the 64 m floor (a lake floor is flat sediment;
    8 m gullies cut into it are filled down), never above the level less 0.5 m. Where the 8 m ground lets the lake out
    (a rim cell under the level beside lower ground that leads away), the lowest such cell is raised to the level and
    every other such breach `rise_m` above it, so the lake drains at one outlet (a bedrock sill or a moraine: Wanaka,
    Windermere). The raise is at most max_m: where the 8 m outlet is cut deeper, the lake stands lower and is
    reported. Changes h and sed in place. Returns (lake cells, the most any sill was raised, km2 of lakes held lower)."""
    joined = ndi.binary_dilation(lake0, np.ones((3, 3)), iterations=max(1, int(64 / dx)))
    lab, n = ndi.label(joined & ~ocean, np.ones((3, 3)))
    held = np.zeros(h.shape, bool)
    most, lower = 0.0, 0.0
    for i, sl in enumerate(ndi.find_objects(lab), start=1):
        if sl is None:
            continue
        sl = tuple(slice(max(s.start - 60, 0), s.stop + 60) for s in sl)   # 480 m round the lake
        m = (lab[sl] == i) & lake0[sl]
        if m.sum() * dx * dx / 1e6 < min_km2:
            continue
        hh = h[sl]
        L = float(np.median(level0[sl][m]))
        rim = ndi.binary_dilation(m, np.ones((3, 3))) & ~m & ~ocean[sl]
        def breaches(L):                    # rim cells under the level beside ground under it that leads away (reaches
            o = ~m & ~rim & (hh < L)        # the sea or 480 m out); ground under it that is closed in is lake too
            ol, k = ndi.label(o, np.ones((3, 3)))
            if not k:
                return np.zeros(m.shape, bool)
            edge = np.zeros(m.shape, bool)
            edge[0], edge[-1], edge[:, 0], edge[:, -1] = True, True, True, True
            away = np.zeros(k + 1, bool)
            away[np.unique(ol[(edge | ocean[sl]) & o])] = True
            away[0] = False
            return rim & (hh < L) & ndi.binary_dilation(away[ol], np.ones((3, 3)))

        breach = breaches(L)
        if breach.any():
            L = min(L, float(hh[breach].min()) + max_m)
            if L < float(np.median(level0[sl][m])) - 1e-6:
                lower += float(m.sum()) * dx * dx / 1e6
        new = np.where(m, np.minimum(hh, np.minimum(floor0[sl], L - 0.5)), hh)
        breach = breaches(L)
        if breach.any():
            low = np.where(breach, hh, np.inf)
            k = np.unravel_index(np.argmin(low), low.shape)
            new = np.where(breach, np.maximum(hh, L + rise_m), new)
            new[k] = max(hh[k], L)
            most = max(most, float((new - hh)[breach].max()))
        sed[sl] += (new - hh).astype(np.float32)
        np.maximum(sed[sl], 0, out=sed[sl])
        h[sl] = new
        held[sl] |= m
    return held, most, lower


def clean_stage(h, sed, ocean, lake_level, W, box, dx, rg, stats, mark):
    t2 = time.time()
    keep = keep_mask(W, box, dx, lake_level, h.shape)
    h = np.array(h, np.float64)
    if rg.get("hold_lakes", False):
        lake0 = ndi.gaussian_filter(W.fine(W.l0["riv_lake"].astype(np.float32), box, dx, 3), 32.0 / dx) > 0.5
        level0 = W.fine(W.l0["surf"], box, dx, 1)
        floor0 = W.fine(W.l0["h"], box, dx, 1)
        held, most, lower = hold_lakes(h, sed, ocean, lake0, level0, floor0, dx, max_m=float(rg.get("hold_lakes_max_m", 3.0)))
        mark("hold_lakes", t2, lake_km2=round(float(held.sum()) * dx * dx / 1e6, 3), sill_raised_max_m=round(most, 2),
             held_lower_km2=round(lower, 3))
        del lake0, level0, floor0
    gentle = None
    rl = rg.get("relief") or {}
    if rg.get("clean_gentle_depth_m") and rl.get("gentle_deg"):
        gentle = gentle_weight(W, box, dx, rl) > 0.5
    _, _, nums = clean_up(h, sed, ocean, keep, dx, float(rg.get("clean_depth_m", 3.0)), float(rg.get("clean_area_m2", 5000.0)),
                          gentle=gentle, gentle_depth_m=float(rg.get("clean_gentle_depth_m", 0.0)),
                          nocause_depth_m=float(rg.get("clean_nocause_depth_m", 0.0)))
    mark("clean_up", t2, **nums)
    return h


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
    g0 = W.grid                                                   # the context stops at the map's edge on every side (the
    pw = int(max(0, min(ctx, (box[0] - max(g0.x0, W.x0)) // W.dx)))   # ... box itself lies on the map's 1024 m lines, so
    pe = int(max(0, min(ctx, (min(g0.x1, W.x0 + W.l0["h"].shape[1] * W.dx) - box[1]) // W.dx)))   # ... a clipped side is
    pn = int(max(0, min(ctx, (box[2] - max(g0.z0, W.z0)) // W.dx)))   # ... still whole 1024 m steps)
    ps = int(max(0, min(ctx, (min(g0.z1, W.z0 + W.l0["h"].shape[0] * W.dx) - box[3]) // W.dx)))
    big = (box[0] - pw * W.dx, box[1] + pe * W.dx, box[2] - pn * W.dx, box[3] + ps * W.dx)
    cut = lambda a: W.cut(a, big, 0)
    H = up(cut(W.l0["h"]), fi, 3).astype(np.float64)
    S = np.clip(up(cut(W.l0["sed"]), fi, 1), 0, None).astype(np.float32)
    ny, nx = h.shape[0] // f, h.shape[1] // f
    blk = lambda a: a.reshape(ny, f, nx, f).mean(axis=(1, 3))
    o, oc = pn * fi, pw * fi                                      # the box's first row and column on the ice grid
    hb = blk(h)
    H[o: o + ny, oc: oc + nx] = hb
    S[o: o + ny, oc: oc + nx] = blk(sed)
    wb = World(di, W.grid, cfg, tuple(v / 1000.0 for v in big))
    assert wb.X.shape == H.shape, (wb.X.shape, H.shape)
    rain = up(cut(W.l0["rain"]), fi, 1).astype(np.float32)
    temp = (sea_level_temperature(wb.lat) - 6.0 * np.maximum(H, 0.0) / 1000.0).astype(np.float32)
    ci = {**cfg["ice"], **(rg.get("ice_overrides") or {})}       # sizes the ice step sets for 64 m cells, re-set for the ice grid
    g = ice.carve_planet(dict(h=H, sed=S, rain=rain, temp=temp, lat=wb.lat, units=wb.rock(H - S), dx=di, x0=wb.x0, z0=wb.z0), {**cfg, "ice": ci})
    del wb, rain, temp
    dH = g["h"][o: o + ny, oc: oc + nx] - hb
    dS = g["sed"][o: o + ny, oc: oc + nx] - blk(sed)
    ice_max = up(g["ice_max"][o: o + ny, oc: oc + nx], f, 1)
    ll = g["lake_level"][o: o + ny, oc: oc + nx]
    till = up(g["till"][o: o + ny, oc: oc + nx], f, 1)
    fjord = up(g["fjords"][o: o + ny, oc: oc + nx].astype(np.float32), f, 1) > 0.5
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


def flood_surface(h, dx, origin, grade):
    """The kernel's priority flood with nothing moved: every closed hollow filled to its spill point, its surface
    falling towards the outlet by `grade` (m per m) so water crosses it. Sea and the box edge are the outlets."""
    par = Params(kw=0.0, kd=0.0, k_lat=0.0, g=0.0, k_coast=0.0, eps=grade)
    z = np.zeros(h.shape, np.float32)
    hh = np.array(h, np.float64)
    _, surf, ocean, _ = erode(hh, z.copy(), z.copy(), z, z, z, np.full(h.shape, 1e3, np.float32), z, dx, 1, 1.0, 0.0, par, None, origin, 10 ** 6 + 1)
    return surf, ocean


def graded_fill(h, sed, keep, dx, origin, grade):
    """Fill closed hollows that have no cause to hold water, graded to their outlets. Changes h and sed in place.

    A wet temperate valley floor of river sediment has no lake: the river grades the fill to its outlet (the
    Willamette valley floor, the Grey valley). At 8 m such floors come out as hollows a metre or two deep, because
    the 8 m sea-level cycle stores less river sediment than the 64 m one did and the long-wavelength pin then adds
    the missing tens of metres as a smooth lift that does not keep the floor's fall. Real lakes need a cause; `keep`
    marks those (lakes the ice dug, lakes the 64 m map holds): those cells keep their water and the 8 m hollow round
    them is filled, so such a lake keeps its 64 m outline. The fill falls towards the outlet at `grade`, about a
    lowland river's slope. Returns the filled cells and how many of them lay on loose sediment."""
    surf, ocean = flood_surface(h, dx, origin, grade)
    fill = ~ocean & (surf > h + 0.02) & ~keep                         # a kept lake keeps its own footprint; the 8 m hollow
    dz = np.where(fill, surf - h, 0.0)
    on_sed = int((fill & (sed > 1.0)).sum())
    h += dz
    sed += dz.astype(np.float32)
    return fill, on_sed


def drape(h, sed, ocean, dx, most_m, width_m, below_m):
    """Mud drapes narrow channels on drowned floors. Changes h and sed in place; returns the cells raised.

    At the low stands the rivers cross drained basin floors along the flood fill's straight paths and cut narrow,
    ruler-straight channels. When the sea comes back in, quiet water lets mud settle, and it fills such channels first
    (the Holocene mud of Boston Harbor and Puget Sound buries the low-stand channels under metres of silt). Channels
    narrower than `width_m` on sea floor deeper than `below_m` are filled by up to `most_m`."""
    r = max(1, int(round(width_m / dx / 2)))
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    closed = ndi.grey_closing(h, footprint=(xx * xx + yy * yy) <= r * r)
    under = ocean & (h < -below_m)
    dz = np.where(under, np.clip(closed - h, 0.0, most_m), 0.0)
    dz = np.minimum(dz, np.maximum(-below_m - h, 0.0))              # never above the floor's own depth line
    h += dz
    sed += dz.astype(np.float32)
    return int((dz > 0.05).sum())


def fetch_power(W, h, box, dx, sea, rg):
    """Wave power at the shore from fetch, 0 to 1, at 8 m.

    Waves grow with the open water the wind crosses: fetch-limited wave height goes as the square root of fetch and
    wave power (height squared times period) as about fetch to the 1.3 (the standard fetch-limited growth laws of the
    Shore Protection Manual). A harbour with 3 km of fetch gets about 2 % of the power of a coast open for 40 km. Fetch
    is walked in 16 directions on a `fetch_dx` grid out to `fetch_max_km`, weighted towards the wind (north-west in
    the westerlies, east-north-east in the trades, as sim/planet.exposure), and scaled so a straight coast open to the
    wind is 1. The box's own sea is laid into the whole map's sea for the walk."""
    fmax = float(rg.get("fetch_max_km", 40.0)) * 1000.0
    cf = int(rg.get("fetch_dx", 128))
    pad = int(np.ceil(fmax / W.dx))
    mask = (W.cut(W.ck["h"], box, pad) < sea).astype(np.float32)
    f = W.dx // dx
    own = (h < sea).astype(np.float32)
    ny, nx = own.shape[0] // f, own.shape[1] // f
    mask[pad: pad + ny, pad: pad + nx] = own.reshape(ny, f, nx, f).mean(axis=(1, 3))
    lat = float(np.mean(W.cut(W.l0["lat"], box, 0)))
    k = cf // W.dx
    my, mx = mask.shape[0] // k, mask.shape[1] // k
    sea_c = mask[: my * k, : mx * k].reshape(my, k, mx, k).mean(axis=(1, 3)) > 0.5
    wl = float(np.clip((lat - 29.0) / 8.0, 0, 1))
    wind = [(315.0, wl), (65.0, 1.0 - wl)]
    steps = int(fmax / cf)
    num = np.zeros(sea_c.shape, np.float32)
    den = 0.0
    big = np.ones((my + 2 * steps, mx + 2 * steps), bool)               # beyond the cut: open sea
    big[steps: steps + my, steps: steps + mx] = sea_c
    for az in np.arange(0.0, 360.0, 22.5):
        wgt = 0.25 + sum(s * max(np.cos(np.radians(az - a)), 0.0) ** 2 for a, s in wind)
        dr, dc = -np.cos(np.radians(az)), np.sin(np.radians(az))
        open_ = sea_c.copy()
        F = np.zeros(sea_c.shape, np.float32)
        for s in range(1, steps + 1):
            r0, c0 = steps + int(round(s * dr)), steps + int(round(s * dc))
            open_ &= big[r0: r0 + my, c0: c0 + mx]
            if not open_.any():
                break
            F += open_
        num += wgt * np.minimum(F * cf / fmax, 1.0) ** 1.3
        den += wgt
    wsea = ndi.gaussian_filter(sea_c.astype(np.float32), 1.5)           # rays on a grid leave stripes; wave fields are smooth
    p = ndi.gaussian_filter(np.where(sea_c, num / den, 0.0), 1.5) / np.maximum(wsea, 1e-6)   # (averaged over sea only)
    p = ndi.grey_dilation(np.where(sea_c, p, 0.0), size=3)               # a cliff takes the waves of the sea in front of it
    p = np.clip(p / float(rg.get("fetch_open", 0.6)), 0, 1)
    p = ndi.zoom(p, k, order=1)
    p = np.pad(p, ((0, max(mask.shape[0] - p.shape[0], 0)), (0, max(mask.shape[1] - p.shape[1], 0))), mode="edge")
    p = p[pad: pad + ny, pad: pad + nx]
    return np.clip(up(p, f, 1), 0, 1).astype(np.float32)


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


def save(name, w, W, h, sed, q, surf, ocean, recv, kept, riv, lake_level, stats, out_dir, cfg, coral=False, tag=None):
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
    path = out / f"L1_{name}{os.environ.get('VANDIR_TAG', '') if tag is None else tag}.npz"
    np.savez_compressed(path, h=h.astype(np.float32), sed=np.asarray(sed, np.float32), q=q.astype(np.float32), surf=surf.astype(np.float32),
                        ocean=ocean, recv=recv.astype(np.int32), units=units, rain=p, temp=t, runoff=runoff, lat=w.lat.astype(np.float32),
                        dx=dx, x0=w.x0, z0=w.z0, land_id=w.land_id, lands=np.array(w.lands), kept=kept, **riv)
    stats["stages"]["reef_climate_save"] = dict(seconds=round(time.time() - t1, 1), peak_mb=round(peak_mb()))
    stats["peak_mb"] = round(peak_mb())
    path.with_suffix(".json").write_text(json.dumps(stats, indent=1))
    return path


def feather_weight(shape, x0, z0, dx, inner_m, feather_m):
    """A tile's weight in a join: 1 more than feather/2 inside its inner box, 0 more than feather/2 outside it (in its
    margin), a smoothstep between. Distances are to the nearest side of the inner box (metres)."""
    ny, nx = shape
    xc = x0 + (np.arange(nx) + 0.5) * dx
    zc = z0 + (np.arange(ny) + 0.5) * dx
    dxin = np.minimum(xc - inner_m[0], inner_m[1] - xc)
    dzin = np.minimum(zc - inner_m[2], inner_m[3] - zc)
    d = np.minimum(dzin[:, None], dxin[None, :])
    t = np.clip((d + feather_m / 2) / feather_m, 0, 1)
    return (t * t * (3 - 2 * t)).astype(np.float32)


def tile_depth(shape, x0, z0, dx, inner_m):
    """Metres inside a tile's inner box (negative outside it), per cell of a raster with first cell at x0, z0."""
    ny, nx = shape
    xc = x0 + (np.arange(nx) + 0.5) * dx
    zc = z0 + (np.arange(ny) + 0.5) * dx
    dxin = np.minimum(xc - inner_m[0], inner_m[1] - xc)
    dzin = np.minimum(zc - inner_m[2], inner_m[3] - zc)
    return np.minimum(dzin[:, None], dxin[None, :]).astype(np.float32)


def catchment_units(W, box, a_trunk_km2=2.0):
    """PROPOSAL (fourth cut). The 64 m map's small catchments over box (metres, on 64 m lines): every land cell is labelled
    with the trunk-river cell (64 m drainage area of a_trunk_km2 and up), sea cell or box-edge cell its water first reaches,
    and with the bank it enters from, so a unit never spans a trunk river. Trunk cells label themselves (-1 = trunk).
    Returns (labels at 64 m, trunk mask), on the box's 64 m cells."""
    d = W.dx
    r0, c0 = (box[2] - W.z0) // d, (box[0] - W.x0) // d
    r1, c1 = (box[3] - W.z0) // d, (box[1] - W.x0) // d
    recv = W.l0["recv"]
    nyw, nxw = recv.shape
    P = np.maximum(W.runoff(0.0, final=True), 0.05)
    a = (np.clip(W.natural_q(), 0, None) / P / 1e6)[r0:r1, c0:c1]
    sea = W.l0["ocean"][r0:r1, c0:c1]
    rc = recv[r0:r1, c0:c1]
    ny, nx = a.shape
    rr, cc = np.divmod(np.where(rc >= 0, rc, 0), nxw)
    rr, cc = rr - r0, cc - c0
    inside = (rc >= 0) & (rr >= 0) & (rr < ny) & (cc >= 0) & (cc < nx)
    nxt = np.where(inside, rr * nx + cc, -1).ravel()
    trunk = (a >= a_trunk_km2) & ~sea
    stop = (trunk | sea).ravel() | (nxt < 0)
    lab = np.full(ny * nx, -1, np.int64)
    idx = np.arange(ny * nx)
    lab[stop] = idx[stop]
    prev = idx.copy()
    cur = np.where(stop, idx, nxt)
    for _ in range(ny * nx):                                  # walk every cell downstream until it reaches a stop cell
        at = stop[np.maximum(cur, 0)] | (cur < 0)
        if at.all():
            break
        prev = np.where(at, prev, cur)
        cur = np.where(at, cur, nxt[np.maximum(cur, 0)])
    # the label: the outlet cell, and for trunk outlets the cell the water came from (its bank)
    out = np.where(cur < 0, idx, cur)
    bank = np.where(stop, idx, prev)
    side = np.zeros(ny * nx, np.int64)
    tcells = trunk.ravel()[np.maximum(out, 0)] & ~stop
    if tcells.any():                                          # left or right of the trunk's own direction
        o = out[tcells]
        b = bank[tcells]
        tn = nxt[o]
        ok = tn >= 0
        orr, occ = np.divmod(o, nx)
        trr, tcc = np.divmod(np.where(ok, tn, o), nx)
        brr, bcc = np.divmod(b, nx)
        cr = (tcc - occ) * (brr - orr) - (trr - orr) * (bcc - occ)
        side[tcells] = np.where(cr > 0, 1, 2)
    lab = np.where(stop, -1, out * 3 + side)
    lab = np.where(sea.ravel() & stop, -2, lab)
    return lab.reshape(ny, nx), trunk


def cut_weights(W, box, dx, tiles_inner, tiles_ext, rg, log=print):
    """PROPOSAL (fourth cut): the join's weights so that every small catchment comes whole from one tile. The seam is
    cut along the 64 m map's drainage divides and trunk rivers (where both tiles are pinned to the 64 m ground and agree):
    each small catchment of the 64 m map (catchment_units) goes to the tile it sits deeper inside, on average; trunk
    rivers and sea cells go cell by cell to the deeper tile. The line is rounded over `join_round_m` and feathered over
    `join_feather_m` only. Returns one weight raster per tile (summing to 1 where any tile has ground) and the owner map
    (tile index, -1 where none)."""
    d = W.dx
    f = d // dx
    unit, _ = catchment_units(W, box, float(rg.get("join_trunk_km2", 2.0)))
    ny64, nx64 = unit.shape
    lim = -float(rg.get("join_margin_use_m", 1500.0))        # a tile's ground is used up to this far into its margin
    deps, oks = [], []
    for inner, ext in zip(tiles_inner, tiles_ext):
        dep = tile_depth((ny64, nx64), box[0], box[2], d, inner)
        ok = (dep > lim) & (tile_depth((ny64, nx64), box[0], box[2], d, ext) > 0)
        deps.append(np.where(ok, dep, -1e9))
        oks.append(ok)
    deps, oks = np.stack(deps), np.stack(oks)
    owner = np.where(oks.any(0), np.argmax(deps, 0), -1)
    lab = unit.ravel()
    sel = lab >= 0
    if sel.any():
        u, inv = np.unique(lab[sel], return_inverse=True)
        n = u.size
        best = np.full(n, -1e18)
        pick = np.full(n, -1)
        for i in range(len(tiles_inner)):
            dep_i = deps[i].ravel()[sel]
            cov = np.bincount(inv, oks[i].ravel()[sel], n) / np.bincount(inv, None, n)
            mean = np.bincount(inv, np.where(dep_i > -1e8, dep_i, 0.0), n) / np.bincount(inv, None, n)
            better = (cov > 0.999) & (mean > best)
            best = np.where(better, mean, best)
            pick = np.where(better, i, pick)
        o = owner.ravel().copy()
        o[np.flatnonzero(sel)] = np.where(pick[inv] >= 0, pick[inv], o[sel])
        owner = o.reshape(ny64, nx64)
    nt = len(tiles_inner)
    own8 = up(owner.astype(np.float32), f, 0).astype(np.int16)
    sr = float(rg.get("join_round_m", 48.0)) / dx           # round the 64 m staircase
    sf = float(rg.get("join_feather_m", 40.0)) / 2.5 / dx    # feather only across the cut
    oh = [ndi.gaussian_filter((own8 == i).astype(np.float32), sr) for i in range(nt)]
    own8 = np.where(own8 >= 0, np.argmax(np.stack(oh), 0), -1).astype(np.int16)
    del oh
    return owner_weights(own8, nt, sf), own8


def owner_weights(own8, nt, sf):
    """Each tile's join weight from the 8 m owner map, feathered over a Gaussian of sf cells across the cut only."""
    ws = [ndi.gaussian_filter((own8 == i).astype(np.float32), sf) for i in range(nt)]
    tot = np.maximum(sum(ws), 1e-6)
    return [w_ / tot * (own8 >= 0) for w_ in ws]


def upstream_of(recv_flat, cells, block=-1):
    """Cells whose water reaches any of `cells` along the receivers recv_flat (flat indices, -1 for none), not passing
    through `block`. Breadth-first over the reversed graph from a virtual node joined to every start cell."""
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import breadth_first_order
    r = np.asarray(recv_flat).ravel().astype(np.int64)
    n = r.size
    ok = (r >= 0) & (r != np.arange(n)) & (np.arange(n) != block) & (r != block)
    src, dst = np.flatnonzero(ok), r[ok]
    cells = cells[(cells >= 0) & (cells < n)]
    rows = np.concatenate([dst, np.full(cells.size, n)])
    cols = np.concatenate([src, cells])
    g = csr_matrix((np.ones(rows.size, np.int8), (rows, cols)), shape=(n + 1, n + 1))
    order = breadth_first_order(g, n, directed=True, return_predecessors=False)
    m = np.zeros(n + 1, bool)
    m[order] = True
    return m[:n]


def cut_crossings(own8, q, recv, ocean, tq, trecv, dx, qmin=0.02, fix=True, tcov=None):
    """Iteration 1 (PROPOSAL): channels that cross the join's cut. The cut follows the 64 m map's divides and trunk
    rivers, but the 8 m channels of the two tiles do not sit exactly on the 64 m lines, so a joined channel can pass
    from one tile's ground on to the other's where that tile has no channel (a river 'not one contiguous line'). A
    crossing of the joined flow (q, recv: m3/yr and flat receivers on the joined grid) from owner U to owner D is broken
    when either tile's own flow there (tq, most within 2 cells) is under half the joined flow. With fix, the channel
    keeps to one tile: tile U's own channel, from the crossing down to where tile D's own channel carries the same
    water, is handed to U with every side catchment of tile U that drains into that stretch; where tile U has no such
    channel, the joined channel's stretch on U's ground is handed to D the same way. Returns (broken crossings, the new owner
    map, a list of the crossings)."""
    ny, nx = own8.shape
    n = own8.size
    qj = q.ravel() / 3.156e7
    rj = recv.ravel().astype(np.int64)
    ow = own8.ravel()
    tqm = [ndi.maximum_filter(t / 3.156e7, 5).ravel() for t in tq]
    ch = (qj >= qmin) & ~ocean.ravel() & (rj >= 0) & (rj < n) & (rj != np.arange(n))
    cand = np.flatnonzero(ch)
    cand = cand[(ow[cand] >= 0) & (ow[np.clip(rj[cand], 0, n - 1)] >= 0) & (ow[cand] != ow[np.clip(rj[cand], 0, n - 1)])]
    new = own8.copy()
    rows, bad = [], 0
    donors = None
    for i in cand:
        t = rj[i]
        U, D = int(ow[i]), int(ow[t])
        qU, qD, qq = float(tqm[U][i]), float(tqm[D][t]), float(qj[i])
        broken = qD < 0.5 * qq or qU < 0.5 * qq
        r, c = divmod(int(i), nx)
        rows.append(dict(r=r, c=c, q_join=round(qq, 3), q_up_tile=round(qU, 3), q_down_tile=round(qD, 3), broken=bool(broken)))
        if not (broken and fix):
            bad += int(broken)
            continue
        bad += 1
        path = []
        if qU >= 0.5 * qq:                                       # walk tile U's own channel down until tile D has it too
            k, tr = int(i), trecv[U].ravel()
            for _ in range(4000):
                path.append(k)
                if ow[k] == D and tqm[D][k] >= 0.5 * tqm[U][k] and len(path) > 12:
                    break
                k2 = int(tr[k])
                if k2 < 0 or k2 == k or ocean.ravel()[k2]:
                    break
                k = k2
            owner_to = U
        else:                                                    # the joined channel's stretch on U's ground goes to D
            if donors is None:                                   # the biggest donor of each cell, to walk upstream
                donors = np.full(n, -1, np.int64)
                src = np.flatnonzero((rj >= 0) & (rj < n))
                o = np.argsort(qj[src], kind="stable")
                donors[rj[src[o]]] = src[o]
            k = int(i)
            for _ in range(4000):
                path.append(k)
                k2 = int(donors[k])
                if k2 < 0 or ow[k2] != U:
                    break
                k = k2
            owner_to = D
        # the stretch and every 8 m side catchment of the receiving tile that drains into it (not what drains into its
        # first cell: that already comes from the right tile), so the cut follows that tile's own 8 m divides
        pm = upstream_of(trecv[owner_to], np.array(path[1:] or path, np.int64), block=path[0]).reshape(ny, nx)
        pm = ndi.binary_dilation(pm, iterations=2)
        if tcov is not None:
            pm &= tcov[owner_to]                                 # only where that tile has ground
        new = np.where(pm & (new >= 0), owner_to, new).astype(np.int16)
    return bad, new, rows


def join(names, out_name, feather_km=3.0, cfg=None, out_dir=None, log=print, box_km=None, mode="feather"):
    """Join tiles run with `--stop ice` (everything but the river step, reefs and climate) into one raster, feathering
    the ground across their overlaps, then finish the joined raster as one: the drainage clean-up, routing, the river
    step, reefs and climate. Process-made relief differs by metres between two tiles even kilometres inside their edges
    (the fine-relief study: about 1 m at 3 km), so neither tile is right in the overlap; a smooth hand-over leaves no
    step. River channels are cut once, on the joined ground, so no channel is doubled in the hand-over band.

    box_km (x0, x1, y0, y1, world km; snapped to the grid's 1024 m lines) limits the join to part of the tiles' ground;
    by default the union of the tiles. Ground no tile covers is the 64 m map, blended in where the tiles' weights fade."""
    cfg = cfg or load_config()
    rg = cfg["region"]
    grid = Grid.load()
    W = Whole(cfg, grid)
    t0 = time.time()
    stats = dict(name=out_name, joined=list(names), feather_km=feather_km, stages={})
    out = Path(out_dir or OUT)
    tiles = []
    for n in names:
        d = np.load(out / f"L1_{n}.npz")
        tiles.append((d, [v * 1000 for v in json.loads((out / f"L1_{n}.json").read_text())["box_km"]]))
    dx = int(tiles[0][0]["dx"])
    if box_km is None:
        box_km = (min(int(d["x0"]) for d, _ in tiles) / 1000, max(int(d["x0"]) + d["h"].shape[1] * dx for d, _ in tiles) / 1000,
                  min(int(d["z0"]) for d, _ in tiles) / 1000, max(int(d["z0"]) + d["h"].shape[0] * dx for d, _ in tiles) / 1000)
    w = World(dx, grid, cfg, tuple(box_km))
    X0, X1, Z0, Z1 = w.x0, w.x1, w.z0, w.z1
    box = (X0, X1, Z0, Z1)
    inner = [max(min(b[0] for _, b in tiles), X0), min(max(b[1] for _, b in tiles), X1),
             max(min(b[2] for _, b in tiles), Z0), min(max(b[3] for _, b in tiles), Z1)]
    stats["box_km"] = [v / 1000 for v in inner]
    stats["work_box_m"] = list(map(int, box))
    cutw = owner = None
    if mode == "cut":                                            # PROPOSAL (fourth cut): whole catchments from one tile
        ext = [(int(d["x0"]), int(d["x0"]) + d["h"].shape[1] * dx, int(d["z0"]), int(d["z0"]) + d["h"].shape[0] * dx) for d, _ in tiles]
        cutw, owner = cut_weights(W, box, dx, [b for _, b in tiles], ext, rg, log)
        stats["stages"]["cut_weights"] = dict(seconds=round(time.time() - t0, 1), peak_mb=round(peak_mb()))
    def mark(stage, t1, **kw):
        stats["stages"][stage] = dict(seconds=round(time.time() - t1, 1), peak_mb=round(peak_mb()), **kw)
        log(f"[{stage}] {time.time() - t1:.0f} s, peak {peak_mb():.0f} MB " + " ".join(f"{k}={v}" for k, v in kw.items()))

    shape = w.X.shape
    tq, trecv, tcov = [], [], []                                 # each tile's own flow and receivers on the joined grid
    if mode == "cut":
        for d, _ in tiles:
            ny_, nx_ = d["h"].shape
            r0_, c0_ = (int(d["z0"]) - Z0) // dx, (int(d["x0"]) - X0) // dx
            a0, a1, b0, b1 = max(r0_, 0), min(r0_ + ny_, shape[0]), max(c0_, 0), min(c0_ + nx_, shape[1])
            qq_ = np.zeros(shape, np.float32)
            rr_ = np.full(shape, -1, np.int64)
            if a1 > a0 and b1 > b0:
                tl_ = (slice(a0 - r0_, a1 - r0_), slice(b0 - c0_, b1 - c0_))
                qq_[a0:a1, b0:b1] = d["q"][tl_]
                rt = d["recv"][tl_].astype(np.int64)
                rr0, cc0 = np.divmod(np.where(rt >= 0, rt, 0), nx_)
                rr0, cc0 = rr0 + r0_, cc0 + c0_
                okr = (rt >= 0) & (rr0 >= 0) & (rr0 < shape[0]) & (cc0 >= 0) & (cc0 < shape[1])
                rr_[a0:a1, b0:b1] = np.where(okr, rr0 * shape[1] + cc0, -1)
            cv = np.zeros(shape, bool)
            cv[a0:a1, b0:b1] = True
            tq.append(qq_)
            trecv.append(rr_)
            tcov.append(cv)
    n_iter = int(rg.get("join_fix_iterations", 3)) if mode == "cut" else 0
    stats["crossings"] = []
    for it in range(n_iter + 1):
        wsum = np.zeros(shape, np.float32)
        wbest = np.zeros(shape, np.float32)
        acc = {k: np.zeros(shape) for k in ("h", "sed", "ice_max", "ice_till")}
        disc = {k: np.zeros(shape, bool) for k in ("ocean", "ice_limit", "ice_fjord")}
        for ti, (d, b) in enumerate(tiles):
            ny, nx = d["h"].shape
            r0, c0 = (int(d["z0"]) - Z0) // dx, (int(d["x0"]) - X0) // dx
            a0, a1, b0, b1 = max(r0, 0), min(r0 + ny, shape[0]), max(c0, 0), min(c0 + nx, shape[1])
            if a1 <= a0 or b1 <= b0:
                continue
            sl, tl = (slice(a0, a1), slice(b0, b1)), (slice(a0 - r0, a1 - r0), slice(b0 - c0, b1 - c0))
            if cutw is not None:
                wt = cutw[ti][sl]
            else:
                wt = feather_weight((ny, nx), int(d["x0"]), int(d["z0"]), dx, b, feather_km * 1000.0)[tl]
            wsum[sl] += wt
            for k in acc:
                if k in d.files:
                    acc[k][sl] += wt * d[k][tl]
            best = wt > wbest[sl]
            for k in disc:
                if k in d.files:
                    disc[k][sl] = np.where(best, d[k][tl], disc[k][sl])
            wbest[sl] = np.maximum(wbest[sl], wt)
        bg = np.clip(1.0 - wsum, 0.0, 1.0)                            # the 64 m map where the tiles fade out
        if bg.any():
            acc["h"] += bg * W.fine(W.l0["h"], box, dx)
            acc["sed"] += bg * np.clip(W.fine(W.l0["sed"], box, dx, 1), 0, None)
            disc["ocean"] = np.where(bg > wbest, W.fine(W.l0["ocean"].astype(np.float32), box, dx, 1) > 0.5, disc["ocean"])
        wsum += bg
        stats["share_from_64m"] = round(float((bg > 0.5).mean()), 3)
        h = acc["h"] / wsum
        sed = (acc["sed"] / wsum).astype(np.float32)
        ocean = sea_mask(h, disc["ocean"] & (h < 0))
        icerec = dict(ice_max=(acc["ice_max"] / wsum).astype(np.float32), ice_till=(acc["ice_till"] / wsum).astype(np.float32),
                      ice_limit=disc["ice_limit"], ice_fjord=disc["ice_fjord"] & (h < 0))
        if owner is not None:
            icerec["join_owner"] = owner
        del acc, disc, wbest, bg
        stats["stages"]["blend"] = dict(seconds=round(time.time() - t0, 1), peak_mb=round(peak_mb()), cells=int(h.size))
        log(f"[blend] {time.time() - t0:.0f} s, {h.size} cells, peak {peak_mb():.0f} MB")

        if rg.get("clean_up", False):
            h = clean_stage(h, sed, ocean, None, W, box, dx, rg, stats, mark)
        t1 = time.time()
        kept = kept_share(w)
        origin = (int((w.z0 - grid.z0) // dx), int((w.x0 - grid.x0) // dx))
        P = W.fine(W.runoff(0.0, final=True), box, dx, 1).astype(np.float32) * w.runoff_share
        place_inflow(P, W.inflow(box), h, dx, W.dx // dx)
        q, surf_k, ocean_k, recv = route_only(h, P, dx, kept, origin, cfg)
        ocean = sea_mask(h, ocean | ocean_k)
        surf = np.where(ocean, 0.0, np.maximum(surf_k, h))
        del P, surf_k, ocean_k
        mark("route", t1)
        if it == n_iter:
            break
        nb, own_new, rows = cut_crossings(owner, q, recv, ocean, tq, trecv, dx, tcov=tcov)
        stats["crossings"].append(dict(round=it, crossings=len(rows), broken=nb))
        log(f"[cut_crossings] round {it}: {len(rows)} channels cross the cut, {nb} broken")
        if nb == 0:
            break
        owner = own_new
        cutw = owner_weights(owner, len(tiles), float(rg.get("join_feather_m", 40.0)) / 2.5 / dx)
    if mode == "cut":
        nb, _, rows = cut_crossings(owner, q, recv, ocean, tq, trecv, dx, fix=False)
        stats["channels_crossing_cut"], stats["channels_broken_at_cut"] = len(rows), nb
        stats["broken_crossings"] = [r_ for r_ in rows if r_["broken"]][:50]
        if nb:
            log(f"FAILURE: {nb} of {len(rows)} channels broken at the cut after {n_iter} rounds")
        icerec["join_owner"] = owner
        del tq, trecv, tcov
    riv = {}
    t1 = time.time()
    if (cfg.get("rivers") or {}).get("enabled", False):
        from sim import rivers
        rv = rivers.apply(dict(h=h, sed=sed, q=q, surf=surf, ocean=ocean, recv=recv, dx=dx, x0=w.x0, z0=w.z0), cfg, kept, log=log)
        h, sed, surf, ocean = rv["h"].astype(np.float64), rv["sed"], rv["surf"], rv["ocean"]
        riv = {k: v for k, v in rv.items() if k.startswith("riv_")}
        del rv
    mark("rivers", t1)
    stats["seconds"] = round(time.time() - t0, 1)
    return save(out_name, w, W, h, sed, q, surf, ocean, recv, kept, {**icerec, **riv}, None, stats, out_dir, cfg, coral=True)


def layer_weight(shape, x0, z0, dx, core, feather_m):
    """Weight of a mosaic layer on its own grid: 1 well inside its core box (metres), 0 well outside, a straight ramp
    `feather_m` wide centred on the core's edge."""
    ny, nx = shape
    xc = x0 + (np.arange(nx) + 0.5) * dx
    zc = z0 + (np.arange(ny) + 0.5) * dx
    dxe = np.minimum(xc - core[0], core[1] - xc)
    dze = np.minimum(zc - core[2], core[3] - zc)
    f = max(float(feather_m), dx)
    return np.clip(0.5 + np.minimum(dze[:, None], dxe[None, :]) / f, 0.0, 1.0).astype(np.float32)


def mosaic(names, out_name, box_km, feather_m=400.0, out_dir=None, log=print, cores=None):
    """PROPOSAL (iteration 1): put finished tiles and joins together into one raster, cell by cell, without routing the
    whole again. `names` are run files in rising priority (tiles first, then the strip joins along their overlaps, then
    corner joins); each later layer is painted over the earlier ones with a `feather_m` ramp on the edge of its core box
    (a tile's inner box; a join's box shrunk by half the ramp, as the join has no ground beyond its box). Inside the
    ramps the ground was made by the same tile in both layers (the cut join hands each catchment to the tile it lies
    deeper inside), so the ramps hand over between two copies of one ground. Grids (2-D arrays) are blended where they
    are continuous and taken from the stronger layer where they are classes; the receiver links (`recv`) are left out (they
    point into one tile's grid); river centreline points are kept from the layer that holds their cell. One key at a time,
    so the memory is about two whole-raster arrays plus one layer."""
    import zipfile
    out = Path(out_dir or OUT)
    t0 = time.time()
    lay = []
    for i, n in enumerate(names):
        d = np.load(out / f"L1_{n}.npz")
        st = json.loads((out / f"L1_{n}.json").read_text())
        dx = int(d["dx"])
        core = [v * 1000.0 for v in st["box_km"]]
        if "joined" in st:                                        # a join: no ground beyond its box
            hf = 0.5 * feather_m
            core = [core[0] + hf, core[1] - hf, core[2] + hf, core[3] - hf]
        if cores and n in cores:
            core = [v * 1000.0 for v in cores[n]]
        lay.append(dict(name=n, d=d, x0=int(d["x0"]), z0=int(d["z0"]), shape=d["h"].shape, core=core, dx=dx))
    dx = lay[0]["dx"]
    assert all(L["dx"] == dx for L in lay), "all layers on one grid"
    X0, X1, Z0, Z1 = (int(np.floor(box_km[0] * 1000 / dx)) * dx, int(np.ceil(box_km[1] * 1000 / dx)) * dx,
                      int(np.floor(box_km[2] * 1000 / dx)) * dx, int(np.ceil(box_km[3] * 1000 / dx)) * dx)
    shape = ((Z1 - Z0) // dx, (X1 - X0) // dx)
    for L in lay:                                                 # each layer's window in the mosaic and its weight there
        r0, c0 = (L["z0"] - Z0) // dx, (L["x0"] - X0) // dx
        ny, nx = L["shape"]
        a0, a1, b0, b1 = max(r0, 0), min(r0 + ny, shape[0]), max(c0, 0), min(c0 + nx, shape[1])
        L["sl"] = (slice(a0, a1), slice(b0, b1)) if a1 > a0 and b1 > b0 else None
        L["tl"] = (slice(a0 - r0, a1 - r0), slice(b0 - c0, b1 - c0)) if L["sl"] else None
    keys = [k for k in lay[0]["d"].files if k != "recv" and lay[0]["d"][k].ndim == 2 and lay[0]["d"][k].shape == lay[0]["shape"]]
    cover = np.zeros(shape, np.float32)
    best = np.full(shape, -1, np.int16)                           # the layer that holds each cell (its weight 0.5 and up)
    for i, L in enumerate(lay):
        if L["sl"] is None:
            continue
        wt = layer_weight(L["shape"], L["x0"], L["z0"], dx, L["core"], feather_m)[L["tl"]]
        cover[L["sl"]] = cover[L["sl"]] * (1 - wt) + wt
        best[L["sl"]] = np.where(wt >= 0.5, i, best[L["sl"]])
    stats = dict(name=out_name, layers=names, feather_m=feather_m, box_km=list(box_km), work_box_m=[X0, X1, Z0, Z1],
                 cells=int(cover.size), uncovered_share=round(float((cover < 0.01).mean()), 6),
                 held_by={L["name"]: round(float((best == i).mean()), 4) for i, L in enumerate(lay)})
    path = out / f"L1_{out_name}.npz"
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED, allowZip64=True) as zf:
        def put(k, a):
            with zf.open(k + ".npy", "w", force_zip64=True) as f:
                np.lib.format.write_array(f, np.asanyarray(a), allow_pickle=False)
        for k in keys:
            dt = lay[0]["d"][k].dtype
            cont = dt.kind == "f" and k not in ("riv_class",)
            acc = np.zeros(shape, np.float32 if cont else dt)
            for i, L in enumerate(lay):
                if L["sl"] is None or k not in L["d"].files:
                    continue
                v = L["d"][k][L["tl"]]
                if cont:
                    wt = layer_weight(L["shape"], L["x0"], L["z0"], dx, L["core"], feather_m)[L["tl"]]
                    acc[L["sl"]] = acc[L["sl"]] * (1 - wt) + wt * v
                else:
                    acc[L["sl"]] = np.where(best[L["sl"]] == i, v, acc[L["sl"]])
                del v
            if cont:
                acc /= np.maximum(cover, 1e-6)
            put(k, acc)
            del acc
        put("mosaic_layer", best)
        for k in ("dx", "lands", "riv_class_names", "riv_kinds"):
            if k in lay[0]["d"].files:
                put(k, lay[0]["d"][k])
        put("x0", np.int64(X0))
        put("z0", np.int64(Z0))
        if "riv_x" in lay[0]["d"].files:                          # river centreline points from the layer holding their cell
            parts = {k: [] for k in ("riv_line", "riv_x", "riv_y", "riv_width", "riv_outer", "riv_depth", "riv_bank",
                                     "riv_level", "riv_kind", "riv_q")}
            for i, L in enumerate(lay):
                d = L["d"]
                if "riv_x" not in d.files:
                    continue
                c = ((d["riv_x"] - X0) // dx).astype(np.int64)
                r = ((d["riv_y"] - Z0) // dx).astype(np.int64)
                ok = (c >= 0) & (c < shape[1]) & (r >= 0) & (r < shape[0])
                ok[ok] = best[r[ok], c[ok]] == i
                for k in parts:
                    v = d[k][ok]
                    parts[k].append(v + i * 1_000_000 if k == "riv_line" else v)
            for k, v in parts.items():
                put(k, np.concatenate(v) if v else np.zeros(0, np.float32))
    stats["seconds"] = round(time.time() - t0, 1)
    stats["peak_mb"] = round(peak_mb())
    path.with_suffix(".json").write_text(json.dumps(stats, indent=1))
    log(f"[mosaic] {stats['seconds']} s, {stats['cells']} cells, peak {stats['peak_mb']} MB, uncovered {stats['uncovered_share']}")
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
    if "--no-state" in args:                                    # no _state_ resume files (see no_state)
        os.environ["VANDIR_NO_STATE"] = "1"
        args.remove("--no-state")
    if "--stop" in args:
        i = args.index("--stop")
        stop = args[i + 1]
        del args[i: i + 2]
    if args and args[0] == "join":                               # python3 -m sim.region join OUT name1 name2 ... [--feather km]
        fk, bk = 3.0, None
        if "--feather" in args:
            i = args.index("--feather")
            fk = float(args[i + 1])
            del args[i: i + 2]
        if "--box" in args:
            i = args.index("--box")
            bk = tuple(float(v) for v in args[i + 1].split(","))
            del args[i: i + 2]
        md = "feather"
        if "--cut" in args:                                       # fourth cut: whole catchments from one tile
            md = "cut"
            args.remove("--cut")
        print(join(args[2:], args[1], fk, box_km=bk, mode=md))
        sys.exit(0)
    if args and args[0] == "mosaic":                             # python3 -m sim.region mosaic OUT --box x0,x1,y0,y1 [--feather m] L1 L2 ...
        i = args.index("--box")
        bk = tuple(float(v) for v in args[i + 1].split(","))
        del args[i: i + 2]
        fm = 400.0
        if "--feather" in args:
            i = args.index("--feather")
            fm = float(args[i + 1])
            del args[i: i + 2]
        print(mosaic(args[2:], args[1], bk, fm))
        sys.exit(0)
    if not args or args[0] != "west":
        sys.exit(__doc__)
    cfg = load_config()
    for key, val in json.loads(os.environ.get("VANDIR_REGION_SET", "{}")).items():   # trials: {"relief.strata.hard": 1.4}
        d = cfg["region"]
        *path, last = key.split(".")
        for k in path:
            d = d[k]
        d[last] = val
    spec = args[1]
    name = args[2] if len(args) > 2 else spec
    print(run(name, tile_box(cfg, spec), cfg, stop=stop, resume=resume))
