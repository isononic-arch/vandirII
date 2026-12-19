"""Python side of the landscape evolution kernel in lem.c."""

from __future__ import annotations

import ctypes
import subprocess
from dataclasses import dataclass
from pathlib import Path

import numpy as np

_HERE = Path(__file__).resolve().parent
_LIB = None


def _lib():
    """Compile lem.c on first use, and again whenever it changes."""
    global _LIB
    if _LIB is None:
        src, so = _HERE / "lem.c", _HERE / "_lem.so"
        if not so.exists() or so.stat().st_mtime < src.stat().st_mtime:
            subprocess.run(["gcc", "-O3", "-march=native", "-shared", "-fPIC", "-o", str(so), str(src), "-lm"], check=True)
        lib = ctypes.CDLL(str(so))
        p = np.ctypeslib.ndpointer
        f32, f64 = p(np.float32, flags="C"), p(np.float64, flags="C")
        lib.lem.argtypes = [f64, f32, f32, f32, f32, f32, f32, f32, f32, f64, f64, p(np.uint8, flags="C"), p(np.int32, flags="C"),
                            ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int] + [ctypes.c_double] * 31 + [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int,
                            ctypes.c_longlong, p(np.uint32, flags="C"),   # salt replay: salt_fix, salt_used
                            ctypes.c_int]                                 # grid grain bits (PROPOSAL; 0 = off)
        lib.lem.restype = None
        _LIB = lib
    return _LIB


@dataclass
class Params:
    m: float = 0.45          # discharge exponent of the stream-power law
    p0: float = 1.5          # m/yr of runoff that K is quoted for
    k_sed: float = 4e-5      # erodibility of loose sediment, at most
    sed_ratio: float = 1.0   # loose sediment erodes this many times faster than the rock under it (capped by k_sed)
    g: float = 1.0           # how readily rivers drop their load (0 = never)
    s_dep: float = 0.02      # rivers steeper than this carry everything through
    kd: float = 0.02         # soil creep, m2/yr
    kw: float = 4e-3         # retreat of a fully exposed cliff of reference rock, m/yr
    k_ref: float = 1e-5      # the reference rock for wave cutting
    eps: float = 1e-5        # slope given to lake surfaces so they drain
    keep: float = 0.5        # share of river sediment that stays near the mouth
    k_lat: float = 100.0      # lateral erosion: bank retreat over vertical stream power x sqrt(area in km2) / bend radius
    a_lat: float = 3.0       # drainage area (km2) above which rivers undercut their banks and spread floodplain deposits
    k_coast: float = 0.1     # how freely waves move loose sediment along and across the shore (0 = not at all, 0.12 at most)
    berm: float = 2.5        # height of a fully exposed beach berm above the sea, m
    dean: float = 0.12       # Dean's shoreface constant A, m^(1/3): depth = A x distance^(2/3)
    closure: float = 12.0    # depth below which waves no longer move sediment, m
    c_sand: float = 0.3      # share of a fallen cliff that stays as sand at its foot
    b0: float = 2.0          # beach thickness (m) at which a beach starts to shield the cliff behind it
    seed: int = 0            # changes every random draw
    boost_from: float = 0.12 # life-size rivers: flow (m3/s) above which a river's flow is boosted; a creek 2 to 3 m wide
    boost_power: float = 0.0 # boost = (flow / boost_from) ^ boost_power; 0 = off
    boost_max: float = 400.0 # the boost never exceeds this
    boost_load: float = 0.0  # sand handed to the sea at a river mouth is multiplied by boost ^ boost_load
    boost_cut: float = 1.0   # down-cutting sees boost ^ boost_cut; width, bank erosion and floodplain see all of it
    great_from: float = 0.0  # with great_full > 0 the boost applies only in basins whose natural flow at the mouth (m3/s) is
    great_full: float = 0.0  # above great_from, in full above great_full; 0 = the boost applies to every river
    wave_sub: int = 1        # cliff retreat may pass this many cells in one step (1 = one cell a step, the original rule)
    a_ch: float = 0.0        # channel heads (m2 of runoff-weighted area): rivers cut only above about this area; 0 = off (8 m refinement)
    nl_creep: float = 0.0    # nonlinear creep: critical slope = nl_creep x the failure slope Sc; 0 = linear creep (8 m refinement)
    grain: int = 0           # grid-grain options (PROPOSAL, studies/grain/): bit 1 isotropic nonlinear creep, bit 2 nine-point creep; 0 = off

LAST_SALT = None             # the salt the kernel's last call used (salt replay, sim/planet.py)


def step(h, sed, wave, U, K, P, Sc, expo, dx, iters, dt, sea, par: Params = Params(), kept=None, origin=None, salt=0, salt_fix=None):
    """Advance the land surface. h (float64), sed and wave (float32) are changed in place.

    `kept` (optional raster) multiplies par.keep at each river mouth, capped at 1: higher on quiet, near-tideless
    coasts that keep their river's sand, lower where tides flush it out to sea.
    `origin` (row, column of this raster's first cell on the whole map's grid at this cell size) keys every random draw
    on world position and on `salt` (the caller's step count), so overlapping crops agree (sim/region.py). Without it
    the draws are those of the original kernel.
    `salt_fix` (optional) replaces the kernel's own salt for this call's random draws: the salt replay (sim/planet.py).
    Without it the draws are the kernel's own. The salt used is left in LAST_SALT either way.
    Returns discharge (m3/yr, with the life-size boost if par.boost_power > 0), the water surface, the sea mask and each cell's downstream neighbour.
    """
    ny, nx = h.shape
    c = lambda a: np.ascontiguousarray(a, np.float32)
    q, surf = np.zeros_like(h), np.zeros_like(h)
    ocean, recv = np.zeros(h.shape, np.uint8), np.zeros(h.shape, np.int32)
    kept = np.ones(h.shape, np.float32) if kept is None else c(np.broadcast_to(kept, h.shape))
    used = np.zeros(1, np.uint32)
    _lib().lem(h, sed, wave, c(U), c(K), c(P), c(Sc), c(expo), kept, q, surf, ocean, recv, nx, ny, float(dx), int(iters), float(dt), float(sea),
               par.m, par.p0, par.k_sed, par.g, par.s_dep, par.kd, par.kw, par.k_ref, par.eps, par.keep,
               par.sed_ratio, par.k_lat, par.a_lat, par.k_coast, par.berm, par.dean, par.closure, par.c_sand, par.b0, float(par.seed),
               par.boost_from * 3.156e7, par.boost_power, par.boost_max, par.boost_load, par.boost_cut,
               par.great_from * 3.156e7, par.great_full * 3.156e7, par.a_ch, par.nl_creep,
               -1 if origin is None else int(origin[1]), -1 if origin is None else int(origin[0]), float(salt), int(par.wave_sub),
               -1 if salt_fix is None else int(salt_fix), used, int(par.grain))
    global LAST_SALT
    LAST_SALT = int(used[0])
    return q, surf, ocean.astype(bool), recv
