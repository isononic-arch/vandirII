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
        lib.lem.argtypes = [f64, f32, f32, f32, f32, f32, f32, f32, f64, f64, p(np.uint8, flags="C"), p(np.int32, flags="C"),
                            ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int] + [ctypes.c_double] * 12
        lib.lem.restype = None
        _LIB = lib
    return _LIB


@dataclass
class Params:
    m: float = 0.45          # discharge exponent of the stream-power law
    p0: float = 1.5          # m/yr of runoff that K is quoted for
    k_sed: float = 4e-5      # erodibility of loose sediment
    g: float = 1.0           # how readily rivers drop their load (0 = never)
    s_dep: float = 0.02      # rivers steeper than this carry everything through
    kd: float = 0.02         # soil creep, m2/yr
    kw: float = 4e-3         # retreat of a fully exposed cliff of reference rock, m/yr
    k_ref: float = 1e-5      # the reference rock for wave cutting
    eps: float = 1e-5        # slope given to lake surfaces so they drain
    keep: float = 0.5        # share of river sediment that stays near the mouth


def step(h, sed, wave, U, K, P, Sc, expo, dx, iters, dt, sea, par: Params = Params()):
    """Advance the land surface. h (float64), sed and wave (float32) are changed in place.

    Returns discharge (m3/yr), the water surface, the sea mask and each cell's downstream neighbour.
    """
    ny, nx = h.shape
    c = lambda a: np.ascontiguousarray(a, np.float32)
    q, surf = np.zeros_like(h), np.zeros_like(h)
    ocean, recv = np.zeros(h.shape, np.uint8), np.zeros(h.shape, np.int32)
    _lib().lem(h, sed, wave, c(U), c(K), c(P), c(Sc), c(expo), q, surf, ocean, recv, nx, ny, float(dx), int(iters), float(dt), float(sea),
               par.m, par.p0, par.k_sed, par.g, par.s_dep, par.kd, par.kw, par.k_ref, par.eps, par.keep)
    return q, surf, ocean.astype(bool), recv
