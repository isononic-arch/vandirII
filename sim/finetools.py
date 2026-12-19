"""Small tools for the 8 m additions (moved here from studies/relief/common.py and candidates.py, iteration 7, so sim/
does not lean on a study): scale splitting, position-keyed noise, depression filling and the drainage clean-up, the open
tile rim. The numbers are the same as the study's: the same seeds, hashes and filters."""

from __future__ import annotations

import ctypes
import hashlib
import subprocess
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi
from skimage.morphology import reconstruction

ROOT = Path(__file__).resolve().parents[1]
RCFG = yaml.safe_load((ROOT / "config" / "relief.yaml").read_text())
_WORLD_SEED = []


def seed_of(*parts) -> int:
    """SHA-256 seed from the world seed and names (DECISIONS.md, 16 December: never Python's hash)."""
    if not _WORLD_SEED:
        _WORLD_SEED.append(yaml.safe_load((ROOT / "config" / "planet.yaml").read_text())["run"].get("seed", 0))
    s = "/".join(str(p) for p in (_WORLD_SEED[0], *parts))
    return int.from_bytes(hashlib.sha256(s.encode()).digest()[:8], "little")


def lowpass_land(h, land, sigma_m, dx):
    """Gaussian low-pass of the land surface alone (normalised convolution); sea cells keep their own height."""
    s = sigma_m / dx
    w = ndi.gaussian_filter(land.astype(np.float64), s, mode="nearest")
    v = ndi.gaussian_filter(np.where(land, h, 0.0), s, mode="nearest")
    return np.where(land, v / np.maximum(w, 1e-6), h)


def hash2(ix, iy, salt):
    """Repeatable pseudo-random uint32 per integer lattice point (world-keyed)."""
    x = (ix.astype(np.int64) * 374761393 + iy.astype(np.int64) * 668265263 + np.int64(salt & 0x7FFFFFFF) * 2246822519) & 0xFFFFFFFF
    x = (x ^ (x >> 13)) * 1274126177 & 0xFFFFFFFF
    return (x ^ (x >> 16)).astype(np.uint32)


def gradient_noise(X, Y, wl, salt):
    x, y = X / wl, Y / wl
    ix, iy = np.floor(x).astype(np.int64), np.floor(y).astype(np.int64)
    fx, fy = x - ix, y - iy

    def g(dx_, dy_):
        a = hash2(ix + dx_, iy + dy_, salt).astype(np.float64) / 4294967296.0 * 2 * np.pi
        return np.cos(a) * (fx - dx_) + np.sin(a) * (fy - dy_)
    u, v = fx * fx * fx * (fx * (fx * 6 - 15) + 10), fy * fy * fy * (fy * (fy * 6 - 15) + 10)
    n0 = g(0, 0) * (1 - u) + g(1, 0) * u
    n1 = g(0, 1) * (1 - u) + g(1, 1) * u
    return (n0 * (1 - v) + n1 * v) * 1.41


NOISE_STD = 0.304


def fbm(X, Y, wl_max, wl_min, beta, salt, octave=2.0):
    """Octaves of gradient noise from wl_max down to wl_min with spectral slope beta; unit standard deviation."""
    out = np.zeros(X.shape)
    wl, k, var = wl_max, 0, 0.0
    while wl >= wl_min * 0.999:
        amp = wl ** ((beta - 2) / 2)
        out += amp * gradient_noise(X, Y, wl, salt + 7919 * k)
        var += amp * amp
        wl /= octave
        k += 1
    return out / (NOISE_STD * np.sqrt(var))


def fill(z, outlet):
    """Depression filling (morphological reconstruction)."""
    seed = np.where(outlet, z, z.max() + 1)
    return reconstruction(seed, z, method="erosion")


_PF = None


def pflood(z, outlet, dx, eps=1e-4):
    """Priority-flood + epsilon (sim/pflood.c, compiled on first use): every cell drains strictly downhill."""
    global _PF
    if _PF is None:
        src, so = Path(__file__).with_name("pflood.c"), Path(__file__).with_name("_pflood.so")
        if not so.exists() or so.stat().st_mtime < src.stat().st_mtime:
            subprocess.run(["gcc", "-O3", "-shared", "-fPIC", "-o", str(so), str(src), "-lm"], check=True)
        lib = ctypes.CDLL(str(so))
        p = np.ctypeslib.ndpointer
        lib.pflood.argtypes = [p(np.float64, flags="C"), p(np.uint8, flags="C"), ctypes.c_int, ctypes.c_int, ctypes.c_double,
                               ctypes.c_double]
        _PF = lib
    out = np.ascontiguousarray(z, np.float64).copy()
    _PF.pflood(out, np.ascontiguousarray(outlet, np.uint8), z.shape[1], z.shape[0], float(dx), float(eps))
    return out


def clean_drainage(h, ocean, dx, lake_depth=3.0, lake_area=5000.0):
    """Closed hollows shallower than lake_depth or smaller than lake_area are filled with a tiny fall, so every stream
    runs downhill; deeper, larger ones stay as lakes. Returns ground, water surface, lake mask."""
    out = ocean.copy()
    out[0], out[-1], out[:, 0], out[:, -1] = True, True, True, True
    z = np.where(ocean, np.minimum(h, 0.0), h)
    zf = fill(z, out)
    depth = zf - z
    wet = (depth > 1e-9) & ~ocean
    lab, n = ndi.label(wet, np.ones((3, 3)))
    if n:
        idx = np.arange(1, n + 1)
        dmax = ndi.maximum(depth, lab, idx)
        area = ndi.sum(np.ones_like(depth), lab, idx) * dx * dx
        lake = np.isin(lab, idx[(dmax >= lake_depth) & (area >= lake_area)])
    else:
        lake = np.zeros(h.shape, bool)
    zl = np.where(lake, zf, z)
    g = pflood(zl, out | lake, dx)
    g = np.where(ocean, np.minimum(h, 0.0), np.where(lake, h, g))
    surf = np.where(lake, zf, g)
    return g, surf, lake


def open_rim(h, h_start, ocean, w=2):
    """An open tile edge: the outer w cells take the change of the cell just inside them; the sea stays."""
    for k in range(w - 1, -1, -1):
        for a, b in (((k, slice(None)), (k + 1, slice(None))), ((-1 - k, slice(None)), (-2 - k, slice(None))),
                     ((slice(None), k), (slice(None), k + 1)), ((slice(None), -1 - k), (slice(None), -2 - k))):
            new = h_start[a] + (h[b] - h_start[b])
            h[a] = np.where(ocean[a], h_start[a], new)
    h[ocean] = h_start[ocean]


def notch_ripple(h, cells=4.0, sigma_cells=4.0):
    """Take out the 64 m map's diagonal ripple of `cells` cells (256 m at 64 m) with a local Gabor filter, so the result
    at a cell depends only on the ground within about 3 sigma of it (overlapping boxes agree away from their edges).
    For each diagonal direction the ripple is estimated as 2 Re(h * (exp(i k.x) envelope)) / sum(envelope) and
    subtracted; a pure ripple of that wavelength and direction is removed whole, other wavelengths almost untouched."""
    from scipy.signal import fftconvolve
    r = int(np.ceil(3 * sigma_cells))
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1].astype(np.float64)
    env = np.exp(-(xx * xx + yy * yy) / (2 * sigma_cells * sigma_cells))
    k = 2 * np.pi / cells / np.sqrt(2)
    out = np.asarray(h, np.float64).copy()
    hp = np.pad(out, r, mode="reflect")
    for sx, sy in ((1, 1), (1, -1)):
        g = env * np.exp(1j * k * (sx * xx + sy * yy))
        est = np.real(fftconvolve(hp, g[::-1, ::-1], mode="valid")) * 2 / env.sum()
        out -= est
    return out
