"""Shared pieces of the fine-relief study: scale splitting, position-keyed noise, the 8 m slope limits and the
drainage clean-up every candidate ends with."""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi
from skimage.morphology import reconstruction

ROOT = Path(__file__).resolve().parents[2]
CFG = yaml.safe_load((ROOT / "config" / "relief.yaml").read_text())


def seed_of(*parts) -> int:
    """SHA-256 seed from the world seed and names (DECISIONS.md, 16 December: never Python's hash)."""
    world = yaml.safe_load((ROOT / "config" / "planet.yaml").read_text())["run"].get("seed", 0)
    s = "/".join(str(p) for p in (world, *parts))
    return int.from_bytes(hashlib.sha256(s.encode()).digest()[:8], "little")


# ---------------------------------------------------------------- scales

def lowpass_land(h, land, sigma_m, dx):
    """Gaussian low-pass of the land surface alone (normalised convolution), so the coast is not dragged down by the sea
    floor. Sea cells keep their own height."""
    s = sigma_m / dx
    w = ndi.gaussian_filter(land.astype(np.float64), s, mode="nearest")
    v = ndi.gaussian_filter(np.where(land, h, 0.0), s, mode="nearest")
    return np.where(land, v / np.maximum(w, 1e-6), h)


def downslope(h, land, sigma_m, dx):
    """Regional downslope direction (radians, atan2 of east and south components) and gradient of the surface smoothed
    at sigma_m."""
    z = lowpass_land(h, land, sigma_m, dx)
    gy, gx = np.gradient(z, dx)
    return np.arctan2(-gy, -gx), np.hypot(gx, gy)


# ---------------------------------------------------------------- position-keyed noise

def _hash2(ix, iy, salt):
    """Repeatable pseudo-random uint32 per integer lattice point (world-keyed, so tiles that overlap agree)."""
    x = (ix.astype(np.int64) * 374761393 + iy.astype(np.int64) * 668265263 + np.int64(salt & 0x7FFFFFFF) * 2246822519) & 0xFFFFFFFF
    x = (x ^ (x >> 13)) * 1274126177 & 0xFFFFFFFF
    return (x ^ (x >> 16)).astype(np.uint32)


def gradient_noise(X, Y, wl, salt):
    """Perlin-style gradient noise of wavelength wl (m) at world positions X, Y (m), roughly in [-1, 1]."""
    x, y = X / wl, Y / wl
    ix, iy = np.floor(x).astype(np.int64), np.floor(y).astype(np.int64)
    fx, fy = x - ix, y - iy
    def g(dx_, dy_):
        a = _hash2(ix + dx_, iy + dy_, salt).astype(np.float64) / 4294967296.0 * 2 * np.pi
        return np.cos(a) * (fx - dx_) + np.sin(a) * (fy - dy_)
    u, v = fx * fx * fx * (fx * (fx * 6 - 15) + 10), fy * fy * fy * (fy * (fy * 6 - 15) + 10)
    n0 = g(0, 0) * (1 - u) + g(1, 0) * u
    n1 = g(0, 1) * (1 - u) + g(1, 1) * u
    return (n0 * (1 - v) + n1 * v) * 1.41


NOISE_STD = 0.304                                   # standard deviation of gradient_noise, measured over 40 x 22 km


def world_xy(t, shape=None):
    ny, nx = shape or t["h0"].shape
    dx = float(t["dx"])
    X = float(t["x0"]) + (np.arange(nx) + 0.5) * dx
    Y = float(t["z0"]) + (np.arange(ny) + 0.5) * dx
    return np.meshgrid(X, Y)


def fbm(X, Y, wl_max, wl_min, beta, salt, octave=2.0):
    """Sum of noise octaves from wl_max down to wl_min whose power falls as wavelength^beta (spectral slope beta, as the
    metrics measure it). Unit standard deviation."""
    out = np.zeros(X.shape)
    wl, k, var = wl_max, 0, 0.0
    while wl >= wl_min * 0.999:
        amp = wl ** ((beta - 2) / 2)            # 2-D power ~ k^-beta: amplitude per octave ~ wl^((beta-2)/2)
        out += amp * gradient_noise(X, Y, wl, salt + 7919 * k)
        var += amp * amp
        wl /= octave
        k += 1
    # scaled by the noise's own expected spread, never by the window's: the same place gives the same value in any tile
    return out / (NOISE_STD * np.sqrt(var))


# ---------------------------------------------------------------- 8 m slope limits

def unit_names(t):
    names = [str(n) for n in t["unit_names"]] if t["unit_names"].size else None
    if names is None:
        from sim.tectonics import load_config
        names = list(load_config()["rock"]["units"])
    return names


def slope_limit_8m(t, salt="sc8"):
    """Failure slope (tan) at 8 m: an angle per rock unit (config/relief.yaml, sc8_deg), varied cell by cell with
    position-keyed noise of 30 to 240 m (sc8_noise) so that failed faces are not planed into flat facets."""
    names = unit_names(t)
    deg = np.array([CFG["sc8_deg"].get(n, CFG["sc8_deg"]["default"]) for n in names], float)
    Sc = np.tan(np.radians(deg))[t["units"]]
    X, Y = world_xy(t)
    nz = fbm(X, Y, 240.0, 30.0, 3.0, seed_of("relief", salt) & 0x7FFFFFFF)
    return (Sc * (1 + CFG["sc8_noise"] * nz)).astype(np.float32)


# ---------------------------------------------------------------- drainage

def fill(z, outlet):
    """Depression filling (morphological reconstruction): the lowest surface at or above z that drains to an outlet."""
    seed = np.where(outlet, z, z.max() + 1)
    return reconstruction(seed, z, method="erosion")


_PF = None


def pflood(z, outlet, dx, eps=1e-4):
    """Priority-flood + epsilon (studies/relief/pflood.c, compiled on first use): filled heights in which every cell drains
    strictly downhill to an outlet."""
    global _PF
    import ctypes
    import subprocess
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


def clean_drainage(h, ocean, dx, lake_depth=CFG["lake_min_depth_m"], lake_area=CFG["lake_min_area_m2"]):
    """Every stream runs downhill to the sea, a lake or the tile edge. Closed hollows shallower than lake_depth or smaller
    than lake_area are filled, with a rise of 0.1 mm per metre so water crosses them downhill (a few metres of fill in a
    pit a real elevation model would also show); deeper, larger ones stay as lakes whose surface spills at the outlet.
    Returns the new ground, the water surface (lakes flat), and a lake mask."""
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
    # lakes are outlets of their own (water reaching a lake has arrived); everything else drains strictly downhill
    zl = np.where(lake, zf, z)
    g = pflood(zl, out | lake, dx)
    g = np.where(ocean, np.minimum(h, 0.0), np.where(lake, h, g))
    surf = np.where(lake, zf, g)
    return g, surf, lake


def pits(z, ocean, lake=None):
    """Cells of land with no lower neighbour among their eight (closed hollows), outside lakes."""
    zp = np.pad(z, 1, mode="edge")
    low = np.ones(z.shape, bool)
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            if dy or dx:
                low &= zp[1 + dy:1 + dy + z.shape[0], 1 + dx:1 + dx + z.shape[1]] >= z
    m = low & ~ocean
    m[0], m[-1], m[:, 0], m[:, -1] = False, False, False, False
    if lake is not None:
        m &= ~ndi.binary_dilation(lake, np.ones((3, 3)))
    return m
