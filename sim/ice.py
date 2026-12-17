"""The ice age: turn river-cut mountains into glaciated ones.

    from sim.ice import carve, Params
    out = carve(h, rain, temp, dx, Params(), erod=None, sed=None, origin=(x0, z0))

What it does, in nature's order:
1. Climate. The ice-age air is `cool_c` colder. The equilibrium line (where a glacier neither grows nor shrinks) sits
   where the summer warmth matches the snowfall, after Ohmura et al. (1992): wet coasts get a low line, dry lee
   sides a high one. Snow builds up above the line and ice melts below it.
2. Ice. Ice is routed down its own surface like water and summed into a flux (Hergarten 2021). Each glacier is
   given a width that grows as flux^0.3, and a thickness from the shallow-ice flux law with sliding. Ice that
   reaches deep water calves where it would float, plus 50 m (Van der Veen 1996). Climate is held at glacial
   maximum and the ice is re-solved every `update_yr` years as the bed changes.
3. Erosion. Rate = K (flux)^0.47 x slope (Hergarten 2021; Deal and Prasicek 2021 give the same form). The flux is
   spread over the whole glacier width (Hergarten's swath), so a valley-wide strip erodes and the walls retreat
   behind a flat floor: the U shape. Erosion follows the ice-surface slope, so the bed can sink below its outlet
   (overdeepened basins, fjords), until the bed climbs out more steeply than the supercooling limit allows (Alley
   et al. 1998). Ice near flotation presses lightly on its bed and barely erodes (Hallet 1979), so fjords shallow
   to sills at their mouths. Small glaciers peak in flux near the equilibrium line and cut cirques there.
   Erodibility varies with fracture density over a few hundred metres (Cordonnier et al. 2023), which gives the
   rock basins of ice-scoured lowland.
4. Debris. Eroded rock rides the ice and is dropped where the ice melts or calves: end moraines, till sheets, and
   moraine banks at fjord mouths. The climate then steps back in `stages`, leaving recessional moraines.
5. After the ice. Over-steep walls fail back to the rock's angle (aretes and horns are what is left between
   cirques). Till on ice-covered lowland is streamlined along the ice flow into drumlins. Hollows that hold water
   become lakes; troughs below sea level become fjords.

Everything is deterministic. Random fields are keyed on world position, so neighbouring crops agree.
Units: metres, years, deg C. Sea level is 0 m in the input and the output.
"""

from __future__ import annotations

import ctypes
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

_HERE = Path(__file__).resolve().parent
_LIB = None
RHO_I, RHO_W, G = 917.0, 1028.0, 9.81
SEC_YR = 3.156e7


def _lib():
    """Compile ice.c on first use, and again whenever it changes."""
    global _LIB
    if _LIB is None:
        src, so = _HERE / "ice.c", _HERE / "_ice.so"
        if not so.exists() or so.stat().st_mtime < src.stat().st_mtime:
            subprocess.run(["gcc", "-O3", "-march=native", "-shared", "-fPIC", "-o", str(so), str(src), "-lm"], check=True)
        lib = ctypes.CDLL(str(so))
        p = np.ctypeslib.ndpointer
        f64, f32, i32, u8 = (p(t, flags="C") for t in (np.float64, np.float32, np.int32, np.uint8))
        I, D = ctypes.c_int, ctypes.c_double
        lib.ice_route.argtypes = [f64, f64, i32, i32, f32, I, I, D, D]
        lib.ice_mfd.argtypes = [i32, i32, f64, f64, f64, f64, f64, f64, u8, I, I, D] + [D] * 6
        lib.ice_balance.argtypes = [i32, i32, f64, u8, f64, f64, I, D, D, D, D]
        lib.ice_spread.argtypes = [f64, f64, f64, f64, f64, f64, u8, f64, f64, f64, i32, I, I, D, D, D]
        lib.ice_erode.argtypes = [f64, f64, f64, f64, f64, f64, f64, f64, f64, u8, I, I, D, D] + [D] * 8 + [ctypes.POINTER(I)]
        lib.ice_lip.argtypes = [i32, i32, f32, f64, f64, f64, I]
        lib.ice_pathslope.argtypes = [i32, f32, f64, f64, f64, I, D, D, D]
        lib.ice_debris.argtypes = [i32, i32, f64, f64, u8, f64, f64, I, D]
        lib.ice_relax.argtypes = [f64, f64, i32, u8, I, I, D]
        for f in (lib.ice_route, lib.ice_pathslope, lib.ice_lip, lib.ice_mfd, lib.ice_balance, lib.ice_spread, lib.ice_erode, lib.ice_debris, lib.ice_relax):
            f.restype = None
        _LIB = lib
    return _LIB


@dataclass
class Params:
    # climate at glacial maximum
    cool_c: float = 8.0                 # how much colder the ice-age air is than today, deg C
    precip_share: float = 0.85          # ice-age snowfall as a share of today's rain (colder air holds less water)
    summer_warmer_c: float = 6.0        # summer mean minus annual mean, deg C (maritime about 5-7, continental 10+)
    lapse: float = 0.006                # cooling with height, deg C per m (the same as the planet's climate)
    mb_gradient: float = 0.008          # mass balance gained per m above the equilibrium line, m ice / yr / m
    acc_share: float = 1.0              # the most snow a year can add, as a share of the ice-age snowfall
    melt_max: float = 12.0              # the most ice a year can melt at low ground, m/yr
    sea_glacial: float = -120.0         # sea level at glacial maximum, m
    # how long, and the retreat: (share of cool_c, share of years, sea level) for each stillstand
    years: float = 120e3                # time spent at or near glacial maximum, summed over the ice ages, yr
    stages: tuple = ((1.0, 0.80, -120.0), (0.85, 0.12, -90.0), (0.7, 0.08, -60.0))
    update_yr: float = 2500.0           # the ice is re-solved this often as the bed changes, yr
    spinup: int = 6                     # ice solves before erosion starts, so the first ice is near steady
    # ice flow
    width_ref_m: float = 1500.0         # glacier width at the reference flux (Hergarten 2021: width ~ flux^0.3)
    flux_ref: float = 1e8               # the reference ice flux, m3/yr (a large valley glacier)
    width_exp: float = 0.3              # how glacier width grows with flux
    mfd_p: float = 1.1                  # how strongly ice follows the steepest way when it spreads (Quinn et al. 1991)
    glen_a: float = 2.4e-24             # ice softness, Pa^-3 s^-1 (temperate ice, Cuffey and Paterson 2010)
    slide_100kpa: float = 100.0         # sliding speed under 100 kPa of basal drag, m/yr (temperate, wet-based ice)
    slope_min: float = 0.004            # the flattest ice surface used when inverting for thickness
    slope_max: float = 0.8              # the steepest ice surface (an icefall)
    flux_smooth_m: float = 130.0        # ice flux per unit width is averaged over this distance (removes one-cell spikes)
    surface_smooth_m: float = 500.0     # ice-surface slopes are averaged over this distance downstream (longitudinal stress)
    calve_extra_m: float = 50.0         # ice calves where it is less than this much thicker than flotation (Van der Veen 1996)
    # erosion
    k: float = 0.08                     # glacial erosion rate at the reference flux per unit width on a slope of 1, m/yr
    q_ref: float = 1e5                  # the reference ice flux per unit width, m2/yr (300 m of ice moving 330 m/yr)
    m: float = 0.667                    # exponent of flux per unit width in the erosion law (Hergarten 2021, psi = 3)
    wall: float = 4.0                   # valley walls erode faster than the floor by 1 + wall x their slope (Harbor 1992)
    supercool: float = 1.5              # a bed may climb out of a basin at most this times the ice-surface slope (Alley et al. 1998)
    till_erod: float = 4.0              # till and loose sediment erode this many times faster than reference rock
    joint_amp: float = 0.6              # spread of rock strength from fracture density, as a log factor (0 = uniform)
    joint_km: float = 0.9               # the size of strong and weak patches of rock, km
    cfl: float = 0.5                    # erosion substep safety factor
    # debris and after the ice
    till_share: float = 0.25            # share of eroded rock left on land as till and moraine; meltwater takes the rest
    marine_till_share: float = 0.25     # share left at a calving front as a moraine bank; the rest goes out to sea
    fan_m: float = 400.0                # how far a calving front's debris spreads, m (spread of a Gaussian)
    moraine_max_m: float = 60.0         # the thickest till or moraine left in one place, m
    fail_deg: float = 52.0              # rock walls freed of ice fail back to this angle at 64 m cells
    drumlin_m: float = 10.0             # height of streamlined till ridges on ice-covered soft lowland, m
    drumlin_len_m: float = 700.0        # their length along the ice flow, m
    drumlin_width_m: float = 220.0      # their width, m
    soft_till_m: float = 2.0            # till thicker than this, or rock with erodibility above soft_erod, counts as soft ground
    soft_erod: float = 2.0
    lowland_slope: float = 0.12         # drumlins only on ground gentler than this (rise over run)
    lake_min_m: float = 2.0             # hollows deeper than this after the ice hold lakes
    fjord_cut_m: float = 30.0           # sea that ice deepened by more than this is fjord or sound
    seed: int = 20261215                # key for the random fields (with world position)


# ---------------------------------------------------------------- random fields keyed on world position

def _hash(ix, iy, salt):
    x = (ix.astype(np.int64).view(np.uint64) * np.uint64(0x9E3779B97F4A7C15)) ^ (iy.astype(np.int64).view(np.uint64) * np.uint64(0xC2B2AE3D27D4EB4F))
    x ^= np.uint64(salt & 0xFFFFFFFFFFFFFFFF)
    x ^= x >> np.uint64(31)
    x *= np.uint64(0xBF58476D1CE4E5B9)
    x ^= x >> np.uint64(29)
    return (x >> np.uint64(11)).astype(np.float64) / float(1 << 53)


def _value_noise(shape, origin_cells, cell_size, salt, octaves=3):
    """Smooth noise of zero mean and unit-ish spread, with features about `cell_size` cells across."""
    r0, c0 = origin_cells
    rows = np.arange(shape[0], dtype=np.float64) + r0
    cols = np.arange(shape[1], dtype=np.float64) + c0
    out, amp, tot = np.zeros(shape), 1.0, 0.0
    for o in range(octaves):
        L = cell_size / 2 ** o
        gy, gx = rows / L, cols / L
        iy, ix = np.floor(gy).astype(np.int64), np.floor(gx).astype(np.int64)
        fy, fx = gy - iy, gx - ix
        sy, sx = fy * fy * (3 - 2 * fy), fx * fx * (3 - 2 * fx)
        IY, IX = np.meshgrid(iy, ix, indexing="ij")
        SY, SX = np.meshgrid(sy, sx, indexing="ij")
        s = salt * 1000003 + o
        v00, v01, v10, v11 = (_hash(IX + a, IY + b, s) for b, a in ((0, 0), (0, 1), (1, 0), (1, 1)))
        v = (v00 * (1 - SX) + v01 * SX) * (1 - SY) + (v10 * (1 - SX) + v11 * SX) * SY
        out += amp * (v - 0.5)
        tot += amp
        amp *= 0.5
    return out / tot * 3.4                     # about unit standard deviation


def _white(shape, origin_cells, salt):
    r0, c0 = origin_cells
    IY, IX = np.meshgrid(np.arange(shape[0], dtype=np.int64) + int(r0), np.arange(shape[1], dtype=np.int64) + int(c0), indexing="ij")
    return _hash(IX, IY, salt) - 0.5


# ---------------------------------------------------------------- pieces

def ela_field(h0, rain, temp, par: Params, cool):
    """Height of the equilibrium line in each column, m. Ohmura et al. (1992): P = 645 + 296 T + 9 T^2 (mm, summer deg C)."""
    p = np.maximum(rain * par.precip_share * 1000.0, 50.0)
    t_summer = (-296.0 + np.sqrt(296.0 ** 2 - 36.0 * (645.0 - p))) / 18.0
    t_annual = t_summer - par.summer_warmer_c
    return h0 + (temp - cool - t_annual) / par.lapse


def mass_balance(zs, ela, rain, par: Params):
    m = par.mb_gradient * (zs - ela)
    return np.clip(m, -par.melt_max, par.acc_share * par.precip_share * rain)


def marine_mask(z, sea):
    below = z < sea
    lab, n = ndi.label(below)
    if n == 0:
        return np.zeros(z.shape, np.uint8)
    edge = np.unique(np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]])
    edge = edge[edge > 0]
    return np.isin(lab, edge).astype(np.uint8)


def route(s, dx, eps=1e-6):
    ny, nx = s.shape
    sf = np.empty_like(s)
    recv, order = np.empty(s.shape, np.int32), np.empty(s.size, np.int32)
    dist = np.empty(s.shape, np.float32)
    _lib().ice_route(np.ascontiguousarray(s, np.float64), sf, recv, order, dist, nx, ny, float(dx), float(eps))
    return sf, recv, order, dist


def surface_slope(sf, H, recv, dist, dx, par: Params):
    """Slope along the ice flow path (for thickness and erosion), and the smoothed surface gradient (for flow direction)."""
    S = np.empty_like(sf)
    _lib().ice_pathslope(recv, dist, sf, np.ascontiguousarray(H, np.float64), S, sf.size, max(par.surface_smooth_m, dx), par.slope_min, par.slope_max)
    g = ndi.gaussian_filter(sf, 1000.0 / dx)
    gy, gx = np.gradient(g, dx)
    return S, gx, gy


def smooth_surface(z, H, dx, par: Params):
    """Ice thickness under a surface smoothed over `surface_smooth_m`: ice smooths out bed bumps shorter than a few
    thicknesses, so its surface lies nearly flat across a valley and the whole valley floor is under thick ice."""
    ice_ = (H > 0.5).astype(np.float64)
    sig = max(par.surface_smooth_m / dx / 2.0, 0.7)
    wsum = ndi.gaussian_filter(ice_, sig)
    s = ndi.gaussian_filter((z + H) * ice_, sig) / np.maximum(wsum, 1e-9)
    return np.where((ice_ > 0) | (wsum > 0.5), np.maximum(s - z, 0.0), 0.0) * (wsum > 0.2)


def streamlines(shape, origin_cells, gx, gy, dx, par: Params, salt):
    """Line-integral convolution of noise along the ice flow: streaks as long as drumlins, as wide as drumlins."""
    n = _white(shape, origin_cells, salt)
    n = ndi.gaussian_filter(n, max(par.drumlin_width_m / dx / 2.355, 0.6))
    mag = np.hypot(gx, gy) + 1e-12
    ux, uy = -gx / mag, -gy / mag
    half = max(1, int(round(par.drumlin_len_m / dx / 2)))
    rr, cc = np.mgrid[:shape[0], :shape[1]].astype(np.float64)
    acc = np.zeros(shape)
    wsum = 0.0
    for t in range(-half, half + 1):
        w = np.cos(0.5 * np.pi * t / (half + 1)) ** 2           # tapered ends: drumlins are blunt-nosed ovals
        acc += w * ndi.map_coordinates(n, [rr + t * uy, cc + t * ux], order=1, mode="nearest")
        wsum += w
    acc /= wsum
    return acc / (acc.std() + 1e-12)


# ---------------------------------------------------------------- the ice age

def carve(h, rain, temp, dx, par: Params = Params(), erod=None, sed=None, origin=(0.0, 0.0), log=None, probe=None):
    """Glaciate a height raster. Returns a dict of rasters (see the module docstring) and run statistics.

    h      height, m (sea level 0, sea floor negative); rows run south, columns east
    rain   today's precipitation, m/yr;  temp  today's annual mean temperature at h, deg C
    erod   rock erodibility relative to hard basement (optional, default 1)
    sed    loose sediment thickness on top of rock, m (optional): it erodes as till
    origin (x0, z0) of the grid in world metres, so random fields match across crops
    """
    t0 = time.time()
    lib = _lib()
    h0 = np.asarray(h, np.float64)
    ny, nx = h0.shape
    N = h0.size
    rain = np.asarray(rain, np.float64)
    temp = np.asarray(temp, np.float64)
    T = np.zeros_like(h0) if sed is None else np.clip(np.asarray(sed, np.float64), 0, None).copy()
    b = h0 - T
    ocells = (float(origin[1]) / dx, float(origin[0]) / dx)
    e0 = np.ones_like(h0) if erod is None else np.asarray(erod, np.float64)
    erod_f = np.ascontiguousarray(e0 * np.exp(par.joint_amp * _value_noise(h0.shape, ocells, par.joint_km * 1000 / dx, par.seed + 11)))

    rg = RHO_I * G
    Ad = 2.0 * par.glen_a * SEC_YR / 5.0
    As = par.slide_100kpa / 1e15
    fratio = RHO_W / RHO_I
    cell = dx * dx

    rim = np.zeros(h0.shape, bool)
    rim[:3], rim[-3:], rim[:, :3], rim[:, -3:] = True, True, True, True
    ice_max = np.zeros_like(h0)
    flux_max = np.zeros_like(h0)
    cover_years = np.zeros_like(h0)
    H_s = np.zeros_like(h0)
    gx_lgm = gy_lgm = None
    Q = np.zeros_like(h0); Qm = np.zeros_like(h0); Hc = np.zeros_like(h0); W = np.zeros_like(h0); calve = np.zeros(h0.shape, np.uint8)
    Qext, sext, Sext = np.zeros_like(h0), np.zeros_like(h0), np.zeros_like(h0)
    src = np.full(h0.shape, -1, np.int32)
    nsub = ctypes.c_int(0)
    stats = dict(updates=0, substeps=0)
    ela_stage = []

    for si, (share_cool, share_years, sea) in enumerate(par.stages):
        cool = par.cool_c * share_cool
        ela = ela_field(h0, rain, temp, par, cool)
        ela_stage.append(ela)
        n_up = max(1, int(round(par.years * share_years / par.update_yr)))
        dt = par.years * share_years / n_up
        for k in range(-(par.spinup if si == 0 else 2), n_up):
            z = b + T
            s = z + H_s
            sf, recv, order, dist = route(s, dx)
            S, gx, gy = surface_slope(sf, H_s, recv, dist, dx, par)
            M = mass_balance(sf, ela, rain, par)
            marine = marine_mask(z, sea)
            depth = np.where(marine > 0, sea - z, 0.0)
            lib.ice_mfd(order, recv, sf, M, S, depth, Qm, Hc, calve, nx, ny, float(dx), par.mfd_p, rg, Ad, As, fratio, par.calve_extra_m)
            lib.ice_balance(order, recv, M, calve, Q, W, N, float(dx), par.width_ref_m, par.flux_ref, par.width_exp)
            H_new = smooth_surface(z, Hc, dx, par)
            qe = np.ascontiguousarray(ndi.gaussian_filter(np.maximum(Qm, 0) / dx, par.flux_smooth_m / dx))
            lib.ice_spread(Q, qe, W, z + H_new, S, z, calve, Qext, sext, Sext, src, nx, ny, float(dx), par.q_ref, par.m)
            covered = src >= 0
            H_s = H_new if k < 0 else 0.5 * (H_s + H_new)          # relax towards the new ice, for stability
            if k < 0:
                continue
            # each cell erodes with its own ice slope, taken as the gentler of the path slope and the surface
            # gradient over 1 km, so a hole cannot steepen the ice above it and dig itself deeper
            Sext = np.ascontiguousarray(np.where(src >= 0, np.maximum(np.minimum(S, np.hypot(gx, gy)), par.slope_min), 0.0))
            Qext[rim] = 0.0                                                 # the crop edge is a fixed base level
            V = np.zeros_like(h0)
            zf, brecv, border, bdist = route(z, dx, eps=0.0)
            Ld = np.zeros_like(h0)
            lib.ice_lip(border, brecv, bdist, np.ascontiguousarray(z), zf, Ld, N)
            lib.ice_erode(b, T, V, Qext, sext, Sext, zf, Ld, erod_f, marine, nx, ny, float(dx), float(dt),
                          par.k, par.wall, float(sea), fratio, par.supercool, par.till_erod, par.cfl, 0.0, ctypes.byref(nsub))
            stats["updates"] += 1
            if probe:
                probe(locals())
            stats["substeps"] += nsub.value
            # rock eroded by a swath wall travels with the glacier that cut it
            wall = covered & (Q <= 0) & (V > 0)
            if wall.any():
                np.add.at(V.ravel(), src[wall], V[wall])
                V[wall] = 0
            dep = np.zeros_like(h0)
            lib.ice_debris(order, recv, Q, M, calve, V, dep, N, float(dx))
            wet = (calve > 0) | (marine > 0)                         # at a calving front debris spreads out as a fan
            add = ndi.gaussian_filter(par.till_share * np.where(wet, 0, dep) / cell, 1.0)
            add += ndi.gaussian_filter(par.marine_till_share * np.where(wet, dep, 0) / cell, par.fan_m / dx)
            T += np.clip(add, 0, np.maximum(par.moraine_max_m - T, 0))     # meltwater takes what a moraine cannot hold
            ice_max = np.maximum(ice_max, np.where(covered, np.maximum(sext - z, H_new), H_new))
            flux_max = np.maximum(flux_max, Qm / dx)
            cover_years += covered * dt
            if si == 0:
                gx_lgm, gy_lgm = gx, gy
        if log:
            log(f"stage {si}: cool {cool:.1f} C, sea {sea:.0f} m, ice cover {(H_s > 1).mean():.1%} of the raster, {time.time() - t0:.1f} s")

    glaciated = ice_max > 1.0
    # ---------------- after the ice: drumlins on soft lowland, then rockfall from over-steep walls
    z = b + T
    gys, gxs = np.gradient(z, dx)
    gentle = np.hypot(gxs, gys) < par.lowland_slope
    soft = (T > par.soft_till_m) | (e0 > par.soft_erod)
    wd = (glaciated & gentle & soft & (z > par.sea_glacial)).astype(np.float64)
    wd = ndi.gaussian_filter(wd, 2.0)
    drum = np.zeros_like(h0)
    if par.drumlin_m > 0 and wd.max() > 0 and gx_lgm is not None:
        fx = ndi.gaussian_filter(gx_lgm, 1000 / dx)
        fy = ndi.gaussian_filter(gy_lgm, 1000 / dx)
        st = streamlines(h0.shape, ocells, fx, fy, dx, par, par.seed + 23)
        drum = par.drumlin_m * np.clip(st - 0.4, 0, None) / 1.2 * wd
        T += drum
    z = b + T
    near_ice = ndi.binary_dilation(glaciated, iterations=2).astype(np.uint8)
    Sc = np.full(N, np.tan(np.radians(par.fail_deg))) * np.clip(e0.ravel(), 0.3, 3.0) ** -0.25
    asc = np.argsort(z, axis=None, kind="stable").astype(np.int32)
    zr = z.copy()
    lib.ice_relax(zr, Sc, asc, near_ice, nx, ny, float(dx))
    lib.ice_relax(zr, Sc, np.argsort(zr, axis=None, kind="stable").astype(np.int32), near_ice, nx, ny, float(dx))
    fell = z - zr
    T = np.maximum(T - fell, 0)
    b = np.minimum(b, zr)
    z = b + T

    # ---------------- water after the ice
    ocean = marine_mask(z, 0.0) > 0
    sf, _, _, _ = route(np.where(ocean, 0.0, z), dx, eps=0.0)
    lakes = ~ocean & (sf - z > par.lake_min_m)
    cut = h0 - b
    fjords = ocean & (cut > par.fjord_cut_m) & glaciated
    stats.update(seconds=time.time() - t0, cells=N)
    return dict(h=z.astype(np.float32), bed=b.astype(np.float32), till=T.astype(np.float32), ice_max=ice_max.astype(np.float32),
                flux_max=flux_max.astype(np.float32), ice_years=cover_years.astype(np.float32), lakes=lakes, fjords=fjords,
                lake_level=np.where(lakes, sf, np.nan).astype(np.float32), drumlins=drum.astype(np.float32),
                ela=ela_stage[0].astype(np.float32), ocean=ocean, stats=stats)
