"""Ice forms at 8 m on top of the 64 m ice-carved ground (PROPOSAL, M3 iteration 6, North).

Nick's ruling of 19 December: on North keep the 64 m ice-carved ground and add ice forms on top. The 64 m map already
holds the big shapes the ice ages cut (troughs, fjords, the plateau, lake basins) and the ice record (`ice_max`,
`ice_limit`, `ice_till`, `ice_fjord`). Cells of 64 m cannot hold what makes glaciated ground read as glaciated at walking
distance: the sharp break between a trough's flat floor and its walls, cirque bowls with tarns, the knobs and rock-basin
lakes of a scoured plateau, the step at a hanging valley's lip, moraine ridges where the ice stopped. Each is laid here
where the 64 m ice record says the process acted, at the sizes real ground shows, every random draw keyed on world position
so overlapping tiles agree.

    python3 -m sim.iceforms north_fjords                 # a tile named under iceforms.tiles in config/iceforms.yaml
    python3 -m sim.iceforms -80,-64,-70,-54 mybox        # any box, x0,x1,y0,y1 world km
    -> out/iceforms/L1_<name>.npz (+ .json): the L1 keys of sim/region.py, plus each form's mask and the base ground

In nature's order (each step reads only the ones before it):
1. base      the 64 m ground cubic-upsampled on exact world registration, the ice record, rock at 8 m, climate
2. troughs   valley floors under thick fast ice flattened, walls steepened above a sharp toe (U cross-sections)
3. fjords    an over-deepened basin behind a shallow sill at each ice-cut inlet's mouth
4. cirques   armchair hollows at valley heads near the ice-age snowline, facing away from the sun and wind; tarns where
             the floor dips behind a rock lip; aretes and horns are what the bowls leave between them
5. hanging   tributary valleys left high where they meet a trunk trough: a lip and a step, which holds a fall
6. scour     knock-and-lochan on gentle scoured rock: joint-guided knobs and rock basins, roches moutonnees smooth on the
             side the ice came from and plucked on the lee side
7. deposits  end and side moraines at the ice limit, hummocky till, outwash below the moraines with kettle ponds
8. water     lakes in every closed hollow deep enough to hold one; every other hollow filled so water runs downhill

Today's snow and ice are sim/snow.py. Everything here is a proposal until Nick confirms it.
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
from skimage.morphology import reconstruction

ROOT = Path(__file__).resolve().parent.parent
CONFIG = ROOT / "config" / "iceforms.yaml"
OUT = ROOT / "out" / "iceforms"


def load_cfg(path: Path = CONFIG) -> dict:
    return yaml.safe_load(Path(path).read_text())


def peak_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6


# ---------------------------------------------------------------- position-keyed noise

def _hash(ix, iy, salt):
    x = (ix.astype(np.int64).view(np.uint64) * np.uint64(0x9E3779B97F4A7C15)) ^ (iy.astype(np.int64).view(np.uint64) * np.uint64(0xC2B2AE3D27D4EB4F))
    x ^= np.uint64(salt & 0xFFFFFFFFFFFFFFFF)
    x ^= x >> np.uint64(31)
    x *= np.uint64(0xBF58476D1CE4E5B9)
    x ^= x >> np.uint64(29)
    return (x >> np.uint64(11)).astype(np.float64) / float(1 << 53)


def noise(X, Y, wl, salt, octaves=1, gain=0.5):
    """Value noise of about unit spread with features `wl` metres across, read at world positions X, Y (m)."""
    out = np.zeros(X.shape)
    amp, tot = 1.0, 0.0
    for o in range(octaves):
        L = wl / 2 ** o
        gx, gy = X / L, Y / L
        ix, iy = np.floor(gx).astype(np.int64), np.floor(gy).astype(np.int64)
        fx, fy = gx - ix, gy - iy
        sx, sy = fx * fx * (3 - 2 * fx), fy * fy * (3 - 2 * fy)
        s = salt * 1000003 + o
        v00, v10, v01, v11 = (_hash(ix + a, iy + b, s) for a, b in ((0, 0), (1, 0), (0, 1), (1, 1)))
        out += amp * ((v00 * (1 - sx) + v10 * sx) * (1 - sy) + (v01 * (1 - sx) + v11 * sx) * sy - 0.5)
        tot += amp
        amp *= gain
    return out / tot * 3.4


def white(X, Y, dx, salt):
    return _hash(np.floor(X / dx).astype(np.int64), np.floor(Y / dx).astype(np.int64), salt)


# ---------------------------------------------------------------- helpers

def smooth01(t):
    t = np.clip(t, 0.0, 1.0)
    return t * t * (3 - 2 * t)


def fill(z, outlet):
    seed = np.where(outlet, z, z.max() + 1)
    return reconstruction(seed, z, method="erosion")


def slope_deg(h, dx):
    gy, gx = np.gradient(h, dx)
    return np.degrees(np.arctan(np.hypot(gx, gy)))


# ---------------------------------------------------------------- 1. the base

_NOTCH = {}


def notch64(h, D, c):
    """The 64 m map's diagonal ripple (4 cells of 64 m, from the first build stage's 256 m cells carried through the
    refinements), taken out by a narrow notch: wavelengths wl_m, wave vectors within width_deg of the two diagonals,
    amplitude times `keep`, tapered at the edges. On the whole map, so every tile reads the same ground."""
    key = (id(h), D, tuple(c["wl_m"]), c["width_deg"], c["keep"])
    if key in _NOTCH:
        return _NOTCH[key]
    ny, nx = h.shape
    F = np.fft.rfft2(h)
    ky = np.fft.fftfreq(ny, D)[:, None]
    kx = np.fft.rfftfreq(nx, D)[None, :]
    K = np.hypot(kx, ky) + 1e-12
    ang = np.degrees(np.arctan2(ky, kx)) % 180.0
    lo, hi = 1.0 / c["wl_m"][1], 1.0 / c["wl_m"][0]
    taper = lambda x, w: np.clip(x / w, 0, 1)
    rad = taper(K - lo * 0.9, lo * 0.1) * taper(hi * 1.1 - K, hi * 0.1)
    dang = np.minimum(np.abs(ang - 45.0), np.abs(ang - 135.0))
    angw = np.clip((c["width_deg"] + 5 - dang) / 10.0, 0, 1)
    g = 1 - (1 - c["keep"]) * rad * angw
    out = np.fft.irfft2(F * g, s=h.shape)
    _NOTCH.clear()
    _NOTCH[key] = out
    return out


def destreak64(h, D, c):
    """Diagonal streaks of the 64 m map (150 to 700 m apart, running neither down the fall line nor along the contour,
    which real slopes do not show) damped where they are strongly one-directional. The band between two Gaussians is
    the streaks' scale; its local orientation and coherence come from the structure tensor; the damping is
    coherence x sin^2(2 x the angle between streak and fall line), so gullies down the fall line and benches along the
    contour are left alone. On the whole map, so every tile reads the same ground."""
    key = ("destreak", id(h), D, tuple(c["band_m"]), c["gain"])
    if key in _NOTCH:
        return _NOTCH[key]
    s1, s2 = c["band_m"][0] / D / 2.0, c["band_m"][1] / D / 2.0
    b = ndi.gaussian_filter(h, s1) - ndi.gaussian_filter(h, s2)
    by, bx = np.gradient(b)
    w = c["window_m"] / D / 2.0
    jxx, jyy, jxy = ndi.gaussian_filter(bx * bx, w), ndi.gaussian_filter(by * by, w), ndi.gaussian_filter(bx * by, w)
    tr = jxx + jyy + 1e-9
    coh = np.sqrt((jxx - jyy) ** 2 + 4 * jxy ** 2) / tr               # 0 isotropic, 1 one direction
    theta = 0.5 * np.arctan2(2 * jxy, jxx - jyy)                       # direction of strongest change (across the streaks)
    hs = ndi.gaussian_filter(h, c["fall_m"] / D / 2.0)
    gy, gx = np.gradient(hs)
    phi = np.arctan2(gy, gx)                                           # fall line (up or down: sin^2 2x ignores the sign)
    diag = np.sin(2 * (theta - phi)) ** 2
    sl = np.hypot(gx, gy) / D
    on_slope = np.clip(sl / 0.05, 0, 1)                                # on flat ground the fall line means nothing
    damp = np.clip(c["gain"] * coh * diag * on_slope, 0, c["max_damp"])
    out = h - np.clip(damp * b, -c["max_m"], c["max_m"])                # streaks are metres high; ridges are not touched
    _NOTCH.clear()
    _NOTCH[key] = out
    return out


def cut(box_km, cfg, l0=None, halo_km=None):
    """The 64 m whole-map ground on an 8 m raster of the box plus a halo: exact world registration (the centre of 8 m cell
    j lies at 64 m index (j + 0.5) / 8 - 0.5), cubic for height, linear for fields, nearest for masks."""
    from sim.tectonics import World
    l0 = Path(l0 or os.environ.get("VANDIR_L0", ROOT / "out" / "planet" / "L0_64.npz"))
    halo = float(cfg["halo_km"] if halo_km is None else halo_km)
    d = np.load(l0)
    D, dx = int(d["dx"]), int(cfg["dx"])
    gx0, gz0 = int(d["x0"]), int(d["z0"])
    # the halo shrinks where the map's frame is nearer than it (the frame's edge is deep sea)
    fx0, fz0 = gx0 / 1e3, gz0 / 1e3
    fx1, fz1 = (gx0 + d["h"].shape[1] * D) / 1e3, (gz0 + d["h"].shape[0] * D) / 1e3
    x0, x1 = max(box_km[0] - halo, fx0), min(box_km[1] + halo, fx1)
    y0, y1 = max(box_km[2] - halo, fz0), min(box_km[3] + halo, fz1)
    c0, c1 = int(round((x0 * 1e3 - gx0) / D)), int(round((x1 * 1e3 - gx0) / D))
    r0, r1 = int(round((y0 * 1e3 - gz0) / D)), int(round((y1 * 1e3 - gz0) / D))
    X0, Z0 = gx0 + c0 * D, gz0 + r0 * D
    pad = 6
    win = np.ix_(np.clip(np.arange(r0 - pad, r1 + pad), 0, d["h"].shape[0] - 1), np.clip(np.arange(c0 - pad, c1 + pad), 0, d["h"].shape[1] - 1))
    f = D // dx
    ny, nx = (r1 - r0) * f, (c1 - c0) * f
    rr = pad + (np.arange(ny) + 0.5) / f - 0.5
    cc = pad + (np.arange(nx) + 0.5) / f - 0.5
    RR, CC = np.meshgrid(rr, cc, indexing="ij")
    up = lambda a, o=1: ndi.map_coordinates(np.asarray(a[win], np.float64), [RR, CC], order=o, mode="nearest")
    t = dict(dx=dx, x0=float(X0), z0=float(Z0), box=np.array(box_km, float), halo_km=halo, D=D)
    t["inner"] = (slice(int(round((box_km[2] * 1e3 - Z0) / dx)), int(round((box_km[3] * 1e3 - Z0) / dx))),
                  slice(int(round((box_km[0] * 1e3 - X0) / dx)), int(round((box_km[1] * 1e3 - X0) / dx))))
    h_src = np.asarray(d["h"], np.float64)
    if (cfg.get("notch") or {}).get("enabled", False):
        h_src = notch64(h_src, D, cfg["notch"])
    if (cfg.get("destreak") or {}).get("enabled", False):
        h_src = destreak64(h_src, D, cfg["destreak"])
    t["h64_raw"] = up(d["h"], 3)
    t["h64"] = up(h_src, 3)
    t["sed"] = np.clip(up(d["sed"]), 0, None)
    t["surf64"] = up(d["surf"])
    for k in ("rain", "temp", "runoff"):
        t[k] = up(d[k])
    t["q64"] = np.clip(up(d["q"]), 0, None)
    t["ice_max"] = np.clip(up(d["ice_max"]), 0, None)
    # Fields smoothed over kilometres are smoothed once on the whole 64 m map, so every tile reads the same values (a
    # tile's own smoothing reaches past its halo and made neighbours disagree): the ice surface at glacial maximum,
    # for the flow direction, and the upland level beside each trough.
    # cubic: linear interpolation of these smooth fields steps their slopes at every 64 m cell edge, which printed a
    # faint grid of squares through the remap and the knob frames
    t["ice_surf_s"] = up(ndi.gaussian_filter(np.asarray(d["h"], np.float64) + d["ice_max"], cfg.get("flow_smooth_m", 1500.0) / D), 3)
    um = float((cfg.get("troughs") or {}).get("upland_m", 2000.0))
    w64 = np.where(d["riv_lake"], d["surf"], np.where(d["ocean"], 0.0, d["h"])).astype(np.float64)
    t["upland"] = up(ndi.gaussian_filter(ndi.grey_dilation(w64, size=(int(um / D) | 1,) * 2), um / 2 / D), 3)
    del w64
    t["ice_till"] = np.clip(up(d["ice_till"]), 0, None)
    t["ice_limit64"] = up(d["ice_limit"].astype(np.float32), 0) > 0.5
    t["ice_fjord"] = up(d["ice_fjord"].astype(np.float32), 1) > 0.5
    sea_nn = up(d["ocean"].astype(np.float32), 0) > 0.5
    lab, _ = ndi.label(t["h64"] < 0, np.ones((3, 3)))
    ids = np.unique(lab[sea_nn & (t["h64"] < 0)])
    t["ocean"] = np.isin(lab, ids[ids > 0])
    t["lake64"] = (up(d["riv_lake"].astype(np.float32), 0) > 0.5) & ~t["ocean"]
    t["land_id"] = up(d["land_id"].astype(np.float32), 0).astype(np.uint8)
    t["lands"] = np.array(d["lands"])
    # rock at 8 m: the design read on an 8 m raster of this box (snapped outward to the grid's 1,024 m lines)
    w8 = World(dx, box=(x0 - 1.1, x1 + 1.1, y0 - 1.1, y1 + 1.1))
    a, b = (Z0 - w8.z0) // dx, (X0 - w8.x0) // dx
    t["sl8"] = (slice(a, a + ny), slice(b, b + nx))
    t["world"] = w8
    z8 = np.full((w8.ny, w8.nx), -1000.0)
    z8[t["sl8"]] = t["h64"] - t["sed"]
    t["units"] = w8.rock(z8)[t["sl8"]]
    t["unit_names"] = list(w8.cfg["rock"]["units"])
    t["lat"] = w8.lat[t["sl8"]].astype(np.float32)
    t["X"] = X0 + (np.arange(nx) + 0.5) * dx
    t["Y"] = Z0 + (np.arange(ny) + 0.5) * dx
    t["XX"], t["YY"] = np.meshgrid(t["X"], t["Y"])
    return t


def inner(t):
    return t["inner"]


# ---------------------------------------------------------------- drainage (steepest descent on the filled ground)

D8 = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]


def flow(h, sea, dx, outlets=None):
    """Receivers (flat index, -1 at outlets), drainage area in m2 and the depression-filled ground, by the ice step's
    priority-flood router (sim/ice.c: steepest descent on the filled surface, flats crossed by the flood's own order)."""
    from sim import ice
    z = np.ascontiguousarray(np.where(sea, np.minimum(h, 0), h), np.float64)
    zf, recv, order, _ = ice.route(z, dx, eps=0.0)
    N = z.size
    Q, W = np.zeros(N), np.zeros(N)
    M = np.ones(N)
    if outlets is not None:                      # water reaching these cells has arrived: nothing passes through them
        o = np.asarray(outlets, bool).ravel()
        recv = recv.ravel().copy()
        r = recv
        recv[(r >= 0) & o[np.maximum(r, 0)]] = -1
        recv[o] = -1
        M[o] = 0.0
        recv = recv.reshape(z.shape).astype(np.int32)
    ice._lib().ice_balance(order, np.ascontiguousarray(recv, np.int32), M, np.zeros(N, np.uint8), Q, W, N, float(dx), 1.0, 1.0, 0.3)
    return recv.ravel().astype(np.int64), Q.reshape(z.shape), zf


def downslope(h, dx, sigma_m):
    """Unit vector (east, south) down the ground smoothed over sigma_m."""
    g = ndi.gaussian_filter(h, sigma_m / dx)
    gy, gx = np.gradient(g, dx)
    m = np.hypot(gx, gy) + 1e-9
    return -gx / m, -gy / m


def ice_flow(t):
    """Unit vector (east, south) of the ice flow at glacial maximum: down the 64 m ice surface (ground plus ice)."""
    gy, gx = np.gradient(t["ice_surf_s"], t["dx"])               # smoothed on the whole map (see cut)
    m = np.hypot(gx, gy) + 1e-9
    return -gx / m, -gy / m


def ela_ice_age(t, share):
    """The ice-age snowline at `share` of the full cooling (sim/ice.py's climate, read at 8 m)."""
    from sim import ice
    from sim.tectonics import load_config
    par = ice.params_from(load_config()["ice"])
    return ice.ela_field(t["h64"], t["rain"], t["temp"], par, par.cool_c * share)


def lerp_log(a, a_rng, v_rng):
    f = np.clip((np.log(np.maximum(a, 1e-9)) - np.log(a_rng[0])) / (np.log(a_rng[1]) - np.log(a_rng[0])), 0, 1)
    return v_rng[0] + f * (v_rng[1] - v_rng[0])


# ---------------------------------------------------------------- 2. troughs

def troughs(t, h, sed, area, c, rep):
    """U cross-sections in valleys the ice filled thickly. Each cell's height is read as a share f of its trough's depth
    (0 on the floor, 1 at the upland beside it) and remapped by an S-curve, (1 - k) f + k f^2 (3 - 2 f): the lower
    wall drops towards the floor, the floor widens and the walls steepen, while the floor and the shoulder stay at their
    heights. Then flat sediment floors with a sharp toe where small valleys still hold a V at their bottom."""
    dx = t["dx"]
    sea, lake = t["ocean"], t["lake64"]
    w = np.where(lake, t["surf64"], np.where(sea, 0.0, h))
    # drainage area from the whole map's own flow (flow / runoff), not from the tile: big catchments reach beyond any
    # tile, and a tile's own count would differ from its neighbour's
    A = t["q64"] / np.maximum(t["runoff"], 0.2) / 1e6
    axis = ((A >= c["axis_km2"]) | t["ice_fjord"]) & (t["ice_max"] >= c["ice_min_m"])
    out = np.zeros(h.shape)
    if axis.any() and c["scurve"] > 0:
        dd, (ir, ic) = ndi.distance_transform_edt(~axis, return_indices=True)
        dd = dd * dx
        zf = ndi.gaussian_filter(w[ir, ic], c["floor_smooth_m"] / dx)       # nearest-axis heights jump along straight
        zs = t["upland"]                                                     # Voronoi borders: smoothed across them
        D = np.maximum(zs - zf, 1.0)
        f = np.clip((h - zf) / D, 0, 1)
        k = c["scurve"]
        g = (1 - k) * f + k * f * f * (3 - 2 * f)
        wt = (smooth01((t["ice_max"] - c["ice_min_m"] + 100) / 150) * smooth01((c["reach_m"] - dd) / 800)
              * smooth01((D - c["depth_min_m"]) / 150) * ~sea * ~lake * smooth01((h - zf) / 30.0))
        wt = ndi.gaussian_filter(wt, 40 / dx)
        out = (zf + D * g - h) * wt
        h = h + out
        del dd, ir, ic, zf, zs, D, f, g, wt
    rep["trough_remap_km2"] = round(float((np.abs(out) > 2).sum() * dx * dx / 1e6), 2)
    rep["trough_remap_mean_m"] = round(float(out[np.abs(out) > 2].mean()), 1) if (np.abs(out) > 2).any() else 0.0
    chan = (A >= c["area_min_km2"]) & (t["ice_max"] >= c["ice_min_m"]) & ~sea
    chan &= slope_deg(ndi.gaussian_filter(t["h64"], 100 / dx), dx) < c["floor_max_deg"]     # valley floors, not streams down slopes
    chan &= t["upland"] - h > c["floor_trough_m"]               # in a real trough, not a stream on the open plateau
    add = np.zeros(h.shape)
    if chan.any():
        d, (ir, ic) = ndi.distance_transform_edt(~chan, return_indices=True)
        d = d * dx
        hw = lerp_log(A, c["floor_area_km2"], c["floor_half_m"])[ir, ic]
        floor = h[ir, ic] + c["cross_rise"] * d
        wf = smooth01((hw - d) / (0.35 * hw)) * smooth01((t["ice_max"] - 0.6 * c["ice_min_m"]) / (0.4 * c["ice_min_m"]))
        add = np.clip(floor - h, 0, c["fill_max_m"]) * wf
        add[sea | lake] = 0
        h = h + add
        sed = sed + add
    rep["trough_fill_km2"] = round(float((add > 0.5).sum() * dx * dx / 1e6), 2)
    return h, sed, out + add


def frames_noise(X, Y, ux, uy, m, across_m, along_m, salt, octaves=1, nfr=16, straight=False):
    """Noise stretched along a direction field (ux, uy east and south) on the cells m. Rotating world coordinates by an
    angle that varies in space makes enormous frequencies, so the noise is made in fixed frames 360/nfr degrees apart
    and each cell blends the two frames nearest its own direction."""
    ang = (np.degrees(np.arctan2(uy[m], ux[m])) % 360.0)
    Xm, Ym = X[m], Y[m]
    out = np.zeros(Xm.shape)
    step = 360.0 / nfr
    for k in range(nfr):
        th = np.radians(step * k)
        wk = np.clip(1 - np.abs(((ang - step * k + 180) % 360) - 180) / step, 0, 1)
        if not (wk > 0).any():
            continue
        a_ = Xm * np.cos(th) + Ym * np.sin(th)
        c_ = -Xm * np.sin(th) + Ym * np.cos(th)
        if straight:      # lines straight along the direction: noise across it only, its strength varying along it
            line = noise(c_ / across_m * 300.0, np.zeros_like(c_), 300.0, salt + k, octaves=octaves)
            fade = 0.55 + 0.45 * noise(c_ / across_m * 300.0, a_ / along_m * 300.0, 300.0, salt + 50 + k)
            out += wk * line * np.clip(fade, 0, 1.2)
        else:
            out += wk * noise(c_ / across_m * 300.0, a_ / along_m * 300.0, 300.0, salt + k, octaves=octaves)
    return out


def gullies(t, h, sed, c, rep):
    """Gullies and ribs on steep ground: V-shaped channels down the fall line (avalanche and rockfall chutes, the
    couloirs that score every real trough wall), narrow gullies between broad rock ribs, deepest on the steepest walls.
    The debris they shed lies as talus aprons where the wall meets gentler ground."""
    dx = t["dx"]
    hs = ndi.gaussian_filter(h, c["smooth_m"] / dx)
    gy, gx = np.gradient(hs, dx)
    sl = np.degrees(np.arctan(np.hypot(gx, gy)))
    lo, hi = c["slope_deg"]
    w = smooth01((sl - lo) / (hi - lo)) * ~t["ocean"] * ~t["lake64"]
    w = ndi.gaussian_filter(w.astype(float), 24 / dx)
    m = w > 0.02
    mag = np.hypot(gx, gy) + 1e-9
    n = np.zeros(h.shape)
    n[m] = frames_noise(t["XX"], t["YY"], -gx / mag, -gy / mag, m, c["spacing_m"], c["length_m"], t["seed"] + 81, octaves=c.get("octaves", 1),
                         straight=c.get("straight", True))
    v = (1 - np.clip(np.abs(n) / 0.7, 0, 1)) ** c["sharp"]                    # 1 on a gully's line, 0 on the ribs
    v_mean = 0.7 / (c["sharp"] + 1) / 1.6                                      # about its mean (measured), so ribs stand
    dz = -c["depth_m"] * (v - v_mean) * w
    h = h + dz
    # talus: what the gullies shed, laid at the wall foot as an apron at the angle of repose
    if c.get("talus_m", 0) > 0:
        foot = smooth01((hi - sl) / (hi - lo)) * ndi.maximum_filter(w, int(c["talus_reach_m"] / dx) | 1)
        foot = ndi.gaussian_filter(foot * (1 - w), 30 / dx)
        fan = ndi.gaussian_filter(np.maximum(-dz, 0), 40 / dx)
        add = c["talus_m"] * foot * np.clip(fan / (0.3 * c["depth_m"]), 0, 1)
        add *= ~t["ocean"] * ~t["lake64"]
        h = h + add
        sed = sed + add
        rep["talus_km2"] = round(float((add > 1).sum() * dx * dx / 1e6), 2)
    rep["gully_km2"] = round(float((w > 0.5).sum() * dx * dx / 1e6), 1)
    return h, sed, dz


def traced_gullies(t, h, sed, c, rep):
    """Gullies along the true line of steepest fall on the 8 m ground. Seeds on a jittered grid keyed on world position,
    on walls steeper than start_deg, are traced as streamlines down the smoothed ground's gradient (continuous, not the
    eight directions of a cell router) until the slope eases below stop_deg. Each line is cut as a V that deepens
    downhill (more area above, more cutting), straight where the wall is straight; where it reaches gentler ground it
    leaves a debris cone."""
    dx = t["dx"]
    X, Y, seed = t["XX"], t["YY"], t["seed"]
    hs = ndi.gaussian_filter(h, c["smooth_m"] / dx)
    gy, gx = np.gradient(hs, dx)
    sl = np.degrees(np.arctan(np.hypot(gx, gy)))
    ny, nx = h.shape
    # seeds: one per cell of a world grid `spacing_m`, jittered by a hash of the cell
    S = c["spacing_m"]
    gx0, gy0 = np.floor(X[0, 0] / S), np.floor(Y[0, 0] / S)
    gxs = np.arange(gx0, np.ceil(X[0, -1] / S) + 1)
    gys = np.arange(gy0, np.ceil(Y[-1, 0] / S) + 1)
    GX, GY = np.meshgrid(gxs, gys)
    jx = _hash(GX.astype(np.int64), GY.astype(np.int64), seed + 101)
    jy = _hash(GX.astype(np.int64), GY.astype(np.int64), seed + 103)
    sx = ((GX + jx) * S - (X[0, 0] - dx / 2)) / dx - 0.5            # seed positions in cells
    sy = ((GY + jy) * S - (Y[0, 0] - dx / 2)) / dx - 0.5
    ok = (sx > 2) & (sy > 2) & (sx < nx - 3) & (sy < ny - 3)
    sx, sy = sx[ok], sy[ok]
    s0 = ndi.map_coordinates(sl, [sy, sx], order=1)
    rel = ndi.maximum_filter(hs, int(c["wall_reach_m"] / dx) | 1) - ndi.minimum_filter(hs, int(c["wall_reach_m"] / dx) | 1)
    r0 = ndi.map_coordinates(rel, [sy, sx], order=1)
    keep = (s0 >= c["start_deg"]) & (r0 >= c["wall_min_m"])            # a wall, not a short bank by a lake
    sx, sy = sx[keep], sy[keep]
    vary = _hash(GX.astype(np.int64), GY.astype(np.int64), seed + 107)[ok][keep]
    vary = c["depth_spread"][0] + (c["depth_spread"][1] - c["depth_spread"][0]) * vary ** 2   # a few deep, most shallow
    n = sx.size
    depth = np.zeros(h.shape)
    ends = []
    step = c["step_m"] / dx
    alive = np.ones(n, bool)
    dist = np.zeros(n)
    px, py = sx.copy(), sy.copy()
    for it in range(int(c["length_m"] / c["step_m"])):
        if not alive.any():
            break
        gxa = ndi.map_coordinates(gx, [py, px], order=1)
        gya = ndi.map_coordinates(gy, [py, px], order=1)
        sla = ndi.map_coordinates(sl, [py, px], order=1)
        stop = alive & ((sla < c["stop_deg"]) | (px < 2) | (py < 2) | (px > nx - 3) | (py > ny - 3))
        if stop.any():
            ends.extend(zip(py[stop], px[stop], dist[stop]))
            alive &= ~stop
        m = np.hypot(gxa, gya) + 1e-9
        px = np.where(alive, px - gxa / m * step, px)
        py = np.where(alive, py - gya / m * step, py)
        dist = np.where(alive, dist + c["step_m"], dist)
        d = c["depth_m"] * vary * np.clip(dist / c["grow_m"], 0, 1)           # deepening downhill
        ri, ci = np.rint(py[alive]).astype(int), np.rint(px[alive]).astype(int)
        np.maximum.at(depth, (ri, ci), d[alive])
    # a V across each line: depth falls to zero at half_width
    line = depth > 0
    if line.any():
        r, (ir, ic) = ndi.distance_transform_edt(~line, return_indices=True)
        dline = depth[ir, ic]
        hw = c["half_width"] * np.maximum(dline, 1.0)
        cut = dline * np.clip(1 - r * dx / hw, 0, 1)
    else:
        cut = np.zeros(h.shape)
    cut *= ~t["ocean"] * ~t["lake64"]
    h = h - cut
    # debris cones at the ends: a low cone of what the gully carried down
    cone = np.zeros(h.shape)
    if ends and c.get("cone_m", 0) > 0:
        e = np.array(ends)
        er, ec, ed = e[:, 0], e[:, 1], e[:, 2]
        big = ed >= c["grow_m"] * 0.5
        R = c["cone_r_m"] / dx
        yy, xx = np.mgrid[-int(R) - 1:int(R) + 2, -int(R) - 1:int(R) + 2]
        rr = np.hypot(yy, xx) / R
        shape = np.clip(1 - rr, 0, 1) ** 1.3
        k = shape.shape[0] // 2
        for (r0, c0, dd) in zip(er[big], ec[big], ed[big]):
            r0, c0 = int(round(r0)), int(round(c0))
            ra, rb, ca, cb = max(r0 - k, 0), min(r0 + k + 1, ny), max(c0 - k, 0), min(c0 + k + 1, nx)
            if rb <= ra or cb <= ca:
                continue
            sh = shape[ra - (r0 - k): rb - (r0 - k), ca - (c0 - k): cb - (c0 - k)]
            np.maximum(cone[ra:rb, ca:cb], c["cone_m"] * min(dd / c["grow_m"], 1.5) * sh, out=cone[ra:rb, ca:cb])
        cone *= ~t["ocean"] * ~t["lake64"]
        h = h + cone
        sed = sed + cone
    rep["gully_lines"] = int(n)
    rep["gully_km2"] = round(float((cut > 1).sum() * dx * dx / 1e6), 1)
    rep["cone_km2"] = round(float((cone > 0.5).sum() * dx * dx / 1e6), 2)
    return h, sed, -cut + cone


def kernel_walls(t, h, sed, c, rep):
    """The second candidate for walls (lead's review): a short run of the project's own erosion kernel (sim/lem.c) since
    the ice left, with channel heads, nonlinear creep and the 8 m failure angles per rock, laid on steep ground only.
    Erodibility is the 64 m one times k_factor (as the fine-relief study's candidate A)."""
    from sim import lem
    dx = t["dx"]
    w8 = t["world"]
    names = t["unit_names"]
    z8 = np.full((w8.ny, w8.nx), -1000.0)
    z8[t["sl8"]] = h - sed
    Kw, _ = w8.erodibility(w8.rock(z8))
    K = Kw[t["sl8"]].astype(np.float32) * c["k_factor"]
    rel = yaml.safe_load((ROOT / "config" / "relief.yaml").read_text())["sc8_deg"]
    Sc = np.tan(np.radians(np.array([rel.get(n, rel["default"]) for n in names])))[t["units"]].astype(np.float32)
    par = lem.Params(kd=c["kd"], a_ch=c["a_ch_m2"], nl_creep=c["nl_creep"], k_lat=0.0, a_lat=1e9)
    hk = np.array(h, np.float64)
    sk = np.array(sed, np.float32)
    wave = np.zeros(h.shape, np.float32)
    zero = np.zeros(h.shape, np.float32)
    origin = (int(round((t["z0"] - w8.grid.z0) / dx)), int(round((t["x0"] - w8.grid.x0) / dx)))
    n = int(c["years"] / c["dt"])
    lem.step(hk, sk, wave, zero, K, t["runoff"].astype(np.float32), Sc, zero, dx, n, float(c["dt"]), 0.0, par, origin=origin, salt=7)
    s = slope_deg(ndi.gaussian_filter(h, 24 / dx), dx)
    wgt = smooth01((s - c["slope_deg"][0]) / (c["slope_deg"][1] - c["slope_deg"][0])) * ~t["ocean"] * ~t["lake64"]
    wgt = ndi.gaussian_filter(wgt, 24 / dx)
    dz = (hk - h) * wgt
    rep["kernel_mean_abs_m"] = round(float(np.abs(dz[wgt > 0.5]).mean()), 2) if (wgt > 0.5).any() else 0.0
    return h + dz, sed + np.clip(dz, 0, None), dz


def rock_bands(t, h, c, rep):
    """Cliff bands and benches where the rock is layered: on steep ground the harder beds stand out and the softer are
    recessed (differential weathering), so the wall steps between them. Beds from the design's rock at each cell's
    height (sim.tectonics.World.rock), erodibility from config/planet.yaml."""
    dx = t["dx"]
    names = t["unit_names"]
    from sim.tectonics import load_config
    units_cfg = load_config()["rock"]["units"]
    lk = np.log(np.array([units_cfg[n]["k"] for n in names]))
    w8 = t["world"]
    z8 = np.full((w8.ny, w8.nx), -1000.0)
    z8[t["sl8"]] = h
    u = w8.rock(z8)[t["sl8"]]
    k = lk[u]
    km = ndi.gaussian_filter(k, c["mean_m"] / dx)
    s = slope_deg(ndi.gaussian_filter(h, 24 / dx), dx)
    wgt = smooth01((s - c["slope_deg"][0]) / (c["slope_deg"][1] - c["slope_deg"][0])) * ~t["ocean"]
    dz = -c["relief_m"] * np.clip(k - km, -1.5, 1.5) * wgt              # soft beds recessed, hard ones stand
    dz = ndi.gaussian_filter(dz, c["soften_m"] / dx)
    rep["band_km2"] = round(float((np.abs(dz) > 2).sum() * dx * dx / 1e6), 1)
    return h + dz, dz


def sharpness(h, sea, dx=8.0, wall_deg=30.0, break_deg=15.0, r_m=16.0):
    """Share of wall cells (over wall_deg) within r_m of a break of slope larger than break_deg: crisp ground has
    cliff tops, gully edges and ridge crests close everywhere; pillowy ground has none."""
    s = slope_deg(np.where(sea, 0, h), dx)
    n = int(2 * r_m / dx) + 1
    brk = (ndi.maximum_filter(s, n) - ndi.minimum_filter(s, n)) > break_deg
    wall = (s > wall_deg) & ~sea
    return float(brk[wall].mean()) if wall.any() else float("nan")


def deltas(t, h, sed, c, rep):
    """Flats at the heads of fjords and lakes: where a river of the 64 m map enters still water it has built a delta,
    a flat a little above the water reaching out with a steep front, as at the head of every Norwegian fjord and lake
    (Aurland, Flam, Skjolden, Eidfjord)."""
    dx = t["dx"]
    water = t["ocean"] | t["lake64"]
    level = np.where(t["lake64"], t["surf64"], 0.0)
    q = t["q64"] / 3.156e7
    river = (q >= c["q_min_m3s"]) & ~water
    # a mouth is where a river runs INTO still water (not out of a lake, not along its bank): a land cell whose
    # downstream neighbour, by steepest descent on the 64 m ground, is water
    recv, _, _ = flow(t["h64"], t["ocean"], dx)
    rr = recv.reshape(h.shape)
    into = np.zeros(h.shape, bool)
    ok = rr >= 0
    into[ok] = water.ravel()[rr[ok]]
    mouth = ndi.binary_dilation(river & into, iterations=2) & ~water
    lab, n = ndi.label(mouth, np.ones((3, 3)))
    if not n:
        return h, sed, np.zeros(h.shape)
    idx = np.arange(1, n + 1)
    Q = ndi.maximum(q, lab, idx)
    com = ndi.center_of_mass(mouth, lab, idx)
    dist, (ir, ic) = ndi.distance_transform_edt(~water, return_indices=True)
    add = np.zeros(h.shape)
    yy, xx = np.mgrid[:h.shape[0], :h.shape[1]]
    nd = 0
    # catchment of each mouth below the last lake upstream (lakes trap the sediment from above them): drainage area on
    # the 64 m ground with every lake and the sea as outlets
    _, a_free, _ = flow(t["h64"], t["ocean"], dx, outlets=t["ocean"] | t["lake64"])
    Akm2 = ndi.maximum(a_free, lab, idx) / 1e6
    for k, (r, cc) in enumerate(com):
        r, cc = int(round(r)), int(round(cc))
        # sized by the sediment its river has carried since the ice left: catchment x yield x years, spread as a
        # half-disc over water front_depth deep. Under min_area, no delta
        area = Akm2[k] * c["yield_m3_km2_yr"] * c["years"] / c["front_depth_m"]
        if area < c["min_area_m2"]:
            continue
        R = min(np.sqrt(2 * area / np.pi), c["radius_m"][1])
        rp = int(R / dx) + 2
        r0, r1, c0, c1 = max(r - rp, 0), min(r + rp + 1, h.shape[0]), max(cc - rp, 0), min(cc + rp + 1, h.shape[1])
        d = np.hypot(yy[r0:r1, c0:c1] - r, xx[r0:r1, c0:c1] - cc) * dx
        wl = level[ir[r, cc], ic[r, cc]] if water[ir[r, cc], ic[r, cc]] else level[r, cc]
        wl = float(np.median(level[r0:r1, c0:c1][water[r0:r1, c0:c1]])) if water[r0:r1, c0:c1].any() else wl
        wob = 1 + 0.25 * noise(t["XX"][r0:r1, c0:c1], t["YY"][r0:r1, c0:c1], 150.0, t["seed"] + 91)
        e = d / (R * wob)
        top = wl + c["top_m"] - c["grade"] * d
        front = wl - c["front_drop_m"] * smooth01((e - 0.75) / 0.25)
        surf = np.where(e < 0.75, top, front)
        win = h[r0:r1, c0:c1]
        fill = np.where((e < 1.0) & (win < surf), surf - win, 0.0)
        add[r0:r1, c0:c1] = np.maximum(add[r0:r1, c0:c1], fill)
        nd += 1
    add = np.minimum(add, c["fill_max_m"])
    rep["deltas"] = nd
    rep["delta_km2"] = round(float((add > 0.5).sum() * dx * dx / 1e6), 2)
    return h + add, sed + add, add


# ---------------------------------------------------------------- 3. fjords

def fjords(t, h, c, rep):
    """A sill at each ice-cut inlet's mouth and the basin behind it deepened. The mouth is where the fjord opens to wider
    sea: the fjord cells are walked from the open water inwards (geodesic distance through water)."""
    dx = t["dx"]
    fj = t["ice_fjord"] & t["ocean"]
    rep["fjord_km2"] = round(float(fj.sum() * dx * dx / 1e6), 2)
    if not fj.any():
        return h, np.zeros(h.shape, bool)
    from skimage.graph import MCP_Geometric
    sea = t["ocean"]
    openw = sea & ~ndi.binary_dilation(fj, iterations=2)
    cost = np.where(sea, 1.0, np.inf)
    m = MCP_Geometric(cost)
    starts = np.argwhere(openw)
    if len(starts) == 0:
        return h, np.zeros(h.shape, bool)
    dist, _ = m.find_costs(starts)
    dist = dist * dx
    lab, n = ndi.label(fj)
    sill = np.zeros(h.shape, bool)
    for i in range(1, n + 1):
        f = lab == i
        if f.sum() * dx * dx < 0.5e6:
            continue
        depth = -h[f].min()
        crest = -max(c["sill_min_m"], c["sill_share"] * depth)
        dd = np.where(f, dist, np.nan)
        mouth = c["mouth_km"] * 1000
        band = f & (np.abs(dist - mouth) < c["sill_width_m"] / 2 + 200)
        wgt = smooth01((c["sill_width_m"] / 2 + 200 - np.abs(dist - mouth)) / 200.0) * f
        X, Y = t["XX"], t["YY"]
        crest_z = crest - 4 * np.abs(noise(X, Y, 250, t["seed"] + 5))
        h = np.where(band, np.maximum(h, h + (crest_z - h) * wgt * (h < crest_z)), h)
        sill |= band & (wgt > 0.5)
        inner = f & (dist > mouth + c["sill_width_m"] / 2)
        ramp = smooth01((dist - mouth - c["sill_width_m"] / 2) / 1500.0)
        h = np.where(inner & (h < crest), h - c["deepen"] * (crest - h) * ramp, h)
        rep.setdefault("fjords", []).append(dict(km2=round(float(f.sum() * dx * dx / 1e6), 2), depth_m=round(float(depth)),
                                                 sill_m=round(float(-crest)), deepest_after=round(float(-h[f].min()))))
    return h, sill


# ---------------------------------------------------------------- 4. cirques

def cirque_sites(t, h, area, ela, c):
    """Valley heads near the ice-age snowline, on a slope, with ground rising steeply behind and falling away in front,
    picked one per `spacing_m` in an order keyed on world position and weighted to the north-east (shade, and the
    north-west wind's drifted snow)."""
    dx = t["dx"]
    A = area / 1e6
    ux, uy = downslope(h, dx, 200.0)
    s200 = slope_deg(ndi.gaussian_filter(h, 100 / dx), dx)
    # the rise behind: ground `back_m` up-slope of each cell, and the fall in front, `back_m` down-slope
    bm = c["back_m"]
    rr, cc = np.mgrid[:h.shape[0], :h.shape[1]].astype(np.float32)
    behind = ndi.map_coordinates(h, [rr - uy * bm / dx, cc - ux * bm / dx], order=1, mode="nearest") - h
    front = h - ndi.map_coordinates(h, [rr + uy * bm / dx, cc + ux * bm / dx], order=1, mode="nearest")
    del rr, cc
    lo, hi = c["ela_offset_m"]
    cand = (A >= c["area_km2"][0]) & (A <= c["area_km2"][1]) & (h - ela >= lo) & (h - ela <= hi)
    cand &= (behind >= c["rise_min_m"]) & (front >= c["fall_min_m"]) & (s200 >= c["slope_deg"][0]) & (s200 <= c["slope_deg"][1])
    cand &= ~t["ocean"] & ~t["lake64"] & (t["ice_max"] > 1)
    bearing = np.degrees(np.arctan2(ux, -uy)) % 360            # the way the hollow opens, from north clockwise
    # an existing valley head: the ground converges into the site (contours concave) over a few hundred metres
    lap = ndi.gaussian_laplace(h, c["head_sigma_m"] / dx) * (c["head_sigma_m"] / dx) ** 2
    cand &= lap > c["head_concave_m"]
    # snow-favoured: shaded and in the lee of the snow-bearing wind (today's snow model's terms on the 64 m ground)
    from sim import snow as SN
    sc = load_cfg()["snow"]
    hs = ndi.gaussian_filter(t["h64"], 32 / dx)
    sun = SN.sun_index(hs, dx, t["lat"], sc)
    lee = SN.shelter(ndi.gaussian_filter(t["h64"], 64 / dx), dx, sc["wind_from_deg"], c["lee_m"])
    sun = ndi.uniform_filter(sun, int(300 / dx) | 1)                 # over the hollow, not one cell
    lee = ndi.uniform_filter(lee, int(300 / dx) | 1)
    favour = np.clip((1.0 - sun) / 0.5, 0, 1) + np.clip(lee / 15.0, 0, 1)
    cand &= favour >= c["favour_min"]
    off = np.abs(((bearing - c["face_deg"]) + 180) % 360 - 180)
    cand &= off <= c["face_max_deg"]                              # never facing the sun and the wind (south-west)
    rnd = white(t["XX"], t["YY"], dx, t["seed"] + 31)
    pri = (0.3 + rnd) * favour
    pts = np.argwhere(cand)
    order = np.argsort(-pri[cand], kind="stable")
    taken = np.zeros(h.shape, bool)
    sp = int(c["spacing_m"] / dx)
    D = _disc(sp)
    sites = []
    keep = white(t["XX"], t["YY"], dx, t["seed"] + 37)
    ny, nx = h.shape
    for k in order:
        i, j = pts[k]
        if taken[i, j]:
            continue
        r0, r1, c0, c1 = max(i - sp, 0), min(i + sp + 1, ny), max(j - sp, 0), min(j + sp + 1, nx)
        taken[r0:r1, c0:c1] |= D[r0 - i + sp: r1 - i + sp, c0 - j + sp: c1 - j + sp]
        if keep[i, j] > c["keep_share"]:
            continue
        sites.append((int(i), int(j), float(ux[i, j]), float(uy[i, j]), float(bearing[i, j])))
    return sites


_DISCS = {}


def _disc(r):
    if r not in _DISCS:
        y, x = np.mgrid[-r:r + 1, -r:r + 1]
        _DISCS[r] = x * x + y * y <= r * r
    return _DISCS[r]


def wall_profile(s, c):
    """Height of a cirque wall `s` metres beyond the floor's edge: steepening from wall_base_deg by wall_curv per metre
    up to wall_max_deg, then straight (a concave headwall, as real cirques' long profiles)."""
    a = np.tan(np.radians(c["wall_base_deg"]))
    m = np.tan(np.radians(c["wall_max_deg"]))
    s_cap = (m - a) / (2 * c["wall_curv"])
    s = np.maximum(s, 0)
    return np.where(s < s_cap, a * s + c["wall_curv"] * s * s, a * s_cap + c["wall_curv"] * s_cap ** 2 + m * (s - s_cap))


def cirques(t, h, sed, area, c, rep):
    """Carve each site's armchair: a floor that dips behind its rock lip (the tarn), a headwall and side walls rising
    round it, open down-valley. The carve only lowers ground, so where two bowls meet back to back their walls leave
    a knife ridge (arete), and where three meet, a horn."""
    dx = t["dx"]
    ela = ela_ice_age(t, c.get("ela_share", 0.7))
    sites = cirque_sites(t, h, area, ela, c)
    X, Y = t["XX"], t["YY"]
    r = int(c["reach_m"] / dx)
    out = h.copy()
    floor = np.zeros(h.shape, bool)
    info = []
    seed = t["seed"]
    lip_tan = np.tan(np.radians(c["lip_deg"]))
    for (i, j, ux, uy, bearing) in sites:
        wx, wy = np.array([X[i, j]]), np.array([Y[i, j]])
        u = [white(wx, wy, 1.0, seed + 41 + 2 * q)[0] for q in range(4)]
        rf = c["floor_r_m"][0] + u[0] * (c["floor_r_m"][1] - c["floor_r_m"][0])
        tarn = c["tarn_m"][0] + u[1] * (c["tarn_m"][1] - c["tarn_m"][0])
        stretch = c["stretch"] * (0.85 + 0.3 * u[2])
        r0, r1, c0, c1 = max(i - r, 0), min(i + r + 1, h.shape[0]), max(j - r, 0), min(j + r + 1, h.shape[1])
        zl = h[i, j]                                      # the lip: the ground where the hollow's stream leaves it
        yy, xx = np.mgrid[r0:r1, c0:c1] * float(dx)
        vx, vy = xx - j * dx, yy - i * dx
        along = -(vx * ux + vy * uy)                     # up-valley of the lip positive
        across = -vx * uy + vy * ux
        Lf = 2 * rf * stretch                            # floor length up-valley from the lip
        ea = (along - Lf / 2) / (Lf / 2)
        eb = across / rf
        e = np.hypot(ea, eb)                             # 1 on the floor's edge
        wob = 1 + c["wobble"] * noise(xx + t["x0"], yy + t["z0"], 220.0, seed + 47, octaves=2)
        e = e / wob
        # distance outside the floor in metres (approximate: radial excess times the local radius)
        rad = np.where(np.abs(ea) > 1e-6, np.hypot(Lf / 2 * ea, rf * eb) / np.maximum(e, 1e-6), rf)
        out_m = np.maximum(e - 1, 0) * rad
        tarn = tarn if u[3] < c["tarn_share"] else 0.0              # many cirque floors hold no tarn, only a bog or a boulder floor
        dip = tarn * np.clip(1 - np.hypot((along - 0.65 * Lf) / (0.35 * Lf), across / (0.6 * rf)) ** 2, 0, 1)
        bowl = zl + c["floor_tilt"] * np.clip(along, 0, None) - dip
        S = bowl + wall_profile(out_m, c)
        # gullies and ribs running down the walls (avalanche chutes): noise in angle round the floor, stretched downslope
        th = np.arctan2(across, along - Lf / 2)
        gul = noise(th * (Lf / 2 + 200.0) / c["gully_m"] * 100.0 + xx[0, 0] * 0 + float(X[i, j]), out_m / 4.0 + float(Y[i, j]),
                    100.0, seed + 49, octaves=2)
        S = S + c["gully_amp_m"] * gul * smooth01(out_m / 60.0)
        S = np.where(along < 0, S + (-along) * lip_tan, S)          # nothing cut below or beside the lip
        S = S + np.clip(np.hypot(vx, vy) - (c["reach_m"] - 150), 0, None) * 4.0
        win = out[r0:r1, c0:c1]
        cut = S < win - 0.5
        if cut.sum() * dx * dx < 0.08e6:
            continue
        H = float(win[cut].max() - (zl - tarn))
        out[r0:r1, c0:c1] = np.minimum(win, S)
        floor[r0:r1, c0:c1] |= (e < 1) & cut & (along >= 0)
        L = float(along[cut].max() - min(along[cut].min(), 0))
        W = float(np.ptp(across[cut]))
        info.append(dict(x_km=round(float(X[i, j]) / 1000, 2), y_km=round(float(Y[i, j]) / 1000, 2), floor_m=round(float(zl - tarn)),
                         ela_m=round(float(ela[i, j])), length_m=round(L), width_m=round(W), height_m=round(H),
                         lh=round(L / max(H, 1), 2), faces_deg=round(bearing), tarn_m=round(tarn, 1), floor_r_m=round(rf)))
    carved = h - out
    sed = np.where(carved > 2, 0.0, sed)
    rep["cirques"] = info
    rep["cirque_n"] = len(info)
    return out, sed, floor, info


# ---------------------------------------------------------------- 5. hanging valleys

def hanging(t, h, sed, recv, area, c, rep):
    """Tributaries left high where they meet a trunk trough. Along each, the drop within `reach_m` of the junction is
    gathered into one step at `step_deg`, centred on the old slope's mid-height, so rock above it stands as a lip and
    a notch is cut below it: the face holds a fall. Applied across the tributary's floor, faded to its walls."""
    dx = t["dx"]
    ny, nx = h.shape
    a = area.ravel()
    z = h.ravel()
    src = np.flatnonzero(recv >= 0)
    dst = recv[src]
    lo, hi = c["area_km2"][0] * 1e6, c["area_km2"][1] * 1e6
    trib = src[(a[src] >= lo) & (a[src] <= hi) & (a[dst] >= c["ratio"] * a[src]) & (t["ice_max"].ravel()[dst] >= c["trunk_ice_m"])]
    trib = trib[~t["ocean"].ravel()[trib]]
    big = np.full(z.size, -1, np.int64)
    bigA = np.zeros(z.size)
    for i in src[np.argsort(a[src], kind="stable")]:
        r = recv[i]
        if a[i] > bigA[r]:
            bigA[r], big[r] = a[i], i
    tan_s = np.tan(np.radians(c["step_deg"]))
    target = np.full(h.shape, np.nan)
    wsum = np.zeros(h.shape)
    falls = []
    for tcell in trib:
        path, dist = [tcell], [0.0]
        cur = tcell
        while dist[-1] < c["reach_m"] and big[cur] >= 0:
            nxt = big[cur]
            r0, c0 = divmod(cur, nx)
            r1, c1 = divmod(nxt, nx)
            dist.append(dist[-1] + dx * np.hypot(r1 - r0, c1 - c0))
            path.append(nxt)
            cur = nxt
        if len(path) < 6:
            continue
        zz, ss = z[path], np.array(dist)
        drop = zz[-1] - zz[0]
        if drop < c["min_drop_m"]:
            continue
        zmid = zz[0] + 0.5 * drop
        k = int(np.searchsorted(zz, zmid)) if np.all(np.diff(zz) >= -1e-6) else int(np.argmin(np.abs(zz - zmid)))
        k = min(max(k, 1), len(zz) - 1)
        smid = ss[k]
        s_toe = smid - 0.5 * drop / tan_s
        z_top = zz[-1] - c["grade"] * (ss[-1] - ss)               # the hanging floor, graded down to its lip
        prof = np.where(ss < s_toe, zz[0], np.minimum(zz[0] + tan_s * (ss - s_toe), np.maximum(zz, z_top)))
        z_lip = float(np.max(prof[ss <= smid + drop / tan_s])) if (ss <= smid + drop / tan_s).any() else float(zz[-1])
        hw = float(lerp_log(a[tcell] / 1e6, c["area_km2"], c["half_m"]))
        rr, cc = np.divmod(np.array(path), nx)
        for (pr, pc, pz) in zip(rr, cc, prof):
            rad = int(hw * 1.6 / dx)
            r0_, r1_, c0_, c1_ = max(pr - rad, 0), min(pr + rad + 1, ny), max(pc - rad, 0), min(pc + rad + 1, nx)
            yy, xx = np.mgrid[r0_:r1_, c0_:c1_]
            d = np.hypot(yy - pr, xx - pc) * dx
            w = smooth01((hw * 1.6 - d) / (hw * 0.8))
            tz = target[r0_:r1_, c0_:c1_]
            ws = wsum[r0_:r1_, c0_:c1_]
            upd = w > ws
            tz[upd] = pz + 0.02 * d[upd]
            ws[upd] = w[upd]
        falls.append(dict(x_km=round(float(t["XX"][rr[0], cc[0]]) / 1000, 2), y_km=round(float(t["YY"][rr[0], cc[0]]) / 1000, 2),
                          drop_m=round(float(drop)), lip_m=round(float(z_lip)), area_km2=round(float(a[tcell] / 1e6), 2)))
    m = np.isfinite(target) & (wsum > 0)
    new = np.where(m, h + (target - h) * wsum, h)
    new = np.where(t["ocean"], h, new)
    dz = new - h
    sed = np.where(dz < -2, 0.0, sed)
    # one fall per tributary: duplicates within 300 m dropped
    falls.sort(key=lambda f: -f["drop_m"])
    kept = []
    for f in falls:
        if all(abs(f["x_km"] - k["x_km"]) > 0.3 or abs(f["y_km"] - k["y_km"]) > 0.3 for k in kept):
            kept.append(f)
    rep["hanging"] = kept
    rep["hanging_n"] = len(kept)
    return new, sed, dz


# ---------------------------------------------------------------- 6. scour: knock-and-lochan, roches moutonnees

KNOB_SD = 0.62                                    # spread of the knob noise: 0.70 in one frame, 0.53 half-and-half (measured)


def _joint_stats(p):
    """Mean and spread of min(|sin a|, |sin b|)^p over uniform phases (fixed seed: the same in every tile)."""
    r = np.random.default_rng(12345).random((2, 400000)) * np.pi
    v = np.minimum(np.abs(np.sin(r[0])), np.abs(np.sin(r[1]))) ** p
    return float(v.mean()), float(v.std())


def scour(t, h, sed, c, rep):
    """On gentle hard rock under thick ice: knobs and rock basins guided by two joint sets and stretched along the ice
    flow; each knob smooth on its up-ice side and plucked steep on its lee (the shape is sheared down-ice)."""
    dx = t["dx"]
    X, Y, seed = t["XX"], t["YY"], t["seed"]
    names = t["unit_names"]
    hard = np.isin(t["units"], [names.index(n) for n in c["hard_units"] if n in names])
    s64 = slope_deg(ndi.gaussian_filter(t["h64"], 64 / dx), dx)
    lo, hi = c["slope_max_deg"]
    w = smooth01((hi - s64) / (hi - lo)) * smooth01((t["ice_max"] - c["ice_min_m"]) / 80.0) * hard
    w *= ~t["ocean"] & ~t["lake64"] & (sed < 3.0)
    w = ndi.gaussian_filter(w.astype(float), 60 / dx)
    fx, fy = ice_flow(t)                                         # down-ice, east and south
    k_across, k_along = c["knob_m"]
    # Knobs stretched along the ice flow. Rotating world coordinates by an angle that varies in space makes enormous
    # frequencies (the rotation acts on tens of km), so the noise is made in sixteen fixed frames, 22.5 degrees apart,
    # and each cell blends the two frames nearest its own flow direction (the full circle, so lee faces point down-ice).
    ang = np.degrees(np.arctan2(fy, fx)) % 360.0
    m = w > 0.01
    Xm, Ym = X[m], Y[m]
    knob = np.zeros(h.shape)
    km = np.zeros(Xm.shape)
    for k in range(16):
        th = np.radians(22.5 * k)
        wk = np.clip(1 - np.abs(((ang[m] - 22.5 * k + 180) % 360) - 180) / 22.5, 0, 1)
        if not (wk > 0).any():
            continue
        a_ = Xm * np.cos(th) + Ym * np.sin(th)
        c_ = -Xm * np.sin(th) + Ym * np.cos(th)
        base = noise(c_ / k_across * 300.0, a_ / k_along * 300.0, 300.0, seed + 51 + k, octaves=c["octaves"], gain=c.get("knob_gain", 0.5))
        a2 = a_ + c["lee_shear"] * k_along * 0.25 * base          # roches moutonnees: the shape sheared down-ice
        km += wk * noise(c_ / k_across * 300.0, a2 / k_along * 300.0, 300.0, seed + 51 + k, octaves=c["octaves"], gain=c.get("knob_gain", 0.5))
    # near ice divides the flow direction swings round a point and the frames would fan out into a pinwheel: there the
    # knobs are plain (unstretched), fading to stretched where the ice surface slopes at least `flow_slope`
    gx_, gy_ = np.gradient(t["ice_surf_s"], dx)
    al = smooth01(np.hypot(gx_, gy_)[m] / c["flow_slope"])
    iso = noise(Xm, Ym, 0.5 * (k_across + k_along), seed + 50, octaves=c["octaves"], gain=c.get("knob_gain", 0.5))
    knob[m] = al * km + (1 - al) * iso
    # joint-guided rock basins: straight-sided, flat-floored hollows along the rock's joint sets (fixed bearings per rock
    # unit, as real joint systems are regional), broken into segments along their length, with small scarps at their sides
    jb = np.zeros(h.shape)
    jb_m = None
    if c.get("basins", {}).get("depth_m", 0) > 0:
        bc = c["basins"]
        bear = bc["bearings_deg"]
        for k_, b_deg in enumerate(bear):
            th_ = np.radians(b_deg)
            a_ = Xm * np.cos(th_) + Ym * np.sin(th_)              # along the joint
            c_ = -Xm * np.sin(th_) + Ym * np.cos(th_)             # across it
            c_ = c_ + bc["wander_m"] * noise(Xm, Ym, 900.0, seed + 61 + k_)
            n_ = noise(c_ / bc["spacing_m"] * 300.0, np.zeros_like(c_), 300.0, seed + 63 + k_)
            v = smooth01((n_ - bc["threshold"]) / bc["edge"])           # 1 inside a basin, steep sides
            seg = smooth01((noise(c_ / bc["spacing_m"] * 300.0, a_ / bc["length_m"] * 300.0, 300.0, seed + 65 + k_) - bc["gap"]) / 0.15)
            full = np.zeros(h.shape)
            full[m] = v * seg
            full = ndi.gaussian_filter(full, bc["min_width_m"] / dx / 2)     # thin slivers (where the noise only just
            full = smooth01((full - 0.3) / 0.4)                               # crosses the threshold) blur away: they
            jb = np.maximum(jb, np.where(m, full, 0.0))                       # drew thin curved creases
        jb *= bc["depth_m"]
    # two regional joint sets at fixed bearings, wandering a little
    J = c["joint_m"]
    th1, th2 = np.radians(c["joint_deg"][0]), np.radians(c["joint_deg"][1])
    j1 = np.abs(np.sin(np.pi * (X * np.cos(th1) + Y * np.sin(th1)) / J + 1.2 * noise(X, Y, 900.0, seed + 55)))
    j2 = np.abs(np.sin(np.pi * (X * np.cos(th2) + Y * np.sin(th2)) / (J * 1.3) + 1.2 * noise(X, Y, 900.0, seed + 57)))
    joints = np.minimum(j1, j2) ** c["joint_sharp"]
    jm, js = _joint_stats(c["joint_sharp"])                       # fixed constants: a tile's own mean and spread would
    joints = (joints - jm) / js                                   # scale each tile differently
    joints *= smooth01(0.5 + noise(X, Y, c["joint_patch_m"], seed + 59))   # joints show in patches, not as endless lines
    knob = np.where(m, knob / KNOB_SD, 0.0)
    f = (1 - c["joint_amp"]) * knob + c["joint_amp"] * joints
    f = f / np.hypot(1 - c["joint_amp"], c["joint_amp"])
    dz = (c["amp_m"] * f - jb) * w
    rep["scour_km2"] = round(float((w > 0.5).sum() * dx * dx / 1e6), 2)
    return h + dz, np.where(w > 0.3, np.minimum(sed, 0.5), sed), dz, w


# ---------------------------------------------------------------- 7. deposits

def deposits(t, h, sed, c, rep):
    """End and side moraines along the ice limit on land, hummocky till, outwash spreads beyond the limit along the
    valleys, and kettle holes on them."""
    dx = t["dx"]
    X, Y, seed = t["XX"], t["YY"], t["seed"]
    land = ~t["ocean"]
    lim = t["ice_limit64"] & land
    if c.get("moraine_land_only", True):
        lim &= h > 2
    # end moraines arc across valley floors where tongues ended; side moraines run a little way up the valley sides
    valley = t["q64"] > c["valley_q_m3s"] * 3.156e7
    lim &= ndi.distance_transform_edt(~valley) * dx < c["valley_reach_m"]
    lab, n = ndi.label(t["ice_max"] > 1)
    if n:
        big = np.flatnonzero(ndi.sum(np.ones(h.shape), lab, np.arange(1, n + 1)) * dx * dx >= c["ice_body_km2"] * 1e6) + 1
        lim &= ndi.binary_dilation(np.isin(lab, big), iterations=2)
    mor = np.zeros(h.shape)
    if lim.any():
        d = ndi.distance_transform_edt(~lim) * dx
        ht = c["moraine_m"][0] + (c["moraine_m"][1] - c["moraine_m"][0]) * smooth01(0.5 + 0.5 * noise(X, Y, 1200, seed + 61))
        ht *= smooth01(t["ice_till"] / 10.0 + 0.3)
        hum = 1 + 0.35 * noise(X, Y, 120, seed + 63, octaves=2)
        mor = ht * np.exp(-0.5 * (d / (c["moraine_width_m"] / 2.355)) ** 2) * np.clip(hum, 0.3, 1.7)
        big = t["q64"] > 3.0e7                                   # rivers broke through: no ridge across them
        mor *= 1 - smooth01(ndi.gaussian_filter(big.astype(float), 50 / dx) * 3)
    hum = np.zeros(h.shape)
    if c["hummock_m"] > 0:
        tw = smooth01((t["ice_till"] - 3.0) / 6.0) * land * smooth01((14 - slope_deg(h, dx)) / 6)
        hum = c["hummock_m"] * tw * np.clip(noise(X, Y, c["hummock_wl_m"], seed + 65, octaves=2), -1.5, 1.5)
    h = h + mor + hum
    sed = sed + mor + np.maximum(hum, 0)
    # outwash: valley floors within outwash_km beyond the limit, below the ice reach, along rivers
    outside = land & (t["ice_max"] < 1)
    kett = np.zeros(h.shape)
    if lim.any() and outside.any():
        dlim = ndi.distance_transform_edt(~t["ice_limit64"]) * dx
        river = ndi.binary_dilation(t["q64"] > 3e6, iterations=int(150 / dx))
        ow = outside & river & (dlim < c["outwash_km"] * 1000) & (slope_deg(h, dx) < 6)
        rep["outwash_km2"] = round(float(ow.sum() * dx * dx / 1e6), 2)
        # kettles: position-keyed pits on the outwash near the limit
        cell = 1000.0 / np.sqrt(max(c["kettle_density"], 1e-6))
        gx, gy = np.floor(X / cell), np.floor(Y / cell)
        jx = _hash(gx.astype(np.int64), gy.astype(np.int64), seed + 71)
        jy = _hash(gx.astype(np.int64), gy.astype(np.int64), seed + 73)
        rr = _hash(gx.astype(np.int64), gy.astype(np.int64), seed + 75)
        cx, cy = (gx + jx) * cell, (gy + jy) * cell
        rad = c["kettle_r_m"][0] + rr * (c["kettle_r_m"][1] - c["kettle_r_m"][0])
        dep = c["kettle_depth_m"][0] + rr * (c["kettle_depth_m"][1] - c["kettle_depth_m"][0])
        dd = np.hypot(X - cx, Y - cy)
        kett = dep * smooth01(1 - dd / rad) * ow * smooth01(1 - dlim / (c["outwash_km"] * 1000))
        h = h - kett
    rep["moraine_km2"] = round(float((mor > 2).sum() * dx * dx / 1e6), 2)
    rep["moraine_max_m"] = round(float(mor.max()), 1)
    return h, sed, mor, kett


# ---------------------------------------------------------------- 8. water

def water(t, h, c, rep):
    """Closed hollows at least lake_min_m deep and lake_min_m2 large hold lakes; smaller ones fill with peat and silt.
    Returns the ground, the water surface, and the lake mask."""
    dx = t["dx"]
    sea = t["ocean"]
    if c.get("shore_round_m", 0) > 0 and t["lake64"].any():
        # the 64 m lakes' outlines are staircases of 64 m cells; near their old edges the ground is rounded first, so
        # no shore keeps a right-angled step
        L = t["lake64"]
        edge = ndi.binary_dilation(L, iterations=int(c["shore_round_m"] / dx)) & ~ndi.binary_erosion(L, iterations=int(c["shore_round_m"] / dx))
        wgt = ndi.gaussian_filter(edge.astype(float), c["shore_round_m"] / dx / 2)
        h = h + (ndi.gaussian_filter(h, c["shore_round_m"] / dx / 2) - h) * np.clip(wgt * 1.5, 0, 1) * ~sea
    out = sea.copy()
    out[0], out[-1], out[:, 0], out[:, -1] = True, True, True, True
    z = np.where(sea, np.minimum(h, 0), h)
    zf = fill(z, out)
    dep = zf - z
    wet = (dep > 1e-6) & ~sea
    lab, n = ndi.label(wet, np.ones((3, 3)))
    lake = np.zeros(h.shape, bool)
    if n:
        idx = np.arange(1, n + 1)
        dmax = ndi.maximum(dep, lab, idx)
        area = ndi.sum(np.ones_like(dep), lab, idx) * dx * dx
        lake = np.isin(lab, idx[(dmax >= c["lake_min_m"]) & (area >= c["lake_min_m2"])])
    g = np.where(lake | sea, z, zf)
    surf = np.where(lake, zf, np.where(sea, 0.0, g))
    if c.get("shore_m", 0) > 0 and lake.any():
        # ragged shores and islets: rock knobs a metre or two high near the waterline only (glaciated lake shores are
        # bouldery and rocky; a smooth bowl would give a smooth oval)
        near = ndi.binary_dilation(lake, iterations=int(c["shore_reach_m"] / dx)) & ~sea
        lvl = ndi.maximum_filter(np.where(lake, zf, -1e9), int(2 * c["shore_reach_m"] / dx) | 1)
        band = near & (np.abs(g - lvl) < 3 * c["shore_m"])
        bump = c["shore_m"] * noise(t["XX"], t["YY"], c["shore_wl_m"], t["seed"] + 97, octaves=2)
        bump *= np.exp(-((g - lvl) / (2 * c["shore_m"])) ** 2) * band
        g = g + bump
        lake = (lake | band) & (g < lvl - 0.05) & (lvl > -1e8)
        surf = np.where(lake, lvl, np.where(sea, 0.0, g))
    rep["lakes_km2"] = round(float(lake.sum() * dx * dx / 1e6), 3)
    rep["lakes_n"] = int(ndi.label(lake, np.ones((3, 3)))[1])
    return np.where(sea, h, g), surf, lake


# ---------------------------------------------------------------- bare rock at 8 m

def bare_rock(t, h, sed, lake, scour_w, scour_dz, c):
    """Share of each 8 m cell where bedrock shows: walls steeper than crit_deg on hard rock (and 6 degrees steeper on soft),
    and the tops of scoured knobs."""
    dx = t["dx"]
    names = t["unit_names"]
    soft = ~np.isin(t["units"], [names.index(n) for n in ("north_gneiss", "gneiss", "granite", "basalt") if n in names])
    s = slope_deg(np.where(t["ocean"], 0, h), dx)
    crit = c["crit_deg"] + 6.0 * soft
    wall = smooth01((s - crit + 3) / 6.0)
    knob = c["knob_share"] * scour_w * smooth01(scour_dz / 6.0 + 0.5)
    b = np.maximum(wall, knob) * (sed < 2.0) * ~t["ocean"] * ~lake
    return b.astype(np.float32)


# ---------------------------------------------------------------- the driver

def apply(t, h, sed, cfg, mark=lambda *a, **k: None):
    """Lay every form, in nature's order, on the ground h (8 m, the shape of t's rasters). Returns h, sed, the water
    surface, the lake mask, the bare-rock share, each form's raster and the report."""
    dx = t["dx"]
    rep, keep = {}, {}
    if cfg.get("scoured", {}).get("enabled"):       # the scoured step takes over the short knobs from the scour (PROPOSAL)
        from sim import scoured
        cfg = scoured.adjust_iceforms(cfg)
    t0 = time.time()
    recv, area, _ = flow(h, t["ocean"], dx)
    mark("flow", t0)
    if cfg["troughs"]["enabled"]:
        t0 = time.time()
        h, sed, keep["trough_fill"] = troughs(t, h, sed, area, cfg["troughs"], rep)
        mark("troughs", t0, remap_km2=rep["trough_remap_km2"])
    keep["pre_walls"] = h.copy()          # the ground before bands and gullies: what a wall-texture stage starts from
    fx_, fy_ = ice_flow(t)
    keep["flow_x"], keep["flow_y"] = fx_.astype(np.float32), fy_.astype(np.float32)
    if cfg.get("bands", {}).get("enabled", False):
        t0 = time.time()
        h, keep["bands"] = rock_bands(t, h, cfg["bands"], rep)
        mark("bands", t0, km2=rep["band_km2"])
    if cfg.get("gullies", {}).get("enabled", False):
        t0 = time.time()
        if cfg["gullies"].get("method", "noise") == "kernel":
            h, sed, keep["gully"] = kernel_walls(t, h, sed, cfg["gullies"]["kernel"], rep)
            rep["gully_km2"] = 0
        elif cfg["gullies"].get("method", "noise") == "trace":
            h, sed, keep["gully"] = traced_gullies(t, h, sed, cfg["gullies"]["trace"], rep)
        else:
            h, sed, keep["gully"] = gullies(t, h, sed, cfg["gullies"], rep)
        mark("gullies", t0, km2=rep["gully_km2"])
    if cfg["fjords"]["enabled"]:
        t0 = time.time()
        h, keep["sill"] = fjords(t, h, cfg["fjords"], rep)
        mark("fjords", t0, fjords=len(rep.get("fjords", [])))
    if cfg["cirques"]["enabled"]:
        t0 = time.time()
        # drainage area from the whole map's own flow (flow / runoff): a tile's own routing differs from its neighbour's
        # across flats and in catchments that cross its edge, which moved cirque sites between overlapping tiles
        area = t["q64"] / np.maximum(t["runoff"], 0.2)
        if cfg["cirques"].get("method", "rule") == "stamp":
            from sim import cirquestamp
            c = cfg["cirques"]
            sites = cirque_sites(t, h, area, ela_ice_age(t, c.get("ela_share", 0.7)), c)
            h, sed, keep["cirque_floor"], _ = cirquestamp.stamp(t, h, sed, sites, c, rep, area=area)
        else:
            h, sed, keep["cirque_floor"], _ = cirques(t, h, sed, area, cfg["cirques"], rep)
        mark("cirques", t0, n=rep["cirque_n"])
    if cfg["hanging"]["enabled"]:
        t0 = time.time()
        recv, area, _ = flow(h, t["ocean"], dx)
        h, sed, keep["hanging_dz"] = hanging(t, h, sed, recv, area, cfg["hanging"], rep)
        mark("hanging", t0, n=rep["hanging_n"])
    sw = sdz = np.zeros(h.shape)
    if cfg["scour"]["enabled"]:
        t0 = time.time()
        h, sed, sdz, sw = scour(t, h, sed, cfg["scour"], rep)
        keep["scour"] = sw
        keep["scour_dz"] = sdz
        mark("scour", t0, km2=rep["scour_km2"])
    if cfg["deposits"]["enabled"]:
        t0 = time.time()
        h, sed, keep["moraine"], keep["kettle"] = deposits(t, h, sed, cfg["deposits"], rep)
        mark("deposits", t0, moraine_km2=rep["moraine_km2"])
    if cfg.get("deltas", {}).get("enabled", False):
        t0 = time.time()
        h, sed, keep["delta"] = deltas(t, h, sed, cfg["deltas"], rep)
        mark("deltas", t0, n=rep.get("deltas", 0))
    if cfg.get("fabric", {}).get("enabled"):        # rock fabric (sim/fabric.py; PROPOSAL): on the haloed ground, before the water
        from sim import fabric                       # ... step, so the rock basins it digs hold lakes only where they close
        t0 = time.time()
        h, sed, keep, rep["fabric"] = fabric.on_tile(t, h, sed, None, sw, keep, walls_only=cfg["fabric"].get("walls_only"))
        mark("fabric", t0)
    if cfg.get("scoured", {}).get("enabled"):       # ice-scoured gentle ground (sim/scoured.py; PROPOSAL), just before the water step
        from sim import scoured
        t0 = time.time()
        h, sed, keep, rep["scoured"] = scoured.on_tile(t, h, sed, keep, cfg=scoured.load_cfg())
        mark("scoured", t0)
    t0 = time.time()
    h, surf, lake = water(t, h, cfg["water"], rep)
    mark("water", t0, lakes_km2=rep["lakes_km2"])
    bare = bare_rock(t, h, sed, lake, sw, sdz, cfg["bare"])
    return h, sed, surf, lake, bare, keep, rep


def run(name, box_km, cfg=None, log=print, l0=None):
    """Cut the box from the 64 m whole map, lay every form, save out/iceforms/L1_<name>.npz."""
    cfg = cfg or load_cfg()
    T0 = time.time()
    stats = dict(name=name, box_km=list(box_km), stages={})

    def mark(stage, t0, **kw):
        stats["stages"][stage] = dict(seconds=round(time.time() - t0, 1), peak_gb=round(peak_gb(), 2), **kw)
        log(f"[{stage}] {time.time() - t0:.0f} s, peak {peak_gb():.1f} GB " + " ".join(f"{k}={v}" for k, v in kw.items()))

    t0 = time.time()
    t = cut(box_km, cfg, l0)
    t["seed"] = int(cfg["seed"])
    mark("base", t0, shape=list(t["h64"].shape))
    h, sed, surf, lake, bare, keep, rep = apply(t, t["h64"].astype(np.float64).copy(), t["sed"].astype(np.float64).copy(), cfg, mark)
    sl = inner(t)
    land = ~t["ocean"][sl]
    rep["bare_share"] = round(float(bare[sl][land].mean()), 4)
    rep["land_km2"] = round(float(land.sum() * t["dx"] ** 2 / 1e6), 2)
    stats["report"] = rep
    stats["seconds"] = round(time.time() - T0, 1)
    stats["peak_gb"] = round(peak_gb(), 2)
    path = save(name, t, h, sed, surf, lake, bare, keep, sl, stats)
    log(f"{name}: {stats['seconds']:.0f} s, peak {stats['peak_gb']:.1f} GB -> {path}")
    return path


def on_region(h, sed, ocean, x0, z0, dx, cfg_region, log=print):
    """For sim/region.py: lay the ice forms on a region run's own 8 m ground (corner x0, z0 in world metres). The 64 m
    ice record, climate and rock are cut for exactly that raster. Returns h, sed, the water surface and the lake mask."""
    cfg = load_cfg(ROOT / cfg_region.get("config", "config/iceforms.yaml"))
    ny, nx = h.shape
    box = (x0 / 1000, (x0 + nx * dx) / 1000, z0 / 1000, (z0 + ny * dx) / 1000)
    t = cut(box, {**cfg, "dx": dx}, halo_km=0.0)
    if t["h64"].shape != h.shape or abs(t["x0"] - x0) > 1 or abs(t["z0"] - z0) > 1:
        raise ValueError(f"ice forms: region raster {h.shape} at ({x0}, {z0}) does not sit on the 64 m cells ({t['h64'].shape} at ({t['x0']}, {t['z0']}))")
    t["ocean"] = np.asarray(ocean, bool)
    t["seed"] = int(cfg["seed"])
    h2, sed2, surf, lake, _, _, rep = apply(t, np.asarray(h, np.float64).copy(), np.asarray(sed, np.float64).copy(), cfg)
    log(f"ice forms: {rep.get('cirque_n', 0)} cirques, {rep.get('scour_km2', 0)} km2 scoured, lakes {rep.get('lakes_km2', 0)} km2")
    return h2, sed2.astype(np.float32), surf, lake


def save(name, t, h, sed, surf, lake, bare, keep, sl, stats):
    """The inner box in the L1 layout of sim/region.py (h, sed, surf, ocean, units, rain, temp, runoff, lat, dx, x0, z0,
    land_id, lands), plus the 64 m start (`h64`) and each form's own raster."""
    dx = t["dx"]
    OUT.mkdir(parents=True, exist_ok=True)
    w8 = t["world"]
    z8 = np.full((w8.ny, w8.nx), -1000.0)
    z8[t["sl8"]] = h - sed
    units = w8.rock(z8)[t["sl8"]]
    s = lambda a: np.asarray(a)[sl]
    x0 = t["x0"] + sl[1].start * dx
    z0 = t["z0"] + sl[0].start * dx
    temp = (t["temp"] - 0.006 * (np.maximum(h, 0) - np.maximum(t["h64"], 0))).astype(np.float32)
    path = OUT / f"L1_{name}{os.environ.get('VANDIR_TAG', '')}.npz"
    np.savez_compressed(path, h=s(h).astype(np.float32), sed=s(sed).astype(np.float32), surf=s(surf).astype(np.float32),
                        ocean=s(t["ocean"]), lake=s(lake), units=s(units), rain=s(t["rain"]).astype(np.float32), temp=s(temp),
                        runoff=s(t["runoff"]).astype(np.float32), lat=s(t["lat"]), dx=dx, x0=x0, z0=z0, land_id=s(t["land_id"]),
                        lands=t["lands"], h64=s(t["h64"]).astype(np.float32), surf64=s(t["surf64"]).astype(np.float32),
                        ice_max=s(t["ice_max"]).astype(np.float32), ice_till=s(t["ice_till"]).astype(np.float32),
                        ice_limit=s(t["ice_limit64"]), ice_fjord=s(t["ice_fjord"]), q64=s(t["q64"]).astype(np.float32),
                        lake64=s(t["lake64"]), bare=s(bare), **{k: s(v).astype(np.float32 if v.dtype != bool else bool) for k, v in keep.items()})
    path.with_suffix(".json").write_text(json.dumps(stats, indent=1))
    return path


def tile_box(cfg, spec):
    if spec in cfg["tiles"]:
        return tuple(float(v) for v in cfg["tiles"][spec])
    return tuple(float(v) for v in spec.split(","))


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args:
        sys.exit(__doc__)
    cfg = load_cfg()
    spec = args[0]
    name = args[1] if len(args) > 1 else spec
    print(run(name, tile_box(cfg, spec), cfg))
