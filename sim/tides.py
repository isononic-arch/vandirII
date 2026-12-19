"""Tides: spring tidal range and peak tidal current on every sea cell and every shore (PROPOSAL, 18 December 2026).

A background map. Nothing moves in the game; the range and the currents steer the 8 m coast pass (mud flats, salt
marsh, funnel mouths, beach width, scoured narrows), the vegetation and the soil.

Method: the linear shallow-water equations for one tidal constituent at a time, solved in the frequency domain
(a sparse complex linear system), with the earth's rotation (the Coriolis force at each cell's design latitude) and
quadratic bottom drag, linearised and iterated. Two constituents are solved, M2 (the moon, 12.42 h) and S2 (the sun,
12.00 h); the spring range is 2 x (M2 + S2) and the neap range 2 x (M2 - S2).

    iw U + Coriolis + (r/H) U = -g H grad(eta)     (U = depth-integrated flow, m2/s)
    iw eta + div(U) = 0

1. A whole-map solve on a 512 m grid, edged by the ocean tide on the map frame.
2. Nested solves on 128 m tiles along every coast, each edged by the whole-map solve, so harbours, straits and
   inlets down to about 400 m wide are resolved.
3. Range and current are carried to the 64 m grid; shore land cells take the range of the nearest sea.

The ocean tide on the frame is a design choice (config/coast.yaml, `tides`), like latitude: one amphidromic point
in the south, so the tide grows from almost nothing there to large on the open north-west coasts. Everything inside
the frame comes from the physics: how the seas share the tide out, the currents through narrows, the delay round
headlands, small amplification in bays.

    python3 -m sim.tides                      # whole map from out/planet/L0_64.npz -> out/coast/tides_64.npz
    python3 -m sim.tides point X Y            # range and current at world km X east, Y south

Lengths are metres. Positions are world km (x east, y south). Rasters are [row, col] = [z, x], north at the top.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parent.parent
CONFIG = ROOT / "config" / "coast.yaml"
L0 = ROOT / "out" / "planet" / "L0_64.npz"
OUT = ROOT / "out" / "coast"
G = 9.81
OMEGA_EARTH = 7.2921e-5


def load_cfg(path: Path = CONFIG) -> dict:
    with open(path) as f:
        return yaml.safe_load(f)


# ---------------------------------------------------------------------------------------------------- the ocean tide
def ocean_tide(x_km, y_km, cfg: dict, constituent: str = "M2") -> np.ndarray:
    """Complex amplitude (m) of the ocean tide at world positions, from the designed amphidromic system.
    Amplitude grows as tanh(distance / growth) away from the point; phase turns once round it (anticlockwise)."""
    t = cfg["tides"] if "tides" in cfg else cfg
    cx, cy = t["amphidrome_km"]
    dx_, dy_ = np.asarray(x_km, float) - cx, np.asarray(y_km, float) - cy
    r = np.hypot(dx_, dy_)
    amp = t["m2_max_amp_m"] * np.tanh(r / t["growth_km"])
    if constituent == "S2":
        amp = amp * t["s2_ratio"]
    # bearing measured on the map with y south: atan2(-dy, dx) is the usual counter-clockwise angle (north up)
    theta = np.arctan2(-dy_, dx_)
    sign = 1.0 if t.get("rotation", "anticlockwise") == "anticlockwise" else -1.0
    # anticlockwise travel: high water arrives later as the angle grows, so the phase lag grows with theta
    return amp * np.exp(-1j * sign * theta)


# ---------------------------------------------------------------------------------------------------- the solver
def _neighbours(water):
    ny, nx = water.shape
    idx = -np.ones(water.shape, np.int64)
    idx[water] = np.arange(int(water.sum()))
    return idx


def _cell_gradient_ops(water, idx, dx):
    """Sparse operators giving d(eta)/dx and d(eta)/dy (y south) at each water cell: central where both neighbours are
    water, one-sided where one is, zero where none is."""
    N = int(water.sum())
    rr, cc = np.nonzero(water)
    ops = []
    for drow, dcol in ((0, 1), (1, 0)):
        ny, nx = water.shape
        ra, ca = rr + drow, cc + dcol          # forward neighbour
        rb, cb = rr - drow, cc - dcol          # backward neighbour
        fa = (ra < ny) & (ca < nx)
        fb = (rb >= 0) & (cb >= 0)
        ia = np.where(fa, idx[np.minimum(ra, ny - 1), np.minimum(ca, nx - 1)], -1)
        ib = np.where(fb, idx[np.maximum(rb, 0), np.maximum(cb, 0)], -1)
        ia = np.where(fa, ia, -1)
        ib = np.where(fb, ib, -1)
        me = np.arange(N)
        both = (ia >= 0) & (ib >= 0)
        onlya = (ia >= 0) & (ib < 0)
        onlyb = (ia < 0) & (ib >= 0)
        rows = np.concatenate([me[both], me[both], me[onlya], me[onlya], me[onlyb], me[onlyb]])
        cols = np.concatenate([ia[both], ib[both], ia[onlya], me[onlya], me[onlyb], ib[onlyb]])
        vals = np.concatenate([np.full(both.sum(), 0.5 / dx), np.full(both.sum(), -0.5 / dx),
                               np.full(onlya.sum(), 1 / dx), np.full(onlya.sum(), -1 / dx),
                               np.full(onlyb.sum(), 1 / dx), np.full(onlyb.sum(), -1 / dx)])
        ops.append(sp.csr_matrix((vals, (rows, cols)), shape=(N, N)))
    return ops[0], ops[1]


def _faces(water, idx, drow, dcol):
    ny, nx = water.shape
    a = water[:ny - drow, :nx - dcol] & water[drow:, dcol:]
    r, c = np.nonzero(a)
    return idx[r, c], idx[r + drow, c + dcol], r, c


def solve(depth, water, fixed, fixed_val, dx, lat, omega, cfg, speed0=None, log=None):
    """Solve one constituent. depth (m, positive), water (bool), fixed (bool: cells held at fixed_val, complex),
    lat (deg) on the same grid. Returns dict(eta complex grid, u, v complex grids at cell centres (m/s), speed =
    major-axis amplitude of the current (m/s), drag_speed used for friction)."""
    t = cfg["tides"] if "tides" in cfg else cfg
    water = water.astype(bool)
    H = np.clip(depth, t["min_depth_m"], t["max_depth_m"])
    idx = _neighbours(water)
    N = int(water.sum())
    Gx, Gy = _cell_gradient_ops(water, idx, dx)
    Hc = H[water]
    fc = 2 * OMEGA_EARTH * np.sin(np.radians(lat[water]))
    fx = _faces(water, idx, 0, 1)
    fy = _faces(water, idx, 1, 0)
    nfx, nfy = len(fx[0]), len(fy[0])

    def face_ops(P, Q):
        n = len(P)
        D = sp.csr_matrix((np.r_[np.full(n, -1 / dx), np.full(n, 1 / dx)], (np.r_[np.arange(n), np.arange(n)], np.r_[P, Q])), shape=(n, N))
        A = sp.csr_matrix((np.full(2 * n, 0.5), (np.r_[np.arange(n), np.arange(n)], np.r_[P, Q])), shape=(n, N))
        Div = sp.csr_matrix((np.r_[np.full(n, 1 / dx), np.full(n, -1 / dx)], (np.r_[P, Q], np.r_[np.arange(n), np.arange(n)])), shape=(N, n))
        return D, A, Div

    Dx, Ax, DivX = face_ops(fx[0], fx[1])
    Dy, Ay, DivY = face_ops(fy[0], fy[1])
    GyX = Ax @ Gy                        # d/dy at x-faces
    GxY = Ay @ Gx                        # d/dx at y-faces
    Hfx = 0.5 * (Hc[fx[0]] + Hc[fx[1]])
    Hfy = 0.5 * (Hc[fy[0]] + Hc[fy[1]])
    ffx = 0.5 * (fc[fx[0]] + fc[fx[1]])
    ffy = 0.5 * (fc[fy[0]] + fc[fy[1]])
    fixed_c = fixed[water]
    rhs = np.where(fixed_c, fixed_val[water], 0).astype(np.complex128)
    keep = sp.diags((~fixed_c).astype(float))
    pin = sp.diags(fixed_c.astype(float))
    spd = np.full(N, 0.2) if speed0 is None else np.maximum(speed0[water], 0.02)
    iters = t["friction_iters"]
    cd = t["drag"]
    for it in range(iters):
        r_c = 8.0 / (3.0 * np.pi) * cd * spd
        rfx = 0.5 * (r_c[fx[0]] + r_c[fx[1]])
        rfy = 0.5 * (r_c[fy[0]] + r_c[fy[1]])
        ax = 1j * omega + rfx / Hfx
        ay = 1j * omega + rfy / Hfy
        Dnx = ax * ax + ffx * ffx
        Dny = ay * ay + ffy * ffy
        # U = -gH/D (a etax - f etay);  V = -gH/D (f etax + a etay)   (y south)
        Kx = -(sp.diags(G * Hfx * ax / Dnx) @ Dx - sp.diags(G * Hfx * ffx / Dnx) @ GyX)
        Ky = -(sp.diags(G * Hfy * ffy / Dny) @ GxY + sp.diags(G * Hfy * ay / Dny) @ Dy)
        A = 1j * omega * sp.identity(N, format="csr") + DivX @ Kx + DivY @ Ky
        # scale each row so the matrix is well balanced, then pin the fixed cells
        s = 1.0 / np.maximum(np.abs(A.diagonal()), 1e-30)
        A = keep @ sp.diags(s) @ A + pin
        eta = spla.spsolve(A.tocsc(), rhs * fixed_c)
        Ux, Vy = Kx @ eta, Ky @ eta
        # transports to cell centres (a missing face at the coast carries nothing)
        Uc = np.zeros(N, complex)
        Vc = np.zeros(N, complex)
        np.add.at(Uc, fx[0], 0.5 * Ux)
        np.add.at(Uc, fx[1], 0.5 * Ux)
        np.add.at(Vc, fy[0], 0.5 * Vy)
        np.add.at(Vc, fy[1], 0.5 * Vy)
        u, v = Uc / Hc, Vc / Hc
        major = np.sqrt(0.5 * (np.abs(u) ** 2 + np.abs(v) ** 2) + 0.5 * np.abs(u * u + v * v))
        # the strongest current through a face also counts (a channel one cell wide)
        fmax = np.zeros(N)
        np.maximum.at(fmax, fx[0], np.abs(Ux) / Hfx)
        np.maximum.at(fmax, fx[1], np.abs(Ux) / Hfx)
        np.maximum.at(fmax, fy[0], np.abs(Vy) / Hfy)
        np.maximum.at(fmax, fy[1], np.abs(Vy) / Hfy)
        new = np.maximum(major, 0.7 * fmax) * np.sqrt(1 + t["s2_ratio"] ** 2)
        if log:
            log(f"      friction pass {it + 1}: median speed {np.median(new):.3f} m/s, max {new.max():.2f}")
        spd = 0.5 * spd + 0.5 * new if it < iters - 1 else new
    out = {}
    for k, v in (("eta", eta), ("u", u), ("v", v)):
        g = np.zeros(water.shape, complex)
        g[water] = v
        out[k] = g
    # water cut off from every forced cell is an artefact of the coarse grid (the 64 m sea is all connected): it takes
    # the tide of the nearest connected water
    lab, n = ndi.label(water)
    good = np.zeros(n + 1, bool)
    good[np.unique(lab[fixed & water])] = True
    good[0] = False
    ok = good[lab]
    if n and (water & ~ok).any() and ok.any():
        _, (ri, ci) = ndi.distance_transform_edt(~ok, return_indices=True)
        bad = water & ~ok
        for k in out:
            out[k][bad] = out[k][ri[bad], ci[bad]]
    sg = np.zeros(water.shape)
    sg[water] = np.maximum(major, 0.7 * fmax)
    out["speed"] = sg
    dg = np.zeros(water.shape)
    dg[water] = spd
    out["drag_speed"] = dg
    return out


# ---------------------------------------------------------------------------------------------------- grids
def block(a, f, how="mean"):
    ny, nx = a.shape
    py, px = -(-ny // f), -(-nx // f)
    pad = np.full((py * f, px * f), np.nan, np.float64)
    pad[:ny, :nx] = a
    b = pad.reshape(py, f, px, f)
    with np.errstate(all="ignore"):
        if how == "mean":
            return np.nanmean(b, axis=(1, 3))
        return np.nanmax(b, axis=(1, 3))


def sea_depth(h, ocean, cfg):
    """Depth the tide runs over: the game's sea, whose deep floor is squeezed into 118 blocks (render/seafloor.py),
    or the simulated depth if `tides.depth` is 'true'."""
    d = np.where(ocean, np.maximum(-h, 0.0), np.nan)
    if (cfg["tides"] if "tides" in cfg else cfg).get("depth", "game") == "game":
        from render import seafloor
        sq = seafloor.load()
        ok = np.isfinite(d)
        d[ok] = seafloor.game_depth(d[ok], sq)
    return d


def coarse_grid(h, ocean, lat, f, cfg=None):
    """Sea mask, depth and latitude on a grid f times coarser. Water if at least half the cells are sea."""
    oc = block(ocean.astype(np.float64), f)
    dep = block(sea_depth(h, ocean, cfg) if cfg is not None else np.where(ocean, -h, np.nan), f)
    la = block(lat, f)
    water = oc >= (0.5 if f > 2 else 0.25)          # the fine grid keeps any sea cell, so 64 m channels stay open
    dep = np.where(water, np.nan_to_num(dep, nan=0.0), 0.0)
    return water, dep, la


def extend(field, water):
    """Fill land cells with the value of the nearest water cell (so interpolation near the coast reads sea values)."""
    if water.all():
        return field
    _, (ri, ci) = ndi.distance_transform_edt(~water, return_indices=True)
    return field[ri, ci]


def interp(field, src_dx, src_x0, src_z0, xs_m, zs_m):
    """Bilinear sample of a cell-centred grid at world positions in metres (any shape)."""
    fc = (np.asarray(xs_m) - src_x0) / src_dx - 0.5
    fr = (np.asarray(zs_m) - src_z0) / src_dx - 0.5
    if np.iscomplexobj(field):
        return (ndi.map_coordinates(field.real, [fr, fc], order=1, mode="nearest")
                + 1j * ndi.map_coordinates(field.imag, [fr, fc], order=1, mode="nearest"))
    return ndi.map_coordinates(field, [fr, fc], order=1, mode="nearest")


def centres(shape, dx, x0, z0, r0=0, c0=0):
    ny, nx = shape
    xs = x0 + (c0 + np.arange(nx) + 0.5) * dx
    zs = z0 + (r0 + np.arange(ny) + 0.5) * dx
    return np.meshgrid(xs, zs)


# ---------------------------------------------------------------------------------------------------- whole map
def whole_map(path: Path = L0, cfg: dict | None = None, log=print, coarse_only: bool = False) -> dict:
    cfg = cfg or load_cfg()
    t = cfg["tides"]
    d = np.load(path, allow_pickle=True)
    h, ocean, lat = d["h"].astype(np.float32), d["ocean"].astype(bool), d["lat"].astype(np.float32)
    dx0, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    res = {}
    t0 = time.time()
    # ---- 1. whole map, coarse
    fc = int(round(t["coarse_m"] / dx0))
    dxc = dx0 * fc
    wc, depc, latc = coarse_grid(h, ocean, lat, fc, cfg)
    X, Z = centres(wc.shape, dxc, x0, z0)
    rim = np.zeros(wc.shape, bool)
    rim[0, :] = rim[-1, :] = rim[:, 0] = rim[:, -1] = True
    fixed = rim & wc
    coarse = {}
    for con in ("M2", "S2"):
        om = 2 * np.pi / t["periods_s"][con]
        bc = ocean_tide(X / 1000, Z / 1000, cfg, con)
        log(f"  {con} whole map at {dxc:.0f} m: {int(wc.sum())} sea cells")
        coarse[con] = solve(depc, wc, fixed, bc, dxc, latc, om, cfg,
                            speed0=None if con == "M2" else coarse["M2"]["drag_speed"], log=log)
    log(f"  whole-map solves {time.time() - t0:.0f} s")
    res["coarse"] = dict(dx=dxc, water=wc, depth=depc, **{f"{k}_{c}": v[k] for c, v in coarse.items() for k in ("eta", "speed")})
    if coarse_only:
        return res

    # ---- 2. nested tiles along the coasts
    ff = int(round(t["fine_m"] / dx0))
    dxf = dx0 * ff
    wf, depf, latf = coarse_grid(h, ocean, lat, ff, cfg)
    nyf, nxf = wf.shape
    fine = {c: dict(eta=np.full(wf.shape, np.nan + 0j), speed=np.full(wf.shape, np.nan)) for c in ("M2", "S2")}
    T, O = t["tile_cells"], t["overlap_cells"]
    ext = {c: {k: extend(coarse[c][k], wc) for k in ("eta", "drag_speed")} for c in coarse}
    ntile = 0
    for r0 in range(0, nyf, T):
        for c0 in range(0, nxf, T):
            ra, rb = max(0, r0 - O), min(nyf, r0 + T + O)
            ca, cb = max(0, c0 - O), min(nxf, c0 + T + O)
            w = wf[ra:rb, ca:cb]
            core = (slice(r0 - ra, r0 - ra + min(T, nyf - r0)), slice(c0 - ca, c0 - ca + min(T, nxf - c0)))
            if w[core].all() and (depf[r0:r0 + T, c0:c0 + T] > 100).all():
                for c in fine:                       # open deep sea: the coarse solve is enough
                    Xc, Zc = centres(w[core].shape, dxf, x0, z0, r0, c0)
                    fine[c]["eta"][r0:r0 + T, c0:c0 + T] = interp(ext[c]["eta"], dxc, x0, z0, Xc, Zc)
                    fine[c]["speed"][r0:r0 + T, c0:c0 + T] = interp(extend(coarse[c]["speed"], wc), dxc, x0, z0, Xc, Zc)
                continue
            if not w.any():
                continue
            ntile += 1
            Xt, Zt = centres(w.shape, dxf, x0, z0, ra, ca)
            rim = np.zeros(w.shape, bool)
            rim[0, :] = rim[-1, :] = rim[:, 0] = rim[:, -1] = True
            fixed = rim & w
            for con in ("M2", "S2"):
                om = 2 * np.pi / t["periods_s"][con]
                bc = interp(ext[con]["eta"], dxc, x0, z0, Xt, Zt)
                s0 = interp(ext["M2"]["drag_speed"], dxc, x0, z0, Xt, Zt)
                sol = solve(depf[ra:rb, ca:cb], w, fixed, bc, dxf, latf[ra:rb, ca:cb], om, cfg, speed0=s0)
                tgt = (slice(r0, r0 + min(T, nyf - r0)), slice(c0, c0 + min(T, nxf - c0)))
                fine[con]["eta"][tgt] = np.where(w[core], sol["eta"][core], np.nan)
                fine[con]["speed"][tgt] = np.where(w[core], sol["speed"][core], np.nan)
            log(f"  tile {ntile} rows {r0}-{r0 + T} cols {c0}-{c0 + T}: {int(w.sum())} sea cells, {time.time() - t0:.0f} s")
    res["fine"] = dict(dx=dxf, water=wf, **{f"{k}_{c}": v[k] for c, v in fine.items() for k in ("eta", "speed")})
    log(f"  fine tiles: {ntile}, {time.time() - t0:.0f} s")

    # ---- 3. to the 64 m grid
    X6, Z6 = centres(h.shape, dx0, x0, z0)
    out = {}
    for con in ("M2", "S2"):
        e = fine[con]["eta"]
        ok = np.isfinite(e)
        e = extend(np.where(ok, e, 0), ok)
        s = extend(np.where(ok, fine[con]["speed"], 0), ok)
        out[f"amp_{con}"] = np.abs(interp(e, dxf, x0, z0, X6, Z6)).astype(np.float32)
        out[f"phase_{con}"] = (np.degrees(-np.angle(interp(e, dxf, x0, z0, X6, Z6))) % 360).astype(np.float32)
        out[f"speed_{con}"] = interp(s, dxf, x0, z0, X6, Z6).astype(np.float32)
        del e, s
    finish(out, h, ocean, dx0, cfg)
    out.update(dx=int(dx0), x0=int(x0), z0=int(z0))
    log(f"  tides done in {time.time() - t0:.0f} s")
    return out


def finish(out: dict, h, ocean, dx, cfg):
    """From the 64 m amplitudes, phases and current amplitudes: ranges, the peak spring current and scour.

    The current is carried to 64 m by keeping the flow per metre of width: where the 64 m sea is shallower than the
    128 m mean, the water runs faster (at most twice). No current through a gap can beat the head that drives it:
    at most Cd sqrt(2 g dH) (Bernoulli, discharge coefficient 0.9), dH being the spring difference in level within
    `tides.cap_window_m`; open-water currents, carried by the tide's own momentum, are never cut below 1 m/s."""
    t = cfg["tides"] if "tides" in cfg else cfg
    dep = np.clip(np.nan_to_num(sea_depth(h, ocean, cfg), nan=0.0), t["min_depth_m"], None)
    f2 = max(1, int(round(t["fine_m"] / dx)))
    d128 = block(np.where(ocean, dep, np.nan), f2)
    d128 = np.nan_to_num(d128, nan=t["min_depth_m"])
    d128 = np.repeat(np.repeat(d128, f2, 0), f2, 1)[:h.shape[0], :h.shape[1]]
    boost = np.clip(np.maximum(d128, t["min_depth_m"]) / dep, 1.0, 2.0)
    k = max(3, int(round(t.get("cap_window_m", 8000.0) / dx)) | 1)
    dH = np.zeros(h.shape, np.float32)
    for con in ("M2", "S2"):
        e = (out[f"amp_{con}"] * np.exp(-1j * np.radians(out[f"phase_{con}"]))).astype(np.complex64)
        ptp = lambda a: ndi.maximum_filter(a, size=k) - ndi.minimum_filter(a, size=k)
        dH += np.hypot(ptp(e.real), ptp(e.imag))
    cap = 0.9 * np.sqrt(2 * G * dH)
    raw = (out["speed_M2"] + out["speed_S2"]) * boost
    out["current_spring"] = np.where(ocean, np.minimum(raw, np.maximum(cap, 1.0)), 0).astype(np.float32)
    out["range_spring"] = (2 * (out["amp_M2"] + out["amp_S2"])).astype(np.float32)
    out["range_neap"] = (2 * np.maximum(out["amp_M2"] - out["amp_S2"], 0)).astype(np.float32)
    out["range_mean"] = (2 * out["amp_M2"]).astype(np.float32)
    out["high_water_m"] = (out["amp_M2"] + out["amp_S2"]).astype(np.float32)     # mean high water springs above mean sea level
    out["scour"] = np.where(ocean, np.clip((out["current_spring"] - 0.7 * t["scour_speed_ms"]) / (0.6 * t["scour_speed_ms"]), 0, 1), 0).astype(np.float32)
    return out


OUTPUT_KEYS = {
    "range_spring": "float32: spring tidal range, m (shore land cells carry the nearest sea's value)",
    "range_neap": "float32: neap tidal range, m",
    "range_mean": "float32: mean range (2 x M2 amplitude), m",
    "high_water_m": "float32: mean high water springs above mean sea level, m",
    "current_spring": "float32: peak spring tidal current, m/s (0 on land)",
    "scour": "float32: 0 to 1, how surely the bed is scoured to rock and gravel by the tide",
    "amp_M2, amp_S2": "float32: amplitudes, m",
    "phase_M2, phase_S2": "float32: phase lag, degrees (high water time = phase / 360 x period)",
    "speed_M2, speed_S2": "float32: current amplitude (major axis), m/s",
}


def save(out: dict, path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, **out)


def point(x_km: float, y_km: float, path: Path | None = None) -> dict:
    d = np.load(path or OUT / "tides_64.npz")
    dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    r, c = int((y_km * 1000 - z0) // dx), int((x_km * 1000 - x0) // dx)
    hw_h = d["phase_M2"][r, c] / 360 * 12.42
    return {"spring_range_m": round(float(d["range_spring"][r, c]), 2), "neap_range_m": round(float(d["range_neap"][r, c]), 2),
            "peak_spring_current_ms": round(float(d["current_spring"][r, c]), 2),
            "high_water_hours_after_reference": round(float(hw_h), 1)}


def main(argv):
    if argv and argv[0] == "point":
        print(point(float(argv[1]), float(argv[2])))
        return
    import resource
    t0 = time.time()
    out = whole_map()
    save(out, OUT / "tides_64.npz")
    print(f"wrote {OUT / 'tides_64.npz'} in {time.time() - t0:.0f} s, peak memory {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.2f} GB")


if __name__ == "__main__":
    main(sys.argv[1:])
