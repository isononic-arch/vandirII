"""Cirques stamped from real ground (PROPOSAL, M3 iteration 6, second candidate for the cirque step).

The rule-built armchair (sim.iceforms.cirques) reads as stamped: flat disc floors, radial gullies, circular outlines.
Here each cirque is a real one. A library of windows is cut once from real 8 m ground (Lyngen, Lofoten, Jostedal,
Fiordland: the SOURCES; Lake District, Aurland, Eidfjord, Doubtful and the published table are only yardsticks) and
cached under out/iceforms/ (not in git). Each window holds a cirque's own catchment, so its outline is the real, ragged one.

    python3 -m sim.cirquestamp build        # cut the library -> out/iceforms/cirque_library.npz
    python3 -m sim.cirquestamp montage OUT.jpg

`stamp` takes the same inputs and gives the same outputs as `sim.iceforms.cirques` (h, sed, floor mask, info). For each
site from `sim.iceforms.cirque_sites` a window is chosen by a hash of the site's world position (among those whose
catchment is nearest the site's in size), turned so its down-valley axis matches the site's down-slope, mirrored by a
position-keyed coin, stretched across by up to 25 % and in height so its headwall fits the ground behind the site, and
laid as a carve relative to the lip: ground minus weight x (ground - min(ground, window)), the weight 1 inside the real
catchment and falling to 0 across `feather_m` at its divide, so no outline shows. Every choice is keyed on world
position, so overlapping tiles agree.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from sim import iceforms as IF

ROOT = Path(__file__).resolve().parent.parent
LIB = ROOT / "out" / "iceforms" / "cirque_library.npz"
SOURCES = ("lyngen", "lofoten", "jostedal", "milford")     # never yardsticks, and the yardsticks never sources
HALF = 224                                                 # window half-size in 8 m cells: 3.6 km square round the lip
DX = 8.0


# ---------------------------------------------------------------- 1. the library

def _catchment(recv_local, lip):
    """Cells of a window draining through the cell `lip` (flat index), by pointer jumping; `recv_local` is -1 at outlets."""
    n = recv_local.size
    r = np.where(recv_local < 0, np.arange(n), recv_local)
    r[lip] = lip
    for _ in range(14):
        r2 = r[r]
        if np.array_equal(r2, r):
            break
        r = r2
    return r == lip


def rim_membrane(z, catch):
    """The surface the ice cut into: Laplace's equation solved inside the catchment, with the ground just outside its divide
    (the rim, and the lip where the stream leaves) as the edge values. The cirque is what lies below it."""
    from scipy import sparse
    from scipy.sparse.linalg import spsolve
    ring = ndi.binary_dilation(catch, structure=ndi.generate_binary_structure(2, 1)) & ~catch
    idx = -np.ones(catch.shape, np.int64)
    ii, jj = np.nonzero(catch)
    idx[ii, jj] = np.arange(len(ii))
    n = len(ii)
    rows, cols, vals = [], [], []
    rhs = np.zeros(n)
    for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        ni, nj = ii + di, jj + dj
        k = idx[ni, nj]
        inn = k >= 0
        rows.append(np.arange(n)[inn])
        cols.append(k[inn])
        vals.append(-np.ones(inn.sum()))
        edge = ~inn
        rhs[edge] += z[ni[edge], nj[edge]]
    rows.append(np.arange(n))
    cols.append(np.arange(n))
    vals.append(np.full(n, 4.0))
    M = sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    u = spsolve(M.tocsc(), rhs)
    E = np.array(z, np.float64)
    E[ii, jj] = u
    return E


def straight_share(catch, run=16):
    """Share of the catchment's edge lying in straight axis-aligned runs of `run` cells or more: the router's edges across
    flat ground, not a real divide."""
    n = 0
    for edge, st in ((catch & ~np.roll(catch, 1, 0), [[0, 0, 0], [1, 1, 1], [0, 0, 0]]), (catch & ~np.roll(catch, -1, 0), [[0, 0, 0], [1, 1, 1], [0, 0, 0]]),
                     (catch & ~np.roll(catch, 1, 1), [[0, 1, 0], [0, 1, 0], [0, 1, 0]]), (catch & ~np.roll(catch, -1, 1), [[0, 1, 0], [0, 1, 0], [0, 1, 0]])):
        lab, k = ndi.label(edge, structure=np.array(st))
        if k:
            sz = np.bincount(lab.ravel())[1:]
            n += int(sz[sz >= run].sum())
    perim = int((catch & ~ndi.binary_erosion(catch)).sum())
    return n / max(perim, 1)


def detect(h, sea, cfg, source, log=print):
    """Cirque hollows in one real 8 m source: lips with a headwall arc behind, a gentle floor, 0.5 to 4 km2 drained."""
    dx = DX
    recv, area, _ = IF.flow(h, sea, dx)
    recv = recv.reshape(h.shape)
    A = area / 1e6
    hs = ndi.gaussian_filter(h, 2.0)
    ux, uy = IF.downslope(hs, dx, 200.0)
    s200 = IF.slope_deg(ndi.gaussian_filter(h, 100 / dx), dx)
    s40 = IF.slope_deg(ndi.gaussian_filter(h, 40 / dx), dx)
    rr, cc = np.mgrid[:h.shape[0], :h.shape[1]].astype(np.float32)
    bm = 600.0
    behind = ndi.map_coordinates(hs, [rr - uy * bm / dx, cc - ux * bm / dx], order=1, mode="nearest") - hs
    front = hs - ndi.map_coordinates(hs, [rr + uy * bm / dx, cc + ux * bm / dx], order=1, mode="nearest")
    del rr, cc
    lo, hi = cfg["area_km2"]
    cand = (A >= lo * 0.8) & (A <= hi) & (behind >= cfg["rise_min_m"]) & (front >= 40) & (s200 >= 8) & (s200 <= 34) & ~sea
    cand &= ndi.binary_erosion(~sea, iterations=int(500 / dx))
    ny, nx = h.shape
    m = HALF + 8
    cand[:m] = cand[-m:] = False
    cand[:, :m] = cand[:, -m:] = False
    pts = np.argwhere(cand)
    log(f"  {source}: {len(pts)} candidate lip cells")
    # score: the headwall arc (share of bearings within 100 deg of up-valley whose ground rises at 17 deg or more within 250 to 700 m)
    pi, pj = pts[:, 0].astype(np.float32), pts[:, 1].astype(np.float32)
    a0 = np.arctan2(-uy[cand], -ux[cand])
    z0 = hs[cand]
    angs = np.radians(np.arange(-100, 101, 10))
    hit = np.zeros(len(pts))
    for da in angs:
        ok = np.zeros(len(pts), bool)
        for d in (250.0, 350.0, 500.0, 700.0):
            z = ndi.map_coordinates(hs, [pi + np.sin(a0 + da) * d / dx, pj + np.cos(a0 + da) * d / dx], order=1, mode="nearest")
            ok |= (z - z0) >= 0.3 * d
        hit += ok
    arc = hit / len(angs)
    ordr = np.argsort(-arc, kind="stable")
    scored = [(arc[k], int(pts[k, 0]), int(pts[k, 1])) for k in ordr if arc[k] >= cfg["arc_min"]]
    log(f"  {source}: {len(scored)} with an arc")
    from skimage.measure import regionprops
    coarse = np.zeros(h.shape, bool)                  # one try per 80 m: neighbouring cells give the same catchment
    cands = []
    why = {}
    bad = lambda k: why.__setitem__(k, why.get(k, 0) + 1)
    ice_above = float(cfg.get("ice_above_m", {}).get(source, 1e9))
    for arc, i, j in scored:
        if coarse[i, j]:
            continue
        coarse[max(i - 10, 0):i + 11, max(j - 10, 0):j + 11] = True
        sub = A[i - 3:i + 4, j - 3:j + 4]
        di, dj = np.unravel_index(np.argmax(sub), sub.shape)
        li, lj = i - 3 + di, j - 3 + dj
        r0, c0 = li - HALF, lj - HALF
        sl = (slice(r0, r0 + 2 * HALF), slice(c0, c0 + 2 * HALF))
        if sea[li - 2:li + 3, lj - 2:lj + 3].any():
            bad("sea")
            continue
        gi, gj = np.divmod(recv[sl], nx)
        loc = np.where((recv[sl] >= 0) & (gi >= r0) & (gi < r0 + 2 * HALF) & (gj >= c0) & (gj < c0 + 2 * HALF),
                       (gi - r0) * (2 * HALF) + (gj - c0), -1).ravel()
        catch = _catchment(loc, HALF * 2 * HALF + HALF).reshape(2 * HALF, 2 * HALF)
        ar = catch.sum() * dx * dx / 1e6
        if (catch & sea[sl]).any():
            bad("sea")
            continue
        if ar < lo or ar > hi:
            bad("area")
            continue
        if catch[0].any() or catch[-1].any() or catch[:, 0].any() or catch[:, -1].any():
            bad("border")
            continue
        catch = ndi.binary_fill_holes(ndi.binary_closing(catch, iterations=2) | catch)
        rp = regionprops(catch.astype(np.uint8))[0]
        sol = float(rp.solidity)
        elong = float(rp.axis_major_length / max(rp.axis_minor_length, 1))
        if sol < cfg["solidity_min"] or elong > cfg["elong_max"]:
            bad("shape")
            continue
        if straight_share(catch) > cfg["straight_max"]:
            bad("straight")
            continue
        zw = h[sl].astype(np.float64)
        zl = float(h[li, lj])
        gentle = float((s40[sl][catch] < 18).mean())
        H = float(np.percentile(zw[catch], 95) - zl)
        flat = float((s40[sl][catch] < 4).mean())
        if H < cfg["rise_min_m"] or H > cfg["rise_max_m"] or gentle < cfg["floor_share_min"] or flat > cfg["flat_max"]:
            bad("hg")
            continue
        if (zw[catch] > ice_above).mean() > 0.10:
            bad("ice")                   # a glacier-covered top: the surface is ice, not rock
            continue
        q = arc * sol * min(gentle / 0.3, 1.0)
        cands.append((q, li, lj, catch, zw, zl, H, ar, arc, gentle, sol, elong))
    cands.sort(key=lambda c: -c[0])
    taken = np.zeros(h.shape, bool)
    sp = int(cfg["spacing_m"] / dx)
    out = []
    for q, li, lj, catch, zw, zl, H, ar, arc, gentle, sol, elong in cands:
        if taken[li, lj]:
            continue
        taken[max(li - sp, 0):li + sp + 1, max(lj - sp, 0):lj + sp + 1] = True
        E = rim_membrane(zw, catch)
        depth = np.where(catch, np.maximum(E - zw, 0.0), 0.0)     # metres below the rim's membrane: the excavation
        out.append(dict(z=(zw - zl).astype(np.float32), depth=depth.astype(np.float32), mask=catch,
                        axis=np.array([ux[li, lj], uy[li, lj]], np.float32), zl=zl, H=H, area=float(ar), arc=float(arc),
                        gentle=gentle, source=source, row=int(li), col=int(lj), solidity=sol, elong=elong))
    log(f"  {source}: {len(out)} windows kept; rejected {why}")
    return out


def build_library(log=print, cfg=None):
    """Cut the windows from the four sources and cache them: out/iceforms/cirque_library.npz."""
    from studies.iceforms.real import load
    cfg = cfg or IF.load_cfg()["cirques"].get("stamp", {})
    cfg = {**dict(area_km2=[0.1, 3.5], rise_min_m=300, rise_max_m=1000, flat_max=0.3, straight_max=0.3, spacing_m=500, arc_min=0.72, floor_share_min=0.07, solidity_min=0.68, elong_max=2.8, ice_above_m=dict(jostedal=1550, lyngen=1050, milford=1750, lofoten=900)), **cfg.get("detect", {})}
    wins = []
    for s in SOURCES:
        h, sea = load(s)
        t0 = time.time()
        wins += detect(h, sea, cfg, s, log)
        log(f"  {s}: {time.time() - t0:.0f} s")
    save_library(wins)
    log(f"library: {len(wins)} windows -> {LIB}")
    return wins


def save_library(wins, path=LIB):
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, z=np.stack([w["z"] for w in wins]), depth=np.stack([w["depth"] for w in wins]).astype(np.float32), mask=np.stack([w["mask"] for w in wins]),
                        axis=np.stack([w["axis"] for w in wins]), zl=np.array([w["zl"] for w in wins]), H=np.array([w["H"] for w in wins]),
                        area=np.array([w["area"] for w in wins]), arc=np.array([w["arc"] for w in wins]),
                        gentle=np.array([w["gentle"] for w in wins]), solidity=np.array([w["solidity"] for w in wins]), source=np.array([w["source"] for w in wins]),
                        row=np.array([w["row"] for w in wins]), col=np.array([w["col"] for w in wins]))


_LIBCACHE = {}


def load_library(path=LIB):
    path = Path(path)
    if path not in _LIBCACHE:
        if not path.exists():                     # a fresh checkout: cut the library from the real places (about 25 s)
            build_library()
        d = np.load(path)
        _LIBCACHE[path] = {k: d[k] for k in d.files}
    return _LIBCACHE[path]


# ---------------------------------------------------------------- 2. the stamp

def stamp(t, h, sed, sites, c, rep, lib=None, area=None):
    """Lay a real cirque at each site (the same outputs as sim.iceforms.cirques: h, sed, floor mask, info)."""
    dx = t["dx"]
    s = c.get("stamp", {})
    lib = lib or load_library()
    n_win = len(lib["H"])
    X, Y = t["XX"], t["YY"]
    out = h.copy()
    floor = np.zeros(h.shape, bool)
    info = []
    seed = t["seed"]
    area_site = area                                # drainage area (m2) on the ground, for the size of each site
    r = int(1.15 * HALF * DX * 1.35 / dx)           # reach of any window, rotated and stretched
    for (i, j, ux, uy, bearing) in sites:
        wx, wy = np.array([X[i, j]]), np.array([Y[i, j]])
        u = [IF.white(wx, wy, 1.0, seed + 61 + 2 * q)[0] for q in range(5)]
        As = (area_site[i, j] / 1e6) if area_site is not None else 1.5
        # the ground behind the site: the 95th percentile of the half-disc up-valley within 700 m, above the lip
        q0, q1, p0, p1 = max(i - 88, 0), min(i + 89, h.shape[0]), max(j - 88, 0), min(j + 89, h.shape[1])
        qy, qx = np.mgrid[q0:q1, p0:p1]
        dy, dxx = (qy - i) * dx, (qx - j) * dx
        back = (-(dxx * ux + dy * uy) > 0) & (np.hypot(dxx, dy) < 700.0)
        Hs = float(np.percentile(h[q0:q1, p0:p1][back], 95) - h[i, j])
        # the K windows nearest in catchment size and headwall height, one of them by the hash
        k = min(int(s.get("near", 12)), n_win)
        dist = float(s.get("area_weight", 0.3)) * np.abs(np.log(lib["area"] / max(As, 0.05))) + float(s.get("height_weight", 1.0)) * np.abs(np.log(lib["H"] / max(Hs, 100.0)))
        near = np.argsort(dist, kind="stable")[:k]
        w = int(near[min(int(u[0] * k), k - 1)])
        mirror = u[1] < 0.5
        stretch = 1.0 + (u[2] - 0.5) * 2 * float(s.get("across_var", 0.15))
        lo_h, hi_h = s.get("size_range", [0.85, 1.3])
        hs = lo_h + u[3] * (hi_h - lo_h)                          # horizontal scale, keyed on position
        r0, r1, c0, c1 = max(i - r, 0), min(i + r + 1, h.shape[0]), max(j - r, 0), min(j + r + 1, h.shape[1])
        yy, xx = np.mgrid[r0:r1, c0:c1].astype(np.float64)
        vx, vy = (xx - j) * dx, (yy - i) * dx                    # metres east, south of the lip
        # site frame: a up-valley (opposite to the down-slope), b across; window frame has its own axis
        a = -(vx * ux + vy * uy)
        b = -vx * uy + vy * ux
        if mirror:
            b = -b
        a, b = a / hs, b / (hs * stretch)                        # window-scale metres
        wax, way = lib["axis"][w]
        # window pixel from (a, b): the window's own up-valley unit is (-wax, -way); across is (-way, wax)
        px = HALF + (-a * wax - b * way) / DX
        py = HALF + (-a * way + b * wax) / DX
        coords = [py, px]
        D = ndi.map_coordinates(lib["depth"][w], coords, order=3, mode="constant", cval=0.0)
        D = np.maximum(D, 0.0)
        if D.max() < 20:
            continue
        win = out[r0:r1, c0:c1].copy()
        zl = h[i, j]
        # vertical fit: the ground's own 95th percentile over the footprint against the window's
        fp = D > 10
        if fp.sum() < 200:
            continue
        sv = float(np.clip(Hs / max(lib["H"][w], 1.0), *s.get("vert_clip", [0.7, 1.4])))
        cutm = sv * D
        if (cutm > 0.5).sum() * dx * dx < 0.08e6:
            continue
        out[r0:r1, c0:c1] = win - cutm
        wt = cutm
        gs = IF.slope_deg(out[r0:r1, c0:c1], dx)
        floor[r0:r1, c0:c1] |= (cutm > 1.0) & (gs < 14) & (a >= -50)
        cut = cutm > 2.0
        Hrel = float(win[cut].max() - zl)                  # crest of the carved ground above the lip
        L = float(np.ptp(a[cut]) * hs)
        Wd = float(np.ptp(b[cut]) * hs * stretch)
        info.append(dict(x_km=round(float(X[i, j]) / 1000, 2), y_km=round(float(Y[i, j]) / 1000, 2), floor_m=round(float(zl)),
                         length_m=round(L), width_m=round(Wd), height_m=round(Hrel), lh=round(L / max(Hrel, 1), 2),
                         faces_deg=round(bearing), window=w, source=str(lib["source"][w]), vscale=round(sv, 2), hscale=round(hs, 2),
                         mirror=bool(mirror)))
    carved = h - out
    sed = np.where(carved > 2, 0.0, sed)
    rep["cirques"] = info
    rep["cirque_n"] = len(info)
    return out, sed, floor, info


def window_stats(lib=None):
    """Length (up-valley from the lip), width, headwall height (95th percentile of the catchment above the lip), L/H and lip
    height of each library window: the same measure as `measure_carve`, so real cirques and ours sit side by side."""
    lib = lib or load_library()
    rows = []
    for k in range(len(lib["H"])):
        m = lib["mask"][k]
        ii, jj = np.nonzero(m)
        vx, vy = (jj - HALF) * DX, (ii - HALF) * DX
        ux, uy = lib["axis"][k]
        a, b = -(vx * ux + vy * uy), -vx * uy + vy * ux
        L, W, H = float(a.max() - min(a.min(), 0)), float(np.ptp(b)), float(lib["H"][k])
        rows.append(dict(source=str(lib["source"][k]), length_m=L, width_m=W, height_m=H, lh=L / H, floor_m=float(lib["zl"][k])))
    return rows


def measure_carve(before, after, sites, X, Y, dx=DX, thr=10.0):
    """Per site: the connected carve (more than `thr` m lowered) near the lip. Length up-valley from the lip, width across,
    height = 95th percentile of the old ground over it above the lip; L/H; lip height."""
    lab, _ = ndi.label((before - after) > thr)
    rows = []
    for (i, j, ux, uy, _b) in sites:
        r = int(150 / dx)
        near = lab[max(i - r, 0):i + r + 1, max(j - r, 0):j + r + 1]
        ids = np.unique(near[near > 0])
        if not len(ids):
            continue
        m = np.isin(lab, ids)
        yy, xx = np.ogrid[:m.shape[0], :m.shape[1]]
        m &= np.hypot(yy - i, xx - j) * dx < 1400.0          # a cirque, not the run of cirques joined along a wall
        ii, jj = np.nonzero(m)
        vx, vy = (jj - j) * dx, (ii - i) * dx
        a, b = -(vx * ux + vy * uy), -vx * uy + vy * ux
        zl = before[i, j]
        H = float(np.percentile(before[ii, jj], 95) - zl)
        L = float(a.max() - min(a.min(), 0))
        if m.sum() * dx * dx < 0.05e6 or H <= 0:
            continue
        rows.append(dict(x_km=round(float(X[i, j]) / 1000, 2), y_km=round(float(Y[i, j]) / 1000, 2), length_m=L, width_m=float(np.ptp(b)),
                         height_m=H, lh=L / H, floor_m=float(zl), km2=float(m.sum() * dx * dx / 1e6)))
    return rows


def montage(out, path=LIB, cols=6, km=3.6):
    """Every window on one sheet, hillshaded, the catchment outlined, the lip marked."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from sim import maps
    lib = load_library(path)
    n = len(lib["H"])
    rows = (n + cols - 1) // cols
    fig, ax = plt.subplots(rows, cols, figsize=(4.2 * cols, 4.5 * rows), dpi=80, squeeze=False)
    for a in ax.ravel():
        a.axis("off")
    for k, a in enumerate(ax.ravel()[:n]):
        z = lib["z"][k].astype(np.float64) + lib["zl"][k]
        a.imshow(maps.relief(z, np.zeros(z.shape, bool), DX, top=float(z.max())), interpolation="lanczos")
        a.contour(lib["mask"][k].astype(np.float32), levels=[0.5], colors="k", linewidths=0.8)
        a.plot([HALF], [HALF], "r+")
        ax_ = lib["axis"][k]
        a.arrow(HALF, HALF, ax_[0] * 60, ax_[1] * 60, color="r", width=2)
        a.set_title(f"{k} {lib['source'][k]} H{lib['H'][k]:.0f} A{lib['area'][k]:.2f} arc{lib['arc'][k]:.2f} fl{lib['gentle'][k]:.2f} s{lib['solidity'][k]:.2f}", fontsize=9)
    fig.tight_layout()
    fig.savefig(out, pil_kwargs=dict(quality=85))
    print(out)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "build":
        build_library()
    elif a and a[0] == "montage":
        montage(a[1])
