"""Measure simulated terrain against real terrain, tile by tile, with the same code for both.

    python3 -m studies.planet.metrics [--jobs 4] [--tile-km 24] [--dx 64]

Reads out/planet/L0_<dx>.npz (the whole-map run; 64 m by default) and out/reference/<place>.npz (64 m sets; for --dx 128 they
are block-averaged to 128 m so real and model are measured at the same cell size).
Writes out/planet/metrics/: metrics.csv, summary.md, distributions.png, lineaments_world.png, lineaments_real.png.

Method, in brief:
- Each source (a simulated landmass, or a real place) is cropped round its land. Flow routing, landform classes and
  lineaments are computed on the whole crop, so catchments are not cut at tile edges.
- Up to MAX_TILES square tiles (overlapping by at most half) of TILE_KM are then picked greedily where land is densest, and the tile
  metrics are measured inside them. A place's value is the median over its tiles; coast metrics and lineament
  densities use the whole crop.
- Sea is the sim's `ocean` mask, or for real data `sea_filled` or height <= 0 (flat fjord water at 0 m counts as sea).
  Sea is set to 0 m (the water surface) wherever heights are compared. Simulated lakes use their water surface.
"""
from __future__ import annotations

import argparse
import csv
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from sim.tectonics import load_config
from scipy import ndimage as ndi
from skimage.draw import line as draw_line
from skimage.graph import MCP_Geometric
from skimage.measure import find_contours
from skimage.morphology import reconstruction, skeletonize
from skimage.transform import probabilistic_hough_line

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "planet" / "metrics"
DX = 64.0
TILE_KM, MAX_TILES, MIN_LAND = 24, 6, 0.25
CHANNEL_KM2 = 1.0                       # drainage area that makes a channel (drainage density, concavity, Hack, spacing)
LOOK_M, FLAT_DEG = 1000.0, 1.0          # geomorphon look-up distance and flatness threshold
LINE_KM = (3, 5, 10)                    # straight-segment length classes
BANDS = (0, 50, 200, 500, 1000, 1500)   # hypsometry bands, m
REAL = ["yakushima", "kauai", "madeira", "tenerife", "corsica_north", "skye", "lofoten", "sunnmore", "faroe",
        "olympic", "vancouver_island_south", "chiloe", "tahiti", "bora_bora", "mallorca"]
# The sixth landmass was the old island arc, a box of 200 x 76 km that now holds South, the outer ring and the Kostati chain
# together. It is South, the one big southern island, with its box read from run.boxes in the config; the small islands of the
# chain, ring and trail go to whichever of the six boxes is nearest, as every other piece of land does.
# (PROPOSAL, 18 December 2026: the old name "arc" is gone from this table.)
LANDMASSES = {"north": (-90, -31, -90, -36), "west": (-84, -45, -45, -9), "vincentia": (-106, -96, -34, -18),
              "southwest": (-100, -46, -8, 42), "east": (-12, 62, -51, 31),
              "south": tuple(load_config()["run"]["boxes"]["south"])}   # x0, x1, y0, y1 in world km
OFF = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]

# Geomorphon forms (Jasiewicz and Stepinski 2013), rows = directions lower, columns = directions higher.
FL, PK, RI, SH, SP, SL, HL, FS, VL, PT = range(1, 11)
FORMS = np.zeros((9, 9), np.uint8)
for _r, _row in enumerate([[FL, FL, FL, FS, FS, VL, VL, VL, PT], [FL, FL, FS, FS, FS, VL, VL, VL], [FL, SH, SL, SL, HL, HL, VL],
                           [SH, SH, SL, SL, SL, HL], [SH, SH, SP, SL, SL], [RI, RI, SP, SP], [RI, RI, RI], [RI, RI], [PK]]):
    FORMS[_r, :len(_row)] = _row
CLASS5 = {"flat": (FL,), "summit": (PK,), "ridge": (RI,), "slope": (SH, SP, SL, HL, FS), "valley": (VL, PT)}


# ---------------------------------------------------------------- loading

def load_real(name):
    d = np.load(ROOT / "out" / "reference" / f"{name}.npz")
    h = d["height"].astype(np.float64)
    sea = d["sea_filled"] | (h <= 0)
    f = int(round(DX / float(d["cell_m"])))
    if f > 1:   # coarser run: block-average the real heights, a block is sea when most of it is
        ny, nx = h.shape[0] // f * f, h.shape[1] // f * f
        h = h[:ny, :nx].reshape(ny // f, f, nx // f, f).mean((1, 3))
        sea = sea[:ny, :nx].reshape(ny // f, f, nx // f, f).mean((1, 3)) > 0.5
        h = np.where(sea, np.minimum(h, 0), h)
        return h, sea
    assert float(d["cell_m"]) == DX
    return h, sea


def load_sim():
    d = np.load(ROOT / "out" / "planet" / f"L0_{DX:.0f}.npz")
    h, surf, sea = d["h"].astype(np.float64), d["surf"].astype(np.float64), d["ocean"]
    lake = ~sea & (surf - h > 1.0)
    return np.where(lake, surf, h), sea, float(d["x0"]), float(d["z0"])


def landmass_masks(sea, x0, z0):
    """Assign each simulated land component to the landmass box nearest its centre."""
    lab, n = ndi.label(~sea, np.ones((3, 3)))
    cen = ndi.center_of_mass(np.ones_like(lab), lab, range(1, n + 1))
    names = list(LANDMASSES)
    owner = np.zeros(n + 1, int)
    for i, (r, c) in enumerate(cen, 1):
        x, y = (x0 + (c + .5) * DX) / 1000, (z0 + (r + .5) * DX) / 1000
        dist = [max(b[0] - x, 0, x - b[1]) + max(b[2] - y, 0, y - b[3]) for b in LANDMASSES.values()]
        owner[i] = int(np.argmin(dist)) + 1
    return {nm: owner[lab] == k + 1 for k, nm in enumerate(names)}


def crop(land, margin, size):
    """Slices round the land, at least `size` cells across, clipped to the raster."""
    rows, cols = np.where(land.any(1))[0], np.where(land.any(0))[0]
    out = []
    for idx, n in ((rows, land.shape[0]), (cols, land.shape[1])):
        a, b = idx[0] - margin, idx[-1] + 1 + margin
        if b - a < size:
            a -= (size - (b - a)) // 2
            b = a + size
        if a < 0:
            a, b = 0, b - a
        if b > n:
            a, b = max(a - (b - n), 0), n
        out.append(slice(a, b))
    return tuple(out)


# ---------------------------------------------------------------- terrain fields

def shifted(a, dy, dx, fill):
    p = np.pad(a, 1, constant_values=fill)
    return p[1 + dy:1 + dy + a.shape[0], 1 + dx:1 + dx + a.shape[1]]


def route(z, out):
    """D8 flow on pit-filled heights. Outlets are sea cells and the raster edge.
    Returns receiver index (-1 for outlets), step length (m), drainage area (km2), longest upstream path (km),
    filled heights, and the number of cells left without a way down."""
    ny, nx = z.shape
    out = out.copy()
    out[0], out[-1], out[:, 0], out[:, -1] = True, True, True, True
    zf = reconstruction(np.where(out, z, z.max() + 1), z, method="erosion")
    lower = np.zeros(z.shape, bool)
    for dy, dx in OFF:
        lower |= shifted(zf, dy, dx, np.inf) < zf
    flat = ~out & ~lower
    z2 = zf.copy()
    if flat.any():   # tilt each filled flat towards its spill point, so flow crosses lakes
        seed = np.zeros_like(flat)
        for dy, dx in OFF:
            seed |= flat & ~shifted(flat, dy, dx, True) & (shifted(zf, dy, dx, np.nan) == zf)
        if seed.any():
            dist, _ = MCP_Geometric(np.where(flat, 1.0, np.inf)).find_costs(np.argwhere(seed))
            z2 = zf + 1e-6 * np.where(flat & np.isfinite(dist), dist + 1, 0)
    best, rec, step = np.zeros(z.shape), -np.ones(z.shape, np.int64), np.zeros(z.shape)
    idx = np.arange(z.size).reshape(z.shape)
    for dy, dx in OFF:
        d = DX * np.hypot(dy, dx)
        g = (z2 - shifted(z2, dy, dx, np.inf)) / d
        m = g > best
        best[m], rec[m], step[m] = g[m], idx[m] + dy * nx + dx, d
    rec[out] = -1
    sinks = int(((rec < 0) & ~out).sum())
    order = np.argsort(z2, axis=None)[::-1]
    order = order[rec.ravel()[order] >= 0].tolist()
    r_l, s_l = rec.ravel().tolist(), (step.ravel() / 1000).tolist()
    a, ln = [1.0] * z.size, [0.0] * z.size
    for i in order:
        r = r_l[i]
        a[r] += a[i]
        v = ln[i] + s_l[i]
        if v > ln[r]:
            ln[r] = v
    area = np.array(a).reshape(z.shape) * DX * DX / 1e6
    return rec, step, area, np.array(ln).reshape(z.shape), zf, sinks


def slope_deg(z):
    gy, gx = np.gradient(z, DX)
    return np.degrees(np.arctan(np.hypot(gx, gy)))


def geomorphon(z):
    n = int(round(LOOK_M / DX))
    ny, nx = z.shape
    z = z.astype(np.float32)
    zp = np.pad(z, n, mode="edge")
    plus, minus = np.zeros(z.shape, np.uint8), np.zeros(z.shape, np.uint8)
    for dy, dx in OFF:
        hi, lo = np.full(z.shape, -np.inf, np.float32), np.full(z.shape, np.inf, np.float32)
        for s in range(1, n + 1):
            t = (zp[n + dy * s:n + dy * s + ny, n + dx * s:n + dx * s + nx] - z) / np.float32(s * DX * np.hypot(dy, dx))
            np.maximum(hi, t, out=hi)
            np.minimum(lo, t, out=lo)
        sm = np.degrees(np.arctan(hi) + np.arctan(lo))
        plus += sm > FLAT_DEG
        minus += sm < -FLAT_DEG
    return FORMS[minus, plus]


def fields(z, sea):
    zs = np.where(sea, 0.0, z)
    rec, step, area, flen, zf, sinks = route(zs, sea)
    return dict(z=zs, sea=sea, land=~sea, slope=slope_deg(zs), rec=rec, step=step, area=area, flen=flen, zf=zf,
                sinks=sinks, gm=geomorphon(zs))


# ---------------------------------------------------------------- straight lines

def line_masks(F):
    land, gm = F["land"], F["gm"]
    edge = np.zeros(land.shape, bool)
    b = int(round(LOOK_M / DX))
    edge[:b], edge[-b:], edge[:, :b], edge[:, -b:] = True, True, True, True
    coast = land & ndi.binary_dilation(F["sea"], np.ones((3, 3)))
    coast[:2], coast[-2:], coast[:, :2], coast[:, -2:] = False, False, False, False
    return {"valley": skeletonize(land & np.isin(gm, (VL, PT, HL)) & ~edge),
            "ridge": skeletonize(land & np.isin(gm, (RI, PK, SP)) & ~edge),
            "coast": coast}


def straight_segments(mask, min_km=LINE_KM[0]):
    """Straight segments at least min_km long that stay within one pixel of the mask (probabilistic Hough on the
    mask widened by one pixel, then overlapping duplicates removed, longest first). Returns [(r0, c0, r1, c1, km)]."""
    wide = ndi.binary_dilation(mask, np.ones((3, 3)))
    segs = probabilistic_hough_line(wide, threshold=10, line_length=int(np.ceil(min_km * 1000 / DX)), line_gap=1,
                                    theta=np.linspace(-np.pi / 2, np.pi / 2, 720, endpoint=False), rng=0)
    segs = sorted(((p0[1], p0[0], p1[1], p1[0]) for p0, p1 in segs), key=lambda s: -np.hypot(s[2] - s[0], s[3] - s[1]))
    taken = np.zeros(mask.shape, bool)
    keep = []
    for r0, c0, r1, c1 in segs:
        rr, cc = draw_line(r0, c0, r1, c1)
        if taken[rr, cc].mean() > 0.5:
            continue
        on = wide[rr, cc].mean()
        if on < 0.98:     # gap allowance must not let a line jump across breaks
            continue
        keep.append((r0, c0, r1, c1, np.hypot(r1 - r0, c1 - c0) * DX / 1000))
        t = np.zeros(mask.shape, bool)
        t[rr, cc] = True
        taken |= ndi.binary_dilation(t, np.ones((5, 5)))
    return keep


def line_stats(lines, land_km2, prefix="lin"):
    out = {}
    for kind, segs in lines.items():
        L = np.array([s[4] for s in segs])
        for k in LINE_KM:
            out[f"{prefix}_{kind}_n{k}"] = (L >= k).sum() * 1000 / land_km2 if land_km2 > 0 else np.nan
        out[f"{prefix}_{kind}_km"] = L.sum() * 1000 / land_km2 if land_km2 > 0 else np.nan
    return out


# ---------------------------------------------------------------- tile metrics

def binned_fit(x, y, width=0.1, min_n=10):
    """Fit y = a + b x through the medians of y in bins of x. Returns slope, intercept, number of bins."""
    if x.size < 50 or x.max() - x.min() < 1.0:
        return np.nan, np.nan, 0
    edges = np.arange(x.min(), x.max() + width, width)
    i = np.digitize(x, edges)
    pts = [(np.median(x[i == k]), np.median(y[i == k])) for k in np.unique(i) if (i == k).sum() >= min_n]
    if len(pts) < 5:
        return np.nan, np.nan, len(pts)
    px, py = np.array(pts).T
    b, a = np.polyfit(px, py, 1)
    return b, a, len(pts)


def spectrum(z):
    ny, nx = z.shape
    yy, xx = np.mgrid[:ny, :nx]
    A = np.c_[xx.ravel(), yy.ravel(), np.ones(z.size)]
    z = z - (A @ np.linalg.lstsq(A, z.ravel(), rcond=None)[0]).reshape(z.shape)
    w = np.outer(np.hanning(ny), np.hanning(nx))
    P = np.abs(np.fft.fft2(z * w)) ** 2
    ky, kx = np.meshgrid(np.fft.fftfreq(ny, DX), np.fft.fftfreq(nx, DX), indexing="ij")
    K = np.hypot(kx, ky)
    band = (K >= 1 / 10000) & (K <= 1 / 200)
    edges = np.logspace(np.log10(1 / 10000), np.log10(1 / 200), 21)
    kc = np.sqrt(edges[1:] * edges[:-1])
    pr = np.array([P[(K >= a) & (K < b)].mean() if ((K >= a) & (K < b)).any() else np.nan for a, b in zip(edges[:-1], edges[1:])])
    ok = np.isfinite(pr) & (pr > 0)
    beta = -np.polyfit(np.log10(kc[ok]), np.log10(pr[ok]), 1)[0]
    # anisotropy: whitened power summed in 12 orientation sectors of the wave vector
    ang = np.mod(np.arctan2(ky, kx), np.pi)
    sec = np.minimum((ang / (np.pi / 12)).astype(int), 11)
    pw = (P * K ** beta)[band]
    s = np.bincount(sec[band], pw, 12)
    phi = (np.argmax(s) + 0.5) * np.pi / 12 + np.pi / 2          # ridges run across the strongest wave vector
    trend = np.degrees(np.arctan2(np.cos(phi), -np.sin(phi))) % 180   # compass bearing; rows run south
    return dict(beta=beta, aniso_ratio=s.max() / s.min(), ridge_trend_deg=trend), (kc, pr)


def coast_metrics(land, slope, notes):
    sea = ~land
    out = dict(coast_km=np.nan, coast_D=np.nan, coast_sinuosity=np.nan, islands_per100km=np.nan, cliff_share=np.nan, low_share=np.nan)
    coast = land & ndi.binary_dilation(sea, np.ones((3, 3)))
    coast[:1], coast[-1:], coast[:, :1], coast[:, -1:] = False, False, False, False
    L = sum(np.hypot(*np.diff(c, axis=0).T).sum() for c in find_contours(land.astype(float), 0.5)) * DX / 1000
    out["coast_km"] = L
    if L < 10 or coast.sum() < 100:
        notes.append("coast: under 10 km of coast in tile, coast metrics skipped")
        return out
    sizes = np.array([2, 4, 8, 16, 32])
    N = []
    for s in sizes:
        ny, nx = (coast.shape[0] // s) * s, (coast.shape[1] // s) * s
        N.append(coast[:ny, :nx].reshape(ny // s, s, nx // s, s).any((1, 3)).sum())
    out["coast_D"] = -np.polyfit(np.log(sizes), np.log(N), 1)[0]
    smooth = ndi.gaussian_filter(land.astype(float), 1000 / DX)
    Ls = sum(np.hypot(*np.diff(c, axis=0).T).sum() for c in find_contours(smooth, 0.5)) * DX / 1000
    out["coast_sinuosity"] = L / Ls if Ls > 0 else np.nan
    lab, n = ndi.label(land, np.ones((3, 3)))
    sizes_ = np.bincount(lab.ravel())[1:]
    edge_lab = set(np.unique(np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]])) - {0}
    inner = [k for k in range(1, n + 1) if k not in edge_lab and sizes_[k - 1] >= 2]
    n_isl = len(inner) - (1 if inner and not edge_lab and max(inner, key=lambda k: sizes_[k - 1]) else 0)
    out["islands_per100km"] = n_isl * 100 / L
    disc = np.hypot(*np.mgrid[-3:4, -3:4]) <= 200 / DX
    mx = ndi.maximum_filter(np.where(land, slope, 0), footprint=disc)[coast]
    out["cliff_share"], out["low_share"] = (mx > 20).mean(), (mx < 5).mean()
    return out


def tile_metrics(F, sl):
    land, z, slope = F["land"][sl], F["z"][sl], F["slope"][sl]
    notes = []
    zl = z[land]
    m = dict(land_km2=land.sum() * DX * DX / 1e6, land_frac=land.mean(), max_m=zl.max())
    edges = list(BANDS) + [np.inf]
    for a, b in zip(edges[:-1], edges[1:]):
        m[f"hyp_{a}_{b if np.isfinite(b) else 'up'}"] = ((zl >= a) & (zl < b)).mean() + ((zl < 0).mean() if a == 0 else 0)
    m["hyp_integral"] = (zl.mean() - zl.min()) / (zl.max() - zl.min())
    s = slope[land]
    m.update(slope_med=np.median(s), slope_p90=np.percentile(s, 90), flat2=(s < 2).mean(), flat5=(s < 5).mean())
    for km in (1, 5):
        n = int(round(km * 1000 / DX))
        r0, r1, c0, c1 = sl[0].start, sl[0].stop, sl[1].start, sl[1].stop    # use context beyond the tile edge
        pad = n
        big = F["z"][max(r0 - pad, 0):r1 + pad, max(c0 - pad, 0):c1 + pad]
        rel = ndi.maximum_filter(big, n) - ndi.minimum_filter(big, n)
        rel = rel[r0 - max(r0 - pad, 0):r0 - max(r0 - pad, 0) + (r1 - r0), c0 - max(c0 - pad, 0):c0 - max(c0 - pad, 0) + (c1 - c0)]
        m[f"relief{km}_med"] = np.median(rel[land])
    # drainage, from flow routed over the whole crop
    area, rec, step, flen, zf = F["area"][sl], F["rec"][sl], F["step"][sl], F["flen"][sl], F["zf"][sl]
    ch = land & (area >= CHANNEL_KM2) & (rec >= 0)
    m["dd_km_per_km2"] = step[ch].sum() / 1000 / m["land_km2"]
    rz = F["z"].ravel()[rec[ch]]
    S = (z[ch] - rz) / step[ch]
    ok = (S > 1e-4) & ~F["sea"].ravel()[rec[ch]]
    lA, lS = np.log10(area[ch][ok]), np.log10(S[ok])
    b, a, nb = binned_fit(lA, lS)
    m["theta"] = -b
    m["theta_scatter"] = np.std(lS - (a + b * lA)) if np.isfinite(b) else np.nan
    if not np.isfinite(b):
        notes.append("theta: channel areas span under a decade or too few channel cells")
    b, a, nb = binned_fit(np.log10(area[ch]), np.log10(np.maximum(flen[ch], DX / 1000)))
    m["hack_h"] = b
    if not np.isfinite(b):
        notes.append("hack: channel areas span under a decade")
    lev = np.percentile(zl, 75)
    cross = ch & (zf >= lev) & (F["zf"].ravel()[np.maximum(rec, 0)] < lev)
    L = sum(np.hypot(*np.diff(c, axis=0).T).sum() for c in find_contours(np.where(land, z, 0), lev)) * DX / 1000
    m["valley_spacing_km"] = L / cross.sum() if cross.sum() >= 3 else np.nan
    if cross.sum() < 3:
        notes.append("valley spacing: fewer than 3 channels cross the upper-quartile contour")
    sp, curve = spectrum(z)
    m.update(sp)
    g = F["gm"][sl][land]
    for k, v in CLASS5.items():
        m[f"gm_{k}"] = np.isin(g, v).mean()
    m["gm_ridge_valley"] = m["gm_ridge"] + m["gm_valley"]
    curves = dict(hyps=np.sort(zl)[::-1], slope_hist=np.histogram(s, bins=np.arange(0, 61, 1))[0] / s.size,
                  sa=(lA, lS), spec=curve)
    return m, notes, curves


def pick_tiles(land, n):
    """Greedy n x n windows, overlapping by at most half, with the most land, on a 1 km lattice."""
    step = max(int(1000 / DX), 1)
    ii = np.pad(land.cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    rs, cs = np.arange(0, land.shape[0] - n + 1, step), np.arange(0, land.shape[1] - n + 1, step)
    if rs.size == 0 or cs.size == 0:
        return []
    R, C = np.meshgrid(rs, cs, indexing="ij")
    frac = (ii[R + n, C + n] - ii[R, C + n] - ii[R + n, C] + ii[R, C]) / n / n
    picks = []
    while len(picks) < MAX_TILES:
        k = np.unravel_index(np.argmax(frac), frac.shape)
        f = frac[k]
        if f <= 0 or (picks and f < MIN_LAND):
            break
        r, c = R[k], C[k]
        picks.append((int(r), int(c), float(f)))
        frac[(np.abs(R - r) < n // 2) & (np.abs(C - c) < n // 2)] = -1     # tiles may overlap by up to half
    return picks


# ---------------------------------------------------------------- one source

def process(job):
    kind, name = job
    t0 = time.time()
    if kind == "sim":
        z, sea, x0, z0 = load_sim()
        mine = landmass_masks(sea, x0, z0)[name]
        sea = ~mine
    else:
        z, sea = load_real(name)
        mine, x0, z0 = ~sea, 0.0, 0.0
    n = int(round(TILE_KM * 1000 / DX))
    win = crop(mine, int(3000 / DX), n)
    z, sea = z[win], sea[win]
    F = fields(z, sea)
    oy, ox = win[0].start, win[1].start
    if kind == "sim":
        tokm = lambda r, c: ((x0 + (ox + c + .5) * DX) / 1000, (z0 + (oy + r + .5) * DX) / 1000)
    else:   # km east and south of the raster's centre
        H = np.load(ROOT / "out" / "reference" / f"{name}.npz")["height"].shape
        tokm = lambda r, c: ((ox + c + .5 - H[1] / 2) * DX / 1000, (oy + r + .5 - H[0] / 2) * DX / 1000)
    lines = {k: straight_segments(v) for k, v in line_masks(F).items()}
    rows, curves = [], []
    for i, (r, c, f) in enumerate(pick_tiles(F["land"], n)):
        sl = (slice(r, r + n), slice(c, c + n))
        m, notes, cv = tile_metrics(F, sl)
        if f < MIN_LAND:
            notes.insert(0, f"low land: best {TILE_KM} km tile is only {f:.0%} land")
        cx, cy = tokm(r + n / 2, c + n / 2)
        tl = {k: [s for s in v if r <= (s[0] + s[2]) / 2 < r + n and c <= (s[1] + s[3]) / 2 < c + n] for k, v in lines.items()}
        m.update(line_stats(tl, m["land_km2"]))
        rows.append(dict(source=kind, place=name, tile=i, cx_km=round(cx, 1), cy_km=round(cy, 1), **m, notes="; ".join(notes)))
        curves.append(cv)
    land_km2 = F["land"].sum() * DX * DX / 1e6
    cnotes = []
    whole = dict(source=kind, place=name, tile="all", land_km2=land_km2, **coast_metrics(F["land"], F["slope"], cnotes),
                 **line_stats(lines, land_km2), notes="; ".join([f"whole crop; {F['sinks']} undrained cells"] + cnotes))
    rows.append(whole)
    seg_km = {k: [(*tokm(s[0], s[1]), *tokm(s[2], s[3]), s[4]) for s in v] for k, v in lines.items()}
    shade = None
    if kind == "real":
        from sim import maps
        shade = maps.shade(F["z"][::2, ::2], 2 * DX, 1.6).astype(np.float32)
    return dict(kind=kind, name=name, rows=rows, curves=curves, lines=seg_km, shade=shade, extent=(*tokm(0, 0), *tokm(*z.shape)),
                seconds=time.time() - t0, cells=z.size)


# ---------------------------------------------------------------- reporting

SKIP_RANK = {"ridge_trend_deg", "land_km2", "land_frac", "coast_km"}
WHOLE = ("lin_", "coast_", "islands_", "cliff_", "low_")     # measured on the whole landmass or place, not per tile


def place_values(rows):
    """Median over a place's tiles for tile metrics; whole-crop values for lineaments."""
    out = {}
    for r in rows:
        key = (r["source"], r["place"])
        out.setdefault(key, {"tiles": []})
        if r["tile"] == "all":
            out[key].update({k: v for k, v in r.items() if k.startswith(WHOLE) or k == "land_km2"})
        else:
            out[key]["tiles"].append(r)
    metrics = [k for k in rows[0] if k not in ("source", "place", "tile", "cx_km", "cy_km", "notes") and not k.startswith(WHOLE)]
    for v in out.values():
        for k in metrics:
            if k == "land_km2":
                continue
            vals = np.array([t[k] for t in v["tiles"]], float)
            v[k] = np.nanmedian(vals) if np.isfinite(vals).any() else np.nan
    return out


def write_summary(res, path, runtime):
    rows = [r for x in res for r in x["rows"]]
    pv = place_values(rows)
    real = {k[1]: v for k, v in pv.items() if k[0] == "real"}
    sim = {k[1]: v for k, v in pv.items() if k[0] == "sim"}
    metrics = [k for k in rows[0] if k not in ("source", "place", "tile", "cx_km", "cy_km", "notes")]
    metrics += [k for k in rows[-1] if k.startswith(WHOLE) and k not in metrics]
    ranked, table = [], []
    for k in metrics:
        if k in SKIP_RANK:
            continue
        rv = np.array([v.get(k, np.nan) for v in real.values()], float)
        rv = rv[np.isfinite(rv)]
        if rv.size < 5:
            continue
        lo, hi, med = rv.min(), rv.max(), np.median(rv)
        spread = max(hi - lo, 1e-9)
        cells, exc = [], []
        for lm in LANDMASSES:
            v = sim[lm].get(k, np.nan)
            if not np.isfinite(v):
                cells.append("n/a")
                continue
            e = (v - hi) / spread if v > hi else (lo - v) / spread if v < lo else 0.0
            exc.append((e, lm, v))
            cells.append(f"**{v:.3g}{' ▲' if v > hi else ' ▼'}**" if e > 0 else f"{v:.3g}")
        table.append(f"| {k} | {lo:.3g} – {hi:.3g} ({med:.3g}) | " + " | ".join(cells) + " |")
        out = [x for x in exc if x[0] > 0]
        if out:
            ranked.append((len(out), sum(x[0] for x in out) / len(out), k, lo, hi, out))
    ranked.sort(key=lambda r: (-r[0], -r[1]))
    lm_head = " | ".join(LANDMASSES)
    L = [f"# Simulated terrain against {len(real)} real places", "",
         f"Tiles of {TILE_KM} x {TILE_KM} km at {DX:.0f} m, up to {MAX_TILES} per landmass or place, picked where land is densest. "
         "A value is the median over that source's tiles; coast metrics and lineament densities (`lin_*`, per 1000 km2 of land) use the whole landmass or place. "
         "Bold with ▲/▼: the simulated landmass is above/below every real place.", "",
         f"Run time {runtime:.0f} s.", "",
         "## Ranked differences", "",
         "Ranked by how many of the five landmasses fall outside the real range, then by how far outside (in units of the real range's width).", "",
         "| Rank | Metric | Real range | Outside | Landmass: value (distance) |", "| --- | --- | --- | --- | --- |"]
    for i, (n, e, k, lo, hi, out) in enumerate(ranked, 1):
        L.append(f"| {i} | {k} | {lo:.3g} – {hi:.3g} | {n}/5 | " + ", ".join(f"{lm}: {v:.3g} ({x:.2f})" for x, lm, v in out) + " |")
    L += ["", "## All metrics", "", f"| Metric | Real min – max (median) | {lm_head} |", "| --- | --- | " + " | ".join("---" for _ in LANDMASSES) + " |"]
    L += table
    L += ["", "## Sources, tiles and skipped metrics", "", "| Source | Tiles | Notes |", "| --- | --- | --- |"]
    for nm, v in real.items():
        L.append(f"| {nm} | {len(v['tiles'])} | " + "; ".join(sorted({t['notes'] for t in v['tiles'] if t['notes']})) + " |")
    for nm, v in sim.items():
        L.append(f"| sim {nm} | {len(v['tiles'])} | " + "; ".join(sorted({t['notes'] for t in v['tiles'] if t['notes']})) + " |")
    path.write_text("\n".join(L) + "\n")
    return ranked, pv


def write_csv(res, path):
    rows = [r for x in res for r in x["rows"]]
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.5g}" if isinstance(v, (float, np.floating)) else v) for k, v in r.items()})


def figure(res, pv, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = dict(zip(LANDMASSES, ["#c0392b", "#e67e22", "#d4a017", "#8e44ad", "#2471a3", "#16a085"]))
    fig = plt.figure(figsize=(18, 20), dpi=100)
    gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 1.6])
    ax = [fig.add_subplot(gs[i // 3, i % 3]) for i in range(6)]

    def style(x):
        return (dict(color=col[x["name"]], lw=2.2, zorder=3, label=f"sim {x['name']}") if x["kind"] == "sim"
                else dict(color="0.6", lw=0.9, zorder=1))
    for x in res:
        if not x["curves"]:
            continue
        st = style(x)
        hs = np.concatenate([c["hyps"] for c in x["curves"]])
        hs = np.sort(hs)[::-1]
        ax[0].plot(np.linspace(0, 1, hs.size), (hs - hs.min()) / (hs.max() - hs.min()), **st)
        sh = np.mean([c["slope_hist"] for c in x["curves"]], 0)
        ax[1].plot(np.arange(0.5, 60), np.cumsum(sh), **st)
        lA = np.concatenate([c["sa"][0] for c in x["curves"]])
        lS = np.concatenate([c["sa"][1] for c in x["curves"]])
        if lA.size > 50:
            e = np.arange(lA.min(), lA.max(), 0.15)
            i = np.digitize(lA, e)
            pts = np.array([(np.median(lA[i == k]), np.median(lS[i == k])) for k in np.unique(i) if (i == k).sum() >= 10])
            ax[2].plot(10 ** pts[:, 0], 10 ** pts[:, 1], **st)
        kc = x["curves"][0]["spec"][0]
        pr = np.exp(np.nanmean([np.log(c["spec"][1]) for c in x["curves"]], 0))
        ax[3].plot(1 / kc / 1000, pr * kc ** 2, **st)
    ax[0].set(xlabel="share of land above", ylabel="relative height", title="Hypsometric curves")
    ax[1].set(xlabel="slope (deg)", ylabel="share of land flatter", title="Slope distribution (cumulative)")
    ax[2].set(xscale="log", yscale="log", xlabel="drainage area (km2)", ylabel="channel slope", title="Slope-area (binned medians)")
    ax[3].set(xscale="log", yscale="log", xlabel="wavelength (km)", ylabel="power x k^2", title="Height spectrum (k^2-whitened)")
    ax[3].invert_xaxis()
    ax[0].legend(fontsize=9)
    # landform classes and relief, per source
    names = [x["name"] for x in res]
    keyof = {x["name"]: (x["kind"], x["name"]) for x in res}
    gmc = ["flat", "summit", "ridge", "slope", "valley"]
    colors = ["#f1e4b3", "#7b241c", "#c0392b", "#aab7b8", "#2e86c1"]
    bottom = np.zeros(len(names))
    for c, cc in zip(gmc, colors):
        v = np.array([pv[keyof[n]][f"gm_{c}"] for n in names])
        ax[4].barh(range(len(names)), v, left=bottom, color=cc, label=c)
        bottom += v
    ax[4].set_yticks(range(len(names)), [("SIM " if keyof[n][0] == "sim" else "") + n for n in names], fontsize=8)
    ax[4].legend(fontsize=8, ncol=5, loc="lower center", bbox_to_anchor=(0.5, 1.0))
    ax[4].set_xlabel("share of land (geomorphon, 1 km look-up)")
    r1 = [pv[keyof[n]]["relief1_med"] for n in names]
    r5 = [pv[keyof[n]]["relief5_med"] for n in names]
    ax[5].scatter(r1, r5, c=[col[n] if keyof[n][0] == "sim" else "0.6" for n in names], s=40)
    for n, a, b in zip(names, r1, r5):
        ax[5].annotate(n, (a, b), fontsize=7)
    ax[5].set(xlabel="median relief in 1 km window (m)", ylabel="median relief in 5 km window (m)", title="Local relief")
    # strip chart of every ranked metric, scaled to the real range
    sx = fig.add_subplot(gs[2, :])
    ms = [k for k in next(iter(pv.values())) if k not in ("tiles",) and k not in SKIP_RANK]
    ms = [k for k in ms if np.isfinite([v.get(k, np.nan) for v in pv.values()]).sum() > 5]
    for j, k in enumerate(ms):
        rv = np.array([v.get(k, np.nan) for kk, v in pv.items() if kk[0] == "real"], float)
        lo, hi = np.nanmin(rv), np.nanmax(rv)
        sc = lambda v: (v - lo) / (hi - lo) if hi > lo else 0.5
        sx.scatter([sc(v) for v in rv], [j] * rv.size, color="0.6", s=14)
        for lm in LANDMASSES:
            v = pv[("sim", lm)].get(k, np.nan)
            if np.isfinite(v):
                sx.scatter([np.clip(sc(v), -1.5, 2.5)], [j], color=col[lm], s=40, marker="D", zorder=3)
    sx.axvspan(0, 1, color="0.93", zorder=0)
    sx.set_yticks(range(len(ms)), ms, fontsize=7)
    sx.set_xlim(-1.6, 2.6)
    sx.set_xlabel("position in the real range (0 = lowest real place, 1 = highest; clipped at -1.5 and 2.5). Grey dots: real places")
    sx.invert_yaxis()
    fig.suptitle("Simulated landmasses (colour) against 15 real places (grey)", fontsize=16, weight="bold", x=0.02, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.975))
    fig.savefig(path)
    plt.close(fig)


def lineament_png(res, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from sim import maps
    z, sea, x0, z0 = load_sim()
    img = maps.shade(np.where(sea, 0, z), DX, 1.6)
    img = np.where(sea, 0.25 + 0.0 * img, 0.35 + 0.65 * img)
    ny, nx = z.shape
    fig, ax = plt.subplots(figsize=(22, 19.4), dpi=110)
    rr, cc = np.nonzero(~sea)   # frame the land with a 5 km margin, so no island (New Vincentia sits west of -100) is cut off
    xl0, xl1 = (x0 + cc.min() * DX) / 1000 - 5, (x0 + (cc.max() + 1) * DX) / 1000 + 5
    yl0, yl1 = (z0 + rr.min() * DX) / 1000 - 5, (z0 + (rr.max() + 1) * DX) / 1000 + 5
    ax.imshow(img, cmap="gray", vmin=0, vmax=1, extent=[x0 / 1000, (x0 + nx * DX) / 1000, (z0 + ny * DX) / 1000, z0 / 1000])
    cols = {"valley": "#1f77ff", "ridge": "#ff3b30", "coast": "#ffd60a"}
    for x in res:
        if x["kind"] != "sim":
            continue
        for k, segs in x["lines"].items():
            for xa, ya, xb, yb, km in segs:
                ax.plot([xa, xb], [ya, yb], color=cols[k], lw=1.0 + 0.5 * sum(km >= t for t in LINE_KM), alpha=0.9)
    for k, c in cols.items():
        ax.plot([], [], color=c, lw=2.5, label=f"straight {k} segment")
    ax.legend(loc="upper right", fontsize=12)
    ax.set(xlabel="world x (km east)", ylabel="world y (km south)", xlim=(xl0, xl1), ylim=(yl1, yl0))
    ax.set_title(f"Straight segments of {LINE_KM[0]} km or longer staying within 1 pixel ({DX:.0f} m); thicker = longer than 5 and 10 km", fontsize=14, loc="left")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def lineament_real_png(res, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    reals = [x for x in res if x["kind"] == "real"]
    fig, axs = plt.subplots(3, 5, figsize=(25, 15), dpi=80)
    cols = {"valley": "#1f77ff", "ridge": "#ff3b30", "coast": "#ffd60a"}
    for ax, x in zip(axs.ravel(), reals):
        xa, ya, xb, yb = x["extent"]
        ax.imshow(x["shade"], cmap="gray", extent=[xa, xb, yb, ya])
        for k, segs in x["lines"].items():
            for a, b, c, d, km in segs:
                ax.plot([a, c], [b, d], color=cols[k], lw=1 + 0.5 * sum(km >= t for t in LINE_KM))
        ax.set_title(x["name"])
    fig.suptitle(f"Straight segments in real places ({DX:.0f} m cells; axes in km from each frame's centre or corner)", fontsize=14)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    global TILE_KM, DX
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--tile-km", type=int, default=TILE_KM)
    ap.add_argument("--dx", type=float, default=DX, help="cell size in metres of the whole-map file out/planet/L0_<dx>.npz")
    a = ap.parse_args(argv)
    TILE_KM, DX = a.tile_km, a.dx
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    jobs = [("sim", n) for n in LANDMASSES] + [("real", n) for n in REAL]
    with ProcessPoolExecutor(a.jobs) as ex:
        res = list(ex.map(process, jobs))
    for x in res:
        print(f"{x['kind']:4s} {x['name']:24s} {x['cells'] / 1e6:5.2f} Mcells {len(x['curves'])} tiles {x['seconds']:6.1f} s")
    t1 = time.time() - t0
    write_csv(res, OUT / "metrics.csv")
    ranked, pv = write_summary(res, OUT / "summary.md", t1)
    figure(res, pv, OUT / "distributions.png")
    lineament_png(res, OUT / "lineaments_world.png")
    lineament_real_png(res, OUT / "lineaments_real.png")
    lines = [(k, *s) for x in res if x["kind"] == "sim" for k, v in x["lines"].items() for s in v]
    with open(OUT / "lineaments_sim.csv", "w") as f:
        f.write("landmass,kind,x0_km,y0_km,x1_km,y1_km,length_km\n")
        for x in res:
            if x["kind"] == "sim":
                for k, v in x["lines"].items():
                    for s in sorted(v, key=lambda s: -s[4]):
                        f.write(f"{x['name']},{k}," + ",".join(f"{q:.2f}" for q in s) + "\n")
    print(f"measure {t1:.0f} s, total {time.time() - t0:.0f} s; {len(lines)} straight segments in the sim")
    for i, (n, e, k, lo, hi, out) in enumerate(ranked[:15], 1):
        print(f"{i:2d} {k:24s} real {lo:.3g}..{hi:.3g}  " + ", ".join(f"{lm} {v:.3g}" for _, lm, v in out))


if __name__ == "__main__":
    main()
