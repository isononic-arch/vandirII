"""North's and West's coasts beside the real coasts they are modelled on, drawn by the same renderer, and measured.

    python3 -m studies.planet.fjords [FILE.npz] [OUT.jpg]
        FILE defaults to out/planet/L0_64.npz; OUT to out/ice/fjords_vs_real.jpg (numbers to the same name, .md)

The world is about 1/4.2 of real length, so each real frame is 4.2 times wider than the simulated frame beside it.
Heights are not compressed, so both frames are tinted on the same height scale.

Measures (the same code for real and simulated ground; sea is h <= 0 for both, so lakes count as land):
  fjords /100 km   narrow sea arms (sea not reached by an open-sea disc 3 real km wide) longer than 3 real km, per
                   100 real km of coast; longest, in real km and in world km
  sinuosity        coast length over the length of the coast smoothed at 1 real km
  islands /100 km  islands per 100 real km of coast
  floor share      share of a valley cross-profile (+-1 real km) within 15 % of its relief above its lowest point
  lakes            share of land in flat patches (water) above sea level
Real lengths for the simulated frame are its world lengths times 4.2.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage as ndi
from skimage.measure import find_contours
from skimage.morphology import skeletonize

from sim import maps
from studies.planet import metrics as M

ROOT = Path(__file__).resolve().parents[2]
SCALE = 4.2
# real place, its centre as a share of the raster (x, y), simulated frame centre (world km), width (world km), titles
PAIRS = [("sunnmore", (0.5, 0.5), (-74, -64), 27, "Sunnmore, western Norway (112 km wide)", "North, west coast (27 km wide)"),
         ("lofoten", (0.5, 0.5), (-62, -78), 27, "Lofoten and Vesteralen (112 km wide)", "North, northern lobe (27 km wide)"),
         ("vancouver_island_south", (0.5, 0.5), (-68, -28), 27, "Southern Vancouver Island (125 km wide)", "West, the coastal range (27 km wide)")]


def frame(h, cell, cx, cy, wk, hk):
    """Window of `wk` x `hk` km centred on cell coordinates (cx, cy)."""
    n, m = int(wk * 1000 / cell), int(hk * 1000 / cell)
    r0, c0 = int(cy - m / 2), int(cx - n / 2)
    return h[max(r0, 0):r0 + m, max(c0, 0):c0 + n]


def narrow_arms(sea, cell):
    r = 1500 / cell                                   # an open-sea disc 3 real km across
    disc = np.hypot(*np.mgrid[-int(r) - 1:int(r) + 2, -int(r) - 1:int(r) + 2]) <= r
    arm = sea & ~ndi.binary_opening(sea, disc)
    lab, n = ndi.label(arm, np.ones((3, 3)))
    out = []
    for i, sl in enumerate(ndi.find_objects(lab), 1):
        km = skeletonize(lab[sl] == i).sum() * cell / 1000
        if km >= 3:
            out.append(km)
    return out


def floor_share(z, cell):
    """Median share of a valley cross-profile (+-2 real km across channels draining > 5 real km2) lying within 15 %
    of its relief above its lowest point. V valleys score about 0.1, U troughs 0.3 or more."""
    F = M.fields(z, z <= 0)
    rec, area = F["rec"], F["area"]
    ch = F["land"] & (area * (cell / M.DX) ** 2 > 5) & (rec >= 0)   # metrics gives km2 at its own 64 m cell
    ys, xs = np.nonzero(ch)
    if len(ys) == 0:
        return np.nan
    take = np.linspace(0, len(ys) - 1, min(1500, len(ys))).astype(int)
    ny, nx = z.shape
    half = 2000 / cell
    t = np.linspace(-half, half, 33)
    out = []
    for k in take:
        y, x = ys[k], xs[k]
        ry, rx = divmod(int(rec.ravel()[y * nx + x]), nx)
        n = np.hypot(ry - y, rx - x)
        yy, xx = y - t * (rx - x) / n, x + t * (ry - y) / n
        if yy.min() < 0 or xx.min() < 0 or yy.max() > ny - 1 or xx.max() > nx - 1:
            continue
        pr = ndi.map_coordinates(F["z"], [yy, xx], order=1)
        rel = pr.max() - pr.min()
        if rel >= 50:
            out.append(((pr - pr.min()) < 0.15 * rel).mean())
    return float(np.median(out)) if out else np.nan


def measure(h, cell):
    """Numbers for one frame; `cell` is the real-length size of a cell in metres."""
    sea = h <= 0
    land = ~sea
    L = sum(np.hypot(*np.diff(c, axis=0).T).sum() for c in find_contours(land.astype(float), 0.5)) * cell / 1000
    Ls = sum(np.hypot(*np.diff(c, axis=0).T).sum() for c in find_contours(ndi.gaussian_filter(land.astype(float), 1000 / cell), 0.5)) * cell / 1000
    lab, n = ndi.label(land, np.ones((3, 3)))
    sizes = np.bincount(lab.ravel())[1:]
    edge = set(np.unique(np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]])) - {0}
    isl = sum(1 for k in range(1, n + 1) if k not in edge and sizes[k - 1] >= 2)
    arms = narrow_arms(sea, cell)
    zi = np.round(h * 2) / 2
    flat = land & (zi > 1) & (ndi.maximum_filter(zi, 3) == ndi.minimum_filter(zi, 3))
    fl, nf = ndi.label(flat)
    big = np.bincount(fl.ravel())
    lakes = (np.isin(fl, np.nonzero(big >= 4)[0][1:]).sum() / max(land.sum(), 1)) if nf else 0.0
    return dict(fjords_per100km=len(arms) * 100 / max(L, 1e-9), longest_real_km=max(arms) if arms else 0.0,
                sinuosity=L / Ls if Ls > 0 else np.nan, islands_per100km=isl * 100 / max(L, 1e-9),
                floor_share=floor_share(h, cell), lakes=lakes)


def main(path=ROOT / "out" / "planet" / "L0_64.npz", out=ROOT / "out" / "ice" / "fjords_vs_real.jpg"):
    d = np.load(path)
    h, dx, x0, z0 = d["h"].astype(float), float(d["dx"]), float(d["x0"]) / 1000, float(d["z0"]) / 1000
    surf = d["surf"].astype(float) if "surf" in d.files else h
    lake = (h > 0) & (surf - h > 1)
    fig, ax = plt.subplots(len(PAIRS), 2, figsize=(15, 7.2 * len(PAIRS)), dpi=100)
    rows = []
    for i, (place, (fx, fy), (cx, cy), wk, t_real, t_sim) in enumerate(PAIRS):
        r = np.load(ROOT / "out" / "reference" / f"{place}.npz")
        rh, rdx = r["height"].astype(float), float(r["cell_m"])
        rwk = wk * SCALE
        rf = frame(rh, rdx, fx * rh.shape[1], fy * rh.shape[0], rwk, rwk * 0.8)
        sf = frame(h, dx, (cx - x0) * 1000 / dx, (cy - z0) * 1000 / dx, wk, wk * 0.8)
        lf = frame(lake, dx, (cx - x0) * 1000 / dx, (cy - z0) * 1000 / dx, wk, wk * 0.8)
        zf = np.where(lf, frame(surf, dx, (cx - x0) * 1000 / dx, (cy - z0) * 1000 / dx, wk, wk * 0.8), sf)
        ax[i, 0].imshow(maps.relief(rf, rf <= 0, rdx, top=1900))
        img = maps.relief(zf, sf <= 0, dx, top=1900)
        img[lf] = (0.30, 0.56, 0.77)
        ax[i, 1].imshow(img)
        ax[i, 0].set_title("REAL: " + t_real, fontsize=11)
        ax[i, 1].set_title("SIMULATED (proposal): " + t_sim, fontsize=11)
        for a in ax[i]:
            a.set_xticks([]); a.set_yticks([])
        rows.append((place, measure(rf, rdx)))
        rows.append((t_sim.split(" (")[0], measure(np.where(lf, np.maximum(zf, 1.0), sf), dx * SCALE)))
    fig.suptitle(f"Fjord coasts: real (left) and simulated (right). The world is about 1/{SCALE} of real length, so real frames are {SCALE} times wider.", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    fig.savefig(out, pil_kwargs={"quality": 88})
    keys = list(rows[0][1])
    lines = ["| frame | " + " | ".join(keys) + " |", "| --- " * (len(keys) + 1) + "|"]
    lines += [f"| {n} | " + " | ".join(f"{m[k]:.3g}" for k in keys) + " |" for n, m in rows]
    Path(out).with_suffix(".md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return rows


if __name__ == "__main__":
    a = sys.argv[1:]
    main(*([Path(a[0])] if a else []), *([Path(a[1])] if len(a) > 1 else []))
