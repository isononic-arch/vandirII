"""Isometric views of the coast, ours as written blocks beside a real place at the same view (PROPOSAL).

    python3 -m studies.coast8.iso_views BLOCKS_DIR OUT_DIR X Z [--rx0 RX --rz0 RZ --regions N] [--real NAME[:row,col] ...]

Ours: studies/tile/iso.py on the block writer's column files (a box of N x N regions from RX, RZ with its ring of one
region, written with `render.tile write --only`), from the south-east, heights x3, with water and drained, at 1.2 km
and 500 m. Real: the lidar window of studies/coast8/real.py painted with the same iso() and a palette by height and
tide (sea, bare mud between low water and neap high water, marsh up to spring high water plus 0.3 m, land), at the
same scale and view.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from render.tile import load_cfg
from studies.coast8 import measure as M
from studies.coast8 import real as RL
from studies.tile import iso as ISO

SIZES = (1200, 500)


def ours(blocks, out_dir, x, z, rx0, rz0, n, exag=3.0):
    cfg = load_cfg()
    cfg["box"].update(rx0=rx0, rz0=rz0, regions=n)
    paths = []
    for size in SIZES:
        px = 1 if size > 800 else 2
        for mode in ("surface", "drained"):
            img = ISO.render(blocks, (x, z), size, "se", px, exag, mode, cfg=cfg)
            p = Path(out_dir) / f"iso_ours_{size}m_{mode}.jpg"
            what = "with water" if mode == "surface" else "water taken off"
            ISO.save(img, p, f"PROPOSAL  ours: {size} m across at block x {x}, z {z}, from the south-east, {what}, heights x{exag:g}")
            paths.append(p)
    return paths


def real_rgb(h, R):
    """Colours for a real height raster (m above mean sea level) with spring range R."""
    rgb = np.zeros(h.shape + (3,), np.float32)
    land = np.array([118, 150, 92], np.float32)
    rgb[:] = land
    rgb[h < 0.25 * R + 0.0] = (128, 108, 84)                        # bare mud: below neap high water
    marsh = (h >= 0.25 * R) & (h < 0.5 * R + 0.3)
    rgb[marsh] = (110, 140, 90)
    high = h > 40
    rgb[high] = (100, 120, 85)
    return rgb


def lidar_2m(name):
    """The place's 2 m lidar mosaic from the cache studies/coast8/real.py keeps (3DEP places only), or None."""
    import tifffile
    p = next(q for q in RL.PLACES if q["name"] == name)
    if p.get("src") == "terrarium":
        return None
    npx = int(round(p["km"] * 1000 / 2.0))
    full = np.zeros((npx, npx), np.float32)
    for i in range(0, npx, 1000):
        for j in range(0, npx, 1000):
            f = RL.OUT / "cache" / f"{name}_{i}_{j}_2.0.tif"
            if not f.exists():
                return None
            a = tifffile.imread(f).astype(np.float32)
            a = np.where(np.isfinite(a) & (np.abs(a) < 1e4), a, 0.0)
            full[i:i + 1000, j:j + 1000] = a[: npx - i, : npx - j]
    return full


def real(name, out_dir, R=3.0, exag=3.0, rc=None):
    p = next(q for q in RL.PLACES if q["name"] == name)
    msl = p.get("msl", RL.MSL)
    h = np.load(RL.OUT / f"{name}.npz")["h"].astype(np.float32) - msl
    water = M.sea_of(h, RL.flat_water(h + msl) & (np.abs(h) < 3.0))
    paths = []
    for size in SIZES:
        n = size // 8
        r, c = (h.shape[0] // 2, h.shape[1] // 2) if rc is None else rc
        sub = h[r - n // 2: r + n // 2, c - n // 2: c + n // 2]
        w = water[r - n // 2: r + n // 2, c - n // 2: c + n // 2]
        # to 1 m blocks: from the 2 m lidar where cached (each 2 m cell two blocks), else 8 m cells, nearest
        h2 = lidar_2m(name)
        if h2 is not None:
            r2, c2, n2 = r * 4, c * 4, n * 4
            s2 = h2[r2 - n2 // 2: r2 + n2 // 2, c2 - n2 // 2: c2 + n2 // 2] - msl
            w2 = np.repeat(np.repeat(w, 4, 0), 4, 1) | RL.flat_water(s2 + msl)
            hb = np.repeat(np.repeat(s2, 2, 0), 2, 1)
            wb = np.repeat(np.repeat(w2, 2, 0), 2, 1)
        else:
            hb = np.repeat(np.repeat(sub, 8, 0), 8, 1)
            wb = np.repeat(np.repeat(w, 8, 0), 8, 1)
        rgb = real_rgb(hb, R)
        top = np.round(hb).astype(np.float32)
        rgb[wb] = (62, 104, 180)
        top = np.where(wb, np.maximum(top, 0), top)
        px = 1 if size > 800 else 2
        img = ISO.iso(top, rgb, wb, px=px, exag=exag, angle=ISO.ANGLE["se"])
        out = Path(out_dir) / f"iso_real_{name}_{size}m.jpg"
        src = "terrarium tiles (CDEM)" if p.get("src") == "terrarium" else "USGS 3DEP lidar at 2 m"
        ISO.save(img, out, f"REAL: {p['note'].split(':')[0]}, {name} ({src}), {size} m across, from the south-east, heights x{exag:g}")
        paths.append(out)
    return paths


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("blocks")
    ap.add_argument("out_dir")
    ap.add_argument("x", type=int)
    ap.add_argument("z", type=int)
    ap.add_argument("--rx0", type=int, default=-164)
    ap.add_argument("--rz0", type=int, default=-56)
    ap.add_argument("--regions", type=int, default=3)
    ap.add_argument("--real", nargs="*", default=[])
    a = ap.parse_args()
    Path(a.out_dir).mkdir(parents=True, exist_ok=True)
    for p in ours(a.blocks, a.out_dir, a.x, a.z, a.rx0, a.rz0, a.regions):
        print(p)
    for spec in a.real:
        name, _, rc = spec.partition(":")
        for p in real(name, a.out_dir, rc=tuple(int(v) for v in rc.split(",")) if rc else None):
            print(p)


if __name__ == "__main__":
    main()
