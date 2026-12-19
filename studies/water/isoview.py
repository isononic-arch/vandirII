"""Isometric views of water scenes (Nick's wish: an isometric view wherever a picture is shown). PROPOSAL.

    python3 -m studies.water.isoview blocks OUT_DIR PICTURE.jpg X Z SIZE [--from se] [--exag 3] [--mode surface|drained]
    python3 -m studies.water.isoview real NAME PICTURE.jpg ROW COL SIZE_M [--from se] [--exag 3] [--mode surface|drained]
        [--hw HIGH_WATER_M]

blocks: the block writer's own column files (render/tile.py --water) for any set of written regions, painted by the
lead's iso() (studies/tile/iso.py) in the writer's own colours. real: a real place's elevation (studies/water/real.py)
read on to 1 m and painted in plain colours of the same kind (water up to mean sea level, mud flats and marsh by height
up to spring high water, ground by height), so ours and the real places can be set side by side at one scale.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from render.tile import Blocks, load_cfg
from render.tile_views import COLOUR
from sim.tectonics import ROOT
from studies.tile.iso import ANGLE, colours, iso, save

WATER_TOP = 62


def assemble_written(out_dir, x0, z0, x1, z1):
    """Columns of the written regions covering a block window (x0..x1, z0..z1)."""
    cfg = load_cfg()
    snames = list(cfg["styles"])
    rx0, rz0, rx1, rz1 = x0 // 512, z0 // 512, (x1 - 1) // 512, (z1 - 1) // 512
    nx, nz = (rx1 - rx0 + 1) * 512, (rz1 - rz0 + 1) * 512
    out = {}
    for rx in range(rx0, rx1 + 1):
        for rz in range(rz0, rz1 + 1):
            p = Path(out_dir) / "cols" / f"r.{rx}.{rz}.npz"
            if not p.exists():
                raise FileNotFoundError(f"region {rx},{rz} not written in {out_dir}")
            d = dict(np.load(p))
            u, inv = np.unique(d["style"], return_inverse=True)
            d["style"] = np.array([snames.index(str(v)) for v in u], np.uint8)[inv.reshape(512, 512)]
            for k in ("top", "wtop", "flow", "surf", "plant"):
                if k not in out:
                    out[k] = np.zeros((nz, nx), d[k].dtype)
                out[k][(rz - rz0) * 512:(rz - rz0 + 1) * 512, (rx - rx0) * 512:(rx - rx0 + 1) * 512] = d[k]
    oz, ox = z0 - rz0 * 512, x0 - rx0 * 512
    return {k: v[oz:oz + (z1 - z0), ox:ox + (x1 - x0)] for k, v in out.items()}


def blocks_view(out_dir, x, z, size, view="se", exag=3.0, mode="surface", px=1):
    pad = int(size * 0.25) if ANGLE[view] % 90 else 0
    half = size // 2
    a = assemble_written(out_dir, x - half - pad, z - half - pad, x + half + pad, z + half + pad)
    B = Blocks(load_cfg())
    rgb, h, wet = colours(a, B, mode)
    img = iso(h, rgb, wet, px=px, exag=exag, angle=ANGLE[view])
    if pad:
        w = int(size * px * 1.2)
        mid = img.shape[1] // 2
        img = img[:, max(mid - w // 2, 0):mid + w // 2]
    return img


def real_view(name, row, col, size_m, view="se", exag=3.0, mode="surface", hw=2.0, px=1):
    d = np.load(ROOT / "out" / "water" / "real" / f"{name}.npz")
    cell = float(d["cell_m"])
    pad = int(size_m * 0.25) if ANGLE[view] % 90 else 0
    n = int((size_m + 2 * pad) / cell)
    h = d["h"].astype(np.float64)
    r0, c0 = max(row - n // 2, 0), max(col - n // 2, 0)
    hh = h[r0:r0 + n, c0:c0 + n]
    hh = ndi.zoom(hh, cell, order=1)                                 # to 1 m
    top = np.rint(WATER_TOP + hh).astype(np.int32)
    wet = hh <= 0.0 if mode != "drained" else np.zeros(hh.shape, bool)
    rgb = np.empty(hh.shape + (3,), np.float32)
    grass = np.array(COLOUR.get("grass_block", (110, 160, 80)), np.float32)
    rgb[:] = grass
    rgb[(hh > hw - 0.5) & (hh <= hw + 0.1)] = (95, 140, 110)         # marsh
    rgb[(hh > 0.0) & (hh <= hw - 0.5)] = (165, 140, 105)             # mud and sand flats
    rgb[hh <= 0.0] = (150, 130, 100)
    hgt = np.where(wet, WATER_TOP, top)
    if mode != "drained":
        rgb[wet] = (62, 104, 180)
    img = iso(hgt, rgb, wet, px=px, exag=exag, angle=ANGLE[view])
    if pad:
        w = int(size_m * px * 1.2)
        mid = img.shape[1] // 2
        img = img[:, max(mid - w // 2, 0):mid + w // 2]
    return img


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=["blocks", "real"])
    ap.add_argument("src")
    ap.add_argument("picture")
    ap.add_argument("a", type=int)
    ap.add_argument("b", type=int)
    ap.add_argument("size", type=int)
    ap.add_argument("--from", dest="view", default="se", choices=sorted(ANGLE))
    ap.add_argument("--exag", type=float, default=3.0)
    ap.add_argument("--mode", default="surface", choices=["surface", "drained"])
    ap.add_argument("--hw", type=float, default=2.0)
    ap.add_argument("--title", default=None)
    g = ap.parse_args()
    if g.kind == "blocks":
        img = blocks_view(g.src, g.a, g.b, g.size, g.view, g.exag, g.mode)
    else:
        img = real_view(g.src, g.a, g.b, g.size, g.view, g.exag, g.mode, g.hw)
    save(img, g.picture, g.title)


if __name__ == "__main__":
    main()
