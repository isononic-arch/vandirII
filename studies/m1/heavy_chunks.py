"""How big do chunks get with trees and ground cover? A storage measurement, not a tree model.

Takes one land region of the M1 test world and adds a dense stand of simple trees (log trunks 15 to 35 m, crowns of
persistent leaves 3 to 5 blocks in radius) and ground plants, then measures every chunk: compressed size and how many
4 KiB sectors it needs. Writes the region so Paper can load it (studies/m1/README.md).

    python3 -m studies.m1.heavy_chunks OUT_DIR [trees_per_region]
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

from render import anvil, chunks
from render import testworld as tw

EXTRA = ["minecraft:oak_log", ("minecraft:oak_leaves", {"persistent": "true"}), "minecraft:spruce_log",
         ("minecraft:spruce_leaves", {"persistent": "true"}), "minecraft:short_grass", "minecraft:fern"]
PAL = chunks.Palette(tw.STATES + EXTRA)
OAK_LOG, OAK_LEAVES, SPRUCE_LOG, SPRUCE_LEAVES, GRASS_PLANT, FERN = range(len(tw.STATES), len(tw.STATES) + 6)


def forest(rx, rz, n_trees, seed=7):
    t = tw.terrain(tw.Map(), rx, rz, False)
    cols = tw.columns(t)
    top = t["top"]
    rng = np.random.default_rng(seed)
    y0, y1 = int(top.min()) - 2, int(top.max()) + 45
    vol = cols.layer(y0, y1 - y0)                                        # [y, z, x]
    grass = (t["surf"] == tw.GRASS) & (top > tw.WATER_TOP)
    zs, xs = np.nonzero(grass)
    pick = rng.choice(zs.size, size=min(n_trees, zs.size), replace=False)
    for k in pick:
        z, x = int(zs[k]), int(xs[k])
        spruce = rng.random() < 0.5
        h = int(rng.integers(15, 36))
        r = int(rng.integers(3, 6))
        log, leaves = (SPRUCE_LOG, SPRUCE_LEAVES) if spruce else (OAK_LOG, OAK_LEAVES)
        base = top[z, x] - y0
        cy = base + h - r
        za, zb, xa, xb = max(0, z - r), min(512, z + r + 1), max(0, x - r), min(512, x + r + 1)
        ya, yb = max(0, cy - r), min(vol.shape[0], cy + r + 2)
        Y, Z, X = np.ogrid[ya:yb, za:zb, xa:xb]
        ball = (Y - cy) ** 2 / (1.4 if spruce else 1.0) + (Z - z) ** 2 + (X - x) ** 2 <= r * r
        sub = vol[ya:yb, za:zb, xa:xb]
        sub[ball & (sub == tw.AIR)] = leaves
        vol[base + 1:min(vol.shape[0], base + h), z, x] = log
    # ground plants on a third of the open grass
    plants = grass & (rng.random(top.shape) < 0.35)
    zz, xx = np.nonzero(plants)
    above = top[zz, xx] + 1 - y0
    ok = vol[above, zz, xx] == tw.AIR
    vol[above[ok], zz[ok], xx[ok]] = np.where(rng.random(ok.sum()) < 0.7, GRASS_PLANT, FERN)
    newtop = np.maximum(cols.top, y0 + (vol != tw.AIR).shape[0] - 1 - np.argmax((vol != tw.AIR)[::-1], axis=0))

    def layer(ya, n):
        out = cols.layer(ya, n)
        lo, hi = max(ya, y0), min(ya + n, y1)
        if lo < hi:
            out[lo - ya:hi - ya] = vol[lo - y0:hi - y0]
        return out

    return chunks.RegionColumns(layer, newtop, cols.floor, cols.biome)


def main():
    out = Path(sys.argv[1])
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 6000
    out.mkdir(parents=True, exist_ok=True)
    rx, rz = -154, 47
    res = {}
    for label, trees in (("bare (as the test world)", 0), (f"forest, {n} trees", n)):
        t0 = time.time()
        cols = forest(rx, rz, trees)
        payloads, st = chunks.encode_region(rx, rz, cols, PAL)
        sizes = np.array([len(p) + 5 for p in payloads.values()])
        sectors = -(-sizes // 4096)
        if trees:
            anvil.write_region(out / anvil.region_name(rx, rz), payloads)
        res[label] = {"data_MiB": float(sizes.sum() / 2**20), "chunk_KiB_mean": float(sizes.mean() / 1024),
                      "chunk_KiB_p95": float(np.percentile(sizes, 95) / 1024),
                      "chunk_KiB_max": float(sizes.max() / 1024),
                      "share_of_chunks_over_4KiB": float((sectors > 1).mean()),
                      "file_MiB": float((sectors.sum() + 2) * 4096 / 2**20), "seconds": time.time() - t0}
        print(label, res[label], flush=True)
    (out / "heavy_chunks.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
