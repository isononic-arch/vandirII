"""Put a whole island land together from its 8 m tiles (PROPOSAL, iteration 8).

    python3 -m studies.islands.assemble LAND PREFIX [--feather 400] [--suffix _reef8]

Tiles are those of studies/islands/layout.py (`layout_<LAND>.csv`), run as out/region/L1_<PREFIX><n><suffix>.npz. Each
8 m cell is taken from the tile that OWNS it: the tile whose island unit (land and sea shallower than `layout8.shallow_m`
on the 64 m map) is nearest. Owner boundaries therefore lie midway between islands of different tiles, over sea deeper
than the reef and shore step reach, and no island is ever cut. Heights are blended over `feather` metres across owner
boundaries and towards each tile's box edge; outside every tile the 64 m map (bilinear) fills in. Classes (shore and
reef codes, rock units, the sea) come from the tile with the largest weight.

Writes out/islands/whole_<LAND>.npz (h, ocean, surf, shore8, units, owner; dx 8, x0, z0) and its .json.
"""
from __future__ import annotations

import csv
import json
import sys
import time
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

from sim.lime8 import smoothstep
from studies.islands.layout import units

ROOT = Path(__file__).resolve().parents[2]
DX = 8


def main(argv):
    land, prefix = argv[0], argv[1]
    feather = float(argv[argv.index("--feather") + 1]) if "--feather" in argv else 400.0
    suffix = argv[argv.index("--suffix") + 1] if "--suffix" in argv else "_reef8"
    t0 = time.time()
    cfg = yaml.safe_load(open(ROOT / "config" / "islands.yaml"))["layout8"]
    rows = list(csv.DictReader(open(ROOT / "studies" / "islands" / f"layout_{land}.csv")))
    boxes = {int(r["tile"]): [float(r[k]) * 1000 for k in ("x0_km", "x1_km", "y0_km", "y1_km")] for r in rows}
    L = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    D64, X64, Z64 = float(L["dx"]), float(L["x0"]), float(L["z0"])
    # owners on the 64 m grid: each unit belongs to the tile whose box holds it; every cell to the nearest unit's tile
    us = units(L, land, cfg["shallow_m"])
    ground = ~L["ocean"].astype(bool)
    lands = [str(s) for s in L["lands"]]
    lab, _ = ndi.label(ground | (L["h"] > -cfg["shallow_m"]))
    mine = ground & (L["land_id"] == lands.index(land))
    own64 = np.zeros(L["h"].shape, np.int16)
    for i in np.unique(lab[mine]):
        if i == 0:
            continue
        r, c = np.nonzero(lab == i)
        bx = [(X64 + c.min() * D64), (X64 + (c.max() + 1) * D64), (Z64 + r.min() * D64), (Z64 + (r.max() + 1) * D64)]
        for t, b in boxes.items():
            if b[0] <= bx[0] and bx[1] <= b[1] and b[2] <= bx[2] and bx[3] <= b[3]:
                own64[lab == i] = t
                break
    _, (iy, ix) = ndi.distance_transform_edt(own64 == 0, return_indices=True)
    owner64 = own64[iy, ix]
    # the whole raster: the union of the boxes
    X0 = int(np.floor(min(b[0] for b in boxes.values()) / DX)) * DX
    X1 = int(np.ceil(max(b[1] for b in boxes.values()) / DX)) * DX
    Z0 = int(np.floor(min(b[2] for b in boxes.values()) / DX)) * DX
    Z1 = int(np.ceil(max(b[3] for b in boxes.values()) / DX)) * DX
    ny, nx = (Z1 - Z0) // DX, (X1 - X0) // DX
    rows_ = (Z0 + (np.arange(ny) + 0.5) * DX - Z64) / D64 - 0.5
    cols_ = (X0 + (np.arange(nx) + 0.5) * DX - X64) / D64 - 0.5
    acc = np.zeros((ny, nx), np.float32)
    wsum = np.zeros((ny, nx), np.float32)
    best = np.zeros((ny, nx), np.float32)
    shore = np.zeros((ny, nx), np.uint8)
    unit = np.zeros((ny, nx), np.uint8)
    ocean = np.ones((ny, nx), bool)
    owner = np.zeros((ny, nx), np.int16)
    stats = dict(land=land, tiles={}, feather_m=feather)
    for t, b in boxes.items():
        path = ROOT / "out" / "region" / f"L1_{prefix}{t}{suffix}.npz"
        if not path.exists():
            stats["tiles"][t] = "missing"
            continue
        d = np.load(path)
        tx0, tz0 = int(d["x0"]), int(d["z0"])
        th, tw = d["h"].shape
        # the tile's box (its finished part) inside the whole raster
        c0, c1 = int((b[0] - X0) // DX), int((b[1] - X0) // DX)
        r0, r1 = int((b[2] - Z0) // DX), int((b[3] - Z0) // DX)
        tr0, tc0 = int((Z0 + r0 * DX - tz0) // DX), int((X0 + c0 * DX - tx0) // DX)
        sl = (slice(r0, r1), slice(c0, c1))
        tsl = (slice(tr0, tr0 + (r1 - r0)), slice(tc0, tc0 + (c1 - c0)))
        # owner of each cell of the box, at 8 m (nearest 64 m cell)
        R = np.clip(np.round(rows_[r0:r1]).astype(int), 0, owner64.shape[0] - 1)
        C = np.clip(np.round(cols_[c0:c1]).astype(int), 0, owner64.shape[1] - 1)
        mine_t = owner64[np.ix_(R, C)] == t
        din = ndi.distance_transform_edt(~mine_t) * DX                   # outside the tile's own region: distance to it
        edge = np.minimum.reduce([np.arange(r1 - r0)[:, None] * DX + 0 * np.arange(c1 - c0)[None, :],
                                  (r1 - r0 - 1 - np.arange(r1 - r0))[:, None] * DX + 0 * np.arange(c1 - c0)[None, :],
                                  np.arange(c1 - c0)[None, :] * DX + 0 * np.arange(r1 - r0)[:, None],
                                  (c1 - c0 - 1 - np.arange(c1 - c0))[None, :] * DX + 0 * np.arange(r1 - r0)[:, None]])
        w = (1 - smoothstep(din / feather)) * smoothstep(edge / feather)
        w = w.astype(np.float32)
        h = d["h"][tsl].astype(np.float32)
        acc[sl] += w * h
        wsum[sl] += w
        take = w > best[sl]
        best[sl] = np.where(take, w, best[sl])
        for arr, key in ((shore, "shore8"), (unit, "units")):
            if key in d.files:
                arr[sl] = np.where(take, d[key][tsl], arr[sl])
        sea_t = d["ocean"][tsl].astype(bool) | ((d["h"][tsl] < 0) & (d["surf"][tsl] <= 0.05))
        ocean[sl] = np.where(take, sea_t, ocean[sl])
        owner[sl] = np.where(take, t, owner[sl])
        stats["tiles"][t] = dict(land_km2=round(float((~sea_t & mine_t).sum() * DX * DX / 1e6), 2))
    # the 64 m map where no tile reaches
    Lh, Lo = L["h"].astype(np.float32), L["ocean"].astype(np.float32)
    h = acc
    for a in range(0, ny, 1024):                                     # in strips: about 1 GB less at the ring's size
        b = min(a + 1024, ny)
        Rr, Cc = np.meshgrid(rows_[a:b], cols_, indexing="ij")
        h64 = ndi.map_coordinates(Lh, [Rr, Cc], order=1, mode="nearest")
        o64 = ndi.map_coordinates(Lo, [Rr, Cc], order=0, mode="nearest") > 0.5
        wbg = np.clip(1 - wsum[a:b], 0, 1)
        h[a:b] = (acc[a:b] + wbg * h64) / np.maximum(wsum[a:b] + wbg, 1e-6)
        ocean[a:b] = np.where(best[a:b] > 0, ocean[a:b], o64) & ~(h[a:b] > 0)
    del wsum
    surf = np.where(ocean, 0.0, h).astype(np.float32)
    out = ROOT / "out" / "islands" / f"whole_{land}.npz"
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out, h=h.astype(np.float32), ocean=ocean, surf=surf, shore8=shore, units=unit, owner=owner,
                        dx=float(DX), x0=float(X0), z0=float(Z0))
    stats.update(box_km=[X0 / 1000, X1 / 1000, Z0 / 1000, Z1 / 1000], cells=int(ny * nx),
                 land_km2=round(float((~ocean).sum() * DX * DX / 1e6), 2),
                 land_in_tiles_km2=round(float((~ocean & (owner > 0)).sum() * DX * DX / 1e6), 2),
                 land_64m_km2=round(float(mine.sum() * D64 * D64 / 1e6), 2), seconds=round(time.time() - t0, 1))
    out.with_suffix(".json").write_text(json.dumps(stats, indent=1))
    print(json.dumps(stats))


if __name__ == "__main__":
    main(sys.argv[1:])
