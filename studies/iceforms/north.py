"""All of North at 8 m with ice forms, tile by tile, resumable (PROPOSAL, iteration 6).

    python3 -m studies.iceforms.north run        # every 16 km tile holding North's land; a finished tile is skipped
    python3 -m studies.iceforms.north mosaic     # -> out/iceforms/L1_north.npz, seam check, numbers for North's land
    python3 -m studies.iceforms.north snow       # today's snow on the mosaic (and a 3 C colder what-if)

Tiles sit on a 16 km grid from x -96, y -96 km (world km); each is computed with its halo, so neighbours meet without
seams (each form is keyed on world position). A tile counts as finished when its .json holds the same config hash.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from sim import iceforms as IF

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "iceforms"
GRID = 16
X0, Y0 = -96, -96


def tiles(min_km2=1.0):
    d = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    m = (d["land_id"] == list(d["lands"]).index("north")) & (d["h"] > 0)
    r, c = np.nonzero(m)
    x = (float(d["x0"]) + (c + 0.5) * 64) / 1000
    y = (float(d["z0"]) + (r + 0.5) * 64) / 1000
    ix, iy = np.floor((x - X0) / GRID).astype(int), np.floor((y - Y0) / GRID).astype(int)
    out = []
    for (i, j) in sorted(set(zip(ix, iy))):
        if ((ix == i) & (iy == j)).sum() * 64 * 64 / 1e6 >= min_km2:
            out.append((int(X0 + i * GRID), int(X0 + (i + 1) * GRID), int(Y0 + j * GRID), int(Y0 + (j + 1) * GRID)))
    return out


def cfg_hash():
    return hashlib.sha256((ROOT / "config" / "iceforms.yaml").read_bytes() + (ROOT / "sim" / "iceforms.py").read_bytes()).hexdigest()[:12]


def name_of(b):
    return f"n_{b[0]}_{b[2]}".replace("-", "m")


def run():
    hh = cfg_hash()
    cfg = IF.load_cfg()
    T = time.time()
    for b in tiles():
        n = name_of(b)
        js = OUT / f"L1_{n}.json"
        if js.exists() and json.loads(js.read_text()).get("hash") == hh:
            print(f"{n}: done already", flush=True)
            continue
        p = IF.run(n, b, cfg, log=lambda *a: None)
        st = json.loads(js.read_text())
        st["hash"] = hh
        js.write_text(json.dumps(st, indent=1))
        print(f"{n} {b}: {st['seconds']:.0f} s, {st['peak_gb']:.1f} GB", flush=True)
    print(f"all tiles: {time.time() - T:.0f} s")


KEYS = ("h", "h64", "surf", "ocean", "lake", "bare", "sed", "cirque_floor", "moraine", "scour", "trough_fill", "kettle", "sill",
        "temp", "rain", "lat", "land_id", "lake64")


def mosaic():
    ts = tiles()
    xs = sorted({b[0] for b in ts}); ys = sorted({b[2] for b in ts})
    n = GRID * 1000 // 8
    W, H = (xs[-1] - xs[0] + GRID) * 1000 // 8, (ys[-1] - ys[0] + GRID) * 1000 // 8
    out = {}
    have = np.zeros((H, W), bool)
    for b in ts:
        d = np.load(OUT / f"L1_{name_of(b)}.npz")
        r0, c0 = (b[2] - ys[0]) * 1000 // 8, (b[0] - xs[0]) * 1000 // 8
        for k in KEYS:
            if k not in d.files:
                continue
            a = d[k]
            if k not in out:
                out[k] = np.zeros((H, W), a.dtype) if a.dtype != bool else np.zeros((H, W), bool)
                if k == "ocean":
                    out[k][:] = True
            out[k][r0: r0 + a.shape[0], c0: c0 + a.shape[1]] = a
        have[r0: r0 + n, c0: c0 + n] = True
    # seams: across each tile boundary, the step in h beyond the step the 64 m start already has
    land = ~out["ocean"] & have
    seam = []
    for x in xs[1:]:
        c = (x - xs[0]) * 1000 // 8
        ok = land[:, c - 1] & land[:, c]
        seam.append(np.abs((out["h"][:, c] - out["h"][:, c - 1]) - (out["h64"][:, c] - out["h64"][:, c - 1]))[ok])
    for y in ys[1:]:
        r = (y - ys[0]) * 1000 // 8
        ok = land[r - 1] & land[r]
        seam.append(np.abs((out["h"][r] - out["h"][r - 1]) - (out["h64"][r] - out["h64"][r - 1]))[ok])
    seam = np.concatenate(seam)
    d0 = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    north = out["land_id"] == list(d0["lands"]).index("north")
    nl = north & land
    km = 64 / 1e6
    gy, gx = np.gradient(np.where(out["ocean"], 0, out["h"]), 8.0)
    sdeg = np.degrees(np.arctan(np.hypot(gx, gy)))
    # NOT a seam test (neighbouring cells differ by real relief too); the seam test is an overlapping tile, see README
    stats = dict(tiles=len(ts), edge_step_excess_within_1m=round(float((seam <= 1).mean()), 4),
                 north_land_km2=round(float(nl.sum() * km), 1), highest_m=round(float(out["h"][nl].max())),
                 bare_share=round(float(out["bare"][nl & ~out["lake"]].mean()), 4), median_slope=round(float(np.median(sdeg[nl & ~out["lake"]])), 1),
                 lakes_km2=round(float((out["lake"] & north).sum() * km), 2), lakes_64m_km2=round(float((out["lake64"] & north).sum() * km), 2),
                 lakes_n=int(ndi.label(out["lake"] & north, np.ones((3, 3)))[1]),
                 cirque_floor_km2=round(float((out["cirque_floor"] > 0.5)[north].sum() * km), 2),
                 moraine_km2=round(float((out["moraine"] > 2)[north].sum() * km), 2),
                 scour_km2=round(float((out["scour"] > 0.4)[north].sum() * km), 1))
    reps = [json.loads((OUT / f"L1_{name_of(b)}.json").read_text()) for b in ts]
    stats["cirques"] = sum(r["report"].get("cirque_n", 0) for r in reps)
    stats["seconds_all_tiles"] = round(sum(r["seconds"] for r in reps))
    stats["peak_gb"] = max(r["peak_gb"] for r in reps)
    np.savez_compressed(OUT / "L1_north.npz", dx=8, x0=xs[0] * 1000.0, z0=ys[0] * 1000.0, **out)
    (OUT / "L1_north_stats.json").write_text(json.dumps(stats, indent=1))
    print(json.dumps(stats, indent=1))


def snow():
    from sim import snow as SN
    for cool, tag in ((0.0, ""),):                     # present climate only (Nick, 19 December: "keep Scotland")
        _, rep = SN.run(OUT / "L1_north.npz", cool_c=cool, tag=tag)


if __name__ == "__main__":
    {"run": run, "mosaic": mosaic, "snow": snow}[sys.argv[1]]()
