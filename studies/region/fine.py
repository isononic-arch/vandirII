"""Fine-relief numbers for a regional (8 m) tile, with the fine-relief study's measures, beside the real places.

    python3 -m studies.region.fine L0.npz L1_tile.npz x0,x1,y0,y1 [OUT.json]

x0,x1,y0,y1 (world km) is the window measured (the tile without its margin, or part of it). Measures come from
studies/relief/measure.py (the same code the study used): median and 90th percentile slope, share over 35 degrees,
spectral slope 0.2 to 10 km and 40 to 600 m, fine drainage density (channels from 0.01 km2), hilltop curvature, valley
shape, river concavity, grid bias. The real places (out/region/real_*_8.npz, studies/region/real.py) are cut to the
window's size from their middle, so a small window is judged against equally small real ground.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

from studies.region.measure import cut

ROOT = Path(__file__).resolve().parents[2]
KEYS = ["slope_med", "slope_p90", "steep35", "beta", "beta_fine", "dd_fine", "hilltop_curv", "valley_b", "theta", "grid_bias",
        "pits_per_km2", "hollow_share"]
REAL = ["paparoa", "oregon_perpetua", "big_sur"]


def numbers(h, sea, lake=None):
    from studies.relief.measure import measure
    m, _ = measure(np.asarray(h, np.float64), np.asarray(sea, bool), 8.0, lake)
    return {k: (round(float(m[k]), 4) if k in m and m[k] is not None and np.isfinite(m[k]) else None) for k in KEYS}


def real_numbers(ny, nx):
    """The real places cut to ny x nx cells from their middle (cached per size)."""
    cache = ROOT / "out" / "region" / f"real_fine_{ny}x{nx}.json"
    if cache.exists():
        return json.loads(cache.read_text())
    out = {}
    for name in REAL:
        d = np.load(ROOT / "out" / "region" / f"real_{name}_8.npz")
        h, sea = np.nan_to_num(d["h"]), d["sea"].astype(bool)
        a, b = min(ny, h.shape[0]), min(nx, h.shape[1])
        r0, c0 = (h.shape[0] - a) // 2, (h.shape[1] - b) // 2
        out[name] = numbers(h[r0:r0 + a, c0:c0 + b], sea[r0:r0 + a, c0:c0 + b])
    cache.write_text(json.dumps(out, indent=1))
    return out


def main(argv):
    l0, l1 = np.load(argv[0]), np.load(argv[1])
    box = tuple(float(v) * 1000 for v in argv[2].split(","))
    h1, s1 = cut(l1, box, "h"), cut(l1, box, "ocean").astype(bool)
    lake1 = (cut(l1, box, "riv_lake").astype(bool) & ~s1) if "riv_lake" in l1.files else None
    h0, s0 = cut(l0, box, "h", 3), cut(l0, box, "ocean", 1) > 0.5
    out = dict(tile=argv[1], box_km=[v / 1000 for v in box])
    out["64 m interpolated"] = numbers(h0, s0)
    out["8 m"] = numbers(h1, s1, lake1)
    out.update({"real " + k: v for k, v in real_numbers(*h1.shape).items()})
    js = json.dumps(out, indent=1)
    print(js)
    if len(argv) > 3:
        Path(argv[3]).write_text(js)
    return out


if __name__ == "__main__":
    main(sys.argv[1:])
