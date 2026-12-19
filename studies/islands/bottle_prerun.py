"""Bottle harbour built BEFORE the 8 m run (PROPOSAL, switched off; for pictures only).

    python3 -m studies.islands.bottle_prerun        ->  out/bottle/L0_64.npz, out/bottle/L0_64_presea.npz

The tuff rim (sim/bottle8.py, `bottle8:` settings) is drawn on an 8 m grid over the crater, averaged to 64 m and added
to PRIVATE COPIES of the two whole-map files the 8 m pass reads; the agreed files in out/planet are not touched. Then

    VANDIR_L0=out/bottle/L0_64.npz VANDIR_L0_PRESEA=out/bottle/L0_64_presea.npz \\
        python3 -m sim.islands_region x0,x1,y0,y1 NAME --no-reef

erodes the rim with the rest of the island (gullies, talus), and `python3 -m sim.bottle8 TILE --force --gap-only` cuts
the breach, its sill and fallen blocks into the eroded rim.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[2]


def main():
    from sim.bottle8 import build
    c = yaml.safe_load(open(ROOT / "config" / "islands.yaml"))["bottle8"]
    L = dict(np.load(ROOT / "out" / "planet" / "L0_64.npz"))
    P = dict(np.load(ROOT / "out" / "planet" / "L0_64_presea.npz"))
    DX, X0, Z0 = float(L["dx"]), float(L["x0"]), float(L["z0"])
    half = 4000.0
    cx, cy = c["centre_km"][0] * 1000, c["centre_km"][1] * 1000
    c0, c1 = int((cx - half - X0) / DX), int((cx + half - X0) / DX)
    r0, r1 = int((cy - half - Z0) / DX), int((cy + half - Z0) / DX)
    k = int(DX / 8)
    win = (slice(r0, r1), slice(c0, c1))
    up = lambda a, o: ndi.zoom(a.astype(np.float32), k, order=o)
    d8 = dict(h=up(L["h"][win], 1), ocean=up(L["ocean"][win].astype(np.uint8), 0) > 0, surf=up(L["surf"][win], 1),
              dx=8.0, x0=X0 + c0 * DX, z0=Z0 + r0 * DX)
    h8, _, stats = build(d8, c)
    delta = (h8 - d8["h"]).reshape(r1 - r0, k, c1 - c0, k).mean(axis=(1, 3))
    print(stats, "64 m change: max %.1f m, min %.1f m" % (delta.max(), delta.min()))
    L["h"] = L["h"].copy()
    L["h"][win] = L["h"][win] + delta
    L["ocean"] = L["ocean"].copy()
    L["ocean"][win] = L["ocean"][win] & ~(L["h"][win] > 0)
    P["h"] = P["h"].copy()
    P["h"][win] = P["h"][win] + delta
    out = ROOT / "out" / "bottle"
    out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out / "L0_64.npz", **L)
    np.savez_compressed(out / "L0_64_presea.npz", **P)
    print(out / "L0_64.npz", out / "L0_64_presea.npz")


if __name__ == "__main__":
    main()
