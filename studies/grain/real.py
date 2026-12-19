"""Fetch the grid-grain yardsticks at 8 m (16 km boxes): python3 -m studies.grain.real [name ...] -> out/grain/real/<name>.npz"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

from studies.grain.places import PLACES
from studies.relief import real as rr

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "grain" / "real"


def load(name):
    f = OUT / f"{name}.npz"
    if not f.exists():
        main([name])
    d = np.load(f)
    return d["h"].astype(np.float64), d["sea"]


def main(names):
    OUT.mkdir(parents=True, exist_ok=True)
    for p in PLACES:
        if names and p["name"] not in names:
            continue
        h, sea, r = rr.fetch_place(p, size_km=16.0)
        np.savez_compressed(OUT / f"{p['name']}.npz", h=h, sea=sea, zoom=r["zoom"], native_res_m=r["native_res_m"])
        print(p["name"], h.shape, "zoom", r["zoom"], "sea share", round(float(sea.mean()), 3), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
