"""Fetch the real yardsticks for North's ice forms at 8 m.

    python3 -m studies.iceforms.real [name ...]   ->  out/iceforms/real/<name>.npz (h, sea, native_m)

Uses the fine-relief study's fetcher (terrarium tiles, cached under out/reference/tiles/). Licences: Kartverket (Norway)
CC BY 4.0, LINZ (New Zealand) CC BY 4.0, Ordnance Survey / EU-DEM (Great Britain) open licences, served by Mapzen/Tilezen
on AWS. Downloads stay out of git.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

from studies.iceforms.places import PLACES

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "iceforms" / "real"


def load(name):
    d = np.load(OUT / f"{name}.npz")
    return d["h"].astype(np.float64), d["sea"]


def main(names):
    from studies.relief.real import fetch_place, native_m
    OUT.mkdir(parents=True, exist_ok=True)
    for p in PLACES:
        if names and p["name"] not in names:
            continue
        f = OUT / f"{p['name']}.npz"
        if f.exists():
            continue
        h, sea, r = fetch_place(p)
        nm = native_m(h, 8.0)
        np.savez_compressed(f, h=h, sea=sea, native_m=nm, lat=p["lat"], lon=p["lon"])
        print(f"{p['name']}: {h.shape}, {np.nanmin(h):.0f} to {np.nanmax(h):.0f} m, sea {sea.mean():.0%}, native {nm:.0f} m", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
