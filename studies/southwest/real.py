"""Fetch the South-west and South yardsticks at 8 m and measure their native resolution.

    python3 -m studies.southwest.real [name ...]   ->  out/southwest/real/<name>.npz, <name>.png, real.csv
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np

from studies.reference import fetch
from studies.relief.real import native_m
from studies.southwest.places import PLACES

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "southwest" / "real"


def load(name):
    d = np.load(OUT / f"{name}.npz")
    return d["h"].astype(np.float64), d["sea"]


def main(names):
    from sim import maps
    import matplotlib.pyplot as plt

    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for p in PLACES:
        if names and p["name"] not in names:
            continue
        s = float(p["size_km"])
        q = dict(name=p["name"], lat=p["lat"], lon=p["lon"], width_km=s, height_km=s, cell_m=8.0)
        r = fetch.build(q, 6, fetch.Stats())
        h = r["height"].astype(np.float32)
        sea = r["sea_filled"] | (h <= 0.0)
        if p["kind"] in ("lake", "fan"):              # ground below sea level (Assal, Enriquillo, Death Valley) is land here
            sea = r["sea_filled"]
        nat = native_m(np.where(sea, 0, np.nan_to_num(h)), 8.0)
        np.savez_compressed(OUT / f"{p['name']}.npz", h=h, sea=sea, native_m=nat, zoom=r["zoom"])
        top = float(max(np.nanmax(h), 300))
        img = maps.relief(np.where(sea, np.minimum(h, -0.5), h), sea, 8.0, top=top)
        plt.imsave(OUT / f"{p['name']}.png", img[::2, ::2])
        row = dict(name=p["name"], kind=p["kind"], zoom=int(r["zoom"]), native_m=round(nat),
                   land=round(float((~sea).mean()), 2), low_m=round(float(np.nanmin(h))), top_m=round(top))
        rows.append(row)
        print(row, flush=True)
    path = OUT / "real.csv"
    old = {}
    if path.exists():
        with open(path) as f:
            old = {r["name"]: r for r in csv.DictReader(f)}
    old.update({r["name"]: r for r in rows})
    if old:
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, list(next(iter(old.values()))))
            w.writeheader()
            w.writerows(old.values())


if __name__ == "__main__":
    main(sys.argv[1:])
