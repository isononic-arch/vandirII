"""Fetch East's real places at 8 m and record how fine their data truly is.

    python3 -m studies.east.real [name ...]      ->  out/east/real/<name>.npz (h, sea, native_m), real.csv

Uses the fine-relief study's fetcher (studies/relief/real.py -> studies/reference/fetch.py, Mapzen terrarium tiles cached
under out/reference/tiles/). Downloads stay out of git.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np

from studies.east.places import PLACES, by_name
from studies.relief import real as rr

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "east" / "real"


def path(name):
    return OUT / f"{name}.npz"


def load(name):
    """Heights (m) and sea mask of a fetched place, fetching it first if needed."""
    if not path(name).exists():
        main([name])
    d = np.load(path(name))
    return d["h"].astype(np.float64), d["sea"]


def main(names):
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for p in PLACES:
        if names and p["name"] not in names:
            continue
        h, sea, r = rr.fetch_place(p, size_km=float(p.get("size_km", 16.0)))
        if p.get("inland"):                                       # dry ground below sea level (Death Valley) is not sea
            sea = np.asarray(r["sea_filled"], bool)
        nat = rr.native_m(np.where(sea, 0, h), 8.0)
        np.savez_compressed(path(p["name"]), h=h, sea=sea, zoom=r["zoom"], native_res_m=r["native_res_m"], native_m=nat)
        row = dict(name=p["name"], kind=p["kind"], role=p["role"], zoom=int(r["zoom"]), tile_res_m=round(float(r["native_res_m"]), 1),
                   native_m=round(nat), land=round(float((~sea).mean()), 2), low_m=round(float(np.nanmin(h))),
                   top_m=round(float(np.nanmax(h))), voids=int(np.isnan(h).sum()))
        rows.append(row)
        print(row, flush=True)
    if rows:
        f = OUT / "real.csv"
        old = {}
        if f.exists():
            with open(f) as fh:
                old = {r["name"]: r for r in csv.DictReader(fh)}
        old.update({r["name"]: r for r in rows})
        with open(f, "w", newline="") as fh:
            w = csv.DictWriter(fh, list(rows[0]))
            w.writeheader()
            w.writerows(old.values())


if __name__ == "__main__":
    main(sys.argv[1:])
