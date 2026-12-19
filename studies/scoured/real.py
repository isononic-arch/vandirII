"""Fetch the real scoured ground onto an 8 m grid (PROPOSAL work).

    python3 -m studies.scoured.real [name ...]   ->  out/scoured/real/<name>.npz (h at 8 m, sea, src)

Uses the rock-fabric study's fetchers (studies/fabric/real.py). Lewis and Hardangervidda are taken from that study's
files when they exist. Downloads and rasters stay out of git.
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import numpy as np

from studies.fabric import real as F
from studies.scoured.places import PLACES

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "scoured" / "real"


def load(name):
    d = np.load(OUT / f"{name}.npz")
    return d["h"].astype(np.float64), d["sea"]


def main(names):
    OUT.mkdir(parents=True, exist_ok=True)
    for p in PLACES:
        if names and p["name"] not in names:
            continue
        f = OUT / f"{p['name']}.npz"
        if f.exists():
            continue
        old = F.OUT / f"{p['name']}.npz"
        if old.exists():
            shutil.copy(old, f)
        else:
            np.savez_compressed(f, **F.fetch(p))
        h, sea = load(p["name"])
        print(f"{p['name']}: {h.shape} {h[~sea].min():.0f}..{h.max():.0f} m, sea {sea.mean():.0%}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
