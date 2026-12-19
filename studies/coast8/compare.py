"""Ours beside real coasts at the same scale and colours (PROPOSAL).

    python3 -m studies.coast8.compare TILE_coast.npz OUT.jpg "ours label:x_km,y_km" ... -- real_name:row,col ...

Each panel is a 3 km square at 8 m, coloured and shaded the same way (studies/coast8/pictures.py `land_rgb`), with the
waterline at mean sea level (real lidar: NAVD88 + 1.1 m). The sea is one colour in both: the lidar holds no sea floor. Ours on the top row, real places on the bottom row.
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from studies.coast8 import pictures as PI
from studies.coast8 import real as RL

SIZE_KM = 3.0


def ours(d, x_km, y_km):
    dx = float(d["dx"])
    n = int(SIZE_KM * 1000 / dx)
    c = int((x_km * 1000 - float(d["x0"])) / dx) - n // 2
    r = int((y_km * 1000 - float(d["z0"])) / dx) - n // 2
    return d["h"][r:r + n, c:c + n].astype(np.float32), d["ocean"][r:r + n, c:c + n]


def real(name, rc=None):
    h = np.load(RL.OUT / f"{name}.npz")["h"].astype(np.float32) - RL.MSL
    sea = RL.M.sea_of(h, RL.flat_water(h + RL.MSL))
    n = int(SIZE_KM * 1000 / 8)
    if rc is None:
        r, c = h.shape[0] // 2 - n // 2, h.shape[1] // 2 - n // 2
    else:
        r, c = rc
    return np.where(sea, np.minimum(h, -0.5), h)[r:r + n, c:c + n], sea[r:r + n, c:c + n]


def main(argv):
    path, out = argv[0], Path(argv[1])
    rest = argv[2:]
    k = rest.index("--") if "--" in rest else len(rest)
    ours_spec, real_spec = rest[:k], rest[k + 1:]
    d = np.load(path, allow_pickle=True)
    ncol = max(len(ours_spec), len(real_spec))
    fig, ax = plt.subplots(2, ncol, figsize=(4.2 * ncol, 8.8))
    ax = np.atleast_2d(ax)
    for a in ax.ravel():
        a.set_axis_off()
    for i, s in enumerate(ours_spec):
        lab, xy = s.split(":")
        x, y = (float(v) for v in xy.split(","))
        h, o = ours(d, x, y)
        ax[0, i].imshow(PI.land_rgb(h, o, 8.0, flat_sea=True), extent=(0, SIZE_KM, SIZE_KM, 0))
        ax[0, i].set_title(f"OURS (PROPOSAL): {lab}\n({x:g}, {y:g})", fontsize=9)
    for i, s in enumerate(real_spec):
        name, _, rc = s.partition(":")
        h, o = real(name, tuple(int(v) for v in rc.split(",")) if rc else None)
        ax[1, i].imshow(PI.land_rgb(h, o, 8.0, flat_sea=True), extent=(0, SIZE_KM, SIZE_KM, 0))
        note = next(p["note"] for p in RL.PLACES if p["name"] == name)
        src = next(p.get("src", "") for p in RL.PLACES if p["name"] == name)
        data = "terrarium tiles: CDEM or LINZ" if src == "terrarium" else "USGS 3DEP lidar"
        ax[1, i].set_title(f"REAL: {note.split(':')[0]}\n{name.replace('_', ' ')} ({data})", fontsize=9)
    fig.suptitle("PROPOSAL: our 8 m coast (top) beside real coasts (bottom), each 3 x 3 km, same colours and shading")
    fig.tight_layout()
    PI.save(fig, out)


if __name__ == "__main__":
    main(sys.argv[1:])
