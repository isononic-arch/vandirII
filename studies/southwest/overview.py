"""Overview of South-west and South on the 64 m map: height, rain, rock, the item pins and the chosen 8 m tiles.

    python3 -m studies.southwest.overview   ->  studies/southwest/pictures/overview.jpg
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from sim import maps
from sim.tectonics import ROOT, load_config

PINS = {  # interest_plan.md homes (world km)
    "SW": [("young lava 1.26", -62, 30), ("salt lakes 1.24", -67.4, 34.1), ("fans 2.80", -68, 30), ("fog coast 1.25", -75, 35),
           ("tuff 2.58", -62, 32), ("oasis 2.81", -63, 30), ("dunes 1.04", -57, 35), ("summit", -69.5, 17.2)],
    "S": [("pinnacles 2.41", -66, 104), ("swamp 1.02", -58, 93), ("lowland 1.23", -66, 95), ("wet karst 2.59", -79, 91),
          ("savanna 1.06", -85.7, 86.9)],
}
import yaml
TILES = yaml.safe_load((ROOT / "config/southwest.yaml").read_text())["tiles"]


def main():
    d = np.load(ROOT / "out/planet/L0_64.npz")
    cfg = load_config()
    names = list(cfg["rock"]["units"])
    dx, x0, z0 = int(d["dx"]), int(d["x0"]), int(d["z0"])
    views = {"SW": (-96, -40, -2, 50), "S": (-100, -40, 76, 118)}
    fig, ax = plt.subplots(2, 3, figsize=(21, 13), dpi=80)
    for row, (key, (a, b, c, e)) in enumerate(views.items()):
        c0, c1 = int((a * 1000 - x0) / dx), int((b * 1000 - x0) / dx)
        r0, r1 = int((c * 1000 - z0) / dx), int((e * 1000 - z0) / dx)
        sl = (slice(r0, r1), slice(c0, c1))
        h, oc = d["h"][sl], d["ocean"][sl]
        ext = (a, b, e, c)
        ax[row, 0].imshow(maps.relief(h, oc, dx), extent=ext)
        lake = d["riv_lake"][sl] if "riv_lake" in d else None
        ax[row, 0].set_title(f"{key}: relief (64 m)")
        rain = np.where(oc, np.nan, d["rain"][sl])
        im = ax[row, 1].imshow(rain, extent=ext, cmap="YlGnBu", vmin=0, vmax=3)
        plt.colorbar(im, ax=ax[row, 1], shrink=0.7, label="rain m/yr")
        ax[row, 1].set_title("rain")
        u = np.where(oc, -1, d["units"][sl].astype(int)).astype(float)
        used = [i for i in np.unique(u) if i >= 0]
        ui = np.full(u.shape, np.nan)
        for k, i in enumerate(used):
            ui[u == i] = k
        ax[row, 2].imshow(ui, extent=ext, cmap="tab20", interpolation="nearest")
        ax[row, 2].set_title("rock: " + ", ".join(f"{k}={names[int(i)]}" for k, i in enumerate(used)), fontsize=8)
        sf = (~oc) & (d["units"][sl] == names.index("sea_floor"))
        for j in range(3):
            A = ax[row, j]
            if j == 0:
                A.contour(np.flipud(sf.astype(float)), [0.5], colors="m", linewidths=0.8, extent=(a, b, c, e))
            for n, px, py in PINS[key]:
                A.plot(px, py, "r^", ms=6)
                A.text(px + 0.4, py, n, fontsize=7, color="k" if j else "w")
            for tn, (tx0, tx1, ty0, ty1) in TILES.items():
                A.plot([tx0, tx1, tx1, tx0, tx0], [ty0, ty0, ty1, ty1, ty0], "y-", lw=1.5)
                A.text(tx0, ty0 - 0.3, tn, color="y", fontsize=9)
    fig.suptitle("PROPOSAL - South-west and South, 64 m map, item homes (red) and 8 m test tiles (yellow); magenta = land labelled sea floor")
    fig.tight_layout()
    out = ROOT / "studies/southwest/pictures/overview.jpg"
    fig.savefig(out, pil_kwargs=dict(quality=82))
    print(out)


if __name__ == "__main__":
    main()
