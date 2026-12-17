"""The simulated islands beside the real ones they are modelled on, drawn by the same renderer.

    python3 -m studies.planet.islands [64]   ->  out/planet/maps/islands_vs_real.jpg

The world is about a quarter of the real length, so each real frame is 4.2 times wider than the simulated
frame beside it. Real terrain comes from studies/reference/fetch.py (set "C" in places.json).
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from sim import maps

ROOT = Path(__file__).resolve().parents[2]
SCALE = 4.2
# real place, simulated frame centre in world km, simulated frame width in km, heights tinted up to, titles
PAIRS = [("lesser_antilles", (-4, 86), 200, 1500, "The Lesser Antilles, Grenada to Anguilla (frame 800 km tall, north up)", "The island arc (frame 200 km wide, north up)"),
         ("st_kitts_nevis", (-101.2, -25.5), 17.0, 1200, "St Kitts and Nevis (64 km wide)", "New Vincentia (17 km wide)"),
         ("leeward_north", (52, 76), 54, 1200, "Northern Leewards: Guadeloupe corner to Anguilla (230 km wide)", "The arc's north-east end (54 km wide)"),
         ("grenadines", (-80, 80), 26, 900, "The Grenadines (110 km tall)", "The islet swarm (26 km wide)")]


def main(dx: int = 64):
    d = np.load(ROOT / "out" / "planet" / f"L0_{dx}.npz")
    h, x0, z0 = d["h"], float(d["x0"]) / 1000, float(d["z0"]) / 1000
    fig, ax = plt.subplots(len(PAIRS), 2, figsize=(15, 6.4 * len(PAIRS)), dpi=110)
    for row, (place, (cx, cy), wk, top, t_real, t_sim) in enumerate(PAIRS):
        r = np.load(ROOT / "out" / "reference" / f"{place}.npz")
        rh, rdx = r["height"].astype(float), float(r["cell_m"])
        ax[row, 0].imshow(maps.relief(rh, rh <= 0, rdx, top=top * 1.0))
        ax[row, 0].set_title("REAL: " + t_real, fontsize=11)
        if place == "st_kitts_nevis":                                 # centre the frame on the island itself
            rr, cc = np.nonzero((d["land_id"] == list(d["lands"]).index("vincentia")) & (h > 0))
            cx, cy = x0 + cc.mean() * dx / 1000, z0 + rr.mean() * dx / 1000
        hk = wk * rh.shape[0] / rh.shape[1] if place != "lesser_antilles" else wk * 0.6
        i0, i1 = int((cy - hk / 2 - z0) * 1000 / dx), int((cy + hk / 2 - z0) * 1000 / dx)
        j0, j1 = int((cx - wk / 2 - x0) * 1000 / dx), int((cx + wk / 2 - x0) * 1000 / dx)
        s = h[max(i0, 0):i1, max(j0, 0):j1]
        ax[row, 1].imshow(maps.relief(s, s < 0, dx, top=top / 1.6))
        ax[row, 1].set_title("SIMULATED (proposal): " + t_sim, fontsize=11)
        for a in ax[row]:
            a.set_xticks([]); a.set_yticks([])
    fig.suptitle(f"Simulated islands beside their real models. The world is about 1/{SCALE} of real length, so real frames are {SCALE} times wider.", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    out = ROOT / "out" / "planet" / "maps" / "islands_vs_real.jpg"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, pil_kwargs={"quality": 88})
    print(out)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 64)
