"""Simulated ground beside real ground: same scale, same renderer, same height tints.

    python3 -m studies.planet.compare          ->  studies/planet/compare.png
    python3 -m studies.planet.compare blind    ->  out/planet/blind.png and blind_key.txt, tiles shuffled and unlabelled

Real terrain comes from studies/reference/fetch.py. Each tile is 44 km across at 64 m per cell.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from sim import maps

ROOT = Path(__file__).resolve().parents[2]
SIZE_KM, TOP = 44, 1900.0
REAL = [("corsica_north", "Corsica", (0.38, 0.47)), ("kauai", "Kauai", (0.5, 0.5)), ("yakushima", "Yakushima", (0.5, 0.5)),
        ("olympic", "Olympic Mountains", (0.42, 0.4)), ("madeira", "Madeira", (0.5, 0.42)), ("mallorca", "Mallorca", (0.62, 0.42))]
SIM = [("East, western chain", (4, -16)), ("South-west volcano", (-74, 17)), ("West", (-64, -27)),
       ("North", (-60, -62)), ("East, rim range", (36, -12)), ("East, south coast", (22, 6))]


def tile(h, dx, cx, cy):
    n = int(SIZE_KM * 1000 / dx)
    y0, x0 = int(cy - n / 2), int(cx - n / 2)
    t = h[max(y0, 0):y0 + n, max(x0, 0):x0 + n]
    return maps.relief(t, t < 0, dx, top=TOP)


def tiles():
    out = []
    for name, label, (fx, fy) in REAL:
        d = np.load(ROOT / "out" / "reference" / f"{name}.npz")
        h = d["height"]
        out.append((f"Real: {label}", tile(h, float(d["cell_m"]), fx * h.shape[1], fy * h.shape[0])))
    d = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    h, dx, x0, z0 = d["h"], float(d["dx"]), float(d["x0"]), float(d["z0"])
    for label, (xk, yk) in SIM:
        out.append((f"Simulated: {label}", tile(h, dx, (xk * 1000 - x0) / dx, (yk * 1000 - z0) / dx)))
    return out


def sheet(items, path, labels=True, title=None):
    cols = 3
    rows = (len(items) + cols - 1) // cols
    fig, axs = plt.subplots(rows, cols, figsize=(15, 5.1 * rows + (0.6 if title else 0)), dpi=110, facecolor="#f6f2e8")
    for ax, (label, img) in zip(axs.ravel(), items):
        ax.imshow(img, interpolation="lanczos")
        ax.axis("off")
        ax.set_title(label if labels else "", fontsize=13, loc="left", weight="bold")
    for ax in axs.ravel()[len(items):]:
        ax.axis("off")
    if title:
        fig.suptitle(title, fontsize=17, weight="bold", x=0.02, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.97 if title else 1))
    fig.savefig(path, facecolor=fig.get_facecolor())
    plt.close(fig)


if __name__ == "__main__":
    t = tiles()
    if len(sys.argv) > 1 and sys.argv[1] == "blind":
        order = np.random.default_rng(7).permutation(len(t))
        sheet([(chr(65 + i), t[j][1]) for i, j in enumerate(order)], ROOT / "out" / "planet" / "blind.png")
        (ROOT / "out" / "planet" / "blind_key.txt").write_text("\n".join(f"{chr(65 + i)}: {t[j][0]}" for i, j in enumerate(order)))
    else:
        sheet(t, Path(__file__).with_name("compare.png"), title=f"Real ground above, simulated ground below. Each tile is {SIZE_KM} km across")
