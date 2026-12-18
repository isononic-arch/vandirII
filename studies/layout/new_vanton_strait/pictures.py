"""Pictures for the New Vanton strait, mouth and farmland proposal (PROPOSAL). Small JPGs for the README.

    python3 studies/layout/new_vanton_strait/pictures.py BEFORE AFTER_S0 AFTER_S1 AFTER_S2 OUTDIR

BEFORE and AFTER_* are 64 m region runs (python3 -m sim.planet full northwest, before and after the builder change,
seeds 0, 1, 2 for the after runs). Positions in world km, x east, y south.
"""
from __future__ import annotations

import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, ".")
from studies.planet import planform as P                       # noqa: E402
from studies.layout.new_vanton_strait.look import draw          # noqa: E402
from studies.layout.new_vanton_strait import measure as M       # noqa: E402


def natural(ax, res, cx, cy, km, title):
    box = P.box_of(cx * 1000, cy * 1000, km)
    ax.imshow(P.after_img(res, box, 8.0 if km <= 10 else 16.0 if km <= 30 else 32.0), interpolation="lanczos",
              extent=(box[0] / 1000, box[1] / 1000, box[3] / 1000, box[2] / 1000))
    ax.set_title(title, fontsize=9)
    ax.tick_params(labelsize=6)


def save(fig, path):
    fig.tight_layout()
    fig.savefig(path, dpi=fig.dpi, pil_kwargs=dict(quality=80, optimize=True))
    plt.close(fig)


def main(before, a0, a1, a2, out):
    rb, ra = P.Result(before, None), P.Result(a0, None)
    # 1, 2: harbour (24 km) and West (60 km), before and after
    for name, (cx, cy, km) in (("harbour", (-79.5, -30.5, 24)), ("west", (-66.0, -28.0, 60))):
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), dpi=90)
        natural(ax[0], rb, cx, cy, km, f"Before: {name} ({km} km across)")
        natural(ax[1], ra, cx, cy, km, f"After, PROPOSAL: {name} ({km} km across)")
        save(fig, f"{out}/{name}_before_after.jpg")
    # 3: the strait with depth
    fig, ax = plt.subplots(1, 2, figsize=(11, 5.0), dpi=90, gridspec_kw=dict(width_ratios=[1.15, 1]))
    draw(ax[0], a0, (-79.0, -67.0, -37.0, -27.5), "depth", "The strait, water depth (seed 0)")
    st = json.load(open(a0.replace(".npz", ".json")))["strait"] if __import__("os").path.exists(a0.replace(".npz", ".json")) else M.strait(M.R(a0), ref=M.basin_window(before))
    if st.get("open"):
        ax[0].plot(*np.array(st["route"]).T, "w--", lw=0.8)
        ax[0].plot(*st["pinch_xy"], "rx", ms=8)
        ax[0].annotate("pinch", st["pinch_xy"], xytext=(5, 5), textcoords="offset points", color="r", fontsize=8)
    natural(ax[1], ra, -73.0, -32.3, 12, "The strait in natural colour (12 km across)")
    save(fig, f"{out}/strait_depth.jpg")
    # 4: three seeds
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.2), dpi=85)
    for a, f, s in zip(ax, (a0, a1, a2), (0, 1, 2)):
        natural(a, P.Result(f, None), -76.0, -31.0, 20, f"Seed {s}")
    save(fig, f"{out}/three_seeds.jpg")
    # 5: flat ground by rain, before and after
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8), dpi=85)
    draw(ax[0], before, (-92.0, -44.0, -44.0, -8.0), "slope", "Before: flat ground (slope < 5%, under 150 m) by rain")
    draw(ax[1], a0, (-92.0, -44.0, -44.0, -8.0), "slope", "After, PROPOSAL")
    save(fig, f"{out}/flat_ground_rain.jpg")
    # 6: the way out on one tack, before and after, over depth
    fig, ax = plt.subplots(1, 2, figsize=(12, 5.0), dpi=85)
    for a, f, t in ((ax[0], before, "Before"), (ax[1], a0, "After, PROPOSAL")):
        draw(a, f, (-98.0, -76.0, -38.0, -20.0), "depth", f"{t}: leaving on one tack, wind 315")
        j = f.replace(".npz", ".json")
        ex = json.load(open(j))["exits"] if __import__("os").path.exists(j) else M.exits(M.R(f))
        r = ex.get("route_one_tack")
        if r:
            a.plot(*np.array(r).T, "r-", lw=1.2)
        a.annotate("", xy=(-95.0, -35.0), xytext=(-97.0, -37.0), arrowprops=dict(arrowstyle="<-", color="k"))
        a.text(-97.6, -37.3, "NW wind", fontsize=7)
    save(fig, f"{out}/exit_one_tack.jpg")


if __name__ == "__main__":
    main(*sys.argv[1:6])
