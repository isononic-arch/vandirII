"""The shore band's width across the shore, ours against real shores (PROPOSAL; the lead's point 1, 19 December).

    python3 -m studies.coast8.band TILE_coast.npz OUT.jpg

The landward half of the band only: from the waterline at mean sea level up to where the ground first rises above high
water plus run-up. The seaward half (down to low water) cannot be read from the real lidar, whose water surface lies
at whatever level the tide had when each survey was flown.
Ours: the width of the painted shore class band on land, along each transect (studies/coast8/measure.py), by exposure.
Real: the width of the ground from mean sea level up to mean higher high water plus 0.3 m.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from studies.coast8 import measure as M
from studies.coast8 import pictures as PI
from studies.coast8 import real as RL

# mean higher high water above mean sea level (memory, NOAA datums): Oregon outer coast about 1.1 m, Puget Sound and
# Willapa about 1.5 m
HW = {"otter_rock": 1.1, "cape_perpetua": 1.1, "padilla_bay": 1.5, "willapa": 1.5, "nisqually": 1.5, "skokomish": 1.5}


def real_band(name):
    p = next(q for q in RL.PLACES if q["name"] == name)
    msl = p.get("msl", RL.MSL)
    h = np.load(RL.OUT / f"{name}.npz")["h"].astype(np.float32) - msl
    sea = M.sea_of(h, RL.flat_water(h + msl) & (np.abs(h) < 3.0))
    T = M.transects(h, sea, 8.0, zone=(None, HW.get(name, 1.2) + 0.3))
    return T["zone_w"]


def main(path, out):
    from sim.coast_fine import load_cfg
    lo, hi = load_cfg()["exposure"]["classes_kw"]
    d = np.load(path, allow_pickle=True)
    names = [str(n) for n in d["coast_class_names"]]
    cl = d["coast_class"]
    band = (cl != 255) & ~np.isin(cl, [names.index("cliff_hard"), names.index("cliff_soft")])   # under a face: none
    T = M.transects(d["h"].astype(np.float32), d["ocean"], float(d["dx"]), band=band)
    P = d["wave_power_kw"].astype(np.float32)[T["r"], T["c"]]
    ours = {"ours, sheltered": T["band_w"][P < lo], "ours, open": T["band_w"][P >= lo]}
    real = {f"real, {n.replace('_', ' ')}": real_band(n) for n in ("otter_rock", "kalaloch", "acadia", "skokomish")}
    bins = np.r_[0, 8, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 700]
    fig, ax = plt.subplots(figsize=(10, 5.5))
    res = {}
    for k, v in {**ours, **real}.items():
        v = v[np.isfinite(v)]
        hist, _ = np.histogram(v, bins)
        ax.plot(np.sqrt(bins[:-1] * bins[1:] + 1), hist / max(len(v), 1), marker="o", label=f"{k} (median {np.median(v):.0f} m, n {len(v)})",
                ls="-" if k.startswith("ours") else "--")
        res[k] = dict(n=int(len(v)), median=round(float(np.median(v)), 1), p10=round(float(np.percentile(v, 10)), 1),
                      p90=round(float(np.percentile(v, 90)), 1), zero_share=round(float(np.mean(v <= 4)), 3))
    ax.set_xscale("log")
    ax.set_xlabel("width of the upper shore across the shore, m (mean sea level to high water plus run-up)")
    ax.set_ylabel("share of transects")
    ax.legend(fontsize=8)
    ax.set_title("PROPOSAL: shore band width, ours against an open and a sheltered real shore")
    fig.tight_layout()
    PI.save(fig, Path(out))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
