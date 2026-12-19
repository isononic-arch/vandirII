"""Bare ground and the plants it decides, per land: share of land that is bare rock and scree (and blockfield), and
the areas of the communities that bare rock takes from (boreal conifer, birch forest-tundra, treeline scrub, blanket
bog, pine heath, heath moor, cliffs and scree). PROPOSAL check, 64 m whole map.

    python3 -m studies.chain.bare_rock DIR [DIR2 ...]          # each DIR holds soil/soil_64.npz and veg/veg_64.npz
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

from studies.chain.compare import L0, LAND_LABEL, nearest_land

LANDS = ["north", "west", "east", "southwest", "south"]
COMMS = ["cliffs_scree", "boreal_conifer", "birch_forest_tundra", "treeline_scrub", "blanket_bog", "pine_heath", "heath_moor",
         "tundra_fjell", "douglas_fir_oak", "shrub_steppe"]


def summary(d: Path, lid=None, lands=None, land=None):
    if lid is None:
        L = np.load(L0)
        lid, lands = nearest_land(L)
        land = ~L["ocean"]
    s = np.load(d / "soil" / "soil_64.npz")
    names = [str(x) for x in s["class_names"]]
    km2 = float(s["dx"]) ** 2 / 1e6
    rows = {}
    for ln in LANDS:
        m = (lid == lands.index(ln)) & land
        idx = np.flatnonzero(m)
        sh = lambda k: s["shares"][names.index(k)].ravel()[idx].astype(np.float64) / 250.0
        a = idx.size
        rows[ln] = {"land_km2": a * km2, "bare_rock_pct": 100 * sh("bare_rock").sum() / a, "scree_pct": 100 * sh("scree").sum() / a,
                    "blockfield_pct": 100 * sh("blockfield").sum() / a, "thin_pct": 100 * sh("thin_stony_soil").sum() / a,
                    "outcrop_pct": float(s["outcrop"].ravel()[idx].mean())}
    del s
    v = np.load(d / "veg" / "veg_64.npz")
    vn = [str(x) for x in v["names"]]
    lv = lid.ravel()[v["flat"]]
    for ln in LANDS:
        for c in COMMS:
            rows[ln][c] = float(v["mix"][vn.index(c)][lv == lands.index(ln)].astype(np.float64).sum() / 250.0 * km2)
    return rows


def main(dirs):
    L = np.load(L0)
    lid, lands = nearest_land(L)
    land = ~L["ocean"]
    for d in dirs:
        r = summary(Path(d), lid, lands, land)
        print(f"\n## {d}")
        keys = ["bare_rock_pct", "scree_pct", "blockfield_pct", "thin_pct", "outcrop_pct"] + COMMS
        print("| land | " + " | ".join(keys) + " |")
        for ln in LANDS:
            print(f"| {LAND_LABEL[ln]} | " + " | ".join(f"{r[ln][k]:.1f}" for k in keys) + " |")


if __name__ == "__main__":
    main(sys.argv[1:])
