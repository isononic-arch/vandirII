"""The three edges the wiring said depend on temperature, on the current map: the switch from cool peat (raised bog
and fen) to warm peat (swamp forest), and the mangrove edge against salt marsh. PROPOSAL check, 64 m whole map.
Tree lines: python3 -m studies.veg.realism.

    python3 -m studies.chain.climate_edges [DIR]
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

from studies.chain.compare import L0, LAND_LABEL, nearest_land


def main(d=Path("out")):
    L = np.load(L0)
    lid, lands = nearest_land(L)
    v = np.load(d / "veg" / "veg_64.npz")
    names = [str(x) for x in v["names"]]
    km2 = float(v["dx"]) ** 2 / 1e6
    lv = lid.ravel()[v["flat"]]
    m = lambda n: v["mix"][names.index(n)].astype(np.float32) / 250
    dr = lambda k: v["drv_" + k].astype(np.float32)
    lat, tw = dr("lat"), dr("tw")
    cool, warm = m("raised_bog_fen"), m("swamp_forest")
    peat = (cool + warm) > 0.1
    print(f"peat ground {peat.sum() * km2:.0f} km2; cool peat {cool.sum() * km2:.0f} km2, warm-peat swamp forest {warm.sum() * km2:.0f} km2 (all swamp forest, scored too)")
    sw = peat & (tw > 18) & (tw < 21)
    if sw.any():
        print(f"  switch zone (warmest month 18 to 21 C) on peat: {sw.sum() * km2:.0f} km2, latitude {np.percentile(lat[sw], 10):.1f} to {np.percentile(lat[sw], 90):.1f}; lands "
              + ", ".join(f"{LAND_LABEL.get(ln, ln)} {(sw & (lv == i)).sum() * km2:.0f}" for i, ln in enumerate(lands) if (sw & (lv == i)).sum() * km2 >= 1))
    for nm, thr in (("raised_bog_fen", 0.1), ("swamp_forest", 0.1)):
        k = m(nm) > thr
        if k.any():
            print(f"  {nm}: latitude {lat[k].min():.1f} to {lat[k].max():.1f}, warmest month median {np.median(tw[k]):.1f} C")
    mg, sm = m("mangrove"), m("salt_marsh")
    for nm, a in (("mangrove", mg), ("salt_marsh", sm)):
        k = a > 0.05
        if k.any():
            print(f"{nm}: {a.sum() * km2:.1f} km2, latitude {lat[k].min():.1f} to {lat[k].max():.1f}; lands "
                  + ", ".join(f"{LAND_LABEL.get(ln, ln)} {a[lv == i].sum() * km2:.1f}" for i, ln in enumerate(lands) if a[lv == i].sum() * km2 >= 0.5))


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path("out"))
