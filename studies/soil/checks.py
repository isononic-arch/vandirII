"""Numbers for the soil README: West's farmland, the owed high-ground flaw, smoothness, shares by land.

Run after `python3 -m sim.soil`:   python3 -m studies.soil.checks    (PROPOSAL, 18 December 2026)
"""

from __future__ import annotations

import numpy as np

from sim.soil import OUT
from studies.soil.maps import L0

BOXES = {   # world km (x0, x1, y0, y1), West's land only
    "wet lowland south of the harbour": (-84.0, -70.0, -27.0, -16.0),
    "dry inner-sea lowland": (-65.0, -50.0, -36.0, -20.0),
}


def main():
    s, d = np.load(OUT / "soil_64.npz"), np.load(L0)
    dx = int(s["dx"])
    km2 = dx * dx / 1e6
    land = ~d["ocean"]
    lands = [str(v) for v in d["lands"]]
    lid = s["land_id"]
    h = d["h"]
    gy, gx = np.gradient(h, dx)
    sdeg = np.degrees(np.arctan(np.hypot(gx, gy)))
    capn = [str(v) for v in s["capability_names"]]
    names = [str(v) for v in s["class_names"]]
    X = (int(s["x0"]) + (np.arange(h.shape[1]) + 0.5) * dx) / 1000
    Y = (int(s["z0"]) + (np.arange(h.shape[0]) + 0.5) * dx) / 1000
    west = land & (lid == lands.index("west"))
    print("## West: farmland by the capability map")
    for nm, (x0, x1, y0, y1) in list(BOXES.items()) + [("all of West", (-200, 200, -200, 200))]:
        m = west & (X[None, :] >= x0) & (X[None, :] <= x1) & (Y[:, None] >= y0) & (Y[:, None] <= y1)
        cp = np.bincount(s["capability"][m], minlength=len(capn)) * km2
        ar = cp[1:4].sum()
        print(f"- {nm}: land {m.sum() * km2:.0f} km2; arable {ar:.0f} km2 (prime {cp[1]:.0f}, good {cp[2]:.0f}, fair {cp[3]:.0f}); "
              f"pasture {cp[4]:.0f}; rough grazing {cp[5]:.0f}; forest land {cp[6]:.0f}; wetland {cp[7]:.0f}; barren {cp[8]:.0f}; "
              f"rain median {np.median(d['rain'][m]):.2f} m; warmth {np.median(d['temp'][m]):.1f} C; soil median {np.median(s['soil_m'][m]):.2f} m; "
              f"fertility median {np.median(s['fertility'][m]):.0f}")
    print("\n## High ground (owed flaw): ground above 500 m steeper than 30 degrees")
    m = land & (h > 500) & (sdeg > 30)
    rocky = sum(s["shares"][names.index(k)][m].astype(float) for k in ("bare_rock", "scree", "blockfield", "young_lava")) / 250
    thin = s["shares"][names.index("thin_stony_soil")][m] / 250
    print(f"- {m.sum() * km2:.0f} km2; rock, scree, blockfield or lava {rocky.mean():.2f} of it, thin stony soil {thin.mean():.2f}; "
          f"soil median {np.median(s['soil_m'][m]):.2f} m, 90th pct {np.percentile(s['soil_m'][m], 90):.2f} m; "
          f"regolith over 3 m on {(s['regolith_m'][m] > 3).mean():.3f} of it")
    m2 = land & (h > 1000) & (d["temp"] < 6)
    print(f"- cold high ground (over 1,000 m, under 6 C): {m2.sum() * km2:.0f} km2, soil median {np.median(s['soil_m'][m2]):.2f} m, "
          f"rock+scree+blockfield {(sum(s['shares'][names.index(k)][m2].astype(float) for k in ('bare_rock', 'scree', 'blockfield')) / 250).mean():.2f}")
    print("\n## Smoothness: neighbouring land pixels on the same rock whose shares differ by more than half")
    u = d["units"]
    sh = s["shares"].astype(np.int16)
    for ax in (0, 1):
        a = [slice(None)] * 2
        b = [slice(None)] * 2
        a[ax], b[ax] = slice(1, None), slice(None, -1)
        a, b = tuple(a), tuple(b)
        same = land[a] & land[b] & (u[a] == u[b]) & (s["cliff"][a] < 50) & (s["cliff"][b] < 50) & (s["capability"][a] != 0) & (s["capability"][b] != 0)
        jump = np.abs(sh[(slice(None),) + a] - sh[(slice(None),) + b]).sum(0) / 2 / 250
        print(f"- axis {ax}: {(jump[same] > 0.5).mean():.4f} of pairs; median change {np.median(jump[same]):.3f}")
    print("\n## Soil depth by land: median and 10th to 90th percentile, m")
    for i, ln in enumerate(lands):
        m = land & (lid == i)
        if m.sum() * km2 < 50:
            continue
        v = s["soil_m"][m]
        r = s["regolith_m"][m]
        print(f"- {ln}: soil {np.median(v):.2f} ({np.percentile(v, 10):.2f} to {np.percentile(v, 90):.2f}); regolith {np.median(r):.1f} ({np.percentile(r, 10):.1f} to {np.percentile(r, 90):.1f}); peat on {(s['peat_m'][m] > 0.3).mean():.2f} of the land")


if __name__ == "__main__":
    main()
