"""Real windward coastal ranges at 8 m, the same size as the test tile, as the yardstick for the tool comparison.

    python3 -m studies.tools.real            ->  out/tools/real_<name>_8.npz

Uses the reference fetcher (studies/reference/fetch.py: Mapzen terrarium tiles; New Zealand from LINZ's 8 m model,
the United States from USGS 3DEP at about 10 m).
"""

from __future__ import annotations

import numpy as np

from studies.reference import fetch
from studies.tools.compare import OUT

PLACES = [
    # A wet range in the westerlies dropping straight to the sea: the Paparoa Range behind Punakaiki, New Zealand's West Coast
    dict(name="paparoa", lat=-42.10, lon=171.41, width_km=16, height_km=16, cell_m=8),
    # The Oregon Coast Range at Cape Perpetua: soil-mantled, river-cut, rain-forest ridges to 700 m above the Pacific
    dict(name="oregon_perpetua", lat=44.28, lon=-124.02, width_km=16, height_km=16, cell_m=8),
    # Big Sur: the Santa Lucia Range rising to 1,571 m (Cone Peak) within 5 km of the sea
    dict(name="big_sur", lat=36.05, lon=-121.50, width_km=16, height_km=16, cell_m=8),
]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for p in PLACES:
        r = fetch.build(p, 6, fetch.Stats())
        h = r["height"]
        sea = r["sea_filled"] | (h <= 0)
        np.savez_compressed(OUT / f"real_{p['name']}_8.npz", h=h, sea=sea, zoom=r["zoom"], native_res_m=r["native_res_m"])
        print(f"{p['name']}: {h.shape}, zoom {int(r['zoom'])} ({float(r['native_res_m']):.1f} m native), "
              f"land {(~sea).mean():.0%}, highest {np.nanmax(h):.0f} m, voids {int(np.isnan(h).sum())}")


if __name__ == "__main__":
    main()
