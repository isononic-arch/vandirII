"""Real coastal ranges at 8 m, to measure the regional pass against.

    python3 -m studies.region.real     ->  out/region/real_<name>_8.npz  (h, sea)

Same places as the tool comparison (studies/tools/real.py: Paparoa, Oregon Coast Range, Big Sur) plus Vancouver
Island's west coast behind Clayoquot Sound, the closest analogue of West's windward coast (Canada's elevation model,
about 20 m native, read at 8 m). Uses studies/reference/fetch.py (Mapzen terrarium tiles).
"""
from __future__ import annotations

import numpy as np

from studies.reference import fetch
from sim.tectonics import ROOT

OUT = ROOT / "out" / "region"
PLACES = [
    dict(name="paparoa", lat=-42.10, lon=171.41, width_km=16, height_km=16, cell_m=8),
    dict(name="oregon_perpetua", lat=44.28, lon=-124.02, width_km=16, height_km=16, cell_m=8),
    dict(name="big_sur", lat=36.05, lon=-121.50, width_km=16, height_km=16, cell_m=8),
    dict(name="vancouver_clayoquot", lat=49.30, lon=-125.75, width_km=16, height_km=16, cell_m=8),
]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for p in PLACES:
        r = fetch.build(p, 4, fetch.Stats())
        h = r["height"]
        np.savez_compressed(OUT / f"real_{p['name']}_8.npz", h=h, sea=r["sea_filled"] | (h <= 0), native_res_m=r["native_res_m"])
        print(p["name"], h.shape, f"{float(r['native_res_m']):.1f} m native, highest {np.nanmax(h):.0f} m")


if __name__ == "__main__":
    main()
