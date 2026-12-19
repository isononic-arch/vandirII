"""Real rivers and estuaries at 8 m, to measure West's water against (iteration 2, PROPOSAL work).

    python3 -m studies.water.real [name ...]     ->  out/water/real/<name>.npz  (h, sea, native_res_m)

Source: Mapzen/Tilezen terrarium tiles on AWS through studies/reference/fetch.py. Native cell size is recorded per
place: about 10 m (USGS 3DEP 1/3 arc-second) in Oregon and Washington, about 20 m (Canada's CDEM) on Vancouver Island,
2 to 30 m in Britain depending on the source the tiles used there. Every number measured from these says which.

The places are yardsticks, chosen for what they share with West (wet folded greywacke and shale ranges on a
windward coast, a dry lee with a 3 to 4 m tide), not copies.
"""
from __future__ import annotations

import sys

import numpy as np

from studies.reference import fetch
from sim.tectonics import ROOT

OUT = ROOT / "out" / "water" / "real"

# lat, lon = centre of the window; what each is for
PLACES = [
    # rivers of Vancouver Island's east side: sandstone and shale lowland (Nanaimo Group) below volcanic and greywacke hills
    dict(name="cowichan", lat=48.79, lon=-123.85, width_km=16, height_km=12, cell_m=8,
         note="Cowichan River from Skutz Falls to Duncan: mean flow about 50 m3/s (Water Survey of Canada 08HA011)"),
    dict(name="nanaimo", lat=49.10, lon=-123.97, width_km=16, height_km=12, cell_m=8,
         note="Nanaimo River canyon and its flat lower valley to the delta: mean flow about 38 m3/s (08HB034)"),
    dict(name="chemainus", lat=48.90, lon=-123.75, width_km=12, height_km=10, cell_m=8,
         note="Chemainus River's lower valley and delta, Vancouver Island: mean flow about 20 m3/s"),
    dict(name="campbell", lat=50.03, lon=-125.30, width_km=12, height_km=10, cell_m=8,
         note="Campbell River and Elk Falls (about 25 m) at a volcanic rock step: mean flow about 100 m3/s (regulated)"),
    # Oregon Coast Range: Tyee sandstone and siltstone, flat alluvial floors in the lower valleys, tidal reaches
    dict(name="siuslaw", lat=44.01, lon=-123.92, width_km=16, height_km=12, cell_m=8,
         note="Siuslaw River's tidal lower valley and estuary at Florence: mean flow about 60 m3/s; tide about 2.4 m"),
    dict(name="nehalem", lat=45.72, lon=-123.85, width_km=16, height_km=12, cell_m=8,
         note="Nehalem River's lower valley and bay: mean flow about 75 m3/s; tide about 2.5 m"),
    dict(name="umpqua", lat=43.68, lon=-124.05, width_km=16, height_km=12, cell_m=8,
         note="Umpqua estuary and its tidal reach to Scottsburg: mean flow about 210 m3/s; tide about 2.3 m"),
    # Puget Sound deltas
    dict(name="nisqually", lat=47.07, lon=-122.70, width_km=12, height_km=10, cell_m=8,
         note="Nisqually delta and its flat-floored valley: mean flow about 40 m3/s; tide about 4.0 m"),
    dict(name="skagit", lat=48.36, lon=-122.42, width_km=16, height_km=12, cell_m=8,
         note="Skagit delta, the big one: mean flow about 470 m3/s; tide about 3.5 m (for scale only)"),
    # small mesotidal estuaries on dry coasts: the dry-side river's estuary
    dict(name="deben", lat=52.02, lon=1.38, width_km=16, height_km=16, cell_m=8,
         note="Deben estuary, Suffolk: 0.55 to 0.6 m of rain a year, spring tide about 3.4 m, river flow about 1 m3/s"),
    dict(name="orwell_stour", lat=51.98, lon=1.20, width_km=16, height_km=16, cell_m=8,
         note="Orwell and Stour estuaries, Suffolk and Essex: dry, spring tide about 3.6 to 4 m, small rivers"),
    dict(name="blackwater", lat=51.74, lon=0.85, width_km=16, height_km=12, cell_m=8,
         note="Blackwater estuary, Essex: driest coast in Britain, spring tide about 4.5 to 5 m, river about 2 m3/s"),
    dict(name="odiel", lat=37.24, lon=-6.96, width_km=16, height_km=16, cell_m=8,
         note="Odiel and Tinto marshes at Huelva: about 0.5 m of rain a year, dry summer, spring tide about 3.2 m"),
    # small hill-country estuaries (the lead's review: hills and a range behind, not a till plateau)
    dict(name="salmon_or", lat=45.035, lon=-123.97, width_km=10, height_km=10, cell_m=8,
         note="Salmon River estuary, Oregon: Coast Range hills, spring tide about 2.3 m, river about 10 m3/s"),
    dict(name="nestucca", lat=45.17, lon=-123.94, width_km=12, height_km=12, cell_m=8,
         note="Nestucca and Little Nestucca estuary, Oregon: Coast Range hills, spring tide about 2.3 m, river about 25 m3/s"),
    dict(name="erme", lat=50.32, lon=-3.94, width_km=8, height_km=8, cell_m=8,
         note="Erme ria, Devon: drowned valley in slate hills, spring tide about 4.7 m, river about 2 m3/s"),
    dict(name="avon_devon", lat=50.29, lon=-3.86, width_km=8, height_km=8, cell_m=8,
         note="Avon ria (Aune), Devon: drowned valley in slate hills, spring tide about 4.7 m, river about 2 m3/s"),
    # hard folded greywacke uplands: V-shaped valleys
    dict(name="ettrick", lat=55.44, lon=-3.05, width_km=12, height_km=12, cell_m=8,
         note="Ettrick and Yarrow valleys, Southern Uplands: Silurian greywacke and shale, V valleys with narrow floors"),
    # weak rock, never glaciated: a flat clay vale
    dict(name="arun", lat=50.95, lon=-0.52, width_km=12, height_km=12, cell_m=8,
         note="Arun valley at Pulborough, Sussex: Weald Clay and Gault, never glaciated, wide flat floor; mean flow about 7 m3/s"),
    dict(name="ystwyth", lat=52.35, lon=-3.85, width_km=12, height_km=12, cell_m=8,
         note="Ystwyth valley, Cambrian Mountains: Silurian greywacke and mudstone, V valley with a narrow floor"),
]


def main(names=None):
    OUT.mkdir(parents=True, exist_ok=True)
    for p in PLACES:
        if names and p["name"] not in names:
            continue
        dst = OUT / f"{p['name']}.npz"
        if dst.exists():
            print(p["name"], "cached")
            continue
        r = fetch.build(p, 4, fetch.Stats())
        h = r["height"]
        np.savez_compressed(dst, h=h, sea=r["sea_filled"] | (h <= 0), native_res_m=r["native_res_m"],
                            cell_m=p["cell_m"], lat=p["lat"], lon=p["lon"], note=p["note"])
        print(p["name"], h.shape, f"{float(r['native_res_m']):.1f} m native, highest {np.nanmax(h):.0f} m")


if __name__ == "__main__":
    main(sys.argv[1:] or None)
