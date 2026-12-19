"""Real yardsticks for the islands at 8 m (PROPOSAL study, iteration 8).

Each place is measured, never copied (DECISIONS.md, the collage rule). Heights come from the Mapzen/Tilezen terrarium
tiles through studies/reference/fetch.py; the native resolution differs: Hawaii from USGS 3DEP 1/3 arc-second (about
10 m), French Polynesia, Mauritius and Palau from SRTM (about 30 m) or coarser. Reef outlines come from OpenStreetMap
(`natural=reef`, `natural=coastline`, mapped from satellite imagery; ODbL), fetched by studies/islands/real.py.

Lagoon depths are not in either source (terrarium's sea floor there is ETOPO1-class, about 1.8 km cells), so they are
taken from published surveys, listed in LITERATURE with the source named.
"""

from __future__ import annotations

# kind: "high" (a high volcanic island: valleys, ridges, fringing or barrier reef), "atoll", "drowned" (a remnant in a
# wide lagoon), "gulf" (New Vincentia's cool-water yardsticks). size in km (square), cell in m.
PLACES = [
    dict(name="moorea", kind="high", lat=-17.535, lon=-149.835, size_km=20, cell_m=8,
         note="Moorea, Society Islands: a 1.5 to 2.5 million-year-old shield cut into amphitheatre valleys and knife ridges to 1,207 m; reef 0.5 to 1.5 km out, 12 passes"),
    dict(name="tahiti", kind="high", lat=-17.63, lon=-149.43, size_km=26, cell_m=8,
         note="Tahiti Nui, the Papenoo side: a 0.5 to 1.4 million-year-old shield to 2,241 m, valleys 1,000 m deep"),
    dict(name="raiatea", kind="drowned", lat=-16.73, lon=-151.45, size_km=30, cell_m=8,
         note="Raiatea and Tahaa: two older islands in one barrier lagoon up to 3 km wide, many passes"),
    dict(name="bora_bora", kind="drowned", lat=-16.50, lon=-151.74, size_km=14, cell_m=8,
         note="Bora Bora: a 3 to 4 million-year-old remnant peak (727 m) in a barrier lagoon; motu on the east and north, one pass on the west"),
    dict(name="kauai_napali", kind="high", lat=22.13, lon=-159.62, size_km=20, cell_m=8,
         note="Kauai, Na Pali and the Waimea rim: a 5 million-year-old shield, amphitheatre valleys and knife ridges in 2 to 10 m of rain"),
    dict(name="oahu_koolau", kind="high", lat=21.43, lon=-157.83, size_km=20, cell_m=8,
         note="Oahu, the windward Koolau: the pali, a cliff of coalesced amphitheatre heads 600 to 900 m high"),
    dict(name="mauritius_sw", kind="high", lat=-20.42, lon=57.42, size_km=20, cell_m=8,
         note="Mauritius, the south-west: Black River Gorges and Le Morne, an 8 million-year-old shield in a fringing and barrier reef"),
    dict(name="palau_rock", kind="drowned", lat=7.28, lon=134.42, size_km=20, cell_m=8,
         note="Palau, southern Babeldaob, Koror and the Rock Islands: an old arc with limestone islets in a barrier lagoon"),
    dict(name="rangiroa", kind="atoll", lat=-15.12, lon=-147.62, size_km=80, cell_m=32,
         note="Rangiroa, Tuamotu: a 1,446 km2 lagoon behind a rim of more than 400 motu, two main passes on the north"),
    dict(name="fakarava", kind="atoll", lat=-16.33, lon=-145.62, size_km=64, cell_m=32,
         note="Fakarava, Tuamotu: a 1,121 km2 lagoon, a pass 1.6 km wide in the north and one in the south"),
    dict(name="tetiaroa", kind="atoll", lat=-17.01, lon=-149.56, size_km=10, cell_m=8,
         note="Tetiaroa, Society Islands: a small atoll about 7 km across, motu on most of its rim, a shallow lagoon"),
    dict(name="tikehau", kind="atoll", lat=-15.00, lon=-148.17, size_km=30, cell_m=16,
         note="Tikehau, Tuamotu: an atoll about 28 by 18 km, one pass (Tuheiava) on the west"),
    dict(name="mopelia", kind="atoll", lat=-16.83, lon=-153.95, size_km=14, cell_m=8,
         note="Maupihaa (Mopelia), Society Islands: a 29 km2 lagoon, mean 26.0 m, deepest 41 m (Andrefouet and others 2020), one narrow pass"),
    dict(name="aitutaki", kind="atoll", lat=-18.87, lon=-159.78, size_km=16, cell_m=8,
         note="Aitutaki, Cook Islands: an almost-atoll, a 124 m volcanic remnant in a triangular lagoon about 12 km across"),
    dict(name="malta", kind="lime", lat=35.89, lon=14.42, size_km=20, cell_m=8,
         note="Malta: Oligocene and Miocene limestone over clay, cliffs to 250 m at Dingli, dry valleys (widien), 0.55 m of rain"),
    dict(name="gozo", kind="lime", lat=36.045, lon=14.25, size_km=14, cell_m=8,
         note="Gozo: a 67 km2 limestone island, short radial wieds (Mgarr ix-Xini, Xlendi) ending in small coves, cliffs between"),
    dict(name="comino", kind="lime", lat=36.012, lon=14.335, size_km=4, cell_m=8,
         note="Comino: a 3.5 km2 limestone islet between Malta and Gozo, low cliffs and coves"),
    dict(name="la_mola", kind="lime", lat=38.665, lon=1.53, size_km=8, cell_m=8,
         note="Formentera's La Mola: a Miocene limestone tableland about 190 m high, cliffed all round"),
    dict(name="cabrera", kind="lime", lat=39.15, lon=2.94, size_km=8, cell_m=8,
         note="Cabrera: a 16 km2 limestone island south of Mallorca, short ravines, a sheltered harbour bay, cliffs"),
    dict(name="menorca_south", kind="lime", lat=39.96, lon=4.00, size_km=20, cell_m=8,
         note="Menorca's south: a Miocene limestone platform cut by barrancs 30 to 80 m deep (Algendar), calas at their mouths"),
    dict(name="saba", kind="cone", lat=17.635, lon=-63.235, size_km=8, cell_m=8,
         note="Saba: a single andesite cone of 13 km2 to 887 m (Mount Scenery), cliffed all round, no coastal plain"),
    dict(name="quill", kind="cone", lat=17.485, lon=-62.965, size_km=8, cell_m=8,
         note="The Quill on Sint Eustatius: a young cone to 601 m with a crater 800 m across, its apron the island's south"),
    dict(name="nevis", kind="cone", lat=17.15, lon=-62.58, size_km=14, cell_m=8,
         note="Nevis: a single andesite cone to 985 m, under 1 million years old, gullied flanks and fans"),
    dict(name="st_kitts", kind="cone", lat=17.33, lon=-62.78, size_km=20, cell_m=8,
         note="St Kitts: Mount Liamuiga (1,156 m) and older eroded centres, with a low peninsula to the south-east"),
    dict(name="san_juan", kind="gulf", lat=48.55, lon=-123.00, size_km=24, cell_m=8,
         note="The San Juan Islands, Washington: ice-scoured sandstone, greenstone and chert knobs to 734 m (Mount Constitution)"),
    dict(name="saltspring", kind="gulf", lat=48.82, lon=-123.50, size_km=24, cell_m=8,
         note="Saltspring and the Gulf Islands, British Columbia: folded sandstone and shale ridges to 704 m, cuestas and long thin islands"),
]

# Numbers that need sea-floor surveys. Each is (low, high) with its source. They are yardsticks for our depths only.
LITERATURE = {
    # Checked on 19 December 2026 where marked "checked" (sources named); the rest are from memory and still to check against charts.
    "lagoon_depth_barrier_m": ((15, 50), "checked in part: Bora Bora's lagoon is generally more than 25 m deep with shallow flats and reefs "
                               "(cruising guides; the Teavanui pass among the deep parts); Moorea's lagoon dive sites reach 18 to 23 m (dive-site "
                               "listings); Raiatea-Tahaa 20 to 40 m from memory. An IPGP coastal topo-bathymetric DEM of Moorea at 20 m exists "
                               "(catalogue-terresolide.ipgp.fr, MNT_COTIER_MOOREA_20m) and would settle Moorea"),
    "atoll_lagoons_2020": ({"Raroia": (367.95, 32.2, 68, 4.65), "Ahe": (144.63, 40.6, 71, 1.16), "Takaroa": (85.96, 25.8, 48, 4.07),
                            "Takapoto": (78.64, 24.8, 43, 3.59), "Manihiki": (45.07, 29.6, 76, 5.42), "Takume": (40.98, 20.4, 58, 2.08),
                            "Mopelia": (28.92, 26.0, 41, 0.50)},
                           "checked: lagoon area km2, mean depth m, deepest m, pinnacles per km2 of lagoon deeper than 20 m, from multibeam "
                           "surveys; Andrefouet and others 2020, Marine Pollution Bulletin 160, 111580, Table 1 (author's draft on Archimer)"),
    "lagoon_depth_atoll_m": ((20, 50), "checked: Rangiroa's lagoon is at most 35 m (Wikipedia) or 38 m (Kumar and others 2019, cited by the "
                             "ISRA factsheet for Tiputa Pass), 1,446 km2; Tuamotu atolls mostly 20 to 60 m from memory"),
    "pass_depth_m": ((10, 45), "checked: Tiputa Pass, Rangiroa, 14 m on the lagoon side to 45 m on the ocean side, then a drop past 200 m "
                     "(Boube and others 2023, cited by the ISRA factsheet); Moorea's Taotoi pass about 23 m (dive listing)"),
    "reef_flat_width_m": ((100, 800), "measured here from OSM reef outlines (Moorea 283, Bora Bora 336, Raiatea 508, Palau 244, Tahiti 208, "
                          "Oahu 145, Mauritius 112, Fakarava's rim 572); Stoddart 1969 and Guilcher 1988 from memory"),
    "reef_front_slope_deg": ((30, 70), "from memory: fore-reef below 15 to 20 m at 30 to 45 degrees, walls to 70 to 90 on atolls"),
    "atoll_lagoon_patch_reefs": ("hundreds per atoll", "from memory: pinnacles (karena) rise from 20 to 50 m to the surface in Tuamotu lagoons"),
    "valley_head_wall_m": ((300, 900), "from memory: amphitheatre heads of Kalalau and Hanakapiai and the Koolau pali 600 to 900 m"),
}
