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
    dict(name="san_juan", kind="gulf", lat=48.55, lon=-123.00, size_km=24, cell_m=8,
         note="The San Juan Islands, Washington: ice-scoured sandstone, greenstone and chert knobs to 734 m (Mount Constitution)"),
    dict(name="saltspring", kind="gulf", lat=48.82, lon=-123.50, size_km=24, cell_m=8,
         note="Saltspring and the Gulf Islands, British Columbia: folded sandstone and shale ridges to 704 m, cuestas and long thin islands"),
]

# Numbers that need sea-floor surveys. Each is (low, high) with its source. They are yardsticks for our depths only.
LITERATURE = {
    "lagoon_depth_barrier_m": ((15, 50), "Society Islands barrier lagoons: Moorea 1 to 3 m on the back-reef, 20 to 35 m in the bays "
                               "(Galzin and Pointier 1985); Bora Bora lagoon to 40 to 50 m in the channel between motu and the island (SHOM chart 6802); "
                               "Raiatea-Tahaa lagoon floor mostly 20 to 40 m (Guilcher 1988, Coral Reef Geomorphology)"),
    "lagoon_depth_atoll_m": ((20, 60), "Rangiroa mean about 30 m, deepest about 50 m (Delesalle 1985); Fakarava to about 60 m; Tuamotu atolls "
                             "mostly 20 to 60 m (Andrefouet and others 2001)"),
    "reef_flat_width_m": ((100, 800), "Reef flats of high islands 100 to 500 m (Moorea's barrier 200 to 500 m, Hawaii's fringing flats up to 1 km, Kaneohe); "
                          "atoll rims 300 to 1,000 m including motu (Stoddart 1969; Guilcher 1988)"),
    "reef_front_slope_deg": ((30, 70), "Fore-reef below 15 to 20 m drops at 30 to 45 degrees, steeper walls to 70 to 90 degrees on atolls (Enewetak, Tuamotu); "
                             "spur-and-groove from the crest to about 15 m"),
    "pass_depth_m": ((10, 40), "Society passes 10 to 30 m (Avaroa and Tareu, Moorea); Tiputa, Rangiroa about 35 m; Garuae, Fakarava 16 m"),
    "atoll_lagoon_patch_reefs": ("hundreds per atoll", "pinnacles (karena) rise from 20 to 50 m to the surface in Tuamotu lagoons"),
    "valley_head_wall_m": ((300, 900), "Amphitheatre heads: Kalalau and Hanakapiai 600 to 900 m; the Koolau pali 600 to 900 m; Moorea's Opunohu and "
                           "Paopao heads 500 to 800 m"),
}
