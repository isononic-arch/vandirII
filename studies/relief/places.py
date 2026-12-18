"""Real places for the fine-relief study: yardsticks (judged against) and sources (detail is taken from them).

A place is never both. Each test tile has two or more yardsticks and three or more sources whose rock, climate and ice
history match the tile, so that no tile copies one real place (DECISIONS.md, 18 December: "the collage rule").

Heights come from the Mapzen/Tilezen terrarium tiles through studies/reference/fetch.py. Their native resolution differs by
country (measured by `python3 -m studies.relief.real`, column native_m): New Zealand from LINZ's 8 m model, the United
States from USGS 3DEP 1/3 arc-second (about 10 m), Norway from Kartverket's 10 m model. The finest available through this
one free source; national lidar (1 to 2 m) would need its own downloads and licences.
"""

from __future__ import annotations

# kind: the test tile the place serves. role: "yard" (yardstick, measured and shown beside the candidates) or "src" (a source
# of fine detail for candidate B). Centre lat/lon in degrees; 16 x 16 km at 8 m unless stated.
PLACES = [
    # ---- West: a wet range in the westerlies, greywacke and gneiss, summit to coast
    dict(name="paparoa", kind="west", role="yard", lat=-42.10, lon=171.41,
         note="Paparoa Range behind Punakaiki, New Zealand's West Coast: granite, gneiss and greywacke to 1,400 m, 2.5 to 3 m of rain"),
    dict(name="oregon_perpetua", kind="west", role="yard", lat=44.28, lon=-124.02,
         note="Oregon Coast Range at Cape Perpetua: sandstone and basalt, soil-mantled ridges to 700 m above the Pacific"),
    dict(name="big_sur", kind="west", role="yard", lat=36.05, lon=-121.50,
         note="Big Sur, Santa Lucia Range: gneiss, granite and Franciscan greywacke to 1,571 m within 5 km of the sea"),
    dict(name="king_range", kind="west", role="src", lat=40.12, lon=-124.06,
         note="King Range on California's Lost Coast: Franciscan greywacke to 1,246 m straight out of the sea, 2.5 to 3 m of rain"),
    dict(name="olympic_queets", kind="west", role="src", lat=47.70, lon=-123.85,
         note="South-west Olympic Mountains above the Queets: greywacke and slate turbidites to 1,500 m, 3.5 m of rain, valley glaciers at the top"),
    dict(name="santa_cruz", kind="west", role="src", lat=37.15, lon=-122.12,
         note="Santa Cruz Mountains, California: sandstone, shale and granite to 1,000 m above the Pacific, 1 to 1.5 m of rain"),
    dict(name="klamath_coast", kind="west", role="src", lat=42.20, lon=-124.22,
         note="Klamath Mountains' coastal front, south-west Oregon: greywacke, schist and serpentinite to 1,200 m, 2 to 3 m of rain"),

    # ---- North: glaciated hard rock, fjord wall to plateau
    dict(name="aurland", kind="north", role="yard", lat=60.88, lon=7.18,
         note="Aurlandsfjord and the plateau above it, western Norway: gneiss walls of 1,300 m from fjord to fjell"),
    dict(name="doubtful", kind="north", role="yard", lat=-45.32, lon=167.08,
         note="Doubtful Sound, Fiordland: gneiss and granite walls to 1,200 m from the fjord to a worn upland"),
    dict(name="lysefjord", kind="north", role="src", lat=59.00, lon=6.32,
         note="Lysefjord, western Norway: granite gneiss walls of 1,000 m below a knobbly plateau with tarns"),
    dict(name="eidfjord", kind="north", role="src", lat=60.44, lon=7.10,
         note="Eidfjord at the head of Hardangerfjord: gneiss and granite walls up to the Hardangervidda plateau"),
    dict(name="milford", kind="north", role="src", lat=-44.62, lon=167.92,
         note="Milford Sound, Fiordland: gneiss walls to 1,700 m, hanging valleys and cirques"),
    dict(name="geiranger", kind="north", role="src", lat=62.10, lon=7.05,
         note="Geirangerfjord and Sunnylvsfjord, western Norway: gneiss walls to 1,500 m and the uplands behind"),

    # ---- East: the dry lee basin, shale and sandstone (71% and 12% of the tile), 0.4 m of rain
    # (hill_country is kept for a later limestone tile: East's southern limestone ridges; it is not used for this tile)
    dict(name="diablo", kind="east", role="yard", lat=37.10, lon=-121.30,
         note="Diablo Range east of San Jose, California: sandstone and shale hills to 1,000 m, 0.4 to 0.6 m of rain"),
    dict(name="john_day", kind="east", role="yard", lat=44.62, lon=-120.05,
         note="John Day country, eastern Oregon: soft tuff, mudstone and basalt-capped hills in the lee of the Cascades, 0.3 m of rain"),
    dict(name="temblor", kind="east", role="src", lat=35.32, lon=-119.78,
         note="Temblor Range, California: folded shale and sandstone, 0.2 to 0.3 m of rain, gullied hills to 1,200 m"),
    dict(name="salinas_gabilan", kind="east", role="src", lat=36.10, lon=-120.75,
         note="Inner Coast Ranges south of Coalinga (Diablo Range's south end): sandstone and shale, 0.3 m of rain"),
    dict(name="ochoco", kind="east", role="src", lat=44.55, lon=-120.55,
         note="Painted Hills and Mitchell, eastern Oregon: soft tuff and mudstone hills under basalt and andesite, 0.3 m of rain"),
    dict(name="hill_country", kind="east_limestone", role="src", lat=29.85, lon=-99.70,
         note="Edwards Plateau's canyon edge, Texas Hill Country: limestone, 0.6 to 0.8 m of rain"),
]


def places(kind=None, role=None):
    return [p for p in PLACES if (kind is None or p["kind"] == kind) and (role is None or p["role"] == role)]
