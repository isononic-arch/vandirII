"""Real places that serve as yardsticks for North's ice forms at 8 m (PROPOSAL, iteration 6).

Each form is judged against several places, never one (the collage rule of 18 December). Heights come from the free
Mapzen/Tilezen terrarium tiles through studies/reference/fetch.py, 16 x 16 km at 8 m. Native resolution by country (as
measured in studies/relief): Norway about 10 m (Kartverket, CC BY 4.0), New Zealand 8 m from 20 m contours (LINZ,
CC BY 4.0), Great Britain coarser (measured per place by `native_m`). Sea floor in the tiles is coarse (GEBCO/ETOPO), so
fjord depths and sills are taken from published soundings in `FJORDS`, not from the tiles.
"""

from __future__ import annotations

# what each place is a yardstick for: troughs (U shape, wall angles), cirques, plateau (knock-and-lochan, lake share),
# icefield (ice surface and outlet tongues), hanging (hanging valleys and steps)
PLACES = [
    dict(name="aurland", lat=60.88, lon=7.18, forms="troughs hanging plateau",
         note="Aurlandsfjord, a side arm of Sognefjord, and the fjell above it: gneiss walls of 1,300 m"),
    dict(name="naeroy", lat=60.87, lon=6.82, forms="troughs hanging",
         note="Naeroyfjord, Sognefjord's narrowest arm: 250 to 500 m wide between walls of 1,200 m, hanging valleys with falls"),
    dict(name="eidfjord", lat=60.44, lon=7.10, forms="troughs hanging plateau",
         note="Eidfjord and Simadalen at the head of Hardangerfjord, up to the edge of Hardangervidda (Voringsfossen, 182 m)"),
    dict(name="hardangervidda", lat=60.10, lon=7.55, forms="plateau",
         note="Hardangervidda's western plateau at 1,100 to 1,300 m: ice-scoured gneiss with hundreds of lakes"),
    dict(name="jostedal", lat=61.66, lon=7.05, forms="icefield cirques",
         note="Jostedalsbreen's plateau icefield (487 km2, ELA about 1,500 m) and its outlet tongues"),
    dict(name="folgefonna", lat=60.05, lon=6.35, forms="icefield plateau",
         note="Folgefonna's plateau ice caps (about 160 km2 in three parts) above Hardangerfjord, ELA about 1,350 to 1,500 m"),
    dict(name="lyngen", lat=69.62, lon=20.15, forms="cirques troughs",
         note="The Lyngen Alps: cirques, aretes and horns to 1,833 m, cirque glaciers, fjords either side"),
    dict(name="lofoten", lat=67.95, lon=13.05, forms="cirques",
         note="Moskenesoya, Lofoten: cirques cut down to sea level, aretes and horns to 1,000 m"),
    dict(name="milford", lat=-44.62, lon=167.92, forms="troughs hanging cirques",
         note="Milford Sound, Fiordland: walls to 1,700 m, hanging valleys (Bowen and Stirling Falls), cirques"),
    dict(name="doubtful", lat=-45.32, lon=167.08, forms="troughs hanging",
         note="Doubtful Sound, Fiordland: gneiss and granite walls to 1,200 m from the fjord to a worn upland"),
    dict(name="assynt", lat=58.16, lon=-5.18, forms="plateau",
         note="Assynt's knock-and-lochan, Sutherland: Lewisian gneiss scoured into knobs and rock-basin lochans"),
    dict(name="lakedistrict", lat=54.53, lon=-3.02, forms="cirques",
         note="Helvellyn and the eastern fells, Lake District: cirques with tarns (Red Tarn, Grisedale Tarn), Striding Edge"),
]

# Published fjord soundings (length km, greatest depth m, sill depth m, typical width km). Sources: Syvitski et al. (1987)
# Fjords; the Norwegian Hydrographic Service charts as summarised by Holtedahl (1967) and Aarseth (1997); Stanton and
# Pickard (1981) for Fiordland. Rounded: they are yardsticks, not stamps.
FJORDS = [
    dict(name="Sognefjord", length=204, depth=1308, sill=165, width=4.5),
    dict(name="Aurlandsfjord", length=29, depth=950, sill=None, width=1.8),
    dict(name="Naeroyfjord", length=17, depth=500, sill=None, width=0.5),
    dict(name="Hardangerfjord", length=179, depth=860, sill=150, width=4.0),
    dict(name="Eidfjord (inner Hardanger)", length=20, depth=460, sill=None, width=1.5),
    dict(name="Lysefjord", length=42, depth=460, sill=13, width=1.5),
    dict(name="Milford Sound", length=15, depth=290, sill=65, width=1.5),
    dict(name="Doubtful Sound", length=40, depth=421, sill=101, width=1.5),
    dict(name="Loch Etive", length=30, depth=150, sill=6, width=1.2),
]

# Published cirque statistics (median or typical values) for the yardstick regions.
CIRQUES = [
    dict(region="Lake District (Evans and Cox 1995)", length_m=(500, 700, 1200), lh_ratio=(2.0, 2.7, 3.6), floor_m=(450, 600, 750)),
    dict(region="Western Norway (Vilborg 1984; Hughes et al. 2007)", length_m=(500, 900, 1800), lh_ratio=(1.8, 2.5, 3.5), floor_m=(700, 1000, 1400)),
    dict(region="Lyngen and Troms (Evans 2006)", length_m=(500, 800, 1500), lh_ratio=(1.5, 2.3, 3.0), floor_m=(400, 700, 1100)),
    dict(region="Fiordland (Barth et al. 2016)", length_m=(400, 700, 1300), lh_ratio=(2.0, 2.6, 3.5), floor_m=(800, 1100, 1400)),
]


def places(form=None):
    return [p for p in PLACES if form is None or form in p["forms"].split()]
