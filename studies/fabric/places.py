"""Real rock walls for the rock-fabric study (PROPOSAL work, iteration 9 brought forward).

Each place is a square box centred on a wall; `src` says which national model serves it:
  kv     Kartverket's national 1 m terrain model (NHM DTM, WCS at wcs.geonorge.no, EPSG:25833), fetched at 2 m
  hrdem  NRCan HRDEM 1 m lidar (cloud GeoTIFF mosaic, found through the STAC catalogue), read at 2 m
  ign    Spain's national terrain model at 5 m (IGN MDT05, WCS), resampled to 8 m
  srsp   Scottish Remote Sensing Portal lidar (Outer Hebrides 2019, 50 cm), read at 2 m
  usgs   USGS 3DEP (1 m lidar where flown, else 1/3 arc-second), ImageServer exportImage, fetched at 2 m in UTM
  tz     Mapzen/Tilezen terrarium tiles (New Zealand: LINZ 8 m DEM; Scotland: EU-DEM 25 m) at 8 m
"""

PLACES = [
    # gneiss and granite fjord walls
    dict(name="naeroy", src="kv", lat=60.905, lon=6.875, km=4, rock="gneiss", kind="fjord wall",
         note="Naeroyfjord near Styvi: anorthosite-gneiss walls 1,200 to 1,700 m high"),
    dict(name="aurland", src="kv", lat=60.885, lon=7.140, km=4, rock="gneiss", kind="fjord wall",
         note="Aurlandsfjord between Flam and Aurland"),
    dict(name="eidfjord", src="kv", lat=60.487, lon=6.975, km=4, rock="gneiss", kind="fjord wall",
         note="Eidfjorden west of Eidfjord village, granite-gneiss walls"),
    dict(name="lofoten", src="kv", lat=67.945, lon=13.060, km=4, rock="granite", kind="fjord wall",
         note="Reinefjorden on Moskenesoya: mangerite and granite walls"),
    dict(name="romsdal", src="kv", lat=62.495, lon=7.730, km=4, rock="gneiss", kind="trough wall",
         note="Romsdalen at Trollveggen: the tallest rock wall in northern Europe"),
    dict(name="lysefjord", src="kv", lat=58.985, lon=6.200, km=4, rock="granite", kind="fjord wall",
         note="Lysefjorden near Preikestolen: granite-gneiss with sheeting and vertical joints"),
    # sheeted granite
    dict(name="yosemite", src="usgs", lat=37.735, lon=-119.605, km=4, rock="granite", kind="trough wall",
         note="Yosemite Valley at El Capitan and Cathedral Rocks, 3DEP 1 m lidar"),
    dict(name="squamish", src="hrdem", lat=49.680, lon=-123.140, km=4, rock="granite", kind="granite dome",
         note="Stawamus Chief, Squamish: sheeted granite dome and walls, NRCan HRDEM 1 m lidar"),
    dict(name="finlayson", src="hrdem", lat=48.468, lon=-123.552, km=4, rock="granite", kind="granite knob",
         note="Mount Finlayson above Goldstream, Vancouver Island: a granodiorite knob (the brief's analogue for West's knob)"),
    # ice-scoured gentle ground: knock-and-lochan
    dict(name="lewis", src="srsp", os="NB32SW", os_xy=(132500, 922500), lat=58.16, lon=-6.55, km=4, rock="gneiss",
         kind="knock-and-lochan", note="Central Lewis moor west of Stornoway: Lewisian gneiss scoured by the ice sheet, Scottish lidar 2019 at 50 cm"),
    dict(name="parry", src="hrdem", lat=45.335, lon=-80.060, km=4, rock="gneiss", kind="knock-and-lochan",
         note="Parry Sound, Georgian Bay: Grenville gneiss scoured by the Laurentide ice, ribbed along its foliation, HRDEM 1 m"),
    dict(name="vidda", src="kv", lat=60.33, lon=7.42, km=4, rock="gneiss", kind="knock-and-lochan",
         note="Hardangervidda's western edge: scoured gneiss knobs and rock-basin lakes, Kartverket 1 m"),
    # limestone platforms cut by canyons (barrancs, calas, wieds)
    dict(name="migjorn", src="ign", lat=39.955, lon=3.985, km=8, rock="limestone", kind="limestone canyons",
         note="Menorca's Migjorn: the Miocene platform's barrancs (Algendar, Trebaluger) ending in calas (Galdana, Mitjana), IGN 5 m"),
    dict(name="migjorn_e", src="ign", lat=39.890, lon=4.170, km=8, rock="limestone", kind="limestone canyons",
         note="Menorca's Migjorn east of Alaior: barrancs of Cala en Porter and Cales Coves, IGN 5 m"),
    dict(name="mallorca_se", src="ign", lat=39.365, lon=3.215, km=8, rock="limestone", kind="limestone canyons",
         note="Mallorca's south-east coast near Cala d'Or and Santanyi: calas at the mouths of torrents, IGN 5 m"),
    dict(name="malta_wied", src="tz", lat=35.835, lon=14.445, km=8, rock="limestone", kind="limestone canyons",
         note="Malta's south-east: wieds (Wied iz-Zurrieq, Wied Babu) through Upper Coralline and Globigerina limestone; terrarium only (coarse)"),
    # dry limestone gorges and ramblas
    dict(name="guara", src="ign", lat=42.275, lon=-0.075, km=8, rock="limestone", kind="limestone canyons",
         note="Sierra de Guara, Huesca: the Mascun and Formiga canyons in Eocene limestone, IGN 5 m"),
    dict(name="gador", src="ign", lat=36.885, lon=-2.640, km=8, rock="limestone", kind="limestone canyons",
         note="Sierra de Gador's southern flank, Almeria: dry barrancos in Triassic limestone and dolomite, IGN 5 m"),
    dict(name="espuna", src="ign", lat=37.885, lon=-1.540, km=8, rock="limestone", kind="limestone canyons",
         note="Sierra Espuna's southern ramblas and gorges, Murcia: limestone and dolomite, IGN 5 m"),
    # New Zealand fjords (LINZ 8 m via terrarium)
    dict(name="milford", src="tz", lat=-44.615, lon=167.880, km=4, rock="granite", kind="fjord wall",
         note="Milford Sound under Mitre Peak: diorite and gneiss"),
    dict(name="doubtful", src="tz", lat=-45.335, lon=167.050, km=4, rock="gneiss", kind="fjord wall",
         note="Doubtful Sound, inner arms"),
    # layered rock faces
    dict(name="oregon", src="usgs", lat=44.300, lon=-123.880, km=4, rock="greywacke", kind="layered face",
         note="Oregon Coast Range near Mapleton: Tyee sandstone and siltstone beds, 3DEP lidar"),
    dict(name="paparoa", src="tz", lat=-42.090, lon=171.420, km=4, rock="greywacke", kind="layered face",
         note="Paparoa Range, Pororari gorge country: granite and sandstone faces, LINZ 8 m"),
    dict(name="torridon", src="tz", lat=57.560, lon=-5.470, km=4, rock="sandstone", kind="layered face",
         note="Liathach, Torridonian sandstone tiers (EU-DEM 25 m through terrarium: too coarse for ledges)"),
]
