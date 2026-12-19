"""Real ice-scoured gentle ground (knock-and-lochan) for the scoured-ground study (PROPOSAL work).

Each place is a square box; `src` names the national model (see studies/fabric/real.py):
  kv     Kartverket's national 1 m terrain model, fetched at 2 m and averaged to 8 m
  hrdem  NRCan HRDEM 1 m lidar mosaic, read at 2 m and averaged to 8 m
  srsp   Scottish Remote Sensing Portal lidar (Outer Hebrides 2019, 50 cm), read at 2 m and averaged to 8 m

`flow_deg` is the last ice flow over the box as a compass bearing the ice moved TOWARDS (0 north, 90 east), rounded
to the nearest 15 degrees from published flow maps as remembered: approximate, used only to read knob bearings.

Assynt (Sutherland), asked for by the brief, has no lidar in any Scottish public collection (the 2011 to 2023 phases
and the national programme skip grid squares NC0 to NC2); EU-DEM at 25 m is too coarse for knobs 100 m across. The rough, higher ground
between Loch Erisort and Loch Seaforth on Lewis, the same Lewisian gneiss as Assynt, stands in for it. (East Harris,
tried first, is three quarters sea and lochs in its lidar square.)
"""

from studies.fabric.places import PLACES as _FAB

_BY = {p["name"]: p for p in _FAB}

PLACES = [
    dict(_BY["lewis"], flow_deg=315),
    dict(_BY["vidda"], flow_deg=285),
    dict(name="seaforth", src="srsp", os="NB21NW", os_xy=(122500, 917500), lat=58.08, lon=-6.62, km=4, rock="gneiss",
         kind="knock-and-lochan", flow_deg=0,
         note="South-east Lewis between the heads of Loch Erisort and Loch Seaforth: rough, higher Lewisian gneiss knock-and-lochan, the nearest lidar twin of Assynt; Scottish lidar 2019 at 50 cm"),
    dict(name="parry", src="hrdem", lat=45.33, lon=-80.00, km=4, rock="gneiss", kind="knock-and-lochan", flow_deg=210,
         note="Canadian Shield inland of Parry Sound, Georgian Bay: Grenville gneiss knobs and rock-basin lakes, NRCan HRDEM 1 m lidar"),
    dict(name="french", src="hrdem", lat=46.10, lon=-81.20, km=4, rock="gneiss", kind="knock-and-lochan", flow_deg=210,
         note="Canadian Shield south of Sudbury toward the French River: scoured gneiss and granite knobs, NRCan HRDEM 1 m lidar"),
]
