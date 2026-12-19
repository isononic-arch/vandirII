# West's coast at 8 m (iteration 3) — PROPOSAL

Branch `claude/m3-west-coast`, 19 December 2026. Everything here is a proposal: nothing changes the 64 m whole map,
and the landforms are built on copies of 8 m tiles.

## Commands

```bash
python3 -m sim.region west harbour harbour               # the 8 m tile (about 100 minutes, 7 GB)
python3 -m sim.coast_fine out/region/L1_harbour.npz      # -> out/coast8/L1_harbour_coast.npz (+ .json)
python3 -m studies.coast8.check out/coast8/L1_harbour_coast.npz
python3 -m studies.coast8.pictures out/coast8/L1_harbour_coast.npz studies/coast8/pictures x0,x1,y0,y1
python3 -m studies.coast8.real                           # the real yardsticks (USGS 3DEP lidar, about 5 minutes)
python3 -m render.tile write OUT --tile out/coast8/L1_harbour_coast.npz   # blocks: shore classes read from the tile
```

Needs `out/planet/L0_64.npz` (the whole map) and `out/coast/coast_64.npz` (the chain with tides,
`python3 -m sim.chain --tides`). Settings: `config/coast_fine.yaml` (8 m shapes only) and `config/coast.yaml` (wind,
swell, wave growth, drift and the coast-type recipe, as the 64 m chain uses them). The real yardsticks need
`pip install -e .[real]` (pyproj, tifffile, imagecodecs).

## What the pass does

See the docstring of `sim/coast_fine.py`. In short: wave exposure from fetch over the whole map's sea with the tile's
8 m shoreline laid in; the 64 m coast recipe re-run on the 8 m ground with those waves and the tide; then cliffs,
platforms, stacks, beaches with a berm and storm ridge, Dean-profile shallows, spits, tombolos, tidal flats, salt
marsh and tidal creeks. The block writer reads the shore class from the tile (`render/tile.py`, one hook).

## Real yardsticks

Measured with `studies/coast8/measure.py` on USGS 3DEP lidar (bare earth, 1 to 3 m where flown), read at 2 m and
averaged to 8 m, the same cell and the same transects as our tiles. Waterline at mean sea level, taken as NAVD88 +
1.1 m (memory: NOAA datums at Newport and Toke Point). A cliff is a face of 35 degrees or more over 16 m with 5 m or
more of rise; its height is the ground where the slope eases below 15 degrees. A beach is the width from the waterline
to the first ground over 4 m above mean sea level or steeper than 5 degrees (shores that are not cliffs). The terrarium
tiles of `studies/reference` were tried first and rejected here: their sea-floor blend runs over the beach.

| Place (lidar window) | Exposure | Cliffed share of shore | Cliff height median (p25 to p75) | Beach width median (p25 to p75) |
|---|---|---|---|---|
| Cape Perpetua, Oregon (6 km) | open Pacific | 11 % | 62 m (25 to 128) | 92 m (44 to 182) |
| Cannon Beach, Oregon (6 km) | open Pacific | 6 % | 46 m (28 to 70) | 212 m (156 to 252) |
| Otter Rock, Oregon (6 km) | open Pacific | 26 % | 28 m (21 to 57) | 132 m (92 to 202) |
| La Push, Olympic coast (6 km) | open Pacific | 17 % | 51 m (44 to 56) | 36 m (8 to 84) |
| Kalaloch, Olympic coast (6 km) | open Pacific | 34 % | 32 m (26 to 35) | 44 m (32 to 66) |
| Dungeness, Strait of Juan de Fuca (10 km) | partly sheltered | 3 % | 36 m (26 to 39) | spit and flats |
| Willapa Bay (12 km) | sheltered | 13 % | 29 m (20 to 39) | 40 m (12 to 128) |
| Padilla Bay, Puget Sound (8 km) | sheltered | 2 % | 70 m (63 to 74) | 32 m (8 to 147) |
| Acadia, Maine: Otter Cliffs (6 km) | open Atlantic, drowned granite coast, 3.8 m spring range | 24 % | 25 m (22 to 32) | 12 m (4 to 16) |
| Schoodic Point, Maine (6 km) | open Atlantic, granite ledges | 0 % | none | 16 m (8 to 36) |
| Big Sur near Pfeiffer, California (6 km) | open Pacific, mountains into the sea | 91 % | 116 m (86 to 154) | 84 m (60 to 100) |

From published sources (not measured here):

- Willapa Bay: about 375 km2 at mean high water and 178 km2 at low water, so about half the bay is tidal flat; flats
  a few hundred metres to about a kilometre wide in the middle estuary; salt marsh in patches between the flats and
  the high ground; diurnal range 2.6 to 3.3 m ([USGS OFR 82-425](https://pubs.usgs.gov/of/1982/0425/report.pdf),
  [Washington's Willapa Bay response plan](https://oilspills101.wa.gov/northwest-area-contingency-plan/geographic-response-plans-grps/willapa-bay-grp/)).
- The Wash: spring range 6.5 to 6.8 m, about 45 % of it intertidal, salt marsh 1 to 2 km wide on its sheltered
  shores ([Wikipedia](https://en.wikipedia.org/wiki/The_Wash), [JNCC](https://sac.jncc.gov.uk/site/UK0017075)).
  Scaled to New Vanton's 3.5 m: flats and marsh about half as wide for the same slope.
- Dungeness Spit: about 8 km long, grown about 4.4 m a year to the north-east from 1855 to 1985
  ([NASA Earth Observatory](https://earthobservatory.nasa.gov/images/149674/dungeness-spit)).

## First tile: the harbour (19 December, first look)

Tile `out/region/L1_harbour.npz` (third cut, rebuilt on the agreed map: fingerprint SAME; narrows 739 m, basin
16.69 km2, the same as the recorded third cut). Tide from `python3 -m sim.chain --tides` on the same map: spring range
3.1 to 3.5 m along the tile's shores (New Vanton 3.5 m).

| Check | Before the pass | After |
|---|---|---|
| Harbour narrows | 739 m | 739 m |
| Water in the basin box | 16.69 km2 | 16.69 km2 |
| West's mainland in one piece | yes | yes (13 rocks of under 0.001 km2 left standing off cut platforms: stacks) |
| Land cut to platform | | 0.68 km2 |
| New land (spits and bars) | | 0.33 km2 in all; 5 spits of 0.26 to 1.0 km, none over 0.1 km2; no tombolos |

Shore profiles on the tile against the real places (same measure; exposure by our mean wave power, under 1.5 kW/m
sheltered, 12 and over exposed; our open coast gets 10 to 20 kW/m from the shared wave model):

| | Cliffed share | Cliff height median (p25 to p75) | Beach width median (p25 to p75) | Ground above low water, seaward, median (p75) |
|---|---|---|---|---|
| Ours, exposed and partly (1,051 transects) | 62 to 70 % (54 to 63 % before the pass) | 34 to 67 m (22 to 114) | 52 m (20 to 188) | 40 m (76) |
| Ours, sheltered (9,983) | 16 % | 77 m (44 to 126) | 44 m (12 to 156) | 28 m (268) |
| Real open coasts, Oregon and Olympic | 6 to 34 % | 28 to 62 m | 36 to 212 m | |
| Real drowned rocky and mountain coasts, Maine and Big Sur | 0 to 91 % | 25 to 116 m | 12 to 84 m | |
| Real sheltered, Willapa and Padilla | 2 to 13 % | 29 to 70 m | 32 to 40 m | flats a few hundred m to 1 km (Willapa) |

Built: cliffs 0.79 km2, platforms 2.22 km2 (0.68 of it cut into exposed rock), 54 stacks, beaches 2.76 km2 (pocket
beaches in coves included), tidal flats 2.11 km2, salt marsh 3.75 km2, creeks 0.44 km2.

Cost: the coast pass about 300 s (waves 4 s, coast types 190 s in blocks at 4.1 GB, landforms 45 s), peak 8.3 GB. The
8 m tile itself 112 minutes and 7.2 GB, sharing the machine with the tide solve (87 minutes).

## Second tile: the range coast (West's south shore)

`python3 -m sim.region west range_coast range_coast` (45 minutes, 4.1 GB), then the pass (172 s, 5.1 GB). Its shore is
West's south coast on the channel to South-west, sheltered from the north-west swell (no exposed shore; 82 partly
exposed transects).

| | Cliffed share | Cliff height median | Beach width median (p25 to p75) | Ground above low water, seaward, median (p75) |
|---|---|---|---|---|
| Ours, partly exposed (82) | 40 % | 36 m | 28 m (20 to 170) | 20 m (32) |
| Ours, sheltered (2,556) | 2 % | 36 m | 84 m (20 to 260) | 48 m (437) |

Built: tidal flats 3.55 km2 and salt marsh 2.76 km2 at the estuary on the south coast (the marsh follows the valley
floor up to spring high water, as on Willapa's rivers), 2 spits (0.55 and 1.3 km), creeks 0.46 km2.

Pictures (`pictures/`): `harbour_64_vs_8_*.jpg` and `range_64_vs_8_estuary.jpg` (the 64 m coast types beside the 8 m
pass), `harbour_oblique_*.jpg` and `range_oblique_*.jpg` (3/4 views at true scale), `harbour_vs_real.jpg` (ours beside
Big Sur, Otter Rock, Acadia and Padilla Bay, 3 km squares, same colours), `before_after_*`, `classes_*`, `exposure_*`
for the outer coast.

What a geologist would not believe yet:

- The open coast is too steep for Oregon: about two thirds of it is a face of 35 degrees or more, against 6 to 34 % in
  Oregon and on the Olympic coast. Most of this is the 8 m ground itself (54 to 63 % before the pass), whose hillsides
  plunge into the sea at their failure angle. It sits inside the real range only if West is read as a drowned
  mountain coast (Big Sur 91 %), not as Oregon's terraces or Maine's ledges.
- Spits are smooth bands of near-even width; the longest is 1.3 km. Real spits carry ridges and runnels at 1 m that
  the 8 m grid cannot hold (the block writer's job).
- Tidal flats still end in smooth outer edges that follow distance from the shore, not channels.
- Sheltered beaches are wider than Willapa's and Padilla Bay's (44 to 84 m against 32 to 40 m).
- The wave model is the 64 m chain's, unchanged: our open coast gets 10 to 20 kW/m against 30 to 45 on the real
  Pacific coast, so the 8 m pass uses its own exposure scale (`exposure.power_kw: [1.5, 12]`).
- Drift volumes on the outer coast reach 0.5 to 1.9 million m3 a year (the CERC formula of the 64 m chain): high
  against the Pacific Northwest's 0.1 to 0.5 million (memory). Spits are short there because the water is deep,
  not because sand runs out.
