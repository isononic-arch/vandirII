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

## Tiles on the fourth cut (19 December, second round after the lead's reviews)

Tiles `out/region/L1_harbour4.npz` (95 minutes, 6.5 GB) and `L1_range_coast4.npz` (51 minutes), built on the lead
branch at 4436efe (fourth cut, inflow fix, summit clip); fingerprint SAME. Tide from `python3 -m sim.chain --tides`:
spring range 3.1 to 3.5 m on the harbour tile, about 2.5 m on the range coast's south shore.

What the pass does now, in order (`sim/coast_fine.py`):

1. Waves on a 32 m grid of the whole map's sea with the tile's 8 m shoreline laid in. The ocean swell is the real NE
   Pacific's (mean 3 m, storm 9 m), so the open west shore gets 25 to 45 kW/m (lead's ruling); exposure on the 64 m
   chain's real-scale thresholds (5 and 25 kW/m). `config/coast.yaml` is unchanged.
2. Coast types: the 64 m recipe on the 8 m ground, in blocks, smoothed along the shore.
3. Islets of the 8 m ground with no cause go back under water as shoals: kept are islets on or beside land of the 64 m
   map, islets of 0.05 km2 or more, and hard rock off an exposed shore within 600 m of the mainland (stacks, skerries).
4. Platforms cut into exposed rock where the water at the foot is deep (the cliff has retreated across its bench),
   the cut width smooth along the shore.
5. The shore smoothed by exposure: the signed distance to the waterline is smoothed with a Gaussian 8 m wide on
   sheltered shores and up to 120 m on exposed ones, blended continuously; small headlands are cut to platform, small
   inlets filled to below spring high water (beach or flat). River mouths and fast tidal water stay open; the
   mainland stays one piece; no sea pockets inside the land.
6. Cliff faces built up on exposed rocky shores (hard and soft rock both need exposure 0.3 or more: sheltered shores
   stay low); platforms laid in front where the foot is shallow; stacks on jointed hard rock.
7. Beaches with a berm, a storm ridge on exposed shores and the Dean profile out to the closure depth; pocket beaches
   in coves at valley mouths.
8. Spits on the Dungeness pattern (narrow root, wider recurved tip, older recurves, crest 2 to 4 m above spring high
   water, lagoon behind), only where the shore turns away down-drift over a shelf under 10 m; at most 3 per tile, 4 km
   apart. Drift is capped by supply: 0.5 million m3/yr times the shore's sand supply. Tombolos only behind islets of
   0.01 km2 or more within 1.5 of their own widths of the shore, with waves and sand at the gap.
9. The floor off rocky shores drops away at 1:25 to 1:10 until it meets the 64 m map's floor (no intertidal shelf at
   the foot of a mountain shore), blended by the flat score.
10. Tidal flats: the quiet floor between low water and mean sea level, the floor down to low water minus 4 m lifted
    towards low water and deeper floor (channels) left; edges are contours of the floor, not distances. Salt marsh on
    low land joined to a flat shore, between mean high water neaps and springs; bare mud below neaps. Creeks routed on
    the roughened flat and marsh.
11. Classes: a cliff or platform class only where a face (35 degrees or more, 5 m or more of rise) or a platform
    exists; majority-filtered.

### Harbour tile

| Check | Before the pass | After | Bar |
|---|---|---|---|
| Narrows | 758 m | 758 m | 700 to 780 m |
| Water in the basin box | 16.72 km2 | 16.72 km2 | 16.4 to 16.8 km2 |
| No strait (lowest pass, basin to the far sea) | 224.6 m | 224.6 m | |
| Mainland in one piece | yes | yes (16 rocks under 0.001 km2 left standing off cut platforms) | |
| Land area | 571.61 km2 | 570.67 km2 (-0.16 %) | within 1 % |
| 64 m map islets on the tile | 11 (4 of them above water in the 8 m ground) | all 4 kept | |
| Islets of the 8 m ground drowned | | 58 of 196 (0.47 km2) | |

Built: platforms 1.37 km2 (0.50 cut into exposed rock), cliff faces 0.35 km2, beaches 1.67 km2, tidal flats 7.6 km2,
salt marsh 0.69 km2, creeks 0.26 km2, 2 spits (430 and 620 m, 0.08 km2 each, drift 0.37 and 0.46 million m3/yr after
the supply cap), no tombolos. Cost: 307 s, peak 8.4 GB.

### Range coast tile

Its shore is West's south coast on the channel to South-west: sheltered from the north-west swell (18 transects of
partly exposed shore, none exposed). It holds no open west shore. Land 352.77 to 352.65 km2 (-0.03 %); both 64 m
islets kept; flats 10.1 km2, marsh 1.39 km2 at the estuary and along the south shore, creeks 0.77 km2, 1 spit (700 m),
no cliffs built. Cost: 181 s, 5.2 GB.

### Roughness (studies/coast8/tables.py): 16 m ruler length over 128 m ruler length, per 1 km of waterline

| | Sheltered | Open (partly + exposed) |
|---|---|---|
| 64 m map, harbour tile | 1.07 | 1.04 |
| 8 m ground (fourth cut) | 1.16 | 1.16 |
| After the coast pass | 1.15 | 1.13 |
| Real open mountain and rocky coasts | | Lost Coast 0.96, La Push 1.00, Kalaloch 1.01, Paparoa 1.05, Big Sur 1.07, Olympic north 1.09, Acadia 1.13, Schoodic 1.20 |
| Real coasts with wave-washed benches (lidar waterline crosses the rocks) | | Cannon Beach 1.39, Otter Rock 1.62, Cape Perpetua 1.87; Vancouver Island 1.98 (CDEM, 20 m) |
| Real sheltered | Willapa 1.06, Padilla Bay 1.29, Dungeness 1.28 | |

Open shores now come out a little smoother than sheltered ones and at the top of the real open-coast range. Only 24
open stretches of 1 km on the harbour tile, so the number moves by about 0.02 with small changes.

### Cliffed share (a, b, c of the lead's review)

Definitions: cliff, a face of 35 degrees or more over 16 m within 80 m of the waterline with 5 m or more of rise;
steep rocky shore, 20 to 35 degrees; low shore, gentler. Range front: ground within 1 km inland reaches 150 m.

| Open shore of the harbour tile | Cliff | Steep rocky | Low | Range front: cliff | Lowland: cliff |
|---|---|---|---|---|---|
| 64 m map | 14 % | 44 % | 42 % | 17 % | 0 % |
| 8 m ground (fourth cut) | 39 % | 35 % | 26 % | 46 % | 8 % |
| After the coast pass | 54 % | 19 % | 28 % | 59 % | 26 % |

| Real (6 to 12 km windows, 8 m) | Cliff | Steep rocky | Low | Range front: cliff | Lowland: cliff |
|---|---|---|---|---|---|
| Big Sur | 91 % | 4 % | 5 % | 91 % | |
| Lost Coast (King Range) | 65 % | 28 % | 7 % | 65 % | |
| Olympic coast north (Point of Arches) | 50 % | 25 % | 26 % | | 50 % |
| Kalaloch | 34 % | 48 % | 18 % | 35 % | 18 % |
| Otter Rock | 26 % | 13 % | 62 % | 30 % | 11 % |
| Acadia, Maine | 24 % | 56 % | 20 % | 12 % | 32 % |
| La Push | 17 % | 9 % | 74 % | | 17 % |
| Cape Perpetua | 11 % | 15 % | 74 % | 11 % | |
| Cannon Beach | 6 % | 3 % | 92 % | 8 % | 5 % |
| Vancouver Island, Carmanah (CDEM 20 m, smooths cliffs) | 5 % | 48 % | 47 % | | 5 % |
| Paparoa at Punakaiki (coastal plain) | 0 % | 0 % | 99 % | 0 % | 0 % |
| Schoodic Point | 0 % | 11 % | 90 % | | 0 % |

So: the 64 m map's open shore is 14 % cliffed; the 8 m ground raises it to 39 % (the fourth cut's steep faces at the
shore), and the coast pass to 54 % (cliff faces built on exposed rock). On range fronts 59 % sits between the Olympic
coast north (50 %) and the Lost Coast (65 %); on lowland 26 % between La Push (17 %) and Acadia (32 %). Both inside
the real range of range coasts; the pass's own share of it is 15 points.

Pictures (`pictures/`): `harbour_64_vs_8_*.jpg` and `range_64_vs_8_estuary.jpg` (the 64 m coast types beside the 8 m
pass; `knob_and_nw_island` for the boxy 64 m edges), `harbour_oblique_*.jpg` and `range_oblique_estuary.jpg` (3/4 views
at true scale), `harbour_vs_real.jpg` (the same four panels beside Big Sur, Otter Rock, Acadia, Padilla Bay and
Vancouver Island).

What a geologist would still not believe:

- The straight, boxy shore edges the 64 m map drew (the knob on the harbour's south shore, the south end of the
  north-west island, the city peninsula's south side) are sheltered shores, so the exposure smoothing leaves them; they
  want a rounding of their own (the lead's next item).
- Flats are wide where the 8 m ground left a broad shallow floor near tide level (10 km2 on the south shore): honest
  to that floor, but the floor itself is the region pass's drape.
- Spits are short (0.4 to 0.7 km): West's outer shelf drops below 10 m within a few hundred metres almost everywhere.
- The range coast tile has no open west shore to test the exposed recipe on; a tile on the outer coast south of the
  harbour (x -96 to -80, y -25 to -9) would.


## Third round (evening of 19 December): the river mouth, the shore band, causes, rounding

Work on a crop of the harbour tile (`L1_harbour4_crop.npz`, x -94 to -78, y -40 to -22) while `west_4` builds: the two
do not fit in memory together.

### The harbour river's mouth (km -83.15, -27.65)

Split proposed to West's water session (no reply yet): theirs is the river's own ground down to mean high water neaps
and the creeks on the plain and marsh; mine is everything below neaps (marsh edge, bare flats, delta front) and the shore
band in blocks.

- Delta fronts: one per river of 1 m3/s or more that reaches sheltered water (15 on the harbour tile), set at the
  nearest wide water: a fan of bare flat from mean sea level to low water (radius 300 m x flow^0.5, lobed), then a
  front at 1:16 down to the basin floor. The river's channel is carried across the flat by the creek routing fed with
  its flow. Narrow tidal channels are left open.
- Marsh from neap high water minus 0.25 m (pioneer marsh) to spring high water, with a ragged lower edge; bare mud
  below. The valley plain at +0.6 to 1 m is marsh.
- Pictures: `mouth_iso_ours_{1200m,500m}_{water,drained}.jpg` (x3) and `_true_height.jpg`, beside
  `mouth_iso_real_skokomish_*` and `mouth_iso_real_nisqually_*` (2 m lidar). Goldstream, Cowichan, Nanaimo and
  Squamish are fetched (CDEM), but CDEM holds water and flats at 0 m, so it shows no flats; the Skokomish delta at the
  head of Hood Canal (a mountain river into a deep basin) and the Nisqually delta stand in.

### The shore band (block writer and classes)

- `render/tile.py` draws the shore from the 8 m classes when the tile has them: sand only on beaches, mud only on
  flats, marsh on the marsh, boulders only at cliff feet and on platforms; no nearest-class fill (it drew a ring of one
  width), and beach, shingle and mud soils and dune plants only near the pass's beaches and flats.
- The classes are painted only on ground from low water to spring high water plus run-up, joined to the waterline, and
  on beaches, flats, marsh, platforms and the cells of a face: the width follows the slope and the exposure.
- `harbour_shore_band_width.jpg`, `band.json` (the landward half: mean sea level up; the lidar's water lies wherever
  the tide was): ours open median 0 m (69 % none, under faces), sheltered 12 m (39 % none, p90 64 m); real Acadia 4 m
  (62 % none), Kalaloch 24 m, Otter Rock 68 m (benches), the Skokomish delta 288 m.

### Causes named

- "Outer cliffs" finger spikes: spur ridges of the 8 m relief running past the 64 m shore. Land past the 64 m shore is
  now smoothed at least at 80 m.
- "Cove beaches" lobes and thin necks: the 64 m map's own outline (the drowned-valley layout of the west coast); the
  8 m ground follows it.
- Spits: none on the harbour tile now; only spits of 1 km or more are built, 50 to 120 m wide. West's outer shelf
  carries none that long.

### Rounding straight shores (PROPOSAL, off)

`rounding.enabled` (try with `VANDIR_COAST_SET="rounding.enabled=true"`): straight shores (shore cells within 250 m
against a straight line's count) get coves and points of up to 60 m at about 450 m. `rounding_before_after.jpg`: it
adds small coves, but the knob's and the north-west island's edges are straight at the kilometre scale, which an 8 m
pass cannot honestly redraw. The fix belongs to the 64 m layout (for Nick's 64 m batch).

## The lead's west_4 tile (open west shore), 19 December late — PROPOSAL

Tile `out/region/L1_west_4.npz` (lead's box) built in 113 min at 7.3 GB peak; the coast pass took 376 s at 9.05 GB peak.

- Land changes by -0.22%; mainland in one piece (21 rocks under 0.001 km² cut off); 8 of 8 islets on the 64 m map kept.
- Flats 13.7 km², marsh 3.0 km², 2,227 creek lines (311 km), 16 delta fans, 8 mouth bars.
- Cliff settings tightened (exposure ≥ 0.5 for hard and soft rock, cliff share ≥ 0.5). Cliffed share of the open shore
  (`tables_west_4.json`): 64 m map 13%, 8 m ground 16%, after the pass 29.5% (range front 47%, lowland 11%).
  Sheltered shore 10%. Yardsticks: Olympic and Big Sur range fronts are mostly cliffed; Willapa lowland almost none.
- Roughness (16 m over 128 m ruler) on the open shore: 1.08 on the 8 m ground, 1.155 after the first pass; sheltered 1.09.
  Cause found by drawing the roughest stretches (x -92 km, z -15 to -18): spurs of the 8 m relief 100 to 200 m wide ran
  out into the swell; the platform cut followed each one at a set offset and spared the thin ones (`keep_body`), so the
  cliff foot zig-zagged. New rule (`platform.edge_smooth_m` 80, `max_reach` 3, `stack_keep_m2` 5000): headlands are cut
  hardest, as refraction does on the Olympic coast at Point of Arches. The cliff foot is the shore blurred over 80 m
  and moved inland by the cut width; thin spurs are planed whole to platform; small pieces left on the platform stand
  as stacks. After it: open median 1.112 (inside the real mountain coasts' 0.96 to 1.13), upper quartile 1.156 against
  sheltered 1.173; on 500 m stretches open 1.032 against sheltered 1.063. At the 1 km median the open shore is still a
  little rougher than the sheltered (1.112 against 1.088): partly fixed. Land -0.27%, mainland one piece, 8 of 8 islets.
  Cliffed share of the open shore after it: 23.7% (range front 37%, lowland 12%); planed headlands count as platform.
- Harbour tile with the new rule: narrows 760 m, basin 16.72 km², land -0.23%, 4 of 4 islets; roughness open 1.126
  against sheltered 1.133 (pass).
- Pictures: `west_4_64_vs_8_outer.jpg`, `west_4_64_vs_8_south.jpg`, `west_4_open_iso_*` (1.2 km and 500 m from the
  south-east, with water and drained, heights ×3). The drained floor beyond the cliffs reads spiky at ×3; also to check.

### Mud and marsh in the writer (PROPOSAL, behind `shore.use_8m_classes`)

The hook passed flats and marsh as one "tidal" mask, so the writer split mud from marsh by its own distance rule and
the harbour mouth's plain came out mostly mud (0.26 km² mud, 0.07 km² marsh; 39% of the mud on the pass's flats).
Now `coast8_masks` also gives `flat` and `marsh`: mud only on the pass's flats, marsh on its marsh, the writer's 1 m
rule setting the edge where both are within reach. Mouth after: mud 0.14 km² (95% on flats), marsh 0.19 km² (97% on
marsh): marsh on the upper plain, bare mud on the seaward lobes, as at Nisqually and Skokomish.
Picture: `pictures/mouth_mud_marsh_writer.jpg`.

### Marsh texture at the harbour mouth against Nisqually and Skokomish (`marsh_real.py`, `marsh_ours.py`)

| | marsh km² | channels + ponds share | creek length km/km² | pans per km² (cover) |
|---|---|---|---|---|
| Nisqually (2 m lidar) | 4.39 | 0.065 | 11.3 | 121 (1.1%) |
| Skokomish (2 m lidar) | 2.81 | 0.032 | 6.3 | 87 (0.6%) |
| ours, written blocks (1 m) | 0.20 | 0.065 | 15.2 | 196 (0.8%) |

By number our marsh is not too solid; the pond-riddled look of the real isometric views comes partly from painting an
8 m height window (each low cell shows as water). Rough yardstick only: lidar water is flattened and part of the
Nisqually ground lies behind old dikes. No change made.
