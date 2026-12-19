# West's water at 8 m (iteration 2, module E). PROPOSAL

Side session, branch `claude/m3-west-water`, 19 December 2026. Everything here is a proposal until Nick confirms it.
Nothing in the layout builders, plates, rock, climate, `sim/lem.c`, `sim/planet.py`, `sim/ice.py`, `sim/region.py` or
the 64 m settings changed. The whole map was rebuilt and checked: `python3 -m studies.planet.fingerprint` says SAME.

## What it is

A stage after the 8 m tile: `python3 -m sim.water8 out/region/L1_<tile>.npz [--mouth x,y]`, settings in
`config/water8.yaml`, output `out/water/<tile>_water.npz` (+ `.json` with timings and reports). The block writer takes
it with `python3 -m render.tile write OUT --tile L1.npz --water WATER.npz` (one hook in `render/tile.py`).

In nature's order:

1. **Flow.** The tile's natural flow is taken apart into each cell's own runoff (exact: re-summed it gives the tile's
   flow back), scaled by the 64 m map's runoff over the runoff the 8 m pass used, summed again down the tile's own
   links and put through the map's life-size ladder (`run.river_boost`).
2. **Channels.** Every cell draining 0.25 km2 or more carries water. Bankfull width 7 Q^0.5 and depth 0.5 Q^0.4 on the
   life-size flow Q (the map's own rule, `rivers.width_coef`, `depth_coef`; Leopold and Maddock 1953); ordinary water
   at 0.6 of bankfull depth, never under one block.
3. **Lakes** stand at their 64 m level. An outlet the 8 m pass cut below that level gets a rock lip back (at most
   `sill_rock_m`, over at most `sill_len_m`), as lake outlets in real ranges are held by a rock lip or moraine.
4. **Long profiles.** The water never rises downstream. Rapids where the bed over rock is steeper than 6 %
   (step-pool and cascade reaches: Montgomery and Buffington 1997); a fall where a run over rock is steeper than 35 %
   AND three times steeper than the reach around it, dropping at least 2 m and at least half the river's width (capped
   at 8 m): a knickpoint, not a steep creek. The whole drop is put at the lip and the water below runs in the slot the
   fall has cut back, as at Elk Falls on the Campbell or Englishman River Falls.
5. **Valley floors by rock.** Ground beside a river is lowered (never raised) to a floor `coef x bankfull width` wide,
   0.8 m over the ordinary water, rising gently to the wall foot, with a concave toe. The coefficients are read off real
   valleys (below): clay and shale 20, sandstone and mixed 2, greywacke, gneiss and basalt 1.3.
6. **Tides.** High water from the chain's tide map (`high_water_m`). A river's reach whose bed is under high water
   is tidal (its water stands at mean sea level, y 62); ground between mean sea level and high water joined to the sea
   is flats, its top 0.3 m salt marsh. At a named mouth (`--mouth`) the drowned lower valley is shaped as an estuary.

## Real yardsticks (measured, not typed)

`python3 -m studies.water.real` fetches the places at 8 m (terrarium tiles; the sources under them: USGS 3DEP about
10 m in Oregon and Washington, Canada's CDEM about 20 m on Vancouver Island, Environment Agency lidar in East Anglia,
PNOA at Huelva, coarser British data in the Southern Uplands). `python3 -m studies.water.yardsticks` measures them with
the same code (`studies/water/measure.py`) that measures our tiles. Mean flows are from the national gauge records,
from memory, rounded.

Valley floors (ground within 2 m of the river's lowest ground, square to the river every 250 m):

| River | Rock | Mean flow m3/s | Bankfull width by our rule m | Floor m, median (quartiles) | Floor / bankfull | Width 20 m up | 50 m up | Side slope 5 to 50 m up |
|---|---|---|---|---|---|---|---|---|
| Arun, Sussex | Weald Clay, never glaciated | 7 | 19 | 476 (254 to 936) | **25.7** | 1,004 | 888 | 2.5 |
| Siuslaw, Oregon | Tyee sandstone and siltstone | 60 | 54 | 114 (83 to 145) | **2.1** | 444 | 590 | 18.2 |
| Umpqua, Oregon | Tyee sandstone | 210 | 101 | 172 (70 to 332) | 1.7 | 496 | 744 | 11.5 |
| Cowichan, Vancouver Island | sandstone and shale over volcanics | 50 | 50 | 60 (36 to 108) | 1.2 | 560 | 1,114 | 6.4 |
| Nehalem, Oregon | siltstone and basalt | 75 | 61 | 68 (52 to 84) | 1.1 | 508 | 620 | 8.6 |
| Campbell, Vancouver Island | Karmutsen basalt | 100 | 70 | 76 (52 to 144) | 1.1 | 452 | 1,018 | 4.4 |
| Nanaimo, Vancouver Island | sandstone canyon, shale lowland | 38 | 43 | 40 (28 to 53) | 0.9 | 212 | 934 | 5.8 |
| Ystwyth, Wales (glaciated) | greywacke and mudstone | 6 | 17 | 72 (56 to 96) | 4.2 | 244 | 440 | 15.1 |
| Ettrick, Scotland (glaciated; coarse data) | greywacke and shale | 12 | 24 | 148 (109 to 248) | 6.1 | 572 | 988 | 7.3 |
| Nisqually, Washington | glacial drift lowland | 40 | 44 | 652 | 14.7 | 984 | 1,542 | 11.6 |

Reading: rivers that were never (or barely) under ice keep floors one to two channels wide in sandstone, basalt and
greywacke; on clay the floor is twenty-five channels wide. The British greywacke valleys are wider because ice
widened them; West was not under ice (3 km2), so they are not its yardstick.

Hydraulic geometry: the rule 7 Q^0.5 gives 50 m for the Cowichan (about 40 to 60 m at Duncan), 43 m for the Nanaimo,
70 m for the Campbell, 101 m for the Umpqua at Elkton, 17 m for the Ystwyth, 7 m for the Deben above Woodbridge
(widths from maps and memory, not measured here: at 8 m a channel under 20 m is not resolved in the elevation data).

Estuaries (width of ground below spring high water, square to the estuary's axis, against distance from the mouth):

| Estuary | Spring tide m | River m3/s | Mouth (narrowest in first 3 km) m | Width inside m | Length km | Lb km |
|---|---|---|---|---|---|---|
| Deben | 3.4 | 1 | 212 | 480 to 980 | 16 | 13 |
| Orwell | 3.6 | 1.5 | 188 | 430 to 1,110 | 19 | 26 |
| Blackwater | 4.8 | 2 | 2,450 | 1,550 to 4,000 | 18 | 18 |

These are drowned valleys that converge only weakly behind a mouth pinched by shingle, not Thames-type funnels.

## Why the 8 m flows read high (finding)

`studies/water/flowcheck.py` and `studies/water/flowcheck64.py`. The 64 m map routes its last step with runoff from
`climate(h - sea, **climate.settings(cfg))`: the climate block with Nick's climate proposal laid over it. The 8 m pass
(`sim/region.py`, `Whole.runoff`) calls `climate(ck_h - sea, **cfg["climate"])`: the climate block alone, on the
checkpoint's ground. Routing the finished 64 m ground with each:

| Harbour box, 64 m map's rivers | map m3/s | 8 m-pass runoff | proposal, checkpoint ground | proposal, finished ground |
|---|---|---|---|---|
| (-82.9, -25.8) | 32.9 | 1.01 | 0.95 | 1.00 |
| (-75.6, -17.1) | 11.9 | 1.14 | 0.96 | 1.02 |
| (-74.8, -19.0) | 8.9 | 1.12 | 0.96 | 1.03 |
| (-75.6, -28.4) | 7.8 | 1.14 | 0.95 | 1.07 |
| (-75.6, -21.0) | 5.5 | 1.09 | 0.94 | 1.03 |

Over West's land the 8 m pass's runoff is 4 % above the map's on average (0.537 against 0.515 m a year), but 28 %
above it on the dry side (the proposal's lee-floor rule is what changed there). Through the ladder (flow ^ 2.1 between
0.12 and 1.6 m3/s natural) a natural excess of 10 % becomes 22 % in life-size flow. The proposed fix for the lead
(not made here, `sim/region.py` is being reworked): in `Whole.runoff`, `climate(h - sea, ..., **climate_settings(cfg))`
with `from sim.climate import settings as climate_settings`. The water stage corrects the flows meanwhile.

A second flaw of the 8 m pass, found on the dry-side tile: `place_inflow` puts each 64 m river entering the box on
the lowest 8 m cell of the first 64 m cell inside the edge. On the dry-side tile that cell drains 12 km south to
another mouth, so the dry-side river's valley carried 0.04 to 0.09 of the 64 m flow. The water stage takes that inflow
out and puts it on the 8 m cell that drains the most, four 64 m cells inside the edge (`flow.inflow_in_cells`).

## First tile: New Vanton's harbour (`L1_harbour_v3_g`, third-cut settings as merged)

The tile: 100 minutes and 7.2 GB here (one resume after a time-limit stop). The water stage: 65 s, 3.6 GB.

| Check river (64 m map) | 64 m m3/s | 8 m pass | water stage | width 64 m / 8 m |
|---|---|---|---|---|
| (-82.9, -26.0) | 33.0 | 1.04 | 1.03 | 40.2 / 40.8 |
| (-75.6, -17.1) | 11.9 | 1.14 | 1.02 | 24.2 / 24.4 |
| (-74.8, -19.0) | 8.9 | 1.13 | 1.03 | 20.8 / 21.2 |
| (-74.5, -27.3) | 6.3 | 1.16 | 1.09 | 17.6 / 18.4 |
| (-75.6, -21.0) | 5.5 | 1.09 | 1.03 | 16.4 / 16.7 |
| (-82.0, -22.1) | 2.9 | 1.04 | 1.01 | 11.8 / 11.9 |
| (-82.0, -24.0) | 30.6 | 0.05 | 0.05 | the 8 m pass moved this confluence 300 to 700 m |
| (-80.4, -36.0) | 4.4 | 0.76 | 0.77 | a divide moved: 14.2 against 16.3 km2 |

Valleys, measured as the real ones (sections every 250 m along the six largest rivers):

| | floor m, median (quartiles) | width 20 m up | 50 m up | side slope |
|---|---|---|---|---|
| shale, before | 40 (32 to 92) | 380 | 1,120 | 10.5 |
| shale, after | 76 (44 to 146) | 376 | 1,192 | 10.6 |
| greywacke, before and after | 40 (32 to 64 / 95) | 372 | 1,150 | 9.5 to 9.8 |

By these measures the third cut's valleys are not too V-shaped above their floors (real side slopes 4 to 18
degrees, widths 50 m up 440 to 1,110 m); the shale floors were too narrow, and the stage widens them by planation
from the valley bottom (ground at most 8 m over the floor in shale, 4 in sandstone, 2 in greywacke; 3.3 km2 lowered,
median 2.4 m, 99th percentile 7 m). Rivers 10 to 40 m wide keep floors 1 to 2 widths wide in greywacke, as the
Cowichan, Nehalem and Campbell do.

Long profiles: the six largest rivers have concavity 0.72 to 1.13 (0.84 to 1.49 above 10 m) against 0.46 to 0.67
on the real rivers' windows. The cause shows in `pictures/harbour_profiles.jpg`: 10 km at 0.2 to 0.4 % (the lower
Cowichan is about 0.25 %), then 400 to 500 m in 2 km at the range front. That is the ground, not the water.

Lakes: the six 64 m lakes east of the harbour stand at their 64 m level (34 m; the 8 m pass had them at 26.5 to
31.8 m). Main lake 0.68 km2 at 64 m, 0.91 km2 at 8 m inside a 32 m tolerance of the outline. Rock lips of 4 to 8.5 m on
five outlets; lake-head flats of 0.1 to 0.5 km2 each, up to 12.7 m of fill, where the 8 m shore was worn low. Two of
the tile's own lakes of 0.05 km2 and up kept (0.19 km2); 723 smaller hollows filled to their spill as fen (0.40 km2).

Falls and rapids: 227 falls of 2 to 46 m (70 at knickpoints, 157 where a stream on bare rock leaves hard rock for weak,
the cause of Englishman River Falls and Little Qualicum Falls), all on streams up to 4 m wide; none on the rivers,
which run on their own gravel near the harbour. Rapids on 161 of 555 km of channel (29 %, the steep headwaters).

Tidal mouths (spring tide 3.5 m): tidal reaches 0.26 km2; within 400 m of river mouths, flats 4.5 km2 and salt marsh
0.73 km2. The open shore's flats and marsh are left to the coast stage.

## Second tile: the dry-side river's mouth (`L1_dry_mouth`, box -57,-47,-29.5,-19.5)

The tile: 28 minutes, 3.0 GB. The water stage: 30 s, 1.5 GB. `python3 -m sim.water8 out/region/L1_dry_mouth.npz --mouth -49.6,-24.4`.

Flows along the dry-side river: 1.00 to 1.02 of the 64 m map at all four check points (8 m pass alone 0.04 to 0.09);
10.9 m wide at the mouth (64 m: 10.9 m).

The estuary (spring tide 2.3 m here, the inner sea's; not New Vanton's 3.5 m): the lower valley drowned when the sea
rose after the last low stand and was filled with tidal mud. 5.9 km of drowned reach, ending where the valley floor
stands 22 m over high water (the depth of the Deben's buried low-stand channel under its flats). Width below high
water 570 m at 2 km, 490 at 3, 290 at 4, 220 at 5 (Deben: 330 m at 2 km behind its spit, then 480 to 980 m for 15 km;
Orwell 430 to 1,110 m for 19 km). A low-water channel swings across mud flats (0.99 km2), salt marsh at the edges
(0.31 km2), one drowned side creek, valley sides graded at 8 degrees near the high-water line. Ground lowered 4.75 km2,
mean 10 m, at most 22 m.

## Pictures (`pictures/`)

| File | What it shows |
|---|---|
| `harbour_64_vs_8.jpg` | the harbour and its rivers, 64 m map against the 8 m tile with the water stage |
| `harbour_oblique.jpg`, `harbour_lakes_oblique.jpg` | 3/4 views, 64 m, 8 m before, 8 m after |
| `harbour_vs_real.jpg` | the trunk valley beside the Siuslaw, the Cowichan and the Arun, 6 km, same colours |
| `harbour_sections.jpg`, `harbour_profiles.jpg` | cross-sections by rock and long profiles, ours against real |
| `harbour_lakes.jpg`, `harbour_river_mouth.jpg` | close-ups |
| `dry_64_vs_8.jpg`, `dry_estuary.jpg`, `dry_estuary_oblique.jpg` | the dry-side river and its estuary |
| `dry_estuary_vs_real.jpg`, `dry_estuary_width.jpg` | beside the Deben, the Orwell and the Blackwater; width against distance |

## Still wrong

1. Six lakes at one level on an unglaciated valley flat east of the harbour, held apart by fill this stage adds; the
   64 m map has one lake there. Holding outline and level together costs up to 12.7 m of lake-head fill; holding only
   the outline (the third cut) leaves them 5 m low.
2. Big rivers south of the harbour run nearly straight: their walls leave no room for bends (bends are made only where
   the floor has room, `channel.bends`).
3. No falls on any river; streams up to 4 m wide only.
4. L-shaped long profiles (the ground).
5. The dry-side estuary: an open mouth on a straight coast with 36 km of fetch (a spit or shingle bar belongs there:
   the coast stage), a low-water channel of one width, smooth planed patches on spur ends near the head, 6 km long.
6. The 8 m pass still makes pits: 723 hollows filled as fen on the harbour tile.

## Blocks

`python3 -m render.tile write out/water/tile_test --tile out/region/L1_harbour_v3_g.npz --fine out/fine/harbour_v3_g_fine.npz
--water out/water/harbour_v3_g_water.npz "--only=-162,-51;-162,-52"`: two region files across the trunk river in 8 s,
12 MiB (`pictures/blocks_with_water.jpg`). The writer cuts every channel from the water stage's 1 m points (river 40 m
wide here), holds lakes at their held level, and spreads flowing water below each one-block step.

## Seam between tiles

`python3 -m studies.water.seam out/water/harbour_v3_g_water.npz out/water/range_coast_v3_g_water.npz 3`: the harbour
tile against the range-coast tile (range coast: 46 minutes and 3.6 GB for the tile, water stage 56 s and 2.3 GB),
81.6 km2 of overlap at least 3 km inside both. Flows of rivers over 1 m3/s agree within 1 % (10th to 90th percentile
0.995 to 1.009). 67 % of channel cells are the same cells, 94 % lie within 16 m of each other. Water levels differ by a
median 0.28 m, 90th percentile 1.25 m: they follow the ground, which agrees on only 70 % of land within 1 m (the third
cut's seam). So the water stage should run once on joined tiles (`python3 -m sim.region join`), not on each tile.

A lake guard came out of the range-coast tile: a 0.016 km2 lake near (-72.2, -1.9) whose 8 m ground lies 21 m under
its 64 m level would have needed a 25 m rock lip and 48 m of fill. A lake that needs more than `lakes.max_fill_m`
(15 m) is not held; it keeps the tile's own level and the report says so.

## Fourth cut (merged 4436efe), with the lead's review and rulings (evening of 19 December)

The tiles were rebuilt on the fourth cut: `L1_dry_mouth_v4` (28 min, 3.1 GB), `L1_harbour_v4` (about 95 min, 6.5 GB),
`L1_range_coast_v4` (about 55 min, 4.1 GB). The fourth cut routes with the climate proposal and places inflow itself, so
`flow.reroute` is off: the dry-side river carries 1.02 to 1.04 of its 64 m flow before the water stage. The water stage
takes 1.5 to 3 minutes and up to 6.2 GB (most of it recomputing the fourth cut's hard beds).

- Lakes (the lead's ruling: the level wins). The water stands at the 64 m level on the ground the 8 m tile gives; a
  rock lip of at most 2 m; no other fill; lakes joined at one level are one lake. Harbour tile: the main lake 0.681 km2
  at 34.0 m (64 m: 0.68 km2), four of six held (area ratios 1.0 to 1.35), the two smallest keep their 8 m level.
  Range coast: the lake near (-72.16, -1.86) lies at 19.2 m on the 8 m ground against 33.7 m on the 64 m map (a 34 m
  lip would be needed): not held, reported to the ground worker.
- River falls on the fourth cut's hard beds (a river 4 m or wider crossing a hard bed standing more than 3 m proud of
  its graded profile): 4 on the harbour tile, 5.7 m on a 20 m river at (-75.47, -28.28) just above the harbour's head,
  2.8 to 3.2 m on 4 to 6 m streams.
- Rapids are measured over at least two river widths (no false rapids on the lowland trunk).
- Meander belt for rivers 15 m and wider: a floor 8 widths wide (at most 400 m), levees 0.7 m, bends where the floor has
  room, oxbow lakes of varied size and silting (3 on the harbour tile). Sinuosity over 20-width windows: ours median 1.21
  (p10 1.05, p90 1.38); real, measured the same way: lower Cowichan 1.17 (p90 1.47), Nanaimo 1.16 (1.29), Siuslaw 1.05
  (1.20), Chemainus 1.06 (1.33). Streams under 15 m also wander up to 20 m over about 300 m where the floor has room.
- Tidal reaches: never narrower than the river, widening seaward (Lb 2.5 km); over the flats the river's line is carved
  as the main low-water channel and the tile's own narrower channel stays as a side creek.
- The dry-side estuary from causes (`estuary.method: drowned`): the buried valley is the 8 m pass's own deepest ground
  before today's high stand (fine-relief stage and low stands); drowned where it lies under high water (2.1 km, 3.3 km2
  with side valleys, cut up to 18.9 m at the mouth); filled from the head with 32 t/km2/yr over 198 km2 for 7,000 years
  (half trapped): head marsh 1.0 km2 with the river's channel through it, open flats and a channel sized by the tidal
  prism (Jarrett 1976) below. The fill turns on the yield: at 30 no marsh, at 35 all marsh. Yardsticks added: Salmon
  River and Nestucca (tide 2.3 m), Erme and Avon rias (4.7 m).

Seam, fourth-cut harbour and range-coast tiles, 81.6 km2 overlap 3 km inside both: river flows agree within 0.3 %
(p10 to p90 0.997 to 1.002), 92 % of channel cells within 16 m, water levels median 0.12 m apart (p90 1.7 m); the raw
tiles' ground agrees on 65 % of land within 1 m, so the stage runs once on joined tiles (`sim.region join`).

## Harbour mouth in blocks (PROPOSAL, 19 December)

Isometric views of the written blocks round the harbour mouth (16 regions, `studies/water/isoview.py`):
`pictures/iso_harbour_mouth_water_drained.jpg` (1.2 km, water and drained, heights x3),
`pictures/iso_harbour_mouth_500.jpg` (500 m) and `pictures/iso_harbour_mouth_vs_salmon.jpg` (beside the Salmon River
estuary, Oregon, from lidar; the lidar shows the water surface as ground, so its flats read as one tan plain).

Faults found in Nick's "bizarre" scene, and fixed:
- The drowned flood took every low pocket under high water within 9 km of the mouth (2,211 pieces, 4.6 km2), so its
  "head" lay in another bay and this river's valley counted as "near the mouth" everywhere: all sand, no marsh. Now
  only the piece of flooded ground holding the river's trunk: 0.36 km2, 0.59 km long, marsh 0.11 km2.
- The river-floor step ran after the estuary and cut its marsh plain below neap high water. The estuary's fill now
  stands.
- Sea sand covered every flat. Sand now shows only where open water fills at least 45 % of a 150 m radius (the open
  edge); sheltered flats are mud, as at the heads of Cowichan Bay and Saanich Inlet.
- The block writer paints bare mud out to 80 m or more from any tidal water, so a marsh with creeks came out all mud.
  The water stage's marsh, flats and sand now set the writer's style (one hook, `sim.water8.writer_shore`).
- The low-water channel was handed to the writer in 40 m stubs (points over the 8 m sea were dropped): round pools.
  Tidal channel points are now kept.
- The main channel hugged one wall dead straight (bend room was measured to the nearest shore). Room is now measured on
  each side, so it swings out across its flats and back.

Still open: at the estuary head two channel beds braid round each other (clear in the drained view). It is not the
distributaries (keeping them off the main channel changed nothing). The flats' colour is the writer's mud palette.
Marsh creeks (0.4 km, 1 to 2 m wide) do not show at 1.2 km.

## Hand-over at the neap high-water line (PROPOSAL, after the lead's ruling of 19 December)

The water stage no longer hooks into the block writer (`render/tile.py` is the lead's again). It draws rivers, lakes,
falls and the plain above neap high water, nothing seaward of that line, and hands over arrays in
`out/water/<tile>_water.npz` for the coast pass to read and carry through to the writer:

| array | meaning |
|---|---|
| `h` | ground after the water stage (floors, lake sills, the estuary's fill above neap high water) |
| `kind` | 0 dry, 1 river, 2 lake, 3 sea, 4 tidal, 5 rapid, 6 fall, 7 salt marsh (above neap HW), 8 flat, 9 fen, 10 sand flat |
| `chan_centre` | 1 where a 1 m centreline passes through the 8 m cell |
| `chan_width` | widest channel width there (m) |
| `chan_class` | 0 none, 1 river, 2 creek (under `channel.creek_max_width_m`, 3 m), 3 slough (marsh creek), 4 oxbow, 5 lake, 6 fall, 7 rapid |
| `bed`, `wl` | channel bed and water surface heights (m above mean sea level; `wl` NaN off the water) |
| `V` | the 1 m centrelines: x, z, half width, depth, level, kind, flow (m3/s) |
| `handover` | per estuary, the trunk where it meets the neap line: x, z, width, bed, bearing (degrees from north), flow |
| `channel_ends` | every river line's end at the drowned valley's flats, same columns |
| `estuary_plain`, `estuary_marsh`, `estuary_sand`, `h_estuary` | the drowned valley, its marsh, its sea-sand body, its ground after the fill |

Every river line stops for good at its first point on the drowned valley's flats, and the 8 m rasters agree (no river
cells on the flats, none along the valley's edge without a line). No distributaries are drawn: the coast pass splits
the trunk into arms below the line. Map: `pictures/harbour_mouth_handover.jpg`.

Harbour mouth: trunk handed over at (-82987, -26463), 41 m wide, bed +1.9 m, bearing 2 degrees, 35 m3/s; five other
channel ends there. Spring prism 383,000 m3, Jarrett inlet 25 m2.

The braid at the head, traced (a new approach after two tries): the river's own 1 m line and the estuary's trunk line
were both drawn between the drowned valley's head and the sea arm, so they crossed. The straight ruled strip beside the
arm was a tributary's 8 m route hugging the arm's edge. Both are gone with the rule above.
