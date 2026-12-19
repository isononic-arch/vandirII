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
