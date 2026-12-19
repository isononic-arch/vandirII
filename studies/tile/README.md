# The West test tile (M3): 8 m maps to 1 m blocks

Built 19 December 2026 on branch `m3/testtile`, for Nick's "Write test tile!". Code: `render/tile.py`
(blocks) and `render/tile_views.py` (pictures and read-back). Settings: `config/tile.yaml`.
**Every setting there is a PROPOSAL** until Nick confirms it. The hand-over for the PC is in
`out/testtile/README_TEST_TILE.md`.

## The box

- It is 8 x 8 regions (4,096 m square), from region (-164, -56) to (-157, -49).
  - In blocks: x -83968 to -79873 and z -28672 to -24577.
  - In world km: x -84.0 to -79.9 and y -28.7 to -24.6.
  - It sits on the south shore of the harbour, about 2 km south of New Vanton's site.
- **Why this box.** I scanned every 8 x 8 box in the third-cut harbour tile and its 8 m land-capability map. I kept
  boxes that have 8 to 45% sea, a summit over 250 m and a river. The best three:

| Box (west, north region) | Sea | Arable | Ground under 5 degrees | Highest | Note |
| --- | --- | --- | --- | --- | --- |
| -164, -55 | 10% | 22% | 15% | 466 m | Most farmland, but the knob's summit falls outside |
| **-164, -56 (chosen)** | 17% | 15% | 8% | 479 m | River mouth, mud flat, knob and some valley flats |
| -164, -57 | | 8% | 5% | | Median slope 30 degrees: too little flat land |

- Flat land is scarce everywhere here. At 8 m the harbour land has a median slope of about 29 degrees. In the
  chosen box about 6% of the land is near-level at 1 m (under 8 m of rise across 65 m).
- Real analogue: the head of Saanich Inlet. There, the Goldstream River reaches the sea over a mud flat under
  Mount Finlayson (419 m), a steep, rocky, wooded hill.
- Rock in the box: greywacke 49%, shale 32%, granite 19% (the knob).

![location](pictures/tile_location.jpg)

## Method

### Height: 8 m to 1 m

1. **Smooth upsampling.** The 8 m ground is enlarged to 1 m with Catmull-Rom splines. This keeps every 8 m height
   and slope, and invents no hill or hollow.
2. **Fine detail by ground kind.** Noise is keyed on world position, so the same block always gets the same value
   and neighbouring regions agree. It has five octaves, at wavelengths of 48 m down to 3 m. Its strength depends on
   what the ground is:

   | Ground | Strength (standard deviation) |
   | --- | --- |
   | Bare rock | 1.4 m |
   | Scree | 0.45 m |
   | Stony soil | 0.35 m |
   | Deep soil | 0.25 m |
   | Shingle | 0.12 m |
   | Alluvium | 0.08 m |
   | Beach | 0.05 m |
   | Tidal mud | 0.03 m |

   - The ground kind comes from the 8 m soil and outcrop maps. Steepness adds rock: 3.5% more for each degree
     over 38 degrees.
   - The detail fades to nothing within 3 m of the shore and 6 m of a channel, so it cannot block rivers or
     dent the sea edge.
3. **Rivers** come from the river vectors in the 8 m tile: centre line, width, depth and water level.
   - They are densified to 1 m and found with a nearest-neighbour search.
   - Inside the channel, the bed is cut to below the water level, and the bed shape follows the depth.
4. **Creeks** come from the 8 m flow.
   - Every cell draining at least 0.25 km² that has no mapped river gets a creek.
   - Width is 2.2 x (area in km²)^0.35, between 1.5 and 12 m. Depth is 0.45 + 0.25 x area^0.3 m, at least 0.8 m.
   - Creek lines are smoothed, so they do not follow the 8 m grid.
5. **Water steps.** Water in Minecraft is level by the block. A river falling 1 m per 100 m becomes still pools
   joined by 1-block steps.
   - Below each step, the water's top surface flows for up to 7 blocks: a riffle.
   - Water levels are forced never to rise downstream, and to meet the river, lake or sea they run into.
   - Banks are at least 1 block above the water within 2 m of the channel, so no water hangs over open air.
6. **Lakes** are level at the 8 m lake level, with a rim.
7. **The sea** fills every hollow below y 62 that connects to the open sea or to a river mouth. Hollows below
   y 62 that do not connect are raised to y 62.

### Tide (PROPOSAL)

- The top water block, y 62, stands for **mean sea level**.
- The spring range here is 3.5 m, so spring high water is about y 64.
- On flat shore (8 m slope under 3 degrees, not sand beach):
  - Ground up to y 63 is mud: the tidal flat, shown at half tide.
  - Ground at y 64 is salt-marsh mud with marsh plants.
  - The foreshore up to y 64 takes the 8 m coast class: sand beach, shingle, mud or boulder.

### Columns

From the bottom up:

1. Bedrock at y -64.
2. Rock by unit, from the palette tables below.
   - Bedded rock dips 22 degrees towards 035, with gentle folds about 14 m high and 420 m apart. Bands are
     0.2 to 4 m thick.
   - Massive rock (granite and fault rock) is drawn as patches seen from above, not as bands.
3. Regolith (broken rock) and soil, to the mapped depths, at most 5 m and 2.5 m.
   - Alluvium and marine sediment are layered flat under valley floors and the sea, up to 20 m deep.
4. The surface block and a plant, from the plant community.
   - Communities are grouped as conifer, broadleaf, riparian, wet, open, heath, dune and snow.
   - Canopy gaps become glades.
   - Each group has its own top blocks and plant chances.

| Rock unit | Bed blocks (by weight) | Scree | Regolith |
| --- | --- | --- | --- |
| Greywacke | stone 4, andesite 3, tuff 2, deepslate 1 | gravel, andesite, stone, cobblestone | coarse dirt, gravel |
| Shale | tuff 4, deepslate 3, stone 2 | gravel, tuff, cobbled deepslate | coarse dirt, clay, dirt |
| Granite (massive) | andesite 5, stone 4, diorite 2, granite 0.3 | gravel, diorite, andesite, cobblestone | gravel, coarse dirt |
| Fault rock (massive) | tuff 3, deepslate 2, cobbled deepslate 1, gravel 1 | gravel, tuff | gravel, coarse dirt |

Other units (gneiss, sandstone, limestone, chalk, basalt, reef and more) are in `config/tile.yaml`, ready for other
tiles.

### Where Minecraft forces a compromise

- **Granite.** Minecraft's "granite" is pink. Grey granodiorite, like the Saanich and Coast Mountains rock, is
  drawn as andesite, stone and diorite. Pink granite appears only in small dykes (0.6% of the surface).
- **Dune grass.** Short and tall dry grass stand in for dune grass.
- **Forest floor.** Moss blocks stand in for the thick moss of a rainforest floor.
- **Mud.** Mud blocks are much darker than real estuary mud.
- **Grass colour.** Biomes are vanilla `forest` and `ocean`, so grass and water colours are vanilla.

### Not done

- **No trees.** The forest floor is left with low plants: leaf litter, fern, large fern, short grass, bush and
  wildflowers.
- No caves, ores, paths or buildings.

## The edge (PROPOSAL)

- A ring one region (512 m) wide surrounds the box.
- Over 448 m, the ground blends from the tile down to y -50, the `vandir_sea_relief` generator's floor. The outer
  64 blocks are flat sea floor.
- The generated floor wanders between y -54 and y -45. So there can be a step of up to about 4 blocks where the
  two meet, under about 110 m of water.
  - M1's floor hand-over (`render/handover.py`) would remove the step, but it needs a server run to read the
    floor. It was not used here.

## Shore and water, test tile v6 (PROPOSAL, 19 December 2026)

What changed after v5, and what it measures (write `out/tt_G`, verify with the tile read from `write_stats.json`):

- **Beaches.** Wave exposure is the fetch over open water: 16 directions, capped at 2 km, on the 8 m map. A straight
  shore on the harbour basin scores about 0.35; the bay head at the river mouth about 0.25. Where the shore faces open
  water and no sheltered flat fronts it, a strip 3 to 15 blocks wide runs along the waterline (`beach_strip`). It is
  wider with exposure and narrower on steeper ground, gravel at low exposure grading to sand at high. Off it the floor
  rises at 1 in 8 (sand) or 1 in 5 (gravel).
  - Shoreline blocks (dry, touching open sea; 3,074): beach and gravel 0.8 % -> 61 %, mud 0.3 % -> 14 %, marsh
    0.2 % -> 0 % (it lies behind mud or beach), rock or boulder 97.5 % -> 24 %.
  - Check wanted: these shares are believable for a sound like Puget Sound or Hood Canal, where most shore is mixed
    sand and gravel beach. The published share (Washington DNR ShoreZone, or Shipman 2008's shoreform typology) has
    not yet been looked up and set beside them.
- **Tidal flats.** Mud with clay and packed mud. A coarser mix with gravel and coarse dirt lies within 3 blocks of
  channel water. Creek-side mud narrows with distance from open water, to 0.1 of its width 600 m inland.
- **Marsh pans.** Each is sunk one block, holds water at the marsh's level, and is 20 to 120 blocks. Verify counts
  them as `marsh_pans_allowed` (128); any other detached water over 50 blocks fails it.
- **Riffles.** The 8 m river levels come as a staircase (52 % of 1 m steps along the line have no fall), so every
  one-block step sat on an 8 m cell edge, square to the flow. Levels are now smoothed along the line over 151 m. Fronts
  slant, bow and are ragged. Below each, the game itself spreads a flowing sheet 7 blocks long.
- **Oxbow.** The cut-off loop lies in a scar at the river's level: y 72, the river beside it y 72 to 73. Inside the
  loop the old point bar rises at 1 in 8; outside, the old cut bank is a 45-degree vegetated scarp. Each silted end is
  graded to a block over the water and is mud for its length (20 to 40 m), then marsh.
  - The scar is up to 6 m deep because the 8 m plain stands that far above the river there. That is a matter for the
    8 m ground, not the writer.
- **Hill stripes.** `step_break_m` 0.4 makes the one-block contour steps wander.
- **Against the 8 m ground** (land cells; v5 -> v6): mean 0.356 -> 0.419 m, p99 2.34 -> 2.40 m, max 4.48 -> 4.99 m.
  Of the +0.062 m in the mean:

  | Area | 8 m cells | Share of the rise |
  | --- | --- | --- |
  | Hills (`step_break`) | 198,130 | +0.061 m |
  | Shore within 80 m of the sea | 2,716 | +0.001 m |
  | River banks within 60 m | 965 | +0.0002 m |
  | Oxbow scar within 130 m | 816 | +0.0001 m |

  The oxbow's own cells are mostly river-class cells, which the check leaves out.
- Water faces open to the air: 2 (as v5). Seam step at most 5 (as v5). Detached water: none besides the oxbow and
  the pans.

## Measurements

The machine has 4 cores and 15 GB, shared with two other workers. The tile used 2 worker processes.

**Writing**

| What | Value |
| --- | --- |
| Context (crops, rivers, creeks) | 7 s and 830 MB, once |
| Write, 100 regions | 396 s wall time with 2 workers |
| Inner regions (64) | 5.6 to 14.0 s each (median 7.6), 4.0 to 8.3 MiB each (median 5.8), 379 MiB in all |
| Ring regions (36) | 4.9 to 15.1 s each, 4.0 to 6.0 MiB each, 161 MiB in all |
| Peak memory per worker | 670 MB |
| All region files | 540 MiB, 318 MiB zipped |

- The smallest region file is 4 MiB because every chunk takes at least one 4 KiB sector.
- Time per region splits as ground 1.6 to 4.7 s, columns 0.3 to 1.1 s and encoding 1.2 to 12 s.

**Read-back** with `render/chunks.decode_chunk` (`render.tile verify`):

- **19,200 of 19,200** columns are right: 24 chunks in each of the 100 regions, 8 columns each. Top block, water
  top and bedrock all checked. No unknown block names.
- Against the 8 m tile: 1 m ground averaged over each 8 x 8 cell, minus the 8 m height, on land.
  - Median 0.00 m, mean absolute 0.39 m, 99th percentile 2.5 m, largest 4.3 m.
  - The detail does not move the land.
- 99.5% of sea columns have their top water block at y 62. The other 0.5% were not looked at one by one.
- Steps between neighbouring columns across region seams match steps inside regions (99th percentile 1 block).
- No grass under water.

**Paper 26.3 build 277** (`studies/tile/paper_check.py`):

- Fresh world with the two packs and seed 20261215.
- **322 of 322** block checks passed at the five places.
- No chunk errors. Each 128 x 128 patch loaded and lit in under 1.4 s.
- Re-saved chunks grew from 3.2 to 3.8 KiB on average (the server adds light). 40% of re-saved chunks need
  more than one sector.

**Surface shares in the box**

| What | Share |
| --- | --- |
| Broadleaf floor | 34% |
| Glade | 13% |
| Conifer floor | 7% |
| Riparian | 3% |
| Bare rock | 14% |
| Scree | 6% |
| Stony and heath | 3% |
| Shore (mud, beach, shingle, boulder) | 3% |
| Sea | 14% |
| Rivers and creeks | 0.7% |

## Pictures

- `pictures/tile_surface.jpg`: top-down surface blocks, with the places numbered.
- `pictures/tile_surface_legend.png`: legend for the surface map.
- `pictures/tile_relief_8m_vs_1m.jpg` and `pictures/tile_relief_closeup.jpg`: the 8 m tile beside the 1 m blocks,
  shaded relief.
- `pictures/tile_oblique.jpg` and `pictures/tile_oblique_closeup.jpg`: views from the south.
- `pictures/tile_location.jpg`: the box on the harbour tile.

Full-size versions are in `out/testtile/pictures/`.

![surface](pictures/tile_surface.jpg)
![oblique](pictures/tile_oblique.jpg)
![relief](pictures/tile_relief_closeup.jpg)

## Findings about the inputs

- **The knob is too steep.**
  - The granite knob has a median 8 m slope of about 50 degrees. Its outcrop share is about 0.47, so 70% of it is
    rock or scree.
  - Real granite hills of this size, such as Mount Finlayson and Mount Work, are steep in places but not
    everywhere.
- **The estuary has cut banks.** The third cut's river step leaves the estuary floor at -0.4 m, with straight
  banks about 5 m high along 8 m cell edges. They show in the 1 m relief.
- **Only the trunk river is mapped.** The third cut's river vectors hold only the trunk river (30 to 41 m wide,
  about 35 m³/s). The side streams here come from the creek network.
- **The climate is wetter than the analogue.**
  - Rain is 1.64 to 1.85 m a year, and the mean temperature about 12.4 °C. The 8 m plant map gives Atlantic oakwood
    and temperate rainforest.
  - That matches Nanaimo, Vancouver or Killarney's oakwoods better than dry Saanich or Sequim (under 0.9 m of
    rain).
- **No mapped snow, no mapped tidal-flat width.** The 64 m coast map gives no tidal-flat width in the box. The flat
  comes from the slope rule above.

## Re-running

```
VANDIR_OUT=<repo>/out python3 -m render.tile write OUT_DIR --tile <ground.npz> --fine <fine.npz> --workers 2
python3 -m render.tile verify OUT_DIR OUT_DIR/verify.json --tile <ground.npz>
python3 -m render.tile pictures OUT_DIR PICTURES SMALL --tile <ground.npz>
JAVA=... PAPER_JAR=... python3 -m studies.tile.paper_check OUT_DIR SERVER_DIR OUT.json   # needs OUT_DIR/places.json
```

- The ground and the fine maps must come from the same cut.
- The box is set in `config/tile.yaml` under `box`.
- `places.json` (a list of `{label, x, z}`) is written by hand.
