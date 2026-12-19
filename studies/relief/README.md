# Fine relief at 8 m: where does it come from?

A side-by-side test, 18 December 2026, for the 8 m regional pass (M3). The 64 m whole map has the right mountains and
valleys, but upsampled to 8 m it is too smooth: median slope 12 degrees against 21 to 27 in real wet coastal ranges, and
the engine comparison (`studies/tools/`) showed that 30,000 years of stream-power erosion, with any engine, does not fix
it. This study builds four candidate sources of fine relief on the same three tiles and judges them in the brief's order:
realism in the game, then speed, then upkeep.

**Everything here is a PROPOSAL.** The winners per kind of country are for the "Tool comparisons" table in
`DECISIONS.md`, which the lead and Nick decide. New settings live in `config/relief.yaml`; nothing in the 64 m run reads it.

## Results in brief (PROPOSAL)

| Kind of country | Proposed winner | Why |
|---|---|---|
| Wet river-cut ranges (West; Vancouver Island, Oregon Coast Range kind of country) | **A, process only** | 7 of 10 measures inside the real range (C also 7, B 6, D 1); the best-organised valley network by eye; no data to download or licence; the brief expected river-carved hills to stay simulated. Runs 15 minutes per 16 km tile |
| Glaciated fjord and plateau country (North; western Norway, Fiordland kind) | **No clear winner yet; B provisionally** | Every candidate scores 5 or 6 of 10, about the same as the untouched 64 m surface (7): the ice-carved 64 m relief already sets most measures. A, B's unifying pass and C cut V-notches into the U-shaped glacial valleys (valley shape 1.0 against 1.35 to 1.63 real). B is the route to the missing glacial texture (knobbly plateaus, cirque walls), but only with finer data than the free tiles hold (about 40 m in Norway) |
| Dry soft-rock hills (East; Diablo Range, John Day kind) | **B, real detail** | 9 of 10 measures inside the real range (A and C 5, D 4). A barely changes the ground: with 0.04 m a year of runoff its rivers have almost no power, so drainage density stays at 3.2 km/km2 against 5.3 to 6.2 real |
| Any | D is a baseline only | 1, 5 and 4 of 10. Twice the real fine drainage density (its noise makes channels everywhere), grid bias 1.14 on West, star patterns where the slope direction turns, streaks that read as generated |

- Measured on the three 16 x 16 km tiles at 8 m against two or three real places per tile (tables below). The judgement by
  eye is the lead's and Nick's: see the pictures, and judge `lineup.jpg` before opening the key.
- What no candidate fixes yet: river profiles are too concave wherever the kernel runs at 8 m (0.68 to 1.31 against 0.25 to
  0.86 real), and valleys are V-notches where real ones have floors (valley shape 0.8 to 1.0 against 1.15 to 1.8). The
  real values may be raised a little by the real data's coarser cells, which round valley bottoms (inferred).
- Seams: D matches across overlapping tiles exactly; A, B and C differ by 1 to 2.6 m on average and up to 100 m at a few
  places, still about 1 m at 2.5 to 3 km from a tile edge. Process-made relief needs whole lands or wide feathered overlaps.

## Pictures

In `studies/relief/pictures/` (full size in `out/relief/`):

- `sheet_west.jpg`, `sheet_north.jpg`, `sheet_east.jpg`: two real places, then the start and A to D, at 16 km, 4 km and
  1 km across; same light; colour by height above each place's own low ground.
- `oblique_west.jpg`, `oblique_north.jpg`, `oblique_east.jpg`: a 4 km piece of one real place and of each candidate in a
  3/4 view at true scale. (On North the window falls on a lake-filled trough, drawn as flat green ground.)
- `lineup.jpg`: the blind line-up, real and simulated 4 km panels shuffled, every panel from a different place. The key is
  in `out/relief/lineup_key.md`, not here.
- `spectra.jpg`: height spectra, slope distributions and hypsometric curves, candidates against the real places.
- `seams.jpg`: the height difference between two overlapping tiles, per candidate.
- `patches_west.jpg`: which real place each of B's 1 km patches came from, how it was turned, and the transferred detail.


## The tiles

Three 16 x 16 km tiles, cut from the 64 m whole-map run (`out/planet/L0_64.npz`, rebuilt 18 December), upsampled to 8 m
(cubic), with a 1 km halo on every side for context. Rock at 8 m comes from the design's rock-as-a-function-of-place-and-
height (`sim/tectonics.World.rock`), read on an 8 m raster.

| Tile | World km (x, y) | What it is | Rock | Rain |
|---|---|---|---|---|
| West | -85 to -69, -25 to -9 | The engine comparison's tile: West's range at 1,612 m down to the south-west coast | greywacke 44%, shale 21%, granite 19%, gneiss 12% | 0.8 m/yr runoff |
| North | -80 to -64, -70 to -54 | Fjords on the west rising to the gneiss plateau on the east, glaciated | Precambrian gneiss 99% | 1.5 m/yr runoff |
| East | 24 to 40, -12 to 4 | The dry lee basin: shale and sandstone hills to 1,060 m | shale 71%, sandstone 12%, limestone 9% | 0.4 m rain, 0.04 m/yr runoff |

## Real places

Yardsticks are only measured and shown; sources only give detail to candidate B. No place is both, so B is never judged
against the ground it was built from. Several sources per tile, never one (the collage rule of 18 December).

| Tile | Role | Place | Native detail, m (measured) |
|---|---|---|---|
| West | yardstick | Paparoa Range behind Punakaiki, New Zealand | 50 |
| West | yardstick | Oregon Coast Range at Cape Perpetua | 27 |
| West | yardstick | Big Sur, Santa Lucia Range, California | 27 |
| West | source | King Range, Lost Coast, California | 16 |
| West | source | South-west Olympic Mountains above the Queets, Washington | 22 |
| West | source | Santa Cruz Mountains, California | 27 |
| West | source | Klamath Mountains' coastal front, south-west Oregon | 27 |
| North | yardstick | Aurlandsfjord and the plateau above it, western Norway | 41 |
| North | yardstick | Doubtful Sound, Fiordland, New Zealand | 16 |
| North | source | Lysefjord, western Norway | 41 |
| North | source | Eidfjord at the head of Hardangerfjord, Norway | 33 |
| North | source | Milford Sound, Fiordland | 16 |
| North | source | Geirangerfjord and Sunnylvsfjord, Norway | 41 |
| East | yardstick | Diablo Range east of San Jose, California | 33 |
| East | yardstick | John Day country, eastern Oregon | 27 |
| East | source | Temblor Range, California | 27 |
| East | source | Inner Coast Ranges south of Coalinga, California | 41 |
| East | source | Painted Hills and Mitchell, eastern Oregon | 27 |

- All heights come from the free Mapzen/Tilezen terrarium tiles (`studies/reference/fetch.py`), at 8 m.
- "Native detail" is measured (`studies/relief/real.py`): the shortest wavelength at which a place's height spectrum still
  follows its own power law. Grid cells are 4 to 8 m everywhere, but the data underneath is coarser: USGS 3DEP 1/3
  arc-second (10 m) in the United States, Kartverket's 10 m model in Norway, and LINZ's 8 m model in New Zealand, which was
  drawn from 20 m contours and so carries little under 50 m (Paparoa). Doubtful and Milford read finer (16 m).
- So every real yardstick is blurred below 20 to 50 m. The fine spectral slope is fitted between 40 and 600 m for that reason.
- A limestone source (Edwards Plateau, Texas Hill Country) was fetched for a later limestone tile and is not used here.

## The candidates

| | What it does | Where it gets its detail |
|---|---|---|
| **A, process only** | The project's own kernel (`sim/lem.c`) run as an 8 m refinement: no tectonic uplift; rivers cut only below channel heads (2,000 m2); nonlinear soil creep rounds hilltops; slopes fail at 8 m angles per rock; bank erosion from 0.3 km2 gives valleys floors; 120,000 model years | From erosion alone, starting from the 64 m surface plus 1 m of random roughness |
| **B, real detail** | Real ground split into scales; the part shorter than about 600 m is laid on the 64 m surface in 1 km patches, each turned so that the real slope's downhill direction follows the simulated one, mirrored at random, rescaled by local slope; patches blend over 300 m; then a short unifying erosion pass (20,000 model years) | Three or four real places per tile, never the yardsticks |
| **C, hybrid** | B's surface as the starting roughness for A's full run | Both |
| **D, shaped noise** | Position-keyed noise (16 to 600 m) stretched along the downhill direction, sharpened into crests, scaled by slope, damped on 64 m valley floors | A formula; only its size per kind of country is taken from the real sources |

Every candidate ends with the same drainage clean-up (`common.clean_drainage`): closed hollows deeper than 3 m and larger
than 5,000 m2 stay as lakes; smaller ones are filled with a rise of 0.1 mm per metre (priority-flood with epsilon, Barnes and
others 2014), so every stream runs downhill to the sea, a lake or the tile edge.

### How A was tuned (on a 5 x 5 km piece of West first, then on the whole tiles)

- 4,000 to 60,000 model years at the 64 m erodibility barely changed slopes (16 degrees, as the engine comparison found).
  The fine valley network needs about a million years to form; the run stands for that by multiplying erodibility by 10 for
  120,000 model years (`k_factor`).
- The speed-up applies only to hillsides and small valleys. It fades out between 0.3 and 3 km2 of 64 m drainage area,
  because trunk rivers were already graded at 64 m: sped up, they cut to near-flat profiles (half of all channel cells
  draining 3 to 10 km2 came out flatter than 0.1%).
- The 64 m failure slopes, with their place-to-place spread (11 to 57 degrees across West), were tuned for 64 m cells and
  made patches of 60-degree ground at 8 m. A uses its own angles per rock, calibrated on the real slope tails
  (`sc8_deg` in `config/relief.yaml`): greywacke 39, shale 34, gneiss and granite 46, North's gneiss 58 degrees.
- The long wavelengths (over about 1.5 km) are held to the 64 m surface by a slow uplift or sinking field recomputed every
  10 steps (spectral nudging, as climate models downscale). An instant correction lifted valley floors as smooth bumps and
  dammed the rivers.
- The tile rim follows the interior (an open edge), so rivers that cut down are not dammed at the tile edge.

### How big the fine relief is in real ground

Measured on the sources (fine band = ground minus its 120 m Gaussian low-pass, local rms over about 100 m):

| Country | Fine relief, m rms | Changes with slope? |
|---|---|---|
| Wet coastal ranges (King Range, Olympics, Santa Cruz, Klamath) | 15 to 20 | Hardly: as big on gentle ground as on steep |
| Fjord country (Lysefjord, Eidfjord, Milford, Geiranger) | 9 on the plateaus to 30 on the walls | Strongly |
| Dry soft-rock hills (Temblor, Coalinga, Painted Hills) | 5 to 13 | Up to a regional slope of about 0.1, then flat |

D takes its size from this table; B rescales each patch by it.

## Numbers

Measured by `studies/relief/measure.py` on the inner 16 x 16 km of each tile and on each real place (full set, with the
sources and more measures, in `out/relief/numbers_<tile>.csv`; inside-the-range counts in `out/relief/summary.md`).
Spectral slope: how fast height variation falls from long to short waves (higher = smoother at short waves). Fine
drainage: channels draining 0.01 km2 or more. Hilltop curvature: negative = rounded. Valley shape: height above the
channel grows as distance^b, 1 a V, 2 a U. Grid bias: 1.0 = slopes do not favour the grid's eight directions. Every
candidate drains fully downhill after the clean-up (share 1.0; real elevation models hold many small pits).

### West

| | Start (64 m upsampled) | A process | B real detail | C hybrid | D noise | Real: Paparoa | Real: Oregon Perpetua | Real: Big Sur |
|---|---|---|---|---|---|---|---|---|
| Median slope, deg | 12.7 | 19.7 | 18.6 | 21.9 | 15.1 | 20.7 | 23.2 | 27.2 |
| 90th pct slope | 32.7 | 41.6 | 38.9 | 41.9 | 35.0 | 38.6 | 35.9 | 39.8 |
| Share over 35 deg | 8% | 21% | 15% | 22% | 10% | 16% | 12% | 23% |
| Spectral slope 0.2-10 km | 3.90 | 3.35 | 3.45 | 3.30 | 4.00 | 3.35 | 3.25 | 3.42 |
| Spectral slope 40-600 m | 7.82 | 4.69 | 4.57 | 4.79 | 3.26 | 5.32 | 4.49 | 4.52 |
| Fine drainage, km/km2 | 4.90 | 6.36 | 6.24 | 5.57 | 9.92 | 6.20 | 5.64 | 7.00 |
| Hilltop curvature, 1/m | -0.0052 | -0.0162 | -0.0126 | -0.0154 | -0.0121 | -0.0189 | -0.0155 | -0.0222 |
| Valley shape b | 1.25 | 0.85 | 0.83 | 0.87 | 0.88 | 1.77 | 1.20 | 1.15 |
| River concavity | 0.25 | 0.68 | 1.08 | 1.18 | 0.86 | 0.52 | 0.25 | 0.34 |
| Grid bias | 0.96 | 1.01 | 1.01 | 1.01 | 1.14 | 1.00 | 1.08 | 1.03 |

### North

| | Start (64 m upsampled) | A process | B real detail | C hybrid | D noise | Real: Aurland | Real: Doubtful |
|---|---|---|---|---|---|---|---|
| Median slope, deg | 22.4 | 22.1 | 22.2 | 23.1 | 22.8 | 22.9 | 34.5 |
| 90th pct slope | 44.8 | 43.9 | 45.4 | 45.3 | 43.5 | 47.1 | 52.4 |
| Share over 35 deg | 24% | 23% | 25% | 26% | 23% | 25% | 48% |
| Spectral slope 0.2-10 km | 4.29 | 4.20 | 4.13 | 4.11 | 4.54 | 4.34 | 3.85 |
| Spectral slope 40-600 m | 5.60 | 4.99 | 5.01 | 5.12 | 3.17 | 4.55 | 4.85 |
| Fine drainage, km/km2 | 9.06 | 7.35 | 7.50 | 6.32 | 12.84 | 8.71 | 6.35 |
| Hilltop curvature, 1/m | -0.0055 | -0.0037 | -0.0077 | -0.0048 | -0.0107 | -0.0047 | -0.0242 |
| Valley shape b | 1.59 | 1.01 | 1.08 | 1.01 | 1.30 | 1.35 | 1.63 |
| River concavity | 0.04 | 1.31 | 1.01 | 1.05 | 0.53 | 0.81 | 0.86 |
| Grid bias | 1.04 | 1.01 | 1.01 | 1.01 | 1.05 | 1.03 | 1.06 |

### East

| | Start (64 m upsampled) | A process | B real detail | C hybrid | D noise | Real: Diablo | Real: John Day |
|---|---|---|---|---|---|---|---|
| Median slope, deg | 10.0 | 10.5 | 12.2 | 11.8 | 10.2 | 20.2 | 12.8 |
| 90th pct slope | 16.5 | 18.7 | 23.6 | 21.6 | 19.9 | 31.5 | 25.7 |
| Share over 35 deg | 0% | 1% | 1% | 1% | 1% | 5% | 1% |
| Spectral slope 0.2-10 km | 3.82 | 3.73 | 3.42 | 3.48 | 3.93 | 3.24 | 3.37 |
| Spectral slope 40-600 m | 7.95 | 4.88 | 4.88 | 4.92 | 3.38 | 4.27 | 4.78 |
| Fine drainage, km/km2 | 4.58 | 3.17 | 5.17 | 4.19 | 10.42 | 6.20 | 5.34 |
| Hilltop curvature, 1/m | -0.0026 | -0.0018 | -0.0082 | -0.0038 | -0.0077 | -0.0155 | -0.0075 |
| Valley shape b | 1.26 | 1.01 | 0.83 | 0.80 | 0.98 | 0.90 | 1.12 |
| River concavity | 0.36 | 0.54 | 0.50 | 0.54 | 0.46 | 0.48 | 0.20 |
| Grid bias | 0.97 | 1.01 | 1.01 | 0.99 | 1.05 | 1.00 | 1.02 |

### Seams (West, two 8 km tiles overlapping by 4 km, each computed 1 km beyond its edge)

| Candidate | Mean difference, m | 99th percentile, m | Largest, m | Share over 1 m |
|---|---|---|---|---|
| A process | 1.96 | 24.8 | 99.8 | 33% |
| B real detail | 1.57 | 23.6 | 64.3 | 24% |
| C hybrid | 2.58 | 32.5 | 91.4 | 38% |
| D noise | 0.00 | 0.0 | 4.1 | 0% |

| Mean difference, m, by distance from the nearer computed edge | 1 to 1.5 km | 1.5 to 2 km | 2 to 2.5 km | 2.5 to 3 km |
|---|---|---|---|---|
| A process | 1.87 | 2.55 | 2.61 | 0.84 |
| B real detail | 3.26 | 1.58 | 1.04 | 0.47 |
| C hybrid | 5.36 | 2.20 | 1.73 | 1.10 |
| D noise | 0.00 | 0.00 | 0.00 | 0.00 |

- D's patterns and B's transferred detail are keyed on world position, so both are the same in any tile. What differs is
  everything erosion touches (B's unifying pass, A, C): a river that cuts in one tile drains a different catchment in the
  other. The largest differences are single valleys cut in one tile and not the other.
- The 16 km tiles were cut with the engine comparison's upsampling (`ndi.zoom`), which stretches a tile by about 0.3%
  (up to 56 m at the far edge). That does not affect their realism numbers. The seam tiles use the corrected,
  world-registered upsampling, without which even D showed a 2.5 m mean difference.

### Repeats and recognisability (B)

- Real windows sit on a 1 km grid in each source, pooled and split into two slope classes; a node of the 1 km world
  lattice takes window number (i + b j) mod M of its class. With 340 to 430 windows per class, the same window comes back
  only 19 to 22 km away (`spread_multiplier`), in any tile, with no bookkeeping. Measured: no window is used twice within
  16 km on any tile (319 to 361 patches per tile).
- Neighbouring windows of the same place (1 km apart, so their 300 m blend margins share ground) do fall within 16 km of
  each other: 218 to 309 pairs per tile. The shared ground is a strip at the edge of a patch, turned differently. A strict
  setting (windows 1.3 km apart, one slope class) keeps even those 20 km apart, at the cost of slope matching; with slope
  matching it needs about 1,500 km2 of source ground per kind of country (four 16 km places give about 1,000).
- Each patch is 1.3 km of real ground, turned to the simulated downhill direction, mirrored by a position-keyed coin,
  rescaled pixel by pixel and blended into its neighbours; only the band under about 600 m is taken, so no real peak,
  valley or coastline is carried over. The fine band's self-similarity beyond 300 m is no higher than in real ground
  (largest autocorrelation 0.03 to 0.04 on West and East, as Paparoa, Big Sur, Diablo and John Day; 0.17 on North against
  0.07 real, where A has 0.19 too, so the long parallel 64 m troughs set it, not the patches; D 0.12 to 0.34).
- Judging by eye that no patch is recognisable is left to the line-up.

### Cost

Measured on this machine (4 cores shared by up to four runs, each run on one core). A 16 km tile is computed as 18 x 18 km
(5.07 million cells at 8 m) with its halo.

| | A | B | C | D |
|---|---|---|---|---|
| Time per 16 km tile | 14 to 16 min | 6 to 7 min | 16 to 18 min | 2.3 min |
| Peak memory, 18 km tile | 1.4 GB | 1.9 GB | 1.9 GB | 1.4 GB |
| Peak memory, 10 km tile | 0.50 GB | 1.1 GB | 1.1 GB | 0.50 GB |
| West, about 2,250 km2, one core (inferred) | 3.3 h | 1.4 h | 3.8 h | 0.3 h |
| All land, about 8,000 km2, one core (inferred) | 12 h | 5 h | 13 h | 1 h |

- Inferred by scaling the measured tile time with area, and for A, B and C by 1.9 for strips that overlap by 3 km a side
  (see Seams). On four cores the whole of the land is a night's run for A or C.
- B's time is half preparing its four sources (filters on four 16 km rasters); a driver would prepare them once.


## At 1 m, the final block scale

The same question returns at 1 m, where each 8 m cell becomes 64 columns of blocks. Inferred, not measured:

- **A at 1 m.** Stream power at 1 m makes rills, not landforms; what shapes real ground at 1 m is creep, tree throw,
  rockfall, ledges of bedded rock and soil. The kernel holds none of these, and a 1 m run costs about 64 times the cells and,
  because creep steps shrink with the cell squared, many more steps. Usable only as a short polish on one 512-block tile.
- **B at 1 m.** The strongest candidate at 1 m: national lidar is 0.5 to 2 m bare earth (USGS 3DEP 1 m, Norway's
  hoydedata, LINZ 1 m, England's Environment Agency). The same split-turn-blend machinery carries the band under about 60 m
  onto the 8 m surface for a few seconds per tile. Costs: large downloads (a 16 km2 lidar tile at 1 m is about 64 MB of
  floats), per-country licences, and lidar's own artefacts (road cuts, building pads, forestry tracks) that must be masked.
- **C at 1 m.** B's lidar detail plus a short creep and rockfall pass to join patches: probably the best result, at B's
  data cost plus a little compute.
- **D at 1 m.** Cheap and seamless, and the look most Minecraft generators already have. It is what the eye will read as
  "generated" at walking distance, which is exactly what the brief's drop test forbids.
- Whatever wins, 1 m also needs things no candidate here supplies: rock ledges from the bedding (the rock-column stage),
  boulders and scree from the soil stage.

## Upkeep

| | A | B | C | D |
|---|---|---|---|---|
| Code (lines, including shared parts) | kernel options about 25 lines of C; driver about 80 lines of Python | about 130 lines | A plus B | about 50 lines |
| Data downloads | none | about 11 MB of terrain tiles per 16 km source, 4 sources per kind of country (about 45 MB) | as B | none |
| Licences | none | per source country (from the tiles' attribution list and the agencies' terms as known to this session; to check before reuse): USGS 3DEP public domain; Kartverket (Norway) CC BY 4.0; LINZ (New Zealand) CC BY 4.0; served free as Mapzen/Tilezen tiles on AWS | as B | none |
| Tuning | the kernel's 8 m settings (`config/relief.yaml`, `process`) | the source list per kind of country; patch size | both | a size per kind of country |
| Risk | slow; tile seams need wide overlaps | a data source can vanish or change; a recognisable place if patches grow large | as A and B | looks generated |

## What the 8 m driver should adopt

For `sim/region.py`, whichever candidate wins. All values are proposals, in `config/relief.yaml`.

- **Kernel settings for 8 m** (new `sim/lem.py` parameters, off by default, so the 64 m run is unchanged):
  `a_ch = 2000` m2 (channel heads), `nl_creep = 1.0` (nonlinear creep with the critical slope at the failure slope),
  `kd = 0.01` m2/yr, `a_lat = 0.3` km2 (bank erosion and floodplains from small valleys up), no tectonic uplift, `dt = 500`
  years, 120,000 model years.
- **Erodibility at 8 m**: the 64 m value times 10 on hillsides and small valleys, fading to times 1 between 0.3 and 3 km2
  of 64 m drainage area (`k_factor`, `k_fade_km2`). Trunk rivers keep the 64 m grading.
- **Failure slopes at 8 m** per rock, in degrees (`sc8_deg`), not the 64 m values; varied cell by cell by 25% with
  position-keyed noise (`common.slope_limit_8m`).
- **Spectral nudging** (`candidates.run_process`): every 10 steps, the band longer than a 250 m Gaussian is pulled back to
  the 64 m surface through a slow uplift or sinking field. Never as an instant correction: that dams the rivers.
- **An open tile edge** (`candidates.open_rim`) and **exact world registration** when upsampling (`tiles.prepare`: sample
  64 m cell centres at their world positions; `ndi.zoom` stretches a tile by about 0.3%).
- **Overlaps**: process-made relief (A, B's unifying pass, C) differs between overlapping tiles by metres (see Seams). The
  driver must run whole lands, or whole catchments, or strips that overlap by at least 3 km and are feathered, keeping only
  the middle.
- **The drainage clean-up** (`common.clean_drainage`, priority-flood with epsilon in `pflood.c`): hollows under 3 m deep
  or 5,000 m2 filled, larger ones kept as lakes; every stream then runs downhill.
- **Kernel fix already made here**: the delta builder read outside the raster when a river mouth lay on the raster edge
  (`sim/lem.c`, `splits_water`). Harmless at 64 m (the whole map is ringed by deep sea, and a region run with the old and new
  kernel is identical bit for bit), but 8 m tiles have mouths on their edges.
- **Memory** (measured): A's whole process peaked at 0.50 GB for 1.56 million cells and 1.36 GB for 5.07 million, about 270
  to 320 bytes a cell. West in one piece at 8 m (about 35 million cells) would need about 10 GB; all land (about 125
  million) needs strips.
- **Rock at 8 m**: `World(8, box).rock(h - sed)` on an 8 m raster of the box works (58 s for an 18 km box).
- **If B or C is chosen**: the real-place table (`studies/relief/places.py`, sources never used as yardsticks), the
  fetcher, and per-country licence notes. National 1 to 2 m lidar would lift the data limit found here (the free tiles
  carry nothing under 33 to 41 m in Norway and 50 m on New Zealand's West Coast).

## Proposed row for the "Tool comparisons" table in DECISIONS.md (not written there)

| Date | Job | Test tile | Candidates | Winner | Reason |
| --- | --- | --- | --- | --- | --- |
| 19 Dec 2026 | Source of fine relief at 8 m (PROPOSAL until Nick confirms) | Three 16 x 16 km tiles from the 64 m map: West (x -85 to -69, y -25 to -9), North (-80 to -64, -70 to -54), East (24 to 40, -12 to 4); `studies/relief/` | A the project's kernel as an 8 m refinement; B fine scales of real ground from several matching places; C B then A; D shaped noise | Wet river-cut ranges: A. Dry soft-rock hills: B. Glaciated fjord country: none yet, B provisionally, with finer real data | Measures inside the real range (of 10): West A 7, C 7, B 6, D 1; North all 5 to 6 (the 64 m glacial relief already sets most); East B 9, A 5, C 5, D 4. A needs no data and its drainage is the best organised by eye; it fails in dry country because mean runoff gives its rivers almost no power. B is the only one right in dry country. D loses everywhere. Speed per 16 km tile: D 2, B 6 to 7, A 14 to 16, C 16 to 18 minutes |

## Other findings

- On North the kernel deepens the 64 m fault-rock lines (fault rock erodes 90 times faster than North's gneiss) into long
  straight trenches. Real fault-guided valleys exist in Norway, but these read as cut by a ruler; the fault rock's
  erodibility at 8 m wants a look.
- The 64 m failure slopes' place-to-place spread (11 to 57 degrees on West) also seems wide for 64 m; not checked here.
- `pip install -e .` fails on this repository (setuptools finds several top-level packages); the libraries install by name.

## Reproduce

```bash
pip install numpy pyyaml scipy matplotlib scikit-image pillow pytest   # pip install -e . fails on this layout
python3 -m sim.planet full                         # the whole map at 64 m, about 25 minutes
python3 -m studies.relief.run real                 # the real places, about 10 minutes of downloads the first time
python3 -m studies.relief.run prepare west north east seam_a seam_b
python3 -m studies.relief.run all west             # start, D, A, B, C: about 50 minutes per tile; run tiles side by side
python3 -m studies.relief.run all north
python3 -m studies.relief.run all east
python3 -m studies.relief.run measure west north east
python3 -m studies.relief.run seams                # runs A to D on the two seam tiles if needed (about 25 minutes)
python3 -m studies.relief.run pictures
python3 -m studies.relief.run export               # small copies into studies/relief/pictures/
python3 -m studies.relief.run cand A west --set k_factor=6 --tag _k6    # try a setting without editing the config
```

Outputs go to `out/relief/` (not in git). The blind line-up's key is `out/relief/lineup_key.md`; it is kept out of
this README so the pictures can be judged blind.
