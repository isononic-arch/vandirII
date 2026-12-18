# Fine relief at 8 m: where does it come from?

A side-by-side test, 18 December 2026, for the 8 m regional pass (M3). The 64 m whole map has the right mountains and
valleys, but upsampled to 8 m it is too smooth: median slope 12 degrees against 21 to 27 in real wet coastal ranges, and
the engine comparison (`studies/tools/`) showed that 30,000 years of stream-power erosion, with any engine, does not fix
it. This study builds four candidate sources of fine relief on the same three tiles and judges them in the brief's order:
realism in the game, then speed, then upkeep.

**Everything here is a PROPOSAL.** The winners per kind of country are for the "Tool comparisons" table in
`DECISIONS.md`, which the lead and Nick decide. New settings live in `config/relief.yaml`; nothing in the 64 m run reads it.

@@RESULTS@@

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
| **B, real detail** | Real ground split into scales; the part shorter than about 600 m is laid on the 64 m surface in 1 km patches, each turned so that the real slope's downhill direction follows the simulated one, mirrored at random, rescaled by local slope; patches blend over 300 m; then a short unifying erosion pass (20,000 model years) | Four real places per tile, never the yardsticks |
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

@@NUMBERS@@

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
