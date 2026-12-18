# Interest plan: every checklist item, its stage and its place (PROPOSAL)

Written 18 December 2026 for M3, the 8 m regional pass. It works through `studies/layout/world_checklist.md` item by
item. Everything here is a proposal until Nick confirms it. Nothing in the config, the simulation or the layout was
changed to write it.

- Data: the whole-map run at 64 m, `out/planet/L0_64.npz` (7,984 km2 of land, highest point 1,859 m).
- Every home in the tables was looked up on that run. The "what the run holds there" column is computed, not typed:
  the mean within 0.5 km of height, the two commonest rock units, rain a year, mean temperature and slope.
- Remade by `python3 -m studies.layout.interest_plan.build out/planet/L0_64.npz`. It rewrites the tables between the
  marker lines below and the pictures in `out/plan/`. The items and homes are in `studies/layout/interest_plan/items.py`.
- Pictures (not in git): `out/plan/plan_whole_map.jpg` and `plan_north.jpg`, `plan_west.jpg`, `plan_east.jpg`,
  `plan_southwest.jpg`, `plan_south_and_rings.jpg`. Pin numbers match the "pin" column of the tables.

## Questions only Nick can answer

1. **Seasons.** The 64 m climate gives rain and warmth for the year, with no seasons. Mediterranean scrub, savanna,
   flooded grassland, snow and the look of every forest depend on when the rain falls. May the climate detail
   (module B) add a dry-summer index and a tropical dry-season index? *Recommend yes.* It is a new field, not a layout change.
2. **Tides.** Salt marsh, tidal flats, the funnel estuary and a tidal island need a tide range. May we add a simple tide
   model, with large tides on the open ocean coasts and almost none in the inner and southern seas? *Recommend yes.*
3. **A cold current.** A fog-desert coast is honest only with a cold current. On a continent's west coast at 30 to 40 N
   nature puts one there (the California and Canary currents). Add one along South-west's south-west coast, or drop the fog
   coast? *Recommend: add it there only. The warm drift further north stays as the brief says.*
4. **Save the ice-age extent.** The run file keeps no record of where the ice reached. The drop test must report it,
   and moraines, drumlins, raised beaches and the ice limit need it. Saving it takes one line in `sim/planet.py` and a
   25-minute re-run. *Recommend yes.*
5. **Small new land at 8 m.** Barrier islands, spits, islets from shoals, a lava islet and the rim of a crater harbour
   all add a little land or move a shore a little. May the regional pass add such pieces without asking each time?
   The cap would be 2 km2 a piece, with nothing inside New Vanton's harbour. *Recommend yes.*
6. **Bottle harbours.** E5, a round bay behind a narrow mouth on East's east coast, came out an open bight twice. The
   Kostati harbour came out an open cove. Drop E5 and make one honest attempt at Kostati's harbour in the 8 m coast step?
   *Recommend yes.*
7. **Two outer-shape leftovers.** S1, a waist between South-west's volcanoes, has no honest cause: the two shields' lavas
   overlap, so there is no low saddle. N2, a sound right through North's tail like the Limfjord, would cut the tail in
   two. *Recommend dropping S1 and keeping N2 as a bay with a sand hook.*
8. **Substitutes where the map gives no honest home.** There is no honest erg, so a coastal dune field instead. No
   Dolomite towers, so tropical pinnacle karst on South. No inland delta, so a river fan and marsh in East's graben. No
   river gorge through a range, so a water gap through East's chalk and limestone ridges. No stratovolcano on a main
   land, so the cones stay on the chain. *Recommend accepting all five.*
9. **One meteor crater.** Nothing on the map causes one: it would be chance. Want one, about 1 km across, on East's dry
   limestone plateau? *Recommend yes if you like the idea. It is the one feature here with no cause.*
10. **Autumn colour.** The brief shows each climate in its most characteristic state. For East's wet northern hardwoods
    (49 to 50 N) that is autumn colour. Show them that way? *Recommend yes, for that belt only.*

## Summary

The checklist has 168 rows once its tables are counted (sections 1 to 7, with the open island kinds and outer shapes).
Today's 64 m run already holds 42 of them, each checked on the raster or the maps. That includes 19 new ticks: jungle
(525 km2 of room on South and the chain since the trade-wind fix), the long river along the alps (East's 98 m trunk),
North's lake district, the Tetons-style front of East's alps, the end of the loose-sediment flaw, and more.

- 111 rows are first built in the 8 m regional pass and 5 at 1 m.
- 7 need a layout change in a builder, and 11 need something added to the 64 m simulation (mostly seasons, tides and
  the ice record).
- 8 have no honest home as written. Six get a named substitute. The fog coast waits on question 3, and S1 is best
  dropped.

The work splits into twelve modules. Five can start today on the 64 m data: the regional frame, climate detail, the ice
record, tides and exposure, and draft soil and vegetation rules. The rest wait for the 8 m terrain. The order puts
ordinary country first, the valley shapes, shores, soil and vegetation gradients that every walk crosses, and the
showpieces after.

A walk over the whole map in 10 km cells finds 42 of 128 land cells with nothing planned yet. Each gets the ordinary
detail that its rock, climate and ice history call for. East has the most (14, mostly quiet shale lowland).

The raster check also found four things to fix:

- Rain depends on latitude alone over large areas, which draws straight lines across East's south.
- South-west's young lava field reads as old sea-floor rock.
- East's four small volcanic cones do not stand on the run.
- South-west's two lakes sit in 0.23 m of rain, so they can only be salt lakes.

## What the raster check found (verified on `L0_64.npz`)

- **Straight rain lines.** Over the sea and over East's south (x 20 to 80), the rain at a given y is the same at every x.
  So the 0.35 m line runs dead straight at y 3.3 across East's basin and causse, and the 0.5 m line at y -36.5 across
  West's lee. The change is gentle (about 0.006 m per km), so it will not show as a step in relief. But any vegetation
  rule that cuts at a rain value would draw a straight east-west edge. Module B must add rain that follows the terrain,
  and module H must use soft scores, never a threshold on rain.
- **Young lava read as old rock.** South-west's young lava field and cones, around (-62, 30) and up to 424 m, carry the
  "sea floor" rock unit on the raster. South-west has 136 km2 of that unit. Elsewhere on the dry flank it fits as old
  basement showing through the lava (Fuerteventura's basal complex). On the young field it is wrong. The 8 m pass needs
  a lava-age mask built from the volcano list.
- **Missing cones.** The four "puy" volcanoes written for East's graben (160 to 240 m) do not stand on the run: the
  graben floor reads 69 to 78 m at their vents. They are to be built at 8 m as stamps.
- **South-west's lakes are salt lakes.** Two lakes of 5.5 and 2.4 km2, 320 m up and up to 57 m deep, sit in 0.23 m of
  rain at 16 C. Fresh lakes are impossible there. They are honest as a closed salt lake with salt flats, like Lake
  Assal or Fuente de Piedra. That gives the checklist its salt lake.
- **The loose-sediment flaw is fixed.** On ground above 500 m and steeper than 30 degrees, the median loose cover is 0 m
  and 0.3% of cells carry more than 3 m.
- **Ice today.** North has 22 km2 below 0 C.
  - The largest patch is a high plateau at (-66.9, -66.4): 13 km2 at 1,059 to 1,340 m, with 1.7 m of rain. It is the
    honest home of a small icefield.
  - Corries in the north-west get 3.5 to 4.9 m of rain.
  - East's crest (1,777 m, 4.8 C at 41 N) sits right at the treeline and holds no lasting snow.
  - South-west's summit gets only 0.28 m of rain.
- **Cliffs are scarce at 64 m.** The share of shore cells steeper than 30 degrees is 40% on North, 8% on West, 8% on
  East, 1% on South-west and 3% on South. Cliffs need the 8 m coast step.
- **No ice record.** `sim/planet.py` computes the ice-age extent (`ice_max`) but does not save it. Everything said here
  about where ice was is inferred from latitude and height.

Inferred, not verified: where the ice reached on West and East; tide ranges; which South-west and East slopes are
summer-dry. The island count within 5 km of each land was not re-measured.

## Stages

| code | stage |
|---|---|
<!-- >>> stages -->
| 64 | already in the 64 m whole-map run |
| LAY | a layout change in a builder under studies/layout/ (FLAG) |
| SIM | an addition to the 64 m simulation (FLAG; no layout change) |
| R1 | 8 m: erosion detail (valley shapes, hillslopes, rock-driven relief) |
| R2 | 8 m: ice forms (cirques, troughs, moraines, drumlins, kettles, raised shores) |
| R3 | 8 m: rivers and lakes (small rivers, braids, deltas, oxbows, islands, springs, falls) |
| R4 | 8 m: coasts and tides (cliffs, beaches, spits, barriers, flats, marsh, mangrove, reef detail) |
| R5 | 8 m: rock-specific detail (karst, chalk, columnar basalt, tuff, granite, cones) |
| R6 | 8 m: soil and surface (soil depth, scree, peat, sand, salt, lava age) |
| R7 | 8 m: vegetation communities and their gradients |
| R8 | 8 m: snow and ice today |
| T | 1 m tile stage (block palettes, stacks, arches, tors, hoodoos, trees) |
| L | lore only |
<!-- <<< stages -->

<!-- >>> counts -->
Items in the checklist rows reviewed here: 168. Ticked (verified on today's run): 42. Built first in the 8 m regional pass: 111. Built first at 1 m: 5. Needing a layout change in a builder: 7. Needing an addition to the 64 m simulation: 11. With no honest home as written: 8 (a substitute is named for most; see the flags).
<!-- <<< counts -->

## Modules for parallel workers, in order

Each module is sized for one worker. Test tiles are 16 km boxes in world km (x0..x1, y0..y1). "Now" means a module
can start on the 64 m data today. "8 m" means it needs the regional terrain first.

| # | module | inputs | outputs | test tile | depends on | when |
|---|---|---|---|---|---|---|
| A | **Regional frame and drop-test report.** Cut a land into 8 m tiles on the shared grid, carry every 64 m field across, add detail noise keyed on world position, and write the drop-test report (height, slope, rock, warmth, rain, vegetation, ice once, nearest river) | `L0_64.npz`, `config/` | `out/region/<land>/*.npz`, report script, grid test | West's ordinary country (-70..-54, -30..-14) | none | now |
| B | **Climate detail.** Rain and warmth that follow the 8 m terrain (slope facing, lee, valley inversions, cloud and fog belts); a dry-summer index and a tropical dry-season index (question 1); snowline | `L0_64.npz` rain, warmth, wind belts | rain, warmth, season, fog, snowline fields | East's alps transect (0..16, -8..8), rain 2.3 m to 0.4 m | A for 8 m output; the method can start on 64 m | now |
| C | **Ice record, then ice forms.** Save `ice_max` (question 4). At 8 m: cirques, troughs, hanging valleys, moraines, drumlins, eskers, kettles, perched boulders, raised beaches from rebound | `sim/ice.py`, region tiles | ice extent; ice-form stamps | North's lake country (-78..-62, -76..-60) | A, D for 8 m | record now, forms 8 m |
| D | **Erosion detail.** 8 m landscape evolution on each tile: valley cross-sections by rock (V in greywacke, flat floors in shale, gorges in limestone), hillslope creep, landslides, terraces; old mountains rounder than young ones | A's tiles, rock units | 8 m height, sediment, flow | West's ordinary country (-70..-54, -30..-14) | A | 8 m |
| E | **Rivers and lakes.** Small rivers from 8 m flow; the drawn centrelines at full detail; braids, deltas, oxbows, river islands; lake outlines and water balance (South-west's salt lake); springs at rock contacts; waterfalls at steps | D, `riv_*` vectors | channels, lakes, springs, falls | East's trunk (10..26, -30..-14) | D | 8 m |
| F | **Coasts and tides.** Tide range (question 2) and wave exposure from fetch and the north-west swell; cliffs by rock and exposure; beaches, spits, barriers, flats, marsh, mangrove, kelp and seagrass masks; drowned valley mouths | bathymetry, D's shores, E's mouths | shore classes, new small land (question 5) | East's foreland coast (-8..8, -22..-6) | D, E | tides and exposure now, shores 8 m |
| G | **Soil and surface.** Soil depth from slope, curvature and rock; scree, regolith, peat, sand, clay, salt crust, lava age; ordinary-country stamps (springs, outcrops, ponds) | D, E, B | surface class and depth | West's ordinary country (-70..-54, -30..-14) | D, E | rules now, maps 8 m |
| H | **Vegetation.** A continuous score for each plant community from warmth, rain, season, soil, water and slope facing; treelines as ragged bands; ribbons of trees along rivers in dry country; forest history (burns, windthrow, avalanche tracks) | B, G, E | community scores and a map of the dominant one | West (-70..-54, -30..-14) and East's alps transect (0..16, -8..8) | B, G | draft at 64 m now, 8 m after G |
| I | **Rock-specific detail.** Karst (dolines, cockpits, towers, blue holes), chalk scarps and dry valleys, columnar basalt, tuff hoodoos and fairy chimneys, granite domes and tors, mesas and buttes, the missing cones | D, rock units | stamps and rules for each rock | East's scarplands (26..42, -40..-24); South-west's tuff (-70..-54, 24..40) | D | 8 m |
| J | **Snow and ice today.** Mass balance from B; North's plateau icefield and cirque glaciers; late snow patches by shade and wind | B, C | ice and snow masks | North's plateau (-75..-59, -74..-58) | B, C | 8 m |
| K | **Showpieces.** The falls, the travertine stairs, hot springs and their terraces, the outburst gorge, the salt lake's gypsum lunette, the crater (question 9) | E, I | one study each | for each item (see tables) | E, I | 8 m, last |
| L | **Places.** A score for every coast (shelter, depth, flat ground, fresh water); routes (passes, gaps, fords); Rivsloekr's two valleys in relief; New Vanton's 20 m harbour rebuild | 64 m now; D, E, F for 8 m | maps and the harbour | New Vanton (-88..-72, -38..-22) | D, E, F for the harbour | scores and routes now |

The order follows how much realism each module adds everywhere:

1. A.
2. B and the C record together.
3. D, E, F, G and H.
4. I and J.
5. K and L's harbour.

Six workers can run at once today: A, B, the C record, F's tides, G's rules and H's draft. D starts as soon as A
writes its first tile.

## Every item: stage, home, size, test

The columns of the tables:

- **pin**: the number on the pictures.
- **ref**: the checklist section and line.
- **tick**: before and after this review. A new tick is given only where the run shows the item, and the "Verified"
  note says how.
- **stage**: the first code builds it.
- **home**: world km, with what the run holds there.
- **why there**, **size here; real analogues** and **needs; done when**.

<!-- >>> items -->

### 1. Biomes

| pin | ref | item | tick | stage | home: what the 64 m run holds there | why there | size here; real analogues | needs; done when |
|---|---|---|---|---|---|---|---|---|
| 1 | 1.01 | Jungle | [ ] to [x] | R7 R6 | **South's lowland and north slopes** (-66.3, 96): 13 m, limestone/greywacke, 2.14 m rain, 24.8 C, 1 deg<br>**South's wet limestone north-west** (-79, 91): 162 m, limestone/shale, 6.43 m rain, 23.4 C, 27 deg<br>**the chain's rain island** (-43, 61.8): 126 m, basalt/tuff, 2.86 m rain, 20.4 C, 18 deg<br>**the trail's high island** (64.5, 117.5): 311 m, basalt/tuff, 5.60 m rain, 25.4 C, 36 deg | Hot (21 to 25 C) and wet (1.8 to 6.4 m): the trade wind rises over South's spine and the chain's volcanoes *Verified:* room measured: 525 km2 with T > 21 C and rain > 1.8 m. | about 525 km2 with room (South 448); Seram's lowland forest; Dominica; Puerto Princesa's karst forest | soil depth and river corridors (R6, R3); canopy height 30 to 45 m, at least three canopy species and palms; no straight edge where the rain falls below 1.8 m |
| 2 | 1.02 | Swamp (cypress bayou) | [ ] | R7 R3 R6 | **South's swamp shore** (-58, 93): 2 m, sandstone/shale, 1.87 m rain, 24.6 C, 1 deg<br>**South's back-swamp** (-66, 95): 7 m, sandstone/shale, 2.12 m rain, 24.8 C, 1 deg<br>**East's wet foreland shore** (1, -12): 14 m, shale/sandstone, 2.09 m rain, 12.9 C, 2 deg | Flat ground under 5 m with rain above 1.8 m: water stands. Hot on South (freshwater swamp forest), warm-temperate on East's inner-sea shore (13 C, 2.2 m) | South about 45 km2 of low wet flat; East's foreland about 36 km2; Seram's sago swamps; Georgia's Colchis lowland (alder and wingnut swamp); Atchafalaya cypress (bald cypress grows at 13 to 21 C) | river levels and lakes (R3), peat and clay (R6); water table within 0.5 m of the surface over the mapped swamp; trees standing in water along at least 3 km of channel |
| 3 | 1.03 | Everglades-type mangrove forest | [ ] | R4 R7 | **South's swamp bay** (-55, 89.5): sea, 36 m deep<br>**Kostati's neck** (3, 62): 13 m, sandstone/shale, 1.56 m rain, 21.1 C, 3 deg<br>**outer ring's low limestone island** (19.4, 77.5): 33 m, limestone/sea floor, 1.61 m rain, 22.7 C, 2 deg | Warm sea above 20 C, calm water behind the outer ring, mud and tidal creeks | South's bay about 15 km of shore; Ten Thousand Islands; Andros' west side; Seram Bay | tide range and wave exposure (R4); mangrove only between mean sea level and high tide, only where waves are under 0.5 m |
| 4 | 1.04 | Sand-dune desert (erg) | [ ] | R6 | **SUBSTITUTE: South-west's dry south-east coast dunes** (-57, 35): 137 m, basalt/tuff, 0.23 m rain, 17.3 C, 7 deg | No honest erg: the driest ground (735 km2 under 0.35 m at T > 14 C) is broken volcanic and folded ground with no big sand store. A coastal dune field fed by beach sand is the honest substitute **FLAG:** no honest home for an erg; offer the coastal dune field instead. | substitute: 4 to 8 km2 of dunes; Maspalomas (4 km2, Gran Canaria); Corralejo (26 km2, Fuerteventura) | beach sand and wind (R4); dunes only downwind of a sand beach; crest spacing 50 to 150 m |
| 5 | 1.05 | Scrubby desert | [x] | R7 R6 | **South-west's dry south-east flank** (-62, 32): 444 m, tuff/sea floor, 0.24 m rain, 15.2 C, 3 deg<br>**East's dry south peninsula** (50, 16): 233 m, shale/limestone, 0.28 m rain, 14.7 C, 17 deg | Rain 0.22 to 0.35 m at 14 to 18 C in the lee of the shield and of East's ranges *Verified:* room measured: 735 km2 at rain < 0.35 m, T > 14 C (East 325, South-west 376). | 735 km2 of hot dry ground; Monegros; Lanzarote's interior; Almeria's Cabo de Gata | cover under 30%, shrubs 0.5 to 1.5 m |
| 6 | 1.06 | Savanna | [ ] to [x] | R7 | **South's dry west end** (-85.7, 86.9): 26 m, limestone, 0.38 m rain, 23.7 C, 2 deg<br>**Kostati's dry west** (-11.7, 69.1): 170 m, limestone/shale, 0.45 m rain, 20.9 C, 15 deg<br>**outer ring's long island** (1, 92.2): 44 m, shale/limestone, 0.96 m rain, 24.2 C, 4 deg | Hot (above 20 C) with 0.4 to 1.3 m of rain, in the lee of South's spine and Kostati's range *Verified:* room measured: 178 km2 (South 71, outer ring 59, Kostati 24). | about 180 km2 with room; Sumba and Timor (Banda arc savanna); the Kimberley | fire history (R7); grass cover above 60% with scattered trees 5 to 15 m |
| 7 | 1.07 | Steppe | [x] | R7 | **East's dry basin east** (35, -6): 232 m, shale/sandstone, 0.40 m rain, 12.2 C, 10 deg<br>**South-west's high dry summit ground** (-74, 16): 1251 m, basalt, 0.31 m rain, 8.5 C, 7 deg | Rain under 0.45 m below 14 C: East's basin in the lee of the alps; the shield top above the cloud *Verified:* room measured: 1,247 km2 at rain < 0.45 m, T < 14 C (East 811, South-west 280, West 139). | 1,247 km2 of cold dry ground; Castile's paramera; the Kazakh steppe; Teide's Canadas (high dry ground) |  |
| 8 | 1.08 | Prairie | [x] | R7 | **East's basin core** (24, -11): 231 m, shale/limestone, 0.87 m rain, 11.7 C, 6 deg<br>**West's lee lowland** (-55, -25): 99 m, shale, 0.48 m rain, 10.9 C, 3 deg | 0.5 to 0.9 m of rain on soft shale lowland *Verified:* room in the checklist; East's basin core reads 0.87 m and West's lee 0.49 m on today's run. | the Hungarian puszta; Palouse |  |
| 9 | 1.09 | Tundra | [x] | R7 R8 | **North's fjell** (-63.5, -63): 1110 m, north gneiss, 0.62 m rain, 0.6 C, 7 deg | Above about 900 m on North the mean is below 2.5 C *Verified:* measured: 228 km2 below 2.5 C, all on North; the largest patch 175 km2 at (-63.5,-63.0). | 228 km2; Finnmark; Hardangervidda's top |  |
| 10 | 1.10 | Temperate forests, many kinds | [x] | R7 | **East's wet north (beech-oak)** (35, -33): 89 m, clay/limestone, 2.07 m rain, 10.1 C, 7 deg<br>**East's alps lee foot (chestnut-oak)** (13, -8): 63 m, shale/sandstone, 1.35 m rain, 13.0 C, 6 deg<br>**West's gneiss south (oak-pine)** (-55, -14): 224 m, gneiss, 0.44 m rain, 11.4 C, 6 deg | The kinds split by rain and warmth: beech where wet and cool, chestnut and oak warmer, pine on dry poor rock *Verified:* room in the checklist; kinds not split yet. | the Vosges; Galicia; the Ardennes | soil (R6); at least four forest kinds on the vegetation map, each over 50 km2 |
| 11 | 1.11 | Coniferous and boreal forests | [x] | R7 | **North's lee** (-48, -58): 35 m, sandstone/basalt, 0.53 m rain, 7.6 C, 4 deg<br>**North's upper slopes** (-61.4, -60): 863 m, north gneiss, 0.53 m rain, 2.5 C, 14 deg | North's lee at 3 to 7 C *Verified:* room in the checklist. | Trondelag spruce; Finnish taiga |  |
| 12 | 1.12 | Temperate rainforest | [x] | R7 | **West's windward coast** (-84, -22): 42 m, greywacke/shale, 2.01 m rain, 11.6 C, 5 deg<br>**North's south-west fjords** (-75, -57): 234 m, north gneiss, 1.55 m rain, 6.6 C, 23 deg<br>**East's alps west slopes** (3, -15): 27 m, shale, 2.06 m rain, 12.5 C, 3 deg | Rain above 2 m at 5 to 13 C on every windward slope of the westerlies *Verified:* measured: 854 km2 (East 439, North 178, West 113, South-west 115). | about 850 km2 by rain > 2 m, 5 to 13 C; Olympic Peninsula; Fiordland; the Pontic forests of Colchis |  |
| 13 | 1.13 | Mediterranean scrub and woodland | [ ] | R7 SIM | **East's massif south slopes** (44.3, -0.8): 2 m, shale/sandstone, 0.37 m rain, 14.2 C, 1 deg<br>**East's alps south lee** (12.2, 9.4): 63 m, shale/sandstone, 0.45 m rain, 14.9 C, 6 deg<br>**South-west's north-east** (-56.9, 14.6): 499 m, basalt, 0.44 m rain, 12.9 C, 5 deg<br>**East's Dalmatian islands** (-9, 21): 74 m, limestone/shale, 0.68 m rain, 16.2 C, 11 deg | 32 to 43 N with 0.35 to 0.9 m: summer drought under the subtropical high. The model has no season, so dry summers are inferred from latitude *Verified:* room measured: 262 km2 (was 80). **FLAG:** the 64 m climate has no seasons: a dry-summer index is needed. | about 260 km2 with room (East 183); Provence (0.6 m); the Algarve; Mallorca's lowland | a dry-summer index from the climate detail (SIM or module B); evergreen oak and pine with maquis; summer-dry index above 0.6 where it is placed |
| 14 | 1.14 | Cloud and laurel forest | [x] | R7 | **South-west's wet north-west slopes** (-82, 10): 831 m, basalt/tuff, 2.95 m rain, 10.4 C, 15 deg | Trade cloud on the wet north-west of the shield, 600 to 1,400 m *Verified:* room measured: 85 km2 on South-west at 600 to 1,400 m with rain > 1.5 m. | 117 km2 by the band rule (273 by the old rule); Madeira's laurisilva; Anaga on Tenerife |  |
| 15 | 1.15 | Subtropical forest | [x] | R7 | **South-west's low north-west** (-88, 5): 170 m, basalt/tuff, 2.00 m rain, 13.8 C, 13 deg<br>**the chain's butterfly island** (-34, 66): 173 m, basalt/tuff, 2.64 m rain, 20.6 C, 15 deg | 16 to 20 C with rain above 1 m *Verified:* room in the checklist. |  |  |
| 16 | 1.16 | Alpine zone | [ ] | R7 R8 R6 | **North's fjell** (-63.5, -63): 1110 m, north gneiss, 0.62 m rain, 0.6 C, 7 deg<br>**East's alps crest** (8, 3): 1440 m, granite, 2.37 m rain, 6.0 C, 49 deg<br>**South-west's summit** (-69.5, 17.2): 1786 m, basalt, 0.28 m rain, 5.5 C, 16 deg | North: above the treeline (about 900 m). East's crest at 1,639 to 1,777 m is 4.8 C, right at a 41 N treeline, so only crests and walls are open. South-west's summit is dry (0.28 m): high broom scrub, not meadow | North 228 km2 open, 178 km2 treeline band; Jotunheimen; the Apennines' crests; Teide's broom | snow (R8), scree (R6); treeline is a ragged band 100 to 200 m tall, not a contour line |
| 17 | 1.17 | An icefield | [ ] | R8 R2 | **North's high plateau: icefield** (-66.9, -66.4): 1317 m, north gneiss, 1.73 m rain, -1.0 C, 7 deg<br>**North's north-west cirques** (-70.1, -78.7): 1013 m, north gneiss, 4.96 m rain, -0.5 C, 32 deg<br>**North's west cirques** (-78.9, -63.2): 1202 m, north gneiss, 3.48 m rain, 0.1 C, 38 deg | The plateau (1,059 to 1,340 m) is below -1 C with 1.7 m of snow-rich rain; the north-west corries get 3.5 to 4.9 m *Verified:* cold wet ground found on the raster: 13 km2 at (-66.9,-66.4), 5.3 km2 at (-70.1,-78.7). | plateau cap 6 to 12 km2 with two to four outlet tongues; cirque glaciers 0.2 to 1 km2; Alfotbreen (17 km2, ELA about 1,200 m); Hardangerjokulen (73 km2); Folgefonna | snowline from a mass balance (R8); ice-carved plateau (R2); equilibrium line 1,000 to 1,400 m on the wet west and above 1,700 m on the dry east (no ice on the 1,664 m summit at 0.5 m) |
| 18 | 1.18 | Moor, heath and blanket bog | [ ] | R7 R6 | **East's north cape (blanket bog)** (6.8, -48.4): 90 m, gneiss, 1.84 m rain, 8.4 C, 5 deg<br>**North's lake country** (-72.1, -70.2): 181 m, north gneiss/fault rock, 3.59 m rain, 5.4 C, 7 deg<br>**North's south-west head** (-80.2, -52.5): 31 m, north gneiss, 2.58 m rain, 8.3 C, 3 deg<br>**North's dry lee fjell (heather moor)** (-56, -60): 441 m, north gneiss, 0.53 m rain, 5.0 C, 15 deg | Blanket bog where rain is over 1.5 m on flat ground below 9 C; heather moor on the drier lee fjell (0.5 to 0.7 m) | bog room about 110 km2; moor about 266 km2; Connemara; Shetland; the Cairngorms' east side | peat depth from wetness and slope (R6); peat 1 to 5 m deep only on slopes under 6 degrees |
| 19 | 1.19 | Tropical dry forest and cactus scrub | [ ] | R7 | **Kostati's dry west end** (-11, 71): 297 m, granite/basalt, 0.53 m rain, 20.4 C, 23 deg<br>**South's dry west end** (-88, 85): 83 m, limestone, 0.39 m rain, 23.2 C, 5 deg<br>**outer ring's dry islets** (32.3, 38.4): 83 m, sea floor/basalt, 0.22 m rain, 18.0 C, 12 deg | Hot ground under 0.6 m of rain in the lee | about 114 km2 under 0.6 m above 19 C; Curacao; the dry side of Hispaniola; Lobos and Alegranza (Euphorbia scrub) | columnar cacti and thorn trees; no closed canopy |
| 20 | 1.20 | Reed delta | [ ] | R3 R4 R7 | **East's south river mouth** (12.2, 16.8): 3 m, young beds/gneiss, 0.46 m rain, 16.1 C, 1 deg<br>**South's inner-shore rivers** (-60.1, 93.1): 1 m, young beds/sandstone, 1.93 m rain, 24.6 C, 0 deg | A 39 m river ends on East's old delta plain (89 km2 of young beds, 30 m) into a sea with small waves | 2 to 6 km2 of active delta; the Ebro delta (320 km2); the Camargue; Neretva delta (12 km2) | delta switching and tides (R3, R4); three or more distributaries; reed beds below 1 m |
| 21 | 1.21 | Salt marsh and tidal flats | [ ] | R4 SIM | **East's north estuary** (21, -35): 52 m, limestone/clay, 1.25 m rain, 10.1 C, 8 deg<br>**East's north cape flats** (5, -41): 10 m, sandstone/shale, 1.65 m rain, 9.7 C, 2 deg<br>**North's tail bay** (-43, -51): sea, 18 m deep | Muddy shores on the open northern coasts, where tides are larger **FLAG:** tides are not modelled. | the Wadden Sea; Morecambe Bay; the Wash | a tide range field (SIM or module F); flats only where tide range exceeds 2 m; marsh only above mean high water neaps |
| 22 | 1.22 | Peat bog | [ ] | R6 R7 | **South's swamp: tropical peat** (-62, 93): 11 m, sandstone/reef, 2.14 m rain, 24.5 C, 3 deg<br>**North's lee hollows: raised bog** (-48, -52): 37 m, shale/gneiss, 0.52 m rain, 8.3 C, 5 deg | North's lee (3 to 7 C, 0.6 m) keeps raised bogs in hollows; South's swamp shore makes tropical peat swamp **FLAG:** was 'no home'; proposed. | Estonia's raised bogs (0.7 m of rain); Sumatra's peat swamp forest | domed bog surface 2 to 6 m above its edge |
| 23 | 1.23 | Flooded grassland | [ ] | R3 R7 SIM | **South's lowland floodplain** (-66, 95): 7 m, sandstone/shale, 2.12 m rain, 24.8 C, 1 deg | South's lowland is flat (7 m, slope 1 degree) with 2.1 m of rain; it floods if there is a dry season **FLAG:** was 'no home'; needs seasons. | 10 to 20 km2; Kakadu's floodplains; the Pantanal in small | a wet and dry season (SIM) |
| 24 | 1.24 | Salt flats and a salt lake | [ ] | R3 R6 | **South-west's dry-flank lakes** (-67.4, 34.1): 275 m, tuff/basalt, 0.23 m rain, 16.4 C, 2 deg<br>**Kostati's sunk valley** (-8.5, 67.6): 72 m, granite/young beds, 2.23 m rain, 21.4 C, 27 deg | The two South-west lakes (5.5 and 2.4 km2, 320 m up, up to 57 m deep) lie in 0.23 m of rain: honest only as a closed salt lake with salt flats *Verified:* cause checked on the raster: closed lakes on dry tuff, not crater lakes. | salt lake 3 to 5 km2; flats 2 to 3 km2; Lake Assal (54 km2); Fuente de Piedra (13 km2); Lake Enriquillo | lake water balance (R3); evaporation exceeds inflow; shoreline terraces; white crust |
| 25 | 1.25 | Fog-desert coast | [ ] | SIM R7 | **South-west's south-west coast** (-75, 35): 180 m, basalt, 0.23 m rain, 17.1 C, 10 deg | Needs a cold current. At 30 to 40 N on a continent's west coast a cold current is what nature gives (the California and Canary currents); South-west's south-west coast is already 0.3 to 0.5 m **FLAG:** no honest home unless a cold current is added; the brief's warm drift stays further north. | the Namib; Baja California's Pacific coast; Lanzarote's west | an ocean current field (SIM) |
| 26 | 1.26 | Volcanic barrens | [ ] | R6 R5 | **South-west's young lava field** (-62, 30): 382 m, sea floor, 0.24 m rain, 15.3 C, 4 deg<br>**young cone** (-59.3, 38.1): 15 m, tuff/basalt, 0.22 m rain, 18.5 C, 6 deg<br>**young cone** (-63.5, 40.8): 164 m, tuff/sea floor, 0.21 m rain, 17.8 C, 8 deg<br>**lava flow** (-54.5, 29.4): 122 m, sea floor, 0.24 m rain, 16.8 C, 4 deg | Lava under 100,000 years old in 0.22 m of rain has no soil **FLAG:** the rock raster shows sea-floor rock on the young field (h 382 m): the 8 m pass needs a young-lava mask. | 20 to 40 km2 of bare lava; Timanfaya on Lanzarote; Iceland's Eldhraun | a lava-age mask from the volcano list (R6); bare lava has no soil and under 5% cover |
| 27 | 1.27 | Coral reef and lagoon | [x] | 64 R4 T | **Kostati** (-6.7, 66.6): 312 m, granite, 3.06 m rain, 19.8 C, 35 deg<br>**atoll trail reef islet** (77.6, 84.2): 2 m, reef, 1.46 m rain, 23.6 C, 6 deg<br>**South's reef flats** (-62, 91): 0 m, reef, 1.80 m rain, 24.4 C, 2 deg | *Verified:* reef rock 48 km2 on the raster (South 19, outer ring 14, chain 8). |  |  |
| 28 | 1.28 | Kelp forest | [ ] | R4 T | **North's strandflat** (-82, -66): 181 m, north gneiss, 2.71 m rain, 5.9 C, 19 deg<br>**West's windward isles** (-88, -27): 31 m, greywacke/shale, 1.95 m rain, 11.1 C, 5 deg | Cold (sea under 18 C) rocky shallows 5 to 20 m deep on exposed coasts | the Norwegian kelp coast; Big Sur | kelp only on rock 5 to 20 m deep |
| 29 | 1.29 | Seagrass meadows | [ ] | R4 T | **Kostati keys bank** (-34, 75): 1 m, reef, 1.45 m rain, 22.6 C, 0 deg<br>**East's Dalmatian channels** (-9, 21): 74 m, limestone/shale, 0.68 m rain, 16.2 C, 11 deg<br>**middle island's bay** (-30.5, 44.5): 49 m, limestone/sea floor, 0.59 m rain, 18.9 C, 7 deg | Warm sheltered sand 1 to 15 m deep | Posidonia off the Balearics; turtle grass of the Bahamas |  |
| 30 | 1.30 | Redwood groves | [ ] | R7 T | **East's foreland valleys under the alps** (2, -5): 1 m, shale/sandstone, 1.99 m rain, 13.7 C, 0 deg | Mild (13 to 14 C), 2 m of rain, onshore wind from a sea, 41 to 44 N: the coast-redwood climate **FLAG:** was 'no home'; proposed. | 2 to 4 groves of 0.5 to 2 km2; Humboldt Redwoods; Muir Woods |  |
| 31 | 1.31 | Baobab savanna | [ ] | R7 T | **South's dry west end** (-88, 85): 83 m, limestone, 0.39 m rain, 23.2 C, 5 deg | 23 C and 0.39 m: frost-free and dry **FLAG:** was 'no home'; proposed. | Menabe in western Madagascar; the Kimberley's boab country |  |
| 32 | 1.32 | Bamboo forest | [ ] | R7 T | **South's river valleys** (-66, 100): 185 m, limestone/greywacke, 2.62 m rain, 24.2 C, 19 deg<br>**Kostati's wet core** (-6, 68): 292 m, granite, 2.55 m rain, 20.1 C, 30 deg | Wet tropical valleys with disturbed ground **FLAG:** was 'no home'; proposed. | Kauai's valleys; Sichuan's bamboo slopes |  |
| 33 | 1.33 | Autumn-colour hardwoods | [ ] | R7 | **East's wet north** (35, -33): 89 m, clay/limestone, 2.07 m rain, 10.1 C, 7 deg | 49 to 50 N, cool and wet: maple-beech country **FLAG:** a season choice: the brief shows each climate in its most characteristic state. | Vermont; the Vosges in October |  |
| 34 | 1.34 | Cypress bayou | [ ] | R7 | **East's foreland shore** (1, -12): 14 m, shale/sandstone, 2.09 m rain, 12.9 C, 2 deg<br>**South's swamp** (-58, 93): 2 m, sandstone/shale, 1.87 m rain, 24.6 C, 1 deg | See 1.02 | Atchafalaya; the Colchis wetlands |  |
| 35 | 1.35 | Open oak parkland | [ ] | R7 | **East's basin south** (26, -3): 361 m, shale/sandstone, 0.53 m rain, 11.8 C, 6 deg | 0.5 m on rolling shale, 12 C | Extremadura's dehesa; California's blue-oak savanna |  |
| 36 | 1.36 | Forest-steppe parkland | [ ] | R7 | **East's basin west edge** (20, -20): 270 m, shale/limestone, 0.92 m rain, 10.4 C, 11 deg | Where East's rain falls from 1 m to 0.5 m over 10 km | band 1 to 3 km wide; the Ukrainian forest-steppe; Palouse edges | tree share falls from 70% to 10% over 1 to 3 km, along a ragged line |
| 37 | 1.37 | Treeline scrub (krummholz) | [ ] | R7 | **North's upper slopes** (-61.4, -60): 863 m, north gneiss, 0.53 m rain, 2.5 C, 14 deg<br>**East's alps crest** (8, -16): 705 m, granite, 3.33 m rain, 8.3 C, 42 deg | 2.5 to 4 C band | 178 km2 band on North; Norway's birch krummholz; the Apennines' dwarf pine |  |
| 38 | 1.38 | Forest-tundra | [ ] | R7 | **North's lee upper slopes** (-56, -58): 866 m, north gneiss, 0.53 m rain, 2.7 C, 15 deg |  | Finnmark's birch forest edge |  |
| 39 | 1.39 | Savanna-forest mosaic | [ ] | R7 | **South's west, where rain rises from 0.4 to 2 m** (-84, 88): 21 m, limestone, 1.33 m rain, 23.9 C, 4 deg |  | Sumba; Kakadu's monsoon forest patches |  |
| 40 | 1.40 | Mangrove to marsh to pine flatwoods | [ ] | R4 R7 | **outer ring's low limestone island** (19.4, 77.5): 33 m, limestone/sea floor, 1.61 m rain, 22.7 C, 2 deg<br>**South's swamp shore** (-58, 92): 0 m, shale, 1.60 m rain, 24.5 C, 0 deg | Low limestone with a freshwater lens grows pine behind the mangrove | Andros' pine barrens; the Everglades' edge |  |
| 41 | 1.41 | Desert grassland | [ ] | R7 | **South-west's mid flank** (-70, 25): 801 m, basalt/tuff, 0.26 m rain, 12.2 C, 10 deg<br>**East's basin east** (38, -5): 127 m, shale/limestone, 0.40 m rain, 13.0 C, 9 deg | 0.35 to 0.5 m of rain between scrub and steppe | New Mexico's desert grassland; Castile's edges |  |

### 2. Landforms

| pin | ref | item | tick | stage | home: what the 64 m run holds there | why there | size here; real analogues | needs; done when |
|---|---|---|---|---|---|---|---|---|
| 42 | 2.01 | Fjords | [x] | 64 R2 | **North's west fjords** (-76, -72): 461 m, north gneiss, 4.07 m rain, 3.5 C, 23 deg | *Verified:* seen on the relief map: sea inlets and glacial lakes 3 to 9 km long cut into North's west. |  |  |
| 43 | 2.02 | Skerry coast on a strandflat | [x] | 64 R4 | **North's strandflat** (-82, -66): 181 m, north gneiss, 2.71 m rain, 5.9 C, 19 deg | *Verified:* seen on the relief map; the islet count was not re-measured. |  |  |
| 44 | 2.03 | Drowned river mouths, rias | [ ] | R4 R3 | **West's south-west firth** (-84, -17): 55 m, granite/greywacke, 2.29 m rain, 12.1 C, 11 deg<br>**South's north-coast river** (-75.1, 90.7): 1 m, shale/limestone, 2.09 m rain, 24.3 C, 0 deg<br>**West's south coast** (-77, -13): 1 m, sea floor/greywacke, 1.69 m rain, 12.8 C, 0 deg | Valleys cut at low sea level and flooded by the last rise; at 64 m mud fills them | inlets 2 to 6 km long, 0.3 to 1 km wide; the Rias Baixas; the Aulne; Dartmouth's Dart | a sea-level rise replayed on the 8 m valleys (R4); at least five inlets on West and South whose heads are 2 km or more inland |
| 45 | 2.04 | Finger peninsulas | [ ] to [x] | 64 | **West's south-west (W2)** (-86, -20): 201 m, granite/shale, 2.35 m rain, 10.9 C, 26 deg | *Verified:* W2's third drawing stands on the run: a knob, a peninsula along the coast with a firth behind, a bent arm. |  |  |
| 46 | 2.05 | Sharp coastal cliffs | [ ] | R4 R5 | **South-west's north-west coast** (-90, 8): 39 m, basalt, 1.78 m rain, 14.9 C, 10 deg<br>**East's chalk island** (31.7, -50.4): 19 m, chalk/clay, 1.66 m rain, 8.6 C, 5 deg<br>**East's limestone fingers** (57, 27): 57 m, shale/limestone, 0.25 m rain, 16.9 C, 8 deg<br>**West's granite isles** (-91, -27): 37 m, granite/greywacke, 1.92 m rain, 11.1 C, 15 deg | Hard rock facing the swell: basalt, chalk, limestone, granite *Verified:* measured at 64 m: shore cells steeper than 30 degrees, North 40%, West 8%, East 8%, South-west 1%. | cliffs 30 to 400 m; Madeira's north coast (Cabo Girao 580 m); Etretat (90 m); Moher (214 m) | wave exposure (R4); share of shore steeper than 45 degrees: 15 to 40% on exposed hard coasts |
| 47 | 2.06 | Wall coast | [x] | 64 | **Kostati's south-west wall** (-8, 70.8): 34 m, granite/sea floor, 1.46 m rain, 21.9 C, 12 deg | *Verified:* measured: 462 m within 2 km of the shore and 182 m deep 1 km out at x -8. |  |  |
| 48 | 2.07 | Jagged shore with stacks and arches | [ ] | T R4 | **South-west's north-west** (-90, 8): 39 m, basalt, 1.78 m rain, 14.9 C, 10 deg<br>**East's chalk island west tip** (32.5, -50.5): 25 m, chalk/clay, 1.66 m rain, 8.5 C, 6 deg<br>**West's windward gneiss isle** (-91, -33): 115 m, gneiss, 2.00 m rain, 9.9 C, 13 deg | Jointed hard rock cut by waves | stacks 10 to 60 m; the Olympic coast's sea stacks; the Needles; Ruby Beach |  |
| 49 | 2.08 | Soft sand beaches | [ ] | R4 | **East's foreland coast** (-1, -15): 1 m, shale, 1.87 m rain, 12.6 C, 0 deg<br>**outer ring** (1, 92.2): 44 m, shale/limestone, 0.96 m rain, 24.2 C, 4 deg<br>**keys bank** (-34, 75): 1 m, reef, 1.45 m rain, 22.6 C, 0 deg | Sand from the alps' rivers and from reefs | Lido di Venezia; Grace Bay |  |
| 50 | 2.09 | Cold driftwood beaches | [ ] | R4 T | **West's windward coves** (-86, -22): 124 m, granite/shale, 2.29 m rain, 11.1 C, 15 deg | Rainforest rivers bring logs to pocket beaches under headlands | Ruby Beach; Cannon Beach |  |
| 51 | 2.10 | Black-sand beaches | [ ] | R4 | **South-west's north coast mouths** (-85, 0): sea, 15 m deep<br>**South-west's young-lava coast** (-58, 38): 20 m, tuff/sea floor, 0.22 m rain, 18.4 C, 10 deg | Basalt and ash ground down by waves | Reynisfjara; Punalu'u; La Gomera's Valle Gran Rey |  |
| 52 | 2.11 | Karst coast with limestone inlets | [ ] | R4 R5 | **East's limestone fingers** (57, 27): 57 m, shale/limestone, 0.25 m rain, 16.9 C, 8 deg<br>**East's finger island** (63, 21.6): 104 m, limestone/shale, 0.27 m rain, 16.0 C, 13 deg | Limestone at the sea in a dry climate keeps steep dry valleys drowned as calanques | inlets 0.3 to 1.5 km; Marseille's calanques; the Algarve's Ponta da Piedade |  |
| 53 | 2.12 | Barrier islands with lagoons | [ ] | R4 | **East's foreland coast (E2)** (-1, -15): 1 m, shale, 1.87 m rain, 12.6 C, 0 deg<br>**South's inner shore** (-58, 91): sea, 11 m deep | East's inner-sea coast: low waves, flat foreland, four rivers of 26 to 43 m bringing alpine sand **FLAG:** adds small land offshore. | barriers 3 to 8 km long, lagoons 0.5 to 2 km wide; Venice's Lido; the Po delta's lagoons; the Curonian Spit | sediment budget and waves (R4); barriers only where waves and sand supply allow; inlets kept open by tide |
| 54 | 2.13 | Hooked spits | [ ] | R4 | **West's north bay shore (W4)** (-64.5, -34.8): 4 m, sandstone, 1.16 m rain, 10.5 C, 10 deg<br>**East's north-east corner (E7), 5 to 8 m shoals** (47, -40): sea, 8 m deep<br>**North's tail tip (N2)** (-35, -40): 5 m, north gneiss/basalt, 0.51 m rain, 9.8 C, 3 deg | Sand driven along shore by the north-west swell, hooking at a headland's end **FLAG:** adds small land. | spits 1 to 4 km; Dungeness Spit (8 km); Hel; Skagen's Grenen | every spit points down the drift from the north-west |
| 55 | 2.14 | A tidal island | [ ] | R4 SIM | **East's north estuary mouth** (21, -36): 20 m, limestone/shale, 1.41 m rain, 10.2 C, 7 deg | Needs a large tide; East's north coast faces open ocean **FLAG:** was 'no home'; tides are not modelled. | Mont-Saint-Michel; St Michael's Mount; Lindisfarne | tides (SIM) |
| 56 | 2.15 | Tombolo | [ ] | R4 | **Kostati's neck** (3, 62): 13 m, sandstone/shale, 1.56 m rain, 21.1 C, 3 deg | The neck is land at 64 m (13 m high, sandstone); its surface becomes beach ridges and dunes | Tahiti's Taravao; Chesil Beach |  |
| 57 | 2.16 | Dune coast | [ ] | R4 R6 | **East's foreland coast** (-2, -20): 8 m, sandstone/shale, 1.58 m rain, 12.0 C, 4 deg<br>**South-west's south-east coast** (-57, 35): 137 m, basalt/tuff, 0.23 m rain, 17.3 C, 7 deg | Onshore westerlies over the inner sea; beach sand **FLAG:** was 'no home'; proposed. | dune belt 0.5 to 2 km wide, up to 30 m; the Landes; Dune du Pilat (100 m); Corralejo |  |
| 58 | 2.17 | Tidal flats | [ ] | R4 SIM | **East's north estuary** (21, -35): 52 m, limestone/clay, 1.25 m rain, 10.1 C, 8 deg<br>**North's tail bay** (-43, -51): sea, 18 m deep | See 1.21 **FLAG:** tides are not modelled. |  |  |
| 59 | 2.18 | Basalt columns | [ ] | R5 T | **North's lee basalt by the sea** (-45, -44): 62 m, sandstone/basalt, 0.51 m rain, 9.0 C, 5 deg<br>**South-west's north-west cliffs** (-90, 8): 39 m, basalt, 1.78 m rain, 14.9 C, 10 deg | Thick ponded lava cools into columns; North's lee has a basalt bed (35 m thick) on sandstone at 52 N | columns 0.4 to 0.6 m across, cliffs 10 to 40 m; the Giant's Causeway; Los Organos on La Gomera; Svartifoss |  |
| 60 | 2.19 | Long thin islands of drowned folds | [ ] to [x] | 64 | **East's Dalmatian islands (E3)** (-9.3, 20.9): 91 m, limestone/shale, 0.67 m rain, 16.1 C, 12 deg | *Verified:* four islands on the raster: 5.6, 4.9, 5.4 and 0.7 km2. |  |  |
| 61 | 2.20 | Tower-karst bay | [ ] | R5 R4 | **South's wet limestone coast** (-80, 84): 68 m, limestone/shale, 4.12 m rain, 23.2 C, 15 deg<br>**outer ring's west limestone island** (-84.9, 72.7): 44 m, limestone/shale, 1.77 m rain, 22.1 C, 7 deg | Limestone at sea level under 2 to 6 m of tropical rain dissolves into towers | towers 50 to 200 m across, up to 150 m high; Ha Long Bay; Palau's Rock Islands; El Nido |  |
| 62 | 2.21 | Flooded caldera | [ ] to [x] | 64 | **chain island Q** (-52.9, 54.2): sea, 121 m deep | *Verified:* the crescent island (6.1 km2, 165 m) stands on the raster. |  |  |
| 63 | 2.22 | Drowned crater harbour | [x] | 64 R4 | **Kostati's tied volcano** (6, 61.4): 28 m, tuff/basalt, 1.45 m rain, 20.9 C, 3 deg | *Verified:* a low tuff island of 8 km2 stands there; the enclosed basin was not measured. |  |  |
| 64 | 2.23 | Drumlin-island bay | [ ] | R2 | **North's tail bay** (-43, -51): sea, 18 m deep | Weak sandstone and shale planed by ice, then drowned to 7 to 21 m (West's east sounds are 150 to 210 m deep: too deep) | drumlins 0.5 to 1.5 km long, 20 to 50 m high; Boston Harbor Islands; Clew Bay; Strangford Lough | the ice record (SIM) |
| 65 | 2.24 | Mangrove maze | [ ] | R4 R7 | **South's swamp bay** (-55, 89.5): sea, 36 m deep |  | Ten Thousand Islands; the Sundarbans in small |  |
| 66 | 2.25 | Funnel estuary | [ ] | R4 SIM | **East's north estuary (E4)** (21, -35): 52 m, limestone/clay, 1.25 m rain, 10.1 C, 8 deg | East's 98 m trunk river ends in a drowned valley on the open north coast | mouth 1.5 to 3 km, narrowing to 100 m in 10 km; the Gironde; the Thames; the Severn | tides (SIM) |
| 67 | 2.26 | River delta | [ ] | R3 R4 | **East's south river** (12.2, 16.8): 3 m, young beds/gneiss, 0.46 m rain, 16.1 C, 1 deg<br>**South's inner shore** (-60.1, 93.1): 1 m, young beds/sandstone, 1.93 m rain, 24.6 C, 0 deg | See 1.20 |  |  |
| 68 | 2.27 | Long rift gulf | [ ] to [x] | 64 | **East's rift gulf (E1)** (42, 10): 21 m, sea floor, 0.31 m rain, 15.2 C, 6 deg | *Verified:* seen on the relief map. |  |  |
| 69 | 2.28 | Round bay behind a narrow mouth | [ ] | LAY R4 | **East's east bight (E5)** (63, 4): sea, 45 m deep<br>**Kostati's harbour** (1.4, 63.2): 40 m, tuff/basalt, 1.87 m rain, 21.0 C, 12 deg | A bay behind a rock-guarded mouth **FLAG:** a coast change: tried twice at 64 m, came out an open bight. | Guanabara; Cienfuegos |  |
| 70 | 2.29 | Sheltered roadstead behind a hooked cape | [x] | 64 | **Kostati's hook** (-7, 60): 7 m, limestone, 1.82 m rain, 20.9 C, 10 deg | *Verified:* seen on the chain map. |  |  |
| 71 | 2.30 | Giant collapse bay | [ ] to [x] | 64 | **South-west's north-east (S2)** (-52, 12): sea, 29 m deep | *Verified:* the bay under its curved scarp shows on the relief map. |  |  |
| 72 | 2.31 | A fault strait | [x] | 64 | **North-West strait** (-60, -44): sea, 554 m deep | *Verified:* seen. |  |  |
| 73 | 2.32 | Sheltered maze of islands and sounds | [ ] | R2 R4 | **West's east sounds (W3)** (-42.5, -23.2): 80 m, gneiss/sea floor, 0.48 m rain, 11.2 C, 18 deg | Ice-scoured gneiss knobs drowned; the sounds are 150 to 210 m deep, so new islets come only from the knobs beside the islands **FLAG:** adds islets from shoals. | 20 to 60 islets of 0.01 to 0.5 km2; the San Juan Islands; Chiloe's inner sea; Stockholm's skerries |  |
| 74 | 2.33 | Lofoten wall | [x] | 64 | **North's outer isles (N1)** (-86, -70.5): 348 m, north gneiss, 2.64 m rain, 4.4 C, 16 deg | *Verified:* four islands of 1 to 12 km2 on the raster. |  |  |
| 75 | 2.34 | A sound through a low land | [ ] | LAY R4 | **North's tail (N2)** (-39, -46): 46 m, shale/sandstone, 0.51 m rain, 8.9 C, 3 deg | A bay 9 km long into the tail today **FLAG:** a through-sound cuts the tail in two. | Limfjord; the Kyles of Bute |  |
| 76 | 2.35 | A young alpine chain | [x] | 64 | **East's alps** (8, 3): 1440 m, granite, 2.37 m rain, 6.0 C, 49 deg | *Verified:* 1,777 m on the run. |  |  |
| 77 | 2.36 | A coastal range | [x] | 64 | **West's range** (-70.3, -18.3): 1375 m, gneiss, 1.15 m rain, 4.0 C, 42 deg | *Verified:* 1,611 m on the run. |  |  |
| 78 | 2.37 | High rolling plateau | [x] | 64 | **North's fjell** (-58, -62): 884 m, north gneiss, 0.54 m rain, 2.1 C, 9 deg | *Verified:* 98 km2 above 700 m under 8 degrees. |  |  |
| 79 | 2.38 | Long even ridges with water gaps | [ ] | R1 R3 | **East's folded south peninsula** (52, 14): 403 m, shale/limestone, 0.29 m rain, 13.4 C, 13 deg<br>**East's scarpland water gap** (33, -30): 95 m, clay/limestone, 2.08 m rain, 10.4 C, 5 deg | Folded limestone and shale: hard beds stand as ridges; a 55 m river crosses the chalk and limestone belt | ridges 0.5 to 1 km apart, 100 to 250 m high; Pennsylvania's Valley and Ridge; the Weald's Mole Gap | ridge spacing follows the bed thickness; at least two water gaps |
| 80 | 2.39 | Rounded forested old summits | [ ] | R1 R7 | **East's old massif** (52, -14): 886 m, gneiss, 0.92 m rain, 7.4 C, 28 deg<br>**East's rim range (1,383 m)** (55.8, -9.7): 1184 m, gneiss, 0.45 m rain, 6.1 C, 38 deg | Old gneiss at 950 m with deep soil: slow creep rounds it | the Vosges; the Smokies | hilltop curvature and slope median at least 30% gentler than the alps |
| 81 | 2.40 | Lake-dotted old dome | [ ] | R2 R3 | **North's fjell** (-60, -66): 1054 m, north gneiss, 0.54 m rain, 0.6 C, 3 deg | Ice-scoured gneiss with closed hollows **FLAG:** was 'no home'; East's massif was not under ice, so the honest home is North. | hundreds of tarns of 0.01 to 0.5 km2; Hardangervidda; Assynt's knock-and-lochan |  |
| 82 | 2.41 | Rock towers | [ ] | R5 T | **SUBSTITUTE: South's limestone spine (pinnacle karst)** (-66, 104): 684 m, limestone/shale, 1.17 m rain, 21.7 C, 34 deg | No honest Dolomites: East's alpine limestone stands only up to 442 m. South's limestone spine (to 975 m, 1 to 6 m of rain) grows tropical pinnacles **FLAG:** no honest alpine towers; substitute offered. | Gunung Mulu's pinnacles; Madagascar's tsingy |  |
| 83 | 2.42 | Granite walls | [ ] | R5 R2 | **East's alps granite** (8, -16): 705 m, granite, 3.33 m rain, 8.3 C, 42 deg<br>**East's summit granite** (9, 1): 636 m, granite, 2.41 m rain, 10.6 C, 30 deg | Massive granite, steep (42 to 47 degrees), wet (3.3 m), and ice-carved north of 43 N | walls 300 to 600 m; Yosemite; La Pedriza; Chamonix's granite |  |
| 84 | 2.43 | Hanging valleys with high falls | [ ] | R2 R3 | **North's lake troughs** (-71, -70.5): 179 m, north gneiss/fault rock, 3.30 m rain, 5.4 C, 6 deg<br>**East's north alps** (10, -30): 339 m, gneiss, 2.76 m rain, 8.9 C, 25 deg | Side valleys left high by trunk glaciers | steps 100 to 400 m; Lauterbrunnen; Norway's Voringsfossen (182 m) |  |
| 85 | 2.44 | A mountain front rising from a plain | [ ] to [x] | 64 | **East's alps west face** (5, 0): 148 m, gneiss/limestone, 1.96 m rain, 13.4 C, 21 deg | *Verified:* measured: 13 to 59 m foreland, then 659 m and 1,393 m within 3 km at y 0. |  |  |
| 86 | 2.45 | Great shield volcano | [x] | 64 | **South-west** (-69.5, 17.2): 1786 m, basalt, 0.28 m rain, 5.5 C, 16 deg | *Verified:* 1,859 m. |  |  |
| 87 | 2.46 | Old, deeply cut volcano | [x] | 64 | **South-west's north-west shield** (-84, 5): 186 m, basalt/tuff, 2.48 m rain, 13.7 C, 15 deg | *Verified:* seen on the relief map. |  |  |
| 88 | 2.47 | A lone cone volcano | [ ] to [x] | 64 | **chain cone V** (8.1, 49.8): 312 m, basalt, 1.11 m rain, 17.9 C, 26 deg<br>**trail live cone** (63.9, 125.3): 67 m, basalt/tuff, 1.36 m rain, 27.8 C, 22 deg | No subduction under the main lands, so no stratovolcano there; the cones are on the chain *Verified:* cone V: 3.6 km2, 446 m. |  |  |
| 89 | 2.48 | A crater lake | [ ] | R5 R3 | **South-west's old caldera** (-84, 5): 186 m, basalt/tuff, 2.48 m rain, 13.7 C, 15 deg<br>**East's graben maar** (43, -17): 70 m, young beds, 0.62 m rain, 12.0 C, 0 deg | The wet old shield (2.5 m) keeps a caldera lake; a maar in the graben's volcano field *Verified:* cause of today's South-west lakes checked: closed lakes on dry tuff, not craters (see 1.24). | 0.3 to 1 km2; Sete Cidades; Lac Pavin (0.44 km2); the Eifel maars |  |
| 90 | 2.49 | Small volcanic cones in a rift | [ ] | R5 | **East's graben** (42.6, -22): 69 m, young beds/gneiss, 0.91 m rain, 11.4 C, 0 deg<br>**East's graben** (42.8, -13.6): 78 m, young beds, 0.46 m rain, 12.3 C, 0 deg | The four cones in the config (160 to 240 m) do not stand on the run: the graben floor reads 69 to 78 m at the vents **FLAG:** written in the config but absent on the 64 m run: build them as 8 m stamps. | cones 0.5 to 1.5 km across, 80 to 200 m high; the Chaine des Puys; the Eifel; Garrotxa |  |
| 91 | 2.50 | Table mountains | [ ] | R5 | **East's basalt mesa** (21, 1): 851 m, basalt, 0.38 m rain, 9.3 C, 33 deg<br>**middle island** (-30.5, 44.5): 49 m, limestone/sea floor, 0.59 m rain, 18.9 C, 7 deg | A basalt cap (29 km2, to 1,296 m) over soft beds | Table Mountain; the Cantal's planezes; Gergovie |  |
| 92 | 2.51 | Granite tors on moorland | [ ] | T R5 | **East's massif granite** (41.5, -8.7): 492 m, granite, 0.42 m rain, 10.4 C, 14 deg<br>**Kostati's granite islets** (-22, 70.2): 40 m, granite, 0.45 m rain, 21.8 C, 13 deg | Unglaciated granite, weathered deep and stripped | tors 5 to 20 m; Dartmoor; the Sidobre; Virgin Gorda's Baths |  |
| 93 | 2.52 | Chalk scarps and vales | [ ] | R5 R1 | **East's chalk** (34, -37): 73 m, clay/chalk, 2.12 m rain, 9.7 C, 4 deg<br>**East's scarpland** (36, -28): 162 m, clay/limestone, 1.88 m rain, 10.2 C, 6 deg<br>**East's chalk island** (31.7, -50.4): 19 m, chalk/clay, 1.66 m rain, 8.6 C, 5 deg | Chalk over clay dipping north *Verified:* measured: chalk slopes p90 13 degrees, max 22: present but soft. | scarp 60 to 150 m, 20 to 30 degrees; the North Downs; Champagne's cote |  |
| 94 | 2.53 | Limestone plateau cut by gorges | [ ] | R5 R3 | **East's causse** (30, 7): 452 m, limestone/shale, 0.33 m rain, 12.3 C, 14 deg<br>**gulf-head stream** (44.8, 0): 2 m, sandstone/shale, 0.37 m rain, 14.3 C, 1 deg | The causse (434 to 519 m) is dry (0.33 m) and no river crosses it today; a gorge is honest only where the 3 m3/s stream at the gulf head cuts its east end | gorge 200 to 400 m deep; the Tarn; the Verdon |  |
| 95 | 2.54 | Mesas and badlands | [ ] | R5 R1 | **basalt mesa** (21, 1): 851 m, basalt, 0.38 m rain, 9.3 C, 33 deg<br>**East's dry shale** (50, 16): 233 m, shale/limestone, 0.28 m rain, 14.7 C, 17 deg<br>**South-west's tuff** (-62, 32): 444 m, tuff/sea floor, 0.24 m rain, 15.2 C, 3 deg | Soft rock under 0.3 m of rain | Bardenas Reales; the Dakota badlands; Tabernas |  |
| 96 | 2.55 | Canyonlands with entrenched bends | [ ] | R3 R1 | **East's basin sandstone** (30.6, -5.6): 335 m, sandstone/shale, 0.40 m rain, 11.6 C, 7 deg | The basin rises (uplift 0.3 mm a year) under its rivers **FLAG:** was 'no home'. | the Goosenecks; the Duero's Arribes |  |
| 97 | 2.56 | Slot canyons, arches, hoodoos | [ ] | T R5 | **East's basin sandstone (433 m)** (30.6, -5.6): 335 m, sandstone/shale, 0.40 m rain, 11.6 C, 7 deg<br>**South-west's tuff** (-62, 32): 444 m, tuff/sea floor, 0.24 m rain, 15.2 C, 3 deg |  | Zion; Bryce; Tenerife's Paisaje Lunar |  |
| 98 | 2.57 | Pillar forests | [ ] | R5 T | **East's sandstone buttes** (30.6, -5.6): 335 m, sandstone/shale, 0.40 m rain, 11.6 C, 7 deg | A 23 km2 sandstone patch up to 433 m in a dry basin **FLAG:** was 'no home'. | Meteora; Montserrat |  |
| 99 | 2.58 | Fairy chimneys | [ ] | R5 T | **South-west's dry tuff flank** (-62, 32): 444 m, tuff/sea floor, 0.24 m rain, 15.2 C, 3 deg | 153 km2 of tuff at 0.24 m of rain **FLAG:** was 'no home'. | Cappadocia; Tenerife's Paisaje Lunar |  |
| 100 | 2.59 | Cockpit and tower karst | [ ] | R5 | **Kostati's tableland** (-8, 61): 31 m, limestone, 1.85 m rain, 20.8 C, 9 deg<br>**South's wet limestone** (-79, 91): 162 m, limestone/shale, 6.43 m rain, 23.4 C, 27 deg | Limestone with 1.9 to 6.4 m of tropical rain | Jamaica's Cockpit Country; Guilin |  |
| 101 | 2.60 | Sinkhole wells and blue holes | [ ] | R5 R4 | **outer ring's low limestone island** (19.4, 77.5): 33 m, limestone/sea floor, 1.61 m rain, 22.7 C, 2 deg<br>**great atoll rim** (77.6, 84.2): 2 m, reef, 1.46 m rain, 23.6 C, 6 deg |  | Andros' blue holes; the Great Blue Hole (300 m across) |  |
| 102 | 2.61 | Travertine lake stairs | [ ] | R3 R5 | **East's alps limestone front** (6.8, -29.6): 238 m, shale/limestone, 2.20 m rain, 9.6 C, 26 deg | Limestone (to 395 m) under the wet north alps at 48 N **FLAG:** was 'no home'. | a stair of 6 to 12 lakes over 2 to 4 km; Plitvice (44.9 N, 1.5 m); Krka |  |
| 103 | 2.62 | Basalt plateau with big falls | [ ] | R3 | **South-west's wet north-west** (-86, 8): 99 m, basalt/tuff, 2.43 m rain, 14.6 C, 16 deg | Radial ravines and sea cliffs in basalt with 2 m of rain **FLAG:** was 'no home'. | Madeira's Risco; Kauai's Waimea |  |
| 104 | 2.63 | Megaflood scablands | [ ] | R2 R3 | **North's lee valley** (-50, -56): 297 m, gneiss/north gneiss, 0.53 m rain, 6.3 C, 24 deg | An ice-dammed lake on the fjell bursting down the 29 m river's valley **FLAG:** was 'no home'. | one gorge 3 km long, 60 to 100 m walls; Asbyrgi; Jokulsargljufur | the ice record (SIM) |
| 105 | 2.64 | Geysers and hot-spring terraces | [ ] | R5 T | **the chain's rain island** (-43, 61.8): 126 m, basalt/tuff, 2.86 m rain, 20.4 C, 18 deg<br>**East's graben** (45, -14): 81 m, young beds/fault rock, 0.45 m rain, 12.2 C, 1 deg | Live volcanoes on the chain; fault springs in the graben **FLAG:** was 'no home'. | Dominica's Boiling Lake; Pamukkale; Vichy |  |
| 106 | 2.65 | One meteor crater | [ ] | R1 L | **East's dry causse** (30, 8): 293 m, limestone/shale, 0.32 m rain, 13.4 C, 12 deg | No cause on the map chooses it; dry ground keeps a crater best **FLAG:** adds a landform by chance, not by cause. | 0.8 to 1.2 km across, 100 to 170 m deep; Meteor Crater (1.2 km); Lonar (1.8 km) |  |
| 107 | 2.66 | Life-size rivers | [ ] to [x] | 64 R3 | **East's trunk mouth (98 m)** (20.9, -33.8): 17 m, clay/limestone, 1.05 m rain, 10.4 C, 6 deg | *Verified:* the ladder of 18 December stands: 98, 90 and 69 m at the top; Nick confirmed it. |  |  |
| 108 | 2.67 | Finger lakes and a lake district | [ ] to [x] | 64 R3 | **North's lake country** (-73, -68): 88 m, north gneiss, 3.11 m rain, 6.2 C, 27 deg | *Verified:* measured: four lakes of 3 to 6.5 km2, 3 to 9 km long, plus about 40 small ones (28 km2 on North). |  |  |
| 109 | 2.68 | A great foot-of-the-range lake | [ ] | R2 | **East's north alps foot** (11, -38): 154 m, gneiss, 2.63 m rain, 9.1 C, 17 deg | Small ice-dug lakes already stand there (0.83 and 0.53 km2) **FLAG:** was 'no home'. | 3 to 6 km2, 4 to 7 km long, 80 to 150 m deep; Annecy (27 km2); Garda |  |
| 110 | 2.69 | Kettle ponds | [ ] | R2 | **North's lee outwash** (-47, -50): 66 m, shale/gneiss, 0.52 m rain, 8.3 C, 9 deg<br>**West's lee lowland** (-55, -30): 63 m, shale, 0.49 m rain, 10.6 C, 3 deg |  | Cape Cod; Denmark's dead-ice country |  |
| 111 | 2.70 | Braided gravel rivers | [ ] | R3 | **North's lee river** (-50, -56): 297 m, gneiss/north gneiss, 0.53 m rain, 6.3 C, 24 deg<br>**East's alps east foot** (13, -8): 63 m, shale/sandstone, 1.35 m rain, 13.0 C, 6 deg | Steep gravel rivers from ice and young mountains | the Tagliamento; Canterbury's Rakaia |  |
| 112 | 2.71 | Oxbow floodplains | [ ] | R3 | **East's trunk middle course** (17, -20): 163 m, shale/sandstone, 1.01 m rain, 11.1 C, 9 deg<br>**South's lowland** (-66, 95): 7 m, sandstone/shale, 2.12 m rain, 24.8 C, 1 deg |  | the Allier; the Severn's meadows |  |
| 113 | 2.72 | An inland delta | [ ] | R3 | **SUBSTITUTE: East's graben fan and marsh** (45, -14): 81 m, young beds/fault rock, 0.45 m rain, 12.2 C, 1 deg | No closed basin with a big river; the honest substitute is a river spreading across the flat graben floor **FLAG:** no honest inland delta. | the Limagne's old marshes; the Inner Niger in small |  |
| 114 | 2.73 | Three kinds of great waterfall | [ ] | R3 R2 | **plunge from a hanging valley** (-71, -70.5): 179 m, north gneiss/fault rock, 3.30 m rain, 5.4 C, 6 deg<br>**caprock fall on the scarp** (36, -28): 162 m, clay/limestone, 1.88 m rain, 10.2 C, 6 deg<br>**sea-cliff falls** (-90, 8): 39 m, basalt, 1.78 m rain, 14.9 C, 10 deg |  | heights life-size, 30 to 300 m; flows 1 to 50 m3/s; Voringsfossen (182 m); Niagara's caprock; Madeira's sea falls |  |
| 115 | 2.74 | A river gorge through a range | [ ] | R3 | **SUBSTITUTE: East's scarpland water gap** (33, -30): 95 m, clay/limestone, 2.08 m rain, 10.4 C, 5 deg | No river crosses a range on this map; a water gap through the cuesta is the honest substitute **FLAG:** no honest through-range gorge. | the Mole Gap; the Arun Gap |  |
| 116 | 2.75 | River islands | [ ] | R3 | **East's lower trunk** (19, -30): 133 m, chalk/shale, 0.75 m rain, 10.2 C, 5 deg |  | Roosevelt Island |  |
| 117 | 2.76 | A long river along a range | [ ] to [x] | 64 | **East's trunk** (17, -20): 163 m, shale/sandstone, 1.01 m rain, 11.1 C, 9 deg | *Verified:* measured: 53 km, 98 m at the mouth, running north 5 to 10 km east of the alps' crest. |  |  |
| 118 | 2.77 | A dune sea | [ ] | R6 | **SUBSTITUTE: coastal dunes (see 1.04)** (-57, 35): 137 m, basalt/tuff, 0.23 m rain, 17.3 C, 7 deg |  **FLAG:** no honest home. |  |  |
| 119 | 2.78 | Dunes against mountains | [ ] | R6 | **SUBSTITUTE: dunes banked on the young lava** (-60, 36): 162 m, sea floor/tuff, 0.22 m rain, 17.3 C, 11 deg |  **FLAG:** no honest home at full size. |  |  |
| 120 | 2.79 | White gypsum dunes | [ ] | R6 | **downwind shore of the salt lake** (-66, 35): 316 m, sea floor/tuff, 0.23 m rain, 16.3 C, 2 deg | A lunette of gypsum and salt blown from the lake floor | 0.5 to 1.5 km long; White Sands' Lake Lucero; Australia's lunettes |  |
| 121 | 2.80 | Alluvial fans and salt pans | [ ] | R3 R6 | **South-west's shield foot** (-68, 30): 385 m, basalt/tuff, 0.24 m rain, 15.3 C, 6 deg<br>**basalt mesa foot** (21, 4): 314 m, shale/limestone, 0.35 m rain, 12.8 C, 9 deg | Steep dry slopes shed gravel onto flats; the salt pan is the salt lake (1.24) | Death Valley's fans; Tenerife's south |  |
| 122 | 2.81 | Oases | [ ] | R3 R7 | **South-west's dry flank, edge of the old basement** (-63, 30): 432 m, sea floor/tuff, 0.24 m rain, 15.0 C, 3 deg | Rain soaks into the wet north-west and runs under the lava; it comes out where the lava meets the impermeable old basement that crops out on the dry flank **FLAG:** was 'no home'. | the Canaries' palm barrancos; Fuerteventura's Vega de Rio Palmas |  |

### 3. Island kinds still open

| pin | ref | item | tick | stage | home: what the 64 m run holds there | why there | size here; real analogues | needs; done when |
|---|---|---|---|---|---|---|---|---|
| 123 | 3.C | Drowned-crater harbour island | [ ] | R4 | **chain island C** (-45.8, 54.3): 11 m, basalt/tuff, 1.66 m rain, 20.2 C, 4 deg | A deep cove on its west side today **FLAG:** closing the harbour moves a coast. | St George's; Pago Pago |  |
| 124 | 3.H | Drowned tower karst | [ ] | R5 | **South's limestone coast** (-80, 84): 68 m, limestone/shale, 4.12 m rain, 23.2 C, 15 deg | See 2.20 |  |  |
| 125 | 3.X | Dry cactus islands | [ ] | R7 | **outer ring's dry islets** (32.3, 38.4): 83 m, sea floor/basalt, 0.22 m rain, 18.0 C, 12 deg<br>**chain's flat island** (14.8, 42.2): 28 m, limestone/clay, 0.49 m rain, 18.8 C, 1 deg | 0.22 to 0.5 m of rain, frost-free | Aruba; Bonaire; Alegranza |  |
| 126 | 3.T | Shelf island cut off from the mainland | [ ] to [x] | 64 | **East's south island** (37.3, 25.5): 188 m, limestone, 0.25 m rain, 16.0 C, 5 deg | *Verified:* a 44 km2 limestone island of the south fold belt on the shelf, 231 m. |  |  |
| 127 | 3.SEY | Granite boulder islets | [ ] | T R5 | **Kostati's granite islets** (-22, 70.2): 40 m, granite, 0.45 m rain, 21.8 C, 13 deg |  | La Digue; Virgin Gorda |  |

### 4. Outer shapes still open

| pin | ref | item | tick | stage | home: what the 64 m run holds there | why there | size here; real analogues | needs; done when |
|---|---|---|---|---|---|---|---|---|
| 128 | 4.E2 | Lagoon coast with sand bars and a delta | [ ] | R4 R3 | **East's foreland coast** (-1, -15): 1 m, shale, 1.87 m rain, 12.6 C, 0 deg | See 2.12 **FLAG:** adds small land. |  |  |
| 129 | 4.E4 | Funnel estuary, chalk island, spit | [ ] | R4 SIM | **estuary** (21, -35): 52 m, limestone/clay, 1.25 m rain, 10.1 C, 8 deg<br>**chalk island** (31.7, -50.4): 19 m, chalk/clay, 1.66 m rain, 8.6 C, 5 deg | Chalk island stands; estuary and spit need tides |  |  |
| 130 | 4.E5 | Round bay behind a narrow mouth | [ ] | LAY | **East's east bight** (63, 4): sea, 45 m deep |  **FLAG:** a coast change; see 2.28. |  |  |
| 131 | 4.E7 | Hooked sand cape on East's north-east | [ ] | R4 | **East's north-east corner** (47, -40): sea, 8 m deep |  **FLAG:** adds small land. |  |  |
| 132 | 4.S1 | A waist between South-west's volcanoes | [ ] | LAY | **between the shields** (-80, 10): 1008 m, basalt/tuff, 2.88 m rain, 9.3 C, 19 deg | The two shields' lavas overlap, so there is no low saddle to drown **FLAG:** no honest cause: recommend dropping. |  |  |
| 133 | 4.S3 | Lava islets and a crescent crater | [ ] | R5 R4 | **South-west's south-east sea** (-55, 40): sea, 187 m deep |  **FLAG:** adds small land. | Molokini; La Graciosa |  |
| 134 | 4.W1 | New Vanton's harbour | [ ] | R4 R2 | **New Vanton** (-80, -30.5): sea, 36 m deep | The 20 m harbour rebuild owed; no strait (Nick, 18 December) |  |  |
| 135 | 4.W3 | Island maze on West's east | [ ] | R2 R4 | **West's east sounds** (-42.5, -23.2): 80 m, gneiss/sea floor, 0.48 m rain, 11.2 C, 18 deg | See 2.32 |  |  |
| 136 | 4.W4 | Hooked spit in West's north bay | [ ] | R4 | **West's north bay shore** (-64.5, -34.8): 4 m, sandstone, 1.16 m rain, 10.5 C, 10 deg |  **FLAG:** adds small land. |  |  |
| 137 | 4.N2 | Sound through North's tail | [ ] | LAY R4 | **North's tail** (-39, -46): 46 m, shale/sandstone, 0.51 m rain, 8.9 C, 3 deg |  **FLAG:** through-sound cuts the tail. |  |  |

### 5. Seen from orbit

| pin | ref | item | tick | stage | home: what the 64 m run holds there | why there | size here; real analogues | needs; done when |
|---|---|---|---|---|---|---|---|---|
| 138 | 5.1 | Limbs | [ ] to [x] | 64 | **East's rift peninsula** (52, 20): 454 m, shale/limestone, 0.27 m rain, 13.8 C, 7 deg | *Verified:* E1, E6 and W2 stand on the run. |  |  |
| 139 | 5.2 | A size ladder of islands | [ ] to [x] | 64 | **South** (-66, 95): 7 m, sandstone/shale, 2.12 m rain, 24.8 C, 1 deg | *Verified:* measured: 3,334 / 1,203 / 1,124 / 1,031 / 575 (South) / 94 / 44 / 33 / 31 / 27 / 26 km2 and a long tail. |  |  |
| 140 | 5.3 | An enclosed sea with narrow gates | [ ] to [x] | 64 | **the sea inside the double ring** (-20, 60): sea, 1130 m deep | *Verified:* seen on the relief map. |  |  |
| 141 | 5.4 | Different textures from orbit | [ ] | R5 R2 R1 | **tuff** (-62, 32): 444 m, tuff/sea floor, 0.24 m rain, 15.2 C, 3 deg<br>**karst** (-8, 61): 31 m, limestone, 1.85 m rain, 20.8 C, 9 deg<br>**folds** (52, 14): 403 m, shale/limestone, 0.29 m rain, 13.4 C, 13 deg | Fold stripes and lake speckle show; pocked limestone, dunes and cone fields come at 8 m |  |  |
| 142 | 5.5 | Lakes | [ ] | R2 R3 | **North** (-73, -68): 88 m, north gneiss, 3.11 m rain, 6.2 C, 27 deg<br>**East's alps foot** (11, -38): 154 m, gneiss, 2.63 m rain, 9.1 C, 17 deg | *Verified:* measured: 1,163 lakes, 44 km2 (North 28, South-west 8, South 4). |  |  |
| 143 | 5.6 | A quiet flat coast with barriers and estuaries | [ ] | R4 | **East's foreland coast** (-1, -15): 1 m, shale, 1.87 m rain, 12.6 C, 0 deg | See 2.12 |  |  |
| 144 | 5.7 | Ranges that dive under a strait | [ ] to [x] | 64 | **Dalmatian islands** (-9.3, 20.9): 91 m, limestone/shale, 0.67 m rain, 16.1 C, 12 deg<br>**Lofoten wall** (-86, -70.5): 348 m, north gneiss, 2.64 m rain, 4.4 C, 16 deg | *Verified:* both stand. |  |  |
| 145 | 5.8 | A lopsided arrangement | [ ] | 64 | **East** (30, -10): 291 m, shale/sandstone, 0.50 m rain, 11.4 C, 11 deg | East holds 42% of the land **FLAG:** a taste call for Nick. |  |  |
| 146 | 5.9 | Land in the hot third | [ ] to [x] | 64 | **South and the rings** (-66, 95): 7 m, sandstone/shale, 2.12 m rain, 24.8 C, 1 deg | *Verified:* 623 km2 of South plus 376 km2 of rings and chain. |  |  |
| 147 | 5.10 | Coasts as rough as real ones | [ ] | R4 | **smooth inner shores** (-1, -15): 1 m, shale, 1.87 m rain, 12.6 C, 0 deg | Not re-measured; 8 m coasts add the fine roughness |  |  |
| 148 | 5.11 | Small islands off every shore | [ ] | R4 R2 | **South-west's north-east** (-50, 10): sea, 99 m deep | Islets from drowned knobs at 8 m |  |  |
| 149 | 5.12 | Tectonics that hold together | [ ] | LAY | **southern ring's ends** (-30, 105): sea, 88 m deep | West trench dropped (18 Dec); the ring's ends still need sideways faults **FLAG:** a builder change. |  |  |

### 6. Places to settle

| pin | ref | item | tick | stage | home: what the 64 m run holds there | why there | size here; real analogues | needs; done when |
|---|---|---|---|---|---|---|---|---|
| 150 | 6.1 | New Vanton | [ ] | R4 R2 | **New Vanton harbour** (-80, -30.5): sea, 36 m deep | 20 m rebuild owed; no strait |  |  |
| 151 | 6.2 | Rivsloekr | [ ] | R1 R3 | **candidate 13 km east-south-east** (-68, -27): 416 m, shale/greywacke, 0.80 m rain, 8.8 C, 20 deg<br>**candidate 21 km south-east** (-65, -16): 429 m, greywacke/gneiss, 0.46 m rain, 9.9 C, 21 deg | Both are on the lee side (0.5 to 0.8 m), 416 and 429 m up |  | 8 m relief to judge the valley floor; a valley floor at least 0.5 km wide and 2 km long, a river over 5 m wide |
| 152 | 6.3 | A deep sheltered roadstead | [x] | 64 | **Kostati's hook** (-7, 60): 7 m, limestone, 1.82 m rain, 20.9 C, 10 deg | *Verified:* seen. |  |  |
| 153 | 6.4 | A bottle harbour | [ ] | LAY R4 | **Kostati's harbour** (1.4, 63.2): 40 m, tuff/basalt, 1.87 m rain, 21.0 C, 12 deg |  **FLAG:** a coast change; see 2.28. |  |  |
| 154 | 6.5 | A crater-harbour town site | [ ] | R4 | **chain island C** (-45.8, 54.3): 11 m, basalt/tuff, 1.66 m rain, 20.2 C, 4 deg |  **FLAG:** see 3.C. |  |  |
| 155 | 6.6 | A map scoring every coast | [ ] | R4 | **every coast** (-80, -30.5): sea, 36 m deep | Can start now on the 64 m run |  |  |
| 156 | 6.7 | Routes | [ ] | R3 R1 | **East's alps passes** (8, -10): 437 m, gneiss, 2.97 m rain, 10.6 C, 33 deg | Passes, gaps, fords on every land; can start now on the 64 m run |  |  |

### 7. What makes it feel real

| pin | ref | item | tick | stage | home: what the 64 m run holds there | why there | size here; real analogues | needs; done when |
|---|---|---|---|---|---|---|---|---|
| 157 | 7.1 | Rock sets the colour | [ ] | T R6 | **white chalk** (31.7, -50.4): 19 m, chalk/clay, 1.66 m rain, 8.6 C, 5 deg<br>**pale tuff** (-62, 32): 444 m, tuff/sea floor, 0.24 m rain, 15.2 C, 3 deg<br>**black basalt** (-90, 8): 39 m, basalt, 1.78 m rain, 14.9 C, 10 deg |  |  |  |
| 158 | 7.2 | Different waters | [ ] | R3 R4 T | **milky glacial** (-50, -56): 297 m, gneiss/north gneiss, 0.53 m rain, 6.3 C, 24 deg<br>**tea-coloured swamp** (-58, 93): 2 m, sandstone/shale, 1.87 m rain, 24.6 C, 1 deg<br>**turquoise lagoon** (-34, 75): 1 m, reef, 1.45 m rain, 22.6 C, 0 deg |  |  |  |
| 159 | 7.3 | Visible history | [ ] | R2 R3 R4 | **North's raised beaches** (-46, -54): 15 m, sandstone/shale, 0.53 m rain, 8.2 C, 2 deg<br>**river terraces** (17, -20): 163 m, shale/sandstone, 1.01 m rain, 11.1 C, 9 deg<br>**volcano stump** (-84, 5): 186 m, basalt/tuff, 2.48 m rain, 13.7 C, 15 deg | North rebounded after the ice, so its shores stand raised; rivers left terraces |  | the ice record (SIM) |
| 160 | 7.4 | Forests with a past | [ ] | R7 | **West's avalanche tracks** (-70, -18.3): 1301 m, gneiss, 1.15 m rain, 4.5 C, 45 deg<br>**West's lee burns** (-62, -16): 576 m, gneiss, 0.46 m rain, 9.1 C, 21 deg |  |  |  |
| 161 | 7.5 | Slope effects | [ ] | R7 SIM | **East's alps** (8, -8): 327 m, gneiss/limestone, 2.71 m rain, 11.4 C, 27 deg<br>**South-west's cloud belt** (-82, 10): 831 m, basalt/tuff, 2.95 m rain, 10.4 C, 15 deg | The 64 m rain is a function of latitude alone over large areas (a straight 0.35 m line at y 3.3 across East's south) |  |  |
| 162 | 7.6 | One consistent swell and wind | [ ] | R4 | **every spit** (-64.5, -34.8): 4 m, sandstone, 1.16 m rain, 10.5 C, 10 deg |  |  |  |
| 163 | 7.7 | Tides | [ ] | SIM R4 | **open coasts** (21, -35): 52 m, limestone/clay, 1.25 m rain, 10.1 C, 8 deg |  **FLAG:** not modelled. |  |  |
| 164 | 7.8 | Ocean currents | [ ] | SIM | **west coast** (-75, 35): 180 m, basalt, 0.23 m rain, 17.1 C, 10 deg |  **FLAG:** not modelled. |  |  |
|  | 7.9 | Ordinary country between showpieces | [ ] | R1 R3 R6 R7 |  | See the interest-density check |  |  |
| 165 | 7.10 | Landmarks | [ ] | 64 T | **cone V** (8.1, 49.8): 312 m, basalt, 1.11 m rain, 17.9 C, 26 deg<br>**the shield** (-69.5, 17.2): 1786 m, basalt, 0.28 m rain, 5.5 C, 16 deg<br>**North's summit** (-64.9, -51.7): 1593 m, north gneiss, 0.52 m rain, -1.0 C, 19 deg |  |  |  |
| 166 | 7.11 | Old mountains that look old | [ ] | R1 | **East's massif** (52, -14): 886 m, gneiss, 0.92 m rain, 7.4 C, 28 deg | See 2.39 |  |  |
|  | 7.12 | Loose sediment only where it belongs | [ ] to [x] | 64 |  | *Verified:* measured: on ground above 500 m steeper than 30 degrees, median 0 m and 0.3% over 3 m (the 17 December flaw is fixed). |  |  |
<!-- <<< items -->

## Interest density: 10 km cells with nothing planned

The checklist's own test is "ordinary country between showpieces, with something small on every walk". The map was cut
into 10 km cells; each cell is named by its corner (x, y) and runs 10 km east and south of it. Every cell with at least
10 km2 of land was checked for a planned home.

- The ordinary detail proposed for an empty cell follows its main rock, rain, warmth and ice history, by rule
  (`ordinary()` in `build.py`).
- On West and East the ice is inferred: North counts as fully glaciated, West north of 46.5 N, and East only on ground
  above 900 m.
- Cells holding under 10 km2 of land are not listed, which leaves out most small islands. Every island kind already has
  a home.

<!-- >>> density -->
| land | cells with land | cells with no home planned | empty cells: corner (x, y), main rock, mean height, rain; proposed ordinary-country detail |
|---|---|---|---|
| north | 19 | 5 | (-81, -86) north gneiss, 367 m, 3.75 m: ice-scraped rock knobs, perched boulders and tarns; a moraine ridge with kettle ponds; a raised beach and storm ridge<br>(-61, -86) north gneiss, 110 m, 2.90 m: ice-scraped rock knobs, perched boulders and tarns; a moraine ridge with kettle ponds; a raised beach and storm ridge<br>(-61, -76) north gneiss, 374 m, 0.92 m: ice-scraped rock knobs, perched boulders and tarns; a moraine ridge with kettle ponds; a raised beach and storm ridge<br>(-61, -56) north gneiss, 506 m, 0.53 m: ice-scraped rock knobs, perched boulders and tarns; a raised beach and storm ridge<br>(-41, -56) sea floor, 55 m, 0.52 m: a raised wave-cut platform with old sea stacks inland; a moraine ridge with kettle ponds; a raised beach and storm ridge |
| west | 18 | 6 | (-91, -46) granite, 97 m, 1.93 m: ice-scraped rock knobs, perched boulders and tarns; a moraine ridge with kettle ponds; a raised beach and storm ridge<br>(-81, -46) granite, 164 m, 2.12 m: ice-scraped rock knobs, perched boulders and tarns; a moraine ridge with kettle ponds; a raised beach and storm ridge<br>(-51, -36) shale, 43 m, 0.49 m: gullied slopes and a spring line where harder beds crop out; a moraine ridge with kettle ponds; a raised beach and storm ridge<br>(-81, -26) greywacke, 199 m, 1.43 m: seeps, fens and alder carr along the valley floor; a small gorge with a fall<br>(-91, -16) greywacke, 81 m, 1.92 m: seeps, fens and alder carr along the valley floor; a cove beach under a headland with a stack<br>(-51, -16) gneiss, 73 m, 0.42 m: tors and boulder fields on the ridges; a cove beach under a headland with a stack |
| east | 46 | 14 | (19, -46) clay, 30 m, 1.87 m: seeps, fens and alder carr along the valley floor; river terraces with an old meander scar; a shingle bar with a lagoon behind<br>(-11, -36) shale, 27 m, 1.18 m: seeps, fens and alder carr along the valley floor; river terraces with an old meander scar; a shingle bar with a lagoon behind<br>(39, -36) shale, 89 m, 1.76 m: seeps, fens and alder carr along the valley floor; a shingle bar with a lagoon behind<br>(49, -36) shale, 31 m, 1.18 m: seeps, fens and alder carr along the valley floor; river terraces with an old meander scar; a shingle bar with a lagoon behind<br>(-1, -26) shale, 118 m, 2.07 m: seeps, fens and alder carr along the valley floor; a hummocky till plain with a pond; a raised beach and storm ridge<br>(29, -26) shale, 172 m, 0.99 m: seeps, fens and alder carr along the valley floor<br>(49, -26) shale, 274 m, 1.00 m: seeps, fens and alder carr along the valley floor; a hummocky till plain with a pond; a raised beach and storm ridge<br>(-11, -6) shale, 25 m, 2.18 m: seeps, fens and alder carr along the valley floor; river terraces with an old meander scar; a shingle bar with a lagoon behind<br>(49, -6) gneiss, 385 m, 0.38 m: ice-scraped rock knobs, perched boulders and tarns; a hummocky till plain with a pond<br>(59, -6) shale, 287 m, 0.37 m: gullied slopes and a spring line where harder beds crop out; a hummocky till plain with a pond; a raised beach and storm ridge<br>(-1, 4) shale, 220 m, 1.57 m: seeps, fens and alder carr along the valley floor; a hummocky till plain with a pond; a raised beach and storm ridge<br>(49, 4) shale, 280 m, 0.32 m: gullied slopes and a spring line where harder beds crop out; a cove beach under a headland with a stack<br>(-1, 14) shale, 87 m, 1.27 m: seeps, fens and alder carr along the valley floor; a cove beach under a headland with a stack<br>(19, 14) young beds, 60 m, 0.36 m: gullied slopes and a spring line where harder beds crop out; a shingle bar with a lagoon behind |
| southwest | 19 | 6 | (-81, -6) basalt, 128 m, 2.44 m: a worn cinder cone or a lava-flow edge; a cove beach under a headland with a stack<br>(-71, 4) basalt, 524 m, 1.48 m: a basalt crag with rough columns; a cove beach under a headland with a stack<br>(-91, 14) basalt, 146 m, 2.22 m: a worn cinder cone or a lava-flow edge; a cove beach under a headland with a stack<br>(-51, 14) basalt, 113 m, 1.05 m: a worn cinder cone or a lava-flow edge; a shingle bar with a lagoon behind<br>(-81, 24) basalt, 542 m, 0.25 m: a worn cinder cone or a lava-flow edge; a cove beach under a headland with a stack<br>(-51, 24) tuff, 53 m, 0.25 m: a worn cinder cone or a lava-flow edge; a shingle bar with a lagoon behind |
| south | 12 | 6 | (-91, 74) limestone, 50 m, 1.96 m: dolines and a dry valley ending in a spring; a cove beach under a headland with a stack<br>(-51, 84) limestone, 25 m, 2.01 m: dolines and a dry valley ending in a spring; a shingle bar with a lagoon behind<br>(-81, 94) shale, 181 m, 2.65 m: seeps, fens and alder carr along the valley floor; a cove beach under a headland with a stack; a small gorge with a fall<br>(-61, 94) shale, 156 m, 3.05 m: seeps, fens and alder carr along the valley floor; a cove beach under a headland with a stack<br>(-51, 94) shale, 103 m, 4.49 m: seeps, fens and alder carr along the valley floor; a cove beach under a headland with a stack; a small gorge with a fall<br>(-61, 104) limestone, 160 m, 2.97 m: dolines and a dry valley ending in a spring; a cove beach under a headland with a stack; a small gorge with a fall |
| kostati | 4 | 0 | none |
| arc | 3 | 0 | none |
| outer_ring | 5 | 3 | (29, 44) limestone, 82 m, 1.03 m: dolines and a dry valley ending in a spring; a cove beach under a headland with a stack<br>(29, 54) limestone, 43 m, 1.40 m: dolines and a dry valley ending in a spring; a shingle bar with a lagoon behind<br>(9, 74) limestone, 14 m, 1.19 m: dolines and a dry valley ending in a spring; river terraces with an old meander scar; a shingle bar with a lagoon behind |
| vincentia | 1 | 1 | (-111, -46) basalt, 113 m, 1.78 m: a basalt crag with rough columns; a cove beach under a headland with a stack; a small gorge with a fall |
| unlabelled | 1 | 1 | (59, -16) sea floor, 53 m, 0.43 m: a raised wave-cut platform with old sea stacks inland; a shingle bar with a lagoon behind |
<!-- <<< density -->

What the walk shows:

- **East** has the most quiet country: 14 of its 46 cells, on shale lowland and the clay vales of the north. The
  detail its causes call for there is small and wet: seeps, fens, alder carr, river terraces, old meander scars and
  shingle bars on the north coast. This is country like England's Midlands or the quiet middle of the Paris Basin.
  Module G's ordinary stamps should carry it, not showpieces.
- **North** has five empty cells, all on gneiss. Ice-scraped knobs, perched boulders, tarns and raised beaches belong
  everywhere there, and module C supplies them.
- **West's** windward greywacke and granite cells want small gorges, coves with stacks and bog pools. Its dry lee
  (0.4 to 0.5 m of rain) wants tors and gullies.
- **South-west's** six empty cells are on basalt and tuff. They want worn cinder cones, lava-flow edges, ravine falls on
  the wet side and cove beaches.
- **South** and the **outer ring**: the limestone cells want dolines, springs and a cave mouth, and the wet shale north
  slopes want small gorges with falls.
- **Kostati** and the chain have no empty cell.
