# The surface chain: coast, soil and vegetation wired together

Everything here is a PROPOSAL until Nick confirms it. 64 m whole map, run on the map from before the climate fixes
(`out/planet/before_climate/L0_64.npz`). Real-world figures marked "memory" are from memory, not looked up.

## Order, and what each stage takes from which

No stage reads a later one, so there is no loop. Each stage still runs alone and falls back to its own stand-in when
the other stage's file is missing.

| step | stage | reads | from |
|---|---|---|---|
| 1 | planet | (not rerun here) | `out/planet/L0_64.npz` |
| 2 | ice age (`soil.glacial`) | height, rock, sea | planet |
| 3 | tides | the saved tide solve (`--tides` solves again, about 8 min) | planet |
| 4 | coast | ice-age cover and marine-clay ground | ice age |
| | | tide range, high water, currents | tides |
| | | coldest-month sea temperature, cooled by the cold current | `sim.climate`, veg cold-current setting |
| 5 | soil | beach, shingle, dune, tidal flat, salt marsh and mangrove shares and widths; raised beaches; which sea cells dry at low spring tide | coast, tides |
| | | marine clay below the old shoreline | ice age |
| 6 | vegetation | depth, texture (water held), drainage, pH, sand, fertility; bare rock, scree, blockfield, young lava, peat, salt crust, beach, dune and shore muds | soil |
| | | storm waves (exposure), salt spray reach from cliffs, rocky or soft sea bed, foreshore | coast |
| 7 | land capability | drought and wetness from the vegetation water balance (AET/PET and surplus) | vegetation |

Capability is never read back by vegetation. The coast reads only the ice-age step of soil, not the soil itself.

## Commands

- Whole chain: `python3 -m sim.chain` (writes `out/{coast,soil,veg}/`; `VANDIR_OUT=dir` moves the outputs)
- From one step on: `python3 -m sim.chain --from soil` (ice, tides, coast, soil, veg, capability)
- Drop report: `python3 -m sim.chain point X Y` (world km east and south): rock, climate, river, ice, soil, coast, vegetation
- Before/after tables: `python3 -m studies.chain.compare BEFORE_DIR AFTER_DIR out.md`
- Coast close-ups: `python3 -m studies.chain.maps [DIR]`

Writes: `coast/coast_64.npz`, `coast/mouths.json`, `soil/glacial_64.npz`, `soil/soil_64.npz` (with `capability`,
`capability_rain_only`, `foreshore`), `soil/surface_km2_64.csv`, `soil/capability_km2_64.csv`, `veg/veg_64.npz`,
`chain_timing.md`.

## Time and memory (one core, measured)

| step | time | peak memory |
|---|---|---|
| ice age | 5 s | 1.3 GB |
| tides (read the saved solve) | 0 s | 0.03 GB |
| coast | 94 s | 2.7 GB |
| soil | 26 s | 3.9 GB |
| vegetation | 114 s | 3.9 GB |
| capability | 12 s | 2.2 GB |
| whole chain | about 250 s | 3.9 GB (largest step; each step runs in its own process) |

Lengths are in metres throughout, so the same code runs at 8 m; memory at 8 m has not been measured.

## Biggest changes (whole map, km2) and whether they are more real

Full per-land tables: `out/veg/before_after_v2.md`.

- **Bare rock, cliffs and scree 71 to 1255.** Vegetation now takes the soil's bare rock and scree as fact. More honest,
  but the soil's bare rock is too high: North 34% bare plus 10% scree, East 9%, South-west 16%. Real western Norway is
  roughly 20 to 30% bare (memory). Cause is in soil (ice-scour outcrop 0.45, 64 m slopes), not the wiring.
- **Blanket bog 15 to 141, raised bog and fen 6 to 47.** Now follow the soil's peat. More real: Scotland and western
  Ireland have bog over 10% of upland (memory). East's 54 km2 of blanket bog wants a look.
- **Boreal conifer 119 to 25, birch forest-tundra 142 to 41, treeline scrub 114 to 30.** Lost mostly to bare rock in
  North. Less real: northern Norway's birch belt is wide (memory). Follows the bare-rock excess above.
- **Seagrass 336 to 1065, kelp 866 to 370.** The sea bed now comes from the coast (rock or soft). Seagrass on soft
  sheltered shallows is right; 1065 km2 is high and the 64 m shallows are coarse. Kelp now needs rock and storm waves,
  which is right (Norway, Chile).
- **Dunes and beach 28 to 84, tidal flats new 38, salt marsh 30 to 17, mangrove 12 to 7.** Now follow the coast's widths.
  Marsh and mangrove fell because the old stand-ins painted any low wet shore. Real check: the Wadden Sea has far more
  flat than marsh (memory), as here.
- **Coastal grassland 61 to 16.** Spray now comes from storm waves and cliffs. Somewhat low; real cliff-top grassland
  belts are tens of metres wide, below 64 m.
- **Volcanic barren 99 to 32.** Now equals the soil's young lava; fits the 20 to 40 km2 in the plan.
- **Soil: beach sand 72 to 20, dune sand 8 to 55; new raised beach 16, salt-marsh mud 9, shingle 5, tidal mud 6.**
  Beaches now have honest widths (most are under 64 m). Plus about 140 km2 of foreshore classed on sea cells.
- **Arable prime 297 to 371.** Capability from the water balance. North's new 31 km2 prime is a 0.5 m rain, 9 C
  lowland; real East Lothian and Lincolnshire (about 0.6 m, 9 to 10 C) are top grade (memory). More real.

## Fixes on the new map (v3, `m3/soil2`, PROPOSAL)

Full tables: `out/veg/before_after_v3.md`. Checks: `python3 -m studies.chain.bare_rock DIR`, `python3 -m
studies.chain.dry_edge DIR`, `python3 -m studies.chain.climate_edges DIR`.

- **Bare rock** is now the largest of three causes, in `sim.soil.bare_share`:
  - Wall share: slopes inside a 64 m pixel spread round 1.15 times its mean, and ground steeper than 42 degrees on hard
    rock (48 on soft) is bare. A 30 degree pixel comes out about 30% wall.
  - Thin soil: at most 30% of a gentle pixel and 50% of a steep one.
  - Ice scour: 0.18 (was 0.45), only under ice 60 to 200 m thick in the ice-age record.
  - Soil is no longer zeroed on 64 m slopes over 45 degrees.
  - Results: North's bare rock and scree went from 41.7% to 22.1%, East's from 11.0% to 5.9%. Vestland is 15% (SSB).
- **Plants between outcrops** read the soil depth of the ground that is not rock. A `thin` driver favours pine heath,
  heath, juniper, garrigue and treeline scrub. In North, boreal conifer went from 14 to 22 km2, birch from 26 to 45 and
  treeline scrub from 12 to 33. Blanket bog stays at 53.
- **Cool coast steppe** is a new community, and Douglas fir's dry edge moved from alpha 0.42 to 0.48. Douglas fir on
  ground under 0.40 m of rain went from 47 to 15 km2.
- The East dry limestone drop (32.8, 8.29) is now thin stony soil 66%, terra rossa 32%, bare rock 2%. A steep fjord
  wall (-80.29, -63.46, 56 degrees) is bare rock 74%, scree 10%, ledges 16%; its vegetation is 84% crag and 10% scrub.
  On the new map the old fjord-wall point (-77.2, -62.7) is a 12 degree slope.
- Time and memory, whole chain on the new map: 243 s, 4.1 GB peak (soil step). The machine was shared.

## Weak points the wiring exposed

- Soil bare rock was too high (above). Retuned in v3 (section above).
- The coast stage's `exposure` (mean wave power) is near zero on most shores, because 64 m near-shore cells are
  shallow. Vegetation uses storm wave height instead.
- Limestone in East's dry basin comes out 92% bare rock on a 9 degree slope (drop report below). Dry karst is rocky
  (the Burren, the Dalmatian karst) but rarely this bare.
- The foreshore is classed from 64 m depths only.
- The coast's raised beaches read the ice-age strength, not the soil's final marine-clay share.
- The cold current cools the sea for mangroves only inside the chain; the coast run alone uses the plain sea.
- Land wind exposure is still vegetation's stand-in. Limestone and terra rossa communities read bedrock, not soil.
- Ash only acts through depth and fertility.
- Depends on the climate: temperatures run 2 to 3 C cool in places. That moves tree lines, peat (tw 18 to 21 C
  switches cool to warm peat) and the mangrove edge (coldest-month sea, 16.5 to 20 C).

## 8 m tiles: climate detail, soil, plants and farmland on West (iteration 4, `m3/chain8`, PROPOSAL)

Code: `sim/tile_chain.py` (run), `config/fine.yaml` (every tunable value, all PROPOSAL), `studies/chain/fine.py`
(pictures, measures, overlap). The 64 m path is unchanged: every new rule is read only from `config/fine.yaml`.

```
python3 -m sim.tile_chain out/region/L1_range_coast_v2.npz [--box x0,x1,y0,y1] [--name N]   # out/fine/N_fine.npz
python3 -m studies.chain.fine measure out/fine/N_fine.npz
python3 -m studies.chain.fine overlap out/fine/A_fine.npz out/fine/B_fine.npz
python3 -m studies.chain.fine sidebyside|farmland FILE OUT.png ; closeup FILE OUT.png X Y KM
```

How it runs: the box is snapped to the 64 m grid with a 2.5 km margin; water fields (wetness, height above stream,
closed basins) are worked out once over the whole work area; soil, plants and capability then run on 5 km crops in
child processes and only their inner parts are kept. Random draws are keyed on world position.

### Climate (module B)
- Warmth: the 64 m sea-level-equivalent temperature (6.0 C/km, the map's lapse rate) is interpolated smoothly, held
  to each 64 m cell's mean, then brought down to the 8 m ground. Rain and runoff the same in log space, with a small
  hill factor (windward slopes under 200 m across get up to about 35% more). Sun by slope facing, cold-air pooling and
  the fog belt come from the existing vegetation drivers; a coastal fog belt (3 km reach, 400 m top) is new.
- Kept means (range_coast_v2): sea-level temperature 64 m cell means within 0.000004 C, rain within 0.39%, runoff within
  0.03% (tested tolerance 0.05 C and 1%).

### Soil (module G)
- `bare_share` gets a forest rule on 8 m tiles only: on warm, wet ground the critical slope for soil to hold rises by
  up to 7 degrees, because roots and moss hold soil on steep wet slopes. Real check: Clayoquot 8 m ground has 21.5% of
  land over 40 degrees and 5.1% over 50 degrees, and it is forested almost to the ridges.
- range_coast_v2 land: bare rock 6.2%, scree 1.3%, thin stony soil 14.5%, alluvial silt 2.7%. Ground over 50 degrees
  is 2.2% of land.

### Plants (module H)
- Two communities on 8 m tiles only, for flaw (b): **Garry oak savanna and rock-knoll meadow** and **upland prairie of
  camas and fescue**. They come only from natural causes: soil that stores little water for roots (`droughty`, from
  depth x available water), slopes facing the sun (`sunny`), and summer drought. No burning by people.
- Dry lowland of range_coast_v2 (rain under 0.8 m, below 300 m, 22.5 km2): oak savanna 20.5%, camas prairie 6.2%,
  trees 70%, river woods 2.2%. Real: Willamette Valley about 1850, prairie 31.4% and savanna about 18% of the valley
  (Christy and Alverson 2011, Northwest Science 85:93); Saanich about 32 to 34% Garry oak ecosystems in 1800 (3,473 ha
  of 10,732 ha, GOERT after Lea 2006). Both were partly kept open by people burning, so a natural-only share of about a
  quarter is the PROPOSAL.
- Slope facing (range_coast_v2, slopes over 15 degrees, below 600 m): north faces alpha 0.91, warmest month 17.8 C,
  trees 83%, beech leads; south faces alpha 0.83, 19.3 C, trees 68%, oak savanna leads.
- Treeline, flaw (a): trees read a cooler summer on the windy, foggy outer coast (`tree_tw`: up to 2.0 C for wind and
  1.0 C for cloud, fading over 5 km inland). On West it changes nothing measurable (tree area on a wet coastal box
  -82..-74, -21..-13, wet ground only: 43.97 km2 with it, 43.99 without), because the tree communities reach down to a warmest month of
  about 11 to 12 C and West's summits are still near 14 C at 1,000 m. West's forest limit is set by rock and heath:
  on wet ground (rain over 1.2 m) tree share falls below half at 775 m on the outer coast of harbour_v3 (within 5 km
  of the sea) and at 925 m inland on range_coast_v2 (over 8 km from it). Real: Vancouver Island
  subalpine meadows from about 1,000 m, hypermaritime north coast krummholz above about 600 m; Olympics treeline
  1,520 to 1,830 m. Flaw (a) as written (outer coast 100 to 200 m too high) belongs to North's 54 to 62 N coasts.
- Belt edges grade over about 0.5 to 1.7 km on range_coast_v2 and 1 to 4.7 km on harbour_v3 (median edge widths);
  the treeline band is 0.6 km wide on range_coast_v2 and 1.1 km on harbour_v3.
- Slope facing on harbour_v3 (wet, 1.1 to 2.1 m rain) hardly matters for water: alpha 0.99 on north faces and 0.98
  on south faces, warmest month 16.3 C against 17.8 C. In the dry east of range_coast_v2 it decides between forest
  and savanna, as on the San Juan Islands and the Willamette foothills.

### Farmland (flaw c)
- range_coast_v2, 8 m against 64 m: prime 3.9% against 5.6%, good 8.0% against 12.9%, fair 11.9% against 15.3%,
  forest land 31.7% against 21.6%, barren 16.1% against 13.6%.
- harbour_v3, 8 m against 64 m: prime 1.5% against 3.7%, good 3.1% against 9.0%, fair 5.5% against 15.3%, forest
  land 56% against 28%, barren 14.6% against 5.9%. Median slope of land is 29 degrees at 8 m against 13 degrees on
  the 64 m map of the same box (real Clayoquot 8 m ground: 30 degrees).
- Why: the 8 m ground shows the true slopes. Steep pitches, rock knolls, scree and wet hollows that a 64 m cell averages
  away come out of the plough land. Real 8 m ground is steeper than 64 m ground of the same place, so the 8 m shares
  are the better ones. Real: District of Saanich farmland reserve 17% of its land, Central Saanich about 60%.

### Tiles agree where they overlap
- Distance to the sea, and the nearest shore's openness and salt, are worked out once over the work area and also read
  the whole map's 64 m sea up to 12 km beyond it, so crops and tiles see the same coast.
- harbour_v2 against range_coast_v2 (x -82 to -68, y -21 to -17, 57.7 km2 of land): same leading community on 97.7%
  of land (99.1% where the two region tiles have the same ground, 72.6% of it; they differ by up to 13.9 m
  elsewhere), same capability on 96.1%, mix difference 2.0%, soil depth median difference 3 mm.
- The same tile run with two boxes: same leading community on 98.2% of land; 99.8% more than 1.5 km inside both
  boxes. What is left is cold-air pooling and soil depth near the box edges.

### Time and memory (one core per crop, measured on this machine)

| tile | land km2 | time | peak memory |
|---|---|---|---|
| range_coast_v2 (9 crops) | 163.5 | 351 s | 2.71 GB |
| harbour_v2 (16 crops) | 374.0 | 640 s | 2.80 GB |
| harbour_v3 (16 crops) | 369.1 | 635 s | 2.80 GB |

Output: 160 MB (range_coast_v2) to 345 MB (harbour_v3) per tile in `out/fine/` (not in git); the work folder is deleted after the run.

### Still wrong
- Some soil and plant edges follow 64 m steps or straight lines: rock units and valley sediment in the region tile
  (for example the straight edge of the plain near -81, -23 on harbour_v3, where sediment stops at a rock unit
  boundary) and flat filled basins (the thin-soil plateau near -68, -15 on range_coast_v2). They come from the region
  tiles, not this chain.
- The region tiles do not match the 64 m map everywhere: harbour_v3's ground differs from it by 8.4 m on average, and
  its coast differs in places; the 64 m raised bog near -85, -23 is hill ground on the tile.
- River woods cover only 2.2% of range_coast_v2's dry lowland. Real gallery forests in the Willamette were wider; no
  sourced share was found.
- The model's summers are warm and wet against the analogues (summer rain share about 0.40 against 0.2 to 0.27 at
  Victoria and the Willamette). That is the 64 m climate, which is off limits here.

## Drop reports (short form)

- New Vanton harbour shore (-82.08, -28.90): 6 m, greywacke cliff; residual soil, scree; cliffs 35%, Atlantic oak 18%, temperate rainforest 15%. The given cell (-82.1, -29.0) is sea, 16 m deep: bare floor and seagrass.
- West dry grain lowland (-57, -28): 98 m, sandstone, 0.49 m rain; glacial till 52%, 0.6 m deep, arable fair; Douglas fir and oak 30%, meadow 26%, pine heath 18%.
- East dry basin (32.8, 8.29): limestone, 0.32 m rain; bare rock 92%; cliffs and scree 92%, semi-desert scrub 8%.
- South mangrove shore (-74.66, 90.21): 0 m, tide 1.2 m; mangrove mud 61%, tidal mud 26%; mangrove 49%, tidal flat 21%.
- Kostati rainforest slope (-5.92, 65.95): 29 degrees, granite, 2.6 m rain; red clay 2.5 m deep; tropical rainforest 96%.
- North fjord wall (-77.2, -62.7): 703 m, gneiss, 3.4 m rain; scree 70%, bare rock 30%; bare rock 100%.
- East salt-marsh estuary (0.86, -24.29): 0 m, tide 2.6 m; salt-marsh mud 48%, fen peat 31%; salt marsh 48%, bog and fen 31%.
- Kostati chain young lava (-53.73, 53.09): basalt, young lava 100%; volcanic barren 100%.
