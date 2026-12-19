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

## Drop reports (short form)

- New Vanton harbour shore (-82.08, -28.90): 6 m, greywacke cliff; residual soil, scree; cliffs 35%, Atlantic oak 18%, temperate rainforest 15%. The given cell (-82.1, -29.0) is sea, 16 m deep: bare floor and seagrass.
- West dry grain lowland (-57, -28): 98 m, sandstone, 0.49 m rain; glacial till 52%, 0.6 m deep, arable fair; Douglas fir and oak 30%, meadow 26%, pine heath 18%.
- East dry basin (32.8, 8.29): limestone, 0.32 m rain; bare rock 92%; cliffs and scree 92%, semi-desert scrub 8%.
- South mangrove shore (-74.66, 90.21): 0 m, tide 1.2 m; mangrove mud 61%, tidal mud 26%; mangrove 49%, tidal flat 21%.
- Kostati rainforest slope (-5.92, 65.95): 29 degrees, granite, 2.6 m rain; red clay 2.5 m deep; tropical rainforest 96%.
- North fjord wall (-77.2, -62.7): 703 m, gneiss, 3.4 m rain; scree 70%, bare rock 30%; bare rock 100%.
- East salt-marsh estuary (0.86, -24.29): 0 m, tide 2.6 m; salt-marsh mud 48%, fen peat 31%; salt marsh 48%, bog and fen 31%.
- Kostati chain young lava (-53.73, 53.09): basalt, young lava 100%; volcanic barren 100%.
