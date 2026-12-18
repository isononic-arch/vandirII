# Vegetation zones (brief step 8), whole map at 64 m

Everything here is a PROPOSAL until Nick confirms it: every community, every number, every species list.

## What it is

- A score for each of 58 plant communities in every cell, from climate, terrain, rock, soil and water.
- The output is the whole stack of shares (they sum to 1), not a winner map, so neighbours blend.
- Also: tree canopy cover (0 to 1), canopy height, leading species, and "forests with a past"
  (avalanche tracks, old burns, storm-flattened patches, old growth).
- Built to run at any resolution. Every length is in metres, and patch noise is fixed to world position.
  The 8 m regional tiles will run through the same code.

## How to run

```bash
python3 -m sim.veg                    # whole map from out/planet/L0_64.npz -> out/veg/veg_64.npz (about 90 s, peak 2.5 GB)
python3 -m studies.veg.tables         # area of every community on every land -> out/veg/areas.csv
python3 -m studies.veg.realism        # treelines, snow, rain thresholds against real places -> out/veg/realism.txt
python3 -m studies.veg.maps           # pictures -> out/veg/*.jpg (about 3 minutes)
python3 -m studies.veg.transects      # profiles -> out/veg/transect_*.jpg
python3 -m sim.veg drop X Y           # drop report at world km X east, Y south
python3 -m sim.veg tile FILE.npz      # a regional tile: needs h, x0, z0, dx; uses q, recv, sed, units, soil if present
```

- In code, `sim.veg.run(fields, dx, x0, z0)` takes any raster set, and `sim.veg.drop_report(x_km, y_km)` gives the drop test's vegetation part.
- A tile that has no rain, temperature or runoff takes them from the whole-map file. Temperature is re-lapsed to the fine heights.
- Fields that need a wide view (how much sea lies upwind, the lee of a range) also come from the whole-map file.

## Files

- `sim/climate_fine.py`: the seasonal and fine climate. It is new; `sim/climate.py` is unchanged.
- `sim/veg.py`: scores, mix, structure, disturbance, the drop report and the tile runner.
- `config/veg.yaml`: every setting, plus each community's ranges, colour, real analogues and species.
- `tests/test_veg.py`: six fast tests:
  - shares sum to 1, with no hard lines
  - the treeline falls with latitude
  - sunny and shaded slopes differ
  - rivers carry trees into dry land
  - the noise is the same at any resolution
  - the climate module is unchanged

## The drivers (sim/climate_fine.py)

- **Seasons.** Warmest and coldest month come from the annual mean plus a swing.
  - The swing is small on the open-ocean side: Funchal 3.3 C, Brest 4.9, Bergen 6.9.
  - It is large deep inland or behind a range: Madrid 9.7, Spokane 12.2.
- **Rain by season.** This gives the share of the year's rain that falls April to September.
  - Westerlies: wet winters, 0.35 to 0.42 on the coasts.
  - Dry-summer belt from 29 to 37 N: 0.08 to 0.2.
  - Trades: a summer wet season, 0.6 to 0.72, evened out on windward mountains.
- **Water.** Potential evaporation uses Thornthwaite's method. A monthly soil-water bucket with snow gives:
  - alpha, the share of the plants' water demand that is met, as in the BIOME models
  - the moisture index, rain over potential evaporation
  - the summer shortfall
- **Snow.** A monthly degree-day snow pack gives days under snow and snow that outlasts the summer.
- **Slopes.**
  - Sun: a south face is warmer and drier, a north face cooler and wetter.
  - Wind exposure: ridges, summits and windward coasts score high; north-west wind in the north, east-north-east trades in the south.
  - Cold-air pooling in hollows and basins.
- **Fog.** A cloud belt sits at one height on windward slopes near the sea.
  - It is about 800 to 950 m in the subtropics, capped by the trade-wind inversion near 1,500 m (Madeira, Tenerife).
  - It is lower, about 450 to 550 m, in the cool north (western Scotland and Norway).
- **Wet ground.**
  - Topographic wetness.
  - Height above the nearest stream.
  - Flood-prone ground.
  - A river corridor where ground water carries trees through dry country.
  - Salt spray from exposed shores.
  - Closed basins.
- **Soil.** A stand-in depth comes from slope, hollows, loose sediment and rock: thin on young lava, limestone and high ground.
  The soil stage replaces it when it exists.
- **Cold current (Nick, 18 December).** It runs along South-west's south-west coast only, like the California and Canary currents.
  - Its sea is about 4 C cooler, so kelp grows further south, as off Baja.
  - Summers on the coast are up to 5 C cooler.
  - Rain is cut by about half, and summers are drier still.
  - Low summer fog sits under 600 m.
  - Together these make a fog-desert coast with succulent and lichen scrub (the Namib, Baja's Vizcaíno, Jandía on Fuerteventura).
  - Path and strengths are in `config/veg.yaml`, under `cold_current`. The warm drift further north is unchanged.
- **No straight belts.** The 64 m rain has dead-straight east-west edges in places, measured on the whole-map run:
  - Over East's south, from about x 30 to 66 km, rain is the latitude-only floor: 0.356, 0.350 and 0.344 m at y 2.3, 3.3 and 4.3 km, the same at every x.
  - Over the sea it is latitude-only as well.
  - The stage reads rain through a warp of up to 2 km, with an 8% variation, and the climate belts wobble by about 0.35 degrees.
  - Checked: where maquis, juniper, shrub-steppe and pine-oak woodland cross 0.3 share, the line wanders 1 to 4.5 km north and south across East's basin.
  - The 64 m climate should still be fixed at the source.
- **Colour.** No autumn colour: every forest is shown in its summer green (Nick, 18 December).

## The communities and where they come out (km², whole map at 64 m)

The full table is in `out/veg/areas.csv`. Largest per land:

- **North** (fjord coast to fjell to lee): open Scots pine on poor rock (213), mountain birch forest-tundra (135), boreal spruce and pine (117), treeline scrub (113), subalpine spruce-larch (69), heath (55), wet subalpine conifer (47), fjell tundra (38), northern hardwoods in summer green (17), blanket bog (11), lasting snow (about 6). Analogues: western Norway, the Cairngorms, Dovrefjell.
- **West**: rain-shadow Douglas fir, pine and oak (269), beech (163), pine on poor rock (110), Atlantic oak and hazel (106), oak-hornbeam (73), temperate rainforest (58), meadow steppe (55). Analogues: Vancouver Island and Sequim's rain shadow, Brittany, Argyll.
- **East**: beech (619), oak-hornbeam (377), juniper woodland of dry uplands (277), shrub-steppe (270), rain-shadow pine and oak (266), maquis (232), Atlantic oak (183), temperate rainforest (121), swamp forest (52), Colchic forest (46). Analogues: the Vosges, Bresse, the Meseta's juniper country, the Columbia Basin, Provence, Colchis.
- **South-west**: maquis (178), semi-desert scrub (143), warm Atlantic oak, chestnut and laurel (117), shrub-steppe and summit broom (111), young lava barrens (97), laurel cloud forest (84), fog-desert coast (65), holm and cork oak (61), tree heath (57), temperate rainforest (41), Canary-type pine (31). Analogues: the Azores and Madeira on the wet north-west, Gran Canaria's south and Lanzarote's lava on the dry south-east, and the Namib, Baja and Jandía on the fog-desert south-west coast.
- **South**: tropical rainforest (299), Caribbean pine on limestone (82), cactus scrub (87), riparian forest (30), seasonal forest (18), swamp forest (19), dry forest (16), cloud and elfin forest (15), mangrove (10). Analogues: Dominica, Guánica, Andros, the Ten Thousand Islands.
- **Kostati chain and big island**: tropical rainforest (83), subtropical evergreen (21), pine barrens (24), dry forest (16), cactus scrub (7).
- **Under water**: kelp on cold, exposed shores (865, reaching further south along the cold current), seagrass in sheltered shallows (339), coral from the reef step (306).

## Realism checks (measured on the whole-map run unless marked)

- **Climatic treeline** (warmest month 10 C) by latitude, on the coast and inland:
  - 58 to 62 N: 480 m on the coast. Western Norway's outer coast: 400 to 600 m.
  - 54 to 58 N: 720 m on the coast and 1,390 m inland. Exposed west Scotland: 300 to 400 m, brought lower here by wind stunting.
  - 46 to 50 N: 1,180 m on the coast and 1,730 m inland. The Vosges: about 1,250 m. The outer Alps: 1,800 to 1,900 m.
  - 42 to 46 N inland: 1,920 m. The Alps and Pyrenees: 2,100 to 2,300 m, about 200 to 300 m higher (see weak points).
  - 30 to 34 N: 2,040 m, above every summit. Madeira has tree heath to its 1,862 m top.
- **Tree cover by height** (wet ground only):
  - North's canopy falls from 0.38 at 1,050 m to 0.08 at 1,350 m. This is its inner, more continental ranges. Inner Sogn is 1,100 to 1,200 m.
  - East's forest thins to none by about 1,500 m.
- **Rain where each community leads** (median):
  - Temperate rainforest: 3.6 m. Alaback's threshold is over 1.4 m with cool summers; Forks has 3.0 m.
  - Beech: 1.16 m.
  - Rain-shadow pine and oak: 0.49 m. Sequim has 0.4 m.
  - Meadow steppe: 0.44 m. The Palouse has 0.5 to 0.6 m.
  - Juniper woodland: 0.33 m. Valladolid has 0.43 m.
  - Shrub-steppe: 0.35 m. Monegros has 0.35 m.
  - Laurel cloud forest: 2.0 m with fog drip. Madeira's laurel forest gets 1.5 to 3 m plus fog.
  - Semi-desert scrub: 0.23 m. Yakima has 0.21 m.
  - Cactus scrub: 0.38 m in tropical heat. Curaçao has 0.55 m, Bonaire 0.46 m.
- **West's dry lee** (handoff flaw): it gets about 0.45 to 0.5 m of rain.
  - The stage makes it Douglas fir, pine and Garry-oak woodland with meadow openings, and gallery forest along every river.
  - That is Sequim, the San Juan Islands and the Willamette Valley.
  - It reads as real, not wrong. Rivers there are small, which fits.

## No home, honestly

- **Sand-dune desert:** no. The driest ground is South-west's south-east, at 0.22 m of rain and a 12 C coldest month: semi-desert, not erg.
  Dunes need a sand source; the coast stage can add a dune field there.
- **Savanna:** 3 km² only. The tropics here are small high islands: wet to windward, cactus to leeward.
  Nearest fit: South's dry west lowland.
- **Redwood groves:** no. They need a summer fog coast on a cold current, which is not modelled.
  Nearest fit: West's mild, wet south-west, which is Douglas fir and rainforest country.
- **Bamboo forest:** no natural fit. Nearest: the Colchic belt at East's wet foot, or South's rainforest gaps.
- **Baobab:** no. It needs a long dry season on deep soil, frost-free. Nearest: South's dry west.
- **Salt flats:** the community is built but finds 0 km². The whole-map run drains every basin to the sea, so there is no closed basin.
  It waits for the regional pass to leave one.
- **Flooded grassland:** no home. **Fog desert:** now has a home on South-west's cold-current coast (see above).
- **Alpine meadow:** 0 km². Mountains south of 50 N barely reach above the trees. North's high ground is fjell tundra instead.

## Weak or unreal

- **No mass-elevation effect.** Big inland ranges should hold their treeline 200 to 300 m higher than this, as the Alps do.
- **The cloud belt on South-west is too cold for laurel forest.**
  - Its coldest month at the belt is about 4.7 C, against 9 to 10 C on Madeira and the Azores.
  - The cause is that the whole-map sea-level temperature is about 2 C cooler than the Azores.
  - Laurel forest reaches 92 km² only because its thresholds were relaxed to a 3.5 to 5.5 C coldest month, and the wet north-west turns to oak, chestnut and laurel, or to rainforest with Valdivian species.
  - Nick may want a warm-drift term for South-west.
- **Lasting snow sits too low.** It is 7 km² on North, lowest at 410 m and median 900 m. Western Norway's glaciers hold snow above about 1,100 to 1,450 m.
  - The cause: North's summers are about 3 C cooler than Bergen's in the base climate.
  - Treat it as a hint of where small glaciers could be, not as a glacier map.
- **64 m is coarse for some features:**
  - Avalanche tracks, river ribbons and dunes are only a few cells wide.
  - The East puys show as small round patches.
  - Old burns and windthrow are noise-placed patches weighted by fire risk and exposure, not a fire history.
- **Kelp against seagrass** uses wave exposure as a stand-in for rock against sand. The soil and coast stages should replace it.
- **Thornthwaite's method** under-reads evaporation in windy, dry continental summers, so steppe may be a little too small.

## Real places mixed per land (no land copies one place)

- **North:** western Norway's fjords and birch belt, the Cairngorms' pinewoods, Dovrefjell's fjell, the Flow Country's bog.
- **West:** Vancouver Island's and the Olympics' rainforest, Sequim and the San Juans' rain shadow, Brittany's and Argyll's oakwoods.
- **East:** Colchis's wet foot, the Vosges' and Jura's beech and fir, the Columbia Basin, the Meseta's juniper country, Provence's maquis.
- **South-west:** Madeira's and the Azores' laurel and heath, Galicia's oak and chestnut, Tenerife's pine above the cloud, Gran Canaria's and Lanzarote's dry south-east.
- **South and the Kostati islands:** Dominica's and El Yunque's forests, Guánica's dry forest, Aruba's cactus, Andros's pine barrens.
