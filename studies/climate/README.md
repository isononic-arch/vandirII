# Fixing the 64 m climate: a proposal

**Status: PROPOSAL. Nick has not approved any of it.** Everything sits behind one switch that is off by default.
With the switch off, the whole map comes out exactly as before (tested: `tests/test_climate_proposal.py`).

## How to try it

```bash
VANDIR_SET="climate_proposal.enabled=true" python3 -m sim.planet full     # whole map, about 13 minutes
VANDIR_SET="climate_proposal.enabled=true" python3 -m sim.veg             # the vegetation stage reads the same switch
VANDIR_SET="climate_proposal.enabled=true" python3 -m studies.climate.trial   # climate only, on today's terrain (2 minutes)
python3 -m studies.climate.check [L0.npz [veg.npz]]                       # the station checks below
python3 -m studies.climate.pics BEFORE_L0 BEFORE_VEG AFTER_L0 AFTER_VEG   # the pictures in pics/
```

- All settings are in `config/planet.yaml`, block `climate_proposal`. Its `climate` part is laid over the `climate`
  block; its `veg` part is laid over `config/veg.yaml` (seasons only; no plant threshold is touched).
- Note for the 8 m pass: delete `out/veg/large_64.npz` (the cached wide view for tiles) when switching.

## The measuring stick

Real stations, rounded long-term normals (annual mean / coldest month / warmest month, C; rain, m):

- Funchal, Madeira, 32.6 N: 19.6 / 16.2 / 23.4; 0.6 m
- Ponta Delgada, Azores, 37.8 N: 17.6 / 14.3 / 22.4; 0.95 m
- Lisbon, 38.7 N: 17.4 / 11.6 / 23.6; 0.73 m
- Valladolid, Meseta, 41.6 N, 690 m: about 12.7 / 4.3 / 21.6; 0.43 m. Zaragoza, Ebro, 260 m: 0.32 m. Soria, 1,060 m: 0.57 m
- Brest, Brittany, 48.4 N: 11.7 / 6.8 / 16.8; 1.2 m
- Stornoway, Hebrides, 58.2 N: 8.3 / 4.4 / 12.7
- Bergen, 60.4 N: about 8 / 2 / 15; 2.3 m. Florø, 61.6 N: 7.4 / 2.4 / 13.9
- Laurel forest on Madeira and the Azores: coldest month about 9 to 10 C in the cloud belt
- Treelines: inner Alps 2,100 to 2,300 m, outer Alps 1,800 to 1,900 m, Pyrenees 2,200 to 2,400 m
- Lasting snow: Scotland's near-permanent snow patches at 1,100 to 1,200 m (56.8 N); Ålfotbreen, Norway's wettest glacier,
  holds snow from about 1,100 to 1,200 m; Folgefonna and Jostedalsbreen from 1,400 to 1,600 m

"Before" is today's whole-map run. "After" is a full whole-map rebuild with the switch on, so it includes the knock-on
changes to erosion, rivers and ice.

## Problem 1: straight rain edges

**What was wrong**
- Where the lee was driest, rain sat on a floor set by latitude alone (`floor_share` x the latitude's background rain).
  Over the sea and over flat land the background was latitude alone too.
- So rain lines ran dead straight east to west: the 0.35 m line for 26 km along y 3.3 across East's basin, the 0.40 m
  line for 20 km at y -5.8, the 0.50 m line for 46 km at y -36.6 across West's lee and the sea, the 0.30 m line for 69 km at sea.

**The cure** (`sim/climate.py`)
- The rain belts wander about their latitude: about 0.4 degrees (at most twice that), over about 30 km of world (130 km
  of real country). Real belt edges bend by several degrees over a thousand km. The wander is fixed to world position,
  so a region run sees the same as the whole map.
- The driest a lee can get rises with the height of the ground: 0.8 of the floor per km above 200 m, never lower than
  before. High ground in a dry interior catches showers from other quarters: Zaragoza 0.32 m at 260 m, Valladolid
  0.43 m at 690 m, Soria 0.57 m at 1,060 m; Yakima 0.21 m against Spokane 0.42 m.
- Air crossing land loses a little water: background rain falls by up to 5% where little sea lies upwind.

**Before and after** (longest east-west stretch along which a rain line keeps to one 64 m row)

| Rain line | Before, near land | After, near land | Before, whole map | After, whole map |
|---|---|---|---|---|
| 0.30 m | 10.6 km | 2.0 km | 69.1 km | 6.4 km |
| 0.35 m | 26.4 km | 2.1 km | 37.8 km | 4.5 km |
| 0.40 m | 20.2 km | 1.9 km | 34.5 km | 4.5 km |
| 0.50 m | 7.4 km | 4.0 km | 45.8 km | 4.0 km |
| 1.0 to 2.0 m | 1.5 to 2.3 km | 1.9 to 2.9 km | 3 to 4 km | 3 to 3.4 km |

- A line now wanders like a real one. See `pics/east_rain.jpg` and `pics/whole_rain.jpg`.
- Rain where each dry community leads stays within about 10% of before (tested on today's terrain): shrub-steppe
  0.35 to 0.38 m, semi-desert 0.24 m, maquis 0.27 to 0.29 m, rain-shadow fir and oak 0.49 to 0.48 m.
- East's basin at 600 m now gets 0.42 m against Valladolid's 0.43 m.

## Problem 2: sea-level temperatures ran cool

**What was wrong**
- Sea level followed a straight line, 27 - 0.48 x (latitude - 15). North of 30 N that runs 1 to 2.5 C colder than real
  coasts on the warm side of an ocean, which the brief's warm drift asks for.
- Found while checking: winters on the big islands' coasts were far too cold. The seasonal swing treated an island's lee
  coast as deep inland. South-west's south coast had a coldest month of 12.5 C against Funchal's 16.2 C.

**The cure**
- A table of sea-level means from real coasts (in `config/planet.yaml`): Funchal 19.6 C at 32.6 N, Ponta Delgada 17.6 C,
  A Coruña 14.8 C, Brest 11.7 C, Valentia 10.9 C, Stornoway 8.3 C, Bergen about 8 C. South of 22 N it is the old line.
- An island rule for the seasonal swing (`sim/climate_fine.py`, `island_index`). Where much sea lies within about 15 km
  of world (60 km real), on a land smaller than about 1,500 to 3,000 km2, up to 80% of the continentality is cut from
  the swing. Iceland's lee coast (Akureyri), Tenerife's (Santa Cruz) and eastern Scotland's (Aberdeen) all keep an
  ocean's small swing.
  - East is about 3,400 km2 and is the old continent of the design. It keeps its continental seasons, so its south coast
    stays like Lisbon's and its basin like the Meseta's.
- Coral is unchanged: `sim/reef.py` still reads the old sea temperature, so reefs grow exactly where they did.
- The ice ages keep the air they were tuned on (`ice_keeps_old_temperature`). A warmer present needs a deeper ice-age
  cooling by the same amount (8 C becomes about 9 to 10.5 C north of 46 N, nearer real north-west European figures), so the ice
  reaches where it does now.

**Before and after** (coasts under 60 m within 2 km of the sea, medians: annual / coldest / warmest, C)

| Place | Before | After | Real |
|---|---|---|---|
| North's west coast, 60 to 62 N | 4.9 / -3.0 / 12.0 | 7.6 / 0.7 / 13.7 | Bergen 8 / 2 / 15; Florø 7.4 / 2.4 / 13.9 |
| North, 58 to 60 N | 5.7 / -3.1 / 14.1 | 8.3 / 1.5 / 14.5 | Stornoway 8.3 / 4.4 / 12.7 |
| North's lee coast, 52 to 54 N | 8.6 / -2.7 / 19.6 | 10.4 / 3.5 / 16.9 | Dublin about 10 / 5 / 16 |
| West, 48 to 50 N (New Vanton) | 10.6 / 3.6 / 17.6 | 11.9 / 6.0 / 17.6 | Brest 11.7 / 6.8 / 16.8 |
| East's south coast, 36 to 38 N | 16.4 / 10.4 / 22.2 | 17.8 / 12.0 / 23.4 | Lisbon 17.4 / 11.6 / 23.6 |
| East's basin at 600 m, 41.7 N | 10.6 / 2.5 / 18.4 | 12.3 / 4.2 / 20.1 | Valladolid about 12.7 / 4.3 / 21.6 |
| South-west, 32 to 34 N | 18.3 / 12.5 / 22.9 | 19.5 / 15.4 / 22.6 | Funchal 19.6 / 16.2 / 23.4 |
| South-west's wet north-west, 38 to 40 N | 15.3 / 9.5 / 19.4 | 17.0 / 12.0 / 20.3 | Ponta Delgada 17.6 / 14.3 / 22.4 |

- **South-west's cloud belt** (fog over 0.5, 150 km2, median 544 m): coldest month 6.1 C before, 9.1 C after.
  Madeira's laurel forest: 9 to 10 C. Laurel cloud forest now leads on 121 km2 (was 57).
- **Lasting snow**: 6.9 km2, lowest 410 m, median 900 m before; 1.7 km2, lowest 698 m, median 1,067 m after, all in
  North's wettest corries at 56 to 60 N with 4 to 5 m of rain. None at 60 to 62 N. Scotland's snow patches sit at
  1,100 to 1,200 m and Ålfotbreen's snow from about 1,100 m, so the lowest few cells are still a few hundred metres low.

Share of each part, on today's terrain: the table alone lifts North's coast by 2.5 C a year and the cloud belt's coldest
month from 6.1 to 7.4 C; the island rule takes it to 9.2 C and South-west's south coast's coldest month from 13.5 to 15.4 C.

## Problem 3: no mass-elevation effect

**What was wrong**: a mountain's air was the same at a given height whatever lay around it. Big massifs heat the air over
them, so the inner Alps hold their treeline at 2,100 to 2,300 m against 1,800 to 1,900 m on the outer ranges.

**The cure**: 1.5 C per km of the mean ground height within about 10 km of world (40 km real), sea counted as 0
(`mass_elevation`). About right for the Alps (a few hundred metres of treeline from about 1 km more mean ground).

**Before and after** (climatic treeline, where the warmest month is 10 C, median by latitude band)

| Band | Before, coast | After, coast | Before, inland | After, inland | Real |
|---|---|---|---|---|---|
| 38 to 42 N | 1,588 m | 1,725 m | 2,078 m | 2,364 m | Pyrenees 2,200 to 2,400 m |
| 42 to 46 N | 1,409 m | 1,606 m | 1,922 m | 2,177 m | inner Alps 2,100 to 2,300 m |
| 46 to 50 N | 1,181 m | 1,287 m | 1,728 m | 1,938 m | outer Alps 1,800 to 1,900 m |
| 58 to 62 N | 482 m | 694 m | | | Bergen's warmth puts it near 800 m; wind holds real trees to 400 to 600 m |

- Honest note: the mass term is small on this map. The ranges are narrow, so the mean ground around them is low.
  It warms East's crest by only 0.3 C, North's plateau by 0.5 C and South-west's shield by 0.8 C, worth 40 to 50 m of
  treeline. Most of the rise comes from the sea-level table. The term is kept because it is physically right and
  matters for any broader massif the 8 m pass builds.

## Problem 4: South-west's two lakes in dry country

- Two lakes of about 2 and 4 to 5.5 km2 at 317 m, in the lee. Rain on them: 0.23 m before, 0.25 to 0.27 m after.
- Open water there evaporates about 1.6 m a year. The lakes would lose 0.08 and 0.18 m3/s; their catchments bring about
  0.0001 m3/s (rain this low barely runs off).
- **Neither before nor after can they stay fresh.** A fresh lake would need about 0.8 to 1 m of rain on its catchment.
- The honest form is a closed basin: a salt flat with a shallow seasonal brine pool (Fuente de Piedra in Andalusia,
  Lanzarote's salinas, Lake Assal at the extreme). That gives the checklist its salt lake. They were not moved.

## Problem 5: other unreal things found

1. **Island coasts with continental winters.** Fixed by the island rule (problem 2).
2. **Birch forest-tundra on South-west's summit at 37.6 N** (4 km2 before). Now 2 km2. The summit (about 1,570 m) is now
   8.8 C a year with 0.51 m of rain: Mediterranean mountain pine and cedar, maquis and Canary-type pine.
   The Teide-style summit broom steppe nearly goes (53 to 4 km2 above 1,300 m). Real broom steppe grows above the
   trade-wind inversion, above about 2,000 m; this summit is lower. To keep it, the floor's rise could be capped at
   the inversion's height. Not built; a design question.
3. **East's lowland basin summers stay cool**: warmest month 22.1 C at 150 to 400 m against about 24 to 25 C at Zaragoza
   and Lleida. The inland swing is a little small. Not fixed (it would move every dry community).
4. **Ripples in the rain over the open trade-wind sea**, south of about 25 N: a pattern from the rain model's mountain
   waves. Before and after alike; over sea only. Not fixed.
5. **`sim/veg.py` estimates the share of mountain rain from the old latitude-only background.** With the belts
   wandering, it is a little off. Small; not fixed.

## Knock-on effects of the full rebuild

Rain and temperature feed erosion, rivers and ice, so the whole map moved a little.

**Land and heights** (`studies.planet.atlas`, `numbers.csv`)

| Land | km2 before | km2 after | Highest before | Highest after |
|---|---|---|---|---|
| North | 1,125 | 1,133 | 1,664 m | 1,610 m |
| West | 1,057 | 1,064 | 1,611 m | 1,631 m |
| New Vincentia | 13 | 13 | 405 m | 406 m |
| East | 3,415 | 3,446 | 1,777 m | 1,804 m |
| South-west | 1,231 | 1,238 | 1,859 m | 1,839 m |
| Kostati chain | 116 | 118 | 605 m | 612 m |
| Kostati (big island) | 99 | 101 | 725 m | 737 m |
| South | 623 | 629 | 1,220 m | 1,271 m |
| Outer ring | 142 | 141 | 278 m | 278 m |
| Middle island | 19 | 20 | 109 m | 110 m |
| All | 7,984 | 8,048 (+0.8%) | 1,859 m | 1,839 m |

- 2 to 6% of each land's cells changed between land and sea along the coasts. Median height change on land: 5 to 15 m,
  25 m on North (the ice re-cut its valleys).
- Summits move by tens of metres either way. An earlier draft of the proposal moved East's summit down 68 m; this
  version moves it up 27 m. The model is sensitive to any small change (see the seed comparison).
- **Seed comparison.** Today's settings with only the random seed changed (`run.seed=1`) move the map almost as much:
  - Share of cells flipping between land and sea, seed against proposal: North 4.6% / 4.9%, West 1.5% / 2.0%,
    East 2.3% / 2.6%, South-west 1.5% / 2.0%, South 5.3% / 5.7%.
  - Median height change on land, seed against proposal: North 14 / 25 m, West 6 / 10 m, East 12 / 15 m,
    South-west 1 / 5 m.
  - Summits under the seed: North 1,664 to 1,656 m, West 1,611 to 1,649 m, East 1,777 to 1,761 m.
  - So most coast and summit changes are the model's ordinary sensitivity. What the climate itself adds is on North,
    where the ice re-cut more, and on South-west, where more rain falls on the high lee.
- Ice reached 3,187 km2 (was 3,151); lakes the ice dug: 38.2 km2 (was 35.9). North's lake district regrouped: one lake
  of 14.7 km2 where there were several of 1 to 6.5 km2.
- New Vanton's harbour stays open: 25.5 km2 of sea in its box (was 25.6), median depth 31 m (was 29).

**Rivers** (`studies.planet.river_ladder`)

- Warmer air evaporates more, so runoff falls: North -4%, West -6%, East -5%, South-west -1%, South -1%.
- The ladder keeps its shape. Rivers by width at the mouth, before and after: under 3 m 80 / 84; 3 to 6 m 29 / 24;
  6 to 10 m 15 / 15; 10 to 15 m 10 / 11; 15 to 25 m 16 / 14; 25 to 40 m 9 / 10; 40 to 60 m 10 / 10; 60 to 80 m 1 / 2;
  over 80 m 2 / 2.
- The biggest: East's trunk 98 m to 92 m wide (196 to 172 m3/s); North's two biggest 90 m to 81 m and 69 m to 65 m.

**Vegetation** (`studies.veg.tables`, km2 where a community's share adds up; whole map unless named)

- Warmer and milder:
  - Rain-shadow Douglas fir and oak: 545 to 812 (West 269 to 452). That is Vancouver Island's east side and the Puget lowland.
  - Colchic forest: 52 to 153. East's wet foot now has Batumi's mild winter.
  - Laurel cloud forest: 92 to 159. Atlantic oak, chestnut and laurel: 235 to 335.
- Boreal and alpine ground shrinks on North:
  - Boreal spruce and pine: 117 to 40.
  - Treeline scrub: 113 to 60. Birch forest-tundra: 134 to 88. Fjell tundra: 38 to 15.
  - Pine heath grows: 213 to 317.
  - North now reads more as Bergen's coast and the Cairngorms than as inland Norway.
- **Drier character on East's south coast**:
  - Semi-desert: 56 to 183. Maquis: 232 to 164. Shrub-steppe: 270 to 179. Juniper woodland: 277 to 390.
  - The warmer air evaporates more, so the same 0.25 m of rain at 17 to 18 C reads as Murcia or Almería, not Provence.
    The belt wander adds a little: a low lobe of it sits on that coast.
  - If Nick wants Provence's maquis there, that coast needs more rain (about 0.4 to 0.5 m), which is a design choice.
- South-west: shrub-steppe and summit broom 111 to 6 (see problem 5); maquis 178 to 242; wood pasture 27 to 78.
- The middle island's rain fell from 0.53 to 0.40 m (the belt wander). Malta has 0.55 m.

## Cost

- The climate call takes 1.3 s on the whole map instead of 1.0 s. The whole-map run time is unchanged within noise (12 to 14 minutes here).
- The run files keep the same fields, so storage is the same.

## What is still wrong or doubtful

- Lasting snow: the lowest few cells (about 700 m) are still a few hundred metres below real equivalents.
- Coldest months in North's fjord bottoms (0.7 C) are below Bergen's 2 C. Cold air pooling in hollows does this; real
  inner fjords are that cold, outer coasts are not.
- East's south coast turns semi-desert (see above). East's basin summers are 2 to 3 C cooler than the Ebro's.
- South-west's summit broom zone goes (see problem 5).
- The belt wander is noise fixed to the world, not a physical cause. Its size was chosen to bend lines without moving
  a region's character. A different noise seed would put its lobes elsewhere.
- The island rule's land-size limit (1,500 to 3,000 km2) is set so that East counts as continent. That is a design
  reading of East, not a measurement.

## Files

- `sim/climate.py`: `settings()`, `sea_level_temperature_table`, `mass_elevation`, `surface_temperature`,
  `world_noise_km`, and the new keyword switches of `climate()` (its call signature is unchanged; all new keywords
  default to off).
- `sim/climate_fine.py`: `island_index` and the island rule in `seasons()`, both off unless configured.
- `sim/planet.py`: passes the run's position to the climate; the ice ages keep the old temperature when the proposal is on.
- `sim/veg.py`: `load_cfg` lays the proposal's `veg` settings over `config/veg.yaml` when the switch is on.
- `studies/climate/check.py`, `trial.py`, `pics.py`: the checks, the climate-only trial and the pictures.
- `tests/test_climate_proposal.py`: off changes nothing (pinned against the old code's output); on, each part does what it says.

## Pictures (`pics/`)

Each picture holds before, after (whole map rebuilt) and the change, on one colour scale. For the whole map
(`whole_*`), South-west (`southwest_*`), North (`north_*`) and East (`east_*`):

- `_rain`: rain with rain lines drawn
- `_temp`: annual mean
- `_tw`: warmest month
- `_tc`: coldest month
- `_snow`: days under snow, with snow that outlasts the summer outlined in red
- `_veg`: vegetation, every community's colour blended by its share
