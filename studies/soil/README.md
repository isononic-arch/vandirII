# Soil and surface (brief step 7)

PROPOSAL, 18 December 2026. Nothing here is settled by Nick. Built on the whole-map draft at 64 m; no 8 m tiles existed yet.

- Code: `sim/soil.py` (the stage), `sim/soil_volcanic.py` (age of the volcanic surface), settings in `config/soil.yaml`.
- Run: `python3 -m sim.soil_volcanic` once (3 minutes, cached), then `python3 -m sim.soil` (about 25 s, 3 GB),
  `python3 -m studies.soil.maps` (pictures), `python3 -m studies.soil.checks` (the numbers below).
- Output: `out/soil/soil_64.npz`, `out/soil/*_km2_64.csv`, pictures `out/soil/*.jpg`.
- Tests: `tests/test_soil.py`.

## How it works, in plain English

The surface is what the causes leave, worked out in nature's order.

1. **Rock rots into soil.** Bare rock turns to soil fastest; under a cover of soil the rate falls off (the "soil
   production function", Heimsath et al. 1997, as in the hills of northern California). Warm wet country and weak rock
   go faster: shale, ash and tuff quickly, quartz-poor granite moderately, hard old gneiss slowly.
2. **Erosion strips it.** Faster in high-relief country, on steep slopes and on convex ridges; slow in hollows.
   Where erosion outruns rotting, rock is bare. Hollows and slope feet collect a thicker wash ("colluvium").
   Semi-arid country (about 0.3 m of rain) loses soil fastest, because plants cover little (Langbein and Schumm 1958).
3. **The ice age.** Where ice lay, the old soil and rotten rock were scraped off: today's soil there is only as old as
   the 11,500 years since the ice left. Hard rock was left knobbly and bare (as in north-west Scotland or the Canadian
   Shield); gentle low ground got till; meltwater spread gravel down the valleys; the sea flooded ice-pressed lowlands
   and left marine clay below a raised shoreline.
4. **Water sorts the loose stuff.** River alluvium is gravel, sand or silt by the stream's power; lake margins hold
   clay; wet hollows grow fen peat; cool, wet, gentle ground grows blanket bog; dry closed basins grow salt crust.
5. **Coasts.** Beach sand on gentle low shores, dunes downwind of exposed sandy beaches, mangrove mud on warm
   sheltered flats.
6. **Volcanoes.** Young lava stays bare for thousands of years, longer in dry country; ash mantles the young cones and
   thins outward.

Every material gets a **continuous share** in every pixel. They stack like a real pile: from the top down (young lava,
ash, beach, mangrove, dunes, salt, fen, blanket peat, outwash, alluvium, lake clay, marine clay, loess, till, scree,
blockfield, bare rock, thin soil, then the rotted-rock soils), each takes its share of what is left. So shares always add
to one, and they change only as fast as their causes do.

## The 23 surface materials

| group | materials |
|---|---|
| rock and stone | bare rock, scree (below walls), blockfield (cold plateaus), thin stony soil |
| soil rotted in place | residual soil, red clay (wet tropics), terra rossa (on limestone in warm country) |
| ice-age | glacial till, outwash sand and gravel, marine clay, loess |
| water | alluvial gravel, alluvial sand, alluvial silt, lake clay, fen peat, blanket peat, salt crust |
| coast | beach sand (beach and coral sand), dune sand, mangrove mud |
| volcanic | young lava, volcanic ash |

For every pixel the stage also gives soil depth, regolith depth (all loose and rotten material over hard rock), peat
depth, sand / silt / clay, stones, drainage (free to waterlogged), a pH tendency, a fertility index, a land-capability
class, a share of rock showing, and a cliff likelihood.

## Real figures behind the settings

All from the build session's memory, not checked against a source in `studies/research/`. Treat as approximate.

- Soil production at bare rock 30 to 300 m per million years; it halves for about every 0.35 m of soil (Heimsath et
  al. 1997, 2012). Used: 120 m/Myr at 10 C and 1 m of rain, falling by e per 0.5 m.
- Chemical weathering about doubles per 10 C (White and Blum 1995).
- Quiet mountains wear down 20 to 100 m/Myr, active ranges several hundred (Montgomery and Brandon 2002).
- Blanket bog needs over about 1 m of rain and a cool year (Lindsay 1995): Scotland, Ireland, western Norway.
- Peat depth: blanket 0.5 to 3 m; fen and raised bog 3 to 8 m; tropical peat swamp 3 to 15 m (Borneo, Sumatra).
- Till: under 1 m and patchy on Norway's and north-west Scotland's hard rock; 5 to 30 m on Scottish and Irish lowlands.
- Raised marine shoreline: Oslofjord about 220 m, Maine 70 to 130 m, Scotland 10 to 40 m. Used: 60 m in the ice's
  heart, falling to 0 at its edge (the ice sheets here are small).
- Stream power: under 10 W/m2 gives fine floodplains, over 300 gives coarse confined channels (Nanson and Croke 1992).
- Tropical rotten rock (saprolite) 10 to 50 m deep. Here 5 to 20 m on the southern islands.
- UK practice: arable up to about 11 degrees of slope (Land Capability for Agriculture, Bibby et al. 1982).

## Results on the whole map (64 m)

### Surface materials, km2 (share of the land)

| material | North | West | East | South-west | South | whole map |
|---|---|---|---|---|---|---|
| young lava | 0 | 0 | 0 | 31 (3%) | 0 | 32 |
| volcanic ash | 0 | 0 | 11 | 159 (13%) | 0 | 176 (2%) |
| beach sand | 7 (1%) | 5 | 18 (1%) | 3 | 15 (2%) | 72 (1%) |
| mangrove mud | 0 | 0 | 0 | 0 | 1 | 1 |
| dune sand | 0 | 1 | 2 | 0 | 1 | 8 |
| salt crust | 0 | 0 | 6 | 11 (1%) | 1 | 18 |
| fen peat | 1 | 14 (1%) | 58 (2%) | 5 | 23 (4%) | 102 (1%) |
| blanket peat | 72 (6%) | 3 | 56 (2%) | 9 (1%) | 0 | 140 (2%) |
| alluvium, gravel / sand / silt | 4 / 3 / 16 | 1 / 6 / 26 | 15 / 27 / 232 | 1 / 2 / 15 | 6 / 10 / 37 | 36 / 56 / 340 |
| lake clay | 32 (3%) | 8 (1%) | 20 (1%) | 8 (1%) | 25 (4%) | 99 (1%) |
| marine clay | 30 (3%) | 9 (1%) | 0 | 0 | 0 | 38 |
| outwash | 3 | 6 (1%) | 16 | 0 | 0 | 25 |
| loess | 0 | 0 | 0 | 0 | 0 | 0 |
| glacial till | 192 (17%) | 293 (27%) | 2 | 0 | 0 | 487 (6%) |
| scree | 115 (10%) | 13 (1%) | 29 (1%) | 14 (1%) | 12 (2%) | 186 (2%) |
| blockfield | 48 (4%) | 0 | 0 | 0 | 0 | 48 (1%) |
| bare rock | 389 (34%) | 140 (13%) | 322 (9%) | 202 (16%) | 19 (3%) | 1,073 (13%) |
| thin stony soil | 64 (6%) | 44 (4%) | 140 (4%) | 76 (6%) | 5 (1%) | 330 (4%) |
| red clay | 0 | 0 | 0 | 0 | 187 (30%) | 270 (3%) |
| terra rossa | 0 | 1 | 204 (6%) | 14 (1%) | 220 (35%) | 584 (7%) |
| residual soil | 177 (15%) | 500 (47%) | 2,336 (67%) | 678 (55%) | 62 (10%) | 3,870 (48%) |

### Land capability, km2

| land | land km2 | arable prime | good | fair | pasture | rough grazing | forest land | wetland | barren | water |
|---|---|---|---|---|---|---|---|---|---|---|
| North | 1,153 | 0 | 36 | 83 | 183 | 218 | 115 | 4 | 478 | 37 |
| West | 1,071 | 12 | 96 | 375 | 278 | 27 | 160 | 17 | 96 | 12 |
| East | 3,497 | 193 | 427 | 1,017 | 732 | 369 | 270 | 56 | 391 | 43 |
| South-west | 1,231 | 32 | 97 | 127 | 139 | 455 | 152 | 6 | 206 | 17 |
| South | 625 | 23 | 19 | 143 | 224 | 3 | 120 | 27 | 36 | 30 |
| Kostati chain + big island | 231 | 17 | 19 | 47 | 67 | 0 | 63 | 2 | 11 | 4 |
| outer ring | 152 | 20 | 12 | 67 | 26 | 5 | 9 | 3 | 11 | 0 |
| whole map | 7,991 | 297 | 707 | 1,870 | 1,656 | 1,079 | 895 | 115 | 1,228 | 145 |

Capability is the worst of: warmth, too dry, too wet (cool country), slope, soil depth, stones, pH, fertility,
drainage; then bog, wetland and bare ground override. Slopes are read at 64 m, which is gentler than the ground will
be at 8 m, so arable land is overstated a little on hills.

### West's farmland, honestly (measured on the map)

| area | land | arable (prime / good / fair) | pasture | forest land | rain | what holds it back |
|---|---|---|---|---|---|---|
| wet lowland south of the harbour (x -84 to -70, y -27 to -16) | 154 km2 | 52 km2 (3 / 8 / 41) | 34 | 34 | 1.6 m | too wet for grain in a cool climate; slopes |
| dry inner-sea lowland (x -65 to -50, y -36 to -20) | 208 km2 | 184 km2 (1 / 24 / 160) | 20 | 1 | 0.49 m | stony till (ice reached it); rain just enough for dry grain |
| all of West | 1,071 km2 | 482 km2 (12 / 95 / 375) | 277 | 160 | 0.77 m | |

- The breadbasket is the **dry inner-sea lowland**: about 185 km2 of farmable ground, nearly all of it. It is till
  plain (the ice reached it in the estimate), so it reads "fair" for stones, like the Puget lowland or Nova Scotia's
  better valleys; rain of about 0.5 m suits dryland wheat and barley, as in eastern Washington's wetter edge.
- The **wet lowland by the city** is grass country: a third arable, the rest pasture, wood and fen. That is Brittany's
  west tip, Ireland's west or Nova Scotia's south shore, not a grain belt.
- There is **no loess** on West: the ice was too small to feed one. The Palouse's deep silt is not reachable honestly.
- Cities like New Vanton were fed across water as much as from their hinterland (Boston, Halifax). The grain land is
  across the hills, about 15 to 25 km east, by the inner-sea shore.

## Realism checks (measured on the map; real figures from memory)

| check | Vandir | real places |
|---|---|---|
| Ground above 500 m steeper than 30 degrees (244 km2) | 72% rock, scree, blockfield or lava, 7% thin stony soil; median soil 0.01 m; the old flaw (loose sediment on steep high slopes) is gone: loose deposits average 4% of it | Alps, western Norway: walls of rock and scree |
| Cold high ground over 1,000 m and under 6 C | soil median 0.16 m, 74% rock, scree or blockfield | Norway's fjell, the Cairngorm plateau: blockfield and thin soils |
| North | 34% bare rock, 10% scree, 4% blockfield, 17% till, 6% blanket peat; soil median 0.31 m; 41% barren, 10% arable | western Norway: about 3% farmed, most of it bare or thin; the Highlands: about 20% peat, wide rough grazing |
| West | 47% rotted-rock soil, 27% till, 13% bare rock; soil median 0.85 m; 45% arable | Brittany about 60% farmed; Nova Scotia about 5%; Vancouver Island about 2%. West sits between, nearer Brittany: **probably too much arable** for its wet half |
| East | 67% rotted-rock soil, 7% alluvial silt, 6% terra rossa, 9% bare rock; soil median 1.2 m; 47% arable | the Alpine foreland and the Spanish Meseta 40 to 60% farmed |
| South-west | 13% ash, 3% young lava, 16% bare rock; rough grazing 37%, arable 21% | Gran Canaria and Madeira: under 10% farmed, much of it terraced; Lanzarote's 1730s lava about 200 km2 of a 846 km2 island |
| South | 30% red clay, 35% terra rossa, fen peat 4%, regolith median 7 m | Caribbean and Indonesian islands: red clays, limestone soils, peat swamps on Borneo's coasts |
| Bare young lava | 32 km2 | interest plan wants 20 to 40 km2 (Timanfaya, Eldhraun) |

## What is weak

- **Ice cover is the lead's estimate** (all of North, West north of about 46.5 N with a wandering edge, East above
  about 900 m). Till, outwash, marine clay and the knobbly bare rock all follow it. Replace with `ice_max` when the ice
  step saves it (pass it in the input dict; no code change).
- **64 m hides small things.** Beaches, scree cones, outwash terraces, dunes and mangrove are thinner than a pixel. Their
  areas here are floors: outwash 25 km2, dunes 8 km2, mangrove 1 km2 are surely too small.
- **Slope at 64 m** is gentler than at 8 m. Bare rock on mid-mountains (East 600 to 1,000 m: about 55% rock and scree)
  is probably too high, while arable on hills is probably too high.
- **Smoothness.** No straight lines in the pictures except rock contacts and the coast. Measured: 4.5% of neighbouring
  pixels on the same rock differ by more than half their mix, almost all ridge-to-hollow changes over one 64 m pixel.
- **Mangrove** waits on the coast module (tides, wave exposure); the wind-only exposure used here is crude.
- **Salt crust** marks dry lake margins, but closed basins are not traced.
- **Loess** comes only from outwash, which is small; none forms.
- Lake floors are given lake clay or salt crust; the sea bed is not classed.

## What needs the 8 m terrain

- Real slopes and hollows (scree cones, colluvial fans, knock-and-lochan, cliffs as bands, not shares).
- Outwash terraces and kame terraces in valleys; drumlins in the till plains.
- Beaches, spits, dunes and mangrove fringes from the coast module.
- Fans at the mountain foot in dry country (South-west's shield foot, East's basalt mesa).
- `sim/soil.py` runs unchanged on an 8 m tile: same keys, `dx = 8`. Give it a few km of margin: relief is read
  over 5 km and the wind sums over 15 km.

## For the vegetation stage

Read `out/soil/soil_64.npz` (or an 8 m tile file later). All rasters share the L0 grid (`dx`, `x0`, `z0`).

| key | type | meaning |
|---|---|---|
| `shares` | uint8 (23, rows, cols) | share of each material, 0 to 250 (divide by 250); names in `class_names` |
| `dominant` | uint8 | largest share; 255 on the sea |
| `soil_m` | float32 | soil depth averaged over the pixel, m (rooting depth) |
| `regolith_m` | float32 | loose and rotten material over hard rock, m |
| `peat_m` | float32 | peat depth averaged over the pixel, m |
| `sand`, `silt`, `clay` | uint8 | per cent of the fine earth |
| `stony` | uint8 | stones, per cent |
| `drainage` | uint8 | 0 free-draining to 100 waterlogged; `drainage_class` 0 excessive to 5 very poor |
| `ph` | float32 | pH tendency of the topsoil |
| `fertility` | uint8 | 0 to 100 |
| `capability` | uint8 | index into `capability_names` (0 water) |
| `arable` | uint8 | continuous arable suitability 0 to 100 |
| `outcrop` | uint8 | per cent of the pixel where rock or lava shows |
| `cliff` | uint8 | 0 to 100, a rock wall or cliffed shore |
| `ice` | uint8 | the ice-age cover used, 0 to 100 |

One point: `sim.soil.point(x_km, y_km)` returns the surface mix, depths, texture, drainage, pH, fertility, capability
and rock showing, for the drop report.

## Rock sets the colour

`outcrop` and `cliff` say where stone shows; the rock unit under it sets the colour for the block stage: white chalk,
red-gold sandstone, black basalt, pink granite, grey-pink gneiss, pale tuff, near-black young lava.
