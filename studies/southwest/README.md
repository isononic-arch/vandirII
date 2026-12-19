# South-west and South at 8 m (iteration 8) — PROPOSAL

Side session, branch `claude/m3-southwest`, started 19 December 2026. Everything here is a proposal for Nick.
The 64 m whole map is unchanged (fingerprint SAME); new work lives in new modules that read and write tile files.

## Commands

```bash
python3 -m sim.region west -76,-60,26,40 sw_dryflank      # the 8 m pass as merged (33 min, 4.2 GB)
python3 -m sim.dryflank out/region/L1_sw_dryflank.npz     # salt lakes, lava ages, fans (about 4 min) -> L1_sw_dryflank_dry.npz
python3 -m sim.tile_chain out/region/L1_sw_dryflank_dry.npz   # soil and plants on the finished ground (5.5 min, 2.6 GB)
python3 -m studies.southwest.report sw_dryflank           # numbers against the yardsticks
python3 -m sim.region west -70,-56,91,105 s_spine         # South (45 min, 4.1 GB)
python3 -m sim.pinnacles out/region/L1_s_spine.npz        # pinnacle karst (20 s)
python3 -m studies.southwest.south s_spine                # South's pictures and numbers
python3 -m studies.southwest.real                         # fetch the real yardsticks (terrarium tiles)
```

Settings: `config/southwest.yaml` (8 m only). Tiles: `tiles` there. The one hook into existing code: `sim/tile_chain.py`
passes a tile's `vol_age` (lava age, Myr) to the soil stage when the tile has one.

## Why these tiles

- `sw_dryflank` (x -76..-60, y 26..40) holds the item homes of `studies/layout/interest_plan.md` for South-west's
  dry side in one box: both salt lakes (1.24, 2.79), the shield foot and its fans (2.80), the young field's vent
  (1.26), the tuff (2.58) and oasis (2.81) spots, and the fog coast (1.25).
- `s_spine` (x -70..-56, y 91..105) runs from the limestone spine (pinnacle home 2.41 at -66, 104) down through
  the lowland (1.23) to the swamp shore (1.02).

## Yardsticks (real elevation, terrarium tiles at 8 m; native cell size measured)

| Place | Kind | Surface age ka | Rain m | Native m | Slope med | Gully km/km2 | Cut share | Rough m |
|---|---|---|---|---|---|---|---|---|
| Kiholo (Hualalai 1801, Mauna Loa 1859), Hawaii | lava | 0.2 | 0.3 | 16 | 3.8 | 0.31 | 0.009 | 0.41 |
| Ka'u Desert, Kilauea | lava | 0.5 | 0.9 | 26 | 2.4 | 0.49 | 0.016 | 0.43 |
| Timanfaya, Lanzarote | lava | 0.29 | 0.15 | 31 | 3.3 | 0.65 | 0.025 | 0.53 |
| Fuencaliente, La Palma | lava | 5 | 0.3 | 16 | 17.7 | 0.29 | 0.008 | 0.73 |
| Fernandina, Galapagos | lava | 1 | 0.3 | 38 | 14.9 | 3.03 | 0.042 | 1.61 |
| Reunion's dry west | lava | 100 | 0.6 | 38 | 10.4 | 2.76 | 0.111 | 1.19 |
| Kohala's dry west flank | lava | 300 | 0.3 | 56 | 8.1 | 3.74 | 0.147 | 1.61 |
| Tenerife's dry south | fan | 1,000 | 0.15 | 16 | 8.1 | 0.62 | 0.018 | 0.58 |
| Famara, Lanzarote | lava | 10,000 | 0.2 | 38 | 10.3 | 1.12 | 0.031 | 0.88 |
| Death Valley, west side | fan | | 0.05 | 62 | 3.5 | 1.26 | 0.083 | 0.55 |
| Mulu, Sarawak | karst | | 5.0 | 46 | 21.6 | 5.14 | 0.246 | 5.67 |
| Bemaraha, Madagascar | karst | | 1.0 | 26 | 6.3 | 3.89 | 0.179 | 0.77 |
| North Seram | karst | | 3.0 | 39 | 8.4 | 4.37 | 0.228 | 1.11 |

Measures (`studies/southwest/measure.py`): gully density counts channels draining 0.005 km2 or more whose bed lies
2 m or more below the ground closed over 120 m; cut share is the land so far below; roughness is the height left after
a 40 m low-pass. Our 8 m ground is smoothed (Gaussian 10 m) before it is measured, so it is seen as a 25 m model sees it.
Ages and rain are rounded from memory of the published maps and normals. Fan gradients measured here: Death Valley's
Panamint fans 3.4 to 7.1 degrees (median 4.9); Tenerife's dry south below 500 m, median 6.1.

## What the 8 m pass gives on dry volcanic ground, and South-west's own setting

With West's settings (`region.relief.k_factor` 10) the dry flank came out cut by about 0.5 km of gully per km2 and 1 %
of land on ground of EVERY age, 2 ka to 800 ka: no age ladder, at the bottom of the real dry range. Erosion per unit of
runoff is highest in semi-arid country (sediment yield peaks near 0.3 m of rain: Langbein and Schumm 1958), which a
stream-power kernel tuned in 2 m of rain misses. South-west's own setting (`region_set` in config/southwest.yaml,
applied by `python3 -m sim.dryflank region NAME` without changing sim/region.py): k_factor 30. Same tile, summit and land
area unchanged (1,456 m, 412.5 km2).

Measured as a 25 m model sees it (k_factor 30, after the lava-age step), against the yardsticks above:

| Surface | km2 | Gully km/km2 | Cut share | Rough m | Slope med | Real |
|---|---|---|---|---|---|---|
| fresh flows < 2 ka | 48.7 | 1.01 | 0.028 | 0.39 | 5.2 | 0.29 to 0.65; 0.8 to 2.5 %; 0.41 to 0.73 (Kiholo, Ka'u, Timanfaya, Fuencaliente) |
| scoria cones (28 rows) | 8.0 | 1.64 | 0.179 | 2.56 | 26.2 | Timanfaya's cones: flanks 25 to 33 degrees |
| lichen 2 to 20 ka | 43.1 | 0.49 | 0.015 | 0.33 | 4.9 | |
| patchy soil 20 to 150 ka | 148.4 | 0.76 | 0.022 | 0.38 | 7.3 | Reunion west 100 ka (wet uplands): 2.76 |
| soiled 150 ka to 1 Ma | 154.3 | 1.01 | 0.034 | 0.52 | 7.8 | Tenerife south 0.62, Famara 1.12; Kohala (wet uplands) 3.74 |
| before, k_factor 10, all ages | | 0.5 to 0.6 | 0.011 | 0.2 | 4 to 8 | |

Fresh flows still read about 1.6 times as cut as Timanfaya: of their 'gully' cells about 40 % lie on flow margins (real
steps that the real 16 to 31 m models blur more than our 10 m smoothing does), 38 % where the shore or a valley over 50 km2
keeps its 8 m cut, and 30 % in levee channels and rubble.

Fans (k_factor 30): gradient median 6.3 degrees (p10 4.4, p90 13.8) against Death Valley's 3.4 to 7.1 (median 4.9) and
Tenerife's south 6.1; small, 2 km2 in all, because the ravines that reach the shield foot drain 0.3 to 7 km2.

Plants on the finished tile (tile chain, k_factor 30): maquis 59 km2, volcanic barren 49, fog-desert coast 37, semi-desert
scrub 31, salt flat 13, tree heath 11, Canary pine 10, open water 3.3. The fog (cold current) reaches 4.2 km inland (p95,
fog over 0.3) and up to 375 m: at the map's 1:4.2 that stands for about 18 km of real coast, like Baja's Pacific fog desert.

## Salt lakes: the water balance (sim/saltlake.py)

| | Big lake (-67.4, 34.5) | Small lake (-65.8, 32.3) |
|---|---|---|
| 64 m lake (held to spill) | 3.18 km2 at 316.6 m | 2.20 km2 at 316.8 m |
| Catchment | 95 km2, up to 1,794 m, rain 0.35 m, runoff 0.029 m | 12.7 km2, up to 636 m, runoff 0.004 m |
| Inflow | 2.79 million m3 a year | 0.04 million m3 a year |
| Evaporation (17.8 C, brine) | 1.27 m, rain on the lake 0.25 m | 1.26 m |
| Today's lake | 3.08 km2 at 304.9 m, 29 m deep, 11.7 m below spill | playa: hollow filled flat, a 0.04 km2 brine pool |
| Lake / catchment | 0.032 | 0.003 |
| Old shorelines | 308.8, 312.7, 316.6 m (spill) | 309.9, 313.3, 316.8 m |
| Lunette (wind from N, south shore) | crest about 7 m | crest about 7 m |

Real lake/catchment ratios: Mono Lake about 0.09 and Fuente de Piedra about 0.09 (both fed by wetter uplands or
a wet season), Lake Enriquillo about 0.09, Lake Lucero's playa about 0.002. The big lake sits between a perennial lake
and a playa, as 0.25 m of rain should give; the small one is a playa. The checklist's "5.5 and 2.4 km2" are from an
older map: today's 64 m lakes are 3.2 and 2.2 km2.

Known: the 64 m map labels 13.8 km2 of South-west's land `sea_floor` (Nick's held flaw); 6.2 km2 of it lies in this
tile, mostly the lake beds and shores near 318 m. Treated as lake mud there, which is what such ground would be.

## Lava ages (sim/lava_age.py) — RULE PROPOSED, the map has one age per volcano

Each volcano's flows span its own age down to 15 % of it; volcanoes younger than 0.1 Myr form the active field
and run on to historic flows (0.3 ka). Flows start high on their pile, run down the ground (pit-filled, with noise so
they wander), widen where the ground flattens, end in lobes; a'a above 5 degrees, pahoehoe below. 12 % of the active
field's flows start at a scoria cone (Wood 1980 proportions). Forms soften and roughness fades with age and rain; the 8
m pass's gullies are kept in proportion 1 - exp(-age / tau), tau = 30 ka / rain (m).

## Springs and oases (sim/springs.py, checklist 2.81)

Rain soaks into lava younger than 150 ka (15 % of it), runs down under the lava and comes up where the lava meets
tighter, older ground. On the tile (k_factor 30): 7.5 million m3 a year of recharge, 3.5 million coming up in springs,
10 oases of 1.3 to 11 L/s, 0.3 to 2 ha of palms and wet ground each (Vega de Rio Palmas on Fuerteventura, the palm
barrancos of Gran Canaria). The springs nearest the big lake add about 5 % to its inflow; the lake balance leaves
them out. The interest plan's idea that the wet north-west's rain reaches the dry flank under the shield is not used:
groundwater does not cross the summit divide, so only the dry side's own rain feeds these springs.

## South (sim/pinnacles.py, checklist 2.41 by Nick's substitute)

Two joint sets (strike 35 and 110 degrees, 28 to 60 m apart, wandering lines from stretched noise) widened into
grikes; blocks sharpened toward their middle; dolines 40 to 150 m. Only on limestone in 0.6 to 1.1 m of rain or more,
above 18 to 21 C, and 60 to 150 m or more above the lowest ground within 1.5 km (bare, drained rock: low karst near
the water table is soil-covered cockpit or swamp). On the tile: 36 km2 of 122 km2 of limestone, grikes 11 m deep on
average (Bemaraha's Petit Tsingy 10 to 30 m, Grand Tsingy to 70 m; Mulu's pinnacles to 45 m). Real elevation models of
Mulu, Bemaraha and Seram (26 to 46 m native, partly radar canopy tops) cannot show pinnacles at all, so they are judged
on published sizes; at 8 m the grikes are one cell wide, and the karst strength is the mask for 1 m stamps later.

South's plants (tile chain, shared settings): tropical rainforest 99 km2, cloud forest 10, swamp forest 8, reed marsh
1.4, mangrove 0.08. Two flaws of the shared plant model, the same with and without the karst: 1.5 km2 where no
community fits (hot, 0.95 m of rain, steep karst) and near-circular patches 3 to 4 km across (pine rockland about
-66, 98; tropical seasonal forest about -62.5, 101).

## Second round (after the lead's reviews, on the fourth cut of the 8 m pass)

- Tile: `python3 -m sim.dryflank region sw_dryflank` (k_factor 30; the fourth cut's gentle-ground fade narrowed to
  1.5-3 degrees, because the 5 to 8 degree shield flank is hillside, not lowland; consequent-ravine seeds cut into the
  refine state). Then `python3 -m sim.dryflank out/region/L1_sw_dryflank.npz`, `python3 -m sim.springs ...`,
  `python3 -m studies.southwest.report sw_dryflank`, `python3 -m studies.southwest.closeups sw_dryflank` (the 5 km set).
- Seeds alone do not survive: in 0.25 m of rain the kernel rounds them off (0.65 -> 0.69 ravines per km). The ravines are
  drawn after the pass on ground of 150 ka and older: streamlines down the 400 m-smoothed dip 650 m apart and a rill net
  220 m apart, V-cut deepening with length drained and with sqrt(age / 800 ka) (`lava_age.ravines` in the config).
- Ravines across the dip (3 km transects), ours as a 25 m model sees it: lichen 0.52 per km, patchy 0.75, soiled
  1.02 (87 % of transects cross two or more, median 13 m, p90 42 m). Real dry flanks 1.0 to 1.25 per km, 95 to 100 %,
  median 18 to 52 m (1 to 10 Ma, so 1.3 to 12 times older); Kohala at 300 ka 12 m.
- Cones: 21 on two fissures (Wood 1980 shapes, 120 to 1,000 m wide, overlap at most a third, 40 % breached).
- Flows: one body each (islands dropped); the active field's piles show only as flows; a'a and pahoehoe per flow
  (a'a: rubble, channel and levees; pahoehoe: tumuli and lava-tube collapse pits); block-writer classes 1, 2 and 7.
- Lake (fourth-cut ground): 2.75 km2 at 310.1 m, 33 m deep; salt crust only under 0.8 degrees; lunette south only;
  benches on 1 to 18 degree shores with gaps. Fans: median 5.5 degrees (4.6 to 7.5).
- South: spine against Mulu and the Tramuntana (dissection matches, median slope 6 to 10 degrees steep); pinnacle-field
  class with spire height and spacing; `stamp_1m` and a 200 m picture at 1 m; plant proposals in
  config/proposals/south_plants.yaml (off unless VANDIR_FINE_OVER names the file).

## Third round (after the lead's pass of 19 December, 15:20)

- The old flank is built from flows: shield flows are long narrow tongues from the vents (220 m wide, about 7 km, 6 m
  thick), the rest of each pile is older flow strips and lobes (no painted background), forms soften slowly
  (4 m x age^0.3), and gullies follow lateral flow margins (sim/lava_age.py `margin_gullies`). The drawn streamline
  ravines (`lava_age.ravines`) and the pre-relief seeds are kept in the code, switched off.
- Yardsticks for this age: Mauna Kea's dry west 1.13 ravines per km, median 9 m, p90 17; Haleakala's dry south-west
  2.1, 10, 27; Kohala's west 2.46, 12, 30. Ours, 150 ka-1 Ma: 2.07, 9.8, 32; 20-150 ka: 1.55; 2-20 ka: 0.88.
- Fissure rows: en-echelon segments with ramparts, main cones stretched along them, spatter cones, breached cones
  feeding flows (`lava_age.cones`).
- Lake: old shorelines on one level (the spill) on the big lake, two on the playa, risers 1.6 m; one smooth lunette.
- Pinnacles: straight joint sets on the map's own azimuths (planet.yaml rock.joints, 28 and -58 degrees).
- South's lowland karst is cockpit and doline ground, not a mogote belt, by design.
- `coast_from_64` (sim/tile_chain.py) stays off; when switched on for a trial it acts only on lands with no 8 m coast pass
  of their own (config/proposals/south_plants.yaml lists them), never on West.

## Fourth round (after the lead's pass of 19 December, 17:35 and 18:05)

- Flank: shield flows now 450 m wide (was 220), 5 m thick, no toe lobes, margins wandering only over 1.5 km, paths bent
  by 3 m of noise over 2 km, levee and channel pairs down 85 % of each a'a flow; old flows keep 50 % of their relief at
  1 Ma (`lava_age.form_fade`); older strips 500 m wide in 8 km lobes; margin gullies only on margins over 1.5 km long.
  Measured on old ground (150 ka-1 Ma), ours blurred to the real model's cell (31 m, as `studies.southwest.south.blur_to`),
  beside Haleakala's dry south-west flank (31 m), Mauna Kea's west (46 m) and Kohala's west (56 m), all terrarium:
  grain spread about the dip 30.2 degrees (Haleakala 31.0, Kohala 26.4, Mauna Kea 43.1); short-wave relief (sd of
  the ground less a 75 m smooth) 4.0 m (Haleakala 4.1, Kohala 4.6, Mauna Kea 1.9); closed bumps 9.4 per km2 (Haleakala
  33, Mauna Kea 14, Kohala 31: the real counts include cinder cones and data noise, so fewer is not a fault). Ravines on
  3 km transects: 1.72 per km, median 10.5 m, p90 36 m (Mauna Kea 1.13/9/17, Haleakala 2.1/10/27, Kohala 2.46/12/30);
  by age 0.56 per km (fresh), 0.64 (2-20 ka), 1.31 (20-150 ka), 1.72 (150 ka-1 Ma). out/southwest/flank_r4.json.
  Piles younger than 0.5 Ma show only as their own flows (`background_min_myr`): the 100 ka pile's painted footprint
  was the round patches on the flank.
- Cones: most small (median 260 m across), one or two large per pile (700 to 1,000 m), H = 0.18 W, crater 0.4 W and
  0.45 H deep; mottled red-brown to black; a black ash apron downwind (1.5 m at the foot, 600 m reach, weathering
  over 15 ka; Timanfaya's lapilli at La Geria, Sunset Crater); spatter ramparts broken into chains of mounds and
  painted black-brown, not red.
- Lake: the two straight lines north-east of the lake were a 10 m ridge and slot the 8 m pass left along the 64 m
  playa's held edge (present from the refine step). The old lake bed below the high stand is now draped and smoothed
  (`saltlake.drape_m` 40 m: lake clay and wave planing, as the floors of Lake Lahontan and Lake Chewaucan). The
  lunette is a grassed clay and sand dune with a soft edge (8 m at most); the pale colour is on the dry old bed between
  today's shore and the high stand. Benches measured on real ground: Lake Abert's west shore, USGS 3DEP 1/3 arc-second
  (about 10 m, 9.9 m in UTM 10N), shore-normal profiles (`studies.southwest.strandlines`): benches 40 to 60 m wide,
  risers 2 to 11 m (median 5), sparse and broken, at a few levels. Ours: one wet-spell level and the spill level,
  risers 2 m.
- Fans: this land has small fans. Of 16, the largest is 2.7 km2 from a 9.4 km2 catchment (Bull's fan-area rule,
  Af = c Ad^0.9, gives c = 0.36, inside Death Valley's and Fresno County's 0.1 to 2.1); most are 0.05 to 0.35 km2
  because their ravines end on the coast or in a valley floor, not at a mountain front. No more work on fans.
- Pinnacles (`pinnacles.stamp_1m`): one dominant set of long straight joints on the map's first azimuth (28 degrees),
  dense in places and sparse in others; a weaker cross set 70 degrees off whose joints start and stop; corridors from
  1 m slots to 15 m forested canyons; knife-edged blades broken into spires 8 to 30 m long whose tops differ by up to
  18 m; walls fluted at 2.6 m.

- South's spine like for like (`studies.southwest.south.like_for_like`, out/southwest/south_like_for_like.json): ours
  blurred to each yardstick's native cell (`blur_to`: a box mean over the cell, sampled on that grid, bilinear back
  to 8 m, as the terrarium tiles reach us), land over 150 m; yardsticks over the same rule on their 10 km boxes.
  | ground | median slope | p90 | gully km/km2 | cut share |
  | ours, West's settings, 8 m | 36.2 | 51.2 | 4.2 | 0.35 |
  | ours, West's settings, at 46 m | 31.9 | 47.7 | 4.0 | 0.26 |
  | ours, South's k_factor 4 (trial 2), 8 m | 31.4 | 47.8 | 4.1 | 0.28 |
  | ours, k_factor 4, at 46 m | 28.4 | 45.5 | 3.8 | 0.21 |
  | Mulu above 219 m (46 m native) | 27.2 | 47.2 | 5.1 | 0.24 |
  | Tramuntana above 150 m (21 m native) | 20.7 | 37.2 | 2.0 | 0.06 |
  | Cockpit Country above 242 m (46 m native) | 20.6 | 33.9 | 5.8 | 0.44 |
  With k_factor 4 the spine matches Mulu's uplands at Mulu's own cell size (the 64 m map's spine is 27.7 median).
  No 10 m elevation exists for a wet-tropics karst we can reach (Mulu, Bemaraha, Seram, Cockpit Country are 26 to 46 m
  on terrarium), so the 8 m detail is unverifiable; it is judged by the 46 m match and by the isometric views.
- Isometric views (COMMON.md PICTURES, `studies.southwest.iso_views`): wide 5 km and close 1.2 km, ours beside the same
  view of a real place: the flank beside Haleakala, the cones beside Timanfaya, the lake (with water, drained, x3)
  beside Fuente de Piedra, South's spine beside Mulu.

## Fifth round (after the lead's review of 19 December, 19:05)

- Flank: the drawn margin gullies (which ended mid-slope and turned at right angles where strips met) and the shield
  flows' levee pairs ("tram tracks") are off. Gullies now come from the drainage itself (`sim/gullies.py`): water is
  routed over the ground with flow split among all lower neighbours by slope^4 (Freeman 1991), so every gully starts
  at a head and runs on until it joins another or reaches the sea, with no grid-aligned runs. A first try with D8
  routing gave straight runs with 45 and 90 degree jogs and was dropped. Depth grows with area drained and age.
  Targets, 1 km transects across the dip (terrarium): Haleakala's dry south-west flank 152 m apart, median 3.7 m,
  p90 12.6, 4.9 per km; Kohala's west 148 m, 3.5, 16.5, 4.9; Mauna Kea's west 224 m, 3.4, 9.7, 2.7. Ours on
  150 ka-1 Ma ground (blurred to 31 m): 204 m, 3.5 m, 18.6, 3.4 per km; grain spread about the dip 21 degrees
  (Haleakala 31, Kohala 26); by age 1.28 per km (fresh), 1.49 (2-20 ka), 2.37 (20-150 ka), 3.4 (old). Old flow edges
  keep a quarter of their relief. Lake now 2.1 m deep on average, 2.5 m at most.
- Cones: in twos and threes along each fissure segment, touching (each next one 0.75 to 1.0 of a width along),
  stretched only 1.1 to 1.4 times, none over 60 m high (width up to 330 m). The wiggly raised lines on the young dome
  were young lava channels' levees; Timanfaya shows none at 31 m, so they are off. For the 64 m map (Nick's list):
  Timanfaya-sized cones (Montana Rajada, Caldera Blanca: 100 to 200 m high, 1 to 1.2 km across) and the cone clusters
  they make would be built there, on the young field's fissure line, not at 8 m.
- Salt lake: the bed is filled with sediment to 2 m below the mean level (`saltlake.fill_depth_m`; Fuente de Piedra
  under 2 m deep, Lake Abert 3 to 5 m), over a 150 m shelf; the mean depth was 15.6 m and the deepest 33.7 m, now 2.5 m.
  The straight north-east shore was the 64 m lake's held edge; it is smoothed with the shore before the fill.
- Pinnacles: no flat tops (every block rises from its walls to a ridge or a point), the long set bends by 10 to 20
  degrees over about 100 m and its joints die out after 60 to 200 m, spacing from a wide spread, rubble on the floors.
- South's spine with the lead's rock fabric (sim/fabric.py, walls only; 230 s, 4 GB): walls gain blocky faces at
  1.2 km (s_spine_sc_fabric_iso_spine.jpg), but the spine stays a river-cut ridge at 5 km. Mulu's massif is bounded
  by cliffs hundreds of metres high above flat valley floors: a 64 m shape (a plateau with escarpments), for Nick's list.

- Lava-lobe grain (`sim/lobes.py`, the lead's method of 19:12; PROPOSAL, OFF by default, `lobes.enabled`): the old
  flank's top metres laid as about 6,300 lobes (30 to 150 m wide, 2 to 6 m thick, levees and a channel) that walk down
  the ground as it stands with continuous direction (no grid lines; a first try with the 8-direction walker gave
  grid-straight streaks), steered by earlier lobes, long-wave part removed, softened by age; then `sim/gullies.py`
  cuts the lows (instead of a kernel run: COMMON.md keeps us off kernel internals). 24 s. At 1.2 km, blurred to 31 m
  (`measure.grain_lengths`, `measure.ravines` on 1 km transects): relief across the grain 2.94 m (Haleakala 2.74,
  Kohala 3.06, Mauna Kea 1.60); gullies 144 m apart (152, 148, 224), 5.2 per km (4.86, 4.92, 2.74), median 4.8 m
  (3.7, 3.5, 3.4), p90 13.6 (12.6, 16.5, 9.7); grain length along / across 96 / 40 m, ratio 2.4 (Haleakala 1.6,
  Kohala 1.9: ours a little too elongated). Drainage lines cut at least 1 m: 81 % (Haleakala 48, Kohala 69); cut all
  the way to the sea: 7 % (3, 8: real lines are broken too). Picture: sw_dryflank_iso_flank_lobes.jpg.

- Round 6 (lead's review of round 5): gullies are carved along ONE path each (`gullies.single_path`): split-flow
  routing still finds where water goes and where heads are, then each gully walks from its head down the fall line
  until it meets one already laid, the sea or a lake, so they run side by side and join only downslope (no braids).
  Where the 8 m pass already cut a ravine only the depth beyond it is added. On old ground with the lobe grain, blurred
  to 31 m: gullies 164 m apart (Haleakala 152), median 3.8 m (3.7), p90 12.0 m (12.6), 4.5 per km (4.9); relief
  across the grain 2.4 m (2.7). 5 min for the tile. Spatter cones and ramparts keep off lake and playa edges too; the
  pinnacle stamp splits blocks too broad for their joints with a finer set (no lone pyramid).
- Lobes ON for South-west's old shield ground (lead, 20:18 and 20:33; PROPOSAL, 8 m only), with the lead's two trims:
  lobes 700 m long (were 1,200) and the gully head depth 4.0 m (was 4.5). Blurred to 31 m: grain along / across 92 /
  48 m, ratio 1.92 (Haleakala 1.6, Kohala 1.9); relief across the grain 2.4 m (2.7, 3.1); gullies 164 m apart (152,
  148), median 3.7 m (3.7, 3.5), p90 11.9 m (12.6, 16.5), 4.5 per km (4.9, 4.9). With one path per gully there are no
  braids with lobes on or off.
- Layout: 15 South-west tiles (14 of 16 km plus a 6 by 5 km box for the islet at x -44.4 to -42.2, y 2.9 to 4.3, so no
  land is left without an 8 m version) and 12 South tiles (studies/southwest/layout.py, layout.json, layout_sw_s.jpg).
- ON BY DEFAULT, outside this study: `sim/tile_chain.py` computes the cold current's reach (`pre_cold`, read by
  sim/veg.py's fog) once over the whole work area instead of per crop, so the fog belt has no seams between crops.
  It changes the 8 m plant maps of any tile near a cold current: on the 64 m map the field is non-zero only on
  South-west (156,534 cells) and a corner of the arc (1,054 cells), so only tiles there change.

## Open flaws (honest)

See the latest report to the lead in this README's history; kept current at the end of the session.
