# New Vanton: strait, mouth and farmland (18 December). PROPOSAL

## Not adopted. Nick, 18 December 2026: "Option 1 it is. No strait"

New Vanton keeps its harbour as on the 18 December design. Neither variant (S or SM) goes on the map; this folder is
the record of why. `NV_PROPOSAL = False` in `west_coast.py`, so `config/planet.yaml` is the 18 December design again.

- The direct line from the basin to the bay east of the horn crosses the coast range: ground up to about 560 m on the
  region run (the lead measured about 650 m on the whole map). A strait there needs a glacial breach through a high
  crest, not a drowned low saddle.
- It saved only about 12 km of sailing to the dry grain shore (58.8 to 47.1 km) and the same to the middle of the
  inner sea; the way to the fault strait and the open ocean did not change.
- It deepened the harbour (4 to 5 m in S, 10 to 20 m in SM) and took about half the flow of the river at the basin's
  head (22 to 15 m wide).


Nick, 18 December: "So maybe we DO find some way through to the inner sea?", "We want this to have lots of farmland
then.", "Let's draw up the proposal ... Just a proposal as I do like the vibe now". `DECISIONS.md` ("New Vanton: no
strait") stands until Nick rules on these pictures. Nothing here is merged into the whole map.

- Built in the builder, not by hand: `studies/layout/outer_shapes/west_coast.py` (section marked PROPOSAL), written into
  `config/planet.yaml` by `python3 studies/layout/outer_shapes/build.py`. `NV_PROPOSAL = False` there gives back the
  18 December design exactly (checked: the config comes out identical).
- Round 1 (below the round 2 section) delivered SM; round 2 added S. Both are switched off now (not adopted).
- New pieces: `west_nv_breach` (the saddle) and `west_nv_strait` (the water). The mouth is a cut in the design surface,
  so it shows only as changed outlines of `west_coast_land`, `west_coast_hills_*` and the bay islands. The harbour piece
  `west_nv_harbour` is unchanged.
- Proved on 64 m region runs: `python3 -m sim.planet full northwest`, seeds 0, 1 and 2, before and after. Quick trials
  used a smaller box, `nv_trial` (2 minutes instead of 5).
- Numbers: `measure.py`. Pictures: `pictures.py`. Maps with a km grid: `look.py`.

## Round 2 (18 December, evening): S and SM. PROPOSAL

Nick, relayed by the lead: "Strait on the map, run a region first. lets see how it would look. then we work into
worldmap." Farmland is not ruled, and the mouth is not clearly wanted, so two variants are shown.

**The switch** (in `studies/layout/outer_shapes/west_coast.py`; `build.py` re-runs cleanly for each, checked):

| Variant | What | How to build |
|---|---|---|
| S | Strait only; the ocean side exactly as on the 18 December design | set `NV_PROPOSAL = True`, then `python3 studies/layout/outer_shapes/build.py` (`NV_PARTS` defaults to `strait`) |
| SM | Strait and the south-west mouth (round 1's delivery) | set `NV_PROPOSAL = True`, then `NV_PARTS=strait,mouth python3 studies/layout/outer_shapes/build.py` |
| Before | The 18 December design; what `config/planet.yaml` holds now | `NV_PROPOSAL = False` (as committed), then `build.py` |

**Pictures** in `pics/` (64 m `northwest` region runs, seed 0, natural colour with drawn rivers; Before, S, SM side by side):

![west](pics/west_60km.jpg)
![harbour](pics/harbour_24km.jpg)
![strait](pics/strait_12km.jpg)
![horn](pics/horn_island_bay_20km.jpg)
![oblique](pics/oblique_true_height.jpg)

**Numbers, S against Before** (seeds 0, 1, 2; SM where it differs). Region runs read summits about 15% low.

| Measure | Before | S | SM |
|---|---|---|---|
| Strait | closed, lowest pass 270 to 292 m | open in 3 of 3 | open in 3 of 3 |
| Strait length, width (median), pinch | | 8.5 to 8.6 km, 0.78 to 0.81 km, 0.51 to 0.53 km | same |
| Strait depth: median, shallowest | | 19 to 22 m, 1 to 9 m (seed 1 has a 1 m sill) | 19 m, 5 to 8 m |
| Horn island | joined | 121 to 122 km2 | same |
| Basin inside its old shore | 16.3 km2 | 16.7 to 16.8 km2 | 16.9 km2 |
| Narrows width, depth | 0.77 km, 41 to 42 m | 0.77 km, 43 to 45 m | 0.90 km, 52 to 63 m |
| Harbour depth, median (max) along the channel | 38 to 41 m (60 to 65) | 43 to 46 m (75 to 93) | 51 to 62 m (81 to 176) |
| Open ocean seen from the quays | 18 degrees | 18 to 20 degrees | 44 degrees |
| Waves at the quays, 20 m/s gale: north-west, worst | 0.3 m, 1.0 m | 0.3 m, 1.0 m | 0.3 m, 1.06 m |
| Sheltered anchoring ground (8 to 25 m) | 4.4 to 4.7 km2 | 4.4 to 4.5 km2 | 3.5 to 3.6 km2 |
| Leaving to the ocean on one tack, wind 315 | 2 of 3 seeds, 15.8 km dog-leg | 2 of 3, same route | 3 of 3, one board on 231 |
| The sound (second exit), narrowest | 0.36 to 0.51 km | 0.26 to 0.40 km | 0.26 to 0.40 km |
| River beside the city | 39 to 42 m | 40 m | 39 to 41 m |
| River at the basin's head | 21 to 22 m | 15 to 16 m | 15 m |
| West, main body / all pieces | 1,036 to 1,040 / 1,176 to 1,180 km2 | 905 to 909 / 1,166 to 1,171 km2 | 901 / 1,159 to 1,160 km2 |
| Flat ground near the city / inner-sea side | 32.5 to 32.8 / 108 to 120 km2 | 31.5 to 33.4 / 112 to 120 km2 | 30.8 to 32.7 / 115 to 119 km2 |

**Sailing distances from the quays** (shortest water route, any heading; same in S and SM to 0.4 km):

| To | Before | After |
|---|---|---|
| The dry grain shore near (-52, -31) | 58.6 to 59.0 km | 47.0 to 47.5 km |
| The middle of the inner sea (-30, -20) | 79.3 to 79.4 km | 67.6 to 67.7 km |
| The narrowest point of the fault strait (5.5 km wide, near -71.4, -47.8) | 28.7 to 28.8 km | 28.4 to 28.6 km |
| Open ocean (-100, -30) | 17.6 km | 17.6 km |

**Through the strait under sail, wind 315** (headings along the strait, every km):
- Eastbound, out to the inner sea: 39 to 74 degrees. The closest any leg comes to the wind is 84 degrees: a beam reach
  to a broad reach the whole way, as the lead guessed.
- Westbound, home from the inner sea: 219 to 254 degrees. Two 1 km reaches (254 and 250) are 61 to 65 degrees off the
  wind, at or 4 degrees inside a square-rigger's limit: there a ship short-tacks, kedges, or waits for the flood, as
  ships did in the Menai Strait and Hell Gate.
- Narrowest water on the route 0.51 to 0.53 km; shallowest 1 to 9 m (S), 5 to 8 m (SM), at the old saddle.

**What S holds and what it does not.**
- Holds: narrows width, basin area (+3%), city ground, the city's river, shelter at the quays and the anchorage, flat
  ground, the ocean-side exit (unchanged from Before).
- Not held: the harbour is 4 to 5 m deeper on the median (2 to 3 m at the narrows) with a few pits of 75 to 93 m in
  the basin, which show as dark spots in the pictures. The basin-head river still loses about a third of its basin
  (48 to 37 km2) to the strait and narrows from 22 to 15 m.
- The one try at keeping that river: the strait's take-off moved about 1 km north, onto the basin's north shore, so
  the captured slope drains to the basin again. The river held better (16.7 m), but the strait closed: a pass of
  12 m (seed 0). Dropped, as the lead asked.

## Round 1: what was asked, and what came out (SM)

| Piece | Asked | Result |
|---|---|---|
| A. Strait | Through to the inner sea, 7 to 8 km, 300 to 600 m wide, 10 to 25 m deep, crooked, one pinch, open in three seeds | **Done, wider than asked.** Open in all three seeds. 8.6 km long, 0.54 to 1.28 km wide (median 0.81), pinch 0.46 to 0.53 km, 19 m deep (median), 5 to 8 m at the shallowest. The horn becomes an island of 122 km2 |
| B. Mouth | Leave on a south-west to west-south-west heading in a north-west wind; outer anchorage in the lee of the big island; keep the sound as a second exit | **Done, at a cost in shelter.** One straight board on 231 degrees from the narrows to open sea in all three seeds. The sound stays open. But the city now sees 44 degrees of open ocean instead of 18, and sheltered anchoring ground fell from about 4.6 to 3.6 km2 |
| C1. Wet farmland south of the harbour | 16 km2 widened to 30 to 40 km2 | **Not achieved at 64 m.** Three tries all lost flat ground or the city's river (below). Left switched off |
| C2. Dry grain land on the inner-sea side | Gentler ground, real rivers, no global climate change | **Measured, not changed.** Its rain sits on the climate model's dry floor; no local lever moves it. What it would take is below |

![harbour](harbour_before_after.jpg)
![west](west_before_after.jpg)

## A. The strait

![strait](strait_depth.jpg)
![seeds](three_seeds.jpg)

**The story (a proposal).** A splay of the strait fault crosses the coast range north-east of the basin and leaves a belt of
broken rock with a low saddle. In the ice age, ice from North's sheet was dammed against the range and spilled east over
that saddle, cutting a trough through it: a glacial breach. The sea rose and drowned the trough. Tides race through
the pinch at the old saddle.

**Borrowed from:**
- The Menai Strait: a fault-guided strait cut by ice, with pools and a shallow, rocky race (the Swellies). Its far shore
  becomes an island, as Anglesey is.
- Kyle Rhea, Skye: a narrow, steep-walled glacial breach between high hills, with a fierce tidal race.
- The Strait of Canso, Nova Scotia: a drowned valley that cuts a mainland off from its island, 1 km wide and deep enough
  for ships.
- Hell Gate on New York's East River: the tide race between a harbour and a sound, with the city on the island beside it.
- Deception Pass, Washington: a short, crooked pinch between rock walls.

**Two lines compared** (heights on the "before" run, seed 0):

| Line | Length | Over land | Mean height over land | Highest | Over 300 m |
|---|---|---|---|---|---|
| A, chosen: basin's north-east corner, over the range's low saddle, into the bay east of the horn | 10.1 km drawn | 7.9 km | 207 m | 562 m | 2.4 km |
| B: basin's east head, east along the drawn `west_inlet` fault through the saddle near x -71, y -28.5, then north-east down the lee slope | 13.9 km | 10.6 km | 133 m | 553 m | 1.1 km |
| The low valley with the small lake south-east of the basin | (dead end) | | about 110 m | | |

- The lake valley is low, but it is closed to the south-east by the 400 to 500 m peaks of the range. The nearest sea that
  way is more than 20 km off, so it cannot carry a strait.
- B would move less rock and half of it follows a fault already drawn. But it is 35% longer, and its eastern half runs
  down the very slope where the inner-sea lowland's streams rise, so it would split the grain land from its own hills.
- A is the length asked for and lands in the bay that opens both to the fault strait and to the inner sea. It was chosen.
  B was not run in the model.

**Why the earlier strait (option W1) silted shut, and what keeps this one open.**
- W1 was a broad sunk block below the mountains. Every fall of the sea turned it into a valley, and the hills on both
  sides filled it with hundreds of metres of sand and mud. The model's tide rule ("river sand may not wall off a
  strait") only covers sand dropped at river mouths, not hillside debris or valley fill.
- This strait is kept open the same way the harbour is: a sharp-edged sinking piece (`uplift -0.08`, starting 30 m
  under the sea, `kept_share: 0.1`, so a river mouth keeps a tenth of its usual sand), drawn through the run's own warp.
- Its walls are a saddle (`west_nv_breach`) at about a third of the range's uplift, so less debris falls in.
- What the trials taught (seed 0 to 2 on the small box):
  1. A wide belt of crushed rock for the saddle wore down and drowned: a strait 2 to 3 km wide that swallowed the basin.
  2. A strait sinking as fast as the harbour stayed open, but stole the basin's sand: the basin got twice as deep.
  3. Shallower and narrower (sinking 0.05, start -20 m): closed by a bar 1 to 7 m high in all three seeds.
  4. Leaving from the basin's north-east corner, sinking 0.08 from -30 m, drawn 0.3 to 1.1 km wide: open in all three
     seeds. Drawn narrower than that, the middle silts to a 1 m sill; drawn wider, it ends up about 1 km wide.
- It comes out wider than asked. At 64 m a channel narrower than about 8 cells (0.5 km) fills. The pinch's true width of
  about 200 m, and the asked 300 to 600 m, belong to the 8 m level, cut into this trough.
- `straight_edges.py` finds no straight stretch at its usual test (4 km within 0.1 km). At 2 km, one reach of the strait's
  shore by the saddle is straight for 2.2 km in two seeds (the "before" run has one such stretch of its own).

## B. The mouth

![exit](exit_one_tack.jpg)

- A square-rigger or early schooner sails no closer than about 65 degrees to the wind. With the wind from 315 a ship can
  steer 250 at most going west, and to leave on one tack it must hold headings between 135 and 250.
- The test (`measure.one_tack`): from the west mouth of the narrows, can a ship reach water 4 km from any shore holding
  those headings, through water at least 3 cells wide?
- Before: two seeds of three yes, by a dog-leg of 15.8 km through 1 km channels behind the long island, with reaches at
  248 degrees, right at the limit. After: all three seeds, by one straight board at 231 degrees (84 degrees off the wind,
  a broad reach), through water 2 km wide and more.
- How: only the outer channel and bay west of the narrows were reshaped. A cut in the design surface along a line from
  the narrows' west mouth south-west to the passage behind the long island removes the foreland's north-west corner.
  The cut starts at x -84, about 1 km clear of the narrows' west end. The narrows itself still points west (259 to 270 degrees): a ship
  leaving the basin still waits for the ebb or a fair wind there, as at Halifax.
- The anchorage: sheltered anchoring ground (8 to 25 m deep, less than 3 km of open water to the north-west) lies in the
  lee of the big island, in the sound behind it. 4.4 to 4.7 km2 before, 3.5 to 3.6 km2 after. A drawn mud shoal for an
  anchorage nearer the mouth (The Downs, Spithead) did not hold and deepened the harbour, so it was taken out.
- The sound stays open as the second exit, on a bearing of 351 (for a southerly or south-westerly wind). Its narrowest
  point fell from 0.36 to 0.51 km to 0.26 to 0.40 km.
- The cost: the city's quays now see 44 degrees of open ocean (18 before), all to the south-west. Waves in a 20 m/s gale:
  0.3 m from the north-west (unchanged), 1.06 m at worst from 240 degrees (1.0 m before). Halifax and New York's harbours
  open to the south in the same way, toward their exits.

## C. Farmland

![flat](flat_ground_rain.jpg)

**C1, the wet lowland south of the harbour: not achieved at 64 m.**
- The lowland is the basin of the river beside the city (50 km2, 40 m wide at its mouth). Its flat part is a low
  wave-planed plain about 16 m up.
- Tried: a province of its own at 0.1, 0.2 and 0.16 mm a year; then lowering the hilly cores inside the same outline.
  - At 0.1 it drowned into a shallow bay.
  - At 0.2 and 0.16 the plain rose to about 38 m and was cut up by streams: flat ground fell from 22 km2 to between 13
    and 21 km2.
  - Lowering the hills halved the river beside the city (42 m to 26 to 32 m) and its lost sand deepened the harbour.
- After these failed tries the part was switched off (`NV_PARTS` in `west_coast.py`; `farm` is off). Its code stays,
  so the trial can be repeated.
- Proposal for the 8 m level: build the farmland from what the ice left, not from uplift. Spread a till sheet over the
  existing plain and its lower hills, with drumlins along the ice flow, and kettle ponds. That changes the ground's
  surface, not its drainage, so the city's river keeps its basin. Real places: County Down and the Boston Basin
  (drumlins), the Fraser lowland (an outwash and till plain), Holderness.

**C2, the dry grain land on the inner-sea side: measured, not changed.**
- Flat ground there: 108 to 120 km2 before, 115 to 119 km2 after, all at 0.49 m of rain a year.
- That rain is the model's dry floor: 0.38 of the background rain at this latitude (0.38 x 1.30 m). Air that has rained
  on the range arrives so dry that the model clamps it. Nothing local moves it:
  - The strait is a 0.8 km gap. The rain model works on 512 m cells and the drying is the whole range's, so the gap does
    nothing. Real air behaves the same: it goes over a range, not through a cleft. Even the Columbia River Gorge, a
    1 to 3 km gap through the Cascades at sea level, leaves The Dalles at about 0.36 m.
  - Lowering West's own range would do it, but that is the range Nick likes, and the model would need the drying cut
    below about 0.43 m of rain spent.
- 0.5 m is already real grain-land rain: the Palouse 0.4 to 0.5 m, East Anglia 0.6 m, the Canterbury Plains 0.6 to 0.7 m.
  The land is right; what it lacks is big rivers.
- Its rivers: the biggest are 15 to 19 m wide at the sea (5 to 8 m3/s by the run's own size rule), the next about 10 m.
- What else would be needed (proposal, not built): one trunk river off the range, collecting its wet eastern slopes. A
  belt of soft rock along the range's eastern foot would make a long strike valley (like the Vale of York gathering
  the Pennine rivers into the Ouse, or the Yakima under the Cascades). Its river would cross the grain land to the
  strait's eastern bay. That is a layout change to West's lee, to be tried as its own proposal.

## Numbers

64 m region runs, `northwest` box, seeds 0, 1 and 2, before and after. Ranges are across the three seeds.

| Measure | Before | After (PROPOSAL) | Held? |
|---|---|---|---|
| Strait | closed; lowest pass 270 to 292 m | open in 3 of 3 seeds | |
| Strait length (between the old shores) | | 8.6 km | longer than 7 to 8 |
| Strait width | | 0.54 to 1.28 km, median 0.81 | wider than asked |
| Pinch | | 0.46 to 0.53 km (7 to 8 cells), at x -73.6, y -31.5 or x -72.6, y -32.2 | |
| Strait depth | | median 19 m, shallowest 5 to 8 m, deepest 32 to 34 m | yes |
| Horn island | joined | island, 122 km2 | |
| West's land, main body | 1,036 to 1,040 km2 | 901 km2 | (horn now an island) |
| West's land, all pieces | 1,176 to 1,180 km2 | 1,159 to 1,160 km2 | -17 km2 |
| Leaving on one tack, wind 315 | 2 of 3 seeds, 15.8 km dog-leg, closest 67 degrees off the wind | 3 of 3, one board at 231 (2 seeds), closest 84 degrees | |
| Sound, second exit | open, 351 degrees, narrowest 0.36 to 0.51 km | open, 351, 0.26 to 0.40 km | narrower |
| Open ocean seen from the city's quays | 18 degrees | 44 degrees | worse |
| Fetch and wave at the city, north-west gale 20 m/s | 0.8 to 1.1 km, 0.3 m | 0.8 to 1.0 km, 0.3 m | yes |
| Worst fetch and wave at the city | 9.0 to 9.8 km at 242 to 246, 1.0 m | 10.6 to 10.8 km at 240, 1.06 m | slightly worse |
| Sheltered anchoring ground (8 to 25 m) | 4.4 to 4.7 km2 | 3.5 to 3.6 km2 | less |
| Basin, inside its old shore | 16.3 km2 | 16.9 km2 | yes (+4%) |
| Narrows width | 0.77 km | 0.90 km | 2 cells wider |
| Narrows depth | 41 to 42 m | 52 to 63 m | **no, deeper** |
| Channel depth, median along the harbour | 38 to 41 m | 51 to 62 m | **no, deeper** |
| Channel depth every km, mouth to head (seed 0) | 27 46 58 49 43 37 33 37 38 28 10 | 30 76 63 70 58 64 74 65 52 39 14 | **no** |
| Harbour length | 10.3 to 10.4 km | 10.5 km | yes |
| City peninsula: land in its polygon | 5.0 to 5.1 km2 | 5.0 to 5.1 km2 | yes |
| City peninsula: median and top height | 67 to 78 m, 493 to 495 m | 70 to 77 m, 493 to 498 m | yes |
| River beside the city, width at the harbour | 39 to 42 m | 39 to 41 m | yes |
| River at the basin's head | 21 to 22 m | 15 m | **no, about half its flow goes to the strait** |
| Flat ground near the city (x -88 to -70), rain | 32.5 to 32.8 km2, 1.0 to 1.9 m | 30.8 to 32.7 km2, 1.0 to 1.9 m | unchanged |
| Flat ground south of the harbour | 20.4 to 20.9 km2 | 20.2 to 21.4 km2 | unchanged (C1 off) |
| Flat ground on the inner-sea side, rain | 108 to 120 km2, 0.49 m | 115 to 119 km2, 0.49 m | unchanged |
| Inner-sea side's biggest rivers | 15 to 19 m, then 10 to 11 m | 15 to 18 m, then 10 to 11 m | unchanged |

Region runs read summits about 15% lower than the whole-map run; shapes are judged here, not heights.

## What looks unreal or weak

- **The harbour is 10 to 20 m deeper than before**, and the narrows 10 to 20 m deeper. At this level the harbour's depth
  is set by how much sand reaches it. The strait gives the basin's sand a second way out and takes half the head
  river's catchment; the opened mouth lets the open sea's deeper floor in. Isolated on the small box: the strait alone
  deepened the basin by 15 to 20 m, the mouth alone the channel by the narrows by 10 to 20 m. Real Bedford Basin is
  70 m deep, so the depths are not unreal, but they did not hold as asked.
- **The river at the basin's head lost about half its flow** to the strait (22 m wide to 15 m).
- **The strait is too even.** At 64 m it reads as a river-like channel 0.5 to 1.3 km wide, with no rock islets, no
  side bays and no race. Menai's pools, the Swellies' rocks and Kyle Rhea's cliffs are 8 m and 1 m work.
- **The strait is wider than asked** and its pinch is 0.5 km, not 200 m. Narrower drawings silted shut at 64 m.
- **One 2.2 km reach of the strait's shore is nearly straight** in two seeds (by the saddle).
- **The mouth opens the city to the south-west.** The quays see 44 degrees of ocean. South-westerly gales come with
  every passing front in the westerlies, so this matters in reality.
- **Less sheltered anchorage**, not more: the anchorage asked for near the mouth did not form.
- **The narrows still points west**, so ships still wait there for a fair wind or the ebb. Halifax and New York's
  Narrows work the same way; the change helps only once a ship is through.
- **No farmland gained.** C1 failed three times at 64 m; C2 is unchanged.
- The sand islet in the strait's eastern bay appears in all three seeds; it is the model's, not drawn.

## What waits for the 8 m level

- The strait's true width (300 to 600 m), the 200 m pinch with its race, rock walls, pools, a few skerries.
- Tidal scour: the model has no tidal currents, so it cannot show the strait keeping itself clean or the race
  scouring the pinch.
- The till sheet, drumlins and kettle ponds of the wet farmland (C1).
- A trunk river off the range for the grain land (C2), if Nick wants it tried.
- The harbour's depths, set again in the 20 m harbour rebuild the brief asks for.

## Files

- `measure.py`: every number above. `python3 studies/layout/new_vanton_strait/measure.py RUN.npz --ref BEFORE.npz`.
- `pictures.py`: the six pictures. `look.py`: maps with a km grid (height, depth, or flat ground by rain).
- Runs are in `out/` (not in git). Rebuild: `python3 studies/layout/outer_shapes/build.py`, then
  `VANDIR_SET="run.seed=N" VANDIR_TAG=_sN python3 -m sim.planet full northwest` for N = 0, 1, 2, and the same with
  `NV_PROPOSAL = False` for "before".
