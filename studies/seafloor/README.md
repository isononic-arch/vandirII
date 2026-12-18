# The squeeze of the deep sea floor (PROPOSAL)

PROPOSAL from the study branch `study/squeeze`, 18 December 2026. Nick decides. Nothing in the pipeline uses it.

- Function: `render/seafloor.py` (true depth in metres to game depth in blocks). Tests: `tests/test_seafloor.py`.
- Parameters: `config/world.yaml`, `vertical.squeeze` (new keys only; no existing value changed).
- Study, numbers and pictures: `python3 -m studies.seafloor.squeeze` (about 20 s on one core) writes `out/squeeze/`
  (`squeeze.json` holds every number below). `--fit` prints the relief curve's knots again.
- Measured on the whole-map run at 64 m (`out/planet/L0_64.npz`, 18 December 2026). Real-world figures are general
  knowledge, not looked up in this session.

## The problem

- Sea level is y 63 and the floor is y -64 (settled): at most 127 blocks of water.
- The simulated floor goes to 1,599 m. 91% of the sea is deeper than 60 m and 83% deeper than 127 m.
- Cut off flat, most of the sea would be a dead-flat floor at y -64.

## The rule every candidate follows

- True down to the knee, 60 m: harbours, reefs, the inner shelf and atoll lagoons (Bikini's is about 55 m) stay life-size.
- Below the knee: no kink at the knee, always deeper for deeper water (no flat spot), never below the limit.
- The squeeze never steepens a slope: it can make a seamount a pancake, never a cliff.
- Limit: 118 blocks, floor surface at y -55. The 9 blocks below hold bedrock at y -64, stone, and 2 blocks of sand or gravel.
  A single bedrock layer written by us (not vanilla's 5 noisy layers) would free 3 or 4 more blocks.

## The three candidates

- `tanh`: the simplest smooth curve. Within one block of the limit by about 200 m. The "cut off flat" case, smoothed.
- `softlog`: logarithmic at first, then bounded. Fitted so 1,600 m lands one block above the limit.
- `relief`: fitted to this map. From 60 to 1,000 m it gives each depth blocks in proportion to how much floor crosses
  that depth (its contour length): blocks go where the relief is. Below 1,000 m, the top of this map's abyss, only the
  last 4 blocks are left, so the abyss is almost flat and the water generator can take it over.

| True depth | 80 m | 100 m | 130 m | 200 m | 300 m | 500 m | 800 m | 1,000 m | 1,200 m | 1,600 m |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| tanh, floor y | -16 | -32 | -45 | -54 | -55 | -55 | -55 | -55 | -55 | -55 |
| softlog, floor y | -12 | -22 | -30 | -40 | -46 | -50 | -53 | -53 | -54 | -54 |
| relief, floor y | -11 | -18 | -23 | -27 | -30 | -36 | -44 | -51 | -54 | -55 |

## What survives, place by place (blocks of relief, measured)

Each place has a section line (red on the map pictures); "relief" is the landform's own height difference.

| Place | Landform measured | True | tanh | softlog | relief |
| --- | --- | --- | --- | --- | --- |
| Fjord on North's west coast | basin (313 m) below its sill (4 m) | 310 m | 114 | 106 | 89 |
| Shelf edge off East | foot of the slope (1,132 m) below the shelf break (127 m) | 1,004 m | 10 | 23 | 32 |
| Strait between North and West | channel axis (636 m) below West's shelf (22 m) | 615 m | 96 | 93 | 81 |
| Floor of the inner sea | 5th to 95th % of the floor (31 to 268 m) | 236 m | 87 | 77 | 61 |
| Seamount south of the outer ring | summit (781 m) above the floor around it (1,200 m) | 419 m | 0 | 2 | 10 |
| Drowned bank, atoll trail | summit (67 m) above the floor around it (954 m) | 887 m | 51 | 50 | 46 |
| Atoll outer slope, atoll trail | floor 5 km out (1,320 m) below the reef rim (2 m) | 1,318 m | 116 | 115 | 116 |
| Trench outside the outer ring | axis (1,518 m) below the abyss beyond (1,210 m) | 308 m | 0 | 0 | 0 |

- Everything shallower than 300 m survives well on every curve. The curves differ below 300 m.
- `tanh` flattens everything below about 200 m. The seamount vanishes; the shelf slope is 10 blocks.
- `relief` is the only one where the seamount and the lower continental slope still show.
- The trench lives in lore on every curve: it lies below 1,200 m, where all of them are at the limit.

## Steepest slopes (measured at 64 m, degrees)

| Place | True | tanh | softlog | relief |
| --- | --- | --- | --- | --- |
| Fjord walls | 53 | 42 | 35 | 34 |
| Strait sides | 42 | 25 | 16 | 12 |
| Shelf edge off East | 15 | 7 | 7 | 7 |
| Seamount flanks | 28 | 0 | 0.1 | 1.1 |
| Drowned bank flanks | 34 | 8 | 5 | 3 |
| Atoll outer slope | 52 | 51 | 49 | 49 |

- Whole map, floor 200 to 1,000 m deep: true median 7.7 degrees; relief curve median 0.24, 99th % 2.7.
- No cliffs appear anywhere. Steep walls survive only in the top 60 to 100 m (atoll rims, fjord walls, reef fronts).
- The seamount becomes a pancake on every curve: 10 blocks over about 5 km on `relief`. Real seamount flanks are
  about 10 to 25 degrees (sonar charts of Pacific seamounts). No curve that depends on depth alone can keep its shape
  in 58 blocks; see "Not done" for the fix.

## What a player sees

- Inferred from the game, not tested in this session.
- From a boat, the floor shows through clear water only in the top 10 to 20 blocks. That is all true depth.
- Diving, water fog ends at about 96 blocks at best (Java, after the eyes adjust; less in the dark). Deep floors are dark.
- At 16 km view distance, a boat sees the sea surface, not the floor. Distant Horizons draws only the surface far off.
- A diver on the shelf edge off East (relief curve): a ramp from y -22 to y -54 over about 8 km. One block
  per 250 m on average. A gentle slope going down into the dark, not a wall.
- Real divers see far less. Visibility is 30 to 40 m in the Red Sea or the Maldives, 5 to 15 m in the North Sea and
  Baltic. The sport limit is 40 m. Real divers see the upper reef wall, never the seamount.
- So: the true top 60 m is what eyes see. The squeezed floor below it is "sonar territory": it has to read right on a
  map and to a diver with night vision. The relief curve is built for that; the M1 test should check it in game.

## The water generator: level and join (measured on 512 m tiles)

- A tile must be written when it holds land, or floor more than one block shallower than the generator's floor (the
  brief's rule, with one block of tolerance). Floor deeper than the generator, in tiles not written, is raised to it.

| Curve | Generator floor | True depth there | Sea tiles written | Floor raised in generated sea | Join: median and 95th % distance from land |
| --- | --- | --- | --- | --- | --- |
| tanh | y -54 (117 blocks) | 198 m | 20.6% | at most 1 block | 2.2 km, 13.6 km |
| softlog | y -53 (116 blocks) | 946 m | 32.9% | at most 1 block | 4.1 km, 15.3 km |
| relief (proposed) | y -52 (115 blocks) | 1,029 m | 42.9% | at most 3 blocks | 7.5 km, 39.8 km |

- The whole map is 201,600 tiles: 33,957 hold land and 167,643 are sea.
- Proposed, relief curve: about 71,900 sea tiles written, about 95,700 generated.
- The written floor runs out to the generator where the true floor passes about 1,000 m: the foot of the continental
  slope. Distance from land is a result, not the rule. Median 7.5 km; 95% of the join lies within 40 km. The far
  cases are seamounts and banks out in the deep sea, which keep their own small written patches (2% of the sea).
- Each tile's floor must slope to y -52 before its edge where it meets a generated tile. On the relief curve that is
  0 to 3 blocks in the abyss: a smooth join.
- The written share follows the true depth where the generator takes over. Measured: 200 m 22%, 500 m 30%,
  700 m 35%, 900 m 39%, 1,000 m 44%, 1,100 m 60%. This map's abyss starts at about 1,000 m, so beyond that it climbs fast.
- Storage, inferred, not measured: a region file stores each chunk in at least one 4 KiB sector. A written region is
  therefore at least about 4 MiB. Each 10% of the sea written is then at least about 65 GiB. M1 measures the real cost.

## Recommendation (PROPOSAL)

- Curve `relief`, knee 60 m, limit 118 blocks (margin 9), generator floor y -52 (115 blocks).
- Why: it is the only candidate where the continental slope, the seamount and the drowned bank keep visible relief
  (32, 10 and 46 blocks). The shelf, fjord, strait and inner sea still get 61 to 89 blocks. Its abyss is near flat, so
  the generator joins at the foot of the slope with at most 3 blocks of change.
- The cost: about 10 points more of the sea written than `softlog` (43% against 33%). If storage matters more, use
  `softlog` with the generator at y -53. It is the same idea with the deep slope given up.
- Why a 60 m knee: it keeps lagoons (about 55 to 60 m) and every harbour true. 50 m would give the deep floor only
  10 more blocks.

## Found along the way (measured; not changed)

- North's northern shelf runs off the top edge of the map frame. 49 km of that edge is shallower than 300 m, and the
  shallowest point is 50 m deep at x -70. Every other edge is 900 m deep or more.
  - Beyond the frame is generated sea at y -52. The floor there would have to drop about 65 blocks inside the frame.
  - Open question for Nick: move the frame north, or ramp the shelf down at the edge.
- The map's continental slopes are steep: mean 10 to 17 degrees between 200 and 1,000 m at 64 m. Earth's are about
  4 degrees on average, though canyon walls are steeper.
- Its abyss (1,000 to 1,300 m) has a mean slope of 3 to 4 degrees. That is abyssal hills, like the Pacific floor,
  not a flat abyssal plain like the North Atlantic's.
- These do not matter after the squeeze, but they would for any true-scale render.

## Not done

- Not wired into `sim/planet.py` or any stage (by design).
- A shape-keeping squeeze, untested: squeeze a smoothed regional depth with the curve, and add the local relief back
  at a gentler ratio. That could keep seamounts and canyon walls at 5 to 15 degrees, at the cost of true depth order
  across short distances. It is the only way to avoid pancakes in 58 blocks.
- File size of written sea tiles: inferred only; the M1 test measures it.
