# Handoff, 18 December 2026

For the next session. Read `BRIEF.md` first, then this, then the two "Settled by Nick" tables in `DECISIONS.md`.
Delete or rewrite this file when it goes stale; rulings belong in `DECISIONS.md`, not here.

## Where things stand

- Branch `claude/beautiful-tesla-ktmjbc`, draft pull request 3 on `isononic-arch/vandirII`.
- The whole map exists as a simulated draft at 64 m per pixel: tectonic design, erosion, a sea-level cycle, ice ages
  north of 43 N, rivers, coral, climate. The 8 m regional pass (M3) has started; no blocks exist.
- Last whole-map run (64 m, late on 18 December, climate fixes on): 8,037 km2 of land, highest point 1,829 m.

| Land | km2 | Highest m |
|---|---|---|
| North | 1,130 | 1,617 |
| West | 1,066 | 1,600 |
| New Vincentia | 12 | 406 |
| East | 3,439 | 1,812 |
| South-west | 1,239 | 1,829 |
| Kostati chain | 119 | 624 |
| Kostati (big island) | 101 | 711 |
| South | 626 | 1,266 |
| Outer ring | 143 | 278 |
| Middle island | 19 | 109 |

Against the run before it: sea-level air 1 to 2 C warmer north of 30 N, 3.3% of land cells changed between land and
sea (about what a new seed does), New Vanton's harbour kept its shape. The file now carries the ice-age record.

Done on 18 December, all recorded in `DECISIONS.md`: the northern middle island removed; West's windward coast and
New Vanton's harbour redrawn (Nick: "I love the harbor"); New Vincentia moved north-west (confirmed); a ladder of
river sizes worldwide with depth set by flow; world top y 2031 and floor y -64 (both settled).

## Rebuild the map files

Rasters and pictures live in `out/`, which is not in git. A fresh clone has none of them.

```bash
python3 -m sim.planet full            # the whole map at 64 m, about 25 minutes, writes out/planet/L0_64.npz
python3 -m studies.planet.atlas       # maps and out/planet/maps/numbers.csv, about 4 minutes
```

- A fresh container needs the libraries first: `pip install -e .` (scipy, matplotlib and scikit-image are not preinstalled).
- Quick looks: `python3 -m sim.planet medium` (128 m, about 4 minutes) or one region, `python3 -m sim.planet full northwest`
  (names under `run.boxes` in `config/planet.yaml`).
- Try a setting without editing the config: `VANDIR_SET="run.seed=1" VANDIR_TAG=_trial python3 -m sim.planet full east`.
- Check: `pytest` (about 80 seconds; 123 pass, 2 skipped, 1 expected failure that now passes).

## Tools worth knowing

| Command | What it gives |
|---|---|
| `python3 -m studies.planet.closeup FILE OUT.jpg "Title:x,y,width_km"` | Close-up pictures with drawn rivers |
| `python3 -m studies.planet.river_ladder FILE [FILE]` | Rivers counted by width at the mouth, before and after |
| `python3 -m studies.planet.basins FILE OUT.jpg x0,x1,y0,y1` | Basins, natural flow and runoff for a box |
| `python3 -m studies.planet.oblique [FILE]` | 3/4 views and a cross-section at true height with Minecraft y values |
| `python3 studies/layout/straight_edges.py` | Straight stretches of coast |

Positions are world km, x east and y south. The map frame is x -121 to 109, y -96 to 133.

## Open questions for Nick

None of the three from the morning of 18 December is open. Nick confirmed the river ladder, left New Vanton's river as
it is, and settled the floor at y -64 (rows at the end of the 18 December table in `DECISIONS.md`).

## Priority (Nick, 18 December)

The 8 m regional pass (M3) comes first: vegetation and ecology, and the fine geology that adds interest. It works through
`studies/layout/world_checklist.md` by the plan in `studies/layout/interest_plan.md` (12 modules, A to L). The PC test
is not pressing. The regional pass uses the project's own erosion kernel (Nick: "Our engine.").

## State of the regional pass (evening of 18 December)

Merged and tested:

- `studies/seafloor/` and `render/seafloor.py`: the deep-sea squeeze (proposal; to be re-fitted to a noisy generated
  floor near y -50, which Nick ruled).
- `studies/layout/interest_plan.md`: where every checklist item gets built.
- `studies/tools/`: the engine comparison. Finding: at 8 m every engine gives ground that is too smooth (median slope
  12 degrees against 21 to 27 in real ranges), so fine relief needs its own source.
- `studies/planet/harbours.py`: harbour site scores for the whole map. New Vanton ranks third.
- `sim/soil.py`, `config/soil.yaml`, `studies/soil/`: surface materials, soil depth and land capability at 64 m
  (proposals). `python3 -m sim.soil`.
- `sim/tides.py`, `sim/coast.py`, `config/coast.yaml`, `studies/coast/`: tide range and currents from a shallow-water
  solve, waves, drift, 13 coast types and river-mouth types at 64 m (proposals). The inner sea comes out at about
  2 m of tide, not the half metre Nick was first told: it is open at both ends.
- `render/` and `studies/m1/`: the block writer, the height pack, the noisy-floor sea generator
  (`render/datapack/vandir_sea_relief`, floor about y -50, needs the fixed world seed), the invisible join, sparse
  region files, `render/cleanup.py` (prunes generated sea chunks with the server stopped), the test strip and the
  storage figures. Top water block is y 62 (`vertical.water_top_y`). `studies/m1/PC_CHECKLIST.md` is the PC half.
  Storage, measured and inferred: land alone is 142 GB; the full design about 430 GB; a compressing file system on
  the host would bring it to about 140 to 150 GB.
- `sim/veg.py`, `sim/climate_fine.py`, `config/veg.yaml`, `studies/veg/`: vegetation zones at 64 m, 59 communities,
  all proposals. `python3 -m sim.veg`, then `python3 -m studies.veg.maps`.

- `sim/region.py`, `studies/region/`, the `region:` block in `config/planet.yaml`: the 8 m regional pass (L1), first
  cut. `python3 -m sim.region west harbour` (22 km, about 34 min, 6 GB) or `range_coast` (16 km, 18 min, 4 GB). It
  needs `out/planet/L0_64_presea.npz`, written when the whole map is run with `VANDIR_CHECKPOINT=1`. The harbour holds
  its shape; summits and river flows agree with the 64 m map within a few percent; tiles agree at their seam (98.8%
  of land within 1 m). Flaws at 8 m, in `studies/region/README.md`: fake shallow lakes on filled basins (0.5 to
  7.4 km2 on the harbour tile), a wide wave-cut apron round sheltered headlands, straight furrows on drowned floors,
  floodplains 8 times too narrow, median slope 16 to 18 degrees against 21 to 27 real. All of West would be six
  tiles, about 4 hours, one at a time.

- `sim/chain.py`, `studies/chain/`: one command, `python3 -m sim.chain`, runs the ice-age step, coast, soil,
  vegetation and land capability in order, each reading the others (about 250 s, 3.9 GB; `--tides` to solve the
  tides again; `python3 -m sim.chain point X Y` for a drop report). Flaw being fixed: wired, vegetation takes the
  soil's bare rock as given and the soil makes far too much of it (crags and scree 71 to 1,255 km2 on the old map;
  North 34% bare). Until that fix lands, the trustworthy vegetation picture of the new map is the unwired one kept in
  `out/review/veg_world_new_climate_unwired.jpg`.

Whole map, late on 18 December: rebuilt with the climate fixes on (Nick: "I say yes"), the inner-sea tide at 2 m and
South-west's young lava labelled as lava. The map before that is kept in `out/planet/before_climate/` for
comparison. Every stage after the whole map (vegetation, soil, tides and coast, 8 m tiles) is re-run on the new
map; anything in `out/` dated before the rebuild is from the old one.

Still running when this was written (check before starting any of them again):

| Work | Where | Branch |
|---|---|---|
| Fixing the 8 m flaws above | worker clone `/tmp/work_region2` | local `m3/region2` |
| Fine relief at 8 m (process against real-data detail) | cloud session | `claude/fine-relief-study` |
| Bare rock in the wired chain, and the steppe gap on cool dry ground | worker clone `/tmp/work_soil2` | local `m3/soil2` |

The worker clones in `/tmp` die with the container. The cloud sessions push to their own branches; fetch and merge.

## Waiting on Nick

- Storage: Nick ruled "proceed without space as a concern" for now. Facts for later: the whole map as measured is
  about 420 GiB of region files; his server already uses about 187 GB (his panel, 18 December), which is the current
  world; the new world replaces it, nearly fresh apart from plugins. He put the hosting choice on the backlog; Bloom's Performance
  line is 15 GB of disk per GB of RAM at $2.75 per GB of RAM a month (8 GB $22 with 120 GB, up to 32 GB $88);
  Performance+ reaches 600 GB; bare metal is $99 a month for 2 x 500 GB and $149 for 2 x 1 TB.
- Nothing on the climate: Nick switched the fixes on, kept East's south coast as dry as Murcia and accepted the 2 m
  inner-sea tide (DECISIONS.md, 18 December).
- A gap in the vegetation table, being worked on in `m3/soil2` as a proposal: on cool, mild-winter, dry ground (0.3 m
  of rain, coldest month 7 C) every steppe community is cut off by its winter limit and `douglas_fir_oak` takes 85%.
  On the new map that community leads on 723 km2 (449 on West) with rain of 0.41 / 0.48 / 0.65 m at the 10th, 50th
  and 90th percentile, which is real rain-shadow woodland (Sequim, Victoria, the San Juan Islands), so the map is
  mostly sound; the dry tail under 0.4 m is what needs steppe.
- Nothing on the New Vanton strait: Nick ruled "No strait" after seeing it on a region run. The study is merged, switched off, in
  `studies/layout/new_vanton_strait/` as the record.
- Farmland near New Vanton: the trunk river trial is done and did not work (`studies/layout/west_trunk_river/README.md`,
  switch off, nothing on the map). The side session ran it on the strait variant against instructions and Nick
  caught it ("That still has the strait"); the lead re-ran it strait-free: the biggest dry-side river goes from 13 to
  14 m on a region run (11 m on the whole map), and the basin-head river drops from 20.8 to 18.9 m. Recommendation
  put to Nick: leave the river as it is, give it a proper estuary at 8 m. He has not answered yet. The till plain
  with drumlins on the wet side is planned for the 8 m pass under his standing go-ahead.
- Check every side session's base before showing its pictures: the map must be the strait-free one.

## Owed work

1. The rest of the regional pass: ice forms, rivers (braids, deltas, tidal mouths), coasts, rock detail, snow today;
   then vegetation and soil on 8 m tiles; then New Vanton's harbour at 20 m.
2. East's puy cones are missing. (Done on 18 December: South-west's young lava is labelled as lava, 16 km2 of its
   land is still `sea_floor`; the ice-age record `ice_max`, `ice_limit`, `ice_till`, `ice_fjord` is saved. Dropped:
   growing the frame north, because the shelf meets the generated sea at the same depth; see `DECISIONS.md`.)
3. Brief sections that are out of date (listed in `DECISIONS.md` under the 17 December table).

## Known flaws

- West's harbour: main channel fairly straight, side arms filled with river flats, narrows 0.8 km, the sheltering
  island came out as two islands.
- West's lee side is very dry in the climate model (runoff near 0.1 m a year), so its eastern rivers are tiny.
- East: summit fell to 1,777 m with the river ladder (was 1,842 m); the trunk's middle course is a busy belt of bends;
  its estuary is short.
- North: lake outlines blocky in close-ups; one stretch of the plateau front still steep.
- South is 623 km2 against the approved 746; the Kostati chain, trail and outer ring are 10 to 20% smaller than drawn.
- Grey and white reef-flat patches on the natural-colour maps.

## Traps

- A region run reads summits about 15% lower than the whole-map run (the neighbours' rain shadow is missing). Judge
  heights on whole-map runs only.
- West's and East's summits are limited by slope strength, not uplift: raising uplift adds little.
- Layout pieces between marker lines in `config/planet.yaml` are written by builders in `studies/layout/`. Change the
  builder. `studies/layout/outer_shapes/build.py` re-runs cleanly. `studies/layout/double_ring/build_south.py` and
  `build_outer_ring.py` do not (their point correction now misses the run's warp by up to 2.5 km), so for those the
  builder source and the config were edited by hand to match.
- `land_id`: two workers found that value v names `lands[v]` directly (255 is no land), not offset by one as an
  earlier note said. Check against `numbers.csv` before relying on either.
- Agents cannot use git worktrees here. Give each worker a scratch clone in `/tmp`, have it commit on a local branch,
  then fetch and merge that branch.
- Nick asked not to be reminded about making the repository private.

## Working with Nick

- He wants realism above all, shown in pictures, with real places as analogues.
- He likes clarifying questions, asked before work starts, and long autonomous stretches once the direction is clear.
- His agent tiers: lead on the top model at high effort; reasoning workers and critics one tier down; high-volume
  workers and side jobs on the small models at low effort. Cap how many run at once.
