# West: one trunk river for the dry grain side (18 December). PROPOSAL, TRIAL FAILED

Nick approved a try: "Try trunk river". The aim was one river that gathers the range's wet eastern slopes and crosses
the grain land (about x -65 to -50, y -36 to -20) to the sea. Nothing here is merged into the map. The switch is **off**.

**Verdict in one line: the land cannot honestly feed a much bigger river, and the best design came out no bigger on the
whole map. Recommendation: do not adopt. Keep today's river.**

**Correction by the lead session, 18 December.** The trial runs and both pictures in this folder were made on the
strait-only variant of New Vanton, which Nick had already turned down, so their harbour and basin-head figures do not
describe the map. Re-run on the strait-free map (northwest region run, seed 0, new climate; trial t4n):

| | Today, no strait | Trial t4n, no strait |
|---|---|---|
| Biggest dry-side river at its mouth | 13.0 m, 0.60 m3/s natural | 14.0 m, 0.66 m3/s |
| All dry-side basins together | 414 km2, 1.92 m3/s (41 m if one river took all) | 418 km2, 1.58 m3/s (36 m) |
| River at the harbour's basin head | 20.8 m | 18.9 m |
| Narrows, basin | 0.77 km, 16.8 km2 | 0.77 km, 16.8 km2 |
| Flat grain ground | 87 km2 | 95 km2 |

On the whole strait-free map (64 m, new climate) the biggest dry-side river is 11 m wide from a 130 km2 basin, and
all the dry-side basins together give 1.8 m3/s. The verdict stands: one metre of width gained, at a cost to the
basin-head river. Picture: `out/review/wt_nostrait_before_after.jpg` (not in git).

- Builder: `studies/layout/outer_shapes/west_lee.py`, called by `studies/layout/outer_shapes/build.py`. No builder
  owned West's lee side before (its provinces `west`, `west_core`, `west_lowland` are hand-written in
  `config/planet.yaml`; the lee sounds and islets come from `build.py`), so `build.py` was the cleanest home.
- Switch: `WT_PROPOSAL=1 python3 studies/layout/outer_shapes/build.py` writes the trial's pieces
  (`west_trunk_vale_n`, `west_trunk_vale_s`). Unset, the builder writes the config without them, byte for byte (checked).
  `WT_FLOW=north|south` picks the trial (t4n or t4s); `WT_PARTS=vale,dam` adds trial 2's moraine.
- Numbers: `measure.py` (`python3 studies/layout/west_trunk_river/measure.py RUN.npz [--ref BEFORE.npz]`;
  `--soil FILE` for land capability in the grain box).
- Runs were made with the strait-only variant of New Vanton (`NV_PARTS=strait`).

## How much water there is (measured before building anything)

The river's size has to follow from the water. "Natural flow" is runoff summed down the run's own flow paths; the width
is the map's river ladder (`run.river_boost`, then 7 x the square root of flow).

| Measure, before | Whole map | Northwest region runs, seeds 0 to 2 |
|---|---|---|
| All of West's lee basins together | 384 km2, 1.71 m3/s | 383 to 399 km2, 1.85 to 2.0 m3/s |
| One river taking every one of them (the hard ceiling) | **38 m** | 40 to 42 m |
| Today's biggest lee river | 157 km2, 0.76 m3/s, **17 m** | 135 to 167 km2, 0.70 to 0.79 m3/s, 15 to 18 m |
| Where the water comes from | range slopes west of x -66: 75 km2 give 0.86 m3/s | the same, 0.9 to 1.0 m3/s |
| The dry lowland east of x -66 | 309 km2 give only 0.87 m3/s (0.08 to 0.12 m of runoff a year) | the same |

- The wet part of the lee is a strip only 2 to 4 km wide on the range's eastern slopes. Today's river already takes
  most of it. The rest of the lee is dry lowland, so a bigger basin adds very little water.
- A real single trunk would need every basin from the strait to the south upland to join. Nature gives no reason
  for that on a coast that slopes to the sea on two sides. A realistic catchment is about 60 to 70% of the ceiling:
  about 1.1 to 1.2 m3/s, a river of about 25 m. That was the honest target.
- Trap: the small `nv_trial` box reads the lee about twice as wet as the whole map (0.9 m of rain against 0.49 m). It is
  fine for shapes, wrong for flows. Every flow here is from the `northwest` box or the whole map. Both read 0.49 m.

## The trials

![trials](basins_trials.jpg)

1. **t1, a soft vale with a low moraine** (nv_trial box). A belt of soft mudstone along the range's foot, meant to
   drain south into today's river like the Vale of York into the Ouse. A low moraine on the bay shore was meant to close
   its north end, as moraines turned the Derwent inland in the Vale of Pickering. Result: almost nothing changed. A
   spur across the vale at y -24 split it in two. The north half kept draining north straight through the moraine.
2. **t2, a bigger moraine** (110 m to start, harder bouldery rock). On the northwest box the northern streams again cut
   through it (seed 0). **Two failures on the same idea, so that line was stopped.** Why it fails: the northern streams
   are 1 to 3 km from the bay and the junction is 6 to 8 km south. Rivers exist before the barrier rises and cut down
   as it rises: antecedent rivers, as the Columbia and the Arun cross their ranges.
3. **t3, a different approach: a let-down vale draining north** (a half-graben along the range-front fault, like the
   Vale of Clwyd and the Vale of Eden, painted after the range so it rises slower). Its north half wore below the
   long-term sea level and flooded into a sea inlet 5 km long, eating about 7 km2 of land. Rejected. Its river was
   smaller (0.62 m3/s).
4. **t4n, the same vale with more uplift** (0.06 in the north, 0.09 in the south). It works as a landform: one long
   flat-floored vale under the range, its river running north 15 km to the bay at the strait's eastern end. On the
   region box it took 0.74 to 0.90 m3/s (16 to 20 m) against 0.70 to 0.79 before: **no clear gain across seeds**. On the
   whole map, smaller than before (below). It runs along the grain land's western edge, not across it.
5. **t4s, the vale's north end held high from the start.** Today's river turns north and crosses the middle of the grain
   land to the bay (169 km2, 0.78 m3/s, 17 m). The route matches the ask, but it gains no water, and the northern
   slopes (0.4 m3/s) still reach the bay by themselves. One seed only.

## t4n against before, whole map (64 m)

![closeups](closeups_before_after.jpg)

(The close-ups are the northwest region run, seed 0: West at 60 km, the grain side at 30 km and the new mouth at 12 km.
A 15 to 20 m river is one pixel wide at these scales.)

| Measure | Before | t4n (PROPOSAL) | Held? |
|---|---|---|---|
| The lee's biggest river: basin, natural flow | 157 km2, 0.76 m3/s | 113 km2, 0.70 m3/s | **no, smaller** |
| Its ladder flow and width at the mouth | 5.8 m3/s, 17 m (river step: 16 m) | 4.9 m3/s, 15.5 m (river step: 15 m) | **no** |
| Where it meets the sea | head of the east-coast sound, x -56.2, y -23.1 (an estuary) | the bay at the strait's eastern end, x -68.5, y -30.8 (no estuary, no delta) | |
| Length of the main stem above 0.12 m3/s natural flow (where the ladder starts) | 15.7 km | 14.8 km | |
| Where it crosses the grain land | at x -58, y -22: 16 m | does not cross it | **no** |
| All lee basins together (the ceiling) | 1.71 m3/s, 38 m | 1.48 m3/s, 34 m | less rain on the lowered foot |
| Flat ground in the grain land (slope under 5%, under 150 m) | 107 km2, 0.49 m of rain | 96 km2, 0.49 m | **no, -11%** |
| Flat ground, whole inner-sea side | 117 km2 | 108 km2 | **no** |
| Land capability in the grain box (soil stage) | 177.6 km2 arable (0.2 prime, 23.9 good, 153.5 fair), 24.9 pasture | 186.1 km2 arable (0 / 24.1 / 162.0), 16.1 pasture | yes, +8 km2 fair |
| West's summit | 1,604 m | 1,576 m | -28 m |
| West, all pieces | 1,153 km2 | 1,154 km2 | yes |
| River at New Vanton's basin head | 14.0 m | 12.3 m | **no** (also 15 to 13.5 m on all three region seeds) |
| River beside the city | 42.7 m | 41.1 m | yes |
| Narrows | 0.77 km wide, 40 m deep | 0.90 km, 44 m | slightly changed |
| Basin, inside its old shore | 18.9 km2 | 19.1 km2 | yes |
| City peninsula, median and top height | 78 m, 481 m | 77 m, 481 m | yes |
| Strait | open, 6.1 km, pinch 0.51 km | open, 6.1 km, pinch 0.46 km | yes |
| Harbour score at today's mouth (best within 3 km) | **0.824, 3rd on the whole map** | 0.764, 32nd (its river is gone) | **no** |
| Harbour score at the new mouth | 0.682, 271st | 0.733, 78th | |

Per-land figures (`studies.planet.atlas`, km2 and highest m):

| Land | Handoff table | Before (this run) | t4n |
|---|---|---|---|
| North | 1,125, 1,664 | 1,122, 1,661 | 1,130, 1,664 |
| West | 1,057, 1,611 | 1,052, 1,604 | 1,052, 1,576 |
| New Vincentia | 13, 405 | 12, 405 | 13, 400 |
| East | 3,415, 1,777 | 3,411, 1,802 | 3,446, 1,809 |
| South-west | 1,231, 1,859 | 1,231, 1,859 | 1,231, 1,859 |
| Kostati chain | 116, 605 | 115, 618 | 116, 619 |
| Kostati | 99, 725 | 99, 713 | 99, 699 |
| South | 623, 1,220 | 624, 1,191 | 626, 1,246 |
| Outer ring | 142, 278 | 142, 279 | 141, 280 |
| Middle island | 19, 109 | 19, 109 | 19, 109 |

Changes outside West are run-to-run noise in the erosion kernel (the trial touches only West's lee).

## Checked against real rivers

- Today's river: 157 km2 on the map stands for about 2,760 km2 at full size (the map is drawn at 1:4.2). It carries
  5.8 m3/s on the ladder, about 0.07 m of runoff a year over that area. Rivers of that size under a wet range head in
  a dry lee: the Touchet River under the Blue Mountains (about 1,900 km2, roughly 6 to 8 m3/s) and the Walla Walla
  (about 4,500 km2, roughly 15 m3/s). Both are 15 to 25 m wide in their lower courses. These figures are from memory
  and not checked against a source. **17 m is honest for this basin and this rain.**
- The Ouse at York (about 3,300 km2, about 50 m3/s, about 45 m wide) drains the wet Pennines, with 1 to 2 m of rain on
  its heads. West's range gives its lee nowhere near that, so a 40 m river here would need invented water.

## What looks unreal or weak

- **The gain is not there.** Across three region seeds the river is 16 to 20 m against 15 to 18 m before. On the whole
  map it is smaller. Rearranging the lee's drainage moves the same water about; it does not add any.
- **t4n gives up the best feature the lee already has.** Today's river ends at the head of the east-coast sound, in a
  drowned valley that is the 3rd-best harbour site on the whole map. t4n takes the river away from it.
- **Flat ground falls by about 11%.** The vale's floor is flat, but it lies west of the grain box, and the lowered range
  foot gets less rain and sheds less sand onto the lowland.
- **It costs New Vanton.** The river at the basin's head loses about 12% of its width (about a quarter of its flow) on
  every run. The vale's north end lies 2 to 3 km from the strait's breach and probably takes part of that river's catchment (not traced). The
  narrows came out a little wider and deeper on the whole map.
- **West's summit fell by 28 m** on the whole map (1,604 to 1,576). The vale is painted after the range, so the range's
  eastern foot rises more slowly.
- **The modelling shortcut.** A moraine is a young feature, about 20,000 years old. The model can only make it as a
  block that rises over millions of years, so the rivers come first and cut through it. At 64 m a barrier that
  arrives late cannot redirect a river.
- The vale reads well as a landform: a long straight-sided valley under the range, like the Vale of Clwyd. If Nick
  likes the look, it could come back at the 8 m level as a valley without moving any water.

## What would honestly give a bigger lee river (not built; for Nick)

- **Take the range's wet interior valley across to the lee.** The long valley inside the range behind New Vanton's basin
  (x -76 to -69, y -30 to -24, with the small lakes) carries 0.6 to 0.7 m3/s from the wet side. Through a gorge east
  across the range it would join the lee river: about 1.4 m3/s, a river of about 30 to 33 m. Real cases: the Columbia
  Gorge, and rivers that rise behind a range and break through it, like the Arun or the Rhine at Bingen. The cost: it
  takes the river at New Vanton's basin head and part of the basin's sand, and it cuts a pass through the range Nick
  likes. Nick's call.
- **More rain in the lee.** The lee sits on the climate model's dry floor (0.38 of the background rain). Another session
  is working on the climate. A lee at 0.6 to 0.7 m of rain, like Canterbury or East Anglia, would add 30 to 50% to every
  lee river.
- **Make today's river's mouth the feature.** At 8 m, give the existing river a real estuary at the head of the
  east-coast sound, with mud flats, salt marsh and a tidal reach. The Humber, the Exe and the Deben are estuaries far
  bigger than their rivers. That gives the grain land a port and a river mouth at no cost in water.

## Files

- `measure.py`: every number above. `basins_trials.jpg`, `closeups_before_after.jpg`: the pictures.
- Runs are in `out/` (not in git). To rebuild one:
  `NV_PARTS=strait WT_PROPOSAL=1 WT_FLOW=north python3 studies/layout/outer_shapes/build.py`, then
  `VANDIR_SET="run.seed=N" VANDIR_TAG=_t4n_sN python3 -m sim.planet full northwest`.
  Without `WT_PROPOSAL`, the same commands give the "before" runs.
