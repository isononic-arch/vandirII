# Handoff, 18 December 2026

For the next session. Read `BRIEF.md` first, then this, then the two "Settled by Nick" tables in `DECISIONS.md`.
Delete or rewrite this file when it goes stale; rulings belong in `DECISIONS.md`, not here.

## Where things stand

- Branch `claude/serene-faraday-prwcpv`, draft pull request 1 on `isononic-arch/vandirII`. Everything is pushed.
- The whole map exists as a simulated draft at 64 m per pixel: tectonic design, erosion, a sea-level cycle, ice ages
  north of 43 N, rivers, coral, climate. Nothing is built at 8 m or 1 m yet, and no blocks exist.
- Last whole-map run (64 m): 7,984 km2 of land, highest point 1,859 m.

| Land | km2 | Highest m |
|---|---|---|
| North | 1,125 | 1,664 |
| West | 1,057 | 1,611 |
| New Vincentia | 13 | 405 |
| East | 3,415 | 1,777 |
| South-west | 1,231 | 1,859 |
| Kostati chain | 116 | 605 |
| Kostati (big island) | 99 | 725 |
| South | 623 | 1,220 |
| Outer ring | 142 | 278 |
| Middle island | 19 | 109 |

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
- Check: `pytest` (about 90 seconds; 72 pass, 1 skipped, 1 expected failure that now passes).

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
`studies/layout/world_checklist.md`. New Vanton keeps its harbour with no strait to the inner sea. The PC test is not pressing.

## Owed work

1. The height test on Nick's PC (M1): does a world from y -64 to y 2031 run smoothly, and what does it cost in storage?
2. The squeeze of the deep sea floor into 127 blocks so it keeps relief (proposal in `DECISIONS.md`, not built).
3. New Vanton at 20 m and finer: the harbour rebuild and the strait.
4. Rivers under 10 m wide still follow the erosion model's cell path; braids, deltas and tidal mouths are switched off.
5. The tool comparison against Landlab and fastscapelib that the brief asks for.
6. Brief sections that are out of date (listed in `DECISIONS.md` under the 17 December table).
7. Soil on bare high ground.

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
- `land_id` in a run file is offset by one against `lands`; trust `numbers.csv` for per-land figures.
- Agents cannot use git worktrees here. Give each worker a scratch clone in `/tmp`, have it commit on a local branch,
  then fetch and merge that branch.
- Nick asked not to be reminded about making the repository private.

## Working with Nick

- He wants realism above all, shown in pictures, with real places as analogues.
- He likes clarifying questions, asked before work starts, and long autonomous stretches once the direction is clear.
- His agent tiers: lead on the top model at high effort; reasoning workers and critics one tier down; high-volume
  workers and side jobs on the small models at low effort. Cap how many run at once.
