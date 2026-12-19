# Iteration plan: the regional pass (M3), run with Nick away

Approved by Nick on 19 December 2026 ("Yes. Go for it."); his answers to the questions at the end are in
`DECISIONS.md` under that date. Where the work stands is in `HANDOFF.md`; the full item list is
`studies/layout/world_checklist.md` (168 items, 42 ticked, 111 first built at 8 m) with homes and test tiles in
`studies/layout/interest_plan.md`.

## The goal

- Every land at 8 m with its water, coast, soil and plants, good enough that a random drop lands somewhere that
  reads as a real place.
- West first, because New Vanton is there and the recipe is furthest along. Then the other lands with the same recipe.
- The 64 m whole map stays exactly as it is unless Nick says otherwise.

## How each iteration runs

1. Build on one small tile first.
2. Measure against named real places (numbers, not looks alone).
3. Make the pictures: 64 m beside 8 m, an oblique view, and ours beside the real place.
4. A second agent reviews it cold, as a critic, without my conclusions.
5. Pass: merge, `pytest`, commit, push, update `HANDOFF.md`. Then scale to the whole land.
6. Fail twice on the same problem: park it, write down what was tried, hand it to a fresh agent with a different
   approach, and move to the next item so nothing waits.

Checks every iteration must pass before it is merged:

- `pytest` passes.
- The 64 m map is unchanged (`python3 -m studies.region.same`).
- No strait: West's mainland is one piece, harbour narrows 0.7 to 0.8 km, basin 16 to 17 km2.
- Tiles join: at least 98.8 % of seam cells within 1 m.
- Every side session's starting commit is checked before its pictures are shown.

## The iterations, in order

| # | what | first tile | passes when | size (estimate until measured) |
|---|---|---|---|---|
| 0 | **8 m third cut** (DONE 19 December, third and fourth cuts merged): fine relief from our own engine built into the 8 m pass | harbour, range coast | median slope moves from 17 towards the real 21 to 27 degrees (Vancouver Island, Oregon Coast Range, Big Sur, Paparoa); lakes no larger than at 64 m; trunk river back on its line | finishing now |
| 1 | **All of West's ground at 8 m** (RUNNING since 13:00 UTC on 19 December, six tiles), tile by tile, resumable | the two tiles above | every seam passes; one joined picture of West; per-tile numbers | about 1 to 1.5 hours a tile, 10 to 12 tiles |
| 2 | **West's water**: small rivers from 8 m flow, floodplains, lakes, falls at rock steps, tidal mouths, and the estuary for the dry-side river | dry-side river mouth; harbour head | river widths and falls match the 64 m flows; valley cross-sections by rock (V in greywacke, flat floors in shale); river long profiles inside the real range of steepness | 1 worker, about half a day |
| 3 | **West's coast**: cliffs by rock and wave exposure, beaches, spits, tidal flats and marsh from the 3.5 m tide at New Vanton | harbour; open west shore | cliff heights and beach widths against Oregon and Vancouver Island's outer coast; flats against the Bay of Fundy's smaller arms and the Wash scaled to our tide | 1 worker, about half a day |
| 4 | **West's soil, plants and farmland at 8 m**, with climate that follows the 8 m ground (slope facing, fog belt, valley frost) | New Vanton's grain land; the range's wet side | plant belts and treeline against the Olympic Peninsula and Vancouver Island; farmland share against Willamette and Saanich; the known flaws below closed | 1 worker, about half a day |
| 5 | **West drop test**: 20 random drops, each with a report card and a view; a rendered preview of West; New Vanton's harbour at 20 m | all of West | Nick looks at the drops | a few hours |
| 6 | **North**: ice forms (cirques, troughs, hanging valleys, moraines, fjord sills), today's snow and plateau icefield | North's plateau and one fjord | fjord depth, wall angle and trough width against Sognefjord arms, Milford Sound and Lyngen; bare rock near Vestland's 15 % | starts beside 2 to 4 in its own cloud session |
| 7 | **East**: fine relief for dry country, karst on the limestone, the crater at spot B, the missing cones (as a proposal only: they need the 64 m map) | East's dry limestone hills; the crater box | badland and wadi density against Tabernas, Bardenas Reales and the Negev; crater shape against Meteor Crater and Tswaing | its own cloud session |
| 8 | **The south**: South-west (lava ages, the salt lake's water balance), the Kostati chain (reefs, a bottle harbour try, atoll rims), South, the outer ring, the middle island, New Vincentia | one tile per land | each against its analogues in the checklist | one or two cloud sessions |
| 9 | **Rock detail and showpieces**: columnar basalt, tuff chimneys, granite domes, chalk scarps; the falls, hot-spring terraces, the outburst gorge | one study each | one picture each, beside its real place | last |

Known flaws that get closed inside these iterations:

- River profiles too hollow and valleys too V-shaped at 8 m (iteration 2).
- The "barren" farmland rule does not yet use the bare-rock fix: 333 km2 on North (iteration 4, then 6).
- No fire-kept prairie openings on West's grain land, as on the Willamette and Saanich before farming (iteration 4, proposal).
- Treeline 100 to 200 m too high on the outer coast (iteration 4).
- North's bare rock 22 % against Vestland's 15 % (iteration 6).

## What I do without asking

- Anything at 8 m that is on the checklist, shown as a labelled proposal with pictures.
- Settings in the `region`, vegetation, soil and coast blocks that leave the 64 m map unchanged.
- Bug fixes, tests, measurements against real places, studies.
- Starting, checking and closing extra cloud sessions.
- Commits and pushes to the working branch, the draft pull request, `HANDOFF.md`, `DECISIONS.md` rows for rulings
  already given.

## What I prepare but do not apply

- Anything that changes the 64 m whole map: layout builders, plates, rock, climate. I build it on a region run,
  make the before and after picture, and queue it as one batch for Nick.
- Names, lore, and text of `BRIEF.md` (I keep a list of the out-of-date sections with suggested wording).
- Blocks at scale, the PC half of M1, hosting and storage.
- Deleting anything. The strait.

## Choices I make provisionally, and show both ways

Where two honest options look different at a glance, I build both on the test tile, carry on with my default so
work does not stop, and show both when Nick is back. Switching later costs computer time only.

## How the work keeps going

- One heavy 8 m job at a time on this machine (each takes 5 to 7 GB of its 15 GB), with light workers beside it.
- Other lands run in their own cloud sessions on their own branches. Big map files never go into git: each
  session sends back code, settings, numbers and pictures, and the tiles can be rebuilt from those anywhere.
- This machine has restarted twice. Runs save their state and resume to the same ground; everything is pushed
  at each merge.
- I set hourly check-ins for myself so the work does not sit idle between worker reports.

## How I report

- One short bullet report per finished iteration, with one to three pictures.
- `HANDOFF.md` kept current, so any new session can pick up.
- A running list of questions for Nick at the end of each report, each with the default I used.

## Questions put to Nick (my default in bold)

Answered on 19 December: 1 North and East next; 2 yes to both; 3 hold the batch; 4 as many sessions as needed;
5 not answered, so the default stands.

1. **After West's ground is done, which lands next?** **North and East at the same time, each in its own cloud
   session**; or one at a time; or a different order.
2. **Fine relief where our engine is not yet the best.** East: **use the collage of real detail from several
   dry places (scored 9 of 10 against 5 for our engine) as provisional, and keep working on desert floods in our
   engine beside it**. North: **keep the 64 m ice-carved ground and add ice forms on top** (nothing scored
   higher than the untouched ground).
3. **Changes that need the 64 m whole map** (East's missing cones, 16 km2 of South-west still labelled sea
   floor, anything else found). **Hold them as one batch with pictures for Nick**; or let me rebuild the whole
   map once when the batch is ready and show it after.
4. **How many extra cloud sessions at once?** **Up to three.**
5. **Where to stop.** **Maps, oblique views and drop reports for every land; no blocks**; or also write one 1 m
   test tile of West as blocks for the PC.
