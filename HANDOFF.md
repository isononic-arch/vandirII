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

- `sim/region.py`, `studies/region/`, the `region:` block in `config/planet.yaml`: the 8 m regional pass (L1), second
  cut. `python3 -m sim.region west harbour` (22 km, about 42 min, 6.6 GB) or `range_coast` (16 km, 22 min, 4.3 GB). It
  needs `out/planet/L0_64_presea.npz`, written when the whole map is run with `VANDIR_CHECKPOINT=1`. The harbour holds
  its shape (narrows 771 m, basin 16.43 km2); summits within 0.7%; tiles agree at their seam (99.1% of land within
  1 m). The second cut cured the fake lakes on valley fills (7.4 to 1.43 km2 on the harbour tile; the 64 m map has
  1.16), the wave-cut skirt round sheltered headlands (waves now scale with fetch), the furrows on drowned floors
  (a mud drape) and the narrow floodplains (width in metres). Still wrong: slopes too gentle (median 17 degrees
  against 21 to 27 real), the trunk river south of the harbour wanders off its 64 m line in two threads, straight
  creeks on filled flats. All of West would be six tiles, about 4 to 5 hours, one at a time.
- `studies/relief/`, `config/relief.yaml`: the fine-relief study. On wet river-cut ranges (West) the engine alone
  gives realistic 8 m detail (7 of 10 measures inside the real range; median slope 12.7 to 19.7 degrees) with 8 m
  failure angles per rock, channel heads near 2,000 m2, nonlinear creep and faster cutting on small streams; on dry
  East it does not (5 of 10; borrowed real detail gets 9), on North nothing beats the ice-carved 64 m ground. Noise
  loses everywhere. The kernel has the two new parameters, off by default. Nick's ruling "Our engine" covers West;
  East and North are his call when we get there.

- `sim/chain.py`, `studies/chain/`: one command, `python3 -m sim.chain`, runs the ice-age step, coast, soil,
  vegetation and land capability in order, each reading the others (about 245 s, 4.1 GB; `--tides` to solve the
  tides again, 8 minutes more; `python3 -m sim.chain point X Y` for a drop report). Wired, vegetation takes the
  soil's bare rock, peat, lava and shore materials as given. The first wiring made far too much bare rock; the cure
  (a wall share inside each 64 m pixel, thin soil capped, ice scour only under thick ice in the map's ice record,
  plants on the ground between outcrops) brought North from 41.7% to 22.1% bare rock and scree (Vestland: 15.3%),
  West to 5.3%, East 5.9%, South-west 6.2%. A new community, `cool_coast_steppe` (the Patagonian coast, Central
  Otago), takes cool, mild-winter ground under about 0.4 m of rain (67 km2). All proposals.
- The map's ice record says the ice covered 761 km2 of North and 80 km2 of East's range, and only 3 km2 of West.
  West's dry lowland is therefore deep soil on shale ("arable good"), not stony till, and a drumlin plain near New
  Vanton has no ice to make it. Earlier notes that say otherwise were written from a stand-in for ice cover.

Whole map, late on 18 December: rebuilt with the climate fixes on (Nick: "I say yes"), the inner-sea tide at 2 m and
South-west's young lava labelled as lava. The map before that is kept in `out/planet/before_climate/` for
comparison. Tides, coast, soil, vegetation and land capability were re-run on it with `python3 -m sim.chain --tides`
(finished 01:30 on 19 December; the tide solve took over an hour while sharing the machine, 8 minutes alone). Tide
on the new map: New Vanton 3.5 m, the inner sea 2.3 m, the fault strait 2.8 m with 1.5 m/s, South 0.8 m. Land
capability on West: 130 km2 prime, 229 good and 182 fair arable of 1,082. Files in `out/` dated before 23:00 on
18 December are from the old map.

Merged on 19 December: soil, plants and farmland on 8 m tiles (`python3 -m sim.tile_chain TILE.npz`, settings in
`config/fine.yaml`, notes in `studies/chain/README.md`; about 10 minutes and 2.8 GB for the harbour tile; outputs in
`out/fine/`). It adds Garry oak savanna and camas prairie from natural causes only (a quarter of the dry lowland on
the range-coast tile), a fog belt, and warmth and rain that follow the 8 m ground while keeping the 64 m means.
What it found: at 8 m the harbour tile's farmland is less than half what the 64 m map says (prime 1.5 % against
3.7 %, good 3.1 % against 9.0 %), because real slopes show (median 29 degrees at 8 m against 13 at 64 m; Clayoquot
is 30); West's forest limit is set by rock and heath, not cold; most of the dry grain land lies east of x -66,
outside the two tiles built so far.

Merged on 19 December: the 8 m THIRD cut (`studies/region/README.md` "Third cut"; final tiles
`out/region/L1_harbour_v3_g.npz` and `L1_B_v3_hold.npz`; `L1_harbour_v3.npz` is an earlier, unfixed run). Median
slope on the range coast 25.0 degrees (real 20.7 to 27.2), river concavity 0.45 (real 0.25 to 0.52), harbour
narrows 739 m, basin 16.69 km2, no strait, trunk river on its line. Costs: harbour tile 100 minutes and 7.0 GB,
range coast 46 minutes and 4.6 GB. NOT ready for all of West: gentle ground is dissected like hillside (a bog
went from 3.1 to 13.3 degrees; the farmland fall reported from the 8 m soil maps is partly this flaw), too many
faces stand at the failure angle (90th-percentile slope 44 degrees against 36 to 40), and tiles do not match in
their overlap (75 % within 1 m), so a plain blend would ghost valleys. The fourth cut is on these.

Merged on 19 December (9e1bb18): the 8 m FOURTH cut (`studies/region/README.md` "Fourth cut"; tiles
`out/region/L1_harbour_v4.npz`, `L1_B_v4.npz`; 207 tests; fingerprint SAME).
- Gentle ground stays gentle: on ground under 5 degrees at 64 m, the harbour tile is 72 % under 5 degrees with a
  median of 3.3 (third cut 32 % and 9.0; Saanich 79 % and 3.0, Willamette 80 % and 2.6).
- Range coast: median slope 20.5 (real 20.7 to 27.2), 90th percentile 42.9 (real 36 to 40), drainage density 4.68
  per km (real 5.6 to 7.0, worse than the third cut's 5.25), valleys still V-shaped.
- The catchment-cut join (`python3 -m sim.region join OUT A B --box ... --cut`): 99.4 % of joined land within 1 m
  of its source tile, no ramp on the cut, 1 of 32 channels broken, 44 s.
- The runoff fault is fixed (`Whole.runoff` calls the climate as `sim/planet.py` does; the last routing uses runoff
  from the finished 64 m ground). Flows against 64 m: 1.11 to 1.19 (were 1.16 to 1.25). The two v4 tiles above
  were eroded before the fix; every new run has it throughout.
- Harbour: narrows 748 m, basin 16.77 km2, no strait (`studies/region/strait_check.py`: lowest pass 222.9 m).
- Cost: harbour 95 minutes and 7.3 GB, range coast 51 minutes and 4.7 GB.
- Open: drainage density, the steep tail, V valleys, straight creeks on flats (20 % straight against 10 % at 64 m),
  regular stripes from hard beds on some faces, the 0.68 km2 lake's outline (0.91 km2), the trunk confluence 300 to
  700 m off its 64 m place.
- For Nick's 64 m batch: the granite knob at (-81.8, -28.4) is already 35.5 degrees at 64 m (Mount Finlayson would
  be 20 to 25), and the 64 m map's own 90th-percentile slope on the range is 34 degrees; the 8 m pass cannot undo
  either.

Merged on 19 December (e8b9933): iteration 1's fixes to the 8 m pass, and the first of West's six tiles checked
(`out/region/L1_west_1_v4.npz`, box -94,-72,-46,-23; 212 tests).
- A river entering a tile now puts its water four 64 m cells down its own 64 m course (`region.inflow_steps`),
  with a check (`python3 -m studies.region.inflow_check`). `west_1` was built before it: every inflow there is a
  creek of 0.02 to 0.05 m3/s, so it was not re-run. `west_2` started before the fix; its inflows are measured when
  it ends and it is re-run if a trunk over 1 m3/s was starved. Tiles 3 to 6 have the fix.
- The ice context box stops at the map edge on every side (tiles south of y 117 failed before).
- Summit clip (`region.summit_clip`): no 8 m ground above 1.008 x the 64 m summit within a kilometre. `west_1` had
  a 16-cell spire 2.2 % above its summit; the tile is re-finished from its sea state after `west_2` (old files kept
  as `*_first`). It is a hard cut: look for a flat table on that spire.
- Channel heads at 18 degrees (was 25), hard beds that vary in thickness and pinch out, the mosaic
  (`python3 -m sim.region mosaic OUT --box ... L1...`).
- `west_1` on the harbour box: narrows 755 m (64 m: 776), basin 16.48 km2 (16.51), no strait (lowest pass 261 m),
  summits +0.4 to +0.8 %, trunk flow 1.08 of the 64 m map, gentle ground 70.3 % under 5 degrees, slope median 24.4
  and 90th percentile 43.6 (real 36 to 40: still open), drainage density 5.49 per km (real 5.6 to 7.0), the
  0.68 km2 lake at 34.0 m (64 m: 34.0). 69 minutes, 7.5 GB.
- `strait_check` now needs a far water body of 1 km2 or more (rock pools fooled it).

Merged on 19 December: the West test tile as blocks (`python3 -m render.tile write|verify|pictures`, settings in
`config/tile.yaml`, notes in `studies/tile/README.md`; 4 x 4 km on the harbour's south shore, 100 region files,
540 MiB, written in 396 s; read back correct in our decoder and in Paper 26.3-277). The hand-over sent to Nick
(`out/testtile/`) was built on the earlier `L1_harbour_v3.npz`; the rebuild on the final third-cut ground,
`out/testtile_v3g/` (zip `west_test_tile_regions_USE_THIS.zip`, its own README), was sent to Nick the same day
as the one to use: decoder read-back right, 308 of 308 Paper checks right. Its shore differs (the low ground at
the river mouth is land again). Rebuild after the fourth cut too. No trees.

Still running when this was written (check before starting any of them again):

| Work | Where | Branch |
|---|---|---|
| ALL OF WEST'S GROUND at 8 m with the fourth cut (iteration 1): six tiles `west_1` to `west_6` one at a time, about 11 hours from 13:00 UTC on 19 December, then seven strip joins and a mosaic script | worker clone `/tmp/work_region4` (its `out/region` is the lead's) | local `m3/region4` |
| North at 8 m: ice forms, today's snow and ice (iteration 6), started 19 December | cloud session `session_01EjhtbwYAEusEzzfe1TJJWb` | `claude/m3-north` |
| East at 8 m: real-detail collage for dry country, desert floods in our engine, karst, the crater (iteration 7), started 19 December | cloud session `session_01EjhtbwcLFwtJ3Mv63yc1XD` | `claude/m3-east` |
| West's water at 8 m (iteration 2), started 19 December | cloud session `session_01Ejhtbv83t63BMYGyPrSbPi` | `claude/m3-west-water` |
| West's coast at 8 m (iteration 3), started 19 December | cloud session `session_01EjhtbyH5vwFAVFdGhM8Au8` | `claude/m3-west-coast` |
| South-west and South at 8 m (iteration 8), started 19 December | cloud session `session_01EjhtbuuhUWS8ZcKctTr68q` | `claude/m3-southwest` |
| The Kostati chain, outer ring, middle island and New Vincentia at 8 m (iteration 8), started 19 December | cloud session `session_01EjhtbyHgf6quMPutSbmLPp` | `claude/m3-islands` |
| Rock fabric at 8 m: structure-controlled relief on bare rock (beds, joints, ledges), a fresh approach after three failed rule-based tries at North's fjord walls; started 13:15 UTC on 19 December, brief `studies/sessions/rock_fabric.md` | cloud session `session_01EjhtbtsHbB83WQy3zNXVSh` | `claude/m3-rock-fabric` |

North's state on 19 December, 10:30 UTC: its first all-of-North run (commit 32f4892 on `claude/m3-north`) was made
on the off-base map and before the lead's review reached it. It is development only: do not show or merge it.
The session is now rebuilding on the agreed map and reworking one fjord tile (cirques only at valley heads, the
rows of bumps, wall gullies and cliff bands, ragged lakes).

East's state on 19 December, 11:30 UTC (`claude/m3-east` at 771ba4a, on the agreed map, NOT merged):
- Passed: the seam between two East tiles (99.4 % of land within 1 m); the crater's shape (1,240 m across, depth to
  width 0.13, rim 42 m, walls 33 degrees, against Meteor Crater, Tswaing, Wolfe Creek and Lonar).
- Not passed by eye: the dry hills. The real-detail collage (B) turns the 64 m map's branching valleys into lumps
  with ponds on dry hills; beside sharp 10 m panels (Diablo Range, John Day) our own kernel (A) reads more real.
  The score "B 10 of 11" was against blurred 25 to 30 m data. Ordered: a third recipe C (kernel network as the
  skeleton, real detail only as hillslope texture), sharp yardsticks only, dolines without rims, a ragged crater
  apron, lobed lava flows on the cone picture. All of East (31 tiles, about 16 hours one at a time) waits for the
  fourth cut and the lead's pass.
- All five other side sessions confirmed the agreed map (fingerprint SAME) before building.
- Found by West's water session: `Whole.runoff` in `sim/region.py` calls the climate without the climate proposal,
  `pad_km` and `origin` that `sim/planet.py` uses, so the 8 m pass erodes with the old climate's runoff. The
  fourth-cut worker is fixing and measuring it; the fourth-cut tiles finished before the fix do not have it.

North's fjord tile, reworked on the agreed map (45a352a, reviewed 12:00 UTC, NOT merged): passes on craters gone,
ragged lakes, trough numbers and the seam (99.94 %); does not pass on soft walls and high ground (gullies wander,
no cliff bands), diagonal streaks south of the long lake, 64 m staircases on one lake shore, too many deltas (51).
Ordered: gullies along true fall lines (rule against a short kernel run), a sharpness number against real 10 m
ground, the notch, then the plateau tile; a draft of all of North is allowed after that (3 minutes a tile).

Side sessions' first tiles, reviewed by the lead by 13:35 UTC on 19 December (none merged yet):
- North (1249bd5): shores, deltas (5 a tile), cirques pass; walls fail by eye a third time (clean chutes on a smooth
  wall; a 12,000-year kernel run softens them: sharpness 0.10 against the rule's 0.22 and real 0.22 to 0.37), so
  wall texture went to the rock fabric session. North keeps: plateau (lakes 1.8 per km2 against real 2.2 to 3.8,
  knobs 6.7 m against 8.7), the draft of all North. The diagonal streaks at (-74, -62) are broad-band (150 to 700 m)
  in the 64 m ground; two 8 m filters moved summits 5 to 10 m and are parked (`sim.iceforms.notch64`).
- South-west and South (361d01a): keep the salt lake water balance (big lake 3.08 km2, 29 m deep, 11.7 m below
  its 64 m spill; the small lake is a playa), lava ages flow by flow, `region.relief.k_factor=30` for South-west
  (Langbein and Schumm), cones in fissure rows, fans 5.5 degrees. Fails: the old shield flank is smooth beside
  Kohala and Tenerife south; cones merge into lumps; age units are blobs. Fresh lava is 50 km2 on one tile (plan:
  20 to 40 for the land): kept, noted for Nick. The session also has South's plant faults (no community for hot
  steep karst, round patches 3 to 4 km across, mangrove 0.08 km2) as switched-off proposals, and fixed a fog seam
  in `sim/tile_chain.py` and `sim/veg.py` (check on merge).
- Islands (0034bca): the high island passes above water with island settings (erosion speed-up 4, creep 0.01:
  median slope 23.7 against Moorea 20.2, Tahiti 24.6, Kauai 27.0). Reef (`sim/reef8.py`) needs one round: smooth
  arcs for the rim, patch reefs under water, a sandy lagoon floor, lagoon depths checked against charts. The
  barrier lagoon goes from 100 to 250 m deep at 64 m to 27 to 36 m. The regional pass leaves 14 to 37 m hills on
  reef flats; the reef step corrects it and must be the last step on every reef land.
- West's water (2f8633d harbour tile, 0bba5eb dry-side river mouth; both on the THIRD cut, neither passed): flows
  1.00 to 1.09 of the 64 m map after re-routing, lakes at their 64 m level. Sent back on the harbour tile: tidal
  channel must widen seaward, meander belt on the trunk, 1 to 4 falls on rivers. Lead's ruling: lake level wins
  over lake outline. Dry-side estuary (5.9 km drowned reach, 2.3 m tide, widths in the Deben to Orwell band): sent
  back for a low-water channel of one width with a blunt end (size it by tidal prism), an unfilled head, a smooth
  outline with one drowned creek (drowning is geometry, not flow), regraded valley sides, a borrowed 22 m depth,
  and East Anglian yardsticks only (add Oregon's Salmon River and Nestucca, Devon's Erme and Avon).
- Found by West's water session, 14:13 UTC: `place_inflow` in `sim/region.py` puts each river entering a tile on the
  lowest 8 m cell of the first 64 m cell, which need not lie on the 64 m flow path. On the dry-side tile 1.36 m3/s
  went 12 km south to another mouth and the real valley carried 4 to 9 % of its flow. The West ground worker is
  fixed it (e8b9933, above); tiles of any land built before that commit and cut by a river at an edge are suspect.
- West's coast (50033af, third cut, not passed): open shores too ragged, sausage spits, 24 tombolos. Lead's ruling:
  the 8 m coast pass keeps its own wave-exposure scale (real Pacific 30 to 45 kW/m); `config/coast.yaml` untouched.

Second round of reviews, 14:15 to 15:00 UTC on 19 December (none merged):
- East (42e3975, then c0e076d with the fourth cut): skeleton 95.4 % (pass mark 95), ponds by water balance, crater
  in range. Sent back: rough ground in rounded patches with sharp edges (key it to rock and slope), valleys dead
  straight for 2 to 3 km at 45 and 90 degrees, real 10 m badlands finer than ours, sinkholes unchecked (1 m lidar
  of the Edwards and Kaibab plateaus). Recipe C now exists (kernel network whole, real detail as hillside texture).
  The 256 m ripple is 4.1 x background by its own corrected number; it has a local notch for it
  (`sim/finetools.notch_ripple`, default off). All of East now costs 32 hours one at a time and waits for a lineup
  on the fourth cut.
- Islands (529875e, no fourth cut yet): first tiles for atolls, the outer ring, the middle island, New Vincentia,
  and a switched-off bottle harbour (`sim/bottle8.py`). Sent back: the reef step drowns rim islands the 64 m map
  has; rims are an even 600 to 800 m band (drive them by exposure); bathtub lagoon floors; evenly speckled patch
  reefs; the middle island is a smooth dome beside Malta and Menorca. Found: summits of small steep islands rise 13
  to 27 % at 8 m with West's settings (the summit clip in e8b9933 is aimed at it; untested there).
- Rock fabric (c23a563, built on North's fjord tile): walls now read as rock (sharpness 0.16 to 0.85, real 0.66 to
  0.93 on 1 m data; spectral slope -7.5 to -3.7, real -3.7 to -4.4). Its finding: Kartverket 1 m data averaged to
  8 m is far sharper than the 10 m data North used as a yardstick. Sent back: gullies are an even comb of fall-line
  slots (real walls: few couloirs, broad buttresses, oblique ramps), slots run over the lip onto gentle ground.
  Asked for knock-and-lochan relief on gentle ice-scoured ground from the same blocks, handing basins to North's
  lake code. On West it may act only on bare rock.
- Lead's rulings to West's water, open to Nick: lake level wins over outline; 1 to 4 falls a tile where a river
  crosses a hard bed; small hollows filled as fen; the estuary's size must be derived from our shelf and sediment.

Third round, 15:00 to 16:05 UTC on 19 December (none merged):
- West's coast (f148c66, third cut; now rebuilding on 4436efe): harbour safe (739 m, 16.69 km2), tombolos 24 to 0,
  marsh by tide up valley floors, block writer reads 8 m shore classes. Sent back: ruler-straight marsh and flat
  edges and one quarter-circle, shorelines too crinkled (roughness table owed), even-band spits. Two thirds of the
  open coast is cliffed already in the 8 m ground: it checks the 64 m share first (layout or 8 m pass?). Guard:
  islets the 64 m map has stay land.
- South-west (5fcd91b): old flank fails (smooth plain with drawn ravines; right yardstick is a young dry shield
  flank such as Kohala's west, 2.46 ravines per km at 12 m, and the relief should come from the lava flows first),
  cone row fails (even pots on a straight line, no flows from them), fan not visible, lake benches over-drawn
  (Mono Lake, Lake Abert on 1 m lidar). Accepted: its own `region_over` (k_factor 30, gentle fade [1.5, 3]).
- South (b47be01, fourth cut): spine matches Mulu on dissection and steep tail, median slope 6 to 10 degrees steep
  (64 m or 8 m? it checks). Pinnacle 1 m stamp: grikes must follow straight joint sets. Three plant proposals off
  by default (`config/proposals/south_plants.yaml`); `coast_from_64` in `sim/tile_chain.py` stays off and is not
  for West (West's shore classes come from the coast session's pass).
- Rock fabric round two (1d22436): buttresses and oblique benches; still a rake on part of the wall, slots over
  the lip, too busy at the finest scale (band-by-band power owed). It now also owns the plateau's knobby relief.
- North (f9f7bea): ice forms pass (seam 99.98 % of 6.2 million cells within 1 m; lakes 7 %, 3.3 per km2; draft of
  all North in 45 minutes). The lead merges it once it holds 4436efe and sends 30 km panels. Plateau ground
  between lakes fails by eye and goes to the rock fabric session; both must use the map's joint set.
- West's water (ea125ec): seam test, flows over 1 m3/s agree within 1 % across tiles; the water stage runs once on
  joined tiles. Lead's ruling: never more than 2 m of fill to hold a lake level.
- Trap seen four times today: a side session reports "waiting for your review" while the review sits unread in
  its queue, even when sent with priority next. Answer such a report with one line naming the times of the unread
  messages.

Fourth round, 16:20 to 17:00 UTC on 19 December:
- MERGED (0f9a3ec, 214 tests): the West worker's last finish rules. The summit clip now squashes a spire into the
  last 10 m under its cap, so it stays a peak (`summit_clip_band_m`). Off gentle ground a hollow with no cause (no
  64 m lake, not dug by ice) holds no water (`clean_nocause_depth_m`): west_1 had a 6 m pond under a crest, west_2
  two ponds 16 and 19 m deep on hillsides. `studies/region/crest_lakes.py` lists lakes over 200 m with their cause.
- west_1 is FINAL: `out/region/L1_west_1_v4.npz` (16:40 UTC). Do not overwrite it. Inside the block test box only
  38 cells moved more than 1 m (the granite knob's top, 482.6 to 467.6 m against a 64 m summit of 470 m).
- west_2 is eroded and checked: summits -0.1 to +0.8 %, inflow total 1.0 m3/s (no re-run needed), lake 34.0 m
  against 34.0 m, long-wave difference 0.15 m, 89 min, 7.9 GB. Open: its flows run 1.11 to 1.31 of the 64 m map
  (trunk 7.86 against 6.39 m3/s); the worker measures how much is moved divides and how much runoff.
- No more finish-rule changes until all six West tiles are eroded (order: west_4, west_5, west_3, west_6), then
  the strip joins and the mosaic.
- Block test tile for Nick cut from west_1 final and SENT at 17:22 UTC: `out/testtile_v4/` (zip 303 MiB, README
  with six places; decoder 19,200 of 19,200 columns right; Paper 26.3-277: 381 of 381 block checks, no chunk
  errors). In the box, land under 5 degrees went from 11 to 22 % and median slope from 27 to 18 degrees against
  the morning tile; the knob is 468 m (64 m summit 470). The mca files are under `regions/region/`. Rebuild steps
  are in its README.
- East (dada941): recipe C (our network kept whole, real hillside texture under 250 m faded near channels, 52 s)
  is East's working recipe, 10 of 11 measures. Not passed by eye: patchwork, two straight slots, a yardstick range
  too wide to mean much. All of East waits for the grid-grain work below.
- NICK ON THE TEST TILE, about 17:40 UTC: the river mouth ("delta area") "looks bizarre"; he wants deeper
  close-ups and "this isometric view as much as possible". New tool `studies/tile/iso.py` (block-by-block
  isometric views of a written tile; its `iso()` function takes any raster). Views in `out/review/delta/`. What
  they show at the trunk river's mouth (block x -83150, z -27650): the 8 m ground is a dead-level table 500 m
  wide at 1.1 to 1.5 m over 30 to 80 m of fill, the river a 2 m trench of one width, an underwater wall of 6 to
  7 m at the shoreline; the plant step paints mud by a height threshold (hard-edged fingers); the block writer
  adds stone kerbs along the river, a shore ring of constant width, a sine-wave creek with a dead end, straight
  riffle bars, a blunt cut-off loop. Assigned: the ground to West's water session (delta plain, distributaries,
  creeks) and West's coast session (flats, delta front, shore band), with this mouth as their acceptance scene;
  the block writer's own faults to a worker in `/tmp/work_writer` (branch `m3/writer`). Isometric views are now
  asked of every session (`studies/sessions/COMMON.md`).
- Nick, about 17:55 UTC, narrowed it: "the coastal mudflat and beach painting looks a little strange. That's all.
  And the river has a few random squiggles not attached to anything near the bottom of the topdown. It's not one
  contiguous line." Measured on the tile: 25 water bodies besides the sea-plus-trunk one (a cut-off loop of 16,705
  blocks, a sine squiggle of 2,716, about ten creeks that stop a few blocks short of the river, a dozen shore
  specks). These two points are the writer worker's first job; a detached-water count goes into
  `render.tile verify`.
- NORTH MERGED (cf31d97, 17:57 UTC; 230 passed, 2 skipped): `sim/iceforms.py`, `sim/cirquestamp.py`,
  `sim/snow.py`, `config/iceforms.yaml`, `studies/iceforms/`. A PROPOSAL; the hook in `sim/region.py` is off and
  North's tiles are built by `sim/iceforms.py` on the 64 m ground (12 tiles, 42 min, 6.4 GB; seams within 1 m on
  99.98 % of overlap cells). The whole-map path is untouched. On a clean machine first run
  `python3 -m studies.iceforms.real lyngen lofoten jostedal milford` and `python3 -m sim.cirquestamp build`
  (about 90 s; real cirque shapes from four places, native detail 16 to 62 m, so shape, not 8 m texture); without
  them the overlap test skips. Draft of all North passed as a draft: 1,148 km2, lakes 80 km2 (64 m map: 48),
  54 cirques, one 0.38 km2 glacieret today. Not passed by eye: the plateau (jigsaw outline strokes, smooth
  ground between pointed lakes; now the scoured-ground session's) and the fjord walls (soft; the fabric
  session's). Two lowland lakes near (-40, -57) and (-45, -55) need a cause or go.
  The merge also changed `config/soil.yaml` for EVERY land (a call Nick may overrule): bare wall angle 48/54
  degrees (was 42/48; calibrated on 12 real places, error 5.6 -> 1.5 points), and thin soil counts as rough
  ground, not barren, unless the year's mean is below -2 C. West's soil and plant maps shift a little on their
  next run.
- COLD ISLAND whole-map trial (1ff7439, 829023a; not merged): with the island on, ground and rivers change on
  EVERY land, by as much as a plain seed change does (the kernel-salt trap), and the island's rain lee reaches
  North and West (West +1.1 % rain) because the rain model works in map distances, 4.2 times too long. The
  lead's ruling: with the island on every other land must be bit for bit the agreed map in every stage, or all
  8 m tiles go stale. Three answers ordered: salt replay; other lands keep the agreed rain and temperature (a
  stated simplification; the nearest land is 92 km real away); whole-grid solves (tides, waves) keep the agreed
  fields outside the island's box, with the neglected effect reported once. Suggested mechanism: the island as
  an overlay box feathered on deep open sea. Proofs before any merge: switch off = SAME; switch on =
  `studies/planet/fingerprint_outside.py` SAME and the island within a few per cent of the trial (46.5 km2,
  summit 1,013 m, a 0.79 km2 summit glacier, snowline 1,177 m). The rain model's over-long reach is a finding
  for Nick's 64 m list.
- EAST round 3 (6874ae6, 92c160e; not merged): crater at spot B 1,270 m across, depth over width 0.124, rim
  40 m, walls 32.5 degrees (between Meteor Crater and Wolfe Creek); accepted as the crater proposal once the
  valleys its apron blocked are cut through (now a silted flat) and the seam with tile 1 (97.5 % within 1 m,
  bar 98.8 %) is retried with the catchment-cut join. East's cone test is a file now
  (`studies/east/cone_test.py`, 0.29 to 0.55) and disagrees with grid grain's 0.79 to 0.82; grid grain is to
  name the difference. Badlands: proposed for East's soft rock only, after the grid-grain fix.
- WEST'S COAST (edd16d3; not merged): derivations accepted (flats by floor height and tide levels, marsh
  between neap and spring high water, cliffs only where a face exists; cliffed share of open range-front
  shore 59 % against Olympic north 50, Lost Coast 65). Not passed by eye: a shore band of one width on every
  shore (the fault Nick named on the block tile), spits as blunt 430 to 620 m lozenges, finger spikes on the
  outer cliffs. It builds the lead's `west_4` box for the exposed coast. The river mouth scene is still owed.
- ROCK FABRIC MERGED (e232011) and COLD ISLAND CODE MERGED (72a8e04), 18:55 UTC, both off by default; 245
  passed, 2 skipped. Fabric: walls only, on in `config/iceforms.yaml` `fabric.enabled`; North's fjord wall
  passes by eye (steepest 48 m 60.6 degrees against Aurland 64.7, Naeroy 68.5; couloir spacing 48 m against 48);
  North is told to turn it on for the all-North draft. Cold island: `sim/lem.c` has one marked salt-replay block
  (`VANDIR_SALT_RECORD`, `VANDIR_SALT_REPLAY`, off; `studies/planet/agreed_salts.json`, 103 salts); the island
  is an overlay box (`run.boxes.cold_island`, switch `CI_PROPOSAL` in `studies/layout/cold_island/build.py`)
  laid into the agreed build over sea deeper than 100 m. The side session's four proofs pass (off: SAME, every
  array; on: SAME outside the box; island 47.1 km2, 1,030 m). OWED BY THE LEAD before the island becomes the
  agreed map: the same two whole-map runs on this machine (7 GB each, so in a gap between West tiles), the
  chain table, and pictures to Nick. The map file here still prints SAME.
  For Nick's 64 m list from this work: the rain model works in map distances (a lee reaches 4.2 times too far;
  read in real distances the top fifth of the ground would get 20 to 45 % more rain).
- TRAP: `python3 -m render.tile verify` without `--tile` checks against `L1_harbour_v3` and reports nonsense
  (sea at y 62 in 75 %). Always pass `--tile out/region/L1_west_1_v4.npz` (a guard is ordered).
- BLOCK WRITER MERGED (a023124, 18:38 UTC; 234 passed, 2 skipped) and TEST TILE v5 SENT to Nick (18:50 UTC):
  `out/testtile_v5/` (`west_test_tile_v5_regions.zip` 305 MiB, README, pictures; the write itself was the
  worker's `/tmp/work_writer/out/tt_A`). Same box and same 8 m ground as v4; only the writer changed. Detached
  water 23 bodies -> 0 (the oxbow is the one allowed; `render.tile verify` now fails on any other over 50
  blocks); water faces open to air 82 -> 2; decoder 19,200 of 19,200; Paper 26.3-277: 382 of 382, no chunk
  errors. Shore: mud along tidal water, marsh above, sand only on exposed points; the river widens to the sea as
  one channel. Before/after isometric views in `out/review/v5/`. Still open with the worker: beaches now too
  rare (place 5 is grass to the waterline), riffles drawn as ruled bars, hill contour stripes
  (`detail.step_break_m`, off), the oxbow's fringe. Nick's "squiggles near the bottom of the topdown" are the
  creeks and the oxbow by the southern bends (the top-down map has north up).
- WEST 8 m: `west_4` done and checked (84 min, 7.1 GB; flows 1.07 to 1.17 of 64 m; lake 34.0 against 34.0 m).
  The flow excess is runoff (4 to 7 % above what the 64 m run routed), raised by the river ladder's exponent;
  catchment areas agree to 1.00 to 1.03. A rescale of `q` in the mosaic is to be proposed, not applied. Seam
  W12: 99.9 % within 1 m, but 6 of 64 channels broken across the cut: now a hard fault, to be 0. `west_5` runs.
  West's land (1,066.5 km2, x -92.7 to -39.5, y -45.1 to -4.3) lies wholly inside the six tiles (checked;
  `land_id` also marks each land's shallow sea, so do not measure land with it alone).
- DISK: 11 GB free of this session's allowance; `out/region` holds 29 GB, 20.6 GB of it `_state_*` resume
  files, most from earlier cuts. Nothing is deleted without Nick's word (asked 18:55 UTC). The West worker
  pauses its queue under 6 GB free.
- BLOCK WRITER, try 2 seen at 18:02 UTC (`out/review/writer/`): kerbs and mud fingers gone, the squiggle
  joined; still camouflage blobs on the flat, a beach rim of one width round the sheltered bay head, sand
  fields with straight edges by the river, rectangles in the river bed. Told to zone the flat by tide height.
- ISLANDS (75c2dbc, reviewed 17:45 UTC, not merged): the middle island's limestone step (`sim/lime8.py`) is not
  passed by eye (panels at different scales, barrancs 805 m apart against Menorca's 300 to 600 m, a grey shore
  band of one width round the whole island, crumpled sea floor); New Vincentia's settings accepted as the
  proposal but a rectangular shelf east of the cone has to be traced; the bottle harbour reads but its rim is one
  even arc and its gap a straight-sided channel (real: Deception Island, Molokini, Hanauma Bay), so it is not yet
  shown to Nick. The session had not read that the lead's summit squash is merged; told again.
- ROCK FABRIC (bf6c6c1): walls PASS as a proposal for steep rock only (`fabric.walls_only`, over 28 degrees);
  North merges that with its rerun. Gentle ice-scoured ground failed three times (dashed grain, washboard,
  outlined blocks) and is parked. A fresh side session takes it: `session_01Ejhtbwyzzq4WMKv6A5wDep`, branch
  `claude/m3-scoured-ground` (started from the fabric branch), brief `studies/sessions/scoured_ground.md`.
- SOUTH-WEST (b597c53, not passed): the flank built from flows reads as a field of short worm-shaped bumps
  beside Haleakala's smooth dry flank; cones are low red flans (real: height 0.18 of base, 25 to 33 degree sides);
  the lunette is a hard white crescent and two ruled lines sit by the lake; the 1 m pinnacle stamp is a street
  grid of flat blocks. South: the 64 m spine matches Mulu (median slope 24 to 28 against 25) and the 8 m pass adds
  7 degrees; a South-only `region_over` trial is running.
- GRID GRAIN first results (17:27 UTC): real ground's diagonal over axis power is 0.8 to 1.25; our kernel gives
  0.79 to 0.82 on a cone (not East's 0.29, which nobody reproduces). Cause: the nonlinear creep factor reads only
  the edge-normal step. Fix `grain` bit 1 in `sim/lem.c`, off by default, +17 % run time, bit for bit the old
  kernel when off. It does not block West. Real valleys hold a grid bearing over 400 m on 0.0 to 1.4 % of their
  length (measured on a raster turned 22.5 degrees; plain eight-way tracing fakes straight runs on any ground).
- GRID GRAIN, a new side session (`session_01Ejhtby5AacWW68r22KpPPo`, branch `claude/m3-grid-grain`, brief
  `studies/sessions/grid_grain.md`). Two things found by East: (A) the 8 m kernel favours the grid axes at 16 to
  160 m (diagonal over axis power 0.29 to 0.55 on a round cone); (B) valleys run in straight 45 and 90 degree
  lines 1 to 4 km long, inherited from the 64 m map's eight-way routing through the pins. The lead's reading is
  that the diagonal grain East saw growing back at 256 to 640 m is B, not A. Fixes are 8 m only and off by
  default; the 64 m cause goes to Nick's batch. West shows B less (the trunk curves, some tributaries run due
  north-south): `out/review/west_grain/`.

- REVIEWS SENT 19:00 UTC, 19 December (none of these branches is merged):
  - Scoured ground 0d4f528: 11 m scour is the default; trial of scour depth by local slope (deeper under 2 degrees);
    the plateau tilt (3.3 against Lewis 1.5 degrees) is on Nick's 64 m list. Biggest gap by eye is rock ribs 10 to
    30 m apart, then ragged lake edges with islands. Told to try the merged rock fabric as low ribs.
  - Cold island: reuse the agreed tide file for the island's chain (open deep sea). The crater glacier cannot form
    at our heights (the rim would need about 1,400 m), so the blast version has snow patches only: Nick must be told.
    The session owes the two exact whole-map command lines and the blast pictures.
  - South-west 526e3ca: `k_factor 4` accepted as South's own 8 m setting (PROPOSAL). Not passed by eye: flank
    ravines are ruler-straight segments that stop in mid-slope; cones are lone, not in rows on a fissure; the salt
    lake's bed is a deep bowl; the 1 m pinnacles read as a street grid of flat-topped blocks; the limestone spine
    has no cliffs. Told not to edit `render/tile.py`.
  - West's water 86c86aa: stage runs once on the joined West raster; the lake at (-72.16, -1.86) is South-west's
    land; one channel at the mouth; its channels reach the block writer as arrays in the tile file (centre line,
    width, bed, water surface, class), names to be proposed by the session.
  - West's coast 0f8dcde: derivations accepted; mouth not passed by eye (stair-step creeks on 8 m cells, river a
    straight trench, polygon patches, one round pan). Its `render/tile.py` change must be redone on top of the lead
    as one step behind a setting, with the writer's own tide rule as the fallback.
- WEST SEAMS: worker commit f470fa1 (not in the lead yet) hands a channel that crosses the cut, and the side
  catchments draining to it, to one tile; W12 and W14 then join with 0 broken channels (99.9 % and 98.9 % of land
  within 1 m). The old count of 6 of 64 counted channels of the discarded tile.
- EVENING OF 19 DECEMBER, merged into the lead and pushed (all PROPOSAL, all off by default or 8 m only):
  - 8d508cf block writer's beach batch (beach strip where the shore faces open water by fetch; `verify` reads its
    own tile from `write_stats.json`, so the wrong-tile trap is closed).
  - 7f0cfb5 West's seam fix (`region.join_fix_iterations`), `VANDIR_NO_STATE=1` (a tile run writes no resume
    files; the finished tile is bit for bit the same), flow rescale table (no rescale needed: the old check read
    the 64 m flow smeared and 6 to 12 % low), rock fabric's lake rule and scalloped lip.
  - 554e148 South-west and South (gullies from the drainage, lava ages, salt lake at 2 m, cones in rows,
    `sim/pinnacles.py` `stamp_1m`). On by default: `sim/tile_chain.py` computes the cold current's reach once
    per work area (touches South-west's tiles and a corner of the arc only). Later rounds f990f89 and 6e36867
    (lava lobes `sim/lobes.py`, on as South-west's default; one path per gully) are accepted, NOT yet merged.
  - 24fd61e scoured ground for North's plateau (`sim/scoured.py`, `config/scoured.yaml`, hook in
    `sim/iceforms.py`, `scoured.enabled` in `config/iceforms.yaml`) and the fabric's noise fix (straight lattice
    lines on gentle ground were the fabric's own). Scoured ground's final afddc80 accepted, NOT yet merged.
  - 262 tests pass.
- COLD ISLAND PROOFS ON THE LEAD'S MACHINE, 20:05 to 20:36 UTC, 19 December, code at 24fd61e: (1) switch off,
  whole map: SAME as the agreed map (14 min 25 s); (2) island on with salt replay: all 103 kernel calls drew the
  agreed salts, SAME outside the cold island (15 min 58 s); switch-off left the config unchanged; agreed map
  restored and SAME. Logs `out/review/cold_proofs/`. A copy of the agreed map files is in `out/planet_agreed/`.
  The island stays OFF until Nick chooses the quiet or the blast version. The island at 8 m (session's branch,
  aa6b94e): quiet tile passed as a draft (ponds 635 to 7 by the porous-rock rule); blast crater not passed yet.
- FOUND BY THE COLD ISLAND SESSION: `sim/region.py` takes temperature from the old latitude line in two places.
  The ice step (about line 1105) agrees with the whole map on purpose but leaves out `cold_seas`; the tile's
  output `temp` and `runoff` (about line 1256) do not use the climate table. The soil and plant chain rebuilds
  its own climate, so maps are not affected. The West worker fixes both after west_6, with a proof that heights
  do not move.
- OTHER RULINGS BY THE LEAD THIS EVENING: grid grain's creep + warp (60 m, 0.35 to 3 km) + jiggle go to every
  land after a seam test and one full tile each on East and West, corridor dropped, West's six tiles finish on
  today's kernel; the middle island's limestone canyons handed to the rock fabric session (cut at a low sea,
  backfill, cliff bands) after three failed tries; plateau ribs dropped at 8 m (0.2 m steps, a 1 m matter;
  rule written in `studies/scoured/README.md`); West's coast: the delta plain should be set by tide levels
  (marsh at spring high water) and its two writer hooks merge after the writer worker's batch.
- FOR NICK'S 64 m LIST, added this evening: straight 1 to 2 km shoreline runs from the layout; the wave model
  measures in map distances like the rain model (a swell shadow 55 to 140 km long behind the cold island);
  a closed hollow 36 m deep left dry at 64 m in North's east lowland; Timanfaya-sized cones and a
  plateau-and-escarpment shape for South's spine; an andesite rock unit for the cold island (one line in its
  README); short straight diagonal crests on East.
- NIGHT OF 19 DECEMBER, 21:20 UTC. Lead at e99fdec (265 tests, map SAME). Merged since the block above:
  fc1ed7a (West worker 733049c flow check; South-west 610b9f2 lobes, tile layout, pinnacle inputs; scoured
  ground afddc80 final settings) and e99fdec (block writer 801ad22).
- TEST TILE 6 SENT TO NICK at 21:15 UTC: `out/testtile_v6/` (zip, README, pictures, `paper.json` 382 of 382).
  The tile's regions were moved there from the writer's clone, not copied. Paper server scratch is
  `/tmp/paper_tile/server_v6`. Known flaws are in its README: mouth is a plain ribbon, dead-level marsh plain
  with straight edges, dark busy mud, boxy mud plugs on the cut-off loop, no published shore-share to compare.
- ONE CHAIN FOR RIVER MOUTHS (lead's ruling 20:46 UTC, sent to water, coast and the writer worker): 8 m ground,
  water stage, coast pass, block writer. The neap high-water line divides the water stage (landward) from the
  coast pass (seaward). The writer has one hook, the coast pass's file, behind `shore.use_8m_classes`; the
  water session's own hook (`sim.water8.writer_shore` on 96fb312) is NOT to be merged. The coast session owns
  the one finished harbour-mouth scene (beside Skokomish, Nisqually, Salmon River OR) that goes to Nick. Open:
  two beds braiding at the estuary head (water session stopped after two tries).
- WEST'S DRY-SIDE MOUTH (-49.6, -24.4): the deeper buried valley (0.86 km2 tidal, 2.1 km) approved for that
  mouth only, per mouth in `config/water8.yaml` (PROPOSAL); lowering stays inside the valley floor.
- JOIN FAULT: W45 and W25 (west_5 with west_4 and west_2) end with 10 and 11 broken crossings: seam gutters,
  streams along the height step that neither tile has. The West worker's two approaches failed, so a fresh
  agent has it in `/tmp/work_join` (branch `m3/join`, from the worker's 733049c); pass bar is 0 broken and 0
  gutters on W12, W14, W45, W25 with one setting. East's small blocks in `join()` (crater and dolines kept open,
  commit aff8911 on `claude/m3-east`) merge after that lands.
- WEST TILES: west_5 passed all checks (summit 1,614 m against 1,601 m at 64 m; flows 1.025 to 1.059 with the
  corrected check). west_3 running since about 20:40 UTC with `VANDIR_NO_STATE=1`, west_6 next.
- EAST round 4 and 5 (1f7f4c4): recipe C accepted as East's default proposal; straight slots traced to one
  Caineville source window and screened (`transfer.straight_screen`); seam 98.4 %. CRATER MOVED by the lead's
  call to x 19.2, y 4.6 (2.7 km west of the mark, the gentlest ground in those hills, 4.1 degrees), then aged
  50 kyr with the kernel; told to Nick as a call he may overrule. All of East holds for the crater pictures and
  grid grain's full tile on east_dry (5 to 6 hours from 21:20).
- SOUTH-WEST AND SOUTH: 14 and 12 tiles of 16 km with 3 km overlap; sw_a, sw_b, s_16 running first; the other
  23 wait for the lead's go.
- COLD ISLAND: shared pond rule `sim/ponds.py` (299df1e, 0d42653 on its branch) accepted; merge it together
  with the islands session's switch-over. Still holding for Nick's quiet-or-blast choice.
- COAST 4ad9af7: platform rule accepted; open-shore test closed on the real-range bar. To fix: needle-rough
  sea floor past the cliffs, boxy stack, true-height isometrics. Its hooks can merge now the writer batch is in.
- DISK at 21:20 UTC: 2.1 GB free after test tile 6 (zip 307 MB, Paper scratch 700 MB). west_3 can finish;
  west_6 will pause at the worker's 2 GB limit unless Nick allows deleting.
- (earlier) DISK at 20:36 UTC: 3.6 GB free. Nothing has been deleted (Nick has been asked several times about the 20 GB of
  resume files). The writer worker's superseded trial folders in `/tmp/work_writer/out` hold 4 GB.
- (earlier) DISK at 19:00 UTC: 8.8 GB free; about 5 GB after west_5. Nothing has been deleted. west_3 and west_6 are to run
  with a new switch that skips writing resume files (ordered from the worker, default unchanged).

The four sessions started at 10:35 UTC were briefed from `studies/sessions/` (`COMMON.md` plus one task file each).
The worker clones in `/tmp` die with the container. The cloud sessions push to their own branches; fetch and merge.

## The agreed whole map and how to check it

`python3 -m studies.planet.fingerprint` compares `out/planet/L0_64.npz` with `studies/planet/base_fingerprint.json`
(land 8,036.5 km2, checksums of the main arrays, each land's area and highest point) and says SAME or DIFFERENT.
Run it after every rebuild and before building anything on a map. Before merging any change to `sim/lem.c`,
`sim/planet.py`, `sim/ice.py` or the 64 m settings, rebuild the WHOLE map and run it: a small box is not proof
(on 19 December a change made for the 8 m pass altered the 256 m and 128 m stages, the island box showed nothing,
and two side sessions rebuilt a continent with 8,051 km2 of land). The first two stages of a true build print
`256 m: ... highest 1597 m ... land 9698 km2` and `128 m: ... highest 1890 m ... land 10945 km2`: a two-minute
early warning. Confirmed on 19 December: with the fix, the East session's rebuild on another machine (Xeon 2.30 GHz;
the lead's is 2.10 GHz) is SAME, array for array. A home PC's processor has not been tried.

## Waiting on Nick

- The batch of changes that need the 64 m whole map (held for Nick with pictures; nothing applied):
  1. East's missing puy cones.
  2. 16 km2 of South-west's land still labelled `sea_floor`.
  3. North has no icefield on today's climate and Nick ruled on 19 December that it stays so ("Yes keep Scotland."):
     North is as warm as Scotland, with late snow and one small summit glacier. His idea for ice today, "Make small
     island up northwest real distant that is cold maybe", is being prepared as a proposal on a region run (the
     far north-west corner is open sea 930 to 1,340 m deep at 60 to 63.6 N, about 7.5 C at sea level).
- Nick, 19 December: "euro plant names kept"; and "We don't need names yet. And no human influence. Use your
  placeholder names, you're deviating." So: West's prairies are open by nature alone (as built), no human effect
  is modelled anywhere, and nobody asks Nick for names or lore until he raises them. Working labels stay.
- Questions from the 8 m soil-and-plants work (defaults in use until Nick answers): were West's prairies and oak
  savannas kept open by people burning, as on the Willamette and Saanich (lore; default: natural openings only)?
  Should the plant communities' European names (beech forest, Celtic rainforest, laurel forest) be renamed or
  re-cast for this land (default: kept)? The 64 m summers are wetter than the real dry-summer coasts (summer rain
  share about 0.40 against 0.20 to 0.27 at Victoria and the Willamette): a 64 m climate question for the batch.
- NICK SAID YES on 19 December (about 16:20 UTC) to the cold island as design A inside the present frame
  (`DECISIONS.md`). A side session (`session_01EjhtbuRtQoX7knjmQEXzDd`, branch `claude/cold-island-proposal`)
  runs a whole-map TRIAL with the island on and measures what changes on every other land. Nothing is merged and
  the agreed fingerprint stands until the lead has seen that table: if another land's ground changes, today's 8 m
  tiles would go stale. Nick, 17:05 UTC: the volcano is old and quiet (no steam, no
  melt pits), "maybe a rainier exploded a decade or two ago situation": the blast is a thought, asked back, and
  prepared as a design only. Its working label `cold_isle` stays; no name is asked for.
- TRAP FOUND by the cold island session, 17:19 UTC, confirmed by the lead in `sim/lem.c` lines 129 to 132: in
  whole-map runs the kernel's random salt comes from a sum of ground heights over the whole raster. So ANY change
  to the 64 m layout, anywhere, re-rolls every land's random river routing (with the island on, 4.3 million cells
  outside its box differ, by up to 188 m), and every 8 m tile would go stale. The same holds for every item in
  Nick's 64 m batch. Ordered: a salt replay (record the agreed run's per-call salts in
  `studies/planet/agreed_salts.json`, feed them back through one optional kernel argument, off by default,
  fingerprint SAME as proof). Until it is merged, no 64 m layout change can be applied without redoing all tiles.
- FOUND by the cold island session, 17:03 UTC: with North's calibrated snow model (f9f7bea, checked against Jan
  Mayen and Iceland's south coast) the island's snowline is about 1,220 m, not 614 m, and the cone tops out near
  1,050 m. Design A then carries snow patches and 0.3 to 0.5 km2 of glacier, not the 15 km2 ice cap Nick said yes
  to. The trial runs on as approved (the other lands' table does not depend on ice). Nick, about 17:07 UTC: "Yes that's fine" to less ice
  (`DECISIONS.md`); nothing is made colder, taller or bigger. On paper only: a blast version with a small glacier
  in a shaded crater. Island moved 1.2 km east and 3.0 km south (4 km from both frame edges); `cold_isle` is land
  id 10, no other id changes.
- The proposal as it stood before the yes (branch `claude/cold-island-proposal`, commit acb13f6, NOT merged: it
  carries copies of the North session's `sim/snow.py` and `sim/iceforms.py`, so merge North first; README and
  pictures in `studies/layout/cold_island/`; switch `CI_PROPOSAL` off; whole map SAME with it off). Recommended
  variant A: an ice-capped volcano, 52 km2, summit 1,212 m, 15.4 km2 of ice with 0.6 km of ice front at the sea,
  made possible by a tongue of polar-front water 3.5 C colder (the size of the Iceland-Faroe front) that fades out
  26 km before North's shore. It sits 24 km of map from North (about 100 km real). B: a gneiss alpine fragment,
  31 km2, 1,543 m. C: a low tundra table, no ice. Open: which design; inside the frame or grow it 12 km west and
  north (about 11 % more cells) for 35 km; its north tip is 1.1 km from the frame edge and must move 2 to 3 km
  south if the frame stays; names and lore. Not yet run on the whole map with the switch on.
- Nick asked for one West test tile as blocks ("Write test tile !", 19 December); no blocks at scale.
- Storage: Nick ruled "proceed without space as a concern" for now. Facts for later: the whole map as measured is
  about 420 GiB of region files; his server already uses about 187 GB (his panel, 18 December), which is the current
  world; the new world replaces it, nearly fresh apart from plugins. He put the hosting choice on the backlog; Bloom's Performance
  line is 15 GB of disk per GB of RAM at $2.75 per GB of RAM a month (8 GB $22 with 120 GB, up to 32 GB $88);
  Performance+ reaches 600 GB; bare metal is $99 a month for 2 x 500 GB and $149 for 2 x 1 TB.
- Nothing on the climate: Nick switched the fixes on, kept East's south coast as dry as Murcia and accepted the 2 m
  inner-sea tide (DECISIONS.md, 18 December).
- Nothing on the New Vanton strait: Nick ruled "No strait" after seeing it on a region run. The study is merged, switched off, in
  `studies/layout/new_vanton_strait/` as the record.
- Nothing on West's dry-side river: Nick ruled on 19 December to leave it as it is, with a proper estuary at 8 m
  (DECISIONS.md). The trunk river trial is the record in `studies/layout/west_trunk_river/`. The drumlin plain near
  New Vanton is off: the ice never reached West.
- Check every side session's base before showing its pictures: the map must be the strait-free one.

## Owed work

The order of work, what runs without asking and what waits for Nick are in `ITERATION_PLAN.md` (approved by Nick
on 19 December).

1. The rest of the regional pass: ice forms, rivers (braids, deltas, tidal mouths), coasts, rock detail, snow today;
   then vegetation and soil on 8 m tiles; then New Vanton's harbour at 20 m.
2. East's puy cones are missing. (Done on 18 December: South-west's young lava is labelled as lava, 16 km2 of its
   land is still `sea_floor`; the ice-age record `ice_max`, `ice_limit`, `ice_till`, `ice_fjord` is saved. Dropped:
   growing the frame north, because the shelf meets the generated sea at the same depth; see `DECISIONS.md`.)
3. Brief sections that are out of date (listed in `DECISIONS.md` under the 17 December table).

## Known flaws

- A diagonal ripple on the 64 m map, 4 cells (256 m) long, found by the East session on 19 December and seen by
  the lead on East's, West's and North's slopes: most likely the 256 m build stage's diagonal facets carried through
  the refinements. It is in the presea checkpoint. It shows at 8 m as diagonal streaks on smooth slopes. (North's east-west "rows of
  bumps" were a different thing: mostly the kernel fault fixed in 7539d33, down to 1.2 to 1.5 times the neutral
  power on the agreed map; on North's east lowland they are real strike ridges on dipping beds, and stay.) The 64 m map is
  not changed for it (a fix belongs in Nick's 64 m batch: smooth the 256 m stage's result before refining); the
  8 m pass should notch it out of its starting ground (North and East are trying that).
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
- A message to a cloud session waits in its queue until that session's turn ends, unless it is sent with
  priority `next`. On 19 December North worked for four hours without seeing five messages, ran a whole land on
  the wrong base and against a hold. Send with priority `next`, and confirm with `list_events` that an order
  landed before counting on it.
- Nick asked not to be reminded about making the repository private.

## Working with Nick

- He wants realism above all, shown in pictures, with real places as analogues.
- He likes clarifying questions, asked before work starts, and long autonomous stretches once the direction is clear.
- His agent tiers: lead on the top model at high effort; reasoning workers and critics one tier down; high-volume
  workers and side jobs on the small models at low effort. Cap how many run at once.
