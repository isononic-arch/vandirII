# Ice-scoured gentle ground at 8 m (PROPOSAL)

Brief: `studies/sessions/scoured_ground.md`. Branch `claude/m3-scoured-ground`. **Everything here is a PROPOSAL until
Nick confirms it.** No names, no lore.

North's high ground between its lakes was scraped by ice. Real ground of that kind is knock-and-lochan: rounded rock
knobs 100 to 300 m across, each its own shape, and hollows between them holding small lakes with lobed shores (the
Isle of Lewis, Hardangervidda's edge, the Canadian Shield). Ours is a smooth sheet with a faint one-way streak. Three
tries from joint planes failed (`studies/fabric/README.md`, PARKED); none of them is repeated here.

## Run it

```bash
python3 -m studies.scoured.real              # fetch the real ground (lidar, at 8 m) -> out/scoured/real/
python3 -m studies.scoured.measure real      # the yardstick table -> out/scoured/real_numbers.json
python3 -m studies.scoured.measure tile out/iceforms/L1_<name>.npz [x0,x1,y0,y1]
```

## Real yardsticks (lidar averaged to 8 m)

| Place | Source | Knob relief m | Tops per km2 | Lakes per km2 | Lake share | Shore ratio | Knob long/short | Knob width m | Knob bearing strength |
|---|---|---|---|---|---|---|---|---|---|
| Lewis, central moor | Scottish lidar 2019, 50 cm | 2.51 | 8.4 | 3.0 (2.8) | 6.2 % (11.8 %) | 1.25 | 1.94 | 143 | 0.66 |
| Hardangervidda, western edge | Kartverket 1 m | 1.52 | 1.9 | 3.1 (2.3) | 3.5 % (1.9 %) | 1.52 | 2.68 | 120 | 0.79 |
| South-east Lewis, north of Loch Erisort (for Assynt) | Scottish lidar 2019, 50 cm | 2.41 | 10.6 | 3.7 (6.3 on all gentle land) | 1.7 % (23.2 %) | 1.37 | 2.15 | 115 | 0.67 |
| Canadian Shield inland of Parry Sound | NRCan HRDEM 1 m | 2.39 | 15.5 | 2.3 (5.6) | 4.7 % (15.7 %) | 1.30 | 1.95 | 124 | 0.17 |
| Canadian Shield south of Sudbury | NRCan HRDEM 1 m | 2.99 | 16.4 | 1.6 (4.7) | 1.1 % (10.7 %) | 1.29 | 2.03 | 142 | 0.50 |

- Knob relief and tops: `studies.fabric.measure.knobs` (the lead's measure). Lakes: North's plateau measure (upper
  40 % of gentle land); in brackets, all gentle land, which suits low boxes whose lakes lie in the lower ground.
- Shore ratio: shore length over the same shore smoothed along itself with a 100 m window, median by length, lakes of
  0.5 ha and more not cut by the box edge. 1.0 is a smooth oval.
- Knobs: patches standing 1.5 m above their 150 m surroundings, 0.3 to 12 ha. Bearing strength: 0 means no shared
  bearing, 1 all alike. Real knobs line up on a regional bearing (0.5 to 0.8 in four of five places), and that
  bearing is not always the ice flow: on Lewis it lies about 55 degrees off the flow I took from memory, so it is more
  likely the gneiss's own grain. Flow bearings in `places.py` are approximate.
- Assynt has no public lidar (the Scottish collections skip grid squares NC0 to NC2) and EU-DEM at 25 m cannot show
  knobs 100 m across; south-east Lewis north of Loch Erisort, the same Lewisian gneiss crowded with lochs, stands in for it.
- Parry Sound is crossed by a highway and a railway: a yardstick only, not a texture source.

What the five agree on: knobs about 110 to 145 m wide, about twice as long as wide, 1.5 to 3 m of knob-scale relief,
lobed shores (ratio 1.25 to 1.5). Where they differ: closed tops per km2 run from 2 (the Vidda) to 16 (the Shield),
and lake cover from 2 to 16 %.

## Method (`sim/scoured.py`, `config/scoured.yaml`; hook in `sim/iceforms.py`, off by default)

Two fresh approaches, compared on the same North tile:

1. **process**: rock strength in patches 100 to 400 m across (gradient-noise fBm, stretched 1.6 x along one regional
   grain and warped, so no line or lattice shows), then a short ice-erosion run: abrasion faster on weak rock and on
   faces turned up-ice, plucking of steep lee faces, polishing that rounds every knob. Ice flow from the whole map.
2. **texture**: the band under about 300 m of the five real places, mixed on a world-keyed lattice (1.2 km cells,
   one place, offset, mirror and turn per lattice point, blended), each piece turned so its ice flow lies along ours.

Both act only where the ice was at least 80 m thick, the ground gentler than 11 to 15 degrees and the till thinner
than 1 to 3 m, away from the sea and the 64 m lakes; the change keeps nothing longer than 600 m and leaves summits
alone. Lakes come from North's own water step, which runs right after.

Two further choices came from the first tile. North's own scour (`sim.iceforms.scour`, noise knobs 180 by 450 m at
15 m) digs smooth oval lakes that short knobs cannot break up, so with this step on it keeps 7 m
(`iceforms_scour_amp_m`, applied through the hook only). Trough floors are left alone: no change on ground more than
100 to 150 m below North's upland level beside it (`where.trough_m`).

## First tile: North's plateau (x -68.4 to -62.4, y -64 to -58)

```bash
python3 -c "from sim import iceforms as I; c=I.load_cfg(); c['scoured']['enabled']=True; I.run('sc_p_process', (-68.4,-62.4,-64,-58), c)"
python3 -m studies.scoured.measure tile out/iceforms/L1_sc_p_process.npz -66.9,-63.9,-62.5,-59.5
python3 -m studies.scoured.check moves out/iceforms/L1_sc_p_process.npz
python3 -m studies.scoured.check seam out/iceforms/L1_sc_p_process.npz out/iceforms/L1_sc_q_process.npz   # second tile: -66.4,-60.4,-64,-58
python3 -m studies.scoured.pictures panel OUT.jpg -65.4,-61.0 3 BASE.npz:"ours before" PROC.npz:process TEX.npz:texture
```

Measured on the 3 km square round (-65.4, -61.0), 1,100 m up, ice flow towards 121 degrees:

| | Knob relief m | Tops per km2 | Lakes per km2 | Lake share | Lakes per km2, all gentle | Shore ratio | Knob long/short | Knob width m |
|---|---|---|---|---|---|---|---|---|
| ours before (ice forms only) | 2.57 | 4.7 | 3.1 | 2.8 % | 3.2 | **1.16** | 2.20 | **182** |
| ours after, process | 1.97 | 3.9 | 4.9 | 3.1 % | 4.9 | 1.30 | 2.02 | 143 |
| ours after, texture | 2.09 | 6.8 | 3.4 | 1.5 % | 5.6 | 1.28 | 2.12 | 131 |
| real range (five places) | 1.5 to 3.0 | 1.9 to 16.4 | 1.6 to 3.7 | 1.1 to 6.2 % | 2.3 to 6.3 | 1.25 to 1.52 | 1.94 to 2.68 | 113 to 143 |

Before the step, two measures sit outside every real place: lake shores are smooth ovals (1.16) and knobs are too
wide (182 m). After it, both methods put every measure inside the real range.

What it moves (`check moves`, the step's own change): summits 0.0 m, trough floors 0.0 m (and 0.0 m on the fjord-side
box x -63 to -57, y -69 to -63), walls over 28 degrees 0.03 m at the 99th percentile, no new sea; on the ground it
works, 1st to 99th percentile -13.4 to +5.7 m (process) and -5.7 to +7.8 m (texture); mean change over 600 m at most
2.5 m (process) and 0.35 m (texture).

Seam: two tiles overlapping by 4 km (24 km2): identical, largest difference 0.0 m, lakes identical, both methods.

Cost: the step takes 36 s (process) or 3 s (texture) on the haloed 13 km raster; the whole ice-forms run of the 6 km
tile 109 to 122 s, peak 2.5 GB. A 16 km tile should take about three times as long (not yet measured).

Pictures (`pictures/`): `plateau_3km_vs_real.jpg` and `plateau_1500m_vs_real.jpg` (ours before and after beside the
five real places, same scale, light and colours), `plateau_tile_64m_8m.jpg` (the 64 m map and the whole tile),
`plateau_oblique.jpg` (2 km, ours before and after and Lewis, true height).

Default: `process` (causes first, and at 1.5 km it reads most like Lewis and the Sudbury box). `texture` is kept
beside it. Both are off unless `scoured.enabled` is set in `config/iceforms.yaml`.

### What a geologist would not believe yet

- Too little water. Ours holds 3 to 6 % lake on gentle ground; south-east Lewis has 23 % and Parry Sound 16 %, in
  big lochs with many arms and islands. Our lakes are still scattered single basins of similar size.
- The knobs are evenly spread at one scale everywhere, like orange peel. Real ground mixes smooth whalebacks with
  rough patches and bare ribs along the rock's grain (fault lines south of Sudbury, the lineations on the Vidda). Ours
  has no lines at all, on purpose after the three joint-plane failures.
- The 64 m map's diagonal streaks (north-east to south-west) still show through on the upper left of the 3 km square.
- Process: one lake is a ring round a knob (a moat) on the 1.5 km square; real moats are rare.
- Texture: a few combed streaks carried in from the Vidda and Sudbury sources.
- Thin curved grooves in North's ice forms (before the step) survive in both.
- Our knobs line up with the ice flow (bearing 123 against flow 121); on Lewis the knobs lie about 55 degrees off
  the flow, along the gneiss's grain. Which is right for North is a rock question.

## Second round: on the lead's code with North merged (cf31d97), isometric pictures

The lead's target (19 December, 17:58): no thin curved outline strokes; ground between lakes knobby everywhere, not a
smooth swell; lakes ragged with islands and narrows, not pointed lenses on one bearing; judged by eye, isometric at
true height x3, beside Hardangervidda and Lewis. North's numbers already match.

- With the step on, North's joint-guided basins are now off (`iceforms_basins_depth_m: 0`): they drew the lens lakes.
- `process.strength.zones` (broad weak zones 300 m to 1.2 km) was tried to hold more water: it did not (lakes fell),
  and stays off.
- Why the water is short: our plateau is tilted. Median slope over 250 m on the 3 km square is 3.3 degrees (whole
  tile 5.6); Lewis 1.5, south-east Lewis 0.8, Parry Sound 0.5, Sudbury 0.7; only Hardangervidda's edge (4.5) is as
  steep, and it has as little water (1.9 to 3.5 %). On tilted ground a short knob holds no lake; only North's broad
  scour hollows do. The tilt comes from the 64 m map.

The trade-off, on the 3 km square round (-65.4, -61.0) (lake share on all gentle land):

| North's scour, with the step on | Knob relief m | Tops per km2 | Lakes per km2 | Lake share | Shore ratio | Knob width m |
|---|---|---|---|---|---|---|
| before (step off, scour 15 m, joint basins on) | 2.56 | 4.6 | 3.9 | 8.7 % | 1.18 | 158 |
| 15 m, joint basins off | 2.83 | 5.3 | 5.1 | 9.9 % | 1.23 | 149 |
| 11 m, joint basins off | 2.30 | 4.1 | 3.7 | 7.2 % | 1.21 | 137 |
| 7 m, joint basins off | 1.84 | 3.4 | 2.7 | 3.7 % | 1.29 | 134 |
| 7 m, joint basins on | 2.04 | 3.7 | 5.7 | 5.1 % | 1.33 | 137 |

By eye (picture not kept): at 15 m the smooth swells between lakes still rule; at 7 m the ground
is knobby everywhere, as on Lewis, but dry. Isometric pictures: `iso_3km_water.jpg`, `iso_3km_drained.jpg`,
`iso_600m_water.jpg` (the step with scour 7 m and joint basins off, beside the Vidda, Lewis and Parry Sound).

Moves with scour 7 m and joint basins off: summits 0.0 m, trough floors 0.0 m, walls 0.03 m at the 99th percentile,
no new sea, mean change over 600 m at most 1.7 m.

## Third round: the lead's review of 18:35 (water, two scales, a grain, grooves, streaks, 16 km)

What changed (`sim/scoured.strength`, `config/scoured.yaml`, all PROPOSAL):
- **A rock grain.** North's basement gets ONE regional grain, from the 64 m map's own structure: the trend of its
  fjords and ridges (structure tensor of the 0.5 to 3 km band) runs at 76 degrees in the west (x -84 to -72), 84 in
  the middle and 99 in the east (x -60 to -48), coherence 0.3 to 0.4. The grain turns between 76 and 99 degrees from
  x -78 to -54. Knobs and loch arms are stretched 2 x along it; stoss and lee still follow the ice (121 degrees here).
- **Two scales.** Rough patches 40 to 250 m, and sound rock 250 to 600 m patches stretched 2.5 x along the grain (about
  a sixth of the ground) that keep half the small relief and are polished three times as fast: smooth whalebacks.
- **Water.** Broad weak zones 300 m to 1.2 km (about a quarter of the ground) wear three times as fast: loch basins with
  arms, islands and narrows. A bug had kept them off in the second round (they were gated on a key the config did not
  have). Strength is shifted down by 0.5 (`erosion.bias`) so most rock wears and sound knobs stand proud: without it,
  knob relief like Lewis's dug 15 to 28 small pit lakes per km2.
- **North's grooves** are smoothed over 24 m where the step acts, inside its change (so the guards apply).
- No land is taken below +0.5 m by the step.

On the 16 km tile x -75 to -59, y -74 to -58 (North's plateau tile), the 3 km square round (-65.4, -61.0):

| | Knob relief m | Tops per km2 | Lakes per km2 (gentle) | Lake share (gentle) | Shore ratio | Knob long/short | Knob width m | Knob bearing, strength |
|---|---|---|---|---|---|---|---|---|
| before (North's ice forms) | 2.56 | 4.5 | 3.9 | 8.7 % | **1.18** | 2.19 | **159** | 122, 0.62 (the ice flow) |
| after, process | 2.25 | 5.4 | 5.6 | 8.0 % | 1.29 | 2.19 | 118 | 107, 0.70 |
| real (five places) | 1.5 to 3.0 | 1.9 to 16.4 | 2.3 to 6.3 | 1.9 to 23 % | 1.25 to 1.52 | 1.94 to 2.68 | 113 to 143 | 0.5 to 0.8 |

The knob bearing (107) lies between the grain (88 here) and the ice flow (121): both shape them, as the stoss and lee
faces follow the ice.

What moves, whole 16 km tile (the step's own change): summits 0.0 m (22), trough floors 0.01 m at most, walls 0.08 m at
the 99th percentile, no new sea from the step (800 cells of 64 m lake floor below sea level are lowered by North's water
step when it rounds the 64 m lake shores, step on or off); where it acts, -15.6 to +9.5 m (1st to 99th percentile);
mean change over 600 m at most 3.1 m.

Diagonal streaks of the 64 m map (`check streaks`, power at 256 to 640 m on diagonals over axes, 4 km square round
(-65.4, -61.0)): 64 m map 0.57, before 0.84, after 0.79. No diagonal excess here, and the step does not add one. Real
places read 0.96 to 2.14 from their own grain.

16 km tile cost: the step 182 to 195 s; the whole ice-forms run 403 to 407 s, peak 6.1 GB (step off: compare
`out/iceforms/L1_big_base.json`).

Seam on two 16 km tiles overlapping 8 km (128 km2, x -67 to -59): the step's own change is identical (largest
difference 0.000001 m), and so is the ground before it. The final ground differs on 0.05 % of cells, by up to 1.6 m,
and lakes agree on 99.1 %: this comes after the step, in North's water step (its lake filling sees the whole tile).

Pictures (`pictures/`, same scale, light and colours as the real lidar): `plateau_3km_vs_real.jpg`,
`plateau_1500m_vs_real.jpg`, `plateau_oblique.jpg` (2 km, true height, beside Lewis), `plateau_tile_64m_8m.jpg`
(the whole 16 km tile), `iso_3km_water.jpg`, `iso_3km_drained.jpg`, `iso_600m_water.jpg` (isometric x3).

Still open:
- Water is clustered: one big many-armed loch where a weak zone lies, little elsewhere in the square; Lewis spreads its
  lochs more evenly.
- Lakes per km2 on gentle ground 5.6 (aim about 3): too many lochans.
- Our plateau is tilted (3.3 degrees over 250 m against 0.5 to 1.5 on Lewis and the Shield), a 64 m matter.
- The water step's 0.05 % seam difference is North's.

## Fourth round: the lead's review of 19:05 (ribs, scour depth, pictures at 1.5 km and 500 m)

The review was of round 2 and crossed round 3; numbers here use round 3's settings.

**Ribs.** Measured on the lidar before building anything (`python3 -m studies.scoured.bands TILE cx,cy km` and
`... bands ledges`):

| 2 km square | 16-32 m | 32-64 m | 64-128 m | 128-256 m | Ledges: spacing, height |
|---|---|---|---|---|---|
| Lewis, 2 m data | 0.24 m x1.8 | 0.50 m x2.0 | 1.05 m x2.0 | 2.02 m x2.6 | 32 m, 1.18 m |
| Lewis, at 8 m | 0.20 m x1.9 | 0.48 m x2.0 | 1.04 m x2.0 | 2.01 m x2.6 | 60 m, 1.23 m |
| south-east Lewis, at 8 m | 0.15 m x2.1 | 0.33 m x2.7 | 0.71 m x2.1 | 1.31 m x2.6 | 72 m, 1.31 m |
| Hardangervidda edge, at 8 m | 0.13 m x2.2 | 0.24 m x1.8 | 0.45 m x2.5 | 0.88 m x2.6 | 132 m, 1.03 m |
| ours before (North's ice forms) | 0.00 | 0.02 | 0.16 | 0.90 | 168 m, 1.17 m |
| ours after (round 3, scour 7 m) | 0.15 m x2.5 | 0.36 m x2.4 | 0.87 m x2.5 | 1.62 m x1.9 | 60 to 68 m, 1.56 m |

(rms relief in each band of wavelength, under 300 m; "x" is the grain: power in the strongest 15-degree sector over
the mean.) Lewis's ribs 10 to 30 m apart are real in the 2 m data (ledges 32 m apart), but they carry only about 0.2 m
rms: low, sharp steps, not 1 to 4 m ridges. On an 8 m grid they cannot be drawn (two to four cells), and averaged to
8 m Lewis itself shows ledges 60 m apart, as ours now does. Ribs of 1 to 4 m would be five to ten times Lewis's relief
in that band. So no rib layer is added at 8 m: the finer ribs belong to the 1 m block stage (a proposal for later).

**North's scour depth**, with round 3's settings, 3 km square (lake share on gentle land, knob spacing; real spacing
260 to 376 m):
- 7 m (default): 8.0 %, 5.6 lakes per km2, spacing 364 m, width 115 m, shore 1.29
- 11 m: 10.9 %, 6.6 per km2, spacing 395 m, width 133 m, shore 1.26
- by slope, 15 m under 2 degrees to 7 m over 4 degrees (the lead's trial; `iceforms_scour_by_slope`, off): 12.5 %,
  7.7 per km2, spacing 400 m, width 145 m, shore 1.24. It loses to both flat settings: off.
- 7 m stays the default: with the weak zones of round 3 it is the only one inside 5 to 8 % and inside the real spacing.

Pictures: `iso_1500m_x1.jpg`, `iso_1500m_x3.jpg`, `iso_500m_x1.jpg`, `iso_500m_x3.jpg` (before, scour 7 m, scour 11 m,
Lewis; true height and x3). At 500 m the square round (-65.4, -61.0) reads as one
smooth dome beside Lewis's ledged slope. It is the 64 m ground's own dome there: with no extra polish on sound rock the numbers barely move (knob relief 2.27 against 2.25 m).

## Fifth round: the lead's review of 19:32 (ribs on the whalebacks, water spread, lochans about 3 per km2)

**Ribs measured first** (`studies.scoured.bands ledges`, 2 m lidar, across each place's own grain): Lewis 32 m apart,
1.18 m high; south-east Lewis 48 m, 1.33 m; Parry Sound 33 m, 1.27 m; Sudbury 30 m, 1.52 m. The same ground averaged to
8 m: 60, 72, 60 and 48 m apart.

What changed (all PROPOSAL, `config/scoured.yaml`):
- **Ribs** (`process.ribs`, `sim.scoured.ribs`): low steps along the grain, 1.2 m high, 40 m apart (wandering 12 m),
  the steep face turned down-ice, in patches; full on the sound whalebacks, half on rough rock, none in the weak zones.
  Keyed to world position. On an 8 m grid a 40 m rib is five cells: it shows as a faint step.
- **Water spread**: weak zones are now 150 to 500 m (several per km2, not one cluster) and only on ground gentler than
  3 to 5 degrees over 250 m.
- **Lochans**: closed hollows smaller than 0.8 ha where the step acts are filled to their spill level as peat
  (`where.peat_fill_m2`), so only larger hollows reach North's lake step. Most small hollows on Lewis's moor are peat.

On the 16 km tile (x -75 to -59, y -74 to -58), the 3 km square round (-65.4, -61.0):

| | Knob relief m | Tops/km2 | Lakes/km2 (plateau, gentle) | Lake share gentle | Shore | Knob width m | Knob spacing m | Bearing, strength | Ledges at 8 m |
|---|---|---|---|---|---|---|---|---|---|
| before | 2.56 | 4.5 | 3.9 (gentle) | 8.7 % | 1.18 | 159 | 511 | 122, 0.62 | 168 m, 1.17 m |
| round 3 | 2.25 | 5.4 | 3.1, 5.6 | 8.0 % | 1.29 | 118 | 364 | 107, 0.70 | 60 to 68 m, 1.56 m |
| round 5 | 2.10 | 5.3 | 3.7, 5.1 | 9.9 % | 1.30 | 117 | 368 | 101, 0.69 | 80 m, 1.39 m |
| real | 1.5 to 3.0 | 1.9 to 16.4 | 1.6 to 3.7, 2.3 to 6.3 | 1.9 to 23 % | 1.25 to 1.52 | 113 to 143 | 260 to 376 | 0.5 to 0.8 | 48 to 72 m, 1.0 to 1.7 m |

Relief by band (2 km square): 16-32 m 0.10, 32-64 m 0.29, 64-128 m 0.75, 128-256 m 1.41 m (Lewis at 8 m 0.20, 0.48,
1.04, 2.01; south-east Lewis 0.15, 0.33, 0.71, 1.31).

Checks on the 16 km tile: summits 0.0 m, trough floors 0.01 m at most, walls 0.07 m at the 99th percentile, no new sea
from the step; diagonal streaks 0.85 (before 0.84). Cost: the step 213 to 216 s, the whole run 419 to 446 s, peak
6.2 GB. Seam (two tiles, 8 km overlap): the step's own change, ribs and peat included, is identical (largest
difference 0.000001 m); the 0.05 % difference after it is North's water step (sent to North with positions).

Shore array: the lake mask is `lake` and the water level `surf` in the tile file (`out/iceforms/L1_<name>.npz`); the
block writer should draw the shore where `surf` meets `h` at 1 m, not along `lake`'s 8 m cells.

By eye (`iso_1500m_x3.jpg`, `iso_500m_x3.jpg`, beside Lewis and Parry Sound): water now lies across the square, not
in one cluster; but our ground still reads smoother than Lewis and Parry Sound in the isometric views. The 1.2 m ribs
barely show at 8 m. The 30 to 50 m ribs and their sharp steps belong to the 1 m stage. One thin crescent-shaped lake
round a knob shows near (-66.3, -60.7).

## PROPOSAL for the 1 m block stage: rock ribs on scoured ground

The 8 m step cannot hold the low ribs that make Lewis, Parry Sound and Sudbury look ribbed close up (two to six cells
apart). They are a rule for the block writer to apply at 1 m, on top of the 8 m ground. Not built; `render/tile.py` is
not edited.

**What the real ground shows** (2 m lidar, profiles across each place's grain):

| Place | Ledges (any step of 0.8 m or more within 6 m) | Crests (rock-fabric session's `rib_crests`, at least 0.5 m proud) |
|---|---|---|
| Lewis, central moor | 32 m apart, 1.18 m high | 66 to 76 m apart, 1.0 to 1.2 m (the three places together) |
| South-east Lewis | 48 m, 1.33 m | |
| Parry Sound | 33 m, 1.27 m | as above |
| Sudbury | 30 m, 1.52 m | |
| Hardangervidda edge | 72 m, 1.02 m | as above |

So: small steps 30 to 50 m apart and 1.2 to 1.5 m high, grouped into ribs 65 to 75 m apart; a mild grain (crests 1.3 to
1.4 times more frequent across it than along it).

**Arrays in each tile file** (`out/iceforms/L1_<name>.npz`, 8 m, written when the step is on):
- `scoured_w`: 0..1, where the step acted (ice-scoured gentle rock under thin till).
- `scoured_sound`: 0..1, sound rock (the whalebacks): full ribs.
- `scoured_weak`: 0..1, the weak zones (loch basins): no ribs.
- `scoured_grain_deg`: compass bearing of the grain (the rib crests), 76 to 99 degrees across North.
- `flow_x`, `flow_y`: unit ice flow (east, south): the steep face of each rib faces down-ice.
- `lake`, `surf`: no ribs under water; the shore is drawn where `surf` meets the ground.
- `bare`: share of bare rock; ribs show on bare rock and under thin peat, not on deep peat or till.

**The rule, per 1 m column** (all keyed to world position, so 512-block tiles agree):
1. Strength A = `scoured_w` x (`scoured_sound` + 0.5 (1 - `scoured_sound`)) x (1 - `scoured_weak`), bilinear from 8 m.
2. Across-grain coordinate q = position along the bearing `scoured_grain_deg` + 90, plus a wander of up to 6 m
   (position-keyed noise of 60 to 120 m wavelength), so no crest is a ruled line.
3. Spacing 30 to 50 m (median 38), varying slowly along the crest; ribs pinch out over 50 to 200 m (a position-keyed
   patch field), so no single rib runs much further than 200 m.
4. Profile: a steep face 1.2 to 1.5 m high over 2 to 4 m (35 to 60 degrees: bare rock steps of one or two blocks),
   facing down-ice, then a gentle back slope over the rest of the spacing. Mean zero over each spacing, so the 8 m
   ground averaged over 300 m does not change.
5. Height = A x 1.35 m. No ribs within 4 m of water or where the ground is steeper than 15 degrees (walls belong to the
   rock fabric).

**Checks to run when it is built**: ledge spacing and height at 1 m against the table above; the 1 m ground averaged back
to 8 m within 0.2 m rms of the 8 m tile; a 500 m isometric beside Lewis's 50 cm lidar shown at 1 m; tiles agree exactly
at their edges.

## Final settings (lead's review of 20:22): the hand-over to North

Changes after round 5: `erosion.weak_log` 0.8 to 1.1 (band relief closer to Lewis without more lochans);
`where.peat_fill_m2` 8,000 to 16,000 and `where.peat_narrow_m` 24 (lochans on gentle ground 5.1 to 3.5 per km2); the
grain bearing is saved as `scoured_grain_deg` for the 1 m stage. Ribs at 8 m stay at 1.2 m: on or off they change the
band relief by under 0.01 m.

The 3 km square round (-65.4, -61.0), 16 km tile, final: knob relief 2.46 m, tops 5.6 per km2, lakes 2.8 per km2 on
the plateau and 3.5 on gentle ground, lake share 9.3 % on gentle ground, shore ratio 1.31, knob width 121 m, knob
spacing 387 m (real 260 to 376), bearing 103 at strength 0.59; band relief 0.12 / 0.35 / 0.88 / 1.57 m (Lewis at 8 m
0.20 / 0.48 / 1.04 / 2.01, south-east Lewis 0.15 / 0.33 / 0.71 / 1.31); ledges 72 m apart, 1.56 m high (Lewis at 8 m
60 m, 1.23 m); diagonal streaks 0.84 (unchanged). Summits 0.0 m, trough floors 0.01 m, walls 0.08 m (99th percentile),
no new sea from the step. Cost: the step 217 s, the whole ice-forms run 452 s, peak 6.3 GB.

To run with the step on: `scoured.enabled: true` in `config/iceforms.yaml`; everything else is in `config/scoured.yaml`
as committed (`method: process`, `iceforms_scour_amp_m: 7`, `iceforms_basins_depth_m: 0`). The step needs nothing
outside the repository.

Left with North: thin sliver lakes 16 to 22 m wide next to bigger lakes (for example near (-66.65, -60.99)) come from
the water step's ragged-shore band, not from closed hollows (the step's peat fill does not see them).
