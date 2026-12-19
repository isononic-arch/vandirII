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

By eye (`pictures/iso_1500m_scour_7_vs_15.jpg`): at 15 m the smooth swells between lakes still rule; at 7 m the ground
is knobby everywhere, as on Lewis, but dry. Isometric pictures: `iso_3km_water.jpg`, `iso_3km_drained.jpg`,
`iso_600m_water.jpg` (the step with scour 7 m and joint basins off, beside the Vidda, Lewis and Parry Sound).

Moves with scour 7 m and joint basins off: summits 0.0 m, trough floors 0.0 m, walls 0.03 m at the 99th percentile,
no new sea, mean change over 600 m at most 1.7 m.
