# East at 8 m (iteration 7)

**Everything here is a PROPOSAL** until Nick confirms it. Settings live in `config/east.yaml`; the switches that hook the
new steps into the 8 m pass are `region.east_*` in `config/planet.yaml`. Nothing here changes the 64 m whole map.

Base: the agreed whole map (fingerprint SAME: land 8,036.5 km2, East 3,438.8 km2, highest 1,812.5 m), rebuilt here on
19 December from the lead's fix 7539d33.

## Run it

```bash
VANDIR_CHECKPOINT=1 python3 -m sim.planet full        # once; then python3 -m studies.planet.fingerprint must print SAME
python3 -m studies.east.real                          # fetch the real places (about 50 MB of tiles, cached in out/reference)
python3 -m sim.east8 east_dry                         # tile 1 (x 24..40, y -12..4): about 28 min, 5.5 GB
python3 -m sim.east8 east_crater                      # tile 2 with the crater (x 14..30, y -3..13)
VANDIR_SET="region.east_transfer=false,region.east_karst=false,region.east_crater=false,region.east_dry_lakes=false" \
  VANDIR_TAG=_A python3 -m sim.east8 east_dry --resume sea     # the same tile, our kernel's relief only (recipe A), 6 min
python3 -m studies.east.report numbers east_dry       # numbers beside the real places
python3 -m studies.east.report lineup east_dry        # 4 km panels: ours beside real places
python3 -m studies.east.report crater east_crater     # the crater beside Meteor, Tswaing, Wolfe Creek, Lonar
python3 -m studies.east.report karst east_crater      # our limestone beside the Causse Mejean, the Murge, Gador
python3 -m studies.region.seam out/region/L1_east_dry.npz out/region/L1_east_crater.npz out/east/seam.jpg
python3 -m studies.east.blend                         # which recipe where, all of East
python3 -m studies.east.floods prepare; python3 -m studies.east.floods run F east kd=0.004 a_ch_m2=400 k_bare=8 theta=3
python3 -m studies.east.cones                         # the puy cones on a region run (picture only)
```

`--resume sea` redoes everything after the sea-level cycle from the saved state (`out/region/_state_<tile>_sea.npz`), so a
change to the East steps costs minutes, not half an hour.

## What is built

| Step | Module | What it does | Keyed on |
|---|---|---|---|
| Real detail (B) | `sim/transfer.py` | The band under about 250 m (gullies and hillside texture; the 64 m map keeps its own valleys) of five real dry places (Temblor Range, Coalinga, Painted Hills, Ciervo and Panoche Hills, Caineville's Mancos Shale) or three dry limestone ones (Edwards Plateau, Devils River, Carlsbad) laid on our ground in 1.3 km patches on a 1 km world lattice: turned so the real downhill follows ours, mirrored by a coin, rescaled by slope, faded on our valley floors and at the coast. Then one unifying erosion pass (20,000 model years, with the slow creep of bare dry ground, 0.004 m2/yr), flat gravel beds in dry channels (ramblas, 20 x sqrt(area km2) m wide) and every closed hollow filled | the 64 m map: node, window, turn, mirror, amplitude, damping, weight; kernel draws by `origin` |
| Which recipe where | `transfer.recipe_weight` | Weight of B = dry(runoff, 0.08 to 0.30 m/yr) x rock fit, blurred 400 m: our kernel (A) on the wet range, B on dry soft rock, a band between | 64 m runoff and rock |
| Karst | `sim/karst.py` | Dolines on gentle limestone (density by rain, size log-uniform 40 to 250 m, depth 0.10 to 0.30 of the width, soil floors), a swallow hole and blind hollow where a stream of 1 km2 or more runs off shale onto limestone, dry valleys, poljes only where a closed basin of 1 km2 exists | a 50 m world lattice, 64 m fields |
| The crater | `sim/crater.py` | Pike's simple crater at spot B: 1.2 km, fresh depth 0.20 D, rim 0.036 D, a third filled with breccia at once; a squarish outline from two joint sets, ejecta falling as (r/R)^-3 in 7 lobes; aged 100,000 years (creep, 14 gullies of varied depth and course, ledges, playa silt); its pond from the water balance | its own name |
| Dry lakes | `east8.dry_lakes` | After the water is routed: a closed hollow on limestone stays dry (the water goes down the joints); elsewhere in dry country it holds only the area its inflow can keep against evaporation and 0.5 m/yr of seepage, and one that cannot keep a hectare is a dry pan (`east_pan`, a clay floor for the soil step). Every surviving pond is listed in the tile's json | |
| Puy cones | `sim/cones.py` | Four scoria cones and their lava flows in the graben, for a picture on a region run only: they belong in the 64 m map | the design's vents |

The same real window comes back no closer than 25 km (dry pool, 1,125 windows in two slope classes) or 27 km
(limestone pool, 675 windows), beyond the 16 km view distance. No source is a yardstick.

## Which recipe where (picture: `pictures/blend_east.jpg`)

On all of East (3,439 km2 at 64 m): real detail 1,002 km2, our kernel 1,748 km2, the band between them 690 km2. The
band follows the rain gradient from the wet range down to the lee basin, several kilometres wide, and the rock contacts
(the basalt mesa round x 21, y 1 sits in it: basalt fits the dry sources less well). It is never a line.
`pictures/blend_close_east_crater.jpg` is a 4 km close-up across it (round x 16, y -1) with the weight's 0.1, 0.5 and
0.9 lines: the valleys run straight through, and no seam shows between our kernel's relief and the real detail.

For the 64 m batch (the lead's question): the diagonal hatching on the 64 m map is a strict ripple of exactly 4 cells
(256 m) on the diagonal, about 100 times the background power at that scale, already in the checkpoint before the
sea-level cycle. 256 m is the first stage's cell, so it is most likely that stage's diagonal facets carried through the
cubic refinements.

## Tile 1: East's dry hills (x 24..40, y -12..4)

Final run: the agreed map, the 8 m third cut (our kernel's relief stage everywhere), then the East steps. Measured on the
tile itself, not its 4 km margin. B = everything on; A = the same run with the East switches off.

Following the lead's review, fine measures are judged only against the six places with 10 m data (USGS 3DEP: Diablo
Range, John Day, Badlands of South Dakota, Painted Desert, Mecca Hills, the Book Cliffs near Woodside); the Spanish and
Negev places (EU-DEM, SRTM, 25 to 30 m) count for the long-wave spectrum only. (By the spectral test their data is not
in fact coarser than the US places': Tabernas and Gebas keep detail to 22 m, the US places 27 to 41 m.)

| | ours: B real detail | ours: A our kernel | real: tabernas | real: bardenas | real: gebas | real: negev | real: diablo | real: john_day | real: badlands_sd | real: painted_desert | real: mecca_hills | real: book_cliffs | real range |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Median slope, deg | 13 | 13.8 | 8.34 | 2.42 | 4.49 | 6.25 | 20.2 | 12.8 | 1.98 | 1.74 | 9.34 | 5.3 | 1.74 to 20.2 |
| 90th pct slope, deg | 25.2 | 29.7 | 20.5 | 9.99 | 14.9 | 16.5 | 31.5 | 25.7 | 16.8 | 9.66 | 30.3 | 23 | 9.66 to 31.5 |
| Share over 35 deg | 0.0166 | 0.0399 | 0.00357 | 0.000267 | 0.002 | 0.00621 | 0.0461 | 0.0135 | 0.0155 | 0.00111 | 0.0559 | 0.0374 | 0.00111 to 0.0559 |
| Spectral slope 0.2-10 km | 3.5 | 3.3 | 3.46 | 3.34 | 3.52 | 3.39 | 3.24 | 3.37 | 3.09 | 3.42 | 2.92 | 3.23 | 2.92 to 3.52 |
| Spectral slope 40-600 m | 4.43 | 4.77 | 5.67 | 5.71 | 5.24 | 4.8 | 4.27 | 4.78 | 3.15 | 3.48 | 3.53 | 4.15 | 3.15 to 4.78 |
| Fine drainage, km/km2 | 5.34 | 3.88 | 6.43 | 6.22 | 7.04 | 6.26 | 6.2 | 5.34 | 6.87 | 7.78 | 8.28 | 6.83 | 5.34 to 8.28 |
| Hilltop curvature, 1/m | -0.00831 | -0.00582 | -0.0045 | -0.00263 | -0.00302 | -0.00493 | -0.0155 | -0.00746 | -0.00955 | -0.006 | -0.0188 | -0.00875 | -0.0188 to -0.006 |
| Valley shape b | 0.889 | 0.887 | 1.56 | 1.42 | 1.54 | 1.12 | 0.901 | 1.12 | 0.94 | 1.05 | 0.991 | 0.929 | 0.901 to 1.12 |
| Valley floor width, m | 32 | 32 | 96 | 208 | 112 | 96 | 32 | 48 | 128 | 240 | 64 | 64 | 32 to 240 |
| Channel steepness ksn, m^0.9 | 26.7 | 29.3 | 38.5 | 8.89 | 24 | 18.7 | 27.5 | 43 | 3.31 | 6.75 | 26.2 | 15.5 | 3.31 to 43 |
| River concavity | 0.547 | 0.532 | 0.286 | 0.264 | 0.176 | 0.147 | 0.497 | 0.251 | 0.346 | 0.298 | 0.118 | 0.323 | 0.118 to 0.497 |
| (range: fine measures from the 10 m places only: badlands_sd, book_cliffs, diablo, john_day, mecca_hills, painted_desert) |  |  |  |  |  |  |  |  |  |  |  |  | |
| Inside the real range | 9 of 11 | 7 of 11 |  |  |  |  |  |  |  |  |  |  | |

**Real detail: 9 of 11. Our kernel: 7 of 11.** B misses valley shape by a hair (0.889 against 0.901) and river
concavity (0.55 against at most 0.50), which A shares (0.53): that comes from the 8 m pass, not the detail.

### Does the detail hang on the 64 m skeleton? (`skeleton.py`, `pictures/drainage_east_dry.jpg`)

| | B (first cut: bands under 600 m) | B (final: under 250 m) | A | real places |
|---|---|---|---|---|
| 64 m channels over 1 km2 still 8 m valley bottoms within 75 m | 82 % | 95.4 % | 97.4 % | 95.5 to 99.8 % |
| Horton bifurcation ratio | 4.25 | 4.54 | 4.40 | 4.2 to 4.6 |
| Horton length ratio | 2.25 | 2.21 | 2.23 | 2.0 to 2.5 |

The lead saw the 64 m valley skeleton muddied into lumps; the first measure confirmed it. The cause: the first cut took
everything under about 600 m from the real places, but the 64 m map's own side valleys are 300 to 600 m apart, so it
erased them and laid unaligned real ones in their place. The split is now a 55 m Gaussian (bands under about 250 m:
gullies and hillside texture) with stronger damping on 64 m valleys (from 0.25 km2). That alone made the ground too
smooth under 600 m and too thinly drained (7 of 11): the unifying pass's creep, set for wet ranges (0.01 m2/yr), wore
the short waves away; with bare dry ground's 0.004 (the flood trial's finding) it reached 10 of 11 on a trial and 9 of
11 in the final run. The share of ground reaching a trunk without a hollow cannot separate anything: real elevation
models are full of small pits (0.2 to 0.8 against our 0.99).

### Ponds and dry pans

A closed hollow in dry country is a dry pan (`east_pan`, a clay floor for the soil step) unless its water balance keeps
at least a hectare of water against evaporation, less rain, plus 0.5 m a year of seepage; on limestone it is always dry.
First run: 2.8 km2 of ponds; final run: none inside tile 1. Three seasonal ponds survive in its western margin (x 20 to
22, 0.6 to 1.0 ha, fed by 0.7 to 2.4 l/s, where the rain is wetter); each is listed in `out/region/L1_east_dry.json`.
Pans: 0.07 km2 in the box.

Pictures: `lineup_east_dry.jpg` (ours beside all twelve places), `east_dry_64_vs_8.jpg`, `east_dry_oblique.jpg`,
`drainage_east_dry.jpg`. By eye the 10 m badlands (South Dakota, Painted Desert, Mecca Hills) are still far more finely
dissected than ours at the shortest scales; none of our five sources is as finely cut.

Cost, measured on the third cut: 62 min wall and 6.3 GB peak for a full tile (relief stage 25 min, sea-level cycle 25
min, East steps 8 min); `--resume sea` 9 to 10 min.

## The engine track: rare desert floods (`studies/east/floods.py`)

The kernel copy `studies/east/floods/lem_storm.c` differs from `sim/lem.c` only in river cutting: the year's runoff
passes in floods 1/storm_share times the mean flow for storm_share of the time, and the bed moves only where the flood's
stream power passes a threshold. With it: bare-ground erodibility (k_bare x the 64 m value where dry, after Langbein and
Schumm's peak of sediment yield near 0.3 m of rain), channel heads at 400 m2 (badlands), creep 0.004 m2/yr.

On the fine-relief study's start for this tile (the 64 m map upsampled, the same for all three), the same 11 measures:

| | A our kernel | F with desert floods | B real detail | real range |
|---|---|---|---|---|
| Fine drainage, km/km2 | 3.07 | 4.72 | 5.26 | 5.34 to 7.04 |
| Spectral slope 0.2-10 km | 3.81 | 3.71 | 3.49 | 3.24 to 3.52 |
| Spectral slope 40-600 m | 4.87 | 4.31 | 4.90 | 4.27 to 5.71 |
| Hilltop curvature, 1/m | -0.0018 | -0.0021 | -0.0081 | -0.0155 to -0.0026 |
| Valley shape b | 0.99 | 0.88 | 0.81 | 0.90 to 1.56 |
| Inside the real range (of 11) | 8 | 7 | 8 | |

Trials on an 8 km corner (x 24..32, y -12..-4): storms and a threshold alone lowered drainage density (3.0 to 3.6: with
the kernel's m = 0.45, the same water in rare floods cuts less, and a threshold only takes more away); bare ground did
the work (8.5 at k_bare 10, a_ch 200, creep 0.003; 6.2 at k_bare 8, a_ch 400, creep 0.004).

**Honest answer: it does not close the gap.** It halves the drainage-density gap and gets the fine spectrum right, but
the hills stay too smooth at long wavelengths, hilltops too broad and flat (curvature -0.002 against -0.0026 or
more convex in every real place) and valleys too V-shaped, and by eye
(`pictures/floods_east.jpg`) it etches fine rills into hill forms that stay smooth, a combed look B does not have.
What is missing is the time and the slope processes that shape whole hillsides, not more flood power. Recipe B stays
on East (Nick's provisional ruling). The kernel change stays in the study copy; it goes into `sim/lem.c` behind
parameters that are off by default only if the lead wants to carry the track on after the third cut.

## Tile 2: the crater tile (x 14..30, y -3..13), karst and the seam

### Seam with tile 1

The two tiles overlap over 42 km2 (x 24..30, y -3..4), all dry country. Each was computed alone with its own 4 km
margin.

- Second cut of the 8 m pass: 99.4 % of land within 1 m (the plan's bar 98.8 %).
- Third cut (final): 98.5 %, just under the bar; 90th percentile 0.18 m, 99th 1.3 m, largest 12 m; the sea agrees;
  84 % of the biggest-flow cells are shared. Within 1 m rises from 26 % next to a tile edge to 99 % far inside.
- The transferred detail and the recipe weight are identical to the bit in the overlap (largest difference 0.0 m). What
  differs is the ground under them: the third cut's relief stage (our kernel) runs everywhere first and, as the lead
  measured on West, does not match between boxes; the short unifying pass keeps part of that difference. The fourth
  cut's join along the 64 m map's divides is the cure for both.

### Karst (`pictures/karst_east_crater.jpg`)

Doline density and size are set from the literature, not from the yardsticks: 25 m data cannot tell a doline from noise
(one detector finds 0.9 closed hollows per km2 on the Tabernas badlands, which have none, and 0.5 to 0.7 on the Causse
Mejean and Gador). Published counts: about 13 depressions per km2 in the Sierra Gorda (Granada, about 1 m of rain;
Pardo-Iguzquiza and others), 10 to 35 per km2 from lidar on Croatian karst plateaus (doi 10.3390/rs16050737); scaled by
rain for East's 0.33 m, about 2 per km2 of gentle limestone. They are relict and soil-floored: shallow bowls, depth
0.05 to 0.15 of the width (the first setting, 0.10 to 0.30, made 250 m dolines 25 to 75 m deep). Since the review a
doline needs limestone in the 8 m rock as well as on the 64 m map.

Final crater-tile box: 65 dolines, 44 swallow holes, about 120 km of dry valleys, no closed basin of 1 km2 (no polje,
none forced). The detector, after blurring ours to 25 m, now finds only 4 hollows on the tile's limestone, 8 % as deep
as wide: most likely the 6 m swallow-hole hollows, not dolines. **Unverified**: real dry-karst lidar (Gador, or the
Negev's limestone) is needed to judge the dolines.

### The crater (`pictures/crater_east_crater.jpg`, `crater_close_east_crater.jpg`)

| | ours (PROPOSAL) | Meteor Crater | Tswaing | Wolfe Creek | Lonar |
|---|---|---|---|---|---|
| Age, thousand years | 100 (proposed) | about 50 | about 220 | about 120 | about 570 |
| Diameter rim to rim, m | 1,240 | 1,160 | 1,110 | 930 | 1,770 |
| Depth rim to floor, m | 157 | 170 | 99 (to its lake) | 47 | 176 (to its lake) |
| Depth / diameter | 0.126 | 0.147 | 0.089 | 0.050 | 0.100 |
| Rim above the old ground, m | 44 | 50 | 33 | 22 | 27 |
| Steepest inner wall, deg | 32 | 45 | 27 | 25 | 31 |
| Flat floor, m | 252 | 233 | (lake) | 228 | (lake) |

Real values measured here from the elevation data with the same code (Meteor's published 1.19 km, 170 m and 45 to 60 m
of rim agree). Ours stands on hilly ground, so its rim is measured against the ground before the crater, not a plain.

- Built from Pike's measured shape of fresh simple craters, a third to a half of the bowl filled at once by breccia,
  then aged 100,000 years in a dry climate (slope wear, gullies, rock ledges, 6 m of playa silt): it lands between
  Meteor Crater (younger, drier) and Wolfe Creek (older, half buried), as proposed.
- A squarish outline from two joint sets, like Meteor's in jointed limestone; ejecta in lobes. In 100,000 years the
  apron survives on spurs and ridges and is washed off valley floors and hollows (the first run let it dam the small
  valleys round the crater into ponds of up to 20 ha); what small hollows remain are filled with silt.
- The floor: about 1.2 km2 inside the rim, 0.34 m of rain, an eighth of it running to the floor in storms, against
  1.4 m of evaporation and 0.5 m of seepage into the breccia: the balance keeps a shallow pond of about 2.5 ha on
  average on a 4 ha playa, dry in summer. Real dry craters agree: Meteor and Wolfe Creek have dry floors, Tswaing
  (0.6 m of rain) and Lonar (0.75 m) keep salt lakes.
- Still to judge by eye: the rim stands less proud than Meteor's because ours sits among hills of 100 to 300 m.

## Round 3 (after the lead's review of 771ba4a): recipe C, sharp yardsticks, the fourth cut

Merged the fourth cut of the 8 m pass. Tile 1 run three ways from one sea-level state, notch on; scored against the
eight sharp (USGS 3DEP 10 m) dry places only: Diablo, John Day, Badlands of South Dakota, Painted Desert, Mecca
Hills, Book Cliffs (Woodside), Panamint fans, Zabriskie badlands. Spain's 5 m lidar model is not reachable from this
session (centrodedescargas.cnig.es gives an empty reply; its download is an interactive form).

| | C (default) | B | A |
|---|---|---|---|
| Inside the sharp real range (of 11) | **10** | 8 | 6 |
| 64 m channels kept as 8 m valley bottoms (pass mark 95 %) | 97.6 % | 95.6 % | 97.7 % |
| Fine drainage, km/km2 (real 5.3 to 15.8) | 6.4 | 5.7 | 3.3 |
| River concavity (real 0.12 to 0.50) | 0.59 | 0.58 | 0.53 |

- **Recipe C** (`transfer.recipe: C`): our kernel's own 8 m network is kept whole as the skeleton; the real band under
  about 250 m is added on top (x 0.8) only as hillside texture, fading in from 8 to 40 m away from every channel of
  0.03 km2 or more; no unifying pass (it would cut a second network). 52 s per tile against 6 min for B.
- A on the fourth cut is too smooth in dry country (fine drainage 3.3, hilltops nearly flat): the fourth cut fades
  fine incision on gentle 64 m ground, and East's lee hills are mostly gentle at 64 m.
- By eye (`pictures/lineup_east_dry.jpg`): C and B read as organised valleys with gullied slopes, closer to Diablo and
  John Day than to the 10 m badlands, which are far more finely cut than anything we make. C inherits the kernel's
  straight narrow trenches (spot 2): the same window of A has 510 cells cut over 4 m into narrow trenches, C 867.
- Ponds: none inside tile 1. Off the limestone a hollow that cannot keep 1 ha of water is silted to its spill level;
  on the limestone it is a dry doline.
- Dolines are soft bowls, (1 - q^2)^2, depth 0.04 to 0.12 of the width (the funnel's sunlit wall read as a crater rim);
  blurred to 25 m their depth/width is 0.031, inside the real 0.011 to 0.039.
- Crater (fourth cut): 1,270 m, depth/width 0.124, rim 40 m above the old ground, walls 32.5 degrees, floor 253 m; the
  seasonal pond is a mask on a dry playa; the apron's hummocks scale with the ejecta and its edge follows the lobes.
  Still wrong: the valleys the apron blocked are silted into a broad flat east of the rim; they should be cut through.
- Cones (picture only): a little oval, horseshoe breaches, flows that widen into lobed fronts, fill low ground,
  levees and ragged edges.
- Seam on the fourth cut with C: 97.5 % within 1 m (bar 98.8 %): C keeps the whole of our kernel's box-to-box
  difference (no unifying pass to blur it); the real detail itself matches to the bit. The lead's catchment-cut join
  (`python3 -m sim.region join`) is the cure; not yet tried.

### The 256 m diagonal ripple and the kernel's streaks

- The whole map carries a diagonal ripple of exactly 4 cells of 64 m (256 m), 4.1 times the background power there.
- `sim/finetools.notch_ripple` (a local Gabor notch, overlapping windows agree to 1e-13) takes it to 0.35 on the
  map. Notching only the 8 m pass's starting ground left it at 1.36 after refinement but the relief stage regrew it
  (3.75) and the sea-level cycle doubled it (7.0): the pass reads the un-notched map for its slope floors, pins and
  targets. With both whole-map surfaces notched (`region.notch_ripple`, one marked block, off by default): 1.36 after
  refinement, 1.75 and 2.9 during the relief stage, 3.5 at the end. The 8 m kernel regrows diagonal grain at 256 to
  640 m by itself; the tile's hillsides face every way equally.
- The 45 degree streaks are not flow routing: on planar slopes the kernel's small channels are no more grid-aligned
  than chance (24 % within 5 degrees of a grid direction against 22 %; diagonals 8 % against 11 %). On a round cone the
  kernel's short waves favour the grid axes (diagonal over axis power 0.29 at 16 to 40 m, 0.39 at 40 to 80 m, 0.55 at
  80 to 160 m) while slope directions show none (0.98): an anisotropy in its four-neighbour steps (nonlinear creep
  fluxes or facet slope failure). Handed to the lead (the kernel is theirs).

## East's missing puy cones (`pictures/cones.jpg`, `cones_oblique.jpg`): a proposal for the 64 m batch

The design puts four young scoria cones with six vents in East's graben (`puy_1` to `puy_4` in `config/planet.yaml`), but
the 64 m whole map does not show them: a cone under 1 km across is about 15 cells of 64 m, and the 64 m erosion wears
it into the graben floor (69 to 78 m at the vents). They need the 64 m map, which this session must not change, so
`sim/cones.py` draws them on a copy of an 8 m region run of the graben (x 38..48, y -24..-10; 18 min, 4.2 GB) for the
picture only; nothing is written back.

- Shape from measured scoria cones (Wood 1980): height 0.18 of the base width, a summit crater 0.4 of the width across,
  flanks at the angle of repose of loose scoria. Heights from the design's summits less the graben floor: 73 to 168 m,
  base widths 400 to 940 m (Puy de Pariou: 210 m and about 900 m; Puy de Come: 250 m and 1 km).
- Each sends a lava flow (a coulee) down the graben floor, 500 m wide and 20 m thick with a blocky surface and levees;
  four of the six vents are breached towards their flows in a wide horseshoe, as Puy de la Vache and Puy de Lassolas are.
- For the 64 m batch: the cones must be built in the 64 m run after its last erosion (they are 10,000 to 40,000 years
  old, younger than every erosion stage), and the graben's river re-routed round them and over the flows; in the
  picture the river still runs where the region run put it, so its water is left off the cones.

## Round 4 (after the lead's 17:05 review): recipe C settled, dolines, the join

- **Tile 1, recipe C (default), lead at 03cc7e4, notch on:** 10 of 11 numbers inside the range of the eight sharp 10 m
  dry places (B 8, A 7); the one miss is river concavity 0.60 against at most 0.50 (a 64 m matter, Nick's batch). 97.2 %
  of the 64 m map's channels over 1 km2 are still 8 m valley bottoms (pass mark 95 %; real places 91.7 to 99.9 %).
- **Patchwork:** the clumps came from the recipe weight, not the real detail (with the weight divided out the
  clumpiness falls to 0.17; real Diablo 0.12, John Day 0.19, Book Cliffs 0.29). The weight's rock part now reads the 8 m
  rock blurred over 60 m instead of the 64 m rock.
- **Dolines (PROPOSAL):** each bowl is now cut below the lowest point of its own rim, so on a slope it is a closed
  hollow, not a scoop open downhill. Closed: 99 % (was 24 %), median 3.3 to 3.5 m deep, dry. Against 1 m lidar brought to
  8 m: Kaibab Plateau 4.9 m, Texas Gypsum Plain 2.9 m. Density 0.68 per km2 placed, 0.85 per km2 detected on gentle
  ground (real 0.19 Murge to 1.98 Gador; lidar 0.5 to 0.8). No dolines or swallow holes on the crater or its ejecta
  (Meteor Crater sits on Kaibab limestone and holds none).
- **The join:** `python3 -m sim.region join east_join east_dry_ice east_crater_ice --box 21,33,-6,7 --cut`. The join's
  clean-up had filled the crater bowl (1.06 km2, 29 m mean); it now carries the crater, dolines and swallow holes from
  the owning tile and keeps them open (marked blocks in `join`): 0.12 km2 filled, 1.6 m mean, crater 82.9 m deep.
- **Seam:** the two tiles agree within 1 m on 77 % of their 220 km2 overlap, but that is all edge effect: 61 % disagree
  within 1 km of a tile edge, 13 to 16 % at 1 to 3 km, 3 % at 4 to 6 km, none beyond 6 km. The catchment cut hands each
  catchment to the tile it lies deeper inside: the step across the cut line has median 0.51 m (ordinary neighbouring
  cells 1.01 m) and 97.2 % of cut-line steps are within the 99th percentile of ordinary steps.
- **Crater silt flat (open):** the crater sits across a valley on a slope; the rim dams it and the valley upslope has
  silted to its spill level (0.85 km2, 16 to 21 m of silt). Two tries at a rim breach (a notch cut over the lowest
  saddle) made machine-cut notches and spokes and were reverted. Options for the lead: move the crater a few hundred
  metres onto flatter ground; age the crater with the kernel itself for 100,000 years (the real process); or keep the
  flat as a valley fill behind a dam (as behind the Grand Canyon's lava dams). A third try, to the lead's 18:05 spec (a
  V notch 5 to 15 m deep on each blocked valley's overflow path, round the rim to ground that already drains, a small
  fan past it, a few hectares of fill left), drained the largest flat from 84 ha to 19 to 26 ha but cut stair-stepped
  trenches hugging the rim (`pictures/crater_notch_try.jpg`); not kept.
- **Karst density is unverifiable:** our dolines are within the real range of detected densities, but real small
  dolines are lost in the 25 m and 10 m data we compare with, so the density is not checked against the ground truth.

## Round 5 (after the lead's 21:00 review)

- **Straight slots (spot 2).** The thin north-south ruler lines in C were not the kernel's: both came from one
  Caineville window (node x 34, y -2; source cell row 617, col 1367), the ruler-straight cliff rim of a mesa, turned
  and laid as hillside texture. Every source window within 800 m of a straight run of strong curvature 600 m or longer
  is now dropped (`transfer.straight_screen`, PROPOSAL: 78 of 1,800 windows, mostly Caineville's mesa rims and strike
  ridge, a few cut banks on the Devils River). Spot 2 re-run: the lines are gone. The other straight slots are A's own
  (21,300 of 22,147 straight-slot cells in C are slots in A too): the kernel's 45 and 90 degree valleys, grid grain's.
  Slot counter: `python3 -m studies.east.slots file.npz` (real 10 m ground also scores: John Day 11,126 straight-slot
  cells per 256 km2, so use it as before/after on one box).
- **Seam.** Measured on the tiles' kept boxes (not their 4 km run margins), the two tiles agree within 1 m on 97.5 %
  of the overlap and 98.4 % beyond 1 km of a box edge (target 98 %). The sea-level state before any East step gives
  the same 97.5 %: East's steps add no disagreement. (Round 4's 77 % counted the run margins.)
- **Dolines.** The uphill wall now rises smoothly over the outer half of the radius (round 4's cut left a circular step,
  a ring in the hillshade), and no doline is placed where its own rim tilts more than 6 degrees across it (a closed bowl
  there needs a cliff on its uphill wall). Test in tests/test_east8.py.
- **Crater site (`studies/east/crater_site.py`, `pictures/crater_site.jpg`).** Scored every centre on a 40 m grid
  within 1 km of spot B by the upslope catchment its footprint (1.3 radii) blocks and its mean slope. No plain or bench
  exists there: spot B blocks 15.2 km2 on 7 degrees; the best three block 0.10 to 3.6 km2 but lie on 10 to 19 degree
  hillsides with 310 to 540 m of relief under the footprint. Within 3 km the best is x 19.2, y 4.6 (2.7 km west):
  4.1 degrees, 0.15 km2 blocked, 113 m of relief. Stopped here as the ruling says; the kernel ageing waits on the site.
- Rim and bowl (round 4 stamp): ours 41.7 m above the old ground, bowl 158 m deep; Meteor 50 m above its plain and
  170 m deep, Tswaing 33 and 99, Wolfe Creek 22 and 47, Lonar 27 and 176.

## Plan for all of East (measured)

- 31 tiles of 16 km hold East's land (24 with more than 20 km2). Each is a 24 km box with its margin: on the third
  cut 61 to 62 min wall and 6.2 to 6.3 GB at peak. One at a time: about 32 h; two at once (12.6 GB of 15): about 16 h.
- Every tile is resumable after its sea-level cycle (`--resume sea`, 9 to 10 min), so a change to the East steps
  re-runs all of East in about 5 h.
- Not started: it waits on the lead's go and on the fourth cut's join (the seam is 98.5 % on the third cut).

## What is still wrong

- River concavity 0.60 against at most 0.50 real: a 64 m matter for Nick's batch.
- The crater's silt flat east of its rim (see Round 4); its rim stands less proud than Meteor's among hills.
- Our dry hills are less finely cut than real 10 m badlands at the shortest scales; the kernel regrows a diagonal
  grain the notch cannot stop (masking valleys halves the ripple, owned by the grid-grain session).
- The tiles disagree within 1 to 3 km of their edges; the catchment-cut join is what makes the seam clean.
- The desert-flood engine closes half the drainage gap; it stays a study (not in `sim/lem.c`).
- The cones are a picture only until Nick's 64 m batch.
