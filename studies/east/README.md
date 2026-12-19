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
| Real detail (B) | `sim/transfer.py` | The band under about 600 m of five real dry places (Temblor Range, Coalinga, Painted Hills, Ciervo and Panoche Hills, Caineville's Mancos Shale) or three dry limestone ones (Edwards Plateau, Devils River, Carlsbad) laid on our ground in 1.3 km patches on a 1 km world lattice: turned so the real downhill follows ours, mirrored by a coin, rescaled by slope, faded on our valley floors and at the coast. Then one unifying erosion pass (20,000 model years), flat gravel beds in dry channels (ramblas, 20 x sqrt(area km2) m wide) and every closed hollow filled | the 64 m map: node, window, turn, mirror, amplitude, damping, weight; kernel draws by `origin` |
| Which recipe where | `transfer.recipe_weight` | Weight of B = dry(runoff, 0.08 to 0.30 m/yr) x rock fit, blurred 400 m: our kernel (A) on the wet range, B on dry soft rock, a band between | 64 m runoff and rock |
| Karst | `sim/karst.py` | Dolines on gentle limestone (density by rain, size log-uniform 40 to 250 m, depth 0.10 to 0.30 of the width, soil floors), a swallow hole and blind hollow where a stream of 1 km2 or more runs off shale onto limestone, dry valleys, poljes only where a closed basin of 1 km2 exists | a 50 m world lattice, 64 m fields |
| The crater | `sim/crater.py` | Pike's simple crater at spot B: 1.2 km, fresh depth 0.20 D, rim 0.036 D, a third filled with breccia at once; a squarish outline from two joint sets, ejecta falling as (r/R)^-3 in 7 lobes; aged 100,000 years (creep, 14 gullies of varied depth and course, ledges, playa silt); its pond from the water balance | its own name |
| Dry lakes | `east8.dry_lakes` | After the water is routed: a closed hollow on limestone stays dry (the water goes down the joints); elsewhere in dry country it holds only the area its inflow can keep against evaporation | |
| Puy cones | `sim/cones.py` | Four scoria cones and their lava flows in the graben, for a picture on a region run only: they belong in the 64 m map | the design's vents |

The same real window comes back no closer than 25 km (dry pool, 1,125 windows in two slope classes) or 27 km
(limestone pool, 675 windows), beyond the 16 km view distance. No source is a yardstick.

## Which recipe where (picture: `pictures/blend_east.jpg`)

On all of East (3,439 km2 at 64 m): real detail 1,002 km2, our kernel 1,748 km2, the band between them 690 km2. The
band follows the rain gradient from the wet range down to the lee basin, several kilometres wide, and the rock contacts
(the basalt mesa round x 21, y 1 sits in it: basalt fits the dry sources less well). It is never a line.

## Tile 1: East's dry hills (x 24..40, y -12..4)

Measured on the tile itself (not its 4 km margin), at 8 m, against six real dry places. B = everything on; A = the same
run with the East switches off (our kernel's own 8 m relief, the second cut of the 8 m pass).

| | ours: B real detail | ours: A our kernel | real: tabernas | real: bardenas | real: gebas | real: negev | real: diablo | real: john_day | real range |
|---|---|---|---|---|---|---|---|---|---|
| Median slope, deg | 11.3 | 12.2 | 8.34 | 2.42 | 4.49 | 6.25 | 20.2 | 12.8 | 2.42 to 20.2 |
| 90th pct slope, deg | 23.6 | 21.9 | 20.5 | 9.99 | 14.9 | 16.5 | 31.5 | 25.7 | 9.99 to 31.5 |
| Share over 35 deg | 0.013 | 0.0155 | 0.00357 | 0.000267 | 0.002 | 0.00621 | 0.0461 | 0.0135 | 0.000267 to 0.0461 |
| Spectral slope 0.2-10 km | 3.47 | 3.61 | 3.46 | 3.34 | 3.52 | 3.39 | 3.24 | 3.37 | 3.24 to 3.52 |
| Spectral slope 40-600 m | 4.82 | 4.5 | 5.67 | 5.71 | 5.24 | 4.8 | 4.27 | 4.78 | 4.27 to 5.71 |
| Fine drainage, km/km2 | 5.63 | 6.09 | 6.43 | 6.22 | 7.04 | 6.26 | 6.2 | 5.34 | 5.34 to 7.04 |
| Hilltop curvature, 1/m | -0.00776 | -0.0056 | -0.0045 | -0.00263 | -0.00302 | -0.00493 | -0.0155 | -0.00746 | -0.0155 to -0.00263 |
| Valley shape b | 1.1 | 0.88 | 1.56 | 1.42 | 1.54 | 1.12 | 0.901 | 1.12 | 0.901 to 1.56 |
| Valley floor width, m | 48 | 32 | 96 | 208 | 112 | 96 | 32 | 48 | 32 to 208 |
| Channel steepness ksn, m^0.9 | 21.7 | 29.6 | 38.5 | 8.89 | 24 | 18.7 | 27.5 | 43 | 8.89 to 43 |
| River concavity | 0.533 | 0.574 | 0.286 | 0.264 | 0.176 | 0.147 | 0.497 | 0.251 | 0.147 to 0.497 |
| Inside the real range | 10 of 11 | 8 of 11 |  |  |  |  |  |  | |

Real places: Tabernas badlands (Almeria), Bardenas Reales (Navarra), the Murcia badlands at Gebas, the Negev highlands
round Nahal Zin, the Diablo Range east of San Jose, John Day country (Oregon). Heights from the Mapzen terrarium tiles:
EU-DEM about 25 m under Spain (native detail measured 22 to 41 m), SRTM 30 m under Israel (27 m), USGS 3DEP 10 m in the
United States. Licences: EU-DEM Copernicus (free with attribution), SRTM and 3DEP public domain.

What the tile showed and what changed (pictures `pictures/lineup_east_dry.jpg`, `east_dry_64_vs_8.jpg`, `east_dry_oblique.jpg`):

- The first run kept 2.8 km2 of ponds in closed hollows the transferred detail made on shale. In 0.3 m of rain such a
  hollow fills with silt; the clean-up now fills every one (dolines and the crater are laid afterwards).
- Valley floors were V-shaped (b 0.85). Ramblas 20 x sqrt(area) m wide gave 1.10, inside the real 0.90 to 1.56.
- Damping the detail on every 64 m valley from 0.5 km2 left broad featureless patches; now from 2 km2, to half.
- Still wrong: B's rivers are a little too hollow (concavity 0.53 against at most 0.50); about 0.4 km2 of small ponds
  stay where the water balance allows them.
- Our kernel's own relief is better on this tile than the fine-relief study found (8 of 11, fine drainage 6.1): the 8 m
  pass's sea-level cycle gives it 200,000 years at 8 m. It misses on long-wave smoothness, valley shape and concavity.

Cost, measured (one tile at a time, other light jobs beside it): 30 min wall, 5.7 GB peak; the sea-level cycle 20 min,
the East steps 7 min (transfer 6 min, karst 20 s, crater under 1 s, dry lakes 1 s). `--resume sea`: 9 min.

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

The two tiles overlap over 42 km2 (x 24..30, y -3..4), all dry country where the real detail and its unifying pass act.
Each was computed alone with its own 4 km margin. `python3 -m studies.region.seam`: 99.4 % of land within 1 m (the
plan's bar is 98.8 %), 90th percentile 0.01 m, 99th 0.57 m, largest 32 m (one channel cut in one tile and not the
other); the sea agrees everywhere; 83 % of the biggest-flow cells are the same cells. The world keying holds through the
erosion pass because the kernel's draws are keyed on world position and the overlap lies 4 km from either box's edge.

### Karst (`pictures/karst_east_crater.jpg`)

Measured on the tile's limestone (about 73 km2 of it at 8 m), after blurring ours to the 25 m detail of the real data,
with one detector for all (closed hollows at least 1.5 m deep and 1,500 m2 to 0.5 km2):

| | ours, blurred to 25 m | Causse Mejean | Alta Murgia | Sierra de Gador | real range |
|---|---|---|---|---|---|
| Hollows per km2 | 0.21 | 0.50 | 0.18 | 0.69 | 0.18 to 0.69 |
| ... per km2 of gentle ground | 0.86 | 0.78 | 0.19 | 1.98 | 0.19 to 1.98 |
| Median width, m | 116 | 168 | 248 | 98 | 98 to 248 |
| Median depth, m | 2.3 | 4.4 | 2.4 | 3.8 | 2.4 to 4.4 |
| Depth / width | 0.021 | 0.024 | 0.011 | 0.039 | 0.011 to 0.039 |

Ours sits inside the real range on all five, but this yardstick is weak: 25 m data cannot tell a doline from noise (the
same detector finds 0.9 hollows per km2 on the Tabernas badlands, which have none), and it misses every doline under
about 50 m. The density was therefore set from the literature, not from these counts: about 13 depressions per km2 in
the Sierra Gorda (Granada, about 1 m of rain, Pardo-Iguzquiza and others), 10 to 35 per km2 from lidar on Croatian karst
plateaus (doi 10.3390/rs16050737), scaled down for East's 0.33 m of rain to about 2 per km2 of gentle limestone. At 8 m,
without blurring, our dolines are 70 to 200 m wide and 0.15 of that deep, bowls with soil floors. 82 dolines, 57
swallow holes and 123 km of dry valleys in the tile's 24 km box; no closed basin of 1 km2, so no polje (none forced).
The density is a PROPOSAL; real lidar of a dry karst (Gador or the Negev's limestone) would settle it.

### The crater (`pictures/crater_east_crater.jpg`, `crater_close_east_crater.jpg`)

| | ours (PROPOSAL) | Meteor Crater | Tswaing | Wolfe Creek | Lonar |
|---|---|---|---|---|---|
| Age, thousand years | 100 (proposed) | about 50 | about 220 | about 120 | about 570 |
| Diameter rim to rim, m | 1,290 | 1,160 | 1,110 | 930 | 1,770 |
| Depth rim to floor, m | 162 | 170 | 99 (to its lake) | 47 | 176 (to its lake) |
| Depth / diameter | 0.126 | 0.147 | 0.089 | 0.050 | 0.100 |
| Rim above the old ground, m | 42 | 50 | 33 | 22 | 27 |
| Steepest inner wall, deg | 33 | 45 | 27 | 25 | 31 |
| Flat floor, m | 251 | 233 | (lake) | 228 | (lake) |

Real values measured here from the elevation data with the same code (Meteor's published 1.19 km, 170 m and 45 to 60 m
of rim agree). Ours stands on hilly ground, so its rim is measured against the ground before the crater, not a plain.

- Built from Pike's measured shape of fresh simple craters, a third to a half of the bowl filled at once by breccia,
  then aged 100,000 years in a dry climate (slope wear, gullies, rock ledges, 6 m of playa silt): it lands between
  Meteor Crater (younger, drier) and Wolfe Creek (older, half buried), as proposed.
- A squarish outline from two joint sets, like Meteor's in jointed limestone; ejecta in lobes. In 100,000 years the
  apron survives on spurs and ridges and is washed off valley floors and hollows (the first run let it dam the small
  valleys round the crater into ponds of up to 20 ha); what small hollows remain are filled with silt.
- The floor: about 1.2 km2 inside the rim, 0.34 m of rain, an eighth of it running to the floor in storms, against
  1.4 m of evaporation and 0.5 m of seepage into the breccia: the balance keeps a shallow pond of about 2.3 ha on
  average on a 4 ha playa, dry in summer. Real dry craters agree: Meteor and Wolfe Creek have dry floors, Tswaing
  (0.6 m of rain) and Lonar (0.75 m) keep salt lakes.
- Still to judge by eye: the rim stands less proud than Meteor's because ours sits among hills of 100 to 300 m.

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

## Plan for all of East (measured on the two tiles)

- 31 tiles of 16 km hold East's land (24 with more than 20 km2). Each is a 24 km box with its margin: 30 to 35 min
  wall and 5.5 to 5.9 GB at peak, one at a time with light jobs beside it (the sea-level cycle 19 to 20 min, the East
  steps 7 to 9 min). One at a time: about 16 h. Two at once fit in 12 GB of the 15: about 8 to 9 h, if the lead allows.
- Every tile is resumable after its sea-level cycle (`--resume sea`, 9 min), so a change to the East steps re-runs all
  of East in about 5 h.
- Neighbouring tiles need no overlap beyond the 4 km margin: the seam test was run on overlapping tiles and agreed to
  99.4 % within 1 m.
- The third cut of the 8 m pass (the lead's) changes what A is on the wet range and may change the time per tile.

## What is still wrong

- B's rivers are a little too hollow in their long profile (concavity 0.53 against at most 0.50).
- Doline density and size rest on the literature, not on a real dry-karst measurement: free data is too coarse.
- The desert-flood engine closes only half the drainage gap; it stays a study.
- The crater's rim stands less proud than Meteor's, because it sits among hills; a flat patch of silt-filled hollows lies just
  east of its rim, and three ponds under 1 ha stay on the apron. Otherwise it is inside the real range.
- The cones are a picture only until Nick's 64 m batch.
- `sim/transfer.py` borrows the fine-relief study's helpers (`studies/relief/common.py`, `candidates.open_rim`): once B is
  confirmed they belong in `sim/`.



