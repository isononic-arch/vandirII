# Grid grain in the 8 m pass (PROPOSAL)

Side session of 19 December 2026, brief `studies/sessions/grid_grain.md`. Everything here is a proposal; every option is
off by default, and with the options off the kernel and the 8 m pass are bit for bit what they were (tests/test_grain.py).

The 8 m ground shows the square grid it was computed on. Two separate things:

- **A**: the erosion kernel favours some grid bearings at short waves.
- **B**: valleys run in straight lines at 45 and 90 degrees, inherited from the 64 m map's eight-way routing.

## Commands

| Command | What it gives |
|---|---|
| `python3 -m studies.grain.real` | the real yardsticks at 8 m (16 km boxes) in `out/grain/real/` |
| `python3 -m studies.grain.yardsticks` | `yardsticks.md`: both measures on real ground |
| `python3 -m studies.grain.cone CASE[@seed] ...` | the cone test, one line per run |
| `python3 -m studies.grain.cone_table LOG ...` | means and standard errors over seeds |
| `python3 -m studies.grain.boxes NAME BASE x0,x1,y0,y1` | both measures and the must-hold checks on a region run |
| `python3 -m studies.grain.pictures cone` / `box ...` | the pictures in `pictures/` |
| `VANDIR_REGION_SET='{"grain.creep": 1, "grain.warp.enabled": true}' python3 -m sim.region west x0,x1,y0,y1 NAME` | an 8 m run with the options on |

## The two measures (`measure.py`), the same code on real ground and on ours

1. **Diagonal over axis power** by wavelength band. Plane removed, round Hann window, periodogram; wave vectors within
   15 degrees of the axes against those within 15 degrees of the diagonals. A square (separable) window leaks the
   strong long-wave power along the two axes and would itself read as axis bias, so the window is round. White and
   fractal noise read 1.00 +- 0.05.
2. **Straight valleys on grid bearings**. The measure works on main stems: channels over 0.1 km2, each followed down
   through the confluences where it is the larger branch. A straight run is a stretch over 400 m whose cells all lie
   within 12 m of the run's chord. The result is the share of channel length in straight runs within 5 degrees of
   0, 45, 90 and 135 degrees. Two traps were found and avoided:
   - Any D8 tracer draws its own straight grid-bearing lines on planes and flats, on real ground too (a 3 to 7 times
     "excess" there). So the raster is turned 22.5 degrees before tracing, and run bearings are turned back. The
     tracer's own bearings then fall halfway between the world's grid bearings.
   - Cutting channels at every confluence chops a straight trunk into short pieces wherever gullies join it.

## Yardsticks on real ground (`yardsticks.md`)

USGS 3DEP 1/3 arc-second (about 10 m) through the project's terrarium fetcher, at 8 m. Dry places for East: John Day,
Diablo Range, Book Cliffs. Wet steep places for West: Oregon Coast Range (Cape Perpetua), Olympic foothills (Queets),
King Range, Klamath coast.

- Diagonal over axis, 40 to 640 m: 0.79 to 1.25 on every place and band.
- The 16 to 40 m band reads 1.05 to 1.41, and about 1/r when the DEM is turned 45 degrees. That is the data's own
  separable resampling, not the ground, so ours is judged from 40 m up.
- Straight valleys on grid bearings: 0.0 to 1.4 % of channel length, about the same as on control bearings.

## A: the cone test (`cone.py`)

A round cone 6 km across and 900 m high, the 8 m relief settings (k x 10, channel heads 2,000 m2, nonlinear creep
0.005 m2/yr, failure at 39 degrees), 60,000 years, white roughness. The grain is measured on the ground that grew on
the cone. One cone holds only a few dozen large valleys, so its spectrum is noisy: one seed misled this study once
(see below). Every number here is a mean over 6 to 8 seeds, with its standard error.

| case | slope bias | 16-40 m | 40-80 m | 80-160 m | 256-640 m |
|---|---|---|---|---|---|
| kernel as it is | 1.12 | 0.79 +- 0.01 | 0.75 +- 0.02 | 0.75 +- 0.02 | 1.00 +- 0.03 |
| linear creep | 0.98 | 0.92 +- 0.04 | 0.94 +- 0.05 | 0.99 +- 0.05 | 1.01 +- 0.07 |
| no creep | 0.99 | 0.96 +- 0.06 | 1.00 +- 0.08 | 1.02 +- 0.08 | 0.99 +- 0.09 |
| slope failure alone | 1.00 | 1.00 +- 0.01 | 1.03 +- 0.01 | 1.01 +- 0.02 | 1.02 +- 0.05 |
| rivers alone | 1.16 | 2.12 +- 0.03 | 1.82 +- 0.05 | 1.54 +- 0.05 | 0.99 +- 0.10 |
| isotropic creep (bit 1) | 1.00 | 0.85 +- 0.04 | 0.83 +- 0.05 | 0.87 +- 0.05 | 1.29 +- 0.06 |
| isotropic creep, nine-point (bits 1+2) | 1.00 | 0.92 +- 0.05 | 0.93 +- 0.06 | 0.99 +- 0.06 | 1.55 +- 0.10 |

(Slope bias: mean slope where the fall line faces a diagonal over where it faces an axis.)

- **Cause of the axis lean: the nonlinear soil creep.** Its factor 1 / (1 - (S/Sc)^2) read only the step across each
  cell edge. A slope facing a grid axis put its whole gradient into that step; a slope facing a diagonal put only 0.7
  of it. So axis-facing slopes crept faster, and diagonal faces stood 12 % steeper.
- **The rivers lean the other way.** One-cell channels along a diagonal are narrower than along an axis. On steep
  ground slope failure cancels most of that.
- The fix, `grain` bit 1: the factor reads the full slope at the edge. Bit 2 sends creep to the diagonal neighbours
  too (the isotropic nine-point stencil). Together they bring the cone into the real range at 16 to 160 m. Not
  solved: they raise the 256 to 640 m band to 1.55.
- A gentle cone (300 m, 6 degrees, like East's dry hills) leans the other way, 1.2 to 1.3 diagonal at 16 to 80 m:
  there the rivers win.
- Cost: about +10 to 20 % kernel time on the cone.

### East's cone test against this one

East's `studies/east/cone_test.py` (aff8911), run as it is, gives its own 0.29 / 0.39 / 0.55, slope bias 0.98. My
measure on East's eroded cone agrees with East's (0.22 to 0.25 at 16 to 40 m with a round window), and both read white
noise at 1.0. So the measures are not the difference; the erosion regime is.
- East's cone has weak rivers (K 2e-6, 0.3 m/yr of runoff, shale, 14 degrees), so its short waves are the starting
  roughness smoothed by creep: the creep's axis lean in its purest form.
- This cone has K x 10 and 1.5 m/yr, so it is river-dominated, and the rivers lean the other way.
- Bit 1 on East's cone (4 seeds) gives 0.42 / 0.58 / 0.72 (from 0.26 / 0.37 / 0.48); bits 1+2 give 0.61 / 0.71 / 0.76.
  What remains is the discrete stencil at 2 to 20 cells, which no grid stencil makes fully isotropic.

## B: straight valleys, on two 6 km boxes

- East's box: x 28..34, y -9..-3, inside East's dry tile 1.
- West's box: x -84..-78, y -37..-31, inside `west_1`, the hills east of the harbour.
- Each run: 21 minutes and 2.4 GB at peak, on a shared machine.

### Before and after (each against the run before it in the chain: base, then isotropic creep, then a B option on top)

Diagonal over axis at 40-80 / 80-160 / 160-256 / 256-640 m. Straight: share of channel length in straight runs on grid
bearings. Real ground: diagonal over axis 0.79 to 1.25, straight 0.0 to 1.4 %.

| run | 40-80 | 80-160 | 160-256 | 256-640 | straight on grid | land vs base | summits vs 64 m | slope p50 / p90 |
|---|---|---|---|---|---|---|---|---|
| East base (options off) | 5.32 | 6.70 | 5.12 | 3.45 | 16.9 % | | -0.6 % | 9.2 / 16.6 |
| East iso creep | 4.73 | 5.88 | 4.89 | 3.45 | 17.4 % | 0 | -0.6 % | 9.2 / 16.0 |
| East iso + warp 60 m, 0.4-3 km, beta 4 | 4.93 | 5.71 | 3.73 | 2.08 | 8.7 % | 0 | -0.6 % | 9.3 / 16.1 |
| East iso + warp 100 m, 0.4-4 km | 6.07 | 7.70 | 6.10 | 3.13 | 4.7 % | 0 | -0.6 % | 9.2 / 16.1 |
| **East iso + warp 60 m, 0.35-3 km, beta 3** | 5.84 | 6.74 | 4.26 | 1.77 | **2.7 %** | 0 | -0.6 % | 9.3 / 16.3 |
| East iso + corridor | 3.32 | 3.53 | 1.84 | 3.14 | 13.0 % | 0 | -0.6 % | 8.6 / 13.8 |
| East iso + warp 60 m (0.4-3 km) + corridor | 6.62 | 5.90 | 2.28 | 1.83 | 9.5 % | 0 | -0.6 % | 8.7 / 14.1 |
| **East iso + warp 0.35-3 km + jiggle** | 4.60 | 5.36 | 4.20 | 1.80 | **0.9 %** (control 0.8 %) | 0 | -0.6 % | 9.3 / 17.0 |
| West base (options off) | 0.75 | 0.71 | 0.73 | 1.04 | 3.0 % | | +0.7, +0.7 % | 19.8 / 42.4 |
| West re-roll (base, failure noise 0.15 -> 0.1501) | 0.74 | 0.73 | 0.74 | 1.07 | 3.3 % | +0.09 % | +0.6, +0.7 % | 19.8 / 42.4 |
| **West iso creep** | 1.05 | 0.84 | 0.92 | 0.90 | 3.0 % | +0.16 % | +0.8, +0.7 % | 18.9 / 41.2 |
| West iso + warp 60 m, 0.4-3 km | 0.91 | 0.94 | 0.90 | 0.77 | 2.9 % | +0.25 % (vs iso) | +0.8, +0.7 % | 18.0 / 41.2 |
| West iso + corridor | 1.05 | 0.86 | 0.88 | 0.99 | 1.6 % | -0.04 % (vs iso) | +0.8, +0.8 % | 16.9 / 41.0 |
| West iso + warp 0.35-3 km, beta 3 (no low-ground fade) | 1.22 | 1.18 | 1.78 | 0.87 | 3.9 % | +0.30 % (vs iso) | +0.8, +0.8 % | 18.0 / 41.3 |
| **West iso + warp 0.35-3 km + jiggle, low ground faded by distance** | 1.03 | 1.23 | 1.17 | 0.89 | 1.75 % | +0.04 % | +0.8, +0.5 % | 18.7 / 41.3 |

The East re-roll (failure noise 0.15 -> 0.1501 on the iso run) came out identical to three decimals: failure slopes
do not act on East's gentle ground, so it gives no noise floor there.

West's warp with more short waves moved creeks and ponds on the low flat at the harbour head (shore p90 102 m). Every
warp run also closed a drowned valley on the box's south shore that the 64 m map holds open: sea share in a 0.7 km
window 0.36 in the base, 0.34 with iso creep, 0.00 to 0.02 with any warp; the 64 m map has 0.16.
- The first fix faded the shift on low ground by height (`low_m: [5, 20]`). It made things worse: a height fade
  shears a valley's walls, 15 to 30 m up and shifted 30 to 60 m, into its unshifted floor one 64 m cell away.
- The fade is now by distance: none on 64 m ground under 5 m, in full 500 m from it (`low_m: 5`,
  `low_fade_m: [0, 500]`). With it the drowned valley stays open (sea share 0.36) and land is +0.04 % against the
  base.
- In that same run a 35 m3/s river in the box's margin now meets a drowned estuary about 0.5 km further inland, and
  the inflow check counts it lost (ratio 0.0). Its 64 m valley floor sits 0 to 3 m above the sea for over 0.5 km,
  and the shift there is nearly zero. The base, the re-roll, isotropic creep and both plain warps keep it a river;
  the corridor and this run drown it. The same options with one tiny perturbation (failure noise 0.1501) keep it
  a river (inflow 0.98, one fault as in the base). So it is run-to-run chaos on a reach at sea level, not the shift.
- The lead's rule (19 December): the warp and the jiggle act only on boxes whose land is listed (`lands: [east]`),
  and not on West's coastal tiles until the low-shore cases are understood.

## Recommendation (PROPOSAL; the lead and Nick decide)

1. **Isotropic creep (`region.grain.creep: 1`) on every land.**
   - West: its axis grain (0.71 to 0.75) comes into the real range.
   - East: no harm.
   - The whole map is SAME with this code.
   - Cost: +5 to 15 % time.
2. **The warp (0.35 to 3 km, beta 3) and the jiggle on inland ground where the 64 m valleys are straight**, as on
   East's dry hills, after a full tile and its seam. There they take straight grid-bearing valleys from 17 % to 0.9 %.
3. **Not yet on West's coastal tiles.** West has few straight valleys (3.0 % to 1.75 %), and its low shores are
   fragile: a drowned valley closed under a height fade, and a near-sea-level river reach drowned under the
   distance fade.
4. The nine-point creep stencil (bit 2): not recommended until its 256 to 640 m excess on the cone is understood.

## Still wrong

- East's 40 to 160 m bands: 4 to 5 against 0.8 to 1.25. Mostly smooth ground letting inherited creases dominate (see
  the texture test); planar diagonal facets and crests from the 64 m map remain.
- West's 80 to 160 m band at 1.23 with the full set: at the real top.
- One 6 km box per land. The spectral ratio on one box swings from run to run; the straight-valley share is steadier.
- The coast rule "land within 0.1 %": West's re-roll alone moves land by 0.09 %, so the rule sits at the run noise. A
  kernel option changes coast details as any re-roll does.
- Straight creeks on the harbour head's filled flat (a known flaw of the 8 m pass): untouched, since the shift is zero
  on low ground.

Coast: the box's shore moved by a median 8 m (one cell) in every West run, the re-roll included (p90 29 m re-roll, 40 m
iso, 51 m warp). Any change to the kernel re-rolls a run's details, coast included: 46 % of the base's shoreline cells
change side in the re-roll, which changes nothing physical. The warp itself is zero at the coast by construction.
Flows: `studies.region.inflow_check` gives the same one fault (ratio 0.45) on West's base, re-roll, iso and warp runs.
The first corridor run lost one more inflow (0.0), because the corridor was not faded at the work box's edge; it is now.
East's box has no inflow over 0.1 m3/s; its five trunk check points stay at 1.02 to 1.11 of the 64 m flow in every run.

What the numbers say:

- **West's grain is A** (the creep's axis lean: 0.71 to 0.75, the same in the re-roll). Isotropic creep brings it to
  0.84 to 1.05, inside the real wet range.
- **East's grain is B**, inherited from the 64 m map: the 64 m map read at 8 m is already 2.6 to 3.9 diagonal and 22.8 %
  straight on grid bearings. Isotropic creep does not change it.
  - The warp bends the long runs. The warp with more short waves (0.35 to 3 km, beta 3) cuts straight valleys from
    17.4 % to 2.7 % and the 256 to 640 m band from 3.45 to 1.77.
  - The corridor softens the creases, so the short bands fall, but it bends little and flattens slopes.
- **The 256 to 640 m grain is the valleys.** On East's base box, replacing the ground within 100 m of channels over
  0.1 km2 by a smoothed surface takes 256 to 640 m from 3.45 to 1.96, and 160 to 256 m from 5.12 to 1.72; within 200 m,
  1.80 and 1.63. With the warp and the jiggle the masked figure is 1.03.
- **The jiggle** (`region.grain.jiggle`) is a world-keyed shift of the ground itself at the first refinement step (32 m
  cells): 20 m spread over 0.15 to 0.6 km, with the warp's fades. Without it, the 8 m kernel cuts perfectly straight
  one-cell slots, 0.5 to 1 km long, exactly along the 64 m map's small diagonal channels. With the warp it brings
  straight valleys on grid bearings to 0.9 %, inside the real 0 to 1.4 %.
- **Not fixed: East's short bands (40 to 160 m) stay at 4 to 7** (4.6 / 5.4 with the jiggle). Most of that is
  smooth ground. East's box has 1.4 to 1.5 m of relief rms below 160 m; John Day has 2.65 m. A handful of inherited
  creases therefore dominate the spectrum. With John Day's own texture added on top (as East's recipe C adds real
  hillslope texture):

  | box | 40-80 | 80-160 | 160-256 | 256-640 |
  |---|---|---|---|---|
  | base | 1.37 | 1.40 | 2.19 | 3.07 |
  | with the jiggle | 1.35 | 1.37 | 1.91 | 1.72 |

  So with texture the short bands are near the real top (1.25), and the B fixes still matter at the long ones. Their power is a sharp X in the spectrum: long,
  straight, sharp diagonal creases, crests and planar diagonal facets carried from the 64 m map (and its 256 m ripple).
  A shift on 64 m cells cannot bend them below about 300 m. The spectral ratio on one 6 km box also swings from run to
  run (the 100 m warp read 6.1 / 7.7 where the 60 m warp read 4.9 / 5.7), because a handful of big creases dominate it.

### Seam: two neighbouring boxes

East box A (x 28..34) and box B (x 31..37), y -9..-3, overlapping 3 km (18 km2), each run alone with its own 4 km margin
(`python3 -m studies.region.seam`; pictures `pictures/seam_gg_east_*.jpg`):

| | land within 1 m | p99 | max | sea disagreeing | big-river cells shared |
|---|---|---|---|---|---|
| options off | 100.0 % | 0.06 m | 2.1 m | 0 | 100 % |
| iso creep + warp + jiggle | 99.8 % | 0.37 m | 5.6 m | 0 | 100 % |

Slightly worse than today, well above the project's pass mark (98.8 %). The shift fields are the same in the overlap.
The differences come from each box's kernel running on its own margin.

### Cost (6 km box, 14 km work box with its margin, 3.1 million cells at 8 m, on a shared 4-core machine)

| run | minutes | relief | sea cycle | peak GB |
|---|---|---|---|---|
| East base | 14.9 | 6.8 | 6.3 | 2.34 |
| East iso | 15.2 | 6.8 | 6.5 | 2.32 |
| East iso + warp | 16.2 | 7.2 | 7.0 | 2.36 |
| East iso + warp + jiggle | 18.0 | 8.5 | 7.2 | 2.41 |
| East B base / with the options | 15.9 / 16.9 | | | 2.36 / 2.37 |

About +5 to +15 % time (the machine was shared, so the spread is wide) and under 0.1 GB. The warp and jiggle
themselves cost seconds; the rest is the isotropic creep's extra arithmetic.

## The cause at 64 m (for Nick's 64 m batch: written up, not applied)

The whole-map erosion (`sim/lem.c` at 256, 128 and 64 m) routes each cell to one neighbour. The draw is random between
the two corners of the steepest facet, so the mean direction is true. But each realised channel is still a chain of
straight cardinal and diagonal steps, and the 64 m map keeps the last one. On East's dry box the 64 m map read at 8 m
already has 22.8 % of its valley length in straight grid-bearing runs, and 2.6 to 3.1 times more diagonal than axis
power at 160 to 640 m. The 8 m pass is pinned to that ground. A fix at 64 m would be:

- a channel line drawn after the run, smooth and resampled off the grid (as `sim/rivers.py` already does for rivers
  25 m wide and more), extended down to small valleys; or
- multiple-flow routing at 64 m for the valley-forming flows.

Either changes the whole map and goes in Nick's batch. Nothing here is applied.

**The case for Nick's 64 m list (one paragraph, PROPOSAL).**

What would change:
- At 64 m, every valley smaller than the rivers that `sim/rivers.py` already redraws (25 m wide and more) is a chain of
  straight eight-way steps.
- The cheaper fix extends that river step down to small valleys (about 0.3 km2 and more). Smooth each channel line,
  move it by a world-keyed bend of 0.4 to 3 km (as the 8 m warp does), cut the valley floor along the new line, and let
  a few kernel steps regrade the slopes beside it.
- The heavier fix routes the valley-forming flow at 64 m over all the downhill neighbours, in proportion to slope,
  instead of one.

Cost:
- The first fix is a post-step of minutes on the whole map (an estimate, not measured).
- The second changes the kernel; its extra time is not measured.

What it does to the agreed map:
- Either one changes every land's small valleys, so the fingerprint reads DIFFERENT and every 8 m tile built so far
  goes stale.
- Under the first, coasts, lakes and the big rivers should barely move, because those rivers are already redrawn.
- The second re-draws everything.

Against the 8 m options:
- The 8 m options already bring straight valleys to 0.9 % on East's box. So the 64 m fix is worth it for the 64 m maps
  and drop reports themselves, and for the diagonal creases and facets that the 8 m pass cannot bend, not for 8 m
  straightness alone.
- Default: hold, and use the 8 m options.

## Whole map with this code

`VANDIR_TAG=_graincode python3 -m sim.planet full`, then `python3 -m studies.planet.fingerprint
out/planet/L0_64_graincode.npz`: **SAME as the agreed map** (19 December, 20:00 UTC), and again on the code merged
with the lead's salt replay (`_graincode2`, 21:40 UTC).
