# Task: grid grain in the 8 m pass (19 December 2026)

Read `studies/sessions/COMMON.md` first. This brief changes one of its hard rules for you alone, as written under "What you may touch".

## The problem

The 8 m ground shows the square grid it was computed on. Real ground does not. East's session found two separate things on its dry hills (branch `claude/m3-east`, commit dada941, `studies/east/numbers_east_dry.md`, `studies/east/pictures/drainage_east_dry.jpg`, `studies/east/ripple.py`):

A. The kernel favours the grid axes at short waves.
- Test: a perfectly round cone, relief settings, 60 kyr, random roughness.
- Slope directions show no bias (0.98).
- Power along the diagonals over power along the axes: 0.29 at 16 to 40 m, 0.39 at 40 to 80 m, 0.55 at 80 to 160 m. Real ground should be near 1.
- East's guess: the four-neighbour steps in `sim/lem.c` (the nonlinear creep fluxes or the facet slope failure). Not proven.

B. Valleys run in straight lines at 45 and 90 degrees.
- The 64 m map routes water to one of eight neighbours, so its channels are chains of straight runs 1 to 4 km long. The 8 m pass is pinned to that ground, so its valleys keep the runs. On East's rolling dry country it shows plainly; on West's steep wet ranges less so, but nobody has measured it.
- After East notched the whole map's 256 m diagonal ripple out of everything the 8 m pass reads, diagonal grain at 256 to 640 m still grew back during the pass (1.36 after refinement, 3.5 at the end). The lead's guess: that is B (parallel diagonal valleys), not A (A favours the axes, and at shorter waves). Test the guess.

## What to do

1. Yardsticks first. Measure both things on real elevation data, with the same code as on ours:
   - the diagonal over axis power ratio by wavelength band (and the same DEM turned 45 degrees, as a check of the measure itself);
   - the share of valley length (channels over 0.1 km2, traced the same way on every raster) lying in straight runs over 400 m within 5 degrees of the four grid bearings, against the share on other bearings.
   - Places: at least three dry ones for East (John Day, Diablo Range, Book Cliffs; 3DEP 10 m) and three wet steep ones for West (Oregon Coast Range, Olympic foothills, one more; 3DEP 10 m or 1 m lidar averaged to 8 m).
2. Measure ours on two small boxes cut from files that exist or are cheap to make: East's dry tile 1 (x 24..40, y -12..4; a 6 km box inside it) and a 6 km box of West inside `west_1` (x -94..-72, y -46..-23). Ask the lead for a tile file rather than eroding a whole tile if that saves an hour.
3. A: find which term of the kernel makes the axis bias (switch terms off one at a time on the cone). Fix it as an option that is off by default. Likely candidates: an isotropic nine-point stencil for the creep and slope-failure fluxes; a routing scheme that does not snap to eight bearings for the short-range transport. Say what each costs in run time.
4. B: fix it at 8 m only. Compare at least two ways and keep the better:
   - a smooth sideways shift of everything the 8 m pass reads from the whole map (starting ground, pins, targets, slope floors, inflow points), a function of world coordinates only so that neighbouring tiles agree, some tens of metres to about 100 m over wavelengths of 0.4 to 3 km, fading to zero at the coast, at lakes that have a cause and at summits;
   - loosening the pins in a corridor along each channel so the 8 m river picks its own line.
   - Whatever you choose is off by default.
5. Show before and after on both boxes: the two measures against the real ranges, pictures (hillshade with channels drawn, ours beside the real places at the same scale), and the list of what still looks wrong.

## Must still hold with your options on

- Coast where it is: land area within 0.1 %, no shoreline cell moved by the fix itself.
- Flows at the tile's check points within the tolerance the tile's own table uses; `python3 -m studies.region.inflow_check` passes.
- Summits within 1 % of the 64 m summits; held lake levels unchanged.
- Two neighbouring boxes agree on their shared strip as well as they do today.

## What you may touch

- `sim/lem.c` and `sim/region.py`, but only behind options that are off by default, each in one marked block.
- A test must prove that with the options off the 8 m result is bit for bit what it is today, and `python3 -m studies.planet.fingerprint` must still print SAME after a whole-map rebuild with your code (the 64 m map uses the same kernel).
- Everything else as COMMON.md says. The cause of B at 64 m (eight-way routing in the whole-map erosion) is a proposal for Nick's 64 m batch: write it up, leave it off.

## Not yours

East's recipes, crater and karst; West's tiles (being eroded now on the lead's machine: your options must not change them); the 256 m ripple's notch (East has it).

## Send the lead

- The base line (fingerprint SAME).
- The yardstick table as soon as it exists.
- Which kernel term causes A, with the cone numbers.
- Before and after for A and B on both boxes, cost in minutes and GB, and what still looks wrong.
