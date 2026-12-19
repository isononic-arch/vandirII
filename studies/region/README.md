# The regional pass (L1, 8 m): driver and tools

PROPOSAL (M3, 18 December 2026). The driver is `sim/region.py`; its settings are the `region:` block of
`config/planet.yaml`. Nothing here changes the 64 m whole-map run.

## Run it

```bash
VANDIR_CHECKPOINT=1 python3 -m sim.planet full           # once: also writes out/planet/L0_64_presea.npz (L0_64.npz unchanged)
python3 -m sim.region west harbour                        # a tile named under region.tiles -> out/region/L1_harbour.npz (+ .json)
python3 -m sim.region west -82,-66,-21,-5 mybox           # any box, x0,x1,y0,y1 in world km
python3 -m sim.region west harbour --resume sea           # redo ice, pin, shore, rivers, reefs from the saved state after the sea cycle
VANDIR_L0=... VANDIR_L0_PRESEA=...                        # other whole-map files
```

The L1 file has the same keys as `L0_64.npz` with `dx = 8`, plus the ice-age record (`ice_max`, `ice_limit`, `ice_till`,
`ice_fjord`). Close-ups, oblique views and metrics read it unchanged.

| Tool | What it gives |
|---|---|
| `python3 -m studies.region.sidebyside L0 L1 OUT.jpg "Title:x,y,km" ...` | 64 m (interpolated) beside 8 m, same colours and light |
| `python3 -m studies.region.views L0 L1 OUT.jpg x0,x1,y0,y1 [bearing] [title]` | true-height 3/4 views, 64 m above 8 m |
| `python3 -m studies.region.measure L0 L1 x0,x1,y0,y1 [OUT.json]` | coast offset, summits, trunk flow, land and lakes against 64 m; realism numbers against real 8 m tiles |
| `python3 -m studies.region.real` | real 8 m tiles: Paparoa, Oregon Coast Range, Big Sur, Vancouver Island (Clayoquot) |
| `python3 -m studies.region.same A.npz B.npz` | array-by-array identity of two run files |
| `python3 -m studies.region.shore L1 x0,x1,y0,y1 [OUT.json]` | shore-platform widths by wave power, closed hollows, low-stand furrows on drowned floors |
| `python3 -m studies.region.lowland fetch` / `measure L0 L1 box` | real lowlands (Saanich, Willamette, Skagit, Lynden, Canterbury) and our gentle ground |
| `python3 -m studies.region.checks4 L0 L1 box [OUT.json]` | slope by 64 m class, the granite knob, gentle ground, long-wave difference, lake levels |
| `python3 -m sim.region join OUT A B --box ... --cut` then `python3 -m studies.region.seam_cut A B OUT OUT.jpg` | the catchment-cut join and its seam numbers |
| `python3 -m studies.region.strait_check FILE` | lowest pass from the harbour basin to the far sea |

## Order of work, each at 8 m

1. Cut the box plus `margin_km` from the checkpoint (the whole map just before the sea-level cycle).
2. Refine 64 -> 32 -> 16 -> 8 m: interpolate on nested cells, add the whole-map run's own refinement roughness (keyed on
   world position), erode a short burst at the long-term sea level, pinning wavelengths over `steer_km` to the 64 m
   ground (as slow uplift, `pin_as_uplift`) and easing the outer `edge_km` back to it.
2b. Fine relief from process (`region.relief`, third cut): 120,000 model years at 8 m with the 8 m failure angles per rock,
   channel heads, nonlinear creep and erodibility x10 on small catchments, long wavelengths held by the pin as uplift.
3. The sea-level cycle of `run.sea_cycle`, same years, time steps no longer than `sea_dt_max`, with the same 8 m settings
   and the pin as uplift moving from the checkpoint to the finished 64 m ground in step with the cycle's years.
4. Ice ages on a `ice_dx` grid reaching `ice_context_km` beyond the box (the surroundings are the finished 64 m ground),
   their change laid on the 8 m ground, 8 m detail planed off under thick ice.
5. Pin the long wavelengths to the finished 64 m ground (`final_steer`, capped on summit domes), bring sunken coastal flats
   back to their 64 m height (`hold_flats_m`), sort the shore sand, hold the 64 m lakes (`hold_lakes`), the last
   drainage clean-up (`clean_up`), rivers' beds, reefs. With `--stop ice` the run stops before the river step, for `join`.
6. Climate: rain from the whole-map run; temperature from the 8 m ground.

The erosion engine is called only in `erode()`. Every random draw of the kernel is keyed on world position
(`sim/lem.c`, `origin`). Without the fine relief, overlapping boxes agreed in their overlap away from their edges (99 %
of land within 1 m). With it they do not: the fast fine valley network is sensitive to where the box ends, and two
tiles agree on only 75 % of land within 1 m even 4 to 6 km inside both (third cut, below). Tiles must be blended
(`join`), not cut at their inner boxes.

## Fourth cut (20 December, PROPOSAL): gentle ground, stepped faces, catchment seams

Settings: new keys in `region.relief` (`gentle_deg`, `gentle_rough_share`, `ach_by_slope`, `sc_noise`, `strata`),
`sc_floor_factor` 1.1 -> 1.15, `hold_lakes_max_m` 3 -> 10, and `python3 -m sim.region join OUT A B --cut`. Nothing in the
shared code changed (`sim/lem.c`, `sim/lem.py`, `sim/planet.py`, `sim/ice.py`, `sim/rivers.py` as merged), so the 64 m
whole map cannot change. New tools: `studies/region/lowland.py` (real lowlands, gentle-ground numbers),
`lowland_panel.py`, `checks4.py` (slope by 64 m class, the knob, the lake levels, the long-wave difference), `seam_cut.py`.

What changed, in the driver only:

- **Gentle ground is not a hillside.** On ground the finished 64 m map holds under 4 degrees (over one 64 m cell), fading
  back by 9 degrees: no x10 speed-up, and only 15 % of the refinement roughness and of the starting roughness. Real
  lowlands of this kind are built by deposition, not cut.
- **Channel heads move with slope** (Montgomery and Dietrich 1988: the area a channel needs grows as one over the slope
  squared). 2,000 m2 at 25 degrees, about 57,000 m2 at 5, capped at 0.5 km2 (lowland channel heads are 0.1 to 1 km2).
  The kernel takes one head area, so the driver turns its rule into this one through the erodibility, from the last
  routing's flow.
- **Faces fail in steps.** The 8 m failure slope is multiplied by 1.55 on hard beds (a quarter of the thickness) and
  0.85 on soft beds; beds follow the rock's structure surface with a thickness of 50 to 150 m from place to place. A face
  of many beds stands at about 0.96 x the rock's angle on average, as cliff bands over gentler ground (Paparoa's and the
  Olympics' greywacke). The spread of the failure angle from place to place is 0.15, not 0.25 (the study's 0.25 put
  whole faces at 52 degrees). The floor under it (1.15 x the 64 m slope) is stepped the same way.
- **Lakes keep their level**: a 64 m lake's sill may be raised up to 10 m where the 8 m outlet is cut deeper.
- **The join cuts along whole catchments** (`--cut`): every small catchment of the 64 m map (cells draining to the same
  trunk-river cell, 2 km2 and up, from the same bank, or to the sea) goes whole to the tile it sits deeper inside on
  average; trunk rivers and sea go cell by cell to the deeper tile. The line is rounded over 48 m and feathered over
  40 m only; then the clean-up, routing, the river step, reefs and climate run on the joined ground.
- **Runoff as the whole-map run has it** (found by the West water session and the lead): `Whole.runoff` now calls the
  climate with `sim.climate.settings` (the climate proposal laid over the block, on since 18 December), no pad and the
  map's origin, exactly as `sim/planet.py`; the last routing of the finished ground uses runoff from the finished 64 m
  ground. The old call gave 7 % more runoff over West (harbour box 1.026 against 0.971 m/yr).
- **Lakes need a cause on flats too** (`clean_gentle_depth_m` 15): with no speed-up on gentle ground the flats kept
  closed hollows 3 to 15 m deep, and the clean-up made 5.6 km2 of lakes without a cause on the harbour tile; on gentle
  64 m ground such hollows are now filled (a valley fill is not a lake), and a hollow that holds a 64 m lake keeps water
  only on that lake's cells.

### Measured (fourth cut)

Gentle ground (64 m slope under 5 degrees), `python3 -m studies.region.lowland` and `checks4`; real lowlands at 8 m
(US and New Zealand data near 10 and 8 m, Canada about 20 m), same rule:

| | km2 | 8 m slope under 2 / 5 / 10 deg | median slope | relief in 100 m, median |
|---|---|---|---|---|
| Saanich peninsula | 41 | 27 / 79 / 97 % | 3.0 | 6.3 m |
| Willamette floor near Salem | 54 | 41 / 80 / 97 % | 2.6 | 5.7 m |
| Skagit flats | 91 | 81 / 95 / 99 % | 0.7 | 1.3 m |
| Fraser lowland at Lynden | 95 | 84 / 96 / 99 % | 0.7 | 1.3 m |
| Canterbury plain's inland edge | 94 | 97 / 100 / 100 % | 0.6 | 1.3 m |
| Harbour tile, 64 m interpolated | 60 | 46 / 95 / 100 % | 2.2 | 5.2 m |
| Harbour tile, third cut | 60 | 14 / 32 / 54 % | 9.0 | 16.4 m |
| **Harbour tile, fourth cut** | 54 | **31 / 72 / 92 %** | **3.3** | **7.1 m** |
| Range coast, third cut | 20 | 15 / 37 / 63 % | 7.2 | 14.2 m |
| **Range coast, fourth cut** | 20 | **29 / 79 / 96 %** | **3.2** | **6.9 m** |

The raised bog near (-85, -23) and the river flats south of the harbour are now flat, rolling ground like Saanich's or
the Willamette's edge, not like the Skagit's or Canterbury's dead-flat plains. Prime farmland was not re-run (it needs
`python3 -m sim.tile_chain`); the ground under 5 degrees more than doubled.

Range coast (tile B), the region measures against the real 8 m ranges:

| | median slope | p90 | drainage density | hilltop curvature | spectral slope | concavity | valley shape |
|---|---|---|---|---|---|---|---|
| third cut | 24.9 | 44.2 | 5.25 | -0.0175 | 3.24 | 0.45 | 0.99 |
| **fourth cut** | **20.5** | **42.9** | **4.68** | **-0.0216** | **3.34** | **0.43** | **0.99** |
| real (Paparoa, Oregon Coast Range, Big Sur) | 20.7 to 27.2 | 36.0 to 39.8 | 5.6 to 7.0 | -0.0155 to -0.0222 | 3.25 to 3.42 | 0.25 to 0.52 | 1.15 to 1.77 |

Inside the real range now: hilltop curvature, spectral slope, concavity. Just under: median slope (20.5 against 20.7).
Still off: p90 (42.9), drainage density (4.7, worse: the larger channel heads on 5 to 15 degree ground), valley shape (V).

Why the steep tail is hard: the 64 m map is already steep. Averaged to 64 m, the real ranges' p90 slopes are 29 to 34
degrees and their 8 m p90s stand 4 to 7 degrees above that (Big Sur 33.5 -> 39.9, Oregon 29.0 -> 36.0, Paparoa 33.6 ->
38.6, Clayoquot on Vancouver Island 41.8 -> 45.9). Tile B's 64 m p90 is 34.0, so 38 to 41 is what the real ranges
would give; the third cut added 10.2 degrees, the fourth 8.9. The granite knob south of the harbour (-81.8, -28.4)
stands at a median 35.5 degrees at 64 m (Mount Finlayson would be about 20 to 25): at 8 m 45.1 -> 42.2 median, p90
52.3 -> 52.0, now as cliff bands (p95 55) over soft beds. Making it as gentle as the Gulf Islands' knobs means changing
the 64 m map or freeing the 8 m pass from the 64 m slope at that scale; neither is done.

Harbour tile (`L1_harbour_v4.npz`):

| check | wanted | third cut | fourth cut |
|---|---|---|---|
| narrows | 700 to 780 m | 739 | 748 |
| water in the basin box | 16.4 to 16.8 km2 | 16.69 | 16.77 |
| lowest pass from the basin to the far sea (`strait_check.py`; 64 m: 227.7 m) | no strait | 221.5 m | 222.9 m |
| summits against 64 m | within 1 % | +0.3 to +1.0 % | +0.6 to +0.8 % |
| long-wave difference, mean on land (250 m Gaussian, `checks4.py`) | about 0.2 to 0.3 m | 0.32 m | 0.31 m |
| median / p90 slope | | 28.9 / 45.9 | 24.7 / 44.0 |
| lakes (river step), 64 m 1.16 km2 | | 1.54 | 1.32 |
| the 0.68 km2 lake east of the harbour, level (64 m 34.0 m) | | 29.1 m | 34.1 m (outline 0.91 km2, overlap 0.65) |
| trunk river south of the harbour, most flow within 750 m of (-82.14, -24.23) | 30.6 m3/s | 31.6 | 32.0 |
| other trunk flows against 64 m | | +16 to +25 % | +11 to +19 % |
| coast offset median / p90 | | 58 / 341 m | 40 / 164 m |
| creeks on flats: median sinuosity, share straight (64 m 1.07, 10 %) | | 1.20, 7 % | 1.08, 20 % |

Range coast: summits +0.4 to +0.8 %, long-wave 0.34 m (third cut 0.34), trunk flows +11 to +13 % (were +19 to +23 %).
The trunk confluence south of the harbour still sits 300 to 700 m from its 64 m place, so the 250 m check point reads 0.

Runoff fix, before and after on the finished ground (routing only; the erosion of both v4 tiles ran with the old
runoff): flows at the trunk points of tile B 1.19 to 1.23 -> 1.11 to 1.13 of the 64 m flows; harbour 1.16 to 1.25 ->
1.11 to 1.19. The rest may be 8 m divides that moved (catchments differ) and is untested; the ground made with the new
runoff is untested too (expect slightly less incision on the dry side).

Seam (A-B overlap, 56 km2, joined with `--cut` on the tiles run to `--stop ice`, `seam_cut.py`, `seam_A_B_v4.jpg`):
38 km of cut; the step the cut hands over |A - B| median 0.19 m, 95th percentile 14.3 m, most 29 m (on ridges in the
range at x -72 to -68, where the tiles' fine valleys differ by tens of metres); slope on the cut median 16.1, p95 45.3
degrees against 16.3 and 46.1 on the same cells of the tiles alone, so the 40 m feather leaves no ramp you can see; of
32 channels that cross the cut one is broken (joined flow under half the tile's own); 99.4 % of joined land is within
1 m of the tile it came from. The two tiles alone agree on 64.5 % of land within 1 m (third cut 75 %). Join cost on an
18 x 8 km box: 44 s, 1.6 GB peak. First try; no fallback needed.

Cost: range coast 51 min, 4.7 GB peak (refine 2.5, relief 23, sea cycle 22, finish 3); harbour 95 min, 7.3 GB (refine
4.5, relief 46, sea cycle 40, finish 5). The fine-relief stage is about 25 % slower per step than in the third cut.
A finish-only rerun (`--resume sea`) is 4 to 6 minutes.

Still wrong, for the next cut: drainage density on the range 4.7 (5.6 to 7.0 real; set `ach_by_slope.ref_deg` to about
15 so only gentle ground loses channels); p90 slope 43 to 44 (see above); V-shaped valleys (valley shape 0.99 against
1.15 to 1.77); creeks across the smoothed flats run straight (20 %); hard beds read as regular stripes on some faces in
the oblique view (bed thickness could wander more); the 0.68 km2 lake's outline grew to 0.91 km2; the trunk confluence.

Pictures (full size in `out/region/`, small here in `pictures/`): `A_harbour_64_vs_8_v4.jpg`, `A_harbour_oblique_v4.jpg`,
`B_range_coast_vs_real_v4.jpg`, `lowland_vs_real_v4.jpg`, `seam_A_B_v4.jpg`.

### Plan for all of West (PROPOSAL, ready to run)

Six tiles, `region.tiles.west_1` to `west_6` (inner 22 x 23 or 22 x 22 km, 3 km overlaps, 4 km margins, about 14.3 M
cells each; New Vanton's harbour lies whole inside `west_1`). West's land is 1,066 km2; every 64 m land cell of West is
inside one tile.

```bash
VANDIR_CHECKPOINT=1 python3 -m sim.planet full     # only if out/planet/L0_64_presea.npz is missing (it exists)
for t in west_1 west_2 west_4 west_5 west_3 west_6; do      # one at a time; after a crash add --resume auto
  python3 -m sim.region west $t ${t}_v4                     # the finished tile, about 100 min, 7.5 GB each
  VANDIR_TAG=_ice python3 -m sim.region west $t ${t}_v4 --resume sea --stop ice   # its copy for the join, 5 min
done
# the join in strips, one per overlap (two tiles each), about 1 to 2 min and 2 GB each:
python3 -m sim.region join W12 west_1_v4_ice west_2_v4_ice --box -77,-70,-46,-23 --cut
python3 -m sim.region join W23 west_2_v4_ice west_3_v4_ice --box -58,-51,-46,-23 --cut
python3 -m sim.region join W45 west_4_v4_ice west_5_v4_ice --box -77,-70,-26,-4 --cut
python3 -m sim.region join W56 west_5_v4_ice west_6_v4_ice --box -58,-51,-26,-4 --cut
python3 -m sim.region join W14 west_1_v4_ice west_4_v4_ice --box -94,-72,-28,-21 --cut      # and W25, W36 the same way
```

Time: about 10 to 11 hours of tile runs (six times the harbour's 95 minutes, plus 5 minutes each for the join copy),
then about 15 minutes of joins. Memory: 7.5 GB peak per tile, 2 GB per strip. Disk: about 3.5 GB of part states per
tile (delete `_state_*` after a tile is done) plus 0.35 GB per finished file. The ownership rule is the same in every
strip (each 64 m catchment goes to the tile it lies deeper inside), so where strips meet (the four corners) they agree;
the last piece of code still to write is the mosaic that takes each cell from its tile, or its strip near a cut
(next step, small). Check after the first tile: flows against the 64 m map with the runoff fix in the erosion.

## Third cut (19 December, PROPOSAL): fine relief from process, the pin as slow uplift

Settings: `region.relief`, `pin_as_uplift`, `pin_memory`, `pin_years`, `nudge_sigma_m`, `summit_guard`, `open_rim`,
`clean_up` in `config/planet.yaml`; the 8 m failure angles per rock are `sc8_deg` in `config/relief.yaml` (the fine-relief
study's). Nothing in the shared code changed (`sim/lem.c`, `sim/lem.py`, `sim/planet.py`, `sim/rivers.py`, `sim/ice.py`
are as merged), so the 64 m whole map cannot change.

What changed, in the driver only:

- **Fine relief from process** (the study's candidate A, Nick's "Our engine") after the 64 -> 8 m refinement: 120,000
  model years at dt 500 and the long-term sea level; erodibility x10 on hillsides and small valleys, faded to x1 between
  0.3 and 3 km2 of 64 m drainage area; channel heads at 2,000 m2; nonlinear creep; bank erosion from 0.3 km2; the 8 m
  failure angles per rock with their position-keyed spread. The same settings stay on through the sea-level cycle.
- **Two changes from the study, both measured:**
  - Creep 0.005 m2/yr, not 0.01. Hilltop curvature goes as minus the erosion rate over the creep rate, so faster creep
    rounds hilltops less. On the 8 km trial window: 0.03 gave median slope 14.0 degrees and hilltop curvature -0.0028;
    0.01 gave 18.8 and -0.0053; 0.005 gave 23.6 and -0.0096. Real creep in the Oregon Coast Range is about 0.003 to
    0.005 m2/yr (from memory: Roering and others 1999).
  - A floor under the 8 m failure angles: never gentler than 1.1 x the 64 m ground's own slope at the spot. West's range
    above 1,000 m stands at a median 44.5 degrees on the 64 m map, and 41 % of it is steeper than the per-rock 8 m angles
    (34 to 46 degrees). Without the floor the 8 m pass chopped those faces down and took the summit with them (the pin's
    gap after one cycle: 250 m at the top).
- **The pin as slow uplift with memory.** Every pin (refinement, relief, sea-level cycle) is an uplift or sinking field
  that closes the long-wavelength gap (a 250 m Gaussian; about 1.3 km and longer) over the next chunk of steps, plus a
  running estimate of the erosion it has to keep up with (a proportional-integral nudge). In the sea-level cycle the
  target moves from the checkpoint to the finished 64 m ground in step with the cycle's years and is recomputed every
  5,000 years. A plain relaxation always lags by one chunk's erosion (7.8 m mean on the trial box; with memory 0.2 m).
- **Summit guard.** Under a pin that keeps the mean over about a kilometre, valleys cut into a narrow hill make the pin
  lift the whole patch, and its top rose 5 % above the 64 m summit. On the dome round each 64 m summit (ground within
  60 m of the highest point within 2 km) the pin may lift the ground to at most 1.008 x the summit. Real 8 m summits
  stand 0 to 2 % above the same ground averaged to 64 m (measured on Paparoa, Oregon Coast Range, Big Sur).
- **Open rim** in the relief stage and the sea-level cycle: the two outer cells take the change of the cell inside them.
- **Last clean-up** (the study's `clean_drainage`, with causes): hollows under 3 m deep or 5,000 m2 filled by
  priority-flood with 0.1 mm per m, every stream then runs downhill; deeper, larger hollows and hollows touching a 64 m
  lake or an ice lake stay. It replaces the graded fill (kept in the code, off).
- **Part states**: the run saves its state after each stage and every 60 relief steps or about 50,000 model years of the
  cycle; `--resume auto` starts again from the newest. A run resumed from a part state gives the same ground, bit for
  bit, as one run straight through (checked on the trial box).
- **Join** (`python3 -m sim.region join`): tiles run with `--stop ice`, feathered over their overlaps, then the clean-up,
  routing, the river step, reefs and climate on the joined raster, so river channels are cut once.
- **Wave attack at the plain rate.** The x10 speed-up stands for valley-forming time, not wave time; within 64 m of
  the sea while waves act the erodibility is the plain one (with x10 the harbour's cycle ran 33 s a step, cliffs retreated
  ten times too fast).
- **64 m lakes held** (`hold_lakes`): each lake of 0.01 km2 and up keeps its 64 m outline and level; its floor is
  brought down to the 64 m floor, breaches in the rim closed, one outlet; a sill is raised 3 m at most, a lake whose 8 m
  outlet is cut deeper stands lower (reported as `held_lower_km2`). No speed-up within 300 m of a 64 m lake
  (`relief.lake_guard_m`).
- **Low coastal flats held** (`hold_flats_m`): where the 64 m ground is land under 10 m and gentler than 1 %, or sunk
  less than 5 m under the sea at 8 m, the shortfall (averaged over 100 m, so creeks keep their depth) is filled with
  sediment, at most 10 m (bay-head flats build to about high tide: the Waimea flats at Nelson, the Firth of Thames).

### Measured (third cut)

Range coast (tile B, window -82,-66,-21,-5, 16 x 16 km), against real 8 m ground cut to the same size:

| | median slope | p90 | drainage density km/km2 | hilltop curvature | spectral slope | river concavity |
|---|---|---|---|---|---|---|
| 64 m, interpolated | 14.9 | 34.6 | 4.78 | -0.0049 | 3.80 | 0.49 |
| second cut | 17.6 | 39.9 | 6.03 | -0.0088 | 3.51 | 0.29 |
| **third cut** | **25.0** | **44.2** | **5.23** | **-0.0176** | **3.24** | **0.45** |
| Paparoa | 20.7 | 38.6 | 6.20 | -0.0189 | 3.35 | 0.52 |
| Oregon Coast Range | 23.2 | 36.0 | 5.64 | -0.0155 | 3.25 | 0.25 |
| Big Sur | 27.2 | 39.8 | 7.00 | -0.0222 | 3.42 | 0.34 |

Slope, hilltop curvature and concavity now sit inside the real range. Still off: p90 slope 44 against 36 to 40
(too many faces at the failure angle), drainage density 5.2 against 5.6 to 7.0 (valleys a little too far apart),
spectral slope 3.24 just under 3.25. By eye the 4 km view is busier than Oregon's or Paparoa's long branching valleys,
and at 1 km the failure faces are planar with straight edges.

Seam (tiles A and B unblended, 56 km2 overlap): 75 % of land within 1 m (second cut 99.1 %), and still only 73 to 79 %
4 to 6 km inside both tiles; mean difference about 1 m, p99 8 to 12 m. The fine valley network depends on where the box
ends, all through the tile. The inner box alone is not enough; tiles must be blended over their overlap (`join`).

Cost: B (16 x 16 km inner, 4 km margin, 9.1 M cells) 46 min, 4.6 GB peak; harbour (22 x 22 km inner, 13.8 M cells)
about 100 min, 7.0 to 7.1 GB peak (refine 4 min, relief 47 min, sea cycle 48 min, finish 6 min).

Harbour tile (`L1_harbour_v3_g.npz`, inner box -86,-72,-35,-21): narrows 739 m (64 m: 776; wanted 700 to 780); water
in the basin box 16.69 km2 (64 m 16.51; wanted 16.4 to 16.8); no strait, lowest pass 298 m (64 m 299); summits +0.3 to
+1.0 % of 64 m; median slope 28.9 degrees (64 m 14.4); the trunk river south of the harbour runs on its 64 m line in
one thread from y -24.5 to -26.75 km (median offset 68 m, full flow), but its confluence with the western tributary
moved 300 to 700 m north-west, so the check point at (-82.14, -24.23) reads 1.5 of 30.6 m3/s; other trunk flows +16 to
+25 % (the second cut was +21 to +24 %). Coast offset median 58 m, p90 341 m (second cut 48 / 226). Lakes: the 0.68 km2
lake east of the harbour keeps 97 % of its outline but stands 5 m under its 64 m level (its 8 m outlet is cut 8 m deep;
sill raise capped at 3 m); the guard on the speed-up near lakes did not change that. Creeks on flats: median sinuosity
1.20, 7 % straight (64 m interpolated 1.07, 10 %).

Still wrong, for the next cut: low gentle ground is dissected like hillsides (the 64 m raised bog near -85,-23: median
slope 3.1 degrees at 64 m, 13.3 at 8 m; the speed-up should fade on gentle 64 m ground too); lake outlets incise; seam
needs blending; river flows 20 % high against 64 m on both tiles (not new).

## Second cut (19 December, PROPOSAL): fixes to the first cut's flaws

Measured on a 16 x 12 km box over the harbour's east side (`-86,-70,-32,-20`, the narrows, the flat east of the
harbour and the river flats south of it), new whole map (climate fixes on), before = the first-cut code, after = this.

| Flaw | Cause found | Change | Before | After |
|---|---|---|---|---|
| Fake shallow lakes on filled basins | At 64 m the high stand of the sea-level cycle builds 20 to 30 m of river fill on these flats (replayed: the flat east of the harbour rises from 1.5 to 23 m, the river flats from -3 to 15 m). The 8 m cycle stores almost none of it (8 m floodplains and lake fills were laid 8 times narrower, the delta walker had 1/64 of the room), so the final pin adds the missing 28 m as a smooth lift that does not keep the floor's fall to its outlet | Kernel: floodplain and lake-fill width in metres, delta reach as an area (64 m unchanged). Driver: hollows with no cause (not dug by ice, not a lake on the 64 m map) are filled to their outlet at 0.5 m/km, with 0.4 m bars and swales so creeks wander; 64 m lakes keep their outline | river-step lakes 4.8 km2 (64 m: 1.0); closed hollows over 1 m deep 4.3 km2 | lakes 1.4 km2; hollows 1.4 km2 |
| Wave-cut apron | Wave attack used the sea share round a shore (`exposure`), which is high inside a harbour; fetch was ignored. Fallen cliff cells also capped retreat at one cell a step | Wave attack x fetch-limited wave power (power ~ fetch^1.3, 16 directions, wind-weighted; a 3 km harbour gets about 2 % of an open coast). Kernel `wave_sub`: retreat may pass up to 16 cells a step, the rest of the attack carried to the ground behind | narrows headlands: median slope 100 to 400 m from the shore 6 to 7 degrees (64 m: 13 to 15) | 15 degrees; narrows 664 m -> 776 m (64 m: 776) |
| Straight furrows on drowned floors | Low-stand rivers cross drained, filled basin floors along the flood fill's straight paths | Mud drape: channels narrower than 64 m on sea floor deeper than 2 m are filled by up to 6 m when the sea returns | mean furrow depth 0.17 m, 5.8 % of floor over 0.5 m | 0.05 m, 1.6 % |
| Floodplains 8 times too narrow | Width counted in cells | Width 64 x (1 + sqrt(A km2)/3) m, at most 704 m, at any cell size | (see lakes) | |
| Ice step sizes for 64 m | | `region.ice_overrides`: walls fail at 56 degrees on the 32 m ice grid, drumlins 450 x 150 m | | |

The kernel's wider fills alone barely changed the pin's work (mean lift 31.8 m before, 30.5 m after on the box), so
the graded fill repairs what the pin leaves; it does not remove the pin's part of the cause. The fine-relief study
(branch `claude/fine-relief-study`) found that the same correction applied as a slow uplift field over the steps,
not at once, keeps valley floors graded; that is the cause-level cure, for after that branch is merged. The edge band
(`edge_km`) lies in the 4 km margin, outside the tile. `up()` uses `grid_mode=True`, which registers fine cells on
their coarse cells exactly (`test_refining_puts_fine_cells_inside_their_coarse_cell`); no 0.3 % stretch here.

Slopes (not changed here): median 15.2 degrees on the box (64 m: 12.7), 17.6 on tile B (64 m: 14.9) against 20.7 to
30.2 on the real tiles, while the steep tail matches (90th percentile 39 to 40 against 36 to 46). Creep (kd 0.002 m2/yr
takes about 5 million years to round a 100 m hollow) and the slope limit (30 degrees and up, far above the median) do
not control it: the 8 m pass adds only 2 to 3 degrees to the interpolated 64 m ground because nothing at 8 m makes
short valleys fast enough. The fine-relief study's cure (8 m failure angles per rock, channel heads near 2,000 m2,
nonlinear creep, faster erosion of small catchments) needs its kernel parameters; left for that merge.

Costs: the sea-level cycle took 1,370 s against 730 s on the box (wider fills, longer delta walks, wave sub-passes;
measured while other jobs shared the 4 cores). Peak memory unchanged (3.8 GB on the box).

Remaining: creeks under 10 m wide that cross a filled flat along a 64 m course that was straight stay straight;
small lakes the 64 m map holds keep a 64 m-sized outline.

Whole tiles with the fixes (new whole map), measured:

| | Tile A `harbour` (22 km) | Tile B `range_coast` (16 km) |
|---|---|---|
| Time, peak memory | 2,543 s, 6.6 GB (sea cycle 2,071 s) | 1,324 s, 4.3 GB (sea cycle 1,045 s) |
| Lakes (river step), 64 m / 8 m | 1.16 / 1.43 km2 (first cut, old map: 0.5 / 7.4) | 0.13 / 0.02 km2 |
| Narrows, basin water | 771 m, 16.43 km2 (64 m: 776 m, 16.51 km2) | |
| Coast offset from 64 m, median / p90 | 48 / 226 m | 68 / 411 m |
| Median slope, 64 m / 8 m | 14.4 / 17.2 degrees | 14.9 / 17.6 degrees |
| Summits against 64 m | -0.5 to +0.7 % | -0.3 to +0.7 % |

Seam A-B (`out/region/seam_A_B_v2.jpg`): 99.1 % of land within 1 m, 90th percentile 0.07 m, 99th 0.87 m.
Pictures: `out/region/A_harbour_64_vs_8_v2.jpg`, `out/region/A_harbour_oblique_v2.jpg`.

Not yet right: the trunk river on the flats south of the harbour runs up to a few hundred metres from its 64 m course
in two threads, so the flow measured on the 64 m line drops (30.6 m3/s at 64 m, 9.3 within 250 m at 8 m). Open-coast
platforms: the kernel cuts them 2 m under the sea, so `shore.py`, which measures the low band on land, sees only
24 m (median) on tile A's open west shore; the drowned platform is not yet measured.

## Flaws found at 8 m, for the next workers (first cut, 18 December; items fixed above are kept for the record)

See the report of 18 December in the M3 hand-back; the list is kept here so it travels with the code.

- `sim/lem.c` waves: a cell falls at most once per step, so cliff retreat is capped at dx / dt (8 m per step). The driver
  shortens steps to 1,250 years; the softest rock is still capped.
- `sim/lem.c` delta walker: at most 600 cells of at most 6 m each per mouth per step. At 8 m that is 64 times less room
  than at 64 m, so most river sand reaching a mouth is lost to deep water (no deltas grow from the kernel at 8 m).
- `sim/lem.c` floodplain spreading and lake filling: the width is counted in cells (`1 + sqrt(A km2)/3`, at most 11), so
  at 8 m a floodplain is laid 8 times narrower than at 64 m.
- `sim/lem.c` drained lake floors: rivers crossing a filled basin at the low stand follow the flood fill's straight paths
  and cut straight channels; they show as ruler-straight furrows on drowned basin floors.
- `sim/ice.py` (`carve`): its lake test passes any closed hollow with 4 m of loose sediment (`dug` is at least the
  sediment thickness), so it makes lakes on river flats with no ice; the driver keeps ice lakes only within 500 m of ice.
  `fail_deg` and the drumlin sizes are set for 64 m cells.
- `sim/rivers.py` (`planform`): its bank noise uses `rng.standard_normal(h.shape)`, not keyed on world position, so two
  tiles draw different river bends in their overlap.
- Tile edges: the kernel's edge cells are fixed outlets. Inflow from outside is added from the 64 m rivers, but a
  divide that moves at 8 m can send part of a catchment out of the box.
- Filled basins become shallow lakes: an intermontane flat that the 64 m map holds as a dry sediment floor with a small
  lake (east of the harbour, near x -71.8, y -25.4 km) comes out at 8 m as a 5.4 km2 lake under 5 m deep, and the
  river flats south of the harbour (near x -81.5, y -23.3) as strings of ponds (1.4 km2). The 8 m floor ends a metre or
  two below its outlet after the long-wavelength pin and the river step fills the hollow. Lake area on tile A: 0.5 km2
  at 64 m, 7.4 km2 at 8 m. Not fixed.
- Low headlands at the narrows keep a flat wave-cut apron ending in a sharp scarp, where the 64 m map had a plain slope.
- Rivers trial on tile B (`VANDIR_TAG=_rivtrial`, braids, deltas, tidal mouths and mud flats all on): 8 deltas,
  0 braided reaches. The trunk river's delta is a straight-sided wedge of land filling 5 km2 of the bay with a square
  step at its front, and chequered channels along the shore: the same failure the whole-map settings note at 64 m. Off
  stays the right choice at 8 m. Picture: out/region/B_rivers_trial.jpg.

## Seam test (tiles A and B, overlap x -82..-68, y -21..-17 km, 56 km2)

`python3 -m studies.region.seam out/region/L1_harbour.npz out/region/L1_range_coast.npz out/region/seam_A_B.jpg`:
sea agrees everywhere; ground differs by a median of 0.0 m, 90th percentile 0.08 m, 99th 1.2 m, most 13 m; 98.8% of
land within 1 m. The differences sit on the trunk river's channel (the river step's bank noise and its own flow) and
on a few cells near x -82; 70% of the largest-flow cells are the same cells in both tiles.
