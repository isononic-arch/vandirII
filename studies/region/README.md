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
5. Pin the long wavelengths to the finished 64 m ground (`final_steer`), sort the shore sand, rivers' beds, reefs.
6. Climate: rain from the whole-map run; temperature from the 8 m ground.

The erosion engine is called only in `erode()`. Every random draw of the kernel is keyed on world position
(`sim/lem.c`, `origin`), so overlapping boxes agree in their overlap away from their edges.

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
