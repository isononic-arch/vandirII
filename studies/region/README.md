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

## Order of work, each at 8 m

1. Cut the box plus `margin_km` from the checkpoint (the whole map just before the sea-level cycle).
2. Refine 64 -> 32 -> 16 -> 8 m: interpolate on nested cells, add the whole-map run's own refinement roughness (keyed on
   world position), erode a short burst at the long-term sea level, then pin wavelengths over `steer_km` to the 64 m
   ground and ease the outer `edge_km` back to it.
3. The sea-level cycle of `run.sea_cycle`, same years, time steps no longer than `sea_dt_max`.
4. Ice ages on a `ice_dx` grid reaching `ice_context_km` beyond the box (the surroundings are the finished 64 m ground),
   their change laid on the 8 m ground, 8 m detail planed off under thick ice.
5. Pin the long wavelengths to the finished 64 m ground (`final_steer`), sort the shore sand, rivers' beds, reefs.
6. Climate: rain from the whole-map run; temperature from the 8 m ground.

The erosion engine is called only in `erode()`. Every random draw of the kernel is keyed on world position
(`sim/lem.c`, `origin`), so overlapping boxes agree in their overlap away from their edges.

## Flaws found at 8 m, for the next workers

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
