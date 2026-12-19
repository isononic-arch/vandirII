# Rock fabric at 8 m (PROPOSAL)

Iteration 9 of `ITERATION_PLAN.md`, brought forward: the fine structure of bare rock. Branch `claude/m3-rock-fabric`.
**Everything here is a PROPOSAL until Nick confirms it.**

## The problem

The 8 m ground is the 64 m ground made smooth, so between about 16 and 250 m it has no roughness. Rule-drawn gullies
on top of it (North's furrows, comb lines, straight chutes) read as clean scratches on a smooth wall. Real walls are
rough at every scale, and the roughness is the rock's own structure.

## The method (`sim/fabric.py`, settings `config/fabric.yaml`)

Three steps on any 8 m tile file, in nature's order:

1. **Blocks.** Rock is cut into blocks by families of planes: the map's own beds and folds (`config/planet.yaml`,
   read through `sim.tectonics.World`), split into beds that thin out along strike; two steep joint sets on the map's
   joint azimuths (28 and -58 degrees); sheeting joints parallel to the ground (granite); rock-mass zones stretched
   along a joint set; couloir-sized crush zones. Each block's strength comes from the map's hard and soft units and
   a hash of its world-position indices. Where rock is bare and steep, weak blocks are quarried out below the smooth
   ground and strong ones stand proud: faces are joint planes, benches are bed tops.
2. **Gullies.** A short run of channel cutting on the blocky ground (12 steps), with erodibility from the same
   fabric (weak lines fast, strong blocks slow), area^0.5 x slope, no soil creep, and faces steeper than the rock
   holds failing back. Flow is plain steepest descent with no pit filling, so a cell's flow depends only on the
   ground above it and overlapping tiles agree. Cutting fades out above 0.3 km2 of drainage (valley streams belong
   to the erosion kernel) and no cell is cut below the cell it drains to. The wall keeps its mean place (spurs are
   raised as much as gullies are cut, averaged over 300 m).
3. **Scree.** Part of the quarried rock runs down the fall line and comes to rest on ground under about 30 degrees,
   relaxed to 36 degrees; rock reaching water is lost to it.

Strength by exposure: full on bare ground steeper than 38 degrees (smoothed over 24 m), none under 24 degrees, fading
under loose cover (e-folding 3 m of the tile's `sed`), none within 16 m of the sea or a lake. Ice: on ground under at
least 80 m of ice at the glacial maximum, faces turned down-ice (plucked lee) get 1.35 x the amplitude, faces turned
up-ice (scoured stoss) 0.55 x.

Per rock type (proposals, from the real places named in `config/fabric.yaml`): gneiss, granite, sandstone, limestone,
greywacke, basalt and a weak default. Only gneiss has been tried on a tile so far.

## Run it

```bash
python3 -m studies.fabric.real                     # fetch the real walls (Kartverket and USGS at 2 m, terrarium) -> out/fabric/real/
python3 -m studies.fabric.measure real             # their numbers -> out/fabric/real_numbers.json
python3 -c "from sim import iceforms as I; c=I.load_cfg(); c['gullies']['enabled']=False; c['bands']['enabled']=False; \
  print(I.run('fab_fjords_plain', (-80, -64, -72, -56), c))"      # North's fjord tile, ice forms without the rule gullies and bands
python3 -m sim.fabric out/iceforms/L1_fab_fjords_plain.npz       # -> out/fabric/L1_fab_fjords_plain_fabric.npz (+ .json)
python3 -m studies.fabric.measure out/fabric/L1_fab_fjords_plain_fabric.npz
python3 -m studies.fabric.moves out/fabric/L1_fab_fjords_plain_fabric.npz     # how far summits, floors, lakes, coast moved
python3 -m studies.fabric.pictures closeup OUT.jpg FAB.npz:cx,cy naeroy:0.5,0.35 eidfjord:0.82,0.5 ...
python3 -m studies.fabric.pictures sheet FAB.npz OUT.jpg cx,cy,km ...
python3 -m studies.fabric.pictures oblique FAB.npz OUT.jpg x0,x1,y0,y1 bearing title
```

## Real walls (the yardsticks)

| Place | Rock | Source, cell |
|---|---|---|
| Naeroyfjord at Styvi, Aurlandsfjord, Eidfjorden, Romsdalen at Trollveggen, Lysefjorden, Reinefjorden (Lofoten) | gneiss, granite | Kartverket national 1 m terrain model (NHM DTM, WCS), fetched at 2 m, averaged to 8 m |
| Yosemite Valley (El Capitan, Cathedral Rocks); Oregon Coast Range near Mapleton | granite; Tyee sandstone | USGS 3DEP 1 m lidar, fetched at 2 m, averaged to 8 m |
| Milford Sound, Doubtful Sound; Paparoa Range | granite, gneiss; greywacke | LINZ 8 m DEM through terrarium tiles (smoothed: sharpness reads low) |
| Liathach (Torridon) | sandstone | EU-DEM 25 m through terrarium: too coarse for ledges, numbers not used |

Finding: real walls measured from 1 to 2 m data at 8 m are much sharper than the same walls from 10 m data. The
North session's sharpness yardstick (0.22 to 0.37, terrarium 10 m data) is too low; from Kartverket's 1 m model the
same fjords give 0.66 to 0.93.

## First tile: North's fjord tile (x -80..-64, y -72..-56)

Base: `sim.iceforms` from branch `claude/m3-north` (merged), with its rule gullies and cliff bands switched off so the
fabric replaces them. Wall cells (over 30 degrees), 8 m:

| Measure | 64 m map | 8 m before | 8 m with fabric | Real (Kartverket and 3DEP 1 m, at 8 m) |
|---|---|---|---|---|
| Spectral slope 16 to 256 m | -8.9 | -7.5 | -3.8 | -3.7 to -4.4 |
| Relief 16 to 256 m, rms m | 10.8 | 12.4 | 17.4 | 14.7 to 48.7 |
| Sharpness (share within 16 m of a 15 degree break) | 0.16 | 0.16 | 0.87 | 0.66 to 0.93 |
| Steepest 48 m, 95th percentile, degrees | 53.8 | 56.8 | 60.1 | 59.2 to 71.4 |
| Median wall slope, degrees | 38.5 | 40.3 | 43.6 | 38.9 to 46.6 |
| Ledge spacing and step, m | 87, 108 | 77, 121 | 56, 63 | 21 to 44, 25 to 91 |

What it moves: 19 summits by 0 m; trough floors 0 m; no land lowered into the sea; land next to water within 11 m
(99th percentile; raised or lowered, the shoreline itself does not move); no lake newly spills; walls between -39 and
+31 m (1st and 99th percentiles), deepest cut 141 m. Cost: 90 to 110 s and 2.0 GB for the 16 x 16 km tile (the
ice-form base: 4 minutes, 5 GB).

Second round (same day): the comb of evenly spaced gullies was broken up by rock-mass zones along the second joint
set (buttresses and broad hollows 300 m across) and a larger channel-head area (8,000 m2); cliff bands come from the
foliation, folded at outcrop scale (70 m over 700 m, a proposal: the map's own folds are 3.6 km long), so benches run
obliquely and break off instead of following the contours like terraces.

Pictures: `pictures/north_wall_2km_vs_real.jpg` (2 km squares, ours before and after beside Naeroy, Eidfjord, Romsdal,
Aurland, Lofoten, Yosemite), `pictures/north_tile_64m_8m_fabric.jpg`, `pictures/north_wall_oblique.jpg`.

## Do tiles agree?

`python3 -m studies.fabric.seam TILE.npz OVERLAP_KM MARGIN_KM` runs the fabric on two overlapping windows of one tile
and compares them. On North's fjord tile, land in the overlap more than 1.5 km from either window's edge: 99.4 % within
1 m (95.7 % within 0.1 m); more than 2.5 km: 99.8 %; within 0.8 km: 91.8 %. The gullies depend on the ground uphill
and the scree runs up to 1.3 km, so the fabric needs a halo of about 1.5 km. Hence the hook: `sim/iceforms.py` runs it
on its haloed ground (3.5 km) before cutting the tile, when `fabric.enabled` is true in `config/iceforms.yaml` (off by
default). The few cells that still differ (max 51 m) are single gullies whose head lies beyond one window.

## Open flaws (a critic's list)

- Some long planar walls still carry a comb of gullies; relief at 100 to 250 m is still 2 to 4 times below the
  real walls' power (all three numbers sit at the low edge of the real range).
- Ledges are 56 m apart against 21 to 44 m real.
- Where the 64 m map carries its diagonal ripple (256 m), the cutting picks it up as a diagonal comb.
- Gullies reach the lip of flat ground above walls and cut back into it a little.
- Granite, sandstone, greywacke, limestone and basalt fabrics are proposals not yet tried on a tile.
