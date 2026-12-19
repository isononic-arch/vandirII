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
fabric replaces them. Numbers below are the third round (after the lead's reviews), the fabric run on the ice-form tile
(`python3 -m sim.fabric out/iceforms/L1_fab_fjords_plain.npz`). Wall cells (over 30 degrees), 8 m:

| Measure | 64 m map | 8 m before | 8 m with fabric | Real (Kartverket and 3DEP 1 m, at 8 m) |
|---|---|---|---|---|
| Spectral slope 16 to 256 m | -8.9 | -7.5 | -4.1 | -3.7 to -4.4 |
| Relief 16 to 256 m, rms m | 10.8 | 12.4 | 17.8 | 14.7 to 48.7 |
| Sharpness (share within 16 m of a 15 degree break) | 0.16 | 0.16 | 0.72 | 0.66 to 0.93 |
| Steepest 48 m, 95th percentile, degrees | 53.8 | 56.8 | 59.5 | 59.2 to 71.4 |
| Median wall slope, degrees | 38.5 | 40.3 | 43.4 | 38.9 to 46.6 |
| Ledge spacing and step, m | 87, 108 | 77, 121 | 51, 58 | 21 to 44, 25 to 91 |

Power band by band, ours over the median of the six Kartverket walls (the real walls themselves range from about 0.22
to 3.4 times their median in every band):

| Band, m | 16-32 | 32-64 | 64-128 | 128-256 |
|---|---|---|---|---|
| 8 m before | 0.00 | 0.00 | 0.12 | 0.19 |
| with fabric | 0.40 | 0.37 | 0.44 | 0.33 |

Couloirs (`studies.fabric.measure.couloirs`: traverses along the wall's contour; a couloir is a low point between two
buttresses, 5 m or more below the lower of them): real walls median spacing 48 m, depth median 8.9 m, 95th percentile
40 m; ours with fabric 48 m, 7.6 m, 24 m (before: 36 m, 6.8 m, 12 m). Couloirs 15 m or deeper: ours every 240 m
(median), 23 m deep (median), 58 m (95th percentile). Histograms: `pictures/north_couloirs_vs_real.jpg`.

What it moves: 19 summits by at most 2.7 m (a guard keeps all ground under the highest point of the ground before
within 1 km); trough floors within 2.3 m (99th percentile); no land lowered into the sea; land within 16 m of water
changes by up to 29 m (99th percentile: shore cliffs get taller, the shoreline itself does not move); walls between
-39 and +39 m (1st and 99th percentiles; the block step's local mean change is taken back out over 300 m), deepest
cut 133 m, highest raise 69 m. Cost: 3 to 4 minutes and 2.7 GB for
the 16 x 16 km tile alone; run inside `sim.iceforms` on its haloed ground, 8 minutes of a 12-minute, 8.0 GB run.

### Rounds of work on this tile

1. Blocks only: fine texture, too little relief between 60 and 250 m. Zones of strong and weak rock alone gave smooth
   blobs. Gullies cut by flow on single-path routing drew parallel straight scratches along the grid (North's failure).
2. A short incision run on the blocky ground, then buttress zones and folded foliation: a comb of chutes on long walls,
   slots running over the plateau lip.
3. (Lead's review) Gullies only on crush zones and weak joints (erodibility rises only where the block step finds weak
   rock) and only on ground steeper than 28 degrees; two zone sets of strong and weak rock (300 m and 200 m, along both
   joint sets) carry the relief between 64 and 256 m; quarry depth and raise capped (60 and 40 m); a summit guard; on
   ice-scoured gentle ground the same blocks give knock-and-lochan relief instead of cliffs. Two bugs found and fixed
   on the way: a varying joint spacing and a joint bend were both applied to absolute world coordinates (66 km from
   the origin), which drew rings and whorls.

The foliation folded at outcrop scale (70 m over 700 m) is an 8 m texture only: it says nothing about the map's own
folds (3.6 km long), which stay as they are.

### Ice-scoured gentle ground (knock-and-lochan)

Where `sim.iceforms` scoured gentle rock (its `scour` share) under at least 80 m of glacial-maximum ice, the blocks get
a smaller amplitude (5 m), beds and weak-joint trenches are nearly silenced (they drew rings and strings of tiny lakes),
and each joint block rises gently down-ice and breaks off at its down-ice joint (roches moutonnees), each block to its
own height. Run through the hook, the rock basins hold lakes only where North's own `water` step finds them closed.

| Plateau measure (North's `studies.iceforms.measure.plateau`) | ours before | ours with fabric | Lewis (Scottish lidar 50 cm) | Hardangervidda edge (Kartverket 1 m) |
|---|---|---|---|---|
| Lakes per km2 | 1.8 | 4.0 | 3.0 | 3.1 |
| Lake share | 0.053 | 0.060 | 0.062 | 0.035 |
| Knob relief, rms m (150 m detrended) | 8.9 | 8.8 | 7.2 | 5.4 |

(Hooked run of the second round of this work; the last round changed only how blocks are ordered on scoured ground.)
Picture: `pictures/north_plateau_vs_real.jpg`.

## Do tiles agree?

`python3 -m studies.fabric.seam TILE.npz OVERLAP_KM MARGIN_KM` runs the fabric on two overlapping windows of one tile
and compares them. On North's fjord tile, land in the overlap more than 1.5 km from either window's edge: 99.4 % within
1 m (95.7 % within 0.1 m); more than 2.5 km: 99.8 %; within 0.8 km: 91.8 %. The gullies depend on the ground uphill
and the scree runs up to 1.3 km, so the fabric needs a halo of about 1.5 km. Hence the hook: `sim/iceforms.py` runs it
on its haloed ground (3.5 km) before cutting the tile, when `fabric.enabled` is true in `config/iceforms.yaml` (off by
default). The few cells that still differ (max 51 m) are single gullies whose head lies beyond one window.

## Open flaws (a critic's list)

- All four bands sit at 0.33 to 0.44 of the real walls' median: inside their range, at its lower part. The steepest
  48 m (59.5) is at the bottom of the real range (59.2 to 71.4).
- On scoured gentle ground the knobs read as a faint dashed grain along one joint set; Lewis has rounder, more varied
  knobs. Lakes 4.0 per km2 against 3.0 to 3.1.
- Where the 64 m map carries its diagonal ripple (256 m) the fabric picks it up; the East session's notch filter
  (`sim/finetools.notch_ripple`) is to remove it when it reaches the lead branch. Faces affected: the lower-left of the
  close-up at (-69.33, -58.12) in `pictures/north_tile_64m_8m_fabric.jpg`.
- Granite, sandstone, greywacke, limestone and basalt fabrics are proposals not yet tried on a tile.
