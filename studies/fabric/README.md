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

### Fourth round: the low side raised (walls only)

Crush-zone gullies cut faster (gully_m 150, capped at 0.8 x that x the ice factor): on the whole tile, walls only,
spectral slope -4.04, sharpness 0.74, steepest 48 m 60.6; bands 0.52, 0.56, 0.61, 0.37 of the real median
(16-32 to 128-256 m); couloirs 5 m or deeper: median spacing 48 m, depth median 7.8 m, 95th percentile 37 m (real 48,
8.9, 40); 15 m or deeper every 194 m, median 28 m, 95th percentile 76 m. Moves: summits and trough floors 0 m (walls
only leaves gentle ground alone), no new sea, shore land within 22 m (99th percentile), walls -41 to +39 m, deepest
cut 142 m; land slope 90th percentile 44.7 to 49.6 degrees. The table above is the third round.

### Scalloped lips (19 December, after the merge)

The plateau edge above a wall was a level line in the isometric view. Where a crush-zone gully is cut 8 m or more at
the top of a wall, its head now eats back into the gentle lip, 20 to 80 m (varying along the edge), with head walls at
40 degrees and no hollow deeper than 50 m below the lip (`incise.lip_*`). 2.9 km2 of lip on the North tile changes.
Whole tile after it: spectral slope -4.05, sharpness 0.75, steepest 48 m 60.6, bands 0.53 / 0.56 / 0.62 / 0.38 of the
real median, couloirs 5 m or deeper 95th percentile 39.8 m (real 40); summits and trough floors 0 m.
Picture: `pictures/north_lip_iso.jpg` (map and isometric, before and after, at (-67.5, -67.6)). The isometric wall
panels now turn each real wall to face the viewer (`pictures/north_wall_iso_vs_real.jpg`: Naeroy from the east,
Aurland and Romsdal from the south-east).

### Seam on two hooked North tiles (19 December)

Two tiles run through `sim.iceforms` with the fabric on (walls only), x -80..-64 and -72..-56 at y -72..-56, compared
over their 8 km overlap: ground 99.955 % of land within 1 m (99.3 % within 0.1 m), largest difference 6.9 m at
(-70.95, -67.68); the ground before the fabric is identical. The lake masks differ on 5.3 % of the overlap, from one
lake of the 64 m map (6.4 km2, x -72..-68, y -72..-67, on both tiles' north edge) that tile A holds at 168 m and tile B
drops: that is North's water step (the same box without the fabric holds it at 167.9 m), reported to North. The fabric
raised that lake by 7.7 m through its outlet sill; it now raises no ground within 300 m of a lake (`lake_no_raise_m`).

### Walls only (the lead's pass, 19 December)

The lead passed the walls as a proposal and did not pass gentle ground. `walls_only: true` (the default in
`config/fabric.yaml`, and `fabric.walls_only` in `config/iceforms.yaml` for the hook) keeps the fabric to ground whose
pre-fabric slope is over 28 degrees (`exposure.walls_min_deg`), fading in to 38 degrees; nothing changes on gentler
ground. For North: build on its `pre_walls` ground and switch `fabric.enabled` on in `config/iceforms.yaml`.

### Ice-scoured gentle ground (knock-and-lochan): PARKED

Not passed. Three tries, each measured against Lewis (Scottish public lidar, Outer Hebrides 2019, 50 cm, Lewisian
gneiss) and Hardangervidda's western edge (Kartverket 1 m), both at 8 m:

| Measure on gentle ground | Lewis | Hardangervidda edge | ours, ice forms only | try 2 (blocks with stoss ramps) | try 3 (knob field) |
|---|---|---|---|---|---|
| Lakes per km2 (North's plateau measure) | 3.0 | 3.1 | 1.8 | 4.0 | - |
| Knob relief under ~300 m, rms m (`measure.knobs`, knob_hp) | 2.5 | 1.5 | 1.3 to 1.7 | 1.8 | 1.6 |
| Closed tops per km2 (150 m window, 3 m) | 8.4 | 1.9 | 2.1 to 2.6 | 6.0 | 44 to 65 |

1. The wall blocks with a smaller amplitude: folded beds crossing near-flat rock drew bull's-eye rings and weak joints
   drew strings of tiny lakes; silencing them left a faint streak.
2. Each joint block rising gently down-ice and breaking off at its down-ice joint (roches moutonnees): a washboard of
   straight ramps, then a lattice of dashed ones; the lead saw outlined boxes on benches and a smooth sheet beside Lewis.
3. A knob field (`scour_relief`): blocks between three joint sets, each abraded into its own rounded knob or basin.
   Straight joint grooves outline every block and the closed tops are far too many.

What Lewis shows that none of these make: rounded knobs 100 to 300 m across, each its own shape, with no visible
joint lines between them, and smooth lobed lochs in the hollows. The next try should not draw joints on gentle ground
at all: knobs from rock strength varying in patches (not along planes), abraded by a short run of ice erosion that
works faster on weak rock (as `sim.iceforms` scour does at 64 m), then the lochs from North's lake code. A fresh agent
should take it, starting from the measures and yardsticks here (`studies.fabric.measure.knobs`, places `lewis`, `vidda`).

## Second tile: West's harbour tile (the granite knob and a range face)

West is wet, forested and soil-mantled (the Oregon Coast Range kind), so here the fabric acts only where the 8 m soil
step (`sim.tile_chain`) maps bare rock, and never leaves a face steeper than it was where it was already steeper than
46 degrees (about Mount Finlayson's steepest 48 m):

```bash
python3 -m sim.region west harbour                 # on the lead's ground (dc30102: summit squash, ponds without a cause drained)
python3 -m sim.tile_chain out/region/L1_harbour.npz
python3 -m sim.fabric out/region/L1_harbour.npz out/fabric/L1_harbour_fabric.npz --fine out/fine/harbour_fine.npz --set no_steepen_over_deg=46
python3 -m studies.fabric.west out/fabric/L1_harbour_fabric.npz out/fine/harbour_fine.npz -81.8,-28.4,2 -77.6,-37.3,2
```

Slopes in degrees at 8 m, before and after the fabric (bare rock: cells the soil step maps as at least a quarter bare):

| Place (2 km square) | land median | land 90 % | bare rock median | bare rock 90 % | median wall | steepest 48 m | sharpness |
|---|---|---|---|---|---|---|---|
| Whole tile (inner 22 km) | 25.5 / 25.2 | 44.1 / 44.1 | 47.3 / 47.1 | 55.5 / 56.7 | 38.8 / 38.2 | 50.1 / 50.9 | 0.46 / 0.57 |
| The knob (-81.8, -28.4) | 41.0 / 39.5 | 51.9 / 52.4 | 48.2 / 47.8 | 58.0 / 58.1 | 42.5 / 41.4 | 53.9 / 53.6 | 0.46 / 0.62 |
| Range face (-77.6, -37.3) | 43.3 / 42.0 | 54.4 / 54.9 | 50.4 / 49.5 | 57.9 / 58.5 | 44.7 / 44.2 | 55.6 / 55.6 | 0.37 / 0.52 |
| Mount Finlayson (HRDEM 1 m) | 17.7 | 33.4 | | | 34.3 | 40.6 | 0.79 |
| Stawamus Chief (HRDEM 1 m) | 32.0 | 61.2 | | | 42.6 | 71.1 | 0.78 |

The fabric sharpens bare rock (0.46 to 0.62 on the knob) without steepening it. The knob itself is far steeper than
Mount Finlayson (median wall 42.5 against 34.3, steepest 48 m 53.9 against 40.6): that is the 64 m ground (already
35.5 degrees at 64 m), a question for Nick's 64 m batch, not something the 8 m pass can undo. Knob summit 467.4 m (the
lead's final ground: 468). Cost: soil step 11 minutes, fabric 9 minutes on the 30 km tile with its margin.
Picture: `pictures/west_knob_iso_vs_real.jpg` (isometric from the south, true height, beside Finlayson and the Chief).

## Low rock ribs for the scoured-ground session (`sim.fabric.ribs`)

`dz = fabric.ribs(X, Y, grain_az_deg=None, strength=1.0)`: world metres in, metres to add out (mean about zero, no
exposure applied, keyed on world position), crests along the grain, pinching out over about 250 m, scaled by a 0..1
sound-rock strength (none in weak zones). Settings under `ribs:` in `config/fabric.yaml`. Measured with
`studies.fabric.measure.rib_crests` (crests 0.5 m or more proud, profiles across the grain), quartiles:

| | spacing m | height m | grain (crest counts across / along) |
|---|---|---|---|
| Lewis, Scottish lidar at 8 m | 80 / 112 / 152 | 1.0 / 1.7 / 3.0 | 1.4 |
| Parry Sound, HRDEM at 8 m | 88 / 120 / 160 | 1.0 / 1.8 / 3.1 | 1.3 |
| Hardangervidda edge, Kartverket at 8 m | 80 / 112 / 160 | 0.9 / 1.3 / 2.2 | |
| the same three at 2 m (band 4 to 40 m) | median 66 to 76 | median 1.0 to 1.2 | |
| `ribs` alone at 8 m | 80 / 120 / 168 | 0.9 / 1.6 / 2.5 | 1.31 |

Real ribs measured this way are 66 to 120 m apart, not 10 to 30 m: closer ribs exist but stand under 0.5 m. By eye
(`pictures/ribs_vs_lewis.jpg`) the ribs alone read as meandering crests; Lewis at this scale is dominated by knobs, so
the ribs are a texture to lay on the knob field, not a landscape by themselves. A higher `stretch` gives straighter,
more whaleback-like ribs at the cost of a stronger grain than measured.

## Middle island limestone canyons (`sim/canyons.py`): STOPPED after two tries

The lead's task of 19 December: the middle island's barrancs and calas, by their real cause (incision at a low sea
with a high channel threshold, backfill to today's sea, fabric walls). 8 m only, off by default (nothing calls it but
`python3 -m sim.canyons TILE.npz`), PROPOSAL. Tile: `python3 -m sim.region west -35,-25,41,48 middle` on the lead's ground.

Yardsticks (`studies.fabric.canyons_measure`, the same code on all), Spain's national 5 m model (IGN MDT05) at 8 m
for Menorca's Migjorn round Cala Galdana and east of Alaior and for Mallorca's south-east near Cala d'Or; Malta's
south-east from terrarium tiles only (coarse):

| | mouth spacing m | coves (share of mouths over 0.4 km2) | depth m | floor m (median, p75) | sinuosity | slope p90 | plateau median | largest catchments km2 |
|---|---|---|---|---|---|---|---|---|
| Migjorn (Galdana) | 1,044 | 0.71 | 49.7 | 48, 120 | 1.30 | 24.5 | 4.6 | 16.7, 13.7, 3.2 |
| Migjorn (east) | 985 | 1.0 | 21.0 | 80, 224 | 1.33 | 10.0 | 3.4 | 11.6, 6.6, 0.8 |
| Mallorca south-east | 1,325 | 1.0 | 18.0 | 80, 128 | 1.21 | 9.0 | 2.6 | 9.1, 3.5, 2.9 |
| Malta south-east (coarse) | 2,610 | 0.0 | 16.3 | 200, 416 | 1.12 | 8.8 | 2.7 | |
| ours before | 2,433 | 0.14 | 35.0 | 184, 304 | 1.09 | 15.3 | 4.5 | 2.7, 2.2, 0.8 |
| try 1: stepwise incision at -100 m | 2,442 to 3,451 | 0.75 to 0.83 | 36 to 42 | 152 to 200 | 1.03 to 1.10 | 17.8 to 19.1 | 4.9 to 5.3 | |
| try 2: tree grown from the coast, steady-state floors | 3,337 | 0.50 | 39.4 | 188, 266 | 1.03 | 30.4 | 5.4 | |

1. Stepwise stream-power incision to a sea 100 m lower, channels from 0.1 km2: short notches at the coast; with less
   steering wander and more steps, straight radial slots with drowned stubs (the islands session's "straight scratches").
2. The drainage tree grown from the lowstand coast inward and each channel lowered to its steady-state profile
   (slope = 40 x area^-0.5), floors planed, walls failed back, floors backfilled graded to today's sea: depth (39 m),
   wall steepness (p90 30) and coves come right, but the canyons are still straight radial trenches with sheer sides,
   few tributaries, partly drowned (`pictures/middle_canyons_iso.jpg`, beside the Migjorn and Mallorca at one scale).

Why, measured: the real canyons that wind and take tributaries drain 9 to 17 km2 (Algendar's and Trebaluger's
catchments reach 5 to 8 km inland across a platform tilted gently to the sea). The middle island is 20 km2 of
land, domed, with its own largest catchments at 2.7 and 2.2 km2: its drainage can only be short and radial, whatever
the 8 m step does. Long barrancs need a bigger, tilted platform: a 64 m design question (the island's size and shape,
`middle_south` in `config/planet.yaml`) for Nick's batch, not an 8 m one. The code stays, switched off, as the record.

### Dry limestone gorges inland (yardsticks for the East trial)

Three dry, inland limestone gorge landscapes from Spain's IGN 5 m model, read at 8 m (8 km squares, no sea, so the
mouth and cove measures do not apply):

| place | slope p90 | plateau median | gorge depth m | floor width m (median, p75) | sinuosity |
|---|---|---|---|---|---|
| Sierra de Guara canyons (Huesca) | 41.1 | 24.9 | 155 | 8, 24 | 1.25 |
| Sierra de Gádor ramblas (Almería) | 32.0 | 17.9 | 115 | 8, 8 | 1.33 |
| Sierra Espuña (Murcia) | 33.4 | 22.3 | 110 | 8, 16 | 1.26 |

Dry gorges are twice as steep, twice to three times as deep and far narrower in the floor than the wet coastal
barrancs of Menorca and Mallorca: slot floors one or two cells wide, winding about as much (1.25 to 1.33).

### East's dry limestone gorge: two tries, STOPPED (PROPOSAL)

The lead's task of 19 December (20:45): try the canyon step where catchments are big enough, East first. On the 64 m
map, East has exactly one limestone valley the size of the real dry gorges: 3 km of channel at x 27.8 to 30.0,
y 7.6 to 9.7 km, draining 9 to 16 km2, 75 % limestone, dry (rain 0.32), 137 m of relief within 1 km. East confirmed
it as their only one. Elsewhere in East, channels that drain 9 km2 or more cross limestone for only 23 km in total,
mostly with under 30 % limestone upstream. Tile: box 24,32,4,12, built with East's `sim.east8` at their commit 16def3f
(code identical to 34b92a9). The step runs inside East's finish block, after the crater and before karst, as East asked.
It is `sim.canyons.on_tile`, profile `dry_inland`: no sea in the story, and each channel is graded from where it
leaves the limestone. Cost: 14 to 18 s for the step on 8 x 8 km; the whole tile builds in about 20 minutes.

Measured along the cut gorge (the cells within 100 m of a cut of 5 m or more), against the three dry gorge landscapes:

| | gorge depth m | floor m (median, p75) | sinuosity | 5 km window: slope p90, plateau median |
|---|---|---|---|---|
| real (Guara, Gádor, Espuña) | 110 to 155 | 8, 8 to 24 | 1.25 to 1.33 | 32 to 41, 18 to 25 |
| ours before | 74 | 8, 16 | 1.10 | 22.1, 12.9 |
| try 1: fixed steady grade (1.3 % at 10 km2) from the exit | 163 (max cut 242) | 8, 40 | 1.10 | 30.9, 12.9 |
| try 2: steepness fitted to meet the ground at the heads (chi method), course free to wind 150 m either side | 136 (max cut 116) | 8, 32 | 1.15 | 23.8, 12.9 |

1. Try 1. A fixed steady-state grade lies far below a valley that falls 9 % on the 64 m map. The result is
   flat-bottomed trenches up to 240 m deep that end in blunt walls at every channel head.
2. Try 2. The depth and floor come right along the gorge (`pictures/east_gorge_iso_vs_real.jpg`, beside Guara,
   Espuña and Gádor at one scale), but it reads wrong:
   - It is one sheer slot with walls at the 60° cap, and its course jogs at grid angles.
   - The main stem still ends in a deep, blunt head.
   - It is cut into a smooth hillside. Real dry gorge country is dissected everywhere around its gorges (window slope
     p90 32 to 41 against 24, plateau 18 to 25 against 13), so the gorge alone does not make the landscape.

Why, as far as measured: the gap that makes the picture look wrong is in the ground between the gorges. That ground
belongs to East's texture step and to the 64 m relief, not to a canyon step. Also, East has only this one valley of
gorge size, so the step would show in one place. The code stays, off by default (`region.east_canyons` exists only in
my trial worktree, not in any committed builder), as the record. Not yet clean: after East's karst and clean-up,
467 cells (0.03 km2) inside the cut sit more than 0.5 m below their spill point (some may be dolines, not separated).

## Do tiles agree?

`python3 -m studies.fabric.seam TILE.npz OVERLAP_KM MARGIN_KM` runs the fabric on two overlapping windows of one tile
and compares them. On North's fjord tile, land in the overlap more than 1.5 km from either window's edge: 99.4 % within
1 m (95.7 % within 0.1 m); more than 2.5 km: 99.8 %; within 0.8 km: 91.8 %. The gullies depend on the ground uphill
and the scree runs up to 1.3 km, so the fabric needs a halo of about 1.5 km. Hence the hook: `sim/iceforms.py` runs it
on its haloed ground (3.5 km) before cutting the tile, when `fabric.enabled` is true in `config/iceforms.yaml` (off by
default). The few cells that still differ (max 51 m) are single gullies whose head lies beyond one window.
More than 3.5 km from either window's edge (North's halo), the two runs are identical: 100 % of land, largest
difference 0.0 m (8 km overlap). At 1.5 km: 99.3 %, the differing cells a median 1.9 km from the nearer edge, the
largest (46 m) at (-70.07, -58.34). Nothing is keyed to the window: the differences are only the reach of the gully
cutting uphill and the scree downhill.

## Open flaws (a critic's list)

- All four bands sit at 0.33 to 0.44 of the real walls' median: inside their range, at its lower part. The steepest
  48 m (59.5) is at the bottom of the real range (59.2 to 71.4).
- On scoured gentle ground the knobs read as a faint dashed grain along one joint set; Lewis has rounder, more varied
  knobs. Lakes 4.0 per km2 against 3.0 to 3.1.
- Where the 64 m map carries its diagonal ripple (256 m) the fabric picks it up; the East session's notch filter
  (`sim/finetools.notch_ripple`) is to remove it when it reaches the lead branch. Faces affected: the lower-left of the
  close-up at (-69.33, -58.12) in `pictures/north_tile_64m_8m_fabric.jpg`.
- Granite, sandstone, greywacke, limestone and basalt fabrics are proposals not yet tried on a tile.
