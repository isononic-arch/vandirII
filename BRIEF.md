# Vandir II: realistic world build brief

Dec 15, 2026 · Nick

## Purpose

Vandir II is a new Minecraft world, built with a new pipeline, in which any random drop-in point reads as a real place on a real planet. This brief is the single source of truth for the project. It is written for a Claude Code agent starting cold and for Nick as the record of what is agreed.

The world is pure wilderness at 1 block = 1 metre. It must contain, and connect plausibly:

- Fjords and snowy alpine ground, wet and cold windward coasts, rain-shadow drylands, swamp forest and deltas, tropical islands and atolls
- Gradual transitions between every pair of neighbouring landscapes
- Visible history: river erosion, a past ice age, exposed rock layers, drowned coastlines
- Variety on the order of Europe's, across four landmasses and their island chains
- Bespoke trees true to real species and real sizes

Nick will build cities in it, travel it by foot, boat and flight at long view distances, and showcase it in screenshots and video. The three things that must be right above all are relief, ground cover and water.

### The drop test

A script picks random land coordinates. For each it reports elevation, slope, rock type, temperature, rainfall, vegetation zone, whether ice once covered it, and the nearest river with its flow. Nick teleports there and compares the view with the report.

A point passes when:

- The landscape in view agrees with the report and with its neighbours in every direction
- No boundary between landscapes is a visible line
- Every river runs downhill and ends in a lake or the sea
- Rock layers match across both sides of a valley
- Nothing in view is a recognisable repeat of another place

The world is done when the drop test passes everywhere.

## Ground rules

Every design choice starts from first principles: how the real world produces this landscape, and what looks most real in the game.

### Five pillars

1. **Causes before appearances.** Rock, water, ice, climate and life are modelled in that order, and the surface is their result.
2. **One block is one metre.** Valleys, rivers, cliffs and trees are their true size.
3. **Derive, then touch up.** Anything a model can produce is produced by the model. Hand work is for archetypes and final polish.
4. **Reproducible.** Every output can be rebuilt from a seed and a config file.
5. **Maps before blocks.** Each layer is reviewed as a map or render before any blocks are written.

### A self-contained project

- This repository holds everything the project needs. Each input is copied in as plain data with a one-line note saying what it is.
- Sessions run with this repository alone attached. Instruction files in other repositories load themselves into a session the moment they are attached, and their rules belong to other projects.
- Earlier Vandir work is an archive. It is opened for one purpose: to supply a candidate when a tool comparison calls for one. A candidate from the archive is judged on the same test tile, by the same criteria, as every other.
- The vocabulary, structure and settings of this project come from this brief and from what is built under it.

### How choices are made

For every job with more than one plausible tool or method, candidates are built on the same test tile and compared in this order: realism in the game, then speed, then upkeep. The winner and the reason are written once in `DECISIONS.md`.

### Working rhythm

- Work runs in long autonomous pushes. Questions are batched and brought to Nick at milestones, with visuals.
- Everything is proven on one small tile before it is scaled up.
- Every local study is laid over the world shape, and its land compared with the land that exists there, before it is shown.
- Results are shown as maps and renders. Performance and storage are measured, never assumed.
- New geography, geology and lore are proposals until Nick confirms them, and are labelled as such.
- Explanations are in plain English, with real-world places named as analogues.

## Fixed inputs

Five things are given, and everything else is designed fresh.

| Input | What it is | How it is used |
| --- | --- | --- |
| World shape | A land mask of four landmasses and a few small southern islands, in `inputs/world_shape/` | The coastline outline and the arrangement of the landmasses. Detail along the coast is redrawn by the simulation |
| Old-town peninsula | New Vanton's built old town and fort, up to the city wall: about 1 km by 0.4 km, pointing west | Copied in block for block from the live server world. See the New Vanton section |
| Tree references | Nick's existing tree models | Visual reference for species and style. Every tree in the new world is built new |
| Lore pins | New Vanton; Rivsloekr; the wind at New Vanton; the fault-controlled strait | Places and facts the geography must honour, listed below |
| Hardware | Nick's PC and server | The limits every performance test is measured against |

### Lore pins

- **New Vanton** is a harbour city on the west coast of the western landmass, with a large peninsula, a protected harbour, a major inlet and a river.
- **Rivsloekr** is a dense town in an upper river valley, sheltered on the far side of New Vanton's mountain range. The range and a suitable valley must exist.
- **The wind at New Vanton** blows from the north-west.
- **The strait** between the northern and western landmasses follows a fault line.

### Hardware and software

- PC: PowerSpec G532. Ryzen 5 7500X3D, RX 9070 XT, 16 GB DDR5-6000, 1 TB NVMe SSD, plus a 1 TB SanDisk portable SSD, Windows 11. Client on Fabric with Distant Horizons, Axiom and shaders. On 18 December 2026 the live world (top y 703) ran at about 40 fps with Distant Horizons on maximum settings and shaders.
- Server: Paper on Bloom.host, Minecraft 26.3.
- View distance in use: about 16 km with Distant Horizons.
- Terrain tools on hand: Gaea Community, World Machine, WorldPainter.

## Decisions

Nick settled these on 15 December 2026.

| Topic | Decision |
| --- | --- |
| Version | Minecraft 26.3, matching the live server and the peninsula's blocks |
| Blocks | Vanilla blocks only |
| Colour | A datapack sets grass, leaf and water colour per climate |
| Scale | 1 block = 1 metre for all landforms, with one uniform enlargement of every landmass |
| Land budget | About 70,000 x 70,000 blocks of land in total, roughly 4,900 km2 |
| Seas | Open water is generated, not stored. Some straits stay tight and others open into real seas |
| Sea level | Vanilla sea level |
| Relief | The tallest world the PC runs smoothly, tested up to about 2,000 blocks of relief |
| Shape | The four landmasses keep their outlines and arrangement. The one agreed change is at New Vanton, where the map gains sheltering islands and one channel |
| Latitudes | Placed for the widest believable range of climates |
| New Vanton | The old-town peninsula is kept exactly. The harbour is simulated inside the world shape as a mix of New York and Boston: moraine islands offshore for shelter, a tidal strait through to the inner sea, and a bay of drumlin islands. The city later regrows outward from the wall |
| Settlement | Pure wilderness everywhere else |
| Underground | Visible geology only: rock layers, sea caves, sinkholes, gorges |
| Season | Each climate shown in its most characteristic state, with gradual change between neighbours |
| Trees | Rebuilt as bespoke models to a new standard. Fences as branches and grasses as leaves are welcome |
| Real elevation data | Used where a side-by-side test shows it beats simulation, sharpened to block resolution |
| Paid tools | Allowed when a side-by-side test picks them |
| Sharing | Screenshots and video. The world file stays private |
| Repository | `isononic-arch/vandirII` |

## Planet and layout

The layout below is a proposal from the first layout study, awaiting Nick's confirmation. The study's maps and script are in `studies/layout/`.

Each landmass is about 2.6 times larger across than its outline in the shape mask. Land totals about 4,900 km2 and spans 192 km east to west and 169 km north to south.

### Landmasses

Names are working labels until Nick supplies the canon names.

| Landmass | Size | Area | Latitude | Proposed character | Real-world analogues |
| --- | --- | --- | --- | --- | --- |
| North | 41 x 49 km | 980 km2 | 50 to 61 N | Hard old rock, heavily glaciated. Fjords on the west, an alpine spine with lasting snow, moor and boreal forest in the lee | Western Norway, south-east Alaska, the Faroes |
| West | 33 x 32 km | 460 km2 | 44 to 52 N | New Vanton at about 49 N. Folded ranges, rainforest and mixed forest to windward, sheltered valleys behind the range | Vancouver Island and Puget Sound, Chiloe and the Chilean lakes, Brittany |
| East | 63 x 59 km | 2,260 km2 | 37 to 51 N | A western mountain chain with wet slopes, swamp-forest lowlands at its foot, a wide dry basin behind it, a dry-summer south coast | The Colchis lowland of Georgia, eastern Washington, the Spanish Meseta |
| South-west | 45 x 43 km | 1,090 km2 | 33 to 43 N | A volcanic shield cut by radial ravines. Cloud forest on the wet north-west, dunes and scrub on the dry south-east | Madeira, the Azores, Gran Canaria |
| Island arc and atolls | Small | About 100 km2 plus atolls | 22 to 32 N | Old, worn volcanic islands that grade into ring-shaped coral atolls further along the chain | The Hawaii to Midway chain, Bermuda |

These are small lands, so their rivers are small. Even on East, the largest catchment feeds a river tens of metres wide. Deltas and swamp forest are sized to that, or stand on tidal water.

### Seas

Three classes of crossing are used on purpose. A strait keeps the far shore in plain view. A channel puts it on the horizon. A sea is wide enough that a boat in the middle sees no land at a 16 km view distance.

| Crossing | Width | Class | By boat at 8 blocks a second |
| --- | --- | --- | --- |
| North to West | 4 km | Strait, on the fault line | 9 minutes |
| South-west to the island arc | 9 km | Channel | 20 minutes |
| West to South-west | 12 km | Channel | 25 minutes |
| North to East | 29 km | Sea | 60 minutes |
| West to East, the inner sea | 36 km | Sea | 76 minutes |
| East to the island arc | 44 km | Sea | 91 minutes |
| South-west to East | 52 km | Sea | 109 minutes |

### Latitude, wind and ice

- The northernmost land sits at 61 N and the southernmost atoll at 22 N. One degree of latitude is about 4.3 km of world.
- Latitude sets climate by position on this map. It is a property of the design, since a 169 km world cannot physically span 39 degrees.
- North of about 37 N the wind is westerly, from the north-west. South of about 29 N it is the trade wind, from the east-north-east. The belt between is calmer and drier.
- A warm ocean drift reaches the northern landmasses from the south-west and keeps their west coasts mild and wet.
- In the ice age, ice covered the North landmass and reached sea level as far south as New Vanton. Real coasts show the same reach: Puget Sound at 47 N and Chiloe at 42 S. Higher ranges further south held valley glaciers.

## World structure

The world is sparse: tiles that hold land or coastal shelf are written to disk, and every other chunk comes from a water-only generator. Storage follows land area, while the world spans about 200 km.

### Land tiles

- Tiles align to Minecraft region files, 512 x 512 blocks.
- A tile is written when it holds land or sea floor shallower than the generator's floor.
- More land can be added later by writing more tiles.

### Water generator

- Unwritten chunks are flat generated ocean: bedrock, stone, a sand and gravel floor, then water to vanilla sea level, with no structures.
- One deep-floor level is chosen for the whole world. Every written tile slopes its shelf down to that level before its edge, so the join is invisible.
- The generator is set up either as a flat world preset or as a datapack that replaces the overworld generator. Both are tested with the height datapack on a 26.3 Paper server.

### World height

- The world floor is y -64 (settled by Nick on 18 December 2026, to keep the world file small). The old-town peninsula needs y -64 to exist. Seas and fjords are at most 127 blocks deep; anything deeper lives in lore. The deep sea floor keeps some relief: depths are squeezed into that room, not cut off flat.
- The top is y 2031, the tallest world Minecraft allows (settled by Nick on 18 December 2026; the map's highest summit is y 1922). The height test in the milestones must still prove the PC runs it smoothly. The live server world runs from y -64 to y 703, so the peninsula copies in uncut.

### Resolution levels

Every layer is computed at three resolutions, each steering the next.

| Level | Resolution | Covers | Holds |
| --- | --- | --- | --- |
| L0 planet | 1 pixel = 64 m | The whole world, about 3,400 x 3,000 pixels | Plates, climate, major drainage |
| L1 region | 1 pixel = 8 m | One landmass at a time, up to about 8,000 pixels across | Erosion, ice, rivers, vegetation zones |
| L2 tile | 1 pixel = 1 block | 512-pixel tiles with overlap margins | Final terrain, rock layers, tree placement |

All rasters share one grid with a single origin, checked by an automated test. Seeds are fixed per tile, so any tile re-renders alone and still matches its neighbours.

### Distant Horizons

Distant-view data for land is generated on the server and copied to the client. Open ocean is tested two ways: distant-view data built from the generated ocean chunks, or a fixed sea-level fill.

## Simulation

The simulation models causes in the order nature applies them, so each stage's output feeds the next. Every stage writes rasters on the shared grid plus a preview image.

1. **Constraints.** Turn the world shape into a coastline band the simulation must stay within, place the landmasses per the layout, mark the fixed footprint of the old-town peninsula, and mark the New Vanton harbour window, where the agreed islands and channel are added.
2. **Plates and rock.** Lay out plate boundaries, faults, mountain belts with ages, volcanic centres and sedimentary basins.
   - Young belts are high and sharp. Old belts are low and rounded.
   - Outputs: uplift rate, rock type, rock hardness, and the tilt of rock layers.
   - The fault through the northern strait and the hotspot track behind the island arc are placed here.
3. **River erosion.** Rivers cut down, slopes relax and sediment settles, first at L0 and then at L1.
   - Hard rock stands as ridges and cliffs. Soft rock becomes valleys and plains.
   - Rainfall comes from the climate stage, so erosion and climate run twice in a loop.
4. **Ice age.** Set the old ice limit by latitude and altitude, then reshape everything inside it.
   - Inside: U-shaped valleys, cirques (armchair hollows), knife ridges, deep lakes, fjords, moraines (ridges of dumped debris), drumlin fields, outwash plains.
   - Everywhere: the sea stood lower during the ice age and rose after it, drowning river mouths into long inlets.
5. **Climate.** Compute temperature from latitude and altitude, then rainfall from the wind belts, ocean currents, mountain uplift and distance from the sea.
   - Outputs: temperature, rainfall, seasonality, snowline, and a climate class.
   - Wet windward coasts and dry lee sides emerge from the model.
6. **Water.** Route runoff over the final terrain to get flow everywhere.
   - Rivers take their width and depth from flow, and no river is wider than its catchment can feed. Wider water is tidal: a strait, an estuary, or a trough dug by ice. Lakes get outlets. Deltas form where rivers meet still water.
   - Wetlands appear where the ground is flat and stays saturated.
7. **Soil and surface.** Derive soil depth from slope and shape, then place scree, bare rock, river deposits, peat, sand and clay.
   - Coasts become cliffs or beaches according to rock hardness and wave exposure.
8. **Vegetation zones.** Score each plant community by climate, altitude, soil and water as continuous fields.
   - Neighbouring communities blend across wide bands, so transitions are gradients.
   - Slope direction, treelines and river corridors all shift the mix.
   - Each climate is shown in its most characteristic season, drifting gradually with latitude.
9. **Coasts and reefs.** Build barrier islands, spits, tidal flats and mangroves from wave exposure and sediment supply.
   - Atolls form where old volcanic islands sank while coral kept growing, in warm water only.
10. **Rock layers.** Fill the column under every block from rock type and tilt, so cliffs, gorges and sea caves show consistent strata in vanilla stone.
11. **Snow and ice.** Place lasting snow and glaciers from the climate rasters, shaped by wind, shade and slope.
12. **Colour.** Write the per-climate grass, leaf and water colours into the datapack.

## Real elevation data

Real elevation data supplies stamps for landforms that simulation renders poorly, and each stamp is sharpened and blended until it is unrecognisable as its source. The world file stays private, so data licensed for personal use is acceptable.

### Where it is expected to win

- Fjord coasts, cirques and knife-ridge alpine ground
- Drumlin fields and glacial lake country
- Limestone country, badlands and dune fields
- Volcanic islands and atolls, with sea-floor depths
- Deltas and barrier coasts

River-carved hills are expected to stay simulated. The archetype milestone tests both on the same tile and records the winner per landform.

### Candidate sources

Confirm coverage, resolution and licence for each before use.

| Source | Nominal resolution | Use |
| --- | --- | --- |
| Copernicus GLO-30 or SRTM | About 30 m, near-global | Overall shape only |
| USGS 3DEP lidar | About 1 m, United States | Stamps at block resolution |
| National lidar programmes (Norway, Switzerland, England and others) | 0.5 to 2 m | Fjords, alpine ground, glacial lowlands |
| GEBCO and regional sea-floor surveys | Coarse | Atoll and shelf shapes |

Use bare-earth models, which exclude trees and buildings. Keep everything in 16-bit or floating point.

### Sharpening and blending

1. Resample the stamp to 1 pixel per block.
2. Warp it to fit the regional simulation: same drainage direction, same height range, same coastline.
3. Add fine detail with an erosion pass driven by the rock and rainfall of the place it lands.
4. Feather the edges and run one unifying erosion pass across the seam.
5. Recompute water routing so rivers on the stamp join the rivers around it.

Stamps are rotated, mirrored and cropped, and the same stamp never appears twice within sight of itself.

### Access

Cloud sessions start with limited network access. Elevation hosts may need adding to the environment's allowed domains, with download on the PC as the fallback.

## New Vanton

New Vanton's old-town peninsula is carried into the new world exactly as built, and a harbour is simulated around it inside the world shape. Nick's picture is Manhattan first, with the city later spreading past the wall and across the water. The city sits about 10 km south of the fault strait, the main passage from the ocean to the inner sea.

### The peninsula inlay

- The inlay is the old town and fort, from the western tip to the city wall: about 1 km long and 0.4 km wide.
- Its blocks are copied from the live server world, with every build intact.
- The copy moves sideways by whole chunks only. It keeps its height and its orientation, with the fort at the western tip.
- The exact boundary is the wall line, traced from the live world at the first PC milestone.
- New terrain meets the inlay in a blend band that lies wholly outside it. The inlay's shoreline, quays and sea floor stay as built.

### The site in the world shape

These figures are measured from the layout study and from `studies/harbour/fit_check.py`.

- New Vanton sits on the west coast of the West landmass, at the base of a horn of land that points north.
- The horn is about 9 km long and 2.5 to 3.5 km wide. Its tip faces the North landmass across the fault strait.
- At the city the land is 6 to 7 km wide, with the inner sea behind it. The bulk of the landmass lies to the south-east.
- West of the old town the world shape is open ocean.
- The whole West landmass is 463 km2, so no river here drains more than a few hundred square kilometres.

### The harbour: decision and requirements

The harbour is rebuilt by simulation inside the world shape, as a mix of New York and Boston. Nick chose this on 15 December 2026. The rebuild runs in M0 and is shown to Nick before M1.

1. **Mainland outline.** The mainland stays inside the world shape's coastline band. New land appears only as islands and spits offshore.
2. **Shelter from the west.** A chain of moraine islands lies a few kilometres offshore, where the ice stopped on ground the sea has since drowned. Long Island and Staten Island shelter New York in the same way. A gap between two islands is the narrows, with an outer bay and spits beyond.
3. **The wide water behind the city.** A tidal strait, cut by ice along a belt of weak rock, runs through the 6 to 7 km of land to the inner sea. It plays the part of New York's East River. **Withdrawn by Nick on 18 December 2026: no strait. The harbour stays as redrawn that day; see `DECISIONS.md`.**
4. **The river.** The true river is small and comes from the south-east. Its width follows from the catchment the landmass can supply.
5. **The city's ground.** The old town stands on the tip of a hard ridge, with natural land at the wall and room for the city to grow behind it.
6. **The bay.** Weak rock planed by ice holds drumlin islands, sand bars, salt marsh, a cliffed shore, ponds and lagoons, as in the free-standing study below.
7. **Size.** Targets from the free-standing study: water about 2 km wide beside the city, and a narrows 1 to 1.6 km wide.

Two consequences followed from the strait (withdrawn with it):

- It is a second passage between the ocean and the inner sea, about 10 km south of the fault strait.
- The horn north of it becomes an island.

Every harbour run reports four checks:

- **Shelter:** the arc open to the ocean at the fort tip and at each quay, the fetch, and the wave height in a 20 m/s gale. The free-standing study reached 3 degrees and 0.95 m.
- **Shorelines:** no stretch of 600 m stays within 6 m of a straight line.
- **Fit:** the land added outside the world shape, in km2, and proof that it is islands and spits only.
- **Water:** every river's width follows from its catchment. Wider water is a strait or a trough dug by ice.

### The free-standing study

A first study simulated a harbour's history on a free-standing piece of coast, at 20 m per cell over 22.5 km by 23 km. The code, maps and measurements are in `studies/harbour/`. The target is a mix of New York and Boston: a wide tidal river, a ridge city, a gap through a moraine, and a bay of drowned drumlin islands.

**Its method and its features carry over to the rebuild. Its geography does not: it needs twice the land the world shape has here, as the fit check below shows.**

Seven processes run in nature's order:

1. Rivers cut valleys into tilted bedrock while the sea stands low. A hard ridge, a hard sill (a sheet of hard rock), two weak belts and a lowland of weak rock steer them.
2. A glacier turns the main valley into a wide U-shaped trough and planes the weak-rock lowland down to just below today's sea level. It leaves drumlins (streamlined hills of glacial debris), and stops about 4 km short of today's coast, where it builds an end moraine and an outwash plain.
3. Meltwater streams cut shallow valleys across the outwash plain. Buried ice blocks melt and leave kettles (pits).
4. Meltwater ponds behind the moraine, spills at its lowest point and cuts a gap.
5. The sea rises. The trough becomes a tidal river, the lowland becomes a bay, and its drumlins become islands.
6. Waves build a spit across the outer bay, beaches across the small valley mouths, and sand bars from island to island.
7. Mud settles, salt marsh grows on sheltered shallows, and fresh water fills hollows that have no outlet.

The old town is then set in at the tip of the hard ridge.

| Feature | Simulated result |
| --- | --- |
| Main river | A drowned glacial trough 2.0 km wide at 2 km east of the wall |
| Southern strait | A second drowned valley, 1.3 km wide beside the city where it crosses weak rock, narrower farther east |
| Bedrock ridge | The city's ground past the wall: 0.8 km wide at 500 m from the wall, 1.5 km at 2 km, 2.4 km at 3 km |
| Hard sill | A line of cliffs along the river's north bank |
| North arm | A drowned side valley behind the sill, with marsh |
| Upper bay | About 21 km2, with 6 drumlin islands of up to 37 hectares and more drumlins joined to the shore as headlands |
| The narrows | A gap 1.6 km wide, cut through the moraine |
| End moraine | A winding line of hills up to about 85 m high, 3 to 4 km west of the old town |
| Outer bay | About 19 km2, behind a hooked spit 3.6 km long with an inlet 1.0 km wide |
| Outer coast | Lobes of outwash plain, with lagoons behind barrier beaches |
| Salt marsh | About 3.2 km2 |
| Ponds and lakes | 42, covering about 6 km2. The largest are held behind the moraine |
| Ground under the old town | The ridge reaches the wall on its own. Under the old town itself, 66% is natural land and the rest is shoal |

### Likeness to New York and Boston

- [The Narrows](https://en.wikipedia.org/wiki/The_Narrows) formed after a moraine was laid down, when ponded water broke through it. The simulated narrows form the same way, and at 1.6 km they match New York's width.
- The old town on the tip of a rock ridge, between a wide river and a strait, is Manhattan. The cliffs on the far bank and the marshy arm behind them follow the same pattern as the west bank of New York's river.
- The outer bay behind its spit plays the lower bay behind [Sandy Hook](https://en.wikipedia.org/wiki/Sandy_Hook). The simulated spit is 3.6 km long against Sandy Hook's 9.7 km.
- The upper bay is Boston's part: a lowland of weak rock, planed by ice, whose drumlins now stand in the water as islands, some tied together by sand bars.
- The compass is turned. Here the ocean lies west and the ice came from the east.

### Shelter check

Fetch is the distance of open water the wind can blow across before it reaches a point. Longer fetch means bigger waves.

| Measure | Result |
| --- | --- |
| Arc open to the ocean at the fort tip and at each quay, checked degree by degree | 3 degrees each: one sightline through the narrows and the inlet |
| Fetch from the north-west at the fort tip | 2.5 km |
| Longest fetch from any direction at the fort tip | 8.7 km, up the main river |
| Estimated wave height at the fort in a 20 m/s gale | About 0.95 m at worst, from up-river; 0.5 m from the north-west |

Wave heights use the standard fetch-limited estimate and are a first check. An automated check of every shoreline finds no stretch of 600 m that stays within 6 m of a straight line.

### Fit check against the world shape

The study was built as a free-standing piece of coast. Laid over the layout study with the old town at New Vanton's site, it does not fit. The overlay is `harbour_fit_check.png`.

| Measure | Value |
| --- | --- |
| Land in the harbour study | 389 km2 |
| Land in the world shape, same window | 187 km2 |
| Study land that is sea in the world shape | 232 km2 |
| Width of land at the old town's latitude in the world shape | About 7 km, then the inner sea |
| Whole western landmass | 463 km2 |

- Everything west of the old town in the study (bay, moraine, outwash plain) is open ocean in the world shape.
- The study's river runs 11 km east through uplands. The world shape has about 7 km of land there.
- The study fed its main river from 900 km2 of land, which is more than the whole landmass. The wide water is honest only as a trough dug by ice and filled by the tide, or as a strait.

Nick's decision is to keep the world shape and rebuild the harbour inside it, to the requirements above.

Two alternatives were set aside: growing the West landmass by about 230 km2 to hold this study, and shrinking the harbour to fit with no strait.

### What is simulated and what is placed by rule

- **Simulated from a physical law:** river incision, lakes, the cutting of the gap through the moraine, the meltwater valleys, and which hollows hold ponds.
- **Shaped by rule from the simulated valleys:** the trough's width and depth, the planing of the weak-rock lowland, where drumlins and kettles sit, the moraine's line and height, the outwash plain, mud and marsh.
- **Drawn by rule:** the spit, the barrier beaches and the sand bars between islands.
- **Chosen by hand:** the hard ridge and sill, the weak belts and the lowland, placed so the valleys meet at the old town.
- **Left out:** sediment carried by rivers, deltas, and tides.

### Rivsloekr

The layout study marks two candidate valleys for Rivsloekr on the lee side of the range, about 13 km east-south-east and 21 km south-east of New Vanton. Both should be high, sheltered and drier than the coast. M3 shows whether either holds a river large enough for a dense valley town.

## Trees and ground cover

Every tree is a bespoke model of a real species at its real size, placed by the conditions that species needs. Nick's existing tree models are reference for species and style.

### The standard for a tree

- It represents a named species from the region's real-world analogue, at true height. A mature beech or spruce is 30 to 40 blocks tall.
- Each species has at least three ages (young, mature, veteran) and four variants of each.
- Trunks and limbs are logs and wood. Fine branches may be fences and walls, and grasses may stand in for foliage, in Nick's established style.
- Leaves and logs are chosen for colour and texture, whatever the block is called.
- All placed leaves are set persistent, so they never decay.

### Building the library

1. List the species each region needs, from its analogues.
2. Build one hand-made reference tree per species to set the look.
3. Compare ways to produce the variants: procedural growth models tuned to the reference, or hand-building. Pick per species by result.
4. Review every model in the game, in a forest, at walking distance and at a distance.

A forest also needs understorey, shrubs, deadwood, fallen trunks, stumps, and wind-bent forms on exposed coasts.

### Placement

- Species come from conditions: temperature, moisture, soil depth, altitude, slope direction and distance to water.
- Density follows moisture and soil depth, with natural clumps and gaps.
- Forest edges thin out gradually. Treelines break into stunted, scattered trees before bare ground.
- Rivers in dry country carry a ribbon of trees. Steep slopes and thin soil carry few.
- Grasses, ferns, flowers, moss and leaf litter follow the vegetation zone and the shade above them.

## Tools, environments and repository

No tool is assumed. Each job below is settled by a side-by-side test on the same tile, judged on realism in the game, then speed, then upkeep.

| Job | Candidates to compare |
| --- | --- |
| Regional erosion and water routing | Purpose-written code; open libraries such as landlab or fastscape |
| Tile-level terrain detail | Gaea; World Machine; purpose-written erosion |
| Real-data stamps against simulation | Per landform, on the archetype tiles |
| Writing blocks to region files | A new writer; an existing library; WorldPainter scripting; the archive's writer |
| Tree variants | Procedural growth models; hand-building |
| Ocean generation | Flat world preset; datapack generator |

### Where work runs

| Environment | Used for |
| --- | --- |
| Cloud Claude Code session | Planet and regional simulation, studies, previews, research, anything in pure code |
| Nick's Windows PC | Gaea and World Machine, large rasters, block writing, a local test server, review in the game |
| Bloom.host server | The finished world and its distant-view data |

Git is the bridge between cloud and PC. A cloud session pushes its branch, and `claude --teleport` on the PC continues it from a checkout of this repository with a clean working tree. A plain `git pull` and a fresh session that reads this brief works as well. Once local, `/remote-control` lets Nick steer from his phone.

### Repository layout

```
BRIEF.md            this brief
CLAUDE.md           ten lines: read BRIEF.md, work only in this repository
DECISIONS.md        every locked choice, with its reason
inputs/             fixed inputs, each with a one-line note
studies/            layout study and later design studies
sim/                planet and regional simulation
render/             tile detail and block writing
trees/              species list, generators, models
tests/              grid check, drop test, small fixtures
config/             every tunable value
```

Large rasters, tree models and world files stay out of git. A manifest records where they live. Commit often and push at every milestone.

## Milestones

The project runs in eight milestones, and nothing is rendered at full scale until one complete slice of the world passes the drop test. Each milestone ends with visuals for Nick.

| Milestone | Work | What Nick sees | Runs on |
| --- | --- | --- | --- |
| M0 Foundations | Repository skeleton, inputs copied in, grid and config, layout study refined with Nick's changes, harbour study rebuilt inside the world shape | Final layout map, and the rebuilt harbour with its four checks | Cloud |
| M1 Height and plumbing test | One mountain-to-coast tile at several world heights and floor depths. Ocean generator and its join. A rehearsal copy of the peninsula into a test world. Frame rate, storage and render time measured | A walkable test world and a table of measurements | PC |
| M2 Planet pass | Plates, rock, and the erosion and climate loop at L0 | Maps of height, rock, rainfall, climate and major rivers | Cloud |
| M3 Regional pass | Ice age, water and vegetation zones at L1, West landmass first | Regional maps and a rendered preview | Cloud, then PC |
| M4 Archetype tiles | One hand-tuned tile for each hero landscape: fjord and alpine north, tropical island and atoll, swamp forest and delta, dry basin. Tool comparisons settle here | Four tiles to walk, and the tool decisions | PC |
| M5 New Vanton slice | The harbour region at final quality around the peninsula inlay, with rock layers, trees, ocean join and distant-view data | The drop test, run on the slice | PC |
| M6 Tree library | Species lists and models for every region | Forest samples per region | PC |
| M7 Full render | Landmass by landmass, each drop-tested, then deployed | The finished world | PC, then server |

M2 starts in the cloud alongside M1. The archetype tiles of M4 set the quality bar, and the pipeline must match them procedurally before M7 begins.

## Open items and risks

Six items wait on Nick, and ten technical risks are untested. Each names where it is settled.

### Waiting on Nick

- Confirm or change the layout: sizes, sea widths, latitudes and the character of each landmass.
- Confirm the rebuilt harbour once M0 shows it inside the world shape, including the second passage to the inner sea.
- Choose between the two candidate valleys for Rivsloekr, once M3 shows them in relief.
- Supply canon names for the landmasses, seas and strait.
- Name the real places each region should feel like, starting from the analogues in the layout table.
- Say whether the sea crossings are right or should be shorter: 76 minutes by boat across the inner sea, and 109 minutes on the longest.

### Technical risks

| Risk | Why it matters | Settled in |
| --- | --- | --- |
| A sheltered harbour that fits inside the world shape | The free-standing study needed twice the land that exists there, so the rebuild may still press on the outline | M0 |
| Storage and render time for 4.9 billion columns in a tall world | Could make the full render impractical | M1 |
| Frame rate in a very tall world at long view distances | Sets the world height | M1 |
| Ocean generator working with the height datapack on 26.3, with an invisible join | The sparse world depends on it | M1 |
| Copying the peninsula between worlds without damage to builds | The inlay depends on it | M1 |
| Tool support for 26.3 in whichever block writer is chosen | Could narrow the candidates | M1 |
| Ice-age landforms from simulation | The least mature stage; may lean on real data | M3, M4 |
| Real-data coverage, licences and download access | Limits which stamps exist | M4 |
| Fragile vanilla blocks, such as coral, surviving once chunks load | Reefs could die in the game | M4 |
| The colour datapack holding up across Minecraft updates | Upkeep cost | M5 |

All sizes, distances and latitudes in this brief come from the layout study's script and change when it is re-run.

## First session

The first Claude Code session delivers M0 and prepares M1.

1. Read this brief end to end. It is the only document needed to start.
2. Set up the repository layout, the shared grid with its test, and the config file.
3. Re-run the layout study from `studies/layout/` and apply any changes Nick has given.
4. Rebuild the harbour study inside the world shape, to the requirements in the New Vanton section, and run its four checks.
5. Bring Nick the batched questions from the open items, with the layout map and the rebuilt harbour beside them.
6. Write the plan for M1 as a short checklist Nick can follow on the PC, since that milestone needs his machine.

## Sources

- [Use Claude Code in the cloud](https://code.claude.com/docs/en/claude-code-on-the-web), for cloud sessions and teleport
- [Higher Heights datapack](https://modrinth.com/datapack/higher-heights-datapack), for world height limits
- [The Narrows](https://en.wikipedia.org/wiki/The_Narrows), [Sandy Hook](https://en.wikipedia.org/wiki/Sandy_Hook), [Dungeness Spit](https://science.nasa.gov/earth/earth-observatory/dungeness-spit-149674), [Halifax Harbour](https://en.wikipedia.org/wiki/Halifax_Harbour), [Boston Neck](https://en.wikipedia.org/wiki/Boston_Neck), [Shawmut Peninsula](https://en.wikipedia.org/wiki/Shawmut_Peninsula) and [Boston Harbor Islands research](https://www.nps.gov/boha/learn/management/research-abstracts-fitzgerald.htm), for the harbour's real counterparts
