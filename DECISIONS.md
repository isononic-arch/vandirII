# Decisions

Every locked choice, with its reason, written once. `BRIEF.md` is the source of truth; this file records what is decided under it.

## Settled by Nick, 15 December 2026

The table under "Decisions" in `BRIEF.md`. It is not repeated here, so the two cannot drift apart.

## Settled by Nick, 17 December 2026

These overtake parts of `BRIEF.md`. The brief sections they touch are listed below the table and still need rewriting there.

| Choice | What Nick said | What it changes |
| --- | --- | --- |
| The world shape is advice, not a mould | "Things can move as much as you need them to." Wanted: a big western coastal range, the same number of landmasses in generally similar places, a big range in the east and maybe more, and room for all the old biomes | Coastlines come out of the simulation. `inputs/world_shape/` is kept as a reference for where the landmasses sit, and is no longer read by any code |
| The test of success | "I want to feel like I'm looking at a real tectonics hydrology geology driven GIS image of a real world" | Every map is compared with real terrain, by eye and by `studies/planet/metrics.py` |
| Scale | The world carries the variety of Western Europe, compressed into about today's size at 1 block = 1 m | Each landmass is built from several distinct kinds of country. Mountains take a smaller share of the land and lowlands a larger one |
| New Vincentia | A small island in two pieces that looks like St Kitts and Nevis, off the west coast (corrected by Nick on 17 December: not in the inner sea, and small) | A volcanic pair about 20 km off West's ocean coast, about 12 km² in all. The world was extended 24 regions (12.3 km) west to give it open sea |
| Island arc | "Doesn't feel real", scattered at random | Redrawn on the layout of the real Lesser Antilles at about a quarter of their length: each island placed by hand in the real order, spacing and relative size |
| North and West | Must be separate landmasses | The strait between them is a sunk strike-slip corridor about 5 km wide |
| New Vanton's inlet | "The NV inlet is massive. NV is a city, and that inlet is the size of a small country at our scale" | The inlet (about 10 km long, up to 4 km wide and 500 m deep in the 17 December run) is to be shrunk to the size of a city harbour. Scheduled for the pass after fjords, lowlands and islands; the target size is still to be agreed with Nick |
| The southern chain | Much denser, and Caribbean in variety and type. Add sea and land for it | The world grows 72 regions (36.9 km) to the south. The chain becomes an island arc with high volcanic islands, an islet swarm, raised limestone islands on shallow banks and one lone coral island, in place of the brief's Hawaii-style chain |
| New Vanton | A west-coast harbour city with a peninsula, shelter, an inlet and a river. The New York and Boston feel is liked, and may be departed from | The harbour is derived from the regional result, not drawn to a recipe. The rule-drawn rebuild was rejected and is not in the repository |
| No straight lines | "I see a couple of straight lines completely" | Faults are drawn curved and broken into stepping segments, joints bend and break off, and every drawn shape passes through a warp. `tests/test_tectonics.py` and the metrics tool check it |
| Rivers | "i want realism in rivers no matter what. really big ones, small ones." "scaled rivers are scaled to the realistic size of a person. so think like - width and not length. length just follows the land." "top end can be ya around 300 thats fine." "They dont need to be largest rivers on earth, just generally large river mouths." "Size follows basin, no sweeping rules, realism to our scale that applies in game" | A river's cross-section is life-size to a person beside it; its length is whatever the squeezed land gives. Creeks stay 2 to 3 m wide; the largest basins end in mouths of up to about 300 m. Width follows basin size on every landmass, with no special cases. The erosion model sees a flow that is boosted downstream, so valleys, floodplains and deltas are carved to fit. This overtakes the brief's "small lands, small rivers" |
| Land area | "Keep 6,800 for now" | About 6,800 km2 is the working land figure. The cap is set by the storage and render-time test on Nick's PC, not by the brief's 4,900 km2 |
| Island chain, again | "it is literally the caribbean. why arent we taking more insight and interest from other sources? we're not being creative." "Atolls, yes, as part of a revamp of just more interest in general" | The chain is to be redesigned: Caribbean in kind but with its own shape, drawing on other island regions, with atolls. A real place named as an analogue is a guide to the kind of country, not a template to trace. Waits for Nick's ruling on the wider layout sketch |
| Work from real sources | "Reference real sources and deep research to improve your worldgen" | `studies/research/` holds the cited reviews. `studies/reference/` fetches real elevation data to compare against |

Brief sections now out of date: the decisions table rows for Shape and New Vanton; the landmass table (sizes, the island arc's character, and New Vincentia is missing); the seas table; the latitude range (the south edge is now near 14 N); pipeline step 1 (the coastline band); the New Vanton section's harbour recipe and fit checks; the world raster size; the rule that no river is wider than its catchment can feed and that the largest river is tens of metres wide; the land budget of 4,900 km2.

## Settled by Nick, 18 December 2026

Rulings from the layout review and this session. The pieces themselves stay proposals until each is proved at a finer level.

| Topic | Nick's words | What it means |
|---|---|---|
| Rivers, again | "Rivers true to their basins except maybe a few exceptions?" | The downstream flow boost is off for every river but the few great ones (next row). A river is as wide as its own basin's flow makes it: the biggest are 20 to 35 m, like the Dart in Devon or the Aulne in Brittany. Large mouths are to come from drowned lower valleys (estuaries), not from wide rivers. This overtakes the 17 December row's 300 m top end and its boost. Which rivers, if any, are the exceptions is still open |
| The exceptions | "The ones that would most likely be the biggest rivers." | Only basins whose natural flow at the mouth passes 3.5 m3/s get any boost, and those above 7 m3/s get all of it (`run.river_boost.great_from_m3s`, `great_full_m3s`). Inside such a basin flow above 1 m3/s is multiplied by flow ^ 1.1. On East that makes two great rivers, about 76 m and 56 m wide at the mouth (between the Dart and the Tay at Perth); every other river keeps the width its basin gives it. The thresholds and the size are a proposal |
| The south: a double ring | Approved the layout branch whole: "No changes" | The old island arc, a copy of the Lesser Antilles, is replaced. An inner hooked ring of volcanoes off East's southern peninsula (the Kostati chain, with one big island); an outer ring of long non-volcanic islands tied by barrier reef; an atoll trail in the open south-east ocean that fades northward. The real pattern is the Banda arc. Written by the builders in `studies/layout/double_ring/` |
| South | Ruled out a South that rivals the main lands | South is one big island of about 750 km2 on the outer ring, with a hot swamp and mangrove shore |
| East's gulf | Kept | East keeps the rift gulf drawn by `studies/layout/outer_shapes/build.py`; its trunk river ends at the gulf's head |
| The collage rule | Real places are inspiration to mix and match; nothing should read as "walmart brand hispaniola" | No land or island copies one real place. Each is a mix of several, named in its notes |
| Middle islands | "but still big enough to (at the scaled up real world level) hold small cultures" | Two small islands in the inner sea, much smaller than first drawn |
| New Vanton harbour | "roughly that size i guess"; "boston/new york, halifax, vancouver vibe" | City peninsula about 4 km2, main water beside the city 1.5 to 2 km, narrows about 1 km, whole harbour 8 to 10 km long (proposal by the layout session at Nick's word). It gets its real shape in the 20 m harbour rebuild; the strait to the inner sea is not there yet |
| Ocean frame | The frame can grow as far as needed | Open ocean is generated, not stored, so the map's edge may move outward for islands |
| Wording | "we should not call this a planet - it is instead a whole continent, or major landmass, or another term" | New text says the whole map, or the continent. Existing file and module names (`sim/planet.py`, `out/planet`) are not renamed |
| Land area, again | (follows from the approved layout) | The whole-map run at 128 m gives about 8,600 km2 of land. The 6,800 km2 working figure of 17 December is overtaken; the cap is still set by the storage and render-time test on Nick's PC |
| West-coast trench | Not yet ruled (proposal by the build session) | No trench is drawn down the west coast. The west is a sideways-slipping margin like California's, which is what the story at the top of `config/planet.yaml` says and what lets New Vincentia be a hotspot island there. The only trench is the southern one outside the outer ring |

## Proposals awaiting Nick

All of `config/planet.yaml`: the tectonic story, every province and its rock, the belts, the faults, the volcanoes, the island chains and the coral rules. The one-paragraph story is at the top of that file.

## Tool comparisons

None settled yet. The six jobs to compare are listed in `BRIEF.md` under "Tools, environments and repository". Each entry here will name the test tile, the candidates, the winner and the reason.

## Engineering conventions

| Date | Choice | Reason |
| --- | --- | --- |
| 16 Dec 2026 | Rasters are indexed `[row, col] = [z, x]`, with north at the top | Matches Minecraft's axes and the way a map is read, so no layer is ever flipped or transposed |
| 16 Dec 2026 | A pixel at scale `s` covers blocks `k*s` to `(k+1)*s`, counted from block 0. The world origin lies on region lines | One rule makes L0, L1, L2 and the region files nest exactly. `tests/test_grid.py` checks it |
| 16 Dec 2026 | Stage and tile seeds are SHA-256 hashes of the world seed, the stage name and the tile | Python's built-in hash differs between runs and machines. The cloud and the PC must produce the same tile |
| 16 Dec 2026 | Random fields that cross tile edges are keyed on world position, not on a tile seed | A tile's overlap margin must hold the same values as its neighbour's interior, or seams appear |

| 17 Dec 2026 | The planet pass (L0) is a landscape evolution model: uplift against river cutting, slope failure, sediment, waves and a sea-level cycle, run at 256 m, then 128 m, then 64 m | The brief's first pillar: causes before appearances. Coarse-to-fine lets rivers organise over millions of years cheaply and adds detail last |
| 17 Dec 2026 | The design is drawn as provinces, belts, faults and volcanoes in `config/planet.yaml`, painted once on a fixed 128 m raster and read through a warp | Every resolution sees the same world, the whole design is data, and no drawn line survives as a straight line |
| 17 Dec 2026 | Rock is a function of place and height, not a surface map | A river cutting down meets the layers in order, so scarps, mesas and gorges form where hard beds crop out |
| 17 Dec 2026 | Coral and carbonate banks are grown by rule after the erosion run (`sim/reef.py`) | Erosion only lowers land. Reefs build up to the sea surface, so they need their own step |
| 17 Dec 2026 | The erosion kernel is our own C (`sim/lem.c`). Its comparison against Landlab and fastscapelib is still owed | The brief asks for tool comparisons. Both libraries install from PyPI; neither has been run yet |
| 17 Dec 2026 | An ice-age step follows the sea-level cycle (`sim/ice.py`): ice grows where the ice-age snowline sits below the land, flows down valleys, deepens and widens them, and melts back. It runs north of 43 N only (proposal) | Rivers alone cannot make fjords, cirques or lake basins. Norway, Fiordland and Patagonia are river valleys that ice overdeepened |
| 17 Dec 2026 | East's foreland is firm molasse (sandstone over shale) on gently rising ground, and each coastal province states how much river sediment stays at its river mouths (`kept_share`) (proposal) | The earlier soft foreland wore down below sea level and drowned. Real forelands (the Po plain, the Swiss Mittelland) are built of sediment the mountains shed and stand a little above the sea |
| 17 Dec 2026 | Waves are stronger on the windward shore than in the lee (`run.lee_wave_share`) (proposal) | Windward coasts of real islands are cliffed and the sheltered side keeps shallows and beaches: Barbados' east coast against its west |
| 17 Dec 2026 | One region can be run alone at full detail (`python3 -m sim.planet full <region>`) for trials. Its results read about 4% higher than the whole-world run | A region takes 1 to 4 minutes; the whole world takes about 14. Settings are tuned on a region and confirmed on the whole world |
| 17 Dec 2026 | Life-size rivers are made by boosting river flow downstream inside the erosion kernel (`run.river_boost`): above a stream about 5 m wide, flow is multiplied by (flow / 0.5 m3/s) ^ 1.5. Bank erosion, floodplain and width see all of it, down-cutting a quarter (as an exponent), and in the last sea-level cycle the sand a river hands to the sea is boosted too (proposal) | Nick's ruling on rivers. The boost starts late and rises fast so that small streams stay small and only trunk rivers grow: the real pyramid of many small rivers and few big ones. Big rivers run on their own sand and cut rock slowly, so most of the boost is kept out of down-cutting; otherwise lowlands flatten and summits fall |
| 17 Dec 2026 | Rivers 25 m wide and more get their planform in a step after the erosion run (`sim/rivers.py`): smooth centrelines, meanders grown by a bend-migration model with cut-offs and oxbow lakes, braided reaches, estuary flare and delta branches. The centrelines with width and depth are saved as vectors and are the truth; the 64 m raster holds only their footprint (proposal) | The erosion kernel routes water cell to cell and cannot bend a river. A 200 m river is three cells wide at 64 m, so the finer levels must rebuild it from the vectors |
| 17 Dec 2026 | The river step only shapes channels inside valleys the erosion run already cut. Hard limits, tested: no cell lowered more than 2.5 channel depths, other cells changed by at most 2 m, nothing raised more than 3 m, land becomes sea only on channel cells already below +1 m. Channel depth is 0.3 x flow^0.4 (Leopold and Maddock 1953), about 6 m for the biggest river (proposal) | An earlier version dug trenches up to 138 m deep through East's hills and cut a lake's outlet sill 360 m down to its floor, drowning 31 km2 |
| 17 Dec 2026 | A river bends freely only where its valley floor is at least five channel widths wide; under two widths it keeps the valley's own path with a small swing. Lakes keep their own floor and water: no channel is painted across them. Settings: 1,000 years of bend migration, oxbows kept 300 years (proposal) | The bend model pulled valley-bound reaches taut, which gave the ruler-straight lower river, and 3,000 years over-looped the small rivers |
| 17 Dec 2026 | Switched off until they pass beside a real example at the same scale: braided reaches, deltas, tidal funnels and mud flats. The code and its tests stay (proposal) | Each was tried with a process model (Murray and Paola braids, a cellular delta, tidal-equilibrium funnels) and each still looked drawn on the real terrain |
| 17 Dec 2026 | Ice digs basins no steeper than the world's own scale allows: the supercooling limit is divided by the compression (`supercool: 0.35`) | Judged at real length, small tarns came out as pits up to 140 m deep |
| 17 Dec 2026 | In the erosion kernel a cell is a lake only if water stands above the ground straight after the rivers cut. Ground lowered afterwards by slope failure or bank erosion is not a lake: its debris joins the river's load and goes downstream | Failed rock was being put straight back on the slope it fell from and booked as loose sediment: East's high ground carried a median 178 m of it on 40 degree slopes, which showed as river and beach sediment on mountaintops on the rock map. With the fix summits come out about 10% lower (East about 185 m), so uplift needs retuning at the next whole run |

## Provisional, replaced when the layout study is re-run

| Value | Now | Why provisional |
| --- | --- | --- |
| World raster extent | 450 x 448 regions (230.4 km x 229.4 km). Block 0,0 is 96.3 km from the north edge | Rounded from the brief's "about 3,400 x 3,000 pixels" at L0, then extended south for the island chain and 24 regions west for New Vincentia on 17 Dec 2026. Final once the layout is confirmed |
| World seed | 20261215 | A placeholder. Any integer works; it is fixed once the first reviewed map depends on it |
