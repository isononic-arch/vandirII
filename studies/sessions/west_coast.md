# Task brief

West's coast at 8 m (iteration 3 of ITERATION_PLAN.md; checklist section 2 "Coasts"). Branch claude/m3-west-coast.

Tiles: West's harbour tile first (`python3 -m sim.region west harbour NAME`, about 100 minutes and 7 GB), then the open west shore (`python3 -m sim.region west range_coast NAME`, about 46 minutes). See HANDOFF.md for the exact commands and final settings.

Build, on top of the 8 m ground:
- Wave exposure for every shore cell from fetch and the map's winds (the chain with tides makes the tide map; look in sim/ for what exists on wave exposure before writing your own).
- Cliffs by rock and exposure: height, a wave-cut platform at the foot, stacks and coves where the rock allows. Sheltered shores stay low.
- Beaches: width and material by exposure, sediment supply and rock; pocket beaches between headlands; a storm berm.
- Spits, bars and tombolos where drift runs out of shore to follow (Nick allows new spits, bars and islets of up to 2 km2 each, New Vanton's harbour included, where nature would put them).
- Tidal flats and salt marsh from the tide (about 3.5 m at New Vanton, about 2 m in the inner sea): flats between low and mean tide, marsh from mean high water up, tidal creeks.
- Shallow sea floor near shore that fits the shore above it.
- Outputs the block writer (render/tile.py) can use: a shore class raster and the changed ground.
The harbour must stay as measured: narrows 0.7 to 0.8 km, basin 16 to 17 km2, West's mainland in one piece.
Real yardsticks (pick several, add your own): Oregon's coast (Cape Perpetua, Cannon Beach), Vancouver Island's outer coast (Long Beach, Pacific Rim), Olympic coast; flats and marsh against the Bay of Fundy's smaller arms, the Wash and Willapa Bay scaled to our tide; spits against Dungeness and Sidney Spit. Passes when: cliff heights and beach widths by exposure, and flat and marsh widths by tide and slope, fall inside the real ranges.
