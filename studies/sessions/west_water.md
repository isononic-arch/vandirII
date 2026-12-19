# Task brief

West's water at 8 m (iteration 2 of ITERATION_PLAN.md; module E in the interest plan). Branch claude/m3-west-water.

Tile: West's harbour tile (`python3 -m sim.region west harbour NAME`, about 100 minutes and 7 GB with the third cut; see HANDOFF.md for the exact commands and the final settings). Second tile: the mouth of West's dry-side river (find it on the 64 m map: the largest river on West's dry east side, about 11 m wide from a 130 km2 basin). Nick ruled that this river stays as it is and gets a proper estuary at 8 m.

Build, on top of the 8 m ground:
- Rivers from the 8 m flow: channel width and depth from discharge (hydraulic geometry checked against gauged rivers of the same flow), a water surface raster and a bed raster the block writer (render/tile.py) can use. The 8 m flows must agree with the 64 m flows; the third cut reads 16 to 29 % high, find out why.
- Floodplains and valley floors: flat floors in weak rock (shale), V valleys in greywacke. The third cut's valleys are too V-shaped and its river profiles too hollow; measure both against real rivers and fix what belongs to the water stage.
- Lakes: outlines and levels held to the 64 m lakes (one lake east of the harbour sits 5 m low), outlets with real sills.
- Falls and rapids at rock steps, sized by the river and the step.
- Tidal mouths: the tide at New Vanton is about 3.5 m (use the tide map from the chain). A funnel-shaped estuary with flats and marsh for the dry-side river; river mouths on the harbour.
Real yardsticks (pick several, add your own): Cowichan, Nanaimo and Campbell rivers on Vancouver Island; Siuslaw, Umpqua and Nehalem in Oregon; Skagit and Nisqually deltas; for the dry-side estuary small mesotidal estuaries on dry coasts. Passes when: widths and falls match the 64 m flows, cross-sections differ by rock as they do in the real places, long profiles sit inside the real range of steepness and concavity, and the estuary's width against distance from the mouth matches real funnels of the same tide and river.
