# Task brief

The islands at 8 m (iteration 8 of ITERATION_PLAN.md; checklist section 3 "Island kinds"). Branch claude/m3-islands.

Lands: the Kostati chain (a tropical volcanic chain), the outer ring, the middle island, and New Vincentia (12.5 km2, beside West). One tile on each first; Kostati first. Use the 8 m pass as merged on the lead branch (`python3 -m sim.region LAND x0,x1,y0,y1 NAME`; HANDOFF.md has the commands). Its settings were tuned on West's wet greywacke range: measure whether they give believable ground on a wet tropical volcanic island (deep amphitheatre valleys, knife ridges) before trusting them, and add land-specific 8 m settings if they do not.

Build:
- Reefs: fringing reef, barrier reef and lagoon by island age and sinking, reef flat at low tide level, passes opposite river mouths, a lagoon floor with patch reefs, the reef front dropping to deep water. The generated ocean floor is near y -50 and the top water block is y 62, so shape the first 100 m of depth with care.
- Atoll rims on the atoll trail and the outer ring: motu on the windward rim, passes on the lee side, lagoon depths.
- Island interiors by age: young cone, dissected shield, drowned remnant.
- Beaches: coral sand in the lee, boulder shores to windward; mangrove in sheltered mud.
- The bottle harbour at Kostati (checklist 6.4 and 2.28) is a coast change that Nick has not ruled on: prepare it as a switched-off proposal with a before and after picture, no more.
- New Vincentia and the middle island: one tile each with their own items from the checklist.
Yardsticks (several): Moorea, Bora Bora, Raiatea and Tahiti; Kauai and Oahu; Rangiroa and Fakarava; Palau; Mauritius; for New Vincentia the Gulf Islands and San Juans. Measure from real elevation and depth data (say the source and cell size). Passes when valley depth and spacing, ridge sharpness, reef flat width, lagoon width and depth, and pass spacing sit inside the real ranges.
