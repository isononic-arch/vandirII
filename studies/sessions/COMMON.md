# Brief for every side session (19 December 2026)

You are a side session on Vandir II, a simulated, realistic continent-sized Minecraft world map (1 block = 1 m). The lead session (session_01EjhtbxhMv1xLxNzfu263EG) reviews and merges your work. Nick owns the project.

START
1. Read CLAUDE.md, BRIEF.md, HANDOFF.md, DECISIONS.md and ITERATION_PLAN.md end to end. Then the rows for your items in studies/layout/world_checklist.md and studies/layout/interest_plan.md.
2. Work only in this repository. Attach no other repository.
3. Rebuild the map files as HANDOFF.md says ("Rebuild the map files"): the whole map at 64 m with VANDIR_CHECKPOINT=1 (about 17 minutes, 7 GB), then the chain with tides. Then run `python3 -m studies.planet.fingerprint`. It must print "SAME as the agreed map". If it prints DIFFERENT, stop and tell the lead: nothing built on a different map counts.
4. Send the lead one line with the fingerprint result before you build anything.

HARD RULES
- The 64 m whole map stays exactly as it is. Change nothing in the layout builders, plates, rock, climate, sim/lem.c, sim/planet.py, sim/ice.py or the 64 m settings. If your work shows that the 64 m map needs a change, prepare it as a labelled proposal with a before and after picture from a region run, and leave it switched off.
- No strait at New Vanton. No new names or lore. Everything you make is a PROPOSAL: write that word on every picture.
- Realism comes first. Check every result against several named real places with numbers measured from real elevation data (say the source and its cell size; 10 to 30 m data where you can get it). Collage several places; copy none.
- One small tile first. Do not run a whole land until the lead has passed your first tile.
- Put your code in new modules with one small hook, not inside sim/region.py: the 8 m erosion kernel is being reworked right now (a fourth cut that keeps gentle ground gentle) and will be merged into the lead branch during your run. The lead will tell you when to merge it. Build on tile files, not on kernel internals.
- Settings that only act at 8 m may be added under their own block in config/. Tunable numbers live in config, not in code.
- Run `pytest` before every commit. No rasters, tiles or world files in git. Pictures are JPG, under 400 KB each, under studies/<your study>/pictures/.
- The machine has 4 cores and 15 GB: one heavy 8 m job at a time.
- Commit and push to your branch after each working step.

WHAT TO SEND THE LEAD (send_message to session_01EjhtbxhMv1xLxNzfu263EG; bullets, plain English, real places named)
- After the base check: one line.
- After the first tile: numbers against the real places, the picture file names (64 m beside 8 m, an oblique view, ours beside the real places at the same scale and colours), cost in minutes and GB, and an honest list of what still looks wrong. Look at your own pictures as a critic before you send: say what a geologist would not believe.
- At the end: what is built, what is measured, what is open, questions for Nick with the default you used.
Then keep working on the open flaws while you wait; do not sit idle.

PICTURES (added 19 December, Nick's wish): show an isometric view wherever you show a picture. Use
`studies/tile/iso.py`: the function `iso(h, rgb, wet, px, elev_deg, exag, angle)` paints any raster as blocks seen from
above and one side, with every step's vertical face drawn (heights in cells; `angle=-45` is a view from the
south-east). Give a wide view and a close one of each scene, with water and drained, true height and, on flat
ground, heights x3 (say so in the title), beside the same view of a real place.

YOUR TASK
It is in the brief file the lead named when it started you (one of the other files in this folder).
