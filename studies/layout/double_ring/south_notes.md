# South, the big island of the southern outer ring: notes

Everything here is a PROPOSAL until Nick confirms it.

## Build of 18 December 2026 (region run at 128 m cells)

Builder: `studies/layout/double_ring/build_south.py` (re-runnable; it writes only its own blocks in
`config/planet.yaml`, between `# >>> south` and `# <<< south`, adds `south` to `lands` and the run box `south`).
Proof: `python3 -m sim.planet medium south`, picture `south_proof.png` (the sixth and last run; about 30 seconds a run).

### What South is

An outer-arc island with no volcano, like Timor, Seram or Nias: sea-floor mud and sandstone scraped up at the trench,
pushed up fastest along a fault right behind the ocean coast, with raised coral limestone on its ends and edges. The
inner (north) side is low and young. It is a big island, not a rival to the main lands: its top is about 1,300 to
1,450 m against 1,620 to 1,870 m on the main lands.

### The collage (which piece borrows from where)

| Piece of South | Real place it borrows from |
| --- | --- |
| Spine close behind a fault-straight ocean coast, cut by short gorges | Crete's Sfakia coast; Seram's Manusela range |
| The range broken into separate massifs by cross faults, the coast stepping sideways at them | Timor's fault-bounded blocks |
| Crags of hard limestone standing out of scaly clay | The "fatu" crags of Timor |
| The range turning north at the west end, across the trade wind, with a dry end in its lee | The Guanica dry forest behind Puerto Rico's Cordillera Central |
| Dry limestone tableland at the west end | Sumba's raised reef terraces |
| Dry limestone islets off the west end (2.1, 1.1 and 0.3 km2) across a narrow strait | Semau and Rote off Timor; the Batu islands off Nias |
| A hard limestone finger out into the inner sea, a wet valley on its west side, an open V-shaped bay on its east | The Karpas of Cyprus, in small |
| A low limestone ridge along the middle of the inner coast | The Baucau plateau of Timor |
| A river delta built into a quiet shallow sea | The Mahakam delta on Borneo |
| A shallow muddy bay ringed by mangrove, with reef patches at its mouth | Florida Bay and Whitewater Bay (Everglades); the Sundarbans |
| A hilly cape that hooks round the bay and keeps the swell out | The Nicoya peninsula and its gulf, Costa Rica |
| An islet (4 km2) in the bay mouth off the hook's tip | Isla Chira in the Gulf of Nicoya |

The whole outline is a fat crescent with its back to the ocean and two horns on the inner side. I do not think it reads
as any one real island; the nearest is a much shortened Seram with Costa Rica's Nicoya hook put on its east end.

### Measurements (run 6)

| What | Value |
| --- | --- |
| Land, main island | 751 km2 (asked for 730, accept 600 to 800) |
| Land, with islets | 762 km2; islets of 4.1, 2.1, 1.1, 0.8 and 0.3 km2 |
| Size | 48 km west to east, 28 km north to south |
| Highest point | 1,319 m at (-65.7, 105.2); 1,451, 1,325 and 1,390 m in earlier runs of nearly the same design |
| Land over 300 / 600 / 1,000 m | 84 / 15 / 1 km2 |
| Coast length | about 268 km, 2.8 times a circle of the same area |
| Land under 10 m, whole island | 127 km2 |
| Land under 10 m on the inner shore | 120 km2, of which 105 km2 is river and tidal sediment and 46 km2 is under 3 m |
| The same, in the swamp district only (x -66 to -44) | 81 km2 |
| Swamp bay | 33 km2 of water, 5 m deep in the middle |
| Ocean side | 227 m high 2 km inland; 1,040 m deep 3 km offshore |
| Inner side | 17 m high 2 km inland; 260 m deep 3 km offshore |
| Rain | 0.38 to 5.4 m a year; median 1.5; one land cell in twenty under 0.4 and one in twenty over 3.3 |
| Rain by district | tableland 0.4; north-running west range 3.7; wet valley 1.8; middle lowland 1.5; delta swamp 1.1; hooked cape 1.5 |
| Lakes | 21 km2 in three lowland lakes |
| Latitude in the model | about 17 to 23 degrees north; 24 C at sea level |

### What held

- **Spine on the ocean side, steep to the trench.** The high ground is a narrow band within 3 to 5 km of the south
  coast; the coast is fault-straight in reaches that step sideways, with gorge mouths as coves. The floor is a km deep
  3 km out.
- **Low wet inner shore.** A delta plain and swamp about 1 m above the sea along 15 km of shore, with the model's own
  mangrove fringe and pool stipple, in front of a lowland of low hills.
- **Swamp bay and delta.** The bay is shallow (5 m), turquoise, with reef patches at its mouth; two rivers reach it.
- **Hooked cape.** A hilly limestone cape that bends back north-west round the bay, joined up since run 4.
- **Dry west end.** A tan limestone tableland with 0.4 m of rain a year, in the lee of the range.
- **Western islets.** Three, in a size ladder, each with its own shape and reef skirt; no twins, no shoal ghosts.
- **Clean sea floor.** No rectangles and no sunk holes in the depth picture.
- **Size.** Inside the accepted range, near its top.

### What held in part

- **Jungle behind the swamp.** The lowland gets 1.0 to 1.7 m of rain, which the model colours as seasonal forest, not
  dark rainforest. The dark green is on the foothills and the two windward massifs (over 2.5 m on 85 km2). The model's
  open-sea rain at this latitude is 1.0 m a year; a wetter lowland needs a climate change, which is not mine to make.
- **Cloud forest along the spine.** The trade wind in the model blows from the east-north-east, so the ocean (south)
  face is the lee side and is drawn dry and tan. The cloud forest sits on the north-running west range and on the east
  massif, not along the whole ocean face.
- **"Calm" inner shore.** For the same reason the inner shore is the windward one for waves. The swamp is calm only
  because the hooked cape stands upwind of it. West of the delta the inner coast is an ordinary open shore.
- **Not a rival, but not small either.** 751 km2 is at the top of the range; shrink the lowland if it should be less.

### What failed and was taken out

- **The ria.** Tried five ways in five runs. A sunk valley filled to dry land with 80 to 110 m of sediment (190 m at most) three
  times, even on the dry tableland with no river; sunk faster, it stayed open but as a hole 430 m deep in a sea 200 m
  deep; a narrow inlet left between two hard headlands also filled, and its outer headland was planed to a shoal. At
  128 m cells the model does not hold narrow sheltered water here. The V-shaped bay east of the limestone finger
  (about 4 km across, 4 km deep) is the nearest thing left. A ria should be tried again at the finer region level.
- **The islet off the east point.** The waves planed it off twice and left a pale shoal, so it is out. A 0.8 km2 rock
  off the hook's north-east corner is all that stands off the east end.

### Weak points and things to know

- The old `land: arc` island chain sits where South goes. In this branch it was taken out by hand, in its own commit,
  so that South's runs were clear; the builder does not touch it. With the old chain put back, its islands and South
  would overlap.
- South's western islets and their shallow bank reach x -92 to -87, y 73 to 84. If the rebuilt outer ring puts an
  island near there, one of the two must move.
- The hook's islet joined the delta plain in one run and stood clear in the last four. The peak moved by 130 m between
  runs. Small things on this island change from run to run.
- The three lowland lakes (the largest 2.5 km long, behind the swamp bay) are the model's doing, not drawn.
- Rock: only units that already existed are used. The "old ocean crust" sliver is drawn as basalt and shale.
- All geology, the names of the pieces and the whole shape are proposals.
