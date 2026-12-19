# Outer shapes of the four main lands: options (17 December). PROPOSAL

Nick asked for a review of the main lands' outer shapes before any islands are added: more interesting and more real,
a collage of real places at scale, keeping each land's general shape and its big features such as mountain ranges.

![options](outer_shape_options.png)

Nothing here is in the model. `sketch.py` draws the options on the whole-map run (`out/planet/L0_128.npz`, commit a3b6825).

## How smooth the coasts are now

Coast length divided by the circumference of a circle of the same area, measured on 128 m cells:

| land | area | coast | ratio |
|---|---|---|---|
| North | 1,080 km2 | 379 km | 3.25 |
| West | 890 km2 | 159 km | 1.51 |
| East | 4,039 km2 | 305 km | 1.36 |
| South-west | 1,308 km2 | 162 km | 1.26 |

Real figures for comparison are from memory and depend on how finely a coast is measured, so they are rough: Ireland,
Corsica and Tasmania about 3, Vancouver Island about 5, Iberia about 1.2, Madeira about 1.6. They have not been checked
against a source.

## The options

| | option | borrowed from |
|---|---|---|
| E1 | a long rift gulf up East's eastern lowland, making the east range a peninsula (the bold one) | Gulf of California, Gulf of Corinth |
| E2 | lagoon coast with sand-bar islands and a delta on the quiet inner sea | Venice's Lido, the Po delta, the Curonian Spit |
| E3 | long thin islands where the alpine folds run out to sea | the Dalmatian islands |
| E4 | funnel estuary on the north river, a chalk island, a shingle spit | Thames or Gironde, Isle of Wight, Spurn Head |
| E5 | a round bay behind a narrow mouth, with granite dome islets | Guanabara Bay at Rio |
| E6 | three limestone fingers on the dry south-east corner | Halkidiki, the Mani |
| E7 | a hooked sand cape on the north-east corner | Farewell Spit, Hel |
| S1 | a waist: two bays pinch the old north-west shield from the main one | Maui |
| S2 | one giant collapse scar, a curved bay under high cliffs | El Golfo on El Hierro, Orotava on Tenerife |
| S3 | young lava islets and a crescent crater off the south-east | La Graciosa, Molokini |
| W1 | New Vanton as the brief decides: a tidal strait to the inner sea, moraine islands offshore | East River, Long Island, Nantucket |
| W2 | finger peninsulas and long drowned valleys on the south-west | Kerry and Cork, Galicia |
| W3 | a maze of islands on the sheltered east side | San Juan Islands, Chiloe's inner archipelago |
| W4 | a hooked sand spit in the north bay | Dungeness Spit |
| N1 | a wall of jagged islands off the west | Lofoten |
| N2 | a sound through the low tail and a sand hook at its tip | Limfjord, Skagen |

## New Vanton: what Nick said on 17 December

- Size, pasted by Nick from an earlier chat's harbour study and accepted as "roughly that size": a city peninsula of
  about 4 km2, the built old town at its western tip, a neck about 500 m wide, a harbour entrance about 0.9 km wide
  behind a barrier spit of about 8 km, and a southern foreland about 700 m away across the harbour.
- His problem with the city as built: "this area extended unto the mountains etc and the land itself against water was
  too narrow".
- Measured on the whole-map run: within 1 km of the water round today's inlet there are 34.5 km2 of land, of which only
  9.1 km2 slopes at under 5 degrees; the median slope is 11.5 degrees. The inlet itself is 14 km long, 3 to 4.4 km wide
  and 110 m deep.
- The brief's New Vanton section already decides the harbour: a rebuild by simulation at 20 m cells, a mix of New York
  and Boston. Two figures differ from Nick's pasted ones and need his word: the brief asks for water about 2 km wide
  beside the city and a narrows of 1 to 1.6 km.

## Built in the model (17 December). PROPOSAL

Nick: "Build all of them." `build.py` writes 41 pieces into `config/planet.yaml` between the lines
`# >>> outer shapes` and `# <<< outer shapes`, plus three single values (marked "outer shapes" beside them).
Proved on region runs at 128 m cells (`python3 -m sim.planet medium northwest`, `east`, `southwest`, about 85 s each).
`before_after.py` drew the pictures; "before" is the same
region run with the design unchanged.

**Second build, same day.** Nick on the first build: "Your shapes are fucky, you're not using good shapes here for the
little islands ... I see a lot of artifacts, in the water too." He was right. The first build drew islands as ovals and
capsules of one size, cut water as straight-sided blocks that showed as dark rectangles on the sea floor, and cancelled
the builder's own small-scale wobble. Now: every island and bay has an irregular outline with coves and points
(`blob`, `eel`, `wobble` in `build.py`), islands come in a size ladder, water has soft wandering edges and starts no
deeper than the sea round it, only the widest warp is undone, and pieces that failed are taken out, not left as shoals.

| | Main land before | after | Coast length / circle of equal area | Islands over 0.5 km2 |
|---|---|---|---|---|
| West | 891 km2 | 1,009 km2 | 2.09 to 2.33 | 3 to 6 |
| East | 4,147 km2 | 3,979 km2 | 2.29 to 2.32 | 11 to 11 (90 to 135 km2) |
| South-west | 1,305 km2 | 1,240 km2 | 1.68 to 1.67 | 2 to 2 |
| North | 1,096 km2 | 1,097 km2 | 2.63 to 2.88 | 5 to 9 |

(Measured on the 128 m region runs; not comparable with the table at the top, which used another method.)

**Whole map, all pieces together** (`python3 -m sim.planet medium`, 128 m cells): `before_after_whole_map.png`. Every piece
sits where the region runs put it. Land by the model's own land labels, before to after: North 1,099 to 1,115 km2,
West 812 to 942, East 3,670 to 3,763, South-west 1,332 to 1,269; the four together 6,913 to 7,089 km2 (Nick's working
figure is 6,800). The big Kostati island adds 112 km2. ("Before" is commit a3b6825, which had no Kostati island.)

**The model is touchy.** Two runs that differed only in North's tail sound gave West's harbour 1.5 to 2 km of water in
one and 1.2 to 1.4 km with a silted head in the other, and joined West's biggest new island to the shore by mud flats
in one and not the other. Treat widths and small islands here as "about", until the whole map is run.

| Option | Result |
|---|---|
| E1 rift gulf | **Held.** A gulf 4 to 5 km wide and about 20 km long; the east range is a peninsula. Side effect: the trunk river now ends at the gulf's head, so the old delta plain on the south coast (about 170 km2) is gone. The Colorado does the same at the head of the Gulf of California. **Nick, 17 December: keep the gulf, the lost delta plain is accepted.** |
| E2 lagoon coast and delta | **Not built.** Sand bars and a delta need the coast step and a river mouth there. |
| E3 Dalmatian islands | **Held.** Four limestone islands, about 1 to 19 km2. |
| E4 estuary, chalk island, spit | **In part.** Chalk island held (about 20 km2). The estuary is a notch with mud flats. Spit: coast step. |
| E5 round bay, dome islets | **In part.** An open bight about 5 km across with two granite islets; not a bottle. |
| E6 three fingers | **Held.** Two uneven fingers and a third that is an island. |
| E7 hooked sand cape | **Not built.** Coast step. |
| S1 waist | **Weak.** A small bay on the west coast. A sunk block cannot cut a volcano pile, so there is no waist. |
| S2 collapse bay | **Held.** A bay about 5 km wide under a curved scarp on the north-east coast (South-west loses about 65 km2). |
| S3 lava islets, crescent | **Not built.** In three tries the islets came out as sand bars or pale shoals; the crescent is too small for this level. |
| W1 New Vanton basin | **In part.** See below. |
| W2 fingers and rias | **Held, on the third drawing** (`west_windward_coast.png`). Nick on the first: the fingers "feel a little unnatural"; on the second: "too uniform. Reference Long Island and Massachusetts ... Scotland, the UK, Western European windward coasts ... collage." A collage of knob, fork and arm was more varied but was still four fingers pointing west. Real coasts of this kind mix directions: Long Island and Kintyre lie along the coast with a sound behind. Now, north to south: the harbour (below); a round granite knob (Cape Ann); a hilly peninsula about 9 km long and 3 to 4 km wide hanging south from it along the coast, with a small forked end (Kintyre; Long Island and its forks); behind it a firth 4 to 6 km wide with river flats at its head, opening south-west (Kilbrannan Sound and the Firth of Clyde, Buzzards Bay); a bent arm closing the south side with a bay in its crook (Cape Cod, Crozon); a ridge island and a rock islet offshore (Block Island, Ushant, the Skelligs). Not held: the neck is a broad shoulder, not narrow like Tarbert; the granite island in the firth joined the peninsula's inner fork. West main land 1,049 km2 (891 before). |
| W3 island maze | **In part.** Three to five rock islands, 3 to 20 km2, and a bay; in some runs the biggest joins the shore as a finger. Nick, 17 December: leave it; the small islands come when West is run on its own at the finer level. |
| W4 sand spit | **Not built.** Coast step. |
| N1 island wall | **Held.** Four jagged islands of 1 to 3 km2 and two rocks, 3 to 5 km off the west coast. |
| N2 tail sound | **In part.** A bay about 9 km long into the tail, not a through-sound. Hook: coast step. |

### New Vanton's harbour at this level

- Before: one trough 14 km long, 3 to 4.4 km wide, 110 m deep, mountains to the water. Land within 1 km of the water: 9.1 km2 under 5 degrees of slope.
- After: a harbour about 10 km long between a long hooked northern arm and the foreland, 1.2 to 2.6 km wide depending on the run, about 100 m deep at the mouth and shoaling to river flats at its head. Land within 1 km of the water under 5 degrees: 16 to 22 km2. Halifax Harbour and Burrard Inlet at Vancouver are this shape; the flats at the head are Vancouver's Fraser lowland in small.
- 18 December: with the windward coast redrawn the harbour silted shut in one run (water only west of its mouth). The bay and mouth now sink at 0.1 mm a year and keep a tenth of the river's sand; with that it is again about 10 km long and 1.7 to 2.4 km wide, 50 m deep at the mouth, with river flats at its head. It stays the touchiest piece on the map and is still to be rebuilt at 20 m cells as the brief says.
- Not there: the strait through to the inner sea, which the brief asks for (it silted shut once the basin was raised enough to stay land), and the offshore islands (they merged into the shore). Both are left to the brief's 20 m harbour rebuild.
- Widths for that rebuild (Nick, 17 December: "consider our documentation on how size gets represented in MC. Whatever you think fits this vibe"). The brief keeps widths life-size and squeezes lengths, and the view distance is about 16 km, so both shores are always in sight. PROPOSAL: two waters, as at Manhattan. The main water beside the city 1.5 to 2 km wide (the Hudson; the brief's own figure). The harbour side 0.7 to 1 km across to the foreland (the East River, Boston's Inner Harbor; the figure Nick pasted). A narrows of about 1 km. The whole harbour about 8 to 10 km long.

### What the runs taught (also at the top of `build.py`)

- Water stays open only if it is at least about 1.5 km wide and sinks fast. Below mountains it fills with sediment all the same.
- Waves cut every exposed shore back by about half a km, more in weak rock. Small islands must be drawn wider and in hard rock.
- The long run has the sea 30 m lower than today. Ground that ends with under about 30 m of relief drowns and is planed off.
- Straight-sided pieces show. Outlines must wander, edges must be soft, and the builder's own fine wobble must be left in.

### North's wall above the tail plain (not one of these pieces)

Nick asked whether the sharp step from the uplands down to the plain is natural. He confirmed he meant this one: "Wall above eastern north land plain."
Measured on the 128 m run: the plateau stands at about 1,000 m and the plain at 20 to 40 m, and the drop takes 2 to 3 km
(26 degrees on average, 38 at most), in a nearly straight line about 18 km long, with no foothills.
- That steep is real, but only at fault fronts and hard-rock scarps: the Tetons rise 2,000 m in 5 km, the Wasatch Front 1,500 m in 5 to 6 km, the Drakensberg 1,000 m in 3 to 5 km. All of them have a sloping apron of fans or foothills at the foot; ours has none.
- It is not what this place is meant to be. `north_lee` in `config/planet.yaml` says "no wall between plateau and lowland", as Norway falls into Sweden over many km. The cause looks like rock: the plateau's gneiss is about 40 times harder to erode than the lee's sandstone and shale, so the lee wears flat and the plateau does not. (Not tested.)
- It is the same in the "before" picture, so it is not from these pieces. Passed to the build chat, whose entries those are.

## West's windward coast, third design (18 December). PROPOSAL

Nick on the second design: "extend out or change or shape West so the finger harbors feel less like fingers and more...
idk natural to life? I don't love them rn". Asked which way, he chose a mix of all three: the coast pushed out with fat,
uneven land; New Vanton's harbour a branching drowned valley with a narrows and a basin (Halifax, Sydney), opening into a
wide island-dotted bay (Boston), sheltered by one big offshore island (Long Island, Vancouver Island).

`west_coast.py` replaces the W1 and W2 pieces. It does not draw pieces one by one. It builds one hilly surface (a
trend that rises inland, fractal hills, an island's swell, New Vanton's valley, a few river valleys and a sound) and
takes its zero contour as the coast, so headlands, coves, islands and inlets all come from the same ground, as a real
drowned coast does. The pieces written: a slowly sinking floor (`west_coast_sea`), the low ground (`west_coast_land`),
its hilly cores, a granite ridge the narrows cuts through, the islands, the sound behind the big island and the harbour
water (both kept sinking). Preview without a run: `python3 studies/layout/outer_shapes/west_coast.py OUT.png`.
Numbers: `west_measure.py`. Pictures: `out/swell/west/` in the main checkout.

What the rounds taught:
1. Fat outlines with an uneven-uplift mosaic (no sinking): every hollow, the harbour and all coves filled with river
   sand. West became one smooth lowland of 1,154 km2.
2. Contours of a hilly surface, placed through `W()`: still filled. The pieces had landed up to 2.5 km from where drawn
   (`W()` undoes only the widest warp) and their 0.8 km soft edges blended every 1 to 2 km inlet away.
3. Placed through the run's whole warp, sharp edges: the harbour, its narrows and basin held; the big island joined the
   city's shore and the rias filled.
4. and 5. A sinking sound behind the island, a fatter city ridge, bigger outer-bay islands. The range's uplift lowered
   (below).

On the 64 m region run (seeds 0, 1, 2): the harbour is 10.4 km from mouth to head in every seed, 1.5 to 2.5 km wide
beside the city, with a narrows of 0.8 km at the granite ridge and a basin of 16.5 km2 behind it (Bedford Basin is
about 17 km2), 37 m deep (median along the channel), 54 to 69 m at most. Land inside the drawn city polygon: 5.1 km2.
The river at the head carries about 1 m3/s in seeds 0 and 1 (about 7 m wide by the model's own rule), less in seed 2;
it is not West's biggest west-side river. West: 1,065 km2 (902 before), summit 1,652 to 1,675 m (1,509 before).

Not held: the side arms and the rias are filled with river flats except at their mouths; the outer bay keeps two
islands in its south-west, not a scatter; the big island came out as two islands of about 10 km2 each; the channel's
north shore carries a thin hooked spit; the main channel is still straighter than Halifax's or Sydney's.

The range: the new coast hills take the west wind's rain before it reaches the range (2.1 m a year at the summit fell to
1.1), so the range wore down less and stood 270 to 390 m higher. `west_coast_range` uplift is now 0.72 (was 0.95),
written by `build.py`.

## New Vanton: strait, mouth and farmland (18 December). NOT ADOPTED

Nick, 18 December 2026: "Option 1 it is. No strait". The code is kept, switched off (`NV_PROPOSAL = False`).

Drawn as a proposal only, on region runs: a strait from the harbour basin over the range to the bay east of the horn,
the outer channel opened to the south-west, and farmland. The section marked PROPOSAL in `west_coast.py` builds it
(with `NV_PROPOSAL = True`; `False`, as committed, gives the design above exactly). Pictures, numbers and what did not work:
`studies/layout/new_vanton_strait/README.md`.
