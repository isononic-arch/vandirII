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

Nick: "Build all of them." `build.py` writes the pieces into `config/planet.yaml` between the lines
`# >>> outer shapes` and `# <<< outer shapes`, plus three single values (marked "outer shapes" beside them).
Proved on three region runs at 128 m cells (`python3 -m sim.planet medium northwest`, `east`, `southwest`, about 85 s
each), four passes. The whole map has not been run with these pieces yet. `before_after.py` drew the pictures;
"before" is the same region run with the design unchanged.

| | Main land before | after | Coast length / circle of equal area | Islands over 0.5 km2 |
|---|---|---|---|---|
| West | 891 km2 | 958 km2 | 2.09 to 2.42 | 3 to 7 |
| East | 4,147 km2 | 3,942 km2 | 2.29 to 2.57 | 11 to 10 (90 to 115 km2) |
| South-west | 1,305 km2 | 1,244 km2 | 1.68 to 1.73 | 2 to 4 |
| North | 1,096 km2 | 1,078 km2 | 2.63 to 2.78 | 5 to 11 |

(These ratios are measured on the 128 m region runs and are not comparable with the table at the top, which used another method.)

What held, what held in part, what did not:

| Option | Result |
|---|---|
| E1 rift gulf | **Held.** A gulf 4 to 5 km wide and about 20 km long; the east range is a peninsula. Side effect: the trunk river now ends at the gulf's head, so the old delta plain on the south coast (about 200 km2) is gone. The Colorado does the same at the head of the Gulf of California. |
| E2 lagoon coast and delta | **Not built.** Sand bars and a delta need the coast step and a river mouth there. |
| E3 Dalmatian islands | **Held.** Four limestone islands of about 4 to 15 km2. |
| E4 estuary, chalk island, spit | **In part.** Chalk island held (about 16 km2). The estuary is a small notch with mud flats. Spit: coast step. |
| E5 round bay, dome islets | **In part.** Bay about 5 km across and two granite islets. Its mouth is wide open, not a bottle. |
| E6 three fingers | **Held.** Two fingers 10 to 13 km long from one root; the third came out as an island. |
| E7 hooked sand cape | **Not built.** Coast step. |
| S1 waist | **Weak.** A small bay on the west coast. A sunk block cannot cut a volcano pile, so there is no waist. |
| S2 collapse bay | **Held.** A bay about 5 km wide under a curved scarp on the north-east coast (South-west loses about 60 km2). Half-width 34 degrees ate the whole cape; 18 degrees is what is in. |
| S3 lava islets, crescent | **In part.** Two islets of about 3 km2 and a shoal. The crescent is too small for this level (Molokini is 0.5 km across). |
| W1 New Vanton basin | **In part.** See below. |
| W2 fingers and rias | **In part.** Three hard-rock fingers pushed out to sea; the northern two share a root with lagoons between, and one clear ria about 7 km long lies south of them. Sunk wedges alone silted up (300 to 400 m of sediment). |
| W3 island maze | **Held.** Five rock islands of about 1 to 5 km2 and two bays 4 to 6 km across on the east coast. Islands of weak beds did not last; these are gneiss. |
| W4 sand spit | **Not built.** Coast step. |
| N1 island wall | **Held.** Four islands 3 to 7 km long, 3 to 5 km off the west coast. |
| N2 tail sound | **In part, and unsteady.** In the last run a bay 9 km long cuts into the tail from the east and leaves a neck 2 to 3 km wide. In an earlier run with the same North pieces the tail was cut off as an island. Hook: coast step. |

### New Vanton's harbour at this level

- Before: one trough 14 km long, 3 to 4.4 km wide, 110 m deep, mountains to the water. Land within 1 km of the water: 9.1 km2 under 5 degrees of slope.
- After: a harbour about 11 km long and 2 to 2.6 km wide between two hilly arms, about 100 m deep at the mouth and 6 to 14 m at its head, where the rivers have built about 9 km2 of flats. Land within 1 km of the water: 31 km2, of which 21.8 km2 under 5 degrees; median height 11 m. Halifax Harbour and Burrard Inlet at Vancouver are this shape; the flats at the head are Vancouver's Fraser lowland in small.
- Not there: the strait through to the inner sea, which the brief asks for. It was open (shallow) while the basin was low, and silted shut once the basin was raised enough to stay land. The offshore islands merged into the northern arm.
- Widths for the brief's 20 m harbour rebuild (Nick, 17 December: "consider our documentation on how size gets represented in MC. Whatever you think fits this vibe"). The brief keeps widths life-size and squeezes lengths, and the view distance is about 16 km, so both shores are always in sight. PROPOSAL: two waters, as at Manhattan. The main water beside the city 1.5 to 2 km wide (the Hudson; the brief's own figure). The harbour side 0.7 to 1 km across to the foreland (the East River, Boston's Inner Harbor; the figure Nick pasted). A narrows of about 1 km. The whole harbour about 8 to 10 km long. This level cannot hold water thinner than about 1.5 km, so those widths are the 20 m rebuild's to make.

### What the runs taught (also at the top of `build.py`)

- Water stays open only if it is at least about 1.5 km wide and sinks fast. Below mountains it fills with sediment all the same.
- Waves cut every exposed shore back by about half a km, more in weak rock. Small islands must be drawn wider and in hard rock.
- The long run has the sea 30 m lower than today. Ground that ends with under about 30 m of relief drowns and is planed off.
