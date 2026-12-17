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
