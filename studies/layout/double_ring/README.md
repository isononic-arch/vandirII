# Double-ring layout (proposal)

Rough, hand-placed sketches from the review session of 17 December 2026. Everything here is a **proposal**. Nothing is in the model yet.

| File | What it shows |
| --- | --- |
| `real_coast_sketch.png` | The new south drawn on the model's own coast. This is the current version, and `layout.yaml` matches it |
| `full_world_sketch.png` | An earlier whole-world sketch on rough outlines |
| `double_ring_and_banda.png` | The two rings beside the real Banda arc in eastern Indonesia |
| `island_kinds_key.png` | The numbered key of island kinds. South is drawn at an older, larger size there |
| `layout.yaml` | Every position from the sketches in world km, for whoever builds it |

## The idea

- **Kostati chain, the inner ring.** A hooked row of small volcanoes that leaves East's south tip and curls toward South-west's south tip. Kostati is Nick's name for the tropical island chain.
- **Outer ring.** A wider horseshoe of long islands with no volcanoes, tied together by barrier reef. It takes the ocean swell, so the water between the rings is calm.
- **South.** A big island of about 730 km2, the largest piece of the outer ring. Swamp and mangrove sit on its calm inner shore.
- **One trench.** It runs down the west coast and round the south, outside the outer ring.
- **Atoll trail.** A hotspot trail in the open south-east ocean. Its young end is a live volcano in the far south. Northward the islands shrink into atolls, then drowned banks, then nothing.
- **Two mid-size islands** of about 85 km2 each in the inner warm sea.
- **Barrier islands and islets.** Pale yellow strips in `real_coast_sketch.png` mark where a simple rule finds a low sandy coast facing open water. Orange dots are sketched islets. The model builds neither yet.

The real pattern is the Banda arc: small volcanoes inside, big islands without volcanoes outside (Timor, Tanimbar, Seram). The Aegean does the same, with Crete sheltering Santorini. The atoll trail follows the Society Islands and the Hawaii to Midway chain.

## What Nick has ruled

- South is a big island that does not rival the main lands. An earlier South of about 2,000 km2 was dropped.
- South keeps a hot swamp.
- The island chain should carry as many kinds of tropical island as it realistically can, and should not copy the Lesser Antilles.
- The ocean can grow as far as the layout needs. Open ocean is generated, not stored.

These rulings are not yet in `DECISIONS.md`.

## What is not real yet

- Only `real_coast_sketch.png` uses the model's coast. The other sketches use rough outlines, and they give East a long southern peninsula that the model does not have.
- On the real coast the model has 7,470 km2 of land once today's island arc (360 km2) is taken out. The sketched additions come to about 1,720 km2, for about 9,200 km2 in all. The working figure is 6,800 km2.
- The model's own climate puts no jungle, savanna or hot desert on the four main lands. South and the rings would carry the hot biomes.
- Island sizes and spacing are approximate.

## First proof in the model: the big Kostati island (17 December). PROPOSAL

![the big Kostati island](kostati_big_island_proof.png)

The big island at the bend of the Kostati chain is in `config/planet.yaml` as land `kostati` (everything named
`kostati_*`). Run it alone with `python3 -m sim.planet full kostati` (about a minute; `medium` takes 34 s).

Nick's rule for shapes (17 December): real places are inspiration, mixed and matched, never a look-alike of one real
place. A first version copied Hispaniola's layout and was dropped for that reason. This one is a collage:

| piece | borrowed from |
|---|---|
| a wall range dropping straight to the ocean, long slopes to the bays | Mallorca's Serra de Tramuntana, Crete's south coast |
| a hooked limestone cape with a sheltered roadstead behind it | Cap Formentor and the bay of Pollenca, Mallorca |
| a limestone tableland drained underground | Jamaica's Cockpit Country |
| a harbour basin behind a narrow gap | Cienfuegos and Santiago de Cuba |
| a valley sinking along a fault | the Enriquillo valley of Hispaniola |
| an old volcano with a drowned crater, tied on by a low neck of sand | Banks Peninsula in New Zealand, Tahiti's two halves |
| a tail that breaks up into islets | the Florida Keys |

How it is made: rough blocks of crust are drawn (each with a rock, a starting height and an uplift rate), plus one
range, three sunk blocks and two faults. The coast in the picture is what 6 million years of rivers, waves and the
ice-age sea levels left of them. `kostati_big_island_recipe.py` holds the blocks in island-local km and writes them
into the config; it moves each point against the builder's widest warp (2.6 km over 26 km), which otherwise squeezed
this island by a quarter and folded its east end, and leaves the two finer warps to roughen the outline.

Measured on the 64 m run: 134 km2 of land in all (the target was about 110), 27 km from the tail to the volcano,
coast 102 km (2.5 times a circle of the same area), peak 839 m, rain from 0.4 m a year on the dry west end to 2.6 m
on the wet east.

Weak points, not yet fixed: the harbour came out as an open cove and not a bottle with a narrow neck; most of the
tail stayed under water as shoals (two islets of 0.8 and 0.2 km2 stand); the island is about a fifth too big.

A flaw of the model found on the way (it is on the main lands too, so it is not this island's): the store of loose
sediment holds tens to hundreds of metres on high, steep ground. On the whole-map 128 m run of commit a3b6825, 59%
of West's highest ground carries more than 1.5 m of it (median 108 m thick, on 47 degree slopes) and 48% of East's
(median 133 m, on 37 degree slopes). Real slopes that steep carry about 0.5 to 3 m of soil and scree. The cause is
not found; it was reported to the build session.

## The whole ring in the model (18 December). PROPOSAL

Three builders, each re-runnable from the repository root and each writing only its own marked blocks in `config/planet.yaml`:

| Builder | What it writes | Notes and proof |
|---|---|---|
| `build_kostati_chain.py` | the Kostati chain (13 islands or groups, every one a different kind) and the atoll trail (11 stops); replaces the old copy of the Lesser Antilles, kept in `old_arc_chain.yaml` | `kostati_chain_notes.md`, `kostati_chain_proof.png`, `atoll_trail_proof.png` |
| `build_south.py` | South, the big island of the outer ring | `south_notes.md`, `south_proof.png` |
| `build_outer_ring.py` | the outer ring (ten islands or groups) and the two middle islands | `outer_ring_notes.md`, `outer_ring_proof.png`, `middle_isles_proof.png` |

Run order if starting from a config without them: chain, South, outer ring. Each was proved on its own region run, then all
together on a whole-map run at 128 m (`ring_whole_map_run.png`, `whole_map_before_after.png`).

Land on that whole-map run, by the model's land labels, in km2: North 1,078, West 965, East 3,747, South-west 1,277
(the four together 7,067); South 746; the big Kostati island 118; the Kostati chain and atoll trail 119; the outer ring 155;
the middle islands with their islets 48; land the model gives no label 530; all land 8,791 (8,057 before the ring).

What the whole-map run shows:
- the two rings read as rings, the chain inside and the long islands outside, with South closing the south-west and the atoll trail fading out to the south-east;
- nothing overlaps: South's western islets, the ring's west wall and the chain's tail all stand clear of each other;
- the chain and ring islands came out about a sixth smaller than on their own region runs (the model is touchy, see the outer-shapes README).

Still open:
- the sea-floor areas `arc_ridge` and `trench` in the config still follow the old arc's line, and the story at the top of the config still describes the Lesser Antilles copy;
- `studies/planet/islands.py`, `atlas.py` and `metrics.py` still name the old arc's islands;
- South's ria, the crater harbour, tower karst, keys as shapes, turquoise lagoons and scalloped lagoon shores all wait for a finer level;
- the trench and faults of the sketch (no trench on the west coast; the ring closed by sideways faults) are not yet redrawn.
