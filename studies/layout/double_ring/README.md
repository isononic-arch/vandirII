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

"Our Hispaniola" is now in `config/planet.yaml` as land `kostati` (everything named `kostati_*`), built from a
recipe and not from a drawn coast: one block of old volcanic-arc rock under limestone, three ranges set at a slant,
three sunk blocks (a gulf, a fault valley, a bay), two faults and one small limestone block. Run it alone with
`python3 -m sim.planet full kostati` (58 s; `medium` takes 34 s).

Measured on the 64 m run: 119 km2 of land (110.7 km2 at 128 m cells; the target was about 110), 26 km long, peak
1,136 m, rain from 0.4 m a year on the dry west end to 4.0 m on the wet east end, which faces the trade wind.

Weak points, not yet fixed: the south peninsula is a smooth sausage, the bay is an open bight and not a narrow
drowned valley, and the gulf island came out at 0.9 km2.

A flaw of the model found on the way (it is on the main lands too, so it is not this island's): the store of loose
sediment holds tens to hundreds of metres on high, steep ground. On the whole-continent 128 m run of commit a3b6825,
59% of West's highest ground carries more than 1.5 m of it (median 108 m thick, on 47 degree slopes) and 48% of
East's (median 133 m, on 37 degree slopes). Real slopes that steep carry about 0.5 to 3 m of soil and scree. The
cause is not found; it was reported to the build session.
