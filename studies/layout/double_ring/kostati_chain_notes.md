# The Kostati chain and the atoll trail: notes (PROPOSAL)

Everything here is a proposal until Nick confirms it: the islands, their kinds, places, sizes, heights and the
real places they borrow from.

This is the inner ring of the double ring: the row of volcanic-chain islands that hooks from East's south tip
round to South-west's, with the big island Kostati in the middle of it, plus a hotspot trail of banks, atolls and
high islands in the open south-east ocean. It replaces the old island arc, which copied the Lesser Antilles in
order, spacing and relative size and was rejected for that.

- Builder: `build_kostati_chain.py` in this folder (safe to run twice; the lessons are at its top).
- Pictures: `kostati_chain_proof.png` and `atoll_trail_proof.png`, both drawn from 128 m model runs of the two
  boxes with the model's own map code.
- The old arc, word for word: `old_arc_chain.yaml`.
- The big island (land `kostati`, kind M) is not touched.

To make it again, from the repository root:

    python3 studies/layout/double_ring/build_kostati_chain.py
    python3 -m sim.planet medium kostati_chain
    python3 -m sim.planet medium trail
    python3 studies/layout/double_ring/build_kostati_chain.py proof

Six model runs were allowed and six were used: four of the chain and two of the trail. The numbers below are from
the last run of each. The pictures and the numbers match the config that is committed.

## The chain: every island a different kind

Areas in km2, peaks in metres above the sea. "Written" is what the builder asks for; "came out" is after the model
run (about 6 million years of rain, rivers, waves and the ice-age sea going up and down). Letters are the kinds in
`layout.yaml`. Order is along the hook from East toward South-west.

| Kind | What it is | Single ideas borrowed from | Written | Came out | Peak |
|---|---|---|---|---|---|
| L | Low limestone island, cliffed on the ocean side, with a hooked arm | lowness: Andros; the tilt: Tongatapu; the hooked arm: Formentera; no rivers: Malta | 9.0 + 2.8 | 8.3, and the arm as a separate islet of 1.6 | 95 |
| F | Small flat limestone table alone on the ocean side | flatness: Anegada; a bare table in a cool sea: Pianosa, Lampedusa | 3.5 | 2.3 | 30 |
| V | Young lone cone out of deep water with a lava chute | the cone and the chute: Stromboli; alone at the end of a row: Farallon de Pajaros | 2.6 | 2.4 | 450 |
| S | Bare rock islet beside the cone | Strombolicchio; Basiluzzo off Panarea | 0.5 | 0.7 | 98 |
| M | The big island Kostati | (not this builder's) | - | 157.5, untouched | - |
| D | Drowned mountain range: four steep islands in two rows, a sheltered channel, a swarm of islets, all on one shallow platform | the two rows and the channel: the Virgin Islands; one island broken into many: the Isles of Scilly; steep wooded islets: Chichijima; granite boulders: Virgin Gorda | 3.4, 1.7, 0.9, 0.6 and 20 islets | 2.1, 1.0, 0.8, 0.85; 11 of the 20 islets stand (2.4 in all, the largest 1.0) | 129 |
| K | Wide shallow bank on the calm inner side, reef round it, keys on the windward rim | reef-ringed bank with windward keys: Los Roques; the turquoise flat: the Great Bahama Bank; keys along one edge: the Florida Keys | bank 34 | roughly 45 of bright flat under 3 m of water; 4 to 5 of coral land in 11 pieces, the largest 1.25 | a few m |
| E | Lonely reef patch on the ocean side with a sand islet | Isla Aves; Tromelin | bank 4.5 | 5.5 of flat, 1.1 of sand in 3 pieces | 3 |
| B | Butterfly island: a volcano wing and a limestone wing joined by a low neck, reef lagoons in the notches | two rocks in one island: Guam; the wings and the neck: Guadeloupe; the isthmus: Taravao on Tahiti | 9.5 + 6.5 | 9.9 + 6.9, one island of 22.4 with its coral flats | 406 |
| O | Old worn volcano, low, inside a wide ring of reef | worn volcano with a scalloped shore: Antigua; old island in a broad barrier lagoon: Mayotte | 6.5 | 4.6, with 1.8 of reef rim above water in 5 strips | 142 |
| R | The chain's own big island: a long rainforest ridge of several volcanoes with a collapse amphitheatre | several volcanoes and rain forest: Dominica; the long ridge of vents: Sao Jorge; the amphitheatre: Caldera de Taburiente, La Palma; a dome field: Tanna | 30 | 28.9, one piece | 587 |
| C | Stout island with a drowned crater open to the lee | Pago Pago on Tutuila; Neptune's Bellows, Deception Island; Banda Neira | 9.5 | 7.5, one piece, with a deep cove on its west side | 168 |
| Q | Broken ring round a flooded caldera with a young cone inside | the cliff-walled ring in unequal pieces: Santorini; one long crescent facing a live cone: Lonthor and Gunung Api, Banda; the child: Anak Krakatau | 7.0 + 0.5 | a crescent of 6.5, a second piece of 0.4, the child 0.2; the caldera is 245 m deep | 163 |
| G | Two narrow rock islets trailing off toward South-west | a string of bare narrow islands: the Desertas off Madeira; unequal sizes and gaps: the Farallon Islands | 1.3, 0.8 | 1.5, 0.9 | 136 |

Size ladder as it came out: one big (R, 29), one large (B, 22), four middling (L 8, C 7.5, Q 6.5, O 4.6), a row
of small ones (3.4 down to 0.7), and a swarm. About 105 km2 of new land in the chain's box.

Kind H (tower karst, Ha Long) is not built: its pillars are 50 to 200 m across and a cell here is 128 m.

## The atoll trail: old in the north, alive in the south

| No. | km from the old end | What it is | Single ideas borrowed from | Came out |
|---|---|---|---|---|
| 1 | 0 | Drowned bank, too far north and too deep for coral | the Emperor Seamounts; Darwin Guyot | flat top 105 m down, no land |
| 2 | 6.5 | Second drowned bank, shallower | the drowned atolls of the Chagos Bank | top 60 m down, no land |
| 3 | 13 | Tiny table reef, lagoon filled to a sand flat | Rose Atoll; Kure | 2.3 km2 of bright flat, 0.4 of sand |
| 4 | 21 | Small atoll, longer than wide | Midway; Palmerston | 0.98 km2 of rim above water, on the windward side only |
| 5 | 30.5 | Large atoll, deep lagoon, bent outline | Rangiroa; the boomerang of Kwajalein | 33 km2 of lagoon in two lobes with a waist; 3.4 of rim above water in 5 strips |
| 6 | 39.5 | Atoll with sand islets on the windward rim | the motu of Tikehau and Fakarava; Tarawa | 0.6 to 0.9 km2 of rim in 2 strips |
| 7 | 47.5 | Lagoon ring with one rock left of its volcano | Clipperton and its rock; Aitutaki | the rock: 0.2 km2 and 37 m high (0.5 written); 1.1 of rim |
| 8 | 56 | Peak inside a barrier reef, a second small island in the same lagoon | the peak in its lagoon: Bora Bora; two islands in one lagoon: Raiatea and Tahaa | peak island 4.8 km2 and 265 m; twin 0.6 km2 (1.3 written); reef strips 1.8 |
| 9 | 65 | High island with a close fringing reef and two bays | Rarotonga; Cook's Bay and Opunohu on Moorea; radial ridges: Kosrae | 21.4 km2 (24 written), 565 m, 16 km2 of reef flat |
| 10 | 72.5 | Small live cone, the newest island | Mehetia | 0.84 km2 (1.3 written), 298 m |
| 11 | 76.5 | Undersea volcano | Macdonald Seamount; Kamaehuakanaloa | top 57 m down |

Nothing was dropped. The undersea volcano was pulled in from 78 km to 76.5 km so that its whole foot is on the map
(the frame ends at y = 133). About 36 km2 of land in the trail's box.

## What held

- The kinds read as different from each other in the picture: a table, a cone, a ridge, a ring, a butterfly, a
  volcano in a reef, a bank with keys, a drowned range. To my eye nothing reads as the Lesser Antilles, and no
  island's place or size is taken from them. That is for Nick to judge from the picture.
- The size ladder: one big, one large, several middling, small ones, a swarm.
- Islands written at 5 km2 or more came out within a tenth of their written size, except C (a fifth smaller)
  and O (three tenths smaller).
- No ovals, no capsules, no dark rectangles on the sea floor. Drowned banks show as soft pale shoals.
- The butterfly is one island of two different rocks with a neck.
- The broken ring is broken, in unequal pieces, with the child standing in 245 m of water.
- The trail reads in order: drowned bank, bigger and bigger rings, a rock in a lagoon, a peak in a lagoon, a high
  island with a fringing reef, a live cone.
- The builder run twice gives the same file. Outside its own block it adds two run-box lines and nothing else.

## What held in part

- L: the hooked arm came away as a separate islet 1.6 km2, so it reads as an island and an islet with a bight
  between them, not one hooked island. The cool-water waves also left L and F each sitting on a pale wave-cut
  shelf about as wide as the island itself.
- C: the crater is a deep cove open to the west, not a closed harbour with a narrow entrance. Two earlier tries
  with thinner walls broke the island in two.
- K and the atolls: sand keys cannot be drawn, only coaxed. What stands above water is the windward reef rim in
  strips up to 1.25 km2. The leeward (west) rims are under water, so the rings look open to the west. Lagoons
  are drawn mid-blue, not turquoise; only the shallow flats (K, E, B, 3, 9) are bright.
- K's bank and O's reef ring have a few straightish runs of edge 3 to 5 km long. They are lobed and irregular
  overall but less ragged than the islands.
- K has two small grey spots on its flat (the map code drawing a patch of reef crest).
- D: 11 of the 20 written islets stand. The other nine are shoals on the platform.
- Q's child is 0.2 km2, 7 (the last rock) is 0.2 km2: both are a dozen cells, a mark more than an island.
- 8's twin island came out at under half its written size.
- Small islands lost more: those written under 4 km2 came out a third to nearly a half smaller where they are
  narrow ridges or stand in cool water (L's arm, F, D's two larger islands, the live cone). Two small rocks came
  out larger than written.
- Peaks came out at 32 to 78% of the written summit: R 587 of 920, V 450 of 580, 9 565 of 980; lowest where the
  top is a crater rim (C 168 of 520, Q 163 of 420) or an old worn island (O 142 of 380).

## What failed and was changed or removed

- The layout sketch put the low coral kinds (K, F, L) at the north-east start. Coral does not belong at 31 to
  34 N, and the first run drowned most of that limb. L and F are built there as bare limestone tables, higher and
  with wider shelves; the keys bank K moved to warm water on the inner side of the west limb.
- G was sketched as "tiny islets in reef lagoons"; at the hook's north-west end the water is too cool, so G is a
  string of bare rock islets instead.
- A lava apron on R made a stamped lobe in the preview and was taken out.
- Deep lagoons built by the reef rule smeared grey on the map; they are now left unbuilt (only the rim is coral).

## For a finer level

Tower karst (H). Blue holes, mangrove creeks, salt pans. A cove every few hundred metres on O. Lava-delta flats
(fajas) under R's cliffs. C's enclosed crater harbour with a narrow entrance. L's arm joined to its body. Bare
pinnacles under about 0.3 km2. Sand keys as shapes of their own, and leeward atoll rims with passes. Turquoise
lagoon water with coral heads.

## Where this departs from layout.yaml, and what was guessed

- The order of kinds along the hook is new. layout.yaml's list ran in the Caribbean's own order (Florida first,
  Grenada last); following it would have rebuilt the copy. Order here: L, F, V, S, (M), D, K, E, B, O, R, C, Q, G.
- K sits on the inner side, E and O on the ocean side, C on the inner side.
- The run box is `kostati_chain: [-66, 20, 26, 80]`, 4 km wider to the east than suggested, so that F is not cut.
- The trail's line is bent by up to 1.6 km and its stations staggered either side, as real hotspot trails are.
- All islands keep `land: arc`. The land name `arc` and its box are not renamed. The new chains are named
  `kostati_chain`, `kostati_islets` and `atoll_trail`, so island names are like `kostati_chain_rain`.
- Every area, height, age and bearing is this builder's guess, tuned over the six runs.

## Tests

`python3 -m pytest -q` on the committed state: `9 failed, 44 passed, 1 skipped`. Before this work: `53 passed,
1 skipped`. The tests were not edited. All nine fail because they name the old arc's islands:

- `tests/test_islands.py::test_island_starts_at_its_written_size_and_place` for `arc_martinique`, `arc_dominica`,
  `arc_st_vincent`, `arc_statia`, `arc_barbados`, `arc_marie_galante` (six cases): those islands are gone.
- `tests/test_islands.py::test_the_islet_swarm_has_dozens_of_long_islets_on_its_bank`: looks for
  `grenadines_islet*` and `arc_grenadine_bank`.
- `tests/test_islands.py::test_barbados_is_compact_and_alone_on_the_trench_side`: looks for `arc_barbados`.
- `tests/test_tectonics.py::test_arc_islands_follow_one_curve_in_order`: looks for a chain named `arc`.

`test_banks_have_no_raised_halo` passes with the new banks, and `test_every_land_has_ground` passes because the
islands keep `land: arc`.

## Left alone, for whoever joins the pieces

- `config/planet.yaml`: the story at the top and the comment above `chains:` still describe the Lesser Antilles
  copy. The sea-floor areas `arc_ridge` and `trench` still follow the old arc's line, and the old trench crosses
  the atoll trail near (78, 86).
- `studies/planet/islands.py`, `atlas.py` and `metrics.py` still name the old arc's islands and regions.
- `sim/tectonics.py` runs one random stream through all the stations of a chain, so an edit to one island can
  re-roll the ones after it. Seeding each station by its own name would stop that.
- `sim/reef.py` grows coral on any bank written as a reef bank, wherever it is; only the builder keeps reefs in
  warm water.
- Not seen at whole-map scale: both proofs are box runs. The chain box includes the big island and a corner of
  South-west as they are now; the other agents' islands are not in it.
