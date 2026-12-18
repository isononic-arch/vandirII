"""The Kostati chain (the inner ring of the double ring) and the atoll trail, written into config/planet.yaml. A PROPOSAL.

Nick, 17 December, on the old island arc, which copied the Lesser Antilles in order, spacing and relative size:
"now they just ARE the archipelago but flipped", "why aren't we taking more insight and interest from other sources?
we're not being creative". This builder takes the old arc out and puts in a hooked row of islands that are each a
different KIND, each a collage of single ideas from several real island groups (named beside every island below), plus
a hotspot trail of banks, atolls and high islands in the open south-east ocean. Layout: layout.yaml in this folder.

Usage, from the repository root:
    python3 studies/layout/double_ring/build_kostati_chain.py          writes the islands into config/planet.yaml
    python3 -m sim.planet medium kostati_chain                         a model run of the chain's box (about 40 s)
    python3 -m sim.planet medium trail                                 a model run of the trail's box (about 30 s)
    python3 studies/layout/double_ring/build_kostati_chain.py proof    draws the two proof pictures from those two runs
The first command is safe to run twice. It touches only:
- the old chains `arc` and `grenadines` (first run only: cut out, and kept word for word in old_arc_chain.yaml here);
- its own block under `chains:`, between "# >>> kostati chain" and "# <<< kostati chain";
- two lines under `run.boxes`: `kostati_chain` and `trail`.
Everything keeps `land: arc` (the list `lands` and the box `arc` are not renamed: a test needs every land to have
ground, and renaming a land is not this builder's business). The big island, land `kostati`, is left exactly as it is.

Positions: `share` is the share of the way along `kostati_chain.path` in layout.yaml, `ocean_km` is km to the ocean
(outer) side of the hook, minus for the inner side. The builder turns them into the model's at_km and off_km.

What the model can make at this level, and what it cannot (checked in sim/tectonics.py and sim/reef.py):
- three kinds of station: a volcano pile, a table of raised limestone, a flat-topped bank; plus a swarm of islets;
- coral grows by itself only south of about y = 58.5 km (the model's 28 N). A bank that is WRITTEN as a reef bank grows
  coral wherever it is put (sim/reef.py does not check the water), so it is this builder that keeps every reef, key
  and atoll in warm water: all are south of y = 60. The layout sketch put the low coral kinds (K, F, L) at the
  chain's north-east start, at 31 to 34 N: there they are built as bare limestone, and the keys moved into warm water;
- sand keys are not drawn: the reef rule throws them up on the windward (east-north-east) rim of a warm bank where its
  own noise allows, so a bank is placed where that noise gives keys;
- NOT made here, left for a finer level: tower karst (H: the pillars are 50 to 200 m across, a cell is 128 m), blue
  holes, mangrove creeks, salt pans, a cove every few hundred metres, lava-delta flats under 300 m wide, a crater
  harbour closed by a narrow entrance, a bare rock under about 0.3 km2.

Lessons (the first five are from studies/layout/outer_shapes/build.py and the old arc's whole-map 128 m run):
- an island written at 0.75 km2 or more comes out within about a fifth of its size; smaller ones survive as a few
  cells or drown, so nothing under about 0.5 km2 is written by hand (the swarm's islets are allowed to be hit or miss);
- peaks come out at about 70% of the written summit, less on small islands;
- waves cut every open shore back by about half a km north of y = 52 and about a fifth of a km behind coral, so
  `shelf_km` is larger on the cool north-east limb;
- ground that ends under about 30 m of relief drowns in the long run (the sea stands 30 m lower for most of it), so
  low limestone islands are made young (they "came out of the sea late") and not under about 30 m high;
- no ovals: every island gets lobes, most get ravines, a scar or a crater, and banks get a wandering, lobed edge.
Lessons from this builder's own six runs (two were of the trail):
- look before you run: building the drawn piles and the reef on a 128 m grid without running the model takes seconds
  and shows merged banks, stamped lobes and specks. Half a dozen faults were caught that way before the first run;
- ONE random stream runs through all the stations of a chain, in written order. Changing the number of vents of one
  island (its area, elong or shelf) re-rolls the vents of every island written after it: an island that was whole
  can come out in two pieces after an edit somewhere else. So the fussiest island is written last, and after any
  edit every island is looked at again. (Seeding each station by its own name in sim/tectonics.py would end this;
  that is outside this builder's piece and is not done);
- an island of several vents splits at its lowest saddle if that saddle is near sea level. The sea stands at the
  share floor / (floor + summit) of the pile's height and the lesser vents are 0.6 to 0.88 of the highest, so keep
  that share well under 0.6, or use one vent (elong 1.0);
- a crater bay needs walls at least 0.6 km thick all round, or the waves open it. A ring with thinner walls comes out
  as a broken ring (wanted for Q, not for C). C is a cove open to the lee, not an enclosed harbour;
- a bank is written no shallower than 32 m: the model roughens every pile by up to 20 m and a shallower bank breaks
  the surface in specks;
- the map code draws a coral-built floor deeper than 8 m as grey reef crest. So a bright flat is built up to 3.2 m
  under the sea (top_m -3.2), and a deep lagoon is given top_m -90, far under its floor, so that nothing is built on
  it and only the rim and the keys are coral. Anything in between smears grey;
- in the cool north-east the waves took about 0.9 km off every side of a limestone table and about 0.45 km off a
  volcano pile; behind coral 0.2 to 0.35 km. The first run lost most of the north-east limb to this;
- sand keys cannot be placed: the reef rule throws them up on the windward rim where its own noise allows. A bank is
  moved until that noise gives keys, and the keys are measured, not promised;
- a hand-written rock under about 0.5 km2 is hit or miss: one came out at 0.72 km2, another at 0.18.
"""
import pathlib
import re
import sys

import numpy as np

sys.path.insert(0, ".")
from sim.tectonics import curve  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
CFG = pathlib.Path("config/planet.yaml")
KEEP = HERE / "old_arc_chain.yaml"
A, Z = "# >>> kostati chain (PROPOSAL, written by studies/layout/double_ring/build_kostati_chain.py)", "# <<< kostati chain"
END_OF_CHAINS = "\n# Rock. k is erodibility"

PATH = [[6, 31], [9, 40], [8, 50], [3, 60], [-6, 68], [-17, 72], [-28, 71], [-38, 66], [-46, 59], [-52, 52], [-58, 49]]   # layout.yaml, kostati_chain.path
OLD_END, DIRECTION = np.array([89.0, 58.0]), np.array([-0.348, 0.937])                                            # layout.yaml, atoll_trail
BASALT = {"units": ["basalt"], "thick": [100]}
GRANITE = {"units": ["granite"], "thick": [100]}

# ---------------------------------------------------------------------------------------------------------------
# The Kostati chain. (note, share, ocean_km, station). A note of None continues the island above.
# The big island (land kostati, kind M) fills shares 0.28 to 0.54 and is not touched.
CHAIN = [
    # ---- the north-east limb, from East's south tip to the big island: cool water, no coral, full surf
    ("L. A low limestone island with a hooked arm round a shallow bight (at 128 m the arm comes away as a separate islet). Lowness: Andros. The tilt (a cliffed ocean side, a low lee):"
     " Tongatapu. The hooked arm: Formentera. No rivers, as on Malta. Blue holes and mangrove creeks wait for a finer level",
     0.050, 0.0, dict(name="hook_body", kind="limestone", area_km2=9.0, elong=2.0, turn_deg=-18, taper=0.3, top_m=95, rim=0.4, ragged=0.4,
                      floor_m=-40, age_myr=0.35, terraces_m=24, terrace_sharp=0.6, shelf_km=1.45)),
    (None, 0.078, -2.0, dict(name="hook_arm", kind="limestone", area_km2=2.8, elong=2.2, turn_deg=-55, top_m=62, rim=0.45, ragged=0.35,
                             floor_m=-40, age_myr=0.3, shelf_km=1.4)),
    ("F. A small flat limestone island alone on the ocean side, a table 30 m high. Flatness: Anegada. A bare table in a cool sea:"
     " Pianosa off Tuscany, Lampedusa. Salt pans and pink lagoons wait for a finer level",
     0.112, 6.0, dict(name="flat", kind="limestone", area_km2=3.5, elong=1.6, turn_deg=35, top_m=36, rim=0.5, ragged=0.4,
                      floor_m=-35, age_myr=0.15, shelf_km=1.7)),
    ("V. A young lone cone straight out of deep water, with a chute of fresh lava down its north-west flank. The cone and the chute"
     " (Sciara del Fuoco): Stromboli. A cone alone at the end of a row: Farallon de Pajaros in the Marianas",
     0.187, 0.0, dict(name="cone", kind="volcano", area_km2=2.6, elong=1.05, summit_m=580, concave=1.9, floor_m=-700, age_myr=0.015, lobes=0.1,
                      crater=[0.22, 70], fresh=[0.4, 30, 315, 30], collapse=[315, 16, 0.2], shelf_km=0.65, ribs=0.03)),
    ("S. A bare rock islet beside the cone, the plug of an older vent: Strombolicchio beside Stromboli; Basiluzzo off Panarea",
     0.170, 2.3, dict(name="cone_rock", kind="volcano", area_km2=0.5, elong=1.3, summit_m=130, concave=1.6, floor_m=-90, age_myr=0.2, lobes=0.15,
                      shelf_km=0.9, ribs=0.0, rock=BASALT)),
    # ---- the west limb, from the big island's tail round to South-west: warm water as far as share 0.85
    ("D. A drowned mountain range: steep islets in two rows with a sheltered channel between, on a shallow platform. The two rows and"
     " the channel: the Virgin Islands (Sir Francis Drake Channel). One hard-rock island broken into many by the sea: the Isles of Scilly."
     " Steep wooded islets with drowned-valley coves: Chichijima in the Ogasawara Islands. The islet swarm is the chain kostati_islets",
     0.615, 0.0, dict(name="range_bank", kind="bank", area_km2=42, elong=3.0, depth_m=-38, lobes_km=0.7, wobble=0.4)),
    (None, 0.600, 1.0, dict(name="range_main", kind="volcano", area_km2=3.4, elong=2.8, turn_deg=10, summit_m=300, concave=0.75, floor_m=-38,
                            age_myr=0.25, lobes=0.3, shelf_km=0.25, ribs=0.05, rock=BASALT)),
    (None, 0.637, -1.6, dict(name="range_second", kind="volcano", area_km2=1.7, elong=3.2, turn_deg=-15, summit_m=220, concave=0.75, floor_m=-38,
                             age_myr=0.25, lobes=0.3, shelf_km=0.25, ribs=0.04, rock=BASALT)),
    (None, 0.658, 1.3, dict(name="range_third", kind="volcano", area_km2=0.9, elong=2.0, turn_deg=20, summit_m=170, concave=0.8, floor_m=-38,
                            age_myr=0.25, lobes=0.3, shelf_km=0.25, ribs=0.03, rock=BASALT)),
    (None, 0.578, -1.4, dict(name="range_tor", kind="volcano", area_km2=0.6, elong=2.4, turn_deg=25, summit_m=140, concave=0.8, floor_m=-38,
                             age_myr=0.25, lobes=0.3, shelf_km=0.25, ribs=0.0, rock=GRANITE)),    # granite boulders: Virgin Gorda
    # a bank is written no shallower than 32 m: the model roughens every pile by up to 20 m, and a shallower bank breaks the surface in
    # specks. A bright shallow flat is then built by the reef rule (top_m -3.2); a deep lagoon is left as it is (top_m -90, far
    # below the floor, so nothing is built on it and only the rim and the keys are coral). A coral-built floor deeper than 8 m is
    # drawn by the map code as one grey smear of reef crest: top_m 10 m below the floor still built 13% of it and smeared the rest
    ("K. A wide shallow bank on the calm inner side, ringed by reef, its sand keys thrown up along the windward rim (by the reef rule)."
     " A bank ringed by reef with keys on the windward side: Los Roques. The turquoise flat: the Great Bahama Bank. Keys strung along"
     " one edge: the Florida Keys",
     0.655, -9.0, dict(name="keys_bank", kind="bank", area_km2=34, elong=1.7, turn_deg=55, depth_m=-33, top_m=-3.2, lobes_km=0.6, wobble=0.45, edge_km=0.5)),
    ("E. A lonely patch of reef on a drowned ridge out on the ocean side, with (where the reef rule allows) one sand islet for the"
     " seabirds: Isla Aves on the Aves Ridge; Tromelin",
     0.660, 6.0, dict(name="seabird_bank", kind="bank", area_km2=4.5, elong=2.2, turn_deg=30, depth_m=-33, top_m=-3.2, lobes_km=0.25, wobble=0.35, edge_km=0.4)),
    ("B. A butterfly island: a volcano wing and a limestone wing joined by a low neck, reef lagoons in the two notches. Two halves of"
     " different rock in one island (a limestone plateau and volcanic hills): Guam. The wings and the mangrove neck: Guadeloupe. The"
     " narrow isthmus: Taravao on Tahiti",
     0.710, 0.0, dict(name="wing_lagoon", kind="bank", area_km2=27, elong=1.3, turn_deg=90, depth_m=-33, top_m=-3.2, lobes_km=0.5, wobble=0.35, edge_km=0.5)),
    (None, 0.712, -1.6, dict(name="wing_fire", kind="volcano", area_km2=9.5, elong=1.4, turn_deg=8, summit_m=640, age_myr=0.25, peak=0.4, domes=2,
                              ribs=0.07, lobes=0.24)),
    (None, 0.708, 1.8, dict(name="wing_lime", kind="limestone", area_km2=6.5, elong=1.5, turn_deg=-10, top_m=85, rim=0.35, ragged=0.4, floor_m=-33,
                             age_myr=0.3, terraces_m=28, shelf_km=0.5)),
    ("O. An old worn volcano, low and dry, inside a wide ring of reef. A worn-down volcano with a scalloped shore: Antigua. An old"
     " island inside a broad barrier lagoon: Mayotte. A cove every few hundred metres waits for a finer level",
     0.762, 7.6, dict(name="old_reef", kind="bank", area_km2=27, elong=1.5, turn_deg=-30, depth_m=-36, top_m=-90, lobes_km=0.5, wobble=0.4, edge_km=0.5)),
    (None, 0.765, 7.2, dict(name="old_hills", kind="volcano", area_km2=6.5, elong=1.3, turn_deg=-30, summit_m=380, concave=0.6, floor_m=-36, age_myr=0.9,
                            lobes=0.32, shelf_km=0.3, ribs=0.1, runoff_share=0.45, rock=BASALT)),
    ("R. The chain's own big island: a long rainforest ridge of several volcanoes with a collapse amphitheatre on its inner side."
     " Several volcanoes and rain forest: Dominica. A long ridge of vents: Sao Jorge in the Azores (its lava-delta flats, the fajas,"
     " wait for a finer level). The amphitheatre: the Caldera de Taburiente on La Palma. A dome field: Tanna in Vanuatu",
     0.800, 0.0, dict(name="rain", kind="volcano", area_km2=30, elong=2.5, turn_deg=-8, summit_m=920, age_myr=0.15, peak=0.3, domes=4, ribs=0.07,
                      lobes=0.24, collapse=[55, 21, 0.3])),
    # ---- north of the coral line again
    ("Q. A broken ring of islands round a flooded caldera, with a young cone growing in the middle. The cliff-walled ring in unequal"
     " pieces: Santorini. One long crescent facing a live cone: Lonthor and Gunung Api in the Banda Islands. The growing child:"
     " Anak Krakatau",
     0.940, 2.2, dict(name="ring", kind="volcano", area_km2=7.0, elong=1.0, summit_m=420, concave=0.8, floor_m=-420, age_myr=0.06, crater=[1.5, 660],
                      collapse=[250, 30, 0.5], lobes=0.13, ribs=0.03, shelf_km=0.4)),
    (None, 0.940, 2.2, dict(name="ring_child", kind="volcano", area_km2=0.5, elong=1.1, summit_m=140, concave=1.6, floor_m=-230, age_myr=0.003,
                            fresh=[0.7, 20], lobes=0.1, shelf_km=0.1, ribs=0.0)),
    ("G. Two narrow rock islets trailing off toward South-west. A string of bare narrow islands off a big volcanic island:"
     " the Desertas off Madeira. Unequal sizes and gaps: the Farallon Islands",
     0.995, 1.5, dict(name="tail_long", kind="volcano", area_km2=1.3, elong=3.0, turn_deg=80, summit_m=210, concave=0.8, floor_m=-150, age_myr=0.3,
                      lobes=0.3, shelf_km=0.8, ribs=0.02, rock=BASALT)),
    (None, 1.000, -1.3, dict(name="tail_mid", kind="volcano", area_km2=0.8, elong=2.0, turn_deg=105, summit_m=150, concave=0.9, floor_m=-300, age_myr=0.3,
                             lobes=0.3, shelf_km=0.85, ribs=0.0, rock=BASALT)),
    # C is written last on purpose: one random stream runs through all the stations of a chain, so changing the number of vents of
    # one island (its area or elong) re-rolls the vents of every island written after it. Nothing comes after this one.
    ("C. A stout island with a drowned crater for a harbour, open to the lee. At 128 m it is a deep cove, not a closed basin: the"
     " narrow entrance waits for a finer level. A drowned crater harbour: Pago Pago on Tutuila. The narrow entrance into a round"
     " crater bay: Neptune's Bellows at Deception Island. The anchorage under a volcano: Banda Neira",
     0.880, -2.4, dict(name="harbour", kind="volcano", area_km2=9.5, elong=1.0, summit_m=520, floor_m=-260, age_myr=0.2, crater=[0.6, 620],
                      collapse=[250, 18, 0.65], ribs=0.06, lobes=0.26, shelf_km=0.45)),
]
# D's islets and rocks, scattered over the drowned range's platform among its four islands
SWARM = dict(share=[0.565, 0.675], count=20, area_km2=[0.03, 0.35], power=0.6, scatter_km=1.5, off_km=0.0, gap_km=0.25, elong=[1.3, 3.5],
             turn_sd_deg=28, summit_m=[25, 170], concave=[0.5, 1.1], age_myr=[0.1, 0.3], lobes=0.3, shelf_km=0.2, rock=BASALT)

# ---------------------------------------------------------------------------------------------------------------
# The atoll trail. (note, km from the old end, km to the right-hand side looking along the trail, station).
# layout.yaml gives a straight line; a real hotspot trail wanders and its islands sit a few km either side of it
# (the Society Islands; the bend of the Hawaii-Emperor chain), so the line is bent by up to 1.6 km and the stations staggered.
BEND = [(0, 0.0), (20, 1.6), (40, 0.6), (60, -1.4), (77.5, -0.4)]        # km along, km sideways (east-south-east is plus)
TRAIL = [
    ("A drowned bank, too far north and too deep for coral: a guyot. The Emperor Seamounts north of Midway; Darwin Guyot",
     0.0, 0.0, dict(name="guyot_old", kind="bank", area_km2=15, elong=1.6, turn_deg=25, depth_m=-150, reef=False, lobes_km=0.7, wobble=0.4, edge_km=1.0, drop_m_km=300)),
    ("A second drowned bank, shallower, where coral lost the race with the sinking floor: the drowned atolls of the Chagos Bank",
     6.5, -1.6, dict(name="guyot_young", kind="bank", area_km2=8, elong=1.3, turn_deg=-40, depth_m=-68, reef=False, lobes_km=0.5, wobble=0.4, edge_km=0.8, drop_m_km=350)),
    ("A tiny table reef, its lagoon filled to a shallow sand flat: Rose Atoll in Samoa; Kure, the northernmost atoll on Earth",
     13.0, 1.3, dict(name="atoll_tiny", kind="bank", area_km2=2.8, elong=1.25, turn_deg=20, depth_m=-33, top_m=-3.2, lobes_km=0.2, wobble=0.3, edge_km=0.35)),
    ("A small atoll, longer than wide: Midway; Palmerston in the Cook Islands",
     21.0, -1.2, dict(name="atoll_small", kind="bank", area_km2=8.5, elong=1.7, turn_deg=45, depth_m=-34, top_m=-90, lobes_km=0.3, wobble=0.35, edge_km=0.4)),
    ("A large atoll with a deep lagoon and a bent outline: Rangiroa in the Tuamotus; the boomerang of Kwajalein",
     30.5, 1.6, dict(name="atoll_great", kind="bank", area_km2=48, elong=1.9, turn_deg=-25, depth_m=-42, top_m=-90, lobes_km=0.8, wobble=0.45, edge_km=0.6)),
    ("An atoll with sand islets on its windward rim (thrown up by the reef rule): the motu of Tikehau and Fakarava; Tarawa",
     39.5, -2.2, dict(name="atoll_motu", kind="bank", area_km2=20, elong=1.4, turn_deg=60, depth_m=-36, top_m=-90, lobes_km=0.5, wobble=0.4, edge_km=0.5)),
    ("A lagoon ring with one small rock left of its volcano: Clipperton and its rock; the last basalt stack of Aitutaki",
     47.5, 1.0, dict(name="atoll_rock", kind="bank", area_km2=15, elong=1.3, turn_deg=-15, depth_m=-38, top_m=-90, lobes_km=0.45, wobble=0.4, edge_km=0.5)),
    (None, 47.9, 0.6, dict(name="last_rock", kind="volcano", area_km2=0.5, elong=1.4, summit_m=110, concave=1.5, floor_m=-36, age_myr=0.05, lobes=0.2,
                           shelf_km=0.1, ribs=0.0, rock=BASALT)),
    ("A high island inside a barrier reef, with a smaller second island in the same lagoon. The peak in its lagoon: Bora Bora. Two"
     " islands sharing one lagoon: Raiatea and Tahaa. A bay where the old crater was breached: Bora Bora's Faanui",
     56.0, 0.0, dict(name="barrier_reef", kind="bank", area_km2=36, elong=1.4, turn_deg=30, depth_m=-36, top_m=-90, lobes_km=0.55, wobble=0.4, edge_km=0.5)),
    (None, 56.6, 0.5, dict(name="barrier_peak", kind="volcano", area_km2=5.2, elong=1.5, turn_deg=40, summit_m=520, concave=1.3, floor_m=-36, age_myr=0.5,
                           lobes=0.3, shelf_km=0.25, ribs=0.09, collapse=[250, 24, 0.3], rock=BASALT)),
    (None, 53.7, -1.5, dict(name="barrier_twin", kind="volcano", area_km2=1.3, elong=1.3, summit_m=230, concave=1.0, floor_m=-36, age_myr=0.5, lobes=0.3,
                            shelf_km=0.2, ribs=0.06, rock=BASALT)),
    ("A high island with a fringing reef close under its shore and two deep bays on one side. The round high island and its narrow"
     " reef flat: Rarotonga. The twin bays: Cook's Bay and Opunohu on Moorea. Radial ridges and valleys: Kosrae. (Tahiti's two-volcano"
     " figure is already used by the big Kostati island, so it is not repeated here)",
     65.0, 0.5, dict(name="high_fringe", kind="bank", area_km2=35, elong=1.25, turn_deg=10, depth_m=-33, top_m=-3.2, lobes_km=0.35, wobble=0.3, edge_km=0.4)),
    (None, 65.0, 0.5, dict(name="high", kind="volcano", area_km2=24, elong=1.25, turn_deg=10, summit_m=980, concave=1.1, age_myr=0.25, peak=0.5, domes=1,
                           ribs=0.09, lobes=0.25, collapse=[15, 20, 0.3])),
    ("A small live cone, the hotspot's newest island: Mehetia, the young end of the Society Islands",
     72.5, -1.5, dict(name="live", kind="volcano", area_km2=1.3, elong=1.1, summit_m=430, concave=1.8, age_myr=0.004, lobes=0.1, crater=[0.18, 50],
                      fresh=[0.6, 25], shelf_km=0.15, ribs=0.02)),
    ("An undersea volcano that has not reached the surface: Macdonald Seamount; Kamaehuakanaloa off Hawaii. layout.yaml puts it at"
     " 78 km, which needs the frame to reach y = 136; it is pulled in to 76.5 km so that its whole foot is on the map (frame ends y = 133)",
     76.5, 0.3, dict(name="seamount", kind="bank", area_km2=1.2, elong=1.2, depth_m=-60, reef=False, lobes_km=0.2, wobble=0.3, edge_km=0.3, drop_m_km=500,
                     rock=BASALT)),
]
BOXES = {"kostati_chain": [-66, 20, 26, 80], "trail": [56, 100, 50, 133]}


# ---------------------------------------------------------------------------------------------------------------
def flow(v):
    """A value as one-line YAML."""
    if isinstance(v, dict):
        return "{" + ", ".join(f"{k}: {flow(x)}" for k, x in v.items()) + "}"
    if isinstance(v, (list, tuple)):
        return "[" + ", ".join(flow(x) for x in v) + "]"
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, float):
        return repr(round(v, 2))
    return str(v)


def comment(note, indent="      "):
    """A long note as comment lines no wider than about 140 characters."""
    words, lines, line = ("PROPOSAL. " + note).split(), [], ""
    for w in words:
        if len(line) + len(w) > 128:
            lines.append(line)
            line = ""
        line = (line + " " + w).strip()
    return "".join(f"{indent}# {x}\n" for x in lines + [line])


def stations(rows, at, off):
    out = ""
    for note, a, b, st in rows:
        if note:
            out += comment(note)
        d = dict(name=st["name"], kind=st["kind"], at_km=round(float(at(a)), 1))
        if off(b):
            d["off_km"] = round(float(off(b)), 2)
        d.update({k: v for k, v in st.items() if k not in ("name", "kind")})
        out += f"      - {flow(d)}\n"
    return out


def block():
    length = float(np.hypot(*np.diff(curve(PATH, step_km=0.25), axis=0).T).sum())
    side = np.array([DIRECTION[1], -DIRECTION[0]])                         # east-south-east of the trail
    trail = [(OLD_END + d * DIRECTION + s * side).round(2).tolist() for d, s in BEND]
    sw = dict(span_km=[round(SWARM["share"][0] * length, 1), round(SWARM["share"][1] * length, 1)], **{k: v for k, v in SWARM.items() if k != "share"})
    t = f"  {A}\n"
    t += ("  # Everything between these two marks is a PROPOSAL and is rewritten by the builder: change the builder, not these lines.\n"
          "  # It replaces the old chains `arc` and `grenadines` (the Lesser Antilles copy; kept in studies/layout/double_ring/old_arc_chain.yaml).\n"
          "  # The comment above `chains:` about the Lesser Antilles and the +90 degree turn describes that old arc, not this block.\n"
          "  # All islands keep `land: arc`. Bearings (collapse, apron, fresh) are plain compass bearings on the map.\n"
          "  - name: kostati_chain           # the inner ring: a hooked row from East's south tip to South-west's, every island a different kind\n"
          "    land: arc\n"
          f"    line: {flow(PATH)}\n"
          "    floor_m: -520\n    lobes: 0.22\n    runoff_share: 0.6\n"
          "    shelf_km: 0.35                # waves behind coral cut only a narrow shelf; the cool north-east limb sets more\n"
          "    ribs: 0.05\n    rock: {units: [limestone, clay], thick: [190, 25]}\n    stations:\n")
    t += stations(CHAIN, lambda s: s * length, lambda o: -o)                # the model's off_km is plus on the inner (right-hand) side
    t += ("  - name: kostati_islets          # the islets and rocks of the drowned range D, scattered by rule over its platform (PROPOSAL)\n"
          "    land: arc\n"
          f"    line: {flow(PATH)}\n"
          "    floor_m: -38\n    runoff_share: 0.7\n"
          f"    swarm: {flow(sw)}\n")
    t += ("  - name: atoll_trail             # a hotspot trail on the open ocean plate, old and drowned in the north, alive in the south (PROPOSAL)\n"
          "    land: arc\n"
          f"    line: {flow(trail)}\n"
          "    floor_m: -900\n    lobes: 0.22\n    runoff_share: 0.6\n    shelf_km: 0.3\n    ribs: 0.05\n    stations:\n")
    t += stations(TRAIL, lambda km: km, lambda o: o)
    return t + f"  {Z}\n"


def main():
    text = CFG.read_text()
    start = text.find("\n  - name: arc ")
    if start >= 0:                                                         # first run: cut the old arc out and keep it
        end = text.index(END_OF_CHAINS)
        old = text[start + 1:end]
        assert "name: grenadines" in old and old.count("\n  - name: ") == 1, "the old arc is not where it was expected"
        KEEP.write_text("# The old island arc, cut out of config/planet.yaml by build_kostati_chain.py and kept so that nothing is lost.\n"
                        "# It copied the Lesser Antilles in order, spacing and relative size; Nick rejected that on 17 December 2026.\n"
                        "# These two entries sat under `chains:`; `*arc_line` is the line of the sea-floor area `arc_ridge`.\n" + old)
        text = text[:start + 1] + text[end:]
    text = re.sub(r"[ ]*" + re.escape(A) + r".*?" + re.escape(Z) + r"\n", "", text, flags=re.S)      # drop this builder's old block
    assert text.count(END_OF_CHAINS) == 1 and text.split(END_OF_CHAINS)[0].endswith("\n")
    text = text.replace(END_OF_CHAINS, block() + END_OF_CHAINS)
    for name in BOXES:                                                     # the two run boxes, after the big island's
        text = re.sub(r"    " + name + r": \[.*\n", "", text)
    anchor = re.search(r"    kostati: \[.*\n", text)
    assert anchor, "run.boxes.kostati not found"
    lines = "".join(f"    {n}: {flow(b)}".ljust(38) + f" # {note} (PROPOSAL)\n" for (n, b), note in
                    zip(BOXES.items(), ("the Kostati chain with the big island", "the atoll trail")))
    text = text[:anchor.end()] + lines + text[anchor.end():]
    CFG.write_text(text)
    n = lambda rows: (sum(1 for r in rows if r[0]), len(rows))
    print("wrote the Kostati chain: %d islands or groups from %d stations, and a swarm of %d" % (*n(CHAIN), SWARM["count"]))
    print("wrote the atoll trail: %d places from %d stations" % n(TRAIL))


# ---------------------------------------------------------------------------------------------------------------
# The proof pictures. (station the label points at, label, km east of it, km south of it)
MARKS = {
    "kostati_chain": [("hook_body", "L low limestone hook", 2.5, -3.0), ("flat", "F flat table", 0.5, 3.2), ("cone", "V young cone", 2.5, 2.5),
                      ("cone_rock", "S rock", 1.8, -1.6), ("range_bank", "D drowned range", 1.0, 5.5), ("keys_bank", "K keys bank", 3.5, -4.5),
                      ("seabird_bank", "E seabird reef", -3.0, 3.0), ("wing_lagoon", "B butterfly", -1.0, 6.5), ("old_hills", "O old volcano in reef", -9.0, 5.0),
                      ("rain", "R rainforest ridge", -15.0, 2.0), ("harbour", "C crater cove", 1.5, -4.0), ("ring", "Q broken ring", -4.5, -4.5),
                      ("tail_mid", "G rock tail", -2.5, -3.5)],
    "atoll_trail": [("guyot_old", "1 drowned bank, 105 m down", -19.0, 0.0), ("guyot_young", "2 drowned bank, 60 m down", -20.0, 2.0),
                    ("atoll_tiny", "3 table reef", 2.5, -1.0), ("atoll_small", "4 small atoll", 3.0, 0.0), ("atoll_great", "5 great atoll", 4.0, 0.5),
                    ("atoll_motu", "6 atoll with keys", 4.0, 0.5), ("atoll_rock", "7 lagoon ring and last rock", 4.0, 0.5),
                    ("barrier_reef", "8 peak inside a barrier reef", 5.5, 0.5), ("high", "9 high island, fringing reef", 5.0, 0.5),
                    ("live", "10 live cone", 2.5, 0.5), ("seamount", "11 undersea volcano", 2.5, 1.0)],
}


def proof():
    """Two pictures of the two box runs, drawn with the model's own map code, with every island named."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.patheffects as pe
    import matplotlib.pyplot as plt
    from sim import maps
    from sim.grid import Grid
    from sim.tectonics import Design, load_config

    cfg = load_config()
    names = list(cfg["rock"]["units"])
    where = {i["name"]: (i["x"], i["y"]) for i in Design(Grid.load(), cfg).islands}
    halo = [pe.withStroke(linewidth=2.5, foreground="#0b1d33")]

    def crop(d, bx):
        dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
        c0, c1 = [max(int((v * 1000 - x0) / dx), 0) for v in bx[:2]]
        r0, r1 = [max(int((v * 1000 - z0) / dx), 0) for v in bx[2:]]
        g = {k: d[k][r0:r1, c0:c1] for k in ("h", "sed", "q", "surf", "ocean", "rain", "temp", "units", "lat")}
        return g, dx

    def draw(ax, d, bx, chain=None, relief=False, size=8):
        g, dx = crop(d, bx)
        im = (maps.relief(g["h"], g["ocean"], dx, q=g["q"], surf=g["surf"]) if relief else
              maps.natural(g["h"], g["ocean"], g["rain"], g["temp"], g["q"], g["surf"], dx, sed=g["sed"], units=g["units"], unit_names=names, lat=g["lat"]))
        ax.imshow(np.clip(im, 0, 1), extent=[bx[0], bx[1], bx[3], bx[2]], interpolation="bilinear")
        ax.set_xlabel("km east", fontsize=8)
        ax.set_ylabel("km south", fontsize=8)
        ax.tick_params(labelsize=7)
        for st, label, ex, sy in MARKS.get(chain, []):
            x, y = where[f"{chain}_{st}"]
            if bx[0] < x + ex < bx[1] and bx[2] < y + sy < bx[3]:
                ax.annotate(label, (x, y), (x + ex, y + sy), color="white", fontsize=size, path_effects=halo, va="center",
                            arrowprops=dict(arrowstyle="-", color="white", lw=0.6, alpha=0.7))

    def save(fig, name):
        out = HERE / name
        fig.savefig(out)
        plt.close(fig)
        if out.stat().st_size > 1.1e6:                                     # the pictures in git stay under 1.2 MB: fewer colours, same pixels
            from PIL import Image
            Image.open(out).convert("RGB").quantize(colors=256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE).save(out, optimize=True)
        print("saved %s, %.2f MB" % (out, out.stat().st_size / 1e6))

    d = np.load("out/planet/L0_128_kostati_chain.npz", allow_pickle=True)
    fig = plt.figure(figsize=(15, 16.6), dpi=110)
    gs = fig.add_gridspec(2, 2, height_ratios=[54 / 86 * 15, 36 / 44 * 9.3], width_ratios=[44, 24], left=0.045, right=0.99, top=0.955, bottom=0.03,
                          hspace=0.1, wspace=0.1)
    ax = fig.add_subplot(gs[0, :])
    draw(ax, d, BOXES["kostati_chain"], "kostati_chain")
    ax.annotate("M the big island Kostati\n(not touched by this builder)", (-4, 66), (2, 75.5), color="white", fontsize=8, path_effects=halo, va="center",
                arrowprops=dict(arrowstyle="-", color="white", lw=0.6, alpha=0.7))
    ax.text(-65, 28, "East's south tip is off the top right; South-west is the land at the left edge", color="white", fontsize=8, path_effects=halo)
    ax.set_title("the whole box, from above (the model's own colouring)", fontsize=10)
    ax = fig.add_subplot(gs[1, 0])
    draw(ax, d, [-62, -18, 44, 80], "kostati_chain", size=8)
    ax.set_title("the west limb, closer", fontsize=10)
    ax = fig.add_subplot(gs[1, 1])
    draw(ax, d, [-2, 22, 28, 64], "kostati_chain", size=8)
    ax.set_title("the north-east limb, closer", fontsize=10)
    fig.suptitle("The Kostati chain after a 128 m model run of its box. A PROPOSAL. Every island a different kind; letters are layout.yaml's kinds",
                 fontsize=12)
    save(fig, "kostati_chain_proof.png")

    d = np.load("out/planet/L0_128_trail.npz", allow_pickle=True)
    fig, axs = plt.subplots(1, 2, figsize=(13.5, 12.2), dpi=110)
    draw(axs[0], d, BOXES["trail"], "atoll_trail")
    axs[0].set_title("from above (the model's own colouring)", fontsize=10)
    draw(axs[1], d, BOXES["trail"], relief=True)
    axs[1].set_title("height and rivers", fontsize=10)
    fig.suptitle("The atoll trail after a 128 m model run of its box. A PROPOSAL. Old and drowned in the north, alive in the south", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.965])
    save(fig, "atoll_trail_proof.png")


if __name__ == "__main__":
    proof() if sys.argv[1:] == ["proof"] else main()
