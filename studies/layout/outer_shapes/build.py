"""Outer-shape options for the four main lands, written into config/planet.yaml. A PROPOSAL (Nick, 17 December: "Build all of them").

Every piece is given in world km, where it should come out on the map, read off the whole-map run of commit a3b6825.
The builder shows the design at x + warp(x), so each point is written at x + the widest part of that warp.
Islands and bays are irregular outlines (blob, eel, wobble below), never ovals: the first build's ovals looked stamped on.
Usage, from the repository root: python3 studies/layout/outer_shapes/build.py
It rewrites only its own blocks, between the lines "# >>> outer shapes" and "# <<< outer shapes", and three single
values named at the bottom of this file. Run it again after changing a piece.

What the whole-map model cannot hold, so is NOT built here (left for the brief's "coasts and reefs" step):
sand bars, spits and deltas (E2, E4's spit, E7, W4, N2's hook), S3's lava islets and crater crescent (Molokini is 0.5 km
across), New Vanton's strait and harbour islands (the 20 m harbour rebuild) and anything else thinner than about 0.8 km.
Lessons from the runs (17 December):
- water stays open only if it is at least about 1.5 km wide and sinks fast (0.055 mm/yr); below a mountain coast it also
  needs kept_share well under 1, or the rivers fill it with hundreds of metres of sediment and it ends as mud flats;
- waves cut every exposed shore back by about half a km (more in weak rock), so an island is drawn about 1.2 km wider
  than it should end up, and in hard rock; islands of weak beds or drift do not last at this level;
- the long run has the sea 30 m lower than today, so ground that ends under about 30 m of relief is drowned and then planed
  off by waves; a small lowland on an exposed coast needs firm rock and about 0.3 mm/yr of uplift to stay land (0.14 gave
  10 to 60 m of relief and half of it drowned), and hard-rock headlands where it meets the open sea;
- a sunk wedge below mountains fills with 300 to 400 m of sediment whatever kept_share says: rias are made the other way,
  by pushing hard-rock fingers out to sea; a giant flank collapse wider than about 20 degrees eats a whole cape;
- volcano vents need the warp, as provinces do;
- straight-sided sunk blocks show as dark rectangles on the sea floor: give water a wandering outline, a soft edge
  (edge_km 0.7 to 2) and a start no deeper than the sea around it.
- (18 December) pieces that all point the same way read as stamped on even when their sizes differ: mix directions,
  with at least one piece lying along the coast; and the harbour below a river needs 0.1 mm/yr of sinking, not 0.055.
- (18 December, West's third design, west_coast.py) a mosaic of uneven uplift alone makes no coves: every hollow fills with
  river sand and the shore comes out smooth. Water between hills stays only where the ground sinks (a sunk piece under
  the land pieces). W() undoes only the widest warp and missed the run by up to 2.5 km on West's coast; west_coast.py
  writes its points through the run's whole warp instead. Land edges must be sharp (edge_km 0.3 to 0.4) or a 1 to 2 km
  inlet is blended away. Side valleys and rias narrower than about 2 km fill with river flats at 64 m.
"""
import pathlib, re, sys
import numpy as np
sys.path.insert(0, ".")

CFG = pathlib.Path("config/planet.yaml")
A, Z = "# >>> outer shapes (PROPOSAL, written by studies/layout/outer_shapes/build.py)", "# <<< outer shapes"
text = CFG.read_text()
text = re.sub(r"\n[ ]*" + re.escape(A) + r".*?" + re.escape(Z) + r"\n", "\n", text, flags=re.S)      # drop the old blocks
CFG.write_text(text)                                                 # so the warp below is read from a config without them


from studies.layout.shapes import W, P, blob, eel, wobble      # noqa: E402  (after the old blocks are dropped)


SINK = -0.055                     # a block that stays water, mm/yr
LIME = "{units: [limestone, shale], thick: [160, 110], folds: [3.2, 180, 60]}"
HARDLIME = "{units: [limestone, shale], thick: [260, 40], folds: [3.2, 120, 60]}"
TILL = "*lowland_beds"
ROCKY = ["start_rough_m: 30", "rough: [0.7, 1.5]"]          # lumpy ground, so each island's shore is its own
SOFT = ["rough: [0.5, 4.0]"]                               # an uneven floor under sunk water
# (name, land, outline, uplift, start_m or None, edge_km, rock, extra yaml lines, comment)
# ------------------------------------------------------------------ WEST's windward coast (third design, 18 December)
MIXED = "{units: [greywacke, shale], thick: [70, 40], folds: [4.0, 80, 60], bodies: {unit: granite, size_km: 2.6, above: 0.25}}"
HARD = "{units: [granite], thick: [100], bodies: {unit: greywacke, size_km: 2.0, above: 0.5}}"
from studies.layout.outer_shapes import west_coast      # noqa: E402
WEST_COAST = west_coast.pieces(MIXED, HARD, SOFT)
from studies.layout.outer_shapes import west_lee      # noqa: E402   PROPOSAL: the trunk river on West's dry side (WT_PROPOSAL=0 leaves it out)
WEST_LEE = west_lee.pieces()


PIECES = [
    # ------------------------------------------------------------------ WEST
    # West's windward coast, third design (18 December, PROPOSAL). Nick on the second: "the finger harbors feel less like
    # fingers and more... idk natural to life? I don't love them rn"; asked which way, he chose a mix of all three: the
    # coast pushed out with fat, uneven land; New Vanton's harbour a branching drowned valley with a narrows and a basin
    # behind (Halifax, Sydney), opening into a wide island-dotted bay (Boston), sheltered by one big offshore island
    # (Long Island, Vancouver Island). The pieces before were long even-width strips lying side by side.
    # Texture comes from causes, not outlines: the new ground is hilly, of mixed hard and soft rock, rising at uneven
    # rates, so its rivers cut valleys at the low sea and the last rise drowns them into coves and rias, and the hard
    # knobs stand as headlands and islands. Drawn sunk water only where the city needs it: the harbour's channel and basin.
    *WEST_COAST,
    *WEST_LEE,
    ("west_sound_1", "west", eel("snd1", [(-47.2, -33.2), (-49.6, -31.6), (-52.2, -30.6)], [2.8, 2.1, 1.5], 0.3, (False, True)), SINK, -35, 0.9, TILL, SOFT, "W3: sounds biting into the sheltered east coast. Puget Sound, Hood Canal"),
    ("west_sound_2", "west", eel("snd2", [(-46.8, -22.8), (-50.0, -21.4), (-53.2, -21.8)], [3.0, 2.3, 1.5], 0.3, (False, True)), SINK, -35, 0.9, TILL, SOFT, None),
    ("west_sound_3", "west", eel("snd3", [(-47.4, -12.8), (-49.4, -13.4), (-51.6, -12.8)], [2.4, 1.9, 1.4], 0.3, (False, True)), SINK, -35, 0.9, TILL, SOFT, None),
    ("west_isle_1", "west", eel("wi1", [(-44.9, -33.6), (-44.0, -31.2), (-43.9, -28.8)], [1.8, 3.1, 1.9], 0.4), 0.04, 100, 0.6, "*basement", ROCKY, "W3: wooded rock islands on the inner-sea side, one big, the rest small. The San Juan Islands, Chiloe's inner archipelago"),
    ("west_isle_2", "west", blob("wi2", -42.3, -25.2, 1.7, 1.2, 60, 0.38), 0.04, 90, 0.5, "*basement", ROCKY, None),
    ("west_isle_3", "west", eel("wi3", [(-44.0, -21.0), (-44.9, -19.2), (-44.6, -17.2)], [1.5, 2.5, 1.5], 0.4), 0.04, 95, 0.6, "*basement", ROCKY, None),
    ("west_isle_4", "west", blob("wi4", -42.1, -14.9, 1.2, 0.9, 110, 0.38), 0.04, 85, 0.5, "*basement", ROCKY, None),
    ("west_isle_5", "west", blob("wi5", -41.0, -29.9, 1.0, 0.8, 40, 0.38), 0.04, 80, 0.4, "*basement", ROCKY, None),
    ("west_isle_6", "west", blob("wi6", -42.4, -21.9, 0.8, 0.6, 150, 0.38), 0.04, 80, 0.4, "*basement", ROCKY, None),
    # ------------------------------------------------------------------ EAST
    ("east_rift_gulf", "east", wobble("gulf", [(43.6, 24.5), (48.8, 24.0), (48.4, 17), (47.6, 10), (46.8, 3), (45.9, -3.5), (45.1, -5), (44.4, -3.5), (44.5, 3), (44.4, 10), (43.9, 17)], 0.6, 6), SINK, -55, 2.0, TILL, SOFT,
     "E1: a long sunk gulf up the eastern lowland; the east range becomes a peninsula. The Gulf of California, the Gulf of Corinth"),
    ("east_dalmatia_1", "east", eel("d1", [(-11.8, 16.6), (-10.4, 20.5), (-8.6, 23.4), (-7.2, 25.8)], [1.8, 2.8, 2.6, 1.6], 0.3), 0.05, 200, 0.5, HARDLIME, ["runoff_share: 0.5"] + ROCKY, "E3: long limestone islands where the alpine folds run out to sea. Brac, Hvar, the Kornati"),
    ("east_dalmatia_2", "east", eel("d2", [(-15.2, 20.6), (-14.2, 23.4), (-12.4, 26.4)], [1.8, 2.6, 1.8], 0.3), 0.05, 180, 0.5, HARDLIME, ["runoff_share: 0.5"] + ROCKY, None),
    ("east_dalmatia_3", "east", eel("d3", [(-8.6, 12.2), (-7.6, 14.6), (-6.6, 16.8)], [1.6, 2.4, 1.6], 0.3), 0.05, 190, 0.5, HARDLIME, ["runoff_share: 0.5"] + ROCKY, None),
    ("east_dalmatia_4", "east", blob("d4", -12.9, 18.2, 1.0, 0.75, 65, 0.35), 0.05, 160, 0.4, HARDLIME, ["runoff_share: 0.5"], None),
    ("east_chalk_isle", "east", blob("chalk", 31, -51, 4.3, 2.3, -8, 0.24), 0.07, 160, 0.6, "{units: [limestone, chalk, clay], thick: [40, 170, 30], dip: [350, 28]}", ["runoff_share: 0.4"] + ROCKY,
     "E4: a chalk island off the north coast. The Isle of Wight"),
    ("east_dome_bay", "east", blob("domebay", 61.3, 5.3, 2.3, 2.6, 0, 0.25), SINK, -40, 0.8, "*granite", SOFT, "E5: a round bay behind a narrow mouth in granite. Guanabara Bay at Rio"),
    ("east_dome_mouth", "east", eel("domemouth", [(62.6, 4.2), (64.0, 3.7), (65.6, 3.6)], [1.7, 1.5, 2.0], 0.2, (False, False)), SINK, -40, 0.6, "*granite", [], None),
    ("east_dome_1", "east", blob("dome1", 66.6, 2.2, 0.6, 0.5, 30, 0.3), 0.05, 190, 0.3, "*granite", [], "E5: granite dome islets outside the bay. The Sugarloaf, the Cagarras"),
    ("east_dome_2", "east", blob("dome2", 67.0, 5.6, 0.45, 0.4, 0, 0.3), 0.05, 140, 0.3, "*granite", [], None),
    ("east_finger_1", "east", eel("ef1", [(51.0, 21), (50.6, 25.5), (49.4, 29.5)], [3.6, 3.0, 2.0], 0.38, (False, True)), 0.06, 170, 0.6, LIME, ["runoff_share: 0.5", "rough: [0.9, 2.0]", "start_rough_m: 30"], "E6: three unequal limestone fingers, fanned out, on the dry south-east corner. Halkidiki, the Mani"),
    ("east_finger_2", "east", eel("ef2", [(55.4, 21), (56.2, 26), (57.6, 31), (58.2, 34.5)], [3.8, 3.2, 2.8, 2.0], 0.38, (False, True)), 0.06, 190, 0.6, LIME, ["runoff_share: 0.5", "rough: [0.9, 2.0]", "start_rough_m: 30"], None),
    ("east_finger_3", "east", eel("ef3", [(60.0, 19.5), (63.0, 22.5), (66.5, 24.5)], [3.6, 3.0, 2.2], 0.38, (False, True)), 0.06, 170, 0.6, LIME, ["runoff_share: 0.5", "rough: [0.9, 2.0]", "start_rough_m: 30"], None),
    # ------------------------------------------------------------------ NORTH
    ("north_wall_1", "north", eel("nw1", [(-88.2, -66.0), (-88.8, -63.6), (-88.6, -61.4)], [1.2, 2.0, 1.3], 0.4), 0.03, 430, 0.4, "*north_basement", ROCKY, "N1: a wall of jagged islands off the west coast, big and small. Lofoten"),
    ("north_wall_2", "north", blob("nw2", -90.4, -73.0, 1.0, 0.7, 80, 0.4), 0.03, 300, 0.3, "*north_basement", ROCKY, None),
    ("north_wall_3", "north", eel("nw3", [(-89.0, -79.2), (-88.6, -77.0), (-87.6, -74.8)], [1.3, 2.1, 1.4], 0.4), 0.03, 460, 0.4, "*north_basement", ROCKY, None),
    ("north_wall_4", "north", eel("nw4", [(-87.0, -83.6), (-86.0, -82.0), (-85.0, -80.6)], [1.0, 1.6, 1.1], 0.4), 0.03, 380, 0.4, "*north_basement", ROCKY, None),
    ("north_wall_5", "north", blob("nw5", -89.7, -69.4, 0.6, 0.45, 20, 0.4), 0.03, 240, 0.25, "*north_basement", [], None),
    ("north_wall_6", "north", blob("nw6", -87.6, -71.6, 0.5, 0.4, 100, 0.4), 0.03, 200, 0.25, "*north_basement", [], None),
    ("north_tail_sound", "north", eel("tail", [(-45.6, -48.9), (-41.2, -47.3), (-36.4, -45.6)], [1.5, 1.8, 2.2], 0.3, (True, False)), -0.035, -35, 1.0, "{units: [sandstone, shale], thick: [80, 170], dip: [110, 30]}", SOFT,
     "N2: a sound cut into the low tail. Denmark's Limfjord"),
]
# South-west is built of volcano piles, which a sunk block cannot cut, so its shapes are flank collapses and new small vents
VENTS = [
    # S3's lava islets came out as sand bars or pale shoals in three tries, so none is built at this level
    # S4 (18 December, PROPOSAL): the 64 m run drew the south-east coast as two long straight sides meeting in a sharp point,
    # where the main shield's cones meet. Young lava fields and cinder cones set on that coast build lobes and bights, as
    # Montana Roja and Montana Pelada do on Tenerife's south coast and the young lavas do on Lanzarote. Placed in world km
    # through P(), about a km inside today's shore, so each pushes out one lobe.
    ("southwest_lava_1", P(-53.2, 33.4), 260, 6.0, -120, 0.08, ["runoff_share: 0.2"], "S4: a young lava field that pushes a lobe out of the straight south-east coast. Lanzarote's Malpais, Tenerife's Malpais de Guimar"),
    ("southwest_cone_1", P(-59.8, 38.6), 300, 3.5, -100, 0.05, ["shape: strato", "runoff_share: 0.2"], "S4: a cinder cone on the shore with its own small headland. Montana Roja at El Medano on Tenerife"),
    ("southwest_cone_2", P(-63.8, 40.4), 220, 3.0, -100, 0.04, ["shape: strato", "runoff_share: 0.2"], None),
    ("southwest_lava_2", P(-67.2, 41.8), 200, 4.5, -120, 0.1, ["runoff_share: 0.2"], "S4: an older lava field on the south side of the point"),
]

prov = f"\n  {A}\n"
for name, land, pts, up, start, edge, rock, extra, note in PIECES:
    prov += f"  - name: {name}" + (f"   # {note}" if note else "") + f"\n    land: {land}\n    outline: {pts if isinstance(pts, str) else W(pts)}\n    uplift: {up}\n"
    prov += (f"    start_m: {start}\n" if start is not None else "") + f"    edge_km: {edge}\n" + ("" if "after_belts: false" in extra else "    after_belts: true\n") + "".join(f"    {e}\n" for e in extra if e != "after_belts: false") + f"    rock: {rock}\n"
prov += f"  {Z}\n"
vol = f"  {A}\n"
for name, c, summit, radius, floor, age, extra, note in VENTS:
    vol += f"  - name: {name}" + (f"   # {note}" if note else "") + f"\n    land: southwest\n    vents: [[{c[0]}, {c[1]}, 1.0]]\n    summit_m: {summit}\n    radius_km: {radius}\n    floor_m: {floor}\n    age_myr: {age}\n" + "".join(f"    {e}\n" for e in extra)
vol += f"  {Z}\n"


def before(marker, block):
    global text
    assert text.count(marker) == 1, marker
    text = text.replace(marker, block + marker)


def set_value(entry, key, value, note):
    """Change or add one value inside an existing entry, and say so beside it."""
    global text
    m = re.search(r"  - name: " + entry + r"\b.*?\n((?:    .*\n)+)", text); assert m, entry
    body = m.group(1); line = f"    {key}: {value}   # outer shapes (PROPOSAL): {note}\n"
    new = re.sub(r"    " + key + r":.*\n", line, body) if re.search(r"    " + key + r":", body) else body + line
    text = text[:m.start(1)] + new + text[m.end(1):]


before("\nbelts:\n", prov)
before("\n# Island chains.", "\n" + vol.rstrip("\n"))
# three single values in entries that already exist
set_value("east_estuary", "uplift", SINK, "E4, the funnel estuary silted up at -0.02; a faster-sinking block stays open. The Thames, the Gironde")
set_value("southwest_main", "collapse", "[58, 18, 0.45]", "S2, one giant flank collapse facing north-east: a curved bay under high cliffs. El Golfo on El Hierro")
set_value("southwest_old", "collapse", "[200, 30, 0.6]", "S1, a collapse bay at the old shield's south-west, pinching the waist between the two volcanoes. Maui (in part)")
# the new coast hills take the west wind's rain before it reaches the range (2.1 m a year at the summit fell to 1.1 on the
# 64 m region run), so the range wears down less and stood 270 to 390 m higher (0.78 still left it 170 to 270 m high); its uplift is lowered to keep it near 1,600 m
m = re.search(r"(  west_coast_range:\n(?:    .*\n)*?    uplift: )([0-9.]+)(.*\n)", text); assert m
text = text[:m.start(2)] + "0.66" + "   # outer shapes (PROPOSAL): 0.95 before West's coast was pushed out; the new coast hills take its rain" + "\n" + text[m.end(3):]
text = re.sub(r"\n{3,}(  " + re.escape(A) + ")", r"\n\n\1", text)    # re-runs do not pile up blank lines
CFG.write_text(text)
print("wrote", len(PIECES), "provinces,", len(VENTS), "vents and 3 values")
