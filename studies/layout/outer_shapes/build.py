"""Outer-shape options for the four main lands, written into config/planet.yaml. A PROPOSAL (Nick, 17 December: "Build all of them").

Every piece is given in world km, where it should come out on the map, read off the whole-map run of commit a3b6825.
The builder shows the design at x + warp(x), so each point is written at x + warp(x).
Usage, from the repository root: python3 studies/layout/outer_shapes/build.py
It rewrites only its own blocks, between the lines "# >>> outer shapes" and "# <<< outer shapes", and three single
values named at the bottom of this file. Run it again after changing a piece.

What the whole-map model cannot hold, so is NOT built here (left for the brief's "coasts and reefs" step):
sand bars, spits and deltas (E2, E4's spit, E7, W4, N2's hook), S3's half-drowned crater crescent (Molokini is 0.5 km
across) and anything else thinner than about 0.8 km.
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
- volcano vents need the warp, as provinces do.
"""
import pathlib, re, sys
import numpy as np
sys.path.insert(0, ".")
from sim.tectonics import Noise, load_config, Grid

CFG = pathlib.Path("config/planet.yaml")
A, Z = "# >>> outer shapes (PROPOSAL, written by studies/layout/outer_shapes/build.py)", "# <<< outer shapes"
text = CFG.read_text()
text = re.sub(r"\n[ ]*" + re.escape(A) + r".*?" + re.escape(Z) + r"\n", "\n", text, flags=re.S)      # drop the old blocks
CFG.write_text(text)                                                 # so the warp below is read from a config without them
cfg = load_config(); noise = Noise(Grid.load()); MIN = 2.5 * cfg["run"]["levels"][-1][0] / 1000.0


def warp(q):
    q = np.array(q, np.float32); X, Y = q[:, 0].copy(), q[:, 1].copy()
    for amp, wl in cfg["warp_km"]:
        q[:, 0] += amp * noise(f"warp_x_{wl}", X, Y, wl, 2, MIN); q[:, 1] += amp * noise(f"warp_y_{wl}", X, Y, wl, 2, MIN)
    return q


def W(pts, step=0.5):
    q = np.array(pts, np.float32); src = np.vstack([q, q[:1]]); out = []
    for a, b in zip(src[:-1], src[1:]):
        k = max(1, int(np.hypot(*(b - a)) / step)); out += [a + (b - a) * i / k for i in range(k)]
    return "[" + ", ".join("[%.2f, %.2f]" % tuple(r) for r in warp(out)) + "]"


def P(x, y): return [round(float(v), 2) for v in warp([(x, y)])[0]]


def channel(line, width):
    p = np.array(line, float); t = np.gradient(p, axis=0); n = np.stack([-t[:, 1], t[:, 0]], 1) / np.hypot(t[:, 0], t[:, 1])[:, None]
    w = np.broadcast_to(np.asarray(width, float), (len(p),))[:, None] / 2
    return np.vstack([p + n * w, (p - n * w)[::-1]]).tolist()


def oval(x, y, a, b, turn_deg=0.0, k=12):
    """An oval with half-axes a and b km, its long axis turned clockwise on the map from east."""
    th = np.linspace(0, 2 * np.pi, k, endpoint=False); c, s = np.cos(np.deg2rad(turn_deg)), np.sin(np.deg2rad(turn_deg))
    return [(x + a * np.cos(t) * c - b * np.sin(t) * s, y + a * np.cos(t) * s + b * np.sin(t) * c) for t in th]


def ridge(a, b, width):
    """A long island or finger from a to b."""
    a, b = np.array(a, float), np.array(b, float); d = b - a
    return oval(*(a + d / 2), np.hypot(*d) / 2, width / 2, np.degrees(np.arctan2(d[1], d[0])), 14)


SINK, DEEP = -0.055, -60          # a block that stays water: mm/yr and start height above the long-term sea level
LIME = "{units: [limestone, shale], thick: [160, 110], folds: [3.2, 180, 60]}"
HARDLIME = "{units: [limestone, shale], thick: [260, 40], folds: [3.2, 120, 60]}"
TILL = "*lowland_beds"
# (name, land, outline, uplift, start_m or None, edge_km, rock, extra yaml lines, comment)
PIECES = [
    # ------------------------------------------------------------------ WEST
    ("west_harbour_basin", "west", [(-80.6, -32.6), (-76, -33.2), (-72.8, -31.2), (-71.2, -27.6), (-72, -24), (-75, -22.8), (-79, -23.4), (-81.2, -27)],
     0.32, 110, 2.0, "*greywacke", [], "W1: a basin of low hills round New Vanton, so the mountains stand back from the harbour. The Boston Basin, Halifax"),
    ("west_harbour_head_n", "west", oval(-80.2, -31.3, 1.7, 1.3, 20), 0.3, 170, 0.5, "*granite", [], "W1: hard-rock heads either side of the harbour mouth, which keep the swell out. Point Loma, the heads of Sydney and Halifax"),
    ("west_harbour_head_s", "west", oval(-80.5, -26.4, 1.5, 2.0, 0), 0.3, 170, 0.5, "*granite", [], None),
    ("west_harbour_bay", "west", oval(-77.0, -28.9, 2.5, 1.5, -6), SINK, DEEP, 0.5, TILL, ["kept_share: 0.3"],
     "W1: the harbour's main water. The city-scale narrows, ridge and islands are the 20 m harbour rebuild's work, not this model's"),
    ("west_harbour_mouth", "west", channel([(-81.6, -28.6), (-80.2, -28.8), (-79.0, -28.9)], [2.4, 1.6, 1.6]), SINK, DEEP, 0.4, "*greywacke", ["kept_share: 0.3"],
     "W1: the harbour mouth, about 1.6 km wide. New York's Narrows are 1.6 km"),
    ("west_harbour_strait", "west", channel([(-75.0, -28.8), (-72.9, -28.3), (-70.9, -30.0), (-69.6, -33.0), (-68.8, -36.0), (-68.4, -38.0)], 1.5), SINK, DEEP, 0.4, "*greywacke", ["kept_share: 0.3"],
     "W1: the tidal strait through to the inner sea, which the brief asks for; the horn north of it becomes an island. The East River"),
    ("west_skerry_1", "west", oval(-85.0, -33.6, 1.7, 1.2, 70), 0.15, 140, 0.4, "*granite", [], "W1: bedrock islands a few km off the harbour mouth. Boston's Brewsters, Casco Bay. Drift and sand islands wait for the coast step"),
    ("west_skerry_2", "west", oval(-85.6, -27.6, 1.5, 1.1, 85), 0.15, 130, 0.4, "*granite", [], None),
    ("west_finger_1", "west", channel([(-79.5, -22.6), (-83.5, -23.6), (-86.5, -23.4)], [3.2, 2.6, 1.8]), 0.25, 220, 0.5, "*basement", [], "W2: hard-rock finger peninsulas with long drowned valleys between. Kerry and Cork, Galicia's rias"),
    ("west_finger_2", "west", channel([(-80.0, -17.6), (-84.0, -17.9), (-87.5, -19.0)], [3.4, 2.8, 2.0]), 0.25, 240, 0.5, "*basement", [], None),
    ("west_finger_3", "west", channel([(-77.5, -12.6), (-81.0, -12.2), (-84.0, -13.4)], [3.0, 2.6, 1.8]), 0.25, 200, 0.5, "*basement", [], None),
    ("west_ria_1", "west", [(-82.0, -21.2), (-82.0, -19.4), (-76.3, -19.5), (-76.7, -20.9)], SINK, DEEP, 0.4, "*basement", ["kept_share: 0.2"], "W2: the valley heads between the fingers, sunk; rivers fill them to tidal flats"),
    ("west_ria_2", "west", [(-81.6, -16.0), (-80.5, -14.0), (-74.4, -15.4), (-74.9, -16.9)], SINK, DEEP, 0.4, "*basement", ["kept_share: 0.2"], None),
    ("west_skellig_1", "west", oval(-88.6, -23.9, 0.95, 0.7, 20), 0.03, 130, 0.25, "*granite", [], "W2: rock islets off the finger tips. The Skelligs, the Blaskets"),
    ("west_skellig_2", "west", oval(-89.7, -19.6, 0.85, 0.65, -30), 0.03, 120, 0.25, "*granite", [], None),
    ("west_skellig_3", "west", oval(-86.0, -14.0, 0.8, 0.6, 50), 0.03, 110, 0.25, "*granite", [], None),
    ("west_sound_1", "west", [(-46.2, -34.4), (-45.8, -32.4), (-51.5, -30.0), (-52.1, -31.6)], SINK, DEEP, 0.4, TILL, [], "W3: sounds biting into the sheltered east coast. Puget Sound, Hood Canal"),
    ("west_sound_2", "west", [(-46.4, -23.8), (-46.2, -21.6), (-52.5, -20.2), (-53.7, -23.0), (-52.4, -22.0)], SINK, DEEP, 0.4, TILL, [], None),
    ("west_sound_3", "west", [(-47.0, -13.8), (-46.6, -11.8), (-51.6, -12.2), (-51.9, -14.0)], SINK, DEEP, 0.4, TILL, [], None),
    ("west_isle_1", "west", ridge((-44.6, -33.8), (-43.6, -28.4), 2.8), 0.03, 90, 0.4, "*basement", [], "W3: wooded rock islands on the inner-sea side. The San Juan Islands, Chiloe's inner archipelago"),
    ("west_isle_2", "west", oval(-42.6, -24.6, 2.0, 1.4, 70), 0.03, 85, 0.4, "*basement", [], None),
    ("west_isle_3", "west", ridge((-44.2, -21.2), (-44.9, -16.6), 2.6), 0.03, 90, 0.4, "*basement", [], None),
    ("west_isle_4", "west", oval(-42.2, -14.4, 1.6, 1.2, 100), 0.03, 80, 0.4, "*basement", [], None),
    ("west_isle_5", "west", oval(-40.9, -29.6, 1.3, 1.0, 60), 0.03, 75, 0.35, "*basement", [], None),
    # ------------------------------------------------------------------ EAST
    ("east_rift_gulf", "east", [(43.8, 24.5), (48.6, 24.0), (48.2, 13), (47, 3), (45.8, -5), (44.4, -5), (44.2, 3), (44, 13)], SINK, -70, 1.5, TILL, [],
     "E1: a long sunk gulf up the eastern lowland; the east range becomes a peninsula. The Gulf of California, the Gulf of Corinth"),
    ("east_dalmatia_1", "east", ridge((-11.5, 17), (-7.5, 25.5), 2.5), 0.05, 200, 0.4, HARDLIME, ["runoff_share: 0.5", "rough: [0.7, 2.0]"], "E3: long limestone islands where the alpine folds run out to sea. Brac, Hvar, the Kornati"),
    ("east_dalmatia_2", "east", ridge((-15, 21), (-12.5, 26.5), 2.3), 0.05, 180, 0.4, HARDLIME, ["runoff_share: 0.5", "rough: [0.7, 2.0]"], None),
    ("east_dalmatia_3", "east", ridge((-8.5, 12.5), (-6.7, 16.8), 2.2), 0.05, 190, 0.4, HARDLIME, ["runoff_share: 0.5", "rough: [0.7, 2.0]"], None),
    ("east_chalk_isle", "east", oval(31, -51, 4.4, 2.3, -8), 0.07, 160, 0.4, "{units: [limestone, chalk, clay], thick: [40, 170, 30], dip: [350, 28]}", ["runoff_share: 0.4"],
     "E4: a chalk island off the north coast. The Isle of Wight"),
    ("east_dome_bay", "east", [(60.2, 1.6), (64.8, 3.1), (64.8, 4.5), (62.6, 4.7), (63.4, 7.2), (60.6, 8.2), (58.8, 5.2)], SINK, DEEP, 0.4, "*granite", [],
     "E5: a round bay behind a narrow mouth in granite. Guanabara Bay at Rio"),
    ("east_dome_1", "east", oval(66.3, 3.3, 0.55, 0.45), 0.03, 170, 0.25, "*granite", [], "E5: granite dome islets outside the bay. The Sugarloaf, the Cagarras"),
    ("east_dome_2", "east", oval(66.7, 5.6, 0.45, 0.35), 0.03, 130, 0.25, "*granite", [], None),
    ("east_finger_1", "east", channel([(51.0, 21), (50.6, 25.5), (49.4, 29.5)], [3.6, 3.0, 2.0]), 0.06, 170, 0.5, LIME, ["runoff_share: 0.5", "rough: [0.9, 2.0]"], "E6: three unequal limestone fingers, fanned out, on the dry south-east corner. Halkidiki, the Mani"),
    ("east_finger_2", "east", channel([(55.4, 21), (56.2, 26), (57.6, 31), (58.2, 34.5)], [3.8, 3.2, 2.8, 2.0]), 0.06, 190, 0.5, LIME, ["runoff_share: 0.5", "rough: [0.9, 2.0]"], None),
    ("east_finger_3", "east", channel([(60.0, 19.5), (63.0, 22.5), (66.5, 24.5)], [3.6, 3.0, 2.2]), 0.06, 170, 0.5, LIME, ["runoff_share: 0.5", "rough: [0.9, 2.0]"], None),
    # ------------------------------------------------------------------ NORTH
    ("north_wall_1", "north", ridge((-88.2, -65.6), (-88.9, -61.6), 1.5), 0.03, 430, 0.4, "*north_basement", [], "N1: a wall of jagged islands off the west coast. Lofoten"),
    ("north_wall_2", "north", oval(-90.4, -73.0, 0.9, 0.6, 80), 0.03, 300, 0.3, "*north_basement", [], None),
    ("north_wall_3", "north", ridge((-88.9, -79.0), (-87.8, -75.0), 1.6), 0.03, 460, 0.4, "*north_basement", [], None),
    ("north_wall_4", "north", ridge((-86.9, -83.4), (-85.2, -80.8), 1.3), 0.03, 380, 0.4, "*north_basement", [], None),
    ("north_tail_sound", "north", channel([(-45.4, -48.8), (-41.2, -47.3), (-36.8, -45.8)], 1.6), SINK, -50, 0.4, "{units: [sandstone, shale], thick: [80, 170], dip: [110, 30]}", [],
     "N2: a sound cut through the low tail. Denmark's Limfjord"),
]
# South-west is built of volcano piles, which a sunk block cannot cut, so its shapes are flank collapses and new small vents
VENTS = [
    ("southwest_lava_isle_1", P(-44, 31.5), 230, 2.4, -150, 0.05, ["shape: strato"], "S3: young lava islets off the south-east. La Graciosa and its neighbours off Lanzarote"),
    ("southwest_lava_isle_2", P(-41.5, 34.5), 170, 1.9, -150, 0.03, ["shape: strato"], None),
    ("southwest_lava_isle_3", P(-46.5, 36.5), 140, 1.6, -150, 0.04, ["shape: strato"], None),
]

prov = f"\n  {A}\n"
for name, land, pts, up, start, edge, rock, extra, note in PIECES:
    prov += f"  - name: {name}" + (f"   # {note}" if note else "") + f"\n    land: {land}\n    outline: {W(pts)}\n    uplift: {up}\n"
    prov += (f"    start_m: {start}\n" if start is not None else "") + f"    edge_km: {edge}\n    after_belts: true\n" + "".join(f"    {e}\n" for e in extra) + f"    rock: {rock}\n"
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
CFG.write_text(text)
print("wrote", len(PIECES), "provinces,", len(VENTS), "vents and 3 values")
