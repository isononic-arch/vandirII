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
"""
import pathlib, re, sys, zlib
import numpy as np
from scipy import ndimage as ndi
sys.path.insert(0, ".")
from sim.tectonics import Noise, load_config, Grid

CFG = pathlib.Path("config/planet.yaml")
A, Z = "# >>> outer shapes (PROPOSAL, written by studies/layout/outer_shapes/build.py)", "# <<< outer shapes"
text = CFG.read_text()
text = re.sub(r"\n[ ]*" + re.escape(A) + r".*?" + re.escape(Z) + r"\n", "\n", text, flags=re.S)      # drop the old blocks
CFG.write_text(text)                                                 # so the warp below is read from a config without them
cfg = load_config(); noise = Noise(Grid.load()); MIN = 2.5 * cfg["run"]["levels"][-1][0] / 1000.0


def warp(q):
    """Only the builder's widest warp is undone, so a piece lands within about 1 km of where it is drawn and keeps the
    same small-scale wobble as every native coast. Undoing all three made ruler-drawn shapes (Nick, 17 December)."""
    q = np.array(q, np.float32); X, Y = q[:, 0].copy(), q[:, 1].copy()
    amp, wl = cfg["warp_km"][0]
    q[:, 0] += amp * noise(f"warp_x_{wl}", X, Y, wl, 2, MIN); q[:, 1] += amp * noise(f"warp_y_{wl}", X, Y, wl, 2, MIN)
    return q


def W(pts, step=0.5):
    q = np.array(pts, np.float32); src = np.vstack([q, q[:1]]); out = []
    for a, b in zip(src[:-1], src[1:]):
        k = max(1, int(np.hypot(*(b - a)) / step)); out += [a + (b - a) * i / k for i in range(k)]
    keep = []                                            # the builder's spline refuses points that coincide
    for r in np.round(warp(out), 2):
        if not keep or np.hypot(*(r - keep[-1])) > 0.12: keep.append(r)
    while len(keep) > 3 and np.hypot(*(keep[0] - keep[-1])) <= 0.12: keep.pop()
    return "[" + ", ".join("[%.2f, %.2f]" % tuple(r) for r in keep) + "]"


def P(x, y): return [round(float(v), 2) for v in warp([(x, y)])[0]]


def rng(name): return np.random.default_rng(zlib.crc32(name.encode()))


def smooth_noise(r, n, sigma, wrap=False):
    v = ndi.gaussian_filter1d(r.standard_normal(n), max(sigma, 0.5), mode="wrap" if wrap else "nearest")
    return v / (np.abs(v).max() + 1e-9)


def blob(name, x, y, a, b, turn_deg=0.0, lump=0.3, k=44):
    """An irregular island or bay: half-axes a and b km, long axis turned clockwise from east, lobes and bights from the name."""
    r = rng(name); th = np.linspace(0, 2 * np.pi, k, endpoint=False); m = np.ones(k)
    for h, amp in ((2, 0.5), (3, 1.0), (4, 0.7), (5, 0.5), (7, 0.4), (9, 0.3), (13, 0.2)):
        m += lump * amp * r.uniform(0.4, 1.0) * np.cos(h * th + r.uniform(0, 2 * np.pi)) / 1.5
    m = np.clip(m, 0.45, 1.7); c, s = np.cos(np.deg2rad(turn_deg)), np.sin(np.deg2rad(turn_deg)); px, py = a * m * np.cos(th), b * m * np.sin(th)
    return np.stack([x + px * c - py * s, y + px * s + py * c], 1).tolist()


def eel(name, line, widths, lump=0.3, taper=(True, True), step=0.4):
    """A long island, finger or inlet along a bent line: its width varies, each side wanders on its own, the ends come to a point."""
    r = rng(name); q = np.array(line, float); d = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(q, axis=0).T))]); s = np.arange(0, d[-1] + step / 2, step); n = len(s)
    c = np.stack([ndi.gaussian_filter1d(np.interp(s, d, q[:, i]), 2.5, mode="nearest") for i in (0, 1)], 1)
    w = np.interp(s, d, np.broadcast_to(np.asarray(widths, float), (len(q),))) / 2
    f = np.ones(n)
    if taper[0]: f *= np.sqrt(np.clip((s + 0.15) / (1.4 * w), 0, 1))
    if taper[1]: f *= np.sqrt(np.clip((d[-1] - s + 0.15) / (1.4 * w), 0, 1))
    tg = np.gradient(c, axis=0); nr = np.stack([-tg[:, 1], tg[:, 0]], 1) / np.hypot(tg[:, 0], tg[:, 1])[:, None]
    c = c + nr * (0.35 * lump * w * smooth_noise(r, n, 3.0 / step))[:, None]
    def side():                                          # a wandering shore with a few coves and points of its own
        m = 1 + lump * (0.7 * smooth_noise(r, n, 1.4 / step) + 0.5 * smooth_noise(r, n, 0.45 / step))
        for _ in range(max(1, int(d[-1] / 3.0))):
            m -= r.uniform(0.3, 0.6) * (lump / 0.35) * np.exp(-((s - r.uniform(0.15, 0.85) * d[-1]) / r.uniform(0.35, 0.8)) ** 2) * r.choice([1, 1, -0.6])
        return np.clip(m, 0.3, 1.8)
    L = c + nr * (w * f * side())[:, None]; R = c - nr * (w * f * side())[:, None]
    return np.vstack([L, R[::-1]]).tolist()


def wobble(name, pts, amp=0.35, wl=3.0, step=0.4):
    """A hand-drawn outline with its straight sides made to wander by about amp km."""
    q = np.array(pts, float); src = np.vstack([q, q[:1]]); out = []
    for a, b in zip(src[:-1], src[1:]):
        k = max(1, int(np.hypot(*(b - a)) / step)); out += [a + (b - a) * i / k for i in range(k)]
    out = np.array(out); out = np.stack([ndi.gaussian_filter1d(out[:, i], 2.0, mode="wrap") for i in (0, 1)], 1)
    tg = np.roll(out, -1, 0) - np.roll(out, 1, 0); nr = np.stack([-tg[:, 1], tg[:, 0]], 1) / (np.hypot(tg[:, 0], tg[:, 1])[:, None] + 1e-9)
    return (out + nr * (amp * smooth_noise(rng(name), len(out), wl / step / 2.5, wrap=True))[:, None]).tolist()


SINK = -0.055                     # a block that stays water, mm/yr
LIME = "{units: [limestone, shale], thick: [160, 110], folds: [3.2, 180, 60]}"
HARDLIME = "{units: [limestone, shale], thick: [260, 40], folds: [3.2, 120, 60]}"
TILL = "*lowland_beds"
ROCKY = ["start_rough_m: 30", "rough: [0.7, 1.5]"]          # lumpy ground, so each island's shore is its own
SOFT = ["rough: [0.5, 4.0]"]                               # an uneven floor under sunk water
# (name, land, outline, uplift, start_m or None, edge_km, rock, extra yaml lines, comment)
PIECES = [
    # ------------------------------------------------------------------ WEST
    ("west_harbour_basin", "west", wobble("basin", [(-80.6, -32.6), (-76, -33.2), (-72.8, -31.2), (-71.2, -27.6), (-72, -24), (-75, -22.8), (-79, -23.4), (-81.2, -27)], 0.5, 4),
     0.32, 110, 2.0, "*greywacke", [], "W1: a basin of low hills round New Vanton, so the mountains stand back from the harbour. The Boston Basin, Halifax"),
    ("west_harbour_head_n", "west", blob("head_n", -80.2, -31.3, 1.7, 1.3, 20), 0.3, 170, 0.6, "*granite", ROCKY, "W1: hard-rock heads either side of the harbour mouth, which keep the swell out. Point Loma, the heads of Sydney and Halifax"),
    ("west_harbour_head_s", "west", blob("head_s", -80.5, -26.4, 1.5, 2.0, 0), 0.3, 170, 0.6, "*granite", ROCKY, None),
    ("west_harbour_bay", "west", blob("bay", -77.0, -28.9, 2.6, 1.5, -6, 0.22), SINK, -45, 0.8, TILL, ["kept_share: 0.3"] + SOFT,
     "W1: the harbour's main water. The narrows, the ridge, the islands and the strait to the inner sea are the 20 m harbour rebuild's work: at this level the strait silted shut"),
    ("west_harbour_mouth", "west", eel("mouth", [(-82.2, -28.5), (-80.2, -28.8), (-78.6, -28.9)], [2.6, 1.6, 1.8], 0.2, (False, False)), SINK, -45, 0.6, "*greywacke", ["kept_share: 0.3"],
     "W1: the harbour mouth, about 1.6 km wide. New York's Narrows are 1.6 km"),
    # Three UNEQUAL fingers, splayed, with funnel-shaped rias (wide at the mouth). The first try had three alike and
    # parallel, with slot-shaped rias. Real ones differ a lot: Iveragh is fat, Sheep's Head thin, Crozon hooked.
    ("west_finger_1", "west", eel("wf1", [(-79.5, -24.0), (-82.6, -25.0), (-84.6, -25.0), (-85.4, -26.4)], [3.0, 2.2, 1.6, 1.2], 0.32, (False, True)), 0.25, 200, 0.6, "*basement", ROCKY, "W2: a short hooked finger. Crozon in Brittany"),
    ("west_finger_2", "west", eel("wf2", [(-79.5, -18.4), (-84.0, -18.2), (-88.4, -18.8)], [5.6, 4.6, 2.4], 0.32, (False, True)), 0.3, 260, 0.6, "*basement", ROCKY, "W2: the fat, high middle finger. Iveragh in Kerry"),
    ("west_finger_3", "west", eel("wf3", [(-77.0, -12.6), (-81.5, -11.4), (-85.5, -10.2)], [3.0, 2.4, 1.6], 0.32, (False, True)), 0.25, 200, 0.6, "*basement", ROCKY, "W2: a long thin finger. Sheep's Head in Cork"),
    ("west_ria_1", "west", eel("ria1", [(-83.5, -22.4), (-80.0, -22.0), (-76.5, -21.6)], [2.6, 1.8, 1.2], 0.25, (False, True)), SINK, -40, 0.7, "*basement", ["kept_share: 0.2"], "W2: the valley heads between the fingers, sunk; rivers fill them to tidal flats. Kenmare River, Bantry Bay"),
    ("west_ria_2", "west", eel("ria2", [(-83.0, -14.2), (-79.5, -14.4), (-75.5, -15.4)], [3.0, 2.0, 1.3], 0.25, (False, True)), SINK, -40, 0.7, "*basement", ["kept_share: 0.2"], None),
    ("west_skellig_1", "west", blob("sk1", -90.4, -19.6, 1.0, 0.7, 20, 0.35), 0.08, 160, 0.3, "*granite", [], "W2: rock islets off the finger tips. The Blaskets, Dursey"),
    ("west_skellig_2", "west", blob("sk2", -87.6, -9.2, 0.8, 0.6, -30, 0.35), 0.08, 140, 0.3, "*granite", [], None),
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
