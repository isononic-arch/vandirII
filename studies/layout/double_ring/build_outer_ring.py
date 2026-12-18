"""The outer ring of the southern double ring, and the two middle islands of the inner sea. A PROPOSAL.

Writes its pieces into config/planet.yaml, between the lines "# >>> outer ring" and "# <<< outer ring" (one block in
each of: sea-floor areas, provinces, chains). It also adds the land names `outer_ring` and `middle_isles` and
three run boxes if they are missing. Nothing else in the config is touched. Safe to run twice.

    python3 studies/layout/double_ring/build_outer_ring.py          (from the repository root)
    python3 -m sim.planet medium outer_ring | ring_west | middle_isles

What is where (layout.yaml, `outer_ring` and `mid_size_islands`; the big island South is another builder's):
  the ring runs clockwise from East's south-east corner, round the south, to the gap west of South.
  The open ocean and the trench are on its OUTSIDE; the sheltered sea is inside.

Every island is a collage (Nick's rule): single features borrowed from several real places, never one place copied.
The table of what was borrowed from where is in outer_ring_notes.md, and beside each piece below.

How each kind is made, and why:
- wall islands (W) are drawn crust: a block of folded limestone and mud rock with a smooth ocean side and a lobed
  inner side (`wall` below), plus a strip of faster-rising ground close behind the ocean shore for the ridge.
  Rivers, waves and the sea then make the coast.
- raised-reef islands (U), low limestone islands (L, F), drowned-range islands (D), islet strings (G), the east
  wall's hook and the whole southern middle island are chain stations (see the `chains:` comment in the config):
  each is built late in the run at a stated size, which is the only way a small or low island survives. To keep
  them from looking stamped, every island is several stations of different size, height and direction that
  overlap, never one oval, and none is longer than about one and a half times its width (longer ones come out
  as capsules with straight sides).
  "kind: volcano" in a station is only the model's word for a cone-shaped hill; here the rock is old sea-floor
  lava and hard sandstone scraped up at the trench, or limestone. No island of the ring is a volcano.
- reef platforms are two things: a drowned apron about 35 m deep (hand-drawn sea-floor areas, soft edges) that ties
  neighbours together, and on it live carbonate banks (stations of kind bank) that coral keeps near the surface.
  Where no apron is drawn the ring's deep rise shows: those are the passes.

Lessons from this builder's seven 128 m runs on 18 December (and from studies/layout/outer_shapes/build.py):
- THE WARP. The builder reads every drawn outline through three warps. shapes.W undoes only the widest. The middle
  one (0.8 km over 7 km) still moved these 3 to 8 km pieces by up to 2.5 km, pinched a wall island in two and bent
  a harbour into a hook, so this file undoes the two widest (`warp2`).
- THE WARP FOLDS. In places the two widest warps fold: the same drawn ground is read at two places a few km apart,
  and an island drawn there comes out with a ghost copy beside it (the first west wall had a 6 km2 one on its
  ocean side). About 5 % of the ring's sea and nearly 20 % of the western box is folded. Keep drawn crust off
  those patches: the west wall and its islets sit 3 to 4 km east of the layout's path for this reason, and the
  southern middle island about 12 km south-west of the old outline. Station islands are drawn in world km and
  do not fold.
- SLOW LOW CRUST DROWNS. Drawn crust is worn down for 5.5 million years toward a sea 30 m below today's, then the
  sea comes up. A limestone table started 60 m up and rising 0.008 mm/yr kept 0.5 km2 of 20; walls rising 0.01
  would have gone the same way. What held: 0.03 to 0.04 mm/yr under the body and 0.06 to 0.11 under the ridge,
  which gives ridges of 110 to 290 m and a body that is mostly below 30 m.
- WAVES. In the cool sea north of the coral limit (set at 29.5 N: full wave attack north of about y = 52 here,
  reef only south of about y = 58) a station island loses about 0.4 km off every shore, inside a bay as much as
  outside: a 1 km2 islet is planed to a shoal 10 m down, limbs under 1.5 km wide are cut through, and a 0.5 km
  inlet opens to a 1.5 km bay. Behind coral, stations keep their area.
- BELTS did not work for a ridge on a small island: the builder multiplies a belt by a noise that was 0.3 along
  most of the east wall. A second, narrower province does the same job exactly where it is drawn.
- LOW TABLES (tops under about 35 m) come out ragged and broken, because every pile carries about 10 m of lumps.
  That suits a hook of low cays; for flat islands it means asking for one size larger.
- BANKS should start about 24 m down and let coral build them up (`top_m`); started at 9 m their lumps break the
  surface as a speckle of islets. The model's map draws coral floors deeper than 8 m in grey, as reef front, so
  an atoll lagoon reads as a lagoon only if it is shallow (here 4 m, like Lighthouse Reef's own).
- BAYS on a wall island's inner side fill with river sand within the run and become flat swampy lowland. The
  lobes and necks of the outline survive; the small scallops do not.
- A BANK NEAR DEEP WATER can lift the deep sea floor 5 to 6 km away: its fore-slope is only worked out to about
  4 km from its edge, and the lobes drawn into that edge can bring it back up above a floor more than a km deep.
  tests/test_islands.py::test_banks_have_no_raised_halo caught two (the east wall's lagoon and the atoll, up to
  180 m of lift). Their fronts drop 650 m per km instead of 450, which cured it. That change was made AFTER the
  last proof run: it narrows those two bank tops by about 5 % and is not in the proof pictures.
- sunk blocks need soft wandering edges or they show as dark rectangles on the sea floor (none is used here now);
- the north-east end of the ring (G1 and the northern half of the east wall) is outside the model's coral sea.
"""
import pathlib, re, sys
import numpy as np
from scipy import ndimage as ndi
sys.path.insert(0, ".")

CFG = pathlib.Path("config/planet.yaml")
A, Z = "# >>> outer ring (PROPOSAL, written by studies/layout/double_ring/build_outer_ring.py)", "# <<< outer ring"
text = CFG.read_text()
text = re.sub(r"\n[ ]*" + re.escape(A) + r".*?" + re.escape(Z) + r"\n", "\n", text, flags=re.S)      # drop the old blocks
CFG.write_text(text)                                                 # so the helpers read a config without them

from studies.layout.shapes import blob, eel, wobble, rng, smooth_noise, cfg, noise, MIN      # noqa: E402

RING, MID = "outer_ring", "middle_isles"


# ---------------------------------------------------------------------------------------------- drawing helpers
def wall(name, line, widths, cove_km=2.4, bite=0.42, step=0.3, ocean_km=None):
    """A long outer-wall island. The line is drawn clockwise round the ring, so the ocean is on its left.

    The ocean side is one smooth sweep (swell straightens a coast); the inner side is a row of unequal scallops with
    points between them. Returns (outline, crest): the crest is a strip close behind the ocean shore, for a ridge.
    With ocean_km the line is the island's spine near the ocean shore: the ocean side keeps that distance from it and
    all the changes of width go to the inner side, as lobes and necks (Siberut, Eleuthera).
    """
    r = rng(name); q = np.array(line, float); d = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(q, axis=0).T))])
    s = np.arange(0, d[-1] + step / 2, step); n = len(s)
    c = np.stack([ndi.gaussian_filter1d(np.interp(s, d, q[:, i]), 3.0, mode="nearest") for i in (0, 1)], 1)
    w = ndi.gaussian_filter1d(np.interp(s, d, np.asarray(widths, float)) / 2, 2.0, mode="nearest")
    f = np.sqrt(np.clip((s + 0.15) / (1.3 * w), 0, 1)) * np.sqrt(np.clip((d[-1] - s + 0.15) / (1.3 * w), 0, 1))
    tg = np.gradient(c, axis=0); nr = np.stack([-tg[:, 1], tg[:, 0]], 1) / np.hypot(tg[:, 0], tg[:, 1])[:, None]   # the inner side
    ocean = 1 + 0.07 * smooth_noise(r, n, 5.0 / step)
    inner = 1 + 0.12 * smooth_noise(r, n, 1.0 / step)
    pos = r.uniform(0.8, 1.6)
    while pos < d[-1] - 0.9:                             # coves of unequal size and depth, unevenly spaced
        rad = r.uniform(0.55, 1.35) * cove_km / 2
        inner -= r.uniform(0.45, 1.0) * bite * np.clip(1 - ((s - pos) / rad) ** 2, 0, None)
        pos += rad + r.uniform(0.6, 1.5) * cove_km / 2
    inner = np.clip(inner, 0.3, 1.5)
    wo = w if ocean_km is None else np.minimum(w, ocean_km)          # half-width to the ocean side
    wi = 2 * w - wo                                                   # and to the inner side
    out = np.vstack([c + nr * (wi * f * inner)[:, None], (c - nr * (wo * f * ocean)[:, None])[::-1]])
    keep = (s > 1.5) & (s < d[-1] - 1.5)
    far = np.maximum(wo * f * ocean - 0.35, 0.1 * wo + 0.5)
    near = 0.1 * w if ocean_km is None else -np.minimum(0.45, 0.5 * wi)
    crest = np.vstack([(c - nr * np.broadcast_to(near, w.shape)[:, None])[keep], (c - nr * far[:, None])[keep][::-1]])
    return out.tolist(), crest.tolist()


def warp2(q):
    """World km -> where to draw it. Like shapes.warp, but undoes the builder's two widest warps (2.6 km over 26 km and
    0.8 km over 7 km), not only the widest. These pieces are 3 to 8 km across: the 7 km warp moved them up to 2.5 km,
    pinched a wall island in two and bent a 4 km harbour into a hook. The finest warp (0.22 km over 1.8 km) is left
    to roughen every shore, with the lumps drawn into each outline and whatever the rivers and waves then do."""
    q = np.array(q, np.float32); X, Y = q[:, 0].copy(), q[:, 1].copy()
    for amp, wl in cfg["warp_km"][:2]:
        q[:, 0] += amp * noise(f"warp_x_{wl}", X, Y, wl, 2, MIN); q[:, 1] += amp * noise(f"warp_y_{wl}", X, Y, wl, 2, MIN)
    return q


def W(pts, step=0.4):
    """A closed outline as yaml, with points every 0.4 km so that a long edge bends with the warp."""
    q = np.array(pts, np.float32); src = np.vstack([q, q[:1]]); out = []
    for a, b in zip(src[:-1], src[1:]):
        k = max(1, int(np.hypot(*(b - a)) / step)); out += [a + (b - a) * i / k for i in range(k)]
    keep = []                                            # the builder's spline refuses points that coincide
    for r in np.round(warp2(out), 2):
        if not keep or np.hypot(*(r - keep[-1])) > 0.12: keep.append(r)
    while len(keep) > 3 and np.hypot(*(keep[0] - keep[-1])) <= 0.12: keep.pop()
    return "[" + ", ".join("[%.2f, %.2f]" % tuple(r) for r in keep) + "]"


def P(x, y): return [round(float(v), 2) for v in warp2([(x, y)])[0]]


def line(pts): return "[" + ", ".join("[%.2f, %.2f]" % tuple(P(x, y)) for x, y in pts) + "]"


# ---------------------------------------------------------------------------------------------- rock
FOLDED = "{units: [limestone, shale], thick: [220, 50], folds: [2.6, 80, %d]}"     # folded reef limestone and mud rock, as on Nias
TABLE = "{units: [limestone, clay], thick: [280, 20]}"
CORAL = "{units: [limestone, clay], thick: [120, 400]}"       # a coral cap on scraped-up sea-floor mud, as on Barbados
LIME = "{units: [limestone], thick: [100]}"
OLD = "{units: [basalt, greywacke], thick: [140, 60]}"        # old sea-floor lava and hard sandstone scraped up at the trench: not a volcano
HARD = "{units: [basalt], thick: [100]}"
TRAP = "{units: [basalt, tuff], thick: [95, 22], dip: [110, 10]}"   # old lava flows in steps: the Faroes, north Skye

# ---------------------------------------------------------------------------------------------- the wall islands
W1_T = np.linspace(0, 1, 9)
w1, w1_crest = wall("ring_w1", [(33.2 + 1.5 * np.sin(np.pi * u) - 1.9 * u * u, 45.4 + 16 * u) for u in W1_T], [2.2, 4.6, 3.6, 1.7, 3.6, 4.8, 2.0, 3.4, 2.2], cove_km=1.6, bite=0.45, ocean_km=1.2)
w2, w2_crest = wall("ring_w2", [(11.5, 86.0), (9.0, 87.8), (6.2, 89.6), (3.4, 91.6), (0.4, 93.3), (-2.6, 94.3)], [2.6, 4.0, 2.4, 4.4, 3.8, 2.4], cove_km=1.8, bite=0.55)
w3, w3_crest = wall("ring_w3", [(-84.2, 78.0), (-84.9, 76.2), (-85.2, 74.2), (-85.0, 71.6), (-84.8, 68.8), (-84.4, 66.4)], [1.6, 3.4, 5.0, 2.2, 3.8, 1.8], cove_km=1.8, bite=0.45, ocean_km=1.2)
LUMPY = lambda m: [f"start_rough_m: {m}", "rough: [0.5, 2.5]"]
# (name, land, outline, uplift, start_m, edge_km, rock, extra yaml lines, after_belts, comment)
PIECES = [
    ("ring_w1", RING, w1, 0.035, 120, 0.6, FOLDED % 20, ["runoff_share: 0.5"] + LUMPY(16), False,
     "W, the east wall: a smooth cliffed ocean side (Siberut, Nias), two narrow necks between three unequal lobes (Eleuthera's Glass Window), scalloped inner bays (Simeulue)"),
    ("ring_w1_ridge", RING, w1_crest, 0.09, 220, 0.6, FOLDED % 20, ["runoff_share: 0.5", "start_rough_m: 20", "rough: [0.5, 3.0]"], False,
     "its ridge close behind the ocean shore, about 200 m, with peaks and passes"),
    ("ring_w2", RING, w2, 0.028, 100, 0.6, FOLDED % 76, ["runoff_share: 0.5"] + LUMPY(14), False,
     "W, the south-east wall: thin and low (Eleuthera), a swampy scalloped inner shore (Siberut's east coast), one narrow neck"),
    ("ring_w2_ridge", RING, w2_crest, 0.06, 170, 0.6, FOLDED % 76, ["runoff_share: 0.5", "start_rough_m: 20", "rough: [0.5, 3.0]"], False,
     "its low ridge behind the ocean shore, about 100 m"),
    ("ring_w3", RING, w3, 0.04, 130, 0.6, FOLDED % 6, ["runoff_share: 0.5"] + LUMPY(18), False,
     "W, the west wall: short, high and steep to the ocean (Nias, Enggano), two lobes either side of one deep inner bay (Simeulue's Sinabang bay)"),
    ("ring_w3_ridge", RING, w3_crest, 0.11, 260, 0.6, FOLDED % 6, ["runoff_share: 0.5", "start_rough_m: 20", "rough: [0.5, 3.0]"], False,
     "its ridge close behind the ocean shore, about 300 m: short and steep to the swell, long slopes to the lagoon"),
    # ------------------------------------------------------------------ the two middle islands of the inner sea
    ("middle_north", MID, blob("middle_north", -27.4, 9.6, 1.8, 1.5, 25, 0.25), 0.10, 320, 0.7, TRAP, ["start_rough_m: 40", "rough: [0.6, 2.0]"], True,
     "the northern middle island (asked about 20 km2, 25 in the 128 m run): a high winged island of old lava. Wings and sea lochs from Skye, stepped lava cliffs from the Faroes"),
    ("middle_north_core", MID, blob("middle_north_core", -28.1, 10.7, 1.4, 1.0, -20, 0.3), 0.20, 480, 0.5, "*granite", ["start_rough_m: 50"], True,
     "its jagged hard-rock heart, off-centre (the Cuillin of Skye; Rum)"),
    ("middle_north_wing_n", MID, eel("middle_north_wing_n", [(-27.3, 8.6), (-26.8, 6.0), (-26.0, 3.4)], [2.4, 2.1, 1.7], 0.32, (False, True)), 0.08, 260, 0.6, TRAP, ["start_rough_m: 35", "rough: [0.6, 2.0]"], True,
     "the long north wing, an escarpment along one side (Trotternish on Skye)"),
    ("middle_north_wing_w", MID, eel("middle_north_wing_w", [(-28.6, 8.9), (-30.6, 7.5), (-32.4, 6.6)], [2.3, 2.0, 1.6], 0.35, (False, True)), 0.07, 220, 0.6, TRAP, ["start_rough_m: 35", "rough: [0.6, 2.0]"], True,
     "the short west wing, sheer to the open water (Vagar and Mykines in the Faroes)"),
    ("middle_north_wing_s", MID, eel("middle_north_wing_s", [(-26.4, 10.6), (-24.7, 12.5), (-23.0, 13.7)], [2.3, 2.0, 1.6], 0.35, (False, True)), 0.055, 170, 0.6, "*basement", ["start_rough_m: 30", "rough: [0.7, 1.5]"], True,
     "the low south-east wing of older, greyer rock (Sleat on Skye)"),
    ("middle_north_isle", MID, eel("middle_north_isle", [(-23.7, 5.4), (-23.3, 7.0), (-23.5, 8.6)], [2.1, 2.7, 2.0], 0.35), 0.08, 210, 0.4, "*basement", ["start_rough_m: 30"], True,
     "a long island lying off the sheltered side across a sound (Raasay off Skye; Nolsoy off Torshavn)"),
]

# ---------------------------------------------------------------------------------------------- the sea floor
# (name, "line" or "outline", points, depth_m, edge_km, lobes_km, extra, comment)
AREAS = [
    ("ring_rise_east", "line", [(31, 33.5), (33, 48), (30, 61), (23.5, 72.5), (13, 84), (1, 93), (-13, 99.5), (-28, 100.5), (-37, 100.5)], -420, 5, 2.0, ["half_width_km: 6"],
     "the swell the outer ring stands on: sea-floor mud and rock scraped up in front of the trench (the Mentawai ridge off Sumatra, the Barbados ridge)"),
    ("ring_rise_west", "line", [(-85, 81.5), (-85.6, 75), (-86.8, 68), (-89, 57.5)], -420, 5, 2.0, ["half_width_km: 5"], None),
    ("ring_apron_north", "outline", wobble("ring_apron_north", [(30.0, 36.4), (32.6, 35.8), (34.8, 38.4), (35.6, 42.0), (36.6, 46.0), (37.0, 50.5), (36.6, 55.5), (35.4, 60.2), (33.0, 64.4), (29.8, 66.4),
                                                                (26.0, 66.2), (23.8, 63.4), (24.6, 59.8), (27.0, 57.0), (27.6, 52.5), (27.4, 48.0), (29.2, 44.6), (29.4, 40.4)], 0.5, 4), -36, 2.0, 1.0, ["rough_m: 8"],
     "a drowned apron about 35 m deep that ties the north-east islets to the east wall"),
    ("ring_apron_south_east", "outline", wobble("ring_apron_south_east", [(21.8, 73.2), (23.2, 77.0), (21.2, 80.6), (17.6, 84.2), (13.6, 86.2), (10.4, 89.4), (6.4, 92.2), (2.4, 95.0), (-2.0, 97.0), (-5.0, 100.2), (-10.0, 101.8),
                                                                          (-15.2, 102.2), (-16.6, 99.6), (-14.4, 96.4), (-9.6, 94.2), (-5.0, 92.6), (-1.6, 90.4), (0.6, 87.0), (4.8, 84.6), (9.0, 83.4), (9.8, 79.6), (11.6, 75.0), (15.4, 71.6), (19.0, 71.4)], 0.5, 4),
     -38, 2.0, 1.0, ["rough_m: 8"], "the apron under the low limestone island, the south-east wall and the drowned range; the atoll stands apart across a deep channel"),
    ("ring_apron_f", "outline", wobble("ring_apron_f", [(-33.6, 98.0), (-30.0, 97.2), (-26.6, 98.2), (-23.6, 100.4), (-23.4, 102.4), (-26.6, 103.4), (-30.6, 103.6), (-33.6, 102.6), (-34.6, 100.2)], 0.4, 3), -30, 1.5, 0.8, ["rough_m: 6"], None),
    ("ring_apron_west", "outline", wobble("ring_apron_west", [(-88.6, 58.2), (-86.8, 59.6), (-86.4, 63.6), (-85.0, 66.4), (-81.6, 69.6), (-80.6, 73.6), (-81.4, 77.2), (-83.4, 79.4), (-85.8, 79.2),
                                                              (-87.2, 76.2), (-87.4, 72.0), (-88.0, 68.0), (-90.2, 64.4), (-90.6, 60.4)], 0.4, 3), -36, 1.8, 0.9, ["rough_m: 8"], None),
    ("middle_north_bank", "outline", blob("middle_north_bank", -27.3, 9.0, 6.4, 5.6, 30, 0.2), -75, 3.0, 1.2, ["rough_m: 10"],
     "the shallow block the northern middle island stands on, at the edge of the shelf"),
    ("middle_south_bank", "outline", blob("middle_south_bank", -30.2, 44.7, 5.6, 3.8, 8, 0.2), -85, 2.5, 1.0, ["rough_m: 10"],
     "a lone block of old crust in the deep inner sea, under the southern middle island (the Balearic rise under Menorca)"),
]

# ---------------------------------------------------------------------------------------------- chain stations
# Each group is one chain entry with a short straight east-west line through (cx, cy), so that a station's place can be
# written in world km: x, y and "turn" (the long axis, degrees clockwise from east).
def hill(n, x, y, area, elong, turn, summit, **k): return dict(name=n, kind="volcano", x=x, y=y, area_km2=area, elong=elong, turn=turn, summit_m=summit, **k)
def table(n, x, y, area, elong, turn, top, **k): return dict(name=n, kind="limestone", x=x, y=y, area_km2=area, elong=elong, turn=turn, top_m=top, **k)
def bank(n, x, y, area, elong, turn, depth, top, **k): return dict(name=n, kind="bank", x=x, y=y, area_km2=area, elong=elong, turn=turn, depth_m=depth, top_m=top, **k)

GROUPS = [
    dict(name="ring_g1", at=(32.3, 41.0), head=["floor_m: -36", "lobes: 0.3", "runoff_share: 0.6", "shelf_km: 0.45", "ribs: 0.02", "concave: 0.7", f"pile: {HARD}"],
         note="G, the north-east islets: a string of hard-rock islets on a shoal (the Grenadines' string, Scilly's low granite look, the Kornati's bare backs). North of the model's coral sea, so no reef here",
         stations=[hill("a", 31.0, 36.6, 2.6, 1.7, 60, 140, age_myr=0.25, lobes=0.35), hill("b", 32.6, 39.1, 2.0, 2.2, 100, 150, age_myr=0.25, lobes=0.35),
                   hill("c", 33.9, 40.7, 0.5, 1.5, 20, 60, age_myr=0.2), hill("d", 33.4, 42.5, 1.0, 2.0, 75, 110, age_myr=0.2),
                   hill("e", 34.6, 43.9, 0.4, 1.4, 130, 55, age_myr=0.2)]),
    dict(name="ring_w1_bank", at=(28.0, 61.0), head=["floor_m: -36", "shelf_km: 0.4", f"rock: {LIME}"],
         note="the east wall's lagoon, a live carbonate bank, inside a low limestone hook at the down-drift end that stands in for a sand hook (Farewell Spit, Cape Cod's tip); real sand waits for the coasts step",
         stations=[bank("lagoon", 28.2, 61.0, 22, 1.7, 105, -24, -5, wobble=0.4, lobes_km=0.7, drop_m_km=650),
                   table("hook_a", 30.5, 63.0, 2.4, 2.4, 122, 34, rim=0.5, ragged=0.3, age_myr=0.2),
                   table("hook_b", 28.5, 64.2, 2.0, 2.6, 160, 28, rim=0.55, ragged=0.3, age_myr=0.2),
                   table("hook_c", 26.4, 63.4, 1.4, 2.2, 60, 24, rim=0.55, ragged=0.3, age_myr=0.15)]),
    dict(name="ring_u1", at=(25.0, 70.4), head=["floor_m: -300", "shelf_km: 0.1", f"rock: {CORAL}"],
         note="U, a lone raised-reef island: stair-step terraces to a rounded top (Barbados), cliffs nearly all round (Niue), a wide bight on the sheltered side",
         stations=[table("main", 25.2, 70.4, 8.5, 1.45, 125, 185, taper=0.35, rim=0.3, ragged=0.22, terraces_m=37, terrace_sharp=0.9, age_myr=0.2, uplift=0.03),
                   table("north", 23.6, 68.9, 3.2, 1.3, 30, 105, rim=0.3, ragged=0.25, terraces_m=35, terrace_sharp=0.9, age_myr=0.2, uplift=0.03),
                   table("low", 26.3, 72.3, 2.2, 1.6, 160, 48, rim=0.4, ragged=0.3, terraces_m=16, age_myr=0.15, uplift=0.02)]),
    dict(name="ring_l", at=(17.5, 79.5), head=["floor_m: -12", "shelf_km: 0.5", f"rock: {LIME}"],
         note="L, a low limestone island cut into three by tidal creeks, mud flats and a wide bank on the inner side, deep water close along the ocean side (Andros and its bights; the pieces unequal like the Exuma cays)",
         stations=[bank("flats", 15.7, 77.8, 60, 1.7, 133, -24, -4, wobble=0.4, lobes_km=0.8), bank("flats_north", 17.0, 73.9, 20, 1.3, 40, -24, -4, wobble=0.4, lobes_km=0.8),
                   table("north", 19.55, 77.3, 9.5, 2.0, 122, 40, rim=0.55, ragged=0.32, age_myr=0.25, shelf_km=0.6),
                   table("middle", 16.4, 80.67, 4.2, 1.5, 145, 30, rim=0.55, ragged=0.32, age_myr=0.25),
                   table("south", 14.36, 82.86, 2.6, 1.7, 128, 26, rim=0.55, ragged=0.3, age_myr=0.25)]),
    dict(name="ring_atoll", at=(5.6, 79.8), head=["floor_m: -300"],
         note="A, an atoll: a ring of reef round a lagoon only a few metres deep, with sand cays on the windward rim (Lighthouse Reef off Belize; the cays of Glover's Reef). Its blue hole waits for a finer level",
         stations=[bank("ring", 5.4, 79.8, 21, 1.6, 28, -17, -4, wobble=0.45, lobes_km=0.6, edge_km=0.5, rough_m=3, drop_m_km=650)]),
    dict(name="ring_w2_bank", at=(3.6, 88.7), head=["floor_m: -36"],
         note="the south-east wall's lagoon shelf",
         stations=[bank("lagoon", 3.6, 88.7, 40, 3.2, 147, -24, -5, wobble=0.35, lobes_km=0.7)]),
    dict(name="ring_d", at=(-9.0, 98.0), head=["floor_m: -40", "lobes: 0.3", "runoff_share: 0.6", "shelf_km: 0.25", "ribs: 0.015", "concave: 0.7", f"pile: {OLD}"],
         note="D, a drowned range: two rows of steep islets either side of a sheltered channel (the Virgin Islands and Drake's channel), the biggest in two parts joined by a low neck (Virgin Gorda), bare outliers (the Kornati)",
         stations=[hill("main", -7.0, 98.2, 4.8, 3.2, 160, 300, age_myr=0.3, peak=0.3), hill("main_head", -5.5, 99.1, 1.3, 1.5, 40, 160, age_myr=0.3),
                   hill("second", -11.6, 99.7, 2.2, 2.0, 15, 220, age_myr=0.3), hill("tail", -14.3, 100.4, 0.7, 1.6, 150, 120, age_myr=0.25),
                   hill("inner_a", -6.2, 95.6, 1.1, 2.6, 170, 150, age_myr=0.25), hill("inner_b", -9.0, 96.0, 0.5, 1.8, 20, 110, age_myr=0.25),
                   hill("inner_c", -11.1, 96.9, 1.5, 2.4, 150, 170, age_myr=0.3), hill("inner_d", -13.4, 97.7, 0.3, 1.4, 60, 80, age_myr=0.2),
                   hill("rock", -4.2, 97.3, 0.15, 1.3, 100, 50, age_myr=0.2)]),
    dict(name="ring_u2", at=(-19.8, 100.0), head=["floor_m: -300", "shelf_km: 0.1", f"rock: {CORAL}"],
         note="U, a small raised atoll: a flat top walled by cliffs (Makatea, Niue), one lower step on the lagoon side (Marie-Galante)",
         stations=[table("main", -19.4, 100.4, 3.4, 1.35, 35, 115, rim=0.16, ragged=0.38, terraces_m=29, terrace_sharp=0.95, age_myr=0.2, uplift=0.03),
                   table("step", -20.9, 99.3, 1.5, 1.6, 100, 60, rim=0.25, ragged=0.38, terraces_m=20, age_myr=0.2, uplift=0.02)]),
    dict(name="ring_f", at=(-29.4, 100.4), head=["floor_m: -8", "shelf_km: 0.6", f"rock: {LIME}"],
         note="F, a flat coral island: nowhere above 20 m (Anegada), bent round a shallow lagoon open to the lee (Barbuda's Codrington Lagoon), a reef tail trailing off one end (Anegada's Horseshoe Reef)",
         stations=[bank("flat", -29.4, 100.2, 34, 1.8, 10, -24, -3, wobble=0.4, lobes_km=0.7), bank("tail", -25.8, 101.5, 3.6, 3.0, -15, -24, -3, wobble=0.3, lobes_km=0.4),
                   table("bar", -30.4, 101.4, 4.6, 2.6, 5, 16, rim=0.6, ragged=0.3, age_myr=0.2),
                   table("east_horn", -28.3, 100.0, 2.4, 1.7, 100, 14, rim=0.6, ragged=0.3, age_myr=0.2),
                   table("west_horn", -32.2, 99.9, 2.8, 1.8, 70, 15, rim=0.6, ragged=0.3, age_myr=0.2),
                   table("cay", -26.4, 101.0, 0.6, 1.5, 150, 12, rim=0.6, ragged=0.25, age_myr=0.15)]),
    dict(name="ring_w3_bank", at=(-82.0, 71.8), head=["floor_m: -36"],
         note="the west wall's lagoon shelf",
         stations=[bank("lagoon", -82.0, 71.8, 12, 2.4, 95, -24, -5, wobble=0.35, lobes_km=0.6)]),
    dict(name="ring_g2", at=(-88.6, 62.2), head=["floor_m: -30", "lobes: 0.3", "runoff_share: 0.5", "shelf_km: 0.3", "concave: 0.7", f"pile: {HARD}"],
         note="G, the western islets: two hilly islets and three low ones strung along a reef bank (the Grenadines; the Tobago Cays inside their horseshoe reef)",
         stations=[bank("reef", -88.6, 62.2, 16, 2.4, 100, -24, -4, wobble=0.4, lobes_km=0.6),
                   hill("a", -87.9, 65.2, 0.45, 1.6, 70, 80, age_myr=0.2, ribs=0.02), hill("b", -88.3, 63.4, 2.0, 2.2, 110, 150, age_myr=0.25, ribs=0.03),
                   table("c", -89.5, 61.8, 0.3, 1.5, 30, 22, rim=0.5, ragged=0.3, age_myr=0.15, rock="LIME"),
                   table("d", -88.2, 60.6, 0.9, 1.8, 80, 26, rim=0.5, ragged=0.3, age_myr=0.15, rock="LIME"),
                   table("e", -89.3, 59.2, 0.2, 1.3, 140, 16, rim=0.5, ragged=0.3, age_myr=0.15, rock="LIME")]),
]
GROUPS.append(
    dict(name="middle_south", land=MID, at=(-30.4, 44.7), head=["floor_m: -40", "shelf_km: 0.3", "runoff_share: 0.3", "rock: {units: [limestone, clay], thick: [280, 20], dip: [200, 22]}"],
         note="the southern middle island, about 12 km2: a low limestone table tilted down to the east (Malta), bent round a wide drowned bay (Fornells bay on Menorca; a harbour as narrow as Mahon's waits for a finer level), "
              "a darker, older, hillier corner (Menorca's Tramuntana half) and a flat islet off the mouth (Illa de l'Aire, Comino). Drawn crust drowned here in the first run, so it is built late, as stations",
         stations=[table("west", -32.1, 44.0, 6.0, 1.4, 55, 105, rim=0.35, ragged=0.4, age_myr=0.3), table("south_west", -31.5, 45.8, 5.0, 1.5, 130, 88, rim=0.35, ragged=0.4, age_myr=0.3),
                   table("north_limb", -30.2, 43.15, 3.6, 1.4, 20, 85, rim=0.4, ragged=0.35, age_myr=0.3), table("north_head", -28.5, 43.9, 3.0, 1.4, 35, 70, rim=0.4, ragged=0.35, age_myr=0.3),
                   table("south_limb", -30.0, 46.05, 3.4, 1.4, -10, 66, rim=0.4, ragged=0.35, age_myr=0.3), table("south_head", -28.4, 46.15, 2.8, 1.3, 10, 50, rim=0.4, ragged=0.35, age_myr=0.3),
                   hill("old", -32.5, 43.0, 1.5, 2.0, 15, 140, age_myr=0.35, floor_m=-40, concave=0.7, lobes=0.3, rock="{units: [greywacke], thick: [100]}"),
                   table("islet", -26.3, 45.0, 1.2, 1.5, 55, 45, rim=0.4, ragged=0.35, age_myr=0.2)]))
# Stations that did not survive the 128 m runs. They stay written here, with their sizes, for a finer level, but are
# left out of the config so that no ghost shoal is left where the waves planed them off.
REMOVED = ["ring_g1_c"]


def flow(st, cx, cy):
    """One station as a line of yaml: its world place turned into the chain's own at_km / off_km / turn_deg."""
    d = dict(st); x, y, turn = d.pop("x"), d.pop("y"), d.pop("turn")
    d = dict(name=d.pop("name"), kind=d.pop("kind"), at_km=round(x - cx + 12, 2), off_km=round(y - cy, 2), turn_deg=turn, **d)
    val = lambda v: LIME if v == "LIME" else (repr(v).lower() if isinstance(v, bool) else str(v))
    return "{" + ", ".join(f"{k}: {val(v)}" for k, v in d.items()) + "}"


prov = f"  {A}\n"
for name, land, pts, up, start, edge, rock, extra, after, note in PIECES:
    prov += f"  - name: {name}   # PROPOSAL. {note}\n    land: {land}\n    outline: {W(pts)}\n    uplift: {up}\n    start_m: {start}\n    edge_km: {edge}\n"
    prov += ("    after_belts: true\n" if after else "") + "".join(f"    {e}\n" for e in extra) + f"    rock: {rock}\n"
prov += f"  {Z}\n"

areas = f"    {A}\n"
for name, how, pts, depth, edge, lobes, extra, note in AREAS:
    areas += f"    - name: {name}" + (f"   # PROPOSAL. {note}" if note else "") + f"\n      {how}: {W(pts) if how == 'outline' else line(pts)}\n"
    areas += "".join(f"      {e}\n" for e in extra) + f"      depth_m: {depth}\n      edge_km: {edge}\n      lobes_km: {lobes}\n"
areas += f"    {Z}\n"

chains = f"  {A}\n"
for g in GROUPS:
    cx, cy = g["at"]
    chains += f"  - name: {g['name']}   # PROPOSAL. {g['note']}\n    land: {g.get('land', RING)}\n    line: [[{cx - 12:.2f}, {cy:.2f}], [{cx + 12:.2f}, {cy:.2f}]]\n"
    chains += "".join(f"    {h}\n" for h in g["head"]) + "    stations:\n" + "".join(f"      - {flow(s, cx, cy)}\n" for s in g["stations"] if (g["name"] + "_" + s["name"]) not in REMOVED)
chains += f"  {Z}\n"


def before(marker, block):
    global text
    assert text.count(marker) == 1, marker
    text = text.replace(marker, block + marker)


before("\n# Rock recipes.", areas)
before("\nbelts:\n", prov)
before("\n# Rock. k is erodibility", "\n" + chains.rstrip("\n"))

# land names and run boxes: added once, outside the marked blocks (the only such edits)
m = re.search(r"^lands: \[(.*?)\]", text, flags=re.M); have = [s.strip() for s in m.group(1).split(",")]
text = text[:m.start(1)] + ", ".join(have + [n for n in (RING, MID) if n not in have]) + text[m.end(1):]
BOXES = [("outer_ring", "[-38, 46, 28, 108]", "the outer ring's east and south (PROPOSAL)"), ("ring_west", "[-102, -74, 52, 82]", "the outer ring west of South (PROPOSAL)"),
         ("middle_isles", "[-38, -8, -2, 52]", "the two middle islands of the inner sea (PROPOSAL)")]
for name, box, note in BOXES:
    if not re.search(r"^    " + name + r":", text, flags=re.M):
        before("\n  base_level_m:", f"\n    {name}: {box}     # {note}")
CFG.write_text(text)
print("wrote", len(PIECES), "provinces,", len(AREAS), "sea-floor areas and", sum(len(g["stations"]) for g in GROUPS) - len(REMOVED), "stations in", len(GROUPS), "groups;", len(REMOVED), "left out for a finer level")
