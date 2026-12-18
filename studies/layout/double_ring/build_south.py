"""South, the big island of the southern outer ring, written into config/planet.yaml. A PROPOSAL.

Usage, from the repository root:  python3 studies/layout/double_ring/build_south.py
It rewrites only its own blocks, between the lines "# >>> south" and "# <<< south" (sea floor, provinces, belts,
faults), adds `south` to the `lands` list and adds the run box `south`. Safe to run twice; run it again after changing
a piece. It does not touch the island chains: the old `land: arc` chain islands that sit where South goes must be taken
out (or rebuilt elsewhere) by whoever owns them. Prove it with:  python3 -m sim.planet medium south

What South is (Nick, 17 December): a big island, not a rival to the main lands. Swamp and mangrove on the calm inner
(north) shore, jungle behind, cloud-forest mountains as a spine on the ocean (south) side, steep to the trench, and a
dry west end. Geology (a proposal): an outer-arc island with no volcano. The southern plate goes down at the trench and
scrapes its sea-floor mud, sandstone and slivers of old ocean crust into a wedge; the wedge is pushed up fastest right
behind the ocean coast, along a fault, and carries raised coral limestone on its top and its ends. The inner side
sinks gently and fills with young mud. The real pattern is the Banda outer arc (Timor, Seram) and the islands off
Sumatra (Nias, Siberut).

THE COLLAGE (Nick's rule: borrow single features from several real places, never one real island's outline):
  spine close behind a fault-straight ocean coast, cut by gorges      Crete's Sfakia coast; Seram's Manusela range
  the range broken into separate massifs by cross faults              Timor's fault-bounded blocks
  blocks of hard limestone standing out of scaly clay                 the "fatu" limestone crags of Timor
  the range turning north at the west end, across the trade wind,     the Guanica dry forest in the lee of Puerto Rico's
    with a dry end in its lee                                           Cordillera Central
  dry stair-step limestone tableland at that west end                 Sumba's raised reef terraces
  dry limestone islets off the west end, across a narrow strait       Semau and Rote off Timor; the Batu islands off Nias
  a hard limestone finger out into the inner sea, a wet valley on     the Karpas of Cyprus, in small
    its west side and an open V-shaped bay on its east
  a low limestone ridge along the middle of the inner coast           the Baucau plateau of Timor
  a river delta built into a quiet shallow sea                        the Mahakam delta on Borneo
  a shallow muddy bay ringed by mangrove                              Florida Bay and Whitewater Bay (Everglades); the Sundarbans
  a hilly cape that hooks round the bay and shelters it               the Nicoya peninsula and its gulf, Costa Rica
  an islet in the bay mouth off the hook's tip                        Isla Chira in the Gulf of Nicoya
  NOT BUILT: the ria and the islet off the east point. Both were tried and taken out; see the lessons below.

LESSONS (from studies/layout/outer_shapes/build.py, kept; and from South's own runs, added at the bottom):
- draw every island, bay and cape with blob, eel or wobble, in a size ladder; never an oval, capsule or straight block;
- sunk water gets a wandering outline, a soft edge (0.7 to 2 km) and a start no deeper than the sea around it;
- waves cut every exposed shore back by about half a km, so islands are drawn about 1.2 km wider than they should end
  up, in hard rock; the long run has the sea 30 m lower than today, so low ground must end 30 m above that sea to be land;
- rias are made by pushing hard-rock fingers out to sea, not by sinking a wedge below mountains;
- a river mouth keeps its sand only where the WATER it meets belongs to a province with kept_share (sim/lem.c reads the
  share at the first sea cell), so the swamp shelf is a province, not a sea-floor area;
- a belt adds its uplift to every province painted before the belts, even far out on its tail: low ground that must stay
  low is painted after the belts (after_belts), where its uplift is exactly what is written;
- the model's swell comes from where its wind does (the trade wind, east-north-east), so on this island the "calm inner
  shore" is the windward one for waves: the swamp is calm only because the hooked cape stands upwind of it.
- South alone (box -98..-34, 72..114, 128 m cells) runs in about 30 seconds, so a piece can be tried quickly;
- the builder's own variation along a belt (belt_saddles) ran from 1.9 times in South's west to its floor of 0.3 times in
  the east, so one belt gave a lopsided range. The spine is two belts with different written uplift; and a belt still
  lifts the ground about 8 km past its last point, so the east belt starts well short of the strong stretch;
- the two finer warps stretch, squeeze, move and at folds DOUBLE a shape a km or two across (one islet got a twin 4 km
  away). Islets are written with placed(), in world km, and kept out of the fold near x -93..-90, y 76..79.5;
- the same warps thinned the hooked cape at its bend and the sea cut through, leaving its tip an island for three runs.
  A patch written in world km over the bend (south_hook_neck) joined it;
- THE RIA FAILED, FIVE WAYS, AND IS TAKEN OUT. A sunk valley in the dry tableland with no river filled to dry land with
  80 to 110 m of sediment (190 m at most) at sinking rates of 0, -0.008 and -0.01 mm a year, with or without a low kept_share; at -0.03
  with an uneven floor it stayed open but as a hole 430 m deep beside a sea 200 m deep. A narrow inlet left between two
  hard limestone headlands filled with 136 m of sediment too, and the outer headland was planed to a shoal. At 128 m
  cells the model does not hold narrow sheltered water on this coast: try a ria again at the finer region level;
- the islet off the east point was planed off by the waves in two runs and left a pale shoal, so it is taken out;
- a dry end needs high ground UPWIND of it. The trade wind comes from the east-north-east, so a west end beyond an
  east-west spine was the wettest part of the island (run 1). The range now turns north at the west end and stands across
  the wind; the tableland in its lee gets 0.4 m of rain a year;
- for the same reason the ocean (south) face of the spine is its lee side: the cloud forest is on the north-running west
  range and the east massif, where the wind strikes, not along the whole ocean face;
- the same written design gave peaks from 1,320 to 1,450 m over four runs when only far-off pieces changed: quote heights
  as a range, not to the metre.
"""
import pathlib, re, sys
import numpy as np
sys.path.insert(0, ".")

CFG = pathlib.Path("config/planet.yaml")
A, Z = "# >>> south (PROPOSAL, written by studies/layout/double_ring/build_south.py)", "# <<< south"
BOX = [-98, -34, 72, 114]
text = CFG.read_text()
text = re.sub(r"\n[ ]*" + re.escape(A) + r".*?" + re.escape(Z) + r"\n", "\n", text, flags=re.S)      # drop the old blocks
CFG.write_text(text)                                                 # so the warp below is read from a config without them

from studies.layout import shapes      # noqa: E402  (after the old blocks are dropped)
from studies.layout.shapes import W, blob, eel, wobble, warp      # noqa: E402


def line(pts, step=1.0):
    """An open line (belt, fault) moved against the widest warp, like W() but not closed."""
    q = np.array(pts, float); out = []
    for a, b in zip(q[:-1], q[1:]):
        k = max(1, int(np.hypot(*(b - a)) / step)); out += [a + (b - a) * i / k for i in range(k)]
    out.append(q[-1])
    return "[" + ", ".join("[%.2f, %.2f]" % tuple(r) for r in np.round(warp(out), 2)) + "]"


def placed(pts):
    """A small islet given in world km, written so that it comes out at that place and size whatever the warp does there.

    The builder's two finer warps stretch or squeeze a shape a km or two across by anything from 0.2 to 5 times in area
    and move it by about a km (measured over South's box). W() leaves them alone, which is right for a coast tens of km
    long and wrong for an islet. Here the whole warp is fitted by a straight-line map over the islet's own footprint, as
    sim/tectonics.py does for banks (Design.place), and the outline is drawn through it. Its coves and points stay.
    Returns the outline already formatted: do not pass it through W() again.
    """
    q = np.array(pts, float); c = q.mean(0); r = max(1.0, 1.25 * float(np.hypot(*(q - c).T).max()))
    g = np.linspace(-r, r, 17); gx, gy = np.meshgrid(g, g); k = gx * gx + gy * gy <= r * r
    X, Y = (c[0] + gx[k]).astype(np.float32), (c[1] + gy[k]).astype(np.float32); wx, wy = np.zeros_like(X), np.zeros_like(X)
    for amp, wl in shapes.cfg["warp_km"]:
        wx += amp * shapes.noise(f"warp_x_{wl}", X, Y, wl, 2, shapes.MIN); wy += amp * shapes.noise(f"warp_y_{wl}", X, Y, wl, 2, shapes.MIN)
    M = np.stack([np.ones(k.sum()), gx[k], gy[k]], 1)
    sx, sy = np.linalg.lstsq(M, X + wx, rcond=None)[0], np.linalg.lstsq(M, Y + wy, rcond=None)[0]
    J = np.array([[sx[1], sx[2]], [sy[1], sy[2]]]); sv = np.linalg.svd(J, compute_uv=False)
    if sv.min() < 0.4 or sv.max() > 2.5:                              # where the warp nearly folds, only undo its mean stretch
        J = np.eye(2) * np.sqrt(max(abs(np.linalg.det(J)), 0.2))
    keep = []                                                        # the builder's spline refuses points that coincide
    for v in np.round(np.array([sx[0], sy[0]]) + (q - c) @ J.T, 2):
        if not keep or np.hypot(*(v - keep[-1])) > 0.12: keep.append(v)
    while len(keep) > 3 and np.hypot(*(keep[0] - keep[-1])) <= 0.12: keep.pop()
    return "[" + ", ".join("[%.2f, %.2f]" % tuple(v) for v in keep) + "]"


# ---------------------------------------------------------------------------------------------- rock (existing units only)
MELANGE = "{units: [greywacke, shale], thick: [240, 130], folds: [2.6, 160], along: south_spine, bodies: {unit: limestone, size_km: 2.6, above: 0.95}}"
CREST = "{units: [limestone, shale], thick: [330, 70], folds: [3.0, 150], along: south_spine}"
TABLE = "{units: [limestone, clay], thick: [230, 30], dip: [20, 10]}"
HARDLIME = "{units: [limestone, shale], thick: [260, 40], folds: [3.2, 120, 60]}"
OPHIOLITE = "{units: [basalt, shale], thick: [300, 60], folds: [2.2, 120], along: south_spine}"
ROCKY = ["start_rough_m: 30", "rough: [0.7, 1.5]"]          # lumpy ground, so each shore is its own
SOFT = ["rough: [0.5, 4.0]"]                               # an uneven floor under sunk water

# ---------------------------------------------------------------------------------------------- the ocean coast and the spine
# The ocean (south) coast: fault-straight reaches that step sideways at two cross faults, as Crete's south coast does.
COAST_S = [(-84.5, 93.6), (-82.0, 96.1), (-79.0, 99.0), (-76.0, 101.8), (-75.2, 103.5), (-71.0, 105.5), (-66.5, 107.6), (-62.0, 107.9), (-58.0, 108.0),
           (-54.5, 106.6), (-51.5, 105.4), (-50.4, 103.4), (-47.5, 100.5), (-44.6, 97.6), (-43.2, 95.2), (-43.0, 93.0)]
# The inner foot of the mountain block. At the west it turns north with the range, which here follows the bend of the arc
# to the north coast and so stands across the trade wind, upwind of the west end.
FOOT_N = [(-45.0, 91.5), (-48.5, 93.6), (-52.5, 95.2), (-57.0, 96.0), (-60.5, 96.4), (-62.5, 94.0), (-66.0, 92.6), (-69.5, 92.0), (-72.5, 90.6),
          (-75.0, 91.4), (-76.6, 89.0), (-76.4, 85.0), (-77.4, 82.6), (-80.4, 81.8), (-82.2, 83.5), (-82.4, 88.0), (-83.5, 91.5)]
SPINE = [(-79.4, 83.8), (-80.3, 87.5), (-80.2, 91.5), (-78.3, 95.6), (-74.6, 99.6), (-70.0, 102.4), (-65.0, 104.2), (-59.0, 104.6), (-53.5, 102.8), (-49.0, 99.2), (-46.0, 95.4)]
SPINE_W = SPINE[:7] + [(-61.5, 104.7)]
SPINE_E = [(-58.5, 104.6)] + SPINE[8:]      # it starts well east of the high-variation stretch: a belt reaches about 8 km past its end


def inner(pts, km):
    """The line moved km to its left (the inner-sea side, looking along it)."""
    q = np.array(pts, float); tg = np.gradient(q, axis=0); tg /= np.hypot(*tg.T)[:, None]
    return (q + km * np.stack([tg[:, 1], -tg[:, 0]], 1)).tolist()


# (name, outline, uplift, start_m, edge_km, rock, extra yaml lines, after_belts, comment)
PIECES = [
    # ---- painted before the belts: the mountain block, which the spine belt lifts
    ("south_body", wobble("south_body", COAST_S + FOOT_N, 0.3, 3.0), 0.06, None, 1.0, MELANGE, [], False,
     "the scraped-up wedge: folded sea-floor sandstone and scaly clay with crags of limestone in it. Timor, Seram, Nias"),
    ("south_west_table", wobble("south_west_table", [(-88.4, 86.8), (-88.9, 84.2), (-88.0, 81.7), (-86.2, 81.8), (-84.0, 82.6), (-82.0, 82.0), (-80.4, 81.6), (-79.0, 82.6),
                                                     (-79.2, 86.0), (-79.4, 90.0), (-80.5, 93.0), (-84.5, 94.4), (-87.2, 91.6)], 0.35, 3.0),
     0.015, 150, 0.9, TABLE, ["runoff_share: 0.3", "start_rough_m: 18"], False,
     "the dry west end, in the lee of the range: a tableland of raised coral limestone that swallows what little rain it gets. Sumba's reef terraces"),
    ("south_crest", eel("south_crest", inner(SPINE, 0.9), [3.0, 4.0, 4.4, 4.6, 5.0, 5.4, 5.6, 5.4, 5.0, 4.4, 3.4], 0.25), 0.22, 120, 1.0, CREST, ["runoff_share: 0.6"], False,
     "hard folded limestone along the crest, which holds the peaks and the gorge walls. Crete's White Mountains; Seram's Manusela range"),
    ("south_ophiolite", blob("south_ophiolite", -55.5, 99.6, 3.4, 2.0, -12, 0.3), 0.07, 90, 1.0, OPHIOLITE, [], False,
     "a sliver of old ocean crust caught in the wedge: dark, bare hills. The Ocussi ophiolite of Timor"),
    # ---- painted after the belts: the low inner side, the cape and the islets, each with exactly its own uplift
    ("south_swamp_shelf", wobble("south_swamp_shelf", [(-64.6, 85.0), (-61.0, 83.4), (-57.0, 83.0), (-53.5, 83.6), (-50.0, 83.6), (-46.5, 85.0), (-44.6, 88.0),
                                                       (-45.4, 91.4), (-48.5, 92.6), (-52.0, 93.8), (-55.5, 93.2), (-58.0, 90.8), (-59.5, 88.6), (-62.5, 88.4), (-64.8, 87.2)], 0.5, 4.0),
     0.0, 4, 1.6, "*young", ["kept_share: 3.0"], True,
     "the shallow muddy floor of the inner shore, about 25 m deep before the rivers fill it: its quiet water keeps the rivers' mud. Florida Bay"),
    ("south_lowland", wobble("south_lowland", [(-72.0, 91.0), (-70.5, 89.2), (-66.0, 88.8), (-62.8, 88.2), (-61.6, 86.8), (-58.6, 87.6), (-57.2, 90.2), (-55.0, 92.4),
                                               (-51.6, 93.0), (-48.6, 91.6), (-46.4, 90.6), (-44.8, 92.4), (-47.0, 94.5), (-52.0, 96.2), (-57.0, 97.0), (-61.0, 97.4),
                                               (-63.5, 95.6), (-67.0, 93.8), (-70.0, 93.2)], 0.4, 3.0),
     0.07, 60, 1.5, "*lowland_beds", ["start_rough_m: 14", "rough: [0.5, 5.0]", "kept_share: 2.0"], True,
     "the jungle lowland behind the swamp: low hills of young sandstone and shale worn off the range. The north-coast plains of Seram"),
    ("south_west_vale", wobble("south_west_vale", [(-77.0, 83.0), (-75.0, 82.4), (-74.2, 84.5), (-73.6, 87.5), (-72.6, 90.5), (-73.5, 92.0), (-75.8, 91.6), (-76.8, 88.5), (-76.6, 85.5)], 0.3, 3.0),
     0.06, 55, 1.2, "*lowland_beds", ["start_rough_m: 12", "rough: [0.5, 4.0]"], True,
     "the wet valley between the range and the limestone arm, along a cross fault; its river takes the rain the range wrings out"),
    ("south_vale", eel("south_vale", [(-62.2, 95.6), (-61.2, 92.4), (-60.5, 89.4), (-60.0, 87.0)], [1.6, 1.9, 2.1, 2.2], 0.25, (False, False)),
     0.03, 42, 0.8, "*young", ["kept_share: 4.0"], True,
     "the main river's valley across the lowland, a little lower than the ground beside it, so the river comes out at the delta"),
    ("south_delta", blob("south_delta", -60.0, 86.0, 3.0, 2.2, -15, 0.3), 0.0, 34, 1.0, "*young", ["kept_share: 6.0"], True,
     "the delta: a lobe of river mud built out into the quiet shallow sea. The Mahakam delta on Borneo"),
    ("south_swamp_bay", blob("south_swamp_bay", -52.0, 89.6, 3.4, 2.2, 15, 0.3), -0.008, -6, 1.2, "*young", SOFT, True,
     "the swamp bay: a shallow basin that sinks a little faster than mud fills it, ringed by mangrove. Whitewater Bay in the Everglades"),
    ("south_front_hills", eel("south_front_hills", [(-70.2, 87.8), (-67.0, 86.5), (-64.0, 86.3)], [2.6, 3.0, 2.2], 0.35), 0.05, 110, 0.6, HARDLIME,
     ["runoff_share: 0.5"] + ROCKY, True, "a low ridge of raised reef limestone along the middle of the inner coast. The Baucau plateau of Timor"),
    ("south_arm", eel("south_arm", [(-70.8, 90.8), (-72.2, 88.0), (-73.3, 85.4), (-73.9, 83.2), (-74.1, 81.6)], [3.6, 3.2, 2.8, 2.4, 1.6], 0.35, (False, True)),
     0.06, 150, 0.6, HARDLIME, ["runoff_share: 0.5"] + ROCKY, True,
     "a hard limestone finger pushed out into the inner sea, with a bay on its east side. The Karpas of Cyprus, in small"),
    ("south_hook", eel("south_hook", [(-45.2, 93.4), (-44.0, 90.6), (-44.4, 87.8), (-46.6, 85.8), (-49.8, 85.0), (-52.6, 85.9)], [4.4, 3.6, 3.6, 4.2, 3.6, 2.2], 0.35, (False, True)),
     0.09, 170, 0.6, HARDLIME, ["runoff_share: 0.5"] + ROCKY, True,
     "the hooked cape: a hilly limestone ridge that bends back west round the swamp bay and keeps the swell out. The Nicoya peninsula and its gulf"),
    ("south_hook_neck", placed(blob("south_hook_neck", -48.7, 84.9, 1.6, 1.3, -30, 0.3)), 0.09, 150, 0.5, HARDLIME, ROCKY, True,
     "the bend of the hook, written in world km: the fine warps had thinned the cape here and the sea cut through it"),
    ("south_isle_hook", placed(blob("south_isle_hook", -55.2, 85.3, 1.25, 0.95, 25, 0.35)), 0.04, 110, 0.4, HARDLIME, ROCKY, True,
     "an islet in the bay mouth off the hook's tip. Isla Chira in the Gulf of Nicoya"),
    ("south_isle_w1", placed(eel("south_isle_w1", [(-88.9, 79.2), (-88.8, 77.6), (-88.0, 76.0)], [1.6, 2.4, 1.5], 0.4)), 0.04, 120, 0.5, TABLE, ["runoff_share: 0.3"] + ROCKY, True,
     "dry limestone islets off the west end, one big, the rest small, across a narrow strait. Semau and Rote off Timor; the Batu islands off Nias"),
    ("south_isle_w2", placed(blob("south_isle_w2", -91.5, 81.0, 1.05, 0.8, 70, 0.38)), 0.04, 100, 0.4, TABLE, ["runoff_share: 0.3"] + ROCKY, True, None),
    ("south_isle_w3", placed(blob("south_isle_w3", -89.5, 75.3, 0.85, 0.65, 20, 0.38)), 0.04, 90, 0.3, TABLE, ["runoff_share: 0.3"], True, None),
]

# ---------------------------------------------------------------------------------------------- sea floor
AREAS = [
    ("south_swell", wobble("south_swell", [(-95.5, 80.5), (-92.5, 76.0), (-84.0, 77.5), (-74.0, 78.0), (-64.0, 79.5), (-55.0, 80.0), (-47.0, 81.5), (-40.5, 85.0), (-37.2, 92.0),
                                           (-39.5, 97.5), (-48.0, 99.0), (-60.0, 103.0), (-72.0, 100.0), (-81.0, 93.5), (-88.0, 91.5), (-93.0, 87.0)], 0.8, 6.0),
     -170, 4.0, "the top of the scraped-up wedge South stands on; it ends at the ocean coast, where the floor drops straight toward the trench"),
    ("south_west_bank", wobble("south_west_bank", [(-89.2, 83.6), (-91.0, 82.6), (-92.4, 81.4), (-92.2, 80.4), (-90.4, 80.2), (-89.6, 79.2), (-89.7, 76.0), (-90.3, 73.8), (-88.4, 73.0), (-86.6, 74.8), (-86.6, 78.6), (-87.2, 81.2)], 0.3, 3.0),
     -32, 1.5, "the drowned limestone platform that carries the western islets"),
]

sea = f"    {A}\n"
for name, pts, depth, edge, note in AREAS:
    sea += f"    - name: {name}   # {note}\n      outline: {W(pts)}\n      depth_m: {depth}\n      edge_km: {edge}\n"
sea += f"    {Z}\n"

prov = f"  {A}\n"
for name, pts, up, start, edge, rock, extra, after, note in PIECES:
    prov += f"  - name: {name}" + (f"   # {note}" if note else "") + f"\n    land: south\n    outline: {pts if isinstance(pts, str) else W(pts)}\n    uplift: {up}\n"
    prov += (f"    start_m: {start}\n" if start is not None else "") + f"    edge_km: {edge}\n" + ("    after_belts: true\n" if after else "")
    prov += "".join(f"    {e}\n" for e in extra) + f"    rock: {rock}\n"
prov += f"  {Z}\n"

belt = f"""  {A}
  south_spine:                    # the spine, close behind the ocean coast: short and steep to the ocean, long slopes to the inner shore
    line: {line(SPINE_W)}
    uplift: 0.67                  # the builder's own variation along a belt (belt_saddles) is at its top here, 1.9 times
                                  # (0.42 until 18 Dec: raised by 1.6 when the trade-wind rain was corrected and wore the spine down to 890 m)
    half_width_km: [5.0, 1.8]     # [inner-sea side, ocean side]
    strands_km: 5.0               # a second, lower range on the inner side, with a long valley between
    taper_km: 5
  south_spine_east:               # the same spine east of the main river's pass
    line: {line(SPINE_E)}
    uplift: 4.64                  # and at its floor here, 0.3 times, so the written figure is three times the real one
    half_width_km: [5.0, 1.8]
    strands_km: 5.0
    taper_km: 5
  {Z}
"""

FAULTS = [
    ("south_front", [(-89.2, 84.0), (-88.8, 87.5), (-87.5, 91.0), (-84.5, 93.9), (-80.0, 98.3), (-76.0, 102.1), (-72.0, 105.3), (-66.5, 107.9), (-58.0, 108.3), (-51.5, 105.7), (-47.5, 100.8), (-43.6, 96.2)],
     "strength: 0.8, wander: 0.5", "the fault that keeps the ocean coast straight and steep"),
    ("south_cross_0", [(-84.6, 81.0), (-84.0, 85.0), (-83.0, 89.0), (-82.4, 92.5)], "strength: 0.6", "a fault through the tableland; a dry valley follows it"),
    ("south_cross_1", [(-75.2, 104.2), (-75.4, 100.0), (-75.6, 95.5), (-75.6, 91.5)], "strength: 0.8", "cross faults: the coast steps sideways at them, gorges and passes follow them; this one runs out north into the wet valley"),
    ("south_cross_2", [(-62.6, 108.4), (-62.8, 104.5), (-62.2, 100.0), (-61.8, 96.2)], "strength: 0.7", "the pass at the head of the main river"),
    ("south_cross_3", [(-50.6, 104.6), (-51.6, 100.5), (-53.0, 96.5), (-53.2, 93.4)], "strength: 0.8", "this one runs out north into the swamp bay"),
]
flt = f"  {A}\n" + "".join(f"  {n}: {{line: {line(p)}, {kw}}}   # {note}\n" for n, p, kw, note in FAULTS) + f"  {Z}\n"


def before(marker, block):
    global text
    assert text.count(marker) == 1, marker
    text = text.replace(marker, block + marker)


before("\n# Rock recipes.", sea)
before("\nbelts:\n", prov)
before("belt_saddles:", belt)
before("fault_half_width_km:", flt)
m = re.search(r"^lands: \[(.*?)\]", text, flags=re.M); assert m, "lands"
if "south" not in [s.strip() for s in m.group(1).split(",")]:
    text = text[:m.start()] + f"lands: [{m.group(1)}, south]" + text[m.end():]
if not re.search(r"^    south: \[", text, flags=re.M):
    before("  base_level_m:", f"    south: {BOX}         # South, the big island of the outer ring, alone (PROPOSAL)\n")
CFG.write_text(text)
print("wrote", len(PIECES), "provinces,", len(AREAS), "sea-floor areas, 2 belts and", len(FAULTS), "faults for South")
