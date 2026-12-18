"""North's east front and tail, written into config/planet.yaml. A PROPOSAL (18 December).

The 64 m run showed a wall: North's plateau of very hard gneiss (k 0.045) stood against the lee's sandstone and shale
(k 0.6 and 2.2) along one nearly straight rock contact, so the lee wore down to base level and the plateau did not:
a drop of about 1,000 m in 2 to 3 km, with a featureless sheet in front. Real plateau edges of this kind step down
through foothills and outliers over 10 to 20 km: the Highland edge into Strathmore, the Scandinavian mountains into
Norrland, the Blue Ridge into the Piedmont. The cure here is in the rock, not a blur:
- a foothill belt of ordinary gneiss (k 0.45) with knots of the hard gneiss in it, with an irregular edge: the knots
  stand up as spurs and hills, the softer rock between them is cut into embayed valleys;
- outliers of the hard gneiss standing out of the lowland, as the Sidlaw Hills and Bennachie do;
- the lee's own beds carry lava sheets that hold up low ridges (set by hand in the north_lee entry);
- the tail's coasts, which were drawn as long straight sides, wander (only the tail part of each outline is moved).
Pieces are given in world km and written through W() (studies/layout/shapes.py), as the outer-shape builder does.
Usage, from the repository root: python3 studies/layout/north_front/build.py
It rewrites its own block between "# >>> north front" and "# <<< north front", and the outlines of `north` and
`north_lee` (marked "north front" beside them). Run it again after changing a piece.
"""
import pathlib, re, sys
import numpy as np
from scipy import ndimage as ndi
sys.path.insert(0, ".")

CFG = pathlib.Path("config/planet.yaml")
A, Z = "# >>> north front (PROPOSAL, written by studies/layout/north_front/build.py)", "# <<< north front"
text = CFG.read_text()
text = re.sub(r"\n[ ]*" + re.escape(A) + r".*?" + re.escape(Z) + r"\n", "\n", text, flags=re.S)
CFG.write_text(text)

from studies.layout.shapes import W, blob      # noqa: E402
from sim.tectonics import curve                  # noqa: E402

# the original hand-drawn outlines (design km); only the stretch inside TAIL is made to wander
NORTH = [[-67, -86], [-57, -87], [-50, -81], [-47, -70], [-44, -60], [-40, -52], [-36, -45], [-32, -40.5], [-38, -37.5],
         [-48, -40], [-56, -42.2], [-66, -44.8], [-75, -47.4], [-80, -53], [-81.5, -60], [-80, -70], [-77.5, -77.5], [-73.5, -82.5]]
LEE = [[-50, -79], [-46.5, -70], [-43.5, -60], [-39.5, -52], [-35, -45], [-32, -40.5], [-38, -38], [-46, -40.5], [-48.8, -42.6],
       [-45.6, -44.8], [-49.4, -46.9], [-46.7, -49.0], [-50.3, -51.8], [-47.3, -54.5], [-51.8, -57.2], [-47.7, -60.0], [-51.4, -62.5],
       [-48.4, -65.0], [-52.6, -67.5], [-49.8, -70.0], [-53.4, -72.2], [-48.6, -74.5], [-52.7, -76.8]]


def tail_wander(pts, step=0.3):
    """Densify the outline and move the tail's coast (east of x -58, south of y -64) along its normal by a noise that is
    the same for both outlines (read at the point's position), so the two stay together: bays and points of 0.5 to 1.5 km."""
    out = curve(pts, closed=True, step_km=step / 1.3)[:-1]           # the same smooth curve the builder draws through them
    tg = np.roll(out, -1, 0) - np.roll(out, 1, 0); nr = np.stack([-tg[:, 1], tg[:, 0]], 1) / (np.hypot(tg[:, 0], tg[:, 1])[:, None] + 1e-9)
    g = np.random.default_rng(7)                                     # a fixed 2-d noise field, so both outlines read the same values
    field = sum(a * ndi.zoom(g.standard_normal((n, n)), 64 / n, order=3)[:64, :64] for n, a in ((10, 1.0), (22, 0.6), (44, 0.35)))
    field /= np.abs(field).max()
    fx, fy = (out[:, 0] + 66) / 40 * 63, (out[:, 1] + 70) / 40 * 63
    v = ndi.map_coordinates(field, [fy, fx], order=1, mode="nearest")
    m = np.clip((out[:, 0] + 58) / 4, 0, 1) * np.clip((out[:, 1] + 64) / 4, 0, 1)
    moved = out + nr * (1.6 * v * m)[:, None]
    keep = [moved[0]]
    for r in moved[1:]:
        if np.hypot(*(r - keep[-1])) > 0.15: keep.append(r)
    return "[" + ", ".join("[%.2f, %.2f]" % tuple(r) for r in keep) + "]"


FRONT = [   # the foothill belt, world km: east edge with spurs going south, then the embayed west edge going north
    (-50.5, -66.5), (-47.8, -64.6), (-49.6, -63.2), (-50.4, -61.8), (-46.6, -60.3), (-48.2, -59.0), (-49.8, -58.2),
    (-47.6, -56.6), (-49.4, -55.4), (-50.2, -54.2), (-46.2, -53.2), (-45.0, -52.0), (-47.6, -51.4), (-49.2, -50.2),
    (-47.8, -49.2), (-49.6, -47.6), (-50.8, -46.6), (-53.0, -46.4),
    (-55.4, -47.2), (-54.2, -48.8), (-56.4, -50.2), (-55.0, -51.6), (-53.6, -53.4), (-55.8, -54.2), (-57.0, -55.6),
    (-55.2, -57.4), (-56.6, -59.2), (-55.4, -61.0), (-56.8, -62.8), (-55.0, -64.6), (-53.6, -66.6), (-52.0, -67.4)]
FRONT_ROCK = "{units: [gneiss, north_gneiss, gneiss], thick: [70, 45, 50], folds: [3.6, 110, 20], bodies: {unit: north_gneiss, size_km: 2.2, above: 0.35}}"
# (name, centre x, y, half-axes a, b km, turn, start_m, uplift, comment)
OUTLIERS = [
    ("north_outlier_1", -45.6, -57.6, 1.6, 1.1, 30, 380, 0.04, "outliers of the hard gneiss standing out of the lowland in front of the edge: the Sidlaw Hills in Strathmore, Bennachie in Aberdeenshire"),
    ("north_outlier_2", -43.4, -54.0, 1.3, 1.0, -20, 320, 0.04, None),
    ("north_outlier_3", -42.6, -59.6, 1.0, 0.8, 60, 280, 0.04, None),
    ("north_outlier_4", -39.6, -50.6, 1.2, 0.9, 10, 260, 0.04, None),
    ("north_outlier_5", -35.2, -43.6, 1.5, 1.0, 50, 260, 0.04, "a knob of the old rock at the tail's end, which holds a headland against the waves"),
    ("north_outlier_6", -44.2, -44.0, 1.1, 0.9, -40, 240, 0.04, None),
]

blk = f"\n  {A}\n"
blk += ("  - name: north_front   # the foothill belt in front of the plateau edge: ordinary gneiss with knots and bands of the hard gneiss.\n"
        "    land: north           # The knots stand up as spurs and hills, the softer rock between is cut into embayed valleys (PROPOSAL)\n"
        f"    outline: {W(FRONT)}\n    uplift: 0.035\n    start_m: 520\n    start_rough_m: 220\n    edge_km: 2.5\n    rough: [0.5, 3.0]\n    rock: {FRONT_ROCK}\n")
for name, x, y, a, b, turn, start, up, note in OUTLIERS:
    blk += (f"  - name: {name}" + (f"   # {note} (PROPOSAL)" if note else "") + f"\n    land: north\n    outline: {W(blob(name, x, y, a, b, turn, 0.4))}\n"
            f"    uplift: {up}\n    start_m: {start}\n    start_rough_m: 60\n    edge_km: 1.2\n    rock: *north_basement\n")
blk += f"  {Z}\n"


def set_outline(entry, value):
    global text
    m = re.search(r"  - name: " + entry + r"\b.*?\n((?:    .*\n)+)", text); assert m, entry
    body = m.group(1)
    body = re.sub(r"    outline:.*\n(?:              .*\n)*", f"    outline: {value}   # north front (PROPOSAL): the tail's coast made to wander\n", body)
    text = text[:m.start(1)] + body + text[m.end(1):]


set_outline("north", tail_wander(NORTH))
set_outline("north_lee", tail_wander(LEE))
marker = "  - name: north_coast "
assert text.count(marker) == 1
text = text.replace(marker, blk.lstrip("\n") + marker)
CFG.write_text(text)
print("wrote north front:", 1 + len(OUTLIERS), "provinces and 2 outlines")
