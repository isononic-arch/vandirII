"""Outer-shape options for the four main lands, sketched on the whole-map run (out/planet/L0_128.npz). A PROPOSAL.
Usage, from the repository root: python3 studies/layout/outer_shapes/sketch.py studies/layout/outer_shapes/outer_shape_options.png
"""
import sys; sys.path.insert(0, ".")
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.patheffects as pe
from matplotlib.patches import Polygon, Ellipse
from sim import maps
d = np.load("out/planet/L0_128.npz", allow_pickle=True)
h, dx, x0, z0, oc = d["h"], float(d["dx"]), float(d["x0"]), float(d["z0"]), d["ocean"]
ny, nx = h.shape; img = maps.relief(h, oc, dx); YB = 52
rows = int((YB - z0/1000)*1000/dx); c0 = int((-100 - x0/1000)*1000/dx); c1 = int((76 - x0/1000)*1000/dx)
fig = plt.figure(figsize=(19.5, 11.6), dpi=125)
ax = fig.add_axes([0.03, 0.04, 0.655, 0.91]); ax.imshow(np.clip(img[:rows, c0:c1]*0.9+0.06, 0, 1), extent=[-100, 76, YB, z0/1000], interpolation="bilinear")
LAND, SEA = "#ff8c1a", "#35e0ff"; st = [pe.withStroke(linewidth=2.4, foreground="#08141f")]
def land(p, **k): ax.add_patch(Polygon(p, closed=True, fc=LAND, ec="#7a3b00", lw=0.7, alpha=0.9, **k))
def sea(p, **k): ax.add_patch(Polygon(p, closed=True, fc=SEA, ec="#063a48", lw=0.7, alpha=0.8, **k))
def isl(x, y, a, b, t=0): ax.add_patch(Ellipse((x, y), a, b, angle=t, fc=LAND, ec="#7a3b00", lw=0.6, alpha=0.92))
def bar(p): ax.plot(*zip(*p), color=LAND, lw=2.6, solid_capstyle="round")
def N(x, y, s): ax.text(x, y, s, color="white", fontsize=10.5, weight="bold", ha="center", va="center", path_effects=st, bbox=dict(boxstyle="circle,pad=0.18", fc="#10202e", ec="white", lw=0.8))
# ---------------- East
sea([(43.8, 24), (48.6, 23.5), (48.2, 13), (47, 3), (45.8, -5), (44.6, -5), (44.4, 3), (44, 13)]); N(41.5, 8, "E1")
for a, b in (((-7.2, -30), (-8.2, -13)), ((-9.0, -3), (-7.0, 6)), ((-6.6, 8), (-5.6, 15))): bar([a, b])
land([(-6, -11), (-9.6, -9.5), (-10.3, -7), (-9, -4.5), (-6, -4)]); N(-13.5, -8, "E2")
for a, b in (((-8.5, 17), (-4.5, 25.5)), ((-11, 19), (-7.5, 27)), ((-5.5, 14.5), (-2.5, 21))): isl((a[0]+b[0])/2, (a[1]+b[1])/2, 9.5, 1.3, 64)
N(-12, 29, "E3")
sea([(15.2, -49.5), (21.5, -49.5), (19.8, -41), (18.6, -36), (17.4, -41)]); isl(31, -51, 5.2, 2.2, -8); bar([(21.8, -49.6), (23.6, -51.2), (23.0, -52.3)]); N(24.5, -55, "E4")
sea([(60.2, 1.6), (64.6, 3.2), (64.6, 4.4), (62.6, 4.6), (63.4, 7.2), (60.6, 8.2), (58.8, 5.2)]); isl(66.2, 3.4, 1.0, 0.8); isl(66.6, 5.6, 0.8, 0.6); N(69.5, 5, "E5")
for a, b, w in (((50.5, 22), (52.8, 31), 1.9), ((54.8, 22), (58.2, 30), 1.9), ((58.5, 19.5), (63.5, 26.5), 1.9)): isl((a[0]+b[0])/2, (a[1]+b[1])/2, np.hypot(b[0]-a[0], b[1]-a[1]), w, np.degrees(np.arctan2(-(b[1]-a[1]), b[0]-a[0])))
N(61, 33, "E6")
bar([(48, -41.5), (52.5, -45.5), (54.8, -45.2), (55.2, -43.4), (54, -42.6)]); N(57.5, -47, "E7")
# ---------------- South-west
sea([(-78.6, -4.5), (-74.6, -4.5), (-76.4, 1.0), (-78.2, 4.4), (-79.4, 1.0)]); sea([(-91.5, 16.5), (-88.4, 20.2), (-84.6, 15.6), (-83.2, 12.2), (-86.6, 13.2)]); N(-96, 13.5, "S1"); N(-73, -6.6, "S1")
sea([(-63, 1.5), (-46, 9.2), (-51.5, 13.2), (-56.5, 12.4), (-61, 9.2)]); N(-52, 4, "S2")
for x, y, a, b in ((-44, 31.5, 2.6, 1.4), (-41.5, 34.5, 1.5, 1.0), (-46.5, 36.5, 1.2, 0.9)): isl(x, y, a, b, 30)
ax.add_patch(matplotlib.patches.Wedge((-57, 46.5), 1.5, 200, 110, width=0.6, fc=LAND, ec="#7a3b00", lw=0.6)); N(-40, 38.5, "S3")
# ---------------- West
sea([(-71.6, -26.4), (-70.4, -27.0), (-68.6, -30.5), (-68.2, -34.6), (-69.6, -34.8), (-70.0, -30.8)]); isl(-84.6, -33.5, 3.6, 1.2, 75); isl(-85.2, -29.0, 3.2, 1.1, 88); isl(-84.4, -24.8, 2.6, 1.0, 100); N(-88.5, -29, "W1")
for p in ([(-82.5, -21), (-81.5, -18.8), (-76.5, -19.6), (-76.8, -20.6)], [(-81, -15.6), (-79.6, -13.6), (-74.6, -15.6), (-75, -16.6)], [(-76.4, -10.6), (-74.4, -9.0), (-71.6, -12.6), (-72.4, -13.4)]): sea(p)
for x, y in ((-83.6, -22.4), (-82.6, -17.0), (-78.6, -11.2)): isl(x, y, 1.0, 0.7)
N(-85.5, -15, "W2")
for x, y, a, b, t in ((-44.2, -31, 5.0, 1.8, 80), (-43.4, -25, 3.4, 1.6, 95), (-41.6, -29, 2.2, 1.1, 70), (-44.4, -19.5, 4.4, 1.7, 100), (-42.6, -14.6, 2.6, 1.3, 80), (-40.8, -21.5, 1.6, 0.9, 60)): isl(x, y, a, b, t)
for p in ([(-46.4, -34), (-46.0, -32.4), (-51.5, -30.2), (-51.9, -31.2)], [(-46.6, -23.4), (-46.4, -21.8), (-52.5, -20.4), (-53.5, -22.8), (-52.4, -22.2)], [(-47.2, -13.4), (-46.8, -12), (-51.6, -12.6), (-51.8, -13.8)]): sea(p)
N(-38, -25, "W3")
bar([(-58.6, -37.6), (-61.5, -39.6), (-64, -39.4)]); N(-61.5, -42.3, "W4")
# ---------------- North
for x, y, a, b, t in ((-88.6, -63.5, 4.2, 1.5, 100), (-89.6, -68.6, 3.4, 1.4, 95), (-88.4, -77, 4.4, 1.6, 75), (-86, -82, 3.4, 1.3, 60), (-90.6, -73, 1.6, 1.0, 90)): isl(x, y, a, b, t)
N(-94, -70, "N1")
bar([(-32.4, -38.6), (-29.4, -36.2), (-28.6, -37.6), (-29.6, -38.6)]); sea([(-45.6, -49.4), (-45.2, -48.2), (-37.2, -45.2), (-36.8, -46.4)]); N(-28, -42.5, "N2")
ax.set_xlim(-100, 76); ax.set_ylim(YB, z0/1000); ax.set_xlabel("km east"); ax.set_ylabel("km south")
ax.set_title("Outer-shape options on the land the model makes today.  Orange = land added, cyan = land cut to water.  ROUGH SKETCH, A PROPOSAL", fontsize=12)
T = """How smooth the coasts are now: coast length / a circle of equal area
(measured on 128 m cells)
   North 3.3    West 1.5    East 1.4    South-west 1.3
   For scale, from memory: Ireland, Corsica, Tasmania about 3; Vancouver Island about 5;
   blocky Iberia about 1.2; Madeira about 1.6.  North is fine. The other three are too smooth.

EAST  (keeps its ranges, basin and overall bulk)
 E1  A long rift gulf up the eastern lowland, turning the east range into a peninsula
     Gulf of California + Gulf of Corinth.   THE BOLD ONE
 E2  Lagoon coast with sand-bar islands and a river delta on the quiet inner sea
     Venice's Lido + Po delta + Curonian Spit.   Your Rockaway bars live here
 E3  Long thin islands where the alpine folds run out to sea
     Croatia's Dalmatian islands
 E4  Funnel estuary on the north river, a chalk island, a shingle spit
     Thames or Gironde + Isle of Wight + Spurn Head
 E5  Round bay behind a narrow mouth with granite dome islets
     Rio's Guanabara Bay
 E6  Three limestone fingers on the dry south-east corner
     Halkidiki + the Mani of Greece
 E7  Hooked sand cape on the north-east corner
     Farewell Spit (NZ) + Hel (Poland)

SOUTH-WEST  (keeps the big volcano)
 S1  A waist: two bays pinch the old north-west shield from the main one
     Maui's isthmus
 S2  One giant collapse scar: a curved bay under 1,000 m cliffs
     El Golfo on El Hierro + Tenerife's Orotava
 S3  Young lava islets and a crescent crater off the south-east
     La Graciosa off Lanzarote + Molokini

WEST  (keeps the coast range and the horn)
 W1  New Vanton, as the brief already decided: a tidal strait through to the
     inner sea (the horn becomes an island) and moraine islands offshore
     East River + Long Island and Nantucket
 W2  Finger peninsulas and long drowned valleys on the south-west
     Kerry and Cork in Ireland + Galicia's rias
 W3  A maze of islands on the sheltered east side (the config says Puget
     Sound here, but the coast came out straight)
     San Juan Islands + Chiloe's inner archipelago
 W4  Hooked sand spit in the north bay:  Dungeness Spit, Washington

NORTH  (already the best coast; small extras only)
 N1  A wall of jagged islands off the west:  Lofoten
 N2  A sound through the low tail and a sand hook at its tip
     Denmark's Limfjord + Skagen"""
fig.text(0.695, 0.955, T, fontsize=9.6, va="top", family="DejaVu Sans", linespacing=1.33)
fig.savefig(sys.argv[1] if len(sys.argv) > 1 else "outer_shape_options.png"); print("saved")
