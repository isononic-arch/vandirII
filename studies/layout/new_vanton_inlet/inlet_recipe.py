"""New Vanton's harbour inlet: an outer sound, two narrows, two basins and a side arm. A PROPOSAL, NOT APPLIED.

A record of two tries (17 December) at replacing the single `west_inlet` trough in config/planet.yaml. Both failed
in the model and neither is in the config:
  1. narrows 0.42 and 0.55 km wide: the whole inlet came out as dry land, filled with sediment;
  2. narrows 0.85 to 0.9 km wide, deeper basins (the values below): the outer bay opened, the inner basins still filled.
Suspected cause, not confirmed: the long run starts on 256 m cells, a thin channel is lost there, the basin behind it
becomes a lake, and a lake keeps all its river mud. The old trough stays open because it sinks five times faster.
Open question for Nick: harbour detail at city scale (400 to 800 m channels, a 2 km peninsula, harbour islands) may
belong in a fine local tile around New Vanton and not in the whole-map model.

The builder shows the design at x + warp(x), so each point is written at x + warp(x) and comes out at x.
Running this file REPLACES every province named `west_inlet*` or `west_sound*` in config/planet.yaml. Do not commit
its result without a run that shows open water.
"""
import pathlib, re, sys
import numpy as np
sys.path.insert(0, ".")
from sim.tectonics import Noise, load_config, Grid

cfg = load_config(); noise = Noise(Grid.load()); MIN = 2.5 * cfg["run"]["levels"][-1][0] / 1000.0


def W(pts, step=0.35):
    q = np.array(pts, np.float32); src = np.vstack([q, q[:1]]); out = []
    for a, b in zip(src[:-1], src[1:]):
        k = max(1, int(np.hypot(*(b - a)) / step)); out += [a + (b - a) * i / k for i in range(k)]
    q = np.array(out, np.float32); X, Y = q[:, 0].copy(), q[:, 1].copy()
    for amp, wl in cfg["warp_km"]:
        q[:, 0] += amp * noise(f"warp_x_{wl}", X, Y, wl, 2, MIN); q[:, 1] += amp * noise(f"warp_y_{wl}", X, Y, wl, 2, MIN)
    return "[" + ", ".join("[%.2f, %.2f]" % tuple(r) for r in q) + "]"


def channel(line, width):
    """A strip of the given width (one number, or one per point) along a centre line."""
    p = np.array(line, float); t = np.gradient(p, axis=0); n = np.stack([-t[:, 1], t[:, 0]], 1) / np.hypot(t[:, 0], t[:, 1])[:, None]
    w = np.broadcast_to(np.asarray(width, float), (len(p),))[:, None] / 2
    return np.vstack([p + n * w, (p - n * w)[::-1]]).tolist()


def oval(x, y, a, b, turn_deg, k=12):
    th = np.linspace(0, 2 * np.pi, k, endpoint=False); c, s = np.cos(np.deg2rad(turn_deg)), np.sin(np.deg2rad(turn_deg))
    return [(x + a * np.cos(t) * c - b * np.sin(t) * s, y + a * np.cos(t) * s + b * np.sin(t) * c) for t in th]


# The long run starts on 256 m cells. A channel thinner than about 0.8 km is lost there, the basin behind it becomes a lake,
# and a lake keeps all its river mud and fills (measured: the first try, with 0.42 and 0.55 km narrows, came out as dry land).
# Strong ocean tides flush such inlets, so the water pieces keep less river sand (kept_share), as the config does elsewhere.
# world km: x east, y south. Read off the whole-map run of commit a3b6825, where the old inlet ran from (-80, -29.5) to (-70, -25).
PIECES = [
    # name, outline, uplift mm/yr, start_m (above the long-term sea level of -30 m), edge_km, rock, comment
    ("west_sound", [(-83.0, -32.6), (-79.6, -31.9), (-77.6, -30.3), (-77.2, -29.9), (-77.2, -29.3), (-77.8, -28.8), (-79.6, -27.4), (-83.0, -26.6)],
     -0.015, -25, 0.5, "*greywacke", "the outer sound: a funnel open to the ocean swell, scattered with rocks. Barkley Sound on Vancouver Island"),
    ("west_inlet_narrows", channel([(-77.7, -29.6), (-76.6, -29.6), (-75.3, -29.2)], 0.9),
     -0.015, -40, 0.25, "*granite", "the first narrows, a gap through the hard coastal rock: the Goulet de Brest, Vancouver's First Narrows"),
    ("west_inlet", oval(-74.2, -28.6, 1.6, 1.0, -25),
     -0.02, -55, 0.35, "*greywacke", "the roadstead inside the first narrows, big enough for a fleet: the Rade de Brest"),
    ("west_inlet_gate", channel([(-73.3, -28.0), (-72.9, -27.2), (-72.4, -26.3)], 0.85),
     -0.015, -38, 0.25, "*granite", "the second narrows between two mountain spurs: the Verige strait in the Bay of Kotor"),
    ("west_inlet_head", oval(-71.7, -25.6, 1.3, 0.8, -35),
     -0.02, -50, 0.3, "*greywacke", "the inner basin, ringed by mountains, with the valley river's delta at its head: Kotor, Burrard Inlet's Port Moody"),
    ("west_inlet_arm", channel([(-74.5, -29.3), (-74.6, -30.6), (-74.3, -31.9), (-73.7, -33.1)], [0.9, 0.85, 0.8, 0.7]),
     -0.015, -40, 0.25, "*granite", "a side arm running north between steep walls: Indian Arm"),
    ("west_sound_rock_1", oval(-80.4, -30.7, 0.5, 0.3, 20, 8), 0.03, 75, 0.22, "*granite", "rocky islets in the sound: the Broken Group"),
    ("west_sound_rock_2", oval(-79.3, -28.8, 0.38, 0.26, -30, 8), 0.03, 65, 0.2, "*granite", None),
    ("west_sound_rock_3", oval(-81.5, -28.4, 0.33, 0.22, 10, 8), 0.03, 60, 0.2, "*granite", None),
]

block = ""
for name, pts, up, start, edge, rock, note in PIECES:
    block += f"  - name: {name}" + (f"   # PROPOSAL: {note}" if note else "") + f"\n    land: west\n    outline: {W(pts)}\n    uplift: {up}\n    start_m: {start}\n    edge_km: {edge}\n    after_belts: true\n" + ("    kept_share: 0.3\n" if up < 0 else "") + f"    rock: {rock}\n"

p = pathlib.Path("config/planet.yaml"); t = p.read_text()
pat = re.compile(r"  - name: west_(?:inlet|sound)\w*.*?\n(?:    .*\n)+")
found = pat.findall(t); assert found, "no west_inlet province found"
first = t.index(found[0]); t = pat.sub("", t); t = t[:first] + block + t[first:]
p.write_text(t); print("replaced", len(found), "province(s) with", len(PIECES))
