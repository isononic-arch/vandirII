"""The big Kostati island: a collage of real references (see README.md). A PROPOSAL.

A record of the island's blocks in island-local km, and the tool that wrote them into config/planet.yaml.
Usage, from the repository root: python3 studies/layout/double_ring/kostati_big_island_recipe.py 0.90
WARNING: it first puts config/planet.yaml back to commit 7f4c00f, so any later edit to the config is lost.
Do not run it once the config has moved on; change the island in the config instead.
"""
import numpy as np, sys, subprocess, pathlib
S = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
# Starts from the config as it was before the island was added: commit 7f4c00f.
subprocess.run(["git", "checkout", "7f4c00f", "--", "config/planet.yaml"], check=True)
c = np.array([-4.0, 66.0]); e = np.array([0.88, -0.47]); e /= np.hypot(*e); n = np.array([-e[1], e[0]])   # e along (ENE), n toward the ocean (SSE)
sys.path.insert(0, ".")
from sim.tectonics import Noise, load_config, Grid
_cfg = load_config(); _noise = Noise(Grid.load()); _amp, _wl = _cfg["warp_km"][0]; _min = 2.5 * _cfg["run"]["levels"][-1][0] / 1000.0
def W(pts, dense=True):
    """World km for island-local points, moved against the builder's widest warp so that the shape comes out where it is meant
    (the builder shows the design at x + warp(x)); the two finer warps are left to roughen it."""
    q = np.array([c + S * (u * e + v * n) for u, v in pts], np.float32)
    if dense and len(q) > 2:                                             # more points, so a long edge bends with the warp and does not cut across it
        closed = dense == "closed"
        src = np.vstack([q, q[:1]]) if closed else q
        out = []
        for a, b in zip(src[:-1], src[1:]):
            k = max(1, int(np.hypot(*(b - a)) / 1.5))
            out += [a + (b - a) * i / k for i in range(k)]
        if not closed: out.append(src[-1])
        q = np.array(out, np.float32)
    X, Y = q[:, 0].copy(), q[:, 1].copy()
    q[:, 0] += _amp * _noise(f"warp_x_{_wl}", X, Y, _wl, 2, _min); q[:, 1] += _amp * _noise(f"warp_y_{_wl}", X, Y, _wl, 2, _min)
    return "[" + ", ".join("[%.2f, %.2f]" % tuple(r) for r in q) + "]"
def ring(u, v, r, k=9, sq=1.0): return [(u + r * np.cos(a), v + sq * r * np.sin(a)) for a in np.linspace(0, 2 * np.pi, k, endpoint=False)]
P = dict(
 body=[(-15.5, 2.0), (-9, 3.1), (-3, 3.5), (3, 3.4), (8, 2.6), (9.3, 1.2), (9.0, -0.8), (7.2, -2.6), (5.5, -3.2), (3.2, -3.6), (2.2, -5.2), (0.2, -5.4),
       (-1.0, -3.8), (-1.7, -2.1), (-4, -1.3), (-6.4, -1.8), (-7.8, -3.2), (-9.5, -2.8), (-12, 0.1), (-15.5, 1.0)],
 core=[(-11, 1.0), (-5, 0.9), (1, 1.1), (7, 0.9), (8.5, 1.4), (7.5, 2.9), (1, 3.3), (-5, 3.3), (-11, 2.7)],
 karst=[(-1.2, -1.9), (3.0, -1.4), (3.1, -3.5), (2.2, -5.2), (0.2, -5.4), (-1.0, -3.8)],
 hook=[(0.2, -5.0), (2.3, -5.1), (1.7, -7.0), (-0.6, -8.3), (-3.4, -8.6), (-4.6, -7.6), (-4.2, -6.7), (-3.0, -7.4), (-1.0, -7.1), (0.3, -6.2)],
 harbour=[(4.2, -4.6), (4.8, -4.6), (5.0, -2.9), (6.1, -2.3), (6.6, -1.0), (5.9, 0.2), (4.5, 0.5), (3.2, -0.1), (2.8, -1.4), (3.4, -2.6), (4.3, -3.0)],
 rift=[(3.3, -0.5), (3.4, 0.4), (0, 1.0), (-3, 1.0), (-6, 0.6), (-6.2, -0.1), (-3, 0.2), (0, 0.2)],
 isthmus=[(8.6, -0.9), (11.6, -0.6), (11.8, 1.9), (8.8, 1.9)],
 twin=ring(13.5, 0.9, 2.1, 10),
 crater=[(13.1, 1.1), (14.0, 1.0), (14.4, 1.9), (14.2, 3.4), (13.6, 3.4), (13.1, 1.9)],
 islet_1=ring(-17.4, 1.3, 0.9, 7, 0.6), islet_2=ring(-19.6, 0.8, 0.65, 6, 0.7), islet_3=ring(-21.4, 0.0, 0.55, 6, 0.7),
 swell=[(-25, -1), (-21, -7), (-8, -10.5), (6, -10.5), (16, -7.5), (19.5, -1.5), (18.5, 4), (13, 7), (4, 7.5), (-8, 7.5), (-19, 6), (-25, 3)],
 lee_shelf=[(-11.5, -1.5), (-9.5, -5.5), (-4, -8.8), (2, -9.0), (7, -6.6), (9.6, -3), (8, -1), (-8, -0.5)],
 b_wall=[(-12.5, 1.6), (-6, 2.0), (0, 2.2), (6, 1.9), (8.8, 1.2)],
 f_rift=[(-9, 0.2), (-4, 0.6), (1, 0.6), (6, -0.2)],
 f_wall=[(-14, 2.6), (-7, 3.4), (0, 3.7), (7, 3.1), (11, 1.9)],
)
O = {k: W(v, dense=(True if k[:2] in ("b_", "f_") else "closed")) for k, v in P.items()}
t = pathlib.Path("config/planet.yaml").read_text()
def before(marker, block):
    global t
    assert t.count(marker) == 1, marker
    t = t.replace(marker, block + marker)
t = t.replace("lands: [north, west, vincentia, east, southwest, arc]", "lands: [north, west, vincentia, east, southwest, arc, kostati]"); assert "arc, kostati]" in t
before("\n# Rock recipes.", f'''    # PROPOSAL (double ring, studies/layout/double_ring): the block of old arc crust under the big Kostati island
    - name: kostati_swell
      outline: {O["swell"]}
      depth_m: -280
      edge_km: 5
    - name: kostati_lee_shelf     # a shelf on the sheltered inner-sea side: the two bays, patch reefs, a lagoon
      outline: {O["lee_shelf"]}
      depth_m: -20
      edge_km: 1.2
''')
before("\nbelts:\n", f'''
  # ---------------- The big Kostati island. A PROPOSAL (studies/layout/double_ring): the first big island shaped by a
  # geological recipe. It is a collage, on purpose not a copy of any one real island: a wall range dropping straight to
  # the ocean (Mallorca's Serra de Tramuntana, Crete's south coast), a hooked limestone cape and a roadstead behind it
  # (Cap Formentor, the bay of Pollenca), a bottle harbour with a narrow neck (Cienfuegos and Santiago de Cuba), a sunk
  # fault valley inland (the Enriquillo valley of Hispaniola), an old volcano with a drowned crater tied on by a low
  # neck of sand (Banks Peninsula in New Zealand, Tahiti's two halves), and a tail of islets (the Florida Keys).
  # The ocean (trench) side is the south-south-east, the inner sea the north-north-west.
  - name: kostati_body            # the block: folded limestone and shale over the old arc rock
    land: kostati
    outline: {O["body"]}
    uplift: 0.04
    edge_km: 1.0
    runoff_share: 0.6             # limestone swallows part of its rain
    rock: &kostati_lime {{units: [limestone, shale], thick: [220, 90], folds: [2.4, 70], along: kostati_wall}}
  - name: kostati_core            # the old arc rock laid bare along the wall range: lava, ash beds and granite
    land: kostati
    outline: {O["core"]}
    uplift: 0.06
    edge_km: 0.8
    rock: {{units: [basalt, tuff], thick: [150, 60], bodies: {{unit: granite, size_km: 4, above: 0.8}}}}
  - name: kostati_karst           # a limestone tableland between the two bays, drained underground: Jamaica's Cockpit Country
    land: kostati
    outline: {O["karst"]}
    uplift: 0.04
    start_m: 130
    edge_km: 0.8
    runoff_share: 0.3
    rock: &kostati_table {{units: [limestone, clay], thick: [280, 20]}}
  - name: kostati_hook            # a thin limestone cape that hooks round the western bay: Cap Formentor
    land: kostati
    outline: {O["hook"]}
    uplift: 0.08
    start_m: 150
    edge_km: 0.35
    runoff_share: 0.3
    rock: *kostati_table
  - name: kostati_isthmus         # a low neck of sand and salt flats tying on the old volcano: Taravao on Tahiti
    land: kostati
    outline: {O["isthmus"]}
    uplift: 0.012
    start_m: 46
    edge_km: 0.5
    rock: *lowland_beds
  - name: kostati_twin            # an old, deeply cut volcano at the east end: Banks Peninsula, Tahiti Iti
    land: kostati
    outline: {O["twin"]}
    uplift: 0.05
    start_m: 320
    edge_km: 0.9
    rock: {{units: [basalt, tuff], thick: [112, 58]}}
  - name: kostati_islet_1         # the tail of the island breaks up into islets toward the next island of the chain
    land: kostati
    outline: {O["islet_1"]}
    uplift: 0.03
    start_m: 120
    edge_km: 0.35
    rock: *granite
  - name: kostati_islet_2
    land: kostati
    outline: {O["islet_2"]}
    uplift: 0.03
    start_m: 110
    edge_km: 0.3
    rock: *granite
  - name: kostati_islet_3
    land: kostati
    outline: {O["islet_3"]}
    uplift: 0.03
    start_m: 100
    edge_km: 0.3
    rock: *granite
  - name: kostati_harbour         # a round sunk basin reached through a narrow gap in hard limestone: a bottle harbour
    land: kostati
    outline: {O["harbour"]}
    uplift: -0.05
    start_m: -60
    edge_km: 0.3
    after_belts: true
    rock: *kostati_table
  - name: kostati_rift            # a fault valley running inland from the harbour, sinking as fast as its rivers fill it
    land: kostati
    outline: {O["rift"]}
    uplift: -0.012
    start_m: 12
    edge_km: 0.5
    after_belts: true
    rock: *young
  - name: kostati_crater          # the old volcano's crater, breached by the sea on the ocean side: Akaroa Harbour
    land: kostati
    outline: {O["crater"]}
    uplift: -0.01
    start_m: -30
    edge_km: 0.3
    after_belts: true
    rock: {{units: [basalt, tuff], thick: [112, 58]}}
''')
before("belt_saddles:", f'''  kostati_wall:                   # the wall range, right behind the ocean coast: short and steep to the ocean, long slopes to the bays (PROPOSAL)
    line: {O["b_wall"]}
    uplift: 0.75
    half_width_km: [2.3, 1.0]     # [inner-sea side, ocean side]
    taper_km: 3
''')
before("fault_half_width_km:", f'''  kostati_rift:   {{line: {O["f_rift"]}, strength: 0.9}}   # the sideways fault the inland valley follows (PROPOSAL)
  kostati_wall:   {{line: {O["f_wall"]}, strength: 0.7}}   # the fault that keeps the ocean coast straight and steep (PROPOSAL)
''')
before("  base_level_m: -30", "    kostati: [-38, 30, 42, 92]         # the big Kostati island alone (PROPOSAL)\n")
pathlib.Path("config/planet.yaml").write_text(t)
