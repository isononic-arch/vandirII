"""A small cold island in the map's far north-west, the home for ice today. PROPOSAL (Nick, 19 December: "Make small
island up northwest real distant that is cold maybe."). Nothing here is applied to the whole map.

Usage, from the repository root:
    CI_PROPOSAL=1 python3 studies/layout/cold_island/build.py      # writes the island into config/planet.yaml
    python3 studies/layout/cold_island/build.py                    # takes it out again: the config comes back byte for byte

The switch is OFF by default. Off, this builder removes its own blocks and leaves the rest of config/planet.yaml alone.
On, it writes four things, each marked "# >>> cold island" / "# <<< cold island" or tagged on its line:
  1. `cold_isle` appended to `lands`;
  2. the island itself: a chain of named stations (variant "volcano") or a province (variants "fragment", "tundra");
  3. a tongue of cold polar water round it, `climate_proposal.climate.cold_seas` (sim/climate.py, cold_sea_cooling);
  4. an `overlays` entry (unless CI_OVERLAY=0): the island is built in its own box and laid into the agreed map, so every
     other land keeps the agreed map bit for bit (sim/planet.py, run_with_overlays).
The run box `cold_island` under `run.boxes` is always there and harmless (a box is read only when named).

CI_VARIANT picks the design (README.md has the realism case and the numbers):
  volcano   (default, recommended) an ice-capped young volcano on a leaky fracture zone of the ocean floor, with an older low
            lava tail. A collage: Jan Mayen's Beerenberg (a young cone on a fracture zone, glaciers to the sea on its shaded
            side), Heard Island (a cone almost all ice in cold polar water), Eyjafjallajokull and Oraefajokull (an ice cap on a
            volcano, outlet glaciers, black sandur and beaches), Kerguelen's Cook ice cap (a cap at about 1,000 m in 5 C air).
  fragment  a sliver of old continental gneiss split off the margin, a sharp ridge with tidewater glaciers: South Georgia,
            the Jan Mayen microcontinent, Lyngen's alps standing out of the sea.
  tundra    a low tableland of flat sandstone and shale with bird cliffs and stacks: Bear Island, the Faroes' cliffs. It
            holds no ice at this latitude, however cold its sea (Bear Island, 536 m high at 74.5 N, has none).
CI_COOL_C sets how much the cold tongue cools the air at its core (default 3.5 C; 0 leaves the sea as it is).
"""
from __future__ import annotations

import os
import pathlib
import re
import sys

CFG = pathlib.Path("config/planet.yaml")
TAG = "PROPOSAL, written by studies/layout/cold_island/build.py"
A, Z = f"# >>> cold island ({TAG})", "# <<< cold island"
LAND_TAG = f"   # + cold_isle: {TAG}"

ON = os.environ.get("CI_PROPOSAL", "0") not in ("0", "false", "False", "")
VARIANT = os.environ.get("CI_VARIANT", "volcano")
COOL_C = float(os.environ.get("CI_COOL_C", "3.5"))
OVERLAY = os.environ.get("CI_OVERLAY", "1") not in ("0", "false", "False", "")   # built in its own box and laid into the agreed map

# Where. The far north-west corner (x -121..-92, y -96..-70) is open ocean floor 930 to 1,340 m deep at 60 to 63.6 N.
# North's nearest shore is at about (-89, -77). The cone sits as far out as the frame allows while every part of the
# island keeps at least 3.5 km of sea to the frame's edges (the lead, 19 December; the first draft at (-114.6, -90.2)
# came within 1.1 km of the north edge). Its shore is about 22 km from North's (about 90 km of real sea at 1:4.2).
MOVE = (1.2, 3.0)                 # km east and south of the first draft, which every point below is given in
CONE = (round(-114.6 + MOVE[0], 2), round(-90.2 + MOVE[1], 2))


def _p(x, y):
    return f"[{x + MOVE[0]:.1f}, {y + MOVE[1]:.1f}]"

# 1. variant "volcano": a chain of stations along a short fracture-zone line running south-south-west from the cone.
VOLCANO = f"""  {A}
  - name: cold_isle               # the cold island (PROPOSAL; the name is Nick's to give). A young cone on a leaky fracture zone of
    land: cold_isle               # the ocean plate (Jan Mayen on the Jan Mayen Fracture Zone), its older low lava tail to the south
    line: [[{CONE[0]}, {CONE[1]}], {_p(-115.6, -86.6)}, {_p(-116.8, -82.6)}]
    floor_m: -1050                # deep ocean floor (the corner is 930 to 1,340 m deep)
    lobes: 0.14
    runoff_share: 0.6
    shelf_km: 0.5                 # an exposed coast in cold water: waves cut a rock shelf and sea cliffs, no coral
    ribs: 0.07                    # radial ravines and ridges down the cone
    rock: {{units: [basalt], thick: [100]}}
    stations:
      # the cone: steep upper slopes, a small summit crater, glaciers radiating from it (Beerenberg, Big Ben on Heard)
      - {{name: cone, kind: volcano, at_km: 0.0, area_km2: 56.0, elong: 1.1, turn_deg: 70, summit_m: 2700, peak: 0.5, concave: 0.8,
         age_myr: 0.05, crater: [0.35, 120], apron: [200, 60, 14, 1.2]}}
      # the tail: an older, lower, cut-down shield with lava cliffs and black beaches (Sor-Jan, Jan Mayen's southern half)
      - {{name: tail, kind: volcano, at_km: 5.6, area_km2: 7.0, elong: 2.6, summit_m: 520, concave: 0.7, age_myr: 0.35, shelf_km: 0.6,
         ribs: 0.04}}
  {Z}
"""

# 2. variant "fragment": a narrow ridge of old gneiss, raised along the fracture zone (a province, painted from the start).
def _ridge(cx, cy, length, width, ang_deg, n=28):
    import numpy as np
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    rng = np.random.default_rng(7)
    r = 1 + 0.12 * np.sin(3 * t + 0.7) + 0.06 * rng.standard_normal(n)
    ex, ey = 0.5 * length * r * np.cos(t), 0.5 * width * r * np.sin(t)
    a = np.radians(ang_deg)
    xs, ys = cx + ex * np.cos(a) - ey * np.sin(a), cy + ex * np.sin(a) + ey * np.cos(a)
    return "[" + ", ".join(f"[{x:.2f}, {y:.2f}]" for x, y in zip(xs, ys)) + "]"


FRAGMENT = f"""  {A}
  - name: cold_isle               # the cold island, variant "fragment" (PROPOSAL): a sliver of the old margin's gneiss split off and
    land: cold_isle               # left standing on the ocean floor, raised along the fracture zone. South Georgia, Lyngen's alps
    outline: {_ridge(CONE[0] - 0.6, CONE[1] + 3.2, 13.0, 4.4, 75)}
    uplift: 0.2                   # still rising along the fracture zone, as South Georgia's block is
    start_m: 1400
    edge_km: 1.6
    start_rough_m: 60
    rough: [0.8, 1.5]
    rock: {{units: [north_gneiss], thick: [100]}}
  {Z}
"""

TUNDRA = f"""  {A}
  - name: cold_isle               # the cold island, variant "tundra" (PROPOSAL): a low tableland of flat-lying sandstone and dolomite,
    land: cold_isle               # raised late on the fracture zone, with bird cliffs and stacks round it. Bear Island, Hopen; the
    line: [[{CONE[0]}, {CONE[1]}], {_p(-115.6, -86.6)}]   # Faroes' and Orkney's sea cliffs
    floor_m: -1050
    shelf_km: 0.6
    runoff_share: 0.5
    rock: {{units: [sandstone, limestone, shale], thick: [55, 35, 12], dip: [140, 4]}}
    stations:
      - {{name: table, kind: limestone, at_km: 1.6, area_km2: 26.0, elong: 1.4, turn_deg: 60, top_m: 520, rim: 0.25, ragged: 0.35,
         floor_m: -1050, age_myr: 0.4, terraces_m: 60, terrace_sharp: 0.4, runoff_share: 0.5}}
  {Z}
"""

# 3. the cold tongue: polar water brought down the open ocean from the north, bending round the island. Real fronts change
# by 3 to 4 C over 50 to 100 km of real sea (the Iceland-Faroe front; the Barents polar front at Bear Island): here a
# core 6 km wide either side of the line and a fade of 18 km (about 75 km of real sea). North's nearest shore is 26 km
# or more from the line, beyond the fade: North's air is not changed (measured: 0.0 C on every land but the island).
COLD = f"""    {A}
    cold_seas:
      - {{path_km: [{_p(-128, -104)}, {_p(-116.5, -90.5)}, {_p(-118.5, -78)}], core_km: 6, fade_km: 18, cool_c: {COOL_C}}}
    {Z}
"""


# 4. the overlay (on by default with the switch; CI_OVERLAY=0 builds the island into the whole map's own run instead, which
# re-draws every land's rivers: README, "Whole-map trial"). sim/planet.py builds the agreed map from strip(config), then the
# island's run box with the island, and lays the box in, feathered over its outer 2.5 km of deep open sea.
OVERLAYS = f"""{A}
overlays:                         # pieces built in their own box and laid into the agreed map (sim/planet.py, run_with_overlays)
  - {{name: cold_island, builder: studies.layout.cold_island.build, feather_km: 2.5}}
{Z}
"""


def strip(text: str) -> str:
    text = re.sub(r"\n[ ]*" + re.escape(A) + r".*?" + re.escape(Z) + r"\n", "\n", text, flags=re.S)
    return text.replace(", cold_isle]" + LAND_TAG, "]")


def write(text: str) -> str:
    text = re.sub(r"^(lands: \[[^\]]*)\]", lambda m: m.group(1) + ", cold_isle]" + LAND_TAG, text, count=1, flags=re.M)
    if VARIANT == "volcano":
        text = text.replace("\n# Rock. k is erodibility", "\n" + VOLCANO.rstrip("\n") + "\n# Rock. k is erodibility", 1)
    elif VARIANT == "tundra":
        text = text.replace("\n# Rock. k is erodibility", "\n" + TUNDRA.rstrip("\n") + "\n# Rock. k is erodibility", 1)
    else:
        text = text.replace("\nbelts:\n", "\n" + FRAGMENT.rstrip("\n") + "\nbelts:\n", 1)
    if OVERLAY:
        text = text.replace("\nlatitude:", "\n" + OVERLAYS + "latitude:", 1)
    if COOL_C > 0:
        text = re.sub(r"(\nclimate_proposal:\n(?:.*\n)*?  climate:\n)", lambda m: m.group(1) + COLD, text, count=1)
    return text


def main():
    text = strip(CFG.read_text())
    if ON:
        if VARIANT not in ("volcano", "fragment", "tundra"):
            sys.exit(f"CI_VARIANT must be volcano, fragment or tundra, not {VARIANT}")
        text = write(text)
    CFG.write_text(text)
    print(("written: variant " + VARIANT + f", cold tongue {COOL_C} C") if ON else "cold island removed (switch off)")


if __name__ == "__main__":
    main()
