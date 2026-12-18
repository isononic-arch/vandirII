"""West's dry inner-sea side: one trunk river for the grain land (18 December). PROPOSAL, for build.py.

Nick approved a TRY: "Try trunk river". Nothing here is settled. Notes, numbers and pictures are in
studies/layout/west_trunk_river/README.md.

The story (a proposal). Along the range's eastern foot a narrow strip of soft mudstone was let down along the range-front
fault, a half-graben. Rivers coming down off the range meet that strip and are captured by one stream that eats its way
along it, so the range's eastern slopes drain into one long strike vale whose river runs north to the bay at the
strait's eastern end (the Vale of Clwyd and the Vale of Eden, both let-down vales draining to the sea along their length;
the Vale of York gathering the Pennine rivers into the Ouse). Trials 1 and 2 tried the other way, a vale draining south
into the river that crosses the grain land, with an end moraine closing its north end (as moraines turned the Derwent
inland in the Vale of Pickering); the northern streams cut through the moraine both times.

OFF by default: the trial (README) gained a river 1 to 3 m wider at a cost in flat ground and in the river at New Vanton's
basin head. WT_PROPOSAL=1 in the environment builds it; unset, build.py gives back the design without it exactly.
WT_FLOW picks the vale's fall ("north", the best trial t4n; "south", trial t4s). WT_PARTS (default "vale") builds only
some parts; "dam" adds the moraine of trials 1 and 2.
All positions are world km (x east, y south), written through the run's whole warp (west_coast.Exact).
"""
from __future__ import annotations

import os

TRUNK_PROPOSAL = os.environ.get("WT_PROPOSAL", "0") not in ("0", "false", "False", "")   # OFF by default: the trial gained too little (README)
WT_PARTS = set(os.environ.get("WT_PARTS", "vale").split(","))

# The vale: a narrow strip of soft beds let down along the range-front fault at the range's eastern foot (a half-graben,
# as the Vale of Clwyd and the Vale of Eden are). Being let down, it rises more slowly than the range beside it, so it is
# painted after the belts with its own small uplift; and being soft, it wears down fastest. Its river runs north along
# it, gathering every stream off the range's eastern slopes, to the bay at the strait's eastern end.
# Parts north to south, each (centreline, full widths km, uplift mm/yr, start m). WT_FLOW picks which way the vale falls:
# "north" (default): the north part lowest, so the vale's river runs north to the bay at the strait's eastern end;
# "south": the north tip stands high from the start (rivers cut through any barrier that rises later: trials 1 and 2), so
# the vale's river runs south into the old river that crosses the grain land.
WT_FLOW = os.environ.get("WT_FLOW", "north")
VALE = {
    "north": [("n", [(-68.6, -31.6), (-68.2, -29.6), (-67.6, -27.6), (-66.9, -25.6), (-66.6, -24.2)], [1.8, 2.6, 2.8, 3.0, 3.0], 0.06, 30),
              ("s", [(-66.6, -24.8), (-66.6, -22.8), (-66.2, -20.8), (-65.4, -19.2)], [3.0, 2.8, 2.6, 2.2], 0.09, 50)],
    "south": [("n", [(-68.8, -31.8), (-68.4, -30.2), (-68.1, -28.8)], [2.2, 2.6, 2.6], 0.12, 160),
              ("m", [(-68.2, -29.2), (-67.6, -27.6), (-66.9, -25.6), (-66.6, -24.0)], [2.6, 2.8, 3.0, 3.0], 0.06, 45),
              ("s", [(-66.6, -24.4), (-66.6, -22.8), (-66.2, -21.4)], [3.0, 2.8, 2.4], 0.04, 20)],
}[WT_FLOW]
VALE_ROCK = "{units: [shale, sandstone], thick: [160, 25], dip: [65, 10]}"    # mudstone with thin sandstones, dipping off the range
# The dam (first two trials, left out by default): an end moraine on the bay's south shore across the vale's north end,
# meant to turn the vale's river south. Rivers cut through it in both trials (see the README).
DAM = [(-71.6, -31.4), (-70.0, -31.4), (-68.4, -31.2), (-66.6, -30.6), (-64.8, -30.0)]
DAM_W = [1.6, 2.0, 2.2, 2.0, 1.4]
DAM_UPLIFT, DAM_START = 0.10, 110
DAM_ROCK = "{units: [greywacke, shale], thick: [60, 20], bodies: {unit: granite, size_km: 1.2, above: 0.4}}"   # bouldery till of the range's own rock


def pieces():
    """build.py's tuples: (name, land, outline, uplift, start_m, edge_km, rock, extra yaml lines, comment). The outline is
    already a yaml string written through the run's warp."""
    if not TRUNK_PROPOSAL:
        return []
    from studies.layout.shapes import eel
    from studies.layout.outer_shapes.west_coast import Exact
    E = Exact((-80.0, -44.0, -40.0, -10.0))
    out = []
    if "vale" in WT_PARTS:
        for i, (tag, line, w, up, start) in enumerate(VALE):
            out.append((f"west_trunk_vale_{tag}", "west", E(eel("wtvale" + tag, line, w, 0.3, (i > 0, i < len(VALE) - 1))), up, start, 0.8, VALE_ROCK,
                        ["rough: [0.3, 3.0]"],
                        "PROPOSAL (trunk river): a strip of soft mudstone let down along the range-front fault at the range's eastern "
                        "foot, a half-graben; its river runs along it and gathers the range's eastern streams. The Vale of Clwyd, "
                        "the Vale of Eden, the Vale of York" if i == 0 else None))
    if "dam" in WT_PARTS:
        out.append(("west_trunk_dam", "west", E(eel("wtdam", DAM, DAM_W, 0.4, (True, True))), DAM_UPLIFT, DAM_START, 0.6, DAM_ROCK,
                    ["start_rough_m: 25", "rough: [0.6, 1.5]"],
                    "PROPOSAL (trunk river): an end moraine on the bay's south shore that closes the vale's north end, so its river "
                    "flows south. The moraines that turned the Derwent inland in the Vale of Pickering"))
    return out
