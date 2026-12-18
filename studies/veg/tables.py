"""Area of every plant community on every land, from the vegetation stage's output.

    python3 -m studies.veg.tables        ->  out/veg/areas.csv and a printed table
"""

from __future__ import annotations

import numpy as np

from sim import veg

LAND_LABEL = {"north": "North", "west": "West", "vincentia": "New Vincentia", "east": "East", "southwest": "South-west",
              "arc": "Kostati chain", "kostati": "Kostati (big island)", "south": "South", "outer_ring": "Outer ring",
              "middle_isles": "Middle island"}


def areas(out=None, l0=None):
    out = out if out is not None else veg.load(veg.OUT / "veg_64.npz")
    d = l0 if l0 is not None else np.load(veg.L0)
    lid = d["land_id"].ravel()[out["flat"]]
    lands = list(d["lands"])
    cell = float(out["dx"]) ** 2 / 1e6
    share = out["mix"].astype(np.float32) / 250.0
    names = list(out["names"])
    cols = [(LAND_LABEL.get(n, n), lid == i) for i, n in enumerate(lands)] + [("islets", lid == 255), ("all", np.ones_like(lid, bool))]
    tab = {nm: {c: float(share[k][m].sum() * cell) for c, m in cols} for k, nm in enumerate(names)}
    return tab, [c for c, _ in cols]


def main():
    tab, cols = areas()
    lines = ["community," + ",".join(cols)]
    for nm, row in sorted(tab.items(), key=lambda kv: -kv[1]["all"]):
        lines.append(nm + "," + ",".join(f"{row[c]:.1f}" for c in cols))
    (veg.OUT / "areas.csv").write_text("\n".join(lines) + "\n")
    short = ["North", "West", "East", "South-west", "Kostati chain", "Kostati (big island)", "South", "Outer ring", "all"]
    print("%-30s" % "km2" + "".join("%9s" % c[:8] for c in short))
    for nm, row in sorted(tab.items(), key=lambda kv: -kv[1]["all"]):
        print("%-30s" % nm + "".join("%9.0f" % row[c] for c in short))


if __name__ == "__main__":
    main()
