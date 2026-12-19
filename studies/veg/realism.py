"""Realism checks of the vegetation stage against real places.

    python3 -m studies.veg.realism      ->  printed tables and out/veg/realism.txt

- Treeline: the height where tree canopy gives out, per land, against real treelines at a matching latitude
- The climatic treeline (warmest month 10 C) by latitude, coast and inland
- Lasting snow: the lowest ground with snow that outlasts the summer
- Where communities begin in rain: the rain at which rainforest, steppe and desert scrub take over
"""

from __future__ import annotations

import numpy as np

from sim import veg
from studies.veg.tables import LAND_LABEL

REAL = """Real figures used (rounded, from standard sources):
  Western Norway, 60-61 N: trees to about 400-600 m on the outer coast, 900-1,200 m in the inner fjords (birch)
  Scotland, 57 N: natural treeline about 600-650 m inland, 300-400 m on the exposed west coast
  Olympic Mountains, 47.8 N: forest to about 1,500-1,700 m
  Alps, 46 N: 1,800-1,900 m on the outer ranges, 2,100-2,300 m inland;  Pyrenees, 42.5 N: 2,200-2,400 m
  Madeira, 32.7 N: tree heath to the 1,862 m summit, no climatic treeline
  Snow: Folgefonna (60 N) and Alfotbreen (61.7 N) hold their snow above about 1,100-1,450 m
  Rainforest (Alaback 1991): over 1.4 m of rain a year, summer cool (warmest month under about 16 C)
  Eastern Washington: Yakima 0.21 m (sagebrush), Palouse 0.5-0.6 m (prairie), ponderosa pine from about 0.45-0.6 m
  Spanish Meseta: Valladolid 0.43 m (holm oak and juniper woodland, cereal steppe); Monegros 0.35 m (steppe)
  Colchis: Batumi about 2.5 m, coldest month 7 C;  Madeira's laurel forest: 1.5-3 m plus fog, 300-1,300 m"""


def main():
    out = veg.load(veg.OUT / "veg_64.npz")
    d = np.load(veg.L0)
    lid = d["land_id"].ravel()[out["flat"]]
    lands = list(d["lands"])
    v = out["drivers"]
    h, can, lat = v["h"], out["canopy"], v["lat"]
    names = list(out["names"])
    P = out["mix"].astype(np.float32) / 250.0
    land = h > 0
    lines = ["TREE COVER BY HEIGHT per land: median canopy in 150 m bands, on ground wet enough for forest (alpha over 0.8)",
             "and under 30 degrees, so that dry country and cliffs do not read as treeline. cells in brackets"]
    for i, n in enumerate(lands):
        m = land & (lid == i) & (v["slope"] < 30) & (v["alpha"] > 0.8)
        if m.sum() < 2000:
            continue
        row = []
        for b in range(0, 1900, 150):
            s = m & (h >= b) & (h < b + 150)
            if s.sum() > 20:
                row.append("%d m %.2f (%d)" % (b, np.median(can[s]), s.sum()))
        lines.append("  %-14s %s" % (LAND_LABEL.get(n, n), "; ".join(row)))
    lines.append("")
    lines.append("CLIMATIC TREELINE (warmest month 10 C) by latitude band, all land")
    for a in range(14, 62, 4):
        m = land & (lat >= a) & (lat < a + 4)
        if m.sum() < 300:
            continue
        lift = h[m] + (v["tw"][m] - 10.0) / 0.006
        lines.append("  %2d-%2d N: coast %5.0f m, inland %5.0f m" % (a, a + 4, np.percentile(lift[v["cont"][m] < 0.3], 50) if (v["cont"][m] < 0.3).any() else np.nan,
                                                                   np.percentile(lift[v["cont"][m] > 0.55], 50) if (v["cont"][m] > 0.55).any() else np.nan))
    lines.append("")
    perm = v["perm"] > 0.5
    lines.append("LASTING SNOW: %.1f km2; lowest at %s m; median height %s m; latitudes %s" % (
        perm.sum() * float(out["dx"]) ** 2 / 1e6, f"{h[perm].min():.0f}" if perm.any() else "-",
        f"{np.median(h[perm]):.0f}" if perm.any() else "-", f"{lat[perm].min():.1f}-{lat[perm].max():.1f}" if perm.any() else "-"))
    lines.append("")
    lines.append("WHERE COMMUNITIES LEAD (share over 0.5): rain (m, with fog drip) 10th / 50th / 90th percentile, and warmest month")
    for n in ["temperate_rainforest", "laurel_cloud_forest", "colchic_forest", "tropical_rainforest", "beech_forest", "douglas_fir_oak",
              "forest_steppe", "juniper_woodland", "meadow_prairie", "shrub_steppe", "cool_coast_steppe", "semi_desert_scrub", "maquis_garrigue",
              "med_woodland", "cactus_scrub", "tropical_dry_forest"]:
        if n not in names:
            continue
        m = land & (P[names.index(n)] > 0.5)
        if m.sum() < 20:
            lines.append("  %-24s  (leads on under 20 cells)" % n)
            continue
        pe = v["pe"][m]
        lines.append("  %-24s rain %4.2f / %4.2f / %4.2f   alpha %4.2f   tw %4.1f   tc %4.1f   %5.0f km2" % (
            n, *np.percentile(pe, [10, 50, 90]), np.median(v["alpha"][m]), np.median(v["tw"][m]), np.median(v["tc"][m]),
            m.sum() * float(out["dx"]) ** 2 / 1e6))
    lines.append("")
    lines.append(REAL)
    txt = "\n".join(lines)
    (veg.OUT / "realism.txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
