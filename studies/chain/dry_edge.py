"""Where rain-shadow Douglas fir, pine and oak woodland (`douglas_fir_oak`) leads on ground too dry for it, per land.
PROPOSAL check, 64 m whole map. Real rain-shadow Douglas fir and Garry oak country (Sequim, Victoria BC, the San Juan
Islands) has about 0.4 to 0.7 m of rain; cooler, drier ground than that is steppe (Patagonia's coast at Comodoro
Rivadavia: about 0.23 m, warmest month about 19 C, coldest about 6 C).

    python3 -m studies.chain.dry_edge DIR [DIR2 ...]           # each DIR holds veg/veg_64.npz
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

from studies.chain.compare import L0, LAND_LABEL, nearest_land


def report(d: Path, lid, lands, box=(-65, -50, -36, -20)):
    v = np.load(d / "veg" / "veg_64.npz")
    names = [str(x) for x in v["names"]]
    km2 = float(v["dx"]) ** 2 / 1e6
    mix = v["mix"]
    lead = np.argmax(mix, 0)
    dr = lambda k: v["drv_" + k].astype(np.float32)
    rain, mi, tw, tc = dr("rain"), dr("mi"), dr("tw"), dr("tc")
    land = dr("h") > 0
    lv = lid.ravel()[v["flat"]]
    k = names.index("douglas_fir_oak")
    lead_d = (lead == k) & land
    dry = lead_d & ((rain < 0.40) | (mi < 0.5))
    print(f"\n## {d}")
    print(f"douglas_fir_oak leads on {lead_d.sum() * km2:.0f} km2; rain p10/50/90 "
          + "/".join(f"{x:.2f}" for x in np.percentile(rain[lead_d], [10, 50, 90])) if lead_d.any() else "douglas_fir_oak leads nowhere")
    print(f"... of it with rain < 0.40 m or moisture index < 0.5: {dry.sum() * km2:.0f} km2")
    for i, ln in enumerate(lands):
        a = (dry & (lv == i)).sum() * km2
        if a >= 1:
            print(f"   {LAND_LABEL.get(ln, ln)}: {a:.0f} km2 (leads on {(lead_d & (lv == i)).sum() * km2:.0f})")
    # what leads on that dry ground now, and the share of each community over the West grain lowland
    rr, cc = np.divmod(v["flat"], int(v["shape"][1]))
    x = (float(v["x0"]) + float(v["dx"]) * (cc + 0.5)) / 1000
    y = (float(v["z0"]) + float(v["dx"]) * (rr + 0.5)) / 1000
    m = land & (x >= box[0]) & (x <= box[1]) & (y >= box[2]) & (y <= box[3])
    sh = mix[:, m].astype(np.float64).sum(1) / 250 * km2
    top = np.argsort(sh)[::-1][:7]
    print(f"West dry inner-sea lowland x {box[0]}..{box[1]}, y {box[2]}..{box[3]} ({m.sum() * km2:.0f} km2, rain median {np.median(rain[m]):.2f} m, "
          f"mi {np.median(mi[m]):.2f}, warmest {np.median(tw[m]):.1f} C, coldest {np.median(tc[m]):.1f} C):")
    print("   " + ", ".join(f"{names[j]} {sh[j]:.0f}" for j in top))
    return dry


def main(dirs):
    L = np.load(L0)
    lid, lands = nearest_land(L)
    for d in dirs:
        report(Path(d), lid, lands)


if __name__ == "__main__":
    main(sys.argv[1:])
