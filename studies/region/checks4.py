"""The fourth cut's extra checks on a finished 8 m tile (PROPOSAL).

    python3 -m studies.region.checks4 L0.npz L1.npz x0,x1,y0,y1 [OUT.json]

- slope: median, p90 and p95 of land slope (8 m), and the 8 m slope by class of 64 m slope (where the steep tail comes from);
- knob: the granite knob south of the harbour (x -82.6..-81, y -29.2..-27.6) if inside the box: its slopes at 64 m and 8 m;
- gentle: studies/region/lowland.py's numbers on ground the 64 m map holds gentle;
- long_wave: mean |difference| from the 64 m map over wavelengths longer than about 1.3 km (a 250 m Gaussian), on land;
- lakes: every 64 m lake of 0.1 km2 and up in the box: its 64 m level and the 8 m water level over the same outline.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from studies.region.lowland import gentle_stats, slope_deg
from studies.region.measure import cut

KNOB = (-82.6, -81.0, -29.2, -27.6)


def slope_block(h1, h0, land):
    s8, s64 = slope_deg(h1, 8.0), slope_deg(h0, 8.0)
    out = dict(p50_p90_p95=[round(float(v), 1) for v in np.percentile(s8[land], [50, 90, 95])],
               s64_p50_p90=[round(float(v), 1) for v in np.percentile(s64[land], [50, 90])],
               share_over_40=round(float((s8[land] > 40).mean()), 3), by_64m_class={})
    for lo, hi in ((0, 5), (5, 15), (15, 25), (25, 35), (35, 45), (45, 90)):
        m = land & (s64 >= lo) & (s64 < hi)
        if m.sum() > 100:
            out["by_64m_class"][f"{lo}-{hi}"] = dict(share=round(float(m.sum() / land.sum()), 3),
                                                     s8_p10_p50_p90=[round(float(v), 1) for v in np.percentile(s8[m], [10, 50, 90])])
    return out


def main(argv):
    d0, d1 = np.load(argv[0]), np.load(argv[1])
    bk = [float(v) for v in argv[2].split(",")]
    box = [v * 1000 for v in bk]
    h1 = cut(d1, box, "h").astype(np.float64)
    h0 = cut(d0, box, "h").astype(np.float64)
    sea1 = cut(d1, box, "ocean", 0).astype(bool)
    land = ~sea1 & (h1 > 0.5)
    res = dict(tile=argv[1], box_km=bk, slope=slope_block(h1, h0, land))
    if bk[0] <= KNOB[0] and bk[1] >= KNOB[1] and bk[2] <= KNOB[2] and bk[3] >= KNOB[3]:
        kb = [v * 1000 for v in KNOB]
        a1, a0 = cut(d1, kb, "h").astype(np.float64), cut(d0, kb, "h").astype(np.float64)
        kl = ~cut(d1, kb, "ocean", 0).astype(bool) & (a1 > 0.5)
        res["knob"] = dict(top_l0=round(float(a0.max())), top_l1=round(float(a1.max())), **slope_block(a1, a0, kl))
    s64 = ndi.uniform_filter(slope_deg(h0, 8.0), 8)
    surf1 = cut(d1, box, "surf").astype(np.float64)
    res["gentle"] = dict(ours_8m=gentle_stats(h1, sea1 | (surf1 > h1 + 0.3), 8.0, s64=s64),
                         map_64m=gentle_stats(h0, cut(d0, box, "ocean", 0).astype(bool), 8.0, s64=s64))
    lw = ndi.gaussian_filter(h1 - h0, 250.0 / 8.0)
    res["long_wave_mean_abs_m"] = round(float(np.abs(lw[land]).mean()), 2)
    lk0 = cut(d0, box, "riv_lake", 0) > 0.5
    surf0 = cut(d0, box, "surf").astype(np.float64)
    lab, n = ndi.label(lk0 & ~cut(d0, box, "ocean", 0).astype(bool))
    res["lakes"] = []
    for i in range(1, n + 1):
        m = lab == i
        if m.sum() * 64e-6 < 0.1:
            continue
        r, c = np.argwhere(m).mean(0)
        wet1 = m & (surf1 > h1 + 0.3)
        res["lakes"].append(dict(x_km=round((box[0] + c * 8) / 1000, 2), y_km=round((box[2] + r * 8) / 1000, 2),
                                 km2=round(float(m.sum() * 64e-6), 2), level_l0=round(float(np.median(surf0[m])), 1),
                                 level_l1=round(float(np.median(surf1[wet1])), 1) if wet1.any() else None,
                                 wet_share_l1=round(float(wet1.sum() / m.sum()), 2)))
    js = json.dumps(res, indent=1)
    print(js)
    if len(argv) > 3:
        Path(argv[3]).write_text(js)


if __name__ == "__main__":
    main(sys.argv[1:])
