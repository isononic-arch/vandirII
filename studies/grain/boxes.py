"""Grain and the must-hold checks on our 6 km test boxes (PROPOSAL, grid-grain study).

    python3 -m studies.grain.boxes NAME BASE x0,x1,y0,y1      ->  out/grain/box_NAME.json, a line on stdout

NAME and BASE are region runs (out/region/L1_<name>.npz); BASE is the same box with every grain option off. Measured
on the inner box only: the two grain measures (as on real ground: studies/grain/measure.py), land and coast against BASE
and the 64 m map, summits against the 64 m map, held lake levels against BASE, and trunk flows against the 64 m map.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from studies.grain.measure import axis_ratio, straight_share_turned
from studies.region.measure import coast_offset_m, cut, summits

ROOT = Path(__file__).resolve().parents[2]
REG = ROOT / "out" / "region"
OUT = ROOT / "out" / "grain"


def load(name, box):
    d = np.load(REG / f"L1_{name}.npz")
    h = cut(d, box, "h").astype(np.float64)
    sea = cut(d, box, "ocean").astype(bool)
    q = cut(d, box, "q").astype(np.float64)
    lake = cut(d, box, "riv_lake").astype(bool) & ~sea if "riv_lake" in d.files else np.zeros(h.shape, bool)
    surf = cut(d, box, "surf").astype(np.float64) if "surf" in d.files else h
    return h, sea, q, lake, surf


def interior(pk, shape, m=60):
    """Summits at least m cells (480 m) inside the box: a maximum on the box edge is a hillside cut by the edge."""
    return [p for p in pk if m <= p[0] < shape[0] - m and m <= p[1] < shape[1] - m][:5]


def grain(h, sea):
    ar = axis_ratio(np.where(sea, np.nan, h), 8.0, mask=sea)
    ss = straight_share_turned(h, 8.0, sea)
    return {f"{a}-{b}": round(v, 3) for (a, b), v in ar.items()}, {k: round(float(v), 4) for k, v in ss.items()}


def main(argv):
    name, base = argv[0], argv[1]
    box = tuple(float(v) * 1000 for v in argv[2].split(","))
    l0 = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    h0 = cut(l0, box, "h", 3)
    s0 = cut(l0, box, "ocean", 1) > 0.5
    q0 = cut(l0, box, "q", 1)
    h, sea, q, lake, surf = load(name, box)
    out = dict(name=name, base=base, box_km=[v / 1000 for v in box])
    out["axis"], out["straight"] = grain(h, sea)
    out["land_km2"] = round(float((~sea).sum() * 64e-6), 4)
    out["land_km2_64m"] = round(float((~s0).sum() * 64e-6), 4)
    if base != name:
        hb, sb, qb, lb, surfb = load(base, box)
        out["land_change_pct"] = round(100 * (float((~sea).sum()) - float((~sb).sum())) / max(float((~sb).sum()), 1), 3)
        cb = sb ^ ndi.binary_erosion(sb, border_value=1)
        out["coast_cells_base"] = int(cb.sum())
        out["coast_cells_moved"] = int((cb & (sea != sb)).sum())         # shoreline cells of the base that changed side
        out["coast_cells_moved_share"] = round(out["coast_cells_moved"] / max(int(cb.sum()), 1), 4)
        out["coast_offset_m"] = dict(zip(("median", "p90"), coast_offset_m(sb, sea)))   # from this run's shore to the base's
        out["summits_base"] = []
        for r, c, z in interior(summits(h0, s0, n=8), h0.shape):
            w, wb = (a[max(r - 37, 0): r + 38, max(c - 37, 0): c + 38] for a in (h, hb))
            out["summits_base"].append(round(100 * (float(w.max()) - float(wb.max())) / max(float(wb.max()), 1), 2))
        lv = []
        lab, n = ndi.label(lb)
        for k in range(1, n + 1):
            m = lab == k
            if m.sum() * 64 < 10000:
                continue
            lv.append(dict(km2=round(float(m.sum() * 64e-6), 3), level_base=round(float(np.median(surfb[m])), 2),
                           level=round(float(np.median(np.where(lake, surf, h)[m])), 2)))
        out["lakes"] = lv
    pk = []
    for r, c, z in interior(summits(h0, s0, n=8), h0.shape):
        w = h[max(r - 37, 0): r + 38, max(c - 37, 0): c + 38]
        pk.append(dict(l0_m=round(z), l1_m=round(float(w.max())), diff_pct=round(100 * (float(w.max()) - z) / max(z, 1), 2)))
    out["summits"] = pk
    inland = ndi.distance_transform_edt(~(s0 | sea)) * 8.0 > 1500.0
    land_q0 = np.where(inland, q0, 0)
    pts = []
    qq = land_q0.copy()
    for _ in range(5):
        r, c = np.unravel_index(np.argmax(qq), qq.shape)
        if qq[r, c] <= 0:
            break
        w = np.where(~sea, q, 0)[max(r - 31, 0): r + 32, max(c - 31, 0): c + 32]
        w0 = land_q0[max(r - 31, 0): r + 32, max(c - 31, 0): c + 32]
        pts.append(dict(l0_m3s=round(float(w0.max()) / 3.156e7, 3), l1_m3s=round(float(w.max()) / 3.156e7, 3),
                        ratio=round(float(w.max()) / max(float(w0.max()), 1e-9), 3)))
        qq[max(r - 250, 0): r + 250, max(c - 250, 0): c + 250] = 0
    out["rivers"] = pts
    gy, gx = np.gradient(h, 8.0)
    s = np.degrees(np.arctan(np.hypot(gx, gy)))[~sea]
    out["slope_p50_p90"] = [round(float(v), 1) for v in np.percentile(s, [50, 90])]
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"box_{name}.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(dict(name=name, axis=out["axis"], straight_grid=out["straight"]["grid"],
                          straight_control=out["straight"]["control"], land_change_pct=out.get("land_change_pct"),
                          coast_moved=out.get("coast_cells_moved_share"), coast_offset=out.get("coast_offset_m"),
                          summits_vs_base=out.get("summits_base"), summits=[p["diff_pct"] for p in pk],
                          rivers=[p["ratio"] for p in pts], slope=out["slope_p50_p90"])))
    return out


if __name__ == "__main__":
    main(sys.argv[1:])
