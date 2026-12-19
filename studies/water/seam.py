"""Do two water-stage files agree where their tiles overlap? (iteration 2, PROPOSAL work)

    python3 -m studies.water.seam A_water.npz B_water.npz [inset_km] [OUT.json]

In the overlap, at least inset_km inside both tiles' edges: share of channel cells (A at least min_km2 in either) that
are channels in both; on cells that are channels in both, the life-size flow ratio and the water-level difference;
the ground difference; lake cells in one and not the other.
"""
from __future__ import annotations

import json
import sys

import numpy as np


def main(a, b, inset_km="2", out=None):
    A, B = np.load(a), np.load(b)
    dx = float(A["dx"])
    ins = float(inset_km) * 1000
    ax0, az0, ay, axx = float(A["x0"]), float(A["z0"]), *A["h"].shape
    bx0, bz0, by, bxx = float(B["x0"]), float(B["z0"]), *B["h"].shape
    x0 = max(ax0, bx0) + ins
    x1 = min(ax0 + axx * dx, bx0 + bxx * dx) - ins
    z0 = max(az0, bz0) + ins
    z1 = min(az0 + ay * dx, bz0 + by * dx) - ins
    if x1 <= x0 or z1 <= z0:
        sys.exit("no overlap")
    def cut(D, k, ox, oz):
        r0, c0 = int((z0 - oz) // dx), int((x0 - ox) // dx)
        n_r, n_c = int((z1 - z0) // dx), int((x1 - x0) // dx)
        return D[k][r0:r0 + n_r, c0:c0 + n_c]
    get = lambda k: (cut(A, k, ax0, az0), cut(B, k, bx0, bz0))
    (ka, kb), (qa, qb), (wa, wb), (ha, hb) = get("kind"), get("Q"), get("wl"), get("h")
    chan = lambda k: np.isin(k, (1, 4, 5, 6))
    ca, cb = chan(ka), chan(kb)
    land = ~((ka == 3) | (kb == 3))
    both = ca & cb
    either = (ca | cb) & land
    big = both & (np.maximum(qa, qb) > 1.0)
    from scipy import ndimage as ndi
    near_b = ndi.binary_dilation(cb, iterations=2)
    near_a = ndi.binary_dilation(ca, iterations=2)
    res = dict(overlap_km2=round((x1 - x0) * (z1 - z0) / 1e6, 1),
               channel_cells_same=round(float(both.sum() / max(either.sum(), 1)), 3),
               channel_cells_within_16m=round(float(((ca & near_b) | (cb & near_a)).sum() / max((ca | cb).sum(), 1)), 3),
               rivers_over_1m3s_flow_ratio_median=round(float(np.median(qa[big] / np.maximum(qb[big], 1e-6))), 3) if big.any() else None,
               rivers_over_1m3s_flow_ratio_p10_p90=[round(float(v), 3) for v in np.percentile(qa[big] / np.maximum(qb[big], 1e-6), [10, 90])] if big.any() else None,
               level_diff_m_median=round(float(np.median(np.abs(wa[both] - wb[both]))), 2) if both.any() else None,
               level_diff_m_p90=round(float(np.percentile(np.abs(wa[both] - wb[both]), 90)), 2) if both.any() else None,
               ground_within_1m=round(float((np.abs(ha - hb)[land] < 1.0).mean()), 3),
               lake_cells_disagree_km2=round(float(((ka == 2) != (kb == 2)).sum()) * dx * dx / 1e6, 3))
    txt = json.dumps(res, indent=1)
    print(txt)
    if out:
        open(out, "w").write(txt)


if __name__ == "__main__":
    main(*sys.argv[1:])
