"""Seam test: two regional tiles that overlap should agree where they overlap.

    python3 -m studies.region.seam L1_a.npz L1_b.npz [OUT.jpg]

Compares ground height, sea and river flow over the overlap of the two tiles' finished boxes (box_km in each tile's .json; the .npz also holds the margin) (both 8 m, same grid
lines), and writes a picture of the height difference. Each tile is run alone with its own margin, so they are not
expected to be identical; the question is how far apart they are and where (edges of each box, or everywhere).
"""
from __future__ import annotations

import json
import sys

import numpy as np


def window(d, box):
    dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    r0, c0 = int(round((box[2] - z0) / dx)), int(round((box[0] - x0) / dx))
    r1, c1 = int(round((box[3] - z0) / dx)), int(round((box[1] - x0) / dx))
    return (slice(r0, r1), slice(c0, c1))


def main(a_path, b_path, out_jpg=None):
    A, B = np.load(a_path), np.load(b_path)
    assert float(A["dx"]) == float(B["dx"]) == 8.0

    def extent(path):
        k = json.load(open(str(path)[:-4] + ".json"))["box_km"]
        return [v * 1000 for v in k]

    ea, eb = extent(a_path), extent(b_path)
    box = (max(ea[0], eb[0]), min(ea[1], eb[1]), max(ea[2], eb[2]), min(ea[3], eb[3]))
    assert box[0] < box[1] and box[2] < box[3], "tiles do not overlap"
    wa, wb = window(A, box), window(B, box)
    ha, hb = A["h"][wa].astype(np.float64), B["h"][wb].astype(np.float64)
    sa, sb = A["ocean"][wa].astype(bool), B["ocean"][wb].astype(bool)
    land = ~sa & ~sb
    dh = hb - ha
    ad = np.abs(dh[land])
    out = {"overlap_km": [round(v / 1000, 3) for v in box],
           "overlap_km2": round(ha.size * 64 / 1e6, 2),
           "land_km2": [round(float((~sa).sum()) * 64 / 1e6, 2), round(float((~sb).sum()) * 64 / 1e6, 2)],
           "sea_disagree_km2": round(float((sa ^ sb).sum()) * 64 / 1e6, 3),
           "dh_mean_m": round(float(dh[land].mean()), 2),
           "dh_abs_median_m": round(float(np.median(ad)), 2),
           "dh_abs_p90_m": round(float(np.percentile(ad, 90)), 2),
           "dh_abs_p99_m": round(float(np.percentile(ad, 99)), 2),
           "dh_abs_max_m": round(float(ad.max()), 1),
           "frac_land_within_1m": round(float((ad < 1).mean()), 3),
           "frac_land_within_5m": round(float((ad < 5).mean()), 3)}
    for key in ("q", "riv_q"):
        if key in A.files and key in B.files:
            qa, qb = A[key][wa].astype(np.float64), B[key][wb].astype(np.float64)
            big = (qa > np.percentile(qa, 99.5)) | (qb > np.percentile(qb, 99.5))
            out[f"{key}_big_cells_ratio_median"] = round(float(np.median((qb[big] + 1e-6) / (qa[big] + 1e-6))), 3)
            ta, tb = qa > np.percentile(qa, 99.5), qb > np.percentile(qb, 99.5)
            out[f"{key}_top_cells_shared"] = round(float((ta & tb).sum() / max(1, ta.sum())), 3)
            break
    print(json.dumps(out, indent=1))
    if out_jpg:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(14, 6.5))
        ext = [box[0] / 1000, box[1] / 1000, box[3] / 1000, box[2] / 1000]
        ax[0].imshow(np.where(sa, np.nan, ha), cmap="terrain", extent=ext)
        ax[0].set_title("Tile A ground over the overlap (m)")
        lim = max(5.0, float(np.percentile(ad, 99)))
        im = ax[1].imshow(np.where(land, dh, np.nan), cmap="RdBu_r", vmin=-lim, vmax=lim, extent=ext)
        ax[1].contour(sa ^ sb, levels=[0.5], colors="k", linewidths=0.5, extent=ext, origin="upper")
        ax[1].set_title("Tile B minus tile A (m); black: sea disagrees")
        fig.colorbar(im, ax=ax[1], shrink=0.8)
        for a in ax:
            a.set_xlabel("x km"), a.set_ylabel("y km")
        fig.tight_layout()
        fig.savefig(out_jpg, dpi=110)
    return out


if __name__ == "__main__":
    main(*sys.argv[1:])
