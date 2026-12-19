"""The fourth cut's seam: tiles joined along whole catchments, measured on the real overlap (PROPOSAL).

    python3 -m studies.region.seam_cut A.npz B.npz JOINED.npz OUT.jpg [OUT.json]

A and B are the two tiles (their .json give the inner boxes); JOINED is `python3 -m sim.region join OUT A B --cut`,
which holds `join_owner` (which tile each cell came from). Measured over the overlap of the two inner boxes:

- the step across the cut: |A - B| on the cut line (what the feather has to hand over), median and 95th percentile, and
  the steepest ground on the cut against the same tiles' ground away from it;
- channels that cross the cut broken: each tile's own channels (natural flow from 0.02 km2) that cross the cut, and how
  many of them the joined ground no longer carries on (joined flow under half the tile's own at the crossing);
- the share of overlap land whose joined ground is within 1 m of the tile it came from.
"""
from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np
from scipy import ndimage as ndi


def win(d, box):
    dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    return (slice(int(round((box[2] - z0) / dx)), int(round((box[3] - z0) / dx))),
            slice(int(round((box[0] - x0) / dx)), int(round((box[1] - x0) / dx))))


def inner(path):
    return [v * 1000 for v in json.load(open(str(path)[:-4] + ".json"))["box_km"]]


def main(a_path, b_path, j_path, out_jpg, out_json=None):
    A, B, J = np.load(a_path), np.load(b_path), np.load(j_path)
    ea, eb = inner(a_path), inner(b_path)
    box = (max(ea[0], eb[0]), min(ea[1], eb[1]), max(ea[2], eb[2]), min(ea[3], eb[3]))
    dxj, xj, zj = int(J["dx"]), int(J["x0"]), int(J["z0"])           # iteration 1: and inside the joined raster (a join box
    ej = (xj, xj + J["h"].shape[1] * dxj, zj, zj + J["h"].shape[0] * dxj)   # ... is snapped to the grid's 1024 m lines)
    box = (max(box[0], ej[0]), min(box[1], ej[1]), max(box[2], ej[2]), min(box[3], ej[3]))
    wa, wb, wj = win(A, box), win(B, box), win(J, box)
    ha, hb, hj = (d["h"][w].astype(np.float64) for d, w in ((A, wa), (B, wb), (J, wj)))
    sea = A["ocean"][wa].astype(bool) & B["ocean"][wb].astype(bool)
    own = J["join_owner"][wj]
    land = ~sea & ~J["ocean"][wj].astype(bool)
    cut = (own != ndi.grey_erosion(own, size=3)) | (own != ndi.grey_dilation(own, size=3))
    line = cut & land & (ndi.binary_erosion(np.ones(own.shape, bool), iterations=2))
    step = np.abs(ha - hb)[line]
    gy, gx = np.gradient(hj, 8.0)
    sj = np.degrees(np.arctan(np.hypot(gx, gy)))
    ga, gb = (np.degrees(np.arctan(np.hypot(*np.gradient(h, 8.0)))) for h in (ha, hb))
    s_own = np.where(own == 0, ga, gb)
    band = ndi.binary_dilation(line, iterations=6)
    src = np.where(own == 0, ha, hb)
    res = dict(overlap_km=[round(v / 1000, 2) for v in box], cut_km=round(float(line.sum()) * 8 / 1000 / 1.2, 1),
               step_median_m=round(float(np.median(step)), 2), step_p95_m=round(float(np.percentile(step, 95)), 2),
               step_max_m=round(float(step.max()), 1),
               slope_on_cut_p50_p95=[round(float(np.percentile(sj[line], q)), 1) for q in (50, 95)],
               slope_tiles_same_cells_p50_p95=[round(float(np.percentile(s_own[line], q)), 1) for q in (50, 95)],
               joined_within_1m_of_source=round(float((np.abs(hj - src)[land] < 1).mean()), 3),
               joined_within_1m_of_source_off_band=round(float((np.abs(hj - src)[land & ~band] < 1).mean()), 3),
               plain_tiles_within_1m=round(float((np.abs(ha - hb)[land] < 1).mean()), 3))
    # channels crossing the cut
    qj = J["q"][wj].astype(np.float64)
    pa = np.maximum(A["runoff"][wa].astype(np.float64), 0.05) if "runoff" in A.files else 1.0
    thr = 0.02e6
    broken = total = 0
    for d, w, me in ((A, wa, 0), (B, wb, 1)):
        q = d["q"][w].astype(np.float64)
        area = q / pa / 1.0
        ch = (area > thr) & land
        cross = ch & ndi.binary_dilation(line, iterations=1)
        lab, n = ndi.label(cross, np.ones((3, 3)))
        for i, sl in enumerate(ndi.find_objects(lab), start=1):
            m = lab[sl] == i
            qt = q[sl][m].max()
            qjm = ndi.maximum_filter(qj, 5)[sl][m].max()
            total += 1
            broken += int(qjm < 0.5 * qt)
    res.update(tile_channels_near_cut=total, tile_channels_near_cut_lost=broken)   # channels of either tile near the cut whose
    # joined flow is under half (it counts the other tile's channels too, which are not in the joined ground)
    js = json.load(open(str(j_path)[:-4] + ".json"))
    res.update(channels_crossing=js.get("channels_crossing_cut"), channels_broken=js.get("channels_broken_at_cut"))   # the
    # join's own count (iteration 1): joined channels passing from one tile's ground to the other's where either tile has
    # no such channel; above 0 is a failure
    print(json.dumps(res, indent=1))
    if out_json:
        open(out_json, "w").write(json.dumps(res, indent=1))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LightSource
    ls = LightSource(315, 40)
    ext = [box[0] / 1000, box[1] / 1000, box[3] / 1000, box[2] / 1000]

    def shade(h):
        rgb = ls.shade(np.where(sea, 0.0, h), cmap=plt.get_cmap("gist_earth"), vert_exag=1.5, dx=8, dy=8, blend_mode="soft",
                       vmin=-50, vmax=max(400.0, float(np.percentile(h, 99))))
        rgb[sea] = (0.55, 0.7, 0.85, 1.0)
        return rgb

    tall = (box[3] - box[2]) > 1.5 * (box[1] - box[0])            # iteration 1: strips side by side when the overlap is tall
    fig, ax = plt.subplots(1, 3, figsize=(15, 12)) if tall else plt.subplots(3, 1, figsize=(14, 13))
    na, nb = Path(a_path).stem.replace("L1_", ""), Path(b_path).stem.replace("L1_", "")
    ax[0].imshow(shade(hj), extent=ext)
    ax[0].contour(line.astype(float), levels=[0.5], colors="r", linewidths=0.6, extent=ext, origin="upper")
    ax[0].set_title(f"Joined ground, the cut in red\n(A = {na}, B = {nb})", fontsize=10)
    ax[1].imshow(shade(hj), extent=ext)
    ax[1].set_title("Joined ground, no line drawn", fontsize=10)
    d = np.where(land, ha - hb, np.nan)
    im = ax[2].imshow(d, cmap="RdBu_r", vmin=-5, vmax=5, extent=ext)
    ax[2].contour(line.astype(float), levels=[0.5], colors="k", linewidths=0.4, extent=ext, origin="upper")
    ax[2].set_title(f"A minus B (m), the cut in black.\nStep on the cut: median {res['step_median_m']} m, "
                    f"p95 {res['step_p95_m']} m;\nchannels crossing {total}, broken {broken}", fontsize=10)
    fig.colorbar(im, ax=ax[2], shrink=0.6)
    for a in ax:
        a.set_xlabel("x km")
        a.set_ylabel("y km")
    fig.tight_layout()
    fig.savefig(out_jpg, dpi=110)
    return res


if __name__ == "__main__":
    main(*sys.argv[1:])
