"""Map of river basins and runoff for one part of a run: which ground drains to which mouth, and how wet it is.

    python3 -m studies.planet.basins FILE OUT.jpg x0,x1,y0,y1

FILE is a run under out/planet; the box is in world km (x east, y south). Left: each basin in its own colour, streams
by natural flow (the flow the rain supplies, before run.river_boost), and a label at each mouth whose basin is over
20 km2 with its natural flow and area. Right: runoff in m a year with height contours.
Example: python3 -m studies.planet.basins out/planet/L0_64.npz out/west_basins.jpg -96,-40,-48,-6
"""
from __future__ import annotations

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

YEAR = 3.156e7


def main(argv):
    if len(argv) != 3:
        sys.exit(__doc__)
    box = [float(v) for v in argv[2].split(",")]
    d = np.load(argv[0], allow_pickle=True)
    dx = float(d["dx"])
    x0, z0 = float(d["x0"]) / 1000, float(d["z0"]) / 1000
    ny, nx = d["h"].shape
    c0, c1 = max(0, int((box[0] - x0) * 1000 / dx)), min(nx, int((box[1] - x0) * 1000 / dx))
    r0, r1 = max(0, int((box[2] - z0) * 1000 / dx)), min(ny, int((box[3] - z0) * 1000 / dx))
    h = d["h"][r0:r1, c0:c1].astype(float)
    ocean = d["ocean"][r0:r1, c0:c1].astype(bool)
    runoff = d["runoff"][r0:r1, c0:c1]
    recv = d["recv"][r0:r1, c0:c1].astype(np.int64)
    H, W = h.shape
    N = H * W
    ry, rx = recv // nx - r0, recv % nx - c0
    inside = (recv >= 0) & (ry >= 0) & (ry < H) & (rx >= 0) & (rx < W)
    loc = np.where(inside, ry * W + rx, -1).ravel()                      # each cell's downstream neighbour inside the box
    land = (~ocean).ravel()
    donors = np.zeros(N, np.int32)
    ok = land & (loc >= 0)
    np.add.at(donors, loc[ok], 1)
    flow = np.where(land, runoff.ravel() * dx * dx / YEAR, 0.0)
    stack, topo = list(np.flatnonzero(land & (donors == 0))), []
    while stack:
        i = stack.pop()
        topo.append(i)
        r = loc[i]
        if r < 0 or not land[r]:
            continue
        flow[r] += flow[i]
        donors[r] -= 1
        if donors[r] == 0:
            stack.append(r)
    basin = np.full(N, -1, np.int64)
    for i in topo[::-1]:                                                 # mouths first
        r = loc[i]
        basin[i] = i if (r < 0 or not land[r]) else basin[r]
    ids, inv, cnt = np.unique(basin[land], return_inverse=True, return_counts=True)
    cols = np.random.default_rng(3).random((len(ids), 3)) * 0.6 + 0.35
    img = np.ones((N, 3)) * np.array([0.1, 0.2, 0.4])
    img[land] = cols[inv]
    gy, gx = np.gradient(h)
    img = np.clip(img.reshape(H, W, 3) * np.clip(0.75 + (-gx - gy) / dx * 1.2, 0.3, 1.25)[..., None], 0, 1)
    f2 = flow.reshape(H, W)
    ext = [x0 + c0 * dx / 1000, x0 + c1 * dx / 1000, z0 + r1 * dx / 1000, z0 + r0 * dx / 1000]
    fig, ax = plt.subplots(1, 2, figsize=(18, 9 * H / W + 0.6), dpi=110)
    ax[0].imshow(img, extent=ext, interpolation="nearest")
    yy, xx = np.where((f2 > 0.15) & ~ocean)
    ax[0].scatter(ext[0] + (xx + 0.5) * dx / 1000, ext[3] + (yy + 0.5) * dx / 1000, s=np.clip(f2[yy, xx] * 1.2, 0.2, 14), c="#0b2a6b", lw=0)
    for k in range(len(ids)):
        km2 = cnt[k] * dx * dx / 1e6
        if km2 > 20:
            i = ids[k]
            ax[0].text(ext[0] + (i % W) * dx / 1000, ext[3] + (i // W) * dx / 1000, f"{flow[i]:.1f} m3/s\n{km2:.0f} km2",
                       fontsize=7, color="k", bbox=dict(fc="w", alpha=0.8, ec="none", pad=1))
    ax[0].set_title("basins (colours), natural streams, mouths with natural flow and basin area")
    im = ax[1].imshow(np.where(ocean, np.nan, runoff), extent=ext, cmap="viridis", vmin=0, vmax=2.5)
    plt.colorbar(im, ax=ax[1], shrink=0.7, label="runoff m/yr")
    ax[1].contour(np.linspace(ext[0], ext[1], W), np.linspace(ext[3], ext[2], H), np.where(ocean, 0, h),
                  levels=[100, 300, 600, 1000, 1400], colors="w", linewidths=0.4)
    ax[1].set_title("runoff, with contours at 100, 300, 600, 1000, 1400 m")
    for a in ax:
        a.grid(alpha=0.3, lw=0.3)
    fig.tight_layout()
    fig.savefig(argv[1], pil_kwargs=dict(quality=85))


if __name__ == "__main__":
    main(sys.argv[1:])
