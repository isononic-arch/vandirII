"""Quick maps with world-km ticks for the New Vanton strait proposal (PROPOSAL).

    python3 studies/layout/new_vanton_strait/look.py FILE OUT.jpg x0,x1,y0,y1 [--depth] [--slope]

Height and depth in shaded colour, the sea's 0 m line in black, km grid. --slope colours flat ground (slope under 5%,
under 150 m) by rain instead.
"""
from __future__ import annotations

import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LightSource


def load(path, box):
    d = np.load(path)
    dx = float(d["dx"]) / 1000.0
    x0, z0 = float(d["x0"]) / 1000.0, float(d["z0"]) / 1000.0
    c0, c1 = int((box[0] - x0) / dx), int((box[1] - x0) / dx)
    r0, r1 = int((box[2] - z0) / dx), int((box[3] - z0) / dx)
    sl = (slice(r0, r1), slice(c0, c1))
    ext = (x0 + c0 * dx, x0 + c1 * dx, z0 + r1 * dx, z0 + r0 * dx)
    return d, sl, ext, dx


def draw(ax, path, box, mode="height", title=""):
    d, sl, ext, dx = load(path, box)
    h = d["h"][sl].astype(float)
    sea = d["ocean"][sl]
    ls = LightSource(315, 40)
    if mode == "depth":
        dep = np.where(sea, -h, np.nan)
        ax.imshow(ls.shade(np.where(sea, 0, h), plt.cm.Greys_r, vert_exag=2, dx=dx * 1000, dy=dx * 1000, vmin=-200, vmax=900), extent=ext)
        im = ax.imshow(dep, extent=ext, cmap="viridis_r", vmin=0, vmax=60)
        plt.colorbar(im, ax=ax, shrink=0.7, label="water depth m")
    elif mode == "slope":
        gy, gx = np.gradient(h, dx * 1000)
        f = (~sea) & (np.hypot(gx, gy) < 0.05) & (h < 150) & (h > 0)
        ax.imshow(ls.shade(np.where(sea, -30, h), plt.cm.Greys, vert_exag=2, dx=dx * 1000, dy=dx * 1000, vmin=-400, vmax=1500), extent=ext, alpha=0.6)
        r = np.where(f, d["rain"][sl], np.nan)
        im = ax.imshow(r, extent=ext, cmap="RdYlGn", vmin=0.3, vmax=2.0)
        plt.colorbar(im, ax=ax, shrink=0.7, label="rain m/yr on flat ground")
        ax.imshow(np.where(sea, 1.0, np.nan), extent=ext, cmap="Blues", vmin=0, vmax=3, alpha=0.6)
    else:
        from matplotlib.colors import LinearSegmentedColormap
        cm = LinearSegmentedColormap.from_list("t", [(0, "#0b2a55"), (0.45, "#4f9fd0"), (0.499, "#bfe3f2"), (0.5, "#6f9a55"), (0.56, "#9cb86a"),
                                                     (0.68, "#d8c88a"), (0.84, "#a07850"), (1, "#ffffff")])
        v = np.clip(np.where(sea, np.minimum(h, -0.5) / 120.0, np.maximum(h, 0.5) / 1200.0), -1, 1) * 0.5 + 0.5
        rgb = ls.shade_rgb(cm(v)[..., :3], np.where(sea, 0, h), vert_exag=1.5, dx=dx * 1000, dy=dx * 1000, blend_mode="soft")
        ax.imshow(rgb, extent=ext)
    ax.contour(np.linspace(ext[0], ext[1], h.shape[1]), np.linspace(ext[3], ext[2], h.shape[0]), sea.astype(float), [0.5], colors="k", linewidths=0.5)
    ax.set_title(title, fontsize=10)
    step = 2 if box[1] - box[0] <= 30 else 5
    ax.set_xticks(np.arange(np.ceil(box[0] / step) * step, box[1], step))
    ax.set_yticks(np.arange(np.ceil(box[2] / step) * step, box[3], step))
    ax.grid(alpha=0.25, lw=0.5)
    ax.tick_params(labelsize=7)


if __name__ == "__main__":
    f, out, b = sys.argv[1], sys.argv[2], [float(v) for v in sys.argv[3].split(",")]
    mode = "depth" if "--depth" in sys.argv else "slope" if "--slope" in sys.argv else "height"
    fig, ax = plt.subplots(figsize=(9, 9 * (b[3] - b[2]) / (b[1] - b[0]) + 0.6), dpi=100)
    draw(ax, f, b, mode, f)
    fig.tight_layout(); fig.savefig(out, pil_kwargs=dict(quality=85))
