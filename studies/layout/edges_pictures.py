"""Before/after pictures for the straight-edge work (PROPOSAL): hillshaded relief with the coast, same frame and scale,
beside a real place at the same scale, and profiles across North's east front.

    python3 studies/layout/edges_pictures.py BEFORE.npz AFTER.npz OUTDIR [frame,frame]
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from studies.layout.straight_edges import find   # noqa: E402

REF = Path(__file__).resolve().parents[2] / "out" / "reference"
TERRAIN = LinearSegmentedColormap.from_list("t", [(0, "#5f8f55"), (0.08, "#8fae6a"), (0.25, "#c9c48a"), (0.5, "#b89a6a"),
                                                  (0.75, "#a08670"), (1.0, "#f2f0ea")])
TOP = 1300.0

# frames in world km: x0, x1, y0, y1 (y south)
FRAMES = {
    "north_front": (-66, -34, -74, -42),
    "north_tail": (-56, -24, -64, -32),
    "southwest_se_coast": (-84, -36, 4, 52),
}
PROFILES_Y = [-62.0, -55.0, -48.0]         # west-east profiles across North's east front
PROFILE_X = (-62.0, -38.0)
REAL = {"north_front": ("highland_edge", "The Highland edge into Strathmore, Scotland"),
        "north_tail": ("djursland", "Djursland, Jutland, Denmark"),
        "southwest_se_coast": ("tenerife", "Tenerife, Canary Islands")}


def shade(h, cell):
    gy, gx = np.gradient(h, cell)
    az, alt = math.radians(315), math.radians(40)
    sx, sy, sz = math.sin(az) * math.cos(alt), math.cos(az) * math.cos(alt), math.sin(alt)
    n = np.sqrt(gx ** 2 + gy ** 2 + 1)
    return np.clip((-gx * sx + gy * sy + sz) / n, 0, 1)


def relief_rgb(h, sea, cell, flip_rows=False):
    """h with row 0 at the top of the picture (north)."""
    s = shade(h * 2.0, cell)
    land = plt.Normalize(0, TOP)
    rgb = TERRAIN(land(np.clip(h, 0, TOP)))[..., :3]
    d = np.clip(-h / 150.0, 0, 1)[..., None]
    sea_rgb = np.array([0.55, 0.72, 0.86]) * (1 - d) + np.array([0.22, 0.4, 0.62]) * d
    rgb = np.where(sea[..., None], sea_rgb, rgb * (0.45 + 0.55 * s[..., None]))
    return np.clip(rgb, 0, 1)


def crop(npz, frame):
    dx, x0, z0 = float(npz["dx"]), float(npz["x0"]), float(npz["z0"])
    c0, c1 = int((frame[0] * 1000 - x0) / dx), int((frame[1] * 1000 - x0) / dx)
    r0, r1 = int((frame[2] * 1000 - z0) / dx), int((frame[3] * 1000 - z0) / dx)
    h = npz["h"][r0:r1, c0:c1].astype(np.float64)
    sea = npz["ocean"][r0:r1, c0:c1] | ((npz["surf"][r0:r1, c0:c1] - h) > 0.5)
    return h, sea, dx


def sample(npz, xs, y):
    dx, x0, z0 = float(npz["dx"]), float(npz["x0"]), float(npz["z0"])
    r = (y * 1000 - z0) / dx - 0.5
    c = (np.asarray(xs) * 1000 - x0) / dx - 0.5
    return ndi.map_coordinates(npz["h"].astype(np.float64), [np.full_like(c, r), c], order=1)


def real_crop(name, w_km, h_km):
    d = np.load(REF / f"{name}.npz")
    hh, cell = d["height"].astype(np.float64), float(d["cell_m"])
    ny, nx = int(h_km * 1000 / cell), int(w_km * 1000 / cell)
    r0, c0 = max(0, (hh.shape[0] - ny) // 2), max(0, (hh.shape[1] - nx) // 2)
    hh = hh[r0:r0 + ny, c0:c0 + nx]
    return hh, hh <= 0, cell


def stats(npz):
    lid, names, cell = npz["land_id"], list(npz["lands"]), float(npz["dx"]) / 1000
    land = ~npz["ocean"]
    out = {}
    for i, nm in enumerate(names):
        m = land & (lid == i)
        if m.sum():
            out[str(nm)] = (round(float(m.sum() * cell * cell)), round(float(npz["h"][m].max())))
    return out


def main(before, after, outdir, frames=None):
    outdir = Path(outdir); outdir.mkdir(parents=True, exist_ok=True)
    B, A = dict(np.load(before)), dict(np.load(after))
    hits = {"before": find(before), "after": find(after)}
    for name, fr in FRAMES.items():
        if frames and name not in frames:
            continue
        w, hgt = fr[1] - fr[0], fr[3] - fr[2]
        fig, ax = plt.subplots(1, 3, figsize=(18, 6.4 * hgt / w + 0.8), dpi=110)
        for a, (lbl, npz) in zip(ax[:2], (("before", B), ("after", A))):
            h, sea, dx = crop(npz, fr)
            a.imshow(relief_rgb(h, sea, dx), extent=(fr[0], fr[1], fr[3], fr[2]), interpolation="bilinear")
            a.contour(np.linspace(fr[0], fr[1], h.shape[1]), np.linspace(fr[2], fr[3], h.shape[0]), np.where(sea, -1, h),
                      [0.5], colors="k", linewidths=0.6)
            for s in hits[lbl]:
                mx, my = (s["x0"] + s["x1"]) / 2, (s["y0"] + s["y1"]) / 2
                if fr[0] <= mx <= fr[1] and fr[2] <= my <= fr[3]:
                    a.plot([s["x0"], s["x1"]], [s["y0"], s["y1"]], color="red" if s["kind"] == "coast" else "magenta", lw=2.2)
            if name == "north_front":
                for y in PROFILES_Y:
                    a.plot(PROFILE_X, [y, y], color="white", lw=0.8, ls="--")
            a.set_xlim(fr[0], fr[1]); a.set_ylim(fr[3], fr[2])
            a.set_title(f"{lbl} (64 m run), world km; red/magenta = straight stretch (coast / 150 m line)", fontsize=8)
        real, label = REAL[name]
        rh, rsea, rc = real_crop(real, w, hgt)
        ax[2].imshow(relief_rgb(rh, rsea, rc), extent=(0, rh.shape[1] * rc / 1000, rh.shape[0] * rc / 1000, 0), interpolation="bilinear")
        ax[2].set_title(f"real: {label}, same scale (km)", fontsize=8)
        fig.suptitle(f"{name.replace('_', ' ')}: same frame, same scale. Colour by height 0 to {TOP:.0f} m. PROPOSAL", fontsize=10)
        fig.tight_layout(); fig.savefig(outdir / f"{name}.png"); plt.close(fig)
    if frames and "north_front" not in frames:
        return stats(B), stats(A), hits
    xs = np.arange(PROFILE_X[0], PROFILE_X[1], 0.1)
    fig, ax = plt.subplots(len(PROFILES_Y) + 1, 1, figsize=(11, 3 * (len(PROFILES_Y) + 1)), dpi=110)
    for a, y in zip(ax, PROFILES_Y):
        for lbl, npz, col in (("before", B, "0.5"), ("after", A, "tab:red")):
            a.plot(xs, sample(npz, xs, y), color=col, label=lbl)
        a.axhline(0, color="tab:blue", lw=0.6); a.set_title(f"North's east front, profile west to east at y {y:g} km", fontsize=9)
        a.set_ylabel("m"); a.legend(fontsize=8)
    rh, _, rc = real_crop("highland_edge", 48, 48)
    rr = rh[:, :].copy()
    # a profile across the Highland edge, north-west to south-east through the middle of the crop
    n = rr.shape[0]
    t = np.linspace(0, 1, 400)
    rows, cols = t * (n - 1), t * (n - 1)
    ax[-1].plot(np.hypot(rows, cols) * rc / 1000, ndi.map_coordinates(rr, [rows, cols], order=1), color="k")
    ax[-1].set_title("real: the Highland edge into Strathmore, north-west to south-east across the Highland Boundary Fault (km)", fontsize=9)
    ax[-1].set_ylabel("m")
    for a in ax[:-1]:
        a.set_xlabel("world x km")
    fig.tight_layout(); fig.savefig(outdir / "north_front_profiles.png"); plt.close(fig)
    return stats(B), stats(A), hits


if __name__ == "__main__":
    import json
    sb, sa, hits = main(*sys.argv[1:4], frames=sys.argv[4].split(",") if len(sys.argv) > 4 else None)
    print(json.dumps({"before": sb, "after": sa}))
    print("straight stretches in the whole run: before", len(hits["before"]), "after", len(hits["after"]))
