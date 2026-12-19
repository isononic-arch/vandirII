"""Pictures for the grid-grain study (PROPOSAL). JPG under 400 KB in studies/grain/pictures/.

    python3 -m studies.grain.pictures cone
    python3 -m studies.grain.pictures box OUT.jpg TITLE x0,x1,y0,y1 REAL run_a[:label] run_b[:label] ...
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LightSource

ROOT = Path(__file__).resolve().parents[2]
PIC = ROOT / "studies" / "grain" / "pictures"


def shade(h, dx=8.0, exag=1.5):
    return LightSource(315, 40).hillshade(np.asarray(h, np.float64), vert_exag=exag, dx=dx, dy=dx)


def save(fig, name):
    PIC.mkdir(parents=True, exist_ok=True)
    p = PIC / name
    for q in (85, 75, 65, 55, 45):
        fig.savefig(p, dpi=fig.dpi, pil_kwargs=dict(quality=q, optimize=True))
        if p.stat().st_size < 400_000:
            break
    plt.close(fig)
    print(p, p.stat().st_size // 1000, "KB")


def stamp(fig):
    fig.text(0.995, 0.005, "PROPOSAL", ha="right", va="bottom", fontsize=11, color="#b00", weight="bold")


def polar_power(h, dx, lo=40, hi=160):
    from studies.grain.measure import spectrum
    P, kx, ky = spectrum(h, dx)
    k = np.hypot(kx, ky)
    th = np.degrees(np.arctan2(ky, kx)) % 180
    ring = (k > 1 / hi) & (k <= 1 / lo)
    bins = np.arange(0, 181, 7.5)
    idx = np.digitize(th[ring], bins) - 1
    pw = np.bincount(idx, P[ring], len(bins) - 1) / np.maximum(np.bincount(idx, minlength=len(bins) - 1), 1)
    return (bins[:-1] + 3.75), pw / pw.mean()


def cone():
    from studies.grain.cone import cone as mk, DX
    h0, r = mk()
    win = (r > 400) & (r < 2700)
    fig = plt.figure(figsize=(15, 5.4), dpi=90)
    rows = [("full", "kernel as it is"), ("iso", "isotropic creep (grain bit 1)")]
    for k, (c, lab) in enumerate(rows):
        d = np.load(ROOT / "out" / "grain" / f"cone_{c}.npz")
        h = d["h"].astype(np.float64)
        ax = fig.add_subplot(1, 3, k + 1)
        n = h.shape[0]
        s = slice(n // 2 - 200, n // 2 + 200)
        ax.imshow(shade(h[s, s] - 0.0), cmap="gray", extent=[0, 3.2, 3.2, 0])
        ax.set_title(f"{lab}\n3.2 km of the cone's flank, 60 kyr", fontsize=10)
        ax.set_xlabel("km")
    ax = fig.add_subplot(1, 3, 3, projection="polar")
    for c, lab, col in (("full", "as it is", "#c33"), ("iso", "isotropic creep", "#36c"), ("linear_creep", "linear creep", "#999")):
        d = np.load(ROOT / "out" / "grain" / f"cone_{c}.npz")
        res = np.where(win, d["h"].astype(np.float64) - h0, 0.0)
        th, pw = polar_power(res, DX)
        t = np.radians(np.r_[th, th + 180, th[:1]])
        ax.plot(t, np.r_[pw, pw, pw[:1]], color=col, label=lab)
    for a in (0, 45, 90, 135):
        ax.plot([np.radians(a)] * 2, [0, 1.6], color="k", lw=0.4, ls=":")
    ax.set_title("power by bearing of the wave, 40-160 m\n(1 = mean; grid axes at 0 and 90)", fontsize=10)
    ax.legend(loc="lower left", fontsize=8, bbox_to_anchor=(-0.15, -0.15))
    fig.suptitle("Cone test: the nonlinear creep favours the grid axes; reading the full slope removes it", fontsize=12)
    stamp(fig)
    save(fig, "cone_axis_bias.jpg")


def channels(h, sea, a_min_km2=0.1):
    """Channel cells (drainage over a_min_km2) on a raster, traced as on every raster in the study."""
    from studies.grain.measure import d8
    rec, order, A = d8(h, 8.0, sea)
    return (A >= a_min_km2 * 1e6) & (~sea if sea is not None else True)


def panel(ax, h, sea, title, exag=1.5):
    ax.imshow(shade(h, 8.0, exag), cmap="gray", vmin=0, vmax=1, extent=[0, h.shape[1] * 8e-3, h.shape[0] * 8e-3, 0])
    ch = channels(h, sea)
    ax.imshow(np.ma.masked_where(~ch, ch), cmap="cool", vmin=0, vmax=1, alpha=0.9, interpolation="nearest",
              extent=[0, h.shape[1] * 8e-3, h.shape[0] * 8e-3, 0])
    if sea is not None and sea.any():
        ax.imshow(np.ma.masked_where(~sea, sea), cmap="Blues", vmin=0, vmax=1.3, extent=[0, h.shape[1] * 8e-3, h.shape[0] * 8e-3, 0])
    ax.set_title(title, fontsize=9)
    ax.tick_params(labelsize=7)


def box(title, box_km, real, runs, out):
    from studies.grain.real import load as load_real
    from studies.region.measure import cut
    b = tuple(float(v) * 1000 for v in box_km.split(","))
    l0 = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    cols = [("64 m map, read at 8 m", cut(l0, b, "h", 3).astype(np.float64), cut(l0, b, "ocean", 1) > 0.5)]
    for spec in runs:
        name, _, lab = spec.partition(":")
        d = np.load(ROOT / "out" / "region" / f"L1_{name}.npz")
        js = ROOT / "out" / "grain" / f"box_{name}.json"
        extra = ""
        if js.exists():
            m = json.loads(js.read_text())
            extra = f"\ndiag/axis 40-160 m {m['axis']['40-80']:.1f}, {m['axis']['80-160']:.1f}; straight on grid {100 * m['straight']['grid']:.1f} %"
        cols.append(((lab or name) + extra, cut(d, b, "h").astype(np.float64), cut(d, b, "ocean").astype(bool)))
    hr, sr = load_real(real)
    n = cols[0][1].shape[0]
    o = (hr.shape[0] - n) // 2
    cols.append((f"real: {real} (3DEP 10 m at 8 m), same scale", hr[o:o + n, o:o + n], sr[o:o + n, o:o + n]))
    fig, axs = plt.subplots(1, len(cols), figsize=(4.6 * len(cols), 5.2), dpi=80)
    for ax, (t, h, s) in zip(axs, cols):
        panel(ax, h, s, t)
    fig.suptitle(f"{title}: hillshade, channels over 0.1 km2 in pink (km)", fontsize=11)
    stamp(fig)
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    save(fig, out)


def _iso_rgb(h, sea):
    """A plain dry-country palette by height within the view, and water."""
    t = np.clip((h - np.percentile(h[~sea], 2)) / max(np.ptp(h[~sea]), 1.0), 0, 1) if (~sea).any() else np.zeros(h.shape)
    lo, hi = np.array([176, 160, 120.0]), np.array([140, 122, 96.0])
    rgb = lo[None, None, :] * (1 - t[..., None]) + hi[None, None, :] * t[..., None]
    rgb[sea] = (70, 110, 150)
    return rgb.astype(np.float32)


def iso_panel(out, title, scenes, close=None, exag=1.0, angle=-45):
    """Isometric views (studies/tile/iso.py) of several 8 m rasters, one column each: the wide view, and a close one over
    `close` (row, col, cells) of each. Heights are drawn true (in 8 m cells) unless exag says otherwise."""
    from studies.tile.iso import iso
    rows = [None] if close is None else [None, close]
    fig, axs = plt.subplots(len(rows), len(scenes), figsize=(5.2 * len(scenes), 4.4 * len(rows)), dpi=80, squeeze=False)
    for j, (lab, h, sea) in enumerate(scenes):
        for i, c in enumerate(rows):
            hh, ss = (h, sea) if c is None else (h[c[0]:c[0] + c[2], c[1]:c[1] + c[2]], sea[c[0]:c[0] + c[2], c[1]:c[1] + c[2]])
            img = iso(hh / 8.0, _iso_rgb(hh, ss), ss, px=1 if c is None else 3, exag=exag, angle=angle)
            axs[i, j].imshow(np.clip(img, 0, 255).astype(np.uint8))
            axs[i, j].set_axis_off()
            axs[i, j].set_title(lab + ("" if c is None else f", close {c[2] * 8 / 1000:.1f} km"), fontsize=9)
    fig.suptitle(title + (f", heights x{exag:g}" if exag != 1 else ", true height") + ", seen from the south-east", fontsize=11)
    stamp(fig)
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    save(fig, out)


def iso_box(out, title, box_km, real, runs, close=(300, 300, 190), exag=1.0):
    from studies.grain.real import load as load_real
    from studies.region.measure import cut
    b = tuple(float(v) * 1000 for v in box_km.split(","))
    scenes = []
    for spec in runs:
        name, _, lab = spec.partition(":")
        d = np.load(ROOT / "out" / "region" / f"L1_{name}.npz")
        scenes.append((lab or name, cut(d, b, "h").astype(np.float64), cut(d, b, "ocean").astype(bool)))
    hr, sr = load_real(real)
    n = scenes[0][1].shape[0]
    o = (hr.shape[0] - n) // 2
    scenes.append((f"real: {real} (3DEP 10 m at 8 m)", hr[o:o + n, o:o + n], sr[o:o + n, o:o + n]))
    iso_panel(out, title, scenes, close, exag)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "cone":
        cone()
    elif a[0] == "box":                     # box OUT.jpg TITLE x0,x1,y0,y1 REAL run[:label] ...
        box(a[2], a[3], a[4], a[5:], a[1])
    elif a[0] == "iso":                     # iso OUT.jpg TITLE x0,x1,y0,y1 REAL run[:label] ...
        iso_box(a[1], a[2], a[3], a[4], a[5:])
