"""Pictures for the islands study (PROPOSAL): maps of the reef zones and depth, side by side, and a cross-section.

    python3 -m studies.islands.pictures map OUT.jpg TITLE FILE[:label] [FILE[:label] ...] [--box x0,x1,y0,y1]
    python3 -m studies.islands.pictures section OUT.jpg FILE x0,y0,x1,y1 [FILE ...]

FILE is an 8 m tile (out/region/L1_*.npz, optionally with the reef step's `shore8`) or a real place from
studies/islands/real.py (out/islands/real/*.npz, drawn with its OSM reef). Every picture carries the word PROPOSAL.
Sea colour: depth in metres on one scale for every panel, so lagoons, passes and fronts compare directly.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from sim import maps

DEPTH = LinearSegmentedColormap.from_list("depth", [(0.0, "#d9fbf2"), (0.03, "#9fe8e0"), (0.12, "#45c4d0"), (0.3, "#1f8fbf"),
                                                     (0.6, "#155c96"), (1.0, "#0b2a55")])
CODE_COL = {4: "#f4eee0", 5: "#e8d9b0", 12: "#e3dcc0", 14: "#4f7a4a", 15: "#3f7d3a", 7: "#c9a36a", 8: "#a98a5a", 9: None, 10: "#d8cf8a", 1: "#fff4c8", 2: "#8a8478", 3: "#5b6b2f"}


def load(path):
    d = np.load(path)
    if "cell_m" in d:                                   # a real place
        h = d["h"].astype(float)
        sea = d["sea"]
        code = np.where(d["reef"] & sea, 5, 0).astype(np.uint8)
        # the source has no lagoon depths (ETOPO1-class there): sea drawn at one middle depth, the mapped reef at -1 m
        h = np.where(sea, np.where(code == 5, -1.0, -25.0), h)
        return h, sea, code, float(d["cell_m"]), None
    h = d["h"].astype(float)
    sea = d["ocean"].astype(bool)
    code = d["shore8"] if "shore8" in d else np.zeros(h.shape, np.uint8)
    return h, sea, code, float(d["dx"]), (float(d["x0"]), float(d["z0"]))


def render(h, sea, code, dx, depth_max=60.0, top=None):
    """top: the height at the top of the land colour ramp; give one value to put several panels on one ramp."""
    if top is None:
        top = max(400.0, float(np.percentile(h[~sea], 99.9)) if (~sea).any() else 400.0)
    land_img = maps.relief(np.where(sea, -1.0, h), sea, dx, top=top)
    land_img = np.asarray(land_img, float)
    if land_img.max() > 1.5:
        land_img /= 255
    dep = np.clip(-h / depth_max, 0, 1)
    sea_img = DEPTH(dep)[..., :3]
    # light from the north-west on the sea floor too, so fronts, grooves and patch reefs read
    gy, gx = np.gradient(np.where(sea, h, 0.0), dx)
    shade = np.clip(1 + 0.9 * (-gx - gy) / np.sqrt(2) * 0.6, 0.55, 1.35)
    sea_img = np.clip(sea_img * shade[..., None], 0, 1)
    img = np.where(sea[..., None], sea_img, land_img[..., :3])
    for k, col in CODE_COL.items():
        if col is None:
            continue
        m = code == k
        if k in (1, 2, 3):
            m &= ~sea
        rgb = np.array(matplotlib.colors.to_rgb(col))
        a = 0.55 if k in (5, 7, 8) else (0.3 if k in (12, 14) else 0.8)
        img[m] = (1 - a) * img[m] + a * rgb
    return img


def cmd_map(argv):
    out, title = argv[0], argv[1]
    box = None
    if "--box" in argv:
        i = argv.index("--box")
        box = tuple(float(v) * 1000 for v in argv[i + 1].split(","))
        argv = argv[:i] + argv[i + 2:]
    span = None
    if "--span" in argv:
        i = argv.index("--span")
        span = float(argv[i + 1])
        argv = argv[:i] + argv[i + 2:]
    files = [f for f in argv[2:] if f != "--passes"]
    fig, ax = plt.subplots(1, len(files), figsize=(7.2 * len(files), 7.6), dpi=110, squeeze=False)
    for a, f in zip(ax[0], files):
        path, _, label = f.partition(":")
        h, sea, code, dx, org = load(path)
        if box and org:
            c0, c1 = int((box[0] - org[0]) / dx), int((box[1] - org[0]) / dx)
            r0, r1 = int((box[2] - org[1]) / dx), int((box[3] - org[1]) / dx)
            h, sea, code = h[r0:r1, c0:c1], sea[r0:r1, c0:c1], code[r0:r1, c0:c1]
        img = render(h, sea, code, dx)
        ny, nx = h.shape
        a.imshow(img, extent=(0, nx * dx / 1000, ny * dx / 1000, 0), interpolation="lanczos")
        a.set_title(f"{label or path.split('/')[-1]}  ({nx * dx / 1000:.0f} x {ny * dx / 1000:.0f} km)", fontsize=10)
        a.set_xlabel("km")
        pj = Path(path).with_suffix(".json")
        if org and pj.exists() and "--passes" in sys.argv:          # mark the passes: arrows with width and depth
            import json
            ox_, oy_ = (box[0], box[2]) if box else org
            for p_ in json.load(open(pj)).get("passes", []):
                px, py = p_["x_km"] - ox_ / 1000, p_["y_km"] - oy_ / 1000
                if 0 <= px <= nx * dx / 1000 and 0 <= py <= ny * dx / 1000:
                    a.annotate(f"{p_['width_m']} m, {p_['depth_m']:.0f} m deep", xy=(px, py), xytext=(px - 1.2, py - 0.8),
                               fontsize=7, color="white", arrowprops=dict(arrowstyle="->", color="white", lw=0.8))
        if span:                                            # every panel at the same scale
            cx, cy = nx * dx / 2000, ny * dx / 2000
            a.set_xlim(cx - span / 2, cx + span / 2)
            a.set_ylim(cy + span / 2, cy - span / 2)
            a.set_facecolor("#0b2a55")
    fig.suptitle(f"PROPOSAL - {title}. Sea: depth 0 to 60 m on one scale. Reef flat buff, patch reefs and front brown, "
                 f"beaches cream, boulder shores grey, mangrove olive, seagrass dark green; motu green with khaki sand edges", fontsize=10)
    fig.tight_layout()
    fig.savefig(out, pil_kwargs=dict(quality=82, optimize=True))
    print(out)


def cmd_section(argv):
    out, path, line = argv[0], argv[1], [float(v) * 1000 for v in argv[2].split(",")]
    fig, a = plt.subplots(figsize=(12, 4.2), dpi=110)
    for f in [path] + argv[3:]:
        p, _, label = f.partition(":")
        h, sea, code, dx, org = load(p)
        n = int(np.hypot(line[2] - line[0], line[3] - line[1]) / dx)
        xs = np.linspace(line[0], line[2], n)
        ys = np.linspace(line[1], line[3], n)
        c = ((xs - org[0]) / dx).astype(int)
        r = ((ys - org[1]) / dx).astype(int)
        a.plot(np.arange(n) * dx / 1000, h[r, c], lw=1.1, label=label or p.split("/")[-1])
    a.axhline(0, color="#4aa3df", lw=0.8)
    a.axhline(-112, color="#888", lw=0.8, ls="--")
    a.text(0, -108, "generated sea floor (about y -50)", fontsize=8, color="#666")
    a.set_ylabel("m (0 = sea level, top water block y 62)")
    a.set_xlabel("km along the line")
    a.legend(fontsize=8)
    a.set_title("PROPOSAL - cross-section at true height", fontsize=10)
    fig.tight_layout()
    fig.savefig(out, pil_kwargs=dict(quality=82, optimize=True))
    print(out)


if __name__ == "__main__":
    {"map": cmd_map, "section": cmd_section}[sys.argv[1]](sys.argv[2:])
