"""Pictures of the soil stage: surface materials, soil depth, land capability, per land, and cross-sections.

Run after `python3 -m sim.soil`:   python3 -m studies.soil.maps
Writes JPGs to out/soil/. PROPOSAL pictures, 18 December 2026.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import yaml
from matplotlib.colors import to_rgb
from scipy import ndimage as ndi

from sim import maps
from sim.soil import CONFIG, OUT, PLANET

L0 = Path(__file__).resolve().parents[2] / "out" / "planet" / "L0_64.npz"
CAP_COLOURS = ["#6fa8dc", "#11702a", "#4caf50", "#b8d96b", "#efe08a", "#d9a066", "#2f5d3a", "#6f8fa8", "#a3a3a3"]
SECTIONS = {   # ridge to valley to coast, world km (x east, y south). PROPOSAL lines.
    "north": ("North: from the fjell plateau west to the fjord coast", (-56.0, -60.0), (-84.0, -64.0)),
    "west": ("West: from the inland hills over the range to New Vanton's harbour coast", (-60.0, -22.0), (-80.5, -29.0)),
    "southwest": ("South-west: from the summit to the dry south-east coast", (-69.5, 17.2), (-54.0, 36.0)),
}
LANDS = ["north", "west", "east", "southwest", "south"]


def _load():
    s = np.load(OUT / "soil_64.npz")
    d = np.load(L0)
    cfg = yaml.safe_load(CONFIG.read_text())
    return s, d, cfg


def surface_rgb(shares, colours, h, ocean, dx, water=None):
    rgb = np.zeros(h.shape + (3,), np.float32)
    for k in range(shares.shape[0]):
        rgb += (shares[k].astype(np.float32) / 250.0)[..., None] * np.array(colours[k], np.float32)
    if water is not None:                                               # lakes and river channels drawn as water
        rgb[water] = 0.5 * rgb[water] + 0.5 * np.array(to_rgb("#3f78b5"), np.float32)
    return _finish(rgb, h, ocean, dx)


def _finish(rgb, h, ocean, dx, light=0.55):
    s = maps.shade(h, dx, maps._exag(dx))[..., None]
    rgb = np.clip(rgb * (1 - light + light * 1.6 * s), 0, 1)
    rgb[ocean] = maps._sea_rgb(h, dx)[ocean]
    return maps._coast(rgb, ocean)


def depth_rgb(soil, h, ocean, dx):
    import matplotlib
    v = np.clip((np.log10(np.maximum(soil, 0.01)) + 2) / (np.log10(5.0) + 2), 0, 1)     # 0.01 m to 5 m
    rgb = matplotlib.colormaps["YlOrBr"](v)[..., :3].astype(np.float32)
    rgb[soil < 0.05] = to_rgb("#8c8c96")
    return _finish(rgb, h, ocean, dx, 0.4)


def cap_rgb(cap, h, ocean, dx):
    pal = np.array([to_rgb(c) for c in CAP_COLOURS], np.float32)
    return _finish(pal[cap], h, ocean, dx, 0.35)


def save_legend(img, path, title, note, items, km_per_px, cols=1):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    hpx, wpx = img.shape[:2]
    fw = 15.0
    aw = 0.74 if cols == 1 else 0.68
    fh = fw * aw * hpx / wpx + 1.1
    fig = plt.figure(figsize=(fw, fh), dpi=max(72, min(170, int(wpx / (fw * aw)) + 1)), facecolor="#f6f2e8")
    ax = fig.add_axes([0.02, 0.15 / fh, aw, fw * aw * hpx / wpx / fh])
    ax.imshow(img, interpolation="lanczos")
    ax.set_xticks([]), ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    nice = [1, 2, 5, 10, 20, 25, 50]
    bar = max(n for n in nice if n / km_per_px < wpx * 0.2)
    x1 = wpx * 0.97
    ax.plot([x1 - bar / km_per_px, x1], [hpx * 0.965] * 2, color="white", lw=3.5, solid_capstyle="butt")
    ax.text(x1 - bar / km_per_px / 2, hpx * 0.955, f"{bar} km", color="white", ha="center", va="bottom", fontsize=11, weight="bold")
    fig.text(0.02, 1 - 0.15 / fh, title, fontsize=16, weight="bold", va="top")
    fig.text(0.02, 1 - 0.5 / fh, note, fontsize=9.5, va="top", color="#333")
    lax = fig.add_axes([aw + 0.03, 0.15 / fh, 0.97 - aw - 0.03, fw * aw * hpx / wpx / fh])
    lax.axis("off")
    lax.legend(handles=[Patch(color=c, label=l) for l, c in items], loc="upper left", fontsize=9.5, frameon=False, ncol=cols)
    fig.savefig(path, facecolor=fig.get_facecolor())
    plt.close(fig)


def _crop(land_mask, pad_cells):
    r, c = np.nonzero(land_mask)
    return (slice(max(0, r.min() - pad_cells), r.max() + pad_cells), slice(max(0, c.min() - pad_cells), c.max() + pad_cells))


def section(s, d, cfg, key, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    title, (xa, ya), (xb, yb) = SECTIONS[key]
    dx = int(s["dx"])
    x0, z0 = int(s["x0"]), int(s["z0"])
    n = int(np.hypot(xb - xa, yb - ya) * 1000 / dx * 2)
    xs, ys = np.linspace(xa, xb, n), np.linspace(ya, yb, n)
    rr, cc = (ys * 1000 - z0) / dx - 0.5, (xs * 1000 - x0) / dx - 0.5
    at = lambda a, o=1: ndi.map_coordinates(a.astype(np.float32), [rr, cc], order=o, mode="nearest")
    h = at(d["h"])
    dist = np.hypot(xs - xa, ys - ya)
    names = [str(v) for v in s["class_names"]]
    cols = [k["colour"] for k in cfg["classes"]]
    sh = np.stack([at(s["shares"][k]) / 250.0 for k in range(len(names))])
    sh /= np.maximum(sh.sum(0), 1e-6)
    sea = at(d["ocean"], 0) > 0.5
    rego, soil = at(s["regolith_m"]), at(s["soil_m"])
    units = at(d["units"], 0).astype(int)
    pc = yaml.safe_load(PLANET.read_text())
    ucol = [to_rgb(v["colour"]) for v in pc["rock"]["units"].values()]
    uname = list(pc["rock"]["units"])
    ex = 10.0                                                           # regolith drawn 10 times thicker so it shows (clipped at 40 m)

    fig, (a1, a2) = plt.subplots(2, 1, figsize=(15, 8.5), gridspec_kw=dict(height_ratios=[2.2, 1]), sharex=True, facecolor="#f6f2e8")
    top = np.where(sea, np.minimum(h, 0), h)
    base = np.where(sea, top, top - np.minimum(rego, 40.0) * ex)
    floor = min(top.min(), base.min()) - 80
    for i in range(n - 1):
        a1.fill_between(dist[i:i + 2], floor, base[i:i + 2], color=ucol[units[i]], lw=0)
    dom = np.argmax(sh, 0)
    for i in range(n - 1):
        if not sea[i]:
            a1.fill_between(dist[i:i + 2], base[i:i + 2], top[i:i + 2], color=cols[dom[i]], lw=0)
    a1.fill_between(dist, top, 0, where=sea, color="#7fa7c9", lw=0)
    a1.plot(dist, top, color="k", lw=0.8)
    a1.set_ylabel("height m (regolith drawn x10)")
    a1.set_title(title + "  (PROPOSAL)", loc="left", fontsize=13, weight="bold")
    seen = [u for u in dict.fromkeys(units[~sea])]
    for j, u in enumerate(seen[:8]):
        a1.text(0.995, 0.95 - 0.07 * j, uname[u], color=ucol[u], transform=a1.transAxes, ha="right", fontsize=9, weight="bold")
    bottom = np.zeros(n)
    for k in range(len(names)):
        v = np.where(sea, 0, sh[k])
        if v.max() < 0.03:
            continue
        a2.fill_between(dist, bottom, bottom + v, color=cols[k], lw=0, label=names[k].replace("_", " "))
        bottom += v
    a2.set_ylim(0, 1)
    a2.set_ylabel("share of the surface")
    a2.set_xlabel("km along the line")
    a2.legend(fontsize=8, ncol=6, loc="upper center", bbox_to_anchor=(0.5, -0.28), frameon=False)
    a22 = a2.twinx()
    a22.plot(dist, np.where(sea, np.nan, soil), color="k", lw=1.0)
    a22.set_ylabel("soil depth m (line)")
    fig.tight_layout()
    fig.savefig(path, facecolor=fig.get_facecolor())
    plt.close(fig)


def main():
    s, d, cfg = _load()
    OUT.mkdir(parents=True, exist_ok=True)
    dx = int(s["dx"])
    h, oc = d["h"], d["ocean"]
    cols = [to_rgb(k["colour"]) for k in cfg["classes"]]
    names = [str(v) for v in s["class_names"]]
    items = [(n.replace("_", " "), c) for n, c in zip(names, cols)]
    capn = [str(v).replace("_", " ") for v in s["capability_names"]]
    capi = list(zip(capn, CAP_COLOURS))
    depth_items = [(f"{v} m", c) for v, c in zip(["under 0.05 (rock)", "0.1", "0.3", "1", "3"],
                                                  ["#8c8c96"] + [tuple(__import__("matplotlib").colormaps["YlOrBr"]((np.log10(v) + 2) / (np.log10(5) + 2))[:3]) for v in (0.1, 0.3, 1, 3)])]
    note = "PROPOSAL. Soil stage on the whole-map draft at 64 m. Colours mix by each material's share in the pixel."
    water = s["capability"] == 0
    kinds = {"surface": (lambda sl: surface_rgb(s["shares"][(slice(None),) + sl], cols, h[sl], oc[sl], dx, water[sl] & ~oc[sl]), items, "surface materials"),
             "depth": (lambda sl: depth_rgb(s["soil_m"][sl], h[sl], oc[sl], dx), depth_items, "soil depth"),
             "capability": (lambda sl: cap_rgb(s["capability"][sl], h[sl], oc[sl], dx), capi, "land capability")}
    for k, (fn, it, label) in kinds.items():
        img = fn((slice(None), slice(None)))[::2, ::2]
        save_legend(img, OUT / f"world_soil_{k}.jpg", f"Vandir II: {label}, whole map", note, it, 2 * dx / 1000)
    lands = [str(v) for v in d["lands"]]
    lid = s["land_id"]
    for ln in LANDS:
        sl = _crop((lid == lands.index(ln)) & ~oc, int(3000 / dx))
        for k, (fn, it, label) in kinds.items():
            save_legend(fn(sl), OUT / f"{ln}_soil_{k}.jpg", f"{ln.capitalize()}: {label}", note, it, dx / 1000)
    for key in SECTIONS:
        section(s, d, cfg, key, OUT / f"section_{key}.jpg")
    print("pictures in", OUT)


if __name__ == "__main__":
    main()
