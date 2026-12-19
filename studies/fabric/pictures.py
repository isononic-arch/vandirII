"""Pictures of the rock fabric (PROPOSAL). Same colours and light (sim/maps.relief) for ours and the real walls.

    python3 -m studies.fabric.pictures sheet FAB.npz OUT.jpg [cx,cy,km ...]       64 m, 8 m before, 8 m with fabric, close-ups
    python3 -m studies.fabric.pictures closeup OUT.jpg FAB.npz:cx,cy name[:fr,fc] ...   2 km of ours (before, after) beside real walls
    python3 -m studies.fabric.pictures oblique FAB.npz OUT.jpg x0,x1,y0,y1 [bearing] [title]
"""

from __future__ import annotations

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from sim import maps

LAKE = np.array([0.38, 0.58, 0.78])
TOP = 1700.0
STAMP = "PROPOSAL"


def paint(h, sea, lake, dx, top=TOP):
    img = maps.relief(h, sea, dx, top=top)
    if lake is not None:
        img[lake & ~sea] = LAKE
    return img


def crop(d, cx, cy, km):
    dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    n = int(km * 1000 / dx)
    c = int(np.clip(int((cx * 1000 - x0) / dx) - n // 2, 0, d["h"].shape[1] - n))
    r = int(np.clip(int((cy * 1000 - z0) / dx) - n // 2, 0, d["h"].shape[0] - n))
    return np.s_[r: r + n, c: c + n]


def _lake(d):
    return d["lake"] if "lake" in d else None


def _save(fig, out):
    fig.text(0.995, 0.005, STAMP, ha="right", va="bottom", fontsize=14, color="#b00020", weight="bold")
    fig.savefig(out, pil_kwargs=dict(quality=82, optimize=True))
    plt.close(fig)
    print(out)


def sheet(path, out, views=()):
    d = np.load(path)
    dx = float(d["dx"])
    sea, lake = d["ocean"], _lake(d)
    step = max(1, d["h"].shape[0] // 700)
    cols = [("64 m whole map", d["h64"] if "h64" in d else d["h_before_fabric"]), ("8 m before fabric", d["h_before_fabric"]),
            ("8 m with rock fabric", d["h"])]
    nv = len(views)
    fig, ax = plt.subplots(1 + nv, 3, figsize=(18, 6 * (1 + nv)), dpi=80)
    ax = np.atleast_2d(ax)
    for j, (t, h) in enumerate(cols):
        ax[0, j].imshow(paint(h[::step, ::step], sea[::step, ::step], None if lake is None else lake[::step, ::step], dx * step))
        ax[0, j].set_title(t)
    for i, v in enumerate(views):
        cx, cy, km = (float(s) for s in v.split(","))
        sl = crop(d, cx, cy, km)
        for j, (t, h) in enumerate(cols):
            ax[1 + i, j].imshow(paint(h[sl], sea[sl], None if lake is None else lake[sl], dx))
            ax[1 + i, j].set_title(f"{t}: {km:g} km at ({cx:g}, {cy:g})")
    for a in ax.ravel():
        a.axis("off")
    fig.tight_layout()
    _save(fig, out)


def closeup(out, specs, km=2.0):
    from studies.fabric.real import load
    from studies.fabric.places import PLACES
    notes = {p["name"]: p for p in PLACES}
    tiles = []
    for s in specs:
        name, _, at = s.partition(":")
        if name.endswith(".npz"):
            d = np.load(name)
            cx, cy = (float(v) for v in at.split(","))
            sl = crop(d, cx, cy, km)
            lk = _lake(d)
            for key, t in (("h_before_fabric", "ours before"), ("h", "ours with fabric")):
                tiles.append((f"{t} ({cx:g}, {cy:g})", paint(d[key][sl], d["ocean"][sl], None if lk is None else lk[sl], float(d["dx"]))))
        else:
            h, sea = load(name)
            n = int(km * 1000 / 8)
            fr, fc = (float(v) for v in at.split(",")) if at else (0.5, 0.5)
            r0 = int(np.clip(fr * h.shape[0] - n / 2, 0, h.shape[0] - n))
            c0 = int(np.clip(fc * h.shape[1] - n / 2, 0, h.shape[1] - n))
            p = notes.get(name, {})
            src = {"kv": "Kartverket 1 m", "usgs": "USGS 3DEP 1 m", "tz": "terrarium"}.get(p.get("src"), "")
            tiles.append((f"{name} ({src}, at 8 m)", paint(h[r0:r0 + n, c0:c0 + n], sea[r0:r0 + n, c0:c0 + n], None, 8.0)))
    nc = min(4, len(tiles))
    nr = int(np.ceil(len(tiles) / nc))
    fig, ax = plt.subplots(nr, nc, figsize=(4.6 * nc, 4.8 * nr), dpi=80)
    ax = np.atleast_1d(ax).ravel()
    for a in ax:
        a.axis("off")
    for a, (t, img) in zip(ax, tiles):
        a.imshow(img)
        a.set_title(t, fontsize=10)
    fig.suptitle(f"{km:g} km squares, same colours and light, north up", fontsize=12)
    fig.tight_layout()
    _save(fig, out)


def oblique(path, out, box, bearing=215.0, title="", px=8.0):
    from studies.planet.oblique import oblique as obl
    d = np.load(path)
    dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    x0k, x1k, y0k, y1k = box
    sl = np.s_[int((y0k * 1000 - z0) / dx): int((y1k * 1000 - z0) / dx), int((x0k * 1000 - x0) / dx): int((x1k * 1000 - x0) / dx)]
    ims = []
    lk = _lake(d)
    for key in ("h_before_fabric", "h"):
        h = d[key][sl].astype(np.float64)
        sea = d["ocean"][sl]
        lake = None if lk is None else lk[sl]
        rgb = paint(h, sea, lake, dx)
        top = np.where(sea, 0.0, h)
        if lake is not None and "surf" in d:
            top = np.where(lake, d["surf"][sl], top)
        ims.append(obl(np.where(sea, np.maximum(h, -150.0), h), top, rgb, dx, from_deg=bearing, pitch_deg=28.0)[0])
    fig, ax = plt.subplots(2, 1, figsize=(14, 14), dpi=80)
    for a, im, t in zip(ax, ims, ("8 m before fabric", "8 m with rock fabric")):
        a.imshow(np.asarray(im))
        a.set_title(f"{title} {t}, from {bearing:g} deg, true height", fontsize=12)
        a.axis("off")
    fig.tight_layout()
    _save(fig, out)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "sheet":
        sheet(a[1], a[2], a[3:])
    elif a[0] == "closeup":
        closeup(a[1], a[2:])
    elif a[0] == "oblique":
        oblique(a[1], a[2], [float(v) for v in a[3].split(",")], float(a[4]) if len(a) > 4 else 215.0, a[5] if len(a) > 5 else "")
