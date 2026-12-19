"""Pictures of the ice forms (PROPOSAL, iteration 6).

    python3 -m studies.iceforms.pictures sheet L1.npz OUT.jpg [cx,cy,km ...]    64 m beside 8 m, the forms map, close-ups
    python3 -m studies.iceforms.pictures oblique L1.npz OUT.jpg x0,x1,y0,y1 [bearing] [title]
    python3 -m studies.iceforms.pictures real OUT.jpg L1.npz:cx,cy name:cx,cy ...   ours beside real places, same scale and light

Colours and light are the project's (sim/maps.relief), the same for the 64 m start, the 8 m result and the real places.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage as ndi

from sim import maps

ROOT = Path(__file__).resolve().parents[2]
LAKE = np.array([0.38, 0.58, 0.78])
TOP = 1700.0


def paint(h, sea, lake, dx, top=TOP, surf=None):
    img = maps.relief(np.where(lake, surf if surf is not None else h, h), sea, dx, top=top)
    img[lake & ~sea] = LAKE
    return img


def crop(d, cx, cy, km):
    dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    n = int(km * 1000 / dx)
    c = int((cx * 1000 - x0) / dx) - n // 2
    r = int((cy * 1000 - z0) / dx) - n // 2
    c = int(np.clip(c, 0, d["h"].shape[1] - n))
    r = int(np.clip(r, 0, d["h"].shape[0] - n))
    return np.s_[r: r + n, c: c + n]


def forms_img(d):
    """The forms on a pale hillshade: cirque floors, hanging-valley steps, scoured plateau, moraines, sills, kettles."""
    dx = float(d["dx"])
    sea = d["ocean"]
    base = maps.shade(np.where(sea, 0, d["h"]), dx, 1.0)
    img = np.dstack([0.75 + 0.25 * base] * 3)
    img[sea] = [0.82, 0.88, 0.94]
    def tint(m, col, a=0.75):
        img[m] = img[m] * (1 - a) + np.array(col) * a
    if "scour" in d.files:
        tint(d["scour"] > 0.4, [0.55, 0.45, 0.70], 0.35)
    if "moraine" in d.files:
        tint(d["moraine"] > 2, [0.80, 0.55, 0.20])
    if "trough_fill" in d.files:
        tint(d["trough_fill"] > 1, [0.95, 0.85, 0.35])
    if "hanging_dz" in d.files:
        tint(np.abs(d["hanging_dz"]) > 5, [0.85, 0.25, 0.20])
    if "cirque_floor" in d.files:
        tint(d["cirque_floor"] > 0.5, [0.15, 0.55, 0.25], 0.85)
    if "sill" in d.files:
        tint(d["sill"] > 0.5, [0.10, 0.20, 0.55], 0.9)
    if "kettle" in d.files:
        tint(d["kettle"] > 0.5, [0.1, 0.1, 0.1], 0.9)
    tint(d["lake"] & ~sea, LAKE, 0.9)
    return img


def sheet(path, out, views=()):
    d = np.load(path)
    dx = float(d["dx"])
    sea, lake = d["ocean"], d["lake"]
    lake64 = d["lake64"] if "lake64" in d.files else ~sea & (d["surf64"] - d["h64"] > 1.0)
    panels = [("64 m whole map (start)", paint(d["h64"], sea, lake64, dx, surf=d["surf64"])),
              ("8 m with ice forms (PROPOSAL)", paint(d["h"], sea, lake, dx, surf=d["surf"])),
              ("forms: cirque floors green, steps red, trough floors yellow,\nmoraine orange, scour violet, sills navy, lakes blue", forms_img(d))]
    rows = [panels]
    for v in views:
        cx, cy, km = (float(x) for x in v.split(","))
        sl = crop(d, cx, cy, km)
        rows.append([(f"64 m, {km:g} km at ({cx:g}, {cy:g})", paint(d["h64"][sl], sea[sl], lake64[sl], dx, surf=d["surf64"][sl])),
                     (f"8 m, {km:g} km", paint(d["h"][sl], sea[sl], lake[sl], dx, surf=d["surf"][sl])),
                     ("forms", _forms_crop(d, sl))])
    fig, ax = plt.subplots(len(rows), 3, figsize=(21, 7.2 * len(rows)), dpi=100, squeeze=False)
    for r, row in enumerate(rows):
        for c, (title, img) in enumerate(row):
            ax[r, c].imshow(img, interpolation="lanczos")
            ax[r, c].set_title(title, fontsize=11)
            ax[r, c].set_xticks([])
            ax[r, c].set_yticks([])
    fig.tight_layout()
    fig.savefig(out, pil_kwargs=dict(quality=88))
    print(out)


class _Crop(dict):
    @property
    def files(self):
        return list(self.keys())


def _forms_crop(d, sl):
    c = _Crop({k: (d[k][sl] if np.ndim(d[k]) == 2 else d[k]) for k in d.files})
    return forms_img(c)


def oblique(path, out, box, bearing=215.0, title="", px=8.0):
    from studies.planet.oblique import oblique as obl
    d = np.load(path)
    dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    x0k, x1k, y0k, y1k = box
    sl = np.s_[int((y0k * 1000 - z0) / dx): int((y1k * 1000 - z0) / dx), int((x0k * 1000 - x0) / dx): int((x1k * 1000 - x0) / dx)]
    ims = []
    for key, surf, lk in (("h64", "surf64", None), ("h", "surf", "lake")):
        h = d[key][sl].astype(np.float64)
        sea = d["ocean"][sl]
        lake = d[lk][sl] if lk else d["lake64"][sl]
        ws = np.where(lake, d[surf][sl], h)
        rgb = paint(h, sea, lake, dx, surf=d[surf][sl])
        top = np.where(sea, 0.0, ws)
        ims.append(obl(np.where(sea, np.maximum(h, -150.0), h), top, rgb, dx, from_deg=bearing, pitch_deg=28.0)[0])
    fig, ax = plt.subplots(2, 1, figsize=(16, 16), dpi=100)
    for a, im, t in zip(ax, ims, ("64 m whole map", "8 m with ice forms (PROPOSAL)")):
        a.imshow(np.asarray(im))
        a.set_title(f"{title} {t}, from {bearing:g} deg, true height", fontsize=12)
        a.axis("off")
    fig.tight_layout()
    fig.savefig(out, pil_kwargs=dict(quality=88))
    print(out)


def real(out, specs, km=6.0):
    """Ours and real places, each `km` across, same colours and light."""
    from studies.iceforms.measure import flat_lakes
    from studies.iceforms.real import load
    tiles = []
    for s in specs:
        name, _, at = s.partition(":")
        if name.endswith(".npz"):
            d = np.load(name)
            cx, cy = (float(v) for v in at.split(","))
            sl = crop(d, cx, cy, km)
            tiles.append((f"ours ({cx:g}, {cy:g})", paint(d["h"][sl], d["ocean"][sl], d["lake"][sl], float(d["dx"]), surf=d["surf"][sl])))
        else:
            h, sea = load(name)
            n = int(km * 1000 / 8)
            if at:
                fr, fc = (float(v) for v in at.split(","))
            else:
                fr, fc = 0.5, 0.5
            r0 = int(np.clip(fr * h.shape[0] - n / 2, 0, h.shape[0] - n))
            c0 = int(np.clip(fc * h.shape[1] - n / 2, 0, h.shape[1] - n))
            sl = np.s_[r0: r0 + n, c0: c0 + n]
            hh, ss = h[sl], sea[sl]
            lk = flat_lakes(hh, ss)
            tiles.append((name, paint(hh, ss, lk, 8.0)))
    n = len(tiles)
    cols = min(n, 4)
    rows = (n + cols - 1) // cols
    fig, ax = plt.subplots(rows, cols, figsize=(5.5 * cols, 5.8 * rows), dpi=100, squeeze=False)
    for a in ax.ravel():
        a.axis("off")
    for a, (t, img) in zip(ax.ravel(), tiles):
        a.imshow(img, interpolation="lanczos")
        a.set_title(f"{t}, {km:g} km", fontsize=11)
    fig.tight_layout()
    fig.savefig(out, pil_kwargs=dict(quality=88))
    print(out)


def snow(path, out, tags=("", "_cool3")):
    """Today's snow and ice: glaciers white, perennial snow pale blue, snow lying into August grey-blue, over the ground."""
    d = np.load(path)
    dx = float(d["dx"])
    sea, lake = d["ocean"], d["lake"]
    fig, ax = plt.subplots(1, len(tags), figsize=(10 * len(tags), 10), dpi=100, squeeze=False)
    for a, tg in zip(ax[0], tags):
        s = np.load(str(path).replace(".npz", f"_snow{tg}.npz"))
        img = paint(d["h"], sea, lake, dx, surf=d["surf"])
        for m, col, al in ((s["late"], [0.75, 0.82, 0.9], 0.6), (s["perennial"], [0.85, 0.93, 1.0], 0.85), (s["glacier"], [1, 1, 1], 0.92)):
            img[m] = img[m] * (1 - al) + np.array(col) * al
        cs = a.contour(np.where(sea, np.nan, s["ela0"]), levels=[1200, 1500, 1800, 2100], colors="k", linewidths=0.6)
        a.clabel(cs, fmt="%d m", fontsize=8)
        a.imshow(img, interpolation="lanczos")
        a.set_title(f"today's snow and ice{(' (what if ' + tg[5:] + ' C colder)') if tg else ''}: glacier white, perennial snow pale,"
                    " late snow grey-blue;\ncontours: the regional snowline height over each place", fontsize=11)
        a.set_xticks([])
        a.set_yticks([])
    fig.tight_layout()
    fig.savefig(out, pil_kwargs=dict(quality=88))
    print(out)


def overview(path, out, step=2):
    """All of North: the 64 m start beside the 8 m result, and today's snow beside the what-if, at 8 x step m a pixel."""
    d = np.load(path)
    dx = float(d["dx"]) * step
    g = lambda k: d[k][::step, ::step]
    sea, lake, lake64 = g("ocean"), g("lake"), g("lake64")
    panels = [("64 m whole map (start)", paint(g("h64"), sea, lake64, dx)), ("8 m with ice forms (PROPOSAL)", paint(g("h"), sea, lake, dx, surf=g("surf")))]
    for tg, t in (("", "today's snow and ice, the map's climate"), ("_cool4", "what if 4 C colder")):
        f = Path(str(path).replace(".npz", f"_snow{tg}.npz"))
        if not f.exists():
            continue
        s = np.load(f)
        img = paint(g("h"), sea, lake, dx, surf=g("surf"))
        for m, col, al in ((s["late"][::step, ::step], [0.75, 0.82, 0.9], 0.7), (s["perennial"][::step, ::step], [0.85, 0.93, 1.0], 0.9),
                           (s["glacier"][::step, ::step], [1, 1, 1], 0.95)):
            img[m] = img[m] * (1 - al) + np.array(col) * al
        panels.append((t + ": glacier white, perennial snow pale, late snow grey-blue", img))
    fig, ax = plt.subplots(2, 2, figsize=(20, 20), dpi=100)
    for a in ax.ravel()[len(panels):]:
        a.axis("off")
    for a, (t, img) in zip(ax.ravel(), panels):
        a.imshow(img, interpolation="lanczos", extent=(float(d["x0"]) / 1e3, float(d["x0"]) / 1e3 + img.shape[1] * dx / 1e3,
                                                         float(d["z0"]) / 1e3 + img.shape[0] * dx / 1e3, float(d["z0"]) / 1e3))
        a.set_title(t, fontsize=12)
        a.set_xlabel("world km east")
        a.set_ylabel("world km south")
    fig.tight_layout()
    fig.savefig(out, pil_kwargs=dict(quality=88))
    print(out)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "sheet":
        sheet(a[1], a[2], a[3:])
    elif a[0] == "oblique":
        oblique(a[1], a[2], tuple(float(v) for v in a[3].split(",")), float(a[4]) if len(a) > 4 else 215.0, a[5] if len(a) > 5 else "")
    elif a[0] == "overview":
        overview(a[1], a[2])
    elif a[0] == "snow":
        snow(a[1], a[2], tuple(a[3:]) or ("", "_cool3"))
    elif a[0] == "real":
        real(a[1], a[2:])
