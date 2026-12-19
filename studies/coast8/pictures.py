"""Pictures of the 8 m coast pass (PROPOSAL). Every picture carries the word PROPOSAL.

    python3 -m studies.coast8.pictures TILE_coast.npz OUTDIR [x0,x1,y0,y1 ...]   # world km windows; default: whole tile

Writes for each window: the shore classes over the ground (after), the ground before and after side by side, and the
wave exposure. JPG under 400 KB.
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LightSource, ListedColormap

from sim import coast as CO


def shade(h, dx):
    ls = LightSource(azdeg=315, altdeg=40)
    return ls.hillshade(np.asarray(h, np.float64), vert_exag=2.0, dx=dx, dy=dx)


def land_rgb(h, ocean, dx, flat_sea=False):
    """Land by height with hillshade, sea by depth (or one colour: the real lidar holds no sea floor)."""
    hs = shade(np.where(ocean, 0, h) if flat_sea else h, dx)
    land = plt.get_cmap("gist_earth")(np.clip(0.35 + np.asarray(h) / 900.0, 0.35, 1.0))[..., :3]
    sea = plt.get_cmap("Blues_r")(np.clip(0.2 + (-np.asarray(h)) / 60.0, 0, 0.75))[..., :3]
    if flat_sea:
        sea = np.broadcast_to(np.array([0.33, 0.55, 0.78]), sea.shape)
    rgb = np.where(ocean[..., None], sea, land * (0.45 + 0.55 * hs[..., None]))
    return rgb


def window(d, box_km):
    dx = float(d["dx"])
    x0, z0 = float(d["x0"]), float(d["z0"])
    ny, nx = d["h"].shape
    if box_km is None:
        return slice(0, ny), slice(0, nx), (x0 / 1000, (x0 + nx * dx) / 1000, (z0 + ny * dx) / 1000, z0 / 1000)
    a, b, c, e = box_km
    cs = slice(max(int((a * 1000 - x0) / dx), 0), min(int((b * 1000 - x0) / dx), nx))
    rs = slice(max(int((c * 1000 - z0) / dx), 0), min(int((e * 1000 - z0) / dx), ny))
    return rs, cs, (a, b, e, c)


def save(fig, path):
    fig.savefig(path, dpi=110, pil_kwargs=dict(quality=82, optimize=True))
    plt.close(fig)
    if path.stat().st_size > 400_000:
        from PIL import Image
        im = Image.open(path)
        q = 70
        while path.stat().st_size > 400_000 and q > 30:
            im.save(path, quality=q, optimize=True)
            q -= 8


def make(path, outdir, boxes):
    d = np.load(path, allow_pickle=True)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    dx = float(d["dx"])
    names = list(CO.CLASSES)
    cmap = ListedColormap([CO.COLOURS[n] for n in names])
    for bi, box in enumerate(boxes or [None]):
        rs, cs, ext = window(d, box)
        h1, o1 = d["h"][rs, cs], d["ocean"][rs, cs]
        h0, o0 = d["h_before_coast"][rs, cs], d["ocean_before_coast"][rs, cs]
        tag = "tile" if box is None else f"{box[0]:g}_{box[2]:g}"
        # before and after
        fig, ax = plt.subplots(1, 2, figsize=(15, 7.6))
        for a, hh, oo, t in ((ax[0], h0, o0, "8 m ground before the coast pass"), (ax[1], h1, o1, "after (PROPOSAL)")):
            a.imshow(land_rgb(hh, oo, dx), extent=ext, interpolation="nearest")
            a.set_title(t)
            a.set_xlabel("km east")
        ax[0].set_ylabel("km south")
        fig.suptitle(f"PROPOSAL: West's coast at 8 m, before and after ({Path(path).name})")
        fig.tight_layout()
        save(fig, outdir / f"before_after_{tag}.jpg")
        # classes
        cls = d["coast_class"][rs, cs].astype(float)
        cls[cls == 255] = np.nan
        fig, ax = plt.subplots(figsize=(11, 10))
        ax.imshow(land_rgb(h1, o1, dx) * 0.85 + 0.15, extent=ext, interpolation="nearest")
        ax.imshow(np.ma.masked_invalid(cls), cmap=cmap, vmin=-0.5, vmax=len(names) - 0.5, extent=ext, interpolation="nearest")
        present = sorted(set(int(v) for v in np.unique(cls[np.isfinite(cls)])))
        hand = [plt.Rectangle((0, 0), 1, 1, color=CO.COLOURS[names[i]]) for i in present]
        ax.legend(hand, [CO.LABELS[names[i]] for i in present], loc="lower left", fontsize=8, framealpha=0.85)
        ax.set_title("PROPOSAL: shore class at 8 m (the block writer's input)")
        save(fig, outdir / f"classes_{tag}.jpg")
        # exposure
        if "wave_power_kw" in d.files:
            P = d["wave_power_kw"][rs, cs].astype(np.float32)
            near = np.isfinite(cls)
            fig, ax = plt.subplots(figsize=(11, 10))
            ax.imshow(land_rgb(h1, o1, dx) * 0.6 + 0.4, extent=ext, interpolation="nearest")
            im = ax.imshow(np.ma.masked_where(~near, np.log10(np.maximum(P, 0.01))), cmap="magma", vmin=-1, vmax=2,
                           extent=ext, interpolation="nearest")
            cb = plt.colorbar(im, ax=ax, shrink=0.7)
            cb.set_label("mean wave power, log10 kW per m of crest (Oregon's open coast about 1.5)")
            ax.set_title("PROPOSAL: wave exposure at the shore, from fetch over the whole map's sea and the 8 m shoreline")
            save(fig, outdir / f"exposure_{tag}.jpg")


if __name__ == "__main__":
    a = sys.argv[1:]
    boxes = [tuple(float(v) for v in s.split(",")) for s in a[2:]]
    make(a[0], a[1], boxes)


def oblique_view(path, out, box_km, from_deg=250.0, pitch=28.0, px_m=4.0, title="", classes=True):
    """A 3/4 view at true scale (studies/planet/oblique.py), the shore classes laid on the ground."""
    from scipy import ndimage as ndi

    from studies.planet import oblique as OB
    d = np.load(path, allow_pickle=True)
    rs, cs, _ = window(d, box_km)
    dx = float(d["dx"])
    f = dx / px_m
    h = ndi.zoom(d["h"][rs, cs].astype(np.float32), f, order=3)
    oc = ndi.zoom(d["ocean"][rs, cs].astype(np.float32), f, order=1) > 0.5
    rgb = land_rgb(h, oc, px_m)
    if classes:
        cls = ndi.zoom(d["coast_class"][rs, cs], f, order=0)
        names = list(CO.CLASSES)
        col = np.array([matplotlib.colors.to_rgb(CO.COLOURS[n]) for n in names] + [(0, 0, 0)] * (256 - len(names)))
        m = (cls != 255) & ((h > -2.5) | ~oc)
        rgb = np.where(m[..., None], 0.55 * rgb + 0.45 * col[cls], rgb)
    top = np.maximum(h, 0.0)
    im, _ = OB.oblique(h, top, rgb.astype(np.float32), px_m, from_deg, pitch, 1.0)
    from PIL import Image
    pad = Image.new("RGB", (max(im.width, 1100), im.height), (244, 241, 234))
    pad.paste(im, ((pad.width - im.width) // 2, 0))
    OB.titled(pad, "PROPOSAL: " + title, [f"{box_km[0]:g} to {box_km[1]:g} km east, {box_km[2]:g} to {box_km[3]:g} km south;",
                                        f"seen from bearing {from_deg:g}, true scale, shore classes tinted"]).save(out, quality=85)
    if Path(out).stat().st_size > 400_000:
        from PIL import Image
        Image.open(out).save(out, quality=65, optimize=True)


def side64(path, out, box_km, coast64="out/coast/coast_64.npz", l0="out/planet/L0_64.npz"):
    """The 64 m map's coast types (left) beside the 8 m coast pass (right), same window and colours."""
    d = np.load(path, allow_pickle=True)
    C = np.load(coast64, allow_pickle=True)
    L = np.load(l0)
    names = list(CO.CLASSES)
    cmap = ListedColormap([CO.COLOURS[n] for n in names])
    a, b, c, e = box_km
    c0 = int((a * 1000 - float(L["x0"])) / 64)
    c1 = int((b * 1000 - float(L["x0"])) / 64)
    r0 = int((c * 1000 - float(L["z0"])) / 64)
    r1 = int((e * 1000 - float(L["z0"])) / 64)
    h64, o64 = L["h"][r0:r1, c0:c1], L["ocean"][r0:r1, c0:c1]
    dom = C["dominant"][r0:r1, c0:c1].astype(float)
    dom[dom == 255] = np.nan
    rs, cs, ext = window(d, box_km)
    cls = d["coast_class"][rs, cs].astype(float)
    cls[cls == 255] = np.nan
    fig, ax = plt.subplots(1, 2, figsize=(15, 7.8))
    for axx, hh, oo, cl, dx, t in ((ax[0], h64, o64, dom, 64.0, "64 m whole map: coast types (sim/coast.py)"),
                                   (ax[1], d["h"][rs, cs], d["ocean"][rs, cs], cls, 8.0, "8 m coast pass (PROPOSAL)")):
        axx.imshow(land_rgb(hh, oo, dx) * 0.85 + 0.15, extent=ext, interpolation="nearest")
        axx.imshow(np.ma.masked_invalid(cl), cmap=cmap, vmin=-0.5, vmax=len(names) - 0.5, extent=ext, interpolation="nearest")
        axx.set_title(t)
    present = sorted(set(int(v) for v in np.unique(cls[np.isfinite(cls)])) | set(int(v) for v in np.unique(dom[np.isfinite(dom)])))
    hand = [plt.Rectangle((0, 0), 1, 1, color=CO.COLOURS[names[i]]) for i in present]
    ax[1].legend(hand, [CO.LABELS[names[i]] for i in present], loc="lower left", fontsize=7, framealpha=0.85)
    fig.suptitle("PROPOSAL: the coast at 64 m beside 8 m, same window")
    fig.tight_layout()
    save(fig, Path(out))
