"""Pictures for South-west at 8 m (PROPOSAL): the 64 m map beside the 8 m tile, the lava-age surface with the salt lakes,
an oblique view, and ours beside real places at the same scale and colours.

    python3 -m studies.southwest.pictures TILE.npz LAVA.npz LAKES.npz NAME
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[2]
PIC = ROOT / "studies" / "southwest" / "pictures"

COL = {  # surface colours (natural, as seen from the air in the dry season)
    0: "#b39d78",   # not volcanic / bare tuff and old ground
    1: "#2a2725",   # fresh a'a
    2: "#3d3735",   # fresh pahoehoe
    3: "#5f5b56",   # lichen-grey
    4: "#7f6d57",   # patchy soil
    5: "#9b7d5c",   # soiled, scrub
    6: "#9a5d40",   # deeply weathered red soil
    7: "#5a2f25",   # bare scoria cone (red-brown cinders), mottled with black in paint()
    8: "#2e2724",   # spatter cones and ramparts (black-brown welded spatter)
}
CINDER_BLACK = "#252220"   # fresh black lapilli: the ash apron and the black patches on the cones
LAKE, SALT, MUD, GYP, SEA = "#5f9fae", "#d9d4c6", "#a99d86", "#e8e1cf", "#2c5c82"   # crust dulled: seen from the air it is off-white
DUNE = "#8c8760"     # round 4: the lunette is a grassed clay and sand dune (saltbush grey-green over buff), not white
OLD_BED = "#c9bea3"  # round 4: the dry old lake bed between today's shore and the high stand: pale marl and silt


def rgb(hexs):
    return np.array([int(hexs[i:i + 2], 16) for i in (1, 3, 5)], np.float64) / 255


def shade(h, dx, az=315, alt=40, z=1.0):
    gy, gx = np.gradient(h * z, dx)
    slope = np.arctan(np.hypot(gx, gy))
    aspect = np.arctan2(-gx, gy)
    a, b = np.radians(az), np.radians(alt)
    s = np.sin(b) * np.cos(slope) + np.cos(b) * np.sin(slope) * np.cos(a - aspect - np.pi / 2)
    return np.clip(s, 0, 1)


def paint(h, dx, surface, ocean, lake=None, salt=None, mud=None, gyp=None, old=None, ash=None):
    """gyp: the lunette's height (m), blended in softly as a grassed dune; a bool mask still works. old: the dry old bed.
    ash: the cones' ash apron (m), blended in as black lapilli."""
    img = np.zeros(h.shape + (3,))
    for k, c in COL.items():
        img[surface == k] = rgb(c)
    mot = ndi.gaussian_filter(np.random.default_rng(7).normal(size=h.shape), 3.0)
    mot = np.clip(0.5 + mot / (3 * mot.std() + 1e-9), 0, 1)[..., None]      # cones mottled red-brown to black
    cn = (surface == 7)[..., None]
    img = np.where(cn, rgb(COL[7]) * (1 - 0.7 * mot) + rgb(CINDER_BLACK) * 0.7 * mot, img)
    if ash is not None:
        a = np.clip(ash.astype(np.float64) / 0.8, 0, 0.9)[..., None] * (surface != 7)[..., None]
        img = img * (1 - a) + rgb(CINDER_BLACK) * a
    if old is not None:
        a = ndi.gaussian_filter(old.astype(np.float64), 2.0)[..., None]       # soft edge
        img = img * (1 - 0.8 * a) + rgb(OLD_BED) * 0.8 * a
    for m, c in ((mud, MUD), (salt, SALT)):
        if m is not None:
            img[m] = rgb(c)
    if gyp is not None:
        g = gyp.astype(np.float64)
        a = np.clip(ndi.gaussian_filter(g, 2.0) / 2.5, 0, 1)[..., None] * 0.85  # a dune fades out at its foot
        img = img * (1 - a) + rgb(DUNE) * a
    s = shade(h, dx)[..., None]
    img = img * (0.35 + 0.85 * s)
    if lake is not None:
        img[lake] = rgb(LAKE) * 0.95
    img[ocean] = rgb(SEA)
    return np.clip(img, 0, 1)


def relief_plain(h, dx, ocean, top=None, bright=0.0):
    """Height tints with hillshade, the same for ours and real places. bright lifts dark low ground (0 to 0.3)."""
    top = top or max(float(np.nanpercentile(h[~ocean], 99.5)), 100)
    cm = plt.get_cmap("gist_earth")
    t = np.clip(0.25 + bright + (0.7 - bright) * np.nan_to_num(h) / top, 0, 1)
    img = cm(t)[..., :3] * (0.45 + 0.75 * shade(np.nan_to_num(h), dx)[..., None] + 0.5 * bright)
    img[ocean] = rgb(SEA)
    return np.clip(img, 0, 1)


def save(img, path, title=None):
    im = Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8))
    path = Path(path)
    if title:
        fig = plt.figure(figsize=(im.width / 100, im.height / 100 + 0.4), dpi=100)
        plt.imshow(im)
        plt.title(title, fontsize=9)
        plt.axis("off")
        fig.savefig(path, pil_kwargs=dict(quality=80), bbox_inches="tight")
        plt.close(fig)
    else:
        im.save(path, quality=80)
    shrink(path)


def shrink(path, limit=400_000):
    im = Image.open(path).convert("RGB")
    q = 82
    while path.stat().st_size > limit and q > 40:
        q -= 8
        if q < 60:
            im = im.resize((int(im.width * 0.85), int(im.height * 0.85)), Image.LANCZOS)
        im.save(path, quality=q)


def main(tile, lava, lakes, name):
    from studies.planet.oblique import oblique
    t, lv, lk = np.load(tile), np.load(lava), np.load(lakes)
    dx = int(t["dx"])
    oc = t["ocean"]
    h = lv["h"].astype(np.float64)
    x0, z0 = int(t["x0"]) / 1000, int(t["z0"]) / 1000
    ny, nx = h.shape
    ext = (x0, x0 + nx * dx / 1000, z0 + ny * dx / 1000, z0)
    img = paint(h, dx, lv["surface"], oc, lk["lake"], lk["salt_flat"], lk["mud_flat"], lk["lunette"], lk["old_floor"] if "old_floor" in lk else None,
                lv["ash_m"] if "ash_m" in lv else None)
    fig, ax = plt.subplots(1, 2, figsize=(18, 9), dpi=80)
    ax[0].imshow(relief_plain(t["h"].astype(float), dx, oc), extent=ext)
    ax[0].set_title("8 m regional pass as it comes (height tints)")
    ax[1].imshow(img, extent=ext)
    ax[1].contour(np.flipud(lk["shoreline"] > 0), [0.5], colors="#d9c27a", linewidths=0.6, extent=(ext[0], ext[1], ext[3], ext[2]))
    ax[1].set_title("PROPOSAL: lava ages, salt lake, flats, old bed, shorelines, lunette")
    leg = [("fresh a'a <2 ka", COL[1]), ("fresh pahoehoe", COL[2]), ("lichen 2-20 ka", COL[3]), ("patchy soil 20-150 ka", COL[4]),
           ("soiled 150 ka-1 Ma", COL[5]), ("weathered >1 Ma", COL[6]), ("salt lake", LAKE), ("salt flat", SALT),
           ("mud flat", MUD), ("grassed lunette", DUNE), ("dry old lake bed", OLD_BED)]
    for lab, c in leg:
        ax[1].plot([], [], "s", color=c, label=lab, ms=9)
    ax[1].legend(loc="lower left", fontsize=7, framealpha=0.8)
    fig.suptitle(f"PROPOSAL - South-west 8 m tile {name} (x east, y south, km)")
    fig.tight_layout()
    p = PIC / f"{name}_surface.jpg"
    fig.savefig(p, pil_kwargs=dict(quality=80))
    plt.close(fig)
    shrink(p)
    print(p)


if __name__ == "__main__":
    main(*sys.argv[1:5])
