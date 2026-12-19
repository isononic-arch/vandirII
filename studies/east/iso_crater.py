"""Isometric views of East's crater (PROPOSAL) beside Meteor Crater, at the same scale and true height (no vertical
stretch), in a dry-country tint, from the south-east, as 4 km and 1.5 km windows.

    python3 -m studies.east.iso_crater [tile tag]      e.g. east_crater _age2

Uses studies/tile/iso.py's painter on 8 m cells (one cell = 8 m, so heights are divided by 8 for true height).
"""
from __future__ import annotations

import sys

import numpy as np
from PIL import Image, ImageDraw

from sim.tectonics import ROOT
from sim.transfer import CFG
from studies.tile.iso import iso

DRY = np.array([[150, 128, 98], [184, 160, 120], [208, 186, 146], [196, 170, 140], [232, 224, 208]], np.float32)


def tint(h, lo, hi):
    """Dry-country colours by height: dark ochre low ground, buff, pale limestone tops."""
    t = np.clip((h - lo) / max(hi - lo, 1.0), 0, 1) * (len(DRY) - 1)
    i = np.clip(np.floor(t).astype(int), 0, len(DRY) - 2)
    f = (t - i)[..., None]
    return DRY[i] * (1 - f) + DRY[i + 1] * f


def view(h, size_m, dx=8.0, width_px=900, angle=-45):
    n = int(round(size_m / dx))
    r, c = h.shape[0] // 2, h.shape[1] // 2
    w = h[r - n // 2: r + n // 2, c - n // 2: c + n // 2].astype(np.float64)
    px = max(1, int(round(width_px / n / 1.4)))
    lo, hi = np.percentile(w, 1), np.percentile(w, 99.5)
    return iso(w, tint(w, lo, hi), np.zeros(w.shape, bool), px=px, exag=1.0 / dx, angle=angle, haze=(226, 226, 230))


def label(img, text):
    im = Image.fromarray(img)
    ImageDraw.Draw(im).rectangle([0, 0, 8 + 7 * len(text), 18], fill=(255, 255, 255))
    ImageDraw.Draw(im).text((4, 3), text, fill=(0, 0, 0))
    return np.asarray(im)


def main(tile="east_crater", tag="_age2"):
    from studies.east.real import load
    c = CFG["crater"]
    d = np.load(ROOT / "out" / "region" / f"L1_{tile}{tag}.npz")
    x0, z0 = int(d["x0"]), int(d["z0"])
    r, cc = int((float(c["y_km"]) * 1000 - z0) / 8), int((float(c["x_km"]) * 1000 - x0) / 8)
    ours = d["h"][r - 260: r + 260, cc - 260: cc + 260]
    meteor, _ = load("meteor")
    rows = []
    for size in (4000, 1500):
        a = label(view(ours, size), f"ours (PROPOSAL), {size / 1000:g} km, true height, from the south-east")
        b = label(view(meteor, size), f"Meteor Crater, Arizona, {size / 1000:g} km, true height, from the south-east")
        hgt = max(a.shape[0], b.shape[0])
        pad = lambda x: np.vstack([x, np.full((hgt - x.shape[0], x.shape[1], 3), 255, np.uint8)])
        rows.append(np.hstack([pad(a), np.full((hgt, 10, 3), 255, np.uint8), pad(b)]))
    wmax = max(x.shape[1] for x in rows)
    rows = [np.hstack([x, np.full((x.shape[0], wmax - x.shape[1], 3), 255, np.uint8)]) for x in rows]
    img = np.vstack([rows[0], np.full((10, wmax, 3), 255, np.uint8), rows[1]])
    out = ROOT / "out" / "east" / "crater_iso.jpg"
    Image.fromarray(img).save(out, quality=88)
    print(out)


if __name__ == "__main__":
    main(*sys.argv[1:])
