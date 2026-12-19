"""Drawing helpers for East's pictures: one light and one colour rule for real places and ours alike."""

from __future__ import annotations

import numpy as np
from matplotlib import cm as mcm
from PIL import Image, ImageDraw, ImageFont

from sim import maps


def shade(h, dx, azimuth=315.0, altitude=40.0, exag=1.0):
    gy, gx = np.gradient(np.asarray(h, np.float64) * exag, dx)
    az, alt = np.radians(azimuth), np.radians(altitude)
    sx, sy, sz = np.sin(az) * np.cos(alt), np.cos(az) * np.cos(alt), np.sin(alt)
    n = np.sqrt(gx * gx + gy * gy + 1)
    return np.clip((-gx * sx + gy * sy + sz) / n, 0, 1)


def panel(h, sea, dx, lo=None, hi=None, water=None):
    """Hillshade (sun from the north-west, 40 degrees up) tinted by height between lo and hi (default: the panel's own
    2nd and 99.8th percentiles of land). `water` marks standing fresh water."""
    land = ~sea
    hl = h[land] if land.any() else h.ravel()
    lo = np.percentile(hl, 2) if lo is None else lo
    hi = np.percentile(hl, 99.8) if hi is None else hi
    t = np.clip((h - lo) / max(hi - lo, 1.0), 0, 1)
    rgb = mcm.gist_earth(0.35 + 0.55 * t)[..., :3]
    s = shade(h, dx)[..., None]
    img = np.clip(rgb * (0.30 + 0.85 * s), 0, 1)
    img = np.where(sea[..., None], np.array([0.55, 0.68, 0.80]), img)
    if water is not None:
        img = np.where(water[..., None], np.array([0.35, 0.55, 0.85]), img)
    return img


def label(img, text, size=None):
    im = Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8))
    d = ImageDraw.Draw(im)
    size = size or max(12, im.width // 28)
    try:
        f = ImageFont.truetype("DejaVuSans.ttf", size)
    except OSError:
        f = ImageFont.load_default()
    bb = d.textbbox((6, 4), text, font=f)
    d.rectangle((bb[0] - 3, bb[1] - 2, bb[2] + 3, bb[3] + 2), fill=(255, 255, 255))
    d.text((6, 4), text, fill=(0, 0, 0), font=f)
    return np.asarray(im).astype(np.float64) / 255


def grid(panels, ncol, gap=6):
    h = max(p.shape[0] for p in panels)
    w = max(p.shape[1] for p in panels)
    nrow = int(np.ceil(len(panels) / ncol))
    out = np.ones((nrow * h + (nrow - 1) * gap, ncol * w + (ncol - 1) * gap, 3))
    for k, p in enumerate(panels):
        r, c = divmod(k, ncol)
        out[r * (h + gap): r * (h + gap) + p.shape[0], c * (w + gap): c * (w + gap) + p.shape[1]] = p
    return out


def save(img, path, title=None, note=None, quality=88):
    from pathlib import Path
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    im = (np.clip(img, 0, 1) * 255).astype(np.uint8)
    if title or note:
        pad = 34 if title else 0
        padb = 26 if note else 0
        canvas = np.full((im.shape[0] + pad + padb, im.shape[1], 3), 255, np.uint8)
        canvas[pad: pad + im.shape[0]] = im
        pim = Image.fromarray(canvas)
        d = ImageDraw.Draw(pim)
        try:
            f1, f2 = ImageFont.truetype("DejaVuSans-Bold.ttf", 20), ImageFont.truetype("DejaVuSans.ttf", 14)
        except OSError:
            f1 = f2 = ImageFont.load_default()
        if title:
            d.text((8, 6), title, fill=(0, 0, 0), font=f1)
        if note:
            d.text((8, pad + im.shape[0] + 5), note, fill=(60, 60, 60), font=f2)
        im = np.asarray(pim)
    Image.fromarray(im).save(path, quality=quality)
    return path


def small(path_in, path_out, width=1600, quality=82):
    im = Image.open(path_in)
    if im.width > width:
        im = im.resize((width, int(im.height * width / im.width)), Image.LANCZOS)
    im.convert("RGB").save(path_out, quality=quality)
    return path_out


__all__ = ["shade", "panel", "label", "grid", "save", "small", "maps"]
