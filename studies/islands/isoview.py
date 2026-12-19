"""Isometric views for the islands study (PROPOSAL, iteration 8), beside real places at the same scale.

    python3 -m studies.islands.isoview OUT.jpg TITLE PANEL [PANEL ...] [--from se] [--exag 1] [--drained] [--px 1] [--top 400]

PANEL is SOURCE@x,y,size_km[:label]:
  out/region/L1_*.npz@x_km,y_km,size_km        an 8 m tile, the square of SIZE centred on world (x, y) km
  out/islands/real/NAME.npz@fx,fy,size_km       a real place (studies/islands/real.py), centred at the fractions fx, fy
                                                of its raster (0.5,0.5 = middle)
  FILE.tif@lon,lat,size_km                      a lon/lat elevation GeoTIFF (Spain's IGN MDT05, 5 m), centred at lon, lat

Every panel is resampled to 8 m cells, so all are at one scale, and painted with the lead's `studies/tile/iso.py` `iso()`
(blocks seen from above and one side). With water: the sea is a flat surface coloured by depth. --drained: the water is
taken off and the floor shows. --exag 3 for flat ground (said in the title). Real sea floors from terrarium tiles are
coarse; the GeoTIFF has no sea floor (sea drawn flat at 0).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from studies.islands.pictures import load, render
from studies.tile.iso import ANGLE, NAME, iso

DX = 8.0


def read_tif(path, lon, lat, size_km):
    from PIL import Image
    im = Image.open(path)
    a = np.array(im).astype(np.float64)
    sx, sy, _ = im.tag_v2.get(33550)
    t = im.tag_v2.get(33922)
    lon0, lat0 = t[3], t[4]
    mx = sx * 111320 * np.cos(np.radians(lat))           # metres per cell, east and north
    my = sy * 110950
    a = ndi.zoom(a, (my / DX, mx / DX), order=1)
    r = int((lat0 - lat) / sy * my / DX)
    c = int((lon - lon0) / sx * mx / DX)
    n = int(size_km * 1000 / DX)
    h = a[max(r - n // 2, 0): r + n // 2, max(c - n // 2, 0): c + n // 2]
    sea = h <= 0.5
    h = np.where(sea, -3.0, h)                            # no sea floor in a land model: a shallow flat
    return h, sea, np.zeros(h.shape, np.uint8)


def panel(spec):
    src, _, rest = spec.partition("@")
    pos, _, label = rest.partition(":")
    a, b, size = (float(v) for v in pos.split(","))
    if src.endswith(".tif"):
        h, sea, code = read_tif(src, a, b, size)
        return h, sea, code, label or Path(src).stem
    h, sea, code, dx, extra = load(src)
    d = np.load(src)
    n = int(size * 1000 / dx)
    if "cell_m" in d:                                     # real place: centre by fractions
        r, c = int(b * h.shape[0]), int(a * h.shape[1])
        med = ndi.median_filter(h, size=7)                # terrarium no-data spikes (single columns tens of metres
        h = np.where(np.abs(h - med) > 15.0, med, h)      # off their neighbours) taken out
    else:
        r, c = int((b * 1000 - float(d["z0"])) / dx), int((a * 1000 - float(d["x0"])) / dx)
    sl = (slice(max(r - n // 2, 0), r + n // 2), slice(max(c - n // 2, 0), c + n // 2))
    h, sea, code = h[sl], sea[sl], code[sl]
    if dx != DX:
        z = dx / DX
        h = ndi.zoom(h, z, order=1)
        sea = ndi.zoom(sea.astype(np.uint8), z, order=0) > 0
        code = ndi.zoom(code, z, order=0)
    return h, sea, code, label or Path(src).stem


def view(h, sea, code, angle, exag, drained, px, top):
    rgb = render(h, sea, code, DX, top=top) * 255
    top = h if drained else np.where(sea, 0.0, h)
    return iso(top / DX, rgb.astype(np.float32), sea & (not drained), px=px, exag=exag, angle=angle, shade="smooth")


def main(argv):
    opts = {"--from": "se", "--exag": "1", "--px": "1", "--top": "400"}
    flags = set()
    rest = []
    i = 0
    while i < len(argv):
        if argv[i] in opts:
            opts[argv[i]] = argv[i + 1]
            i += 2
        elif argv[i] == "--drained":
            flags.add("drained")
            i += 1
        else:
            rest.append(argv[i])
            i += 1
    out, title, specs = rest[0], rest[1], rest[2:]
    from PIL import Image, ImageDraw
    ims = []
    for s in specs:
        h, sea, code, label = panel(s)
        img = view(h, sea, code, ANGLE[opts["--from"]], float(opts["--exag"]), "drained" in flags, int(opts["--px"]),
                   float(opts["--top"]))
        im = Image.fromarray(img)
        bar = Image.new("RGB", (im.width, 24), (245, 242, 235))
        ImageDraw.Draw(bar).text((6, 6), label, fill=(20, 20, 20))
        both = Image.new("RGB", (im.width, im.height + 24), (245, 242, 235))
        both.paste(bar, (0, 0))
        both.paste(im, (0, 24))
        ims.append(both)
    W = sum(i.width for i in ims) + 10 * (len(ims) - 1)
    H = max(i.height for i in ims)
    sheet = Image.new("RGB", (W, H + 34), (245, 242, 235))
    x = 0
    for im in ims:
        sheet.paste(im, (x, 34))
        x += im.width + 10
    ex = float(opts["--exag"])
    head = (f"PROPOSAL, iteration 8: {title}. Seen from the {NAME[opts['--from']]}, all panels 8 m cells at one scale, "
            f"heights {'true' if ex == 1 else f'x{ex:g}'}, {'drained' if 'drained' in flags else 'with water'}, "
            f"one colour ramp to {float(opts['--top']):g} m")
    ImageDraw.Draw(sheet).text((8, 10), head, fill=(20, 20, 20))
    if sheet.width > 2400:
        sheet = sheet.resize((2400, int(sheet.height * 2400 / sheet.width)), Image.LANCZOS)
    q = 88
    while True:
        sheet.save(out, quality=q)
        if Path(out).stat().st_size < 400_000 or q < 40:
            break
        q -= 8
    print(out, sheet.size, Path(out).stat().st_size)


if __name__ == "__main__":
    main(sys.argv[1:])
