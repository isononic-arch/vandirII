"""Stitch close-ups (studies.planet.closeup, one view per file) into Before | S | SM sheets. PROPOSAL pictures.

    python3 studies/layout/new_vanton_strait/stitch.py OUT.jpg "Sheet title" BEFORE.jpg S.jpg SM.jpg
"""
import sys

from PIL import Image, ImageChops, ImageDraw, ImageFont

LABELS = ["Before (18 December design)", "S: strait only (PROPOSAL)", "SM: strait and south-west mouth (PROPOSAL)"]


def crop(path):
    im = Image.open(path).convert("RGB")
    w, h = im.size
    im = im.crop((0, int(0.06 * h), w, h))                       # drop closeup's own title
    bg = Image.new("RGB", im.size, (255, 255, 255))
    box = ImageChops.difference(im, bg).convert("L").point(lambda v: 255 if v > 20 else 0).getbbox()
    im = im.crop(box)
    import numpy as np
    a = np.asarray(im.convert("L"))
    white = (a > 235).mean(1) > 0.6                                 # skip closeup's own white title band and frame
    top = 0
    while top < len(white) - 1 and (white[top] or white[top + 1]):
        top += 1
    return im.crop((2, top + 2, im.width - 2, im.height - 2))


def font(n):
    for f in ("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", "DejaVuSans.ttf"):
        try:
            return ImageFont.truetype(f, n)
        except OSError:
            pass
    return ImageFont.load_default()


def main(out, title, *paths):
    ims = [crop(p) for p in paths]
    hgt = min(i.height for i in ims)
    ims = [i.resize((round(i.width * hgt / i.height), hgt), Image.LANCZOS) for i in ims]
    gap, top = 12, 70
    sheet = Image.new("RGB", (sum(i.width for i in ims) + gap * (len(ims) + 1), hgt + top + gap), (248, 246, 240))
    d = ImageDraw.Draw(sheet)
    d.text((gap, 8), title, fill=(20, 20, 20), font=font(26))
    x = gap
    for im, lab in zip(ims, LABELS):
        d.text((x, 42), lab, fill=(60, 60, 60), font=font(20))
        sheet.paste(im, (x, top))
        x += im.width + gap
    if sheet.width > 2100:
        sheet = sheet.resize((2100, round(sheet.height * 2100 / sheet.width)), Image.LANCZOS)
    sheet.save(out, quality=82, optimize=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
