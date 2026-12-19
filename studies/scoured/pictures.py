"""Pictures of the scoured-ground study (PROPOSAL). Every square has the same size, the same light and the same colours:
colour is height against the square's own median on one ramp (median - 125 m to median + 125 m), so a plateau at 1,000 m and a moor
at 100 m read alike and only their relief differs.

    python3 -m studies.scoured.pictures panel OUT.jpg cx,cy [km] TILE.npz[:label] ...   ours before and after, beside the real places
    python3 -m studies.scoured.pictures oblique OUT.jpg cx,cy km TILE.npz[:label] ...   3/4 views beside Lewis
    python3 -m studies.scoured.pictures iso|iso_drained OUT.jpg cx,cy km TILE.npz[:label] ...   isometric x3 beside the Vidda and Lewis
    python3 -m studies.scoured.pictures sheet OUT.jpg TILE.npz[:label] ...               the whole tile and the 64 m map
"""

from __future__ import annotations

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from sim import maps

LAKE = np.array([0.38, 0.58, 0.78])
SPAN = 250.0
STAMP = "PROPOSAL"
REALS = ("lewis", "erisort", "vidda", "parry", "french")
LABEL = dict(lewis="Lewis, central moor", erisort="South-east Lewis (for Assynt)", vidda="Hardangervidda edge",
             parry="Canadian Shield, Parry Sound", french="Canadian Shield, south of Sudbury")


def paint(h, sea, lake, dx=8.0):
    base = np.median(h[~sea]) if (~sea).any() else 0.0
    img = maps.relief(np.where(sea, h, h - base + SPAN / 2), sea, dx, top=SPAN)
    if lake is not None:
        img[lake & ~sea] = LAKE
    return img


def crop(d, cx, cy, km):
    dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    n = int(km * 1000 / dx)
    c = int(np.clip(int((cx * 1000 - x0) / dx) - n // 2, 0, d["h"].shape[1] - n))
    r = int(np.clip(int((cy * 1000 - z0) / dx) - n // 2, 0, d["h"].shape[0] - n))
    return np.s_[r: r + n, c: c + n]


def before_lakes(d, sl):
    """North's own water step on the ground before the scoured step (same settings), for the 'before' square."""
    from sim.iceforms import load_cfg, water
    hb = d["h_before_scoured"].astype(np.float64)
    t = dict(dx=float(d["dx"]), ocean=d["ocean"].astype(bool), lake64=d["lake64"].astype(bool),
             XX=float(d["x0"]) + (np.arange(hb.shape[1]) + 0.5) * float(d["dx"]) + 0 * hb,
             YY=float(d["z0"]) + (np.arange(hb.shape[0])[:, None] + 0.5) * float(d["dx"]) + 0 * hb, seed=int(load_cfg()["seed"]))
    g, _, lake = water(t, hb, load_cfg()["water"], {})
    return g[sl], lake[sl]


def _save(fig, out):
    fig.text(0.995, 0.005, STAMP, ha="right", va="bottom", fontsize=16, color="#b00020", weight="bold")
    fig.savefig(out, pil_kwargs=dict(quality=80, optimize=True))
    plt.close(fig)
    print(out)


def panel(out, cx, cy, km, tiles):
    from studies.iceforms.measure import flat_lakes
    from studies.scoured.real import load
    sq = []
    for i, spec in enumerate(tiles):
        path, _, label = spec.partition(":")
        d = np.load(path)
        sl = crop(d, cx, cy, km)
        if "h_before_scoured" not in d:            # a tile built without the step: drawn as it is
            sq.append((label or "ours before (ice forms only)", paint(d["h"][sl].astype(float), d["ocean"][sl], d["lake"][sl])))
            continue
        sq.append((f"ours after: {label or path}", paint(d["h"][sl].astype(float), d["ocean"][sl], d["lake"][sl])))
    n = int(km * 1000 / 8)
    for r in REALS:
        h, s = load(r)
        o = max((h.shape[0] - n) // 2, 0)                  # the middle of the real box
        h, s = h[o:o + n, o:o + n], s[o:o + n, o:o + n]
        sq.append((LABEL[r] + " (lidar)", paint(h, s, flat_lakes(h, s))))
    cols = 4
    rows = int(np.ceil(len(sq) / cols))
    fig, ax = plt.subplots(rows, cols, figsize=(5 * cols, 5.3 * rows), dpi=75)
    for a in ax.ravel():
        a.axis("off")
    for a, (t, img) in zip(ax.ravel(), sq):
        a.imshow(img)
        a.set_title(t, fontsize=11)
    fig.suptitle(f"Ice-scoured gentle ground, {km:g} km squares, north up, same light; colour = height against each square's median (+-{SPAN/2:.0f} m)", fontsize=13)
    fig.tight_layout(rect=(0, 0.01, 1, 0.97))
    _save(fig, out)


def sheet(out, tiles):
    """The whole tile: the 64 m map, then each tile (before and after), same light and colours."""
    d0 = np.load(tiles[0].partition(":")[0])
    sq = [("64 m whole map", paint(d0["h64"].astype(float), d0["ocean"], d0["lake64"]))]
    for spec in tiles:
        path, _, label = spec.partition(":")
        d = np.load(path)
        sq.append((f"8 m: {label or path}", paint(d["h"].astype(float), d["ocean"], d["lake"])))
    fig, ax = plt.subplots(1, len(sq), figsize=(6 * len(sq), 6.4), dpi=75)
    for a, (t, img) in zip(ax, sq):
        a.imshow(img)
        a.set_title(t, fontsize=12)
        a.axis("off")
    km = d0["h"].shape[0] * float(d0["dx"]) / 1000
    fig.suptitle(f"North's plateau tile, {km:g} km, from x {float(d0['x0']) / 1000:g}, y {float(d0['z0']) / 1000:g} km, north up; colour = height against the median", fontsize=13)
    fig.tight_layout(rect=(0, 0.01, 1, 0.95))
    _save(fig, out)


def oblique(out, cx, cy, km, tiles, real="lewis", bearing=215.0):
    """3/4 views at true height (studies.planet.oblique), ours before and after and one real place, same light."""
    from studies.iceforms.measure import flat_lakes
    from studies.planet.oblique import oblique as obl
    from studies.scoured.real import load
    ims = []
    for spec in tiles:
        path, _, label = spec.partition(":")
        d = np.load(path)
        sl = crop(d, cx, cy, km)
        h, sea, lake = d["h"][sl].astype(float), d["ocean"][sl], d["lake"][sl]
        top = np.where(lake, d["surf"][sl], np.where(sea, 0.0, h))
        ims.append((label or path, obl(h, top, paint(h, sea, lake), 8.0, from_deg=bearing, pitch_deg=28.0)[0]))
    n = int(km * 1000 / 8)
    h, s = load(real)
    o = max((h.shape[0] - n) // 2, 0)
    h, s = h[o:o + n, o:o + n], s[o:o + n, o:o + n]
    lk = flat_lakes(h, s)
    ims.append((LABEL[real] + " (lidar)", obl(h, np.where(s, 0.0, h), paint(h, s, lk), 8.0, from_deg=bearing, pitch_deg=28.0)[0]))
    fig, ax = plt.subplots(len(ims), 1, figsize=(13, 6.5 * len(ims)), dpi=75)
    for a, (t, im) in zip(ax, ims):
        a.imshow(np.asarray(im))
        a.set_title(f"{t}: {km:g} km, from {bearing:g} deg, true height", fontsize=12)
        a.axis("off")
    fig.tight_layout()
    _save(fig, out)


def _iso_rgb(h, sea, lake):
    base = np.median(h[~sea]) if (~sea).any() else 0.0
    rgb = maps.HYPSO(np.clip((h - base + SPAN / 2) / SPAN, 0, 1) ** 0.8)[..., :3] * 255.0
    rgb[lake & ~sea] = LAKE * 255.0
    rgb[sea] = np.array([70, 110, 150], float)
    return rgb.astype(np.float32)


def iso_panel(out, cx, cy, km, tiles, reals=("vidda", "lewis"), exag=3.0, angle=-45, drained=False, px=2):
    """Isometric blocks (studies/tile/iso.py) of ours before and after and real places, same light and colours.
    Heights in 8 m cells x exag; with drained, the lakes are taken off and their beds show."""
    from studies.iceforms.measure import flat_lakes
    from studies.scoured.real import load
    from studies.tile.iso import iso
    from PIL import Image, ImageDraw
    sc = []
    for spec in tiles:
        path, _, label = spec.partition(":")
        d = np.load(path)
        sl = crop(d, cx, cy, km)
        h, sea, lake = d["h"][sl].astype(float), d["ocean"][sl].astype(bool), d["lake"][sl].astype(bool)
        top = h if drained else np.where(lake, d["surf"][sl], h)
        sc.append((label or path, top, sea, lake & (not drained)))
    n = int(km * 1000 / 8)
    for r in reals:
        h, s = load(r)
        o = max((h.shape[0] - n) // 2, 0)                  # the middle of the real box
        h, s = h[o:o + n, o:o + n], s[o:o + n, o:o + n]
        sc.append((LABEL[r] + " (lidar; lakes are flat water, no bed)", h, s, flat_lakes(h, s) & (not drained)))
    ims = []
    for t, h, sea, lake in sc:
        img = iso(h / 8.0, _iso_rgb(h, sea, lake), lake | sea, px=px, exag=exag, angle=angle)
        im = Image.fromarray(img)
        bar = Image.new("RGB", (im.width, 28), (245, 242, 235))
        ImageDraw.Draw(bar).text((8, 8), t, fill=(20, 20, 20))
        tile = Image.new("RGB", (im.width, im.height + 28))
        tile.paste(bar, (0, 0))
        tile.paste(im, (0, 28))
        ims.append(tile)
    cols = 2
    w = max(i.width for i in ims)
    hh = max(i.height for i in ims)
    rows = int(np.ceil(len(ims) / cols))
    sheet = Image.new("RGB", (w * cols, hh * rows + 40), (245, 242, 235))
    for k, im in enumerate(ims):
        sheet.paste(im, ((k % cols) * w, 40 + (k // cols) * hh))
    dr = ImageDraw.Draw(sheet)
    dr.text((10, 12), f"Isometric, {km:g} km squares seen from the south-east, " + ("true height" if exag == 1 else f"heights x{exag:g}") + (", lakes drained" if drained else ", with water")
            + "; colour = height against each square's median", fill=(20, 20, 20))
    dr.text((sheet.width - 110, sheet.height - 30), "PROPOSAL", fill=(176, 0, 32))
    if sheet.width > 1900:
        sheet = sheet.resize((1900, int(sheet.height * 1900 / sheet.width)), Image.LANCZOS)
    sheet.save(out, quality=78, optimize=True)
    print(out)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "panel":
        cx, cy = (float(v) for v in a[2].split(","))
        km = 3.0
        rest = a[3:]
        try:
            km = float(rest[0])
            rest = rest[1:]
        except ValueError:
            pass
        panel(a[1], cx, cy, km, rest)
    elif a[0] in ("iso", "iso_drained"):
        cx, cy = (float(v) for v in a[2].split(","))
        iso_panel(a[1], cx, cy, float(a[3]), a[4:], drained=a[0] == "iso_drained")
    elif a[0] == "sheet":
        sheet(a[1], a[2:])
    elif a[0] == "oblique":
        cx, cy = (float(v) for v in a[2].split(","))
        oblique(a[1], cx, cy, float(a[3]), a[4:])
