"""Isometric close-ups of a written block tile, block by block (1 block = 1 m).

Reads the writer's column files (OUT_DIR/cols) and paints a window as blocks seen from above and one side, with the
vertical faces of every step drawn, so one-block ledges, banks and channel edges show as they will in the game.

    python3 -m studies.tile.iso OUT_DIR PICTURE.jpg --at X Z --size 800 [--from se|sw|ne|nw|s|e|n|w]
        [--px 2] [--exag 1] [--mode surface|drained|relief] [--title TEXT]

Modes: surface = top blocks with water; drained = the same with the water taken off (the bed shows);
relief = ground coloured by height with the water flat blue (the colours of the 8 m against 1 m relief picture).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from render.tile import Blocks, load_cfg
from render.tile_views import COLOUR, PLANT, _short, assemble, hillshade

WATER_TOP = 62
ANGLE = {"s": 0, "se": -45, "e": -90, "ne": -135, "n": 180, "nw": 135, "w": 90, "sw": 45}
NAME = {"s": "south", "se": "south-east", "e": "east", "ne": "north-east", "n": "north", "nw": "north-west",
        "w": "west", "sw": "south-west"}


def colours(a, B, mode):
    names = [_short(B.name(i)) for i in range(len(B.states))]
    lut = np.array([COLOUR.get(n, (255, 0, 255)) for n in names], np.float32)
    plut = np.array([PLANT.get(n, (0, 0, 0)) for n in names], np.float32)
    top = a["top"].astype(np.int32)
    wtop = a["wtop"].astype(np.int32)
    wet = wtop > top
    if mode == "relief":
        z = np.clip((top - WATER_TOP) / 500.0, 0, 1)[..., None]
        ramp = np.array([[70, 190, 100], [150, 220, 120], [235, 235, 150], [170, 140, 110], [245, 245, 245]], np.float32)
        t = z * (len(ramp) - 1)
        i = np.clip(np.floor(t).astype(int), 0, len(ramp) - 2)[..., 0]
        f = (t[..., 0] - i)[..., None]
        rgb = ramp[i] * (1 - f) + ramp[i + 1] * f
    else:
        rgb = lut[a["surf"]].copy()
        pl = a["plant"]
        has = (pl > 0) & (plut[pl].sum(-1) > 0) & ~wet
        rgb[has] = 0.55 * rgb[has] + 0.45 * plut[pl][has]
    surf_h = top.copy()
    if mode != "drained":
        depth = (wtop - top).astype(np.float32)
        wc = np.array([62, 104, 180], np.float32)
        if mode == "relief":
            rgb[wet] = (70, 110, 185)
        else:
            t = np.clip(0.45 + depth / 12.0, 0.45, 0.92)[..., None]      # shallow water lets its bed show
            rgb[wet] = (1 - t[wet]) * rgb[wet] + t[wet] * wc
            # flowing water below a one-block step: vanilla spreads it 7 blocks as a sheet thinning from 7/8 to 1/8
            # of a block, so it is drawn pale where thick (just below the step) fading to the pool's colour
            fm = (a["flow"] > 0) & wet
            k = ((a["flow"][fm].astype(np.float32) - 1) / 6)[:, None]
            rgb[fm] = (1 - k) * np.array([170, 205, 240], np.float32) + k * rgb[fm]
        surf_h = np.maximum(top, wtop)
    return rgb, surf_h, wet & (mode != "drained")


def iso(h, rgb, wet, px=2, elev_deg=35.0, exag=1.0, angle=0, haze=(214, 222, 232), shade="blocks"):
    """Paint columns of height h (blocks) and top colour rgb as blocks: top faces in their colour (lit by a hillshade),
    vertical faces darker. `angle` turns the map first (degrees, scipy's sense), so the viewer stands at the bottom."""
    # blocks: shade from the block heights (every one-block step lights up as a line); smooth: from the ground's
    # smoothed shape, closer to the game, which lights every top face alike and darkens only the step faces
    hs = h.astype(np.float64) if shade == "blocks" else ndi.gaussian_filter(h.astype(np.float64), 2.5)
    sh = hillshade(hs, az=315, alt=50)
    rgb = rgb * (0.62 + 0.5 * sh[..., None])
    rgb[wet] = rgb[wet] * 0 + (rgb[wet] / (0.62 + 0.5 * sh[wet][..., None])) * 0.95     # water is not hill-shaded
    ok = np.ones(h.shape, bool)
    if angle % 360:
        if angle % 90 == 0:
            k = (angle // 90) % 4
            h, rgb, ok = np.rot90(h, k), np.rot90(rgb, k), np.rot90(ok, k)
        else:
            base = float(h.min())
            h = ndi.rotate(h.astype(np.float32), angle, order=0, reshape=True, cval=base)
            rgb = ndi.rotate(rgb, angle, axes=(0, 1), order=0, reshape=True, cval=0)
            ok = ndi.rotate(ok.astype(np.uint8), angle, order=0, reshape=True, cval=0) > 0
    h = np.repeat(np.repeat(h, px, 0), px, 1).astype(np.float64)
    rgb = np.repeat(np.repeat(rgb, px, 0), px, 1).astype(np.float32)
    ok = np.repeat(np.repeat(ok, px, 0), px, 1)
    ny, nx = h.shape
    e = np.radians(elev_deg)
    z0 = h[ok].min() - 3
    v = np.arange(ny)[:, None] * np.sin(e) - (h - z0) * px * exag * np.cos(e)
    off = v[ok].min() - 12
    v = v - off
    Hh = int(np.ceil(ny * np.sin(e) - off)) + 6
    img = np.zeros((Hh, nx, 3), np.float32)
    img[:] = haze
    ymin = np.full(nx, Hh, np.int64)
    seen = np.zeros(nx, bool)
    cols = np.arange(nx)
    side = np.array([0.62, 0.60, 0.58], np.float32)
    earth = np.array([96, 82, 68], np.float32)
    for r in range(ny - 1, -1, -1):                                  # near to far
        m0 = ok[r]
        if not m0.any():
            continue
        vr = np.floor(v[r]).astype(np.int64)
        first = m0 & ~seen                                           # the near edge: a cut face down to the base plane
        if first.any():
            vb = int(np.floor(r * np.sin(e) - off + 3 * px * exag * np.cos(e)))
            for c in np.nonzero(first)[0]:
                img[vr[c]:max(vb, vr[c]) + 1, c] = earth
            ymin = np.where(first, np.minimum(vr, ymin), ymin)
            img[vr[first], cols[first]] = rgb[r][first]
            seen |= first
        new = m0 & (vr < ymin)
        if not new.any():
            continue
        span = np.where(new, ymin - vr, 0)
        kmax = int(span.max())
        for k in range(kmax):                                        # k = 0 is the top face, below it the front face
            m = new & (span > k)
            if not m.any():
                break
            c = rgb[r][m] if k == 0 else rgb[r][m] * side
            img[vr[m] + k, cols[m]] = c
        ymin = np.where(new, vr, ymin)
    return np.clip(img, 0, 255).astype(np.uint8)


def render(out_dir, at, size, view="se", px=2, exag=1.0, mode="surface", elev=35.0, cfg=None, shade="blocks"):
    cfg = cfg or load_cfg()
    B = Blocks(cfg)
    a, X0, Z0 = assemble(out_dir, cfg, ring=True)
    cx, cz = at[0] - X0, at[1] - Z0
    half = size // 2
    pad = int(half * 0.45) if ANGLE[view] % 90 else 0                 # a turned square needs its corners filled
    r0, r1 = max(cz - half - pad, 0), min(cz + half + pad, a["top"].shape[0])
    c0, c1 = max(cx - half - pad, 0), min(cx + half + pad, a["top"].shape[1])
    sub = {k: a[k][r0:r1, c0:c1] for k in ("top", "wtop", "flow", "surf", "plant")}
    rgb, h, wet = colours(sub, B, mode)
    img = iso(h, rgb, wet, px=px, elev_deg=elev, exag=exag, angle=ANGLE[view], shade=shade)
    if pad:                                                          # crop the turned picture to the asked width
        w = int(size * px * 1.2)
        mid = img.shape[1] // 2
        img = img[:, max(mid - w // 2, 0):mid + w // 2]
    return img


def save(img, path, title=None, maxw=1900):
    from PIL import Image, ImageDraw
    im = Image.fromarray(img)
    if im.width > maxw:
        im = im.resize((maxw, int(im.height * maxw / im.width)), Image.LANCZOS)
    if title:
        bar = Image.new("RGB", (im.width, 30), (245, 242, 235))
        ImageDraw.Draw(bar).text((8, 8), title, fill=(20, 20, 20))
        out = Image.new("RGB", (im.width, im.height + 30))
        out.paste(bar, (0, 0))
        out.paste(im, (0, 30))
        im = out
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    im.save(path, quality=88)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("picture")
    ap.add_argument("--at", nargs=2, type=int, required=True)
    ap.add_argument("--size", type=int, default=800)
    ap.add_argument("--from", dest="view", default="se", choices=sorted(ANGLE))
    ap.add_argument("--px", type=int, default=2)
    ap.add_argument("--exag", type=float, default=1.0)
    ap.add_argument("--mode", default="surface", choices=["surface", "drained", "relief"])
    ap.add_argument("--title", default=None)
    ap.add_argument("--shade", default="blocks", choices=["blocks", "smooth"])
    g = ap.parse_args()
    img = render(g.out_dir, g.at, g.size, g.view, g.px, g.exag, g.mode, shade=g.shade)
    what = {"surface": "blocks with water", "drained": "water taken off", "relief": "coloured by height"}[g.mode]
    t = g.title or (f"PROPOSAL  {g.size} m across at x {g.at[0]}, z {g.at[1]}, seen from the {NAME[g.view]}, {what}, "
                    f"heights x{g.exag:g}")
    save(img, g.picture, t)
    print(g.picture, img.shape)


if __name__ == "__main__":
    main()
