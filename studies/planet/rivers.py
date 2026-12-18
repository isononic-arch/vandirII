"""Rivers drawn at their true width, and a side-by-side sheet of several runs.

    python3 -m studies.planet.rivers LABEL=FILE [LABEL=FILE ...] --out SHEET.jpg [--land east]

Each FILE is a planet-pass result (whole world or a region run). One column per file. The rows are the whole
landmass, then three close views at 8 m per pixel placed on the first file's biggest river: its mouth, a reach
half way up, and a headwater valley. A river's width is 7 x sqrt(flow in m3/s) metres, the usual rule for alluvial
rivers (a 0.1 m3/s creek is 2 m wide, the Thames 60 m, the Loire 200 m, the Rhine 330 m).

It also prints, per file: the width of each landmass's largest river mouths, how many km of river fall in each
width class, the highest summit and the land area.
"""
from __future__ import annotations

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi

from sim import maps

YEAR = 3.156e7
CLASSES = [(2, 5), (5, 15), (15, 40), (40, 100), (100, 200), (200, 1e9)]
OFF = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]


def width_m(q):
    """River width in metres from flow in m3/yr (Leopold and Maddock's downstream rule, w = 7 Q^0.5)."""
    return 7.0 * np.sqrt(np.maximum(q, 0.0) / YEAR)


def load(path):
    d = np.load(path)
    h, dx = d["h"].astype(np.float32), float(d["dx"])
    sea = d["ocean"] | (h <= 0)
    river = ~sea & ndi.binary_erosion(~d["ocean"], iterations=1)        # the kernel's flow also runs across the sea bed
    q = np.where(river, d["q"], 0.0).astype(np.float64)
    surf = d["surf"].astype(np.float32) if "surf" in d.files else h
    return dict(h=h, q=q, w=width_m(q), sea=sea, lake=~sea & (surf - h > 1.0), dx=dx, x0=float(d["x0"]) / 1000, z0=float(d["z0"]) / 1000,
                land_id=d["land_id"], lands=list(d["lands"]))


def downstream(r):
    """Each river cell's downstream neighbour: the lowest neighbour that carries more water. -1 where there is none."""
    h, q = r["h"], r["q"]
    ny, nx = h.shape
    best = np.full(h.shape, -1, np.int64)
    low = np.full(h.shape, np.inf, np.float32)
    idx = np.arange(ny * nx).reshape(ny, nx)
    for dy, dx in OFF:
        hn = np.roll(h, (-dy, -dx), (0, 1))
        qn = np.roll(q, (-dy, -dx), (0, 1))
        ok = (qn > q) & (hn < low) & (q > 0)
        best = np.where(ok, np.roll(idx, (-dy, -dx), (0, 1)), best)
        low = np.where(ok, hn, low)
    return best


def mouths(r, land, n=3, apart_km=4.0):
    """The widest river mouths on one landmass: (width m, x km, y km), at least `apart_km` from one another."""
    m = (r["land_id"] == r["lands"].index(land)) & (r["w"] > 0) & ndi.binary_dilation(r["sea"], iterations=2)
    rr, cc = np.nonzero(m)
    out = []
    for i in np.argsort(-r["w"][rr, cc]):
        x, y = r["x0"] + cc[i] * r["dx"] / 1000, r["z0"] + rr[i] * r["dx"] / 1000
        if all(np.hypot(x - a, y - b) > apart_km for _, a, b in out):
            out.append((float(r["w"][rr[i], cc[i]]), x, y))
        if len(out) == n:
            break
    return out


def lengths(r, land):
    """Km of river in each width class on one landmass."""
    m = r["land_id"] == r["lands"].index(land)
    return [float(((r["w"] >= a) & (r["w"] < b) & m).sum() * r["dx"] * 1.2 / 1000) for a, b in CLASSES]


def upstream(r, x, y, km):
    """Follow the main stem up from (x, y) for `km`, always taking the wettest neighbour that is higher."""
    c, i = int(round((x - r["x0"]) * 1000 / r["dx"])), int(round((y - r["z0"]) * 1000 / r["dx"]))
    q, h = r["q"], r["h"]
    steps = int(km * 1000 / r["dx"] / 1.2)
    for _ in range(steps):
        best, bq = None, 0.0
        for dy, dx in OFF:
            a, b = i + dy, c + dx
            if 0 <= a < h.shape[0] and 0 <= b < h.shape[1] and q[a, b] < q[i, c] and q[a, b] > bq:
                best, bq = (a, b), q[a, b]
        if best is None:
            break
        i, c = best
    return r["x0"] + c * r["dx"] / 1000, r["z0"] + i * r["dx"] / 1000


def draw(r, box=None, px_m=None, min_w=2.0):
    """Shaded relief with every river drawn at its true width. `box` = (x0, x1, y0, y1) in km; px_m = metres per pixel."""
    dx = r["dx"]
    ny, nx = r["h"].shape
    if box is None:
        r0, r1, c0, c1 = 0, ny, 0, nx
    else:
        c0, c1 = [int(np.clip(round((v - r["x0"]) * 1000 / dx), 0, nx)) for v in box[:2]]
        r0, r1 = [int(np.clip(round((v - r["z0"]) * 1000 / dx), 0, ny)) for v in box[2:]]
    sl = (slice(r0, r1), slice(c0, c1))
    px_m = px_m or dx
    k = dx / px_m
    h = r["h"][sl]
    if k > 1:                                                           # a close view: smooth the 64 m ground up to the finer pixel
        h = ndi.zoom(h, k, order=3)
        sea = ndi.zoom(r["sea"][sl].astype(np.float32), k, order=1) > 0.5
        lake = ndi.zoom(r["lake"][sl].astype(np.float32), k, order=1) > 0.5
    else:
        sea, lake = r["sea"][sl], r["lake"][sl]
    img = maps.relief(h.astype(float), sea, px_m, top=1900)
    img[lake & ~sea] = (0.30, 0.56, 0.77)
    im = Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8))
    S = 3                                                               # draw at 3 times the size, then shrink: smooth thin lines
    over = Image.new("L", (im.width * S, im.height * S), 0)
    dr = ImageDraw.Draw(over)
    dn = r["_down"]
    w = r["w"]
    rr, cc = np.nonzero((w[sl] >= min_w))
    order = np.argsort(w[sl][rr, cc])
    for j in order:
        a, b = rr[j] + r0, cc[j] + c0
        t = dn[a, b]
        if t < 0:
            continue
        ta, tb = divmod(int(t), nx)
        wd = float(w[a, b])
        line = max(wd / px_m * S, 1.0)
        shade = int(np.clip(110 + 145 * wd / max(px_m, wd), 0, 255)) if wd < px_m else 255      # thinner than a pixel: fainter
        p = [((b - c0 + 0.5) * k * S, (a - r0 + 0.5) * k * S), ((tb - c0 + 0.5) * k * S, (ta - r0 + 0.5) * k * S)]
        dr.line(p, fill=shade, width=int(round(line)))
        if line > 2:
            rad = line / 2
            dr.ellipse([p[0][0] - rad, p[0][1] - rad, p[0][0] + rad, p[0][1] + rad], fill=shade)
    al = np.asarray(over.resize(im.size, Image.LANCZOS), np.float32)[..., None] / 255.0
    out = np.asarray(im, np.float32) / 255.0
    out = out * (1 - al) + np.array([0.16, 0.42, 0.70]) * al
    return out


def sheet(files, out, land="east"):
    runs = []
    for label, path in files:
        r = load(path)
        r["_down"] = downstream(r)
        r["label"] = label
        runs.append(r)
        m = (r["land_id"] == r["lands"].index(land)) & ~r["sea"]
        ms = mouths(r, land, 5)
        r["mouths"] = ms
        r["note"] = f"biggest mouth {ms[0][0]:.0f} m; summit {r['h'][m].max():.0f} m; land {m.sum() * r['dx'] ** 2 / 1e6:.0f} km2"
        print(f"{label}: mouths (m) {', '.join('%.0f' % a for a, _, _ in ms)}; summit {r['h'][m].max():.0f} m; land {m.sum() * r['dx'] ** 2 / 1e6:.0f} km2")
        print("   km of river by width  " + "  ".join(f"{a}-{b if b < 1e8 else ''} m: {v:.0f}" for (a, b), v in zip(CLASSES, lengths(r, land))))
    ref = runs[-1]                                                      # place the close views on the strongest run's biggest river
    _, mx, my = ref["mouths"][0]
    mid = upstream(ref, mx, my, 22.0)
    head = upstream(ref, mx, my, 60.0)
    m = (ref["land_id"] == ref["lands"].index(land)) & ~ref["sea"]
    rr, cc = np.nonzero(m)
    whole = (ref["x0"] + cc.min() * ref["dx"] / 1000 - 3, ref["x0"] + cc.max() * ref["dx"] / 1000 + 3,
             ref["z0"] + rr.min() * ref["dx"] / 1000 - 3, ref["z0"] + rr.max() * ref["dx"] / 1000 + 3)
    views = [("the whole landmass", whole, None, 15.0),
             ("the biggest river's mouth, 10 km across", (mx - 5, mx + 5, my - 4, my + 4), 8.0, 2.0),
             ("half way up, 10 km across", (mid[0] - 5, mid[0] + 5, mid[1] - 4, mid[1] + 4), 8.0, 2.0),
             ("a headwater valley, 5 km across", (head[0] - 2.5, head[0] + 2.5, head[1] - 2, head[1] + 2), 4.0, 1.0)]
    n = len(runs)
    ratios = [(whole[3] - whole[2]) / (whole[1] - whole[0]), 0.8, 0.8, 0.8]
    fig, ax = plt.subplots(len(views), n, figsize=(6.2 * n, 6.2 * sum(ratios) + 1.2), dpi=110, gridspec_kw=dict(height_ratios=ratios), squeeze=False)
    fig.patch.set_facecolor("#f6f1e7")
    for j, r in enumerate(runs):
        for i, (name, box, px, min_w) in enumerate(views):
            a = ax[i][j]
            a.imshow(draw(r, box, px, min_w), interpolation="lanczos")
            a.set_xticks([]); a.set_yticks([])
            a.set_title((f"{r['label']}\n{r['note']}" if i == 0 else f"{r['label']}: {name}"), fontsize=10)
    fig.suptitle("Life-size rivers (PROPOSAL). Every river is drawn at its true width; relief is simulated at 64 m per pixel.", fontsize=13, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    fig.savefig(out, pil_kwargs=dict(quality=88))
    plt.close(fig)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+", help="LABEL=FILE")
    ap.add_argument("--out", required=True)
    ap.add_argument("--land", default="east")
    a = ap.parse_args()
    print(sheet([f.split("=", 1) for f in a.files], a.out, a.land))
