"""How the relief reads at Minecraft's own scale: oblique 3/4 views with NO vertical exaggeration, a cross-section
with y labels, and one eye-level view. Everything here is a picture of a finished whole-map run; nothing is changed.

    python3 -m studies.planet.oblique [out/planet/L0_64.npz] [--out out/swell/iso]

One block is one metre, so height in metres above the sea is blocks above sea level. Sea level is y 63
(config/world.yaml, vertical.sea_level; BRIEF.md "Sea level: vanilla"). The top of the world is y 2031
(config/world.yaml, vertical.top_y; settled by Nick on 18 December 2026), the highest top any Minecraft world can have
(a dimension is at most 4,064 blocks tall, from y -2032 to y 2031); the run's 1,960 m ceiling sits just under it. The
M1 height test still has to prove the PC runs a world that tall. The pictures also mark y 703, the live server's top.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage as ndi

from sim import maps

ROOT = Path(__file__).resolve().parents[2]
WORLD = yaml.safe_load(open(ROOT / "config" / "world.yaml"))["vertical"]
SEA_Y = int(WORLD["sea_level"])            # 63
OLD_TOP_Y = int(WORLD["top_y_min"])        # 703: the live server's top, the least the new world may have
MC_TOP_Y, MC_FLOOR_Y = int(WORLD.get("top_y") or 2031), -2032   # the world's top (settled); the lowest floor Minecraft allows
ROCK = np.array([0.36, 0.31, 0.27])
WATER = np.array([0.13, 0.33, 0.55])
SKY = np.array([0.96, 0.95, 0.92])


def y_of(m):
    """Minecraft y of a height in metres above the sea."""
    return int(round(m)) + SEA_Y


class Run:
    def __init__(self, path):
        d = np.load(path, allow_pickle=True)
        self.d = d
        self.dx, self.x0, self.z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
        self.h = d["h"].astype(np.float32)
        self.ocean = d["ocean"].astype(bool)
        self.surf = np.maximum(d["surf"].astype(np.float32), self.h)
        self.cfg = yaml.safe_load(open(ROOT / "config" / "planet.yaml"))
        iy, ix = np.unravel_index(self.h.argmax(), self.h.shape)
        self.summit = (self.x0 + (ix + 0.5) * self.dx, self.z0 + (iy + 0.5) * self.dx, float(self.h.max()))
        self.floor = float(self.h.min())

    def crop(self, box_km, px_m):
        """Ground, water surface (sea at 0, lakes at their level), colours and sea mask for a box (x0, x1, y0, y1 km) at px_m."""
        x0, x1, y0, y1 = (v * 1000.0 for v in box_km)
        c0, c1 = int((x0 - self.x0) // self.dx), int(np.ceil((x1 - self.x0) / self.dx))
        r0, r1 = int((y0 - self.z0) // self.dx), int(np.ceil((y1 - self.z0) / self.dx))
        ny, nx = self.h.shape
        c0, c1, r0, r1 = max(c0, 0), min(c1, nx), max(r0, 0), min(r1, ny)
        sl = (slice(r0, r1), slice(c0, c1))
        g = lambda k: self.d[k][sl]
        h, oc = self.h[sl], self.ocean[sl]
        rgb = maps.natural(h, oc, g("rain"), g("temp"), g("q"), g("surf"), self.dx, sed=g("sed"), units=g("units"),
                           unit_names=list(self.cfg["rock"]["units"]), lat=g("lat"), boost=self.cfg["run"].get("river_boost"))
        top = np.where(oc, 0.0, self.surf[sl])
        z = self.dx / px_m
        if abs(z - 1) > 1e-6:
            zoom = lambda a, o: ndi.zoom(a, z, order=o)
            h, top = zoom(h, 1), zoom(top, 1)
            oc = zoom(oc.astype(np.float32), 1) > 0.5
            rgb = np.stack([zoom(rgb[..., k], 1) for k in range(3)], -1)
        return h, top, np.clip(rgb, 0, 1), oc


def oblique(h, top, rgb, px_m, from_deg=215.0, pitch_deg=30.0, vert=1.0, base_m=None, planes=()):
    """Parallel 3/4 view. The viewer stands at compass bearing from_deg (180 south, 225 south-west) looking down at pitch_deg.

    One pixel is px_m metres across the picture and px_m / vert metres up it: vert 1 is true scale. The cut edges facing
    the viewer show the water column and the rock under it down to base_m. `planes` are heights (m) drawn as faint frames
    over the ground's footprint. Returns the image and a function (col, row, z_m) -> picture x, y for labels.
    """
    ang = from_deg - 180.0
    rot = lambda a, o, cv: ndi.rotate(a, ang, reshape=True, order=o, cval=cv, mode="constant")
    valid = rot(np.ones(h.shape, np.float32), 1, 0.0) > 0.999
    hr, tr = rot(h, 1, 0.0), rot(top, 1, 0.0)
    cr = np.stack([rot(rgb[..., k], 1, 0.0) for k in range(3)], -1)
    R, W = hr.shape
    base = float(np.nanmin(h)) - 20.0 if base_m is None else base_m
    sp, cp = np.sin(np.radians(pitch_deg)), np.cos(np.radians(pitch_deg))
    k = vert / px_m * cp                                                     # picture rows per metre of height
    zmax = max([float(top.max())] + [z for z, _ in planes])
    pad = int(zmax * k) + 30
    H = int(R * sp + pad - base * k) + 30
    img = np.ones((H, W, 3), np.float32) * SKY
    sy = lambda r, z: r * sp + pad - z * k
    cols = np.arange(W)
    for r in range(R):
        v = valid[r]
        if not v.any():
            continue
        nxt = valid[r + 1] if r + 1 < R else np.zeros(W, bool)
        edge = v & ~nxt
        t = np.floor(sy(r, tr[r])).astype(int)
        low = np.where(nxt, np.minimum(tr[r], tr[min(r + 1, R - 1)]), tr[r])
        b = np.maximum(np.ceil(sy(r, low)).astype(int), t)                    # down to the nearer neighbour's top: no holes on slopes facing the viewer
        for j in range(int((b - t)[v].max()) + 1):
            m = v & (t + j <= b)
            img[t[m] + j, cols[m]] = cr[r][m]
        if edge.any():                                                       # the cut side: water above the sea floor, rock below
            fl = np.ceil(sy(r, np.minimum(hr[r], tr[r]))).astype(int)
            bb = int(np.ceil(sy(r, base)))
            e = np.flatnonzero(edge)
            for c in e:
                a0 = t[c] + 1
                if fl[c] > a0:
                    img[a0:fl[c], c] = WATER if (tr[r, c] <= 0.5 and hr[r, c] < -0.5) else ROCK
                img[max(fl[c], a0):bb, c] = ROCK * (0.8 + 0.2 * ((c // 3) % 2 == 0))
    cy, cx = (h.shape[0] - 1) / 2.0, (h.shape[1] - 1) / 2.0
    ca, sa = np.cos(np.radians(ang)), np.sin(np.radians(ang))

    def at(col, row, z):
        dxp, dyp = col - cx, row - cy
        u = ca * dxp + sa * dyp + (W - 1) / 2.0                              # scipy rotates the picture counter-clockwise by ang
        w = -sa * dxp + ca * dyp + (R - 1) / 2.0
        return u, sy(w, z)

    out = Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8))
    if planes:
        ov = Image.new("RGBA", out.size, (0, 0, 0, 0))
        dr = ImageDraw.Draw(ov)
        ny, nx = h.shape
        for z, colr in planes:
            pts = [at(c, r, z) for c, r in ((0, 0), (nx - 1, 0), (nx - 1, ny - 1), (0, ny - 1))]
            dr.polygon(pts, fill=colr + (18 if z > float(top.max()) else 0,), outline=colr + (210,))
            for c, r in ((0, 0), (nx - 1, 0), (nx - 1, ny - 1), (0, ny - 1)):
                dr.line([at(c, r, 0.0), at(c, r, z)], fill=colr + (120,), width=1)
        out = Image.alpha_composite(out.convert("RGBA"), ov).convert("RGB")
    return out, at


def font(size):
    for p in ("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf"):
        if Path(p).exists():
            return ImageFont.truetype(p, size)
    return ImageFont.load_default()


def titled(im, title, notes):
    """A cream sheet with a title, note lines and the picture under them."""
    f1, f2 = font(30), font(19)
    head = 70 + 27 * len(notes)
    sheet = Image.new("RGB", (im.width + 60, im.height + head + 30), tuple(int(v * 255) for v in SKY))
    d = ImageDraw.Draw(sheet)
    d.text((30, 22), title, fill=(20, 20, 20), font=f1)
    for i, n in enumerate(notes):
        d.text((30, 64 + 27 * i), n, fill=(60, 60, 60), font=f2)
    sheet.paste(im, (30, head))
    return sheet


def label(im, xy, text, size=18, fill=(15, 15, 15), dot=True):
    d = ImageDraw.Draw(im)
    x, y = xy
    if dot:
        d.ellipse([x - 3, y - 3, x + 3, y + 3], fill=(200, 30, 30), outline=(255, 255, 255))
    f = font(size)
    box = d.textbbox((x + 8, y - size), text, font=f)
    d.rectangle([box[0] - 3, box[1] - 2, box[2] + 3, box[3] + 2], fill=(255, 255, 255))
    d.text((x + 8, y - size), text, fill=fill, font=f)


def pole(im, at, col, row, z_top):
    """A height bar standing on sea level under a summit: ticks at sea level, the live server's top, the summit and the highest top."""
    d = ImageDraw.Draw(im)
    x, y0 = at(col, row, 0.0)
    d.line([(x, y0), at(col, row, MC_TOP_Y - SEA_Y)], fill=(30, 30, 30), width=2)
    f = font(16)
    last = 1e9
    for z, text, colr in ((0.0, f"y {SEA_Y} sea level", (30, 30, 30)), (OLD_TOP_Y - SEA_Y, f"y {OLD_TOP_Y} live server's top", (90, 90, 90)),
                          (z_top, f"y {y_of(z_top)} summit", (20, 20, 20)), (MC_TOP_Y - SEA_Y, f"y {MC_TOP_Y} highest top allowed", (190, 40, 40))):
        _, y = at(col, row, z)
        d.line([(x - 9, y), (x + 9, y)], fill=colr, width=2)
        ly = min(y, last - 23)                                               # labels pushed apart: the ticks are only a few pixels apart
        last = ly
        w = d.textlength(text, font=f)
        d.line([(x - 9, y), (x - 34, ly)], fill=colr, width=1)
        d.rectangle([x - 40 - w, ly - 10, x - 34, ly + 10], fill=(255, 255, 255))
        d.text((x - 37 - w, ly - 9), text, fill=colr, font=f)


def view(run, box_km, px_m, title, notes, out, from_deg=215.0, pitch=30.0, vert=1.0, planes=(), marks=(), bar=None):
    h, top, rgb, oc = run.crop(box_km, px_m)
    im, at = oblique(h, top, rgb, px_m, from_deg, pitch, vert, planes=planes)
    cr = lambda x_km, y_km: ((x_km - box_km[0]) * 1000 / px_m, (y_km - box_km[2]) * 1000 / px_m)
    if bar:
        pole(im, at, *cr(bar[0], bar[1]), bar[2])
    for x_km, y_km, z, text in marks:
        label(im, at(*cr(x_km, y_km), z), text)
    if out:
        titled(im, title, notes).save(out, quality=90)
    return im


def highest(run, box_km):
    x0, x1, y0, y1 = (v * 1000.0 for v in box_km)
    c0, c1 = int((x0 - run.x0) // run.dx), int((x1 - run.x0) // run.dx)
    r0, r1 = int((y0 - run.z0) // run.dx), int((y1 - run.z0) // run.dx)
    sub = run.h[r0:r1, c0:c1]
    iy, ix = np.unravel_index(sub.argmax(), sub.shape)
    return (run.x0 + (c0 + ix + 0.5) * run.dx) / 1000, (run.z0 + (r0 + iy + 0.5) * run.dx) / 1000, float(sub.max())


def section(run, a_km, b_km, out, title):
    """A side-on cut from a to b at true scale, with Minecraft y on the axis and the whole possible world column behind it."""
    n = int(np.hypot(b_km[0] - a_km[0], b_km[1] - a_km[1]) * 1000 / run.dx * 2)
    xs, ys = np.linspace(a_km[0], b_km[0], n) * 1000, np.linspace(a_km[1], b_km[1], n) * 1000
    co = [(ys - run.z0) / run.dx - 0.5, (xs - run.x0) / run.dx - 0.5]
    h = ndi.map_coordinates(run.h, co, order=1)
    s = np.hypot(xs - xs[0], ys - ys[0]) / 1000.0
    L, peak, deep = s[-1], float(h.max()), float(h.min())
    fig = plt.figure(figsize=(22, 9.4), dpi=110)
    fig.suptitle(title, fontsize=17, x=0.02, ha="left")
    yt = [(MC_FLOOR_Y, f"y {MC_FLOOR_Y}: lowest floor Minecraft allows"), (y_of(run.floor), f"y {y_of(run.floor)}: deepest sea floor on the whole map"),
          (SEA_Y, f"y {SEA_Y}: sea level"), (OLD_TOP_Y, f"y {OLD_TOP_Y}: top of the live server's world"),
          (y_of(peak), f"y {y_of(peak)}: this section's summit ({peak:,.0f} m)"), (MC_TOP_Y, f"y {MC_TOP_Y}: highest top Minecraft allows")]

    def draw(ax, x0, x1, ylo, yhi, labels):
        ax.fill_between(s, MC_FLOOR_Y, np.minimum(h, 0) + SEA_Y, color="#5b5048", lw=0)
        ax.fill_between(s, np.minimum(h, 0) + SEA_Y, SEA_Y, where=h < 0, color="#3d7ab5", lw=0)
        ax.fill_between(s, SEA_Y, np.maximum(h, 0) + SEA_Y, where=h > 0, color="#6f8f55", lw=0)
        ax.plot(s, h + SEA_Y, color="#2c2c2c", lw=0.7)
        last, gap = -1e9, (yhi - ylo) * 0.11 if (yhi - ylo) > 3000 else 0.0
        for y, t in yt:
            if ylo <= y <= yhi:
                ax.axhline(y, color="#b03030" if y in (MC_TOP_Y, MC_FLOOR_Y) else "#555555", lw=0.7, ls="--" if y != SEA_Y else "-")
                ty = max(y, last + gap)                                      # labels pushed apart where the lines are close
                last = ty
                ax.annotate("  " + t, xy=(x1, y), xytext=(x1 + (x1 - x0) * 0.012, ty), va="center", ha="left", fontsize=9.5,
                            arrowprops=dict(arrowstyle="-", lw=0.5, color="#777777"), annotation_clip=False)
        ax.set_xlim(x0, x1); ax.set_ylim(ylo, yhi); ax.set_aspect(0.001)   # x in km, y in blocks: equal aspect = true scale
        ax.set_ylabel("Minecraft y"); ax.tick_params(labelsize=8)
        for sp_ in ("top", "right"):
            ax.spines[sp_].set_visible(False)

    ax1 = fig.add_axes([0.04, 0.70, 0.80, 0.20])
    draw(ax1, 0, L, MC_FLOOR_Y, MC_TOP_Y, True)
    ax1.set_title(f"The whole cut, {L:.0f} km, TRUE SCALE (1 block up = 1 block along), with the tallest world Minecraft allows", fontsize=11, loc="left")
    ax1.set_xlabel("km along the cut")
    i = int(h.argmax())
    x0 = float(np.clip(s[i] - 6.0, 0, L - 12.0))
    ax2 = fig.add_axes([0.04, 0.07, 0.80, 0.52])
    draw(ax2, x0, x0 + 12.0, -100, MC_TOP_Y + 40, True)
    ax2.set_title("12 km round the summit, TRUE SCALE: this is the real steepness you climb", fontsize=11, loc="left")
    ax2.set_xlabel("km along the cut")
    head = MC_TOP_Y - y_of(peak)
    fig.text(0.02, 0.005, f"PROPOSAL. Sea level y {SEA_Y} is settled (vanilla). The top of the world is y {MC_TOP_Y} (settled 18 December; the M1 height test must still prove the PC runs it): "
             f"{head} blocks of air above this summit.", fontsize=10)
    fig.savefig(out, pil_kwargs=dict(quality=90))
    plt.close(fig)
    return peak, deep


def eye_view(run, eye_km, look_deg, out, title, notes, eye_above=4.0, fov=70.0, far_km=16.0, size=(1800, 800)):
    """What a player sees: a perspective view from eye_km looking along compass bearing look_deg, true scale, to far_km."""
    W, H = size
    box = (eye_km[0] - far_km - 1, eye_km[0] + far_km + 1, eye_km[1] - far_km - 1, eye_km[1] + far_km + 1)
    h, top, rgb, oc = run.crop(box, run.dx)
    ex, ey = (eye_km[0] - box[0]) * 1000 / run.dx, (eye_km[1] - box[2]) * 1000 / run.dx
    ez = float(ndi.map_coordinates(top, [[ey], [ex]], order=1)[0]) + eye_above
    f = (W / 2) / np.tan(np.radians(fov / 2))
    ang = np.radians(look_deg) + np.arctan((np.arange(W) - W / 2 + 0.5) / f)
    dxr, dyr = np.sin(ang), -np.cos(ang)                                     # compass bearing: 0 north (y falls), 90 east
    cosf = np.cos(ang - np.radians(look_deg))
    horizon = int(H * 0.52)
    img = np.ones((H, W, 3), np.float32)
    sky = np.linspace(0, 1, H)[:, None]
    img[:] = (np.array([0.55, 0.72, 0.93]) * (1 - sky) + np.array([0.86, 0.91, 0.97]) * sky)[:, None, :]
    ybuf = np.full(W, H, int)
    rows = np.arange(H)
    d, fog = 30.0, np.array([0.80, 0.87, 0.95])
    while d < far_km * 1000:
        px, py = ex + dxr * d / run.dx, ey + dyr * d / run.dx
        z = ndi.map_coordinates(top, [py, px], order=1, mode="nearest")
        col = np.stack([ndi.map_coordinates(rgb[..., k], [py, px], order=1, mode="nearest") for k in range(3)], -1)
        fg = np.clip(d / (far_km * 1000), 0, 1) ** 1.6 * 0.85
        col = col * (1 - fg) + fog * fg
        yt = np.clip(np.floor(horizon - (z - ez) * f / (d * cosf)).astype(int), 0, H)
        m = yt < ybuf
        if m.any():
            lo, hi = int(yt[m].min()), int(ybuf[m].max())
            blk = (rows[lo:hi, None] >= yt[None, :]) & (rows[lo:hi, None] < ybuf[None, :]) & m[None, :]
            sub = img[lo:hi]
            sub[blk] = np.broadcast_to(col[None, :, :], sub.shape)[blk]
            ybuf = np.where(m, yt, ybuf)
        d *= 1.006
        d += 4.0
    im = Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8))
    titled(im, title, notes).save(out, quality=90)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("file", nargs="?", default=str(ROOT / "out" / "planet" / "L0_64.npz"))
    ap.add_argument("--out", default=str(ROOT / "out" / "swell" / "iso"))
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    run = Run(a.file)
    sx, sy, sz = run.summit
    head = MC_TOP_Y - y_of(sz)
    want = lambda k: not a.only or k in a.only.split(",")
    scale = f"Sea level y {SEA_Y} (settled). Highest point on the map {sz:,.0f} m = y {y_of(sz)}. Highest top Minecraft allows y {MC_TOP_Y}: {head} blocks of air above it."
    undecided = f"The top of the world is y {MC_TOP_Y} (settled 18 December); the M1 height test must still prove the PC runs it."
    print(f"sea y {SEA_Y}; summit {sz:.0f} m at ({sx / 1000:.1f}, {sy / 1000:.1f}) km = y {y_of(sz)}; headroom under y {MC_TOP_Y}: {head}; "
          f"deepest floor {run.floor:.0f} m = y {y_of(run.floor)} (floor limit y {MC_FLOOR_Y})")

    if want("a"):
        view(run, (-121.3, 109.0, -96.2, 133.1), 150.0, "Vandir II: the whole map at true height (PROPOSAL)",
             ["3/4 view from the south-south-west. NO vertical exaggeration: one block up is drawn as long as one block along.",
              scale, "The map is 230 km across and at most 1.9 km high, so from this far out it is nearly flat, as any real country is from orbit."],
             out / "a_whole_map_true_scale.jpg", from_deg=205.0)
    west = (-98.0, -40.0, -50.0, -6.0)
    wx, wy, wz = highest(run, (-80, -55, -45, -10))
    if want("b"):
        view(run, west, 40.0, "West and New Vanton's harbour at true height (PROPOSAL)",
             ["3/4 view from the south-west, 58 km across. NO vertical exaggeration.",
              f"Sea level y {SEA_Y}. West's summit {wz:,.0f} m = y {y_of(wz)}. " + undecided],
             out / "b_west_true_scale.jpg", from_deg=225.0,
             marks=[(wx, wy, wz, f"West's summit, y {y_of(wz)}"), (-78.0, -28.5, 0, f"New Vanton's harbour, y {SEA_Y}")])
    if want("e"):
        t = view(run, west, 55.0, "", [], None, from_deg=225.0, vert=1.0)
        x = view(run, west, 55.0, "", [], None, from_deg=225.0, vert=4.2)
        sheet = Image.new("RGB", (t.width + x.width + 30, max(t.height, x.height) + 44), (245, 242, 235))
        sheet.paste(t, (0, sheet.height - t.height)); sheet.paste(x, (t.width + 30, sheet.height - x.height))
        d = ImageDraw.Draw(sheet)
        d.text((10, 8), "TRUE SCALE: what gets built", fill=(20, 20, 20), font=font(24))
        d.text((t.width + 40, 8), "Heights x 4.2: NOT what gets built, only how the map 'reads'", fill=(150, 30, 30), font=font(24))
        titled(sheet, "West: true height beside heights stretched 4.2 times (PROPOSAL)",
               ["Left is what gets built: one block up for one block along. Right is the same ground with heights stretched 4.2 times, the amount the layout is squeezed sideways.",
                "The flat maps shade the hills hard so they can be read from above, which is why they look closer to the right-hand picture than to the left."],
               ).save(out / "e_west_true_vs_stretched.jpg", quality=90)
    if want("c"):
        ex_, ey_, ez_ = highest(run, (-8, 30, -44, 12))
        view(run, (-8.0, 30.0, -44.0, 12.0), 32.0, "East's alps at true height, under the highest top Minecraft allows (PROPOSAL)",
             ["3/4 view from the south-west, 38 km across, NO vertical exaggeration. The bar stands on sea level under the summit. Red frame: y 2031. Grey frame: y 703.",
              f"East's summit {ez_:,.0f} m = y {y_of(ez_)}: {MC_TOP_Y - y_of(ez_)} blocks of air under y {MC_TOP_Y}. " + undecided],
             out / "c_east_alps_true_scale.jpg", from_deg=225.0,
             planes=[(MC_TOP_Y - SEA_Y, (190, 40, 40)), (OLD_TOP_Y - SEA_Y, (90, 90, 90))],
             bar=(ex_, ey_, ez_))
        view(run, (-88.0, -52.0, -2.0, 36.0), 32.0, "South-west's range at true height, under the highest top Minecraft allows (PROPOSAL)",
             ["3/4 view from the south-west, 36 km across, NO vertical exaggeration. The bar stands on sea level under the summit. Red frame: y 2031. Grey frame: y 703.",
              f"The map's highest point {sz:,.0f} m = y {y_of(sz)}: {head} blocks of air under y {MC_TOP_Y}. " + undecided],
             out / "c_southwest_range_true_scale.jpg", from_deg=225.0,
             planes=[(MC_TOP_Y - SEA_Y, (190, 40, 40)), (OLD_TOP_Y - SEA_Y, (90, 90, 90))],
             bar=(sx / 1000, sy / 1000, sz))
    if want("d"):
        peak, deep = section(run, (wx - 27.0, wy), (wx + 30.0, wy), out / "d_west_cross_section.jpg",
                             "A cut through West from west to east, over its summit (PROPOSAL)")
        print(f"section: summit {peak:.0f} m, deepest on the cut {deep:.0f} m")
    if want("f"):
        eye_view(run, (-77.5, -28.6), 100.0, out / "f_from_the_harbour.jpg", "From a boat in New Vanton's harbour basin, looking east at the range (PROPOSAL)",
                 ["Eye-level view at true scale, 70 degree field of view (Minecraft's default), drawn out to 16 km (the Distant Horizons view distance in the brief).",
                  "Built from the 64 m map, so the near ground is smooth: the finer levels will add the detail. The skyline is what counts here."])
        eye_view(run, (wx - 9.0, wy + 1.0), 85.0, out / "f_toward_wests_summit.jpg", "From the hills 9 km west of West's summit, looking at it (PROPOSAL)",
                 ["Eye-level view at true scale, 70 degree field of view, drawn out to 16 km.",
                  f"The summit stands at y {y_of(wz)}. Built from the 64 m map, so the near ground is smooth."])


if __name__ == "__main__":
    main()
