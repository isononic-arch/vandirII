"""Study of the deep sea floor squeeze (PROPOSAL): curves, surviving relief per place, slopes, the generator join, pictures.

    python3 -m studies.seafloor.squeeze [out/planet/L0_64.npz] [--out out/squeeze]

Reads a finished whole-map run and config/world.yaml (`vertical.squeeze`); changes nothing. The squeeze itself is
render/seafloor.py. Positions are world km, x east, y south.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LightSource
from scipy import ndimage as ndi

from render import seafloor

ROOT = Path(__file__).resolve().parents[2]
CURVES = ["tanh", "softlog", "relief"]
COLOURS = {"true": "#333333", "tanh": "#d1495b", "softlog": "#edae49", "relief": "#00798c"}

# Section lines (km), from a to b, through any "via" points (a fjord's winding axis, traced from a least-cost route).
PLACES = {
    "fjord": dict(name="Fjord basin, west coast of North", a=(-83.6, -60.5), b=(-72.3, -61.41),
                  via=[(-82.5, -60.0), (-81.4, -59.87), (-80.0, -59.62), (-78.4, -59.87), (-77.4, -60.64), (-75.4, -60.83),
                       (-74.3, -61.66)]),
    "shelf": dict(name="Shelf edge and slope off East", a=(62.0, -10.0), b=(90.0, -10.0)),
    "strait": dict(name="Strait between North and West", a=(-75.0, -52.0), b=(-75.0, -40.0)),
    "inner": dict(name="Floor of the inner sea", a=(-45.0, -5.0), b=(-8.0, -5.0)),
    "seamount": dict(name="Seamount south of the outer ring", a=(-12.0, 110.8), b=(6.0, 110.8)),
    "bank": dict(name="Drowned bank in the atoll trail", a=(80.0, 63.0), b=(98.0, 63.0)),
    "atoll": dict(name="Atoll outer slope, atoll trail", a=(84.5, 78.5), b=(94.0, 78.5)),
    "trench": dict(name="Trench outside the outer ring", a=(10.0, 88.0), b=(10.0, 120.0)),
}
SECTION_PICS = ["fjord", "shelf", "seamount", "trench"]


class Map:
    def __init__(self, path):
        d = np.load(path)
        self.h = d["h"].astype(np.float32)
        self.ocean = d["ocean"].astype(bool)
        self.dx, self.x0, self.z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
        self.depth = np.where(self.ocean, -self.h, 0.0).astype(np.float32)

    def rc(self, x_km, y_km):
        return (np.asarray(y_km) * 1000 - self.z0) / self.dx - 0.5, (np.asarray(x_km) * 1000 - self.x0) / self.dx - 0.5

    def section(self, p):
        """Distance along the line (km) and floor height (m) every 32 m."""
        pts = np.array([p["a"], *p.get("via", []), p["b"]], float)
        seg = np.hypot(*np.diff(pts, axis=0).T)
        cum = np.concatenate([[0.0], np.cumsum(seg)])
        s = np.linspace(0, cum[-1], int(cum[-1] * 1000 / (self.dx / 2)) + 1)
        x, y = np.interp(s, cum, pts[:, 0]), np.interp(s, cum, pts[:, 1])
        return s, ndi.map_coordinates(self.h, self.rc(x, y), order=1)


def feature(key, s, d):
    """(label, shallow depth, deep depth) of the place's own landform along its section; d is depth, positive down."""
    w = np.where(d > 0, d, np.nan)
    if key == "fjord":    # the shallowest sill in the outer third (land counts as 0 m), then the deepest basin inside it
        d0 = np.where(np.isnan(w), 0.0, w)
        j = int(np.argmin(d0[: len(d0) // 3]))
        return "basin below sill", float(d0[j]), float(np.max(d0[j:]))
    if key == "shelf":    # shelf break (first point past 100 m steeper than 4.5 degrees) to the foot of the slope (first
        sl = np.degrees(np.arctan(np.abs(np.gradient(d, s * 1000))))   # point past 900 m gentler than 2 degrees)
        j = int(np.argmax((d > 100) & (sl > 4.5)))
        k = j + int(np.argmax((d[j:] > 900) & (sl[j:] < 2.0)))
        return "slope foot below shelf break", float(d[j]), float(d[k])
    if key == "strait":   # channel axis below the shallower shelf rim
        return "channel below West's shelf", float(np.nanpercentile(w, 5)), float(np.nanmax(w))
    if key == "inner":
        return "floor range (5th to 95th %)", float(np.nanpercentile(w, 5)), float(np.nanpercentile(w, 95))
    if key in ("seamount", "bank"):   # summit above the median floor around it
        return "summit above surrounding floor", float(np.nanmin(w)), float(np.nanmedian(w))
    if key == "atoll":    # reef rim to the floor 5 km out
        k = int(np.searchsorted(s, s[np.nanargmin(np.where(s > 1.0, w, np.nan))] + 5.0))
        return "floor 5 km out below reef rim", float(np.nanmin(np.where(s > 1.0, w, np.nan))), float(w[min(k, len(w) - 1)])
    if key == "trench":   # trench axis below the abyssal floor beyond it (last 6 km)
        return "trench axis below abyss beyond", float(np.nanmedian(w[s > s[-1] - 6])), float(np.nanmax(w))
    raise KeyError(key)


def steepest(s, g):
    """Steepest slope (degrees) along a profile of floor height in metres or blocks, sampled at s km."""
    return float(np.degrees(np.arctan(np.nanmax(np.abs(np.gradient(g, s * 1000))))))


def place_table(m, cfg):
    rows = {}
    for key, p in PLACES.items():
        s, h = m.section(p)
        d = np.maximum(-h, 0.0)
        wet = d > 0
        lab, top, bot = feature(key, s, d)
        r = dict(name=p["name"], feature=lab, top_m=round(top), bottom_m=round(bot), true_relief=round(bot - top),
                 true_span=round(float(d[wet].max() - d[wet].min())), true_steepest=round(steepest(s[wet], -d[wet]), 1))
        for c in CURVES:
            g = seafloor.game_depth(d, cfg, c)
            gt, gb = seafloor.game_depth(np.array([top, bot]), cfg, c)
            r[c] = dict(relief=round(float(np.rint(gb) - np.rint(gt))), relief_exact=round(float(gb - gt), 1),
                        levels=int(len(np.unique(np.rint(g[wet])))), steepest=round(steepest(s[wet], -g[wet]), 1),
                        top_y=int(cfg["sea_level"] - np.rint(gt)), bottom_y=int(cfg["sea_level"] - np.rint(gb)))
        rows[key] = r
    return rows


def slopes(m, cfg):
    """Steepest squeezed floor slopes over the whole map at 64 m, by depth band, against the true slopes."""
    gy, gx = np.gradient(m.h, m.dx)
    true = np.hypot(gx, gy)
    d = m.depth
    out = {}
    bands = [(0, 60), (60, 200), (200, 1000), (1000, 1700)]
    for c in ["true"] + CURVES:
        if c == "true":
            g = true
        else:
            gd = seafloor.game_depth(d, cfg, c).astype(np.float32)
            gy, gx = np.gradient(gd, m.dx)
            g = np.hypot(gx, gy)
        o = {}
        for lo, hi in bands:
            sel = m.ocean & (d > lo) & (d <= hi)
            v = np.degrees(np.arctan(g[sel]))
            o[f"{lo}-{hi}"] = dict(p50=round(float(np.percentile(v, 50)), 2), p99=round(float(np.percentile(v, 99)), 1),
                                   max=round(float(v.max()), 1))
        out[c] = o
    return out


def storage(m, cfg, tile_px=8, tol=1):
    """Which 512 m tiles must be written, for a range of generator levels, on each curve.

    A tile is written when it holds land, a lake, or any floor whose rounded game depth is more than `tol` blocks
    shallower than the generator level ("shallow rule", the brief's). The strict rule also writes tiles with floor
    more than `tol` blocks deeper (so trenches keep their relief). Map edges are padded with generated sea.
    """
    ny, nx = m.h.shape
    ty, tx = ny // tile_px, nx // tile_px
    sl = (slice(0, ty * tile_px), slice(0, tx * tile_px))
    land = ~m.ocean[sl]
    dist = ndi.distance_transform_edt(m.ocean) * m.dx / 1000
    res = {}
    for c in CURVES:
        D = np.rint(seafloor.game_depth(m.depth[sl], cfg, c))
        D[land] = -999
        blk = lambda a, f: f(a.reshape(ty, tile_px, tx, tile_px), axis=(1, 3))
        shallowest, deepest = blk(D, np.min), blk(D, np.max)
        has_land = blk(land, np.any)
        rows = {}
        for G in range(100, 118):
            w_shallow = has_land | (shallowest < G - tol)
            w_strict = w_shallow | (deepest > G + tol)
            sea_tiles = ~has_land
            # the floor that the generator replaces: how far off its true squeezed depth it is put
            un = np.repeat(np.repeat(~w_shallow, tile_px, 0), tile_px, 1)
            off = np.abs(D[un] - G)
            # where the written floor must meet the generator: distance from land of the outermost written sea tile
            edge = w_shallow & ~ndi.binary_erosion(w_shallow, border_value=1) & sea_tiles
            ed = blk(dist[sl], np.max)[edge]
            rows[G] = dict(written_sea_shallow=round(float((w_shallow & sea_tiles).sum() / sea_tiles.sum()), 3),
                           written_sea_strict=round(float((w_strict & sea_tiles).sum() / sea_tiles.sum()), 3),
                           generated_off_p95=float(np.percentile(off, 95)) if off.size else 0.0,
                           generated_off_max=float(off.max()) if off.size else 0.0,
                           join_km_p50=round(float(np.median(ed)), 1) if ed.size else 0.0,
                           join_km_p95=round(float(np.percentile(ed, 95)), 1) if ed.size else 0.0,
                           true_depth_m=round(float(_inverse(G, cfg, c))))
        res[c] = rows
    return res


def fit_relief(m, cfg, abyss_m=1000.0, room_blocks=4.0, s0_m=25.0):
    """Knots for the relief curve: from the knee the slope eases from 1 (over about s0_m) into a share of the blocks
    proportional to the map's contour length per metre of depth (how much floor crosses each depth: the relief), down
    to abyss_m. The last room_blocks are left for the tail below abyss_m, which closes on the limit."""
    from scipy.ndimage import gaussian_filter1d
    from scipy.optimize import brentq
    k = float(cfg["knee_m"])
    r = seafloor.limit_blocks(cfg) - k
    gy, gx = np.gradient(m.h, m.dx)
    g = np.hypot(gx, gy)[m.ocean]
    dep = m.depth[m.ocean]
    edges = np.arange(k, abyss_m + 200.0, 20.0)
    w = gaussian_filter1d(np.histogram(dep, edges, weights=g)[0], 3)
    mid = (edges[:-1] + edges[1:]) / 2
    kd = np.array([60, 65, 70, 75, 80, 90, 100, 115, 130, 150, 175, 200, 250, 300, 400, 500, 600, 700, 800, 900, 1000.])
    kd = kd[kd <= abyss_m] - 60 + k
    x, ww = kd - k, np.interp(kd, mid, w / w.max())
    prof = lambda c: np.exp(-x / s0_m) + (1 - np.exp(-x / s0_m)) * c * ww
    used = lambda c: float((np.diff(kd) * (prof(c)[:-1] + prof(c)[1:]) / 2).sum()) - (r - room_blocks)
    sl = np.round(prof(brentq(used, 1e-6, 10.0)), 4)
    sl[0] = 1.0
    return [[int(a), float(b)] for a, b in zip(kd, sl)]


def _inverse(D, cfg, curve):
    lo, hi = 0.0, 1e6
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if seafloor.game_depth(mid, cfg, curve) < D else (lo, mid)
    return lo


# ---------------------------------------------------------------- pictures

def pic_curves(cfg, out):
    d = np.linspace(0, 1700, 3401)
    lim = seafloor.limit_blocks(cfg)
    fig, (a, b) = plt.subplots(1, 2, figsize=(15, 6.5), gridspec_kw=dict(width_ratios=[1.6, 1]))
    for ax, top in ((a, 1700), (b, 250)):
        ax.plot([0, min(top, 130)], [0, min(top, 130)], color="#999", lw=1, ls=":", label="no squeeze (1 block = 1 m)")
        for c in CURVES:
            ax.plot(d, seafloor.game_depth(d, cfg, c), color=COLOURS[c], lw=2.2, label=c)
        ax.axhline(lim, color="k", lw=1, ls="--")
        ax.axhline(127, color="#555", lw=1)
        ax.axhline(cfg["generator_depth_blocks"], color="#00798c", lw=1, ls="-.")
        ax.axvline(cfg["knee_m"], color="#888", lw=1, ls=":")
        ax.set_xlim(0, top)
        ax.set_ylim(130, 0)
        ax.set_xlabel("true depth (m)")
        ax.grid(alpha=0.3)
        sec = ax.secondary_yaxis("right", functions=(lambda v: cfg["sea_level"] - v, lambda y: cfg["sea_level"] - y))
        sec.set_ylabel("Minecraft y of the floor")
    a.set_ylabel("game depth (blocks below sea level y 63)")
    a.text(1690, lim + 3.6, f"limit {lim:.0f} blocks (floor surface y {cfg['sea_level'] - lim:.0f}; bedrock and rock below)",
           ha="right", fontsize=9)
    a.text(1690, 126, "world floor y -64", ha="right", fontsize=9)
    a.text(1690, cfg["generator_depth_blocks"] - 1.5, f"generator floor y {cfg['sea_level'] - cfg['generator_depth_blocks']}",
           ha="right", fontsize=9, color="#00798c")
    hist_d = pic_curves.hist
    ax2 = a.twinx()
    ax2.fill_between(hist_d[0], 0, hist_d[1], color="#4a6fa5", alpha=0.15, step="mid")
    ax2.set_ylim(0, hist_d[1].max() * 4)
    ax2.set_yticks([])
    a.text(1150, 96, "share of the sea\nat each depth", color="#4a6fa5", fontsize=9, ha="center")
    a.legend(loc="upper right", fontsize=10)
    a.set_title("Candidate squeezes of the sea floor (PROPOSAL)")
    b.set_title(f"Close-up: true to {cfg['knee_m']} m, then squeezed")
    fig.tight_layout()
    fig.savefig(out / "a_curves.png", dpi=110)
    plt.close(fig)


def pic_map(m, cfg, out, step=4):
    h = m.h[::step, ::step].astype(np.float64)
    oc = m.ocean[::step, ::step]
    d = np.where(oc, -h, 0.0)
    ext = [m.x0 / 1000, (m.x0 + m.h.shape[1] * m.dx) / 1000, (m.z0 + m.h.shape[0] * m.dx) / 1000, m.z0 / 1000]
    ls = LightSource(azdeg=315, altdeg=40)
    px = m.dx * step
    fig, axs = plt.subplots(2, 2, figsize=(18, 18))
    for ax, c in zip(axs.flat, ["true"] + CURVES):
        z = -d if c == "true" else -seafloor.game_depth(d, cfg, c)
        z = np.where(oc, z, 5.0)
        shade = ls.hillshade(z, vert_exag=6.0, dx=px, dy=px)
        rgb = np.array([0.55, 0.70, 0.85]) * (0.15 + 0.85 * shade[..., None])   # one tint: only the shading differs
        rgb[~oc] = [0.80, 0.78, 0.72]
        ax.imshow(rgb, extent=ext, interpolation="bilinear")
        ttl = "True sea floor (0 to 1,600 m)" if c == "true" else f"Squeezed: {c} (0 to 118 blocks)"
        ax.set_title(ttl + ", same light, 6x vertical exaggeration", fontsize=12)
        for p in PLACES.values():
            pts = np.array([p["a"], *p.get("via", []), p["b"]])
            ax.plot(pts[:, 0], pts[:, 1], color="#d1495b", lw=1.2)
        ax.tick_params(labelsize=8)
        ax.set_xlabel("world km east")
        ax.set_ylabel("world km south")
    fig.suptitle("Sea floor before and after the squeeze (PROPOSAL). Red lines: the measured sections", fontsize=15)
    fig.tight_layout()
    fig.savefig(out / "b_map_before_after.png", dpi=90)
    plt.close(fig)


def pic_blocks(m, cfg, out, step=2):
    """Floor y on each curve, with 5-block contours, and the tiles that must be written at the proposed generator level."""
    oc = m.ocean[::step, ::step]
    d = m.depth[::step, ::step].astype(np.float64)
    ext = [m.x0 / 1000, (m.x0 + m.h.shape[1] * m.dx) / 1000, (m.z0 + m.h.shape[0] * m.dx) / 1000, m.z0 / 1000]
    G, sea = int(cfg["generator_depth_blocks"]), cfg["sea_level"]
    ny, nx = m.h.shape
    ty, tx = ny // 8, nx // 8
    fig, axs = plt.subplots(1, 3, figsize=(27, 10), layout="constrained")
    for ax, c in zip(axs, CURVES):
        D = np.rint(seafloor.game_depth(d, cfg, c))
        y = np.where(oc, sea - D, np.nan)
        im = ax.imshow(y, extent=ext, cmap="viridis", vmin=sea - 118, vmax=sea, interpolation="nearest")
        xs = np.linspace(ext[0], ext[1], y.shape[1])
        ys = np.linspace(ext[3], ext[2], y.shape[0])
        ax.contour(xs, ys, np.where(oc, D, 0), levels=np.arange(60, 118, 5), colors="w", linewidths=0.3)
        # tiles written on the brief's rule: land, or floor more than one block shallower than the generator
        Df = np.rint(seafloor.game_depth(m.depth[: ty * 8, : tx * 8], cfg, c))
        Df[~m.ocean[: ty * 8, : tx * 8]] = -999
        w = Df.reshape(ty, 8, tx, 8).min(axis=(1, 3)) < G - 1
        ax.contour(np.linspace(ext[0], ext[1], tx), np.linspace(ext[3], ext[2], ty), w.astype(float), levels=[0.5],
                   colors="#d1495b", linewidths=1.2)
        land = np.where(oc, np.nan, 1.0)
        ax.imshow(land, extent=ext, cmap="Greys", vmin=0, vmax=2.5, interpolation="nearest")
        ax.set_title(f"{c}\nfloor y (white line every 5 blocks); red: edge of the written tiles, generator y {sea - G}",
                     fontsize=11)
        ax.set_xlabel("world km east")
        ax.set_ylabel("world km south")
    fig.colorbar(im, ax=axs, shrink=0.8, label="Minecraft y of the sea floor")
    fig.suptitle("Where the blocks go, and which sea tiles must be written (PROPOSAL)", fontsize=15)
    fig.savefig(out / "b2_floor_y_and_written_tiles.png", dpi=80, bbox_inches="tight")
    plt.close(fig)


def pic_sections(m, cfg, out):
    keys = SECTION_PICS
    fig, axs = plt.subplots(len(keys), 2, figsize=(18, 4.2 * len(keys)), gridspec_kw=dict(width_ratios=[1, 1]))
    sea = cfg["sea_level"]
    for row, key in zip(axs, keys):
        p = PLACES[key]
        s, h = m.section(p)
        d = np.where(h < 0, -h, 0.0)
        landy = np.where(h > 0, np.minimum(h, 400) + sea, np.nan)
        a, b = row
        a.fill_between(s, sea - d, -1700, color="#b9a88f")
        a.plot(s, sea - d, color="k", lw=1)
        a.fill_between(s, sea - d, sea, where=d > 0, color="#a8c8e8", alpha=0.6)
        a.plot(s, landy, color="#6b8e23", lw=1)
        a.axhline(-64, color="k", ls="--", lw=1)
        a.set_ylim(sea - max(200, d.max() * 1.08), sea + 60)
        a.set_title(f"{p['name']}: TRUE depth", fontsize=10)
        a.set_ylabel("Minecraft y if built true")
        for c in CURVES:
            g = seafloor.game_depth(d, cfg, c)
            b.plot(s, sea - np.rint(g), color=COLOURS[c], lw=1.6, drawstyle="steps-mid", label=c)
        b.axhline(sea, color="#4a6fa5", lw=1)
        b.axhline(-64, color="k", ls="--", lw=1)
        b.axhline(sea - seafloor.limit_blocks(cfg), color="#555", ls=":", lw=1)
        b.axhline(sea - cfg["generator_depth_blocks"], color="#00798c", ls="-.", lw=1)
        b.set_ylim(-68, sea + 8)
        b.set_title(f"{p['name']}: SQUEEZED, in whole blocks", fontsize=10)
        b.set_ylabel("Minecraft y")
        b.legend(fontsize=8, loc="lower right")
        for ax in row:
            ax.grid(alpha=0.3)
            ax.set_xlabel(f"km along the line from ({p['a'][0]:.1f}, {p['a'][1]:.1f}) to ({p['b'][0]:.1f}, {p['b'][1]:.1f})")
    fig.suptitle("Cross-sections: true floor (left) and squeezed floor (right). Dashed: world floor y -64; "
                 "dotted: the curves' limit; dash-dot: generator floor. Vertically exaggerated (PROPOSAL)", fontsize=12)
    fig.tight_layout()
    fig.savefig(out / "c_sections.png", dpi=90)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run", nargs="?", default=str(ROOT / "out" / "planet" / "L0_64.npz"))
    ap.add_argument("--out", default=str(ROOT / "out" / "squeeze"))
    ap.add_argument("--fit", action="store_true", help="print fitted relief knots for config/world.yaml and stop")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    cfg = seafloor.load()
    m = Map(a.run)
    if a.fit:
        print("relief_knots:", json.dumps(fit_relief(m, cfg)))
        return
    dep = m.depth[m.ocean]
    edges = np.arange(0, 1720, 20.0)
    pic_curves.hist = ((edges[:-1] + edges[1:]) / 2, np.histogram(dep, edges)[0] / dep.size)
    result = dict(sea_share_deeper_than_127=round(float((dep > 127).mean()), 3),
                  sea_share_deeper_than_knee=round(float((dep > cfg["knee_m"]).mean()), 3),
                  places=place_table(m, cfg), slopes=slopes(m, cfg), storage=storage(m, cfg))
    (out / "squeeze.json").write_text(json.dumps(result, indent=1))
    pic_curves(cfg, out)
    pic_sections(m, cfg, out)
    pic_map(m, cfg, out)
    pic_blocks(m, cfg, out)
    print(json.dumps(result["places"], indent=1))


if __name__ == "__main__":
    main()
