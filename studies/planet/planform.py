"""River planform study, from a planet file alone: before/after close views, the numbers per reach class, real rivers
at the same scale, and one sheet for Nick.

    python3 -m studies.planet.planform out/planet/L0_64.npz --out DIR [--land east]

The file must hold the river step's product (riv_* vectors and rasters, sim/rivers.py). "Before" is the erosion
kernel's own flow path (rebuilt from `recv` and `q`) on the ground before the step; "after" is painted from the
vectors. Real rivers come from out/reference/<name>.npz (studies/reference/fetch.py).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

from sim import maps
from sim import rivers as R
from studies.planet import rivers as old

REF = Path(__file__).resolve().parents[2] / "out" / "reference"
WATER = np.array([0.16, 0.42, 0.70])
LAKEC = np.array([0.30, 0.56, 0.77])
GRAVEL = np.array([0.86, 0.83, 0.74])
SAND = np.array([0.90, 0.86, 0.70])
MUD = np.array([0.62, 0.60, 0.50])
K = {k: i for i, k in enumerate(R.KINDS)}


# ---------------------------------------------------------------------------------------------- loading
class Result:
    def __init__(self, path, land=None):
        d = np.load(path)
        self.d = d
        self.dx, self.x0, self.z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
        self.h = d["h"].astype(np.float64)
        self.h_base = self.h - d["riv_dh"]
        self.h_pre = self.h_base - d["riv_base_dh"]
        self.ocean0 = d["riv_ocean0"] if "riv_ocean0" in d.files else d["ocean"]
        self.ocean = d["ocean"]
        self.lagoon = d["riv_lagoon"] if "riv_lagoon" in d.files else np.zeros(self.h.shape, bool)
        self.v = {k: d[k] for k in d.files if k.startswith("riv_")}
        self.geo = R.geometry(self.v)
        self.lines = R.lines_of(self.v)
        self.land = None
        if land is not None:
            self.land = d["land_id"] == list(d["lands"]).index(land)

    def on_land(self, x, y):
        if self.land is None:
            return True
        r, c = int((y - self.z0) / self.dx), int((x - self.x0) / self.dx)
        r, c = int(np.clip(r, 0, self.h.shape[0] - 1)), int(np.clip(c, 0, self.h.shape[1] - 1))
        return bool(self.land[max(r - 20, 0): r + 20, max(c - 20, 0): c + 20].any())

    def before(self):
        """The kernel's rivers for old.draw: flow and its downstream links on the ground before the step."""
        d = self.d
        h = self.h_pre.astype(np.float32)
        sea = self.ocean0 | (h <= 0)
        q = np.where(~sea, d["q"], 0.0).astype(np.float64)
        surf = d["surf"].astype(np.float32)
        r = dict(h=h, q=q, w=old.width_m(q), sea=sea, lake=~sea & (surf - h > 1.0) & (d["riv_dh"] == 0), dx=self.dx,
                 x0=self.x0 / 1000, z0=self.z0 / 1000, land_id=d["land_id"], lands=list(d["lands"]))
        r["_down"] = d["recv"].astype(np.int64) if "recv" in d.files else old.downstream(r)
        return r


# ---------------------------------------------------------------------------------------------- metrics
def reach_metrics(x, y, b, n_ox=0):
    """Sinuosity, wavelength / width and belt / width of one reach of centreline (metres)."""
    bm = float(np.median(b))
    x, y = R.resample(x, y, 0.5 * bm)
    L = R.length(x, y)
    sig = max(6.0 * bm / max(np.median(np.hypot(np.diff(x), np.diff(y))), 1e-6), 3.0)
    ax, ay = ndi.gaussian_filter1d(x, sig, mode="nearest"), ndi.gaussian_filter1d(y, sig, mode="nearest")   # the valley axis
    valley = max(R.length(ax, ay), float(np.hypot(x[-1] - x[0], y[-1] - y[0])), 1.0)
    nx_, ny_ = R.normals(ax, ay)
    off = (x - ax) * nx_ + (y - ay) * ny_
    belt = (np.percentile(off, 97) - np.percentile(off, 3)) + bm
    C = ndi.gaussian_filter1d(R.curvature(x, y), 2.0)
    inf = np.flatnonzero(np.diff(np.sign(C)) != 0)                           # inflections; two per wavelength
    lam = 2 * float(np.median(np.hypot(np.diff(x[inf]), np.diff(y[inf])))) if len(inf) >= 3 else np.nan
    return dict(sinuosity=L / valley, lam_w=lam / bm, belt_w=belt / bm, width=bm, km=valley / 1000, oxbows_10km=n_ox / max(valley / 1e4, 1e-6))


def runs(res, min_km=1.5):
    """Runs of one kind along every river line: (kind name, x, y, width, line)."""
    out = []
    for L in res.lines:
        k = L["kind"]
        if not set(np.unique(k).tolist()) <= {0, 1, 2, 3, 4, 10}:
            continue
        lab = np.r_[0, np.cumsum(k[1:] != k[:-1])]
        for r in np.unique(lab):
            ix = np.flatnonzero(lab == r)
            x, y = L["x"][ix], L["y"][ix]
            if len(ix) > 3 and R.length(x, y) >= min_km * 1000 and res.on_land(x[len(x) // 2], y[len(y) // 2]):
                out.append((R.KINDS[k[ix[0]]], x, y, L["width"][ix], L))
    return out


def ours(res):
    ox = [L for L in res.lines if L["kind"][0] == K["oxbow"]]
    oxc = np.array([[L["x"].mean(), L["y"].mean()] for L in ox]) if ox else np.zeros((0, 2))
    rows = {}
    for kind, x, y, b, _ in runs(res, 3.0):
        n_ox = int((cKDTree(np.c_[x, y]).query(oxc)[0] < 6 * np.median(b)).sum()) if len(oxc) else 0
        rows.setdefault(kind, []).append(reach_metrics(x, y, b, n_ox))
    out = {}
    for k, ms in rows.items():
        g = lambda key: float(np.nansum([m[key] * m["km"] for m in ms if np.isfinite(m[key])]) / max(sum(m["km"] for m in ms if np.isfinite(m[key])), 1e-9))
        out[k] = dict(reaches=len(ms), km=float(sum(m["km"] for m in ms)), width=g("width"), sinuosity=g("sinuosity"), lam_w=g("lam_w"),
                      belt_w=g("belt_w"), oxbows_10km=g("oxbows_10km"))
    return out


def real_centreline(h, cell, a, b):
    """The river through a real DEM: the least-cost path between two points over height above the valley floor."""
    from skimage.graph import route_through_array
    floor = ndi.uniform_filter(ndi.minimum_filter(h, int(1500 / cell) | 1), int(1500 / cell) | 1)
    cost = 0.2 + np.clip(h - floor, 0, None) ** 2
    p, _ = route_through_array(cost, a, b, fully_connected=True, geometric=True)
    p = np.array(p, float)
    return ndi.gaussian_filter1d(p[:, 1] * cell, 2), ndi.gaussian_filter1d(p[:, 0] * cell, 2)


REAL = {   # name: (start, end as fractions of the frame (row, col), channel width m, class, note)
    "allier_moulins": ((0.0, 0.5), (1.0, 0.5), 120, "meandering", "Allier near Moulins"),
    "tisza": ((0.0, 0.45), (1.0, 0.4), 150, "meandering", "Tisza, Great Hungarian Plain (partly regulated)"),
    "mississippi_lower": ((0.0, 0.45), (1.0, 0.4), 900, "meandering", "lower Mississippi, form only"),
    "loire_middle": ((0.33, 0.0), (0.17, 1.0), 300, "transitional", "Loire near Tours"),
    "tagliamento": ((0.0, 0.3), (1.0, 0.3), 800, "braided", "Tagliamento (one thread)"),
}


def real_metrics():
    rows = {}
    for name, (a, b, w, kind, note) in REAL.items():
        f = REF / f"{name}.npz"
        if not f.exists():
            continue
        d = np.load(f)
        h, cell = d["height"].astype(np.float64), float(d["cell_m"])
        ny, nx = h.shape

        def snap(p):                                                        # the lowest ground on the frame edge near the point
            r, c = int(p[0] * (ny - 1)), int(p[1] * (nx - 1))
            k = int(0.12 * max(ny, nx))
            if r in (0, ny - 1):
                lo = max(c - k, 0)
                return (r, lo + int(np.argmin(h[r, lo: c + k])))
            lo = max(r - k, 0)
            return (lo + int(np.argmin(h[lo: r + k, c])), c)
        x, y = real_centreline(h, cell, snap(a), snap(b))
        m = reach_metrics(x, y, np.full(len(x), float(w)))
        m.update(kind=kind, note=note)
        rows[name] = m
    return rows


# ---------------------------------------------------------------------------------------------- pictures
def after_img(res, box, px):
    o = R.paint(res.geo, res.h_base, res.dx, res.x0, res.z0, box, px, res.ocean, res.lagoon)
    g = o["h"]
    ys = box[2] + (np.arange(g.shape[0]) + 0.5) * px
    xs = box[0] + (np.arange(g.shape[1]) + 0.5) * px
    co = np.meshgrid((ys - res.z0) / res.dx - 0.5, (xs - res.x0) / res.dx - 0.5, indexing="ij")
    # the shoreline is the sea mask's own edge. (Testing the smoothed fine ground against zero drew a row of false
    # one-pixel islets beside every shallow shore, where the smoothing overshoots.)
    sea = ndi.map_coordinates(res.ocean.astype(np.float32), co, order=1) > 0.5
    img = maps.relief(g, sea, px, top=1900)
    cls = o["cls"]
    wet = np.isfinite(o["water"]) & ~sea
    land = ~sea & ~wet
    for k_, col, a in ((R.BRAIDPLAIN, GRAVEL, 0.75), (R.MUDFLAT, MUD, 0.6), (R.BAR, SAND, 0.9)):
        m = (cls == k_) & land
        img[m] = img[m] * (1 - a) + col * a
    img[wet & ((cls == R.OXBOW) | (cls == R.LAGOON))] = LAKEC
    img[wet & (cls != R.OXBOW) & (cls != R.LAGOON)] = WATER
    surf = ndi.map_coordinates(res.d["surf"].astype(np.float32), co, order=1)
    hb = ndi.map_coordinates(res.h.astype(np.float32), co, order=1)
    img[(surf - hb > 1.0) & land & (cls == 0)] = LAKEC                       # lakes the step kept
    return np.clip(img, 0, 1)


CENTRE = {"tagliamento": (0.5, 0.3)}                                         # crop centre (row, column share): the braid plain


def real_img(name, km_w, km_h):
    d = np.load(REF / f"{name}.npz")
    h, cell = d["height"].astype(np.float64), float(d["cell_m"])
    ny, nx = h.shape
    wy, wx = int(km_h * 1000 / cell), int(km_w * 1000 / cell)
    fr, fc = CENTRE.get(name, (0.5, 0.5))
    r0 = int(np.clip(fr * ny - wy / 2, 0, max(ny - wy, 0)))
    c0 = int(np.clip(fc * nx - wx / 2, 0, max(nx - wx, 0)))
    h = h[r0: r0 + wy, c0: c0 + wx]
    sea = h <= 0.2
    floor = ndi.minimum_filter(h, int(1500 / cell) | 1)
    img = maps.relief(h, sea, cell, top=max(400.0, float(h.max())))
    flat = (np.abs(ndi.uniform_filter(h, 3) - h) < 0.15) & (h - ndi.uniform_filter(floor, int(1500 / cell) | 1) < 0.6) & ~sea
    flat = ndi.binary_opening(flat, iterations=1)
    img[flat] = img[flat] * 0.5 + WATER * 0.5                               # the flat water surfaces in the DEM, tinted
    return np.clip(img, 0, 1)


def pick_views(res):
    """Places for the close views: key -> (title, centre x, z in m, km across)."""
    rs = runs(res, 1.5)
    views = {}
    best = lambda kind, key: max((r for r in rs if r[0] == kind), key=key, default=None)
    t = best("tidal", lambda r: float(np.median(r[3])))                       # the biggest river's tidal reach
    if t:
        i = len(t[1]) // 2
        views["estuary"] = ("biggest river's estuary", t[1][i], t[2][i], 16.0)
    m = best("meandering", lambda r: R.length(r[1], r[2]))
    if m:
        i = len(m[1]) // 2
        views["meander"] = ("lowland meandering reach", m[1][i], m[2][i], 10.0)
    pt = R.patches_of(res.d)
    pc = lambda p: (p["x0"] + 0.5 * p["h"].shape[1] * p["cell"], p["z0"] + 0.5 * p["h"].shape[0] * p["cell"])
    bp = [p for p in pt if p["kind"] == "braid"]
    if bp:
        p = max(bp, key=lambda p: np.isfinite(p["h"]).sum() * p["cell"] ** 2)
        views["braid"] = ("braided reach (cellular model)", *pc(p), 8.0)
    dp = [p for p in pt if p["kind"] == "delta"]
    if dp:
        p = max(dp, key=lambda p: (p["cls"] == 8).sum() * p["cell"] ** 2)
        built = np.argwhere(p["cls"] == 8)
        cy, cx = (built.mean(0) if len(built) else np.array(p["h"].shape) / 2) * p["cell"]
        views["delta"] = ("delta (cellular model)", p["x0"] + cx, p["z0"] + cy, 6.0)
    big = max((L for L in res.lines if L["kind"][0] in (0, 1, 2, 3, 10) and res.on_land(L["x"][-1], L["y"][-1])),
              key=lambda L: float(L["q"].max()), default=None)
    if big is not None:
        j = int(np.argmin(np.abs(R.arclen(big["x"], big["y"]) - (R.length(big["x"], big["y"]) - 3000))))
        views["mouth"] = ("biggest river's lower course and mouth", big["x"][j], big["y"][j], 10.0)
    return views


def box_of(cx, cy, km):
    return (cx - km * 500, cx + km * 500, cy - km * 400, cy + km * 400)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("file")
    ap.add_argument("--out", required=True)
    ap.add_argument("--land")
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    res = Result(a.file, a.land)
    tag = a.tag or (a.land or Path(a.file).stem)
    print("ours, per reach class (weighted by length):")
    our = ours(res)
    for k, m in our.items():
        print(f"  {k:13s} {m['reaches']:3d} reaches {m['km']:6.1f} km  width {m['width']:5.0f} m  sinuosity {m['sinuosity']:.2f}  "
              f"wavelength/width {m['lam_w']:5.1f}  belt/width {m['belt_w']:5.1f}  oxbows/10km {m['oxbows_10km']:.1f}")
    real = real_metrics()
    print("real rivers, measured the same way:")
    for k, m in real.items():
        print(f"  {k:18s} sinuosity {m['sinuosity']:.2f}  wavelength/width {m['lam_w']:5.1f}  belt/width {m['belt_w']:5.1f}  ({m['note']})")
    json.dump(dict(ours=our, real=real), open(out / f"planform_metrics_{tag}.json", "w"), indent=1)

    views = pick_views(res)
    before = res.before()
    order = [k for k in ("mouth", "estuary", "meander", "braid", "delta") if k in views]
    if not order:
        print("no river 25 m or wider on this landmass")
        return
    fig, ax = plt.subplots(len(order), 2, figsize=(14, 6.4 * len(order)), dpi=100, squeeze=False)
    fig.patch.set_facecolor("#f6f1e7")
    for i, key in enumerate(order):
        name, cx, cy, km = views[key]
        box = box_of(cx, cy, km)
        ax[i][0].imshow(old.draw(before, tuple(v / 1000 for v in box), 8.0, 2.0), interpolation="lanczos")
        ax[i][1].imshow(after_img(res, box, 8.0), interpolation="lanczos")
        for j, t in enumerate(("before: the erosion model's 64 m flow path", "after: planform step (PROPOSAL)")):
            ax[i][j].set_title(f"{name}, {km:.0f} km across, at x {cx / 1000:.1f}, y {cy / 1000:.1f} km - {t}", fontsize=9)
            ax[i][j].set_xticks([]); ax[i][j].set_yticks([])
    fig.suptitle(f"{tag}: river planform before and after (PROPOSAL). Rivers at true width.", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    fig.savefig(out / f"{tag}_before_after.jpg", pil_kwargs=dict(quality=86))
    plt.close(fig)

    # the sheet for Nick: real river country beside ours at the same km across
    pairs = [("tisza", "meander", 12, "Tisza, Hungary", "Free meanders on a wide plain: loops grow, are cut off and leave oxbow lakes."),
             ("tagliamento", "braid", 12, "Tagliamento, Italy", "A steep gravel river leaving the mountains spreads into many threads round bars."),
             ("rhone_delta", "delta", 16, "Rhone delta (the Camargue), France", "A quiet sea keeps the river's sand: a plain pushed out to sea, lagoons, a smooth front."),
             ("gironde", "estuary", 16, "Gironde estuary, France", "A tidal mouth widens toward the sea between mud flats."),
             ("allier_moulins", "mouth", 12, "Allier near Moulins, France", "Our biggest river's lower course beside a real river of similar width.")]
    flat = {"tisza", "tagliamento", "allier_moulins"}                        # where the elevation data shows the river only as a flat strip
    rows = [p for p in pairs if (REF / f"{p[0]}.npz").exists() and p[1] in views]
    if rows:
        fig, ax = plt.subplots(len(rows), 2, figsize=(14, 6.2 * len(rows)), dpi=100, squeeze=False)
        fig.patch.set_facecolor("#f6f1e7")
        for i, (ref, key, km, label, line) in enumerate(rows):
            name, cx, cy, _ = views[key]
            ax[i][0].imshow(real_img(ref, km, km * 0.8), interpolation="lanczos")
            ax[i][0].set_title(f"REAL: {label}, {km} km across", fontsize=10)
            ax[i][1].imshow(after_img(res, box_of(cx, cy, km), 10.0), interpolation="lanczos")
            ax[i][1].set_title(f"OURS (PROPOSAL): {name}, {km} km across", fontsize=10)
            ax[i][0].set_xlabel(line + ("\n(The elevation data shows the river itself only as a flat strip, tinted blue; the valley form is what to compare.)"
                                        if ref in flat else ""), fontsize=10)
            for j in (0, 1):
                ax[i][j].set_xticks([]); ax[i][j].set_yticks([])
        fig.suptitle("Rivers: real places beside ours at the same scale (left: real elevation data, flat water tinted; right: ours)", fontsize=12)
        fig.tight_layout(rect=(0, 0, 1, 0.985))
        fig.savefig(out / f"{tag}_for_nick.jpg", pil_kwargs=dict(quality=86))
        plt.close(fig)
    print("views:", {k: (round(v[1] / 1000, 1), round(v[2] / 1000, 1)) for k, v in views.items()})
    print("wrote", out)


if __name__ == "__main__":
    main()
