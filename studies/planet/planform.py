"""River planform study: before/after close views, the numbers per reach class, and real rivers at the same scale.

    python3 -m studies.planet.planform out/planet/L0_64_east_rivers.npz --out DIR

Needs the `_rivers.npz` and `_rivers.pkl` written by `python3 -m sim.rivers FILE east`, and the original FILE beside
them for the "before" views. Real rivers come from out/reference/<name>.npz (studies/reference/fetch.py).
"""
from __future__ import annotations

import argparse
import json
import pickle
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
OXB = np.array([0.30, 0.56, 0.77])
BARC = np.array([0.90, 0.86, 0.70])


# ---------------------------------------------------------------------------------------------- metrics
def reach_metrics(x, y, b, n_ox=0):
    """Sinuosity, wavelength / width and belt / width of one reach of centreline (metres)."""
    bm = float(np.median(b))
    x, y = R.resample(x, y, 0.5 * bm)
    L = R.length(x, y)
    sig = max(6.0 * bm / max(np.median(np.hypot(np.diff(x), np.diff(y))), 1e-6), 3.0)
    ax, ay = ndi.gaussian_filter1d(x, sig, mode="nearest"), ndi.gaussian_filter1d(y, sig, mode="nearest")   # the valley axis
    va = R.length(ax, ay)
    chord = float(np.hypot(x[-1] - x[0], y[-1] - y[0]))
    valley = max(va, chord, 1.0)
    nx_, ny_ = R.normals(ax, ay)
    off = (x - ax) * nx_ + (y - ay) * ny_
    belt = (np.percentile(off, 97) - np.percentile(off, 3)) + bm
    C = ndi.gaussian_filter1d(R.curvature(x, y), 2.0)
    inf = np.flatnonzero(np.diff(np.sign(C)) != 0)                           # inflections; two per wavelength
    if len(inf) >= 3:
        lam = 2 * float(np.median(np.hypot(np.diff(x[inf]), np.diff(y[inf]))))
    else:
        lam = np.nan
    return dict(sinuosity=L / valley, lam_w=lam / bm, belt_w=belt / bm, width=bm, km=valley / 1000, oxbows_10km=n_ox / max(valley / 1e4, 1e-6))


def ours(prod, min_km=3.0):
    """Metrics per reach class: runs of nodes of one kind at least `min_km` long."""
    rows = {}
    ox = np.array([[np.mean(o["x"]), np.mean(o["y"])] for o in prod["oxbows"]]) if prod["oxbows"] else np.zeros((0, 2))
    for s in prod["streams"]:
        k = s["kind"]
        if len(k) < 10:
            continue
        lab = np.r_[0, np.cumsum(k[1:] != k[:-1])]
        for r in np.unique(lab):
            ix = np.flatnonzero(lab == r)
            x, y, b = s["x"][ix], s["y"][ix], s["b"][ix]
            if R.length(x, y) < min_km * 1000:
                continue
            n_ox = 0
            if len(ox):
                t = cKDTree(np.c_[x, y])
                d, _ = t.query(ox)
                n_ox = int((d < 6 * np.median(b)).sum())
            m = reach_metrics(x, y, b, n_ox)
            rows.setdefault(k[ix[0]], []).append(m)
    return rows


def summarise(rows):
    out = {}
    for k, ms in rows.items():
        km = np.array([m["km"] for m in ms])
        g = lambda key: float(np.nansum([m[key] * m["km"] for m in ms if np.isfinite(m[key])]) / max(sum(m["km"] for m in ms if np.isfinite(m[key])), 1e-9))
        out[k] = dict(reaches=len(ms), km=float(km.sum()), width=g("width"), sinuosity=g("sinuosity"), lam_w=g("lam_w"), belt_w=g("belt_w"),
                      oxbows_10km=g("oxbows_10km"))
    return out


# ---------------------------------------------------------------------------------------------- real rivers
def real_centreline(h, cell, a, b):
    """The river through a real DEM: the least-cost path between two points (pixel row, col) over ground height
    above the local valley floor. Water surfaces in the DEM are flat and lowest, so the path keeps to the channel."""
    from skimage.graph import route_through_array
    floor = ndi.minimum_filter(h, int(1500 / cell) | 1)
    floor = ndi.uniform_filter(floor, int(1500 / cell) | 1)
    cost = 0.2 + np.clip(h - floor, 0, None) ** 2
    p, _ = route_through_array(cost, a, b, fully_connected=True, geometric=True)
    p = np.array(p, float)
    x, y = ndi.gaussian_filter1d(p[:, 1] * cell, 2), ndi.gaussian_filter1d(p[:, 0] * cell, 2)
    return x, y


REAL = {   # name: (start, end as fractions of the frame (row, col), channel width m, class, note)
    "allier_moulins": ((0.0, 0.5), (1.0, 0.5), 120, "meandering", "Allier near Moulins, free meanders"),
    "tisza": ((0.0, 0.45), (1.0, 0.4), 150, "meandering", "Tisza on the Great Plain (partly regulated)"),
    "mississippi_lower": ((0.0, 0.45), (1.0, 0.4), 900, "meandering", "lower Mississippi, form only"),
    "loire_middle": ((0.33, 0.0), (0.17, 1.0), 300, "transitional", "Loire near Tours, sandy bars"),
    "tagliamento": ((0.0, 0.3), (1.0, 0.3), 800, "braided", "Tagliamento, braided gravel plain"),
}


def real_metrics(log=print):
    rows = {}
    for name, (a, b, w, kind, note) in REAL.items():
        f = REF / f"{name}.npz"
        if not f.exists():
            continue
        d = np.load(f)
        h, cell = d["height"].astype(np.float64), float(d["cell_m"])
        ny, nx = h.shape
        pa = (int(a[0] * (ny - 1)), int(a[1] * (nx - 1)))
        pb = (int(b[0] * (ny - 1)), int(b[1] * (nx - 1)))
        # snap the ends to the lowest ground on their edge, within the frame's middle half
        def snap(p):                                                        # the lowest ground on the frame edge near the given point
            r, c = p
            k = int(0.12 * max(ny, nx))
            if r in (0, ny - 1):
                lo = max(c - k, 0)
                return (r, lo + int(np.argmin(h[r, lo: c + k])))
            lo = max(r - k, 0)
            return (lo + int(np.argmin(h[lo: r + k, c])), c)
        x, y = real_centreline(h, cell, snap(pa), snap(pb))
        m = reach_metrics(x, y, np.full(len(x), float(w)))
        m.update(kind=kind, note=note)
        rows[name] = m
        rows[name]["_line"] = (x / cell, y / cell)
        log(f"  {name:18s} sinuosity {m['sinuosity']:.2f}  wavelength/width {m['lam_w']:.1f}  belt/width {m['belt_w']:.1f}  ({note})")
    return rows


# ---------------------------------------------------------------------------------------------- pictures
def after_img(prod, h, box, px):
    o = R.paint(prod, h, box, px)
    g = o["h"]
    ny0, nx0 = h.shape
    dx, X0, Z0 = prod["dx"], prod["x0"], prod["z0"]
    ys = box[2] + (np.arange(g.shape[0]) + 0.5) * px
    xs = box[0] + (np.arange(g.shape[1]) + 0.5) * px
    sea = g <= 0.0
    oc = prod.get("_ocean")
    if oc is not None:
        sea = ndi.map_coordinates(oc.astype(np.float32), np.meshgrid((ys - Z0) / dx - 0.5, (xs - X0) / dx - 0.5, indexing="ij"), order=1) > 0.5
    img = maps.relief(g, sea, px, top=1900)
    wet = np.isfinite(o["water"]) & ~sea
    img[wet & (o["cls"] == R.OXBOW)] = OXB
    img[wet & (o["cls"] != R.OXBOW)] = WATER
    img[(o["cls"] == R.BRAIDPLAIN) & ~sea & ~wet] = img[(o["cls"] == R.BRAIDPLAIN) & ~sea & ~wet] * 0.3 + BARC * 0.7
    img[(o["cls"] == R.BAR) & ~sea] = BARC
    lake = prod.get("_lake")
    if lake is not None:
        lk = ndi.map_coordinates(lake.astype(np.float32), np.meshgrid((ys - Z0) / dx - 0.5, (xs - X0) / dx - 0.5, indexing="ij"), order=1) > 0.5
        img[lk & ~sea & ~wet] = OXB
    return np.clip(img, 0, 1), o


def before_img(r, box, px):
    return old.draw(r, (box[0] / 1000, box[1] / 1000, box[2] / 1000, box[3] / 1000), px, 2.0)


def real_img(name, km_w, km_h):
    d = np.load(REF / f"{name}.npz")
    h, cell = d["height"].astype(np.float64), float(d["cell_m"])
    ny, nx = h.shape
    wy, wx = int(km_h * 1000 / cell), int(km_w * 1000 / cell)
    r0, c0 = max(0, (ny - wy) // 2), max(0, (nx - wx) // 2)
    h = h[r0: r0 + wy, c0: c0 + wx]
    sea = h <= 0.2
    floor = ndi.minimum_filter(h, int(1500 / cell) | 1)
    img = maps.relief(h, sea, cell, top=max(400.0, float(h.max())))
    flat = (np.abs(ndi.uniform_filter(h, 3) - h) < 0.15) & (h - ndi.uniform_filter(floor, int(1500 / cell) | 1) < 0.6) & ~sea
    flat = ndi.binary_opening(flat, iterations=1)
    img[flat] = img[flat] * 0.5 + WATER * 0.5                               # the flat water surfaces in the DEM, tinted
    return np.clip(img, 0, 1), (r0, c0, cell)


def pick_views(prod, r, kept):
    """Places on our map for the close views, chosen from the network: (title, centre x, z in m, km across)."""
    st = prod["streams"]
    trunk = st[0]
    views = []
    mx, my = trunk["x"][-1], trunk["y"][-1]
    views.append(("biggest mouth", mx, my, 10.0))
    best = None
    for s in st:                                                             # the longest meandering run
        k = s["kind"]
        lab = np.r_[0, np.cumsum(k[1:] != k[:-1])]
        for v in np.unique(lab):
            ix = np.flatnonzero(lab == v)
            if k[ix[0]] == "meandering":
                L = R.length(s["x"][ix], s["y"][ix])
                if best is None or L > best[0]:
                    best = (L, s["x"][ix[len(ix) // 2]], s["y"][ix[len(ix) // 2]], float(np.median(s["b"][ix])))
    if best:
        views.append(("lowland meandering reach", best[1], best[2], 10.0))
    best = None
    for s in st:                                                             # mountain front: where a steep reach meets a gentle one
        k = s["kind"]
        for i in range(1, len(k)):
            if k[i - 1] in ("braided", "straight") and k[i] in ("meandering", "transitional"):
                if best is None or s["b"][i] > best[0]:
                    best = (s["b"][i], s["x"][i], s["y"][i])
    if best:
        views.append(("mountain front", best[1], best[2], 8.0))
    if prod["deltas"]:
        d = prod["deltas"][0]
        ex = np.mean([br["x"][-1] for br in d["branches"]]); ey = np.mean([br["y"][-1] for br in d["branches"]])
        views.append(("delta", 0.5 * (d["apex"][0] + ex), 0.5 * (d["apex"][1] + ey), 12.0))
    else:
        mouths = [s for s in st if s["mouth"]]
        if kept is not None and mouths:
            K = R.Raster(kept, prod["dx"], prod["x0"], prod["z0"])
            s = max(mouths, key=lambda s: float(K(s["x"][-1:], s["y"][-1:])[0]) * 1000 + float(s["b"][-1]) / 1000)
            views.append(("the delta coast's mouth (no delta built)", s["x"][-1], s["y"][-1], 10.0))
    return views


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("file")
    ap.add_argument("--before")
    ap.add_argument("--out", required=True)
    ap.add_argument("--kept")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    f = Path(a.file)
    prod = pickle.load(open(f.with_suffix(".pkl"), "rb"))
    d = np.load(f)
    before = a.before or str(f).replace("_rivers.npz", ".npz")
    d0 = np.load(before)
    h0 = d0["h"]
    prod["_ocean"] = d0["ocean"]
    prod["_lake"] = (~d0["ocean"]) & (d0["surf"] - d0["h"] > 1.0)
    kept = np.load(a.kept) if a.kept else None
    r = old.load(before)
    r["_down"] = old.downstream(r)

    print("our rivers, per reach class (weighted by length):")
    ourrows = summarise(ours(prod))
    for k, m in ourrows.items():
        print(f"  {k:13s} {m['reaches']:3d} reaches {m['km']:6.1f} km  width {m['width']:5.0f} m  sinuosity {m['sinuosity']:.2f}  "
              f"wavelength/width {m['lam_w']:5.1f}  belt/width {m['belt_w']:5.1f}  oxbows/10km {m['oxbows_10km']:.1f}")
    print("real rivers, measured the same way on the DEM:")
    realrows = real_metrics()
    json.dump(dict(ours=ourrows, real={k: {kk: v for kk, v in m.items() if not kk.startswith("_")} for k, m in realrows.items()}),
              open(out / "planform_metrics.json", "w"), indent=1)

    # sheet 1: before / after close views
    views = pick_views(prod, r, kept)
    fig, ax = plt.subplots(len(views), 2, figsize=(14, 6.4 * len(views)), dpi=110, squeeze=False)
    fig.patch.set_facecolor("#f6f1e7")
    for i, (name, cx, cy, km) in enumerate(views):
        hw, hh = km * 500, km * 400
        box = (cx - hw, cx + hw, cy - hh, cy + hh)
        px = 8.0 if km > 9 else 6.0
        ax[i][0].imshow(before_img(r, box, px), interpolation="lanczos")
        aimg, _ = after_img(prod, h0, box, px)
        ax[i][1].imshow(aimg, interpolation="lanczos")
        for j, t in enumerate(("before: the erosion model's 64 m flow path", "after: planform step (PROPOSAL)")):
            ax[i][j].set_title(f"{name}, {km:.0f} km across, {px:.0f} m/px - {t}", fontsize=10)
            ax[i][j].set_xticks([]); ax[i][j].set_yticks([])
    fig.suptitle("East: river planform before and after (PROPOSAL). Rivers drawn at true width.", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    fig.savefig(out / "east_before_after.jpg", pil_kwargs=dict(quality=88))
    plt.close(fig)

    # sheet 2: real against ours at the same km across
    pairs = [("allier_moulins", "lowland meandering reach", "Allier near Moulins (France)"),
             ("tisza", "lowland meandering reach", "Tisza, Great Hungarian Plain"),
             ("tagliamento", "mountain front", "Tagliamento below the Alps (Italy)"),
             ("rhone_delta", "delta", "Rhone delta, the Camargue (France)"),
             ("gironde", "biggest mouth", "Gironde estuary (France)")]
    vd = {v[0]: v for v in views}
    if "delta" not in vd:
        vd["delta"] = next((v for v in views if v[0].startswith("the delta coast")), views[0])
    rows = [p for p in pairs if (REF / f"{p[0]}.npz").exists() and p[1] in vd]
    fig, ax = plt.subplots(len(rows), 2, figsize=(14, 6.4 * len(rows)), dpi=110, squeeze=False)
    fig.patch.set_facecolor("#f6f1e7")
    for i, (ref, view, label) in enumerate(rows):
        name, cx, cy, _ = vd[view]
        km = 16.0 if ref in ("rhone_delta", "gironde") else 12.0
        img, _ = real_img(ref, km, km * 0.8)
        ax[i][0].imshow(img, interpolation="lanczos")
        ax[i][0].set_title(f"REAL: {label}, {km:.0f} km across (DEM; flat water tinted)", fontsize=10)
        hw, hh = km * 500, km * 400
        aimg, _ = after_img(prod, h0, (cx - hw, cx + hw, cy - hh, cy + hh), 10.0)
        ax[i][1].imshow(aimg, interpolation="lanczos")
        ax[i][1].set_title(f"OURS (PROPOSAL): East, {name}, {km:.0f} km across", fontsize=10)
        for j in (0, 1):
            ax[i][j].set_xticks([]); ax[i][j].set_yticks([])
    fig.suptitle("Real rivers beside ours at the same scale", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    fig.savefig(out / "east_vs_real.jpg", pil_kwargs=dict(quality=88))
    plt.close(fig)

    # sheet 3: the whole of East with the channels and belts
    ny, nx = h0.shape
    full = (prod["x0"], prod["x0"] + nx * prod["dx"], prod["z0"], prod["z0"] + ny * prod["dx"])
    o = R.paint(prod, h0, full, 32.0)
    sea = ndi.zoom(d0["ocean"].astype(np.float32), 2, order=1)[: o["h"].shape[0], : o["h"].shape[1]] > 0.5
    img = maps.relief(o["h"], sea, 32.0, top=1900)
    cls = o["cls"]
    img[(cls == R.FLOODPLAIN) & ~sea] = img[(cls == R.FLOODPLAIN) & ~sea] * 0.6 + np.array([0.85, 0.82, 0.55]) * 0.4
    img[np.isfinite(o["water"]) & ~sea] = WATER
    maps.save(np.clip(img, 0, 1), out / "east_planform_whole.jpg", "East: river planform (PROPOSAL)", km_per_px=0.032,
              note="Channels at 32 m per pixel (narrow ones fade), meander belts and floodplains tinted sand")
    print("wrote", out)


if __name__ == "__main__":
    main()
