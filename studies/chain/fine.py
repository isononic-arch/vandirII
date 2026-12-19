"""Pictures and measures for the 8 m surface chain (sim/tile_chain.py). PROPOSAL, 19 December 2026.

    python3 -m studies.chain.fine pictures out/fine/harbour_v3_fine.npz      # plant, soil, farmland maps of the tile
    python3 -m studies.chain.fine sidebyside out/fine/X_fine.npz OUT.jpg     # 64 m beside 8 m plant map
    python3 -m studies.chain.fine closeup out/fine/X_fine.npz OUT.jpg X Y KM # a close-up, KM wide, centred at X, Y
    python3 -m studies.chain.fine measure out/fine/X_fine.npz [OUT.json]     # treeline, aspect, openings, farmland
    python3 -m studies.chain.fine overlap A_fine.npz B_fine.npz              # two tiles where they overlap
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from matplotlib.colors import to_rgb
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[2]
PICS = ROOT / "studies" / "chain" / "pictures"

TREES = ("canopy",)          # tree cover is read from canopy


def veg_colours(names):
    from sim import tile_chain as T
    cfg = T.veg_cfg()
    return np.array([to_rgb(cfg["communities"][str(n)]["colour"]) for n in names], np.float32), cfg


def shade(h, dx, exag=1.0):
    gy, gx = np.gradient(np.maximum(h, 0) * exag, dx)
    az, alt = np.radians(315), np.radians(40)
    sl = np.arctan(np.hypot(gx, gy))
    asp = np.arctan2(-gx, gy)
    s = np.sin(alt) * np.cos(sl) + np.cos(alt) * np.sin(sl) * np.cos(az - asp)
    return np.clip(s, 0, 1)


def veg_rgb(d, sl=None, step=1):
    sl = sl or (slice(None), slice(None))
    mix = d["mix"][(slice(None),) + sl][:, ::step, ::step].astype(np.float32) / 250.0
    col, _ = veg_colours(d["names"])
    rgb = np.einsum("kyx,kc->yxc", mix, col)
    h = d["h"][sl][::step, ::step]
    oc = d["ocean"][sl][::step, ::step]
    s = shade(h, float(d["dx"]) * step)[..., None]
    img = np.clip(rgb * (0.55 + 0.6 * s), 0, 1)
    sea = np.array([0.30, 0.50, 0.72]) * (0.75 + 0.25 * np.clip(1 + h / 60.0, 0, 1))[..., None]
    img = np.where(oc[..., None], sea, img)
    if "riv_class" in d:
        rc = d["riv_class"][sl][::step, ::step] == 1
        img[rc] = [0.25, 0.45, 0.75]
    return img


def l0_veg_rgb(box_km, shape):
    """The 64 m plant map of the same box, read on to `shape` (nearest 64 m pixel, as it is)."""
    from sim import veg as VG
    v = VG.load(ROOT / "out" / "veg" / "veg_64.npz")
    l0 = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    dx, x0, z0 = 64.0, float(l0["x0"]), float(l0["z0"])
    r0, r1 = int((box_km[2] * 1000 - z0) // dx), int(np.ceil((box_km[3] * 1000 - z0) / dx))
    c0, c1 = int((box_km[0] * 1000 - x0) // dx), int(np.ceil((box_km[1] * 1000 - x0) / dx))
    ny, nx = v["shape"]
    rr, cc = np.divmod(v["flat"], nx)
    m = (rr >= r0) & (rr < r1) & (cc >= c0) & (cc < c1)
    col, _ = veg_colours(v["names"])
    rgb = np.zeros((r1 - r0, c1 - c0, 3), np.float32)
    rgb[rr[m] - r0, cc[m] - c0] = (v["mix"][:, m].astype(np.float32) / 250.0).T @ col
    h = l0["h"][r0:r1, c0:c1]
    oc = l0["ocean"][r0:r1, c0:c1]
    s = shade(h, dx)[..., None]
    img = np.clip(rgb * (0.55 + 0.6 * s), 0, 1)
    img = np.where(oc[..., None], np.array([0.30, 0.50, 0.72]), img)
    fy, fx = shape[0] / img.shape[0], shape[1] / img.shape[1]
    return ndi.zoom(img, (fy, fx, 1), order=0)


def legend(ax, d, sl=None, min_km2=0.05, cols=1):
    from matplotlib.patches import Rectangle
    col, cfg = veg_colours(d["names"])
    sl = sl or (slice(None), slice(None))
    land = ~d["ocean"][sl]
    km2 = float(d["dx"]) ** 2 / 1e6
    area = np.array([d["mix"][k][sl][land].astype(np.float64).sum() / 250 * km2 for k in range(len(d["names"]))])
    order = [k for k in np.argsort(-area) if area[k] >= min_km2]
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(len(order) + 1, 0)
    for i, k in enumerate(order):
        ax.add_patch(Rectangle((0, i + 0.2), 0.08, 0.7, color=col[k], ec="#444", lw=0.3))
        lab = cfg["communities"][str(d["names"][k])]["label"]
        ax.text(0.11, i + 0.55, f"{lab} ({area[k]:.1f} km²)", fontsize=7, va="center")


def _fig(w, h):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt, plt.figure(figsize=(w, h), dpi=110, facecolor="#f6f2e8")


def save_pair(fig, path, small=True):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, facecolor=fig.get_facecolor(), dpi=150)
    if small:
        from PIL import Image
        PICS.mkdir(parents=True, exist_ok=True)
        im = Image.open(path).convert("RGB")
        im.thumbnail((1600, 1600))
        im.save(PICS / (path.stem + ".jpg"), quality=82)


def extent(d, sl=None):
    dx = float(d["dx"]) / 1000
    x0, z0 = float(d["x0"]) / 1000, float(d["z0"]) / 1000
    ny, nx = d["h"].shape
    r0, r1, c0, c1 = 0, ny, 0, nx
    if sl is not None:
        r0, r1, c0, c1 = sl[0].start or 0, sl[0].stop or ny, sl[1].start or 0, sl[1].stop or nx
    return (x0 + c0 * dx, x0 + c1 * dx, z0 + r1 * dx, z0 + r0 * dx)


def sidebyside(path, out, title=None):
    d = np.load(path)
    step = max(1, d["h"].shape[0] // 1400)
    img8 = veg_rgb(d, step=step)
    ext = extent(d)
    box = (ext[0], ext[1], ext[3], ext[2])
    img64 = l0_veg_rgb(box, img8.shape[:2])
    plt, fig = _fig(19, 8.2)
    for i, (im, t) in enumerate([(img64, "64 m whole map (as it is)"), (img8, "8 m tile (this chain)")]):
        ax = fig.add_axes([0.01 + i * 0.395, 0.04, 0.385, 0.86])
        ax.imshow(im, extent=ext, interpolation="nearest" if i == 0 else "lanczos")
        ax.set_title(t, fontsize=11)
        ax.tick_params(labelsize=7)
    lg = fig.add_axes([0.80, 0.04, 0.19, 0.86])
    legend(lg, d, min_km2=0.2)
    fig.suptitle(title or f"Plants, 64 m beside 8 m: {Path(path).stem} (PROPOSAL)", fontsize=13, weight="bold", x=0.01, ha="left")
    save_pair(fig, out)
    plt.close(fig)


def closeup(path, out, x, y, km, title=None, note=""):
    d = np.load(path)
    dx = float(d["dx"]) / 1000
    x0, z0 = float(d["x0"]) / 1000, float(d["z0"]) / 1000
    r = int((y - km / 2 - z0) / dx), int((y + km / 2 - z0) / dx)
    c = int((x - km / 2 - x0) / dx), int((x + km / 2 - x0) / dx)
    sl = (slice(max(0, r[0]), r[1]), slice(max(0, c[0]), c[1]))
    img = veg_rgb(d, sl)
    plt, fig = _fig(14, 8.6)
    ax = fig.add_axes([0.01, 0.06, 0.62, 0.84])
    ax.imshow(img, extent=extent(d, sl), interpolation="lanczos")
    hh = d["h"][sl]
    e = extent(d, sl)
    ax.contour(np.linspace(e[0], e[1], hh.shape[1]), np.linspace(e[3], e[2], hh.shape[0]), np.where(d["ocean"][sl], np.nan, hh),
               levels=np.arange(50, 2000, 50), colors="k", linewidths=0.25, alpha=0.5)
    ax.tick_params(labelsize=7)
    ax.set_xlabel("world km east", fontsize=8)
    lg = fig.add_axes([0.65, 0.06, 0.34, 0.84])
    legend(lg, d, sl, min_km2=0.01)
    fig.suptitle(title or f"{km:g} km close-up at ({x}, {y})", fontsize=13, weight="bold", x=0.01, ha="left")
    fig.text(0.01, 0.015, note + " Contours every 50 m. PROPOSAL.", fontsize=8)
    save_pair(fig, out)
    plt.close(fig)


CAP_COL = {"water": "#4d8fc4", "arable_prime": "#1b6e20", "arable_good": "#4caf50", "arable_fair": "#b5d77a", "pasture": "#f0e08a",
           "rough_grazing": "#d6b77a", "forest_land": "#5b7f5b", "wetland": "#7fb7b0", "barren": "#9a958c"}


def farmland(path, out, title=None):
    d = np.load(path)
    names = [str(n) for n in d["capability_names"]]
    col = np.array([to_rgb(CAP_COL[n]) for n in names])
    step = max(1, d["h"].shape[0] // 1400)
    cap = d["capability"][::step, ::step]
    s = shade(d["h"][::step, ::step], float(d["dx"]) * step)[..., None]
    img = np.clip(col[cap] * (0.7 + 0.4 * s), 0, 1)
    img[d["ocean"][::step, ::step]] = [0.86, 0.89, 0.92]
    plt, fig = _fig(14, 9)
    ax = fig.add_axes([0.01, 0.05, 0.7, 0.86])
    ax.imshow(img, extent=extent(d), interpolation="nearest")
    ax.tick_params(labelsize=7)
    from matplotlib.patches import Rectangle
    lg = fig.add_axes([0.73, 0.05, 0.26, 0.86])
    lg.set_axis_off()
    land = ~d["ocean"]
    km2 = float(d["dx"]) ** 2 / 1e6
    lg.set_xlim(0, 1)
    lg.set_ylim(len(names) + 1, 0)
    for i, n in enumerate(names):
        a = (d["capability"][land] == i).sum() * km2
        lg.add_patch(Rectangle((0, i + 0.2), 0.08, 0.7, color=col[i], ec="#444", lw=0.3))
        lg.text(0.11, i + 0.55, f"{n.replace('_', ' ')}: {a:.1f} km² ({a / (land.sum() * km2):.1%})", fontsize=8, va="center")
    fig.suptitle(title or f"Land capability at 8 m: {Path(path).stem} (PROPOSAL)", fontsize=13, weight="bold", x=0.01, ha="left")
    save_pair(fig, out)
    plt.close(fig)


# ------------------------------------------------------------------------------------------------ measures
def tree_share(d):
    """Share of each cell under tree communities (communities with mature canopy at least 0.4), from the mix."""
    from sim import tile_chain as T
    cfg = T.veg_cfg()
    trees = np.array([cfg["communities"][str(n)].get("canopy", 0) >= 0.4 for n in d["names"]])
    return d["mix"][trees].astype(np.float32).sum(0) / 250.0


def treeline(d, mask, band=50):
    """Height where tree communities fall below half the ground (and below a fifth), by 50 m bands of ground under
    35 degrees (walls excluded), within mask."""
    ts = tree_share(d)
    h = d["h"]
    sl = d["drv_slope"].astype(np.float32)
    rows = []
    if not mask.any():
        return {"half": None, "fifth": None, "bands": rows}
    for lo in range(0, int(h[mask].max()) + band, band):
        m = mask & (h >= lo) & (h < lo + band) & (sl < 35)
        if m.sum() > 200:
            rows.append((lo + band / 2, float(np.mean(ts[m])), int(m.sum())))
    def where(th):
        for hh, s, _ in rows:
            if s < th:
                return hh
        return None
    return {"half": where(0.5), "fifth": where(0.2), "bands": rows}


def transition_km(share, land, dx, lo=0.3, hi=0.7, smooth_m=150.0):
    """Typical width of a belt edge: where a share is between lo and hi, (0.6 / its gradient per km), median and
    10th percentile, after smoothing out the 8 m patch noise."""
    s = ndi.gaussian_filter(share.astype(np.float32), smooth_m / dx)
    gy, gx = np.gradient(s, dx / 1000.0)
    g = np.hypot(gx, gy)
    m = land & (s > lo) & (s < hi) & (g > 1e-4)
    if m.sum() < 100:
        return None
    w = (hi - lo) / g[m]
    return {"median_km": round(float(np.median(w)), 2), "p10_km": round(float(np.percentile(w, 10)), 2), "cells": int(m.sum())}


def capability_64(box_km):
    s = np.load(ROOT / "out" / "soil" / "soil_64.npz")
    l0 = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    x0, z0 = float(l0["x0"]), float(l0["z0"])
    r0, r1 = int(round((box_km[2] * 1000 - z0) / 64)), int(round((box_km[3] * 1000 - z0) / 64))
    c0, c1 = int(round((box_km[0] * 1000 - x0) / 64)), int(round((box_km[1] * 1000 - x0) / 64))
    cap = s["capability"][r0:r1, c0:c1]
    land = ~l0["ocean"][r0:r1, c0:c1]
    names = [str(n) for n in s["capability_names"]]
    n = np.bincount(cap[land], minlength=len(names)) * 64 * 64 / 1e6
    return {k: round(float(v), 2) for k, v in zip(names, n)}, l0["rain"][r0:r1, c0:c1], land, cap


def measure(path) -> dict:
    d = np.load(path)
    land = ~d["ocean"]
    dx = float(d["dx"])
    km2 = dx * dx / 1e6
    names = [str(n) for n in d["names"]]
    res = {"tile": str(path), "land_km2": round(float(land.sum() * km2), 1)}
    ds = d["drv_dist_sea"].astype(np.float32)
    h = d["h"]
    # treeline on wet ground (rain over 1.2 m, where summer drought does not open the woods): the outer coast (within
    # 5 km of the sea) and the inner range (over 8 km from it)
    wet = land & (d["drv_rain"].astype(np.float32) > 1.2)
    for k, m in (("all", land), ("wet_all", wet), ("outer_coast_within_5km", wet & (ds < 5000)), ("inner_over_8km", wet & (ds > 8000))):
        t = treeline(d, m)
        res["treeline_" + k] = {"half_m": t["half"], "fifth_m": t["fifth"], "highest_ground_m": round(float(h[m].max()), 0) if m.any() else None}
    ts = tree_share(d)
    res["treeline_band_km"] = transition_km(ts, land & (h > 300), dx)
    # belts: the edge width of every community that covers at least 1 km2
    belts = {}
    for i, n in enumerate(names):
        a = d["mix"][i][land].astype(np.float64).sum() / 250 * km2
        if a >= 1.0:
            belts[n] = transition_km(d["mix"][i].astype(np.float32) / 250.0, land, dx)
    res["belt_edge_km"] = belts
    # slope facing: north (315-45) against south (135-225) faces steeper than 15 degrees, below 600 m
    asp = d["drv_aspect"].astype(np.float32)
    sl = d["drv_slope"].astype(np.float32)
    north = land & (sl > 15) & (h < 600) & ((asp > 315) | (asp < 45))
    south = land & (sl > 15) & (h < 600) & (asp > 135) & (asp < 225)
    fac = {}
    for k, m in (("north", north), ("south", south)):
        mixm = d["mix"][:, m].astype(np.float64).sum(1) / 250
        top = np.argsort(-mixm)[:4]
        fac[k] = {"cells": int(m.sum()), "alpha": round(float(d["drv_alpha"][m].astype(np.float32).mean()), 3),
                  "warmest_month_c": round(float(d["drv_tw"][m].astype(np.float32).mean()), 2),
                  "soil_water_deficit_m": round(float(d["drv_deficit"][m].astype(np.float32).mean()), 3),
                  "tree_share": round(float(ts[m].mean()), 3),
                  "top": {names[j]: round(float(mixm[j] / m.sum()), 3) for j in top}}
    res["slope_facing"] = fac
    # openings in the dry lowland: open communities on ground under 0.8 m of rain and 300 m
    rain = d["drv_rain"].astype(np.float32)
    dry = land & (rain < 0.8) & (h < 300)
    if dry.sum() > 1000:
        open_names = [n for n in ("oak_savanna", "camas_prairie", "meadow_prairie", "dehesa", "forest_steppe") if n in names]
        res["dry_lowland"] = {"km2": round(float(dry.sum() * km2), 1), "rain_median_m": round(float(np.median(rain[dry])), 2),
                              "open_share": {n: round(float(d["mix"][names.index(n)][dry].astype(np.float64).mean() / 250), 3) for n in open_names},
                              "tree_share": round(float(ts[dry].mean()), 3),
                              "river_woods_share": round(float(d["mix"][names.index("riparian_woodland")][dry].astype(np.float64).mean() / 250), 3)}
    # farmland: 8 m against the 64 m map on the same box
    capn = [str(n) for n in d["capability_names"]]
    c8 = np.bincount(d["capability"][land], minlength=len(capn)) * km2
    x0, z0 = float(d["x0"]) / 1000, float(d["z0"]) / 1000
    ny, nx = h.shape
    box = (x0, x0 + nx * dx / 1000, z0, z0 + ny * dx / 1000)
    c64, _, l64, _ = capability_64(box)
    tot64 = sum(c64.values())
    res["farmland"] = {"8m_km2": {k: round(float(v), 2) for k, v in zip(capn, c8)}, "64m_km2": c64,
                       "8m_share": {k: round(float(v / (land.sum() * km2)), 3) for k, v in zip(capn, c8)},
                       "64m_share": {k: round(v / tot64, 3) for k, v in c64.items()}}
    return res


def overlap(path_a, path_b) -> dict:
    """Do two 8 m tiles agree where they overlap? Same world grid, so cells line up one to one. Differences come
    only from the work areas (water fields and receivers near the box edges), never from the random draws, which
    are keyed on world position."""
    A, B = np.load(path_a), np.load(path_b)
    dx = float(A["dx"])
    ax0, az0, bx0, bz0 = (float(A["x0"]), float(A["z0"]), float(B["x0"]), float(B["z0"]))
    na, nb = A["h"].shape, B["h"].shape
    x0, x1 = max(ax0, bx0), min(ax0 + na[1] * dx, bx0 + nb[1] * dx)
    z0, z1 = max(az0, bz0), min(az0 + na[0] * dx, bz0 + nb[0] * dx)
    if x1 <= x0 or z1 <= z0:
        return {"overlap_km2": 0.0}
    def win(x0_, z0_):
        c, r = int(round((x0 - x0_) / dx)), int(round((z0 - z0_) / dx))
        return slice(r, r + int(round((z1 - z0) / dx))), slice(c, c + int(round((x1 - x0) / dx)))
    sa, sb = win(ax0, az0), win(bx0, bz0)
    land = (A["h"][sa] > 0) & (B["h"][sb] > 0) & ~A["ocean"][sa].astype(bool)
    na_, nb_ = list(A["names"]), list(B["names"])
    ma, mb = A["mix"][:, sa[0], sa[1]].astype(np.float32), B["mix"][:, sb[0], sb[1]].astype(np.float32)
    mb = mb[[nb_.index(n) for n in na_]]
    top_same = float((ma.argmax(0) == mb.argmax(0))[land].mean())
    l1 = float((np.abs(ma - mb).sum(0) / 500.0)[land].mean())      # half the summed share difference, 0 to 1
    cap_same = float((A["capability"][sa] == B["capability"][sb])[land].mean())
    soil_d = np.abs(A["soil_m"][sa].astype(np.float32) - B["soil_m"][sb].astype(np.float32))[land]
    dh = float(np.abs(A["h"][sa].astype(np.float32) - B["h"][sb].astype(np.float32))[land].max())
    return {"box_km": [round(x0 / 1000, 2), round(x1 / 1000, 2), round(z0 / 1000, 2), round(z1 / 1000, 2)],
            "land_km2": round(float(land.sum()) * dx * dx / 1e6, 1), "max_height_diff_m": round(dh, 2),
            "same_leading_community": round(top_same, 4), "mix_difference": round(l1, 4),
            "same_capability": round(cap_same, 4), "soil_depth_diff_m_median": round(float(np.median(soil_d)), 3),
            "soil_depth_diff_m_p99": round(float(np.percentile(soil_d, 99)), 3)}


def main(argv):
    cmd = argv[0]
    if cmd == "sidebyside":
        sidebyside(argv[1], argv[2])
    elif cmd == "closeup":
        closeup(argv[1], argv[2], float(argv[3]), float(argv[4]), float(argv[5]))
    elif cmd == "farmland":
        farmland(argv[1], argv[2])
    elif cmd == "measure":
        r = measure(argv[1])
        print(json.dumps(r, indent=1))
    elif cmd == "overlap":
        print(json.dumps(overlap(argv[1], argv[2]), indent=1))


if __name__ == "__main__":
    main(sys.argv[1:])
