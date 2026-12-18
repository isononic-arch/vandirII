"""Pictures, realism numbers and the table for the tool comparison (studies/tools/compare.py).

    python3 -m studies.tools.compare report [--dx 8]

Writes into out/tools/: relief_<name>_<dx>.jpg (one per candidate, equal colour scale and equal hillshade),
sheet_<dx>.jpg (all candidates side by side: whole tile, a 4 km close-up, and the change from the start), real_<dx>.jpg
(the real yardsticks drawn the same way), numbers_<dx>.csv and table_<dx>.md.
"""

from __future__ import annotations

import csv
import json
from concurrent.futures import ProcessPoolExecutor

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage as ndi

from sim import maps
from studies.planet import metrics as mt
from studies.tools.compare import CANDIDATES, DT_YR, LABEL, OUT, T_YR, TAG, load_tile

TOP = 1650.0                                   # top of the colour scale, m: the same for every picture
ZOOM = (slice(1000, 1500), slice(500, 1000))   # the close-up at 8 m: rows, cols (4 x 4 km), scaled for other cell sizes
REAL = {"paparoa": "Real: Paparoa Range, NZ", "oregon_perpetua": "Real: Oregon Coast Range", "big_sur": "Real: Big Sur, California"}
KEYS = ["max_m", "hyp_integral", "slope_med", "slope_p90", "steep35", "flat5", "relief1_med", "dd_km_per_km2", "theta",
        "theta_scatter", "hack_h", "valley_spacing_km", "beta", "grid_bias", "gm_valley", "gm_ridge", "lin_valley_n3", "lin_ridge_n3", "sinks"]


def zoom_sl(dx):
    f = 8 / dx
    return tuple(slice(int(s.start * f), int(s.stop * f)) for s in ZOOM)


def sources(dx):
    t = load_tile(dx)
    out = {"start": (t["h"], t["ocean"])}
    for c in CANDIDATES:
        p = OUT / f"res_{c}_{dx}{TAG}.npz"
        if p.exists():
            out[c] = (np.load(p)["h"].astype(np.float64), t["ocean"])
    for name in REAL:
        p = OUT / f"real_{name}_8.npz"
        if p.exists():
            r = np.load(p)
            h, sea = r["h"].astype(np.float64), r["sea"]
            if dx != 8:
                f = dx // 8
                n = (h.shape[0] // f) * f
                h = h[:n, :n].reshape(n // f, f, n // f, f).mean((1, 3))
                sea = sea[:n, :n].reshape(n // f, f, n // f, f).mean((1, 3)) > 0.5
            out[name] = (h, sea)
    return out, t


def grid_bias(h, sea, dx):
    """How much more often slopes face one of the 8 grid directions (within 3 degrees) than chance: 1.0 = no bias.
    Measured from central-difference gradients on land steeper than 2 degrees, which are not tied to any router."""
    gy, gx = np.gradient(h, float(dx))
    m = ~sea & (np.hypot(gx, gy) > 0.035)
    a = np.degrees(np.arctan2(gy[m], gx[m])) % 45
    return float((np.minimum(a, 45 - a) <= 3).mean() / (6 / 45))


def measure(job):
    name, h, sea, dx = job
    mt.DX = float(dx)                            # the metrics module reads its cell size from this global
    F = mt.fields(h, sea)
    m, notes, _ = mt.tile_metrics(F, (slice(0, h.shape[0]), slice(0, h.shape[1])))
    land = F["land"]
    m["steep35"] = float((F["slope"][land] > 35).mean())
    m["grid_bias"] = grid_bias(h, sea, dx)
    m["sinks"] = F["sinks"]
    lines = {k: mt.straight_segments(v) for k, v in mt.line_masks(F).items()}
    m.update(mt.line_stats(lines, m["land_km2"]))
    m["notes"] = "; ".join(notes)
    return name, m


def pictures(src, t, dx):
    h0 = t["h"]
    imgs = {}
    for name, (h, sea) in src.items():
        img = maps.relief(np.where(sea, np.minimum(h, -0.5), h), sea, dx, top=TOP)
        imgs[name] = img
        label = LABEL.get(name) or REAL.get(name)
        plt.imsave(OUT / f"relief_{name}_{dx}{TAG}.jpg", img)
        del label
    cands = ["start"] + [c for c in CANDIDATES if c in src]
    zs = zoom_sl(dx)
    km = h0.shape[0] * dx / 1000
    fig, ax = plt.subplots(len(cands), 3, figsize=(15, 5 * len(cands)))
    for i, c in enumerate(cands):
        h = src[c][0]
        ax[i, 0].imshow(imgs[c], extent=[0, km, km, 0])
        ax[i, 0].add_patch(plt.Rectangle((zs[1].start * dx / 1000, zs[0].start * dx / 1000), 4, 4, fill=False, ec="r", lw=1.2))
        ax[i, 0].set_ylabel(LABEL[c], fontsize=13)
        ax[i, 1].imshow(imgs[c][zs], extent=[zs[1].start * dx / 1000, zs[1].stop * dx / 1000, zs[0].stop * dx / 1000, zs[0].start * dx / 1000])
        if c == "start":
            ax[i, 2].axis("off")
            ax[i, 2].text(0.05, 0.5, f"16 x 16 km of West at {dx} m per pixel\nupsampled from the 64 m whole-map run\n"
                          f"{T_YR:,.0f} years in steps of {DT_YR:,.0f} years\ncolour: 0 to {TOP:.0f} m, same for all\nred box: the close-up",
                          fontsize=13, va="center")
        else:
            dh = h - h0
            im = ax[i, 2].imshow(np.where(src[c][1], np.nan, dh), cmap="RdBu", vmin=-30, vmax=30, extent=[0, km, km, 0])
            ax[i, 2].set_title(f"change, m (blue = raised): mean {dh[~src[c][1]].mean():+.1f}", fontsize=10)
        for a in ax[i, :2]:
            a.set_xticks([]); a.set_yticks([])
    fig.colorbar(im, ax=ax[:, 2], shrink=0.3, label="m")
    ax[0, 0].set_title("whole tile, 16 km"); ax[0, 1].set_title("close-up, 4 km")
    fig.savefig(OUT / f"sheet_{dx}{TAG}.jpg", dpi=70, bbox_inches="tight", pil_kwargs={"quality": 88})
    plt.close(fig)
    reals = [r for r in REAL if r in src]
    if reals:
        fig, ax = plt.subplots(len(reals), 2, figsize=(10, 5 * len(reals)))
        ax = np.atleast_2d(ax)
        for i, r in enumerate(reals):
            ax[i, 0].imshow(imgs[r], extent=[0, km, km, 0]); ax[i, 0].set_ylabel(REAL[r], fontsize=13)
            ax[i, 1].imshow(imgs[r][zs]); ax[i, 1].set_xticks([]); ax[i, 1].set_yticks([])
        ax[0, 0].set_title("16 km, same colours and light"); ax[0, 1].set_title("close-up, 4 km")
        fig.savefig(OUT / f"real_{dx}.jpg", dpi=70, bbox_inches="tight", pil_kwargs={"quality": 88})
        plt.close(fig)


def network(dx):
    """Each candidate's own drainage (log of runoff-weighted area) over the close-up: D8 routers draw parallel
    grid-aligned rills on even slopes."""
    cands = [c for c in CANDIDATES if (OUT / f"res_{c}_{dx}{TAG}.npz").exists()]
    zs = zoom_sl(dx)
    fig, ax = plt.subplots(1, len(cands), figsize=(5 * len(cands), 5.4))
    for a, c in zip(np.atleast_1d(ax), cands):
        q = np.load(OUT / f"res_{c}_{dx}{TAG}.npz")["q"][zs]
        a.imshow(np.log10(np.maximum(q, 1.0)), cmap="Blues", vmin=np.log10(dx * dx), vmax=7.5)
        a.set_title(LABEL[c], fontsize=11)
        a.set_xticks([]); a.set_yticks([])
    fig.suptitle(f"Drainage on the 4 km close-up, {dx} m, {T_YR:,.0f} years (darker = more water)")
    fig.savefig(OUT / f"network_{dx}{TAG}.jpg", dpi=70, bbox_inches="tight", pil_kwargs={"quality": 88})
    plt.close(fig)


def report(dx: int = 8):
    src, t = sources(dx)
    pictures(src, t, dx)
    network(dx)
    with ProcessPoolExecutor(2) as ex:
        res = dict(ex.map(measure, [(n, h, s, dx) for n, (h, s) in src.items()]))
    rows = []
    for name, m in res.items():
        info = OUT / f"res_{name}_{dx}{TAG}.json"
        r = dict(source=name, label=LABEL.get(name) or REAL.get(name))
        if info.exists():
            j = json.loads(info.read_text())
            r.update(wall_s=round(j["wall_s"], 1), peak_rss_mb=round(j["peak_rss_mb"]), cell_steps_per_s=round(j["cell_steps_per_s"]))
        if name in CANDIDATES:
            h = src[name][0]
            dh = (h - t["h"])[~t["ocean"]]
            r.update(change_mean_m=round(float(dh.mean()), 2), change_p1_m=round(float(np.percentile(dh, 1)), 1),
                     change_p99_m=round(float(np.percentile(dh, 99)), 1))
        r.update({k: (round(float(m[k]), 3) if isinstance(m.get(k), (float, int, np.floating, np.integer)) else m.get(k)) for k in KEYS})
        r["notes"] = m["notes"]
        rows.append(r)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(OUT / f"numbers_{dx}{TAG}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, keys)
        w.writeheader()
        w.writerows(rows)
    show = ["label", "wall_s", "peak_rss_mb", "max_m", "slope_med", "slope_p90", "steep35", "relief1_med", "dd_km_per_km2", "theta",
            "hack_h", "beta", "grid_bias", "sinks", "change_mean_m"]
    lines = ["| " + " | ".join(show) + " |", "|" + "---|" * len(show)]
    for r in rows:
        lines.append("| " + " | ".join("" if r.get(k) is None else str(r.get(k)) for k in show) + " |")
    (OUT / f"table_{dx}{TAG}.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
