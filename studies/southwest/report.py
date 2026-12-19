"""Measure a South-west 8 m tile against the real yardsticks and draw the comparison pictures (PROPOSAL).

    python3 -m studies.southwest.report NAME        (reads out/region/L1_NAME.npz and out/southwest/NAME_{lakes,lava,fans}.npz)

Writes out/southwest/NAME_report.json and pictures under studies/southwest/pictures/:
  NAME_64v8.jpg      the 64 m map beside the 8 m tile (as the regional pass gives it) and the finished ground
  NAME_surface.jpg   lava ages, salt lake, flats, old shorelines, lunette, fans
  NAME_oblique.jpg   a 3/4 view across the lakes to the shield
  NAME_real.jpg      6 x 6 km of ours beside 6 x 6 km of real places, same colours and scale
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage as ndi

from studies.southwest import pictures as PI
from studies.southwest.measure import measures, ravines, slope_deg
from studies.southwest.places import BY_NAME
from studies.southwest.real import load as load_real

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "southwest"
CLASSES = {"fresh (<2 ka)": (1, 2), "scoria cones": (7, 8), "lichen (2-20 ka)": (3,), "patchy soil (20-150 ka)": (4,), "soiled (150 ka-1 Ma)": (5,),
           "weathered (>1 Ma)": (6,)}
SMOOTH = 10.0   # ours is measured as a 25 m native model sees it (the yardsticks' native cells are 16 to 38 m, real.csv)
REAL_BY_CLASS = {"fresh (<2 ka)": ["kiholo", "timanfaya", "kau_desert", "fuencaliente"], "lichen (2-20 ka)": ["fuencaliente"],
                 "soiled (150 ka-1 Ma)": ["kohala_west", "reunion_west"], "weathered (>1 Ma)": ["famara", "tenerife_south"]}


def crop_km(a, x0, z0, dx, cx, cy, km):
    n = int(km * 1000 / dx)
    r, c = int((cy * 1000 - z0) / dx) - n // 2, int((cx * 1000 - x0) / dx) - n // 2
    return a[r:r + n, c:c + n]


def main(name):
    t = np.load(ROOT / "out" / "region" / f"L1_{name}.npz")
    lk = np.load(OUT / f"{name}_lakes.npz")
    lv = np.load(OUT / f"{name}_lava.npz")
    fa = np.load(OUT / f"{name}_fans.npz")
    dx, x0, z0 = int(t["dx"]), int(t["x0"]), int(t["z0"])
    oc = t["ocean"]
    h0 = t["h"].astype(np.float64)
    h = fa["h"].astype(np.float64)
    surf = lv["surface"]
    rep = dict(tile=name, by_class={}, real={}, lakes=json.loads((OUT / f"{name}_lakes.json").read_text()),
               fans=json.loads((OUT / f"{name}_fans.json").read_text()), lava=json.loads((OUT / f"{name}_lava.json").read_text()))
    # numbers per age class, before (the regional pass alone) and after
    fid = lv["flow_id"]
    margins = ndi.binary_dilation(ndi.maximum_filter(fid, 3) != ndi.minimum_filter(fid, 3), iterations=3)   # flow edges:
    for cname, ks in CLASSES.items():                                  # steps between flows, not gullies (the lead's review)
        m = np.isin(surf, ks) & ~ndi.binary_dilation(lk["basin"], iterations=10) & ~margins
        if m.sum() * dx * dx / 1e6 < 0.5:
            continue
        rep["by_class"][cname] = dict(before=measures(h0, oc, dx, m, smooth_m=SMOOTH), after=measures(h, oc, dx, m, smooth_m=SMOOTH),
                                      after_raw8m=measures(h, oc, dx, m),
                                      ravines=ravines(h, oc, dx, np.isin(surf, ks), smooth_m=SMOOTH))
    rows = json.loads((OUT / "real_measures.json").read_text()) if (OUT / "real_measures.json").exists() else {}
    if not rows:
        for p in BY_NAME:
            try:
                hr, sr = load_real(p)
            except FileNotFoundError:
                continue
            rows[p] = measures(hr, sr, 8.0)
        (OUT / "real_measures.json").write_text(json.dumps(rows, indent=1))
    rep["real"] = rows
    # fans: mean gradient of the fan surface
    fm = fa["fan_m"] > 1.0
    if fm.any():
        s = slope_deg(ndi.gaussian_filter(h, 2), dx)
        rep["fan_slope_deg"] = dict(median=round(float(np.median(s[fm])), 1), p10=round(float(np.percentile(s[fm], 10)), 1),
                                    p90=round(float(np.percentile(s[fm], 90)), 1), km2=round(float(fm.sum()) * dx * dx / 1e6, 2))
    (OUT / f"{name}_report.json").write_text(json.dumps(rep, indent=1, default=float))
    print(json.dumps({k: rep[k] for k in ("by_class", "fan_slope_deg") if k in rep}, indent=1, default=float))
    return rep


def pictures(name, oblique_box=None, real_pairs=()):
    from studies.planet.oblique import oblique
    t = np.load(ROOT / "out" / "region" / f"L1_{name}.npz")
    lk, lv, fa = (np.load(OUT / f"{name}_{k}.npz") for k in ("lakes", "lava", "fans"))
    dx, x0, z0 = int(t["dx"]), int(t["x0"]), int(t["z0"])
    oc = t["ocean"]
    h = fa["h"].astype(np.float64)
    ny, nx = h.shape
    ext = (x0 / 1000, (x0 + nx * dx) / 1000, (z0 + ny * dx) / 1000, z0 / 1000)
    img = PI.paint(h, dx, lv["surface"], oc, lk["lake"], lk["salt_flat"], lk["mud_flat"], lk["lunette"], lk["old_floor"] if "old_floor" in lk else None,
                   lv["ash_m"] if "ash_m" in lv else None)
    sp = OUT / f"{name}_springs.npz"
    if sp.exists():                                                      # oases: palms and wet ground round the springs
        oa = np.load(sp)["oasis"]
        img[oa] = np.array([0.30, 0.52, 0.22])
    fan = fa["fan_m"] > 1.0
    img[fan] = img[fan] * 0.55 + np.array([0.80, 0.72, 0.58]) * 0.45 * (0.4 + 0.8 * PI.shade(h, dx)[fan][:, None])
    # 1. 64 m beside 8 m beside finished
    L0 = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    d0 = int(L0["dx"])
    r0, c0 = (z0 - int(L0["z0"])) // d0, (x0 - int(L0["x0"])) // d0
    n0y, n0x = ny * dx // d0, nx * dx // d0
    h64 = L0["h"][r0:r0 + n0y, c0:c0 + n0x].astype(np.float64)
    o64 = L0["ocean"][r0:r0 + n0y, c0:c0 + n0x]
    top = float(np.percentile(h[~oc], 99.5))
    fig, ax = plt.subplots(1, 3, figsize=(24, 8.6), dpi=70)
    ax[0].imshow(PI.relief_plain(h64, d0, o64, top), extent=ext)
    ax[0].set_title("64 m whole map")
    ax[1].imshow(PI.relief_plain(t["h"].astype(float), dx, oc, top), extent=ext)
    ax[1].set_title("8 m regional pass, as merged (West's settings)")
    ax[2].imshow(PI.relief_plain(h, dx, oc, top), extent=ext)
    ax[2].set_title("8 m + lava ages, salt lakes, fans (PROPOSAL)")
    fig.suptitle(f"PROPOSAL - South-west tile {name}: 64 m beside 8 m (same colours; km, x east, y south)")
    fig.tight_layout()
    p = PI.PIC / f"{name}_64v8.jpg"
    fig.savefig(p, pil_kwargs=dict(quality=80))
    plt.close(fig)
    PI.shrink(p)
    # 2. surface map
    fig, ax = plt.subplots(figsize=(13, 12), dpi=75)
    ax.imshow(img, extent=ext)
    ax.contour(np.flipud(lk["shoreline"] > 0), [0.5], colors="#e0c56e", linewidths=0.5, extent=(ext[0], ext[1], ext[3], ext[2]))
    leg = [("fresh a'a <2 ka", PI.COL[1]), ("fresh pahoehoe", PI.COL[2]), ("lichen 2-20 ka", PI.COL[3]),
           ("patchy soil 20-150 ka", PI.COL[4]), ("soiled 150 ka-1 Ma", PI.COL[5]), ("weathered >1 Ma", PI.COL[6]),
           ("scoria cone", PI.COL[7]), ("spatter, rampart", PI.COL[8]), ("ash apron", PI.CINDER_BLACK), ("oasis (spring)", "#4d8538"),
           ("salt lake", PI.LAKE), ("salt flat", PI.SALT), ("mud flat", PI.MUD), ("grassed lunette", PI.DUNE), ("dry old lake bed", PI.OLD_BED),
           ("fan gravel", "#ccb894"), ("old shorelines", "#e0c56e")]
    for lab, c in leg:
        ax.plot([], [], "s", color=c, label=lab, ms=9)
    ax.legend(loc="lower left", fontsize=8, framealpha=0.85)
    ax.set_title(f"PROPOSAL - South-west {name}: surface by lava age, salt lake and flats, old shorelines, lunette, fans")
    fig.tight_layout()
    p = PI.PIC / f"{name}_surface.jpg"
    fig.savefig(p, pil_kwargs=dict(quality=80))
    plt.close(fig)
    PI.shrink(p)
    # 3. oblique
    if oblique_box:
        bx0, bx1, by0, by1 = oblique_box
        sl = (slice(int((by0 * 1000 - z0) / dx), int((by1 * 1000 - z0) / dx)), slice(int((bx0 * 1000 - x0) / dx), int((bx1 * 1000 - x0) / dx)))
        hh = h[sl]
        water = lk["lake"][sl] | oc[sl]
        topw = np.where(lk["lake"][sl], lk["surf"][sl], np.where(oc[sl], 0.0, hh))
        up = max(1, int(round(1600 / max(hh.shape))))                 # draw at least 1,600 px across
        z = lambda a, o=1: ndi.zoom(a, up, order=o) if up > 1 else a
        rgbz = np.stack([z(img[sl][..., i]) for i in range(3)], -1)
        im, _ = oblique(z(np.where(oc[sl], np.minimum(hh, -1), hh)), z(topw), rgbz, dx / up, from_deg=200.0, pitch_deg=28.0, vert=1.5)
        p = PI.PIC / f"{name}_oblique.jpg"
        PI.save(np.asarray(im)[..., :3] / 255.0, p, f"PROPOSAL - South-west {name}, from the south-south-west, heights x1.5")
    # 4. ours beside real
    if real_pairs:
        n = len(real_pairs)
        fig, ax = plt.subplots(2, n, figsize=(5.2 * n, 10.6), dpi=70)
        for j, pair in enumerate(real_pairs):
            cx, cy, km, real, label = pair[:5]
            ox, oy = (pair[5], pair[6]) if len(pair) > 5 else (0.0, 0.0)     # real crop's offset from its centre, km
            a = crop_km(h, x0, z0, dx, cx, cy, km)
            o = crop_km(oc, x0, z0, dx, cx, cy, km)
            hr, sr = load_real(real)
            m = int(km * 1000 / 8)
            r0, c0 = (hr.shape[0] - m) // 2 + int(oy * 125), (hr.shape[1] - m) // 2 + int(ox * 125)
            hr, sr = hr[r0:r0 + m, c0:c0 + m], sr[r0:r0 + m, c0:c0 + m]
            lo = min(np.nanmin(a[~o]) if (~o).any() else 0, np.nanmin(hr[~sr]) if (~sr).any() else 0)
            span = max(np.ptp(a[~o]) if (~o).any() else 1, np.ptp(hr[~sr]) if (~sr).any() else 1)
            ax[0, j].imshow(PI.relief_plain(a - lo, dx, o, span))
            ax[0, j].set_title(f"ours: {label}", fontsize=9)
            ax[1, j].imshow(PI.relief_plain(hr - np.nanmin(hr[~sr]) if (~sr).any() else hr, 8, sr, span))
            ax[1, j].set_title(f"real: {real.replace('_', ' ')} ({BY_NAME[real]['note'][:60]}...)", fontsize=7)
            for a_ in ax[:, j]:
                a_.set_xticks([]); a_.set_yticks([])
        fig.suptitle(f"PROPOSAL - ours (top) beside real places (bottom), each {real_pairs[0][2]:g} km across at 8 m, same colour scale per pair")
        fig.tight_layout()
        p = PI.PIC / f"{name}_real.jpg"
        fig.savefig(p, pil_kwargs=dict(quality=80))
        plt.close(fig)
        PI.shrink(p)


if __name__ == "__main__":
    main(sys.argv[1])
