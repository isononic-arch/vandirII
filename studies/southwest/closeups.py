"""5 km close-ups for the lead's pass (PROPOSAL): for each view the 64 m map, our 8 m ground (height tints), our 8 m
surface (lava ages, lake, cones), and a real place, all 5 km across with one colour scale per row; plus close obliques.

    python3 -m studies.southwest.closeups NAME     (out/region/L1_NAME.npz, out/southwest/NAME_{lakes,lava,fans}.npz)
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage as ndi

from studies.southwest import pictures as PI
from studies.southwest.places import BY_NAME
from studies.southwest.real import load as load_real

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "southwest"
KM = 5.0


def crop(a, x0, z0, dx, cx, cy, km=KM):
    n = int(round(km * 1000 / dx))
    r, c = int((cy * 1000 - z0) / dx) - n // 2, int((cx * 1000 - x0) / dx) - n // 2
    return a[r:r + n, c:c + n]


def surface_img(name):
    t = np.load(ROOT / "out" / "region" / f"L1_{name}.npz")
    lk, lv, fa = (np.load(OUT / f"{name}_{k}.npz") for k in ("lakes", "lava", "fans"))
    h = fa["h"].astype(np.float64)
    img = PI.paint(h, int(t["dx"]), lv["surface"], t["ocean"], lk["lake"], lk["salt_flat"], lk["mud_flat"], lk["lunette"], lk["old_floor"] if "old_floor" in lk else None,
                   lv["ash_m"] if "ash_m" in lv else None)
    sp = OUT / f"{name}_springs.npz"
    if sp.exists():
        img[np.load(sp)["oasis"]] = np.array([0.30, 0.52, 0.22])
    fan = fa["fan_m"] > 1.0
    img[fan] = img[fan] * 0.55 + np.array([0.80, 0.72, 0.58]) * 0.45
    return t, h, img, lk


def main(name, views):
    t, h, img, lk = surface_img(name)
    dx, x0, z0 = int(t["dx"]), int(t["x0"]), int(t["z0"])
    oc = t["ocean"]
    L0 = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    d0, X0, Z0 = int(L0["dx"]), int(L0["x0"]), int(L0["z0"])
    # the 64 m map read onto the 8 m grid (cubic), so the panels match pixel for pixel
    n = int(KM * 1000 / dx)
    fig, ax = plt.subplots(len(views), 4, figsize=(22, 5.6 * len(views)), dpi=70, squeeze=False)
    for row, (label, cx, cy, real, rox, roy) in enumerate(views):
        a8 = crop(h, x0, z0, dx, cx, cy)
        o8 = crop(oc, x0, z0, dx, cx, cy)
        s8 = crop(img, x0, z0, dx, cx, cy)
        r64 = (cy * 1000 - Z0) / d0 + (np.arange(n) - n / 2 + 0.5) * dx / d0 - 0.5
        c64 = (cx * 1000 - X0) / d0 + (np.arange(n) - n / 2 + 0.5) * dx / d0 - 0.5
        RR, CC = np.meshgrid(r64, c64, indexing="ij")
        a64 = ndi.map_coordinates(L0["h"].astype(np.float64), [RR, CC], order=3)
        lo = float(np.min(a8[~o8])) if (~o8).any() else 0.0
        span = float(max(np.ptp(a8[~o8]) if (~o8).any() else 1, 50))
        ax[row, 0].imshow(PI.relief_plain(a64 - lo, dx, a64 <= 0, span))
        ax[row, 0].set_title(f"{label}: 64 m map", fontsize=10)
        ax[row, 1].imshow(PI.relief_plain(a8 - lo, dx, o8, span))
        ax[row, 1].set_title("8 m, finished ground", fontsize=10)
        ax[row, 2].imshow(s8)
        ax[row, 2].set_title("8 m surface: lava ages, lake, cones (PROPOSAL)", fontsize=10)
        if real:
            hr, sr = load_real(real)
            rr0 = (hr.shape[0] - n) // 2 + int(roy * 1000 / 8)
            cc0 = (hr.shape[1] - n) // 2 + int(rox * 1000 / 8)
            hr, sr = hr[rr0:rr0 + n, cc0:cc0 + n], sr[rr0:rr0 + n, cc0:cc0 + n]
            lr = float(np.min(hr[~sr])) if (~sr).any() else 0.0
            spr = float(max(span, np.ptp(hr[~sr]) if (~sr).any() else 1))
            ax[row, 3].imshow(PI.relief_plain(hr - lr, 8, sr, spr))
            ax[row, 3].set_title(f"real: {BY_NAME[real]['note'][:70]}", fontsize=8)
        for a_ in ax[row]:
            a_.set_xticks([]); a_.set_yticks([])
        ax[row, 0].set_ylabel(f"x {cx:g}, y {cy:g}, relief {span:.0f} m")
    fig.suptitle(f"PROPOSAL - South-west {name}: 5 km views, 64 m beside 8 m beside a real place (same scale, one colour scale per row)")
    fig.tight_layout()
    p = PI.PIC / f"{name}_5km.jpg"
    fig.savefig(p, pil_kwargs=dict(quality=80))
    plt.close(fig)
    PI.shrink(p)
    print(p)


def oblique(name, box, title, out, from_deg=200.0, pitch=26.0, vert=1.5):
    from studies.planet.oblique import oblique as ob
    t, h, img, lk = surface_img(name)
    dx, x0, z0 = int(t["dx"]), int(t["x0"]), int(t["z0"])
    oc = t["ocean"]
    bx0, bx1, by0, by1 = box
    sl = (slice(int((by0 * 1000 - z0) / dx), int((by1 * 1000 - z0) / dx)), slice(int((bx0 * 1000 - x0) / dx), int((bx1 * 1000 - x0) / dx)))
    hh = h[sl]
    up = max(1, int(round(2000 / max(hh.shape))))
    z = lambda a, o=1: ndi.zoom(a, up, order=o) if up > 1 else a
    topw = np.where(lk["lake"][sl], lk["surf"][sl], np.where(oc[sl], 0.0, hh))
    rgb = np.stack([z(img[sl][..., i]) for i in range(3)], -1)
    im, _ = ob(z(np.where(oc[sl], np.minimum(hh, -1), hh)), z(topw), rgb, dx / up, from_deg=from_deg, pitch_deg=pitch, vert=vert)
    PI.save(np.asarray(im)[..., :3] / 255.0, PI.PIC / out, title)


if __name__ == "__main__":
    name = sys.argv[1]
    main(name, [("old shield flank, 150 ka-1 Ma", -72.0, 29.0, "haleakala_sw", 0, 0),
                ("the cone row on the young field", -61.6, 33.2, "timanfaya", 0, 0),
                ("the salt lake's south shore", -67.5, 35.0, "fuente_piedra", 0, 0),
                ("a fan at a ravine mouth", -70.5, 38.0, "death_valley", -4.6, 0)])
    oblique(name, (-74.5, -69.5, 26.5, 31.5), "PROPOSAL - South-west: the old shield flank (150 ka-1 Ma) with its consequent ravines, "
            "5 km, from the south-south-west, heights x1.5", f"{name}_oblique_flank.jpg")
    oblique(name, (-64.1, -59.1, 30.7, 35.7), "PROPOSAL - South-west: the cone row on the young field, 5 km, from the "
            "south-south-west, heights x1.5", f"{name}_oblique_cones.jpg")
    oblique(name, (-70.0, -65.0, 32.0, 37.0), "PROPOSAL - South-west: the salt lake, the playa, the dry old bed and the grassed "
            "lunette, 5 km, from the south-south-west, heights x1.5", f"{name}_oblique_lake.jpg")
    oblique(name, (-62.4, -60.0, 31.8, 34.2), "PROPOSAL - South-west: cones close up (2.4 km), a rampart chain, black ash "
            "downwind, from the south-south-west, true scale", f"{name}_oblique_cones_close.jpg", vert=1.0, pitch=30.0)


def fan_contours(name, km=2.5, real_offsets=((-5.2, -2.0), (-5.2, 3.0))):
    """The largest fan with 5 m contours beside Death Valley's fans (west side under the Panamints, east side under the
    Black Mountains) at the same scale: a fan is a cone segment in the contours with channels spreading from its apex."""
    import json as _j
    t, h, img, lk = surface_img(name)
    dx, x0, z0 = int(t["dx"]), int(t["x0"]), int(t["z0"])
    fans = sorted(_j.loads((OUT / f"{name}_fans.json").read_text()), key=lambda f: -f["fan_km2"])
    f0 = fans[0]
    hr, sr = load_real("death_valley")
    n = int(km * 1000 / dx)
    fig, ax = plt.subplots(1, 1 + len(real_offsets), figsize=(7 * (1 + len(real_offsets)), 7.4), dpi=70)
    a = crop(h, x0, z0, dx, f0["x"], f0["y"] + 0.6, km)
    ax[0].imshow(PI.relief_plain(a - a.min(), dx, np.zeros_like(a, bool), max(np.ptp(a), 50)))
    ax[0].contour(a, levels=np.arange(np.floor(a.min()), a.max(), 5.0), colors="k", linewidths=0.35)
    ax[0].set_title(f"ours: fan at x {f0['x']}, y {f0['y']} (catchment {f0['catch_km2']} km2), 5 m contours", fontsize=9)
    for j, (ox, oy) in enumerate(real_offsets, 1):
        r0 = (hr.shape[0] - n) // 2 + int(oy * 125)
        c0 = (hr.shape[1] - n) // 2 + int(ox * 125)
        b = hr[r0:r0 + n, c0:c0 + n]
        ax[j].imshow(PI.relief_plain(b - b.min(), 8, np.zeros_like(b, bool), max(np.ptp(b), 50)))
        ax[j].contour(b, levels=np.arange(np.floor(b.min()), b.max(), 5.0), colors="k", linewidths=0.35)
        ax[j].set_title(f"real: Death Valley, Panamint fans {oy:+g} km, 5 m contours", fontsize=9)
    for a_ in ax:
        a_.set_xticks([]); a_.set_yticks([])
    fig.suptitle(f"PROPOSAL - a fan, {km:g} km across, ours beside Death Valley at the same scale")
    fig.tight_layout()
    p = PI.PIC / f"{name}_fan_contours.jpg"
    fig.savefig(p, pil_kwargs=dict(quality=80))
    plt.close(fig)
    PI.shrink(p)
    print(p)
