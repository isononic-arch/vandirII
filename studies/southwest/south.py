"""Pictures and numbers for South's 8 m tile (PROPOSAL): 64 m beside 8 m, the pinnacle karst, an oblique view, and ours
beside the karst yardsticks (Gunung Mulu, Tsingy de Bemaraha, north Seram) at the same scale and colours.

    python3 -m studies.southwest.south NAME     (reads out/region/L1_NAME.npz and out/southwest/NAME_karst.npz)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from studies.southwest import pictures as PI
from studies.southwest.measure import measures
from studies.southwest.places import BY_NAME
from studies.southwest.real import load as load_real

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "southwest"


def crop(a, x0, z0, dx, cx, cy, km):
    n = int(km * 1000 / dx)
    r, c = int((cy * 1000 - z0) / dx) - n // 2, int((cx * 1000 - x0) / dx) - n // 2
    return a[r:r + n, c:c + n]


def main(name, pairs, oblique_box):
    from studies.planet.oblique import oblique
    t = np.load(ROOT / "out" / "region" / f"L1_{name}.npz")
    k = np.load(OUT / f"{name}_karst.npz")
    dx, x0, z0 = int(t["dx"]), int(t["x0"]), int(t["z0"])
    oc = t["ocean"]
    h8, h = t["h"].astype(np.float64), k["h"].astype(np.float64)
    ny, nx = h.shape
    ext = (x0 / 1000, (x0 + nx * dx) / 1000, (z0 + ny * dx) / 1000, z0 / 1000)
    L0 = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    d0 = int(L0["dx"])
    r0, c0 = (z0 - int(L0["z0"])) // d0, (x0 - int(L0["x0"])) // d0
    h64 = L0["h"][r0:r0 + ny * dx // d0, c0:c0 + nx * dx // d0].astype(np.float64)
    o64 = L0["ocean"][r0:r0 + ny * dx // d0, c0:c0 + nx * dx // d0]
    top = float(np.percentile(h[~oc], 99.5))
    fig, ax = plt.subplots(1, 3, figsize=(24, 8.6), dpi=70)
    ax[0].imshow(PI.relief_plain(h64, d0, o64, top), extent=ext)
    ax[0].set_title("64 m whole map")
    ax[1].imshow(PI.relief_plain(h8, dx, oc, top), extent=ext)
    ax[1].set_title("8 m regional pass, as merged (West's settings)")
    ax[2].imshow(PI.relief_plain(h, dx, oc, top), extent=ext)
    ax[2].contour(np.flipud(k["karst"] > 0.5), [0.5], colors="m", linewidths=0.6, extent=(ext[0], ext[1], ext[3], ext[2]))
    ax[2].set_title("8 m + pinnacle karst (magenta: full strength) PROPOSAL")
    fig.suptitle(f"PROPOSAL - South tile {name}: 64 m beside 8 m (same colours; km, x east, y south)")
    fig.tight_layout()
    p = PI.PIC / f"{name}_64v8.jpg"
    fig.savefig(p, pil_kwargs=dict(quality=80))
    plt.close(fig)
    PI.shrink(p)
    # oblique
    bx0, bx1, by0, by1 = oblique_box
    sl = (slice(int((by0 * 1000 - z0) / dx), int((by1 * 1000 - z0) / dx)), slice(int((bx0 * 1000 - x0) / dx), int((bx1 * 1000 - x0) / dx)))
    img = PI.relief_plain(h[sl], dx, oc[sl], top)
    im, _ = oblique(np.where(oc[sl], np.minimum(h[sl], -1), h[sl]), np.where(oc[sl], 0.0, h[sl]), img, dx, from_deg=200.0, pitch_deg=30.0)
    PI.save(np.asarray(im)[..., :3] / 255.0, PI.PIC / f"{name}_oblique.jpg", f"PROPOSAL - South {name}: the limestone spine's pinnacle karst, from the south-south-west, true scale")
    # ours beside real
    n = len(pairs)
    fig, ax = plt.subplots(2, n, figsize=(5.4 * n, 11), dpi=70)
    rep = dict(ours={}, real={})
    for j, (cx, cy, km, real, label) in enumerate(pairs):
        a, o = crop(h, x0, z0, dx, cx, cy, km), crop(oc, x0, z0, dx, cx, cy, km)
        hr, sr = load_real(real)
        m = int(km * 1000 / 8)
        rr, cc = (hr.shape[0] - m) // 2, (hr.shape[1] - m) // 2
        hr, sr = hr[rr:rr + m, cc:cc + m], sr[rr:rr + m, cc:cc + m]
        span = max(np.ptp(a[~o]), np.ptp(hr[~sr]))
        ax[0, j].imshow(PI.relief_plain(a - a[~o].min(), dx, o, span, bright=0.2))
        ax[0, j].set_title(f"ours: {label}", fontsize=9)
        ax[1, j].imshow(PI.relief_plain(hr - hr[~sr].min(), 8, sr, span, bright=0.2))
        ax[1, j].set_title(f"real: {real} ({BY_NAME[real]['note'][:55]}...)", fontsize=7)
        for a_ in ax[:, j]:
            a_.set_xticks([]); a_.set_yticks([])
        rep["ours"][label] = dict(at_8m=measures(a, o, dx), as_real=measures(a, o, dx, smooth_m=12.0))
        rep["real"][real] = measures(hr, sr, 8.0)
    fig.suptitle(f"PROPOSAL - ours (top) beside real karst (bottom), each {pairs[0][2]:g} km across at 8 m, same colour scale per pair")
    fig.tight_layout()
    p = PI.PIC / f"{name}_real.jpg"
    fig.savefig(p, pil_kwargs=dict(quality=80))
    plt.close(fig)
    PI.shrink(p)
    rep["karst"] = json.loads((OUT / f"{name}_karst.json").read_text())
    (OUT / f"{name}_south_report.json").write_text(json.dumps(rep, indent=1, default=float))
    print(json.dumps(rep, indent=1, default=float))


def stamp_picture(name="s_spine"):
    """One 200 m square of the pinnacle field at 1 m (PROPOSAL): map and close oblique."""
    import yaml
    from sim.pinnacles import stamp_1m
    from studies.planet.oblique import oblique
    k = np.load(OUT / f"{name}_karst.npz")
    cfg = yaml.safe_load((ROOT / "config" / "southwest.yaml").read_text())["pinnacles"]
    dx, x0, z0 = int(k["dx"]), int(k["x0"]), int(k["z0"])
    f = k["pinnacle_field"] & (k["karst"] > 0.8)
    r, c = np.argwhere(f)[len(np.argwhere(f)) // 2]
    X0, Z0 = x0 + c * dx, z0 + r * dx
    D, sp = float(k["spire_h_m"][r, c]), float(k["spire_spacing_m"][r, c])
    z = stamp_1m(X0, Z0, 200, D, sp, cfg)
    base = float(k["h"][r, c])
    img = np.clip(np.stack([0.78 + 0 * z, 0.76 + 0 * z, 0.70 + 0 * z], -1) * (0.3 + 0.9 * PI.shade(z, 1.0)[..., None]), 0, 1)
    from scipy import ndimage as ndi_
    fl = z < -0.8 * D
    wide = ndi_.binary_dilation(ndi_.distance_transform_edt(fl) > 2.5, iterations=2) & fl
    img[wide] = img[wide] * 0.45 + np.array([0.12, 0.25, 0.10]) * 0.55   # forest on the floors of the wide corridors
    img[fl & ~wide] *= 0.45                                                # narrow slots in shadow
    fig, ax = plt.subplots(1, 2, figsize=(18, 8.5), dpi=80)
    ax[0].imshow(img, extent=(0, 200, 200, 0))
    ax[0].set_title(f"1 m map, 200 m square at x {X0 / 1000:.2f}, y {Z0 / 1000:.2f} km: spires {D:.0f} m, {sp:.0f} m apart")
    im, _ = oblique(z + base, z + base, img, 1.0, from_deg=210.0, pitch_deg=32.0)
    ax[1].imshow(np.asarray(im)[..., :3])
    ax[1].set_title("the same square from the south-south-west, true scale")
    for a in ax:
        a.set_xticks([]); a.set_yticks([])
    fig.suptitle("PROPOSAL - South: one 200 m square of the pinnacle field at 1 m (the block writer's stamp, round 5): bending joints that die out, blades and points, no flat tops; Bemaraha and Mulu as the look")
    fig.tight_layout()
    p = PI.PIC / f"{name}_pinnacles_1m.jpg"
    fig.savefig(p, pil_kwargs=dict(quality=82))
    plt.close(fig)
    PI.shrink(p)
    print(p, D, sp)


def blur_to(h, dx, cell_m):
    """Our 8 m ground as a real model with cell_m cells would show it, resampled back to 8 m the way the yardsticks are:
    each cell_m cell is the mean of the 8 m cells under it (a box filter cell_m wide), sampled on a cell_m grid, then
    interpolated back to dx with bilinear interpolation (the terrarium tiles reach us the same way)."""
    from scipy import ndimage as ndi
    h = ndi.uniform_filter(np.nan_to_num(h).astype(np.float64), size=max(1, int(round(cell_m / dx))))
    f = dx / cell_m
    small = ndi.zoom(h, f, order=1)
    return ndi.zoom(small, (h.shape[0] / small.shape[0], h.shape[1] / small.shape[1]), order=1)


def like_for_like(names=("s_spine", "s_spine_sc"), reals=("mulu", "tramuntana", "cockpit_country"), above_m=150.0):
    """The lead's 18:05 ask: ours at 8 m and ours blurred to each yardstick's native cell (46 m for Mulu and Cockpit
    Country, 21 m for the Tramuntana), beside them measured the same way (the whole 10 km box, at 8 m after resampling).
    Ours: the tile's land at least above_m above the sea (the spine, not the coastal plain)."""
    import csv
    native = {r["name"]: float(r["native_m"]) for r in csv.DictReader(open(OUT / "real" / "real.csv"))}
    cells = sorted({native[r] for r in reals})
    rows = {}
    for n in names:
        t = np.load(ROOT / "out" / "region" / f"L1_{n}.npz")
        h, oc, dx = t["h"].astype(np.float64), t["ocean"], int(t["dx"])
        m = (h > above_m) & ~oc
        rows[f"{n} at 8 m"] = measures(h, oc, dx, mask=m)
        for cm in cells:
            rows[f"{n} blurred to {cm:g} m"] = measures(blur_to(h, dx, cm), oc, dx, mask=m)
    for r in reals:
        hr, sr = load_real(r)
        rows[f"{r} (real, {native[r]:g} m native)"] = measures(hr, sr, 8.0)
        lo = max(float(np.nanmin(hr[~sr])), 0.0)
        rows[f"{r} above {lo + above_m:.0f} m"] = measures(hr, sr, 8.0, mask=hr > lo + above_m)   # the same rule as ours
    (OUT / "south_like_for_like.json").write_text(json.dumps(rows, indent=1, default=float))
    for k, v in rows.items():
        print(f"{k:38s} " + "  ".join(f"{a} {b}" for a, b in v.items()))
    return rows


def spine_before_after(cx=-66.0, cy=104.0, km=5.0):
    """The spine before (West's 8 m settings) and after South's own k_factor 4, beside Mulu, 5 km, same colours."""
    hs = []
    for n in ("s_spine", "s_spine_sc"):
        t = np.load(ROOT / "out" / "region" / f"L1_{n}.npz")
        hs.append((crop(t["h"].astype(np.float64), int(t["x0"]), int(t["z0"]), 8, cx, cy, km),
                   crop(t["ocean"], int(t["x0"]), int(t["z0"]), 8, cx, cy, km)))
    hr, sr = load_real("mulu")
    m = int(km * 1000 / 8)
    rr, cc = (hr.shape[0] - m) // 2, (hr.shape[1] - m) // 2
    hs.append((hr[rr:rr + m, cc:cc + m], sr[rr:rr + m, cc:cc + m]))
    span = max(np.ptp(a[~o]) for a, o in hs)
    rows = json.loads((OUT / "south_like_for_like.json").read_text())
    labels = [f"before: West's 8 m settings (k_factor 10); at 46 m: median {rows['s_spine blurred to 46 m']['slope_med']}, "
              f"p90 {rows['s_spine blurred to 46 m']['slope_p90']} deg",
              f"after: South's own k_factor 4 (PROPOSAL); at 46 m: median {rows['s_spine_sc blurred to 46 m']['slope_med']}, "
              f"p90 {rows['s_spine_sc blurred to 46 m']['slope_p90']} deg",
              f"real: Gunung Mulu (terrarium, 46 m native); upland: median {rows['mulu above 219 m']['slope_med']}, "
              f"p90 {rows['mulu above 219 m']['slope_p90']} deg"]
    fig, ax = plt.subplots(1, 3, figsize=(24, 8.8), dpi=70)
    for a_, (h, o), lab in zip(ax, hs, labels):
        a_.imshow(PI.relief_plain(np.nan_to_num(h) - np.nanmin(h[~o]), 8, o, span, bright=0.2))
        a_.set_title(lab, fontsize=10)
        a_.set_xticks([]); a_.set_yticks([])
    fig.suptitle("PROPOSAL - South: the spine before and after its own 8 m setting, beside Mulu, 5 km each, same colours")
    fig.tight_layout()
    p = PI.PIC / "s_spine_before_after.jpg"
    fig.savefig(p, pil_kwargs=dict(quality=80))
    plt.close(fig)
    PI.shrink(p)
    print(p)


if __name__ == "__main__":
    main(sys.argv[1], [(-66, 104, 5, "mulu", "the spine at (-66, 104)"), (-64, 103, 5, "tramuntana", "the spine at (-64, 103)"),
                       (-62, 100, 5, "bemaraha", "pinnacle field at (-62, 100)"), (-68, 97, 5, "puerto_rico_karst", "lowland karst at (-68, 97)")],
         (-70, -61, 97, 105))
    stamp_picture(sys.argv[1])
