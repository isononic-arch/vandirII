"""Isometric views (COMMON.md PICTURES): each scene wide (5 km) and close (1.2 km), ours beside the same view of a real
place, same colours (height tints with hillshade), true height unless the title says x3 (flat ground only).

    python3 -m studies.southwest.iso_views [sw_dryflank] [s_spine_sc]
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from studies.southwest import pictures as PI
from studies.southwest.closeups import crop
from studies.southwest.real import load as load_real
from studies.tile.iso import iso

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "southwest"
DX = 8.0


def centre(a, n):
    r, c = (a.shape[0] - n) // 2, (a.shape[1] - n) // 2
    return a[r:r + n, c:c + n]


def panel(h, sea, wet=None, exag=1.0, top=None, px=1, low=None):
    low = float(np.nanmin(h[~sea])) if low is None else low
    hh = np.nan_to_num(h - low)
    rgb = PI.relief_plain(hh, DX, sea, top or max(float(np.ptp(hh[~sea])), 1.0), bright=0.2) * 255
    w = sea if wet is None else (sea | wet)
    if wet is not None:
        rgb[wet] = np.array([95, 159, 174])
    return iso(np.where(sea, 0.0, hh) / DX, rgb.astype(np.float32), w, px=px, elev_deg=35.0, exag=exag, angle=-45)


def scene(ours, real, title, out, exag=1.0, drained=None):
    """ours/real: (h, sea, wet) at 8 m, already cut to 5 km. drained: ours without its water, shown as a third column."""
    cols = 3 if drained is not None else 2
    fig, ax = plt.subplots(2, cols, figsize=(8.5 * cols, 13), dpi=60)
    for i, (n, px) in enumerate([(625, 1), (150, 4)]):
        hs = [centre(a, n) if a is not None else None for a in ours]
        hr = [centre(a, n) if a is not None else None for a in real[:3]]
        top = max(float(np.ptp(hs[0][~hs[1]])), float(np.nanmax(hr[0][~hr[1]]) - np.nanmin(hr[0][~hr[1]])), 1.0)
        ax[i, 0].imshow(panel(*hs, exag=exag, top=top, px=px).astype(np.uint8))
        ax[i, 0].set_title(f"ours (PROPOSAL), {'5 km' if n == 625 else '1.2 km'}", fontsize=10)
        j = 1
        if drained is not None:
            hd = [centre(a, n) if a is not None else None for a in drained]
            ax[i, 1].imshow(panel(hd[0], hd[1], None, exag=exag, top=top, px=px).astype(np.uint8))
            ax[i, 1].set_title("ours drained (the lake bed)", fontsize=10)
            j = 2
        ax[i, j].imshow(panel(*hr, exag=exag, top=top, px=px).astype(np.uint8))
        ax[i, j].set_title(f"real: {real[3]}", fontsize=10)
        for a in ax[i]:
            a.set_xticks([]); a.set_yticks([])
    fig.suptitle(title)
    fig.tight_layout()
    p = PI.PIC / out
    fig.savefig(p, pil_kwargs=dict(quality=80))
    plt.close(fig)
    PI.shrink(p)
    print(p)


def real_of(name, label):
    h, s = load_real(name)
    return (h, s, None, label)


def southwest(name="sw_dryflank"):
    t = np.load(ROOT / "out" / "region" / f"L1_{name}.npz")
    fa, lk = np.load(OUT / f"{name}_fans.npz"), np.load(OUT / f"{name}_lakes.npz")
    x0, z0 = int(t["x0"]), int(t["z0"])
    c = lambda a, cx, cy: crop(a, x0, z0, 8, cx, cy)
    h, oc = fa["h"].astype(np.float64), t["ocean"]
    for (cx, cy), real, lab, out, ttl, ex in [
            ((-72.0, 29.0), "haleakala_sw", "Haleakala's dry south-west flank (terrarium, 31 m native)", f"{name}_iso_flank.jpg",
             "the old shield flank (150 ka-1 Ma)", 1.0),
            ((-60.8, 33.0), "timanfaya", "Timanfaya, Lanzarote (terrarium, 31 m native)", f"{name}_iso_cones.jpg",
             "the cone row on the young field", 1.0)]:
        scene((c(h, cx, cy), c(oc, cx, cy), None), real_of(real, lab),
              f"PROPOSAL - South-west: {ttl}, isometric from the south-east, true height", out, ex)
    cx, cy = -67.5, 35.0
    surf = np.where(lk["lake"], lk["surf"], h)
    scene((c(surf, cx, cy), c(oc, cx, cy), c(lk["lake"], cx, cy)),
          real_of("fuente_piedra", "Fuente de Piedra, Andalusia (terrarium)"),
          "PROPOSAL - South-west: the salt lake, its dry old bed and the lunette, isometric from the south-east, heights x3 "
          "(flat ground)", f"{name}_iso_lake.jpg", 3.0, drained=(c(h, cx, cy), c(oc, cx, cy), None))


def south(name="s_spine_sc", fabric=False):
    t = np.load(ROOT / "out" / "region" / f"L1_{name}.npz")
    x0, z0 = int(t["x0"]), int(t["z0"])
    c = lambda a: crop(a, x0, z0, 8, -66.0, 104.0)
    h = t["h"].astype(np.float64)
    tag = ""
    if fabric:                                                       # the lead's rock fabric step (sim/fabric.py, walls only)
        h = np.load(ROOT / "out" / "fabric" / f"L1_{name}_fabric.npz")["h"].astype(np.float64)
        tag = "_fabric"
    scene((c(h), c(t["ocean"]), None),
          real_of("mulu", "Gunung Mulu, Sarawak (terrarium, 46 m native: the 8 m detail is not in it)"),
          f"PROPOSAL - South: the limestone spine ({name}{' with rock fabric, walls only' if fabric else ''}), isometric "
          "from the south-east, true height", f"{name}{tag}_iso_spine.jpg")


if __name__ == "__main__":
    args = sys.argv[1:] or ["sw_dryflank", "s_spine_sc"]
    for a in args:
        if a.startswith("s_"):
            south(a)
            if (ROOT / "out" / "fabric" / f"L1_{a}_fabric.npz").exists():
                south(a, fabric=True)
        else:
            southwest(a)
