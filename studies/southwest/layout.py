"""Tile layout for all of South-west and all of South at 8 m (PROPOSAL): 16 km inner boxes overlapping by 3 km (13 km
steps), as West's six tiles overlap, laid from each land's own box; tiles with too little of the land are dropped. A
picture over the 64 m map and the boxes for config/southwest.yaml `layout`.

    python3 -m studies.southwest.layout
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from studies.southwest import pictures as PI

ROOT = Path(__file__).resolve().parents[2]
SIZE, STEP, MIN_KM2 = 16.0, 13.0, 3.0
TILE_MIN = 85.0                                                      # minutes per 16 km tile (region pass, one core), measured on sw_a


def boxes(land, dx, x0, z0, tag):
    r, c = np.nonzero(land)
    bx0, bx1 = (x0 + c.min() * dx) / 1000, (x0 + (c.max() + 1) * dx) / 1000
    by0, by1 = (z0 + r.min() * dx) / 1000, (z0 + (r.max() + 1) * dx) / 1000
    nx = int(np.ceil((bx1 - bx0 - SIZE) / STEP)) + 1
    ny = int(np.ceil((by1 - by0 - SIZE) / STEP)) + 1
    # centre the grid on the land's box
    ox = bx0 - ((nx - 1) * STEP + SIZE - (bx1 - bx0)) / 2
    oy = by0 - ((ny - 1) * STEP + SIZE - (by1 - by0)) / 2
    out = {}
    for j in range(ny):
        for i in range(nx):
            b = [round(ox + i * STEP), round(ox + i * STEP) + SIZE, round(oy + j * STEP), round(oy + j * STEP) + SIZE]
            c0, c1 = int((b[0] * 1000 - x0) / dx), int((b[1] * 1000 - x0) / dx)
            r0, r1 = int((b[2] * 1000 - z0) / dx), int((b[3] * 1000 - z0) / dx)
            km2 = float(land[max(r0, 0):r1, max(c0, 0):c1].sum()) * dx * dx / 1e6
            if km2 >= MIN_KM2:
                out[f"{tag}_{j + 1}{i + 1}"] = dict(box=[float(v) for v in b], land_km2=round(km2, 1))
    return out


def main():
    d = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    dx, x0, z0 = int(d["dx"]), int(d["x0"]), int(d["z0"])
    names = [str(n) for n in d["lands"]]
    land = ~d["ocean"]
    rep = {}
    fig, ax = plt.subplots(1, 2, figsize=(20, 9), dpi=70)
    for k, (nm, tag) in enumerate([("southwest", "sw"), ("south", "s")]):
        m = (d["land_id"] == names.index(nm)) & land
        b = boxes(m, dx, x0, z0, tag)
        covered = np.zeros_like(m)
        for v in b.values():
            x_0, x_1, y_0, y_1 = v["box"]
            covered[int((y_0 * 1000 - z0) / dx):int((y_1 * 1000 - z0) / dx), int((x_0 * 1000 - x0) / dx):int((x_1 * 1000 - x0) / dx)] = True
        from scipy import ndimage as ndi
        lab, nl = ndi.label(ndi.binary_dilation(m & ~covered, iterations=8))   # land left outside (islets): a small box each,
        for i in range(1, nl + 1):                                     # 1.5 km round it, on whole km (round 6: no land
            rr, cc = np.nonzero((lab == i) & m & ~covered)              # without an 8 m version)
            if rr.size == 0:
                continue
            bx = [np.floor((x0 + cc.min() * dx) / 1000 - 1.5), np.ceil((x0 + (cc.max() + 1) * dx) / 1000 + 1.5),
                  np.floor((z0 + rr.min() * dx) / 1000 - 1.5), np.ceil((z0 + (rr.max() + 1) * dx) / 1000 + 1.5)]
            c0_, c1_ = int((bx[0] * 1000 - x0) / dx), int((bx[1] * 1000 - x0) / dx)
            r0_, r1_ = int((bx[2] * 1000 - z0) / dx), int((bx[3] * 1000 - z0) / dx)
            b[f"{tag}_islet{i}"] = dict(box=[float(v) for v in bx], land_km2=round(float(m[r0_:r1_, c0_:c1_].sum()) * dx * dx / 1e6, 1))
            covered[r0_:r1_, c0_:c1_] = True
        rep[nm] = dict(tiles=b, n=len(b), land_km2=round(float(m.sum()) * dx * dx / 1e6, 1),
                       land_outside_km2=round(float((m & ~covered).sum()) * dx * dx / 1e6, 2),
                       hours_one_core=round(len(b) * TILE_MIN / 60, 1))
        r, c = np.nonzero(m)
        pad = 40
        sl = (slice(max(r.min() - pad, 0), r.max() + pad), slice(max(c.min() - pad, 0), c.max() + pad))
        ext = ((x0 + sl[1].start * dx) / 1000, (x0 + sl[1].stop * dx) / 1000, (z0 + sl[0].stop * dx) / 1000, (z0 + sl[0].start * dx) / 1000)
        ax[k].imshow(PI.relief_plain(d["h"][sl].astype(np.float64), dx, d["ocean"][sl]), extent=ext, origin="upper")
        ax[k].contour(m[sl].astype(float), [0.5], colors="k", linewidths=0.6, extent=ext, origin="upper")
        for name, v in b.items():
            x_0, x_1, y_0, y_1 = v["box"]
            ax[k].plot([x_0, x_1, x_1, x_0, x_0], [y_0, y_0, y_1, y_1, y_0], "m-", lw=1.2)
            ax[k].text((x_0 + x_1) / 2, (y_0 + y_1) / 2, f"{name}\n{v['land_km2']:.0f} km2", ha="center", va="center", fontsize=8, color="m")
        ax[k].set_title(f"{nm}: {len(b)} tiles of 16 km, 3 km overlap; {rep[nm]['land_km2']:.0f} km2 of land, "
                        f"{rep[nm]['land_outside_km2']:.1f} km2 outside")
    fig.suptitle("PROPOSAL - 8 m tile layout for South-west and South (km, x east, y south)")
    fig.tight_layout()
    p = PI.PIC / "layout_sw_s.jpg"
    fig.savefig(p, pil_kwargs=dict(quality=80))
    plt.close(fig)
    PI.shrink(p)
    (ROOT / "studies" / "southwest" / "layout.json").write_text(json.dumps(rep, indent=1))
    for nm, v in rep.items():
        print(nm, v["n"], "tiles", v["land_km2"], "km2, outside", v["land_outside_km2"], "km2,", v["hours_one_core"], "h")
    print(p)
    return rep


if __name__ == "__main__":
    main()
