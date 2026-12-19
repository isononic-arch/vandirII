"""Tile layout for the island lands at 8 m (PROPOSAL, iteration 8).

    python3 -m studies.islands.layout [LAND ...] [--jpg OUT.jpg]

Every island lies wholly inside one tile, with its reef platform and at least `sea_pad_km` of sea round it, so tiles are
joined only over sea deeper than the reef and shore step reach (the lead's ruling after the seam test of 19 December:
97.4 % of land within 1 m across a seam through islands is not enough). An island "unit" is a connected piece of the
finished 64 m map's land and sea shallower than `shallow_m` (its reef flat and lagoon) that holds some land of the named
land. Units whose padded boxes touch share a tile (so units in different tiles are at least twice `sea_pad_km` apart,
unless joining them would make a tile too big). A unit wider than `max_tile_km` or larger than `max_tile_km2` cannot sit
in one tile: it is listed,
and is cut along catchments with the lead's join (`python3 -m sim.region join ... --cut`).

Settings: `layout8:` in config/islands.yaml. Writes studies/islands/layout_<land>.csv (boxes in km, the form
`sim.region` takes) and a map with the boxes.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent


def units(L, land, shallow_m):
    """Bounding boxes (km: x0, x1, y0, y1) and land areas of each island unit of LAND."""
    dx, x0, z0 = float(L["dx"]), float(L["x0"]), float(L["z0"])
    lands = [str(s) for s in L["lands"]]
    ground = ~L["ocean"].astype(bool)
    mine = ground & (L["land_id"] == lands.index(land))
    lab, _ = ndi.label(ground | (L["h"] > -shallow_m))
    out = []
    for i in np.unique(lab[mine]):
        if i == 0:
            continue
        r, c = np.nonzero(lab == i)
        part = mine & (lab == i)
        out.append(dict(box=[(x0 + c.min() * dx) / 1000, (x0 + (c.max() + 1) * dx) / 1000,
                             (z0 + r.min() * dx) / 1000, (z0 + (r.max() + 1) * dx) / 1000],
                        land_km2=float(part.sum()) * dx * dx / 1e6, islands=int(ndi.label(part)[1])))
    return out


def group(us, pad, max_km, max_km2):
    """Merge units whose padded boxes overlap; boxes padded and snapped outwards to whole 0.5 km."""
    boxes = [dict(box=[u["box"][0] - pad, u["box"][1] + pad, u["box"][2] - pad, u["box"][3] + pad],
                  land_km2=u["land_km2"], islands=u["islands"], units=1) for u in us]
    merged = True
    while merged:
        merged = False
        for i in range(len(boxes)):
            for j in range(i + 1, len(boxes)):
                a, b = boxes[i]["box"], boxes[j]["box"]
                if a[0] < b[1] and b[0] < a[1] and a[2] < b[3] and b[2] < a[3]:
                    u = [min(a[0], b[0]), max(a[1], b[1]), min(a[2], b[2]), max(a[3], b[3])]
                    if max(u[1] - u[0], u[3] - u[2]) > max_km or (u[1] - u[0]) * (u[3] - u[2]) > max_km2:
                        continue                                  # would be too big: kept apart, they overlap over sea
                    boxes[i] = dict(box=u, land_km2=boxes[i]["land_km2"] + boxes[j]["land_km2"],
                                    islands=boxes[i]["islands"] + boxes[j]["islands"], units=boxes[i]["units"] + boxes[j]["units"])
                    boxes.pop(j)
                    merged = True
                    break
            if merged:
                break
    for b in boxes:
        x = b["box"]
        b["box"] = [np.floor(x[0] * 2) / 2, np.ceil(x[1] * 2) / 2, np.floor(x[2] * 2) / 2, np.ceil(x[3] * 2) / 2]
        w, t = b["box"][1] - b["box"][0], b["box"][3] - b["box"][2]
        b["too_big"] = max(w, t) > max_km or w * t > max_km2
    return sorted(boxes, key=lambda b: (b["box"][2], b["box"][0]))


def picture(L, land, boxes, out_jpg, shallow_m):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    dx, x0, z0 = float(L["dx"]), float(L["x0"]) / 1000, float(L["z0"]) / 1000
    bx = [min(b["box"][0] for b in boxes) - 3, max(b["box"][1] for b in boxes) + 3,
          min(b["box"][2] for b in boxes) - 3, max(b["box"][3] for b in boxes) + 3]
    c0, c1 = int((bx[0] - x0) * 1000 / dx), int((bx[1] - x0) * 1000 / dx)
    r0, r1 = int((bx[2] - z0) * 1000 / dx), int((bx[3] - z0) * 1000 / dx)
    h = L["h"][r0:r1, c0:c1].astype(float)
    sea = L["ocean"][r0:r1, c0:c1].astype(bool)
    img = np.where(sea, np.clip(-h, 0, 400), np.nan)
    fig, ax = plt.subplots(figsize=(10, 10 * (bx[3] - bx[2]) / max(bx[1] - bx[0], 1) + 1))
    ext = [bx[0], bx[1], bx[3], bx[2]]
    ax.imshow(img, cmap="Blues", vmin=0, vmax=400, extent=ext)
    ax.imshow(np.where(sea, np.nan, 1.0), cmap="Greens", vmin=0, vmax=1.5, extent=ext)
    ax.contour(np.where(sea, -h, 0), levels=[shallow_m], colors="#c9a36a", linewidths=0.6, extent=ext, origin="upper")
    for k, b in enumerate(boxes):
        x = b["box"]
        ax.add_patch(Rectangle((x[0], x[2]), x[1] - x[0], x[3] - x[2], fill=False, lw=1.4,
                               ec="red" if b["too_big"] else "black"))
        ax.text(x[0] + 0.2, x[2] + 0.6, str(k + 1), fontsize=9)
    ax.set_title(f"PROPOSAL, iteration 8: 8 m tiles for {land} (each island with its reef and "
                 f"{yaml.safe_load(open(ROOT / 'config' / 'islands.yaml'))['layout8']['sea_pad_km']} km of sea; "
                 f"tan line: {shallow_m:.0f} m depth; red: too big for one tile)", fontsize=9)
    ax.set_xlabel("x km"), ax.set_ylabel("y km")
    fig.tight_layout()
    fig.savefig(out_jpg, dpi=90, pil_kwargs={"quality": 85})


def main(argv):
    c = yaml.safe_load(open(ROOT / "config" / "islands.yaml"))["layout8"]
    jpg = None
    if "--jpg" in argv:
        i = argv.index("--jpg")
        jpg = argv[i + 1]
        argv = argv[:i] + argv[i + 2:]
    L = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    for land in argv or c["lands"]:
        us = units(L, land, c["shallow_m"])
        boxes = group(us, c["sea_pad_km"], c["max_tile_km"], c["max_tile_km2"])
        with open(HERE / f"layout_{land}.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["tile", "x0_km", "x1_km", "y0_km", "y1_km", "width_km", "height_km", "land_km2", "islands", "too_big"])
            for k, b in enumerate(boxes):
                x = b["box"]
                w.writerow([k + 1, *x, x[1] - x[0], x[3] - x[2], round(b["land_km2"], 2), b["islands"], b["too_big"]])
        area = sum((b["box"][1] - b["box"][0]) * (b["box"][3] - b["box"][2]) for b in boxes)
        print(f"{land}: {len(us)} island units in {len(boxes)} tiles, {area:.0f} km2 of tiles, "
              f"largest {max(max(b['box'][1] - b['box'][0], b['box'][3] - b['box'][2]) for b in boxes):.1f} km, "
              f"too big: {[k + 1 for k, b in enumerate(boxes) if b['too_big']]}")
        if jpg:
            picture(L, land, boxes, jpg.replace("LAND", land), c["shallow_m"])


if __name__ == "__main__":
    main(sys.argv[1:])
