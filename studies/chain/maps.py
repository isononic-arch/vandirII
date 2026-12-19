"""Close-ups that show the chain working: vegetation, surface materials, coast types and land capability side by side.

    python3 -m studies.chain.maps [OUT_DIR]       # reads $VANDIR_OUT (or out/) veg, soil and coast files; writes chain_closeup_*.jpg

PROPOSAL pictures, 64 m whole map.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import yaml
from matplotlib.colors import to_rgb

from sim import coast as CO
from sim import maps
from sim import soil as SO
from sim import veg as VG
from studies.soil import maps as SM
from studies.veg import maps as VM

# x0, x1, y0, y1 world km, and a title. Places picked on the wired whole-map run (PROPOSAL).
CLOSEUPS = {
    "east_marsh_estuary": ((-9, 11, -30, -10), "East: salt-marsh estuary and tidal flats"),
    "south_mangrove": ((-85, -65, 76, 96), "South: mangrove lagoon shore"),
    "dune_coast": ((-12, 8, -10, 10), "East's west coast: the map's biggest dune belt"),
    "north_fjord": ((-86, -68, -72, -54), "North: fjord shore"),
}


def panel_images(box, out_dir):
    v = VG.load(out_dir / "veg" / "veg_64.npz")
    s = np.load(out_dir / "soil" / "soil_64.npz")
    c = np.load(out_dir / "coast" / "coast_64.npz")
    d = np.load(VG.L0)
    vcfg = VG.load_cfg()
    scfg = yaml.safe_load(SO.CONFIG.read_text())
    sl = VM.crop(v, box)
    dx = float(v["dx"])
    h, oc = d["h"][sl], d["ocean"][sl]
    veg_img = VM.veg_rgb(v, vcfg, sl, d)
    scol = [to_rgb(k["colour"]) for k in scfg["classes"]]
    soil_img = SM.surface_rgb(s["shares"][(slice(None),) + sl], scol, h, oc, dx)
    fore = s["foreshore"][sl] > 0                                       # the foreshore drawn in its materials, lightly
    if fore.any():
        mat = np.tensordot(s["shares"][(slice(None),) + sl].astype(np.float32) / 250.0, np.array(scol, np.float32), axes=(0, 0))
        soil_img[fore] = 0.5 * soil_img[fore] + 0.5 * mat[fore]
    cap_img = SM.cap_rgb(s["capability"][sl], h, oc, dx)
    ccol = np.array([to_rgb(CO.COLOURS[k]) for k in CO.CLASSES], np.float32)
    base = maps.shade(np.where(oc, 0, h), dx, maps._exag(dx))[..., None] * np.array([0.85, 0.85, 0.82], np.float32)
    base[oc] = maps._sea_rgb(h, dx)[oc]
    shr = c["shares"][(slice(None),) + sl].astype(np.float32) / 250.0
    cimg = np.tensordot(shr, ccol, axes=(0, 0))
    on = c["shore"][sl]
    base[on] = cimg[on]
    coast_img = maps._coast(np.clip(base, 0, 1), oc)
    legends = dict(
        veg=[(lab, col) for _, rows in VM.legend_entries(v, vcfg, sl, min_km2=0.3) for lab, col, _a in rows],
        soil=[(n.replace("_", " "), col) for n, col, a in zip([k["name"] for k in scfg["classes"]], [k["colour"] for k in scfg["classes"]],
                                                              (s["shares"][(slice(None),) + sl].reshape(len(scol), -1).sum(1) / 250 * dx * dx / 1e6)) if a > 0.2],
        coast=[(CO.LABELS[k], CO.COLOURS[k]) for i, k in enumerate(CO.CLASSES) if shr[i].sum() * dx * dx / 1e6 > 0.05],
        cap=[(str(n).replace("_", " "), col) for n, col in zip(s["capability_names"], SM.CAP_COLOURS)])
    return dict(veg=veg_img, soil=soil_img, coast=coast_img, cap=cap_img), legends, dx / 1000


def figure(key, out_dir, dst):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    box, title = CLOSEUPS[key]
    imgs, leg, kmpx = panel_images(box, out_dir)
    names = dict(veg="Vegetation (reads soil and coast)", soil="Surface materials (reads coast)", coast="Coast types (coast stage)",
                 cap="Land capability (reads the water balance)")
    fig, axs = plt.subplots(2, 4, figsize=(20, 12.5), gridspec_kw=dict(width_ratios=[3, 1.5, 3, 1.5]), facecolor="#f6f2e8")
    ext = [box[0], box[1], box[3], box[2]]
    for j, k in enumerate(("veg", "soil", "coast", "cap")):
        am, al = axs[j // 2, 2 * (j % 2)], axs[j // 2, 2 * (j % 2) + 1]
        am.imshow(imgs[k], extent=ext, interpolation="nearest")
        am.set_title(names[k], fontsize=12, weight="bold")
        am.set_xlabel("x km east"), am.set_ylabel("y km south")
        al.axis("off")
        al.legend(handles=[Patch(color=c, label=l) for l, c in leg[k][:24]], loc="center left", fontsize=8.5, frameon=False)
    fig.suptitle(f"{title}  (PROPOSAL, 64 m whole map, chain wired)", fontsize=15, weight="bold", x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(dst, facecolor=fig.get_facecolor(), dpi=90)
    plt.close(fig)


def main(argv):
    out_dir = Path(argv[0]) if argv else VG.OUT.parent
    for key in CLOSEUPS:
        figure(key, out_dir, out_dir / f"chain_closeup_{key}.jpg")
        print("wrote", key)


if __name__ == "__main__":
    main(sys.argv[1:])
