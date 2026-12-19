"""Sea cliffs on young volcanic islands at 8 m (PROPOSAL, iteration 8).

    python3 -m sim.cliff8 out/region/L1_<name>.npz      ->  L1_<name>_cliff.npz (then run sim/reef8.py on it)

Waves cut a young volcanic island's shore back into its lower flanks and leave a cliff: Saba is ringed by cliffs of 100 m
and more (cliffed share 0.76 in the same 8 m measure), Statia's coast 0.58 and 77 m; the 8 m pass alone gives a cone
running smoothly into the sea (New Vincentia 0.27, 63 m). On exposed coasts (open water round the stretch) the shore is
cut back by `retreat_m` to a wave-cut bench under the sea, and the ground behind is carried out to the new edge at
the height it has `top_m` inland, falling gently seaward, so the face is the cliff. Gut mouths (streams draining
`gut_area_km2` or more) are left low, so the guts cut the cliffs as on Saba and Montserrat. Settings: `cliff8:` in
config/islands.yaml. Only islands whose rock is mostly volcanic are touched.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

from sim.lime8 import flow_area, smoothstep

ROOT = Path(__file__).resolve().parents[1]


def build(d, c, log=print):
    from studies.relief.common import gradient_noise
    h0 = d["h"].astype(np.float64)
    dx = float(d["dx"])
    sea = d["ocean"].astype(bool) | ((d["h"] < 0) & (d["surf"] <= 0.05))
    land = ~sea
    names = list(yaml.safe_load(open(ROOT / "config" / "planet.yaml"))["rock"]["units"].keys())
    volc = np.isin(d["units"], [names.index(n) for n in c["rocks"] if n in names])
    lab, n = ndi.label(land)
    share = ndi.mean(ndi.maximum_filter(volc, size=9).astype(np.float32), lab, np.arange(1, n + 1)) if n else np.zeros(0)
    keep = np.concatenate([[False], share > 0.5])[lab]
    if not keep.any():
        log("cliff8: no volcanic island on this tile")
        return h0.astype(np.float32), d["ocean"], {}
    ny, nx = h0.shape
    X, Y = np.meshgrid(float(d["x0"]) + (np.arange(nx) + 0.5) * dx, float(d["z0"]) + (np.arange(ny) + 0.5) * dx)
    expo = ndi.uniform_filter(sea.astype(np.float32), size=int(c["exposure_window_m"] / dx))
    ds = ndi.distance_transform_edt(land) * dx
    # exposure carried inland from the nearest shore cell
    _, (sy, sx) = ndi.distance_transform_edt(land, return_indices=True)
    ex = expo[sy, sx]
    wexp = smoothstep((ex - c["exposure_min"]) / 0.15)
    var = 0.6 + 0.8 * (0.5 + 0.5 * np.clip(gradient_noise(X, Y, 500.0, 91) / 0.3, -1, 1))
    R = c["retreat_m"] * wexp * var
    A, _ = flow_area(h0, sea, dx)
    gut = ndi.binary_dilation(keep & (A >= c["gut_area_km2"]), iterations=int(c["gut_half_width_m"] / dx))
    h = h0.copy()
    # 1. the shore cut back to a bench below the sea
    cut = keep & (ds < R) & (R > dx)
    h = np.where(cut, np.minimum(h, -c["bench_depth_m"] * (0.6 + 0.4 * (1 - ds / np.maximum(R, 1)))), h)
    new_land = land & ~cut
    # 2. the cliff top carried out to the new edge: at least the height found top_m inland, falling gently seaward
    dn = ndi.distance_transform_edt(new_land) * dx
    ring = new_land & (dn >= c["top_m"]) & (dn < c["top_m"] + 2 * dx)
    top = ndi.grey_dilation(np.where(ring, h, -1e3), size=int(2 * c["top_m"] / dx) + 1)
    face = keep & new_land & (dn < c["top_m"]) & (wexp > 0.05) & ~gut & (top > 0)
    lift = np.where(face, top - (c["top_m"] - dn) * np.tan(np.radians(c["top_slope_deg"])), -1e3)
    h = np.where(face, np.maximum(h, h + (lift - h).clip(0) * wexp), h)
    # gut mouths: carried down to the bench where the cut took the land round them, a notch in the cliff
    ocean = (sea | cut) & ~(h > 0)
    ocean = ndi.binary_propagation(ocean & d["ocean"].astype(bool) | (cut & ocean), mask=ocean)
    shore = new_land & ndi.binary_dilation(~new_land, np.ones((3, 3)))
    stats = dict(retreat_med_m=round(float(np.median(R[shore & keep])), 0) if (shore & keep).any() else 0,
                 land_cut_km2=round(float(cut.sum() * dx * dx / 1e6), 2),
                 raised_km2=round(float((h > h0 + 1).sum() * dx * dx / 1e6), 2),
                 land_before_km2=round(float((keep).sum() * dx * dx / 1e6), 2))
    log(stats)
    return h.astype(np.float32), ocean, stats


def main(argv):
    path = Path(argv[0])
    c = yaml.safe_load(open(ROOT / "config" / "islands.yaml"))["cliff8"]
    d = dict(np.load(path))
    h, ocean, stats = build(d, c)
    changed = np.abs(h - d["h"]) > 1e-3
    d["h"], d["ocean"] = h, ocean
    d["surf"] = np.where(ocean, np.maximum(h, 0), np.where(changed, h, np.maximum(d["surf"], h)))
    out = path.with_name(path.stem + "_cliff.npz")
    np.savez_compressed(out, **d)
    out.with_suffix(".json").write_text(json.dumps(stats, indent=1))
    print(out)


if __name__ == "__main__":
    main(sys.argv[1:])
