"""Which recipe where on East (PROPOSAL, iteration 7): the weight of real detail (B) against our kernel (A), drawn on the
64 m map for the whole of East, with the two test tiles marked.

    python3 -m studies.east.blend        ->  out/east/blend_east.jpg, studies/east/pictures/blend_east.jpg, shares printed
"""

from __future__ import annotations

import numpy as np

from sim import transfer as tr
from sim.tectonics import World, load_config
from studies.east import draw as dr

ROOT = tr.ROOT


def main():
    d = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    cfg = load_config()
    names = list(d["lands"])
    east = (d["land_id"] == names.index("east")) & (d["h"] > 0)
    rr, cc = np.nonzero(east)
    pad = 12
    r0, r1, c0, c1 = rr.min() - pad, rr.max() + pad, cc.min() - pad, cc.max() + pad
    sl = (slice(r0, r1), slice(c0, c1))
    dx = float(d["dx"])
    x0, z0 = float(d["x0"]) + c0 * dx, float(d["z0"]) + r0 * dx
    w = World(int(dx), None, cfg)                                 # the whole map, on the same grid as L0_64
    assert w.X.shape == d["h"].shape and w.x0 == int(d["x0"]) and w.z0 == int(d["z0"])
    share = w.runoff_share[sl]
    runoff = d["runoff"][sl] * share
    unames = list(w.unit_names)
    wgt = tr.recipe_weight(runoff, d["units"][sl].astype(np.int64), unames, east[sl], dx)
    h, oc = d["h"][sl], ~(d["h"][sl] > 0)
    base = dr.panel(h, oc, dx, 0, 1800)
    col = np.where(wgt[..., None] > 0.5, np.array([0.85, 0.45, 0.15]), np.array([0.15, 0.45, 0.85]))
    a = (np.abs(wgt - 0.5) * 2)[..., None] * 0.55
    img = np.where(east[sl][..., None], base * (1 - a) + col * a, base)
    band = east[sl] & (wgt > 0.1) & (wgt < 0.9)
    img = np.where(band[..., None], img * 0.6 + np.array([1.0, 1.0, 0.3]) * 0.4, img)
    # tiles
    for name in ("east_dry", "east_crater"):
        bx = cfg["region"]["tiles"][name]
        a0, a1 = int((bx[0] * 1000 - x0) / dx), int((bx[1] * 1000 - x0) / dx)
        b0, b1 = int((bx[2] * 1000 - z0) / dx), int((bx[3] * 1000 - z0) / dx)
        for r in (b0, b1 - 1):
            img[r, a0:a1] = 0
        for c in (a0, a1 - 1):
            img[b0:b1, c] = 0
    img = np.repeat(np.repeat(img, 2, 0), 2, 1)
    km2 = lambda m: m.sum() * dx * dx / 1e6
    e = east[sl]
    txt = (f"East {km2(e):.0f} km2: real detail (B, orange) {km2(e & (wgt >= 0.9)):.0f} km2, our kernel (A, blue) "
           f"{km2(e & (wgt <= 0.1)):.0f} km2, blend band (yellow) {km2(band):.0f} km2")
    print(txt)
    out = ROOT / "out" / "east" / "blend_east.jpg"
    dr.save(img, out, "East: which recipe makes the 8 m detail (PROPOSAL)", txt + ". Boxes: the two test tiles.")
    dr.small(out, ROOT / "studies" / "east" / "pictures" / "blend_east.jpg", 1400)
    np.save(ROOT / "out" / "east" / "blend_weight64.npy", np.where(e, wgt, np.nan))


if __name__ == "__main__":
    main()
