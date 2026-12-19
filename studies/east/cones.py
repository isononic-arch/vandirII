"""East's missing puy cones on an 8 m region run, as a picture (PROPOSAL, iteration 7).

    python3 -m sim.east8 east_graben                 # the region run of the graben (once)
    python3 -m studies.east.cones                    # -> out/east/cones.jpg, out/east/cones_oblique.jpg, pictures/

The cones need the 64 m whole map (they belong in Nick's batch of 64 m changes); they are stamped here on a copy of the
region run's ground for the picture only. Nothing is written back into out/region.
"""

from __future__ import annotations

import numpy as np

from sim.cones import stamp
from sim.tectonics import ROOT, load_config
from studies.east import draw as dr


def main(tile="east_graben"):
    cfg = load_config()
    d = dict(np.load(ROOT / "out" / "region" / f"L1_{tile}.npz"))
    dx = float(d["dx"])
    h2, s2, rec = stamp(d["h"], d["sed"], d["ocean"], float(d["x0"]), float(d["z0"]), dx, cfg)
    print("cones (name, vent, height m, base width m, breached):", rec["info"])
    x0, x1, y0, y1 = cfg["region"]["tiles"][tile]
    c0, c1 = int((x0 * 1000 - d["x0"]) / dx), int((x1 * 1000 - d["x0"]) / dx)
    r0, r1 = int((y0 * 1000 - d["z0"]) / dx), int((y1 * 1000 - d["z0"]) / dx)
    s = (slice(r0, r1), slice(c0, c1))
    lo, hi = np.percentile(d["h"][s][~d["ocean"][s]], 1), np.percentile(h2[s][~d["ocean"][s]], 99.9)
    a = dr.label(dr.panel(d["h"][s], d["ocean"][s], dx, lo, hi), "8 m region run today (no cones: the 64 m map has none)")
    b = dr.label(dr.panel(h2[s], d["ocean"][s], dx, lo, hi), "with the four puy cones and their lava flows (PROPOSAL)")
    out = ROOT / "out" / "east" / "cones.jpg"
    dr.save(dr.grid([a[::2, ::2], b[::2, ::2]], 2), out, "East's graben: the missing puy cones, drawn on a region run only (PROPOSAL)",
            f"{len(rec['info'])} vents: scoria cones 0.18 x base width high with summit craters, {sum(i[4] for i in rec['info'])} breached towards their lava flows; Chaine des Puys, Eifel, Garrotxa.")
    dr.small(out, ROOT / "studies" / "east" / "pictures" / "cones.jpg", 1600)
    # an oblique view of the cones at true height
    from studies.planet import oblique as ob
    tmp = ROOT / "out" / "east" / "L1_graben_cones.npz"
    e = dict(d)
    e["h"] = h2.astype(np.float32)
    # the river is not re-routed round the cones here (that needs the 64 m map): its water is left off the new ground
    e["surf"] = np.where(rec["cone"] | rec["flow"], h2, np.maximum(d["surf"], h2)).astype(np.float32)
    np.savez_compressed(tmp, **e)
    run = ob.Run(str(tmp))
    im = ob.view(run, (41.0, 45.0, -23.5, -11.5), 8.0, "East's graben with its puy cones (PROPOSAL)",
                 ["3/4 view from the south-west, true height. Region run only: the 64 m map has no cones."], None, from_deg=225.0, pitch=30.0)
    im = ob.titled(im, "East's graben with its puy cones (PROPOSAL)", ["3/4 view from the south-west, true height."])
    im.save(ROOT / "out" / "east" / "cones_oblique.jpg", quality=88)
    dr.small(ROOT / "out" / "east" / "cones_oblique.jpg", ROOT / "studies" / "east" / "pictures" / "cones_oblique.jpg", 1600)


if __name__ == "__main__":
    main()
