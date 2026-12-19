"""Oblique 3/4 views (true height) of an 8 m tile before and after the water stage, and of the 64 m map. PROPOSAL.

    python3 -m studies.water.oblique L0.npz L1.npz WATER.npz OUT.jpg x0,x1,y0,y1 [from_deg] [title]

The water stage's file is laid into a copy of the tile (ground, water surface, sea, life-size flow) and drawn by the
project's own oblique renderer (studies/planet/oblique.py), so all three panels share colours and light.
"""
from __future__ import annotations

import sys
import tempfile

import numpy as np
from PIL import Image

from studies.planet import oblique as ob

YEAR = 3.156e7


def water_as_tile(l1, wfile, out):
    T = dict(np.load(l1, allow_pickle=True))
    W = np.load(wfile)
    T["h"] = W["h"]
    T["ocean"] = W["kind"] == 3
    T["surf"] = np.where(np.isfinite(W["wl"]) & (W["kind"] != 3), np.maximum(W["wl"], W["h"]), W["h"]).astype(np.float32)
    T["q"] = (W["Q"] * YEAR).astype(np.float32)
    np.savez(out, **T)


def main(argv):
    l0, l1, wf, out, box = argv[:5]
    box = tuple(float(v) for v in box.split(","))
    az = float(argv[5]) if len(argv) > 5 else 215.0
    title = argv[6] if len(argv) > 6 else "West, 8 m"
    tmp = tempfile.NamedTemporaryFile(suffix=".npz", delete=False).name
    water_as_tile(l1, wf, tmp)
    ims = []
    for f, lab in ((l0, "64 m whole map"), (l1, "8 m tile before the water stage"), (tmp, "8 m tile with the water stage")):
        run = ob.Run(f)
        im = ob.view(run, box, 8.0, f"{title}: {lab}", ["PROPOSAL"], None, from_deg=az, pitch=30.0)
        ims.append(ob.titled(im, f"{title}: {lab}", [f"3/4 view from bearing {az:.0f} degrees, true height. PROPOSAL."]))
    w = max(i.width for i in ims)
    img = Image.new("RGB", (w, sum(i.height for i in ims)), "white")
    y = 0
    for i in ims:
        img.paste(i, (0, y))
        y += i.height
    img.save(out, quality=80)


if __name__ == "__main__":
    main(sys.argv[1:])
