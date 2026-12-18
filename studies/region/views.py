"""Oblique 3/4 views (true height, no exaggeration) of a regional tile beside the same view of the 64 m map.

    python3 -m studies.region.views L0.npz L1.npz OUT.jpg x0,x1,y0,y1 [from_deg] [title]
"""
from __future__ import annotations

import sys

import numpy as np
from PIL import Image

from studies.planet import oblique as ob


def main(argv):
    box = tuple(float(v) for v in argv[3].split(","))
    az = float(argv[4]) if len(argv) > 4 else 215.0
    title = argv[5] if len(argv) > 5 else "Regional tile"
    ims = []
    for f, lab in ((argv[0], "64 m whole map"), (argv[1], "8 m regional pass")):
        run = ob.Run(f)
        im = ob.view(run, box, 8.0, f"{title}: {lab}", [f"3/4 view from bearing {az:.0f} degrees, true height (no exaggeration). PROPOSAL."],
                     None, from_deg=az, pitch=30.0)
        ims.append(ob.titled(im, f"{title}: {lab}", ["3/4 view, true height (no vertical exaggeration). PROPOSAL."]))
    w = max(i.width for i in ims)
    out = Image.new("RGB", (w, sum(i.height for i in ims)), "white")
    y = 0
    for i in ims:
        out.paste(i, (0, y))
        y += i.height
    out.save(argv[2], quality=88)


if __name__ == "__main__":
    main(sys.argv[1:])
