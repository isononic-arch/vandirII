"""The 64 m whole-map result beside the 8 m regional result, at equal colour and hillshade.

    python3 -m studies.region.sidebyside L0.npz L1.npz OUT.jpg "Title:x_km,y_km,width_km" [...]

Both are painted by the same code (studies/planet/planform.after_img) at 8 m per picture pixel, so the 64 m ground is
simply interpolated and every difference is the regional pass's own.
"""
from __future__ import annotations

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from studies.planet import planform as P


def main(argv):
    if len(argv) < 4:
        sys.exit(__doc__)
    labels = ("64 m whole map", "8 m regional pass")
    if os.environ.get("VANDIR_LABELS"):                         # VANDIR_LABELS="left,right" for other pairs (trials)
        labels = tuple(os.environ["VANDIR_LABELS"].split(","))[:2]
    a, b = P.Result(argv[0], None), P.Result(argv[1], None)
    views = [(s.split(":")[0],) + tuple(float(v) for v in s.split(":")[1].split(",")) for s in argv[3:]]
    fig, ax = plt.subplots(len(views), 2, figsize=(15, 7.5 * len(views)), dpi=110, squeeze=False)
    for row, (name, cx, cy, km) in zip(ax, views):
        box = P.box_of(cx * 1000, cy * 1000, km)
        px = 8.0 if km <= 24 else 16.0
        for a_, res, lab in ((row[0], a, labels[0]), (row[1], b, labels[1])):
            a_.imshow(P.after_img(res, box, px), interpolation="lanczos")
            a_.set_title(f"{name}: {lab} ({km:g} km across)", fontsize=11)
            a_.set_xticks([])
            a_.set_yticks([])
    fig.tight_layout()
    fig.savefig(argv[2], pil_kwargs=dict(quality=90))


if __name__ == "__main__":
    main(sys.argv[1:])
