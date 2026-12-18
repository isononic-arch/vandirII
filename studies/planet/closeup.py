"""Close-up pictures of a run, in natural colours, with the drawn rivers.

    python3 -m studies.planet.closeup FILE OUT.jpg "Title:x_km,y_km,width_km" ["Title:x,y,width" ...]

FILE is a run under out/planet (for example out/planet/L0_64.npz). Each view is centred on x, y (world km, x east,
y south) and is width_km across. Views of 10 km or less are drawn at 8 m per pixel, wider ones at 16 m.
Example: python3 -m studies.planet.closeup out/planet/L0_64.npz out/west.jpg "West:-68,-27,58" "Harbour:-79,-28,18"
"""
from __future__ import annotations

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from studies.planet import planform as P


def main(argv):
    if len(argv) < 3:
        sys.exit(__doc__)
    run = P.Result(argv[0], None)
    views = [(a.split(":")[0],) + tuple(float(v) for v in a.split(":")[1].split(",")) for a in argv[2:]]
    fig, ax = plt.subplots(1, len(views), figsize=(7.5 * len(views), 7.5), dpi=110, squeeze=False)
    for a, (name, cx, cy, km) in zip(ax[0], views):
        a.imshow(P.after_img(run, P.box_of(cx * 1000, cy * 1000, km), 8.0 if km <= 10 else 16.0), interpolation="lanczos")
        a.set_title(f"{name} ({km:g} km across)", fontsize=10)
        a.set_xticks([])
        a.set_yticks([])
    fig.tight_layout()
    fig.savefig(argv[1], pil_kwargs=dict(quality=88))


if __name__ == "__main__":
    main(sys.argv[1:])
