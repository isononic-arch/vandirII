"""Plant communities and the fog belt on a finished 8 m tile (PROPOSAL): the tile chain's output drawn for review.

    python3 -m studies.southwest.plants FINE.npz NAME
"""
from __future__ import annotations

import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from studies.southwest import pictures as PI


def main(path, name):
    f = np.load(path)
    dx, x0, z0 = float(f["dx"]), float(f["x0"]), float(f["z0"])
    names = [str(n) for n in f["names"]]
    mix = f["mix"]
    dom = np.argmax(mix, 0)
    oc = f["ocean"]
    bare = mix.max(0) <= 5                                           # no community fits (all shares equal and tiny): not community 0
    dom = np.where(bare, -1, dom)
    ny, nx = dom.shape
    ext = (x0 / 1000, (x0 + nx * dx) / 1000, (z0 + ny * dx) / 1000, z0 / 1000)
    used, counts = np.unique(dom[~oc & ~bare], return_counts=True)
    order = used[np.argsort(-counts)][:14]
    cmap = plt.get_cmap("tab20")
    img = np.ones(dom.shape + (3,)) * 0.85
    for i, u in enumerate(order):
        img[dom == u] = cmap(i)[:3]
    img = img * (0.55 + 0.6 * PI.shade(f["h"].astype(float), dx)[..., None])
    img[oc] = PI.rgb(PI.SEA)
    fig, ax = plt.subplots(1, 2, figsize=(22, 9.5), dpi=70)
    ax[0].imshow(np.clip(img, 0, 1), extent=ext)
    for i, u in enumerate(order):
        ax[0].plot([], [], "s", color=cmap(i), label=f"{names[u]} {counts[list(used).index(u)] * dx * dx / 1e6:.0f} km2", ms=9)
    ax[0].plot([], [], "s", color="0.85", label=f"NO COMMUNITY FITS {bare[~oc].sum() * dx * dx / 1e6:.1f} km2", ms=9)
    ax[0].legend(loc="lower left", fontsize=7, framealpha=0.85)
    ax[0].set_title("dominant plant community (tile chain on the finished ground)")
    fog = np.where(oc, np.nan, f["drv_fog"].astype(float))
    im = ax[1].imshow(fog, extent=ext, cmap="Blues", vmin=0, vmax=1)
    plt.colorbar(im, ax=ax[1], shrink=0.7, label="fog (0 to 1)")
    ax[1].set_title("summer fog from the cold current (South-west's south-west coast)")
    fig.suptitle(f"PROPOSAL - {name}: plants and the fog coast")
    fig.tight_layout()
    p = PI.PIC / f"{name}_plants.jpg"
    fig.savefig(p, pil_kwargs=dict(quality=80))
    plt.close(fig)
    PI.shrink(p)
    print(p)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
