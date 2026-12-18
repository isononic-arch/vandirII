"""The age of the volcanic surface: a raster that says how old the lava or ash at the surface is.

The volcano list in config/planet.yaml gives each volcano an age. The rock raster does not keep it (young lava
fields read as sea-floor rock, interest plan item 1.26), so the soil stage rebuilds it here from the same design:
the youngest volcano whose built surface still stands near today's ground sets the age. Ground cut more than
`cut_m` below a volcano's built surface shows older rock, so that volcano does not count there.

Building the design (sim.tectonics.World) takes a few minutes at 64 m, so the result is cached under out/soil/.
Run: python3 -m sim.soil_volcanic [L0 file]   (PROPOSAL, 18 December 2026)
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np


def volcanic_age(h: np.ndarray, dx: int, box=None, cut_m: float = 40.0) -> np.ndarray:
    """Age in million years of the youngest volcanic surface at each cell; NaN where no volcano built the ground."""
    from sim.tectonics import World

    w = World(dx, box=box)
    if h.shape != (w.ny, w.nx):
        raise ValueError(f"height raster {h.shape} does not match the design raster {(w.ny, w.nx)}")
    age = np.full(h.shape, np.nan, np.float32)
    for v in sorted(w.vol, key=lambda v: -v["age"]):                     # oldest first, so younger ones overwrite
        sl = v["sl"]
        rise = v["rise"]
        if v.get("bank"):
            continue
        built = rise if v["additive"] else v["floor"] + rise
        if v["additive"]:
            m = (rise > 5)
        else:
            m = (rise > 5) & (h[sl] > built - cut_m)
        m &= h[sl] > 0
        age[sl][m] = v["age"] / 1e6
    return age


def main():
    src = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("/home/user/vandirII/out/planet/L0_64.npz")
    d = np.load(src)
    dx = int(d["dx"])
    age = volcanic_age(d["h"], dx)
    out = Path("out/soil") / f"vol_age_{dx}.npz"
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out, vol_age=age, dx=dx, x0=int(d["x0"]), z0=int(d["z0"]), source=str(src))
    land = d["h"] > 0
    for a in (0.02, 0.05, 0.1, 0.3, 1.0):
        print(f"land with volcanic surface younger than {a} Myr: {(land & (age < a)).sum() * dx * dx / 1e6:.1f} km2")


if __name__ == "__main__":
    main()
