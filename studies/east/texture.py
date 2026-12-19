"""What sets the strength of recipe C's texture? Texture strength beside rock and slope on 5 km of a tile (PROPOSAL).

    python3 -m studies.east.texture C.npz A.npz OUT.jpg x0_km y0_km      # C and A grounds of the same box
"""

from __future__ import annotations

import sys

import numpy as np
from matplotlib import cm
from scipy import ndimage as ndi

from sim.grid import Grid
from sim.tectonics import World, load_config
from studies.east import draw as dr

PAL = {"shale": (0.55, 0.55, 0.6), "sandstone": (0.9, 0.75, 0.45), "limestone": (0.75, 0.85, 0.95), "basalt": (0.3, 0.3, 0.3),
       "young_beds": (0.85, 0.7, 0.6), "granite": (0.95, 0.6, 0.6), "gneiss": (0.8, 0.5, 0.7)}


def main(c_path, a_path, out, x_km, y_km, km=5.0):
    c, a = np.load(c_path), np.load(a_path)
    hc, ha = c["h"].astype(np.float64), a["h"].astype(np.float64)
    x0, z0 = float(c["x0"]), float(c["z0"])
    n = int(km * 1000 / 8)
    r0, c0 = int((y_km * 1000 - z0) / 8), int((x_km * 1000 - x0) / 8)
    s = (slice(r0, r0 + n), slice(c0, c0 + n))
    w = World(8, Grid.load(), load_config(), (x0 / 1000, x0 / 1000 + hc.shape[1] * 0.008, z0 / 1000, z0 / 1000 + hc.shape[0] * 0.008))
    names = list(w.unit_names)
    units = w.rock(hc)[s]
    tex = np.sqrt(ndi.gaussian_filter((hc - ha) ** 2, 12))[s]
    gy, gx = np.gradient(ndi.gaussian_filter(ha, 6), 8.0)
    slope = np.degrees(np.arctan(np.hypot(gx, gy)))[s]
    oc = c["ocean"][s]
    rock = np.zeros(units.shape + (3,)) + 0.9
    for nm, col in PAL.items():
        if nm in names:
            rock[units == names.index(nm)] = col
    rock *= (0.5 + 0.6 * dr.shade(hc[s], 8.0))[..., None]
    T = cm.magma(np.clip(tex / np.percentile(tex, 99), 0, 1))[..., :3]
    S = cm.viridis(np.clip(slope / 25, 0, 1))[..., :3]
    ps = [dr.label(dr.panel(hc[s], oc, 8.0), "C"), dr.label(dr.panel(ha[s], oc, 8.0), "A (our network)"),
          dr.label(T, "texture strength (bright = rough)"), dr.label(rock, "rock: grey shale, tan sandstone, blue limestone"),
          dr.label(S, "slope 0-25 deg")]
    dr.save(dr.grid(ps, 5), out, f"What sets the texture: rock and slope, {km:.0f} km at x {x_km}, y {y_km} (PROPOSAL)")
    for nm in ("shale", "sandstone", "limestone", "granite", "gneiss", "basalt"):
        if nm in names and (units == names.index(nm)).mean() > 0.01:
            print(f"{nm}: share {float((units == names.index(nm)).mean()):.2f}, mean texture {float(tex[units == names.index(nm)].mean()):.2f} m")


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], a[2], float(a[3]), float(a[4]))
