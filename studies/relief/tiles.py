"""Test tiles for the fine-relief study, cut from the 64 m whole-map run and upsampled to 8 m.

    python3 -m studies.relief.tiles [tile ...]      ->  out/relief/tile_<name>.npz

Each tile carries a halo of HALO_KM on every side, so that filters and erosion have context at the edge; the study measures
and shows only the inner square. Fields at 8 m, all on the shared grid (row 0 north, x east):

  h0      the 64 m surface, cubic upsampled (lakes at their floor)
  sed0    loose sediment depth from the 64 m run, linear
  ocean   sea connected to the open sea in the 64 m run
  P       runoff, m/yr, times the provinces' runoff share (as sim/planet.py feeds the kernel)
  units   rock unit index at 8 m, from the design's rock-as-a-function-of-place-and-height (sim/tectonics.World.rock)
          evaluated on h0 - sed0 on an 8 m raster of the design
  K, Sc   the 64 m erodibility and failure slope of those units (World.erodibility)
  area0   drainage area (km2) of the 64 m surface, upsampled: where the 64 m rivers run
"""

from __future__ import annotations

import os
import sys
import time
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "relief"
RUN = Path(os.environ.get("VANDIR_L0", ROOT / "out" / "planet" / "L0_64.npz"))
HALO_KM = 1.0
DX = 8

# name: (x0, x1, y0, y1) world km of the inner square, and what it is. Seam pairs overlap by half.
TILES = {
    "west": ((-85.0, -69.0, -25.0, -9.0), "West: wet greywacke and gneiss coastal range, 1,600 m summit to the south-west coast "
                                          "(the engine comparison's tile)"),
    "north": ((-80.0, -64.0, -70.0, -54.0), "North: glaciated Precambrian gneiss, wet fjords in the west rising to the plateau in the east"),
    "east": ((24.0, 40.0, -12.0, 4.0), "East: dry shale and sandstone hills of the lee basin, 0.4 m of rain, to 1,060 m"),
    "seam_a": ((-83.0, -75.0, -21.0, -13.0), "West, 8 km, for the seam test (left of a pair)"),
    "seam_b": ((-79.0, -71.0, -21.0, -13.0), "West, 8 km, for the seam test (right of a pair, overlapping seam_a by 4 km)"),
}


def inner(t):
    """Slices of the inner square inside a tile array with its halo."""
    n = int(round(HALO_KM * 1000 / DX))
    return (slice(n, t["h0"].shape[0] - n), slice(n, t["h0"].shape[1] - n))


def prepare(name: str) -> Path:
    from sim.tectonics import World

    box, _ = TILES[name]
    d = np.load(RUN)
    D = int(d["dx"])
    gx0, gz0 = int(d["x0"]), int(d["z0"])
    x0, x1, y0, y1 = box[0] - HALO_KM, box[1] + HALO_KM, box[2] - HALO_KM, box[3] + HALO_KM
    c0, c1 = int(round((x0 * 1e3 - gx0) / D)), int(round((x1 * 1e3 - gx0) / D))
    r0, r1 = int(round((y0 * 1e3 - gz0) / D)), int(round((y1 * 1e3 - gz0) / D))
    X0, Z0 = gx0 + c0 * D, gz0 + r0 * D                          # the tile's true corner: snapped to the 64 m cells
    pad = 6
    win = (slice(r0 - pad, r1 + pad), slice(c0 - pad, c1 + pad))
    f = D // DX
    # Exact world registration: the centre of 8 m cell j lies at 64 m index pad + (j + 0.5) / f - 0.5 of the window
    # (DECISIONS.md, 16 December: a pixel at scale s covers blocks k*s to (k+1)*s). ndi.zoom, used before 18 December and
    # by studies/tools, aligns the window's corners instead, which stretched each tile by about 0.3%.
    ny8, nx8 = (r1 - r0) * f, (c1 - c0) * f
    rr = pad + (np.arange(ny8) + 0.5) / f - 0.5
    cc = pad + (np.arange(nx8) + 0.5) / f - 0.5
    RR, CC = np.meshgrid(rr, cc, indexing="ij")
    up = lambda a, o: ndi.map_coordinates(np.asarray(a, np.float64), [RR, CC], order=o, mode="nearest")
    t0 = time.time()
    # the design on a 64 m box for erodibility (it reads per-cell rock fields of its own raster), as studies/tools does
    wb = (x0 - 12, x1 + 12, y0 - 12, y1 + 12)
    w64 = World(D, box=wb)
    wr, wc = (w64.z0 - gz0) // D, (w64.x0 - gx0) // D
    wwin = (slice(win[0].start - wr, win[0].stop - wr), slice(win[1].start - wc, win[1].stop - wc))
    h64, sed64, units64 = d["h"][win].astype(np.float64), d["sed"][win].astype(np.float64), d["units"][win]
    P64 = d["runoff"][win] * w64.runoff_share[wwin]
    h = up(h64, 3)
    sed = np.clip(up(sed64, 1), 0, None)
    sea_nn = up(d["ocean"][win].astype(np.uint8), 0).astype(bool)
    lab, _ = ndi.label(h < 0, np.ones((3, 3)))
    ids = np.unique(lab[sea_nn & (h < 0)])
    ocean = np.isin(lab, ids[ids > 0])
    # rock at 8 m: the design read on an 8 m raster of this box (snapped outward to the grid's 1,024 m lines), as a function
    # of place and the 8 m height
    w8 = World(DX, box=(x0 - 1, x1 + 1, y0 - 1, y1 + 1))
    rr, cc = (Z0 - w8.z0) // DX, (X0 - w8.x0) // DX
    sl8 = (slice(rr, rr + h.shape[0]), slice(cc, cc + h.shape[1]))
    z8 = np.full((w8.ny, w8.nx), -1000.0)
    z8[sl8] = h - sed
    units = w8.rock(z8)[sl8]
    Kw, Scw = w8.erodibility(w8.rock(z8))
    K, Sc = Kw[sl8], Scw[sl8]
    unit_names = np.array(w8.unit_names) if hasattr(w8, "unit_names") else np.array([])
    lat = w8.lat[sl8]
    # where the 64 m rivers run: drainage area of the 64 m surface, from the run's discharge
    q64 = d["q"][win].astype(np.float64) if "q" in d.files else None
    area0 = np.clip(up(q64 / 3.156e7, 1), 0, None).astype(np.float32) if q64 is not None else np.zeros(h.shape, np.float32)
    out = dict(h0=h, sed0=sed.astype(np.float32), ocean=ocean, P=np.clip(up(P64, 1), 0, None).astype(np.float32), units=units,
               K=K.astype(np.float32), Sc=Sc.astype(np.float32), q64=area0, lat=lat.astype(np.float32), unit_names=unit_names,
               dx=DX, x0=float(X0), z0=float(Z0), box=np.array(box), halo_km=HALO_KM, h64=d["h"][r0:r1, c0:c1])
    OUT.mkdir(parents=True, exist_ok=True)
    p = OUT / f"tile_{name}.npz"
    np.savez(p, **out)
    land = ~ocean
    names = unit_names if unit_names.size else None
    share = {str(names[u]) if names is not None else int(u): round(float((units[land] == u).mean()), 3) for u in np.unique(units[land])}
    print(f"{name}: {h.shape} at {DX} m in {time.time() - t0:.0f} s; land {land.mean():.0%}, highest {h.max():.0f} m, "
          f"runoff {np.median(out['P'][land]):.2f} m/yr (median), rock {share} -> {p}")
    return p


def load(name: str) -> dict:
    p = OUT / f"tile_{name}.npz"
    if not p.exists():
        prepare(name)
    return dict(np.load(p, allow_pickle=False))


if __name__ == "__main__":
    for n in sys.argv[1:] or ["west", "north", "east", "seam_a", "seam_b"]:
        prepare(n)
