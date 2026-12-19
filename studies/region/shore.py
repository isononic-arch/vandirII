"""Shore platforms, closed hollows and low-stand furrows on a regional (8 m) tile (PROPOSAL tool, 19 December).

    python3 -m studies.region.shore L1.npz x0,x1,y0,y1 [OUT.json]

x0,x1,y0,y1 (world km) is the part of the tile to measure (leave out the margin). Prints:

- platform widths: from each shoreline, the width of the low, gentle, rocky band in front of the first rise (ground
  from 3 m below to 4 m above the sea, gentler than 4 degrees, under 3 m of loose cover), at sheltered shores (wave
  power from fetch under 15 % of an open coast's, sim/region.fetch_power) and open shores (over 60 %). Real shore
  platforms: tens of metres in sheltered water, 100 to 500 m on open ocean coasts (the Wairarapa coast, the Vale of
  Glamorgan).
- closed hollows: land standing more than 0.3 m and 1 m below its spill point (priority flood), in km2, and the
  lakes the river step kept (`riv_lake`).
- furrows: on sea floor deeper than 2 m, the mean depth of channels narrower than 64 m (grey closing minus ground),
  the low-stand channels left on drowned floors.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from sim import region
from sim.grid import Grid
from sim.tectonics import load_config


def slope_deg(h, dx):
    gy, gx = np.gradient(h, dx)
    return np.degrees(np.arctan(np.hypot(gx, gy)))


def platform_widths(h, sed, sea, power, dx):
    """Widths (m) of the low gentle rocky band at each shore, by the shore's wave power class."""
    land = ~sea
    band = land & (h > -3) & (h < 4) & (slope_deg(h, dx) < 4) & (sed < 3)
    shore = land & ndi.binary_dilation(sea, structure=np.ones((3, 3)))
    seeds = band & shore
    lab, n = ndi.label(band, structure=np.ones((3, 3)))
    touch = np.zeros(n + 1, bool)
    touch[np.unique(lab[seeds])] = True
    touch[0] = False
    apron = touch[lab]
    dsea, idx = ndi.distance_transform_edt(~sea, return_indices=True)
    edge = apron & ndi.binary_dilation(land & ~apron & ~shore, structure=np.ones((3, 3)))   # the foot of the first rise
    w = dsea[edge] * dx
    p = power[idx[0][edge], idx[1][edge]]                 # wave power at the nearest sea cell
    out = {}
    for name, m in (("sheltered", p < 0.15), ("open", p > 0.6)):
        v = w[m]
        out[name] = dict(n=int(v.size), median_m=round(float(np.median(v)), 1) if v.size else None,
                         p90_m=round(float(np.percentile(v, 90)), 1) if v.size else None)
    # shores with no apron at all count as width 0
    shore_p = power[idx[0][shore], idx[1][shore]]
    has = ndi.binary_dilation(apron, structure=np.ones((3, 3)))[shore]
    for name, m in (("sheltered", shore_p < 0.15), ("open", shore_p > 0.6)):
        out[name]["shore_cells"] = int(m.sum())
        out[name]["share_with_apron"] = round(float(has[m].mean()), 3) if m.any() else None
    return out


def furrows(h, sea, dx, width_m=64.0):
    r = max(1, int(round(width_m / dx / 2)))
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    c = ndi.grey_closing(h, footprint=(xx * xx + yy * yy) <= r * r) - h
    m = sea & (h < -2)
    v = c[m]
    return dict(mean_m=round(float(v.mean()), 3) if v.size else None, share_over_0p5m=round(float((v > 0.5).mean()), 4) if v.size else None)


def main(argv):
    d = np.load(argv[0])
    x0, x1, y0, y1 = (float(v) * 1000 for v in argv[1].split(","))
    dx = float(d["dx"])
    X0, Z0 = float(d["x0"]), float(d["z0"])
    r0, r1 = int((y0 - Z0) / dx), int((y1 - Z0) / dx)
    c0, c1 = int((x0 - X0) / dx), int((x1 - X0) / dx)
    h = d["h"].astype(np.float64)
    sea = d["ocean"].astype(bool)
    cfg = load_config()
    W = region.Whole(cfg, Grid.load())
    box = (int(X0), int(X0 + h.shape[1] * dx), int(Z0), int(Z0 + h.shape[0] * dx))
    power = region.fetch_power(W, h, box, int(dx), 0.0, cfg["region"])
    grid = W.grid
    sl = np.s_[r0:r1, c0:c1]
    out = dict(tile=argv[0], box_km=[v / 1000 for v in (x0, x1, y0, y1)])
    out["platforms"] = platform_widths(h[sl], d["sed"][sl], sea[sl], power[sl], dx)
    surf, _ = region.flood_surface(h, dx, (int((Z0 - grid.z0) // dx), int((X0 - grid.x0) // dx)), 1e-5)
    dep = np.where(sea, 0.0, surf - h)[sl]
    out["hollows"] = dict(over_0p3m_km2=round(float((dep > 0.3).sum()) * dx * dx / 1e6, 3),
                          over_1m_km2=round(float((dep > 1.0).sum()) * dx * dx / 1e6, 3))
    if "riv_lake" in d.files:
        out["hollows"]["river_step_lakes_km2"] = round(float((d["riv_lake"][sl] & ~sea[sl]).sum()) * dx * dx / 1e6, 3)
    out["furrows"] = furrows(h[sl], sea[sl], dx)
    js = json.dumps(out, indent=1)
    print(js)
    if len(argv) > 2:
        Path(argv[2]).write_text(js)


if __name__ == "__main__":
    main(sys.argv[1:])
