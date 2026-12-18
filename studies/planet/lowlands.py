"""How much of East's lowland is land: per-province numbers, height shares and straight valleys for one result.

    python3 -m studies.planet.lowlands FILE [--lines OUT.png]

FILE is a planet-pass result (the whole world, or a region run such as out/planet/L0_64_east.npz); only East's
box is read. Land is h > 0, as on the maps. Provinces are the drawn ones read through the warp, so a province's
share counts every cell the design paints it on. Straight valleys use the same code and the same sea mask as
studies/planet/metrics.py (lin_valley_n5: valley segments 5 km or longer per 1,000 km2 of land).
"""
from __future__ import annotations

import argparse

import numpy as np
from scipy import ndimage as ndi

from sim.tectonics import World, load_config
from studies.planet import metrics as M

PROVINCES = ["east", "east_north_cape", "east_alps_front", "east_alps_core", "east_scarplands", "east_foreland", "east_basin",
             "east_massif", "east_graben", "east_causse", "east_south_cape", "east_estuary", "east_delta"]


def crop_to(d, box, dx):
    """Row and column slices of a saved run that cover `box` (km), snapped to the grid's 1024 m lines as World does."""
    x0, z0 = float(d["x0"]), float(d["z0"])
    g = snapped_box(box)
    r0, c0 = int(round((g[2] - z0) / dx)), int(round((g[0] - x0) / dx))
    r1, c1 = int(round((g[3] - z0) / dx)), int(round((g[1] - x0) / dx))
    return (slice(max(r0, 0), r1), slice(max(c0, 0), c1))


def snapped_box(box):
    from sim.grid import Grid
    g = Grid.load()
    snap = lambda v, o, lo, hi: int(min(max(o + round((v * 1000 - o) / 1024) * 1024, lo), hi))
    return snap(box[0], g.x0, g.x0, g.x1), snap(box[1], g.x0, g.x0, g.x1), snap(box[2], g.z0, g.z0, g.z1), snap(box[3], g.z0, g.z0, g.z1)


def shares(hh):
    return [(hh < 200).mean(), ((hh >= 200) & (hh < 500)).mean(), ((hh >= 500) & (hh < 1000)).mean(), (hh >= 1000).mean()]


def measure(path, lines_png=None, log=print):
    cfg = load_config()
    box = cfg["run"]["boxes"]["east"]
    d = np.load(path)
    dx = float(d["dx"])
    sl = crop_to(d, box, dx)
    h = d["h"][sl].astype(np.float64)
    w = World(int(dx), cfg=cfg, box=box)
    assert w.prov.shape == h.shape, (w.prov.shape, h.shape)
    names = [p["name"] for p in w.design.provinces]
    land = h > 0
    out = {}
    log(f"{'province':18s} {'cells km2':>9s} {'land':>5s} {'mean':>6s} {'max':>6s}  under 200 / 200-500 / 500-1000 / over 1000")
    for n in PROVINCES:
        i = names.index(n)
        m = w.prov == i
        hh = h[m & land]
        out[n] = dict(km2=m.sum() * dx * dx / 1e6, land=float(land[m].mean()) if m.any() else np.nan,
                      mean=float(hh.mean()) if hh.size else np.nan, max=float(hh.max()) if hh.size else np.nan)
        sh = shares(hh) if hh.size else [np.nan] * 4
        log(f"{n:18s} {out[n]['km2']:9.0f} {out[n]['land']:5.2f} {out[n]['mean']:6.0f} {out[n]['max']:6.0f}  " + " / ".join(f"{s:.2f}" for s in sh))
    ei = list(d["lands"]).index("east")
    el = land & (d["land_id"][sl] == ei)
    hh = h[el]
    out["east_all"] = dict(km2=el.sum() * dx * dx / 1e6, peak=float(hh.max()), shares=shares(hh))
    log(f"East land {out['east_all']['km2']:.0f} km2, peak {out['east_all']['peak']:.0f} m, shares " + " / ".join(f"{s:.2f}" for s in out["east_all"]["shares"]))
    # straight valleys, as metrics.py measures them on the whole landmass
    sea = d["ocean"][sl]
    surf = d["surf"][sl].astype(np.float64)
    z = np.where(~sea & (surf - h > 1.0), surf, h)
    lab, nlab = ndi.label(~sea, np.ones((3, 3)))
    cen = ndi.center_of_mass(np.ones_like(lab), lab, range(1, nlab + 1))
    x0, z0 = w.x0, w.z0
    bx = M.LANDMASSES["east"]
    keep = np.zeros(nlab + 1, bool)
    for k, (r, c) in enumerate(cen, 1):
        x, y = (x0 + (c + .5) * dx) / 1000, (z0 + (r + .5) * dx) / 1000
        dist = {nm: max(b[0] - x, 0, x - b[1]) + max(b[2] - y, 0, y - b[3]) for nm, b in M.LANDMASSES.items()}
        keep[k] = min(dist, key=dist.get) == "east"
    mine = keep[lab]
    win = M.crop(mine, int(3000 / dx), int(round(M.TILE_KM * 1000 / dx)))
    F = M.fields(z[win], ~mine[win])
    segs = M.straight_segments(M.line_masks(F)["valley"])
    land_km2 = F["land"].sum() * dx * dx / 1e6
    out["lin_valley_n5"] = sum(s[4] >= 5 for s in segs) * 1000 / land_km2
    out["lin_valley_n3"] = len(segs) * 1000 / land_km2
    log(f"straight valleys: {out['lin_valley_n5']:.2f} per 1000 km2 of 5 km or longer, {out['lin_valley_n3']:.2f} of 3 km or longer")
    oy, ox = win[0].start, win[1].start
    tokm = lambda r, c: ((x0 + (ox + c + .5) * dx) / 1000, (z0 + (oy + r + .5) * dx) / 1000)
    out["segments"] = [(*tokm(s[0], s[1]), *tokm(s[2], s[3]), s[4]) for s in segs]
    for s in sorted(out["segments"], key=lambda s: -s[4]):
        if s[4] >= 5:
            log(f"   {s[4]:.1f} km from ({s[0]:.1f}, {s[1]:.1f}) to ({s[2]:.1f}, {s[3]:.1f})")
    if lines_png:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from sim import maps
        img = maps.shade(np.where(h > 0, h, 0), dx, 1.6)
        img = np.where(h > 0, 0.35 + 0.65 * img, 0.25)
        fig, ax = plt.subplots(figsize=(14, 15), dpi=90)
        ext = [x0 / 1000, x0 / 1000 + h.shape[1] * dx / 1000, z0 / 1000 + h.shape[0] * dx / 1000, z0 / 1000]
        ax.imshow(img, cmap="gray", vmin=0, vmax=1, extent=ext)
        for f in w.design.fault_lines:
            ax.plot(f[:, 0], f[:, 1], color="#ff3b30", lw=0.5, alpha=0.5)
        for b in cfg["belts"].values():
            p = np.asarray(b["line"])
            ax.plot(p[:, 0], p[:, 1], color="#ffd60a", lw=0.6, ls="--", alpha=0.6)
        for s in out["segments"]:
            ax.plot([s[0], s[2]], [s[1], s[3]], color="#1f77ff", lw=1 + (s[4] >= 5) * 1.5)
        ax.contour(w.xk, w.yk, w.prov.astype(float), levels=np.arange(0.5, len(names)), colors="w", linewidths=0.3, alpha=0.5)
        ax.set(xlim=(box[0], box[1]), ylim=(box[3], box[2]))
        ax.set_title("East: straight valley segments (blue, thick = 5 km+); faults red; belt lines yellow; provinces white")
        fig.tight_layout()
        fig.savefig(lines_png)
        plt.close(fig)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("file")
    ap.add_argument("--lines")
    a = ap.parse_args()
    measure(a.file, a.lines)
