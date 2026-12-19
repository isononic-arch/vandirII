"""Where inside spot B the crater sits (PROPOSAL, the lead's ruling of 19 December): within search_m of the spot, the centre
whose rim footprint (radius foot_ratio x R) blocks the least upslope catchment and lies on the gentlest ground (a broad
interfluve or bench), as real craters in the line-up do (Meteor, Wolfe Creek, Lonar on plains or plateau tops).

    python3 -m studies.east.crater_site            -> the best three, and pictures out/east/crater_site.jpg

Read on the crater tile's ground after the sea-level cycle (before any East step), so the choice does not depend on the
crater itself; the chosen centre goes in config/east.yaml by hand (one place, world-keyed)."""
from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

from sim.tectonics import ROOT
from sim.transfer import CFG, drainage_area


def score_sites(h, ocean, x0, z0, dx, origin, cx, cz, R, search_m=1000.0, step_m=40.0, foot_ratio=1.3):
    A, recv = drainage_area(h, ocean, dx, origin)
    hs = ndi.gaussian_filter(h, 100.0 / dx)
    gy, gx = np.gradient(hs, dx)
    slope = np.degrees(np.arctan(np.hypot(gx, gy)))
    ny, nx = h.shape
    rflat = np.asarray(recv).ravel()
    rows = []
    rf = foot_ratio * R
    for ox in np.arange(-search_m, search_m + 1, step_m):
        for oz in np.arange(-search_m, search_m + 1, step_m):
            if ox * ox + oz * oz > search_m * search_m:
                continue
            X, Z = cx + ox, cz + oz
            c, r = (X - x0) / dx, (Z - z0) / dx
            n = int(rf / dx) + 3
            r0, r1, c0, c1 = int(r) - n, int(r) + n + 1, int(c) - n, int(c) + n + 1
            if r0 < 0 or c0 < 0 or r1 > ny or c1 > nx:
                continue
            yy, xx = np.mgrid[r0:r1, c0:c1]
            d = np.hypot((xx + 0.5) * dx + x0 - X, (yy + 0.5) * dx + z0 - Z)
            inside = d <= rf
            if ocean[r0:r1, c0:c1][inside].any():
                continue
            ring = (d > rf) & (d <= rf + 1.5 * dx)                  # cells just outside the footprint
            idx = (yy * nx + xx)[ring]
            tgt = rflat[idx]
            ok = tgt >= 0
            tr_, tc_ = np.divmod(np.where(ok, tgt, 0), nx)
            into = ok & (np.hypot((tc_ + 0.5) * dx + x0 - X, (tr_ + 0.5) * dx + z0 - Z) <= rf)
            blocked = float(A[yy[ring][into], xx[ring][into]].sum())
            rows.append(dict(x_km=X / 1000, y_km=Z / 1000, off_m=float(np.hypot(ox, oz)), blocked_km2=blocked,
                             slope_deg=float(slope[r0:r1, c0:c1][inside].mean()),
                             relief_m=float(np.ptp(hs[r0:r1, c0:c1][inside]))))
    for row in rows:                                               # equal weight: 0.1 km2 blocked ~ 3 degrees of slope
        row["score"] = row["blocked_km2"] / 0.1 + row["slope_deg"] / 3.0
    rows.sort(key=lambda r: r["score"])
    return rows, A, slope


def main():
    from sim.grid import Grid
    c = CFG["crater"]
    d = np.load(ROOT / "out" / "region" / "_state_east_crater_sea.npz")
    g = Grid.load()
    o = d["origin"]
    dx = float(d["dx"])
    x0, z0 = g.x0 + int(o[1]) * dx, g.z0 + int(o[0]) * dx
    h, ocean = d["h"].astype(np.float64), d["ocean"]
    cx, cz = float(c.get("spot_x_km", c["x_km"])) * 1000, float(c.get("spot_y_km", c["y_km"])) * 1000
    R = float(c["diameter_m"]) / 2
    rows, A, slope = score_sites(h, ocean, x0, z0, dx, (int(o[0]), int(o[1])), cx, cz, R)
    print("spot B itself:", [r for r in rows if r["off_m"] == 0])
    best = []
    for r in rows:                                                 # three candidates at least 400 m apart
        if all(np.hypot(r["x_km"] - b["x_km"], r["y_km"] - b["y_km"]) > 0.4 for b in best):
            best.append(r)
        if len(best) == 3:
            break
    for b in best:
        print({k: round(v, 3) for k, v in b.items()})
    # picture: hillshade with the search circle, the three footprints, channels over 0.05 km2
    from PIL import Image, ImageDraw
    from studies.east.draw import panel
    n = int((1000 + 1.3 * R + 600) / dx)
    rc, cc = int((cz - z0) / dx), int((cx - x0) / dx)
    sl = (slice(rc - n, rc + n), slice(cc - n, cc + n))
    im = np.clip(panel(h[sl], ocean[sl], dx), 0, 1)
    im[A[sl] > 0.05] = [0.1, 0.3, 0.9]
    img = Image.fromarray((im * 255).astype(np.uint8)).resize((2 * n * 2, 2 * n * 2))
    dr = ImageDraw.Draw(img)
    k = 2
    def circ(X, Z, rad, col, w=2):
        px, pz = ((X - x0) / dx - (cc - n)) * k, ((Z - z0) / dx - (rc - n)) * k
        rr = rad / dx * k
        dr.ellipse([px - rr, pz - rr, px + rr, pz + rr], outline=col, width=w)
    circ(cx, cz, 1000, (255, 255, 255), 1)
    circ(cx, cz, 1.3 * R, (120, 120, 120), 2)
    for b, col in zip(best, [(255, 0, 0), (255, 160, 0), (255, 255, 0)]):
        circ(b["x_km"] * 1000, b["y_km"] * 1000, 1.3 * R, col, 3)
    out = ROOT / "out" / "east" / "crater_site.jpg"
    img.save(out, quality=85)
    print(out)
    return best


if __name__ == "__main__":
    main()
