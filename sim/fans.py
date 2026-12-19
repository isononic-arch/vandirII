"""Alluvial fans at the foot of dry slopes on an 8 m tile (PROPOSAL, 19 December 2026; checklist 2.80).

    python3 -m sim.fans TILE.npz [GROUND.npz]   ->  out/southwest/<tile>_fans.npz (+ .json)

Where a ravine draining at least `min_area_km2` leaves steep ground for gentle ground (its apex), flash floods drop
their gravel in a cone. The cone's gradient and area follow the ravine's catchment (Bull 1962's power laws, fitted to
Death Valley's fans measured here); the cone is laid only where it stands above today's ground, inside a sector about
the ravine's direction, with a fanhead trench near the apex and shallow distributary channels across it. In 0.25 m of
rain the ravines run a few times a year at most, so fans are built of bouldery gravel with desert pavement on the
older lobes. Settings: `fans` in config/southwest.yaml.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parent.parent
CFG = ROOT / "config" / "southwest.yaml"
OUT = ROOT / "out" / "southwest"


def apexes(h, area, rec, ocean, dx, c, exclude=None):
    """Channel cells where the ground above is steep and the ground just below is gentle."""
    hs = ndi.gaussian_filter(h, 24.0 / dx)
    S = np.degrees(np.arctan(np.hypot(*np.gradient(hs, float(dx)))))
    ny, nx = h.shape
    up_steep = ndi.uniform_filter(S, int(300 / dx))                 # mean slope round the cell, 300 m across
    dn = ndi.uniform_filter(S, int(160 / dx))
    from studies.southwest.measure import incision
    inc = incision(h, dx, 240.0)
    conf = ndi.uniform_filter(inc, 5)
    cand = (area >= c["min_area_km2"]) & ~ocean & ((dn < c["gentle_deg"]) | ((area >= c["conf_area_km2"]) & (conf < c["open_m"])))
    if exclude is not None:
        cand &= ~exclude
    r = rec.ravel()
    out = []
    taken = np.zeros(h.shape, bool)
    for i in np.flatnonzero(cand.ravel())[np.argsort(-area.ravel()[cand.ravel()])]:
        # walk up the channel 300 m: the steepest upstream branch is the one with most area
        ri, ci = divmod(i, nx)
        if taken[ri, ci]:
            continue
        # upstream cell with the largest area
        j, steep = i, []
        for _ in range(int(300 / dx)):
            rr, cc = divmod(j, nx)
            nb = [(rr + a, cc + b) for a in (-1, 0, 1) for b in (-1, 0, 1) if (a or b) and 0 <= rr + a < ny and 0 <= cc + b < nx]
            ups = [(area[p], p) for p in nb if r[p[0] * nx + p[1]] == j]
            if not ups:
                break
            _, p = max(ups)
            j = p[0] * nx + p[1]
            steep.append(S[p])
        jr, jc = divmod(j, nx)
        confined = area[ri, ci] >= c["conf_area_km2"] and conf[jr, jc] > c["confined_m"] and conf[ri, ci] < c["open_m"]
        if len(steep) < 10 or (np.median(steep) < c["steep_deg"] and not confined):
            continue
        out.append((ri, ci, float(area[ri, ci]), j))
        rad = int(np.sqrt(min(c["area_a"] * area[ri, ci] ** c["area_b"], c["max_km2"]) * 1e6) / dx)
        taken[max(ri - rad, 0):ri + rad, max(ci - rad, 0):ci + rad] = True
    return out


def run(tile, ground=None, out=None, cfg=None, log=print):
    from studies.southwest.measure import d8_area
    cfg = cfg or yaml.safe_load(CFG.read_text())
    c = cfg["fans"]
    t = np.load(tile)
    dx, x0, z0 = int(t["dx"]), int(t["x0"]), int(t["z0"])
    g = np.load(ground) if ground else None
    h = (g["h"] if g is not None else t["h"]).astype(np.float64)
    oc = t["ocean"]
    excl = None
    if ground is not None:
        lk = np.load(str(ground).replace("_lava", "_lakes")) if "_lava" in str(ground) else g
        if "basin" in lk:
            excl = ndi.binary_dilation(lk["basin"] | lk["lake"] | lk["salt_flat"], iterations=8)
    area, rec = d8_area(h, oc, dx)
    ap = apexes(h, area, rec, oc, dx, c, excl)
    ny, nx = h.shape
    yy, xx = np.mgrid[:ny, :nx]
    hn = h.copy()
    fan = np.zeros(h.shape, np.float32)
    rep = []
    for k, (r0, c0, A, up) in enumerate(ap):
        ur, uc = divmod(up, nx)
        d = np.arctan2(r0 - ur, c0 - uc)                            # direction the ravine runs at the apex
        Sf = max(c["slope_a"] * A ** -c["slope_b"], np.tan(np.radians(c["slope_min_deg"])))
        Af = min(c["area_a"] * A ** c["area_b"], c["max_km2"])
        R = np.sqrt(Af * 1e6 / (np.radians(c["sector_deg"]) * 1.0)) / dx   # sector of half-angle s has area s R^2
        win = (slice(max(r0 - int(R) - 2, 0), min(r0 + int(R) + 3, ny)), slice(max(c0 - int(R) - 2, 0), min(c0 + int(R) + 3, nx)))
        dr, dc = yy[win] - r0, xx[win] - c0
        rr = np.hypot(dr, dc)
        ang = np.abs((np.arctan2(dr, dc) - d + np.pi) % (2 * np.pi) - np.pi)
        sec = np.radians(c["sector_deg"])
        edge = np.clip((sec - ang) / 0.3, 0, 1) * np.clip((R - rr) / (0.15 * R), 0, 1)
        # the ground along the ravine's own path below the apex sets how far the cone can reach before it would be
        # thicker than thick_max_m at the apex: R = thick / (fan gradient - ground gradient)
        pr, j = [], r0 * nx + c0
        rv = rec.ravel()
        for _ in range(int(R) + 1):
            if rv[j] < 0:
                break
            j = rv[j]
            pr.append(j)
        if len(pr) < 4:
            continue
        zs = h.ravel()[pr]
        Sg = max((h[r0, c0] - zs[-1]) / (len(pr) * dx), 0.0)
        R = min(R, c["thick_max_m"] / max(Sf - Sg, 1e-3) / dx)
        z_apex = h[r0, c0] + min(c["thick_max_m"], R * dx * max(Sf - Sg, 0))
        cone = z_apex - rr * dx * Sf * (1 + 0.15 * (1 - np.clip(rr / R, 0, 1)))
        # trench and distributaries (position-keyed)
        X = (x0 + xx[win] * dx) / 1000.0
        # distributary channels radiating from the apex, each wandering (position-keyed noise on its bearing), shallow,
        # fading out toward the toe; the fanhead trench is the deepest near the apex (Hanaupah's and Tenerife's fans)
        from studies.relief.common import fbm
        Xm, Ym = (x0 + xx[win] * dx).astype(np.float64), (z0 + yy[win] * dx).astype(np.float64)
        th = np.arctan2(dr, dc) - d + 0.35 * fbm(Xm, Ym, 600.0, 60.0, 2.0, 7100 + k) * np.clip(rr / max(R, 1), 0, 1)
        lanes = np.abs(((th / (2 * sec / c["channels"])) + 0.5) % 1.0 - 0.5) * (2 * sec / c["channels"]) * rr * dx   # m off the nearest lane
        chan = c["channel_m"] * np.exp(-(lanes / 6.0) ** 2) * np.clip(1 - rr / R, 0, 1) ** 0.5
        trench = c["trench_m"] * np.exp(-(np.abs(th) * rr * dx / 8.0) ** 2) * np.clip(1 - rr / (0.4 * R), 0, 1)
        new = cone - chan - trench
        add = np.clip(new - h[win], 0, c["thick_max_m"]) * edge
        hn[win] = np.maximum(hn[win], h[win] + add)
        fan[win] = np.maximum(fan[win], add)
        rep.append(dict(x=round((x0 + c0 * dx) / 1000, 2), y=round((z0 + r0 * dx) / 1000, 2), catch_km2=round(A, 2),
                        slope_deg=round(float(np.degrees(np.arctan(Sf))), 1), fan_km2=round(float((add > 0.3).sum()) * dx * dx / 1e6, 2),
                        thick_max_m=round(float(add.max()), 1)))
    log(f"{len(rep)} fans")
    name = Path(tile).stem.replace("L1_", "")
    OUT.mkdir(parents=True, exist_ok=True)
    out = Path(out or OUT / f"{name}_fans.npz")
    np.savez_compressed(out, dx=dx, x0=x0, z0=z0, h=hn.astype(np.float32), fan_m=fan)
    out.with_suffix(".json").write_text(json.dumps(rep, indent=1))
    for r in rep:
        log(json.dumps(r))
    return rep


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    run(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
