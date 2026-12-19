"""Numbers for an island tile against the real yardsticks (PROPOSAL study, iteration 8).

    python3 -m studies.islands.report TILE_reef8.npz NAME:x0,x1,y0,y1:kind [NAME:box:kind ...] [--out OUT.csv]

kind is "high" (ground and reef numbers) or "reef" (reef numbers only). The real places are measured once and cached in
out/islands/real/measured.json. Lagoon depths for real places come from studies/islands/places.py LITERATURE.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

from studies.islands import measure as M
from studies.islands.places import PLACES

ROOT = Path(__file__).resolve().parents[2]
CACHE = ROOT / "out" / "islands" / "real" / "measured.json"
KEYS = ["slope_med", "slope_p90", "top_m", "valley_depth_m", "valley_depth_p90_m", "valley_spacing_m", "gully_spacing_m",
        "ridge_angle_deg", "reef_flat_m", "lagoon_m", "pass_spacing_km", "lagoon_depth_med_m", "lagoon_depth_max_m"]


def real_numbers(names=None):
    done = json.loads(CACHE.read_text()) if CACHE.exists() else {}
    for p in PLACES:
        n = p["name"]
        if (names and n not in names) or n in done:
            continue
        f = ROOT / "out" / "islands" / "real" / f"{n}.npz"
        if not f.exists():
            continue
        d = np.load(f)
        dx = float(d["cell_m"])
        r = {}
        if p["kind"] != "atoll":
            r.update(M.ground(d["h"].astype(float), d["sea"], dx))
        r.update(M.reefs(d["h"].astype(float), d["sea"], d["reef"], dx, depth_known=False))
        done[n] = r
        CACHE.write_text(json.dumps(done, indent=1))
    return done


def ours(path, boxes):
    d = np.load(path)
    dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    out = {}
    for name, b, kind in boxes:
        sl = (slice(int((b[2] * 1e3 - z0) / dx), int((b[3] * 1e3 - z0) / dx)),
              slice(int((b[0] * 1e3 - x0) / dx), int((b[1] * 1e3 - x0) / dx)))
        h, sea = d["h"][sl].astype(float), d["ocean"][sl]
        r = {}
        if kind == "high":
            r.update(M.ground(h, sea, dx))
        code = d["shore8"][sl]
        reef = np.isin(code, [4, 5]) & sea
        lagoon = (code == 6) & d["reef_platform"][sl]
        r.update(M.reefs(h, sea, reef, dx, lagoon_mask=lagoon))
        out[name] = r
    return out


def main(argv):
    out_csv = None
    if "--out" in argv:
        i = argv.index("--out")
        out_csv = argv[i + 1]
        argv = argv[:i] + argv[i + 2:]
    boxes = []
    for a in argv[1:]:
        n, b, k = a.split(":")
        boxes.append((n, tuple(float(v) for v in b.split(",")), k))
    rows = {**{f"ours_{k}": v for k, v in ours(argv[0], boxes).items()}, **real_numbers()}
    print("place".ljust(18) + "".join(k[:14].rjust(15) for k in KEYS))
    for n, r in rows.items():
        print(n.ljust(18) + "".join((f"{r[k]:.1f}" if isinstance(r.get(k), float) and np.isfinite(r[k]) else "-").rjust(15) for k in KEYS))
    if out_csv:
        with open(out_csv, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["place"] + KEYS)
            for n, r in rows.items():
                w.writerow([n] + [round(r[k], 3) if isinstance(r.get(k), float) else "" for k in KEYS])


if __name__ == "__main__":
    main(sys.argv[1:])


def land_table(before, after, min_ha=2.0):
    """Land per island of the 64 m map (2 ha and more): the 64 m map, the 8 m pass and the reef step, in km2."""
    from scipy import ndimage as ndi
    from sim.reef8 import l0_on_tile
    a, b = dict(np.load(before)), np.load(after)
    dx = float(a["dx"])
    h64 = l0_on_tile(a)
    lab, n = ndi.label(h64 >= 0)
    rows = []
    zone_lab = ndi.grey_dilation(lab, size=int(2 * 150 / dx) + 1)          # each island's own 8 m coast may wander 150 m
    for k in range(1, n + 1):
        m64 = lab == k
        a64 = m64.sum() * dx * dx / 1e6
        if a64 * 100 < min_ha:
            continue
        zone = zone_lab == k
        l8 = (zone & ~a["ocean"].astype(bool) & (a["h"] > 0)).sum() * dx * dx / 1e6
        lr = (zone & ~b["ocean"].astype(bool) & (b["h"] > 0)).sum() * dx * dx / 1e6
        ys, xs = np.nonzero(m64)
        rows.append(dict(x=round(float(a["x0"]) / 1000 + xs.mean() * dx / 1000, 2), y=round(float(a["z0"]) / 1000 + ys.mean() * dx / 1000, 2),
                         km2_64=round(a64, 3), km2_8=round(l8, 3), km2_reef=round(lr, 3)))
    return rows


def lagoon_stats(path, box):
    """Lagoon water inside the reef ring of a box (x0, x1, y0, y1 km): area km2, mean, median and deepest depth m, and
    pinnacles (patch reefs rising to within 5 m of the surface) per km2 of lagoon deeper than 20 m, as Andrefouet and
    others (2020) count them."""
    from scipy import ndimage as ndi
    d = np.load(path)
    dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    sl = (slice(int((box[2] * 1e3 - z0) / dx), int((box[3] * 1e3 - z0) / dx)),
          slice(int((box[0] * 1e3 - x0) / dx), int((box[1] * 1e3 - x0) / dx)))
    h, code, P = d["h"][sl], d["shore8"][sl], d["reef_platform"][sl]
    lag = P & np.isin(code, [6, 7, 13, 14]) & (h < 0)
    dep = -h[lag]
    pin = P & (code == 7) & (h > -5)
    _, npin = ndi.label(pin)
    deep_km2 = float((lag & (h < -20)).sum() * dx * dx / 1e6)
    return dict(lagoon_km2=round(float(lag.sum() * dx * dx / 1e6), 2), mean_m=round(float(dep.mean()), 1),
                median_m=round(float(np.median(dep)), 1), deepest_m=round(float(np.percentile(dep, 99.9)), 1),
                mean_over_deepest=round(float(dep.mean() / np.percentile(dep, 99.9)), 2),
                pinnacles=npin, pinnacles_per_km2_deeper_20=round(npin / max(deep_km2, 1e-6), 2))
