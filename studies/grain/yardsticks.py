"""The yardstick table: both grain measures on real ground (PROPOSAL, grid-grain study).

    python3 -m studies.grain.yardsticks       ->  studies/grain/yardsticks.md, out/grain/yardsticks.json

Axis ratio: the median over 6 km windows (750 cells of 8 m, the size of our two test boxes) laid on a 3 x 3 lattice in
the 16 km box, windows with over 1 % sea left out; also the same raster turned 45 degrees (check of the measure: it
should read about 1/r). Straight valleys: on the full 16 km raster, sea as outlets."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from studies.grain.measure import axis_ratio, rotate45, straight_share_turned, BANDS
from studies.grain.places import PLACES
from studies.grain.real import load

ROOT = Path(__file__).resolve().parents[2]
DX = 8.0
WIN = 750
SHOW = ((16, 40), (40, 80), (80, 160), (160, 256), (256, 640))


def window_ratios(h, sea, win=WIN):
    n = h.shape[0]
    offs = np.linspace(0, n - win, 3).astype(int)
    rows = []
    for oy in offs:
        for ox in offs:
            if sea[oy:oy + win, ox:ox + win].mean() > 0.01:
                continue
            rows.append(axis_ratio(h[oy:oy + win, ox:ox + win], DX))
    if not rows:
        return {b: float("nan") for b in BANDS}, 0
    return {b: float(np.median([r[b] for r in rows])) for b in rows[0]}, len(rows)


def measure_box(h, sea=None, spectral_whole=False):
    """Both measures on one raster. spectral_whole: the axis ratio on the whole raster (our 6 km boxes)."""
    sea = np.zeros(h.shape, bool) if sea is None else sea
    if spectral_whole:
        ar, nw = axis_ratio(np.where(sea, np.nan, h), DX, mask=sea), 1
    else:
        ar, nw = window_ratios(h, sea)
    ss = straight_share_turned(h, DX, sea)
    return dict(axis=ar, windows=nw, straight=ss)


def main():
    res = {}
    for p in PLACES:
        h, sea = load(p["name"])
        m = measure_box(h, sea)
        hr = rotate45(np.where(sea, np.nan, h))
        sr = ~np.isfinite(hr)
        hr = np.where(sr, np.nanmean(hr), hr)
        rot, _ = window_ratios(hr, sr, win=min(WIN, hr.shape[0]))
        m["axis_rot45"] = rot
        res[p["name"]] = m
        print(p["name"], {f"{a}-{b}": round(v, 2) for (a, b), v in m["axis"].items()},
              "rot", {f"{a}-{b}": round(v, 2) for (a, b), v in rot.items()},
              {k: round(v, 3) for k, v in m["straight"].items()}, flush=True)
    out = ROOT / "out" / "grain"
    out.mkdir(parents=True, exist_ok=True)
    js = {k: dict(axis={f"{a}-{b}": v for (a, b), v in m["axis"].items()},
                  axis_rot45={f"{a}-{b}": v for (a, b), v in m["axis_rot45"].items()},
                  windows=m["windows"], straight=m["straight"]) for k, m in res.items()}
    (out / "yardsticks.json").write_text(json.dumps(js, indent=1))
    write_md(js)
    return js


def write_md(js, ours=None, path=ROOT / "studies" / "grain" / "yardsticks.md"):
    kind = {p["name"]: p["kind"] for p in PLACES}
    cols = [f"{a}-{b}" for a, b in SHOW]
    L = ["# Grid grain yardsticks (PROPOSAL)", "",
         "Real ground: USGS 3DEP 1/3 arc-second (about 10 m) through the project's terrarium fetcher, resampled to 8 m, 16 km boxes.",
         "Axis ratio = power along the diagonals / power along the grid axes (1 = no grain); median of 6 km windows. "
         "'turned' = the same DEM turned 45 degrees (should read about 1/r: a check of the measure).",
         "Straight valleys: share of channel length (channels over 0.1 km2, main stems, traced on the raster turned 22.5 degrees so the "
         "tracer's own grid sits off the world's) in runs over 400 m whose cells stay within 12 m of the run's chord. 'on grid' = runs within "
         "5 degrees of 0, 45, 90, 135 (40 degrees in all); 'control' = runs within 2.5 degrees of the eight bearings halfway between the world "
         "grid and the tracer's grid (also 40 degrees in all); 'grid excess' = on grid / control (1 = world grid bearings not favoured).", "",
         "| place | kind | " + " | ".join(f"axis {c} m" for c in cols) + " | turned 16-40 | turned 40-80 | straight on grid | straight control | grid excess | channel km |",
         "|---|---|" + "---|" * (len(cols) + 6)]
    rows = list(js.items()) + (list(ours.items()) if ours else [])
    for name, m in rows:
        a = m["axis"]
        t = m.get("axis_rot45") or {}
        s = m["straight"]
        L.append(f"| {name} | {kind.get(name, 'ours')} | " + " | ".join(f"{a.get(c, float('nan')):.2f}" for c in cols)
                 + f" | {t.get('16-40', float('nan')):.2f} | {t.get('40-80', float('nan')):.2f} | {s['grid']:.3f} | {s['control']:.3f} | {s['excess']:.2f} | {s['length_km']:.0f} |")
    path.write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
