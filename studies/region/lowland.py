"""Gentle lowland ground at 8 m: ours against real lowlands of the same kind (fourth cut, PROPOSAL).

    python3 -m studies.region.lowland fetch                       ->  out/region/real_lowland/<name>.npz (cached)
    python3 -m studies.region.lowland measure L0 L1 x0,x1,y0,y1 [OUT.json]   ->  ours on gentle ground beside the real ones

"Gentle ground" is ground whose slope over 64 m cells is under 5 degrees: the 64 m map's flats (floodplains, bogs, valley
fills, terraces, low rolling till or sediment). The test is apples to apples: each real lowland is averaged to 64 m in the
same way, its gentle ground picked by the same rule, then its 8 m slopes and local relief measured there.

Real places (Mapzen terrarium heights through studies/reference/fetch.py; US 3DEP about 10 m, New Zealand LINZ 8 m,
Canada CDEM about 20 m, so the Canadian place is a lower bound on roughness):
- Saanich peninsula, Vancouver Island: glacial-marine lowland, rolling farmland between rock knobs
- Willamette valley floor near Salem, Oregon: river terraces and floodplain, the Eola hills at the edge
- Skagit flats at Mount Vernon, Washington: delta and floodplain, levees and sloughs
- Fraser lowland's south side at Lynden, Washington: outwash and till uplands with peat bogs and creek ravines
- Canterbury plain's inland edge near Oxford, New Zealand: gravel fans and terraces meeting the foothills
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "region" / "real_lowland"

PLACES = [
    dict(name="saanich", lat=48.585, lon=-123.42, note="Saanich peninsula, Vancouver Island (CDEM, coarse)"),
    dict(name="willamette", lat=44.88, lon=-123.08, note="Willamette valley floor near Salem, Oregon"),
    dict(name="skagit", lat=48.42, lon=-122.37, note="Skagit flats at Mount Vernon, Washington"),
    dict(name="lynden", lat=48.93, lon=-122.45, note="Fraser lowland, Lynden, Washington"),
    dict(name="canterbury", lat=-43.33, lon=172.12, note="Canterbury plain's inland edge near Oxford, New Zealand"),
]


def fetch_all(size_km=10.0):
    from studies.reference import fetch
    OUT.mkdir(parents=True, exist_ok=True)
    for p in PLACES:
        path = OUT / f"{p['name']}.npz"
        if path.exists():
            continue
        q = dict(name=p["name"], lat=p["lat"], lon=p["lon"], width_km=size_km, height_km=size_km, cell_m=8.0)
        r = fetch.build(q, 6, fetch.Stats())
        h = r["height"].astype(np.float32)
        np.savez_compressed(path, h=h, sea=r["sea_filled"] | (h <= 0.0), native=float(r.get("native_res_m", np.nan)))
        print(p["name"], h.shape, float(h.min()), float(h.max()))


def slope_deg(h, dx):
    gy, gx = np.gradient(np.asarray(h, np.float64), float(dx))
    return np.degrees(np.arctan(np.hypot(gx, gy)))


def coarse_slope(h, dx=8.0, f=8):
    """Slope over 64 m cells (block means), read back at 8 m."""
    ny, nx = (h.shape[0] // f) * f, (h.shape[1] // f) * f
    b = h[:ny, :nx].reshape(ny // f, f, nx // f, f).mean(axis=(1, 3))
    s = slope_deg(b, dx * f)
    out = np.full(h.shape, np.nan)
    out[:ny, :nx] = np.repeat(np.repeat(s, f, 0), f, 1)
    return out


def water_flat(h, sea):
    """Open water in a real model is a flat sheet: cells whose 5 x 5 window has under 5 cm of range, in patches of 1 ha and
    up, plus the sea."""
    rng = ndi.maximum_filter(h, 5) - ndi.minimum_filter(h, 5)
    flat = rng < 0.05
    lab, n = ndi.label(flat)
    if n:
        size = ndi.sum(np.ones(h.shape), lab, np.arange(1, n + 1))
        flat = np.isin(lab, 1 + np.flatnonzero(size * 64 >= 1e4))
    return flat | sea


def gentle_stats(h, sea, dx=8.0, gentle_deg=5.0, s64=None, extra=None):
    """Numbers on gentle ground (64 m slope under gentle_deg, not water): shares of 8 m slope under 2, 5 and 10 degrees,
    median and p90 slope, local relief (range in a 100 m window, median and p90), and detrended relief (std of ground
    minus a 250 m mean)."""
    s8 = slope_deg(h, dx)
    s64 = coarse_slope(h, dx) if s64 is None else s64
    wet = water_flat(h, sea)
    m = (s64 < gentle_deg) & ~wet & ~sea
    m[:16], m[-16:], m[:, :16], m[:, -16:] = False, False, False, False
    if extra is not None:
        m &= extra
    k = int(round(100 / dx)) | 1
    rel = ndi.maximum_filter(h, k) - ndi.minimum_filter(h, k)
    det = h - ndi.uniform_filter(h, int(250 / dx) | 1)
    v = s8[m]
    if v.size < 100:
        return dict(km2=round(m.sum() * dx * dx / 1e6, 2))
    return dict(km2=round(m.sum() * dx * dx / 1e6, 2),
                share_under_2=round(float((v < 2).mean()), 3), share_under_5=round(float((v < 5).mean()), 3),
                share_under_10=round(float((v < 10).mean()), 3), median_slope=round(float(np.median(v)), 2),
                p90_slope=round(float(np.percentile(v, 90)), 2),
                relief100_median_m=round(float(np.median(rel[m])), 2), relief100_p90_m=round(float(np.percentile(rel[m], 90)), 2),
                detrended_std_m=round(float(det[m].std()), 2))


def real_table():
    rows = {}
    for p in PLACES:
        path = OUT / f"{p['name']}.npz"
        if not path.exists():
            continue
        d = np.load(path)
        rows[p["name"]] = gentle_stats(d["h"].astype(np.float64), d["sea"])
    return rows


def ours(l0_path, l1_path, box_km, dx=8.0):
    """Our 8 m ground on the 64 m map's gentle ground (the 64 m slope read from the 64 m map itself, not from the 8 m
    ground averaged), in box_km."""
    from studies.region.measure import cut
    d1 = np.load(l1_path)
    d0 = np.load(l0_path)
    box = [v * 1000 for v in box_km]
    h1 = cut(d1, box, "h").astype(np.float64)
    sea1 = cut(d1, box, "ocean", 0).astype(bool)
    h0 = cut(d0, box, "h").astype(np.float64)
    s64 = slope_deg(h0, dx)
    s64 = ndi.uniform_filter(s64, 8)
    lake = None
    if "surf" in d1.files:
        surf = cut(d1, box, "surf").astype(np.float64)
        lake = surf > h1 + 0.3
    sea_or_lake = sea1 | (lake if lake is not None else False)
    a = gentle_stats(h1, sea_or_lake, dx, s64=s64)
    b = gentle_stats(h0, cut(d0, box, "ocean", 0).astype(bool), dx, s64=s64)
    return dict(ours_8m=a, map_64m_interpolated=b)


if __name__ == "__main__":
    a = sys.argv[1:]
    if not a or a[0] == "fetch":
        fetch_all()
        print(json.dumps(real_table(), indent=1))
    elif a[0] == "measure":
        res = dict(real=real_table(), **ours(a[1], a[2], [float(v) for v in a[3].split(",")]))
        print(json.dumps(res, indent=1))
        if len(a) > 4:
            Path(a[4]).write_text(json.dumps(res, indent=1))
