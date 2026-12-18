"""Check the whole-map climate against real stations, and look for straight rain edges. PROPOSAL study.

    python3 -m studies.climate.check [L0.npz [veg.npz]]     ->  printed report (defaults: out/planet/L0_64.npz, out/veg/veg_64.npz)

What it measures:
- Straight rain edges: for each rain line (0.3 m, 0.35 m ...), the longest east-west stretch along which the line keeps
  to one 64 m row. A real rain line wanders; a line that keeps to one row for many km is drawn by latitude alone.
- How much open-sea rain varies along a row (zero when rain over the sea depends on latitude alone).
- Sea-level temperatures on the coasts of each land, by latitude, with the coldest and warmest month.
- The cloud belt on South-west: its coldest month.
- The climatic treeline (warmest month 10 C) by latitude, on the coast and inland.
- Lasting snow: area, lowest and median height.
- Lakes in dry country: rain, evaporation and whether the inflow could keep them full.

Positions are world km, x east and y south.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from sim import veg
from sim.tectonics import ROOT

L0 = ROOT / "out" / "planet" / "L0_64.npz"
VEG = ROOT / "out" / "veg" / "veg_64.npz"
YEAR = 3.156e7

# Real stations used for the checks (rounded long-term normals; annual mean, coldest and warmest month in C, rain in m).
# A mix of analogues: no land copies one real place.
STATIONS = """\
  Funchal, Madeira          32.6 N   58 m   annual 19.6  coldest 16.2  warmest 23.4  rain 0.6
  Ponta Delgada, Azores     37.8 N   35 m   annual 17.6  coldest 14.3  warmest 22.4  rain 0.95
  A Coruna, Galicia         43.4 N   58 m   annual 14.8  coldest 10.5  warmest 19.6  rain 1.0
  Brest, Brittany           48.4 N   94 m   annual 11.7  coldest  6.8  warmest 16.8  rain 1.2
  Tofino, Vancouver Island  49.1 N   24 m   annual  9.6  coldest  4.8  warmest 14.4  rain 3.3
  Valentia, Ireland         51.9 N   24 m   annual 10.9  coldest  7.3  warmest 15.3  rain 1.5
  Stornoway, Hebrides       58.2 N   15 m   annual  8.3  coldest  4.4  warmest 12.7  rain 1.25
  Bergen, Norway            60.4 N   12 m   annual  8.0  coldest  2.0  warmest 15.0  rain 2.3
  Floro, Norway             61.6 N    8 m   annual  7.4  coldest  2.4  warmest 13.9  rain 2.0
  Madeira's laurel forest   32.7 N  300-1300 m  coldest month about 9-10 C at the cloud belt, 1.5-3 m rain plus fog
  Lasting snow, west Norway 60-62 N  no lasting snow below about 1,100-1,200 m on the wettest outer coast (Alfotbreen),
                            1,400-1,600 m typical (Folgefonna, Jostedalsbreen)
  Treeline: west Norway coast 400-600 m; Vosges about 1,250 m; outer Alps 1,800-1,900 m; inner Alps 2,100-2,300 m;
            Pyrenees 2,200-2,400 m; Madeira: tree heath to the 1,862 m top"""


def contour_runs(p, mask, thr, dx):
    """Longest east-west stretch (km) along which the line p = thr keeps to one row, and that row's index."""
    a = p >= thr
    cross = (a[:-1] != a[1:]) & mask[:-1] & mask[1:]
    best, row = 0, -1
    for r in np.flatnonzero(cross.any(1)):
        c = np.concatenate([[0], cross[r].astype(np.int8), [0]])
        d = np.diff(c)
        starts, ends = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
        n = (ends - starts).max()
        if n > best:
            best, row = n, r
    return best * dx / 1000.0, row


def straight_edges(d, lines=(0.3, 0.35, 0.4, 0.5, 0.6, 0.75, 1.0, 1.25, 1.5, 2.0)):
    """Per rain line: longest one-row stretch over land and over the whole map (km), with its y."""
    p, h, dx = d["rain"], d["h"], float(d["dx"])
    z0 = float(d["z0"])
    land = h > 0
    land_near = ndi.binary_dilation(land, iterations=2)
    every = np.ones_like(land)
    out = []
    for thr in lines:
        kl, rl = contour_runs(p, land_near, thr, dx)
        ka, ra = contour_runs(p, every, thr, dx)
        out.append((thr, kl, (z0 + dx * (rl + 1)) / 1000.0 if rl >= 0 else np.nan, ka, (z0 + dx * (ra + 1)) / 1000.0 if ra >= 0 else np.nan))
    return out


def sea_row_variation(d):
    """Median, over rows, of the spread (90th less 10th percentile over the row's mean) of rain over open sea
    more than 10 km from land."""
    land = d["h"] > 0
    far = ndi.distance_transform_edt(~land) * float(d["dx"]) > 10000.0
    p = d["rain"]
    cv = []
    for r in range(0, p.shape[0], 8):
        v = p[r][far[r]]
        if v.size > 200:
            a, b = np.percentile(v, [10, 90])
            cv.append((b - a) / max(v.mean(), 1e-6))
    return float(np.median(cv)) if cv else np.nan


def report(l0_path=L0, veg_path=VEG, log=print):
    d = np.load(l0_path, allow_pickle=True)
    dx = float(d["dx"])
    lines = [f"run: {l0_path}", ""]
    lines.append("STRAIGHT RAIN EDGES: longest east-west stretch (km) along which each rain line keeps to one 64 m row")
    lines.append("  rain m   near land (km, at y)     whole map incl. sea (km, at y)")
    for thr, kl, yl, ka, ya in straight_edges(d):
        lines.append(f"  {thr:5.2f}   {kl:6.1f} at y {yl:6.1f}      {ka:6.1f} at y {ya:6.1f}")
    lines.append(f"  open sea (over 10 km from land): median spread of rain along a row {sea_row_variation(d):.3f} of the row mean")
    lines.append("")
    if veg_path is not None and Path(veg_path).exists():
        out = veg.load(Path(veg_path))
        v = out["drivers"]
        lid = d["land_id"].ravel()[out["flat"]]
        lands = list(d["lands"])
        h, lat = v["h"], v["lat"]
        land = h > 0
        cell = float(out["dx"]) ** 2 / 1e6
        lines.append("SEA-LEVEL COASTS (ground under 60 m within 2 km of the sea): medians of annual mean, coldest and warmest month, rain")
        for i, n in enumerate(lands):
            m0 = land & (lid == i) & (h < 60) & (v["dist_sea"] < 2000)
            if m0.sum() < 30:
                continue
            for a in range(int(np.floor(lat[m0].min() / 2) * 2), int(lat[m0].max()) + 1, 2):
                m = m0 & (lat >= a) & (lat < a + 2)
                if m.sum() < 15:
                    continue
                lines.append(f"  {n:12s} {a:2d}-{a + 2:2d} N: annual {np.median(v['temp'][m]):5.1f}  coldest {np.median(v['tc'][m]):5.1f}  "
                             f"warmest {np.median(v['tw'][m]):5.1f}  rain {np.median(v['rain'][m]):4.2f}  ({m.sum()} cells)")
        lines.append("")
        sw = lands.index("southwest") if "southwest" in lands else -1
        m = land & (lid == sw) & (v["fog"] > 0.5)
        if m.any():
            lines.append(f"SOUTH-WEST CLOUD BELT (fog over 0.5): {m.sum() * cell:.0f} km2, height {np.median(h[m]):.0f} m, coldest month "
                         f"{np.median(v['tc'][m]):.1f} C (10th-90th {np.percentile(v['tc'][m], 10):.1f} to {np.percentile(v['tc'][m], 90):.1f}), "
                         f"warmest {np.median(v['tw'][m]):.1f}, rain with fog {np.median(v['pe'][m]):.2f} m")
            lines.append("")
        lines.append("CLIMATIC TREELINE (warmest month 10 C), by latitude band: median of the height where tw would be 10 C")
        for a in range(14, 62, 4):
            m = land & (lat >= a) & (lat < a + 4)
            if m.sum() < 300:
                continue
            lift = h[m] + (v["tw"][m] - 10.0) / 0.006
            co, inl = v["cont"][m] < 0.3, v["cont"][m] > 0.55
            hi = h[m] > 800
            lines.append("  %2d-%2d N: coast %5.0f m, inland %5.0f m, inland on ground over 800 m %5.0f m" % (
                a, a + 4, np.median(lift[co]) if co.any() else np.nan, np.median(lift[inl]) if inl.any() else np.nan,
                np.median(lift[inl & hi]) if (inl & hi).sum() > 20 else np.nan))
        lines.append("")
        perm = land & (v["perm"] > 0.5)
        lines.append("LASTING SNOW (snow that outlasts the summer, over 0.5)")
        for i, n in enumerate(lands):
            m = perm & (lid == i)
            if m.any():
                lines.append(f"  {n:12s} {m.sum() * cell:6.1f} km2, lowest {h[m].min():5.0f} m, 5th percentile {np.percentile(h[m], 5):5.0f} m, "
                             f"median {np.median(h[m]):5.0f} m, latitudes {lat[m].min():.1f}-{lat[m].max():.1f}")
        if not perm.any():
            lines.append("  none")
        lines.append("")
    lines += lakes(d)
    lines.append("")
    lines.append("REAL FIGURES USED")
    lines.append(STATIONS)
    txt = "\n".join(lines)
    log(txt)
    return txt


def lakes(d, min_km2=1.0):
    """Lakes of 1 km2 and more: rain on them, open-water evaporation, and the inflow the run's rivers bring."""
    if "riv_lake" not in d.files:
        return []
    lk = d["riv_lake"].astype(bool)
    lab, n = ndi.label(lk)
    dx = float(d["dx"])
    lands = list(d["lands"])
    out = ["LAKES of 1 km2 and more: rain, open-water evaporation (Linacre-style, from temperature), and the flow out"]
    out.append("  land          x km    y km   km2  height m  temp C  rain m  evap m  inflow m3/s  evaporation loss m3/s  verdict")
    for i in range(1, n + 1):
        m = lab == i
        area = m.sum() * dx * dx
        if area < min_km2 * 1e6:
            continue
        rr, cc = np.nonzero(m)
        t, p = float(d["temp"][m].mean()), float(d["rain"][m].mean())
        ev = lake_evaporation(t)
        qin = float(d["q"][m].max()) / YEAR                           # the kernel's flow leaving the lake: all its catchment's runoff
        loss = max(ev - p, 0.0) * area / YEAR
        lid = d["land_id"][rr[0], cc[0]]
        name = lands[lid] if lid < len(lands) else "-"
        verdict = "overflows: fresh" if qin > 1.2 * loss else ("closed: salt lake" if qin < 0.8 * loss else "on the edge: brackish, outflow in wet years")
        out.append(f"  {name:12s} {float(d['x0']) / 1000 + cc.mean() * dx / 1000:6.1f} {float(d['z0']) / 1000 + rr.mean() * dx / 1000:6.1f} "
                   f"{area / 1e6:5.1f}  {float(d['surf'][m].max()):7.0f}  {t:6.1f}  {p:6.2f}  {ev:6.2f}  {qin:10.4f}  {loss:10.2f}            {verdict}")
    return out


def lake_evaporation(t_c):
    """Open-water evaporation (m/yr) from annual mean temperature: about 0.6 m at 5 C, 1.0 m at 10 C, 1.4 m at 15 C,
    1.8 m at 20 C (Lake Geneva about 0.7 m at 11 C is cloudier; Lake Assal and the Dead Sea far more in desert heat).
    A rough rule from reservoir pan records (Linacre 1977 in simple form), good enough to say fresh or salt."""
    return float(np.clip(0.2 + 0.08 * t_c, 0.3, 2.5))


if __name__ == "__main__":
    a = sys.argv[1:]
    report(Path(a[0]) if a else L0, Path(a[1]) if len(a) > 1 else VEG)
