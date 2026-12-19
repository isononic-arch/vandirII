"""Numbers and pictures for East at 8 m (PROPOSAL, iteration 7).

    python3 -m studies.east.report numbers east_dry          # ours (B and A) beside the real dry places -> out/east/numbers_<tile>.json
    python3 -m studies.east.report lineup east_dry           # 4 km panels at one scale and light: ours and the real places
    python3 -m studies.east.report crater east_crater        # the crater beside Meteor, Tswaing, Wolfe Creek, Lonar
    python3 -m studies.east.report karst east_crater         # our limestone beside the Causse Mejean, the Murge, Gador

Ours: out/region/L1_<tile>.npz (everything on) and L1_<tile>_A.npz (the same tile with the East switches off: our kernel's
relief, recipe A). Measured on the tile itself, not its 4 km margin.
"""

from __future__ import annotations

import json
import sys

import numpy as np
from scipy import ndimage as ndi

from sim.tectonics import ROOT, load_config
from studies.east import draw as dr
from studies.east.landforms import crater as crater_m, dolines, long_profiles
from studies.east.places import by_name, places
from studies.east.real import load as load_real

OUT = ROOT / "out" / "east"
PIC = ROOT / "studies" / "east" / "pictures"
KEYS = ["slope_med", "slope_p90", "steep35", "beta", "beta_fine", "dd_fine", "hilltop_curv", "valley_b", "valley_floor_m",
        "ksn_med", "concavity"]
LABEL = dict(slope_med="Median slope, deg", slope_p90="90th pct slope, deg", steep35="Share over 35 deg",
             beta="Spectral slope 0.2-10 km", beta_fine="Spectral slope 40-600 m", dd_fine="Fine drainage, km/km2",
             hilltop_curv="Hilltop curvature, 1/m", valley_b="Valley shape b", valley_floor_m="Valley floor width, m",
             ksn_med="Channel steepness ksn, m^0.9", concavity="River concavity")


def load_tile(tile, tag=""):
    """tile may carry a tag after a colon (east_dry:_s50) for trial files."""
    if ":" in tile:
        tile, tag2 = tile.split(":", 1)
        tag = tag2 + tag
    cfg = load_config()
    p = ROOT / "out" / "region" / f"L1_{tile}{tag}.npz"
    d = dict(np.load(p, allow_pickle=False))
    x0, x1, y0, y1 = cfg["region"]["tiles"][tile]
    dx = float(d["dx"])
    c0, c1 = int((x0 * 1000 - d["x0"]) / dx), int((x1 * 1000 - d["x0"]) / dx)
    r0, r1 = int((y0 * 1000 - d["z0"]) / dx), int((y1 * 1000 - d["z0"]) / dx)
    return d, (slice(r0, r1), slice(c0, c1))


def measure_one(h, sea, dx=8.0, lake=None):
    from studies.relief.measure import measure
    m, _ = measure(np.asarray(h, np.float64), sea, dx, lake)
    m.update(long_profiles(h, sea, dx))
    return {k: (float(v) if isinstance(v, (int, float, np.floating)) else v) for k, v in m.items()}


def real_numbers(kind="east_dry"):
    cache = OUT / f"real_numbers_{kind}.json"
    out = json.loads(cache.read_text()) if cache.exists() else {}
    for p in places(kind, "yard"):
        if p["name"] in out:
            continue
        h, sea = load_real(p["name"])
        out[p["name"]] = measure_one(h, sea)
        print(p["name"], "measured", flush=True)
    cache.write_text(json.dumps(out, indent=1, default=float))
    return out


LONG = {"beta"}                  # long-wave measures: every yardstick counts; fine measures: 10 m places only (the lead's review)


def numbers(tile, tags=(("", "ours: C"), ("_B", "ours: B"), ("_A", "ours: A"))):
    rows = {}
    for tag, label in tags:
        try:
            d, s = load_tile(tile, tag)
        except FileNotFoundError:
            continue
        h, sea = d["h"][s], d["ocean"][s]
        rows[label] = measure_one(h, sea)
    real = real_numbers()
    import os
    fine0 = {p["name"] for p in places("east_dry", "yard") if p.get("fine")}
    if os.environ.get("YARD"):                                     # score against named places only: YARD=john_day,diablo
        fine0 = set(os.environ["YARD"].split(","))
    rows.update({f"real: {k}": v for k, v in real.items() if k in fine0})
    fine = fine0
    pick = lambda k: [v[k] for n, v in real.items() if n in fine]          # sharp (10 m) dry places only (the lead's review)
    lo = {k: min(pick(k)) for k in KEYS}
    hi = {k: max(pick(k)) for k in KEYS}
    inside = {name: sum(lo[k] <= v[k] <= hi[k] for k in KEYS) for name, v in rows.items() if not name.startswith("real")}
    tag_y = ("_" + os.environ["YARD"].replace(",", "_")) if os.environ.get("YARD") else ""
    (OUT / f"numbers_{tile}{tag_y}.json").write_text(json.dumps(dict(rows=rows, inside=inside, n=len(KEYS)), indent=1, default=float))
    names = list(rows)
    lines = ["| | " + " | ".join(names) + " | real range |", "|---" * (len(names) + 2) + "|"]
    for k in KEYS:
        lines.append(f"| {LABEL[k]} | " + " | ".join(f"{rows[n][k]:.3g}" for n in names) + f" | {lo[k]:.3g} to {hi[k]:.3g} |")
    lines.append("| (range: the sharp 10 m dry places only: " + ", ".join(sorted(fine)) + ") | " + " | ".join("" for _ in names) + " | |")
    lines.append("| Inside the real range | " + " | ".join(f"{inside.get(n, '')}" + (f" of {len(KEYS)}" if n in inside else "") for n in names) + " | |")
    txt = "\n".join(lines)
    (OUT / f"numbers_{tile}{tag_y}.md").write_text(txt + "\n")
    print(txt)
    return rows


def _window(h, r, c, half):
    return h[r - half: r + half, c - half: c + half]


def lineup(tile, km=4.0):
    """Ours (C, B, A, two spots each) beside the sharp (10 m) dry yardsticks, each 4 km across at 8 m, the same light;
    colour by height within each panel."""
    half = int(km * 1000 / 8 / 2)
    panels = []
    d, s = load_tile(tile)
    r0, r1, c0, c1 = s[0].start, s[0].stop, s[1].start, s[1].stop
    spots = [(r0 + (r1 - r0) // 3, c0 + (c1 - c0) // 3), (r0 + 2 * (r1 - r0) // 3, c0 + 2 * (c1 - c0) // 3)]
    for k, (r, c) in enumerate(spots):
        for tag, lab in (("", "C"), ("_B", "B"), ("_A", "A")):
            try:
                dd, _ = load_tile(tile, tag)
            except FileNotFoundError:
                continue
            panels.append(dr.label(dr.panel(_window(dd["h"], r, c, half), _window(dd["ocean"], r, c, half), 8.0), f"ours {lab}, spot {k + 1}"))
    for p in places("east_dry", "yard"):
        if not p.get("fine"):
            continue
        hr, sr = load_real(p["name"])
        r, c = hr.shape[0] // 2, hr.shape[1] // 2
        panels.append(dr.label(dr.panel(_window(hr, r, c, half), _window(sr, r, c, half), 8.0), p["name"].replace("_", " ")))
    img = dr.grid(panels, 6)
    out = OUT / f"lineup_{tile}.jpg"
    dr.save(img, out, "East's dry hills at 8 m, 4 km panels: ours (C, B, A) beside sharp 10 m dry places (PROPOSAL)",
            "Same sun (north-west, 40 deg), colour by height within each panel. C = our network + real hillside texture; B = real detail; A = our kernel.")
    dr.small(out, PIC / f"lineup_{tile}.jpg", 1800)


def crater(tile, km=4.0):
    from sim.crater import ECFG
    c = ECFG["crater"]
    d, s = load_tile(tile)
    dx = float(d["dx"])
    rc = ((c["y_km"] * 1000 - d["z0"]) / dx, (c["x_km"] * 1000 - d["x0"]) / dx)
    half = int(km * 1000 / 8 / 2)
    rows = {}
    before = None
    try:
        da, _ = load_tile(tile, "_nocrater")                    # the same run with the crater switched off
        before = da["h"]
    except FileNotFoundError:
        pass
    m = crater_m(d["h"], dx, rc, c["diameter_m"] / 2, before=before)
    rows["ours (PROPOSAL)"] = m
    r, cc = m["centre_rc"]
    water = (d["surf"] > d["h"] + 0.05) & ~d["ocean"]
    panels = [dr.label(dr.panel(_window(d["h"], r, cc, half), _window(d["ocean"], r, cc, half), 8.0, water=_window(water, r, cc, half)), "ours")]
    for name, R in (("meteor", 600), ("tswaing", 565), ("wolfe_creek", 440), ("lonar", 915)):
        hr, sr = load_real(name)
        mm = crater_m(hr, 8.0, (hr.shape[0] / 2, hr.shape[1] / 2), R)
        rows[name] = mm
        r2, c2 = mm["centre_rc"]
        hh = max(half, int(1.3 * mm["diameter_m"] / 8)) if name == "lonar" else half
        win = _window(hr, r2, c2, hh)
        if hh != half:
            win = ndi.zoom(win, half / hh, order=1)
        panels.append(dr.label(dr.panel(win, np.zeros(win.shape, bool), 8.0), name.replace("_", " ") + ("" if hh == half else " (6.5 km)")))
    img = dr.grid(panels, 5)
    out = OUT / f"crater_{tile}.jpg"
    dr.save(img, out, "The crater at spot B beside real simple craters, 4 km panels (PROPOSAL)",
            "Same sun and colour rule. Real data: 3DEP 10 m (Meteor), SRTM 30 m (Tswaing, Wolfe Creek, Lonar); lakes read as flat floors.")
    dr.small(out, PIC / f"crater_{tile}.jpg", 1600)
    keys = ["diameter_m", "depth_m", "depth_ratio", "rim_above_plain_m", "rim_above_old_ground_m", "floor_below_plain_m", "wall_deg", "floor_width_m"]
    lines = ["| | " + " | ".join(rows) + " |", "|---" * (len(rows) + 1) + "|"]
    for k in keys:
        lines.append(f"| {k} | " + " | ".join(f"{float(v.get(k, np.nan)):.3g}" for v in rows.values()) + " |")
    txt = "\n".join(lines)
    (OUT / f"crater_{tile}.md").write_text(txt + "\n")
    print(txt)
    # and a close look at 2 km
    half2 = int(1000 / 8)
    big = dr.panel(_window(d["h"], r, cc, half2), _window(d["ocean"], r, cc, half2), 8.0, water=_window(water, r, cc, half2))
    big = np.repeat(np.repeat(big, 3, 0), 3, 1)
    dr.save(big, OUT / f"crater_close_{tile}.jpg", "The crater, 2 km across the picture (PROPOSAL)")
    dr.small(OUT / f"crater_close_{tile}.jpg", PIC / f"crater_close_{tile}.jpg", 900)


def karst(tile, km=4.0, blur_m=25.0):
    """Doline numbers for our limestone and the real karst places, measured the same way after our ground is blurred to
    the real data's native detail (about 25 m), with pictures at one scale."""
    d, s = load_tile(tile)
    names = load_config()["rock"]["units"]
    nm = list(names)
    lime = np.isin(d["units"], [nm.index(n) for n in ("limestone", "chalk") if n in nm]) & ~d["ocean"]
    h = d["h"].astype(np.float64)
    hb = ndi.gaussian_filter(h, blur_m / 8 / 2.355 * 2)
    rows = {}
    sl = s
    region_lime = lime[sl]
    hh = np.where(region_lime, hb[sl], np.nan)
    # measure on limestone only: everything else counts as "sea" (outside the area measured)
    rows["ours, limestone (blurred to 25 m)"] = dolines(np.nan_to_num(hh, nan=0.0), ~region_lime | d["ocean"][sl], 8.0)
    rows["ours, limestone (8 m)"] = dolines(np.where(region_lime, h[sl], 0.0), ~region_lime | d["ocean"][sl], 8.0)
    for p in places("east_lime", "yard"):
        hr, sr = load_real(p["name"])
        rows[p["name"]] = dolines(hr, sr, 8.0)
    keys = ["n", "per_km2", "per_km2_gentle", "diam_med_m", "diam_p90_m", "depth_med_m", "ratio_med"]
    lines = ["| | " + " | ".join(rows) + " |", "|---" * (len(rows) + 1) + "|"]
    for k in keys:
        lines.append(f"| {k} | " + " | ".join(f"{float(v.get(k, np.nan)):.3g}" for v in rows.values()) + " |")
    txt = "\n".join(lines)
    (OUT / f"karst_{tile}.md").write_text(txt + "\n")
    print(txt)
    half = int(km * 1000 / 8 / 2)
    # our window: the 4 km of the tile with the most limestone
    f = ndi.uniform_filter(lime.astype(np.float32), 2 * half)
    f[:s[0].start + half] = 0; f[s[0].stop - half:] = 0; f[:, :s[1].start + half] = 0; f[:, s[1].stop - half:] = 0
    r, c = np.unravel_index(np.argmax(f), f.shape)
    marks = d.get("east_doline")
    p0 = dr.panel(_window(h, r, c, half), _window(d["ocean"], r, c, half), 8.0)
    panels = [dr.label(p0, "ours (limestone)")]
    for p in places("east_lime", "yard"):
        hr, sr = load_real(p["name"])
        rr, cc = hr.shape[0] // 2, hr.shape[1] // 2
        panels.append(dr.label(dr.panel(_window(hr, rr, cc, half), _window(sr, rr, cc, half), 8.0), p["name"].replace("_", " ")))
    out = OUT / f"karst_{tile}.jpg"
    dr.save(dr.grid(panels, 4), out, "Dry limestone at 8 m, 4 km panels: ours beside real karst (PROPOSAL)",
            "Same sun and colour rule. Real data: EU-DEM (about 25 m) under 8 m tiles; small real dolines are blurred away.")
    dr.small(out, PIC / f"karst_{tile}.jpg", 1600)
    del marks


def drainage(tile):
    """The 64 m map's channels (over 1 km2, red) drawn over the 8 m relief with the 8 m channels (over 0.1 km2, blue):
    does the 8 m network hang on the 64 m skeleton?"""
    from studies.planet import metrics as mt
    d, s = load_tile(tile)
    l0 = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    h8, sea8 = d["h"][s].astype(np.float64), d["ocean"][s]
    x0 = float(d["x0"]) + s[1].start * 8
    z0 = float(d["z0"]) + s[0].start * 8
    c0, r0 = int((x0 - float(l0["x0"])) / 64), int((z0 - float(l0["z0"])) / 64)
    n64y, n64x = h8.shape[0] // 8, h8.shape[1] // 8
    h64 = l0["h"][r0:r0 + n64y, c0:c0 + n64x].astype(np.float64)
    sea64 = l0["ocean"][r0:r0 + n64y, c0:c0 + n64x]
    mt.DX = 64.0
    F64 = mt.fields(np.where(sea64, 0.0, h64), sea64)
    mt.DX = 8.0
    F8 = mt.fields(np.where(sea8, 0.0, h8), sea8)
    img = dr.panel(h8, sea8, 8.0)
    ch8 = F8["land"] & (F8["area"] >= 0.1)
    img[ch8] = img[ch8] * 0.3 + np.array([0.15, 0.35, 0.95]) * 0.7
    t64 = np.repeat(np.repeat(F64["land"] & (F64["area"] >= 1.0), 8, 0), 8, 1)[:h8.shape[0], :h8.shape[1]]
    from skimage.morphology import skeletonize
    t64 = ndi.binary_dilation(skeletonize(t64), iterations=1)
    img[t64] = np.array([0.95, 0.15, 0.1])
    out = OUT / f"drainage_{tile}.jpg"
    dr.save(img[::2, ::2], out, f"Drainage, {tile}: 64 m channels (red) on the 8 m relief and its channels (blue)",
            "PROPOSAL. Red: 64 m channels over 1 km2. Blue: 8 m channels over 0.1 km2. Red beside, not on, blue: the 8 m valley left the skeleton.")
    dr.small(out, PIC / f"drainage_{tile}.jpg", 1500)


def blend(tile, km=4.0):
    """A 4 km close-up across the blend band (recipe weight 0.1 to 0.9), with the weight's 0.1, 0.5 and 0.9 lines."""
    d, s = load_tile(tile)
    wgt = d["east_weight"]
    half = int(km * 1000 / 8 / 2)
    band = ((wgt > 0.1) & (wgt < 0.9)).astype(np.float32)
    spread = ndi.uniform_filter(band, 2 * half) * ndi.uniform_filter((wgt > 0.9).astype(np.float32), 2 * half) * \
        ndi.uniform_filter(((wgt < 0.1) & ~d["ocean"]).astype(np.float32), 2 * half)
    spread[: s[0].start + half] = 0; spread[s[0].stop - half:] = 0; spread[:, : s[1].start + half] = 0; spread[:, s[1].stop - half:] = 0
    r, c = np.unravel_index(np.argmax(spread), spread.shape)
    win = (slice(r - half, r + half), slice(c - half, c + half))
    img = dr.panel(d["h"][win], d["ocean"][win], 8.0)
    w = wgt[win]
    for lev, col in ((0.1, (0.1, 0.3, 0.9)), (0.5, (1.0, 1.0, 0.2)), (0.9, (0.9, 0.4, 0.1))):
        edge = (w >= lev) & ~ndi.binary_erosion(w >= lev, border_value=1)
        img[edge] = col
    out = OUT / f"blend_close_{tile}.jpg"
    x_km = (float(d["x0"]) + c * 8) / 1000
    y_km = (float(d["z0"]) + r * 8) / 1000
    dr.save(np.repeat(np.repeat(img, 2, 0), 2, 1), out, f"Across the blend band, 4 km round x {x_km:.1f}, y {y_km:.1f} (PROPOSAL)",
            "Lines: weight of real detail 0.1 (blue), 0.5 (yellow), 0.9 (orange). Our kernel's relief on the blue side, real detail beyond orange.")
    dr.small(out, PIC / f"blend_close_{tile}.jpg", 1000)
    print("blend window centre km", round(x_km, 2), round(y_km, 2))


if __name__ == "__main__":
    what, tile = sys.argv[1], sys.argv[2]
    if what == "numbers" and len(sys.argv) > 3:                   # extra tags to measure: _s60 ...
        numbers(tile, tuple((t, "ours: " + t.strip("_")) for t in sys.argv[3:]))
    else:
        dict(numbers=numbers, lineup=lineup, crater=crater, karst=karst, drainage=drainage, blend=blend)[what](tile)
