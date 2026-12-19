"""Pictures of the cold island at 8 m (PROPOSAL), each an isometric view at true height beside real ground at the same
scale. At 8 m shapes are compared, so real ground is shown at its real size (no 4.2 squeeze).

    python3 -m studies.layout.cold_island.pictures8 QUIET_L1.npz BLAST_L1.npz DEM_DIR

Real ground: Copernicus GLO-30 (30 m), resampled to the view's cells. Several real islands are the look, none copied:
Augustine (Cook Inlet), Jan Mayen, Kanaga (Aleutians), Mount St Helens, Bezymianny, the Drift River (Redoubt).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi

from sim import maps
from studies.layout.cold_island.pictures import ICE, FIRN, LATE, KIND_COL, PICS, units_list
from studies.planet import oblique as OB

# name: (centre lat, lon, note)
REAL = {
    "augustine": (59.363, -153.43, "Augustine, Cook Inlet (1,260 m)"),
    "sor_jan": (70.93, -8.68, "Jan Mayen, south end (Sor-Jan)"),
    "kanaga": (51.92, -177.16, "Kanaga, Aleutians (1,307 m)"),
    "st_helens": (46.200, -122.189, "Mount St Helens, 1980 crater, open to the north"),
    "bezymianny": (55.972, 160.595, "Bezymianny, 1956 crater, open to the east"),
    "aug_north": (59.405, -153.43, "Augustine's north shore: the 1883 slide's hummocks and later mudflow fans"),
    "jm_cliffs": (70.90, -8.95, "Jan Mayen's west coast"),
    "kanaga_coast": (51.92, -177.25, "Kanaga's west coast"),
}


def _tile(dem: Path, la: int, lo: int):
    ns, ew = ("N" if la >= 0 else "S"), ("E" if lo >= 0 else "W")
    f = dem / f"Copernicus_DSM_COG_10_{ns}{abs(la):02d}_00_{ew}{abs(lo):03d}_00_DEM.tif"
    if not f.exists():
        return None
    import tifffile
    return tifffile.imread(f).astype(np.float32)


def real_window(dem: Path, lat0, lon0, win_km, cell_m):
    """Real ground round (lat0, lon0), win_km across on cells of cell_m metres, north up; sea (no tile) at 0."""
    n = int(round(win_km * 1000 / cell_m))
    off = (np.arange(n) - (n - 1) / 2) * cell_m
    yy, xx = np.meshgrid(-off, off, indexing="ij")
    lat = lat0 + yy / 111320.0
    lon = lon0 + xx / (111320.0 * np.cos(np.radians(lat0)))
    out = np.zeros((n, n), np.float32)
    for la in range(int(np.floor(lat.min())), int(np.floor(lat.max())) + 1):
        for lo in range(int(np.floor(lon.min())), int(np.floor(lon.max())) + 1):
            a = _tile(dem, la, lo)
            if a is None:
                continue
            ny, nx = a.shape
            m = (lat >= la) & (lat < la + 1) & (lon >= lo) & (lon < lo + 1)
            if not m.any():
                continue
            r = (la + 1 - lat[m]) * (ny - 1)
            c = (lon[m] - lo) * (nx - 1)
            out[m] = ndi.map_coordinates(a, [r, c], order=1, mode="nearest")
    return np.maximum(out, 0.0)


def coast_point(dem: Path, lat0, lon0, search_km, want="steep", cell_m=30.0):
    """The coastal land cell nearest the asked kind within search_km of (lat0, lon0): the steepest (a cliff) or the
    gentlest (a fan or beach), so a real window is centred on the coast, not on a guessed coordinate."""
    h = real_window(dem, lat0, lon0, search_km, cell_m)
    land = h > 2
    coast = land & ndi.binary_dilation(~land, iterations=2)
    if not coast.any():
        return lat0, lon0
    rel = ndi.maximum_filter(h, size=int(300 / cell_m)) - h.min()
    score = rel if want == "steep" else -rel
    score = np.where(coast, score, -1e9)
    r, c = np.unravel_index(np.argmax(score), h.shape)
    n = h.shape[0]
    dy, dxm = ((n - 1) / 2 - r) * cell_m, (c - (n - 1) / 2) * cell_m
    return lat0 + dy / 111320.0, lon0 + dxm / (111320.0 * np.cos(np.radians(lat0)))


def steep_point(dem: Path, lat0, lon0, search_km, win_km=2.0, cell_m=30.0):
    """The centre of the steepest win_km window within search_km of (lat0, lon0): the share of ground over 40 degrees."""
    h = real_window(dem, lat0, lon0, search_km, cell_m)
    gy, gx = np.gradient(h, cell_m)
    st = (np.degrees(np.arctan(np.hypot(gx, gy))) > 40) & (h > 2)
    k = int(round(win_km * 1000 / cell_m))
    share = ndi.uniform_filter(st.astype(float), size=k)
    r, c = np.unravel_index(np.argmax(share), h.shape)
    n = h.shape[0]
    dy, dxm = ((n - 1) / 2 - r) * cell_m, (c - (n - 1) / 2) * cell_m
    return lat0 + dy / 111320.0, lon0 + dxm / (111320.0 * np.cos(np.radians(lat0))), float(share.max())


def real_rgb(h, cell_m):
    sh = maps.hillshade(h, cell_m, 1.0)
    gy, gx = np.gradient(h, cell_m)
    slope = np.degrees(np.arctan(np.hypot(gx, gy)))
    green = np.array([0.42, 0.50, 0.34]); rock = np.array([0.50, 0.47, 0.44]); snow = np.array([0.93, 0.94, 0.96])
    t = np.clip((slope - 25) / 15, 0, 1)[..., None]
    col = green * (1 - t) + rock * t
    col = np.where((h > 1000)[..., None], 0.5 * col + 0.5 * rock, col)
    col = np.where((h > 1700)[..., None], snow, col)
    sea = (h <= 0.5)[..., None]
    col = np.where(sea, np.array([0.16, 0.36, 0.55]), col * (0.55 + 0.45 * sh[..., None]))
    return np.clip(col, 0, 1), h <= 0.5


def bare(h, cell_m):
    """Plain grey relief, lit and shaded only: the eye compares shape, not paint. Sea stays blue."""
    sh = maps.hillshade(h, cell_m, 1.0)
    col = np.array([0.62, 0.61, 0.59])[None, None] * (0.45 + 0.55 * sh[..., None])
    sea = h <= 0.5
    return np.where(sea[..., None], np.array([0.16, 0.36, 0.55]), col), sea


def ours_bare(d, s, sl, cell_m):
    """Our ground as plain grey relief, as the real windows beside it."""
    h, _, wet = ours(d, s, sl, cell_m)
    rgb, _ = bare(np.where(wet, 0.0, h), cell_m)
    return h, rgb, wet


def ours(d, s, sl, cell_m):
    """Our 8 m ground and colours for a slice, resampled to cell_m."""
    dx = float(d["dx"])
    g = lambda k: d[k][sl]
    rgb = maps.natural(g("h"), g("ocean"), g("rain"), g("temp"), g("q"), g("surf"), dx, sed=g("sed"), units=g("units"),
                       unit_names=units_list(), lat=g("lat"))
    sh = maps.hillshade(g("h"), dx, 1.0)[..., None]
    if s is not None:
        for key, col, a in (("late", LATE, 0.7), ("perennial", FIRN, 0.9), ("glacier", ICE, 0.92)):
            m = s[key][sl][..., None]
            rgb = np.where(m, (1 - a) * rgb + a * col * (0.62 + 0.38 * sh), rgb)
    if "blast_kind" in d:
        k = d["blast_kind"][sl]
        for v, col in KIND_COL.items():
            m = ((k == v) & ~g("ocean"))[..., None]
            rgb = np.where(m, np.array(col) * (0.6 + 0.4 * sh), rgb)
        if s is not None:
            m = s["perennial"][sl][..., None]
            rgb = np.where(m, 0.1 * rgb + 0.9 * FIRN * (0.62 + 0.38 * sh), rgb)
    h = np.where(g("ocean"), 0.0, g("h"))
    f = dx / cell_m
    if abs(f - 1) > 1e-6:
        h = ndi.zoom(h, f, order=1)
        rgb = np.stack([ndi.zoom(rgb[..., i], f, order=1) for i in range(3)], -1)
    return h.astype(np.float32), np.clip(rgb, 0, 1), h <= 0.5


def panel(h, rgb, wet, cell_m, px, title, angle=180):
    from studies.tile.iso import iso
    img = iso(h / cell_m, (rgb * 255).astype(np.float32), wet, px=px, elev_deg=35, exag=1.0, angle=angle)
    return img, title


def sheet(panels, title, out_name, notes=""):
    W = sum(p[0].shape[1] for p in panels) + 16 * (len(panels) - 1)
    H = max(p[0].shape[0] for p in panels)
    im = Image.new("RGB", (W, H + 92), (240, 238, 232))
    dr = ImageDraw.Draw(im)
    dr.text((8, 6), "PROPOSAL: " + title, fill=(20, 20, 20), font=OB.font(18))
    dr.text((8, 30), notes, fill=(70, 70, 70), font=OB.font(13))
    x = 0
    for img, t in panels:
        dr.text((x + 4, 54), t, fill=(20, 20, 20), font=OB.font(13))
        im.paste(Image.fromarray(img), (x, 92))
        x += img.shape[1] + 16
    im.thumbnail((2000, 2000))
    im.save(PICS / out_name, quality=80)
    return PICS / out_name


def window(d, cx_km, cy_km, win_km):
    dx = float(d["dx"])
    n = int(round(win_km * 1000 / dx))
    c = int(round((cx_km * 1000 - float(d["x0"])) / dx)) - n // 2
    r = int(round((cy_km * 1000 - float(d["z0"])) / dx)) - n // 2
    ny, nx = d["h"].shape
    r, c = max(0, min(r, ny - n)), max(0, min(c, nx - n))
    return (slice(r, r + n), slice(c, c + n))


def load(p: Path):
    d = dict(np.load(p))
    sp = p.with_name(p.stem + "_snow.npz")
    s = dict(np.load(sp)) if sp.exists() else None
    return d, s


def main(argv):
    qp, bp, dem = Path(argv[0]), Path(argv[1]), Path(argv[2])
    Q, Qs = load(qp)
    B, Bs = load(bp)
    dx = float(Q["dx"])
    names = [str(n) for n in Q["lands"]]
    isl = (Q["land_id"] == names.index("cold_isle")) & ~Q["ocean"]
    rr, cc = np.nonzero(isl)
    cx, cy = (float(Q["x0"]) + cc.mean() * dx) / 1000, (float(Q["z0"]) + rr.mean() * dx) / 1000
    hs = np.where(isl, Q["h"], -1e9)
    sr, sc = np.unravel_index(np.argmax(hs), hs.shape)
    sx, sy = (float(Q["x0"]) + sc * dx) / 1000, (float(Q["z0"]) + sr * dx) / 1000
    out = []
    # 1. the whole island beside Augustine and Jan Mayen's south end, 15 km windows on 30 m cells
    c30 = 30.0
    P = [panel(*ours(Q, Qs, window(Q, cx, cy, 15.0), c30), c30, 1, "cold_isle at 8 m, today (shown on 30 m cells)")]
    for k in ("augustine", "sor_jan"):
        hr = real_window(dem, REAL[k][0], REAL[k][1], 15.0, c30)
        P.append(panel(hr, *real_rgb(hr, c30), c30, 1, REAL[k][2]))
    out.append(sheet(P, "the whole island at 8 m beside two real cold volcanic islands, 15 km windows, true height, from the north",
                     "island_8m_whole.jpg", "Real ground: Copernicus GLO-30, real size (no squeeze). The look is a mix of several islands, a copy of none."))
    # 2. the blast crater, 1.5 km windows on 8 m cells, beside St Helens and Bezymianny at real size
    k = B["blast_kind"] == 1
    br, bc = np.nonzero(k)
    bx, by = (float(B["x0"]) + bc.mean() * dx) / 1000, (float(B["z0"]) + br.mean() * dx) / 1000
    P = [panel(*ours_bare(B, Bs, window(B, bx, by, 1.5), 8.0), 8.0, 2, "cold_isle after the blast: the crater (8 m)")]
    for kk in ("st_helens", "bezymianny"):
        hr = real_window(dem, REAL[kk][0], REAL[kk][1], 1.5, 8.0)
        P.append(panel(hr - hr.min(), *bare(hr - hr.min() + 1, 8.0), 8.0, 2, REAL[kk][2] + " (inner 1.5 km)"))
    out.append(sheet(P, "the blast crater at 8 m beside two real blast craters, 1.5 km windows at real size, true height, from the north",
                     "blast_8m_crater_twins.jpg", "All three as plain grey relief, so shape is compared, not paint. Only the inner part of each real crater shows."))
    # 3. a mudflow fan, 2 km windows, beside the Drift River fan
    m = B["blast_kind"] == 4
    lab, n = ndi.label(m, structure=np.ones((3, 3)))
    if n:
        sizes = ndi.sum(m, lab, range(1, n + 1))
        j = int(np.argmax(sizes)) + 1
        fr, fc = np.nonzero(lab == j)
        sea = ndi.binary_dilation(B["ocean"], iterations=3)
        near = sea[fr, fc]
        fr, fc = (fr[near], fc[near]) if near.any() else (fr, fc)
        fx, fy = (float(B["x0"]) + fc.mean() * dx) / 1000, (float(B["z0"]) + fr.mean() * dx) / 1000
        P = [panel(*ours_bare(B, Bs, window(B, fx, fy, 2.0), 8.0), 8.0, 2, "cold_isle after the blast: a mudflow fan at the sea (8 m)")]
        la, lo = coast_point(dem, REAL["aug_north"][0], REAL["aug_north"][1], 4.0, want="flat")
        hr = real_window(dem, la, lo, 2.0, 8.0)
        P.append(panel(hr, *bare(hr, 8.0), 8.0, 2, REAL["aug_north"][2]))
        out.append(sheet(P, "a mudflow fan at 8 m beside Augustine's north shore, 2 km windows, true height", "blast_8m_mudflow_fan.jpg",
                         "Real ground at real size; Redoubt's mudflows ran 35 km to the Drift River fan, ours run 4 to 7 km of real ground."))
    # 4. the old summit crater and its glacier (today), 2 km windows, beside Augustine's and Kanaga's summits
    P = [panel(*ours(Q, Qs, window(Q, sx, sy, 2.0), 8.0), 8.0, 2, "cold_isle today: the old summit and its small glacier (8 m)")]
    for kk in ("augustine", "kanaga"):
        hr = real_window(dem, REAL[kk][0], REAL[kk][1], 2.0, 8.0)
        P.append(panel(hr - max(hr.min(), 0), *real_rgb(hr, 8.0), 8.0, 2, REAL[kk][2] + ", summit"))
    out.append(sheet(P, "the old summit at 8 m beside two real summits, 2 km windows, true height", "island_8m_summit.jpg",
                     "Blue: glacier; white: lasting snow; grey: snow into August (North's snow model on the 8 m ground)."))
    # 5. a sea-cliff stretch on the exposed north-west, 2 km windows, beside Jan Mayen's and Kanaga's cliffs
    land = ~Q["ocean"] & isl
    coast = land & ndi.binary_dilation(Q["ocean"])
    k = int(round(150 / dx))                                          # the highest ground within 150 m of the shore: the tallest cliffs
    rel = ndi.maximum_filter(np.where(land, Q["h"], 0), size=2 * k + 1)
    cr, ccl = np.nonzero(coast)
    nw = ((cc.mean() - ccl) + (rr.mean() - cr)) > 0                   # on the north-west side
    score = np.where(nw, rel[cr, ccl], -1e9)
    i = int(np.argmax(score))
    kx, ky = (float(Q["x0"]) + ccl[i] * dx) / 1000, (float(Q["z0"]) + cr[i] * dx) / 1000
    P = [panel(*ours_bare(Q, Qs, window(Q, kx, ky, 2.0), 8.0), 8.0, 2, "cold_isle: sea cliffs on the north-west (8 m)", angle=135)]
    for kk in ("jm_cliffs", "kanaga_coast"):
        la, lo = coast_point(dem, REAL[kk][0], REAL[kk][1], 10.0, want="steep")
        hr = real_window(dem, la, lo, 2.0, 8.0)
        P.append(panel(hr, *bare(hr, 8.0), 8.0, 2, REAL[kk][2], angle=135))
    out.append(sheet(P, "a sea-cliff stretch at 8 m beside two real ones, 2 km windows, true height, from the north-west",
                     "island_8m_cliffs.jpg", ""))
    # 6. the steepest face: the island's biggest wall over 50 degrees (an ice-cut trough wall) beside the steepest real faces
    gy, gx = np.gradient(Q["h"].astype(float), dx)
    st = isl & (np.degrees(np.arctan(np.hypot(gx, gy))) > 50)
    k = int(round(2000 / dx))
    share = ndi.uniform_filter(st.astype(float), size=k)
    r_, c_ = np.unravel_index(np.argmax(share), share.shape)
    fx, fy = (float(Q["x0"]) + c_ * dx) / 1000, (float(Q["z0"]) + r_ * dx) / 1000
    P = [panel(*ours_bare(Q, Qs, window(Q, fx, fy, 2.0), 8.0), 8.0, 2, f"cold_isle: its steepest 2 km ({share.max() * 100:.0f}% over 50 degrees), an ice-cut trough wall")]
    for kk, lat, lon, srch, lab_ in (("jm_beerenberg", 71.08, -8.17, 14.0, "Jan Mayen, Beerenberg's steepest 2 km"),
                                     ("kanaga_steep", 51.92, -177.16, 10.0, "Kanaga's steepest 2 km")):
        la, lo, sh_ = steep_point(dem, lat, lon, srch)
        hr = real_window(dem, la, lo, 2.0, 8.0)
        P.append(panel(hr, *bare(hr, 8.0), 8.0, 2, f"{lab_} ({sh_ * 100:.0f}% over 40 degrees at 30 m)"))
    out.append(sheet(P, "the steepest face at 8 m beside the steepest real faces, 2 km windows, true height, from the north",
                     "island_8m_steep_face.jpg", "Real ground: 30 m data, so its steepest faces read gentler than 8 m ground would show them."))
    print("written:", [p.name for p in out])


if __name__ == "__main__":
    main(sys.argv[1:])
