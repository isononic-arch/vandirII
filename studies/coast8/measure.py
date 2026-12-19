"""Shore profiles measured the same way on real elevation data and on our 8 m tiles (PROPOSAL, 19 December 2026).

Every few shore cells a transect is cast along the shore's seaward normal, inland up to `inland_m` and out to sea up
to `sea_m`, sampled every `step_m` (bilinear). Each transect gives:

- face_deg: the steepest slope over any 16 m stretch within 80 m of the waterline
- cliff_h: for a cliff (face_deg >= 35 and a rise of 5 m or more), the height of the cliff top: the first point
  inland of the face where the ground eases below 15 degrees
- beach_w: on shores that are not cliffs, the distance from the waterline to the first point higher than `berm_m`
  or steeper than `berm_deg` over 16 m (the toe of the dune, bluff or forest): the beach above mean sea level
- inter_w: width of ground seaward of the waterline that stands above low water (platform, low-tide beach, flat)
- low_w: width of the land band below `low_m` and flatter than 2 degrees from the waterline (marsh and flats that
  stand above mean sea level in the data)
- depth_200, depth_500: water depth 200 m and 500 m out (coarse in real data where the sea floor is filled)
- top_300: highest ground within 300 m inland

Lengths are metres, heights metres above mean sea level.
"""
from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

DEF = dict(step_m=4.0, inland_m=400.0, sea_m=600.0, every_m=40.0, berm_m=4.0, berm_deg=5.0, low_m=3.0, normal_m=60.0,
           min_land_km2=0.05)


def _bilinear(a, r, c):
    ny, nx = a.shape
    r = np.clip(r, 0, ny - 1.001)
    c = np.clip(c, 0, nx - 1.001)
    r0 = np.floor(r).astype(int)
    c0 = np.floor(c).astype(int)
    fr, fc = r - r0, c - c0
    return (a[r0, c0] * (1 - fr) * (1 - fc) + a[r0 + 1, c0] * fr * (1 - fc) + a[r0, c0 + 1] * (1 - fr) * fc
            + a[r0 + 1, c0 + 1] * fr * fc)


def sea_of(h, sea_hint=None, min_cells=2000):
    """Open sea: water below 0 m (or the hint) connected to a large body."""
    w = (h <= 0.0) if sea_hint is None else (sea_hint | (h <= 0.0))
    lab, n = ndi.label(w)
    if n == 0:
        return w
    sz = np.bincount(lab.ravel())
    sz[0] = 0
    return np.isin(lab, np.flatnonzero(sz >= min_cells))


def transects(h, sea, dx, mask=None, opt=None, low_water=None, zone=None, band=None):
    """Profiles from shore cells (land beside the sea; optionally only where `mask`). Returns a dict of arrays, one
    value per transect, plus the row and column of each start."""
    o = dict(DEF, **(opt or {}))
    land = ~sea
    # only land pieces of some size: lidar on wet sand and low-tide bars leaves specks above sea level offshore
    lab, nl = ndi.label(land)
    if nl:
        sz = np.bincount(lab.ravel()) * dx * dx / 1e6
        sz[0] = 0
        land = np.isin(lab, np.flatnonzero(sz >= o["min_land_km2"]))
    shore = land & ndi.binary_dilation(sea, structure=ndi.generate_binary_structure(2, 1))
    if mask is not None:
        shore &= mask
    # thin the starts: one per every_m along the shore (a lattice keeps it simple and even)
    k = max(1, int(round(o["every_m"] / dx)))
    rr, cc = np.nonzero(shore)
    _, first = np.unique((rr // k) * 100000 + (cc // k), return_index=True)
    rr, cc = rr[first], cc[first]
    s = ndi.gaussian_filter(land.astype(np.float32), o["normal_m"] / dx / 2)
    gr, gc = np.gradient(s)
    mag = np.hypot(gr, gc) + 1e-9
    nr, nc = -gr[rr, cc] / mag[rr, cc], -gc[rr, cc] / mag[rr, cc]      # seaward unit vector (rows, cols)
    st = o["step_m"]
    dist_in = np.arange(0.0, o["inland_m"] + st / 2, st)
    dist_out = np.arange(st, o["sea_m"] + st / 2, st)
    P = _bilinear(h, rr[:, None] - nr[:, None] * dist_in[None] / dx, cc[:, None] - nc[:, None] * dist_in[None] / dx)
    S = _bilinear(h, rr[:, None] + nr[:, None] * dist_out[None] / dx, cc[:, None] + nc[:, None] * dist_out[None] / dx)
    n = len(rr)
    w16 = int(round(16 / st))
    rise16 = P[:, w16:] - P[:, :-w16]
    sl16 = np.degrees(np.arctan(rise16 / 16.0))
    i80 = int(round(80 / st))
    face = sl16[:, :i80].max(1)
    iface = sl16[:, :i80].argmax(1)
    cliff_h = np.full(n, np.nan)
    for t in np.flatnonzero(face >= 35):
        j = iface[t]
        ease = np.flatnonzero(sl16[t, j:] < 15)
        top = j + (ease[0] if len(ease) else sl16.shape[1] - 1 - j)
        hh = P[t, min(top + w16, P.shape[1] - 1)]
        if hh - P[t, 0] >= 5:
            cliff_h[t] = hh
    is_cliff = ~np.isnan(cliff_h)
    berm = (P > o["berm_m"]) | np.c_[sl16 > o["berm_deg"], np.zeros((n, w16), bool)]
    first_hi = np.where(berm.any(1), berm.argmax(1), P.shape[1] - 1)
    beach_w = np.where(is_cliff, np.nan, dist_in[first_hi])
    low = (P < o["low_m"]) & np.c_[np.abs(sl16) < 2, np.ones((n, w16), bool)]
    first_not = np.where((~low).any(1), (~low).argmax(1), P.shape[1] - 1)
    low_w = dist_in[first_not]
    i200, i500 = int(round(200 / st)) - 1, int(round(500 / st)) - 1
    # ground between low water and mean sea level, seaward of the waterline: tidal flat, platform or low-tide beach
    if low_water is None:
        inter_w = np.full(n, np.nan)
    else:
        lw = low_water if np.ndim(low_water) == 0 else np.asarray(low_water)[rr, cc][:, None]
        dry = S > lw
        first_wet = np.where((~dry).any(1), (~dry).argmax(1), S.shape[1])
        inter_w = np.r_[0.0, dist_out][first_wet]
    # the shore zone's width across the shore: ground from low water up to high water plus run-up, joined to the
    # waterline (zone = (lo, hi), heights above mean sea level), and the width of a class band (band: bool raster)
    zone_w = np.full(n, np.nan)
    if zone is not None:
        lo, hi = zone
        lo_ = None if lo is None else (lo if np.ndim(lo) == 0 else np.asarray(lo)[rr, cc][:, None])
        hi_ = hi if np.ndim(hi) == 0 else np.asarray(hi)[rr, cc][:, None]
        up = P <= hi_
        wi = np.where((~up).any(1), (~up).argmax(1), P.shape[1] - 1)
        if lo is not None:
            dn = S >= lo_
            wo = np.where((~dn).any(1), (~dn).argmax(1), S.shape[1])
        zone_w = dist_in[wi] + (np.r_[0.0, dist_out][wo] if lo is not None else 0.0)
    band_w = np.full(n, np.nan)
    if band is not None:
        bb = band.astype(np.float32)
        Bi = _bilinear(bb, rr[:, None] - nr[:, None] * dist_in[None] / dx, cc[:, None] - nc[:, None] * dist_in[None] / dx) > 0.5
        wi = np.where((~Bi).any(1), (~Bi).argmax(1), Bi.shape[1] - 1)
        band_w = dist_in[wi]                                   # the landward part: mean sea level up (comparable with lidar)
    return dict(r=rr, c=cc, inter_w=inter_w, zone_w=zone_w, band_w=band_w, face_deg=face, cliff_h=cliff_h, beach_w=beach_w, low_w=low_w,
                depth_200=-S[:, i200], depth_500=-S[:, min(i500, S.shape[1] - 1)], top_300=P[:, :int(300 / st)].max(1))


def summary(T, sel=None):
    """Medians and spreads of a transect set (sel: boolean subset)."""
    sel = np.ones(len(T["r"]), bool) if sel is None else sel
    out = dict(n=int(sel.sum()))
    if out["n"] == 0:
        return out
    ch = T["cliff_h"][sel]
    out["cliff_share"] = round(float(np.mean(~np.isnan(ch))), 3)
    for key in ("cliff_h", "beach_w", "low_w", "inter_w", "depth_200", "depth_500", "face_deg"):
        v = T[key][sel]
        v = v[np.isfinite(v)]
        if key in ("beach_w",):
            v = v[v > 0]
        if len(v) >= 3:
            out[key] = [round(float(x), 1) for x in np.percentile(v, [25, 50, 75, 90])]
    return out


# ------------------------------------------------------------------------------------------- shoreline roughness
def _divider(P, r):
    """Length of polyline P (n, 2 metres, densely sampled) walked with a ruler of r metres (Richardson's divider)."""
    i, n, steps = 0, len(P), 0
    while True:
        d = np.hypot(P[i + 1:, 0] - P[i, 0], P[i + 1:, 1] - P[i, 1])
        j = np.flatnonzero(d >= r)
        if len(j) == 0:
            return steps * r + (float(d[-1]) if len(d) else 0.0)
        i = i + 1 + int(j[0])
        steps += 1


def roughness(sea, dx, label=None, chunk_m=1000.0, rulers=(16.0, 128.0), min_line_m=2000.0):
    """Shoreline roughness: for each stretch of `chunk_m` along the waterline, the length walked with the short ruler
    over the length walked with the long one (1.0 for a straight shore; a crinkled one more). `label`: an integer
    raster (exposure class, say) read at each stretch's middle. Only waterlines at least `min_line_m` long are measured
    (the mainland and big islands; islets and lidar specks on the flats are left out). Returns arrays ratio, label."""
    from skimage import measure as skm
    out_r, out_l = [], []
    cs = skm.find_contours(sea.astype(np.float32), 0.5)
    for C in cs:
        P = C * dx                                                  # (row, col) metres
        seg = np.hypot(np.diff(P[:, 0]), np.diff(P[:, 1]))
        if seg.sum() < max(chunk_m, min_line_m):
            continue
        s = np.r_[0, np.cumsum(seg)]
        t = np.arange(0, s[-1], 2.0)
        D = np.c_[np.interp(t, s, P[:, 0]), np.interp(t, s, P[:, 1])]
        n_per = int(chunk_m / 2.0)
        for a in range(0, len(D) - n_per + 1, n_per):
            Q = D[a:a + n_per]
            l1, l2 = _divider(Q, rulers[0]), _divider(Q, rulers[1])
            if l2 <= 0:
                continue
            out_r.append(l1 / l2)
            if label is not None:
                m = Q[len(Q) // 2] / dx
                out_l.append(int(label[min(int(m[0]), label.shape[0] - 1), min(int(m[1]), label.shape[1] - 1)]))
    return np.array(out_r), np.array(out_l, int)
