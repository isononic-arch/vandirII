"""Ice-scoured gentle ground at 8 m: knock-and-lochan (PROPOSAL, scoured-ground study; settings config/scoured.yaml).

Real ground like the Isle of Lewis, Hardangervidda's edge or the Canadian Shield is rounded rock knobs 100 to 300 m
across, each its own shape, with hollows between them that hold small lakes with lobed shores. The rock-fabric study
tried three times to build it from joint planes and failed (studies/fabric/README.md, PARKED). This module draws no
planes on gentle ground. It offers two methods, chosen by `method` in the config:

- "process": rock strength varies in PATCHES 100 to 300 m across (position-keyed noise, a little stretched along one
  regional grain and warped so no lattice shows). A short ice-erosion run then wears the rock: abrasion everywhere,
  faster on weak rock and on faces turned up-ice (stoss), plucking on faces turned down-ice that are already steep
  (lee), and polishing (diffusion) that rounds every knob. The ice flow is the whole map's (sim.iceforms.ice_flow).
- "texture": the short-wave band (under about 300 m) of real scoured ground from several lidar places
  (studies/scoured/places.py), mixed cell by cell on a world-keyed lattice so no one place can be recognised, each
  piece turned so its own ice flow lies along ours, laid on our long-wave ground. Real lakes (flat water in the lidar)
  are given a shallow bowl so North's lake code can find their hollows.

Both act only on ground the ice covered thickly, gentler than about 15 degrees, under thin till, away from the sea and
the 64 m lakes; the long wave of the change is taken back out (nothing moves over 600 m), and a guard keeps summits
within a metre or two. Lakes come only from North's own water step (sim.iceforms.water), which runs after this.

Everything is keyed to world position, so overlapping tiles agree beyond the reach of the smoothing (well inside North's
3.5 km halo). Hook: sim/iceforms.py, just before its water step, when `scoured.enabled` is true in
config/iceforms.yaml (off by default).
"""

from __future__ import annotations

import hashlib
import time
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "config" / "scoured.yaml"


def load_cfg(path: Path = CONFIG) -> dict:
    return yaml.safe_load(Path(path).read_text())


def seed_of(*parts) -> int:
    return int(hashlib.sha256("/".join(str(p) for p in parts).encode()).hexdigest()[:12], 16)


def smooth01(t):
    t = np.clip(t, 0.0, 1.0)
    return t * t * (3 - 2 * t)


def slope_deg(h, dx):
    gy, gx = np.gradient(h, dx)
    return np.degrees(np.arctan(np.hypot(gx, gy)))


# ---------------------------------------------------------------- where it acts

def weight(h, sed, ocean, lake64, ice_max, dx, c, upland=None):
    """0..1: ice-covered, gentle, thin-till ground away from water, not on a trough floor (see the module note).
    upland: the level of the high ground beside each trough (sim.iceforms' cut); ground more than trough_m below it
    is a trough floor and is left alone."""
    s = slope_deg(ndi.gaussian_filter(h, c["slope_smooth_m"] / dx), dx)
    lo, hi = c["slope_deg"]
    w = smooth01((hi - s) / (hi - lo))
    w *= smooth01((ice_max - c["ice_min_m"]) / c["ice_ramp_m"])
    a, b = c["till_m"]
    w *= smooth01((b - sed) / (b - a))
    if upland is not None:
        a, b = c["trough_m"]
        w *= smooth01((b - (upland - h)) / (b - a))
    water = ocean | lake64
    if water.any():
        dw = ndi.distance_transform_edt(~water) * dx
        w *= smooth01((dw - c["water_m"]) / c["water_m"])
    return ndi.gaussian_filter(w * ~water, c["edge_smooth_m"] / dx)


def summit_guard(h, dx, c):
    """1 away from summits, falling to 0 on the highest ground within summit_window_m (so summits move little)."""
    n = int(c["summit_window_m"] / dx) | 1
    top = h >= ndi.maximum_filter(h, n) - 0.01
    if not top.any():
        return np.ones(h.shape)
    d = ndi.distance_transform_edt(~top) * dx
    return smooth01(d / c["summit_reach_m"])


def take_long_wave(dz, w, dx, c):
    """Remove the part of the change longer than long_m (normalised by the weight, so edges are not pulled)."""
    s = c["long_m"] / 2 / dx
    num = ndi.gaussian_filter(dz, s)
    den = ndi.gaussian_filter(w, s)
    return dz - np.where(den > 1e-3, num / np.maximum(den, 1e-3), 0.0) * w


# ---------------------------------------------------------------- method 1: strength patches and an ice-erosion run

def _hash(ix, iy, salt):
    x = (ix.astype(np.int64).view(np.uint64) * np.uint64(0x9E3779B97F4A7C15)) ^ (iy.astype(np.int64).view(np.uint64) * np.uint64(0xC2B2AE3D27D4EB4F))
    x ^= np.uint64(salt & 0xFFFFFFFFFFFFFFFF)
    x ^= x >> np.uint64(31)
    x *= np.uint64(0xBF58476D1CE4E5B9)
    x ^= x >> np.uint64(29)
    return (x >> np.uint64(11)).astype(np.float64) / float(1 << 53)


def gnoise(X, Y, wl, salt):
    """Gradient (Perlin) noise, about unit spread, features `wl` m across, at world positions X, Y (m). Gradient noise has
    no flat-topped plateaus or axis-aligned ridges as value noise does."""
    gx, gy = X / wl, Y / wl
    ix, iy = np.floor(gx).astype(np.int64), np.floor(gy).astype(np.int64)
    fx, fy = gx - ix, gy - iy
    out = 0.0
    u, v = fx * fx * fx * (fx * (fx * 6 - 15) + 10), fy * fy * fy * (fy * (fy * 6 - 15) + 10)
    acc = np.zeros(X.shape)
    for a, b in ((0, 0), (1, 0), (0, 1), (1, 1)):
        ang = 2 * np.pi * _hash(ix + a, iy + b, salt)
        dot = np.cos(ang) * (fx - a) + np.sin(ang) * (fy - b)
        wa = u if a else 1 - u
        wb = v if b else 1 - v
        acc += wa * wb * dot
    out = acc / 0.25
    return out


def fbm(X, Y, wl_max, wl_min, gain, salt):
    out, amp, tot, wl, o = np.zeros(X.shape), 1.0, 0.0, wl_max, 0
    while wl >= wl_min * 0.999:
        out += amp * gnoise(X, Y, wl, salt * 7919 + o)
        tot += amp * amp
        amp *= gain
        wl /= 2.0
        o += 1
    return out / np.sqrt(tot)


def _along(Xw, Yw, bearing, stretch, wl_max, wl_min, gain, salt):
    """fBm in a frame turned to a compass bearing and stretched `stretch` times along it."""
    ex, ey = np.sin(np.radians(bearing)), -np.cos(np.radians(bearing))   # y is south: bearing b points (sin b, -cos b)
    a = Xw * ex + Yw * ey
    q = -Xw * ey + Yw * ex
    return fbm(a / stretch, q, wl_max, wl_min, gain, salt)


def grain_share(X, c):
    """0..1 between the grain's two bearings, by world x (km): the grain turns slowly across the land."""
    g = c["grain"]
    return smooth01((X / 1000.0 - g["x_km"][0]) / (g["x_km"][1] - g["x_km"][0]))


def _grained(Xw, Yw, t, c, stretch, wl, gain, salt):
    b0, b1 = c["grain"]["bearings_deg"]
    f0 = _along(Xw, Yw, b0, stretch, wl[1], wl[0], gain, salt)
    if b0 == b1:
        return f0
    f1 = _along(Xw, Yw, b1, stretch, wl[1], wl[0], gain, salt)
    return ((1 - t) * f0 + t * f1) / np.sqrt((1 - t) ** 2 + t ** 2)    # a blend of two unit fields, kept at unit spread


def strength(X, Y, c, salt):
    """Rock strength (+ strong, - weak), and the shares of sound rock and of weak zones, keyed to world position.
    - rough: patches from patch_m[1] down to patch_m[0] (gradient-noise fBm), stretched along the regional grain.
    - whalebacks: patches of sound rock 200 to 500 m long along the grain (`whalebacks`), where the small patches are
      muted: smooth whalebacks beside rough ground.
    - zones: broad weak zones 300 m to 1.2 km (`zones`, crushed or deeply weathered rock) that the ice digs into
      loch basins; the knobs inside them stand out as islands and narrows.
    The frames are turned to the grain (`grain`: two bearings blended slowly by world x) and warped by `warp_m`, so no
    straight line or lattice shows. Returns S, sound, weak."""
    wx = c["warp_m"] * fbm(X, Y, 4 * c["patch_m"][1], 2 * c["patch_m"][1], 0.5, salt + 1)
    wy = c["warp_m"] * fbm(X, Y, 4 * c["patch_m"][1], 2 * c["patch_m"][1], 0.5, salt + 2)
    Xw, Yw = X + wx, Y + wy
    t = grain_share(X, c)
    rough = _grained(Xw, Yw, t, c, c["stretch"], c["patch_m"], c["gain"], salt + 3)
    sound = np.zeros(X.shape)
    wb = c.get("whalebacks") or {}
    if wb.get("share", 0) > 0:
        L = _grained(Xw, Yw, t, c, wb["stretch"], wb["m"], 0.5, salt + 5)
        sound = smooth01((L - wb["threshold"]) / wb["edge"])
    weak = np.zeros(X.shape)
    zn = c.get("zones") or {}
    if zn.get("m"):
        Z = _grained(Xw, Yw, t, c, zn["stretch"], zn["m"], 0.6, salt + 4)
        weak = smooth01((-Z - zn["threshold"]) / zn["edge"])
    S = (1 - sound) * rough + sound * (wb.get("strength", 0.0) + wb.get("rough_share", 1.0) * rough)
    return S, sound, weak


_NORM = {}


def _norms(cs, ce, salt):
    """Mean erodibility for abrasion and plucking over a fixed 10 km sample of the strength field near the world origin:
    the same constants in every tile (a tile's own mean made overlapping tiles differ by up to 0.25 m)."""
    key = (repr(cs), repr(ce), salt)
    if key not in _NORM:
        X, Y = np.meshgrid(np.arange(0, 10000, 25.0) - 66000.0, np.arange(0, 10000, 25.0) - 66000.0)
        S, sound, weak = strength(X, Y, cs, salt)
        S = S - ce.get("bias", 0.0)
        Sx = np.tanh(S / ce["contrast"]) if ce.get("contrast", 0) > 0 else S
        _NORM[key] = (float(np.exp(-ce["weak_log"] * Sx).mean()), float(np.exp(-ce["pluck_weak_log"] * Sx).mean()))
    return _NORM[key]


def erode(h, w, S, fx, fy, dx, c, log=print, norms=(1.0, 1.0), sound=None, weak=None):
    """A short ice-erosion run on h where w > 0: abrasion (faster on weak rock and stoss faces), plucking of steep lee
    faces and polishing. Rates in m per thousand years, run for `years`. Returns the change."""
    z = h.copy()
    sharp = float(c.get("contrast", 0.0))
    S = S - c.get("bias", 0.0)                               # bias > 0: most rock wears, sound knobs stand proud (not pits)
    Sx = np.tanh(S / sharp) if sharp > 0 else S              # rock is mostly sound or mostly broken, not every shade between
    E = np.exp(-c["weak_log"] * Sx) / norms[0]               # erodibility: weak rock (S < 0) wears faster; mean 1
    Ep = np.exp(-c["pluck_weak_log"] * Sx) / norms[1]
    if weak is not None:
        E = E * (1 + c.get("zone_gain", 0.0) * weak)         # weak zones: the ice digs loch basins
    kyr = c["years"] / 1000.0
    n = int(c["steps"])
    dt = kyr / n
    K = c["polish_m2_kyr"] * (1 + c.get("polish_sound", 0.0) * (sound if sound is not None else 0.0))
    Kmax = float(np.max(K))
    if Kmax * dt / dx ** 2 > 0.24:                           # explicit diffusion stays stable
        n = int(np.ceil(Kmax * kyr / dx ** 2 / 0.24))
        dt = kyr / n
    for _ in range(n):
        gy, gx = np.gradient(z, dx)
        df = gx * fx + gy * fy                               # rise of the ground going down-ice: > 0 on stoss faces
        abr = c["abrasion_m_kyr"] * E * (1 + c["stoss_gain"] * smooth01(df / c["stoss_slope"]))
        plk = c["pluck_m_kyr"] * Ep * smooth01((-df - c["lee_slope"][0]) / (c["lee_slope"][1] - c["lee_slope"][0]))
        lap = ndi.laplace(z) / dx ** 2
        z += dt * w * (-abr - plk + K * lap)
    return z - h


def ribs(X, Y, fx, fy, sound, weak, w, dx, c, cs, salt):
    """Low rock ribs along the grain: steps `height_m` high, `spacing_m` apart (wandering), the steep face turned
    down-ice (plucked), in patches; full on sound rock, `rough_share` on the rest, none in the weak zones. Keyed to world
    position (the across-grain coordinate), so tiles agree. Lewis, Parry Sound and Sudbury on 2 m lidar: steps of
    1.2 to 1.5 m, 30 to 48 m apart (studies/scoured/bands.py ledges)."""
    t = grain_share(X, cs)
    out = np.zeros(X.shape)
    sp = float(c["spacing_m"])
    for k, b in enumerate(cs["grain"]["bearings_deg"]):
        wt = (1 - t) if k == 0 else t
        if not np.any(wt > 0):
            continue
        ac = np.radians(b + 90.0)                                   # across the grain (compass)
        ux, uy = np.sin(ac), -np.cos(ac)
        q = X * ux + Y * uy + c["wander_m"] * fbm(X, Y, 4 * sp * 4, sp * 2, 0.5, salt + 21 + k)
        f = (q / sp) % 1.0
        # the ramp rises along +q and drops at the wrap: the drop faces +q; turn it to face down-ice
        down = smooth01((fx * ux + fy * uy) * 2 + 0.5)
        r = down * f + (1 - down) * (1 - f) - 0.5
        out += wt * r
    out = ndi.gaussian_filter(out, 0.6)                             # a step one cell wide, not a pixel cliff
    patch = smooth01((fbm(X, Y, 600.0, 150.0, 0.6, salt + 25) - c["patch_threshold"]) / 0.5)
    amp = c["height_m"] * patch * (sound + (1 - sound) * c["rough_share"]) * (1 - weak) * w
    return out * amp


def process(h, w, X, Y, fx, fy, dx, c, salt, log=print):
    S, sound, weak = strength(X, Y, c["strength"], salt)
    zf = c["strength"].get("zones", {}).get("flat_deg")
    if zf:                                                          # weak zones only on gentle ground (lochs on the flat)
        sl = slope_deg(ndi.gaussian_filter(h, 250 / dx), dx)
        weak = weak * smooth01((zf[1] - sl) / (zf[1] - zf[0]))
    dz = erode(h, w, S, fx, fy, dx, c["erosion"], log, norms=_norms(c["strength"], c["erosion"], salt), sound=sound, weak=weak)
    b0, b1 = c["strength"]["grain"]["bearings_deg"]
    grain = b0 + (b1 - b0) * grain_share(X, c["strength"])          # compass bearing of the grain (crests), for the 1 m stage
    f = dict(S=S.astype(np.float32), scoured_sound=sound.astype(np.float32), scoured_weak=weak.astype(np.float32),
             scoured_grain_deg=grain.astype(np.float32))
    rc = c.get("ribs") or {}
    if rc.get("height_m", 0) > 0:
        r = ribs(X, Y, fx, fy, sound, weak, w, dx, rc, c["strength"], salt)
        dz = dz + r
        f["scoured_ribs"] = r.astype(np.float32)
    return dz, f


# ---------------------------------------------------------------- method 2: real short-wave texture

_SRC = {}


def _source(name, c):
    """A real place's short-wave band, unit spread on its gentle land, its weight (0 on sea and steep ground), and its
    own ice flow bearing. Lakes get a bowl so their hollows hold water."""
    if name in _SRC:
        return _SRC[name]
    from studies.scoured.places import PLACES
    from studies.iceforms.measure import flat_lakes
    p = next(p for p in PLACES if p["name"] == name)
    d = np.load(ROOT / "out" / "scoured" / "real" / f"{name}.npz")
    h, sea = d["h"].astype(np.float64), d["sea"].astype(bool)
    dx = 8.0
    lake = flat_lakes(h, sea)
    if c["lake_bowl_m"] > 0 and lake.any():
        dist = ndi.distance_transform_edt(lake) * dx
        h = h - np.minimum(c["lake_bowl_m"], c["lake_floor_slope"] * dist) * lake - c["lake_step_m"] * lake
    z = np.where(sea, np.nan, h)
    land = ~sea
    lo = ndi.gaussian_filter(np.where(land, h, 0), c["band_m"] / 2 / dx) / np.maximum(ndi.gaussian_filter(land.astype(float), c["band_m"] / 2 / dx), 1e-3)
    b = np.where(land, h - lo, 0.0)
    g = slope_deg(ndi.gaussian_filter(np.where(land, h, lo), 250 / dx), dx) < 10
    ok = land & g
    ok = ndi.binary_erosion(ok, iterations=int(c["band_m"] / dx))
    sd = b[ok].std() if ok.any() else 1.0
    wt = ndi.gaussian_filter(ok.astype(float), 3)
    _SRC[name] = (b / sd, wt, float(p.get("flow_deg", 0.0)), float(sd))
    del z
    return _SRC[name]


def texture(X, Y, flow_bearing, dx, c, salt, log=print):
    """The mixed, turned real band on the world-keyed lattice (see the module note). flow_bearing: compass bearing the
    ice moved towards, per cell (degrees). Returns unit-spread texture and the blend's coverage."""
    L = float(c["cell_m"])
    names = list(c["sources"])
    srcs = [_source(n, c) for n in names]
    x0, x1, y0, y1 = X.min(), X.max(), Y.min(), Y.max()
    i0, i1 = int(np.floor(x0 / L)) - 1, int(np.floor(x1 / L)) + 1
    j0, j1 = int(np.floor(y0 / L)) - 1, int(np.floor(y1 / L)) + 1
    num = np.zeros(X.shape)
    den2 = np.zeros(X.shape)
    cov = np.zeros(X.shape)
    xv, yv = X[0], Y[:, 0]
    fb_s = ndi.gaussian_filter(np.cos(np.radians(flow_bearing)), 2), ndi.gaussian_filter(np.sin(np.radians(flow_bearing)), 2)
    for i in range(i0, i1 + 1):
        for j in range(j0, j1 + 1):
            cx, cy = (i + 0.5) * L, (j + 0.5) * L
            cs = (np.abs(xv - cx) < L) , (np.abs(yv - cy) < L)
            if not cs[0].any() or not cs[1].any():
                continue
            ci, ri = np.flatnonzero(cs[0]), np.flatnonzero(cs[1])
            sl = (slice(ri[0], ri[-1] + 1), slice(ci[0], ci[-1] + 1))
            # one draw per lattice point (world keyed): source, mirror, offset, extra turn
            r = [float(_hash(np.array([i]), np.array([j]), salt * 31 + k)[0]) for k in range(5)]
            k = min(int(r[0] * len(srcs)), len(srcs) - 1)
            band, wt, src_flow, _ = srcs[k]
            # our flow at the lattice point: read from the cell nearest it inside the raster (the lattice point may lie
            # in the halo; flow is a whole-map field, so the nearest cell is the same in every overlapping tile when
            # it is inside both)
            pc = int(np.clip(np.searchsorted(xv, cx), 0, len(xv) - 1))
            pr = int(np.clip(np.searchsorted(yv, cy), 0, len(yv) - 1))
            ours = np.degrees(np.arctan2(fb_s[1][pr, pc], fb_s[0][pr, pc]))
            turn = np.radians(ours - src_flow + (180.0 if r[1] < 0.5 else 0.0) + c["turn_jitter_deg"] * (2 * r[4] - 1))
            mir = r[2] < 0.5
            n = band.shape[0]
            margin = L * 1.45 / dx
            oc = margin + r[3] * max(n - 2 * margin, 1)
            orr = margin + float(_hash(np.array([i]), np.array([j]), salt * 31 + 9)[0]) * max(n - 2 * margin, 1)
            Xs, Ys = X[sl] - cx, Y[sl] - cy
            # world offset (east, south) -> compass frame: rotate by -turn so the source's flow maps onto ours
            ex, ny_ = Xs, -Ys                                   # east, north
            ct, st = np.cos(turn), np.sin(turn)
            se = ct * ex - st * ny_                             # rotate clockwise by turn (compass sense)
            sn = st * ex + ct * ny_
            if mir:
                # mirror across the source's flow axis
                fbr = np.radians(src_flow)
                ux, uy = np.sin(fbr), np.cos(fbr)
                dp = se * ux + sn * uy
                se, sn = 2 * dp * ux - se, 2 * dp * uy - sn
            col = oc + se / dx
            row = orr - sn / dx
            v = ndi.map_coordinates(band, [row, col], order=1, mode="reflect")
            q = ndi.map_coordinates(wt, [row, col], order=1, mode="constant", cval=0.0)
            hx = smooth01(1 - np.abs(Xs) / L)
            hy = smooth01(1 - np.abs(Ys) / L)
            wgt = (hx * hy) * q
            num[sl] += wgt * v
            den2[sl] += wgt * wgt
            cov[sl] += hx * hy
    T = num / np.sqrt(np.maximum(den2, 1e-6))
    T *= smooth01(np.sqrt(den2) / 0.3)                       # fade where only sea or steep source ground was drawn
    return T, cov


# ---------------------------------------------------------------- apply

def apply(h, sed, ocean, lake64, ice_max, fx, fy, X, Y, dx, cfg=None, log=print, upland=None):
    """The scoured relief on 8 m ground h (haloed). fx, fy: unit ice flow (east, south). X, Y: world positions (m).
    Returns new h, new sed, fields, stats."""
    c = cfg or load_cfg()
    T0 = time.time()
    w = weight(h, sed, ocean, lake64, ice_max, dx, c["where"], upland)
    salt = seed_of(c["seed"], "scoured")
    fields = dict(scoured_w=w.astype(np.float32))
    pre = np.zeros(h.shape)
    gm = c["where"].get("groove_smooth_m", 0)
    if gm > 0:                                       # North's thin curved grooves smoothed away where the step acts
        pre = (ndi.gaussian_filter(h, gm / 2 / dx) - h) * smooth01(w * 2)
    if c["method"] == "process":
        dz, f = process(h + pre, w, X, Y, fx, fy, dx, c["process"], salt, log)
        dz = dz + pre
        fields.update(f)
    else:
        bear = np.degrees(np.arctan2(fx, -fy)) % 360.0              # compass bearing the ice moved towards
        T, cov = texture(X, Y, bear, dx, c["texture"], salt, log)
        dz = c["texture"]["amp_m"] * T * w + pre
        fields["scoured_tex"] = T.astype(np.float32)
    dz = take_long_wave(dz, w, dx, c["where"])
    dz *= summit_guard(h, dx, c["where"])
    dz *= ~ocean
    land = h > 0.5
    dz = np.where(land, np.maximum(dz, 0.5 - h), dz)        # no new sea: land is never taken below half a metre
    pm = c["where"].get("peat_fill_m2", 0)
    if pm > 0:                                       # the smallest closed hollows hold peat, not water (blanket bog)
        dz = dz + peat_fill(h + dz, ocean, w, dx, pm, c["where"].get("peat_narrow_m", 0.0))
    h2 = h + dz
    sed2 = np.where(w > 0.5, np.minimum(sed, c["where"]["till_after_m"]), sed)
    fields["scoured_dz"] = dz.astype(np.float32)
    stats = dict(method=c["method"], seconds=round(time.time() - T0, 1), area_km2=round(float((w > 0.5).sum() * dx * dx / 1e6), 2),
                 dz_rms=round(float(dz[w > 0.5].std()) if (w > 0.5).any() else 0.0, 2),
                 dz_p1=round(float(np.percentile(dz, 1)), 1), dz_p99=round(float(np.percentile(dz, 99)), 1))
    log(f"scoured ({c['method']}): {stats}")
    return h2, sed2, fields, stats


def peat_fill(h, ocean, w, dx, max_m2, min_width_m=0.0):
    """Fill closed hollows smaller than max_m2, or narrower than min_width_m (where the step acts), to their spill level:
    they hold peat, as most small hollows on Lewis's moor do, and only the larger ones are left to North's lake step.
    Returns the added thickness."""
    from skimage.morphology import reconstruction
    out = ocean.copy()
    out[0], out[-1], out[:, 0], out[:, -1] = True, True, True, True
    z = np.where(ocean, np.minimum(h, 0), h)
    seed = np.where(out, z, z.max() + 1)
    zf = reconstruction(seed, z, method="erosion")
    dep = zf - z
    lab, n = ndi.label(dep > 0.01, np.ones((3, 3)))
    if not n:
        return np.zeros(h.shape)
    idx = np.arange(1, n + 1)
    area = ndi.sum(np.ones(h.shape), lab, idx) * dx * dx
    wm = ndi.mean(w, lab, idx)
    narrow = np.zeros(n, bool)
    if min_width_m > 0:                              # thin slivers and crescents round a knob hold bog, not open water
        half = ndi.maximum(ndi.distance_transform_edt(dep > 0.01), lab, idx) * dx
        narrow = 2 * half < min_width_m
    small = idx[((area < max_m2) | narrow) & (wm > 0.5)]
    m = np.isin(lab, small)
    return np.where(m, dep, 0.0)


def adjust_iceforms(icecfg, cfg=None):
    """With this step on, North's scour (sim.iceforms.scour: noise knobs 180 by 450 m) keeps only `scour_amp_m` of its
    relief: at its full 15 m it digs smooth oval lakes that the short knobs cannot break up. Returns a copy."""
    c = cfg or load_cfg()
    amp = c.get("iceforms_scour_amp_m")
    if amp is None:
        return icecfg
    out = dict(icecfg)
    out["scour"] = dict(icecfg["scour"], amp_m=float(amp))
    if c.get("iceforms_basins_depth_m") is not None:       # North's joint basins draw lens lakes on fixed bearings
        out["scour"]["basins"] = dict(icecfg["scour"].get("basins", {}), depth_m=float(c["iceforms_basins_depth_m"]))
    return out


def on_tile(t, h, sed, keep, cfg=None, log=print):
    """For sim/iceforms.py: on the tile's haloed ground (t is iceforms' cut), just before its water step."""
    from sim.iceforms import ice_flow, slope_deg as _sd
    c = cfg or load_cfg()
    bs = c.get("iceforms_scour_by_slope")
    if bs and "scour_dz" in keep:
        # North's scour depth set by the slope of the 64 m ground (ice slows and scours hollows on the flat): North's
        # scour ran at its full depth (amp_m); here its relief is scaled to amp_m[0] on ground under deg[0] and to
        # amp_m[1] over deg[1] (PROPOSAL trial)
        s64 = _sd(ndi.gaussian_filter(t["h64"], 64 / float(t["dx"])), float(t["dx"]))
        full = float(c["iceforms_scour_amp_m"])
        a = bs["amp_m"][0] + (bs["amp_m"][1] - bs["amp_m"][0]) * smooth01((s64 - bs["deg"][0]) / (bs["deg"][1] - bs["deg"][0]))
        h = h + keep["scour_dz"] * (a / full - 1.0)
    fx, fy = ice_flow(t)
    h2, sed2, f, stats = apply(h, sed, t["ocean"], t["lake64"], t["ice_max"], fx, fy, t["XX"], t["YY"], float(t["dx"]), c, log,
                               upland=t.get("upland"))
    keep = dict(keep, h_before_scoured=np.asarray(h, np.float32), **f)
    return h2, sed2, keep, stats
