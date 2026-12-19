"""Grid grain at 8 m (PROPOSAL, studies/grain/README.md): ways to keep the 8 m pass from copying the 64 m map's straight
valleys. All off by default (region.grain in config/planet.yaml).

The 64 m map routes water to one of eight neighbours, so its channels are chains of straight runs 1 to 4 km long at 45
and 90 degrees. The 8 m pass is pinned to that ground and keeps the runs.

1. The warp (`WarpedWhole`): everything the 8 m pass reads from the whole map (starting ground, pins, targets, slope
   floors, lakes, rain) is read through a smooth sideways shift. The shift is a function of world position only, so
   neighbouring boxes agree; it is some tens of metres over wavelengths of 0.4 to 3 km, and it fades to zero at the
   coast (no shoreline moves), round the 64 m lakes (their outlines and levels stay), round the main summits, and in a
   band inside the work box's edge (the 64 m inflow points and the edge pin stay where they are; the band lies in the
   box's margin, outside every tile's own box, so tiles still agree where they overlap).
   A value read at x comes from x + u(x): a feature of the whole map at s is drawn at about s - u(s).
2. The corridor (`CorridorWhole`): along every 64 m channel the whole-map surfaces the 8 m pass reads are smoothed
   across a band (a Gaussian of `sigma_m`, blended in over `half_m` either side of the channel), so the straight 64 m
   trench becomes a broad trough and the pins no longer hold the river to the 64 m line: the 8 m river picks its own line
   inside the trough. Fades out at the coast, round the 64 m lakes and in the work box's edge band, as the warp does.
   Masks are read unchanged.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi


def _smooth(t):
    t = np.clip(t, 0.0, 1.0)
    return t * t * (3 - 2 * t)


def box_land(W, box):
    """The land (a name in the whole map's `lands`) holding most of the land cells of box, or None if it has none."""
    ids = W.cut(W.l0["land_id"], box, 0)
    ids = ids[ids != 255]
    if ids.size == 0:
        return None
    return str(W.l0["lands"][int(np.bincount(ids).argmax())])


def land_ok(W, c, box):
    """True unless the setting names `lands` and the box's land is not among them (lead, 19 December: warp and jiggle on
    East only, until West's low-shore cases are understood)."""
    lands = c.get("lands")
    return True if not lands else box_land(W, box) in [str(v) for v in lands]


def fade64(W, c, box, pad, X, Y):
    """The warp's weight on the 64 m cells of box (+pad): 0 at the coast, round the 64 m lakes, round low ground (64 m
    ground under low_m, if set), round the main summits and in the work box's edge band, 1 elsewhere, smooth between.
    X, Y: the cells' world positions (m)."""
    d = W.dx
    # the fades, on a window wide enough that every distance inside it is the whole map's own
    E = int(np.ceil(max(float(c.get("coast_m", (0, 600))[1]), float(c.get("lake_m", (100, 600))[1]),
                        float(c.get("summit_m", (200, 800))[1]) + float(c.get("summit_sep_m", 2000))) / d)) + 2
    sea = W.cut(W.l0["ocean"], box, pad + E).astype(bool)
    lake = W.cut(W.l0["riv_lake"], box, pad + E).astype(bool) & ~sea
    h = W.cut(W.l0["h"], box, pad + E).astype(np.float64)
    f = np.ones(sea.shape)
    a, b = (float(t) for t in c.get("coast_m", (0, 600)))
    f *= _smooth((ndi.distance_transform_edt(~sea) * d - a) / max(b - a, 1.0))
    if lake.any():
        a, b = (float(t) for t in c.get("lake_m", (100, 600)))
        f *= _smooth((ndi.distance_transform_edt(~lake) * d - a) / max(b - a, 1.0))
    if c.get("low_m"):                                  # low ground (flats, creeks and drowned valleys near the sea level)
        low = (h < float(c["low_m"])) & ~sea            # ... keeps its shores: none on it, in full low_fade_m away. By
        if low.any():                                   # ... distance, never by height: a height fade shears a valley's walls
            a, b = (float(t) for t in c.get("low_fade_m", (0, 500)))      # ... into its unshifted floor
            f *= _smooth((ndi.distance_transform_edt(~low) * d - a) / max(b - a, 1.0))
    k = int(float(c.get("summit_sep_m", 2000)) / d) | 1
    top = (h >= ndi.maximum_filter(h, k)) & ~sea & (h > float(c.get("summit_min_m", 100)))
    if top.any():
        a, b = (float(t) for t in c.get("summit_m", (200, 800)))
        f *= _smooth((ndi.distance_transform_edt(~top) * d - a) / max(b - a, 1.0))
    f = f[E:-E, E:-E]
    # the work box's edge band (inside the box: the margin), so inflows and the edge pin stay put
    a, b = (float(t) * 1000.0 for t in c.get("edge_km", (0.5, 2.0)))
    ex = np.minimum(X - box[0], box[1] - X)
    ey = np.minimum(Y - box[2], box[3] - Y)
    f *= _smooth((np.minimum(ex, ey) - a) / max(b - a, 1.0))
    return f


class WarpedWhole:
    """A sim.region.Whole read through the warp. Everything not overridden is the wrapped object's."""

    def __init__(self, whole, wcfg):
        self._w = whole
        self.c = dict(wcfg)
        self._cache = {}

    def __getattr__(self, k):
        return getattr(self._w, k)

    # -------------------------------------------------------------------------------------------- the shift field
    def shift(self, box, pad):
        """(u, v) in metres (east, south) on the 64 m cells of `box` with `pad` cells round it."""
        key = (tuple(int(b) for b in box), int(pad))
        if key in self._cache:
            return self._cache[key]
        from studies.relief.common import fbm, seed_of
        W, c, d = self._w, self.c, self._w.dx
        r0, c0 = (box[2] - W.z0) // d - pad, (box[0] - W.x0) // d - pad
        r1, c1 = (box[3] - W.z0) // d + pad, (box[1] - W.x0) // d + pad
        X = (W.x0 + (np.arange(c0, c1) + 0.5) * d)[None, :] * np.ones((r1 - r0, 1))
        Y = (W.z0 + (np.arange(r0, r1) + 0.5) * d)[:, None] * np.ones((1, c1 - c0))
        lo, hi = (float(v) * 1000.0 for v in c.get("wl_km", (0.4, 3.0)))
        beta, amp = float(c.get("beta", 3.0)), float(c.get("amp_m", 60.0))
        u = amp * fbm(X, Y, hi, lo, beta, seed_of("grain", "warp_u") & 0x7FFFFFFF)
        v = amp * fbm(X, Y, hi, lo, beta, seed_of("grain", "warp_v") & 0x7FFFFFFF)
        f = fade64(W, c, box, pad, X, Y) * (1.0 if land_ok(W, c, box) else 0.0)
        cap = float(c.get("max_m", 250.0))
        out = (np.clip(u * f, -cap, cap), np.clip(v * f, -cap, cap))
        self._cache[key] = out
        return out

    # -------------------------------------------------------------------------------------------- reading
    def cut(self, a, box, pad):
        """As Whole.cut, read through the shift: cubic for heights and rates, nearest cell for masks and labels."""
        W, d = self._w, self._w.dx
        u, v = self.shift(box, pad)
        P = int(np.ceil(float(self.c.get("max_m", 250.0)) / d)) + 3
        src = W.cut(a, box, pad + P)
        ny, nx = u.shape
        rr = np.arange(ny)[:, None] + P + v / d
        cc = np.arange(nx)[None, :] + P + u / d
        if src.dtype.kind in "fc":
            out = ndi.map_coordinates(src.astype(np.float64), [rr, cc], order=3, mode="nearest")
            return out.astype(src.dtype)
        ri = np.clip(np.rint(rr).astype(int), 0, src.shape[0] - 1)
        ci = np.clip(np.rint(cc).astype(int), 0, src.shape[1] - 1)
        return src[ri, ci]

    def fine(self, a, box, dx, order=3, pad=3):
        from sim.region import up
        f = self.dx // dx
        return up(self.cut(a, box, pad), f, order)[pad * f: -pad * f, pad * f: -pad * f]


class CorridorWhole(WarpedWhole):
    """A sim.region.Whole whose float surfaces are smoothed across a corridor along each 64 m channel."""

    def weight(self, box, pad):
        key = ("corr", tuple(int(b) for b in box), int(pad))
        if key in self._cache:
            return self._cache[key]
        W, c, d = self._w, self.c, self._w.dx
        half = float(c.get("half_m", 150.0))
        E = int(np.ceil(max(half, float(c.get("coast_m", (0, 600))[1]), float(c.get("lake_m", (100, 600))[1])) / d)) + 2
        sea = W.cut(W.l0["ocean"], box, pad + E).astype(bool)
        lake = W.cut(W.l0["riv_lake"], box, pad + E).astype(bool) & ~sea
        run = np.maximum(W.cut(W.l0["runoff"], box, pad + E).astype(np.float64), 0.01)
        area = W.cut(W.natural_q(), box, pad + E) / run / 1e6          # drainage area (km2) from the 64 m natural flow
        ch = (area >= float(c.get("a_min_km2", 0.3))) & ~sea & ~lake
        f = _smooth(1.0 - ndi.distance_transform_edt(~ch) * d / max(half, 1.0)) if ch.any() else np.zeros(sea.shape)
        a, b = (float(t) for t in c.get("coast_m", (0, 600)))
        f *= _smooth((ndi.distance_transform_edt(~sea) * d - a) / max(b - a, 1.0))
        if lake.any():
            a, b = (float(t) for t in c.get("lake_m", (100, 600)))
            f *= _smooth((ndi.distance_transform_edt(~lake) * d - a) / max(b - a, 1.0))
        f = f[E:-E, E:-E]
        # the work box's edge band, as for the warp: the inflow points must land in the 64 m valley they were found in
        r0, c0 = (box[2] - W.z0) // d - pad, (box[0] - W.x0) // d - pad
        X = (W.x0 + (np.arange(c0, c0 + f.shape[1]) + 0.5) * d)[None, :]
        Y = (W.z0 + (np.arange(r0, r0 + f.shape[0]) + 0.5) * d)[:, None]
        a, b = (float(t) * 1000.0 for t in c.get("edge_km", (0.5, 2.0)))
        f = f * _smooth((np.minimum(np.minimum(X - box[0], box[1] - X), np.minimum(Y - box[2], box[3] - Y)) - a) / max(b - a, 1.0))
        out = (f, E)
        self._cache[key] = out
        return out

    def cut(self, a, box, pad):
        W, d = self._w, self._w.dx
        src = W.cut(a, box, pad)
        if src.dtype.kind not in "fc":
            return src
        f, _ = self.weight(box, pad)
        P = int(np.ceil(3 * float(self.c.get("sigma_m", 60.0)) / d)) + 2
        big = W.cut(a, box, pad + P).astype(np.float64)
        sm = ndi.gaussian_filter(big, float(self.c.get("sigma_m", 60.0)) / d, mode="nearest")[P:-P, P:-P]
        return (src * (1 - f) + sm * f).astype(src.dtype)


def jiggle(h, sed, W, box, dx, cfg, seed_name="jiggle"):
    """The third option (PROPOSAL): a small sideways shift of the refined ground itself, at the first refinement step
    (32 m cells), over wavelengths the 64 m map cannot carry (0.15 to 0.6 km). The 64 m map's small diagonal channels
    are perfectly straight chains of 64 m cells, and the 8 m kernel cuts a one-cell slot exactly along each; real
    gullies wander at this scale. A function of world position only, with the warp's fades (coast, 64 m lakes, main
    summits, work-box edge). Returns new (h, sed); `h` is not changed in place. Off unless region.grain.jiggle.enabled."""
    c = ((cfg.get("region") or {}).get("grain") or {}).get("jiggle") or {}
    if not c.get("enabled"):
        return h, sed
    from studies.relief.common import fbm, seed_of
    from sim.region import up
    while hasattr(W, "_w"):                                       # the plain whole map underneath any wrapper
        W = W._w
    if not land_ok(W, c, box):
        return h, sed
    d = W.dx
    r0, c0 = (box[2] - W.z0) // d, (box[0] - W.x0) // d
    ny64, nx64 = (box[3] - box[2]) // d, (box[1] - box[0]) // d
    X64 = (W.x0 + (np.arange(c0, c0 + nx64) + 0.5) * d)[None, :] * np.ones((ny64, 1))
    Y64 = (W.z0 + (np.arange(r0, r0 + ny64) + 0.5) * d)[:, None] * np.ones((1, nx64))
    f = up(fade64(W, c, box, 0, X64, Y64), d // dx, 1)
    ny, nx = h.shape
    X = box[0] + (np.arange(nx) + 0.5)[None, :] * dx * np.ones((ny, 1))
    Y = box[2] + (np.arange(ny) + 0.5)[:, None] * dx * np.ones((1, nx))
    lo, hi = (float(v) * 1000.0 for v in c.get("wl_km", (0.15, 0.6)))
    beta, amp = float(c.get("beta", 4.0)), float(c.get("amp_m", 20.0))
    u = amp * fbm(X, Y, hi, lo, beta, seed_of("grain", seed_name + "_u") & 0x7FFFFFFF) * f
    v = amp * fbm(X, Y, hi, lo, beta, seed_of("grain", seed_name + "_v") & 0x7FFFFFFF) * f
    rr = np.arange(ny)[:, None] + v / dx
    cc = np.arange(nx)[None, :] + u / dx
    h2 = ndi.map_coordinates(np.asarray(h, np.float64), [rr, cc], order=3, mode="nearest")
    s2 = np.clip(ndi.map_coordinates(np.asarray(sed, np.float64), [rr, cc], order=1, mode="nearest"), 0, None)
    return h2.astype(h.dtype), s2.astype(sed.dtype)


def wrap(whole, cfg):
    """The hook: `whole` itself unless region.grain.warp or region.grain.corridor is enabled."""
    g = (cfg.get("region") or {}).get("grain") or {}
    if (g.get("warp") or {}).get("enabled"):
        whole = WarpedWhole(whole, g["warp"])
    if (g.get("corridor") or {}).get("enabled"):
        whole = CorridorWhole(whole, g["corridor"])
    return whole


def creep_bits(cfg):
    """Kernel grain bits for the 8 m pass (sim/lem.c `grain`): region.grain.creep, 0 = off."""
    return int(((cfg.get("region") or {}).get("grain") or {}).get("creep", 0))
