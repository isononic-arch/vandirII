"""Seasonal and fine climate: the drivers the vegetation stage reads.

Everything here is NEW and sits beside `sim/climate.py`, which is not changed: the whole-map run still gets the
same annual temperature, rain and runoff. This module turns those annual figures, plus the terrain, into the
things plants answer to:

- the seasons: warmest and coldest month, summer and winter rain shares, growing-degree days, frost days
- water: potential evaporation (Thornthwaite), a monthly soil-water balance, the moisture index (rain over
  potential evaporation) and the share of demand plants can meet (alpha, as in the BIOME models)
- snow: a monthly degree-day snow pack, days under snow, and snow that outlasts the summer
- slope effects: sunny against shaded side, wind exposure, cold-air pooling in hollows, a fog or cloud belt at one
  height on windward mountains near the sea
- wet ground: topographic wetness, height above the nearest stream (HAND), flood-prone ground, salt from the sea
- a stand-in soil depth from slope, curvature and loose sediment, used until the soil stage exists

All lengths are in metres or kilometres, never in cells, so the same calls work at 64 m and at 8 m. Fields that
need a wide view (how far a place is from the sea upwind, whether it sits behind a range) are computed on a coarse
grid of `large_cell_m`; a regional tile should take them from the whole-map file (see `sim/veg.py`).

The numbers are first estimates checked against real stations (named in config/veg.yaml). PROPOSAL.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi
from scipy.special import ndtr

from sim.climate import downwind

DAYS = np.array([31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], np.float32)
MID_DOY = np.cumsum(DAYS) - DAYS / 2
SUMMER = np.array([0, 0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0], bool)          # April to September


def smooth(x, a, b):
    """0 at a, 1 at b, smooth in between (works for a > b too)."""
    t = np.clip((np.asarray(x, np.float32) - a) / (b - a), 0.0, 1.0)
    return t * t * (3 - 2 * t)


def westerly_share(lat):
    """1 in the westerlies (north of 37 N), 0 in the trades (south of 29 N), as in sim/climate.py."""
    return np.clip((np.asarray(lat, np.float32) - 29.0) / 8.0, 0, 1)


# ---------------------------------------------------------------- terrain

def terrain(h, dx):
    """Slope (degrees), aspect (degrees clockwise from north, the way the slope faces) and plan curvature (1/m)."""
    hl = np.maximum(h, 0.0).astype(np.float32)
    gy, gx = np.gradient(hl, dx)                                   # gy: change southward
    slope = np.degrees(np.arctan(np.hypot(gx, gy))).astype(np.float32)
    aspect = (np.degrees(np.arctan2(-gx, gy)) % 360).astype(np.float32)   # downhill direction: 0 north, 90 east
    s = max(1.0, 150.0 / dx)
    lap = ndi.gaussian_laplace(hl, s) / (dx * dx)
    return slope, aspect, lap.astype(np.float32)


def tpi(h, dx, radius_m):
    """Height above the mean of a neighbourhood of about `radius_m` (topographic position)."""
    f = max(1, int(round(radius_m / dx / 4)))                       # mean on a coarser grid, for speed
    hl = np.maximum(h, 0.0).astype(np.float32)
    c = ndi.zoom(hl, 1 / f, order=1) if f > 1 else hl
    m = ndi.gaussian_filter(c, radius_m / dx / f / 1.5)
    if f > 1:
        m = ndi.zoom(m, (h.shape[0] / m.shape[0], h.shape[1] / m.shape[1]), order=1)
    return (hl - m).astype(np.float32)


def sun_index(slope_deg, aspect_deg, lat):
    """Direct sunlight on the slope relative to flat ground: about 1.3 on a steep south face at 50 N, 0.4 on a
    north face. The mean of the equinox and midsummer noon sun (a heat-load index in the spirit of McCune and Keon
    2002)."""
    s = np.radians(slope_deg)
    out = np.zeros_like(slope_deg, dtype=np.float32)
    for decl in (0.0, 23.44):
        beta = np.radians(np.clip(90.0 - lat + decl, 5, 90))
        cosi = np.cos(s) * np.sin(beta) + np.sin(s) * np.cos(beta) * np.cos(np.radians(aspect_deg - 180.0))
        out += np.maximum(cosi, 0.02) / np.sin(beta) / 2
    return out.astype(np.float32)


def shelter(h, dx, lat, reach_m=2000.0, steps=10):
    """Upwind shelter angle in degrees (Winstral's Sx): the steepest climb to the ground upwind within `reach_m`.
    Positive is sheltered, negative is a place that stands proud of everything upwind. Westerly (from 315) in the
    north, trade (from 65) in the south, blended by latitude."""
    hl = np.maximum(h, 0.0).astype(np.float32)
    w = westerly_share(lat)
    out = np.zeros_like(hl)
    for az, share in ((315.0, w), (65.0, 1 - w)):
        if np.all(share == 0):
            continue
        ux, uy = np.sin(np.radians(az)), -np.cos(np.radians(az))   # toward the upwind side, x east, y south
        best = np.full(hl.shape, -45.0, np.float32)
        for d in np.geomspace(max(dx, 60.0), reach_m, steps):
            up = ndi.shift(hl, (-uy * d / dx, -ux * d / dx), order=1, mode="nearest")
            np.maximum(best, np.degrees(np.arctan((up - hl) / d)), out=best)
        out += share * best
    return out


# ---------------------------------------------------------------- the wide view

def block_mean(a, f):
    """Mean over f x f blocks (the edge padded), so coarse cell i covers fine cells i*f to i*f+f-1."""
    a = np.asarray(a, np.float32)
    if f <= 1:
        return a
    ny, nx = a.shape
    py, px = (-ny) % f, (-nx) % f
    a = np.pad(a, ((0, py), (0, px)), mode="edge")
    return a.reshape(a.shape[0] // f, f, a.shape[1] // f, f).mean((1, 3))


def coarse_sample(c, f, rows, cols):
    """Values of a block_mean grid at fine rows and cols (1-D index arrays, an outer grid)."""
    if f <= 1:
        return c[np.ix_(rows, cols)]
    rr, cc = np.meshgrid((rows + 0.5) / f - 0.5, (cols + 0.5) / f - 0.5, indexing="ij")
    return ndi.map_coordinates(c, [rr, cc], order=1, mode="nearest").astype(np.float32)


def large_scale(h, ocean, lat, dx, cell_m=512.0, cfg=None):
    """Fields that need a view of tens of km, on a coarse grid of about `cell_m` (returned coarse, with the
    factor under "_f"; read them at any cell with coarse_sample).

    sea_up    share of open sea upwind, fading over `upwind_km`: how maritime the air is
    sea_round share of sea within about `round_km` in every direction
    island    0 to 1, how island-like the place is: much sea within about `wide_km`, on a land smaller than
              `island_km2` (only when `wide_km` is set: the climate proposal)
    barrier   how far a place sits below the ground upwind (in the lee of a range), 0 to 1
    cont      continentality, 0 on an exposed coast, toward 1 deep inland behind ranges
    windward  1 where the ground climbs into the wind (air forced up), 0 in the lee
    """
    c = cfg or {}
    f = max(1, int(round(cell_m / dx)))
    oc = block_mean(ocean, f)
    hc = block_mean(np.maximum(h, 0), f)
    latc = block_mean(np.broadcast_to(lat, h.shape) if np.ndim(lat) == 2 else np.broadcast_to(np.asarray(lat)[:, None], h.shape), f)
    dc = dx * f
    w = westerly_share(latc)
    up_km = c.get("upwind_km", 20.0)
    sea_up = w * downwind(oc, dc, 315.0, up_km * 1000) + (1 - w) * downwind(oc, dc, 65.0, up_km * 1000)
    sea_round = ndi.gaussian_filter(oc, c.get("round_km", 8.0) * 1000 / dc)
    bk = c.get("barrier_km", 12.0) * 1000
    h_up = w * downwind(hc, dc, 315.0, bk) + (1 - w) * downwind(hc, dc, 65.0, bk)
    barrier = np.clip((h_up - hc) / c.get("barrier_m", 500.0), 0, 1)
    cont = np.clip(0.55 * (1 - np.clip(sea_up, 0, 1)) + 0.25 * (1 - sea_round) + 0.35 * barrier, 0, 1)
    # ground climbing into the wind: the slope of smoothed ground along the wind's travel
    hs = ndi.gaussian_filter(hc, 1500.0 / dc)
    gy, gx = np.gradient(hs, dc)
    lift = w * (gx * np.sin(np.radians(135.0)) - gy * np.cos(np.radians(135.0))) + \
        (1 - w) * (gx * np.sin(np.radians(245.0)) - gy * np.cos(np.radians(245.0)))
    windward = np.clip(0.5 + lift / 0.06, 0, 1)
    out = dict(sea_up=sea_up, sea_round=sea_round, barrier=barrier, cont=cont, windward=windward)
    if c.get("wide_km"):                                             # how island-like a place is (climate proposal, off by default)
        out["island"] = island_index(oc, dc, c)
    out = {k: np.clip(v, 0, 1).astype(np.float32) for k, v in out.items()}
    out["_f"] = f
    return out


def island_index(oc, dc, c):
    """0 to 1: how island-like a place is, for the seasonal swing (climate proposal, PROPOSAL).

    Much sea within about `wide_km` of world (`island_sea`: none at the first share, full at the second), on a land
    smaller than `island_km2` (full below the second figure, none above the first). East, the old continent of the
    design, keeps its continental seasons; North, West, South-west and the islands are islands, whose lee coasts keep
    an ocean's small swing (Akureyri in Iceland's lee, Santa Cruz de Tenerife, Aberdeen in Scotland's)."""
    sea_wide = ndi.gaussian_filter(oc, c["wide_km"] * 1000 / dc, mode="constant", cval=1.0)
    land = oc < 0.5
    lab, n = ndi.label(land, structure=np.ones((3, 3)))
    area = np.bincount(lab.ravel(), minlength=n + 1).astype(np.float32) * dc * dc / 1e6
    area[0] = 0.0
    if n:
        _, idx = ndi.distance_transform_edt(~land, return_indices=True)
        a = area[lab[idx[0], idx[1]]]                                   # sea cells take the nearest land's size
    else:
        a = np.zeros_like(oc)
    big, small = c.get("island_km2", [3000.0, 1500.0])
    lo, hi = c.get("island_sea", [0.3, 0.65])
    return smooth(sea_wide, lo, hi) * smooth(a, big, small)


# ---------------------------------------------------------------- local fields

def cold_pool(h, dx, slope_deg, cfg=None):
    """0 to 1: hollows and basin floors where cold night air collects (frost hollows, inversions in winter)."""
    c = cfg or {}
    t = tpi(h, dx, c.get("pool_radius_m", 2000.0))
    return (smooth(-t, c.get("pool_depth_m", [15, 90])[0], c.get("pool_depth_m", [15, 90])[1]) * smooth(slope_deg, 12, 3)).astype(np.float32)


def fog_belt(h, lat, windward, sea_up, rain, cfg=None):
    """0 to 1: the band of mountainside that sits in cloud on the wind's side of the range.

    The belt's middle and half-width follow latitude: about 700 to 900 m on trade-wind and subtropical islands
    (Madeira's laurel forest 300 to 1,300 m; the Canaries 600 to 1,500 m; cloud forest on small Caribbean islands
    from about 600 m), lower and wider in the cool westerlies where cloud sits on the hills (western Scotland and
    Norway, about 300 to 800 m). In the subtropics the trade-wind inversion caps it near 1,500 m: above it the air is
    dry and clear (the pine and broom above the cloud on Tenerife).
    """
    c = cfg or {}
    mid = np.interp(lat, *zip(*c.get("mid_m", [[14, 750], [24, 800], [30, 950], [36, 900], [44, 750], [52, 550], [62, 450]]))).astype(np.float32)
    half = np.interp(lat, *zip(*c.get("half_m", [[14, 350], [36, 400], [52, 350], [62, 300]]))).astype(np.float32)
    cap = np.interp(lat, *zip(*c.get("cap_m", [[14, 1700], [30, 1500], [36, 1700], [40, 9000]]))).astype(np.float32)
    belt = np.exp(-((h - mid) / half) ** 2) * smooth(h - cap, 150, -150) * smooth(h, 50, 250)
    moist = np.clip(sea_up * 1.6, 0, 1) * smooth(rain, 0.5, 1.2)
    return (belt * moist * (0.35 + 0.65 * windward)).astype(np.float32)


LAST_OUTLET = None   # flat index of each cell's final outlet, set by wetness() when a flow tree is given


def wetness(h, surf, q, runoff, slope_deg, dx, recv=None, cfg=None):
    """Topographic wetness index, height above the nearest stream (m), and that stream's flow (m3/s).

    Catchment area is read from the flow (m3 a year) over the smoothed local runoff, so it works without a flow tree.
    HAND follows each cell's receiver chain to the first stream cell, by pointer doubling.
    """
    c = cfg or {}
    r = ndi.gaussian_filter(np.maximum(runoff, 0.03).astype(np.float32), 2000.0 / dx)
    area = q / np.maximum(r, 0.03)                                   # m2
    a_spec = area / dx
    tanb = np.maximum(np.tan(np.radians(slope_deg)), 0.003)
    twi = np.log(np.maximum(a_spec, 1.0) / tanb).astype(np.float32)
    z = np.maximum(surf, h).astype(np.float32)
    n = h.size
    stream = (area > c.get("stream_km2", 0.3) * 1e6).ravel()
    if recv is None:                                               # no flow tree: the nearest stream cell stands in
        st = stream.reshape(h.shape)
        if not st.any():
            return twi, None, None
        dist, idx = ndi.distance_transform_edt(~st, return_indices=True)
        hand = np.maximum(z - z[idx[0], idx[1]], 0).astype(np.float32)
        hand[dist * dx > c.get("nearest_stream_max_m", 3000.0)] = 50.0
        qs = (q[idx[0], idx[1]] / 3.156e7).astype(np.float32)
        return twi, hand, qs
    ptr = recv.ravel().astype(np.int64).copy()
    me = np.arange(n)
    ptr[ptr < 0] = me[ptr < 0]
    ptr[stream] = me[stream]
    for _ in range(26):
        nxt = ptr[ptr]
        if np.array_equal(nxt, ptr):
            break
        ptr = nxt
    zf = z.ravel()
    # where the water finally goes: follow receivers to the end without stopping at streams
    end = recv.ravel().astype(np.int64).copy()
    end[end < 0] = me[end < 0]
    for _ in range(26):
        nxt = end[end]
        if np.array_equal(nxt, end):
            break
        end = nxt
    global LAST_OUTLET
    LAST_OUTLET = end.reshape(h.shape)
    hand = np.maximum(zf - zf[ptr], 0).reshape(h.shape).astype(np.float32)
    qs = (q.ravel()[ptr] / 3.156e7).reshape(h.shape).astype(np.float32)
    hand[~stream.reshape(h.shape) & (ptr == me).reshape(h.shape) & (h > 0)] = 50.0   # ends in a sink that is no stream: treat as dry
    return twi, hand, qs


def flood_and_corridor(hand, qs, riv_class=None, class_names=None, cfg=None):
    """Flood-prone ground (0 to 1) and the river corridor that carries trees through dry country (0 to 1).

    A river overtops banks about its own depth high; the floodplain reaches a few depths above the channel.
    Depth follows flow, as in config/planet.yaml's river ladder: 0.3 x flow^0.4 m.
    """
    c = cfg or {}
    depth = 0.3 * np.maximum(qs, 0.0) ** 0.4
    flood = smooth(hand, 1.5 + 3.0 * depth, 0.3 + 0.8 * depth) * smooth(qs, 0.02, 0.3)
    corridor = smooth(hand, c.get("corridor_hand_m", 8.0) + 6 * depth, 1.0) * smooth(qs, c.get("corridor_q", [0.01, 0.4])[0], c.get("corridor_q", [0.01, 0.4])[1])
    if riv_class is not None and class_names is not None:
        names = list(class_names)
        wet = np.isin(riv_class, [names.index(k) for k in ("bar", "oxbow", "floodplain", "levee", "braid plain", "mud flat", "delta plain") if k in names])
        flood = np.maximum(flood, wet.astype(np.float32))
        corridor = np.maximum(corridor, wet.astype(np.float32))
    return flood.astype(np.float32), corridor.astype(np.float32)


def coast_fields(ocean, h, dx, lat_rows, cfg=None):
    """Distance to the sea (m), wave exposure of the nearest shore (0 to 1), salt influence (0 to 1), and how
    open the nearby water is (0 an enclosed bay or lagoon, 1 open sea). lat_rows: latitude of each row."""
    c = cfg or {}
    dist, idx = ndi.distance_transform_edt(~ocean, return_indices=True)
    dist = (dist * dx).astype(np.float32)
    f = max(1, int(round(256.0 / dx)))
    oc = block_mean(ocean, f)
    latc = block_mean(np.broadcast_to(np.asarray(lat_rows, np.float32)[:, None], ocean.shape), f)
    w = westerly_share(latc)
    near = ndi.gaussian_filter(oc, 1500.0 / dx / f)
    up = w * downwind(oc, dx * f, 315.0, 6000.0) + (1 - w) * downwind(oc, dx * f, 65.0, 6000.0)
    open_c = np.clip(1.6 * near * (0.3 + 0.7 * up), 0, 1).astype(np.float32)
    open_ = coarse_sample(open_c, f, np.arange(ocean.shape[0]), np.arange(ocean.shape[1]))
    expo_shore = open_[idx[0], idx[1]].astype(np.float32)          # the nearest shore's exposure, carried inland
    del idx
    reach = c.get("salt_reach_m", [150.0, 900.0])
    L = reach[0] + (reach[1] - reach[0]) * expo_shore
    salt = (np.exp(-dist / L) * (0.3 + 0.7 * expo_shore)).astype(np.float32)
    salt[ocean] = 1.0
    return dist, expo_shore, salt, open_


def wind_exposure(h, dx, lat, sx, sea_up_local, cfg=None):
    """0 to 1: how hard the prevailing wind hits a place. Ridges, summits and windward coasts score high, hollows
    and lee slopes low. Scaled by how windy the latitude is: strongest in the westerlies, steady in the trades,
    lightest in the calm belt between."""
    c = cfg or {}
    windy = np.interp(lat, *zip(*c.get("windiness", [[14, 0.75], [25, 0.8], [29, 0.55], [33, 0.4], [37, 0.55], [45, 0.85], [62, 1.0]]))).astype(np.float32)
    topo = smooth(sx, 6.0, -3.0)                                     # proud of the ground upwind
    ridge = smooth(tpi(h, dx, 600.0), 0.0, 60.0)
    high = smooth(h, 200.0, 1200.0)
    e = 0.35 * topo + 0.2 * ridge + 0.25 * np.clip(sea_up_local, 0, 1) + 0.2 * high
    return np.clip(e * windy * 1.25, 0, 1).astype(np.float32)


def soil_standin(slope_deg, curv, sed, h, units=None, unit_names=None):
    """Soil depth in m until the soil stage exists: deep on gentle and hollow ground, thin on steep, convex,
    high or young volcanic ground, plus loose sediment."""
    hollow = np.clip(-curv * 2e4, -1, 1)                            # positive in hollows
    d = 1.1 * np.exp(-(slope_deg / 30.0) ** 2) * (1 + 0.5 * hollow) + 0.5 * np.minimum(np.maximum(sed, 0), 3)
    d *= 1 - 0.5 * smooth(h, 900, 1800)
    if units is not None and unit_names is not None:
        uid = {n: i for i, n in enumerate(unit_names)}
        for name, fac in (("ash", 0.15), ("limestone", 0.6), ("chalk", 0.7), ("basalt", 0.85), ("reef", 0.5)):
            if name in uid:
                d = np.where(units == uid[name], d * fac, d)
    return np.clip(d, 0.02, 3.0).astype(np.float32)


def cold_current(ocean, dx, x0, z0, cfg):
    """0 to 1: how much a cold, upwelling current offshore governs a place (Nick, 18 December: South-west's
    south-west coast only; the California and Canary currents, with the Namib and Baja as the look).

    Sea within `band_km` of the current's path is cold (tapering at the path's ends); on land the influence is the
    nearest shore's, fading inland over `reach_km`. Effects are applied in seasons(): cool summers, little rain,
    the driest summers, and low coastal fog. PROPOSAL.
    """
    c = cfg
    out = np.zeros(ocean.shape, np.float32)
    if not c or not c.get("path_km"):
        return out
    P = np.array(c["path_km"], np.float64) * 1000.0
    pad = (c["band_km"] + 3 * c["reach_km"] + 2) * 1000.0
    ny, nx = ocean.shape
    r0 = max(0, int((P[:, 1].min() - pad - z0) // dx)); r1 = min(ny, int((P[:, 1].max() + pad - z0) // dx) + 1)
    c0 = max(0, int((P[:, 0].min() - pad - x0) // dx)); c1 = min(nx, int((P[:, 0].max() + pad - x0) // dx) + 1)
    if r0 >= r1 or c0 >= c1:
        return out
    zz = (z0 + dx * (np.arange(r0, r1) + 0.5))[:, None]
    xx = (x0 + dx * (np.arange(c0, c1) + 0.5))[None, :]
    dist = np.full((r1 - r0, c1 - c0), np.inf)
    for (ax, az), (bx, bz) in zip(P[:-1], P[1:]):
        vx, vz = bx - ax, bz - az
        t = np.clip(((xx - ax) * vx + (zz - az) * vz) / (vx * vx + vz * vz), 0, 1)
        dist = np.minimum(dist, np.hypot(xx - ax - t * vx, zz - az - t * vz))
    taper = smooth(np.hypot(xx - P[0, 0], zz - P[0, 1]), 0, c["taper_km"] * 1000) * smooth(np.hypot(xx - P[-1, 0], zz - P[-1, 1]), 0, c["taper_km"] * 1000)
    oc = ocean[r0:r1, c0:c1]
    sea = (smooth(dist, c["band_km"] * 1000, c["band_km"] * 500) * taper * oc).astype(np.float32)
    if (~oc).any() and oc.any():
        d, idx = ndi.distance_transform_edt(~oc, return_indices=True)
        land = sea[idx[0], idx[1]] * np.exp(-d * dx / (c["reach_km"] * 1000.0))
        # the nearest shore switches along a sharp line where two coasts meet: blur so the influence fades instead
        land = ndi.gaussian_filter(land, c.get("blur_km", 1.5) * 1000.0 / dx)
        sea = np.where(oc, sea, land).astype(np.float32)
    out[r0:r1, c0:c1] = sea
    return out


# ---------------------------------------------------------------- the seasons (on vectors of cells)

def half_swing(lat, cont, cfg=None):
    """Half the annual temperature swing (warmest month less annual mean), deg C.

    On the open-ocean side it is small and grows poleward (Funchal 3.3, Brest 4.9, Bergen 6.9); deep inland it is
    large (Madrid 9.7, Spokane 12.2). Continentality blends the two. (`seasons` may first cut the continentality of
    places with much sea within a wide radius: the climate proposal's island rule.)
    """
    c = cfg or {}
    o0, o1 = c.get("ocean", [0.8, 0.11])
    c0, c1 = c.get("inland", [1.5, 0.30])
    ao = np.maximum(o0 + o1 * (lat - 14.0), o0)
    ac = np.maximum(c0 + c1 * (lat - 14.0), c0)
    return (ao + (ac - ao) * cont).astype(np.float32)


def summer_share(lat, cont, orog, cfg=None):
    """Share of the year's rain that falls April to September.

    Westerlies: autumn and winter storms, about 0.35 to 0.42 on the coast (Brest, Bergen), more summer rain inland
    from thunderstorms. Dry-summer belt 29 to 37 N: 0.08 to 0.2 (Funchal, Lisbon, Seville), inland 0.3 (Madrid).
    Trades south of 29 N: a summer wet season, 0.6 to 0.72 (Lesser Antilles), evened out on windward mountains
    that are wet all year.
    """
    c = cfg or {}
    s0 = np.interp(lat, *zip(*c.get("by_lat", [[14, 0.72], [20, 0.68], [24, 0.6], [27, 0.45], [29, 0.28], [31, 0.14],
                                                 [33, 0.10], [35, 0.10], [37, 0.15], [40, 0.24], [44, 0.32], [48, 0.37],
                                                 [52, 0.40], [62, 0.42]])))
    w = westerly_share(lat)
    s = s0 + c.get("inland_add", 0.15) * cont * smooth(lat, 31, 37)
    s = s - 0.08 * orog * w
    s = s * (1 - 0.6 * orog * (1 - w)) + 0.5 * 0.6 * orog * (1 - w)
    return np.clip(s, 0.04, 0.85).astype(np.float32)


_K = np.linspace(-6, 6, 241)
_KS = np.array([np.exp(k * np.cos(2 * np.pi * (np.arange(12) - 6) / 12))[SUMMER].sum() / np.exp(k * np.cos(2 * np.pi * (np.arange(12) - 6) / 12)).sum() for k in _K])


def monthly_rain_shares(s):
    """Twelve monthly shares (rows) whose April-September sum is s: a von Mises bump peaking in July (s > 0.5)
    or January (s < 0.5)."""
    k = np.interp(s, _KS, _K).astype(np.float32)
    m = np.arange(12, dtype=np.float32)[:, None]
    e = np.exp(k[None, :] * np.cos(2 * np.pi * (m - 6) / 12))
    return (e / e.sum(0, keepdims=True)).astype(np.float32)


def day_length(lat, doy):
    d = np.radians(23.44) * np.sin(2 * np.pi * (284 + doy) / 365)
    x = np.clip(-np.tan(np.radians(lat)) * np.tan(d), -1, 1)
    return 24 / np.pi * np.arccos(x)


def thornthwaite(tm, lat):
    """Monthly potential evaporation (m) from monthly mean temperature (12 x n), Thornthwaite 1948."""
    t = np.maximum(tm, 0.0)
    I = np.maximum(((t / 5.0) ** 1.514).sum(0), 1e-3)
    a = 6.75e-7 * I ** 3 - 7.71e-5 * I ** 2 + 1.792e-2 * I + 0.49239
    pet = np.zeros_like(tm)
    for m in range(12):
        L = day_length(lat, MID_DOY[m])
        base = np.where(tm[m] > 26.5, -415.85 + 32.24 * tm[m] - 0.43 * tm[m] ** 2, 16.0 * (10.0 * t[m] / I) ** a)
        pet[m] = np.where(tm[m] > 0, base, 0.0) * (L / 12.0) * (DAYS[m] / 30.0) / 1000.0
    return pet


def expect_above(mu, thr, sd):
    """E[max(0, X - thr)] for X ~ N(mu, sd): degree-days of a month with day-to-day spread."""
    z = (mu - thr) / sd
    return (mu - thr) * ndtr(z) + sd * np.exp(-0.5 * z * z) / np.sqrt(2 * np.pi)


def seasons(v, cfg=None):
    """The seasonal climate of a set of cells, all as 1-D vectors in a dict `v`.

    Needs temp (annual mean C), rain (m), lat, cont, orog (share of rain from the ground's lift), sun (sun_index),
    pool (cold_pool), fog, soil (m), gw (0 to 1, ground water within roots' reach). Adds tw, tc, gdd5, gdd0, frost,
    sshare, pet, pe (rain plus fog drip), mi, alpha, deficit, snowd, perm, season (months above 5 C).
    """
    c = cfg or {}
    lat = v["lat"]
    belt = v.get("lat_belt", lat)                                     # climate belts wobble about the true latitude
    cold = v.get("cold", np.zeros_like(lat))
    cc = c.get("cold_current", {})
    sw = c.get("swing") or {}
    cont_sw = v["cont"]
    if sw.get("island_cut") and "island" in v:                       # climate proposal (studies/climate/README.md), off by default:
        cont_sw = v["cont"] * (1 - sw["island_cut"] * v["island"])   # a big island's lee coast keeps an ocean's small swing, as
                                                                      # Iceland's, Tenerife's and eastern Scotland's do
    A = half_swing(belt, cont_sw, sw)
    sunk = c.get("sun_dt", 2.0)
    dsun = sunk * (v["sun"] - 1.0)
    m = np.arange(12, dtype=np.float32)[:, None]
    tm = v["temp"][None, :] + A[None, :] * np.cos(2 * np.pi * (m - 6) / 12) + dsun[None, :]
    # cold air pools in hollows in the cold half of the year
    tm = tm - c.get("pool_dt", 2.5) * v["pool"][None, :] * np.clip(np.cos(2 * np.pi * m / 12), 0, 1) ** 0.5
    # a cold current offshore: upwelling is strongest in summer, so summers are cool and winters barely changed
    sc, wc = cc.get("summer_cool_c", 5.0), cc.get("winter_cool_c", 1.0)
    tm = tm - cold[None, :] * (wc + (sc - wc) * (0.5 + 0.5 * np.cos(2 * np.pi * (m - 7) / 12)))
    v["tw"] = tm.max(0)
    v["tc"] = tm.min(0)
    sd = c.get("daily_sd", 3.0)
    v["gdd5"] = (expect_above(tm, 5.0, sd) * DAYS[:, None]).sum(0)
    v["gdd0"] = (expect_above(tm, 0.0, sd) * DAYS[:, None]).sum(0)
    dtr = 5.0 + 7.0 * v["cont"] + 2.0 * v["pool"]                     # day-night range, C
    v["frost"] = (ndtr((0.0 - (tm - dtr[None, :] / 2)) / 3.5) * DAYS[:, None]).sum(0)
    v["season"] = (smooth(tm, 4.0, 6.0) * (DAYS[:, None] / 30.4)).sum(0)
    s = summer_share(belt, v["cont"], v["orog"], c.get("summer_share")) * (1 - 0.6 * cold)
    v["sshare"] = s
    rain = v["rain"] * (1 - cc.get("rain_cut", 0.5) * cold)
    pe = rain * (1 + c.get("fog_drip", 0.4) * v["fog"])          # fog drip adds water (Madeira, Tenerife's laurel forest)
    v["pe"] = pe
    pm = monthly_rain_shares(s) * pe[None, :]
    pet = thornthwaite(tm, lat) * (1 + c.get("sun_pet", 0.3) * (v["sun"][None, :] - 1)) * (1 - 0.3 * v["fog"][None, :])
    v["pet"] = pet.sum(0)
    v["mi"] = pe / np.maximum(v["pet"], 0.05)
    # snow and the soil-water bucket, three years to settle
    cap = np.clip(v["soil"], 0.05, 1.5) * v.get("awc", c.get("awc_mm_per_m", 150.0)) / 1000.0   # awc per cell when the soil stage gives texture
    ddf = c.get("melt_mm_per_cday", 3.5) / 1000.0 * (1 + 0.5 * (v["sun"] - 1))
    swe = np.zeros_like(pe)
    wat = cap.copy()
    aet = np.zeros_like(pe)
    snowm = np.zeros_like(pe)
    sep = [np.zeros_like(pe), np.zeros_like(pe)]
    for year in range(3):
        aet[:] = 0
        snowm[:] = 0
        for mo in range(12):
            snowfrac = ndtr((0.5 - tm[mo]) / 2.5)
            swe += pm[mo] * snowfrac
            melt = np.minimum(swe, ddf * expect_above(tm[mo], 0.0, sd) * DAYS[mo])
            swe -= melt
            inp = pm[mo] * (1 - snowfrac) + melt
            need = pet[mo]
            got = np.where(inp >= need, need, inp + wat * (1 - np.exp(-(need - inp) / np.maximum(cap, 1e-3))))
            wat = np.clip(wat + inp - got, 0, cap)
            aet += got
            snowm += smooth(swe, 0.005, 0.03) * DAYS[mo]
            if mo == 8 and year >= 1:
                sep[year - 1] = swe.copy()
    v["snowd"] = snowm
    v["perm"] = smooth(sep[1], 0.02, 0.3) * (sep[1] >= sep[0] - 1e-4)          # snow that outlasts the summer and is not shrinking
    alpha0 = aet / np.maximum(v["pet"], 1e-3)
    v["alpha0"] = alpha0
    v["alpha"] = alpha0 + (1 - alpha0) * v["gw"]                        # ground water within the roots' reach
    v["deficit"] = np.maximum(v["pet"] - aet, 0) * (1 - v["gw"])
    return v
