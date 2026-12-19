"""Karst on East's limestone at 8 m (PROPOSAL, iteration 7; settings in config/east.yaml `karst`).

Rain that falls on limestone sinks through widened joints instead of running off, so limestone country has:

- **Dolines**: closed bowls where the surface subsides or dissolves over a joint crossing, 20 to 300 m across and a few
  to 30 m deep. They form on gentle ground (on steep slopes the water runs off first), and their number grows with the
  water that passes through: dense on the Causses (about 1 m of rain), fewer on the Murge (0.6 m), scattered on the dry
  tops of the Sierra de Gador (0.3 to 0.5 m). Placed by rule on a world lattice, each keyed on its place, with the place's
  suitability read from the 64 m map so that overlapping boxes place the same dolines.
- **Sinking streams**: a stream that runs off impermeable rock (here shale) onto limestone loses its water into a
  swallow hole (ponor) at the contact; the valley ends there in a blind closed hollow, and the valley below runs dry.
- **Dry valleys**: valleys on limestone with no stream in them (the Causses' "valats", the Murge's "lame").
- **A polje**: a flat-floored closed basin of a square kilometre or more, floored by soil, drained by ponors. Only where
  the ground already holds such a basin; none is forced.

Yardsticks, measured from real elevation data in studies/east/karst.py: the Causse Mejean, the Alta Murgia and the
Sierra de Gador.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

from sim.transfer import CFG as ECFG, seed_of, smoothstep


def _hash_u(i, j, salt):
    """Uniform 0..1 per lattice point, keyed on world position (vectorised)."""
    from sim.finetools import hash2 as _hash2
    return _hash2(np.asarray(i), np.asarray(j), seed_of("east", "karst", salt) & 0x7FFFFFFF).astype(np.float64) / 4294967296.0


def doline_density(lime, slope_deg, rain_m, area_km2, cfg=None):
    """Dolines per km2 expected on each cell: on limestone, gentle, not in a valley bottom, scaled by rain."""
    k = cfg or ECFG["karst"]
    wet = smoothstep((rain_m - k["rain_none_m"]) / (k["rain_full_m"] - k["rain_none_m"]))
    gentle = smoothstep((float(k["slope_max_deg"]) - slope_deg) / 4.0)
    off_valley = smoothstep((0.3 - area_km2) / 0.25)
    return float(k["doline_per_km2"]) * lime * wet * gentle * off_valley


def place_dolines(dens, x0, z0, dx, cfg=None, spacing_m=50.0):
    """Doline centres on a world lattice of `spacing_m`: lattice point (i, j) holds a doline if its keyed draw is below
    density x spacing^2; its position, size and depth are keyed draws too. `dens` is per km2 on the 8 m box.
    Returns arrays (x, z, diameter, depth) in metres."""
    k = cfg or ECFG["karst"]
    ny, nx = dens.shape
    i0, i1 = int(np.floor(x0 / spacing_m)), int(np.ceil((x0 + nx * dx) / spacing_m))
    j0, j1 = int(np.floor(z0 / spacing_m)), int(np.ceil((z0 + ny * dx) / spacing_m))
    I, J = np.meshgrid(np.arange(i0, i1), np.arange(j0, j1))
    ux, uz = _hash_u(I, J, "dx"), _hash_u(I, J, "dz")
    X, Z = (I + ux) * spacing_m, (J + uz) * spacing_m
    c = np.clip(((X - x0) / dx).astype(int), 0, nx - 1)
    r = np.clip(((Z - z0) / dx).astype(int), 0, ny - 1)
    p = dens[r, c] * spacing_m ** 2 / 1e6
    hit = _hash_u(I, J, "hit") < p
    lo, hi = np.log(k["diam_m"][0]), np.log(k["diam_m"][1])
    # sizes: small ones far more common (log-uniform, then squared towards the small end, as doline counts fall with size)
    diam = np.exp(lo + (hi - lo) * _hash_u(I, J, "size") ** 1.8)
    ratio = k["depth_ratio"][0] + (k["depth_ratio"][1] - k["depth_ratio"][0]) * _hash_u(I, J, "deep")
    # spacing: a smaller doline whose bowl overlaps a bigger one's is dropped (compound hollows stay, as uvalas)
    keep = hit.copy()
    xs, zs, ds = X[hit], Z[hit], diam[hit]
    order = np.argsort(-ds)
    taken = []
    ok = np.ones(len(xs), bool)
    for n in order:
        for m in taken:
            if np.hypot(xs[n] - xs[m], zs[n] - zs[m]) < max(float(k["min_spacing_m"]), 0.45 * (ds[n] + ds[m])):
                ok[n] = False
                break
        if ok[n]:
            taken.append(n)
    keep[hit] = ok
    return X[keep], Z[keep], diam[keep], (diam * ratio)[keep]


def carve_bowls(h, sed, x0, z0, dx, xs, zs, diam, depth):
    """Subtract each bowl from the ground. Bigger ones are floored with soil (terra rossa) a little above their deepest
    point. Returns h, sed and the doline mask."""
    h = np.array(h, np.float64)
    sed = np.array(sed, np.float32)
    mask = np.zeros(h.shape, bool)
    ny, nx = h.shape
    tilt_max = np.tan(np.radians(float(ECFG["karst"].get("tilt_max_deg", 6.0))))
    for x, z, d, dep in zip(xs, zs, diam, depth):
        R = d / 2
        c0, c1 = int((x - R - x0) / dx) - 1, int((x + R - x0) / dx) + 2
        r0, r1 = int((z - R - z0) / dx) - 1, int((z + R - z0) / dx) + 2
        if c1 <= 0 or r1 <= 0 or c0 >= nx or r0 >= ny:
            continue
        c0, c1, r0, r1 = max(c0, 0), min(c1, nx), max(r0, 0), min(r1, ny)
        cc, rr = np.meshgrid(x0 + (np.arange(c0, c1) + 0.5) * dx, z0 + (np.arange(r0, r1) + 0.5) * dx)
        q = np.hypot(cc - x, rr - z) / R
        # a soft bowl, (1 - q^2)^2: walls at most about 1.5 depth / radius (10 to 25 degrees), no break of slope at the
        # edge and no rim (the first funnel, (1 - q^2)^1.5 with a flat floor, stood at 30 to 35 degrees and its sunlit wall
        # read as a crater rim); the deepest tenth is a flat soil floor
        bowl = np.clip(1 - q * q, 0, None) ** 2
        cut = dep * np.minimum(bowl / 0.9, 1.0)
        soil = np.where(bowl > 0.9, dep * (bowl - 0.9) / 0.1 * 0.15, 0.0)
        blk = (slice(r0, r1), slice(c0, c1))
        # cut below the lowest point of the doline's own rim, so it is a closed hollow on a slope too (a bowl merely
        # subtracted from a hillside is a scoop open downhill: only 24 % were closed); on a slope it is deeper upslope
        ring = (q > 0.85) & (q < 1.15)
        if ring.any() and (float(np.max(h[blk][ring])) - float(np.min(h[blk][ring]))) / (2.0 * R) > tilt_max:
            continue                                   # dolines are rare on slopes: a closed bowl there needs a cliff wall
        rim = float(np.min(h[blk][ring])) if ring.any() else float(np.min(h[blk]))
        target = rim - cut
        inside = q < 1.0
        # the bowl's upslope wall rises smoothly to the hillside over the outer half of the radius (taking the rim level
        # right to the edge left a sharp circular step on the uphill side, a ring in the hillshade)
        u = np.clip((q - 0.45) / 0.55, 0, 1)
        lift = u * u * (3 - 2 * u)
        new = np.where(inside, np.minimum(h[blk], target + lift * np.maximum(h[blk] - target, 0)), h[blk])
        cut = h[blk] - new
        h[blk] = new
        sed[blk] = np.maximum(sed[blk] - cut.astype(np.float32), 0) + soil.astype(np.float32)
        mask[blk] |= q < 1
    return h, sed, mask


def sinking_streams(h, sed, lime, area_km2, runoff, dx, cfg=None):
    """Ponors where streams run from impermeable rock onto limestone, each with a blind hollow; the limestone valleys
    downstream are dry. `area_km2` is the 8 m drainage area with its receivers. Returns h, sed, ponor mask, dry valleys."""
    k = cfg or ECFG["karst"]
    A, recv = area_km2
    ny, nx = h.shape
    Q = A * 1e6 * runoff / 3.156e7                                   # mean flow, m3/s
    r = recv.ravel()
    lime_f = lime.ravel() > 0.5
    ch = (A.ravel() >= float(k.get("ponor_min_km2", 0.3)))
    up_imp = np.zeros(h.size, bool)                                  # cells whose upstream neighbour is off the limestone
    src = np.flatnonzero(ch & ~lime_f & (r >= 0))
    dst = r[src]
    good = dst >= 0
    up_imp[dst[good]] = True
    cand = (up_imp & lime_f & ch & (Q.ravel() < float(k["ponor_max_m3s"]))).reshape(h.shape)
    # one swallow hole per stream: where a channel runs along the contact it crosses it many times; the first crossing
    # (the largest drainage area within 150 m along the contact is downstream, so keep the smallest) takes the water
    lab, n = ndi.label(ndi.binary_dilation(cand, iterations=max(1, int(150 / dx))))
    ponor = np.zeros(h.shape, bool)
    if n:
        a = np.where(cand, A, np.inf)
        pos = ndi.minimum_position(a, lab, np.arange(1, n + 1))
        for r_, c_ in pos:
            if cand[r_, c_]:
                ponor[r_, c_] = True
    h = np.array(h, np.float64)
    sed = np.array(sed, np.float32)
    rad = 5                                                          # a 40 m blind hollow
    yy, xx = np.mgrid[-rad:rad + 1, -rad:rad + 1]
    bowl = np.clip(1 - (xx * xx + yy * yy) / float(rad * rad), 0, None) ** 1.2 * float(k["blind_depth_m"])
    for pr, pc in zip(*np.nonzero(ponor)):
        a0, a1, b0, b1 = pr - rad, pr + rad + 1, pc - rad, pc + rad + 1
        if a0 < 0 or b0 < 0 or a1 > ny or b1 > nx:
            continue
        h[a0:a1, b0:b1] -= bowl
        sed[a0:a1, b0:b1] = np.maximum(sed[a0:a1, b0:b1] - bowl.astype(np.float32), 0)
    dry = (lime > 0.5) & (A >= float(k["dry_valley_km2"]))
    return h, sed, ponor, dry


def poljes(h, lime, ocean, dx, cfg=None):
    """Closed basins on limestone of at least polje_min_km2, more than 3 m deep: the ground's own poljes, if any.
    Returns a mask of their floors (filled level) and a list of (area km2, depth m)."""
    from sim.finetools import fill
    k = cfg or ECFG["karst"]
    out = ocean.copy()
    out[0], out[-1], out[:, 0], out[:, -1] = True, True, True, True
    dep = fill(np.where(ocean, np.minimum(h, 0), h), out) - h
    lab, n = ndi.label((dep > 0.5) & (lime > 0.5))
    found, mask = [], np.zeros(h.shape, bool)
    for i in range(1, n + 1):
        m = lab == i
        a = m.sum() * dx * dx / 1e6
        if a >= float(k["polje_min_km2"]) and dep[m].max() > 3.0:
            found.append((round(a, 2), round(float(dep[m].max()), 1)))
            mask |= m
    return mask, found
