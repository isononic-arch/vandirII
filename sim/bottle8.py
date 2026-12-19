"""The bottle harbour at Kostati: a SWITCHED-OFF PROPOSAL (checklist 2.28 and 6.4; Nick has not ruled).

    python3 -m sim.bottle8 out/region/L1_kostati_east.npz [--force]    ->  L1_kostati_east_bottle.npz

A coast change, so it is off unless `bottle8.enabled` in config/islands.yaml is true (or --force, for the before and after
pictures). It runs on the 8 m tile before the reef step (sim/reef8.py).

The story, after real bottle harbours (a round bay behind one narrow neck: Cienfuegos and Santiago de Cuba, whose necks
are 300 to 400 m and about 180 m at the narrowest; Pago Pago and St George's, drowned craters):
the tied volcano east of Kostati's main island has a drowned crater open to the south. Its tuff rim once closed the
crater; a crater lake spilled at the rim's lowest point and its outlet cut a narrow gorge, deepened when the sea stood
low; the sea then rose through the gorge. So the change keeps the crater basin, restores the rim across the open
mouth as a ridge of tuff, and leaves one gorge through it.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[1]


def smoothstep(t):
    t = np.clip(t, 0.0, 1.0)
    return t * t * (3 - 2 * t)


def build(d, c, gap_only=False):
    """gap_only: the rim was built before the 8 m run (stamped into private copies of the 64 m map) and eroded by it;
    only the breach (its sill and fallen blocks) is cut now, into the eroded rim."""
    h = d["h"].astype(np.float32).copy()
    h_in = h.copy()
    dx = float(d["dx"])
    ny, nx = h.shape
    X, Y = np.meshgrid(float(d["x0"]) + (np.arange(nx) + 0.5) * dx, float(d["z0"]) + (np.arange(ny) + 0.5) * dx)
    cx, cy = c["centre_km"][0] * 1000, c["centre_km"][1] * 1000
    r = np.hypot(X - cx, Y - cy)
    ang = np.degrees(np.arctan2(X - cx, -(Y - cy))) % 360          # compass bearing from the crater's centre
    W = c["rim_width_m"]
    sea = d["ocean"].astype(bool) | ((h < 0) & (d["surf"] <= 0.05))
    land = ~sea
    # the bay: water the land closes round at the scale of its mouth (the crater's own outline, not a drawn circle)
    rad = int(c["mouth_close_m"] / dx)
    f = 4
    ny4, nx4 = -(-ny // f), -(-nx // f)
    pad = np.zeros((ny4 * f, nx4 * f), bool)
    pad[:ny, :nx] = land
    coarse = pad.reshape(ny4, f, nx4, f).any(axis=(1, 3))
    r4 = max(1, rad // f)
    yy, xx = np.mgrid[-r4:r4 + 1, -r4:r4 + 1]
    closed = ndi.binary_closing(np.pad(coarse, r4), xx * xx + yy * yy <= r4 * r4)[r4:-r4, r4:-r4]
    closed = np.repeat(np.repeat(ndi.binary_fill_holes(closed), f, 0), f, 1)[:ny, :nx]
    lab, n = ndi.label(closed & sea)
    k = lab[int((cy - float(d["z0"])) / dx), int((cx - float(d["x0"])) / dx)]
    if k == 0:
        raise SystemExit("bottle8: the centre is not in a bay closed at mouth_close_m")
    bay = lab == k
    # the rim across the mouth: bay water within W of the open sea becomes a ridge of tuff, highest in its middle
    open_sea = sea & ~bay
    dopen = ndi.distance_transform_edt(~open_sea) * dx
    from studies.relief.common import fbm, gradient_noise
    Wl = W * (1 + c["rim_width_vary"] * np.clip(gradient_noise(X, Y, 800.0, 79) / 0.3, -1, 1))   # thicker and thinner
    t = dopen / Wl
    wobble = np.clip(1 + 0.35 * fbm(X, Y, 400.0, 24.0, 2.6, 77), 0.5, 1.5)       # a ragged crest
    rim0 = bay & (t < 1)
    # where the breach will be: the mouth cell nearest the chosen bearing
    b0 = np.radians(c["mouth_bearing_deg"])
    ys0, xs0 = np.nonzero(rim0 & (t < 0.25))
    i0 = int(np.argmax((X[ys0, xs0] - cx) * np.sin(b0) - (Y[ys0, xs0] - cy) * np.cos(b0)))
    gx0, gy0 = X[ys0[i0], xs0[i0]], Y[ys0[i0], xs0[i0]]
    dg = np.hypot(X - gx0, Y - gy0)
    L = float(dg[rim0].max()) if rim0.any() else 1.0
    # the crest is tied to the standing rim: as high as the headland it joins, falling and growing ragged towards the breach
    attach = land & (ndi.distance_transform_edt(~rim0) * dx < 250) & (dg > 0.6 * L)
    H = float(np.percentile(h[attach], 75)) if attach.any() else c["rim_top_m"]
    H = min(max(H, 10.0), c["rim_top_m"] * 2)
    crest = H * (c["breach_low"] + (1 - c["breach_low"]) * smoothstep(dg / (0.7 * L)))
    # saddles and knobs along the rim (Hanauma's and Molokini's crests rise and fall by half their height)
    crest = crest * np.clip(1 + c["crest_vary"] * fbm(X, Y, 600.0, 120.0, 2.0, 80), 0.35, 1.5)
    # a tuff ring: a long gentle outer apron (t near 0, the open sea) and a steep inner wall (t near 1, the basin)
    tc = np.clip(t, 0, 1)
    pk = c["crest_at"]
    ridge = crest * np.where(tc < pk, smoothstep(tc / pk) ** 1.4, smoothstep((1 - tc) / (1 - pk))) * wobble
    stats_rim = dict(crest_headland_m=round(H, 1), rim_length_m=round(L))
    rim = bay & (t < 1)
    if not gap_only:
        h = np.where(rim, np.maximum(h, ridge - 2.0), h)
    # the outer apron runs on under the sea as a talus of tuff and blocks
    dbay = ndi.distance_transform_edt(~rim) * dx
    apron = open_sea & (dbay < c["apron_m"]) & ndi.binary_dilation(rim, iterations=int(c["apron_m"] / dx))
    if not gap_only:
        h = np.where(apron, np.maximum(h, -2.0 - dbay * np.tan(np.radians(25))), h)
    # the gorge: from the mouth point nearest the chosen bearing, straight out through the rim
    b = np.radians(c["mouth_bearing_deg"])
    mouth = rim & (t < 0.25)
    ys, xs = np.nonzero(mouth)
    score = (X[ys, xs] - cx) * np.sin(b) - (Y[ys, xs] - cy) * np.cos(b)
    i = int(np.argmax(score))
    gx, gy = X[ys[i], xs[i]], Y[ys[i], xs[i]]
    along = (X - gx) * np.sin(b) - (Y - gy) * np.cos(b)
    across = (X - gx) * np.cos(b) + (Y - gy) * np.sin(b)
    # a narrow rocky gap of uneven width, winding; a sill where it crosses the crest line, deeper inside and out
    half = c["neck_width_m"] / 2 * (1 + c["neck_width_vary"] * np.clip(gradient_noise(along, np.full_like(along, 5.0), 150.0, 81) / 0.3, -1, 1))
    across = across - c["neck_wander_m"] * gradient_noise(along, np.zeros_like(along), 400.0, 78)   # a gorge winds
    gorge = (np.abs(across) < half + 3 * dx) & (along > -2.0 * W) & (along < 1.0 * W) & (dopen < W + 80)
    a_sill = float(np.median(along[rim & (np.abs(t - c["crest_at"]) < 0.1) & (np.abs(across) < half)])) if (rim & (np.abs(t - c["crest_at"]) < 0.1) & (np.abs(across) < half)).any() else 0.0
    depth_along = c["sill_depth_m"] + (c["neck_depth_m"] - c["sill_depth_m"]) * smoothstep(np.abs(along - a_sill) / (0.6 * W))
    floor = -depth_along * smoothstep((half + 3 * dx - np.abs(across)) / (3 * dx))
    # fallen blocks from the gap's walls lie on its floor (never shallower than blocks_top_m)
    blocks = gorge & (np.abs(across) < half) & (gradient_noise(X, Y, 40.0, 82) > 0.18)
    floor = np.where(blocks, np.minimum(floor + c["block_m"], -c["blocks_top_m"]), floor)
    h = np.where(gorge & (h > floor), floor, h)
    # soften the edges of the change (no stair steps where the new rim meets the old floor)
    zone = ndi.binary_dilation(rim | gorge | apron, iterations=4)
    delta = ndi.gaussian_filter(np.where(zone, h - h_in, 0.0), 1.0)
    h = np.where(zone, h_in + delta, h)
    basin = bay & ~rim & (not gap_only)
    h = np.where(basin, np.minimum(h, -c["basin_depth_m"] * smoothstep(ndi.distance_transform_edt(basin) * dx / c["basin_slope_m"])), h)
    ocean = (sea & ~(h > 0)) | (gorge & (h < 0))
    stats = dict(**stats_rim, bay_km2=round(float(bay.sum() * dx * dx / 1e6), 2), basin_km2=round(float((basin & (h < 0)).sum() * dx * dx / 1e6), 2),
                 rim_raised_km2=round(float((rim & (h > 0)).sum() * dx * dx / 1e6), 2), gorge_at_km=(round(gx / 1000, 2), round(gy / 1000, 2)),
                 sill_depth_m=c["sill_depth_m"], crest_max_m=round(float(h[rim].max()), 1) if rim.any() else None,
                 crest_min_on_rim_m=round(float(np.percentile(h[rim & (np.abs(t - c["crest_at"]) < 0.1) & ~gorge], 5)), 1) if (rim & ~gorge).any() else None)
    return h, ocean, stats


def main(argv):
    path = Path(argv[0])
    c = yaml.safe_load(open(ROOT / "config" / "islands.yaml"))["bottle8"]
    if not c["enabled"] and "--force" not in argv:
        sys.exit("bottle8 is a proposal and switched off (config/islands.yaml bottle8.enabled); --force to draw it for pictures")
    d = dict(np.load(path))
    h, ocean, stats = build(d, c, gap_only="--gap-only" in argv)
    d["h"], d["ocean"] = h, ocean
    d["surf"] = np.where(ocean, np.maximum(h, 0), np.maximum(d["surf"], h))
    out = path.with_name(path.stem + "_bottle.npz")
    np.savez_compressed(out, **d)
    print(stats)
    print(out)


if __name__ == "__main__":
    main(sys.argv[1:])
