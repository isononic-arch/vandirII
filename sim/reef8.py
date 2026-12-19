"""Reefs, lagoons, passes, motu and shore materials on an 8 m island tile (PROPOSAL, iteration 8).

    python3 -m sim.reef8 out/region/L1_<name>.npz        ->  out/region/L1_<name>_reef8.npz (+ .json)

Runs after the regional pass (sim/region.py), on its saved tile, so it never touches the erosion kernel or the 64 m map.
The regional pass grows coral with the 64 m rule (sim/reef.py): flat banks at -1.6 m where the sea is warm and shallow.
That fixes WHERE the reef platforms are, and this step keeps them there. What it adds is the inside of a real reef, as
coral reefs are built (Darwin and Dana's sinking-island sequence; Guilcher 1988; Montaggioni 2005):

- the reef platform's outer edge is the reef front. Behind it lies the reef flat at low-tide level, with an algal crest
  awash at its seaward edge, wider to windward (where the swell feeds the reef) and with rubble thrown up on it;
- seaward, spurs and grooves at right angles to the front down to a fore-reef terrace, then the drop to deep water;
- behind the flat a sand apron runs down into the lagoon. The lagoon's depth follows the island's age: a young island
  has a shallow boat channel inside its fringing reef (Moorea's back-reef, 1 to 3 m, 5 to 10 m off the bays), a sinking
  one a barrier lagoon 20 to 40 m deep (Bora Bora, Raiatea), an atoll 30 to 50 m (Rangiroa, Fakarava). A lagoon is deep
  only where it is wide;
- along the island's own shore a narrow fringing flat, broken at stream mouths;
- patch reefs and pinnacles rise from the lagoon floor;
- passes cut the reef opposite river mouths (fresh water and silt kill coral: Moorea's Avaroa and Tareu face Cook's Bay
  and Opunohu Bay), and one opens in the lee of any reef left too long without one, where the water the swell pours over
  the windward reef drains out;
- motu (sand and rubble islets) on the windward flat keep the outline the regional pass gave them, reshaped low;
- shore materials: coral sand in the lee, boulders and rubble to windward, mangrove on sheltered mud near streams.

Settings: the `reef8` block of config/islands.yaml. Noise is keyed on world position, so tiles agree in their overlap.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[1]
SHORE = {"none": 0, "coral_sand_beach": 1, "boulder_shore": 2, "mangrove_mud": 3, "reef_crest": 4, "reef_flat": 5,
         "lagoon_sand": 6, "patch_reef": 7, "reef_front": 8, "pass": 9, "motu_sand": 10, "fore_reef_sand": 11,
         "shore_flat": 12, "blue_hole": 13, "seagrass": 14,
         "strand_forest": 15}


def load_cfg():
    return yaml.safe_load(open(ROOT / "config" / "islands.yaml"))["reef8"]


def unit(n):
    """Noise of unit spread mapped to 0..1 (clipped: the tails of the noise go past 1)."""
    return np.clip(0.5 + 0.5 * n, 0.0, 1.0)


def smoothstep(t):
    t = np.clip(t, 0.0, 1.0)
    return t * t * (3 - 2 * t)


def noise(X, Y, wl, salt, octaves=2):
    from studies.relief.common import gradient_noise, NOISE_STD
    out, amp, tot = np.zeros(X.shape), 1.0, 0.0
    for k in range(octaves):
        out += amp * gradient_noise(X, Y, wl / 2 ** k, salt + 101 * k)
        tot += amp * amp
        amp *= 0.5
    return out / (NOISE_STD * np.sqrt(tot))


def island_class(c, n_islands, lab, top, area_km2, X, Y, lime_share=None):
    """Age class per island: from config points (x, y km, class), else by shape and rock: a high island is young, a low
    limestone island sits on a shallow carbonate bank, another low island is a remnant in a barrier lagoon, the rest motu."""
    cls = {}
    if n_islands == 0:
        return cls
    idx = np.arange(1, n_islands + 1)
    cxs = ndi.mean(X, lab, idx) / 1000
    cys = ndi.mean(Y, lab, idx) / 1000
    pts = c.get("class_points", [])
    for i in idx:
        best, bd = None, 3.0
        for px, py, k in pts:
            d = np.hypot(px - cxs[i - 1], py - cys[i - 1])
            if d < bd:
                best, bd = k, d
        if best is None:
            t, a = top[i - 1], area_km2[i - 1]
            if t > 150 and not (lime_share is not None and lime_share[i - 1] > 0.5 and t < c["bank_island_max_m"]):
                best = "young"
            elif a > 0.5 and t > 20:
                best = "bank" if (lime_share is not None and lime_share[i - 1] > 0.5 and t < c["bank_island_max_m"]) else "barrier"
            else:
                best = "motu"
        cls[i] = best
    return cls


def l0_on_tile(d, l0_path=None, key="h"):
    """The finished 64 m ground (or another layer, KEY) read at the tile's 8 m cells (bilinear)."""
    import os
    L = np.load(l0_path or os.environ.get("VANDIR_L0", ROOT / "out" / "planet" / "L0_64.npz"))
    dx, DX = float(d["dx"]), float(L["dx"])
    ny, nx = d["h"].shape
    cols = (float(d["x0"]) + (np.arange(nx) + 0.5) * dx - float(L["x0"])) / DX - 0.5
    rows = (float(d["z0"]) + (np.arange(ny) + 0.5) * dx - float(L["z0"])) / DX - 0.5
    R, C = np.meshgrid(rows, cols, indexing="ij")
    return ndi.map_coordinates(L[key].astype(np.float32), [R, C], order=1, mode="nearest")


def open_sea_ponds(d, ocean64, c, log=print, h64=None):
    """A coastal pond the 8 m pass closed off where the finished 64 m map has open sea is opened: whether a sill closes
    must not depend on where a tile was cut (the seam test of 19 December: one pond was sea in one tile, a lake in the
    other). Its floor goes below the sea (at least sill_open_depth_m) and a channel is cut to the nearest open sea."""
    h, surf = d["h"].astype(np.float32), d["surf"].astype(np.float32)
    dx = float(d["dx"])
    ocean = d["ocean"].astype(bool)
    # 8 m ground standing over the 64 m map's open sea deeper than sea64_land_max_m goes back down to the 64 m floor, with
    # a soft edge (a low flat that one tile builds and another does not); the -1 to -2 m reef flats keep their 8 m coast
    if h64 is not None:
        w = smoothstep((-h64 - c["sea64_land_max_m"]) / 2.0) * (ocean64 > 0.5)
        low = (h > 0) & (w > 0)
        lowered = np.where(low, h - (h - np.minimum(h, h64)) * w, h)
        sank = low & (lowered <= 0)
        h = lowered.astype(np.float32)
        ocean = ocean | (sank & ndi.binary_dilation(ocean, iterations=1)) | (sank & (w > 0.99))
        ocean = ndi.binary_propagation(ocean & ~(h > 0), mask=~(h > 0)) | ocean
        surf = np.where(ocean, 0.0, np.where(low, h, np.maximum(surf, h)))
        d["h"], d["ocean"], d["surf"] = h, ocean, surf
        km2_land = float(sank.sum()) * dx * dx / 1e6
        log(f"8 m land over the 64 m map's open sea returned to sea: {km2_land:.2f} km2")
    lake = (surf > h + 0.1) & ~ocean
    lab, n = ndi.label(lake)
    if not n:
        return 0.0
    share = ndi.mean((ocean64 > 0.5).astype(np.float32), lab, np.arange(1, n + 1))
    level = ndi.maximum(surf, lab, np.arange(1, n + 1))
    pick = (share > c["sill_open_share"]) & (level < c["sill_open_level_m"])
    opened = np.concatenate([[False], pick])[lab]
    if not opened.any():
        return 0.0
    depth = c["sill_open_depth_m"]
    h = np.where(opened, np.minimum(h, -depth * (0.5 + 0.5 * smoothstep(ndi.distance_transform_edt(opened) * dx / 60.0))), h)
    # the channel: from each opened pond straight to the nearest open-sea cell, a cut at -depth, channel_m wide
    _, (oy, ox) = ndi.distance_transform_edt(~ocean, return_indices=True)
    for i in np.nonzero(pick)[0] + 1:
        r, cc = np.nonzero(lab == i)
        dd = (oy[r, cc] - r) ** 2 + (ox[r, cc] - cc) ** 2
        k = int(np.argmin(dd))
        n_ = int(max(abs(oy[r[k], cc[k]] - r[k]), abs(ox[r[k], cc[k]] - cc[k]))) + 1
        pr = np.linspace(r[k], oy[r[k], cc[k]], n_).round().astype(int)
        pc = np.linspace(cc[k], ox[r[k], cc[k]], n_).round().astype(int)
        line = np.zeros(h.shape, bool)
        line[pr, pc] = True
        near = ndi.distance_transform_edt(~line) * dx < c["sill_channel_m"] / 2
        h = np.where(near, np.minimum(h, -depth), h)
        opened |= near
    d["h"] = h
    d["ocean"] = ocean | opened
    d["surf"] = np.where(opened, 0.0, surf)
    km2 = float(opened.sum()) * dx * dx / 1e6
    log(f"ponds opened to the sea as on the 64 m map: {int(pick.sum())} ({km2:.2f} km2)")
    return km2


def build(d, c=None, log=print, h64=None):
    c = c or load_cfg()
    t0 = time.time()
    h0 = d["h"].astype(np.float32)
    dx = float(d["dx"])
    # the sea: the regional pass's ocean plus water below sea level it left out (shallows cut off behind 64 m reef flats);
    # lakes keep a surface above their floor and stay land here
    sea = d["ocean"].astype(bool) | ((d["h"] < 0) & (d["surf"] <= 0.05))
    land = ~sea
    ny, nx = h0.shape
    X, Y = np.meshgrid(np.float32(d["x0"]) + (np.arange(nx, dtype=np.float32) + 0.5) * np.float32(dx),
                       np.float32(d["z0"]) + (np.arange(ny, dtype=np.float32) + 0.5) * np.float32(dx))
    names = list(yaml.safe_load(open(ROOT / "config" / "planet.yaml"))["rock"]["units"].keys())
    reef_id = names.index("reef")
    units = d["units"].copy()
    built = (units == reef_id) & sea
    q = d["q"].astype(np.float64) / 3.15e7                       # m3/s

    # ------------------------------------------------------------- the platforms the regional pass made
    shallow = sea & (h0 > -c["platform_depth_m"])
    lab, n = ndi.label(shallow | built)
    keep = np.zeros(n + 1, bool)
    if n:
        has_reef = ndi.maximum(built, lab, np.arange(1, n + 1)) > 0
        size = ndi.sum(np.ones_like(h0), lab, np.arange(1, n + 1)) * dx * dx / 1e6
        keep[1:] = has_reef & (size >= c["platform_min_km2"])
    P = keep[lab]
    # a lagoon is the water the reef ring and the island close round, gaps included: close the ring at the scale of its
    # passes (on a 32 m grid for speed), then fill what it encloses
    f4 = 4
    ny4, nx4 = -(-ny // f4), -(-nx // f4)
    pad = np.zeros((ny4 * f4, nx4 * f4), bool)
    pad[:ny, :nx] = P | land
    coarse = pad.reshape(ny4, f4, nx4, f4).any(axis=(1, 3))
    def close_at(metres):
        rad = max(1, int(metres / (dx * f4)))
        yy, xx = np.mgrid[-rad:rad + 1, -rad:rad + 1]
        cl = ndi.binary_closing(np.pad(coarse, rad), xx * xx + yy * yy <= rad * rad)[rad:-rad, rad:-rad]
        return np.repeat(np.repeat(ndi.binary_fill_holes(cl), f4, 0), f4, 1)[:ny, :nx]

    closed = close_at(c["lagoon_close_m"])
    # an atoll (no high island within reach) is a ring whatever the 64 m map left of its lee rim: close it wider
    lab_l, nl = ndi.label(land)
    if nl:                                                       # an island of any size or height ends an atoll's claim
        big_l = (ndi.sum(np.ones_like(h0), lab_l, np.arange(1, nl + 1)) * dx * dx / 1e6 > c["atoll_island_max_km2"]) | \
                (ndi.maximum(h0, lab_l, np.arange(1, nl + 1)) > c["high_island_m"])
        high_land = np.concatenate([[False], big_l])[lab_l]
    else:
        high_land = np.zeros(h0.shape, bool)
    far_high = ndi.distance_transform_edt(~high_land) * dx > c["atoll_far_km"] * 1000 if high_land.any() else np.ones(h0.shape, bool)
    # the 8 m pass digs atoll lagoons far below the 64 m map's (to 300 to 490 m at the ice-age low stand), so a lagoon is
    # told from the deep channel between two atolls by the 64 m depth
    atoll_closed = close_at(c["atoll_close_m"])
    deep_ref = h64 if h64 is not None else h0
    atoll_closed &= deep_ref > -c["atoll_lagoon_max_m"]
    lab_a, na = ndi.label(atoll_closed)
    if na:                                                       # a whole ring is an atoll or not: no arcs at a distance limit
        far_share = ndi.mean(far_high.astype(np.float32), lab_a, np.arange(1, na + 1))
        atoll_closed = np.concatenate([[False], far_share > 0.9])[lab_a]
    P = (ndi.binary_fill_holes(P | land) | (closed & (h0 > -c["lagoon_max_m"])) | atoll_closed) & sea
    P = ndi.binary_opening(P, np.ones((3, 3))) | (P & ndi.binary_dilation(land, np.ones((3, 3))))
    # a reef front runs in long smooth arcs between its passes; raggedness lives only at spur-and-groove scale. Smooth the
    # outline (this also takes out the 32 m steps of the closing grid), then wobble it by a few metres at 30 to 60 m
    Pl = (P | land).astype(np.float32)
    sm = ndi.gaussian_filter(Pl, c["front_smooth_m"] / dx)
    P = (sm + c["front_rag"] * noise(X, Y, 50.0, 31) > 0.5) & sea | (P & ndi.binary_dilation(land, iterations=3))
    P = ndi.binary_opening(P, np.ones((3, 3))) | (P & ndi.binary_dilation(land, np.ones((3, 3))))
    P = ndi.binary_fill_holes(P | land) & sea                    # no pockets of open sea inside a reef
    opensea = sea & ~P
    e, (oy, ox) = ndi.distance_transform_edt(~opensea, return_indices=True)
    e = e * dx                                                   # distance in from the reef front
    s, (iy, ix) = ndi.distance_transform_edt(sea, return_indices=True)
    s = s * dx                                                   # distance out from the island's shore
    width = e + s                                                # reef front to shore, locally
    # which way the reef faces: the outward normal against the wind's origin
    es = ndi.gaussian_filter(np.minimum(e, 1500.0), 250 / dx)
    gy, gx = np.gradient(es)
    gn = np.maximum(np.hypot(gx, gy), 1e-9)
    nxv, nyv = -gx / gn, -gy / gn                                # outward (toward the open sea), x east, y south
    az = np.deg2rad(c["wind_from_deg"])
    wind = nxv * np.sin(az) - nyv * np.cos(az)                   # +1 faces the wind
    wind = ndi.gaussian_filter(wind, 300 / dx)
    wwd = smoothstep((wind + 0.3) / 0.9)                         # 0 lee .. 1 windward

    # low flats the regional pass left out on a platform (the 64 m reef flat at -1.6 m roughened at 8 m) go back under the
    # lagoon, unless they lie on the reef rim (motu) or against the island's slopes (a coastal flat of fans and beach ridges)
    # Only land the 64 m map holds as sea is drowned: every island of the 64 m map keeps its land.
    land_before = land.copy()
    drown = np.zeros(h0.shape, bool)
    if h64 is not None:
        # land the 64 m map holds as reef flat or lagoon (sea, more than a cell from its shore): the 8 m pass's fine relief
        # left over from the ground before the coral grew, standing as hills on the flat (studies/islands/README.md)
        far64 = ndi.distance_transform_edt(h64 < 0) * dx > c["sea64_margin_m"]
        land64 = ndi.binary_dilation(h64 >= 0, iterations=2)
        drown |= land & far64 & ~land64 & (h64 > -c["platform_depth_m"]) & ndi.binary_dilation(P, iterations=int(200 / dx))
        lab_l8, nl8 = ndi.label(land)                            # an 8 m island holding any land of the 64 m map stays whole
        if nl8:
            real = np.concatenate([[False], ndi.maximum(land64 & land, lab_l8, np.arange(1, nl8 + 1)) > 0])[lab_l8]
            drown &= ~real
        if c.get("drown_attached_flats", False):
            # optional: the 8 m pass's ground standing just above the 64 m map's reef flats, far out from the 64 m coast,
            # goes back to reef flat even where it joins a real island
            far_flat = ndi.distance_transform_edt(~(h64 >= 0)) * dx > c["attached_flat_m"]
            drown |= land & far_flat & (h64 > -c["platform_depth_m"]) & (h64 < -0.5) & (h0 < c["attached_flat_top_m"])
    h0 = np.where(drown, np.minimum(-1.5, h64 if h64 is not None else -1.5), h0)
    sea = sea | drown
    land = ~sea
    P = P | drown
    s, (iy, ix) = ndi.distance_transform_edt(sea, return_indices=True)
    s = s * dx
    width = e + s
    drowned_km2 = float(drown.sum() * dx * dx / 1e6)

    # islands and their age class
    ilab, ni = ndi.label(land)
    itop = ndi.maximum(h0, ilab, np.arange(1, ni + 1)) if ni else np.zeros(0)
    iarea = ndi.sum(np.ones_like(h0), ilab, np.arange(1, ni + 1)) * dx * dx / 1e6 if ni else np.zeros(0)
    lime = np.isin(units, [names.index("limestone"), names.index("chalk"), reef_id]).astype(np.float32)
    lime_share = ndi.mean(lime, ilab, np.arange(1, ni + 1)) if ni else np.zeros(0)
    cls = island_class(c, ni, ilab, itop, iarea, X, Y, lime_share)
    big = {i for i in cls if cls[i] != "motu"}
    # each platform cell's island: the nearest non-motu island (motu sit on the reef, they do not set the lagoon)
    bigland = np.isin(ilab, list(big)) if big else np.zeros(h0.shape, bool)
    sb, (by, bx) = ndi.distance_transform_edt(~bigland, return_indices=True)
    sb = sb * dx
    owner = ilab[by, bx] if big else np.zeros(h0.shape, int)
    depth_of = dict(c["lagoon_depth_m"])
    lag_d = np.vectorize(lambda k: depth_of.get(cls.get(int(k), "atoll"), depth_of["atoll"]))(owner) if big else np.full(h0.shape, depth_of["atoll"])
    atoll_zone = ndi.binary_dilation(atoll_closed, iterations=int(300 / dx))    # an atoll's lagoon and rim, ring by ring
    lag_d = np.where(atoll_zone, depth_of["atoll"], lag_d).astype(np.float32)
    lag_d = ndi.gaussian_filter(lag_d, c["class_blend_m"] / dx)      # no straight seams where two islands' lagoons meet
    width_b = e + sb                                             # reef front to the island the lagoon belongs to

    h = h0.copy()
    code = np.zeros(h0.shape, np.uint8)
    jit = noise(X, Y, 600.0, 11)
    wf = (c["flat_width_m"][0] + (c["flat_width_m"][1] - c["flat_width_m"][0]) * wwd) * (1 + c["flat_width_jitter"] * np.clip(jit, -1.5, 1.5))
    wf = wf * np.where(atoll_zone, c["atoll_flat_factor"], 1.0)   # atoll rims are wider reef flats
    wf = np.minimum(wf, 0.5 * width_b + 20)
    # lagoon floor: smooth sand that shoals to the rim on long aprons built in from the windward reef (lobed), deepening to its
    # deepest along the island's side, with sand waves; lagoon_depth_m is the deepest, so the mean is about 0.5 to 0.7 of it
    sf = c["shore_flat_m"][0] + (c["shore_flat_m"][1] - c["shore_flat_m"][0]) * smoothstep(unit(noise(X, Y, 500.0, 13)))
    Lr = c["apron_m"] * (0.5 + 1.5 * wwd) * (1 + 0.35 * np.clip(noise(X, Y, 350.0, 24), -1.5, 1.5))
    Lr = ndi.gaussian_filter(Lr, c["floor_smooth_m"] / dx)          # (unsmoothed it turned by 3 times in 100 m: a straight step)
    # distances smoothed first: a distance field's ridge lines are straight, and would print as straight-edged wedges
    e_s = ndi.gaussian_filter(np.minimum(e, 3000.0), c["floor_smooth_m"] / dx)
    s_s = ndi.gaussian_filter(np.minimum(s, 3000.0), c["floor_smooth_m"] / dx)
    shoal = (1 - np.exp(-np.maximum(e_s - wf, 0) / Lr)) * (1 - np.exp(-np.maximum(s_s - sf, 0) / c["shore_slope_m"]))
    roll = c["lagoon_roll_m"] * noise(X, Y, 240.0, 12) * np.clip(lag_d / 20.0, 0.15, 1.0) * shoal
    lag = c["flat_m"] - (lag_d - abs(c["flat_m"])) * shoal + roll
    # never deeper than the 64 m map's own sea floor there: the design's shallow banks and back-reefs stay shallow; only its
    # unrealistically deep lagoons (100 to 250 m) are brought up
    if h64 is not None:
        lag = np.maximum(lag, np.minimum(c["flat_m"], c["design_depth_share"] * ndi.gaussian_filter(h64, c["design_smooth_m"] / dx) - 2.0))
    # drowned valleys: where the regional pass's floor is deeper but plausible, near a high island, it is kept (bays)
    # (weighted, not switched: a hard depth threshold printed a straight 7 m step across the ring's tile 6 lagoon)
    wbay = smoothstep((lag_d - depth_of["bank"]) / 6.0) * smoothstep(1 - sb / c["bay_reach_m"]) \
        * smoothstep((lag - h0) / 2.0) * (1 - smoothstep((-h0 - 1.3 * lag_d) / 10.0 + 0.5))
    lag = lag + (np.minimum(lag, 0.5 * (lag + h0)) - lag) * wbay
    # a carbonate bank keeps the regional pass's own floor where it is plausible (its channels, hollows and keys' shoals)
    # weighted, not switched: the bank share fades out where the blended class depth leaves the bank's (towards another
    # island's lagoon) and where the floor runs deeper than bank_keep_m, so no hard edge is left (the ring's deep tongue)
    wk = (1 - smoothstep((lag_d - depth_of["bank"]) / c["bank_blend_depth_m"])) \
        * (1 - smoothstep((-h0 - c["bank_keep_m"]) / c["bank_keep_band_m"] + 0.5)) * smoothstep(-h0 / 1.0)
    lag = lag + (ndi.gaussian_filter(h0, 40 / dx) - lag) * wk           # its own floor, with the 8 m pass's grain smoothed
    mouth = ndi.binary_dilation(land & (q > 0.5 * c["pass_river_m3_s"]), iterations=int(120 / dx))
    sf = np.where(mouth, 0.0, sf)
    z = np.minimum(lag, c["flat_m"])
    inP = P.copy()
    h[inP] = z[inP]
    code[inP] = SHORE["lagoon_sand"]
    flat = inP & (e < wf)
    # small hollows left inside a wide flat are moats and pools a metre or two deep, not lagoon
    lab_p, n_p = ndi.label(inP & ~flat & (s >= sf))
    if n_p:
        a_p = ndi.sum(np.ones_like(h0), lab_p, np.arange(1, n_p + 1)) * dx * dx
        pool = np.concatenate([[False], a_p < c["pool_max_m2"]])[lab_p]
        h[pool] = c["flat_m"] - 1.0 - 0.8 * smoothstep(unit(noise(X, Y, 90.0, 35)))[pool]
        flat |= pool
    code[flat] = SHORE["reef_flat"]
    code[inP & (s < sf) & (s > 0) & (e >= wf)] = SHORE["shore_flat"]
    crest = inP & (e < 24)
    h[crest] = c["crest_m"]
    code[crest] = SHORE["reef_crest"]
    # to leeward the flat is broken by shallow channels (hoa) where water from the lagoon drains out over the reef
    hoa_n = noise(X, Y, c["hoa_spacing_m"], 23)
    hoa = flat & (wwd < c["hoa_lee"]) & (np.abs(hoa_n) < c["hoa_width"] * (1 - wwd / max(c["hoa_lee"], 1e-3)))
    h[hoa] = np.minimum(h[hoa], c["flat_m"] - c["hoa_depth_m"])
    code[hoa] = SHORE["lagoon_sand"]
    flat &= ~hoa
    rub = flat & (e > 30) & (e < 0.7 * wf) & (noise(X, Y, 120.0, 14) > 2.2 - 4 * c["emergent_share"]) & (wwd > 0.5)
    h[rub] = 0.2
    # patch reefs and pinnacles in the lagoon
    pn = noise(X, Y, c["patch_size_m"] * 2.2, 15)
    thr = np.percentile(pn[inP & (code == SHORE["lagoon_sand"])], 100 * (1 - c["patch_share"])) if (inP & (code == SHORE["lagoon_sand"])).any() else 9
    # patch reefs come in fields: on old ridges of the drowned floor, near the passes' flood deltas, in a few clumps
    ridge_ = np.clip((h0 - ndi.gaussian_filter(h0, 300 / dx)) / 8.0, -1, 1)
    clump = (noise(X, Y, 1600.0, 21) > c["patch_field_gate"]).astype(np.float32) + 0.6 * ridge_
    pn = pn + 2.0 * clump
    lagoon_cells = inP & (code == SHORE["lagoon_sand"])
    thr = np.percentile(pn[lagoon_cells], 100 * (1 - c["patch_share"])) if lagoon_cells.any() else 9
    patch = lagoon_cells & (pn > thr) & (h < -3)
    ptop = c["patch_top_m"][0] + (c["patch_top_m"][1] - c["patch_top_m"][0]) * unit(noise(X, Y, 300.0, 16))
    rise = smoothstep((pn - thr) / 0.5)
    h[patch] = np.maximum(h[patch], h[patch] + (ptop[patch] - h[patch]) * rise[patch])
    code[patch & (rise > 0.3)] = SHORE["patch_reef"]

    # blue holes: steep-walled round shafts, a rim of reef round the lip
    for bx_, by_, diam, depth in c.get("blue_holes", []):
        # an irregular collapse shaft: a ragged lip, walls near 70 degrees, a bowl-shaped floor of fallen blocks and silt
        R = diam / 2 * (1 + 0.18 * noise(X, Y, diam * 0.6, 51))
        rr_ = np.hypot(X - bx_ * 1000, Y - by_ * 1000) / R
        shaft = rr_ < 1.0
        if shaft.any():
            wall = smoothstep((1.0 - rr_) / 0.14)
            prof = -depth * (0.82 + 0.18 * (1 - rr_ ** 2)) * wall + c["flat_m"] * (1 - wall)
            h[shaft] = np.minimum(h[shaft], prof[shaft])
            code[shaft] = SHORE["blue_hole"]
            lip = (rr_ >= 1.0) & (rr_ < 1.3) & (noise(X, Y, 60.0, 52) > -0.3)
            h[lip] = np.maximum(h[lip], c["flat_m"] - 0.5)
            code[lip] = SHORE["reef_flat"]

    # ------------------------------------------------------------- passes
    passes = []
    mouths_lab, nm = ndi.label(bigland & high_land & ndi.binary_dilation(P, np.ones((3, 3))) & (q > c["pass_river_m3_s"]))   # streams of high islands only
    cand = []
    for k, sl in enumerate(ndi.find_objects(mouths_lab), start=1):
        m = mouths_lab[sl] == k
        qq = np.where(m, q[sl], -1)
        r0, c0 = np.unravel_index(np.argmax(qq), qq.shape)
        cand.append((float(qq.max()), r0 + sl[0].start, c0 + sl[1].start))
    for qq, r0, c0 in sorted(cand, reverse=True):              # the biggest streams first; one pass per stretch of reef
        if all(np.hypot(r0 - p[0], c0 - p[1]) * dx >= c["pass_min_spacing_km"] * 1000 for p in passes):
            passes.append((r0, c0, qq, "river"))
    passmask = np.zeros(h0.shape, bool)
    pass_list = []

    def cut_channel(pr, pc, w, target_fn):
        """Lower the ground along a path of cells to a channel w metres wide, inside the platform; a local window only."""
        pad = int(w / dx) + 4
        r0, r1 = max(pr.min() - pad, 0), min(pr.max() + pad + 1, ny)
        c0, c1 = max(pc.min() - pad, 0), min(pc.max() + pad + 1, nx)
        sl = (slice(r0, r1), slice(c0, c1))
        pm = np.zeros((r1 - r0, c1 - c0), bool)
        pm[pr - r0, pc - c0] = True
        dist = ndi.distance_transform_edt(~pm) * dx
        cut = smoothstep(1 - dist / (w / 2)) * inP[sl]
        target = target_fn(sl)
        hs = h[sl]
        sel = cut > 0.05
        hs[sel] = np.minimum(hs[sel], (hs * (1 - cut) + target * cut)[sel])
        cs = code[sl]
        cs[sel & ((cut > 0.4) | (hs < c["flat_m"] - 2.0))] = SHORE["pass"]   # anything the channel took below the flat is pass
        passmask[sl] |= sel

    def carve(r, cc, qq):
        """Walk from a mouth down the distance to the reef front, then cut a channel."""
        # a straight channel from the mouth to the nearest point of the open sea beyond the reef
        tr, tc = int(oy[r, cc]), int(ox[r, cc])
        n_ = int(max(abs(tr - r), abs(tc - cc))) + 1
        path = list(zip(np.linspace(r, tr, n_).round().astype(int), np.linspace(cc, tc, n_).round().astype(int)))
        if len(path) < 3:
            return 0.0
        pr, pc = np.array(path).T
        t = smoothstep((np.log10(max(qq, 1e-3)) + 1) / 2.0)       # 0.1 .. 10 m3/s
        w = c["pass_width_m"][0] + (c["pass_width_m"][1] - c["pass_width_m"][0]) * t
        dp = c["pass_depth_m"][0] + (c["pass_depth_m"][1] - c["pass_depth_m"][0]) * t
        cut_channel(pr, pc, w, lambda sl: -dp * smoothstep(0.3 + 0.7 * (1 - e[sl] / np.maximum(width_b[sl], 1))))
        k = int(np.argmin(np.abs(e[pr, pc] - 0.5 * wf[pr, pc])))       # where the channel crosses the reef flat
        pass_list.append(dict(kind="river", x_km=round(float(X[pr[k], pc[k]]) / 1000, 2), y_km=round(float(Y[pr[k], pc[k]]) / 1000, 2),
                              width_m=round(w), depth_m=round(float(-h[pr[k], pc[k]]), 1)))
        return float(len(path) * dx)

    for r, cc, qq, why in passes:
        L = carve(r, cc, qq)
        log(f"river pass at {X[r, cc] / 1000:.2f}, {Y[r, cc] / 1000:.2f} km, {qq:.2f} m3/s, path {L:.0f} m")
    # a long reef with no pass gets one in its most sheltered stretch
    gap_m = c["pass_max_gap_km"] * 1000
    reefband = inP & (e < np.maximum(wf, 60)) & ~passmask
    from skimage.morphology import skeletonize
    sk = reefband & (e <= 1.5 * dx) & ~ndi.binary_dilation(land, iterations=2)   # the reef front's own line: one ring per reef
    added = 0
    behind = ndi.binary_dilation((code == SHORE["lagoon_sand"]) & (h < -4), iterations=int(700 / dx))  # a pass drains a lagoon
    log(f"lee candidates: front line {int(sk.sum())}, behind a lagoon {int((sk & behind).sum())}, sheltered {int((sk & behind & (wwd < 0.45)).sum())}")
    cand = sk & behind & (wwd < 0.45) & ~ndi.binary_dilation(passmask, iterations=int(300 / dx))
    rr_, cc_ = np.nonzero(cand)
    order = np.argsort(wwd[rr_, cc_] + 0.15 * noise(X, Y, 900.0, 17)[rr_, cc_])   # the most sheltered first
    taken = [(p_[0], p_[1]) for p_ in passes]
    gap_cells = 0.7 * gap_m / dx
    sel_pts = []
    for k in order:
        r, cc = int(rr_[k]), int(cc_[k])
        if all(np.hypot(r - a_, cc - b_) >= gap_cells for a_, b_ in taken):
            taken.append((r, cc))
            sel_pts.append((r, cc))
    for r, cc in sel_pts:
        # cut straight across the reef band at that point, toward the open sea and back toward the lagoon
        pts = [(r, cc)]
        for sgn in (-1, 1):                                       # down the distance to the front, then up it into the lagoon
            a_, b_ = r, cc
            stop_in = wf[r, cc] + 60
            for _ in range(400):
                nb = [(a_ + i, b_ + j) for i in (-1, 0, 1) for j in (-1, 0, 1) if (i or j) and 0 <= a_ + i < ny and 0 <= b_ + j < nx]
                v = [sgn * e[p_] for p_ in nb]
                k = int(np.argmax(v))
                if v[k] <= sgn * e[a_, b_]:
                    break
                a_, b_ = nb[k]
                pts.append((a_, b_))
                if (sgn < 0 and opensea[a_, b_]) or (sgn > 0 and (e[a_, b_] > stop_in or land[a_, b_])):
                    break
        pr, pc = np.array(pts).T
        dpl = -c["lee_pass_depth_m"]
        cut_channel(pr, pc, c["lee_pass_width_m"], lambda sl: np.full(h[sl].shape, dpl))
        log(f"lee pass at {X[r, cc] / 1000:.2f}, {Y[r, cc] / 1000:.2f} km")
        pass_list.append(dict(kind="lee", x_km=round(float(X[r, cc]) / 1000, 2), y_km=round(float(Y[r, cc]) / 1000, 2),
                              width_m=round(c["lee_pass_width_m"]), depth_m=round(float(-h[r, cc]), 1)))
        passmask[max(r - 8, 0): r + 9, max(cc - 8, 0): cc + 9] |= reefband[max(r - 8, 0): r + 9, max(cc - 8, 0): cc + 9]
        passes.append((r, cc, 0.0, "lee"))
        added += 1

    # ------------------------------------------------------------- the reef front
    f = ndi.distance_transform_edt(~P) * dx                       # distance out from the platform
    front = opensea & (f < 3000)
    tw = c["terrace_width_m"][0] + (c["terrace_width_m"][1] - c["terrace_width_m"][0]) * wwd
    tw = tw * smoothstep((h0 - c["terrace_m"] + c["terrace_floor_m"]) / 40.0)   # no terrace where the flank is already deep: a wall
    sz = c["spur_zone_m"]
    prof = np.where(f < sz, c["crest_m"] + (c["terrace_m"] - c["crest_m"]) * smoothstep(f / sz) ** 0.8,
                    np.where(f < sz + tw, c["terrace_m"], c["terrace_m"] - (f - sz - tw) * np.tan(np.deg2rad(c["front_deg"]))))
    # spurs and grooves at right angles to the front
    tx, ty = -nyv, nxv
    phase = (X * tx + Y * ty) / c["groove_spacing_m"] + 0.6 * noise(X, Y, 200.0, 18)
    groove = c["groove_depth_m"] * (0.5 + 0.5 * np.cos(2 * np.pi * phase)) * smoothstep(1 - np.abs(f - sz * 0.45) / (sz * 0.6))
    zf = prof - groove
    nopass = ~ndi.binary_dilation(passmask, iterations=int(40 / dx))
    # the reef and its talus build out over a gentler flank, never cut a steeper one; the build thins away from the reef
    build = np.maximum(zf - h0, 0) * smoothstep(1 - (f - sz - tw) / c["talus_m"])
    h = np.where(front & nopass, h0 + build, h)
    rim = inP & (e < 40) & nopass
    h = np.where(rim, np.minimum(h, c["crest_m"] - groove * smoothstep(1 - e / 40)), h)
    code[front & (f < sz + tw) & nopass] = SHORE["reef_front"]
    code[front & (f >= sz + tw) & (code == 0)] = SHORE["fore_reef_sand"]

    # ------------------------------------------------------------- motu and shores
    motu = np.zeros(h0.shape, bool)
    for i, k in cls.items():
        if (k == "motu" or iarea[i - 1] < 0.8) and itop[i - 1] < c["motu_reshape_max_m"]:   # only islets already low
            m = ilab == i
            motu |= m
    # new motu on the windward reef flat of barrier reefs and atolls: storms pile rubble and sand on the inner flat, in
    # islets drawn out along the reef and parted by shallow channels (hoa) (Tuamotu, Bora Bora's eastern motu)
    barrier_like = (lag_d >= depth_of["barrier"]) | atoll_zone
    zone = inP & barrier_like & (wwd > c["motu_windward"]) & (wf > 150) & ~ndi.binary_dilation(passmask, iterations=int(150 / dx))
    # motu hug the outer side of the flat (storms throw the rubble and sand just behind the crest), as long thin strips that
    # taper at their ends and are broken by hoa (Maupihaa, Tetiaroa, Fakarava's windward rim)
    line = zone & (np.abs(e - c["motu_line"] * wf) < 0.75 * dx)
    mn = noise(X, Y, c["motu_length_m"], 33) + 0.45 * noise(X, Y, c["motu_length_m"] / 3, 36)   # long islets, more breaks
    seg = line & (mn > c["motu_gate"])
    dseg, (qy, qx) = ndi.distance_transform_edt(~seg, return_indices=True)
    dseg = dseg * dx
    taper = smoothstep((mn[qy, qx] - c["motu_gate"]) / 0.45)        # thinner towards a strip's ends
    half = np.minimum((0.10 + 0.10 * unit(noise(X, Y, 250.0, 34))) * wf, c["motu_half_width_m"]) * (0.35 + 0.65 * taper)
    new_motu = zone & (dseg < half) & (e > 30) & (e < 0.9 * wf)
    log(f"motu: windward flat {int(zone.sum())}, outer line {int(line.sum())}, kept {int(seg.sum())}, islets {int(new_motu.sum())}")
    new_motu = ndi.binary_opening(new_motu, np.ones((3, 3)))
    motu |= new_motu
    land = land | new_motu
    if motu.any():
        dm = ndi.distance_transform_edt(motu) * dx
        tm = c["motu_top_m"][0] + (c["motu_top_m"][1] - c["motu_top_m"][0]) * unit(noise(X, Y, 400.0, 19))
        ridge = 1 + 0.5 * wwd                                       # storm ridge of rubble to windward
        h[motu] = np.maximum(c["motu_min_m"], (tm * ridge * smoothstep(dm / 70.0))[motu])   # above high water
        code[motu] = SHORE["motu_sand"]
        code[motu & (dm > c["beach_width_m"])] = SHORE["strand_forest"]    # inside the beach: strand scrub and forest on coral sand
    shore = land & ~motu & (ndi.distance_transform_edt(land) * dx <= c["beach_width_m"])
    # exposure of the shore: open swell to windward, cut by the reef in front of it
    # the swell breaks on the reef front; what reaches the shore falls off with the width of reef and lagoon in front of it
    d_open = ndi.distance_transform_edt(~(sea & ~P)) * dx
    facing = 0.25 + 0.75 * ndi.gaussian_filter(wwd, 200 / dx)
    expo = facing * np.exp(-d_open / c["shelter_m"])
    gyh, gxh = np.gradient(h0, dx)
    slope = np.hypot(gxh, gyh)
    stream = ndi.binary_dilation(q > 0.05, iterations=int(300 / dx))
    # mangrove: sheltered, warm, low and flat; on mud brought by a stream, or on the wide tidal flats of a low limestone
    # shore with no stream at all (Andros' west side, the Florida Keys)
    lowflat = ndi.binary_dilation(land & (h0 < c["mangrove_flat_m"]) & (slope < 0.5 * c["mangrove_slope"]), iterations=2)
    sheltered = expo < c["mangrove_max_exposure"] + 0.15
    mshore = land & ~motu & (ndi.distance_transform_edt(land) * dx <= c["mangrove_width_m"])
    mang = mshore & sheltered & (slope < c["mangrove_slope"]) & (h0 < 3) & (stream | lowflat)
    rubble = shore & (expo > c["windward_rubble"]) & ~mang
    # motu: a storm ridge of coral rubble on the windward edge, sand on the lagoon side (Tuamotu, Maldives)
    motu_edge = motu & (ndi.distance_transform_edt(motu) * dx <= c["beach_width_m"])
    motu_rubble = motu_edge & (facing > 0.6) & (d_open < c["shelter_m"] * 1.5)
    code[shore] = SHORE["coral_sand_beach"]
    code[rubble] = SHORE["boulder_shore"]
    code[mang] = SHORE["mangrove_mud"]
    code[motu_rubble] = SHORE["boulder_shore"]
    # cliffed and steep shores: no beach band and no reef flat at a cliff's foot. A real limestone or lava coast alternates
    # cliff foot (bare rock, a notch, deep water close in: Menorca's south coast, the Na Pali coast), pocket beaches in
    # coves and low bare platforms; reef flats fringe the low shores. Rise: the highest ground within cliff_reach_m inland.
    rise = ndi.grey_dilation(np.where(land, h, -1e3), size=int(2 * c["cliff_reach_m"] / dx) + 1)
    near_l, (ly, lx) = ndi.distance_transform_edt(~land, return_indices=True)
    near_l = near_l * dx
    rise_at = rise[ly, lx] - np.maximum(h[ly, lx], 0)
    cliff_land = shore & (rise - np.maximum(h, 0) > c["cliff_rise_m"])
    steep_land = shore & (rise - np.maximum(h, 0) > c["beach_max_rise_m"]) & ~cliff_land
    code[cliff_land] = SHORE["none"]                                   # bare cliff foot
    code[steep_land & (code == SHORE["coral_sand_beach"])] = SHORE["none"]   # bare rock shore: no beach on a steep shore
    gap = c["cliff_gap_m"] * (0.6 + 0.8 * (0.5 + 0.5 * np.clip(noise(X, Y, 400.0, 43) / 0.3, -1, 1)))
    foot = sea & (near_l > 0) & (near_l < gap) & (rise_at > c["cliff_rise_m"]) & \
        np.isin(code, [SHORE["reef_flat"], SHORE["reef_crest"], SHORE["shore_flat"], SHORE["lagoon_sand"], SHORE["seagrass"]])
    h = np.where(foot, np.minimum(h, -c["cliff_foot_depth_m"] - near_l * c["cliff_foot_slope"]), h)
    code[foot] = SHORE["fore_reef_sand"]
    if "cala8" in d:                                                   # a cala's mouth: fresh water and sand, no reef flat
        dc = ndi.distance_transform_edt(~d["cala8"].astype(bool)) * dx
        gapc = sea & (dc < c["cala_reef_gap_m"]) & np.isin(code, [SHORE["reef_flat"], SHORE["reef_crest"], SHORE["shore_flat"]])
        h = np.where(gapc, np.minimum(h, -2.0 - 4.0 * smoothstep(1 - dc / c["cala_reef_gap_m"])), h)
        code[gapc] = SHORE["lagoon_sand"]

    # the open shelf outside the reef is smooth sand, not the 64 m map's facets and low-stand gullies resampled (the lead's
    # "crumpled floor"; off Menorca the shelf is smooth sand and seagrass to 30 m): smoothed at shelf_smooth_m, fading out
    # below shelf_smooth_max_m, its mean depth kept
    if c["shelf_smooth_m"] > 0:
        shelf = sea & ~P & np.isin(code, [SHORE["none"], SHORE["fore_reef_sand"]]) & (h < -3)
        ws = shelf * (1 - smoothstep((-h - 0.7 * c["shelf_smooth_max_m"]) / (0.3 * c["shelf_smooth_max_m"])))
        sg = c["shelf_smooth_m"] / dx
        num = ndi.gaussian_filter(np.where(shelf, h, 0.0), sg)
        den = ndi.gaussian_filter(shelf.astype(np.float32), sg)
        hs = np.where(den > 0.2, num / np.maximum(den, 1e-6), h)
        h = np.where(shelf, np.minimum(h + (hs - h) * ws, -3.0), h)

    # seagrass on sheltered lagoon sand 1 to 12 m down (turtle grass of the Bahamas, Posidonia's tropical cousins)
    grass = (code == SHORE["lagoon_sand"]) & (h < -1) & (h > -c["seagrass_max_m"]) & (expo < 0.45) & \
            (noise(X, Y, 900.0, 41) + 0.3 * noise(X, Y, 150.0, 42) > -0.2)   # meadows, not speckle
    code[grass] = SHORE["seagrass"]
    units = units.copy()
    coral = np.isin(code, [SHORE["reef_crest"], SHORE["reef_flat"], SHORE["patch_reef"], SHORE["reef_front"], SHORE["shore_flat"]])
    units[coral] = reef_id
    soft = np.isin(code, [SHORE["lagoon_sand"], SHORE["pass"], SHORE["fore_reef_sand"], SHORE["seagrass"]]) | (P & ~coral)
    units[soft & (units == reef_id)] = names.index("sea_floor")       # lagoon sand, not the 64 m rule's reef blocks
    units[motu] = reef_id
    stats = dict(seconds=round(time.time() - t0, 1), platform_km2=round(float(P.sum() * dx * dx / 1e6), 2),
                 low_flats_drowned_km2=round(drowned_km2, 2), passes=pass_list,
                 flat_width_windward_m=round(float(np.median(wf[inP & (e < 30) & (wwd > 0.6)])), 0) if (inP & (e < 30) & (wwd > 0.6)).any() else None,
                 flat_width_lee_m=round(float(np.median(wf[inP & (e < 30) & (wwd < 0.3)])), 0) if (inP & (e < 30) & (wwd < 0.3)).any() else None,
                 passes_river=sum(1 for p in passes if p[3] == "river"), passes_lee=added,
                 classes={int(i): k for i, k in cls.items() if iarea[i - 1] > 0.05},
                 codes={k: round(float((code == v).sum() * dx * dx / 1e6), 3) for k, v in SHORE.items() if v})
    log(stats)
    return h.astype(np.float32), code, units, stats, P, sea | (h < 0) & ~(h > 0)


def main(argv):
    if not argv:
        sys.exit(__doc__)
    path = Path(argv[0])
    d = dict(np.load(path))
    h_old = d["h"].copy()
    opened_km2 = open_sea_ponds(d, l0_on_tile(d, key="ocean"), load_cfg(), h64=l0_on_tile(d))
    h, code, units, stats, P, sea = build(d, h64=l0_on_tile(d))
    stats["ponds_opened_km2"] = round(opened_km2, 3)
    sea = sea & ~(h > 0)                                         # motu raised above the water are land
    d["h"], d["units"], d["shore8"], d["reef_platform"], d["ocean"] = h, units, code, P, sea
    # karst: on limestone in a dry or seasonal climate closed hollows drain underground and stay dry dolines, not lakes
    # (Malta, Menorca and the Bahamas' interiors hold no natural lakes; the wet tropics keep some: Andros' blue holes)
    c = load_cfg()
    names = list(yaml.safe_load(open(ROOT / "config" / "planet.yaml"))["rock"]["units"].keys())
    lime = np.isin(units, [names.index("limestone"), names.index("chalk"), names.index("reef")])
    lime = ndi.maximum_filter(lime, size=9)                      # the hollow's floor may be fill over limestone
    dry = lime & (d["surf"] > h + 0.1) & ~sea & (d["rain"] < c["karst_dry_rain_m"])
    # young basalt and tuff are as porous: a pond on a volcanic island's ridge has no cause (Hawaii's and Tahiti's ridges hold
    # none) unless it is a crater lake named in the config
    porous = np.isin(units, [names.index(n) for n in c["porous_rocks"] if n in names])
    porous = ndi.maximum_filter(porous, size=9)
    keep_l = np.zeros(h.shape, bool)
    X_, Y_ = np.meshgrid(float(d["x0"]) + (np.arange(h.shape[1]) + 0.5) * float(d["dx"]), float(d["z0"]) + (np.arange(h.shape[0]) + 0.5) * float(d["dx"]))
    for kx, ky in c.get("crater_lakes", []):
        keep_l |= np.hypot(X_ - kx * 1000, Y_ - ky * 1000) < 300
    dry |= porous & (d["surf"] > h + 0.1) & ~sea & ~keep_l & (h > c["porous_dry_above_m"])
    lab_k, nk = ndi.label((d["surf"] > h + 0.1) & ~sea)
    if nk:                                                       # whole lakes, not parts of them
        dry = np.concatenate([[False], ndi.maximum(dry, lab_k, np.arange(1, nk + 1)) > 0])[lab_k]
    d["surf"] = np.where(dry, h, d["surf"])
    stats["karst_lakes_dried_km2"] = round(float(dry.sum() * float(d["dx"]) ** 2 / 1e6), 3)
    changed = np.abs(h - h_old) > 1e-3                           # reshaped ground keeps no old lake or river surface
    d["surf"] = np.where(changed, h, np.maximum(d["surf"], h))
    d["surf"] = np.where(d["ocean"], np.maximum(h, 0.0), d["surf"])
    out = path.with_name(path.stem + "_reef8.npz")
    np.savez_compressed(out, **d)
    stats["shore_codes"] = SHORE
    out.with_suffix(".json").write_text(json.dumps(stats, indent=1))
    print(out)


if __name__ == "__main__":
    main(sys.argv[1:])
