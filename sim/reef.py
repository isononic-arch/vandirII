"""Coral and carbonate banks: the living part of a tropical coast.

Rivers and waves only wear land down. In warm clear water, coral and lime sand build the sea floor up
until it sits just under the surface, and keep it there as the sea rises. This pass runs after the
erosion run and adds what that growth leaves behind (rules from studies/research/geography.md, part B):

- a reef crest at the seaward edge of every warm shallow platform, strongest on the side the trade wind hits;
- a shallow lagoon or bank top behind it, and fringing reef flats close to shore;
- low sand cays on windward rims; atolls where a worn-down volcano has sunk (ring reef, deep lagoon);
- gaps opposite river mouths, where fresh water and mud keep coral out.

Coral is set by the sea's warmth, not by a line drawn on the map. Reef-building coral needs the coldest month's
sea surface above about 18 C, and builds fully only above about 20 C (Kleypas et al. 1999). In between, as at
Kure Atoll (28.4 N, the northernmost atoll), Bermuda or Lord Howe Island, coral still grows but cannot keep a
reef at the surface: the reef is patchy and lies a few metres down. Here the coldest month's sea temperature
comes from the climate model's sea-level temperature (sim/climate.py) less half the seasonal swing, read at
each cell's latitude, so a reef bank fades out northward as the water cools whatever the builder declared.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

from sim.climate import coldest_month_sea
from sim.tectonics import World, smoothstep


def vigour(w: World) -> np.ndarray:
    """0 where reef coral cannot live, 1 where it builds freely: a smooth step in the coldest month's sea temperature."""
    c = w.cfg["carbonate"]
    lo, hi = c["coral_cold_month_c"]
    return smoothstep((coldest_month_sea(w.lat, *c["sea_half_swing_c"]) - lo) / (hi - lo)).astype(np.float32)


def grow(h: np.ndarray, q: np.ndarray, w: World) -> tuple[np.ndarray, np.ndarray]:
    """Returns the new surface and a mask of the cells that coral built."""
    c = w.cfg["carbonate"]
    dx = w.dx
    km = lambda d: max(1.0, d * 1000.0 / dx)
    h = h.copy()
    g = vigour(w)
    sea = h < 0
    plat = sea & (h > -c["max_depth_m"]) & (g > 0.5)                   # an ordinary shallow floor grows a reef only where coral thrives
    top = np.full(h.shape, np.nan, np.float32)                      # where a bank is declared, the level its top is built to
    for b in getattr(w, "banks", []):
        if b["top_m"] is None:
            continue
        inside = np.zeros(h.shape, bool)
        inside[b["sl"]] = b["inside"]
        if b.get("reef", True):                                         # a declared reef bank grows coral wherever coral can live at all
            plat |= inside & sea & (g > 0)
        top[inside & sea] = b["top_m"]
    mouths = ndi.binary_dilation(~sea & (q > c["river_gap_m3_s"] * 3.15e7), iterations=int(km(c["river_gap_km"])))
    plat &= ~mouths
    lab, n = ndi.label(plat)
    if n:                                                               # platforms too small to hold a reef are left alone
        size = ndi.sum(plat, lab, np.arange(1, n + 1)) * dx * dx / 1e6
        plat &= np.concatenate([[False], size > c["min_platform_km2"]])[lab]
    deep = sea & ~plat & ~mouths
    d_deep = ndi.distance_transform_edt(~deep) * dx / 1000.0
    d_land = ndi.distance_transform_edt(sea) * dx / 1000.0
    # which way each edge faces: toward deep water, compared with where the wind comes from
    face = ndi.gaussian_filter(deep.astype(np.float32), km(0.7))
    gy, gx = np.gradient(face)
    az = np.deg2rad(c["wind_from_deg"])
    windward = (gx * np.sin(az) - gy * np.cos(az)) / np.maximum(np.hypot(gx, gy), 1e-6)

    built = np.zeros(h.shape, bool)
    tex = w.noise("reef_tex", 1.6, 3)
    # in cool water coral is patchy and cannot keep up with the sea: fewer patches, their tops further down
    cover = g > 0.98 * smoothstep(0.5 + 0.35 * w.noise("reef_cover", 1.2, 2))
    plat &= cover
    lag = c["give_up_m"] * (1 - g)
    # bank tops and fringing flats
    bank = plat & ~np.isnan(top)
    level = np.where(bank, top + 1.8 * tex, c["flat_m"] + 0.8 * tex) - lag
    flat = bank | (plat & (d_land < c["fringe_km"]))
    up = flat & (h < level)
    h[up], built[up] = level[up], True
    # the crest: continuous to windward, broken into patches to leeward
    rim = plat & (d_deep < c["rim_km"] * (1 + 0.35 * tex))
    gate = w.noise("reef_gate", 2.4, 2)
    crest = rim & ((windward > -0.1) | (gate > 0.5)) & (gate > -1.1)
    lvl = c["crest_m"] - 1.2 * np.clip(-windward, 0, 1) + 0.3 * tex - lag
    up = crest & (h < lvl)
    h[up], built[up] = lvl[up], True
    # cays: sand thrown up behind the windward crest
    cayn = w.noise("cays", c["cay_spacing_km"], 2)
    behind = plat & (d_deep > c["rim_km"] * 0.6) & (d_deep < c["rim_km"] * 0.6 + c["cay_width_km"]) & (windward > 0.15)
    cay = behind & (cayn > c["cay_gate"]) & (g > 0.9)                 # sand cays need a reef crest at the surface to pile behind
    hi = c["cay_height_m"][0] + (c["cay_height_m"][1] - c["cay_height_m"][0]) * np.clip((cayn - c["cay_gate"]) / 1.2, 0, 1)
    h[cay], built[cay] = hi[cay], True
    return h, built
