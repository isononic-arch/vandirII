"""Coral and carbonate banks: the living part of a tropical coast.

Rivers and waves only wear land down. In warm clear water, coral and lime sand build the sea floor up
until it sits just under the surface, and keep it there as the sea rises. This pass runs after the
erosion run and adds what that growth leaves behind (rules from studies/research/geography.md, part B):

- a reef crest at the seaward edge of every warm shallow platform, strongest on the side the trade wind hits;
- a shallow lagoon or bank top behind it, and fringing reef flats close to shore;
- low sand cays on windward rims; atolls where a worn-down volcano has sunk (ring reef, deep lagoon);
- gaps opposite river mouths, where fresh water and mud keep coral out.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

from sim.tectonics import World, smoothstep


def grow(h: np.ndarray, q: np.ndarray, w: World) -> tuple[np.ndarray, np.ndarray]:
    """Returns the new surface and a mask of the cells that coral built."""
    c = w.cfg["carbonate"]
    dx = w.dx
    km = lambda d: max(1.0, d * 1000.0 / dx)
    h = h.copy()
    warm = smoothstep((c["warm_south_of_deg"] - w.lat) / 3.0) > 0.5
    sea = h < 0
    plat = sea & (h > -c["max_depth_m"]) & warm
    top = np.full(h.shape, np.nan, np.float32)                      # where a bank is declared, the level its top is built to
    for b in w.design.banks:
        area = next(a for a in w.design.areas if a["name"] == b["area"])
        inside = w.inside(area["outline"] if "outline" in area else w.design.strip(area["line"], area["half_width_km"]), smooth="outline" in area) > 0
        if b.get("reef", True):
            plat |= inside & sea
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
    g = ndi.gaussian_filter(deep.astype(np.float32), km(0.7))
    gy, gx = np.gradient(g)
    az = np.deg2rad(c["wind_from_deg"])
    windward = (gx * np.sin(az) - gy * np.cos(az)) / np.maximum(np.hypot(gx, gy), 1e-6)

    built = np.zeros(h.shape, bool)
    tex = w.noise("reef_tex", 1.6, 3)
    # bank tops and fringing flats
    bank = plat & ~np.isnan(top)
    level = np.where(bank, top + 1.8 * tex, c["flat_m"] + 0.8 * tex)
    flat = bank | (plat & (d_land < c["fringe_km"]))
    up = flat & (h < level)
    h[up], built[up] = level[up], True
    # the crest: continuous to windward, broken into patches to leeward
    rim = plat & (d_deep < c["rim_km"] * (1 + 0.35 * tex))
    gate = w.noise("reef_gate", 2.4, 2)
    crest = rim & ((windward > -0.1) | (gate > 0.5)) & (gate > -1.1)
    lvl = c["crest_m"] - 1.2 * np.clip(-windward, 0, 1) + 0.3 * tex
    up = crest & (h < lvl)
    h[up], built[up] = lvl[up], True
    # cays: sand thrown up behind the windward crest
    cayn = w.noise("cays", c["cay_spacing_km"], 2)
    behind = plat & (d_deep > c["rim_km"] * 0.6) & (d_deep < c["rim_km"] * 0.6 + c["cay_width_km"]) & (windward > 0.15)
    cay = behind & (cayn > c["cay_gate"])
    hi = c["cay_height_m"][0] + (c["cay_height_m"][1] - c["cay_height_m"][0]) * np.clip((cayn - c["cay_gate"]) / 1.2, 0, 1)
    h[cay], built[cay] = hi[cay], True
    return h, built
