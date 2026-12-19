"""Ponds on porous volcanic rock drain: one rule for every 8 m pass (islands session, sim/reef8.py; cold island, tile8.py).

Young basalt, tuff and ash are porous, so a pond high on a volcanic island has no cause (Hawaii's and Tahiti's ridges hold
none; Jan Mayen keeps two lagoons behind its beach ridges and no ridge ponds). A lake drains whole when any of its cells
sits on porous rock (within 9 cells) higher than `porous_dry_above_m`, unless it is within 300 m of a named crater lake.

That core is the islands session's rule as written inline in sim/reef8.py on 19 December; with only its keys set
(porous_rocks, porous_dry_above_m, crater_lakes) the result is the same cell for cell (tests/test_ponds.py).

Optional keys, ignored when absent:
- crater_keep_whole (default false): a lake touching a crater_lakes disc stays whole, even where it reaches beyond the
  disc onto high porous rock (the islands session's intent; off keeps the 19 December rule exactly).
- min_pond_m2: pools smaller than this drain at any height (8 m pits the 64 m map never held); a lake on porous rock
  whose level (not only its ground) is above the limit drains too.
- keep_lagoons, lagoon_min_m2: coastal ponds at or below the porous limit drain except the largest few this big.
- keep_tarns: the largest few ice-dug lakes (d["ice_max"] > 1) above the limit stay.
- keep_64m_lakes (with lake64): a lake the 64 m map holds always stays, if not smaller than min_pond_m2.
"""
import numpy as np
from scipy import ndimage as ndi


def dry_porous_ponds(d, c, rock_names, sea=None, lake64=None, log=None):
    """Return (mask of lake cells that drain, report). Reads d["h"], d["surf"], d["units"], d["dx"], d["x0"], d["z0"]
    and, for keep_tarns, d["ice_max"]. `sea` defaults to d["ocean"]. Changes nothing in d."""
    h, surf = d["h"], d["surf"]
    sea = d["ocean"] if sea is None else sea
    dx = float(d["dx"])
    wet = (surf > h + 0.1) & ~sea
    lab, n = ndi.label(wet)
    if n == 0:
        return np.zeros(h.shape, bool), dict(before=0, after=0)
    idx = np.arange(1, n + 1)
    porous = np.isin(d["units"], [rock_names.index(k) for k in c["porous_rocks"] if k in rock_names])
    porous = ndi.maximum_filter(porous, size=9)
    X, Y = np.meshgrid(float(d["x0"]) + (np.arange(h.shape[1]) + 0.5) * dx, float(d["z0"]) + (np.arange(h.shape[0]) + 0.5) * dx)
    keep_l = np.zeros(h.shape, bool)
    for kx, ky in c.get("crater_lakes", []) or []:
        keep_l |= np.hypot(X - kx * 1000, Y - ky * 1000) < 300
    # the core rule, per cell then whole lakes
    if c.get("crater_keep_whole", False):                           # a crater lake spilling over its rim is still the crater lake
        keep_l = np.concatenate([[False], ndi.maximum(keep_l, lab, idx) > 0])[lab]
    cell = porous & wet & ~keep_l & (h > c["porous_dry_above_m"])
    drain = ndi.maximum(cell, lab, idx) > 0
    area = ndi.sum(wet, lab, idx) * dx * dx
    top = ndi.maximum(surf, lab, idx)
    order = np.argsort(-area)
    kind = np.array(["other"] * n, dtype=object)
    on_porous = ndi.maximum(porous, lab, idx) > 0
    if "min_pond_m2" in c:
        drain |= area < c["min_pond_m2"]
        drain |= on_porous & (top > c["porous_dry_above_m"])        # also judged by lake level, not only ground height
    if "keep_lagoons" in c:
        low = ~drain & (top <= c["porous_dry_above_m"])
        kept = [i for i in order if low[i] and area[i] >= c.get("lagoon_min_m2", 0)][: c["keep_lagoons"]]
        drain |= low
        drain[kept] = False
        kind[kept] = "lagoon"
    if "keep_tarns" in c:
        high = on_porous & (top > c["porous_dry_above_m"]) & (area >= c.get("min_pond_m2", 0))
        if "ice_max" in d:
            high &= ndi.maximum(d["ice_max"] > 1, lab, idx) > 0
        kept = [i for i in order if high[i]][: c["keep_tarns"]]
        drain[kept] = False
        kind[kept] = "tarn"
    if lake64 is not None and c.get("keep_64m_lakes", False):
        k64 = (ndi.maximum(lake64, lab, idx) > 0) & (area >= c.get("min_pond_m2", 0))
        drain &= ~k64
        kind[k64] = "64 m lake"
    mask = np.concatenate([[False], drain])[lab]
    rep = dict(before=int(n), after=int((~drain).sum()), km2_before=round(float(area.sum() / 1e6), 3),
               km2_after=round(float(area[~drain].sum() / 1e6), 3),
               kept=[dict(km2=round(float(area[i] / 1e6), 3), level_m=round(float(top[i]), 1), kind=str(kind[i]))
                     for i in np.flatnonzero(~drain)])
    if log:
        log(f"ponds: {n} -> {rep['after']}")
    return mask, rep
