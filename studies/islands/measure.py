"""Island numbers at 8 m, the same code for our tiles and the real yardsticks (PROPOSAL study, iteration 8).

Ground (high volcanic islands):
  valley_depth_m     median depth of valleys: at channel cells draining 0.1 to 10 km2 and more than 30 m up, the highest
                     ground within 600 m less the channel (Moorea's and Kauai's amphitheatre valleys are 300 to 900 m deep)
  valley_depth_p90_m ... its 90th percentile
  valley_spacing_m   distance along a contour between valleys draining 0.1 km2 or more, on the contours at 20 and 30 % of
                     the highest point (median of the two)
  gully_spacing_m    the same for valleys draining 0.02 km2 or more
  ridge_angle_deg    median side angle of ridge crests (cells draining a single cell, more than 30 % of the summit height
                     up): the drop from the crest to the lower side 24 m away, as an angle. Knife ridges 45 to 65 degrees,
                     rounded ridges 10 to 25
  slope_med, slope_p90  slope of land in degrees
Reefs (any tile with a reef mask):
  reef_flat_m        median width of the reef (twice the distance to its edge, on its middle line)
  lagoon_m           median distance from the reef's landward edge to the island's shore, for reef more than 100 m out
  passes             gaps of more than 50 m in the reef round each island (reef pieces of 300 m and more)
  pass_spacing_km    reef length / passes
  lagoon_depth_m     median and deepest depth of water between reef and shore (our tiles only; real ones from LITERATURE)
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

from studies.planet import metrics as mt


def _disc(r_cells):
    y, x = np.mgrid[-r_cells:r_cells + 1, -r_cells:r_cells + 1]
    return x * x + y * y <= r_cells * r_cells


def ground(h, sea, dx=8.0):
    mt.DX = float(dx)
    h = np.where(sea, np.minimum(h, 0.0), h).astype(np.float64)
    from studies.relief.common import pflood
    out_ = sea.copy()
    out_[0], out_[-1], out_[:, 0], out_[:, -1] = True, True, True, True
    h = np.where(sea, h, pflood(h, out_, dx))            # every stream drains (real models hold many small pits)
    F = mt.fields(h, sea)
    land = F["land"]
    A = F["area"]
    out = {}
    sl = F["slope"][land]
    out["slope_med"] = float(np.median(sl))
    out["slope_p90"] = float(np.percentile(sl, 90))
    top = float(h[land].max())
    out["top_m"] = top
    # valley depth: the highest ground within 600 m less the channel (coarse grid for speed: 24 m max filter)
    f = 3
    hc = ndi.maximum_filter(h, size=f)[::f, ::f]
    hmax = ndi.maximum_filter(hc, footprint=_disc(int(600 / (dx * f))))
    hmax = np.repeat(np.repeat(hmax, f, 0), f, 1)[: h.shape[0], : h.shape[1]]
    ch = land & (A >= 0.1) & (A <= 10) & (h > 30)
    dep = (hmax - h)[ch]
    out["valley_depth_m"] = float(np.median(dep)) if dep.size > 15 else np.nan
    out["valley_depth_p90_m"] = float(np.percentile(dep, 90)) if dep.size > 15 else np.nan
    # valley spacing on contours
    from skimage import measure as skm
    hs = ndi.gaussian_filter(np.where(land, h, -50.0), 16.0 / dx)
    Am = ndi.maximum_filter(np.where(land, A, 0), size=3)
    for key, th in (("valley_spacing_m", 0.1), ("gully_spacing_m", 0.02)):
        sp = []
        for frac in (0.2, 0.3):
            L, n = 0.0, 0
            for c in skm.find_contours(hs, top * frac):
                seg = np.hypot(*np.diff(c, axis=0).T).sum() * dx
                if seg < 1000:
                    continue
                a = ndi.map_coordinates(Am, c.T, order=0) >= th
                L += seg
                n += int(np.sum(a[1:] & ~a[:-1]))
            if n:
                sp.append(L / n)
        out[key] = float(np.median(sp)) if sp else np.nan
    # ridge side angle at 24 m
    ridge = land & (A <= 1.5 * dx * dx / 1e6) & np.isin(F["gm"], (mt.RI, mt.PK)) & (h > 0.3 * top)
    ridge &= ndi.binary_erosion(land, np.ones((7, 7)))
    r = 3
    drops = []
    for dy, dx_ in ((0, 1), (1, 0), (1, 1), (1, -1)):
        a = np.roll(h, (r * dy, r * dx_), (0, 1))
        b = np.roll(h, (-r * dy, -r * dx_), (0, 1))
        drops.append(np.maximum(h - a, h - b))            # the steeper side across this direction
    drop = np.min(np.stack(drops), axis=0)               # across the ridge: the direction where both sides fall (min of the steeper sides)
    dist = r * dx * np.array([1.0, 1.0, np.sqrt(2), np.sqrt(2)])
    d = np.stack(drops)[:, ridge] / dist[:, None]
    ang = np.degrees(np.arctan(np.max(d, axis=0)))      # steepest fall off the crest
    out["ridge_angle_deg"] = float(np.median(ang)) if ang.size > 50 else np.nan
    out["ridge_cells"] = int(ridge.sum())
    return out


def reefs(h, sea, reef, dx=8.0, depth_known=True, lagoon_mask=None):
    """Reef numbers. `reef` is a mask of reef (flat and crest) cells, `sea` the sea; land is ~sea."""
    land = ~sea
    out = {}
    if reef.sum() < 50:
        return out
    reef = ndi.binary_closing(reef, np.ones((3, 3))) & ~land
    # width on a mask smoothed at about 50 m, the same for mapped and simulated reefs (ragged edges would add spurs to
    # the middle line and halve the median)
    k = max(1, int(round(24 / dx)))
    smooth = ndi.binary_opening(ndi.binary_closing(reef | land, np.ones((2 * k + 1,) * 2)), np.ones((2 * k + 1,) * 2)) & ~land
    edt = ndi.distance_transform_edt(smooth | land) * dx
    edt = np.where(smooth, np.minimum(edt, ndi.distance_transform_edt(smooth) * dx * 10), 0)
    edt = ndi.distance_transform_edt(smooth) * dx
    from skimage.morphology import skeletonize
    sk = skeletonize(smooth) & (edt > 2 * dx)
    out["reef_flat_m"] = float(np.median(2 * edt[sk])) if sk.sum() > 20 else np.nan
    out["reef_flat_p90_m"] = float(np.percentile(2 * edt[sk], 90)) if sk.sum() > 20 else np.nan
    dland = ndi.distance_transform_edt(~land) * dx
    inner = reef & ndi.binary_dilation(sea & ~reef) & (dland > 100)
    # the landward edge: reef cells next to non-reef sea that is nearer land than they are
    nearer = ndi.minimum_filter(np.where(sea & ~reef, dland, np.inf), size=3) < dland
    inner &= nearer
    out["lagoon_m"] = float(np.median(dland[inner])) if inner.sum() > 20 else 0.0
    out["reef_offshore_share"] = float((dland[reef] > 150).mean())
    lagoon = sea & ~reef & (dland < np.where(inner.any(), np.percentile(dland[inner], 90) if inner.sum() > 20 else 0, 0))
    # passes: reef pieces of 300 m and more; a ring of n pieces has n gaps
    lab, n = ndi.label(ndi.binary_closing(reef, np.ones((7, 7))))
    if n:
        sizes = ndi.sum(sk, lab, np.arange(1, n + 1)) * dx
        big = sizes >= 300
        out["reef_pieces"] = int(big.sum())
        out["reef_length_km"] = float(sizes[big].sum() / 1000)
        out["pass_spacing_km"] = float(sizes[big].sum() / 1000 / max(1, big.sum()))
    if lagoon_mask is not None:
        lagoon = lagoon_mask
    if depth_known and lagoon.sum() > 100:
        d = -h[lagoon]
        out["lagoon_depth_med_m"] = float(np.median(d))
        out["lagoon_depth_max_m"] = float(np.percentile(d, 99))
    return out


def limestone(h, sea, dx=8.0, min_km2=1.0):
    """Barranc walls and cliffs: the 90th-percentile slope of ground within 40 m of channels draining min_km2 or more
    (walls of the barrancs, from min_km2 up), and the share of the coastline whose ground within 24 m inland is steeper than 40 degrees."""
    from studies.relief.common import pflood
    mt.DX = float(dx)
    h = np.where(sea, np.minimum(h, 0.0), h).astype(np.float64)
    out_ = sea.copy()
    out_[0], out_[-1], out_[:, 0], out_[:, -1] = True, True, True, True
    F = mt.fields(np.where(sea, h, pflood(h, out_, dx)), sea)
    gy, gx = np.gradient(h, dx)
    slope = np.degrees(np.arctan(np.hypot(gx, gy)))
    land = ~sea
    ch = land & (F["area"] >= min_km2)
    near = land & ~ch & (ndi.distance_transform_edt(~ch) * dx <= 40) & (ndi.distance_transform_edt(land) * dx > 60)
    coast = land & ~ndi.binary_erosion(land)
    steep_in = ndi.maximum_filter(np.where(land & (ndi.distance_transform_edt(land) * dx <= 24), slope, 0), size=7)
    return dict(wall_slope_p90=float(np.percentile(slope[near], 90)) if near.sum() > 50 else np.nan,
                wall_slope_med=float(np.median(slope[near])) if near.sum() > 50 else np.nan,
                cliff_share=float((steep_in[coast] > 40).mean()) if coast.any() else np.nan)


def coast_cliffs(h, sea, dx=8.0, rise_m=15.0, reach_m=60.0, top_reach_m=150.0):
    """Sea cliffs, the same code for our tiles and real places: a shore cell is cliffed where the ground within reach_m
    inland stands more than rise_m above the sea (steeper than about 14 degrees on average, so a real cliff face in an
    8 m model). Returns the cliffed share of the shore and the cliff height (highest ground within top_reach_m inland of
    each cliffed shore cell): median and 90th percentile. Saba: cliffs of 100 m and more round most of the shore."""
    land = ~sea
    shore = land & ndi.binary_dilation(sea, np.ones((3, 3)))
    near = ndi.grey_dilation(np.where(land, h, -1e3), footprint=_disc(max(1, int(reach_m / dx))))
    far = ndi.grey_dilation(np.where(land, h, -1e3), footprint=_disc(max(1, int(top_reach_m / dx))))
    base = 0.0                                            # from the sea: a shore cell may itself be the cliff's top
    cliff = shore & (near - base > rise_m)
    out = {"cliffed_share": float(cliff.sum() / max(shore.sum(), 1))}
    if cliff.sum() > 10:
        ht = (far - base)[cliff]
        out["cliff_height_med_m"] = float(np.median(ht))
        out["cliff_height_p90_m"] = float(np.percentile(ht, 90))
    return out
