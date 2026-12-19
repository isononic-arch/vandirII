"""Today's snow and ice at 8 m (PROPOSAL, M3 iteration 6, module J): glaciers, the plateau icefield, cirque glaciers
and late snow patches, from a mass balance driven by the map's own rain and warmth.

    python3 -m sim.snow out/iceforms/L1_north_fjords.npz      -> adds snow fields to out/iceforms/L1_<name>_snow.npz

In nature's order:
1. The regional snowline (equilibrium-line height, ELA): where the summer warmth melts exactly the year's snow. Ohmura,
   Kasser and Funk (1992) found, from 70 glaciers, P = 645 + 296 T + 9 T^2 at the ELA (P the year's precipitation in
   mm, T the mean summer temperature in deg C). Summer is `summer_warmer_c` warmer than the year's mean (maritime).
2. Local snow. Wind: the north-west wind strips exposed crests and drops the snow in their lee; each cell's shelter is
   the steepest rise of the ground upwind within `drift_m` (the Sx index of Winstral, Elder and Davis 2002). Avalanches:
   slopes steeper than `aval_deg` shed most of their snow, which comes to rest on the gentler ground below.
3. Local melt. Shade: each cell's clear-sky summer sunshine against flat ground, from its slope and aspect and the sun's
   path at its latitude in mid-July; shaded ground melts less, as if it were colder (a north wall at 60 N keeps snow
   200 to 400 m below the regional snowline, as Norway's and Scotland's cirque glaciers and snow patches do).
4. The balance: b = beta (z - ELA_local), at most the snow that falls there, at least -melt_max.
5. Ice: the year's balance is passed downhill (balance flux, as sim/ice.py does for the ice ages); a glacier is where the
   flux stays positive, widened to the width real glaciers of that flux have. Snow that cannot make a glacier lies as a
   perennial patch where the balance is positive, and as late-lying snow (into August) where it is above `late_b`.

Every number is in config/iceforms.yaml under `snow:`. The 8 m ground, rain and temperature come from the L1 file.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from sim.iceforms import flow, load_cfg, smooth01, peak_gb


def ela_regional(h, rain, temp, c):
    """The equilibrium-line height (m) over each cell, from today's rain (m/yr) and annual temperature at height h."""
    p = np.maximum(rain * c.get("precip_share", 1.0) * 1000.0, 50.0)
    t_summer = (-296.0 + np.sqrt(296.0 ** 2 - 36.0 * (645.0 - p))) / 18.0
    t_annual = t_summer - c["summer_warmer_c"]
    return h + (temp - t_annual) / c["lapse"]


def sun_index(h, dx, lat_deg, c):
    """Clear-sky direct sunshine on each cell over a mid-summer day, as a share of flat ground's (no cast shadows)."""
    gy, gx = np.gradient(h, dx)                       # gy: rise per metre southward (rows run south)
    nz = 1.0 / np.sqrt(1 + gx * gx + gy * gy)
    nxe, nyn = -gx * nz, gy * nz                      # surface normal: east and north components
    phi = np.radians(np.asarray(lat_deg, np.float64))          # each cell's own latitude: a tile's median would make tiles disagree
    dec = np.radians(c["sun_declination_deg"])
    tot = np.zeros(h.shape)
    flat = np.zeros(h.shape)
    for hr in np.linspace(-np.pi, np.pi, 48, endpoint=False):
        sin_el = np.sin(phi) * np.sin(dec) + np.cos(phi) * np.cos(dec) * np.cos(hr)
        up_ = sin_el > 0.02
        if not np.any(up_):
            continue
        sin_c = np.clip(sin_el, 0.02, 1.0)
        cos_el = np.sqrt(1 - sin_c ** 2)
        az = np.arctan2(-np.sin(hr) * np.cos(dec), np.cos(phi) * np.sin(dec) - np.sin(phi) * np.cos(dec) * np.cos(hr))
        se, sn = cos_el * np.sin(az), cos_el * np.cos(az)  # sun direction: east, north, up
        att = np.exp(-0.2 / sin_c) * up_                  # air mass: low sun counts for less
        tot = tot + np.clip(nxe * se + nyn * sn + nz * sin_c, 0, None) * att
        flat = flat + sin_c * att
    return tot / flat


def shelter(h, dx, wind_from_deg, dist_m):
    """Winstral's Sx: the steepest angle (deg) to ground upwind within dist_m; positive in a lee, negative on a crest."""
    a = np.radians(wind_from_deg)
    ux, uy = np.sin(a), -np.cos(a)                    # towards the wind's source: east, south
    best = np.full(h.shape, -90.0)
    rr, cc = np.mgrid[:h.shape[0], :h.shape[1]].astype(np.float32)
    for d in np.arange(dx * 2, dist_m + 1, dx * 2):
        z = ndi.map_coordinates(h, [rr + uy * d / dx, cc + ux * d / dx], order=1, mode="nearest")
        best = np.maximum(best, np.degrees(np.arctan((z - h) / d)))
    return best


def avalanche(snow, h, dx, recv, c):
    """Snow on slopes steeper than aval_deg slides down the steepest path and comes to rest where the ground eases."""
    gy, gx = np.gradient(h, dx)
    s = np.degrees(np.arctan(np.hypot(gx, gy)))
    shed = c["aval_share"] * smooth01((s - c["aval_deg"]) / 10.0)
    stay = smooth01((c["rest_deg"] - s) / 6.0)          # share of what arrives that stops here
    left = snow * (1 - shed)
    carry = (snow * shed).ravel()
    out = left.ravel().copy()
    st = stay.ravel()
    r = recv
    moving = carry > 0
    for _ in range(400):                                # at most 400 cells (3.2 km) of run-out
        idx = np.flatnonzero(moving)
        if idx.size == 0:
            break
        dst = r[idx]
        ok = dst >= 0
        idx, dst = idx[ok], dst[ok]
        amt = carry[idx]
        carry[idx] = 0
        dep = amt * st[dst]
        np.add.at(out, dst, dep)
        np.add.at(carry, dst, amt - dep)
        moving = carry > 1e-4
    return out.reshape(h.shape)


def run(path, cfg=None, log=print, cool_c=0.0, tag=""):
    """cool_c: a what-if, today's air this much colder everywhere (not the map's climate; for a proposal only)."""
    cfg = cfg or load_cfg()
    c = cfg["snow"]
    T0 = time.time()
    d = np.load(path)
    dx = float(d["dx"])
    sea = d["ocean"]
    lake = d["lake"] if "lake" in d.files else np.zeros(sea.shape, bool)
    h = np.where(sea, 0.0, d["h"]).astype(np.float64)
    zs = np.where(lake, d["surf"], h)
    rain, temp = d["rain"].astype(np.float64), d["temp"].astype(np.float64) - cool_c
    ela0 = ela_regional(h, rain, temp, c)
    sun = sun_index(ndi.gaussian_filter(zs, 16 / dx), dx, d["lat"], c)
    sx = shelter(ndi.gaussian_filter(zs, 24 / dx), dx, c["wind_from_deg"], c["drift_m"])
    drift = np.clip(1 + c["drift_gain"] * sx / 10.0, c["drift_range"][0], c["drift_range"][1])
    snowfall = rain * np.clip((c["snow_temp_c"] - temp) / c["snow_temp_band_c"] + 0.5, 0, 1)   # share falling as snow
    recv, area, _ = flow(zs, sea, dx)
    acc = avalanche(snowfall * drift, zs, dx, recv, c)
    # local ELA: more snow lowers it (Ohmura, with the local snow in place of the rain); shade does as a colder summer would
    p_loc = np.maximum(rain + (acc - snowfall), 0.05)
    dT = c["shade_c"] * (sun - 1.0)
    ela = ela_regional(h, p_loc, temp + dT, c)
    b = np.clip(c["beta"] * (zs - ela), -c["melt_max"], acc)
    b = np.where(sea | lake, -c["melt_max"], b)
    # ice. Each accumulation area big enough to be ice feeds a tongue down its valley, highest ground first, until the
    # ablation area is (1 - AAR) / AAR of the accumulation area: the accumulation-area ratio of glaciers in balance
    # (Meier and Post 1962; about 0.6 on Norway's glaciers). The tongue is as wide as a glacier of its flux.
    from sim import ice
    zf, rv, order, _ = ice.route(np.ascontiguousarray(np.where(sea, -1.0, zs)), dx, eps=0.0)
    rv = rv.ravel()
    order = order.ravel()
    acc_area = ndi.binary_opening((b > 0) & ~sea & ~lake, iterations=1)
    lab, n = ndi.label(acc_area)
    gl = np.zeros(h.shape, bool)
    if n:
        idx = np.arange(1, n + 1)
        sz = ndi.sum(np.ones(h.shape), lab, idx) * dx * dx
        big = idx[sz >= c["accum_glacier_m2"]]
        lab = np.where(np.isin(lab, big), lab, 0)
        gl = lab > 0
        # each big accumulation area's downstream cells, in height order (the router's order runs outlet first)
        L = lab.ravel().copy()
        Lsz = dict(zip(idx, sz))
        room = {k: Lsz[k] * (1 - c["aar"]) / c["aar"] for k in big}
        tongue = np.zeros(h.size, bool)
        # walk downhill from every accumulation cell's receiver; a cell joins the first area to reach it
        for i in order[::-1]:
            k = L[i]
            if k <= 0:
                continue
            r = rv[i]
            if r < 0 or L[r] != 0 or sea.ravel()[r]:
                continue
            if room[k] <= 0:
                continue
            L[r] = k
            tongue[r] = True
            room[k] -= c["tongue_width_m"] * dx
        tongue = tongue.reshape(h.shape)
        if tongue.any():
            dist = ndi.distance_transform_edt(~tongue) * dx
            gl |= (dist < c["tongue_width_m"] / 2) & ~sea & ~lake
        gl = ndi.binary_opening(gl, iterations=1)
    perennial = (b > 0) & ~gl & ~sea & ~lake
    late = (b > c["late_b"]) & ~gl & ~perennial & ~sea & ~lake
    land = ~sea
    lab, n = ndi.label(gl)
    glaciers = []
    for k in range(1, n + 1):
        m = lab == k
        a = m.sum() * dx * dx / 1e6
        if a < 0.05:
            continue
        rr, cc = np.nonzero(m)
        glaciers.append(dict(km2=round(float(a), 2), top_m=round(float(zs[m].max())), foot_m=round(float(zs[m].min())),
                             ela_m=round(float(np.median(ela[m]))), x_km=round((float(d["x0"]) + cc.mean() * dx) / 1000, 2),
                             y_km=round((float(d["z0"]) + rr.mean() * dx) / 1000, 2)))
    glaciers.sort(key=lambda g: -g["km2"])
    rep = dict(ela_regional_m=[round(float(v)) for v in np.percentile(ela0[land], [10, 50, 90])],
               ela_local_m=[round(float(v)) for v in np.percentile(ela[land], [10, 50, 90])],
               glacier_km2=round(float(gl.sum() * dx * dx / 1e6), 2), glaciers=glaciers[:30], glacier_n=len(glaciers),
               perennial_km2=round(float(perennial.sum() * dx * dx / 1e6), 3), late_snow_km2=round(float(late.sum() * dx * dx / 1e6), 2),
               land_km2=round(float(land.sum() * dx * dx / 1e6), 1), seconds=round(time.time() - T0, 1), peak_gb=round(peak_gb(), 2))
    rep["cool_c"] = cool_c
    out = Path(path).with_name(Path(path).stem + f"_snow{tag}.npz")
    np.savez_compressed(out, glacier=gl, perennial=perennial, late=late, balance=b.astype(np.float32), ela=ela.astype(np.float32),
                        ela0=ela0.astype(np.float32), sun=sun.astype(np.float32), shelter=sx.astype(np.float32),
                        snow_acc=acc.astype(np.float32))
    out.with_suffix(".json").write_text(json.dumps(rep, indent=1))
    log(json.dumps({k: v for k, v in rep.items() if k != "glaciers"}))
    return out, rep


if __name__ == "__main__":
    a = sys.argv[1:]
    cool = float(a[a.index("--cool") + 1]) if "--cool" in a else 0.0
    run(a[0], cool_c=cool, tag=f"_cool{cool:g}" if cool else "")
