"""Closed salt lakes on an 8 m tile, from a water balance (PROPOSAL, 19 December 2026; checklist 1.24, 2.79, 2.80).

    python3 -m sim.saltlake TILE.npz [OUT.npz]      ->  out/southwest/<tile>_lakes.npz (+ .json)

The 64 m map holds each lake full to its spill point. In 0.25 m of rain that is wrong: a closed lake stands where the
water that reaches it each year equals what evaporates from its surface,

    inflow V = sum over the catchment of runoff x cell area   (the 64 m map's runoff, whole catchment, m3/yr)
    loss     = area(level) x (evaporation - rain on the lake)

so the level is found on the 8 m ground by bisection. Then, in nature's order:

1. Today's lake at that level; the summer low (a dry year) and the winter flood (a wet year) bracket the salt flats.
2. Old shorelines: the ice-age wet spells (config `pluvial`, as multiples of today's inflow) each held the lake at a
   higher still-stand, and the 64 m outline (the spill level) is the highest. Each is planed into a bench with a low
   cliff above it, as the strandlines round Mono Lake and Lake Bonneville.
3. The lunette: gypsum and clay blown off the flats by the prevailing wind (the map's own rule, studies/planet/harbours.py
   wind_from) piled in a crescent dune on the downwind shore, its volume the flats' area times `deflate_m`.

Writes the new ground `h`, the water surface `surf`, and masks: lake, salt_flat, mud_flat, shoreline, lunette (m of dune),
gypsum. Settings: `saltlake` in config/southwest.yaml.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parent.parent
CFG = ROOT / "config" / "southwest.yaml"
L0 = ROOT / "out" / "planet" / "L0_64.npz"
OUT = ROOT / "out" / "southwest"


def load_cfg():
    return yaml.safe_load(CFG.read_text())


def wind_from(lat):
    from studies.planet.harbours import wind_from as wf
    return float(wf(lat))


# ------------------------------------------------------------------------------------------ the 64 m catchment
def catchments(l0, seeds_km):
    """For each seed: the 64 m lake it sits in, every 64 m cell whose flow ends in that lake, and its yearly inflow.
    A lake that overflows passes its surplus on (the overflow is added to the lake its outlet reaches)."""
    d = np.load(l0)
    dx, x0, z0 = int(d["dx"]), int(d["x0"]), int(d["z0"])
    h, surf, oc, rec = d["h"], d["surf"], d["ocean"], d["recv"].ravel()
    lakes = (~oc) & (surf - h > 0.5)
    lab, _ = ndi.label(lakes)
    L = lab.ravel()
    out = []
    for sx, sy in seeds_km:
        r, c = int((sy * 1000 - z0) / dx), int((sx * 1000 - x0) / dx)
        i = lab[r, c]
        if i == 0:                                                 # nearest lake cell within 1 km
            rr, cc = np.ogrid[r - 16:r + 17, c - 16:c + 17]
            win = lab[r - 16:r + 17, c - 16:c + 17]
            k = np.argwhere(win > 0)
            if not len(k):
                raise ValueError(f"no lake near {sx}, {sy}")
            j = k[np.argmin(((k - 16) ** 2).sum(1))]
            i = win[j[0], j[1]]
        out.append(int(i))
    # walk every land cell to where its flow ends (a lake or the sea)
    near = np.zeros(h.shape, bool)                                 # only the land round the seeds (30 km)
    for sx, sy in seeds_km:
        r, c = int((sy * 1000 - z0) / dx), int((sx * 1000 - x0) / dx)
        n = int(30000 / dx)
        near[max(r - n, 0):r + n, max(c - n, 0):c + n] = True
    idx = np.flatnonzero((~oc & near).ravel())
    cur = idx.copy()
    dest = np.zeros(idx.size, np.int64)
    for _ in range(6000):
        l = L[cur]
        hit = (l > 0) & (dest == 0)
        dest[hit] = l[hit]
        nxt = np.where((l > 0) | (rec[cur] < 0), cur, rec[cur])
        if np.array_equal(nxt, cur):
            break
        cur = nxt
    area = dx * dx
    runoff, rain = d["runoff"].ravel(), d["rain"].ravel()
    res = []
    for i in out:
        cat = idx[dest == i]
        lk = np.flatnonzero(L == i)
        res.append(dict(lake_id=i, catch_km2=cat.size * area / 1e6, lake64_km2=lk.size * area / 1e6,
                        inflow_m3=float(runoff[np.setdiff1d(cat, lk)].sum() * area),
                        rain_lake=float(rain[lk].mean()), temp=float(d["temp"].ravel()[lk].mean()),
                        level64=float(surf.ravel()[lk].max()), catch_top=float(h.ravel()[cat].max()),
                        catch_rain=float(rain[cat].mean()), catch_runoff=float(runoff[cat].mean())))
    return res


# ------------------------------------------------------------------------------------------ the 8 m lake
def pool(h, basin, deep, z):
    """Water below level z connected to the deepest cell, inside the basin."""
    w = basin & (h < z)
    lab, _ = ndi.label(w)
    k = lab[deep]
    return lab == k if k else np.zeros_like(w)


def level_for(h, basin, deep, volume, net_evap, dx, top):
    """Level whose area x net evaporation takes `volume` m3/yr; `top` if even the full lake cannot (it overflows)."""
    a_full = pool(h, basin, deep, top).sum() * dx * dx
    if volume >= a_full * net_evap:
        return top
    lo, hi = float(h[deep]), top
    for _ in range(40):
        z = 0.5 * (lo + hi)
        if pool(h, basin, deep, z).sum() * dx * dx * net_evap > volume:
            hi = z
        else:
            lo = z
    return 0.5 * (lo + hi)


def bench(h, zone, level, c):
    """Plane an old shoreline into the ground: a monotone remap of heights near the level, a flat bench and a riser above."""
    a, b, sq, rz = c["bench_below_m"], c["bench_above_m"], c["bench_squash"], c["riser_m"]
    t = h - level
    # [−a, b] squashed to [−a*sq, b*sq]; [b, b+rz] stretched to [b*sq, b+rz] (the riser); outside unchanged
    out = np.where((t > -a) & (t <= b), t * sq, t)
    up = (t > b) & (t < b + rz)
    out = np.where(up, b * sq + (t - b) * (b + rz - b * sq) / rz, out)
    return np.where(zone, level + out, h)


def lunette(h, flats, basin_out, dx, wind_deg, c, salt=0):
    """Crescent dune on the downwind side of the flats. Returns dune height (m)."""
    lc = c["lunette"]
    if flats.sum() < 20:
        return np.zeros_like(h)
    dist, (ir, ic) = ndi.distance_transform_edt(~flats, return_indices=True)
    dist = dist * dx
    ny, nx = h.shape
    rr, cc = np.mgrid[:ny, :nx]
    vy, vx = rr - ir, cc - ic                                       # from the nearest flat cell outward (row = south)
    to = np.radians(wind_deg + 180.0)                               # direction the wind blows towards
    ux, uy = np.sin(to), -np.cos(to)                                # east, south (rows grow southward)
    norm = np.hypot(vx, vy) + 1e-9
    align = (vx * ux + vy * uy) / norm
    cosw = np.cos(np.radians(lc["spread_deg"]))
    face = np.clip((align - cosw) / (1 - cosw), 0, 1) ** 0.7
    face = ndi.gaussian_filter(face, lc["offset_m"] / dx)             # smooth the facing, no rays from single shore cells
    d0, wl, wr = lc["offset_m"], lc["lake_side_m"], lc["land_side_m"]
    prof = np.where(dist < d0, np.exp(-((dist - d0) / wl) ** 2), np.exp(-((dist - d0) / wr) ** 2))
    prof = np.where(dist <= 0, 0.0, prof)
    # dune crests across the wind on the land side (transverse ridges), position-keyed so tiles agree
    ph = 2 * np.pi * (dist / lc["crests_m"]) + 0.6 * np.sin(2 * np.pi * (cc * ux - rr * uy) * dx / 900.0 + salt)
    crest = 1.0 + lc.get("crest_share", 0.35) * np.where(dist > d0, np.cos(ph), 0.0)
    shape = face * prof * crest * ~basin_out
    vol = flats.sum() * dx * dx * lc["deflate_m"]
    s = shape.sum() * dx * dx
    H = min(vol / s, lc["max_m"]) if s > 0 else 0.0
    return (H * shape).astype(np.float32), float(H)


def run(tile, out=None, cfg=None, log=print):
    cfg = cfg or load_cfg()
    c = cfg["saltlake"]
    t = dict(np.load(tile))
    dx, x0, z0 = int(t["dx"]), int(t["x0"]), int(t["z0"])
    h = t["h"].astype(np.float64)
    surf = t["surf"].astype(np.float64)
    oc = t["ocean"]
    lat = t["lat"]
    cat = catchments(L0, c["seeds"])
    water64 = (~oc) & (surf - h > 0.5)
    lab, _ = ndi.label(water64)
    res = dict(basin=np.zeros(h.shape, bool), h=h.copy(), surf=np.where(water64, h, surf), lake=np.zeros(h.shape, bool), old_floor=np.zeros(h.shape, bool), salt_flat=np.zeros(h.shape, bool),
               mud_flat=np.zeros(h.shape, bool), shoreline=np.zeros(h.shape, np.uint8), lunette=np.zeros(h.shape, np.float32))
    report = []
    order = sorted(range(len(cat)), key=lambda k: cat[k]["level64"], reverse=True)   # upper lakes first, so overflow passes down
    carry = 0.0
    for k in order:
        cm = cat[k]
        sx, sy = c["seeds"][k]
        r, cc_ = int((sy * 1000 - z0) / dx), int((sx * 1000 - x0) / dx)
        if not (0 <= r < h.shape[0] and 0 <= cc_ < h.shape[1]):
            continue
        win = lab[max(r - 125, 0):r + 125, max(cc_ - 125, 0):cc_ + 125]
        ids = np.unique(win[win > 0])
        if not len(ids):
            log(f"lake at {sx},{sy}: not on this tile")
            continue
        i = max(ids, key=lambda j: (lab == j).sum())
        top = float(cm["level64"])                                   # the 64 m lake's level: its spill point
        hb = np.where(lab == i, h, np.inf)
        deep = np.unravel_index(np.argmin(hb), h.shape)
        near = ndi.binary_dilation(lab == i, iterations=int(c["basin_reach_m"] / dx))
        cand, _ = ndi.label((h < top + 0.3) & near)                  # the hollow the lake fills, on the 8 m ground, held
        basin = cand == cand[deep]                                   # ... to the 64 m lake's own hollow (not its outlet valley)
        T = cm["temp"]
        evap = (c["evap_a"] + c["evap_b"] * T) * c["brine_factor"]
        net = max(evap - cm["rain_lake"], 0.05)
        V = cm["inflow_m3"] + carry
        lv = level_for(h, basin, deep, V, net, dx, top)
        a_mean = pool(h, basin, deep, lv).sum() * dx * dx / 1e6
        playa = (lv - h[deep] < c["playa_depth_m"]) or a_mean < c["playa_area_share"] * cm["lake64_km2"]
        if playa:                                                    # an ephemeral lake: its hollow is a playa filled flat
            zf = h[deep] + c["playa_fill_share"] * (top - h[deep])   # ... with clay and salt, a gentle bowl at the edge
            fill = basin & (h < zf)
            res["h"] = np.where(fill, zf - 0.15 * ndi.distance_transform_edt(fill) * dx / 1000.0, res["h"])
            h = np.where(fill, res["h"], h)
            hb = np.where(basin, h, np.inf)
            deep = np.unravel_index(np.argmin(hb), h.shape)
            lv = level_for(h, basin, deep, V, net, dx, top)
        fd = c.get("fill_depth_m")
        if fd and not playa:                                         # a salt lake's bed is filled flat with clay, silt and salt:
            for _ in range(3):                                       # ... Fuente de Piedra is under 2 m deep, Lake Abert 3 to 5 m.
                lake0 = pool(h, basin, deep, lv)                     # The 64 m hollow's held edge (a straight step) is smoothed
                near = ndi.binary_dilation(lake0, iterations=int(120 / dx)) & (h < top + 2.0)   # ... with the old shore
                w = ndi.gaussian_filter(near.astype(np.float64), 2.0)
                res["h"] = res["h"] + w * (ndi.gaussian_filter(res["h"], c.get("drape_m", 60) / dx) - res["h"])
                d_in = ndi.distance_transform_edt(lake0) * dx
                bed = lv - fd * np.clip(d_in / c.get("fill_shelf_m", 150.0), 0.2, 1.0)   # a gentle shelf, then a flat floor
                res["h"] = np.where(lake0, np.maximum(res["h"], bed), res["h"])
                h = res["h"].copy()
                hb = np.where(basin, h, np.inf)
                deep = np.unravel_index(np.argmin(hb), h.shape)
                lv = level_for(h, basin, deep, V, net, dx, top)
        lw = level_for(h, basin, deep, V * c["dry_year"], net, dx, top)
        lf = level_for(h, basin, deep, V * c["wet_year"], net, dx, top)
        lake = pool(h, basin, deep, lv)
        flood = pool(h, basin, deep, lf)
        over = max(0.0, V - (lake.sum() * dx * dx) * net)
        carry = over                                                 # overflow passes to the next lake down
        # old shorelines: pluvial still-stands and the spill level
        stands = {min(level_for(h, basin, deep, V * f, net, dx, top), top) for f in c["pluvial"]} | {top}
        hi = max(stands)                                             # the lake fell from its highest stand in steps
        n = int(c.get("fall_steps", 0))
        stands |= {lv + (hi - lv) * (j + 1) / (n + 1) for j in range(n)}
        stands = sorted(round(z, 2) for z in stands)
        # the old lake bed below the high stand is draped in lake clay and silt and planed by waves: relics of the 8 m
        # pass under the 64 m lake's held water (straight ridges and slots along its edge) are smoothed away, as the
        # floors of Lake Lahontan and Lake Chewaucan are smooth below their high shorelines
        dr = c.get("drape_m", 0)
        below = ndi.binary_dilation(basin, iterations=40) & ~ndi.binary_dilation(lake, iterations=2)
        if dr:
            w = np.clip((hi + 2.0 - res["h"]) / 2.0, 0, 1) * below
            w = ndi.gaussian_filter(w, 2.0)
            res["h"] = res["h"] + w * (ndi.gaussian_filter(res["h"], dr / dx) - res["h"])
            h = np.where(w > 0, res["h"], h)
        res["old_floor"] |= below & (res["h"] < hi - 0.5) & ~lake   # the dry bed between today's shore and the high stand
        hn = res["h"]
        zone = ndi.binary_dilation(basin, iterations=40) & ~lake
        # a strandline survives only where the ground holds it: not on cliffs (over bench_max_deg the waves cut no
        # bench that lasts), not on the flat floor (nothing to cut), and broken where gullies and fans have since crossed it
        Sz = np.degrees(np.arctan(np.hypot(*np.gradient(ndi.gaussian_filter(h, 2), float(dx)))))
        from studies.relief.common import fbm
        yy_, xx_ = np.mgrid[:h.shape[0], :h.shape[1]]
        gaps = fbm(x0 + (xx_ + 0.5) * dx, z0 + (yy_ + 0.5) * dx, 800.0, 100.0, 2.0, 7301) > c["bench_gap"]
        zone &= (Sz > c["bench_min_deg"]) & (Sz < c["bench_max_deg"]) & ~gaps
        for s_lv in stands:
            if s_lv - lv < 1.5:
                continue
            hn = bench(hn, zone, s_lv, c)
            band = zone & (np.abs(hn - s_lv) < 0.6)
            res["shoreline"][band] = np.uint8(1 + stands.index(s_lv))
        res["h"] = hn
        S = np.degrees(np.arctan(np.hypot(*np.gradient(hn, float(dx)))))
        flat_floor = pool(hn, basin | zone, deep, lf + c["flat_above_m"]) & (S < c["flat_slope_deg"])
        # salt crust on the flat floor of the flood zone; its steeper inner shore is mud and gravel (the white is patchy)
        salt = ((flood & (S < c["crust_slope_deg"])) | flat_floor) & ~lake
        res["mud_flat"] |= flood & ~salt & ~lake
        res["salt_flat"] |= salt
        res["mud_flat"] |= (lake & ~pool(hn, basin, deep, lw))      # wet in winter and spring, cracked mud by late summer
        res["lake"] |= lake
        res["basin"] |= basin
        res["surf"] = np.where(lake, lv, np.where(basin & ~lake, hn, res["surf"]))
        # floor under today's lake: the 64 m floor, unchanged; the rest of the old lake bed is dry ground now
        wd = wind_from(float(lat[deep]))
        dune, H = lunette(hn, salt | (lake & ~pool(hn, basin, deep, lw)), lake, dx, wd, c, salt=float(k))
        res["lunette"] = np.maximum(res["lunette"], dune)
        rep = dict(seed=[sx, sy], catchment_km2=round(cm["catch_km2"], 1), catchment_top_m=round(cm["catch_top"]),
                   catchment_rain_m=round(cm["catch_rain"], 3), catchment_runoff_m=round(cm["catch_runoff"], 4),
                   inflow_m3_yr=round(V), lake_rain_m=round(cm["rain_lake"], 3), lake_temp_c=round(T, 1),
                   evaporation_m=round(evap, 2), level_64m=round(top, 1), level_m=round(lv, 1), depth_m=round(lv - h[deep], 1), playa=bool(playa),
                   area_km2=round(lake.sum() * dx * dx / 1e6, 3), lake64_km2=round(cm["lake64_km2"], 2),
                   flood_km2=round(flood.sum() * dx * dx / 1e6, 3), salt_flat_km2=round(salt.sum() * dx * dx / 1e6, 3),
                   lake_over_catchment=round(lake.sum() * dx * dx / 1e6 / cm["catch_km2"], 4), overflow_m3_yr=round(over),
                   shorelines_m=[round(s, 1) for s in stands], wind_from_deg=round(wd), lunette_crest_m=round(H, 1),
                   lunette_km2=round(float((dune > 0.5).sum()) * dx * dx / 1e6, 3))
        report.append(rep)
        log(json.dumps(rep))
    res["h"] = res["h"] + res["lunette"]
    res["gypsum"] = res["lunette"] > 0.5                                  # kept for older readers; the dune is clay and sand, grassed
    name = Path(tile).stem.replace("L1_", "")
    OUT.mkdir(parents=True, exist_ok=True)
    out = Path(out or OUT / f"{name}_lakes.npz")
    np.savez_compressed(out, dx=dx, x0=x0, z0=z0, **{k: (v.astype(np.float32) if v.dtype == np.float64 else v) for k, v in res.items()})
    out.with_suffix(".json").write_text(json.dumps(report, indent=1))
    return report


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    run(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
