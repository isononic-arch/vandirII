"""East at 8 m (PROPOSAL, iteration 7): the calls sim/region.py makes behind the `region.east_*` switches, and a command line.

    python3 -m sim.east8 east_dry                     # a tile named under region.tiles -> out/region/L1_east_dry.npz
    python3 -m sim.east8 east_dry --resume sea        # redo everything after the sea-level cycle (minutes, not half an hour)
    python3 -m sim.east8 24,40,-12,4 mybox            # any box, x0,x1,y0,y1 in world km
    VANDIR_SET="region.east_transfer=false,region.east_karst=false,region.east_crater=false,region.east_dry_lakes=false" \
    VANDIR_TAG=_A python3 -m sim.east8 east_dry --resume sea      # the same tile with our kernel's relief only (recipe A)

Each step acts only on the lands listed in config/east.yaml (East); a box with none of them comes back unchanged.
- transfer   fine relief from real dry places where the recipe weight says so (sim/transfer.py)
- karst      dolines, sinking streams, dry valleys, poljes on limestone (sim/karst.py)
- crater     the crater at spot B (sim/crater.py)
- dry_lakes  after the water is routed: a closed hollow in dry country holds only the water its catchment supplies,
             and a closed hollow on limestone drains underground (its floor stays dry)
"""

from __future__ import annotations

import sys
import time

import numpy as np
from scipy import ndimage as ndi

from sim import crater as cr
from sim import karst as ks
from sim import transfer as tr
from sim.transfer import CFG


def _origin(w, W, dx):
    return (int((w.z0 - W.grid.z0) // dx), int((w.x0 - W.grid.x0) // dx))


def _east(w, ocean):
    lands = list(w.lands)
    ids = [lands.index(n) for n in CFG["lands"] if n in lands]
    return np.isin(w.land_id, ids) & ~ocean


def _rec(stats, key, **kw):
    if stats is not None:
        stats.setdefault("east", {})[key] = kw


def transfer(h, sed, ocean, w, W, box, dx, icerec, stats=None, log=print):
    if not _east(w, ocean).any():
        return h, sed, icerec
    hn, sn, rec = tr.apply(h, sed, ocean, w, W.l0, box, dx, _origin(w, W, dx), log=log, stats=stats)
    return hn, sn, {**icerec, **rec}


def karst(h, sed, ocean, w, W, box, dx, icerec, stats=None, log=print):
    east = _east(w, ocean)
    if not east.any():
        return h, sed, icerec
    t0 = time.time()
    kc = CFG["karst"]
    co = tr.Coarse(W.l0, box, dx)
    names = tr.unit_names(W.l0, w)
    lime_ids = [names.index(n) for n in kc["units"] if n in names]
    units64 = co.fine("units", 0).astype(np.int64)
    lime64 = (np.isin(units64, lime_ids) & east).astype(np.float64)
    lime64 = ndi.gaussian_filter(lime64, 48.0 / dx)                 # the 64 m contact as a 100 m wide band, not 64 m steps
    h64 = tr.lowpass_land(co.fine("h"), ~ocean, 100.0, dx)
    gy, gx = np.gradient(h64, dx)
    slope = np.degrees(np.arctan(np.hypot(gx, gy)))
    rain = co.fine("rain", 1)
    runoff = co.fine(W.l0["runoff"].astype(np.float64), 1) * w.runoff_share
    area64 = np.clip(co.fine(W.l0["q"].astype(np.float64), 1), 0, None) / np.maximum(runoff, 0.05) / 1e6
    lime8_now = (np.isin(w.rock(h - sed), lime_ids) & east).astype(np.float64)
    # no karst on the crater: its walls and floor are fresh breccia and its ejecta blanket is young rubble (Meteor
    # Crater sits on Kaibab limestone, yet neither it nor its apron holds a doline)
    young = np.zeros(h.shape, bool)
    if "east_crater" in icerec:
        young |= np.asarray(icerec["east_crater"], bool)
    if "east_ejecta" in icerec:
        young |= np.asarray(icerec["east_ejecta"], np.float64) > 0.5
    if young.any():
        young = ndi.binary_dilation(young, iterations=int(round(40.0 / dx)))
        lime8_now = np.where(young, 0.0, lime8_now)
    dens = ks.doline_density(np.minimum(lime64, ndi.gaussian_filter(lime8_now, 16.0 / dx)), slope, rain, area64)   # 8 m rock too
    dens = np.where(young, 0.0, dens)
    xs, zs, dd, dep = ks.place_dolines(dens, float(box[0]), float(box[2]), dx)
    h, sed, dol = ks.carve_bowls(h, sed, float(box[0]), float(box[2]), dx, xs, zs, dd, dep)
    # streams sinking at the limestone contact, read on the 8 m rock and the 8 m drainage
    lime8 = (np.isin(w.rock(h - sed), lime_ids) & east & ~young).astype(np.float64)
    A, recv = tr.drainage_area(h, ocean, dx, _origin(w, W, dx))
    h, sed, ponor, dry = ks.sinking_streams(h, sed, lime8, (A, recv), runoff, dx)
    pol, found = ks.poljes(h, lime8, ocean, dx)
    if found:                                                       # the ground holds a polje: its floor is a flat soil plain
        from sim.finetools import fill
        out = ocean.copy()
        out[0], out[-1], out[:, 0], out[:, -1] = True, True, True, True
        lev = fill(np.where(ocean, np.minimum(h, 0), h), out)
        floor = pol & (lev - h > 0.5)
        sed = np.where(floor, sed + (lev - 2.0 - h).clip(0), sed).astype(np.float32)
        h = np.where(floor, np.maximum(h, lev - 2.0), h)
    inside = (xs >= box[0]) & (xs < box[1]) & (zs >= box[2]) & (zs < box[3])
    lime_km2 = float((lime8 > 0.5).sum()) * dx * dx / 1e6
    _rec(stats, "karst", seconds=round(time.time() - t0, 1), dolines=int(inside.sum()), limestone_km2=round(lime_km2, 2),
         ponors=int(ponor.sum()), dry_valley_km=round(float(dry.sum()) * dx / 1000.0, 1), poljes=found)
    log(f"  karst: {int(inside.sum())} dolines on {lime_km2:.1f} km2 of limestone, {int(ponor.sum())} ponors, poljes {found}")
    rec = dict(east_dolines=np.c_[xs, zs, dd, dep].astype(np.float32), east_doline=dol, east_ponor=ponor, east_dry_valley=dry,
               east_polje=pol)
    return h, sed, {**icerec, **rec}


def causes(h, icerec, lake_level):
    """Dolines, swallow holes and the crater are closed hollows WITH a cause: listed in the pass's lake-level record at
    the height of their own ground (so they hold no water), which keeps the pass's last clean-up (sim/region.clean_up,
    which fills hollows without a cause) from filling them. The dry-lake step then keeps them dry."""
    m = np.zeros(h.shape, bool)
    for k in ("east_doline", "east_crater"):
        if k in icerec:
            m |= np.asarray(icerec[k], bool)
    if "east_ponor" in icerec:
        m |= ndi.binary_dilation(np.asarray(icerec["east_ponor"], bool), iterations=6)
    if not m.any():
        return lake_level
    ll = np.full(h.shape, np.nan) if lake_level is None else np.array(lake_level, np.float64)
    return np.where(m & ~np.isfinite(ll), h, ll)


def age_crater(h, sed, ocean, w, W, box, dx, rec, log=print):
    """PROPOSAL (the lead's ruling, 19 December): the fresh crater aged by our own kernel for crater.age_kyr in a window
    round it (the regional pass's 8 m settings, wavelengths over 250 m held to the start, an open rim, draws keyed on
    world position), so the rim gullies, wall talus and the floor's fill come from the process, and whatever drains at
    the crater finds its own way. Returns h, sed."""
    c = CFG["crater"]
    a0, a1, b0, b1 = rec["window"]
    sl = (slice(a0, a1), slice(b0, b1))
    co = tr.Coarse(W.l0, box, dx)
    names = tr.unit_names(W.l0, w)
    runoff = co.fine(W.l0["runoff"].astype(np.float64), 1) * w.runoff_share
    area64 = np.clip(co.fine(W.l0["q"].astype(np.float64), 1), 0, None) / np.maximum(runoff, 0.05) / 1e6
    rock = w.rock(h - sed)
    K, _ = w.erodibility(rock)
    X, Y = co.world_xy(h.shape)
    Sc = tr.slope_limit_8m(rock, names, X, Y)
    o = _origin(w, W, dx)
    years = float(c.get("age_kyr_engine", c["age_kyr"])) * 1e3
    hw, sw, _ = tr.unify(h[sl], sed[sl], ocean[sl], np.asarray(K)[sl], np.asarray(Sc)[sl], runoff[sl].astype(np.float32),
                         area64[sl], dx, years, (o[0] + a0, o[1] + b0), 911, log=log, kd=float(c["kd_m2yr"]))
    hn, sn = np.array(h, np.float64), np.array(sed, np.float32)
    # the window's edge eases back to the ground outside over 300 m, so the aged window leaves no step
    ny, nx = hw.shape
    e = np.minimum.outer(np.minimum(np.arange(ny), ny - 1 - np.arange(ny)), np.minimum(np.arange(nx), nx - 1 - np.arange(nx))) * dx
    f = np.clip(e / 300.0, 0, 1)
    hn[sl] = h[sl] + f * (hw - h[sl])
    sn[sl] = (sed[sl] + f * (sw - sed[sl])).astype(np.float32)
    return hn, sn


def crater(h, sed, ocean, w, W, box, dx, icerec, stats=None, log=print):
    t0 = time.time()
    kernel = CFG["crater"].get("age_engine", "stamp") == "kernel"
    hn, sn, rec = cr.stamp(h, sed, ocean, float(box[0]), float(box[2]), dx, fresh=kernel)
    if not rec:
        return h, sed, icerec
    if kernel:
        hn, sn = age_crater(hn, sn, ocean, w, W, box, dx, rec, log=log)
        inner = rec["crater"] & (np.hypot(*np.subtract(np.indices(h.shape), np.reshape(rec["centre_rc"], (2, 1, 1)))) * dx
                                 < 0.5 * float(CFG["crater"]["diameter_m"]) / 2)
        low = float(hn[inner].min()) if inner.any() else 0.0
        rec["playa"] = inner & (hn < low + 0.5)
        rec["floor_level"] = low
    _rec(stats, "crater", seconds=round(time.time() - t0, 1), floor_level_m=round(rec["floor_level"], 1),
         playa_km2=round(float(rec["playa"].sum()) * dx * dx / 1e6, 3))
    log(f"  crater stamped; floor {rec['floor_level']:.0f} m, playa {rec['playa'].sum() * dx * dx / 1e6:.3f} km2")
    return hn, sn, {**icerec, "east_crater": rec["crater"], "east_ejecta": rec["ejecta"], "east_playa": rec["playa"]}


def dry_lakes(h, sed, surf, q, ocean, w, W, box, dx, icerec, stats=None, log=print):
    """A closed hollow in dry country holds only the water its catchment supplies: lowered from its spill level until
    its area x (evaporation - rain) equals what flows in. On limestone the water sinks: the floor stays dry. The crater
    keeps the pond its own water balance allows (sim/crater.water_balance)."""
    from sim.climate import sea_level_temperature
    east = _east(w, ocean)
    if not east.any():
        return h, sed, surf, icerec
    t0 = time.time()
    co = tr.Coarse(W.l0, box, dx)
    rain = co.fine("rain", 1)
    h = np.array(h, np.float64)
    sed = np.array(sed, np.float32)
    temp = sea_level_temperature(w.lat) - 6.0 * np.maximum(h, 0.0) / 1000.0
    names = tr.unit_names(W.l0, w)
    lime_ids = [names.index(n) for n in CFG["karst"]["units"] if n in names]
    lime = np.isin(w.rock(h), lime_ids)
    wet = (surf > h + 0.01) & east
    lab, n = ndi.label(wet, np.ones((3, 3)))
    surf = np.array(surf, np.float64)
    kept_km2 = dried_km2 = lowered = filled_km2 = 0.0
    crater_mask = icerec.get("east_crater")
    dl = CFG["dry_lakes"]
    survivors = []
    pan = np.zeros(h.shape, bool)
    pond = np.zeros(h.shape, bool)
    c = CFG["crater"]
    for i, sl in enumerate(ndi.find_objects(lab), start=1):
        m = lab[sl] == i
        hh, ss = h[sl][m], surf[sl][m]
        area = m.sum() * dx * dx
        on_crater = crater_mask is not None and crater_mask[sl][m].mean() > 0.5
        on_lime = bool(lime[sl][m].mean() > 0.5)
        if on_crater:
            inside_km2 = crater_mask.sum() * dx * dx / 1e6
            allowed, _ = cr.water_balance(float(rain[sl][m].mean()), float(temp[sl][m].mean()), inside_km2)
        elif on_lime:
            allowed = 0.0                                          # karst: the water goes down the joints
        else:
            inflow = float(q[sl][m].max())                         # m3/yr reaching the hollow (its outlet cell carries it all)
            evap = float(c["evap_m"]) * (0.6 + 0.4 * float(temp[sl][m].mean()) / 15.0)
            loss = max(evap - float(rain[sl][m].mean()) + float(dl["seep_m"]), 0.05)
            allowed = inflow / loss
            if allowed < float(dl["min_pond_m2"]):                 # too little water for a lasting pond: a dry pan
                allowed = 0.0
            else:
                survivors.append(dict(x_km=round((box[0] + (sl[1].start + sl[1].stop) / 2 * dx) / 1000, 2),
                                      y_km=round((box[2] + (sl[0].start + sl[0].stop) / 2 * dx) / 1000, 2),
                                      inflow_ls=round(inflow / 3.156e4, 2), loss_m=round(loss, 2),
                                      pond_ha=round(min(allowed, area) / 1e4, 2), hollow_ha=round(area / 1e4, 2)))
        if allowed >= area:
            kept_km2 += area / 1e6
            continue
        order = np.sort(hh)
        k = int(allowed / (dx * dx))
        if k <= 0:
            new = hh
            dried_km2 += area / 1e6
            pm = np.zeros(m.shape, bool)
            pm[m] = True
            if not on_lime:                                        # off the limestone a hollow with no lasting water fills
                hb, sb = h[sl], sed[sl]                            # with silt to its spill level (the lead's review): no
                fillz = np.where(pm, np.maximum(hb, surf[sl]), hb)          # closed hollow survives
                sb += np.maximum(fillz - hb, 0).astype(np.float32)
                h[sl], sed[sl] = fillz, sb
                filled_km2 += area / 1e6
            else:
                pan[sl] |= pm
        else:
            level = order[min(k, len(order) - 1)]
            new = np.where(hh < level, level, hh)
            lowered += area / 1e6
            if on_crater:                                          # the crater's pond is seasonal (dry in summer): kept as
                pm = np.zeros(m.shape, bool)                       # a mask on a dry playa, not drawn as standing water
                pm[m] = hh < level
                pond[sl] |= pm
                new = hh
        blk = surf[sl]
        blk[m] = np.minimum(ss, new)
        surf[sl] = blk
    _rec(stats, "dry_lakes", seconds=round(time.time() - t0, 1), kept_km2=round(kept_km2, 3), dried_km2=round(dried_km2, 3),
         lowered_km2=round(lowered, 3), crater_pond_km2=round(float(pond.sum()) * dx * dx / 1e6, 4), ponds=survivors,
         pans_km2=round(float(pan.sum()) * dx * dx / 1e6, 3), silted_km2=round(filled_km2, 3))
    log(f"  dry lakes: kept {kept_km2:.2f} km2, dried {dried_km2:.2f}, lowered {lowered:.2f}; crater pond {pond.sum() * dx * dx / 1e4:.1f} ha")
    surf = np.where(h > surf, h, surf)
    return h, sed, surf, {**icerec, "east_pond": pond, "east_pan": pan}


if __name__ == "__main__":
    from sim import region
    from sim.tectonics import load_config
    args = sys.argv[1:]
    kw = {}
    for flag in ("--resume", "--stop"):
        if flag in args:
            i = args.index(flag)
            kw[flag[2:]] = args[i + 1]
            del args[i: i + 2]
    if not args:
        sys.exit(__doc__)
    cfg = load_config()
    spec = args[0]
    name = args[1] if len(args) > 1 else spec
    print(region.run(name, region.tile_box(cfg, spec), cfg, **kw))
