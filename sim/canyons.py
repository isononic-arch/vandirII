"""Limestone canyons at 8 m: barrancs, calas and wieds cut at a low sea and backfilled (PROPOSAL, 19 December).

Real limestone platforms in a dry climate (Menorca's Migjorn, Mallorca's south-east, Malta's south-east) carry few,
deep, winding canyons with flat floors, ending in drowned coves (calas), on a plateau that stays nearly flat. The
cause is their history, and this step follows it in nature's order:

1. Incision at a low sea. With the sea about 100 m lower (the glacial lowstands), streams cut down to it. Limestone
   swallows the rain, so only streams with a large catchment flow often enough to cut: channels start at a high
   threshold area, which gives few deep canyons and leaves the plateau between them uncut. A channel planes a floor
   as wide as its flood flow swings (growing with catchment), and the walls fail back to the angle the beds hold.
   The flow is routed on the ground plus a gentle wander of 100 to 300 m (joints and old channel bends steering it),
   which is never added to the ground itself, so channels wind without crumpling the plateau.
2. Backfill. The sea rises to today's level and the canyon floors fill with sediment graded up from the mouth: the
   floors become flat, and the lower canyons, cut below today's sea, stay drowned as calas.
3. Walls. The rock fabric's cliff bands (sim/fabric.py, walls only) on the canyon sides, the limestone's beds as steps.

    python3 -m sim.canyons TILE.npz [OUT.npz]       # an 8 m tile (sim/region.py layout) -> out/fabric/<tile>_canyons.npz
    python3 -m sim.canyons TILE.npz --profile dry_inland   # dry inland gorges: graded from where each leaves the limestone

Settings: `canyons:` in config/fabric.yaml. Off by default; nothing here touches the 64 m map.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

from sim import fabric

ROOT = Path(__file__).resolve().parent.parent


def route(z, sea, dx):
    """Receivers, drainage area (m2) and the filled surface, by the ice step's priority-flood router (sim/ice.c)."""
    from sim import ice
    zz = np.ascontiguousarray(np.where(sea, np.minimum(z, z[sea].max() if sea.any() else 0), z), np.float64)
    zf, recv, order, dist = ice.route(zz, dx, eps=1e-4)
    N = z.size
    Q, W = np.zeros(N), np.zeros(N)
    ice._lib().ice_balance(order, np.ascontiguousarray(recv, np.int32), np.ones(N), np.zeros(N, np.uint8), Q, W, N, float(dx), 1.0, 1.0, 0.3)
    return recv.ravel(), Q.reshape(z.shape), zf, dist


def cut(h, lime, sea0, dx, X, Y, c, log=print):
    """Step 1: incision at the low sea. Returns the incised ground and the channel mask."""
    g = c["incise"]
    low = c["low_sea_m"]
    z = h.astype(np.float64).copy()
    sea = z < low                                         # the lowstand sea: today's shelf is land
    salt = fabric.salt_of("canyons")
    wander = g["wander_m"] * fabric.warped_noise(X, Y, g["wander_wl_m"], salt, 2)
    tan_wall = np.tan(np.deg2rad(c["wall_deg"]))
    keep = ~lime | sea
    A = np.zeros(h.shape)
    for it in range(g["steps"]):
        recv, A, zf, dist = route(z + wander * lime, sea, dx)
        r = recv
        zd = np.where(r >= 0, zf.ravel()[np.maximum(r, 0)], zf.ravel()).reshape(z.shape)
        S = np.clip((zf - zd) / np.maximum(dist, dx), 0, 1)
        ch = lime & ~sea & (A >= g["a_start_m2"])
        E = g["k"] * np.sqrt(np.maximum(A - g["a_start_m2"], 0)) * S * ch
        E = np.minimum(E, np.clip(zf - zd, 0, None) * 0.9)          # never below the cell it drains to
        z = z - E
        # the floor: a channel planes as wide as its floods swing, wider with catchment
        wch = np.clip(g["floor_m"][0] + (g["floor_m"][1] - g["floor_m"][0]) * np.log10(np.maximum(A, 1) / g["a_start_m2"]) / 2.0,
                      g["floor_m"][0], g["floor_m"][1])
        dch, (iy, ix) = ndi.distance_transform_edt(~ch, return_indices=True)
        dch = dch * dx
        zc = z[iy, ix]
        plane = lime & ~sea & (dch < 0.5 * wch[iy, ix]) & (z > zc)
        z = np.where(plane, zc + 0.02 * dch, z)
        # walls fail back to the angle the beds hold
        z = fabric.trim(z, tan_wall, dx, keep, iters=8)
    return z, A >= g["a_start_m2"]


def graded(h, lime, sea0, dx, X, Y, c, log=print):
    """Step 1, second form: the drainage tree grown from the lowstand coast inward (a flood order on the ground plus a
    meander-scale wander: winding, branching paths with no flats), each channel lowered to its steady-state profile
    from the lowstand base (stream power: slope = ks x area^-theta, Hack's and Flint's law), its floor planed and its
    walls failed back. Returns the incised ground and the channel mask."""
    g = c["graded"]
    low = c["low_sea_m"]
    z = h.astype(np.float64).copy()
    sea = z < low
    salt = fabric.salt_of("canyons")
    wander = g["wander_m"] * fabric.warped_noise(X, Y, g["wander_wl_m"], salt, 2)
    zroute = z + wander * lime
    if g.get("corridor_m"):
        # incised meanders: within a corridor either side of the old valley line the floor is levelled to the line's
        # height and a meander-scale wander steers the flow, so the new course winds inside its valley
        _, A0, zf0, _ = route(z, sea, dx)
        line = lime & ~sea & (A0 >= g["a_start_m2"])
        if line.any():
            dv, (iy, ix) = ndi.distance_transform_edt(~line, return_indices=True)
            cw = g["corridor_wander_m"] * fabric.warped_noise(X, Y, g["corridor_wl_m"], salt + 7, 2)
            inside = lime & (dv * dx < g["corridor_m"])
            zroute = np.where(inside, np.minimum(zf0[iy, ix], z) + cw, zroute)
    recv, A, zf, dist = route(zroute, sea, dx)
    order = np.argsort(zf, axis=None, kind="stable")              # downstream first
    ch = (lime & ~sea & (A >= g["a_start_m2"])).ravel()
    zfl = np.full(z.size, np.inf)
    zr = z.ravel()
    dr = dist.ravel()
    Ar = A.ravel()
    chi = np.zeros(z.size)
    net = np.full(z.size, -1, np.int64)
    nbase = np.zeros(z.size)
    for i in order:                                            # the floor rises from the base along the tree
        r = recv[i]
        if not ch[i]:
            continue
        if r >= 0 and np.isfinite(zfl[r]):
            base = zfl[r]
        elif c.get("base") == "exit":
            base = min(zf.ravel()[r], zr[r]) if r >= 0 else zr[i]   # where it leaves the limestone (or the tile): kept
        else:
            base = low
        zfl[i] = base + g["ks"] * Ar[i] ** (-g["theta"]) * max(dr[i], dx)
        if g.get("fit"):
            st = r >= 0 and np.isfinite(zfl[r])
            chi[i] = (chi[r] if st else 0.0) + Ar[i] ** (-g["theta"]) * max(dr[i], dx)
            net[i] = net[r] if st else i
            if not st:
                nbase[i] = base
    if g.get("fit"):
        # each network's steepness fitted so its steady-state (concave) profile meets the ground at its channel heads
        # (the chi method of river-profile studies): the cut tapers to nothing at the heads and at the exit
        on = np.isfinite(zfl)
        donors = np.zeros(z.size, np.int64)
        np.add.at(donors, recv[on & (recv >= 0)], 1)
        heads = on & (donors == 0)
        ksn = {}
        for n_ in np.unique(net[heads]):
            hh = heads & (net == n_)
            ksn[n_] = float(np.median((zr[hh] - nbase[n_]) / np.maximum(chi[hh], 1e-9)))
        for n_, k in ksn.items():
            m = on & (net == n_)
            zfl[m] = nbase[n_] + max(k, 0.0) * chi[m]
        taper = np.clip(np.log10(np.maximum(Ar, 1.0) / g["a_start_m2"]) / g.get("taper_decades", 1.0), 0, 1)
        zfl = np.where(on, zr - np.clip(zr - zfl, 0, None) * taper, zfl)
    zfl = zfl.reshape(z.shape)
    chm = ch.reshape(z.shape) & (zfl < z)
    z = np.where(chm, zfl, z)
    wch = np.clip(g["floor_m"][0] + (g["floor_m"][1] - g["floor_m"][0]) * np.log10(np.maximum(A, 1) / g["a_start_m2"]) / 2.0,
                  g["floor_m"][0], g["floor_m"][1])
    dch, (iy, ix) = ndi.distance_transform_edt(~chm, return_indices=True)
    dch = dch * dx
    zc = z[iy, ix]
    plane = lime & ~sea & (dch < 0.5 * wch[iy, ix]) & (z > zc)
    z = np.where(plane, zc + 0.01 * dch, z)
    keep = ~lime | sea
    z = fabric.trim(z, np.tan(np.deg2rad(c["wall_deg"])), dx, keep, iters=40)
    return z, chm


def backfill(h0, z, lime, ch, dx, c, sea0):
    """Step 2: the sea rises to today's level; canyon floors fill graded up from the mouth (flat floors, calas)."""
    b = c["backfill"]
    # distance inland from today's shore (the tile's own sea before any canyon): a graded fill rising gently inland
    floor = lime & (h0 - z > b["min_cut_m"])
    dist = ndi.distance_transform_edt(~sea0) * dx
    graded = b["mouth_m"] + b["grade"] * dist
    fill = floor & (z < graded)
    out = np.where(fill, np.minimum(graded, h0), z)
    # calas: the lower canyons stay drowned where their floor lay well below today's sea before the fill
    cala = floor & (z < -b["cala_depth_m"]) & (dist < b["cala_len_m"])
    out = np.where(cala, z + b["cala_fill_m"], out)
    return out, fill


def apply(d, c=None, log=print, names=None):
    c = c or fabric.load_cfg()["canyons"]
    t0 = time.time()
    h = d["h"].astype(np.float64)
    dx = float(d["dx"])
    ny, nx = h.shape
    X, Y = np.meshgrid(float(d["x0"]) + (np.arange(nx) + 0.5) * dx, float(d["z0"]) + (np.arange(ny) + 0.5) * dx)
    names = names or list(yaml.safe_load(open(ROOT / "config" / "planet.yaml"))["rock"]["units"])
    lime = np.isin(d["units"], [names.index(n) for n in c["rocks"] if n in names])
    lime = ndi.binary_closing(ndi.maximum_filter(lime, 5), iterations=2)
    sea0 = d["ocean"].astype(bool)
    lime = lime & (h > c["low_sea_m"])
    z, ch = (graded if c.get("mode") == "graded" else cut)(h, lime, sea0, dx, X, Y, c, log)
    if c["backfill"].get("enabled", True):
        out, fill = backfill(h, z, lime, ch, dx, c, sea0)
    else:
        out, fill = z, np.zeros(h.shape, bool)
    # nothing above the ground before; today's land that was not limestone untouched
    out = np.where(lime, np.minimum(out, h), h)
    stats = dict(seconds=round(time.time() - t0, 1), lime_km2=round(float((lime & ~sea0).sum() * dx * dx / 1e6), 2),
                 cut_mean_m=round(float((h - z)[lime & ~sea0].mean()), 2), fill_km2=round(float(fill.sum() * dx * dx / 1e6), 2))
    return out.astype(np.float32), dict(cut=(h - z).astype(np.float32), fill=fill), stats


def on_tile(h, sed, ocean, w, W, box, dx, icerec, stats=None, log=print, profile="dry_inland"):
    """The hook form a region pass calls (the East session's finish block: after the crater, before karst): the
    tile's ground and cover in, the canyon cut out. Loose cover goes first where the ground is cut, then bedrock."""
    from sim.transfer import unit_names
    c = merged(fabric.load_cfg()["canyons"], profile)
    d = dict(h=h, dx=np.array(dx), x0=np.array(float(box[0])), z0=np.array(float(box[2])),
             units=w.rock(h - sed), ocean=np.asarray(ocean, bool))
    out, f, st = apply(d, c, log, names=unit_names(W.l0, w))
    cut = np.clip(h - out, 0, None)
    sed = np.clip(sed - cut, 0, None).astype(sed.dtype)
    if stats is not None:
        stats["canyons"] = st
    log(f"  canyons ({profile}): {json.dumps(st)}")
    return out.astype(np.float64), sed, {**icerec, "canyon_cut": f["cut"]}


def merged(c, profile=None):
    """The canyons settings with a named profile laid over them (nested dicts merged key by key)."""
    def lay(a, b):
        return {k: lay(a[k], v) if isinstance(v, dict) and isinstance(a.get(k), dict) else v for k, v in {**a, **b}.items()}
    c = {k: v for k, v in c.items() if k != "profiles"} if not profile else lay(c, c["profiles"][profile])
    return c


def run_file(src, dst=None, log=print, profile=None):
    d = dict(np.load(src))
    c = merged(fabric.load_cfg()["canyons"], profile)
    out, f, stats = apply(d, c, log)
    d["h_before_canyons"] = d["h"]
    d["h"] = out
    d["ocean"] = d["ocean"] | (out <= 0) & (d["h_before_canyons"] <= 0.5) | ((out <= -0.5) & ~d["ocean"])
    if "surf" in d:
        d["surf"] = np.maximum(d["surf"], out).astype(np.float32)
    d["canyon_cut"] = f["cut"]
    dst = Path(dst) if dst else fabric.OUT / (Path(src).stem + "_canyons" + (f"_{profile}" if profile else "") + ".npz")
    dst.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(dst, **d)
    dst.with_suffix(".json").write_text(json.dumps(stats, indent=1))
    log(json.dumps(stats))
    return dst


if __name__ == "__main__":
    a = sys.argv[1:]
    prof = None
    if "--profile" in a:
        i = a.index("--profile")
        prof = a[i + 1]
        del a[i: i + 2]
    run_file(a[0], a[1] if len(a) > 1 else None, profile=prof)
