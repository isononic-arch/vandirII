"""Lava ages as a surface on an 8 m tile (PROPOSAL, 19 December 2026; checklist 1.26, interest plan module I).

    python3 -m sim.lava_age TILE.npz [GROUND.npz]   ->  out/southwest/<tile>_lava.npz (+ .json)

GROUND, when given, is a file with a changed `h` on the same grid (the salt-lake step's output); it is worked on in
place of the tile's own ground.

The map's eruption record (`volcanoes` in config/planet.yaml) gives one age per volcano. A real volcano's surface is a
patchwork of flows, young ones lying over old. The rule here (config/southwest.yaml `lava_age`, a proposal):

1. Flows. Each volcano's built pile (sim.tectonics.World, warped as the map is) is seeded with flows, more of them high
   on the pile. Each flow runs down the steepest way on the smoothed ground for a drawn length and width, and gets an age
   drawn in log-age between the volcano's age and end_share of it (the active field runs on to historic flows). Painted
   oldest first, so the youngest flow at each cell is the surface age.
2. Forms. Each flow adds its thickness with steep fronts and margins, levees and a sunk channel in its upper part, and
   a'a rubble or pahoehoe tumuli by slope. Forms are rounded and their roughness fades with age and rain.
3. Gullies. The 8 m pass gullied all ground alike. On each flow only the share d = 1 - exp(-age / tau) of that cut
   detail is kept (tau shorter in wetter ground), over the ground smoothed under it: young flows are smooth and uncut,
   old ones carry the full 8 m gully network. Big valleys, lakes and the shore keep their 8 m form.

Writes h (new ground), age_ka (surface age, NaN off volcanic ground), surface (0 not volcanic, 1 fresh a'a, 2 fresh
pahoehoe, 3 lichen-grey, 4 patchy soil, 5 soiled, 6 deeply weathered), flow_id, thick_m.
"""
from __future__ import annotations

import json
import sys
import zlib
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parent.parent
CFG = ROOT / "config" / "southwest.yaml"
OUT = ROOT / "out" / "southwest"


def load_cfg():
    return yaml.safe_load(CFG.read_text())


def rng_for(*parts):
    return np.random.default_rng(zlib.crc32("/".join(map(str, parts)).encode()))


def piles(box_km, land, dx_out, shape, x0, z0):
    """Each volcano's built height on the tile grid (m), from the map's design at 64 m, warped as the map is."""
    from sim.tectonics import World
    w = World(64, box=box_km)
    lands = {v["name"]: v.get("land") for v in w.cfg.get("volcanoes", [])}
    out = []
    for v in w.vol:
        if v.get("bank") or lands.get(v["name"]) != land:
            continue
        rise = np.zeros((w.ny, w.nx), np.float32)
        rise[v["sl"]] = np.clip(v["rise"], 0, None)
        if rise.max() < 5:
            continue
        # onto the tile grid: tile cell centres in metres
        ys = (z0 + (np.arange(shape[0]) + 0.5) * dx_out - w.z0) / 64.0 - 0.5
        xs = (x0 + (np.arange(shape[1]) + 0.5) * dx_out - w.x0) / 64.0 - 0.5
        YY, XX = np.meshgrid(ys, xs, indexing="ij")
        r = ndi.map_coordinates(rise, [YY, XX], order=1, mode="constant", cval=0.0)
        out.append(dict(name=v["name"], age=v["age"] / 1e6, rise=r.astype(np.float32), top=float(rise.max())))
    return out


def trace(hs, r, c, n_max, dx):
    """Steepest-descent path on smoothed ground from (r, c), at most n_max steps; stops at a pit or the edge."""
    ny, nx = hs.shape
    path = [(r, c)]
    for _ in range(n_max):
        r0, r1, c0, c1 = max(r - 1, 0), min(r + 2, ny), max(c - 1, 0), min(c + 2, nx)
        win = hs[r0:r1, c0:c1]
        k = np.unravel_index(np.argmin(win), win.shape)
        rr, cc = r0 + k[0], c0 + k[1]
        if (rr, cc) == (r, c) or not (0 < rr < ny - 1 and 0 < cc < nx - 1):
            break
        r, c = rr, cc
        path.append((r, c))
    return np.array(path)


def path_dir(path):
    """Direction (radians, rows down) the first stretch of a flow path runs."""
    j = min(len(path) - 1, 12)
    return float(np.arctan2(path[j, 0] - path[0, 0], path[j, 1] - path[0, 1]))


def cone_shape(W, H, az, el, rng, dx, crater, crater_depth, d_breach=None):
    """One scoria cone as a small raster: oval along az (stretch el), a crisp rim round a crater crater x W across and
    crater_depth x H deep (Wood 1980), outer flanks at the cinder angle, optionally breached towards d_breach."""
    R = int(el * W / 2 / dx) + 2
    yy, xx = np.mgrid[-R:R + 1, -R:R + 1].astype(np.float64)
    u = (xx * np.cos(az) + yy * np.sin(az)) / el
    v = -xx * np.sin(az) + yy * np.cos(az)
    th = np.arctan2(v, u)
    ph = rng.uniform(0, 2 * np.pi, 2)
    rr = np.hypot(u, v) * dx / (W / 2) / (1 + 0.07 * np.sin(3 * th + ph[0]))
    lop = 1 + 0.15 * np.cos(th - ph[1])                               # one side of the rim higher (ash piled downwind)
    inner = crater * (1 - 0.0)
    rim_w = 0.12                                                      # the rim crest: a narrow ridge, not a dome
    out = np.where(rr < inner, H * lop * (1 - crater_depth * (1 - (rr / inner) ** 2)),
                   H * lop * np.clip(1 - (rr - inner) / (1 - inner), 0, 1) ** 1.15)
    out = np.where((rr >= inner) & (rr < inner + rim_w), np.maximum(out, H * lop * (1 - 0.15 * (rr - inner) / rim_w)), out)
    if d_breach is not None:
        ang = np.abs((np.arctan2(yy, xx) - d_breach + np.pi) % (2 * np.pi) - np.pi)
        notch = np.clip(1 - ang / 0.45, 0, 1) * np.clip(1.05 - rr, 0, 1)
        out = out * (1 - 0.6 * notch)
    return np.where(rr < 1, out, 0.0), rr < 1


def fissure_cones(vols, h, hs, forms, age, fid, cone, dx, c, ok, x0, z0, log=print):
    """Rows of scoria cones along the active field's fissures (Timanfaya: about 25 cones in a row 18 km long; Montana
    Blanca, the Chinyero line on Tenerife). Each active pile's vents are the peaks of its built height; one or two fissures
    run through them, along the line joining its two highest peaks (or across the slope if it has one). Cones are
    strung along each fissure with gaps or overlaps of at most a third, many small and a few large."""
    cc = c["cones"]
    ny, nx = h.shape
    n_total = 0
    gyx = np.gradient(hs, float(dx))
    active = sorted([v for v in vols if v["age"] < c["active_myr"]], key=lambda v: -float(v["rise"].max()))[:cc.get("piles", 99)]
    for v in active:
        rise = ndi.gaussian_filter(v["rise"], 4)
        pk = (rise == ndi.maximum_filter(rise, size=int(2500 / dx))) & (rise > 0.5 * rise.max())
        peaks = sorted(np.argwhere(pk).tolist(), key=lambda p: -rise[p[0], p[1]])[:2]
        if not peaks:
            continue
        rng = rng_for("cones", v["name"])
        (r1, c1) = peaks[0]
        if len(peaks) > 1:
            az = np.arctan2(peaks[1][0] - r1, peaks[1][1] - c1)
        else:                                                         # one vent: the fissure runs across the slope
            az = np.arctan2(gyx[0][r1, c1], gyx[1][r1, c1]) + np.pi / 2
        n_fis = 1 + int(rng.uniform() < cc["second_fissure"])
        for fi in range(n_fis):
            off = 0.0 if fi == 0 else rng.choice([-1, 1]) * rng.uniform(0.8, 1.6) * 1000 / dx
            ar, ac = r1 + off * np.cos(az), c1 - off * np.sin(az)
            azf = az + rng.normal(0, 0.12)
            n = int(rng.integers(cc["per_fissure"][0], cc["per_fissure"][1] + 1))
            widths = np.clip(rng.lognormal(np.log(cc["width_m"][0]), cc["width_m"][1], n), cc["width_min_m"], cc["width_max_m"])
            rng.shuffle(widths)
            pos = 0.0
            sign = 1
            placed = []
            for i, W in enumerate(widths):
                if i:
                    step = 0.5 * (W + widths[i - 1]) * rng.uniform(cc["gap"][0], cc["gap"][1]) / dx
                    pos += step
                s_ = (pos * sign) if i % 2 == 0 else -pos
                r0 = int(round(ar + s_ * np.sin(azf) + rng.normal(0, 0.15) * W / dx))
                c0 = int(round(ac + s_ * np.cos(azf) + rng.normal(0, 0.15) * W / dx))
                placed.append((r0, c0, W))
            for r0, c0, W in placed:
                if not (0 <= r0 < ny and 0 <= c0 < nx) or not ok[r0, c0]:
                    continue
                a_ka = float(np.exp(rng.uniform(np.log(c["youngest_ka"]), np.log(cc["oldest_ka"]))))
                H = c["cone_h_ratio"] * W * np.exp(-a_ka / c["cone_decay_ka"])
                d_b = np.arctan2(-gyx[0][r0, c0], -gyx[1][r0, c0]) if rng.uniform() < cc["breached"] else None
                prof, m = cone_shape(W, H, azf, rng.uniform(1.0, 1.35), rng, dx, c["cone_crater"], c["cone_crater_depth"], d_b)
                R = prof.shape[0] // 2
                ra, rb, ca, cb = max(r0 - R, 0), min(r0 + R + 1, ny), max(c0 - R, 0), min(c0 + R + 1, nx)
                sub = (slice(ra - r0 + R, rb - r0 + R), slice(ca - c0 + R, cb - c0 + R))
                sl = (slice(ra, rb), slice(ca, cb))
                mm = m[sub] & ok[sl]
                forms[sl] = np.where(mm, np.maximum(forms[sl], prof[sub]), forms[sl])
                age[sl][mm] = a_ka
                fid[sl][mm] = -1
                cone[sl] |= mm
                n_total += 1
    log(f"{n_total} scoria cones on fissure rows")
    return n_total


def run(tile, ground=None, out=None, cfg=None, log=print):
    cfg = cfg or load_cfg()
    c = cfg["lava_age"]
    t = np.load(tile)
    dx, x0, z0 = int(t["dx"]), int(t["x0"]), int(t["z0"])
    h = (np.load(ground)["h"] if ground else t["h"]).astype(np.float64)
    oc = t["ocean"]
    water = (t["surf"] - t["h"] > 0.05) & ~oc
    if ground:
        g = np.load(ground)
        water = (g["lake"] | g["salt_flat"] | g["basin"]) if "basin" in g else water
    ny, nx = h.shape
    box = ((x0 - 3000) / 1000, (x0 + nx * dx + 3000) / 1000, (z0 - 3000) / 1000, (z0 + ny * dx + 3000) / 1000)
    rain = np.clip(t["rain"].astype(np.float64), 0.05, None)
    land = ~oc

    # ---- 1. flows
    vols = piles(box, "southwest", dx, h.shape, x0, z0)
    allages = [v["age"] for v in vols]
    young = min(allages) if allages else 0
    from studies.relief.common import fbm
    yy, xx = np.mgrid[:ny, :nx]
    X = x0 + (xx + 0.5) * dx
    Y = z0 + (yy + 0.5) * dx
    hs = ndi.gaussian_filter(h, 100.0 / dx)
    hr = hs + c["wander_m"] * fbm(X, Y, 600.0, 120.0, 2.0, 4103)     # lava finds its own way: paths wander, not ruled lines
    from studies.relief.common import pflood
    edge_out = oc.copy()
    edge_out[0], edge_out[-1], edge_out[:, 0], edge_out[:, -1] = True, True, True, True
    hr = pflood(hr, edge_out, dx, 1e-3)                               # ... ponding in hollows and spilling on, never stopping in a pit
    edge_n = c["pile_edge_m"] * (1 + fbm(X, Y, 1500.0, 150.0, 2.0, 4104))   # ragged pile edges: lobes, not a circle
    age = np.full(h.shape, np.nan, np.float32)
    fid = np.zeros(h.shape, np.int32)
    thick = np.zeros(h.shape, np.float32)
    forms = np.zeros(h.shape, np.float32)
    cone = np.zeros(h.shape, bool)
    aa_map = np.zeros(h.shape, bool)
    flows = []
    for v in vols:
        built = (v["rise"] > 5 + edge_n) & land & ~water
        if built.sum() == 0:
            continue
        if v["age"] >= c["active_myr"]:                               # a shield's oldest surface fills its whole pile; the active
            age[built & ~(age < v["age"] * 1e3)] = v["age"] * 1e3    # field shows only as its flows (tongues, not a painted disc)
        a_hi = v["age"] * 1e3
        a_lo = c["youngest_ka"] if v["age"] < c["active_myr"] else a_hi * c["end_share"]
        km2 = built.sum() * dx * dx / 1e6
        rng = rng_for("lava", v["name"], x0, z0)
        n = int(rng.poisson(c["flows_per_km2"] * km2 * (c["active_flow_boost"] if v["age"] < c["active_myr"] else 1.0)))
        p = (v["rise"] / max(v["rise"].max(), 1.0)).clip(0, 1) ** c["vent_bias"] * built
        if p.sum() <= 0 or n == 0:
            continue
        starts = rng.choice(h.size, size=n, p=(p / p.sum()).ravel())
        u = rng.uniform(0, 1, n) ** c["age_skew"]                   # skew < 1: fewer young flows
        ages = np.exp(np.log(a_lo) + u * (np.log(a_hi) - np.log(a_lo)))
        for s_, a in zip(starts, ages):
            flows.append(dict(vol=v["name"], r=int(s_ // nx), c=int(s_ % nx), age=float(a), seed=int(rng.integers(1 << 30)),
                              L=float(rng.lognormal(np.log(c["length_km"][0] * 1000), c["length_km"][1])),
                              W=float(rng.lognormal(np.log(c["width_m"][0]), c["width_m"][1])),
                              T=float(rng.lognormal(np.log(c["thick_m"][0]), c["thick_m"][1]))))
    flows.sort(key=lambda f: -f["age"])                               # oldest first
    S = np.degrees(np.arctan(np.hypot(*np.gradient(hs, float(dx)))))
    tan_e = np.tan(np.radians(c["edge_deg"]))
    tan_ref = np.tan(np.radians(c["spread_ref_deg"]))
    for k, f in enumerate(flows, 1):
        rng = np.random.default_rng(f["seed"])
        main = trace(hr, f["r"], f["c"], int(f["L"] / dx), dx)
        if len(main) < 5:
            continue
        is_aa = float(np.median(S[main[:, 0], main[:, 1]])) > c["pahoehoe_slope_deg"]   # steep flows run as a'a, gentle as pahoehoe
        parts = [(main, 1.0, 0.0)]
        for _ in range(rng.poisson(c["lobes"])):                    # toe lobes and breakouts from the lower half
            j = int(len(main) * rng.uniform(0.45, 0.95))
            r_, c_ = main[j]
            off = rng.normal(0, 1, 2) * f["W"] / dx * 0.6
            r_, c_ = int(np.clip(r_ + off[0], 1, ny - 2)), int(np.clip(c_ + off[1], 1, nx - 2))
            br = trace(hr, r_, c_,
                       int(rng.uniform(0.15, 0.4) * f["L"] / dx), dx)
            if len(br) >= 4:
                parts.append((br, rng.uniform(0.4, 0.75), j / len(main)))
        pad = int(1.6 * f["W"] / dx) + 6
        allp = np.vstack([p_[0] for p_ in parts])
        r0, r1 = max(allp[:, 0].min() - pad, 0), min(allp[:, 0].max() + pad, ny)
        c0, c1 = max(allp[:, 1].min() - pad, 0), min(allp[:, 1].max() + pad, nx)
        shape = np.zeros((r1 - r0, c1 - c0))
        inside = np.zeros((r1 - r0, c1 - c0), bool)
        T = f["T"]
        wob = 1 + c["margin_share"] * fbm(X[r0:r1, c0:c1], Y[r0:r1, c0:c1], 600.0, 100.0, 2.6, 5000 + k % 4000)   # lobate margins
        for path, wshare, s_start in parts:
            sub = np.ones(shape.shape, bool)
            sub[path[:, 0] - r0, path[:, 1] - c0] = False
            dist, (ir, ic) = ndi.distance_transform_edt(sub, return_indices=True)
            dist *= dx
            along = np.zeros(sub.shape)
            along[path[:, 0] - r0, path[:, 1] - c0] = np.linspace(0, 1, len(path))
            s_along = along[ir, ic]
            # flows spread where the ground flattens (Timanfaya's flows fan out on the plain)
            sl = np.tan(np.radians(np.maximum(S[r0:r1, c0:c1][ir, ic], 0.5)))
            spread = np.clip(np.sqrt(tan_ref / sl), 0.7, c["spread_max"])
            half = 0.5 * f["W"] * wshare * (0.5 + 0.6 * np.sqrt(s_along)) * spread * wob
            ins = (dist < half) & land[r0:r1, c0:c1] & ~water[r0:r1, c0:c1]
            if ins.sum() < 6:
                continue
            edge = np.clip((half - dist) * tan_e / T, 0, 1)
            top = T * wshare ** 0.5 * (3 * edge ** 2 - 2 * edge ** 3)
            lev = (s_along < c["levee_share"]) & (wshare == 1.0) & is_aa          # channels and levees on a'a only
            cw = 0.12 * f["W"]
            levee = np.where(lev & (dist < cw), -c["channel_m"] * T * (1 - dist / cw),
                             np.where(lev & (dist < 2.2 * cw), c["levee_m"] * T * np.sin(np.pi * (dist - cw) / (1.2 * cw)), 0.0))
            if not is_aa and wshare == 1.0:                           # pahoehoe: a lava tube down the axis, its roof fallen in
                pits = np.zeros(shape.shape)                            # here and there (Kilauea, Cueva de los Verdes)
                for jj in range(int(rng.uniform(0.1, 0.3) * len(path)), len(path), max(1, int(rng.uniform(*c["pit_every_m"]) / dx))):
                    pr, pc = path[jj, 0] - r0, path[jj, 1] - c0
                    rad = rng.uniform(*c["pit_radius_m"]) / dx
                    yy_, xx_ = np.ogrid[:shape.shape[0], :shape.shape[1]]
                    dd = np.hypot(yy_ - pr, xx_ - pc) / max(rad, 0.6)
                    pits = np.maximum(pits, c["pit_depth_m"] * np.clip(1 - dd ** 2, 0, 1))
                levee = levee - pits / np.maximum(T * 1.0, 1.0) * T          # sunk into the flow top
                lev = lev | (pits > 0)
            shape = np.where(ins, np.where((edge > 0.5) & lev, top + levee, np.maximum(shape, top)), shape)
            inside |= ins
        if inside.sum() < 10:
            continue
        # one body per flow: islands thrown off by the lobed margin are dropped, small holes inside it filled
        lab_, nl = ndi.label(inside)
        if nl > 1:
            on = np.unique(lab_[allp[:, 0] - r0, allp[:, 1] - c0])
            inside = np.isin(lab_, on[on > 0])
        holes = ndi.binary_fill_holes(inside) & ~inside
        hl, nh = ndi.label(holes)
        if nh:
            small = np.bincount(hl.ravel())[1:] * dx * dx < c["hole_fill_m2"]
            inside |= np.isin(hl, np.flatnonzero(small) + 1)
        a = age[r0:r1, c0:c1]
        newer = inside & ~(a < f["age"]) & ~cone[r0:r1, c0:c1]          # a flow runs round a cone, not over it
        a[newer] = f["age"]
        fid[r0:r1, c0:c1][newer] = k
        thick[r0:r1, c0:c1][newer] = T
        aa_map[r0:r1, c0:c1][newer] = is_aa
        fm = forms[r0:r1, c0:c1]
        fm[newer] = shape[newer]                                       # a young flow buries the forms under it
        f["km2"] = float(newer.sum() * dx * dx / 1e6)
    log(f"{len(flows)} flows on {len(vols)} piles; youngest volcano {young * 1e3:.0f} ka")
    n_cones = fissure_cones(vols, h, hs, forms, age, fid, cone, dx, c, land & ~water, x0, z0, log=log)

    # ---- 2. ageing of forms and roughness
    vol = np.isfinite(age)
    A = np.where(vol, age, 1e4).astype(np.float64)
    rr = rain / 0.3
    sig = np.clip(c["soften_m_per_ka"] * 8 * np.sqrt(A) / dx, 0, 6)
    soft = np.zeros_like(forms, dtype=np.float64)
    for s_lo, s_hi in [(0, 0.5), (0.5, 1.5), (1.5, 3), (3, 6.1)]:
        m = (sig >= s_lo) & (sig < s_hi)
        if m.any():
            soft[m] = ndi.gaussian_filter(forms.astype(np.float64), 0.5 * (s_lo + s_hi))[m]
    fade = np.exp(-A / c["rough_tau_ka"] * rr)
    pah = ~aa_map                                                     # each flow's own type
    n_aa = fbm(X, Y, 64.0, 16.0, 1.6, 4101)
    n_tu = np.clip(fbm(X, Y, 80.0, 24.0, 2.0, 4102), 0, None) * 2.0
    rough = np.where(pah, c["tumuli_m"] * n_tu, c["rough_aa_m"] * n_aa) * fade * (fid > 0)

    # ---- 3. gullies kept by age
    base = ndi.gaussian_filter(h, c["base_sigma_m"] / dx)
    detail = h - base
    tau = c["gully_tau_ka_1m"] / rain
    d = np.where(vol, 1 - np.exp(-A / tau), 1.0)
    from studies.southwest.measure import d8_area
    area, _ = d8_area(h, oc, dx)
    keep = (area > c["keep_area_km2"]) | water
    keep = ndi.binary_dilation(keep, iterations=3)
    shore = ndi.distance_transform_edt(~oc) * dx < c["coast_keep_m"]
    d = np.where(keep | shore, 1.0, d)
    d = ndi.gaussian_filter(d, 2.0)
    hn = base + d * detail + np.where(keep | shore, 0.0, soft + rough)
    # consequent ravines on old ground: the 8 m pass in 0.25 m of rain leaves them a few metres deep where real old dry
    # flanks are cut 18 to 50 m (median) on lines 640 to 780 m apart; deepen the 8 m drainage lines to that, with age
    cr = c.get("ravines") or {}
    if cr.get("enabled"):
        from sim.ravines import carve, streamlines
        ok_old = vol & (A >= cr["min_age_ka"]) & ~keep & ~shore & ~oc
        hroute = ndi.gaussian_filter(hn, cr["smooth_m"] / dx) + cr["wander_m"] * fbm(X, Y, 1500.0, 300.0, 2.0, 6102)
        paths, along, npth = streamlines(hroute, ok_old & (S > cr["min_slope_deg"]), oc, cr["spacing_m"], dx)
        vcut = carve(hn, paths, along, ok_old, np.where(vol, A, np.nan), dx, cr)
        rl = cr.get("rills")
        if rl:                                                        # the finer net between ravines (Kohala's 300 m gullies, rills)
            p2, a2, n2 = streamlines(hroute + 1.5 * fbm(X, Y, 400.0, 80.0, 2.0, 6103), ok_old & (S > cr["min_slope_deg"]), oc,
                                     rl["spacing_m"], dx)
            vcut = np.maximum(vcut, carve(hn, p2, a2, ok_old, np.where(vol, A, np.nan), dx, {**cr, **rl}))
            npth += n2
        hn = hn - vcut
        log(f"ravines: {npth} on {ok_old.sum() * dx * dx / 1e6:.0f} km2 of old ground, mean cut {vcut[ok_old].mean():.2f} m, "
            f"max {vcut.max():.0f} m")
    hn = np.where(oc, h, hn)

    # ---- classes
    cl = np.zeros(h.shape, np.uint8)
    b = c["classes_ka"]
    cl[vol & (A < b[0]) & ~pah] = 1
    cl[vol & (A < b[0]) & pah] = 2
    cl[vol & (A >= b[0]) & (A < b[1])] = 3
    cl[vol & (A >= b[1]) & (A < b[2])] = 4
    cl[vol & (A >= b[2]) & (A < b[3])] = 5
    cl[vol & (A >= b[3])] = 6
    cl[cone & (A < b[1])] = 7                                         # bare scoria cones (red-brown and black cinders)
    cl[oc] = 0

    name = Path(tile).stem.replace("L1_", "")
    OUT.mkdir(parents=True, exist_ok=True)
    out = Path(out or OUT / f"{name}_lava.npz")
    np.savez_compressed(out, dx=dx, x0=x0, z0=z0, h=hn.astype(np.float32), age_ka=age, surface=cl, flow_id=fid,
                        thick_m=thick, cone=cone, gully_keep=d.astype(np.float32))
    km = lambda m: round(float(m.sum()) * dx * dx / 1e6, 2)
    rep = dict(flows=len(flows), piles=[dict(name=v["name"], age_ka=round(v["age"] * 1e3, 1)) for v in vols],
               class_km2={n: km(cl == i) for i, n in enumerate(["none", "fresh_aa", "fresh_pahoehoe", "lichen", "patchy_soil",
                                                                "soiled", "weathered", "scoria_cone"])},
               cones=n_cones,
               change_m=dict(mean=round(float(np.abs(hn - h)[land].mean()), 2), p99=round(float(np.percentile(np.abs(hn - h)[land], 99)), 1)))
    out.with_suffix(".json").write_text(json.dumps(rep, indent=1))
    log(json.dumps(rep))
    return rep


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    run(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
