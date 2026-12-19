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


def plan_cones(vols, hs, dx, c, ok, rng_for=None):
    """Fissure rows on the active field, planned before the flows so that breached cones can feed them (Timanfaya
    1730-36, Laki, Mauna Loa's rift): each of the largest active piles has a fissure through its two highest vents, made
    of en-echelon segments 0.5 to 2 km long, each offset sideways and turned a little; along a segment sit one to three
    main cones stretched along it, a low spatter rampart joining them, and small spatter cones a tenth their size.
    Returns a list of cones (r, c, W, H, az, el, age, breach direction or None, kind)."""
    cc = c["cones"]
    ny, nx = hs.shape
    gy, gx = np.gradient(hs, float(dx))
    out = []
    active = sorted([v for v in vols if v["age"] < c["active_myr"]], key=lambda v: -float(v["rise"].max()))[:cc.get("piles", 99)]
    for v in active:
        rng = np.random.default_rng(zlib.crc32(("cones/" + v["name"]).encode()))
        rise = ndi.gaussian_filter(v["rise"], 4)
        pk = (rise == ndi.maximum_filter(rise, size=int(2500 / dx))) & (rise > 0.5 * rise.max())
        peaks = sorted(np.argwhere(pk).tolist(), key=lambda p: -rise[p[0], p[1]])[:2]
        if not peaks:
            continue
        r1, c1 = peaks[0]
        az = np.arctan2(peaks[1][0] - r1, peaks[1][1] - c1) if len(peaks) > 1 else np.arctan2(gy[r1, c1], gx[r1, c1]) + np.pi / 2
        L = rng.uniform(*cc["fissure_km"]) * 1000 / dx
        pos = -L / 2
        side = rng.choice([-1, 1])
        n_big = int(rng.integers(1, cc["big_per_pile"] + 1)) if cc.get("big_per_pile", 1) > 0 else 0      # most cones small, one or two large (Timanfaya's
        while pos < L / 2:
            seg = rng.uniform(*cc["segment_km"]) * 1000 / dx
            off = side * rng.uniform(*cc["echelon_m"]) / dx
            side = -side if rng.uniform() < 0.6 else side
            azs = az + rng.normal(0, np.radians(cc["segment_turn_deg"]))
            mid = pos + seg / 2
            cr0 = r1 + mid * np.sin(az) + off * np.cos(az)
            cc0 = c1 + mid * np.cos(az) - off * np.sin(az)
            a_seg = float(np.exp(rng.uniform(np.log(c["youngest_ka"]), np.log(cc["oldest_ka"]))))
            nmain = int(rng.integers(cc["main_per_segment"][0], cc["main_per_segment"][1] + 1))
            # round 5: cones in a cluster that overlap along the segment, in twos and threes (Timanfaya's Montanas del
            # Fuego, the Chaine des Puys), each next one 0.75 to 1.0 of a width along: touching, each still its own cone
            t_run = rng.uniform(-0.3, 0.1)
            W_prev = None
            for j in range(nmain):
                W = float(np.clip(rng.lognormal(np.log(cc["width_m"][0]), cc["width_m"][1]), cc["width_min_m"], cc["width_max_m"]))
                if cc.get("cluster") and W_prev is not None:
                    t_run += rng.uniform(0.75, 1.0) * 0.5 * (W + W_prev) / max(seg * dx, 1.0)
                t = t_run if cc.get("cluster") else (j + rng.uniform(0.2, 0.8)) / nmain - 0.5
                W_prev = W
                if n_big > 0 and "big_width_m" in cc and rng.uniform() < 0.5:   # ... Montana Rajada and Timanfaya itself)
                    W, n_big = float(rng.uniform(*cc["big_width_m"])), n_big - 1
                r0, c0 = int(cr0 + t * seg * np.sin(azs)), int(cc0 + t * seg * np.cos(azs))
                if not (0 <= r0 < ny and 0 <= c0 < nx) or not ok[r0, c0]:
                    continue
                Rr = int(0.6 * W / dx) + 1                            # the whole footprint on dry land: no cone cut
                foot = ok[max(r0 - Rr, 0):r0 + Rr + 1, max(c0 - Rr, 0):c0 + Rr + 1]   # ... off by a lake or playa edge
                if foot.mean() < 0.97:
                    continue
                H = c["cone_h_ratio"] * W * np.exp(-a_seg / c["cone_decay_ka"])
                d_b = float(np.arctan2(-gy[r0, c0], -gx[r0, c0])) if rng.uniform() < cc["breached"] else None
                out.append(dict(r=r0, c=c0, W=W, H=H, az=azs, el=rng.uniform(*cc["elong"]), age=a_seg, breach=d_b, kind="cone",
                                seed=int(rng.integers(1 << 30))))
            for j in range(int(rng.poisson(cc["spatter_per_segment"]))):   # spatter cones along the same segment
                t = rng.uniform(-0.5, 0.5)
                W = float(rng.uniform(*cc["spatter_width_m"]))
                r0, c0 = int(cr0 + t * seg * np.sin(azs)), int(cc0 + t * seg * np.cos(azs))
                Rr = int(0.6 * W / dx) + 1                            # round 6: spatter cones too stay off lake and playa edges
                if 0 <= r0 < ny and 0 <= c0 < nx and ok[r0, c0] and \
                        ok[max(r0 - Rr, 0):r0 + Rr + 1, max(c0 - Rr, 0):c0 + Rr + 1].mean() >= 0.97:
                    out.append(dict(r=r0, c=c0, W=W, H=0.25 * W, az=azs, el=1.2, age=a_seg, breach=None, kind="spatter",
                                    seed=int(rng.integers(1 << 30))))
            ramp_ = dict(r=int(cr0), c=int(cc0), W=seg * dx, H=rng.uniform(*cc["rampart_m"]), az=azs, el=None, age=a_seg,
                         breach=None, kind="rampart", seed=int(rng.integers(1 << 30)))
            Rr = int(0.3 * seg) + 1                                    # ... and ramparts (round 6)
            if 0 <= int(cr0) < ny and 0 <= int(cc0) < nx and \
                    ok[max(int(cr0) - Rr, 0):int(cr0) + Rr + 1, max(int(cc0) - Rr, 0):int(cc0) + Rr + 1].mean() >= 0.97:
                out.append(ramp_)
            pos += seg * rng.uniform(1.0, 1.3)
    return out


def paint_cones(plan, forms, age, fid, cone, dx, c, ok):
    """Lay the planned cones, spatter cones and ramparts on the ground (ramparts first, cones over them)."""
    ny, nx = forms.shape
    for k_ in sorted(plan, key=lambda q: {"rampart": 0, "spatter": 1, "cone": 2}[q["kind"]]):
        rng = np.random.default_rng(k_["seed"])
        if k_["kind"] == "rampart":                                    # a low ridge of welded spatter along the segment
            half = k_["W"] / 2 / dx
            R = int(half) + 8
            sl = (slice(max(k_["r"] - R, 0), min(k_["r"] + R + 1, ny)), slice(max(k_["c"] - R, 0), min(k_["c"] + R + 1, nx)))
            yy, xx = np.mgrid[sl]
            u = (xx - k_["c"]) * np.cos(k_["az"]) + (yy - k_["r"]) * np.sin(k_["az"])
            v = -(xx - k_["c"]) * np.sin(k_["az"]) + (yy - k_["r"]) * np.cos(k_["az"])
            w = c["cones"]["rampart_width_m"] / 2 / dx
            from studies.relief.common import fbm as _fbm
            # a rampart is a chain of welded spatter mounds with gaps, along a fissure that wanders a little (Laki, Mauna
            # Ulu, Timanfaya's 1730 fissure): mounds 15 to 60 m long, about a third of the line open
            sd = int(k_["seed"] % 997)
            wob = 12.0 / dx * _fbm(u * dx, 0 * u + sd * 10.0, 400.0, 60.0, 2.0, 7310 + sd)
            n_m = int(2 * half / (30.0 / dx)) + 2
            cent = np.cumsum(rng.uniform(15.0, 60.0, n_m) / dx) - half
            hts = rng.uniform(0.3, 1.0, n_m) * (rng.uniform(0, 1, n_m) > 0.33)
            ln = rng.uniform(8.0, 30.0, n_m) / dx
            along = np.zeros(u.shape)
            for cm_, hm_, lm_ in zip(cent, hts, ln):
                along = np.maximum(along, hm_ * np.clip(1 - ((u - cm_) / lm_) ** 2, 0, 1))
            ww = w * (0.6 + 0.4 * along)
            prof = k_["H"] * along * np.clip(1 - ((v - wob) / ww) ** 2, 0, 1) * (np.abs(u) < half)
            prof = ndi.gaussian_filter(prof, 1.5)                    # spatter mounds slump: soft feet, no hard block edges
            m = (prof > 0.15) & ok[sl]
        else:
            prof, mm = cone_shape(k_["W"], k_["H"], k_["az"], k_["el"], rng, dx, c["cone_crater"], c["cone_crater_depth"], k_["breach"])
            R = prof.shape[0] // 2
            r0, c0 = k_["r"], k_["c"]
            ra, rb, ca, cb = max(r0 - R, 0), min(r0 + R + 1, ny), max(c0 - R, 0), min(c0 + R + 1, nx)
            sub = (slice(ra - r0 + R, rb - r0 + R), slice(ca - c0 + R, cb - c0 + R))
            sl = (slice(ra, rb), slice(ca, cb))
            prof = prof[sub]
            m = mm[sub] & ok[sl]
        forms[sl] = np.where(m, np.maximum(forms[sl], prof), forms[sl])
        age[sl][m] = k_["age"]
        fid[sl][m] = {"cone": -1, "spatter": -2, "rampart": -2}[k_["kind"]]
        cone[sl] |= m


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
    sh = c.get("shield_flows") or {}                                  # old shield flows: long, wide, straight down the dip
    hr_sh = pflood(hs + sh.get("wander_m", c["wander_m"]) * fbm(X, Y, sh.get("wander_scale_m", 600.0), 300.0, 2.0, 4107),
                   edge_out, dx, 1e-3) if sh else hr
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
        if v["age"] >= c.get("background_min_myr", c["active_myr"]):  # a shield's oldest surface fills its whole pile; the active
            age[built & ~(age < v["age"] * 1e3)] = v["age"] * 1e3    # field shows only as its flows (tongues, not a painted disc)
        a_hi = v["age"] * 1e3
        a_lo = c["youngest_ka"] if v["age"] < c["active_myr"] else a_hi * c["end_share"]
        km2 = built.sum() * dx * dx / 1e6
        rng = rng_for("lava", v["name"], x0, z0)
        active_v = v["age"] < c["active_myr"]
        n = int(rng.poisson(c["flows_per_km2"] * km2 * (c["active_flow_boost"] if active_v else c["shield_flow_boost"])))
        tk = c["thick_m"] if active_v else c["shield_thick_m"]
        rel = (v["rise"] / max(v["rise"].max(), 1.0)).clip(0, 1)
        p = rel ** c["vent_bias"] * built * (rel > c["vent_min_share"])     # flows start at vents and rifts, high on the pile
        if p.sum() <= 0 or n == 0:
            continue
        starts = rng.choice(h.size, size=n, p=(p / p.sum()).ravel())
        u = rng.uniform(0, 1, n) ** c["age_skew"]                   # skew < 1: fewer young flows
        ages = np.exp(np.log(a_lo) + u * (np.log(a_hi) - np.log(a_lo)))
        for s_, a in zip(starts, ages):
            flows.append(dict(vol=v["name"], r=int(s_ // nx), c=int(s_ % nx), age=float(a), seed=int(rng.integers(1 << 30)),
                              L=float(rng.lognormal(np.log((c["length_km"] if active_v else c["shield_length_km"])[0] * 1000), c["length_km"][1])),
                              W=float(rng.lognormal(np.log((c["width_m"] if active_v else c["shield_width_m"])[0]), c["width_m"][1])),
                              smax=float(c["spread_max"] if active_v else c["shield_spread_max"]), shield=not active_v,
                              T=float(rng.lognormal(np.log(tk[0]), tk[1]))))
    cone_plan = plan_cones(vols, hs, dx, c, land & ~water) if c.get("cones") else []
    for q in cone_plan:                                              # each breached cone feeds a flow out through its breach
        if q["kind"] == "cone" and q["breach"] is not None:
            rng = np.random.default_rng(q["seed"] + 5)
            rb = int(q["r"] + 0.6 * q["W"] / dx * np.sin(q["breach"]))
            cb_ = int(q["c"] + 0.6 * q["W"] / dx * np.cos(q["breach"]))
            if 0 < rb < ny - 1 and 0 < cb_ < nx - 1:
                flows.append(dict(vol="cone", r=rb, c=cb_, age=q["age"] * 0.999, seed=q["seed"] + 9, smax=float(c["spread_max"]),
                                  L=float(rng.lognormal(np.log(c["length_km"][0] * 1000), c["length_km"][1])),
                                  W=float(rng.lognormal(np.log(c["width_m"][0]), c["width_m"][1])),
                                  T=float(rng.lognormal(np.log(c["thick_m"][0]), c["thick_m"][1]))))
    flows.sort(key=lambda f: -f["age"])                               # oldest first
    S = np.degrees(np.arctan(np.hypot(*np.gradient(hs, float(dx)))))
    tan_e = np.tan(np.radians(c["edge_deg"]))
    tan_ref = np.tan(np.radians(c["spread_ref_deg"]))
    for k, f in enumerate(flows, 1):
        rng = np.random.default_rng(f["seed"])
        shf = bool(f.get("shield")) and bool(sh)
        hrf = hr_sh if shf else hr
        main = trace(hrf, f["r"], f["c"], int(f["L"] / dx), dx)
        if len(main) < 5:
            continue
        is_aa = float(np.median(S[main[:, 0], main[:, 1]])) > c["pahoehoe_slope_deg"]   # steep flows run as a'a, gentle as pahoehoe
        parts = [(main, 1.0, 0.0)]
        for _ in range(rng.poisson(sh.get("lobes", c["lobes"]) if shf else c["lobes"])):                    # toe lobes and breakouts from the lower half
            j = int(len(main) * rng.uniform(0.45, 0.95))
            r_, c_ = main[j]
            off = rng.normal(0, 1, 2) * f["W"] / dx * 0.6
            r_, c_ = int(np.clip(r_ + off[0], 1, ny - 2)), int(np.clip(c_ + off[1], 1, nx - 2))
            br = trace(hrf, r_, c_,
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
        msh, msc = (sh.get("margin_share", c["margin_share"]), sh.get("margin_scale_m", 600.0)) if shf else (c["margin_share"], 600.0)
        wob = 1 + msh * fbm(X[r0:r1, c0:c1], Y[r0:r1, c0:c1], msc, 100.0, 2.6, 5000 + k % 4000)   # lobate margins
        lshare = sh.get("levee_share", c["levee_share"]) if shf else c["levee_share"]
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
            spread = np.clip(np.sqrt(tan_ref / sl), 0.7, f["smax"])
            half = 0.5 * f["W"] * wshare * (0.5 + 0.6 * np.sqrt(s_along)) * spread * wob
            ins = (dist < half) & land[r0:r1, c0:c1] & ~water[r0:r1, c0:c1]
            if ins.sum() < 6:
                continue
            edge = np.clip((half - dist) * tan_e / T, 0, 1)
            top = T * wshare ** 0.5 * (3 * edge ** 2 - 2 * edge ** 3)
            lev = (s_along < lshare) & (wshare == 1.0) & is_aa          # channels and levees on a'a only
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
    # the oldest ground of each shield, where no drawn flow covers it, is older flows too: strips down the dip (one flow
    # each), broken along their length into lobes of different age, so no age unit is a painted background
    cb = c.get("base_flows") or {}
    if cb.get("enabled"):
        from sim.ravines import streamlines
        bare = np.isfinite(age) & (fid == 0) & land & ~water
        if bare.any():
            hrb = hs + cb["wander_m"] * fbm(X, Y, 1200.0, 150.0, 2.0, 4105)
            p_, al_, _ = streamlines(hrb, bare | (fid != 0), oc, cb["spacing_m"], dx)
            _, (ir, ic) = ndi.distance_transform_edt(p_ == 0, return_indices=True)
            sid = p_[ir, ic].astype(np.int64)
            seg_len = cb["lobe_km"] * 1000 / dx
            jitter = (np.sin(sid * 12.9898) * 43758.5453) % 1.0
            seg = np.floor(al_[ir, ic] / seg_len + jitter + 0.35 * fbm(X, Y, 600.0, 120.0, 2.0, 4106)).astype(np.int64)
            key = sid * 1000 + seg
            u = (np.sin(key * 78.233 + 1.7) * 43758.5453) % 1.0
            old_age = age * (cb["age_share"][0] + (cb["age_share"][1] - cb["age_share"][0]) * u)
            age = np.where(bare, old_age, age).astype(np.float32)
            fid = np.where(bare, (1_000_000 + key % 1_000_000).astype(np.int32), fid)
            log(f"base flows: {len(np.unique(key[bare]))} strips and lobes fill {bare.sum() * dx * dx / 1e6:.0f} km2")
    paint_cones(cone_plan, forms, age, fid, cone, dx, c, land & ~water)
    n_cones = sum(1 for q in cone_plan if q["kind"] == "cone")
    ash = np.zeros(h.shape, np.float32)                               # the downwind ash and lapilli apron of each cone
    ca = c.get("ash") or {}
    if ca and cone_plan:
        from sim.saltlake import wind_from
        for q in cone_plan:
            if q["kind"] != "cone":
                continue
            to = np.radians(wind_from(float(t["lat"][min(q["r"], ny - 1), min(q["c"], nx - 1)])) + 180.0)
            ux, uy = np.sin(to), -np.cos(to)                          # downwind: east, rows south
            R = int((ca["reach_m"] * 2.5 + q["W"]) / dx)
            sl = (slice(max(q["r"] - R, 0), min(q["r"] + R + 1, ny)), slice(max(q["c"] - R, 0), min(q["c"] + R + 1, nx)))
            yy_, xx_ = np.mgrid[sl]
            dxv, dyv = (xx_ - q["c"]) * dx, (yy_ - q["r"]) * dx
            down = dxv * ux + dyv * uy
            cross = -dxv * uy + dyv * ux
            rad = np.hypot(dxv, dyv)
            reach = ca["reach_m"] * (q["W"] / 400.0) ** 0.5
            th = ca["near_m"] * np.exp(-np.maximum(rad - q["W"] / 2, 0) / (0.25 * reach))      # a ring close round the cone ...
            th = th + ca["near_m"] * np.exp(-np.maximum(down, 0) / reach) * \
                np.exp(-(cross / (0.25 * np.maximum(down, 0) + q["W"] / 2)) ** 2) * (down > -q["W"] / 2)   # ... and a tongue downwind
            th *= np.exp(-q["age"] / ca["fade_ka"])                     # ash weathers into soil
            older = ~(age[sl] < q["age"])                               # it lies only on ground older than the cone
            ash[sl] = np.maximum(ash[sl], np.where(older, th, 0.0))
    log(f"{n_cones} cones, {sum(1 for q in cone_plan if q['kind'] == 'spatter')} spatter cones, "
        f"{sum(1 for q in cone_plan if q['kind'] == 'rampart')} fissure segments; "
        f"{sum(1 for q in cone_plan if q['kind'] == 'cone' and q['breach'] is not None)} breached cones feed flows")

    # ---- 2. ageing of forms and roughness
    vol = np.isfinite(age)
    A = np.where(vol, age, 1e4).astype(np.float64)
    rr = rain / 0.3
    sig = np.clip(c["soften_m"] * A ** c["soften_exp"] / dx, 0, 6)        # flow forms rounded by creep, slowly
    soft = np.zeros_like(forms, dtype=np.float64)
    for s_lo, s_hi in [(0, 0.5), (0.5, 1.5), (1.5, 3), (3, 6.1)]:
        m = (sig >= s_lo) & (sig < s_hi)
        if m.any():
            soft[m] = ndi.gaussian_filter(forms.astype(np.float64), 0.5 * (s_lo + s_hi))[m]
    ff = c.get("form_fade")                                           # old flows keep only part of their relief: ash, soil and
    if ff:                                                            # creep fill the lows between them (2 to 6 m on a 1 Ma flank)
        soft *= ff["floor"] + (1 - ff["floor"]) * np.exp(-A / ff["tau_ka"])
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
    # gullies along flow margins: water gathers where a flow's edge meets the ground beside it, so the first gullies on a
    # lava flank follow the lateral margins of flows (down the slope), deepening with the age of the younger side
    cg = c.get("margin_gullies") or {}
    if cg.get("enabled"):
        bnd = (ndi.maximum_filter(fid, 3) != ndi.minimum_filter(fid, 3)) & vol & ~oc & ~keep & ~shore
        la = ndi.gaussian_filter(np.log(np.maximum(A, 0.1)), 3.0)          # age rises across a margin from young to old
        ny_, nx_ = np.gradient(la)
        sy, sx = np.gradient(hs)
        nn = np.hypot(ny_, nx_) + 1e-9
        sn = np.hypot(sy, sx) + 1e-9
        across = np.abs((ny_ * sy + nx_ * sx) / (nn * sn))               # 1: margin across the slope (a flow front)
        young_side = ndi.minimum_filter(np.where(vol, A, 1e9), 3)
        lateral = bnd & (across < np.cos(np.radians(cg["lateral_deg"]))) & (young_side >= cg["min_age_ka"]) & (S > cg["min_slope_deg"])
        # only margins that run on down the slope for a while carry a gully (short scraps are not drainage lines)
        lab_m, nm_ = ndi.label(lateral, structure=np.ones((3, 3)))
        if nm_:
            sz = np.bincount(lab_m.ravel())[1:]
            lateral = np.isin(lab_m, np.flatnonzero(sz * dx >= cg["min_length_m"]) + 1)
        afac = np.clip((np.maximum(area, 1e-4) / cg["area_ref_km2"]) ** cg["area_exp"], cg["area_clip"][0], cg["area_clip"][1])
        D = np.where(lateral, cg["depth_m"] * (1 - np.exp(-young_side / cg["tau_ka"])) * afac, 0.0)
        D = ndi.grey_dilation(D, size=2)
        dist, (ir, ic) = ndi.distance_transform_edt(D <= 0, return_indices=True)
        gcut = np.clip(D[ir, ic] - dist * dx * np.tan(np.radians(cg["wall_deg"])), 0, None) * vol
        gcut = ndi.gaussian_filter(gcut, cg["round_m"] / dx)
        hn = hn - gcut
        log(f"margin gullies: {lateral.sum() * dx / 1000:.0f} km of lateral margins cut, mean {gcut[vol & (A >= cg['min_age_ka'])].mean():.2f} m, "
            f"max {gcut.max():.0f} m")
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
    cl[cone & (fid == -2) & (A < b[1])] = 8                           # spatter cones and ramparts (black-brown welded spatter)
    cl[oc] = 0

    name = Path(tile).stem.replace("L1_", "")
    OUT.mkdir(parents=True, exist_ok=True)
    out = Path(out or OUT / f"{name}_lava.npz")
    np.savez_compressed(out, dx=dx, x0=x0, z0=z0, h=hn.astype(np.float32), age_ka=age, surface=cl, flow_id=fid,
                        thick_m=thick, cone=cone, gully_keep=d.astype(np.float32), ash_m=ash)
    km = lambda m: round(float(m.sum()) * dx * dx / 1e6, 2)
    rep = dict(flows=len(flows), piles=[dict(name=v["name"], age_ka=round(v["age"] * 1e3, 1)) for v in vols],
               class_km2={n: km(cl == i) for i, n in enumerate(["none", "fresh_aa", "fresh_pahoehoe", "lichen", "patchy_soil",
                                                                "soiled", "weathered", "scoria_cone", "spatter"])},
               cones=n_cones,
               change_m=dict(mean=round(float(np.abs(hn - h)[land].mean()), 2), p99=round(float(np.percentile(np.abs(hn - h)[land], 99)), 1)))
    out.with_suffix(".json").write_text(json.dumps(rep, indent=1))
    log(json.dumps(rep))
    return rep


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    run(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
